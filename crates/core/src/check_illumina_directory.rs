//! `CheckIlluminaDirectory`, mirroring Picard 3.5.0
//! (`picard.illumina.CheckIlluminaDirectory`).
//!
//! For each lane of `LANES` the tool checks the files of the `BaseCalls`
//! directory against the read structure. A lane with CBCL files is checked
//! by their headers: for each tile with a `.filter` file, in
//! `TILE_NUMBER_COMPARATOR` order, every header of every surface and output
//! cycle is read again, a cycle whose tiles hold a block of 2 bytes or less
//! is named in two `WARNING` lines, and the data bytes of each cycle's files
//! (each file's length less the size of the last header read) must equal
//! the sum of its tiles' block sizes, or the run fails. Any other lane is
//! checked as `IlluminaBasecallsToSam` would read it: the expected tiles of
//! `InterOp/TileMetricsOut.bin` (cut to `TILE_NUMBERS`), the formats chosen
//! for `DATA_TYPES`, and one failure per missing or odd file, each logged.
//!
//! The log lines go to standard error as Picard prints them without the
//! timestamp, `LEVEL\tClass\tmessage`, the first one with Picard's open
//! parenthesis and its line end. A failed check of the BCL kind writes the
//! failure count to `./errors.count` in the working directory (no line end)
//! and exits 1; Picard's exceptions exit 1 too. The rows are one per lane
//! checked, `LANE` and `ERRORS` (0 for a CBCL lane), in `LANES` order.
//!
//! `FAKE_FILES=true` and `LINK_LOCS=true` write into the run folder (fake
//! data files, `ln -fs` links) and are refused before anything is read
//! (KNOWN_DIFFERENCES.md).

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::illumina::bytes::file_len;
use crate::illumina::cbcl::{CbclTile, read_cbcl_header, sort_cbcls};
use crate::illumina::file_util::{
    DataType, LaneFiles, cbcl_files, has_cbcls, lane_tile_pattern, long_lane_str,
};
use crate::illumina::locs::read_locs;
use crate::illumina::read_structure::{ReadStructure, int_values_to_string};
use crate::illumina::tile_metrics::expected_tiles;
use crate::illumina::tile_order::sort_tiles;
use crate::illumina::{
    absolute, assert_directory_is_readable, assert_readable, java_child, java_parent, java_path,
    list_matching, named, picard,
};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Status, Tool};

/// The columns of the rows: one per lane checked.
pub const COLUMNS: [&str; 2] = ["LANE", "ERRORS"];

/// The file a failed check writes in the working directory.
pub const ERRORS_FILE: &str = "./errors.count";

const TOOL_CLASS: &str = "CheckIlluminaDirectory";
const CBCL_CLASS: &str = "CbclReader";

pub const TOOL: Tool = Tool {
    name: "CheckIlluminaDirectory",
    summary: "checks that the files of an Illumina BaseCalls directory are present and \
              non-empty for each of LANES, as Picard's CheckIlluminaDirectory does: the log lines \
              on standard error, ./errors.count and exit 1 on a failed check; returns one row \
              per lane (LANE, ERRORS).",
    options: &[
        Opt::path(
            &["BASECALLS_DIR", "B"],
            "The BaseCalls directory of the run folder (Data/Intensities/BaseCalls).",
        )
        .required(),
        Opt::text(
            &["READ_STRUCTURE", "RS"],
            "The read structure (25T8B25T): the cycles whose files are checked.",
        )
        .required(),
        Opt::int(
            &["LANES", "L"],
            "A lane to check, 1 or more; repeat for several, each checked in the order given.",
        )
        .repeated()
        .required(),
        Opt::int(
            &["TILE_NUMBERS", "T"],
            "A tile to check (default every tile of InterOp/TileMetricsOut.bin); repeat for \
             several. CBCL lanes check every tile.",
        )
        .repeated(),
        Opt::text(
            &["DATA_TYPES", "DT"],
            "Position, BaseCalls, QualityScores, PF or Barcodes; repeat for several (default \
             the first four).",
        )
        .repeated(),
        Opt::bool(
            &["FAKE_FILES", "F"],
            "false only: true would write fake files into the run folder and is refused.",
        ),
        Opt::bool(
            &["LINK_LOCS", "X"],
            "false only: true would link s.locs into the run folder and is refused.",
        ),
        Opt::text(
            &["VERBOSITY"],
            "ERROR, WARNING, INFO (default) or DEBUG: the log lines printed.",
        ),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["OUTPUT", "O"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        registry::STRINGENCY_NO_RECORDS,
    ],
    run: run_tool,
    collector: None,
    status: Some(status),
};

/// A log level; the order is Picard's (`ERROR` lowest).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    Error,
    Warning,
    Info,
    Debug,
}

impl Level {
    pub fn name(self) -> &'static str {
        match self {
            Level::Error => "ERROR",
            Level::Warning => "WARNING",
            Level::Info => "INFO",
            Level::Debug => "DEBUG",
        }
    }
}

/// Every option the tool takes.
#[derive(Clone, Debug)]
pub struct Options {
    pub basecalls: PathBuf,
    pub read_structure: String,
    pub lanes: Vec<i32>,
    pub tiles: Vec<i32>,
    pub types: Vec<DataType>,
    pub verbosity: Level,
}

fn int(name: &str, text: &str) -> Result<i32> {
    crate::java::parse_integer(text, 32)
        .map(|v| v as i32)
        .map_err(|_| Error::Usage(format!("{name}={text}: not an integer")))
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        for name in ["FAKE_FILES", "LINK_LOCS"] {
            if inv.flag(name, false)? {
                return Err(Error::Usage(format!(
                    "{name}=true writes into the run folder and is not supported"
                )));
            }
        }
        let basecalls = inv
            .get("BASECALLS_DIR")
            .filter(|v| *v != "null")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("BASECALLS_DIR is required".to_owned()))?;
        let read_structure = inv
            .get("READ_STRUCTURE")
            .filter(|v| *v != "null")
            .map(str::to_owned)
            .ok_or_else(|| Error::Usage("READ_STRUCTURE is required".to_owned()))?;
        let lanes = registry::picard_list(Vec::new(), inv.all("LANES"), |v| int("LANES", v))?;
        if lanes.is_empty() {
            return Err(Error::Usage("LANES is required".to_owned()));
        }
        let tiles = registry::picard_list(Vec::new(), inv.all("TILE_NUMBERS"), |v| {
            int("TILE_NUMBERS", v)
        })?;
        let mut types = registry::picard_list(Vec::new(), inv.all("DATA_TYPES"), |v| {
            DataType::from_name(v).ok_or_else(|| {
                Error::Usage(format!("'{v}' is not a valid value for IlluminaDataType."))
            })
        })?;
        types.sort();
        types.dedup();
        if types.is_empty() {
            types = vec![
                DataType::Position,
                DataType::BaseCalls,
                DataType::QualityScores,
                DataType::PF,
            ];
        }
        let verbosity = match inv.get("VERBOSITY") {
            None | Some("INFO") => Level::Info,
            Some("DEBUG") => Level::Debug,
            Some("WARNING") => Level::Warning,
            Some("ERROR") => Level::Error,
            Some(other) => {
                return Err(Error::Usage(format!(
                    "VERBOSITY={other}: one of ERROR, WARNING, INFO, DEBUG"
                )));
            }
        };
        Ok(Self {
            basecalls,
            read_structure,
            lanes,
            tiles,
            types,
            verbosity,
        })
    }

    /// `customCommandLineValidation`: the directory, then every lane 1 or
    /// more.
    fn validate(&self) -> Result<()> {
        assert_directory_is_readable(&self.basecalls)?;
        if self.lanes.iter().any(|&lane| lane < 1) {
            let lanes: Vec<String> = self.lanes.iter().map(i32::to_string).collect();
            return Err(Error::Usage(format!(
                "LANES must be greater than or equal to 1.  LANES passed in {}",
                lanes.join(", ")
            )));
        }
        Ok(())
    }
}

/// One check: the failure count, Picard's exit code and the rows.
#[derive(Debug)]
pub struct Check {
    pub failures: i64,
    pub output: ToolOutput,
}

impl Check {
    /// 0 when every file was found, else 1.
    pub fn status(&self) -> u8 {
        u8::from(self.failures > 0)
    }
}

/// The log sink: level, class, message.
type Log<'a> = dyn FnMut(Level, &str, &str) + 'a;

/// Run the check of `inv`: each log line goes to `log` as level, class and
/// message, those above `VERBOSITY` left out; `./errors.count` is written
/// before `Ok` on a failed check.
pub fn check(inv: &Invocation, log: &mut Log<'_>) -> Result<Check> {
    check_with(inv, log, Path::new(ERRORS_FILE))
}

/// [`check`] with the failure count written to `errors`.
fn check_with(inv: &Invocation, log: &mut Log<'_>, errors: &Path) -> Result<Check> {
    let opts = Options::from_invocation(inv)?;
    opts.validate()?;
    let mut say = |level: Level, class: &str, message: &str| {
        if level <= opts.verbosity {
            log(level, class, message);
        }
    };
    let rs = ReadStructure::parse(&opts.read_structure)?;
    let lanes: Vec<String> = opts.lanes.iter().map(i32::to_string).collect();
    say(
        Level::Info,
        TOOL_CLASS,
        &format!(
            "Checking lanes({} in basecalls directory ({})\n",
            lanes.join(","),
            absolute(&opts.basecalls)
        ),
    );
    let output_cycles = rs.output_cycles();
    say(
        Level::Info,
        TOOL_CLASS,
        &format!("Expected cycles: {}", int_values_to_string(&output_cycles)),
    );

    let mut rows = Vec::new();
    let mut failing = Vec::new();
    let mut total: i64 = 0;
    for &lane in &opts.lanes {
        assert_directory_is_readable(&opts.basecalls.join(long_lane_str(lane)))?;
        let failures = if has_cbcls(&opts.basecalls, lane)? {
            check_cbcl_lane(&opts.basecalls, lane, &rs, &mut say)?;
            0
        } else {
            let failures = check_bcl_lane(&opts, lane, &output_cycles, &mut say)?;
            if failures > 0 {
                say(
                    Level::Info,
                    TOOL_CLASS,
                    &format!("Lane {lane} FAILED  Total Errors: {failures}"),
                );
                failing.push(lane.to_string());
                total += failures;
            } else {
                say(Level::Info, TOOL_CLASS, &format!("Lane {lane} SUCCEEDED "));
            }
            failures
        };
        rows.push(vec![Value::Int(i64::from(lane)), Value::Int(failures)]);
    }

    if total == 0 {
        say(
            Level::Info,
            TOOL_CLASS,
            "SUCCEEDED!  All required files are present and non-empty.",
        );
    } else {
        // `Integer.toString(totalFailures)`: an int sum.
        let count = (total as i32).to_string();
        if write_errors_count(errors, &count).is_err() {
            say(
                Level::Error,
                TOOL_CLASS,
                "Unable to write number of errors to file",
            );
        }
        say(
            Level::Info,
            TOOL_CLASS,
            &format!(
                "FAILED! There were {count} in the following lanes: {}",
                failing.join(", ")
            ),
        );
    }
    Ok(Check {
        failures: total,
        output: MetricsOutput::text(&COLUMNS, rows, String::new()).into(),
    })
}

/// `Files.write(Paths.get("./errors.count"), ...)` through a temporary
/// file renamed into place.
fn write_errors_count(path: &Path, count: &str) -> std::io::Result<()> {
    let file = AtomicFile::new(path);
    let mut out = file.create()?;
    out.write_all(count.as_bytes())?;
    out.flush()?;
    drop(out);
    file.commit()
}

/// The BCL path of one lane: the failure count.
fn check_bcl_lane(
    opts: &Options,
    lane: i32,
    cycles: &[u32],
    say: &mut impl FnMut(Level, &str, &str),
) -> Result<i64> {
    let mut files = LaneFiles::scan(&opts.basecalls, lane)?;
    let mut tiles = expected_tiles(&files.paths)?;
    if !opts.tiles.is_empty() {
        tiles.retain(|tile| opts.tiles.contains(tile));
    }
    say(Level::Info, TOOL_CLASS, &format!("Checking lane {lane}"));
    let shown: Vec<String> = tiles.iter().map(i32::to_string).collect();
    say(
        Level::Info,
        TOOL_CLASS,
        &format!("Expected tiles: {}", shown.join(", ")),
    );
    if tiles.is_empty() {
        return Err(picard(
            "0 input tiles were specified!  Check to make sure this lane is in the InterOp file!",
        ));
    }
    if cycles.is_empty() {
        return Err(picard("0 output cycles were specified!"));
    }
    let (chosen, unmatched) = files.determine_formats(&opts.types)?;
    let mut failures: i64 = 0;
    if !unmatched.is_empty() {
        let names: Vec<&str> = unmatched.iter().map(|t| t.name()).collect();
        say(
            Level::Info,
            TOOL_CLASS,
            &format!(
                "Could not find a format with available files for the following data types: {}",
                names.join(", ")
            ),
        );
        failures += unmatched.len() as i64;
    }
    for (format, _) in chosen {
        files.set_tiles_for_per_run_file(format, &tiles)?;
        let found = files.verify(format, &tiles, cycles)?;
        failures += found.len() as i64;
        for failure in found {
            say(Level::Info, TOOL_CLASS, &failure);
        }
    }
    Ok(failures)
}

/// `File.toString` of a list of files: `[a, b]`.
fn file_list(files: &[&Path]) -> String {
    let shown: Vec<String> = files.iter().map(|f| java_path(f)).collect();
    format!("[{}]", shown.join(", "))
}

/// The CBCL path of one lane: an error on the first cycle whose data bytes
/// differ from its header's block sizes.
fn check_cbcl_lane(
    basecalls: &Path,
    lane: i32,
    rs: &ReadStructure,
    say: &mut impl FnMut(Level, &str, &str),
) -> Result<()> {
    let lane_dir = basecalls.join(long_lane_str(lane));
    let cbcls = cbcl_files(basecalls, lane)?;
    for file in &cbcls {
        assert_readable(file)?;
    }
    let filter_pattern = lane_tile_pattern(".filter", lane)?;
    let filters = list_matching(&lane_dir, &filter_pattern)?.unwrap_or_default();
    let mut tiles = Vec::with_capacity(filters.len());
    for file in &filters {
        let name = crate::illumina::file_name(file);
        if let Some(found) = filter_pattern.captures(&name) {
            tiles.push(found[1].parse::<i32>().expect("at most five digits"));
        }
    }
    for file in &filters {
        assert_readable(file)?;
    }
    sort_tiles(&mut tiles)?;

    let given = java_path(basecalls);
    let locs = java_child(java_parent(&given).as_deref(), "s.locs");
    read_locs(&locs)?;

    let surfaces = sort_cbcls(&cbcls)?;
    let output_cycles = rs.output_cycles();
    // The headers are the same for every tile; Picard reads them per tile.
    let mut headers: Option<(i32, Vec<Vec<CbclTile>>)> = None;
    for tile in tiles {
        say(Level::Info, CBCL_CLASS, &format!("Processing tile {tile}"));
        if headers.is_none() {
            headers = Some(read_headers(&surfaces, &output_cycles)?);
        }
        let (header_size, all_tiles) = headers.as_ref().expect("read above");
        for (key, cycle_tiles) in all_tiles.iter().enumerate() {
            let empty: Vec<String> = cycle_tiles
                .iter()
                .filter(|t| t.compressed <= 2)
                .map(|t| t.tile.to_string())
                .collect();
            let cycle = output_cycles[key] as i32;
            if !empty.is_empty() {
                say(
                    Level::Warning,
                    TOOL_CLASS,
                    &format!("The following tiles have no data for cycle {cycle}"),
                );
                say(Level::Warning, TOOL_CLASS, &empty.join(", "));
            }
            let files: Vec<&Path> = surfaces
                .values()
                .filter_map(|cycles| cycles.get(&cycle).map(PathBuf::as_path))
                .collect();
            let actual: i64 = files
                .iter()
                .map(|f| file_len(f) as i64 - i64::from(*header_size))
                .sum();
            let expected: i64 = cycle_tiles.iter().map(|t| i64::from(t.compressed)).sum();
            say(
                Level::Debug,
                TOOL_CLASS,
                &format!(
                    "Key: {}; Cycle: {cycle}; File: {}; Expected size: {expected}; Actual size: \
                     {actual}",
                    key + 1,
                    file_list(&files)
                ),
            );
            if expected != actual {
                return Err(picard(format!(
                    "File {} is not the expected size of {expected} instead it is {actual}",
                    file_list(&files)
                )));
            }
        }
    }
    Ok(())
}

/// `CbclReader.readHeader`: every surface's header for each output cycle,
/// surfaces ascending; the size of the last header read, and per output
/// cycle the tiles of every header read for it.
fn read_headers(
    surfaces: &BTreeMap<i32, std::collections::HashMap<i32, PathBuf>>,
    output_cycles: &[u32],
) -> Result<(i32, Vec<Vec<CbclTile>>)> {
    let mut all: Vec<Vec<CbclTile>> = vec![Vec::new(); output_cycles.len()];
    let mut size = 0;
    for (surface, cycles) in surfaces {
        for (i, &cycle) in output_cycles.iter().enumerate() {
            let file = cycles.get(&(cycle as i32)).ok_or_else(|| {
                picard(format!(
                    "Expected cbcl file for surface {surface} cycle {} but it was not found.",
                    i + 1
                ))
            })?;
            let header = read_cbcl_header(file)?;
            size = header.size;
            if all[i].len() + header.tiles.len() > crate::illumina::MAX_TILES {
                return Err(named(format!(
                    "the CBCL headers of cycle {cycle} name more than {} tiles",
                    crate::illumina::MAX_TILES
                )));
            }
            all[i].extend(header.tiles);
        }
    }
    Ok((size, all))
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    Ok(check(inv, &mut |_, _, _| {})?.output)
}

/// The Picard face: the log lines on standard error, Picard's exit code.
pub fn run_cli(args: &[String]) -> Result<u8> {
    Ok(status(&TOOL.parse(args)?)?.code)
}

/// The Picard face without printing: each log line goes through
/// [`crate::log::note`] as `LEVEL\tClass\tmessage`.
fn status(inv: &Invocation) -> Result<Status> {
    for note in &inv.notes {
        crate::note!("bammetrics: {note}");
    }
    let check = check(inv, &mut |level, class, message| {
        crate::note!("{}\t{class}\t{message}", level.name());
    })?;
    Ok(Status {
        code: check.status(),
        output: check.output,
        stdout: None,
        usage: false,
    })
}

#[cfg(test)]
mod tests;
