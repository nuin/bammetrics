//! `ExtractIlluminaBarcodes`, mirroring Picard 3.5.0
//! (`picard.illumina.ExtractIlluminaBarcodes` over `ExtractBarcodesProgram`
//! and `BarcodeExtractor`).
//!
//! Per lane the factory reads BaseCalls and PF (and QualityScores when
//! `MINIMUM_BASE_QUALITY` is above 0) for the whole `READ_STRUCTURE`: the
//! superclass validation overwrites the skip-only structure the subclass
//! builds, so every T, B and M cycle is read. Each cluster's B reads go to
//! the matcher ([`crate::illumina::matcher`]); one line per cluster goes to
//! `OUTPUT_DIR/s_<lane>_<tile>_barcode.txt[.gz]` and the counts to one
//! `BarcodeMetric` row per barcode, in the order given, then the no-match
//! row.
//!
//! Picard's extractor list is shared by every lane and resubmitted per
//! lane, so lane `i` of `n` given lanes is counted `n - i + 1` times, its
//! BCL low-quality tally too; here each tile is read once, its counts
//! multiplied, and its file written once.
//!
//! Exit codes: 0; 1 for an error before the tiles are read, a
//! `NullPointerException` Picard throws after them (refused here before any
//! read) and the BCL low-quality check; 4 when a tile fails. On 1 and 4 no
//! file is written: the tile files are staged and renamed as one set after
//! every tile and the quality check passed. No log lines but the ERROR
//! lines of an exit 4.

use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::fastq::GzipWriter;
use crate::hiseqx_pf_fail_metrics::{Outcome, failure_lines_with, tile_failure_with};
use crate::illumina::barcode_params::{self, join_parts};
use crate::illumina::bcl::{LowQualityTally, low_quality_check};
use crate::illumina::file_util::DataType;
use crate::illumina::matcher::{BarcodeMatch, DistanceMode, MatchOptions, Matcher};
use crate::illumina::provider::{Factory, run_tiles};
use crate::illumina::read_structure::{Kind, ReadStructure};
use crate::illumina::{MAX_TILES, named, picard};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Status, Tool};

/// Picard's class name, the column of its log lines.
const CLASS: &str = "ExtractIlluminaBarcodes";
/// Picard's ERROR line before exit 4.
pub const ABANDONING: &str =
    "Abandoning metrics calculation because one or more PerTileBarcodeExtractors failed.";
/// htsjdk's level for a `.gz` barcode file.
const GZIP_LEVEL: u32 = 5;

pub const TOOL: Tool = Tool {
    name: "ExtractIlluminaBarcodes",
    summary: "matches the barcode reads of every cluster of the given lanes of an Illumina \
              BaseCalls directory against BARCODE or BARCODE_FILE, writes one \
              s_<lane>_<tile>_barcode.txt per tile into OUTPUT_DIR and METRICS_FILE (one \
              BarcodeMetric row per barcode, then the no-match row); returns the rows. A tile \
              that fails while it is read gives exit 4 and no file.",
    options: &[
        Opt::path(
            &["BASECALLS_DIR", "B"],
            "The BaseCalls directory of the run folder (Data/Intensities/BaseCalls).",
        )
        .required(),
        Opt::int(
            &["LANE", "L"],
            "A lane to read; each adds one (a lane given earlier is counted again for each \
             later one, as in Picard).",
        )
        .repeated()
        .required(),
        Opt::text(
            &["READ_STRUCTURE", "RS"],
            "The read structure (25T8B25T): every T, B and M cycle is read, the B reads matched.",
        )
        .required(),
        Opt::path(
            &["BARCODE_FILE"],
            "Tab-separated barcode list with a header: barcode_sequence_1 (or barcode, \
             barcode_sequence), barcode_sequence_2, barcode_name, library_name.",
        ),
        Opt::text(
            &["BARCODE"],
            "A barcode, the B reads' bases one after another; each adds one.",
        )
        .repeated(),
        Opt::output(&["METRICS_FILE", "M"]).with_help("The BarcodeMetric file; required."),
        Opt::path(
            &["OUTPUT_DIR"],
            "Where the s_<lane>_<tile>_barcode.txt files go (default BASECALLS_DIR).",
        )
        .written(),
        Opt::int(
            &["MAX_MISMATCHES"],
            "Most mismatches for a match (default 1).",
        ),
        Opt::int(
            &["MIN_MISMATCH_DELTA"],
            "Fewest more mismatches the second best barcode must have (default 1).",
        ),
        Opt::int(
            &["MAX_NO_CALLS"],
            "Most no-calls in the barcode reads for a match (default 2).",
        ),
        Opt::int(
            &["MINIMUM_BASE_QUALITY", "Q"],
            "A barcode base under this quality counts as a mismatch (default 0).",
        ),
        Opt::ignored_int(
            &["MINIMUM_QUALITY"],
            "Picard fixes the BCL quality floor at 2 before it reads the option",
        ),
        Opt::bool(
            &["COMPRESS_OUTPUTS", "GZIP"],
            "Write s_<lane>_<tile>_barcode.txt.gz (default false).",
        ),
        Opt::int(
            &["NUM_PROCESSORS"],
            "Tiles read at once (default 1; 0 the available cores, below 0 the cores less that \
             many). The rows and files do not depend on it.",
        ),
        Opt::text(
            &["DISTANCE_MODE"],
            "HAMMING (default), LENIENT_HAMMING or FREE.",
        ),
        Opt::ignored(
            &["INPUT_PARAMS_FILE"],
            "Picard sets it to BARCODE_FILE before it is read",
        ),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["OUTPUT", "O"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: Some(status),
};

/// The counts of one `BarcodeMetric`, Java `long`s.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub reads: i64,
    pub pf_reads: i64,
    pub perfect: i64,
    pub pf_perfect: i64,
    pub one_mismatch: i64,
    pub pf_one_mismatch: i64,
}

impl Counts {
    /// `updateMetrics` for a matched read.
    pub(crate) fn add_match(&mut self, mismatches: i32, pf: bool) {
        self.reads += 1;
        self.pf_reads += i64::from(pf);
        if mismatches == 0 {
            self.perfect += 1;
            self.pf_perfect += i64::from(pf);
        } else if mismatches == 1 {
            self.one_mismatch += 1;
            self.pf_one_mismatch += i64::from(pf);
        }
    }

    /// `BarcodeMetric.merge`, `times` times.
    pub(crate) fn merge(&mut self, other: &Counts, times: i64) {
        self.reads = self.reads.wrapping_add(other.reads.wrapping_mul(times));
        self.pf_reads = self
            .pf_reads
            .wrapping_add(other.pf_reads.wrapping_mul(times));
        self.perfect = self.perfect.wrapping_add(other.perfect.wrapping_mul(times));
        self.pf_perfect = self
            .pf_perfect
            .wrapping_add(other.pf_perfect.wrapping_mul(times));
        self.one_mismatch = self
            .one_mismatch
            .wrapping_add(other.one_mismatch.wrapping_mul(times));
        self.pf_one_mismatch = self
            .pf_one_mismatch
            .wrapping_add(other.pf_one_mismatch.wrapping_mul(times));
    }
}

/// One barcode as `customCommandLineValidation` builds its `BarcodeMetric`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Barcode {
    /// One sequence per B read.
    pub parts: Vec<String>,
    /// `BARCODE`: the parts joined by `-`.
    pub display: String,
    /// The `barcodeToMetrics` key: the `BARCODE` value as given, or a file
    /// row's parts joined with nothing.
    pub key: String,
    pub name: Option<String>,
    pub library: Option<String>,
}

impl Barcode {
    /// `BARCODE_WITHOUT_DELIMITER`: `BARCODE` with every `-` removed, the
    /// key of `BarcodeExtractor`'s metrics.
    pub fn without_delimiter(&self) -> String {
        self.display.replace('-', "")
    }
}

/// One row of `picard.illumina.BarcodeMetric`.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub barcode: String,
    pub barcode_without_delimiter: String,
    pub barcode_name: Option<String>,
    pub library_name: Option<String>,
    pub counts: Counts,
    pub pct_matches: f64,
    pub ratio_this_barcode_to_best_barcode_pct: f64,
    pub pf_pct_matches: f64,
    pub pf_ratio_this_barcode_to_best_barcode_pct: f64,
    pub pf_normalized_matches: f64,
}

impl Row {
    pub(crate) fn new(barcode: &Barcode, counts: Counts) -> Self {
        Self {
            barcode: barcode.display.clone(),
            barcode_without_delimiter: barcode.without_delimiter(),
            barcode_name: barcode.name.clone(),
            library_name: barcode.library.clone(),
            counts,
            pct_matches: 0.0,
            ratio_this_barcode_to_best_barcode_pct: 0.0,
            pf_pct_matches: 0.0,
            pf_ratio_this_barcode_to_best_barcode_pct: 0.0,
            pf_normalized_matches: 0.0,
        }
    }
}

fn text(value: &Option<String>) -> Value {
    value.clone().map_or(Value::Null, Value::Str)
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.illumina.BarcodeMetric";
    const COLUMNS: &'static [&'static str] = &[
        "BARCODE",
        "BARCODE_WITHOUT_DELIMITER",
        "BARCODE_NAME",
        "LIBRARY_NAME",
        "READS",
        "PF_READS",
        "PERFECT_MATCHES",
        "PF_PERFECT_MATCHES",
        "ONE_MISMATCH_MATCHES",
        "PF_ONE_MISMATCH_MATCHES",
        "PCT_MATCHES",
        "RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT",
        "PF_PCT_MATCHES",
        "PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT",
        "PF_NORMALIZED_MATCHES",
    ];

    fn values(&self) -> Vec<Value> {
        let c = &self.counts;
        vec![
            Value::Str(self.barcode.clone()),
            Value::Str(self.barcode_without_delimiter.clone()),
            text(&self.barcode_name),
            text(&self.library_name),
            Value::Int(c.reads),
            Value::Int(c.pf_reads),
            Value::Int(c.perfect),
            Value::Int(c.pf_perfect),
            Value::Int(c.one_mismatch),
            Value::Int(c.pf_one_mismatch),
            Value::Float(self.pct_matches),
            Value::Float(self.ratio_this_barcode_to_best_barcode_pct),
            Value::Float(self.pf_pct_matches),
            Value::Float(self.pf_ratio_this_barcode_to_best_barcode_pct),
            Value::Float(self.pf_normalized_matches),
        ]
    }
}

/// `ExtractBarcodesProgram.finalizeMetrics`, in `double`.
pub fn finalize_metrics(barcodes: &mut [Row], no_match: &mut Row) {
    let mut total_reads = no_match.counts.reads;
    let mut total_pf_reads = no_match.counts.pf_reads;
    let mut assigned: i64 = 0;
    for row in barcodes.iter() {
        total_reads = total_reads.wrapping_add(row.counts.reads);
        total_pf_reads = total_pf_reads.wrapping_add(row.counts.pf_reads);
        assigned = assigned.wrapping_add(row.counts.pf_reads);
    }
    if total_reads > 0 {
        no_match.pct_matches = no_match.counts.reads as f64 / total_reads as f64;
        let mut best = 0.0;
        for row in barcodes.iter_mut() {
            row.pct_matches = row.counts.reads as f64 / total_reads as f64;
            if row.pct_matches > best {
                best = row.pct_matches;
            }
        }
        if best > 0.0 {
            no_match.ratio_this_barcode_to_best_barcode_pct = no_match.pct_matches / best;
            for row in barcodes.iter_mut() {
                row.ratio_this_barcode_to_best_barcode_pct = row.pct_matches / best;
            }
        }
    }
    if total_pf_reads > 0 {
        no_match.pf_pct_matches = no_match.counts.pf_reads as f64 / total_pf_reads as f64;
        let mut best = 0.0;
        for row in barcodes.iter_mut() {
            row.pf_pct_matches = row.counts.pf_reads as f64 / total_pf_reads as f64;
            if row.pf_pct_matches > best {
                best = row.pf_pct_matches;
            }
        }
        if best > 0.0 {
            no_match.pf_ratio_this_barcode_to_best_barcode_pct = no_match.pf_pct_matches / best;
            for row in barcodes.iter_mut() {
                row.pf_ratio_this_barcode_to_best_barcode_pct = row.pf_pct_matches / best;
            }
        }
    }
    if assigned > 0 {
        let mean = assigned as f64 / barcodes.len() as f64;
        for row in barcodes.iter_mut() {
            row.pf_normalized_matches = row.counts.pf_reads as f64 / mean;
        }
    }
}

/// `"s_" + lane + "_" + tile + "_barcode.txt"`, the tile with at least four
/// digits and no grouping, `.gz` appended when compressed.
pub fn tile_file_name(lane: i32, tile: i32, compress: bool) -> String {
    let gz = if compress { ".gz" } else { "" };
    format!("s_{lane}_{tile:04}_barcode.txt{gz}")
}

/// The options as Picard parses and validates them.
#[derive(Clone, Debug)]
pub struct Options {
    pub basecalls: PathBuf,
    pub lanes: Vec<i32>,
    pub read_structure: ReadStructure,
    pub barcodes: Vec<Barcode>,
    /// `METRICS_FILE`; Picard fails without one once it runs.
    pub metrics: Option<PathBuf>,
    pub output_dir: PathBuf,
    pub matching: MatchOptions,
    pub compress: bool,
    pub num_processors: i32,
}

pub(crate) fn int(name: &str, text: &str) -> Result<i32> {
    crate::java::parse_integer(text, 32)
        .map(|v| v as i32)
        .map_err(|_| Error::Usage(format!("{name}={text}: not an integer")))
}

pub(crate) fn int_or(inv: &Invocation, name: &str, default: i32) -> Result<i32> {
    inv.get(name).map_or(Ok(default), |v| int(name, v))
}

/// An option given with a value other than `null`.
pub(crate) fn given(inv: &Invocation, name: &str) -> bool {
    inv.given
        .iter()
        .any(|(key, value)| *key == name && value != "null")
}

/// The lengths of the B reads.
pub(crate) fn barcode_lengths(rs: &ReadStructure) -> Vec<usize> {
    rs.descriptors
        .iter()
        .filter(|&&(_, kind)| kind == Kind::Barcode)
        .map(|&(length, _)| length as usize)
        .collect()
}

/// `sampleBarcodes.getIndices()` of the output read structure: the index
/// of each B read among the reads that are not skips.
pub fn barcode_read_indices(rs: &ReadStructure) -> Vec<usize> {
    rs.descriptors
        .iter()
        .filter(|&&(_, kind)| kind != Kind::Skip)
        .enumerate()
        .filter(|(_, (_, kind))| *kind == Kind::Barcode)
        .map(|(index, _)| index)
        .collect()
}

/// The subclass's `BARCODE` loop: each value cut into the B reads, a
/// repeat named. A value shorter than its B cycles throws in Picard.
fn barcodes_from_values(
    values: &[String],
    lengths: &[usize],
    messages: &mut Vec<String>,
) -> Result<Vec<Barcode>> {
    let mut seen = std::collections::HashSet::new();
    let mut barcodes: Vec<Barcode> = Vec::new();
    for value in values {
        if !value.is_ascii() {
            return Err(named(format!("BARCODE {value} is not ASCII text")));
        }
        if !seen.insert(value.clone()) {
            messages.push(format!("Barcode {value} specified more than once."));
        }
        let mut parts = Vec::with_capacity(lengths.len());
        let mut pos = 0;
        for &length in lengths {
            let end = pos + length;
            let part = value.get(pos..end).ok_or_else(|| {
                named(format!(
                    "StringIndexOutOfBoundsException: Range [{pos}, {end}) out of bounds for \
                     length {}",
                    value.len()
                ))
            })?;
            parts.push(part.to_owned());
            pos = end;
        }
        let barcode = Barcode {
            display: join_parts(&parts, "-"),
            parts,
            key: value.clone(),
            name: None,
            library: None,
        };
        // A LinkedHashMap put: a repeated key keeps its first place.
        match barcodes.iter_mut().find(|b| b.key == barcode.key) {
            Some(slot) => *slot = barcode,
            None => barcodes.push(barcode),
        }
    }
    Ok(barcodes)
}

/// The barcodes of `BARCODE_FILE` (`parseInputFile`).
pub(crate) fn barcodes_from_file(
    path: &Path,
    lengths: &[usize],
    messages: &mut Vec<String>,
) -> Result<Vec<Barcode>> {
    // IOUtil.openFileForReading: the file as given.
    if let Err(e) = std::fs::File::open(path) {
        return Err(picard(format!(
            "Error opening file: {} ({e})",
            crate::illumina::java_path(path)
        )));
    }
    let (rows, found) = barcode_params::parse_input_file(path, lengths.len())?;
    messages.extend(found);
    Ok(rows
        .into_iter()
        .map(|row| Barcode {
            key: row.key(),
            parts: row.parts,
            display: row.display,
            name: row.name,
            library: row.library,
        })
        .collect())
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let basecalls = inv
            .get("BASECALLS_DIR")
            .filter(|v| *v != "null")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("BASECALLS_DIR is required".to_owned()))?;
        let lanes = inv.list("LANE", Vec::new(), |v| int("LANE", v))?;
        if lanes.is_empty() {
            return Err(Error::Usage("LANE is required".to_owned()));
        }
        let rs_text = inv
            .get("READ_STRUCTURE")
            .filter(|v| *v != "null")
            .ok_or_else(|| Error::Usage("READ_STRUCTURE is required".to_owned()))?;
        let file = inv
            .get("BARCODE_FILE")
            .filter(|v| *v != "null")
            .map(PathBuf::from);
        let values = inv.list("BARCODE", Vec::new(), |v| Ok(v.to_owned()))?;
        if file.is_some() && given(inv, "BARCODE") {
            return Err(Error::Usage(
                "ERROR: Option 'BARCODE_FILE' cannot be used in conjunction with option(s) BARCODE"
                    .to_owned(),
            ));
        }
        if file.is_none() && values.is_empty() {
            return Err(Error::Usage(
                "ERROR: Option 'BARCODE_FILE' is required unless any of [BARCODE] are specified."
                    .to_owned(),
            ));
        }
        let matching = MatchOptions {
            max_mismatches: int_or(inv, "MAX_MISMATCHES", 1)?,
            min_mismatch_delta: int_or(inv, "MIN_MISMATCH_DELTA", 1)?,
            max_no_calls: int_or(inv, "MAX_NO_CALLS", 2)?,
            min_base_quality: int_or(inv, "MINIMUM_BASE_QUALITY", 0)?,
            mode: inv
                .get("DISTANCE_MODE")
                .map_or(Ok(DistanceMode::Hamming), DistanceMode::parse)?,
        };
        let compress = inv.flag("COMPRESS_OUTPUTS", false)?;
        let num_processors = int_or(inv, "NUM_PROCESSORS", 1)?;
        // The subclass parses the structure with T and M as S (its error
        // names that text); the superclass parses it again as given.
        let skipped: String = rs_text
            .chars()
            .map(|c| if c == 'T' || c == 'M' { 'S' } else { c })
            .collect();
        let lengths = barcode_lengths(&ReadStructure::parse(&skipped)?);
        let mut messages = Vec::new();
        let mut barcodes = match &file {
            None => barcodes_from_values(&values, &lengths, &mut messages)?,
            Some(_) => Vec::new(),
        };
        let read_structure = ReadStructure::parse(rs_text)?;
        let mut super_messages = Vec::new();
        if let Some(path) = &file {
            barcodes = barcodes_from_file(path, &lengths, &mut super_messages)?;
            if barcodes.is_empty() {
                super_messages.push("No barcodes have been specified.".to_owned());
            }
        }
        if barcodes.is_empty() {
            messages.push("No barcodes have been specified.".to_owned());
        }
        messages.extend(super_messages);
        if !messages.is_empty() {
            return Err(Error::Usage(messages.join("\n")));
        }
        let output_dir = inv
            .get("OUTPUT_DIR")
            .filter(|v| *v != "null")
            .map_or_else(|| basecalls.clone(), PathBuf::from);
        Ok(Self {
            basecalls,
            lanes,
            read_structure,
            barcodes,
            metrics: inv.output.clone(),
            output_dir,
            matching,
            compress,
            num_processors,
        })
    }

    /// The pool size of `doWork`: 0 is the available cores, a negative
    /// value the cores less that many; `ThreadPoolExecutor`'s texts below 1.
    fn pool_size(&self) -> Result<usize> {
        pool_size_of(self.num_processors)
    }
}

/// `NUM_PROCESSORS` to thread pool size: 0 is the available cores, negative
/// is cores plus `num_processors`, below 1 gives `ThreadPoolExecutor`'s texts.
pub(crate) fn pool_size_of(num_processors: i32) -> Result<usize> {
    let cores = std::thread::available_parallelism().map_or(1, usize::from) as i64;
    let size = match num_processors {
        0 => cores,
        n if n < 0 => cores + i64::from(n),
        n => i64::from(n),
    };
    if size < 0 {
        return Err(named(
            "IllegalArgumentException: corePoolSize must be non-negative",
        ));
    }
    if size == 0 {
        return Err(named(
            "IllegalArgumentException: maximumPoolSize must be positive",
        ));
    }
    Ok(usize::try_from(size).unwrap_or(usize::MAX))
}

/// htsjdk `IOUtil.assertDirectoryIsWritable`.
pub(crate) fn assert_directory_is_writable(dir: &Path) -> Result<()> {
    use std::os::unix::ffi::OsStrExt;
    let message = if !dir.exists() {
        "Directory does not exist"
    } else if !dir.is_dir() {
        "Cannot write to directory because it is not a directory"
    } else {
        let text = std::ffi::CString::new(dir.as_os_str().as_bytes())
            .map_err(|e| Error::Usage(format!("OUTPUT_DIR={}: {e}", dir.display())))?;
        // SAFETY: `text` is a NUL-terminated path that outlives the call.
        if unsafe { libc::access(text.as_ptr(), libc::W_OK) } == 0 {
            return Ok(());
        }
        "Directory exists but is not writable"
    };
    let uri = crate::compare_metrics::JavaFile::new(&dir.to_string_lossy()).uri();
    Err(picard(format!("{message}: {uri}")))
}

/// The barcodes whose `barcodeToMetrics` key is not their
/// `BARCODE_WITHOUT_DELIMITER`: Picard's final merge throws a
/// `NullPointerException` on them after every barcode file is written
/// (a `BARCODE` longer than its B cycles, a `-` inside a barcode cell).
fn refuse_unmerged(barcodes: &[Barcode], lengths: &[usize]) -> Result<()> {
    let cycles: usize = lengths.iter().sum();
    for barcode in barcodes {
        if barcode.key == barcode.without_delimiter() {
            continue;
        }
        let why = if barcode.parts.iter().any(|p| p.contains('-')) {
            format!(
                "barcode {} holds a '-' inside a barcode column",
                barcode.display
            )
        } else {
            format!(
                "BARCODE {} is longer than its {cycles} barcode cycles",
                barcode.key
            )
        };
        return Err(named(format!(
            "NullPointerException: Cannot read field \"READS\" because \"metric\" is null: {why}"
        )));
    }
    Ok(())
}

/// A file barcode longer than its B read: Picard's lookup prefill throws
/// `ArrayIndexOutOfBoundsException` at startup (under HAMMING; refused here
/// in every mode).
fn refuse_long_segments(barcodes: &[Barcode], lengths: &[usize]) -> Result<()> {
    for barcode in barcodes {
        for (part, &length) in barcode.parts.iter().zip(lengths) {
            if part.len() > length {
                return Err(named(format!(
                    "ArrayIndexOutOfBoundsException: Index {length} out of bounds for length \
                     {length}: barcode {part} is longer than its {length} barcode cycles"
                )));
            }
        }
    }
    Ok(())
}

/// One lane as given: its factory and how many times Picard counts it.
struct Lane {
    factory: Factory,
    times: i64,
    tally: LowQualityTally,
}

/// One tile of one lane, and the file it writes.
struct Job {
    lane: usize,
    tile: i32,
    path: PathBuf,
}

/// What one tile gives: the counts per barcode (the order of
/// [`Options::barcodes`]), the no-match counts, and the staged file.
struct TileResult {
    counts: Vec<Counts>,
    no_match: Counts,
    file: AtomicFile,
}

/// Everything a tile worker reads.
struct Context<'a> {
    opts: &'a Options,
    matcher: &'a Matcher,
    indices: &'a [usize],
    slots: &'a HashMap<Vec<u8>, usize>,
}

/// `doWork` up to the metrics file: the tile files committed, or the
/// tiles that failed. A Java exception named by the readers keeps its
/// name without a second `bammetrics: ` before it.
pub fn collect(inv: &Invocation) -> Result<Outcome> {
    run(inv).map_err(|e| match e {
        Error::Metric(text) => Error::Metric(
            text.strip_prefix("bammetrics: ")
                .map_or_else(|| text.clone(), str::to_owned),
        ),
        other => other,
    })
}

fn run(inv: &Invocation) -> Result<Outcome> {
    let opts = Options::from_invocation(inv)?;
    let metrics = opts
        .metrics
        .clone()
        .ok_or_else(|| picard("Cannot check readability of null file."))?;
    crate::normalize_fasta::assert_writable(&metrics)?;
    assert_directory_is_writable(&opts.output_dir)?;
    let pool = opts.pool_size()?;
    let lengths = barcode_lengths(&opts.read_structure);
    let segments: Vec<Vec<Vec<u8>>> = opts
        .barcodes
        .iter()
        .map(|b| b.parts.iter().map(|p| p.as_bytes().to_vec()).collect())
        .collect();
    refuse_long_segments(&opts.barcodes, &lengths)?;
    let matcher = Matcher::new(&segments, &lengths, opts.matching)?;
    let types: &[DataType] = if opts.matching.min_base_quality > 0 {
        &[DataType::BaseCalls, DataType::PF, DataType::QualityScores]
    } else {
        &[DataType::BaseCalls, DataType::PF]
    };
    // A lane given twice reads its tiles once, counted for both places.
    let given = opts.lanes.len() as i64;
    let mut lanes: Vec<(i32, Lane)> = Vec::new();
    for (place, &lane) in opts.lanes.iter().enumerate() {
        let times = given - place as i64;
        if let Some((_, known)) = lanes.iter_mut().find(|(l, _)| *l == lane) {
            known.times += times;
            continue;
        }
        let factory = Factory::new(&opts.basecalls, None, lane, &opts.read_structure, types)?;
        lanes.push((
            lane,
            Lane {
                factory,
                times,
                tally: LowQualityTally::new(),
            },
        ));
    }
    refuse_unmerged(&opts.barcodes, &lengths)?;
    let mut jobs = Vec::new();
    for (index, (lane, entry)) in lanes.iter().enumerate() {
        for &tile in entry.factory.tiles() {
            if jobs.len() == MAX_TILES {
                return Err(named(format!("the lanes hold more than {MAX_TILES} tiles")));
            }
            let name = tile_file_name(*lane, tile, opts.compress);
            jobs.push(Job {
                lane: index,
                tile,
                path: opts.output_dir.join(name),
            });
        }
    }
    let targets = std::iter::once(metrics.as_path()).chain(jobs.iter().map(|j| j.path.as_path()));
    registry::check_writable(targets, &inv.inputs)?;
    AtomicFile::probe(&metrics).map_err(|source| Error::Output {
        path: metrics.clone(),
        source,
    })?;
    let indices = barcode_read_indices(&opts.read_structure);
    let slots: HashMap<Vec<u8>, usize> = opts
        .barcodes
        .iter()
        .enumerate()
        .map(|(i, b)| (b.key.as_bytes().to_vec(), i))
        .collect();
    let context = Context {
        opts: &opts,
        matcher: &matcher,
        indices: &indices,
        slots: &slots,
    };
    let placeholders: Vec<i32> = jobs.iter().map(|j| j.tile).collect();
    let results = run_tiles(&placeholders, pool, |i, _| {
        let job = &jobs[i];
        let lane = &lanes[job.lane].1;
        read_tile(&context, lane, job)
    });
    let mut failed = Vec::new();
    let mut done = Vec::with_capacity(results.len());
    for (job, result) in jobs.iter().zip(results) {
        match result {
            Ok(tile) => done.push((job, tile)),
            Err(e) => failed.push((job.tile, e)),
        }
    }
    if !failed.is_empty() {
        return Ok(Outcome::Failed(failed));
    }
    let mut low = [0u64; 2];
    for (_, lane) in &lanes {
        let counts = lane.tally.counts();
        let times = lane.times as u64;
        low[0] = low[0].wrapping_add(counts[0].wrapping_mul(times));
        low[1] = low[1].wrapping_add(counts[1].wrapping_mul(times));
    }
    let mut barcode_counts = vec![Counts::default(); opts.barcodes.len()];
    let mut no_match_counts = Counts::default();
    let mut staged = Vec::with_capacity(done.len());
    for (job, tile) in done {
        let times = lanes[job.lane].1.times;
        for (total, counts) in barcode_counts.iter_mut().zip(&tile.counts) {
            total.merge(counts, times);
        }
        no_match_counts.merge(&tile.no_match, times);
        staged.push(tile.file);
    }
    low_quality_check(low)?;
    crate::split_sam::commit_all(staged)?;
    let mut rows: Vec<Row> = opts
        .barcodes
        .iter()
        .zip(barcode_counts)
        .map(|(barcode, counts)| Row::new(barcode, counts))
        .collect();
    let no_match_parts: Vec<String> = lengths.iter().map(|&n| "N".repeat(n)).collect();
    let no_match_barcode = Barcode {
        display: join_parts(&no_match_parts, "-"),
        key: no_match_parts.concat(),
        parts: no_match_parts,
        name: None,
        library: None,
    };
    let mut no_match = Row::new(&no_match_barcode, no_match_counts);
    finalize_metrics(&mut rows, &mut no_match);
    rows.push(no_match);
    Ok(Outcome::Done(ToolOutput::file(MetricsOutput::from_rows(
        &rows, None,
    ))))
}

/// `PerTileBarcodeExtractor.run` on one tile: every cluster matched, one
/// line each into the tile's staged file.
fn read_tile(context: &Context, lane: &Lane, job: &Job) -> Result<TileResult> {
    let mut reader = lane.factory.open(job.tile, Some(&lane.tally))?;
    let file = AtomicFile::new(&job.path);
    let output = |source| Error::Output {
        path: job.path.clone(),
        source,
    };
    let handle = file.create().map_err(output)?;
    let mut counts = vec![Counts::default(); context.opts.barcodes.len()];
    let mut no_match = Counts::default();
    let mut lines = |out: &mut dyn Write| -> Result<()> {
        let mut line = Vec::new();
        let with_quals = context.opts.matching.min_base_quality > 0;
        while let Some(cluster) = reader.next_cluster()? {
            let reads: Vec<&[u8]> = context.indices.iter().map(|&i| cluster.read(i)).collect();
            let quals: Vec<&[u8]> = if with_quals {
                context
                    .indices
                    .iter()
                    .map(|&i| cluster.read_quals(i))
                    .collect()
            } else {
                Vec::new()
            };
            let found = context
                .matcher
                .find_best(&reads, with_quals.then_some(quals.as_slice()))?;
            tally(context, &found, cluster.pf, &mut counts, &mut no_match)?;
            line.clear();
            for read in &reads {
                line.extend_from_slice(read);
            }
            line.push(b'\t');
            line.push(if found.matched { b'Y' } else { b'N' });
            line.push(b'\t');
            line.extend_from_slice(&found.barcode);
            writeln!(
                line,
                "\t{}\t{}",
                found.mismatches, found.mismatches_to_second_best
            )
            .map_err(output)?;
            out.write_all(&line).map_err(output)?;
        }
        Ok(())
    };
    if context.opts.compress {
        let mut gz = GzipWriter::new(BufWriter::new(handle), GZIP_LEVEL).map_err(output)?;
        lines(&mut gz)?;
        gz.finish()
            .and_then(|mut inner| inner.flush())
            .map_err(output)?;
    } else {
        let mut plain = BufWriter::new(handle);
        lines(&mut plain)?;
        plain.flush().map_err(output)?;
    }
    Ok(TileResult {
        counts,
        no_match,
        file,
    })
}

/// `BarcodeExtractor.updateMetrics`.
fn tally(
    context: &Context,
    found: &BarcodeMatch,
    pf: bool,
    counts: &mut [Counts],
    no_match: &mut Counts,
) -> Result<()> {
    if !found.matched {
        no_match.reads += 1;
        no_match.pf_reads += i64::from(pf);
        return Ok(());
    }
    let slot = context.slots.get(&found.barcode).ok_or_else(|| {
        named(format!(
            "NullPointerException: no metric for the matched barcode {}",
            String::from_utf8_lossy(&found.barcode)
        ))
    })?;
    counts[*slot].add_match(found.mismatches, pf);
    Ok(())
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    match collect(inv)? {
        Outcome::Done(output) => Ok(output),
        Outcome::Failed(failed) => Err(tile_failure_with(&failed, ABANDONING)),
    }
}

/// The lines of a failed run: per tile Picard's `Error processing tile`
/// line and the cause, then the `Abandoning` line.
pub fn failure_lines(failed: &[(i32, Error)]) -> Vec<(bool, String)> {
    failure_lines_with(failed, ABANDONING)
}

/// The Picard face: the files, or Picard's ERROR lines and exit 4.
pub fn run_cli(args: &[String]) -> Result<u8> {
    Ok(status(&TOOL.parse(args)?)?.code)
}

/// The Picard face without printing: the files written, or the ERROR
/// lines through [`crate::log::note`] and exit 4 with no file.
fn status(inv: &Invocation) -> Result<Status> {
    for note in &inv.notes {
        crate::note!("bammetrics: {note}");
    }
    match collect(inv)? {
        Outcome::Done(output) => {
            registry::write_files(inv, &output)?;
            Ok(Status::done(output, None))
        }
        Outcome::Failed(failed) => {
            for (picard_line, text) in failure_lines(&failed) {
                if picard_line {
                    crate::note!("ERROR\t{CLASS}\t{text}");
                } else {
                    crate::note!("bammetrics: {text}");
                }
            }
            Ok(Status {
                code: 4,
                output: ToolOutput::NONE,
                stdout: None,
                usage: false,
            })
        }
    }
}

#[cfg(test)]
mod tests;
