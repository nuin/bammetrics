//! `MarkDuplicatesWithMateCigar`, mirroring Picard 3.5.0: one pass over a
//! coordinate-sorted input through the mate-CIGAR engine
//! ([`crate::mate_cigar::Marker`]), each record written in input order once
//! it has a result.
//!
//! Rules copied from Picard 3.5.0 and htsjdk 5.0.0:
//! * The inputs are opened as `MarkDuplicates` opens them (several merged,
//!   `ASSUME_SORT_ORDER` written into the first header); the header must
//!   then say `SO:coordinate`.
//! * `COMMENT` lines go before the new `@PG` lines. The `@PG` IDs no other
//!   `@PG` names in `PP` (the leaves) each get one new record, in Java
//!   `HashSet` order, its ID from `PROGRAM_RECORD_ID` made unique as
//!   htsjdk's `PgIdGenerator` does, with `VN`, `CL`, `PN` and `PP` the
//!   leaf. A header with no `@PG` gets none.
//! * A written record whose `PG` names a leaf gets the new ID; a record
//!   without `PG`, or whose `PG` is not a leaf, keeps it.
//! * Input duplicate flags are discarded; `DT` tags pass through.
//! * `OUTPUT` is SAM, BAM or CRAM by its name, through htsjdk's presorted
//!   writer; `METRICS_FILE` is written after it is closed.
//!
//! As a chain step the tool is a streaming [`Transform`]: held records
//! spill under the chain's temporary directory past `--sort-memory`.

#[cfg(test)]
mod tests;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use noodles::sam;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::Program;
use noodles::sam::header::record::value::map::program::tag;

use crate::bam_raw::{RawRecord, TagValue};
use crate::error::{Error, Result};
use crate::mark_duplicates::build::java_hash;
use crate::mark_duplicates::inputs::{self, HeaderTag, SortOrder, base36};
use crate::mark_duplicates::{Scoring, same_file};
use crate::mate_cigar::{BufferLimits, Counts, EngineOptions, Marker};
use crate::metric::{MetricsOutput, ToolOutput};
use crate::optical::{
    DEFAULT_MAX_DUPLICATE_SET_SIZE, DEFAULT_OPTICAL_DUPLICATE_DISTANCE, ReadNameParser,
};
use crate::record_edit::{self, Mode, Out, Restore, java_text};
use crate::registry::{Invocation, Opt, Tool};
use crate::spill::TempDir;
use crate::stage::{Counters, Frame, Products, Stage, Transform};

const NAME: &str = "MarkDuplicatesWithMateCigar";

/// The new `@PG` ID of each leaf `@PG` ID.
pub type Leaves = HashMap<Vec<u8>, Vec<u8>>;

/// The `@PG` record the run adds (`PROGRAM_RECORD_ID` not null).
#[derive(Clone, Debug)]
pub struct ProgramOptions {
    /// `PROGRAM_RECORD_ID` (default `MarkDuplicates`).
    pub id: String,
    /// `PROGRAM_GROUP_VERSION`; `None` for `bammetrics <version>`.
    pub version: Option<String>,
    /// `PROGRAM_GROUP_COMMAND_LINE`; `None` for the command line.
    pub command_line: Option<String>,
    /// `PROGRAM_GROUP_NAME` (default `MarkDuplicatesWithMateCigar`);
    /// `None` for `null`: no `PN`.
    pub name: Option<String>,
}

/// Every option, parsed.
#[derive(Clone, Debug)]
pub struct Options {
    pub inputs: Vec<PathBuf>,
    /// `OUTPUT`; empty in a chain.
    pub output: PathBuf,
    /// `METRICS_FILE`.
    pub metrics: PathBuf,
    pub engine: EngineOptions,
    /// `ASSUME_SORT_ORDER`, or `coordinate` for `ASSUME_SORTED=true`.
    pub assume_sort_order: Option<SortOrder>,
    /// `None` for `PROGRAM_RECORD_ID=null`: no `@PG`, no record edit.
    pub program: Option<ProgramOptions>,
    pub add_pg_tag_to_reads: bool,
    pub comments: Vec<String>,
    /// The file options of `OUTPUT`; `None` in a chain.
    pub write: Option<record_edit::Options>,
    pub tmp_dir: Option<PathBuf>,
    /// The `@PG CL` default: the command line as bammetrics read it.
    pub command: String,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, false)
    }

    /// The options of a chain step: no `OUTPUT` and no option of that
    /// file, one `INPUT` (the stream), and `METRICS_FILE` required.
    pub fn for_stage(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, true)
    }

    fn parse(inv: &Invocation, staged: bool) -> Result<Self> {
        let assume_sort_order = assume_order(inv)?;
        let scoring = scoring(inv)?;
        let (block_size, ram) = limits(inv, staged)?;
        let inputs: Vec<PathBuf> = inv.all("INPUT").iter().map(PathBuf::from).collect();
        let (output, metrics, write) = files(
            inv,
            staged,
            &inputs,
            NAME,
            "mark-duplicates-with-mate-cigar",
        )?;
        Ok(Self {
            inputs,
            output,
            metrics,
            engine: EngineOptions {
                minimum_distance: inv.parse("MINIMUM_DISTANCE", -1)?,
                skip_pairs_with_no_mate_cigar: inv.flag("SKIP_PAIRS_WITH_NO_MATE_CIGAR", true)?,
                remove_duplicates: inv.flag("REMOVE_DUPLICATES", false)?,
                scoring,
                read_name: ReadNameParser::new(inv.get("READ_NAME_REGEX"))?,
                optical_pixel_distance: inv.parse(
                    "OPTICAL_DUPLICATE_PIXEL_DISTANCE",
                    DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
                )?,
                max_optical_set_size: inv.parse(
                    "MAX_OPTICAL_DUPLICATE_SET_SIZE",
                    DEFAULT_MAX_DUPLICATE_SET_SIZE,
                )?,
                block_size,
                ram,
            },
            assume_sort_order,
            program: program(inv),
            add_pg_tag_to_reads: inv.flag("ADD_PG_TAG_TO_READS", true)?,
            comments: crate::registry::picard_list(Vec::new(), inv.all("COMMENT"), |c| {
                Ok(c.to_owned())
            })?,
            write,
            tmp_dir: inv.all("TMP_DIR").first().map(PathBuf::from),
            command: inv.command.clone(),
        })
    }
}

/// `ASSUME_SORT_ORDER`, or `coordinate` for `ASSUME_SORTED=true`; the two
/// together are refused (Picard's `mutex`).
pub(crate) fn assume_order(inv: &Invocation) -> Result<Option<SortOrder>> {
    if inv.get("ASSUME_SORTED").is_some() && inv.get("ASSUME_SORT_ORDER").is_some() {
        return Err(Error::Usage(
            "ASSUME_SORTED and ASSUME_SORT_ORDER cannot be used together".to_owned(),
        ));
    }
    match inv.get("ASSUME_SORT_ORDER") {
        None | Some("null") => Ok(inv
            .flag("ASSUME_SORTED", false)?
            .then_some(SortOrder::Coordinate)),
        Some(value) => SortOrder::parse(value).map(Some).ok_or_else(|| {
            Error::Usage(format!(
                "ASSUME_SORT_ORDER={value}: expected unsorted, queryname, coordinate, duplicate \
                 or unknown"
            ))
        }),
    }
}

/// `DUPLICATE_SCORING_STRATEGY`; `SUM_OF_BASE_QUALITIES` is refused with the
/// iterator's sentence.
fn scoring(inv: &Invocation) -> Result<Scoring> {
    match inv.get("DUPLICATE_SCORING_STRATEGY") {
        None | Some("TOTAL_MAPPED_REFERENCE_LENGTH") => Ok(Scoring::TotalMappedReferenceLength),
        Some("RANDOM") => Ok(Scoring::Random),
        Some("SUM_OF_BASE_QUALITIES") => Err(Error::Metric(
            "SUM_OF_BASE_QUALITIES not supported as this may cause inconsistencies across ends \
             in a pair.  Please use a different scoring strategy."
                .to_owned(),
        )),
        Some(value) => Err(Error::Usage(format!(
            "DUPLICATE_SCORING_STRATEGY={value}: expected SUM_OF_BASE_QUALITIES, \
             TOTAL_MAPPED_REFERENCE_LENGTH or RANDOM"
        ))),
    }
}

/// `BLOCK_SIZE` and what the buffer holds in memory: `MAX_RECORDS_IN_RAM`
/// records on its own, `--sort-memory` bytes in a chain (R1), where
/// `MAX_RECORDS_IN_RAM` is refused (D387). Below 0 either fails as
/// `DiskBackedQueue` fails on `min(BLOCK_SIZE, MAX_RECORDS_IN_RAM)`.
fn limits(inv: &Invocation, staged: bool) -> Result<(i32, BufferLimits)> {
    if staged && inv.get("MAX_RECORDS_IN_RAM").is_some() {
        return Err(Error::Usage(format!(
            "{NAME} in a chain: MAX_RECORDS_IN_RAM does not apply; the step holds \
             --sort-memory bytes of records before they spill"
        )));
    }
    let block_size: i32 = inv.parse("BLOCK_SIZE", 100_000)?;
    let records: i32 = inv.parse("MAX_RECORDS_IN_RAM", 500_000)?;
    let (Ok(_), Ok(records)) = (usize::try_from(block_size), usize::try_from(records)) else {
        return Err(Error::Metric(
            "maxRecordsInRamQueue must be >= 0".to_owned(),
        ));
    };
    let ram = if staged {
        BufferLimits {
            records: usize::MAX,
            bytes: Some(inv.sort_memory.unwrap_or(usize::MAX)),
        }
    } else {
        BufferLimits {
            records,
            bytes: None,
        }
    };
    Ok((block_size, ram))
}

/// `OUTPUT`, `METRICS_FILE` and the options of `OUTPUT` of `tool` (its
/// chain step `verb`). A chain step writes no BAM: the options of that file
/// are refused, so is a second `INPUT`, and `METRICS_FILE` is required.
pub(crate) fn files(
    inv: &Invocation,
    staged: bool,
    inputs: &[PathBuf],
    tool: &str,
    verb: &str,
) -> Result<(PathBuf, PathBuf, Option<record_edit::Options>)> {
    if staged {
        if let Some(name) = record_edit::WRITER_OPTIONS
            .iter()
            .find(|name| inv.get(name).is_some())
        {
            return Err(Error::Usage(format!(
                "{tool} in a chain: {name} belongs to the write step; this step hands its \
                 records to the next step"
            )));
        }
        if inputs.len() > 1 {
            return Err(Error::Usage(format!(
                "{tool} in a chain reads the chain's one source: a second INPUT is not merged"
            )));
        }
        let metrics = inv.output.clone().ok_or_else(|| {
            Error::Usage(format!(
                "the {verb} step needs --metrics-file FILE (Picard: METRICS_FILE), the \
                 duplication metrics"
            ))
        })?;
        return Ok((PathBuf::new(), metrics, None));
    }
    let output = inv
        .get("OUTPUT")
        .map(PathBuf::from)
        .ok_or_else(|| Error::Usage(format!("{tool}: OUTPUT is required")))?;
    let metrics = inv
        .output
        .clone()
        .ok_or_else(|| Error::Usage(format!("{tool}: METRICS_FILE is required")))?;
    let mut write = record_edit::Options::with_output(inv, output.clone())?;
    if let Some((first, rest)) = inputs.split_first() {
        write.input = first.clone();
        write.reads = rest.to_vec();
    }
    Ok((output, metrics, Some(write)))
}

/// The `@PG` options; `None` for `PROGRAM_RECORD_ID=null`.
fn program(inv: &Invocation) -> Option<ProgramOptions> {
    let text = |name: &str| inv.get(name).filter(|v| *v != "null").map(str::to_owned);
    match inv.get("PROGRAM_RECORD_ID") {
        Some("null") => None,
        id => Some(ProgramOptions {
            id: id.unwrap_or("MarkDuplicates").to_owned(),
            version: text("PROGRAM_GROUP_VERSION"),
            command_line: text("PROGRAM_GROUP_COMMAND_LINE"),
            name: match inv.get("PROGRAM_GROUP_NAME") {
                None => Some(NAME.to_owned()),
                Some("null") => None,
                Some(name) => Some(name.to_owned()),
            },
        }),
    }
}

/// The output header and the new `@PG` ID of each leaf: `COMMENT` lines,
/// then one `@PG` per leaf of the input's `@PG` chains in Java `HashSet`
/// order (`setPGIdsSeen`, `getChainedPgIds`). No `@PG` in, none out; none
/// either for `PROGRAM_RECORD_ID=null`.
pub fn output_header(input: &sam::Header, opts: &Options) -> Result<(sam::Header, Leaves)> {
    let mut out = with_comments(input, &opts.comments);
    let Some(program) = opts.program.as_ref() else {
        return Ok((out, Leaves::new()));
    };
    let programs = out.programs().as_ref();
    let previous: HashSet<Vec<u8>> = programs
        .values()
        .filter_map(|map| map.other_fields().get(&tag::PREVIOUS_PROGRAM_ID))
        .map(|id| id.to_vec())
        .collect();
    let leaves: Vec<Vec<u8>> = programs
        .keys()
        .map(|id| id.to_vec())
        .filter(|id| !previous.contains(id))
        .collect();
    let mut taken: HashSet<Vec<u8>> = programs.keys().map(|k| k.to_vec()).collect();
    let mut counter = taken.len() as i32;
    let wanted = java_text(&program.id);
    let mut next_id = || {
        if taken.insert(wanted.clone()) {
            counter += 1;
            return wanted.clone();
        }
        loop {
            let candidate = java_text(&format!("{}.{}", program.id, base36(counter)));
            counter += 1;
            if taken.insert(candidate.clone()) {
                return candidate;
            }
        }
    };
    let version = program
        .version
        .clone()
        .unwrap_or_else(|| format!("bammetrics {}", env!("CARGO_PKG_VERSION")));
    let command_line = program
        .command_line
        .clone()
        .unwrap_or_else(|| opts.command.clone());
    let hashes: Vec<i32> = leaves.iter().map(|id| java_hash(id)).collect();
    let mut chained = Leaves::new();
    for i in crate::java::hash_map_order_by_hash(&hashes) {
        let leaf = &leaves[i];
        let id = next_id();
        let mut map = Map::<Program>::default();
        let fields = map.other_fields_mut();
        fields.insert(tag::VERSION, java_text(&version).into());
        fields.insert(tag::COMMAND_LINE, java_text(&command_line).into());
        if let Some(name) = program.name.as_deref() {
            fields.insert(tag::NAME, java_text(name).into());
        }
        fields.insert(tag::PREVIOUS_PROGRAM_ID, leaf.clone().into());
        out.programs_mut().as_mut().insert(id.clone().into(), map);
        chained.insert(leaf.clone(), id);
    }
    Ok((out, chained))
}

/// `input` with a `@CO` line per `COMMENT` value (`addComment`, which
/// drops a leading `@CO` and tab).
pub(crate) fn with_comments(input: &sam::Header, comments: &[String]) -> sam::Header {
    let mut out = input.clone();
    for comment in comments {
        let text = comment.strip_prefix("@CO\t").unwrap_or(comment);
        out.comments_mut().push(java_text(text).into());
    }
    out
}

/// `updateProgramRecord` on a record as htsjdk holds it after an eager
/// decode: the tags in htsjdk's order ([`crate::bam_raw::Tags`]), and a
/// `PG` that names a leaf set to the new ID. A record without `PG`, or with
/// another, keeps its value. Pass no leaves for `ADD_PG_TAG_TO_READS=false`
/// or `PROGRAM_RECORD_ID=null`.
pub fn retag(record: &mut RawRecord, leaves: &Leaves) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    let new = match tags.get(*b"PG") {
        None => None,
        Some(_) if leaves.is_empty() => None,
        Some(TagValue::String(old)) => leaves.get(old).cloned(),
        Some(_) => {
            return Err(Error::Metric("Value for tag PG is not a String".to_owned()));
        }
    };
    if let Some(id) = new {
        tags.set(*b"PG", TagValue::String(id));
    }
    record.set_tags(&tags).map_err(Error::Record)
}

/// The `SO:coordinate` check of `doWork`, on the header with
/// `ASSUME_SORT_ORDER` applied.
pub(crate) fn check_coordinate(header: &sam::Header) -> Result<()> {
    if SortOrder::of(header) == SortOrder::Coordinate {
        return Ok(());
    }
    Err(Error::Metric(
        "This program requires inputs in coordinate SortOrder".to_owned(),
    ))
}

/// The duplication metrics of a finished run (`finalizeAndWriteMetrics`).
fn metrics(counts: Counts) -> MetricsOutput {
    crate::mark_duplicates::write::finalize_metrics(
        counts.rows,
        &counts.library_ids,
        &counts.optical_by_library,
        &counts.sets,
    )
}

pub const TOOL: Tool = Tool {
    name: NAME,
    summary: "one row per library (DuplicationMetrics) plus the set_size histograms; OUTPUT \
              gets every record in input order with the duplicate flag set or cleared, each \
              end decided at its own 5' position with the mate's from MC; METRICS_FILE the \
              metrics.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "A coordinate-sorted SAM, BAM or CRAM to read; repeat to merge several.",
        )
        .repeated()
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The BAM to write, SAM text for a name ending in .sam, or a CRAM (with \
             REFERENCE_SEQUENCE) for one ending in .cram: every record, duplicates flagged \
             (0x400).",
        )
        .written()
        .required(),
        Opt::output(&["METRICS_FILE", "M"])
            .with_help("The duplication metrics file.")
            .required(),
        Opt::int(
            &["MINIMUM_DISTANCE"],
            "Bases past a 5' position before its ends are decided; -1 (default) takes twice \
             the first mapped read's length, at least 100.",
        ),
        Opt::bool(
            &["SKIP_PAIRS_WITH_NO_MATE_CIGAR"],
            "Pass a record with a mapped mate and no MC through unmarked (default true); false \
             fails on it.",
        ),
        Opt::int(
            &["BLOCK_SIZE"],
            "Held records per spill file (default 100000).",
        ),
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Held records in memory before they spill to TMP_DIR (default 500000).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the spilled held records (default: the system temporary directory).",
        )
        .repeated(),
        Opt::bool(
            &["REMOVE_DUPLICATES"],
            "Leave duplicates out of OUTPUT instead of flagging them (default false).",
        ),
        Opt::bool(
            &["ASSUME_SORTED", "AS"],
            "true reads the input as coordinate sorted whatever its header says (default false).",
        ),
        Opt::text(
            &["ASSUME_SORT_ORDER", "ASO"],
            "Read the input in this order whatever its header says; only coordinate runs.",
        ),
        Opt::text(
            &["DUPLICATE_SCORING_STRATEGY", "DS"],
            "TOTAL_MAPPED_REFERENCE_LENGTH (default) or RANDOM; SUM_OF_BASE_QUALITIES is \
             refused.",
        ),
        Opt::text(
            &["PROGRAM_RECORD_ID", "PG"],
            "ID of the @PG records added (default MarkDuplicates); null adds none.",
        ),
        Opt::text(
            &["PROGRAM_GROUP_VERSION", "PG_VERSION"],
            "VN of the @PG records (default: the bammetrics version).",
        ),
        Opt::text(
            &["PROGRAM_GROUP_COMMAND_LINE", "PG_COMMAND"],
            "CL of the @PG records (default: the command line).",
        ),
        Opt::text(
            &["PROGRAM_GROUP_NAME", "PG_NAME"],
            "PN of the @PG records (default MarkDuplicatesWithMateCigar).",
        ),
        Opt::bool(
            &["ADD_PG_TAG_TO_READS"],
            "Set a record's PG to the new @PG ID when it names the end of a @PG chain \
             (default true).",
        ),
        Opt::text(&["COMMENT", "CO"], "A @CO line for the OUTPUT header.").repeated(),
        Opt::text(
            &["READ_NAME_REGEX"],
            "Regex with tile, x and y groups; null for no optical duplicates (default: \
             5- and 7-field Illumina names). Rust regex syntax: no look-around, no \\Q...\\E.",
        ),
        Opt::int(
            &["OPTICAL_DUPLICATE_PIXEL_DISTANCE"],
            "Largest pixel distance of optical duplicates (default 100).",
        ),
        Opt::int(
            &["MAX_OPTICAL_DUPLICATE_SET_SIZE"],
            "Larger duplicate sets are not checked for optical duplicates (default 300000).",
        ),
        record_edit::COMPRESSION_OPTION,
        record_edit::INDEX_OPTION,
        record_edit::MD5_OPTION,
        crate::registry::REFERENCE_OPTION,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    run(&opts, inv).map(ToolOutput::from)
}

/// Refuse a `METRICS_FILE` that is an input, the reference or `OUTPUT`
/// (or one of its companions), and one in a directory that cannot be
/// written, before anything is read.
pub(crate) fn check_metrics(
    inputs: &[PathBuf],
    metrics: &Path,
    write: &record_edit::Options,
) -> Result<()> {
    let read = inputs
        .iter()
        .chain(&write.reference)
        .filter(|p| !p.starts_with("/dev"));
    if let Some(input) = read.into_iter().find(|p| same_file(p, metrics)) {
        return Err(Error::Usage(format!(
            "METRICS_FILE={}: it is the input {}; writing it would destroy it",
            metrics.display(),
            input.display()
        )));
    }
    if let Some(file) = write.written().iter().find(|p| same_file(p, metrics)) {
        return Err(Error::Usage(format!(
            "METRICS_FILE={}: OUTPUT writes {} there; one file cannot hold both",
            metrics.display(),
            file.display()
        )));
    }
    crate::cleanup::AtomicFile::probe(metrics).map_err(|source| Error::Output {
        path: metrics.to_path_buf(),
        source,
    })
}

/// The tool on its own: write `OUTPUT` (and its index and MD5 when asked)
/// and return the metrics file for `METRICS_FILE`. Every file is written
/// under a temporary name and renamed at the end, so a failed run leaves
/// none.
pub fn run(opts: &Options, inv: &Invocation) -> Result<MetricsOutput> {
    let write = opts
        .write
        .as_ref()
        .ok_or_else(|| Error::Usage(format!("{NAME}: OUTPUT is required")))?;
    record_edit::check_output(write)?;
    check_metrics(&opts.inputs, &opts.metrics, write)?;
    let temp = TempDir::new(opts.tmp_dir.as_deref(), "mark-duplicates-with-mate-cigar");
    let reference = write.reference.as_deref();
    inputs::open(
        &opts.inputs,
        reference,
        inv.threads,
        write.stringency,
        opts.assume_sort_order,
        |mut stream| {
            check_coordinate(&stream.header)?;
            let (header, leaves) = output_header(&stream.header, opts)?;
            let header = record_edit::with_version(header, true);
            let mut out = Out::create(write, &header)?;
            let mut restore = Restore::new(stream.cram, Mode::Rewrite, reference, &stream.header)?;
            let mut marker = Marker::new(&stream.header, opts.engine.clone(), &temp)?;
            let references = header.reference_sequences().len();
            let leaves = if opts.add_pg_tag_to_reads {
                leaves
            } else {
                Leaves::new()
            };
            let mut ready = Vec::new();
            let written = |ready: &mut Vec<RawRecord>, out: &mut Out| -> Result<()> {
                for mut record in ready.drain(..) {
                    record_edit::check_reference_ids(&record, references)?;
                    retag(&mut record, &leaves)?;
                    out.write(&mut record, Mode::Rewrite)?;
                }
                Ok(())
            };
            let mut record = RawRecord::default();
            while stream.next(&mut record)? {
                restore.apply(&mut record)?;
                marker.push(std::mem::take(&mut record), &mut ready)?;
                written(&mut ready, &mut out)?;
            }
            marker.finish(&mut ready)?;
            written(&mut ready, &mut out)?;
            out.finish(&header, write)?;
            Ok(metrics(marker.counts()))
        },
    )
}

/// A usage error for the options a chain step cannot take: the file
/// options of the BAM belong to `write`, `--metrics-file` is required, and
/// the marking options are checked as the tool checks them.
pub fn check_stage(inv: &Invocation) -> Result<()> {
    Options::for_stage(inv).map(|_| ())
}

/// `MarkDuplicatesWithMateCigar` as a step of a chain: a streaming
/// [`Transform`] on the stream at its position, which must be coordinate
/// sorted. Held records spill to `temp` past the chain's `--sort-memory`.
/// `METRICS_FILE` gets the metrics.
pub fn stage<'t>(inv: &Invocation, frame: &Frame, temp: &'t TempDir) -> Result<Stage<'t>> {
    let opts = Options::for_stage(inv)?;
    let mut input = frame.header.clone();
    if let Some(order) = opts.assume_sort_order {
        inputs::set_header_tag(&mut input, HeaderTag::SortOrder, order.name());
    }
    check_coordinate(&input)?;
    let (header, leaves) = output_header(&input, &opts)?;
    Ok(Stage::Transform(Box::new(Marking {
        marker: Marker::new(&input, opts.engine.clone(), temp)?,
        restore: Restore::new(frame.cram, Mode::Chain, inv.reference(), &frame.header)?,
        header: record_edit::with_version(header, true),
        leaves: if opts.add_pg_tag_to_reads {
            leaves
        } else {
            Leaves::new()
        },
        references: frame.header.reference_sequences().len(),
        counters: Counters::default(),
        ready: Vec::new(),
    })))
}

/// The transform of [`stage`].
struct Marking<'t> {
    marker: Marker<'t>,
    restore: Restore,
    header: sam::Header,
    leaves: Leaves,
    references: usize,
    counters: Counters,
    ready: Vec<RawRecord>,
}

impl Marking<'_> {
    fn emit(&mut self, batch: &mut Vec<RawRecord>) -> Result<()> {
        for mut record in self.ready.drain(..) {
            record_edit::check_reference_ids(&record, self.references)?;
            let flags = record.flags();
            retag(&mut record, &self.leaves)?;
            record.set_codec_bin();
            self.counters.records_out += 1;
            if flags & 0x400 != 0 {
                self.counters.changed += 1;
            }
            batch.push(record);
        }
        Ok(())
    }
}

impl Transform for Marking<'_> {
    fn header(&self, _up: &sam::Header) -> Result<sam::Header> {
        Ok(self.header.clone())
    }

    fn apply(&mut self, batch: &mut Vec<RawRecord>) -> Result<()> {
        for mut record in std::mem::take(batch) {
            self.counters.records_in += 1;
            self.restore.apply(&mut record)?;
            self.marker.push(record, &mut self.ready)?;
        }
        self.emit(batch)
    }

    fn finish(&mut self, out: &mut Vec<RawRecord>) -> Result<()> {
        self.marker.finish(&mut self.ready)?;
        self.emit(out)
    }

    fn counters(&self) -> Counters {
        self.counters
    }

    fn products(&mut self) -> Result<Products> {
        let spilled = self.marker.spilled();
        let counts = self.marker.take_counts();
        let mut notes = Vec::new();
        if spilled > 0 {
            notes.push(format!(
                "spilled {spilled} held record{} to the temporary directory",
                if spilled == 1 { "" } else { "s" }
            ));
        }
        Ok(Products {
            output: metrics(counts).into(),
            notes,
            ..Products::default()
        })
    }
}
