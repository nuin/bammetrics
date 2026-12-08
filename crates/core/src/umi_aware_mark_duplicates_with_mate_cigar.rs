//! `UmiAwareMarkDuplicatesWithMateCigar`, mirroring Picard 3.5.0: the
//! tool is `SimpleMarkDuplicatesWithMateCigar` with each duplicate set cut
//! into UMI families (`UmiAwareDuplicateSetIterator`), each family flagged
//! and walked as a set of its own ([`crate::umi_graph`]).
//!
//! Rules copied from Picard 3.5.0:
//! * `UMI_METRICS_FILE` is required and checked for writing first
//!   (`assertFileIsWritable`), then every check of the Simple tool runs.
//! * `METRICS_FILE` gets the duplication metrics, then `UMI_METRICS_FILE`
//!   the `UmiMetrics` rows with the same header lines; both are written
//!   after `OUTPUT` is closed, and a failed run leaves none of the three.
//! * The `MarkDuplicatesWithMateCigar` options (`MINIMUM_DISTANCE`,
//!   `BLOCK_SIZE`, `SKIP_PAIRS_WITH_NO_MATE_CIGAR`) and `ASSIGNED_UMI_TAG`
//!   are unknown, as Picard says `Unrecognized option`.
//!
//! As a chain step the tool is a barrier that holds the stream in both
//! sorts, as `simple-mark-duplicates-with-mate-cigar` does; the step
//! needs `--metrics-file` and `--umi-metrics-file`.

use std::path::PathBuf;

use noodles::sam;

use crate::error::{Error, Result};
use crate::mark_duplicates::same_file;
use crate::metric::{MetricsOutput, ToolOutput};
use crate::record_edit;
use crate::registry::{Invocation, Opt, Tool};
use crate::simple_mark_duplicates_with_mate_cigar::{
    self as simple, Member, Split, run_with, stage_with,
};
use crate::spill::TempDir;
use crate::stage::{Frame, Stage};
use crate::umi_graph::{UmiOptions, UmiSplit};

const NAME: &str = "UmiAwareMarkDuplicatesWithMateCigar";
const VERB: &str = "umi-aware-mark-duplicates-with-mate-cigar";
const UMI_METRICS: &str = "UMI_METRICS_FILE";

/// Every option, parsed.
#[derive(Clone, Debug)]
pub struct Options {
    /// The options of the Simple tool this one extends.
    pub simple: simple::Options,
    pub umi: UmiOptions,
    /// `UMI_METRICS_FILE`.
    pub umi_metrics: PathBuf,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, false)
    }

    /// The options of a chain step: Simple's step options plus
    /// `UMI_METRICS_FILE`, which the step needs as the tool does.
    pub fn for_stage(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, true)
    }

    fn parse(inv: &Invocation, staged: bool) -> Result<Self> {
        let max_edit_distance = max_edit_distance(inv)?;
        let umi_metrics = inv.get(UMI_METRICS).map(PathBuf::from).ok_or_else(|| {
            Error::Usage(if staged {
                format!(
                    "the {VERB} step needs --umi-metrics-file FILE (Picard: UMI_METRICS_FILE), \
                     the UMI metrics"
                )
            } else {
                format!("Option '{UMI_METRICS}' is required.")
            })
        })?;
        let text = |name: &str, default: Option<&str>| match inv.get(name) {
            Some("null") => None,
            Some(value) => Some(value.to_owned()),
            None => default.map(str::to_owned),
        };
        let umi = UmiOptions {
            tag: text("UMI_TAG_NAME", Some("RX")),
            max_edit_distance,
            allow_missing: inv.flag("ALLOW_MISSING_UMIS", false)?,
            duplex: inv.flag("DUPLEX_UMI", false)?,
            molecular_identifier: text("MOLECULAR_IDENTIFIER_TAG", None),
        };
        let simple = simple::Options::parse(inv, staged, NAME, VERB)?;
        if same_file(&umi_metrics, &simple.metrics) {
            return Err(Error::Usage(format!(
                "UMI_METRICS_FILE={}: METRICS_FILE writes there too; one file cannot hold both",
                umi_metrics.display()
            )));
        }
        Ok(Self {
            simple,
            umi,
            umi_metrics,
        })
    }
}

/// `MAX_EDIT_DISTANCE_TO_JOIN`: a Java `int`, default 1.
fn max_edit_distance(inv: &Invocation) -> Result<i32> {
    const NAME: &str = "MAX_EDIT_DISTANCE_TO_JOIN";
    let Some(text) = inv.get(NAME) else {
        return Ok(1);
    };
    if text == "null" {
        return Err(Error::Usage(format!(
            "{NAME}=null: an int option cannot be null"
        )));
    }
    crate::java::parse_integer(text, 32)
        .ok()
        .and_then(|value| i32::try_from(value).ok())
        .ok_or_else(|| {
            Error::Usage(format!(
                "{NAME}={text}: Problem constructing Integer from the string '{text}'."
            ))
        })
}

/// `IOUtil.assertFileIsWritable(UMI_METRICS_FILE)`, the first check of
/// `doWork`; a file an input or `OUTPUT` names is refused too.
fn check_umi_metrics(opts: &Options) -> Result<()> {
    let path = opts.umi_metrics.as_path();
    let write = opts.simple.write.as_ref();
    let read = opts
        .simple
        .inputs
        .iter()
        .chain(write.and_then(|w| w.reference.as_ref()))
        .filter(|p| !p.starts_with("/dev"));
    if let Some(input) = read.into_iter().find(|p| same_file(p, path)) {
        return Err(Error::Usage(format!(
            "UMI_METRICS_FILE={}: it is the input {}; writing it would destroy it",
            path.display(),
            input.display()
        )));
    }
    if let Some(file) = write
        .map(record_edit::Options::written)
        .unwrap_or_default()
        .iter()
        .find(|p| same_file(p, path))
    {
        return Err(Error::Usage(format!(
            "UMI_METRICS_FILE={}: OUTPUT writes {} there; one file cannot hold both",
            path.display(),
            file.display()
        )));
    }
    crate::cleanup::AtomicFile::probe(path).map_err(|source| Error::Output {
        path: path.to_path_buf(),
        source,
    })
}

pub const TOOL: Tool = Tool {
    name: NAME,
    summary: "one row per library (DuplicationMetrics) plus the set_size histograms, and one \
              UmiMetrics row per library in UMI_METRICS_FILE; OUTPUT gets every record in \
              coordinate order with the duplicate flag of its UMI family (each duplicate set of \
              SimpleMarkDuplicatesWithMateCigar cut where UMIs are more than \
              MAX_EDIT_DISTANCE_TO_JOIN apart); METRICS_FILE the metrics.",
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
        Opt::path(
            &["UMI_METRICS_FILE", "UMI_METRICS"],
            "The UmiMetrics file: one row per library.",
        )
        .written()
        .required(),
        Opt::int(
            &["MAX_EDIT_DISTANCE_TO_JOIN"],
            "Largest Hamming distance between two UMIs of one family (default 1); below 0 joins \
             only equal UMIs.",
        ),
        Opt::text(
            &["UMI_TAG_NAME"],
            "The tag that holds each record's UMI (default RX).",
        ),
        Opt::bool(
            &["ALLOW_MISSING_UMIS"],
            "A record without the UMI tag reads as an empty UMI, and an empty UMI tag is \
             removed from its record (default false: such a record fails).",
        ),
        Opt::text(
            &["MOLECULAR_IDENTIFIER_TAG"],
            "The tag that gets contig:position/UMI of each record's family (default: none).",
        ),
        Opt::bool(
            &["DUPLEX_UMI"],
            "UMIs are X-Y pairs: a bottom-strand read's UMI reads as Y-X, and the molecular \
             identifier ends /A or /B by strand (default false).",
        ),
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Records each of the two sorts holds in memory before it spills to TMP_DIR \
             (default 500000).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the spilled sort runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::bool(
            &["REMOVE_DUPLICATES"],
            "Leave records flagged as duplicates out of OUTPUT (default false).",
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
            "SUM_OF_BASE_QUALITIES (default), TOTAL_MAPPED_REFERENCE_LENGTH or RANDOM.",
        ),
        Opt::text(
            &["PROGRAM_RECORD_ID", "PG"],
            "Any value but null (default MarkDuplicates) removes every record's PG tag; no @PG \
             line is added either way.",
        ),
        Opt::ignored(
            &["PROGRAM_GROUP_VERSION", "PG_VERSION"],
            "no @PG line is added",
        ),
        Opt::ignored(
            &["PROGRAM_GROUP_COMMAND_LINE", "PG_COMMAND"],
            "no @PG line is added",
        ),
        Opt::ignored(
            &["PROGRAM_GROUP_NAME", "PG_NAME"],
            "no @PG line is added (default UmiAwareMarkDuplicatesWithMateCigar)",
        ),
        Opt::ignored_bool(&["ADD_PG_TAG_TO_READS"], "only MarkDuplicates reads it"),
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
        Opt::ignored(&["TAGGING_POLICY"], "only MarkDuplicates reads it"),
        Opt::ignored_bool(&["CLEAR_DT"], "only MarkDuplicates reads it"),
        Opt::ignored_bool(
            &["TAG_DUPLICATE_SET_MEMBERS"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(
            &["REMOVE_SEQUENCING_DUPLICATES"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored(&["BARCODE_TAG"], "only MarkDuplicates reads it"),
        Opt::ignored(&["READ_ONE_BARCODE_TAG"], "only MarkDuplicates reads it"),
        Opt::ignored(&["READ_TWO_BARCODE_TAG"], "only MarkDuplicates reads it"),
        Opt::ignored_int(
            &["MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP", "MAX_SEQS"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_int(
            &["MAX_FILE_HANDLES_FOR_READ_ENDS_MAP", "MAX_FILE_HANDLES"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_float(
            &["SORTING_COLLECTION_SIZE_RATIO"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(&["FLOW_MODE"], "only MarkDuplicates reads it"),
        Opt::ignored(&["FLOW_DUP_STRATEGY"], "only MarkDuplicates reads it"),
        Opt::ignored_int(
            &["FLOW_EFFECTIVE_QUALITY_THRESHOLD"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(&["FLOW_Q_IS_KNOWN_END"], "only MarkDuplicates reads it"),
        Opt::ignored_int(&["FLOW_SKIP_FIRST_N_FLOWS"], "only MarkDuplicates reads it"),
        Opt::ignored_int(
            &["FLOW_UNPAIRED_END_UNCERTAINTY"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_int(
            &["FLOW_UNPAIRED_START_UNCERTAINTY"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(
            &["FLOW_USE_END_IN_UNPAIRED_READS"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(
            &["FLOW_USE_UNPAIRED_CLIPPED_END"],
            "only MarkDuplicates reads it",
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
    run(&opts, inv)
}

/// The tool on its own: `OUTPUT` written, then the duplication metrics
/// for `METRICS_FILE` and the UMI metrics for `UMI_METRICS_FILE`.
pub fn run(opts: &Options, inv: &Invocation) -> Result<ToolOutput> {
    check_umi_metrics(opts)?;
    let mut split = UmiSplit::new(opts.umi.clone());
    let duplication = run_with(&opts.simple, inv, &mut split)?;
    Ok(output(duplication, opts.umi_metrics.clone(), split))
}

/// The duplication metrics as the main file, the UMI metrics after it.
fn output(duplication: MetricsOutput, umi_metrics: PathBuf, split: UmiSplit) -> ToolOutput {
    ToolOutput {
        main: Some(duplication),
        extra: vec![(umi_metrics, split.metrics())],
        status: 0,
    }
}

/// A usage error for the options a chain step cannot take: Simple's, and
/// `--umi-metrics-file` is required.
pub fn check_stage(inv: &Invocation) -> Result<()> {
    Options::for_stage(inv).map(|_| ())
}

/// The UMI hook with the path its metrics go to, for the barrier's
/// `finish`.
struct Hook {
    split: UmiSplit,
    path: PathBuf,
}

impl Split for Hook {
    fn start(&mut self, header: &sam::Header) -> Result<()> {
        self.split.start(header)
    }

    fn split(&mut self, set: Vec<Member>) -> Result<Vec<Vec<Member>>> {
        self.split.split(set)
    }

    fn reflag(&self) -> bool {
        self.split.reflag()
    }
}

/// `UmiAwareMarkDuplicatesWithMateCigar` as a step of a chain: the Simple
/// barrier with the UMI hook. `METRICS_FILE` gets the duplication metrics,
/// `UMI_METRICS_FILE` the UMI metrics.
pub fn stage<'t>(inv: &Invocation, frame: &Frame, temp: &'t TempDir) -> Result<Stage<'t>> {
    let opts = Options::for_stage(inv)?;
    let hook = Hook {
        split: UmiSplit::new(opts.umi.clone()),
        path: opts.umi_metrics.clone(),
    };
    stage_with(inv, frame, temp, opts.simple, hook, |hook, metrics| {
        output(metrics, hook.path, hook.split)
    })
}
