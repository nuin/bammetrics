//! `CollectHiSeqXPfFailMetrics`, mirroring Picard 3.5.0
//! (`picard.illumina.quality.CollectHiSeqXPfFailMetrics`).
//!
//! The lane's clusters come from the run folder as
//! `IlluminaDataProviderFactory` reads them for the read structure `24T`
//! and the data types BaseCalls, PF, QualityScores and Position. Picard
//! builds that read structure in a field initializer, before the options
//! are parsed, so `N_CYCLES` is only validated. Every cluster that failed
//! the filter is classified from read 0: `NUM_N` counts `.` bases (the
//! decoders write `N`, so it is 0 and `MISALIGNED` is never reached),
//! `NUM_Q_GT_TWO` the qualities above 2 after the BCL quality floor and
//! EAMSS. Read length L: at most 1 N and at most L/3 good qualities is
//! `EMPTY`, at least L/2 is `POLYCLONAL`, anything else `UNKNOWN`.
//!
//! BCL folders: per tile the BCL files of cycles 1 to 24, the `.filter`
//! file and the positions (`.locs`, a run-level `s.locs`, `.clocs` or
//! `_pos.txt`). CBCL folders: Picard's `NewIlluminaDataProvider`, which
//! keeps only clusters that passed the filter, so `PF_FAIL_*` are 0.
//!
//! `OUTPUT.pffail_summary_metrics` holds the `All` row, then one row per
//! tile in `TILE_NUMBER_COMPARATOR` order. With `PROB_EXPLICIT_READS`
//! above 0, `OUTPUT.pffail_detailed_metrics` holds one row per sampled
//! PF-fail cluster, tiles in the same order, clusters in file order.
//!
//! Like Picard, every tile's provider is made before any tile is read: a
//! failure there (missing or short BCL files, no CBCL, an unreadable
//! `s.locs`) ends the run with exit 1. A tile that fails while it is read
//! ends it with exit 4, Picard's ERROR line, and no file.
//!
//! Departures (KNOWN_DIFFERENCES.md): Picard samples the detailed rows with
//! an unseeded `java.util.Random` per tile; here each tile's
//! `java.util.Random` is seeded with the tile number, one draw per PF-fail
//! cluster as in Picard, so `PROB_EXPLICIT_READS` 0 and 1 give Picard's
//! files and a value between gives a subset of the rows of 1. No log
//! lines but the exit-4 ERROR line. Picard pairs a BCL tile's parsers in an
//! identity-hash order; here BCL, then positions, then filter, which names
//! the parser of `Unequal length Illumina files`. Multi-tile (NextSeq)
//! folders are refused.

use std::path::PathBuf;
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::illumina::file_util::DataType;
use crate::illumina::provider::{Factory, TileSource, run_tiles};
use crate::illumina::read_structure::ReadStructure;
use crate::illumina::{java_path, named};
use crate::java_random::JavaRandom;
use crate::metric::{MetricRow, MetricsOutput, RowSource, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Status, Tool};

pub const SUMMARY_EXTENSION: &str = ".pffail_summary_metrics";
pub const DETAIL_EXTENSION: &str = ".pffail_detailed_metrics";
/// Picard's class name, the column of its log lines.
const CLASS: &str = "CollectHiSeqXPfFailMetrics";
/// `new ReadStructure(N_CYCLES + "T")` with the field's default.
const READ_STRUCTURE: &str = "24T";
const TYPES: [DataType; 4] = [
    DataType::BaseCalls,
    DataType::PF,
    DataType::QualityScores,
    DataType::Position,
];
/// Picard's ERROR line before exit 4.
pub const ABANDONING: &str =
    "Abandoning metrics calculation because one or more PerTilePFMetricsExtractors failed.";

pub const TOOL: Tool = Tool {
    name: "CollectHiSeqXPfFailMetrics",
    summary: "classifies the clusters of one lane of an Illumina BaseCalls directory that \
              failed the filter (read 0 of 24T: EMPTY, POLYCLONAL, MISALIGNED, UNKNOWN) and \
              writes OUTPUT.pffail_summary_metrics (the All row, then one row per tile) and, \
              with PROB_EXPLICIT_READS above 0, OUTPUT.pffail_detailed_metrics (one row per \
              sampled cluster); returns each file with its rows. A tile that fails while it \
              is read gives exit 4 and no file.",
    options: &[
        Opt::path(
            &["BASECALLS_DIR", "B"],
            "The BaseCalls directory of the run folder (Data/Intensities/BaseCalls).",
        )
        .required(),
        Opt::output(&["OUTPUT", "O"])
            .with_help(
                "The basename of the files: OUTPUT.pffail_summary_metrics and \
                 OUTPUT.pffail_detailed_metrics.",
            )
            .required(),
        Opt::int(&["LANE", "L"], "The lane to read.").required(),
        Opt::float(
            &["PROB_EXPLICIT_READS", "P"],
            "The fraction of PF-failing clusters written to OUTPUT.pffail_detailed_metrics \
             (default 0: no such file; 1: every one). Each tile draws from a java.util.Random \
             seeded with the tile number.",
        ),
        Opt::int(
            &["NUM_PROCESSORS", "NP"],
            "Tiles read at once (default 1; 0 the available cores, below 0 the cores less \
             that many). The rows do not depend on it.",
        ),
        Opt::int(
            &["N_CYCLES"],
            "Validated only (at least 0, default 24): Picard reads 24 cycles whatever it is.",
        ),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: Some(status),
};

/// `ReadClassifier.PfFailReason`, in enum order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reason {
    Empty,
    Polyclonal,
    Misaligned,
    Unknown,
}

impl Reason {
    pub fn name(self) -> &'static str {
        match self {
            Reason::Empty => "EMPTY",
            Reason::Polyclonal => "POLYCLONAL",
            Reason::Misaligned => "MISALIGNED",
            Reason::Unknown => "UNKNOWN",
        }
    }
}

/// `ReadClassifier`: the counts and the class of one read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadClass {
    pub num_n: i32,
    pub num_q_gt_two: i32,
    pub reason: Reason,
}

/// `new ReadClassifier(read)`, with Java `int` arithmetic on the length.
pub fn read_class(bases: &[u8], quals: &[u8]) -> ReadClass {
    let length = bases.len() as i32;
    let num_n = bases.iter().filter(|&&b| b == b'.').count() as i32;
    let num_q_gt_two = quals.iter().filter(|&&q| (q as i8) > 2).count() as i32;
    let reason = if num_n >= length - 1 {
        Reason::Misaligned
    } else if num_n <= 1 {
        if num_q_gt_two <= length / 3 {
            Reason::Empty
        } else if num_q_gt_two >= length / 2 {
            Reason::Polyclonal
        } else {
            Reason::Unknown
        }
    } else {
        Reason::Unknown
    };
    ReadClass {
        num_n,
        num_q_gt_two,
        reason,
    }
}

/// The class of one read.
pub fn classify(bases: &[u8], quals: &[u8]) -> Reason {
    read_class(bases, quals).reason
}

/// The counts of `PFFailSummaryMetric`, Java `int`s.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub reads: i32,
    pub pf_fail: i32,
    pub empty: i32,
    pub polyclonal: i32,
    pub misaligned: i32,
    pub unknown: i32,
}

impl Counts {
    /// `PFFailSummaryMetric.merge`.
    fn merge(&mut self, other: &Counts) {
        self.reads = self.reads.wrapping_add(other.reads);
        self.pf_fail = self.pf_fail.wrapping_add(other.pf_fail);
        self.empty = self.empty.wrapping_add(other.empty);
        self.misaligned = self.misaligned.wrapping_add(other.misaligned);
        self.polyclonal = self.polyclonal.wrapping_add(other.polyclonal);
        self.unknown = self.unknown.wrapping_add(other.unknown);
    }

    fn add(&mut self, reason: Reason) {
        let slot = match reason {
            Reason::Empty => &mut self.empty,
            Reason::Polyclonal => &mut self.polyclonal,
            Reason::Misaligned => &mut self.misaligned,
            Reason::Unknown => &mut self.unknown,
        };
        *slot = slot.wrapping_add(1);
    }
}

/// One row of `PFFailSummaryMetric`: `TILE` is text (`All` or a number).
#[derive(Clone, Debug, PartialEq)]
pub struct SummaryRow {
    pub tile: String,
    pub counts: Counts,
}

impl SummaryRow {
    /// `calculateDerivedFields`: each count over `READS`, 0 without reads.
    fn pct(&self, count: i32) -> f64 {
        if self.counts.reads == 0 {
            0.0
        } else {
            f64::from(count) / f64::from(self.counts.reads)
        }
    }
}

impl MetricRow for SummaryRow {
    const CLASS: &'static str =
        "picard.illumina.quality.CollectHiSeqXPfFailMetrics$PFFailSummaryMetric";
    const COLUMNS: &'static [&'static str] = &[
        "TILE",
        "READS",
        "PF_FAIL_READS",
        "PCT_PF_FAIL_READS",
        "PF_FAIL_EMPTY",
        "PCT_PF_FAIL_EMPTY",
        "PF_FAIL_POLYCLONAL",
        "PCT_PF_FAIL_POLYCLONAL",
        "PF_FAIL_MISALIGNED",
        "PCT_PF_FAIL_MISALIGNED",
        "PF_FAIL_UNKNOWN",
        "PCT_PF_FAIL_UNKNOWN",
    ];

    fn values(&self) -> Vec<Value> {
        let c = &self.counts;
        vec![
            Value::Str(self.tile.clone()),
            Value::Int(i64::from(c.reads)),
            Value::Int(i64::from(c.pf_fail)),
            Value::Float(self.pct(c.pf_fail)),
            Value::Int(i64::from(c.empty)),
            Value::Float(self.pct(c.empty)),
            Value::Int(i64::from(c.polyclonal)),
            Value::Float(self.pct(c.polyclonal)),
            Value::Int(i64::from(c.misaligned)),
            Value::Float(self.pct(c.misaligned)),
            Value::Int(i64::from(c.unknown)),
            Value::Float(self.pct(c.unknown)),
        ]
    }
}

/// One row of `PFFailDetailedMetric`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DetailRow {
    pub tile: i32,
    pub x: i32,
    pub y: i32,
    pub class: ReadClass,
}

impl MetricRow for DetailRow {
    const CLASS: &'static str =
        "picard.illumina.quality.CollectHiSeqXPfFailMetrics$PFFailDetailedMetric";
    const COLUMNS: &'static [&'static str] =
        &["TILE", "X", "Y", "NUM_N", "NUM_Q_GT_TWO", "CLASSIFICATION"];

    fn values(&self) -> Vec<Value> {
        vec![
            Value::Int(i64::from(self.tile)),
            Value::Int(i64::from(self.x)),
            Value::Int(i64::from(self.y)),
            Value::Int(i64::from(self.class.num_n)),
            Value::Int(i64::from(self.class.num_q_gt_two)),
            Value::Str(self.class.reason.name().to_owned()),
        ]
    }
}

/// The detailed rows, tile by tile, made into values as they are written.
#[derive(Debug, Default)]
struct Details(Vec<Vec<DetailRow>>);

impl RowSource for Details {
    fn len(&self) -> usize {
        self.0.iter().map(Vec::len).sum()
    }

    fn each(&self, row: &mut dyn FnMut(&[Value]) -> std::io::Result<()>) -> std::io::Result<()> {
        for rows in &self.0 {
            for detail in rows {
                row(&detail.values())?;
            }
        }
        Ok(())
    }
}

/// The options as Picard parses and validates them.
#[derive(Clone, Debug)]
pub struct Options {
    pub basecalls: PathBuf,
    pub output: PathBuf,
    pub lane: i32,
    pub prob: f64,
    pub num_processors: i32,
}

fn int(name: &str, text: &str) -> Result<i32> {
    crate::java::parse_integer(text, 32)
        .map(|v| v as i32)
        .map_err(|_| Error::Usage(format!("{name}={text}: not an integer")))
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let basecalls = inv
            .get("BASECALLS_DIR")
            .filter(|v| *v != "null")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("BASECALLS_DIR is required".to_owned()))?;
        let output = inv
            .output
            .clone()
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
        let lane = inv
            .get("LANE")
            .filter(|v| *v != "null")
            .ok_or_else(|| Error::Usage("LANE is required".to_owned()))
            .and_then(|v| int("LANE", v))?;
        let prob = match inv.get("PROB_EXPLICIT_READS") {
            None => 0.0,
            Some(text) => crate::java::parse_double(text)
                .map_err(|_| Error::Usage(format!("PROB_EXPLICIT_READS={text}: not a number")))?,
        };
        let num_processors = inv
            .get("NUM_PROCESSORS")
            .map_or(Ok(1), |v| int("NUM_PROCESSORS", v))?;
        let n_cycles = inv.get("N_CYCLES").map_or(Ok(24), |v| int("N_CYCLES", v))?;
        let mut errors = Vec::new();
        if n_cycles < 0 {
            errors.push("Number of Cycles to look at must be greater than 0");
        }
        if prob > 1.0 || prob < 0.0 {
            errors.push(
                "PROB_EXPLICIT_READS must be a probability, i.e., 0 <= PROB_EXPLICIT_READS <= 1",
            );
        }
        if !errors.is_empty() {
            return Err(Error::Usage(errors.join("\n")));
        }
        Ok(Self {
            basecalls,
            output,
            lane,
            prob,
            num_processors,
        })
    }

    /// `new File(OUTPUT + extension)`.
    pub fn path(&self, extension: &str) -> PathBuf {
        PathBuf::from(format!("{}{extension}", java_path(&self.output)))
    }

    /// The pool size of `doWork`: 0 is the available cores, a negative
    /// value the cores less that many.
    fn pool_size(&self) -> Result<usize> {
        let cores = std::thread::available_parallelism().map_or(1, usize::from) as i64;
        let size = match self.num_processors {
            0 => cores,
            n if n < 0 => cores + i64::from(n),
            n => i64::from(n),
        };
        if size <= 0 {
            return Err(named(format!(
                "NUM_PROCESSORS={} gives a pool of {size} threads; at least 1 is needed",
                self.num_processors
            )));
        }
        Ok(usize::try_from(size).unwrap_or(usize::MAX))
    }
}

/// The run up to the files: the rows, or the tiles that failed.
#[derive(Debug)]
pub enum Outcome {
    Done(ToolOutput),
    /// Each failed tile with its error, in tile order (exit 4).
    Failed(Vec<(i32, Error)>),
}

/// What one tile gives.
struct TileResult {
    counts: Counts,
    details: Vec<DetailRow>,
}

/// `doWork` without writing: the factory, every tile's provider, then the
/// tiles on `NUM_PROCESSORS` threads.
pub fn collect(inv: &Invocation) -> Result<Outcome> {
    let opts = Options::from_invocation(inv)?;
    let rs = ReadStructure::parse(READ_STRUCTURE)?;
    let factory = Factory::new(&opts.basecalls, None, opts.lane, &rs, &TYPES)?;
    let tiles = factory.tiles().to_vec();
    let summary = opts.path(SUMMARY_EXTENSION);
    let detail = opts.path(DETAIL_EXTENSION);
    let mut targets = vec![summary.as_path()];
    if opts.prob != 0.0 {
        targets.push(detail.as_path());
    }
    registry::check_writable(targets, &inv.inputs)?;
    let pool = opts.pool_size()?;
    let sources = tiles
        .iter()
        .map(|&tile| factory.prepare(tile))
        .collect::<Result<Vec<_>>>()?;
    let results = run_tiles(&tiles, pool, |i, _| {
        read_tile(&factory, &sources[i], opts.prob)
    });
    let mut failed = Vec::new();
    let mut per_tile = Vec::with_capacity(results.len());
    for (&tile, result) in tiles.iter().zip(results) {
        match result {
            Ok(done) => per_tile.push((tile, done)),
            Err(e) => failed.push((tile, e)),
        }
    }
    if !failed.is_empty() {
        return Ok(Outcome::Failed(failed));
    }
    let mut all = Counts::default();
    for (_, done) in &per_tile {
        all.merge(&done.counts);
    }
    let mut rows = vec![SummaryRow {
        tile: "All".to_owned(),
        counts: all,
    }];
    let mut details = Vec::with_capacity(per_tile.len());
    for (tile, done) in per_tile {
        rows.push(SummaryRow {
            tile: tile.to_string(),
            counts: done.counts,
        });
        details.push(done.details);
    }
    let mut extra = Vec::with_capacity(2);
    if opts.prob > 0.0 {
        let output = MetricsOutput {
            source: Some(Arc::new(Details(details))),
            ..MetricsOutput::from_rows::<DetailRow>(&[], None)
        };
        extra.push((detail, output));
    }
    extra.push((summary, MetricsOutput::from_rows(&rows, None)));
    Ok(Outcome::Done(ToolOutput {
        main: None,
        extra,
        status: 0,
    }))
}

/// `PerTilePFMetricsExtractor.run` on one tile: every cluster that failed
/// the filter classified from read 0 (CBCL clusters all passed).
fn read_tile(factory: &Factory, source: &TileSource, prob: f64) -> Result<TileResult> {
    let tile = source.tile();
    let mut random = JavaRandom::new(i64::from(tile));
    let mut reader = source.open(factory, None)?;
    let mut counts = Counts::default();
    let mut details = Vec::new();
    while let Some(cluster) = reader.next_cluster()? {
        counts.reads = counts.reads.wrapping_add(1);
        if cluster.pf {
            continue;
        }
        counts.pf_fail = counts.pf_fail.wrapping_add(1);
        let class = read_class(cluster.read(0), cluster.read_quals(0));
        if random.next_double() < prob {
            details.push(DetailRow {
                tile,
                x: cluster.qseq_x(),
                y: cluster.qseq_y(),
                class,
            });
        }
        counts.add(class.reason);
    }
    Ok(TileResult { counts, details })
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    match collect(inv)? {
        Outcome::Done(output) => Ok(output),
        Outcome::Failed(failed) => Err(tile_failure(&failed)),
    }
}

/// The error of a run whose tiles failed: the first tile's, named.
pub fn tile_failure(failed: &[(i32, Error)]) -> Error {
    tile_failure_with(failed, ABANDONING)
}

/// [`tile_failure`] with a tool's own `Abandoning` line.
pub(crate) fn tile_failure_with(failed: &[(i32, Error)], abandoning: &str) -> Error {
    let lines: Vec<String> = failed
        .iter()
        .map(|(tile, e)| format!("tile {tile}: {}", unprefixed(e)))
        .collect();
    named(format!("{abandoning} {}", lines.join("; ")))
}

fn unprefixed(e: &Error) -> String {
    let text = e.to_string();
    text.strip_prefix("bammetrics: ")
        .map_or_else(|| text.clone(), str::to_owned)
}

/// The lines of a failed run: per tile Picard's `Error processing tile`
/// line and the cause, then the `Abandoning` line.
pub fn failure_lines(failed: &[(i32, Error)]) -> Vec<(bool, String)> {
    failure_lines_with(failed, ABANDONING)
}

/// [`failure_lines`] with a tool's own `Abandoning` line.
pub(crate) fn failure_lines_with(failed: &[(i32, Error)], abandoning: &str) -> Vec<(bool, String)> {
    let mut out = Vec::new();
    for (tile, e) in failed {
        out.push((true, format!("Error processing tile {tile}")));
        out.push((false, format!("tile {tile}: {}", unprefixed(e))));
    }
    out.push((true, abandoning.to_owned()));
    out
}

/// The Picard face: the files, or Picard's ERROR line and exit 4.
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
