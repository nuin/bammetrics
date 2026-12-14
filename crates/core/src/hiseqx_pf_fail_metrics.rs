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

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use crate::error::{Error, Result};
use crate::illumina::bcl::BclTile;
use crate::illumina::cbcl::{CbclInputs, CbclTileData, sort_cbcls};
use crate::illumina::eamss::eamss_in_place;
use crate::illumina::file_util::{
    DataType, Format, LaneFiles, Util, cbcl_files, file_to_tile, has_cbcls, lane_tile_pattern,
};
use crate::illumina::filter::read_filter;
use crate::illumina::locs::{Position, read_locs, read_positions};
use crate::illumina::read_structure::ReadStructure;
use crate::illumina::tile_order::sort_tiles;
use crate::illumina::{
    absolute, assert_readable, java_path, list_matching, multi_tile_refusal, named, picard,
};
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

/// What a tile's provider reads, made before any tile is read.
enum Provider {
    /// The BCL files of cycles 1 to 24, the positions file and the filter.
    Bcl {
        tile: i32,
        bcls: Vec<PathBuf>,
        positions: PathBuf,
        filter: PathBuf,
    },
    /// The tile's filter file; the CBCLs and `s.locs` are the lane's.
    Cbcl { tile: i32, filter: PathBuf },
}

/// The lane's shared CBCL inputs.
struct CbclLane {
    surfaces: BTreeMap<i32, std::collections::HashMap<i32, PathBuf>>,
    locs: Vec<Position>,
}

/// What every tile of the lane reads alike.
struct Lane<'a> {
    /// `BASECALLS_DIR` as `File.toString` prints it.
    basecalls: String,
    lane: i32,
    cbcl: Option<CbclLane>,
    lengths: &'a [u32],
    cycles: &'a [u32],
    prob: f64,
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
    let cycles = rs.output_cycles();
    let lengths = rs.output_lengths();
    let mut files = LaneFiles::scan(&opts.basecalls, opts.lane)?;
    let (formats, unmatched) = files.determine_formats(&TYPES)?;
    if !unmatched.is_empty() {
        let names: Vec<&str> = unmatched.iter().map(|t| t.name()).collect();
        return Err(picard(format!(
            "Could not find a format with available files for the following data types: {}",
            names.join(", ")
        )));
    }
    let chosen: Vec<Format> = formats.iter().map(|(f, _)| *f).collect();
    let mut tiles = files.actual_tiles(&chosen)?;
    if tiles.is_empty() {
        return Err(picard(format!(
            "No available tiles were found, make sure that {} has a lane {}",
            absolute(&opts.basecalls),
            opts.lane
        )));
    }
    sort_tiles(&mut tiles)?;
    for &format in &chosen {
        files.set_tiles_for_per_run_file(format, &tiles)?;
    }
    let summary = opts.path(SUMMARY_EXTENSION);
    let detail = opts.path(DETAIL_EXTENSION);
    let mut targets = vec![summary.as_path()];
    if opts.prob != 0.0 {
        targets.push(detail.as_path());
    }
    registry::check_writable(targets, &inv.inputs)?;
    let pool = opts.pool_size()?;
    let (providers, cbcl) = providers(&opts, &mut files, &chosen, &tiles, &cycles, &lengths)?;
    let lane = Lane {
        basecalls: java_path(&opts.basecalls),
        lane: opts.lane,
        cbcl,
        lengths: &lengths,
        cycles: &cycles,
        prob: opts.prob,
    };
    let results = run_tiles(&providers, &lane, pool);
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

/// `factory.makeDataProvider(tile)` for every tile, in tile order, on the
/// calling thread: the checks Picard's constructors make. A BCL tile's
/// files are opened, their headers read and closed again, so the open
/// files never number tiles times cycles.
fn providers(
    opts: &Options,
    files: &mut LaneFiles,
    chosen: &[Format],
    tiles: &[i32],
    cycles: &[u32],
    lengths: &[u32],
) -> Result<(Vec<Provider>, Option<CbclLane>)> {
    let paths = files.paths.clone();
    if has_cbcls(&paths.basecall_dir, opts.lane)? {
        let cbcls = cbcl_files(&paths.basecall_dir, opts.lane)?;
        if cbcls.is_empty() {
            return Err(picard("No CBCL files found."));
        }
        for file in &cbcls {
            assert_readable(file)?;
        }
        let locs_file = paths.intensity_dir.join("s.locs");
        assert_readable(&locs_file)?;
        let locs = read_locs(&locs_file)?;
        let pattern = lane_tile_pattern(".filter", opts.lane)?;
        let listed = list_matching(&paths.basecall_lane_dir, &pattern)?.unwrap_or_default();
        for file in &listed {
            assert_readable(file)?;
        }
        let mut filters = BTreeMap::new();
        for file in listed {
            let name = file.file_name().map(|n| n.to_string_lossy().into_owned());
            if let Some(tile) = name.as_deref().and_then(file_to_tile) {
                filters.insert(tile, file);
            }
        }
        let mut out = Vec::with_capacity(tiles.len());
        let mut surfaces = None;
        for &tile in tiles {
            let filter = filters
                .get(&tile)
                .cloned()
                .ok_or_else(|| picard(format!("Filter file for tile {tile} does not exist.")))?;
            if surfaces.is_none() {
                surfaces = Some(sort_cbcls(&cbcls)?);
            }
            out.push(Provider::Cbcl { tile, filter });
        }
        let lane = CbclLane {
            surfaces: surfaces.unwrap_or_default(),
            locs,
        };
        return Ok((out, Some(lane)));
    }
    if chosen.iter().any(|f| f.is_multi_tile()) {
        return Err(multi_tile_refusal(&paths.basecall_lane_dir));
    }
    let position_format = chosen
        .iter()
        .copied()
        .find(|f| matches!(f, Format::Locs | Format::Clocs | Format::Pos))
        .ok_or_else(|| named("no position format was chosen"))?;
    let mut out = Vec::with_capacity(tiles.len());
    for &tile in tiles {
        let bcls = match files.util(Format::Bcl)? {
            Util::PerTileCycle(util) => util.tile_files(tile, cycles)?,
            _ => return Err(named("the BaseCalls format is not per tile and cycle")),
        };
        drop(BclTile::open(&bcls, lengths)?);
        let positions = per_tile_file(files, position_format, tile)?;
        let filter = per_tile_file(files, Format::Filter, tile)?;
        out.push(Provider::Bcl {
            tile,
            bcls,
            positions,
            filter,
        });
    }
    Ok((out, None))
}

/// The tile's file of a per-tile format (`PerTileParser`'s constructor).
fn per_tile_file(files: &mut LaneFiles, format: Format, tile: i32) -> Result<PathBuf> {
    match files.util(format)? {
        Util::PerTile(util) => util.files().get(&tile).cloned().ok_or_else(|| {
            let held: Vec<String> = util.files().keys().map(i32::to_string).collect();
            named(format!(
                "NextTile ({tile}) is not contained by tilesToFiles ({})",
                held.join(",")
            ))
        }),
        _ => Err(named(format!("the {format:?} format is not per tile"))),
    }
}

/// Every tile on `pool` threads; the results in tile order.
fn run_tiles(providers: &[Provider], lane: &Lane<'_>, pool: usize) -> Vec<Result<TileResult>> {
    let slots: Vec<Mutex<Option<Result<TileResult>>>> =
        providers.iter().map(|_| Mutex::new(None)).collect();
    let next = AtomicUsize::new(0);
    let threads = pool.min(providers.len()).max(1);
    let work = || {
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            let Some(provider) = providers.get(i) else {
                break;
            };
            let result = read_tile(provider, lane);
            *slots[i].lock().unwrap_or_else(|e| e.into_inner()) = Some(result);
        }
    };
    if threads == 1 {
        work();
    } else {
        std::thread::scope(|scope| {
            for _ in 0..threads {
                scope.spawn(work);
            }
        });
    }
    slots
        .into_iter()
        .map(|slot| {
            slot.into_inner()
                .unwrap_or_else(|e| e.into_inner())
                .unwrap_or_else(|| Err(named("a tile was not read")))
        })
        .collect()
}

/// `PerTilePFMetricsExtractor.run` on one tile.
fn read_tile(provider: &Provider, lane: &Lane<'_>) -> Result<TileResult> {
    match provider {
        Provider::Bcl {
            tile,
            bcls,
            positions,
            filter,
        } => read_bcl_tile(*tile, bcls, positions, filter, lane),
        Provider::Cbcl { tile, filter } => {
            let cbcl = lane
                .cbcl
                .as_ref()
                .ok_or_else(|| named("a CBCL tile without its lane"))?;
            read_cbcl_tile(*tile, filter, cbcl, lane.cycles)
        }
    }
}

/// A BCL tile as `IlluminaDataProvider` pairs its parsers: the BCL files
/// (EAMSS on each read), then the positions, then the filter.
fn read_bcl_tile(
    tile: i32,
    bcls: &[PathBuf],
    positions: &Path,
    filter: &Path,
    lane: &Lane<'_>,
) -> Result<TileResult> {
    let lengths = lane.lengths;
    let first = lengths.first().copied().unwrap_or(0) as usize;
    let mut random = JavaRandom::new(i64::from(tile));
    let mut reader = BclTile::open(bcls, lengths)?;
    let mut chunk = reader.next_chunk()?;
    let xy = read_positions(positions)?;
    let pf = read_filter(filter)?;
    let short = |path: &Path, held: usize| {
        named(format!(
            "tile {tile}: {} holds {held} clusters, the BCL files more",
            absolute(path)
        ))
    };
    let mut counts = Counts::default();
    let mut details = Vec::new();
    let mut k = 0usize;
    while !chunk.is_empty() {
        for mut cluster in chunk {
            let mut start = 0;
            for &length in lengths {
                let end = start + length as usize;
                eamss_in_place(&cluster.bases[start..end], &mut cluster.quals[start..end]);
                start = end;
            }
            let position = xy.get(k).ok_or_else(|| short(positions, xy.len()))?;
            let passed = *pf.get(k).ok_or_else(|| short(filter, pf.len()))?;
            k += 1;
            counts.reads = counts.reads.wrapping_add(1);
            if passed {
                continue;
            }
            counts.pf_fail = counts.pf_fail.wrapping_add(1);
            let class = read_class(&cluster.bases[..first], &cluster.quals[..first]);
            if random.next_double() < lane.prob {
                details.push(DetailRow {
                    tile,
                    x: position.qseq_x(),
                    y: position.qseq_y(),
                    class,
                });
            }
            counts.add(class.reason);
        }
        chunk = reader.next_chunk()?;
    }
    let longer = if xy.len() > k {
        Some("PosParser")
    } else if pf.len() > k {
        Some("FilterParser")
    } else {
        None
    };
    if let Some(parser) = longer {
        return Err(picard(format!(
            "Unequal length Illumina files in {}, lane {}. Failing parser: \
             picard.illumina.parser.{parser}",
            lane.basecalls, lane.lane
        )));
    }
    Ok(TileResult { counts, details })
}

/// A CBCL tile: every cluster it yields passed the filter.
fn read_cbcl_tile(tile: i32, filter: &Path, lane: &CbclLane, cycles: &[u32]) -> Result<TileResult> {
    let inputs = CbclInputs {
        surfaces: &lane.surfaces,
        filter,
        locs: &lane.locs,
        output_cycles: cycles,
    };
    let mut data = CbclTileData::read(tile, &inputs)?;
    let mut counts = Counts::default();
    while data.next_cluster()?.is_some() {
        counts.reads = counts.reads.wrapping_add(1);
    }
    Ok(TileResult {
        counts,
        details: Vec::new(),
    })
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    match collect(inv)? {
        Outcome::Done(output) => Ok(output),
        Outcome::Failed(failed) => Err(tile_failure(&failed)),
    }
}

/// The error of a run whose tiles failed: the first tile's, named.
pub fn tile_failure(failed: &[(i32, Error)]) -> Error {
    let lines: Vec<String> = failed
        .iter()
        .map(|(tile, e)| format!("tile {tile}: {}", unprefixed(e)))
        .collect();
    named(format!("{ABANDONING} {}", lines.join("; ")))
}

fn unprefixed(e: &Error) -> String {
    let text = e.to_string();
    text.strip_prefix("bammetrics: ")
        .map_or_else(|| text.clone(), str::to_owned)
}

/// The lines of a failed run: per tile Picard's `Error processing tile`
/// line and the cause, then the `Abandoning` line.
pub fn failure_lines(failed: &[(i32, Error)]) -> Vec<(bool, String)> {
    let mut out = Vec::new();
    for (tile, e) in failed {
        out.push((true, format!("Error processing tile {tile}")));
        out.push((false, format!("tile {tile}: {}", unprefixed(e))));
    }
    out.push((true, ABANDONING.to_owned()));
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
            })
        }
    }
}

#[cfg(test)]
mod tests;
