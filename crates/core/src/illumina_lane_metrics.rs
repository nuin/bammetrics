//! `CollectIlluminaLaneMetrics`, mirroring Picard 3.5.0
//! (`picard.illumina.CollectIlluminaLaneMetrics` and its
//! `IlluminaLaneMetricsCollector`).
//!
//! The run's `InterOp/TileMetricsOut.bin` files (the top-level one, then
//! `InterOp/C<c>.1/` from the last cycle down) give one cluster density, one
//! cluster count and, for a version 2 file, the phasing and prephasing of
//! each template read per tile. A version 3 file holds one cluster record
//! per tile and the header density; its phasing is the slope of a float
//! linear fit over the `EmpiricalPhasingMetricsOut.bin` files of the read's
//! cycles. Two files are written into `OUTPUT_DIRECTORY`:
//! `<OUTPUT_PREFIX>.illumina_lane_metrics<FILE_EXTENSION>` (one row per lane
//! above 0, the clusters over the tile area) and
//! `<OUTPUT_PREFIX>.illumina_phasing_metrics<FILE_EXTENSION>` (per lane the
//! median phasing and prephasing of the first and second template read;
//! times 100 for a version 2 file). Picard adds no dot before the
//! extension: `EXT=txt` gives `p.illumina_lane_metricstxt`.
//!
//! Orders follow Picard's maps: the last record of a lane, tile and code
//! wins (`HashMap` of `IlluminaLaneTileCode`), tiles go in the
//! `groupingBy` order of their `"lane:tile"` keys, lanes in the
//! `groupingBy` order of their numbers. Densities, counts, medians and the
//! fit are Java `float` arithmetic, widened to `double` where Java widens.
//!
//! Departures (KNOWN_DIFFERENCES.md): no log lines; both files are made
//! before either is written, so a failure leaves neither (Picard writes the
//! lane file first); a Java runtime exception (a version 3 tile without
//! phasing, a third template read) is a `bammetrics: ` sentence.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::illumina::read_structure::{Kind, ReadStructure};
use crate::illumina::run_info::read_structure_from_run_info;
use crate::illumina::tile_metrics::{
    PhasingRecord, TileRecord, Version, find_tile_metrics_files, group_by_location, latest_records,
    phasing_files, read_empirical_phasing, read_tile_metrics,
};
use crate::illumina::{absolute, named, picard};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;

pub const LANE_EXTENSION: &str = "illumina_lane_metrics";
pub const PHASING_EXTENSION: &str = "illumina_phasing_metrics";

pub const TOOL: Tool = Tool {
    name: "CollectIlluminaLaneMetrics",
    summary: "reads the InterOp tile metrics of an Illumina run folder and writes \
              OUTPUT_PREFIX.illumina_lane_metrics (one row per lane: CLUSTER_DENSITY, LANE) and \
              OUTPUT_PREFIX.illumina_phasing_metrics (per lane and template read: LANE, \
              TYPE_NAME, PHASING_APPLIED, PREPHASING_APPLIED) into OUTPUT_DIRECTORY; returns each \
              file with its rows.",
    options: &[
        Opt::path(
            &["RUN_DIRECTORY"],
            "The Illumina run folder: its InterOp directory and, without READ_STRUCTURE, its \
             RunInfo.xml.",
        )
        .required(),
        Opt::path(
            &["OUTPUT_DIRECTORY"],
            "The directory the two files are written into.",
        )
        .required()
        .written(),
        Opt::text(
            &["OUTPUT_PREFIX", "O"],
            "The start of both file names: PREFIX.illumina_lane_metrics and \
             PREFIX.illumina_phasing_metrics.",
        )
        .required(),
        Opt::text(
            &["READ_STRUCTURE", "RS"],
            "The read structure (76T8B76T); without it the Read elements of RUN_DIRECTORY/\
             RunInfo.xml.",
        ),
        Opt::text(
            &["FILE_EXTENSION", "EXT"],
            "Text added to both file names as given, with no dot before it (default none).",
        ),
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default) fails on a version 2 tile without phasing records for a template \
             read; LENIENT or SILENT takes 0 for both values.",
        ),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["OUTPUT"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// One row of `picard.illumina.IlluminaLaneMetrics`.
#[derive(Clone, Debug, PartialEq)]
pub struct LaneRow {
    pub cluster_density: f64,
    pub lane: i64,
}

impl MetricRow for LaneRow {
    const CLASS: &'static str = "picard.illumina.IlluminaLaneMetrics";
    const COLUMNS: &'static [&'static str] = &["CLUSTER_DENSITY", "LANE"];

    fn values(&self) -> Vec<Value> {
        vec![Value::Float(self.cluster_density), Value::Int(self.lane)]
    }
}

/// One row of `picard.illumina.IlluminaPhasingMetrics`.
#[derive(Clone, Debug, PartialEq)]
pub struct PhasingRow {
    pub lane: i64,
    pub type_name: &'static str,
    pub phasing: f64,
    pub prephasing: f64,
}

impl MetricRow for PhasingRow {
    const CLASS: &'static str = "picard.illumina.IlluminaPhasingMetrics";
    const COLUMNS: &'static [&'static str] =
        &["LANE", "TYPE_NAME", "PHASING_APPLIED", "PREPHASING_APPLIED"];

    fn values(&self) -> Vec<Value> {
        vec![
            Value::Int(self.lane),
            Value::Str(self.type_name.to_owned()),
            Value::Float(self.phasing),
            Value::Float(self.prephasing),
        ]
    }
}

/// `TileTemplateRead`, in enum order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum TemplateRead {
    First,
    Second,
}

impl TemplateRead {
    pub fn name(self) -> &'static str {
        match self {
            TemplateRead::First => "FIRST",
            TemplateRead::Second => "SECOND",
        }
    }
}

/// `Tile`: a lane, a tile, its density and cluster count, and one phasing
/// and prephasing value per template read.
#[derive(Clone, Debug, PartialEq)]
pub struct Tile {
    pub lane: i32,
    pub tile: i32,
    pub density: f32,
    pub clusters: f32,
    pub phasing: Vec<(TemplateRead, f32, f32)>,
}

impl Tile {
    /// The `Tile` constructor: `ensureSoleTilePhasingValuesPerRead`.
    fn new(
        lane: i32,
        tile: i32,
        density: f32,
        clusters: f32,
        values: Vec<(TemplateRead, f32, f32)>,
    ) -> Result<Self> {
        for read in [TemplateRead::First, TemplateRead::Second] {
            if values.iter().filter(|(r, _, _)| *r == read).count() > 1 {
                return Err(named(format!(
                    "tile {lane}:{tile} has more than one {} template read; Picard reads at \
                     most two template reads",
                    read.name()
                )));
            }
        }
        let mut phasing = values;
        phasing.sort_by_key(|(read, _, _)| *read);
        Ok(Self {
            lane,
            tile,
            density,
            clusters,
            phasing,
        })
    }
}

/// Every option the tool takes.
#[derive(Clone, Debug)]
pub struct Options {
    pub run: PathBuf,
    pub output_dir: PathBuf,
    pub prefix: String,
    pub read_structure: Option<String>,
    pub extension: String,
    pub stringency: Stringency,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let required = |name: &str| {
            inv.get(name)
                .filter(|v| *v != "null")
                .map(str::to_owned)
                .ok_or_else(|| Error::Usage(format!("{name} is required")))
        };
        let optional = |name: &str| inv.get(name).filter(|v| *v != "null").map(str::to_owned);
        Ok(Self {
            run: PathBuf::from(required("RUN_DIRECTORY")?),
            output_dir: PathBuf::from(required("OUTPUT_DIRECTORY")?),
            prefix: required("OUTPUT_PREFIX")?,
            read_structure: optional("READ_STRUCTURE"),
            extension: optional("FILE_EXTENSION").unwrap_or_default(),
            stringency: inv.stringency()?,
        })
    }

    /// `new File(OUTPUT_DIRECTORY, String.format("%s.%s", prefix, ext +
    /// FILE_EXTENSION))`.
    pub fn file(&self, extension: &str) -> PathBuf {
        self.output_dir
            .join(format!("{}.{extension}{}", self.prefix, self.extension))
    }
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let read_structure = match &opts.read_structure {
        Some(text) => ReadStructure::parse(text).map_err(|e| Error::Usage(e.to_string()))?,
        None => {
            let path = PathBuf::from(format!("{}/RunInfo.xml", opts.run.to_string_lossy()));
            read_structure_from_run_info(&path)?
        }
    };
    let (lanes, phasing) = collect(&opts.run, &read_structure, opts.stringency)?;
    Ok(ToolOutput {
        main: None,
        extra: vec![
            (
                opts.file(LANE_EXTENSION),
                MetricsOutput::from_rows(&lanes, None),
            ),
            (
                opts.file(PHASING_EXTENSION),
                MetricsOutput::from_rows(&phasing, None),
            ),
        ],
        status: 0,
    })
}

/// `collectLaneMetrics` up to the rows: both files' rows, lanes in Picard's
/// order.
pub fn collect(
    run: &Path,
    rs: &ReadStructure,
    stringency: Stringency,
) -> Result<(Vec<LaneRow>, Vec<PhasingRow>)> {
    let files = find_tile_metrics_files(run, rs.total_cycles())?;
    let version = check_versions(&files)?;
    let tiles = match version {
        Version::V3 { .. } => {
            let phasing = v3_phasing(run, rs)?;
            v3_tiles(&files, &phasing)?
        }
        Version::V2 => v2_tiles(&files[0], rs, stringency)?,
    };
    let lanes = group_by_lane(tiles)?;
    let lane_rows = lanes
        .iter()
        .map(|(lane, tiles)| LaneRow {
            cluster_density: lane_density(tiles),
            lane: i64::from(*lane),
        })
        .collect();
    let mut phasing_rows = Vec::new();
    for (lane, tiles) in &lanes {
        phasing_rows.extend(lane_phasing(
            i64::from(*lane),
            tiles,
            version == Version::V2,
        ));
    }
    Ok((lane_rows, phasing_rows))
}

/// `determineTileMetricsVersion`: the version of the first file, every
/// file opened in turn (so a bad header fails where Picard's reader
/// constructor fails), stopping at the first file of another version.
fn check_versions(files: &[PathBuf]) -> Result<Version> {
    let (first, _) = read_tile_metrics(&files[0])?;
    for file in files {
        let (version, _) = read_tile_metrics(file)?;
        if version.number() != first.number() {
            return Err(picard(format!(
                "Not all tile metrics files match expected version: {}",
                first.number()
            )));
        }
    }
    Ok(first)
}

/// Integer keys in `Collectors.groupingBy` order (`computeIfAbsent`: a new
/// key goes to the head of its bin).
fn grouping_order(keys: &[i32]) -> Result<Vec<usize>> {
    crate::java::compute_if_absent_order(keys)
        .ok_or_else(|| named("the keys fill one hash bin past Java's list limit"))
}

/// `parseTileMetrics`: one tile per `"lane:tile"` location of the first
/// file, with codes 100 (density) and 102 (clusters) and the phasing codes
/// of each template read.
fn v2_tiles(file: &Path, rs: &ReadStructure, stringency: Stringency) -> Result<Vec<Tile>> {
    let (_, records) = read_tile_metrics(file)?;
    let latest = latest_records(&records)?;
    let mut tiles = Vec::new();
    for (location, group) in group_by_location(&latest)? {
        let mut codes: Vec<i32> = Vec::new();
        let mut values: HashMap<u16, f32> = HashMap::new();
        for record in &group {
            if values.insert(record.code, record.value).is_none() {
                codes.push(i32::from(record.code));
            }
        }
        let value = |code: u16| values.get(&code).copied();
        let (Some(density), Some(clusters)) = (value(100), value(102)) else {
            let order = grouping_order(&codes)?;
            let shown: Vec<String> = order.iter().map(|&i| codes[i].to_string()).collect();
            return Err(picard(format!(
                "Expected to find cluster and density record codes (102 and 100) in records read \
                 for tile location {location} (lane:tile), but found only [{}].",
                shown.join(", ")
            )));
        };
        let first = &group[0];
        let mut phasing = Vec::new();
        let mut read = TemplateRead::First;
        for (index, &(_, kind)) in rs.descriptors.iter().enumerate() {
            if kind != Kind::Template {
                continue;
            }
            let phasing_code = 200 + 2 * index;
            let prephasing_code = 201 + 2 * index;
            let find = |code: usize| u16::try_from(code).ok().and_then(value);
            let pair = match (find(phasing_code), find(prephasing_code)) {
                (Some(p), Some(q)) => (p, q),
                (None, None) if stringency != Stringency::Strict => (0.0, 0.0),
                _ => {
                    return Err(picard(format!(
                        "Don't have both phasing and prephasing values for {} read cycle {}.  \
                         Phasing code was {phasing_code} and prephasing code was \
                         {prephasing_code}.",
                        read.name(),
                        index + 1
                    )));
                }
            };
            phasing.push((read, pair.0, pair.1));
            read = TemplateRead::Second;
        }
        tiles.push(Tile::new(
            i32::from(first.lane),
            first.tile,
            density,
            clusters,
            phasing,
        )?);
    }
    Ok(tiles)
}

/// The phasing of a version 3 run: per lane, tile and template read, the
/// slopes of `computeLinearFit` over the read's cycles that have an
/// `EmpiricalPhasingMetricsOut.bin`.
type V3Phasing = HashMap<(i32, i32), Vec<(TemplateRead, f32, f32)>>;

/// A lane and tile, and its phasing and prephasing values, one per cycle
/// file it appears in.
type CycleValues = ((i32, i32), Vec<f32>, Vec<f32>);

fn v3_phasing(run: &Path, rs: &ReadStructure) -> Result<V3Phasing> {
    let files = phasing_files(run)?;
    let mut out: V3Phasing = HashMap::new();
    let mut total: i32 = 0;
    let mut read = TemplateRead::First;
    for &(length, kind) in &rs.descriptors {
        if kind != Kind::Template {
            total += length as i32;
            continue;
        }
        let mut x: Vec<f32> = Vec::new();
        // (lane, tile) to its phasing and prephasing values, first seen first.
        let mut values: Vec<CycleValues> = Vec::new();
        let mut index: HashMap<(i32, i32), usize> = HashMap::new();
        for cycle in 0..length {
            if let Some(file) = files.get(&(total + 1)) {
                x.push((cycle + 1) as f32);
                for PhasingRecord {
                    lane,
                    tile,
                    phasing,
                    prephasing,
                } in read_empirical_phasing(file)?
                {
                    let key = (i32::from(lane), tile);
                    let at = *index.entry(key).or_insert_with(|| {
                        values.push((key, Vec::new(), Vec::new()));
                        values.len() - 1
                    });
                    values[at].1.push(phasing);
                    values[at].2.push(prephasing);
                }
            }
            total += 1;
        }
        for (key, phasing, prephasing) in values {
            let slope = linear_fit(&x, &phasing)?;
            let pre_slope = linear_fit(&x, &prephasing)?;
            out.entry(key).or_default().push((read, slope, pre_slope));
        }
        read = TemplateRead::Second;
    }
    Ok(out)
}

/// `Math.ulp(float)`.
fn ulp(value: f32) -> f32 {
    let a = value.abs();
    if a.is_nan() || a.is_infinite() {
        a
    } else if a == f32::MAX {
        2f32.powi(104)
    } else {
        a.next_up() - a
    }
}

/// The slope of `computeLinearFit(x, y, y.length)`, in `float`.
pub fn linear_fit(x: &[f32], y: &[f32]) -> Result<f32> {
    let mut n = y.len();
    if n == 0 || n > x.len() {
        n = x.len();
    }
    if x.len() <= 1 || x.len() != y.len() {
        return Err(picard("Can not compute linear fit."));
    }
    let (mut sum_x, mut sum_y, mut sum_xx, mut sum_xy) = (0f32, 0f32, 0f32, 0f32);
    for i in 0..n {
        sum_x += x[i];
        sum_y += y[i];
        sum_xy += x[i] * y[i];
        sum_xx += x[i] * x[i];
    }
    let count = n as f32;
    let denominator = count * sum_xx - sum_x * sum_x;
    if denominator > ulp(denominator) {
        Ok((count * sum_xy - sum_x * sum_y) / denominator)
    } else {
        Ok(0.0)
    }
}

/// `parseClusterRecordsFromTileMetrics`: the cluster records of the first
/// file that has any, each with its lane and tile's phasing.
fn v3_tiles(files: &[PathBuf], phasing: &V3Phasing) -> Result<Vec<Tile>> {
    for file in files {
        let (version, records) = read_tile_metrics(file)?;
        let density = match version {
            Version::V3 { density } => density,
            Version::V2 => 0.0,
        };
        let latest = latest_records(&records)?;
        let mut tiles = Vec::new();
        for (_, group) in group_by_location(&latest)? {
            let record: &TileRecord = &group[0];
            if !record.is_cluster_record() {
                continue;
            }
            let lane = i32::from(record.lane);
            let values = phasing.get(&(lane, record.tile)).cloned().ok_or_else(|| {
                named(format!(
                    "{}: lane {lane} tile {} has no EmpiricalPhasingMetricsOut.bin record",
                    absolute(file),
                    record.tile
                ))
            })?;
            tiles.push(Tile::new(lane, record.tile, density, record.value, values)?);
        }
        if !tiles.is_empty() {
            return Ok(tiles);
        }
    }
    let paths: Vec<String> = files.iter().map(|f| absolute(f)).collect();
    Err(picard(format!(
        "None of the following input files contained cluster records: {}",
        paths.join(", ")
    )))
}

/// Tiles with a lane above 0 grouped by lane in `groupingBy` order, each
/// lane's tiles in tile order.
fn group_by_lane(tiles: Vec<Tile>) -> Result<Vec<(i32, Vec<Tile>)>> {
    let mut groups: Vec<(i32, Vec<Tile>)> = Vec::new();
    let mut index: HashMap<i32, usize> = HashMap::new();
    for tile in tiles.into_iter().filter(|t| t.lane > 0) {
        let at = match index.get(&tile.lane) {
            Some(&at) => at,
            None => {
                if groups.len() == crate::illumina::MAX_LANES {
                    return Err(named(format!(
                        "the tile metrics hold more than {} lanes",
                        crate::illumina::MAX_LANES
                    )));
                }
                index.insert(tile.lane, groups.len());
                groups.push((tile.lane, Vec::new()));
                groups.len() - 1
            }
        };
        groups[at].1.push(tile);
    }
    let keys: Vec<i32> = groups.iter().map(|(lane, _)| *lane).collect();
    let order = grouping_order(&keys)?;
    let mut slots: Vec<Option<(i32, Vec<Tile>)>> = groups.into_iter().map(Some).collect();
    Ok(order
        .into_iter()
        .map(|i| slots[i].take().expect("each lane once"))
        .collect())
}

/// `calculateLaneDensityFromTiles`.
pub fn lane_density(tiles: &[Tile]) -> f64 {
    let mut area = 0f64;
    let mut clusters = 0f64;
    for tile in tiles {
        if tile.density > 0.0 {
            area += f64::from(tile.clusters / tile.density);
        }
        clusters += f64::from(tile.clusters);
    }
    if area > 0.0 { clusters / area } else { 0.0 }
}

/// `MathUtil.median` of the values widened to `double`, cast to `float`.
fn median(values: &[f32]) -> f32 {
    let mut data: Vec<f64> = values.iter().map(|&v| f64::from(v)).collect();
    data.sort_by(f64::total_cmp);
    let middle = data.len() / 2;
    let median = if data.len() % 2 == 1 {
        data[middle]
    } else {
        (data[middle - 1] + data[middle]) / 2.0
    };
    median as f32
}

/// `IlluminaPhasingMetrics.getPhasingMetricsForTiles`: per template read
/// any tile has, in enum order, the medians.
fn lane_phasing(lane: i64, tiles: &[Tile], percentage: bool) -> Vec<PhasingRow> {
    let mut rows = Vec::new();
    for read in [TemplateRead::First, TemplateRead::Second] {
        let (phasing, prephasing): (Vec<f32>, Vec<f32>) = tiles
            .iter()
            .flat_map(|t| t.phasing.iter())
            .filter(|(r, _, _)| *r == read)
            .map(|&(_, p, q)| (p, q))
            .unzip();
        if phasing.is_empty() {
            continue;
        }
        let scale = |v: f32| if percentage { v * 100.0 } else { v };
        rows.push(PhasingRow {
            lane,
            type_name: read.name(),
            phasing: f64::from(scale(median(&phasing))),
            prephasing: f64::from(scale(median(&prephasing))),
        });
    }
    rows
}

#[cfg(test)]
mod tests;
