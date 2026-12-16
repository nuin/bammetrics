//! `CollectIlluminaBasecallingMetrics`, mirroring Picard 3.5.0
//! (`picard.illumina.CollectIlluminaBasecallingMetrics`).
//!
//! The lane's clusters come from the run folder as
//! `IlluminaDataProviderFactory` reads them for the data types PF and
//! Position, plus Barcodes when `INPUT` names a barcode. A BCL lane reads no
//! BCL file: the filter, the positions and the `_barcode.txt` files. A CBCL
//! lane decodes every output cycle and keeps only clusters that passed the
//! filter; its barcode files are read whatever was asked, as Picard's
//! `NewIlluminaDataProvider` does.
//!
//! `INPUT` (`barcodeData.<lane>`) gives one key per row: the
//! `barcode_sequence_<i>` cells of the B reads joined with nothing, an
//! empty cell read as the text `null`, the name from `barcode_name`. Each
//! cluster counts under its matched barcode, or under `N` repeated to the
//! length of the first row's `barcode_sequence_1` (empty without `INPUT`).
//! A key the list lacks gets a row with no name. Rows follow Java's
//! `TreeMap<String>` order, then the lane row, left out when `""` is a key.
//!
//! Per row, from per-tile histograms: the mean and SD of the clusters and
//! PF clusters per tile through `Math.round`, the mean and SD of the PF
//! fraction per tile times 100 through `DecimalFormat("#.##")`, and the
//! totals; reads and bases count the T reads of `READ_STRUCTURE` only.
//!
//! Departures (KNOWN_DIFFERENCES.md): barcode text outside ASCII is refused,
//! at most 100,000 keys of at most 4,096 bytes; a BCL tile's parsers are
//! read in a fixed order, which names the parser of a length error.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::histogram::Histogram;
use crate::illumina::barcode_params::TabbedFile;
use crate::illumina::file_util::DataType;
use crate::illumina::provider::Factory;
use crate::illumina::read_structure::{Kind, ReadStructure};
use crate::illumina::{absolute, assert_directory_is_readable, assert_readable, named};
use crate::java::{decimal_format_two_value, java_round};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};

/// Keys of the barcode map (rows of `INPUT` and barcodes of the tile files).
pub const MAX_KEYS: usize = 100_000;
/// Bytes of one key.
pub const MAX_KEY_BYTES: usize = 4_096;

const BARCODE_NAME_COLUMN: &str = "barcode_name";
const BARCODE_SEQUENCE_COLUMN_STUB: &str = "barcode_sequence_";

pub const TOOL: Tool = Tool {
    name: "CollectIlluminaBasecallingMetrics",
    summary: "counts the clusters and PF clusters of one lane of an Illumina BaseCalls \
              directory per barcode of the s_<lane>_<tile>_barcode.txt files (with INPUT, the \
              barcode list) and for the lane, with their per-tile means and SDs; writes OUTPUT \
              (one IlluminaBasecallingMetrics row per barcode, then the lane row) and returns \
              the rows.",
    options: &[
        Opt::path(
            &["BASECALLS_DIR", "B"],
            "The BaseCalls directory of the run folder (Data/Intensities/BaseCalls).",
        )
        .required(),
        Opt::path(
            &["BARCODES_DIR", "BCD"],
            "Where the s_<lane>_<tile>_barcode.txt files are read with INPUT (default \
             BASECALLS_DIR).",
        ),
        Opt::int(&["LANE", "L"], "The lane to read.").required(),
        Opt::path(
            &["INPUT", "I"],
            "The barcode list (barcodeData.<lane>): tab-separated with a header, barcode_name \
             and barcode_sequence_1 (barcode_sequence_2 ... per B read). Without it every \
             cluster counts in one row.",
        )
        .secondary(),
        Opt::text(
            &["READ_STRUCTURE", "RS"],
            "The read structure (25T8B25T): reads and bases count its T reads; B reads key \
             the barcode list.",
        )
        .required(),
        Opt::output(&["OUTPUT", "O"]).with_help(
            "The IlluminaBasecallingMetrics file; the Picard face writes \
             BASECALLS_DIR/LANE<lane>_basecalling_metrics without one.",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// One `IlluminaBasecallingMetrics` row.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub lane: String,
    pub barcode: Option<String>,
    pub name: Option<String>,
    pub total_bases: i64,
    pub pf_bases: i64,
    pub total_reads: i64,
    pub pf_reads: i64,
    pub total_clusters: i64,
    pub pf_clusters: i64,
    pub mean_clusters_per_tile: f64,
    pub sd_clusters_per_tile: f64,
    pub mean_pct_pf_clusters_per_tile: f64,
    pub sd_pct_pf_clusters_per_tile: f64,
    pub mean_pf_clusters_per_tile: f64,
    pub sd_pf_clusters_per_tile: f64,
}

fn text(value: &Option<String>) -> Value {
    value.clone().map_or(Value::Null, Value::Str)
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.illumina.IlluminaBasecallingMetrics";
    const COLUMNS: &'static [&'static str] = &[
        "LANE",
        "MOLECULAR_BARCODE_SEQUENCE_1",
        "MOLECULAR_BARCODE_NAME",
        "TOTAL_BASES",
        "PF_BASES",
        "TOTAL_READS",
        "PF_READS",
        "TOTAL_CLUSTERS",
        "PF_CLUSTERS",
        "MEAN_CLUSTERS_PER_TILE",
        "SD_CLUSTERS_PER_TILE",
        "MEAN_PCT_PF_CLUSTERS_PER_TILE",
        "SD_PCT_PF_CLUSTERS_PER_TILE",
        "MEAN_PF_CLUSTERS_PER_TILE",
        "SD_PF_CLUSTERS_PER_TILE",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            Value::Str(self.lane.clone()),
            text(&self.barcode),
            text(&self.name),
            Value::Int(self.total_bases),
            Value::Int(self.pf_bases),
            Value::Int(self.total_reads),
            Value::Int(self.pf_reads),
            Value::Int(self.total_clusters),
            Value::Int(self.pf_clusters),
            Value::Float(self.mean_clusters_per_tile),
            Value::Float(self.sd_clusters_per_tile),
            Value::Float(self.mean_pct_pf_clusters_per_tile),
            Value::Float(self.sd_pct_pf_clusters_per_tile),
            Value::Float(self.mean_pf_clusters_per_tile),
            Value::Float(self.sd_pf_clusters_per_tile),
        ]
    }
}

/// `IlluminaMetricCounts`: the clusters and PF clusters of one key per
/// tile.
#[derive(Clone, Debug, Default)]
pub struct Counts {
    pub name: Option<String>,
    pub clusters: Histogram,
    pub pf_clusters: Histogram,
}

impl Counts {
    fn named(name: Option<String>) -> Self {
        Self {
            name,
            ..Self::default()
        }
    }

    /// `incrementClusterCount`: a PF bin is made for a cluster that
    /// failed the filter too.
    pub fn add_cluster(&mut self, tile: i32, pf: bool) {
        self.clusters.increment_by(i64::from(tile), 1.0);
        self.pf_clusters
            .increment_by(i64::from(tile), if pf { 1.0 } else { 0.0 });
    }

    /// `addIlluminaMetricCounts`.
    pub fn add(&mut self, other: &Counts) {
        self.clusters.add_histogram(&other.clusters);
        self.pf_clusters.add_histogram(&other.pf_clusters);
    }

    /// `onComplete` of the counts: the row of `barcode` on `lane`.
    pub fn row(&self, lane: i32, barcode: Option<&str>, rs: &ReadStructure) -> Result<Row> {
        let mean = self.clusters.mean_bin_size();
        let sd = self.clusters.standard_deviation_bin_size(mean);
        let pf_mean = self.pf_clusters.mean_bin_size();
        let pf_sd = self.pf_clusters.standard_deviation_bin_size(pf_mean);
        let pct = self
            .pf_clusters
            .divide_by(&self.clusters)
            .ok_or_else(|| named("Attempting to divide Histograms with non-identical bins"))?;
        let pct_mean = pct.mean_bin_size();
        let pct_sd = pct.standard_deviation_bin_size(pct_mean);
        let formatted = |value: f64| {
            decimal_format_two_value(value).ok_or_else(|| {
                named(format!(
                    "NumberFormatException: For input string: \"{value}\""
                ))
            })
        };
        let mean_pct = if pct_mean.is_nan() {
            0.0
        } else {
            formatted(pct_mean * 100.0)?
        };
        let sd_pct = formatted(pct_sd * 100.0)?;
        let total_clusters = self.clusters.sum_of_values() as i64;
        let pf_clusters = self.pf_clusters.sum_of_values() as i64;
        let (reads, bases) = template_counts(rs);
        Ok(Row {
            lane: lane.to_string(),
            barcode: barcode.map(str::to_owned),
            name: self.name.clone(),
            total_bases: total_clusters.wrapping_mul(bases),
            pf_bases: pf_clusters.wrapping_mul(bases),
            total_reads: total_clusters.wrapping_mul(reads),
            pf_reads: pf_clusters.wrapping_mul(reads),
            total_clusters,
            pf_clusters,
            mean_clusters_per_tile: java_round(mean) as f64,
            sd_clusters_per_tile: java_round(sd) as f64,
            mean_pct_pf_clusters_per_tile: mean_pct,
            sd_pct_pf_clusters_per_tile: sd_pct,
            mean_pf_clusters_per_tile: java_round(pf_mean) as f64,
            sd_pf_clusters_per_tile: java_round(pf_sd) as f64,
        })
    }
}

/// The T reads of a read structure and their bases.
pub fn template_counts(rs: &ReadStructure) -> (i64, i64) {
    rs.descriptors
        .iter()
        .filter(|(_, kind)| *kind == Kind::Template)
        .fold((0, 0), |(reads, bases), &(length, _)| {
            (reads + 1, bases + i64::from(length))
        })
}

/// The barcode map: `TreeMap<String, IlluminaMetricCounts>`. Keys are ASCII
/// text, so byte order is Java's UTF-16 order.
#[derive(Debug, Default)]
pub struct Keys {
    map: BTreeMap<String, Counts>,
}

impl Keys {
    /// A key is refused when it is not ASCII or longer than
    /// [`MAX_KEY_BYTES`]; a new one when the map holds [`MAX_KEYS`].
    fn check(&self, key: &str, from: &dyn Fn() -> String) -> Result<()> {
        if !key.is_ascii() {
            return Err(named(format!(
                "barcode {key} in {} is not ASCII text",
                from()
            )));
        }
        if key.len() > MAX_KEY_BYTES {
            return Err(named(format!(
                "a barcode in {} is {} bytes long, more than {MAX_KEY_BYTES}",
                from(),
                key.len()
            )));
        }
        if self.map.len() == MAX_KEYS && !self.map.contains_key(key) {
            return Err(named(format!(
                "{} gives more than {MAX_KEYS} barcodes",
                from()
            )));
        }
        Ok(())
    }

    /// `TreeMap.put`: a key given again gets fresh counts and the later
    /// name.
    fn put(&mut self, key: String, name: Option<String>, from: &dyn Fn() -> String) -> Result<()> {
        self.check(&key, from)?;
        self.map.insert(key, Counts::named(name));
        Ok(())
    }

    /// The counts of `key`, made with no name when absent.
    fn entry(&mut self, key: &str, from: &dyn Fn() -> String) -> Result<&mut Counts> {
        if !self.map.contains_key(key) {
            self.check(key, from)?;
            self.map.insert(key.to_owned(), Counts::default());
        }
        Ok(self.map.get_mut(key).expect("inserted above"))
    }

    pub fn len(&self) -> usize {
        self.map.len()
    }

    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }
}

/// The options as Picard parses them.
#[derive(Clone, Debug)]
pub struct Options {
    pub basecalls: PathBuf,
    pub barcodes: Option<PathBuf>,
    pub lane: i32,
    pub input: Option<PathBuf>,
    pub read_structure: String,
    pub output: Option<PathBuf>,
}

fn given<'a>(inv: &'a Invocation, name: &str) -> Option<&'a str> {
    inv.get(name).filter(|v| *v != "null")
}

fn lane_number(text: &str) -> Result<i32> {
    crate::java::parse_integer(text, 32)
        .map(|v| v as i32)
        .map_err(|_| Error::Usage(format!("LANE={text}: not an integer")))
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let basecalls = given(inv, "BASECALLS_DIR")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("BASECALLS_DIR is required".to_owned()))?;
        let lane = given(inv, "LANE")
            .ok_or_else(|| Error::Usage("LANE is required".to_owned()))
            .and_then(lane_number)?;
        let read_structure = given(inv, "READ_STRUCTURE")
            .ok_or_else(|| Error::Usage("READ_STRUCTURE is required".to_owned()))?
            .to_owned();
        Ok(Self {
            basecalls,
            barcodes: given(inv, "BARCODES_DIR").map(PathBuf::from),
            lane,
            input: given(inv, "INPUT").map(PathBuf::from),
            read_structure,
            output: inv.output.clone(),
        })
    }
}

/// Picard's `OUTPUT` without one: `new File(BASECALLS_DIR,
/// "LANE<lane>_basecalling_metrics")`.
pub fn default_output(basecalls: &Path, lane: i32) -> PathBuf {
    basecalls.join(format!("LANE{lane}_basecalling_metrics"))
}

/// The Picard face's arguments with `OUTPUT` added when none is given:
/// [`default_output`] of `BASECALLS_DIR` and `LANE`. Arguments that do not
/// name both come back as given, so the run fails as Picard's does.
pub fn with_default_output(args: &[String]) -> Result<Vec<String>> {
    let inv = TOOL.parse(args)?;
    let mut args = args.to_vec();
    if inv.output.is_none()
        && let (Some(basecalls), Some(lane)) = (
            given(&inv, "BASECALLS_DIR"),
            given(&inv, "LANE").and_then(|l| lane_number(l).ok()),
        )
    {
        let output = default_output(Path::new(basecalls), lane);
        args.push(format!("OUTPUT={}", output.display()));
    }
    Ok(args)
}

/// `doWork` up to the file: the rows.
pub fn collect(inv: &Invocation) -> Result<Vec<Row>> {
    let opts = Options::from_invocation(inv)?;
    assert_directory_is_readable(&opts.basecalls)?;
    if let Some(output) = &opts.output {
        crate::normalize_fasta::assert_writable(output)?;
        registry::check_writable([output.as_path()], &inv.inputs)?;
    }
    let rs = ReadStructure::parse(&opts.read_structure)?;
    let mut keys = Keys::default();
    let mut barcode_length = 0usize;
    let factory = match &opts.input {
        None => Factory::new(
            &opts.basecalls,
            None,
            opts.lane,
            &rs,
            &[DataType::PF, DataType::Position],
        )?,
        Some(input) => {
            assert_readable(input)?;
            barcode_length = read_input(input, &rs, &mut keys)?;
            let types: &[DataType] = if keys.is_empty() {
                &[DataType::PF, DataType::Position]
            } else {
                &[DataType::PF, DataType::Position, DataType::Barcodes]
            };
            Factory::new(
                &opts.basecalls,
                opts.barcodes.as_deref(),
                opts.lane,
                &rs,
                types,
            )?
        }
    };
    let factory = factory.read_cbcl_barcodes(true);
    let unmatched = "N".repeat(barcode_length);
    for &tile in factory.tiles() {
        let mut reader = factory.open(tile, None)?;
        while let Some(cluster) = reader.next_cluster()? {
            let key = cluster.barcode.as_deref().unwrap_or(&unmatched);
            let from = || format!("the barcode files of tile {tile}");
            keys.entry(key, &from)?.add_cluster(tile, cluster.pf);
        }
    }
    let mut lane = Counts::default();
    let mut rows = Vec::with_capacity(keys.len() + 1);
    for (key, counts) in &keys.map {
        rows.push(counts.row(opts.lane, Some(key), &rs)?);
        lane.add(counts);
    }
    if !keys.map.contains_key("") {
        rows.push(lane.row(opts.lane, None, &rs)?);
    }
    Ok(rows)
}

/// The rows of `INPUT` into `keys`; the length of the first row's first
/// barcode column (`barcodeLength`).
fn read_input(input: &Path, rs: &ReadStructure, keys: &mut Keys) -> Result<usize> {
    let reads = rs
        .descriptors
        .iter()
        .filter(|(_, kind)| *kind == Kind::Barcode)
        .count();
    let mut parser = TabbedFile::open(input)?;
    let from = || absolute(input);
    let mut barcode_length = 0usize;
    while let Some(row) = parser.next_row()? {
        let name = parser.field(&row, BARCODE_NAME_COLUMN)?.map(str::to_owned);
        let mut barcode = String::new();
        for i in 1..=reads {
            let cell = parser.field(&row, &format!("{BARCODE_SEQUENCE_COLUMN_STUB}{i}"))?;
            barcode.push_str(cell.unwrap_or("null"));
            if barcode.len() > MAX_KEY_BYTES {
                keys.check(&barcode, &from)?;
            }
            if barcode_length == 0 {
                barcode_length = barcode.chars().map(char::len_utf16).sum();
            }
        }
        if !barcode.is_empty() {
            keys.put(barcode, name, &from)?;
        }
    }
    Ok(barcode_length)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let rows = collect(inv).map_err(|e| match e {
        Error::Metric(text) => Error::Metric(
            text.strip_prefix("bammetrics: ")
                .map_or_else(|| text.clone(), str::to_owned),
        ),
        other => other,
    })?;
    Ok(MetricsOutput::from_rows(&rows, None).into())
}

#[cfg(test)]
mod tests;
