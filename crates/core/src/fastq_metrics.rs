//! `CollectFastqMetrics` (docs/07 wave W41): single-pass FASTQ quality control
//! without alignment — read/base yield, Q20/Q30, GC and N fractions, per-cycle
//! mean quality and base composition, FastQC-compatible cumulative adapter
//! content by cycle, bounded overrepresented sequence detection (capped at
//! 100,000 unique prefixes per read end), FastQC-style duplication estimate,
//! and per-tile Illumina quality drop analysis. Not a Picard tool.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};

use crate::adapter_content::{
    Adapter, DEFAULT_ADAPTERS, DEFAULT_KMER, MAX_ADAPTERS, MAX_KMER, MAX_TABLE_CYCLES, Matcher,
    parse_adapter,
};
use crate::error::{Error, Result};
use crate::fastq::quality_format::{self, QualityFormat};
use crate::fastq::{FastqRecord, Reader};
use crate::histogram::Histogram;
use crate::metric::{
    HistogramSection, HistogramSeries, MetricRow, MetricsOutput, ToolOutput, Value,
};
use crate::metrics_file::KeyClass;
use crate::registry::{Invocation, Opt, Tool};

/// Summary metrics class (`bammetrics.qc.FastqMetrics`).
pub const CLASS: &str = "bammetrics.qc.FastqMetrics";
/// Overrepresented sequences detail class.
pub const OVERREP_CLASS: &str = "bammetrics.qc.FastqOverrepresentedMetrics";
/// Per-tile quality detail class.
pub const TILE_CLASS: &str = "bammetrics.qc.FastqTileQualityMetrics";

/// Maximum distinct sequence prefixes tracked per read end (docs/07 W41).
pub const MAX_OVERREP_PREFIXES: usize = 100_000;
/// Default prefix length for overrepresented sequence and duplication tracking.
pub const DEFAULT_PREFIX_LENGTH: usize = 50;
/// Minimum/maximum allowed prefix length.
pub const MIN_PREFIX_LENGTH: usize = 10;
pub const MAX_PREFIX_LENGTH: usize = 200;
/// Default minimum percent of reads for a prefix to be reported as overrepresented.
pub const DEFAULT_OVERREP_MIN_PCT: f64 = 0.1;
/// Maximum distinct `(flowcell, lane, tile)` tuples tracked per read end.
pub const MAX_TILES: usize = 10_000;
/// Histogram key label.
pub const KEY_LABEL: &str = "READ_CYCLE";

pub const TOOL: Tool = Tool {
    name: "CollectFastqMetrics",
    summary: "single-pass FASTQ quality control: yield, Q20/Q30, GC/N content, per-cycle \
              quality and base composition, FastQC cumulative adapter content by cycle, \
              overrepresented sequences (capped at 100,000 prefixes), and per-tile quality \
              drops (not a Picard tool).",
    options: &[
        Opt::path(
            &["FASTQ", "F1"],
            "The input FASTQ (or read 1 of a pair); plain, gzip, or bgzip detected by magic bytes.",
        )
        .required(),
        Opt::path(&["FASTQ2", "F2"], "Optional second-of-pair FASTQ file."),
        Opt::output(&["OUTPUT", "O"]),
        Opt::path(
            &["OVERREPRESENTED_OUTPUT", "OVERREP"],
            "Optional file receiving overrepresented sequence prefixes (>= OVERREPRESENTED_MIN_PCT).",
        )
        .written(),
        Opt::path(
            &["TILE_QUALITY_OUTPUT", "TILE_OUT"],
            "Optional file receiving per-tile, per-cycle quality deltas against the lane median.",
        )
        .written(),
        Opt::text(
            &["ADAPTER_SEQUENCE"],
            "Adapter sequence as NAME=SEQ or SEQ (repeatable; defaults to FastQC's six adapters).",
        )
        .repeated(),
        Opt::int(
            &["ADAPTER_KMER"],
            "Exact prefix length of each adapter searched in reads (default 12, 1 to 32).",
        ),
        Opt::text(
            &["QUALITY_FORMAT", "V"],
            "Base quality encoding: Standard, Illumina, or Solexa (auto-detected when omitted).",
        ),
        Opt::int(
            &["OVERREPRESENTED_PREFIX_LENGTH"],
            "Read prefix length tracked for overrepresented sequences and duplication (default 50).",
        ),
        Opt::float(
            &["OVERREPRESENTED_MIN_PCT"],
            "Minimum percent of reads for a prefix to count as overrepresented (default 0.1).",
        ),
        Opt::int(
            &["STOP_AFTER"],
            "Stop after this many reads or read pairs (default 0 = all).",
        ),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run,
    collector: None,
    status: None,
};

#[derive(Clone, Debug)]
struct Config {
    fastq: PathBuf,
    fastq2: Option<PathBuf>,
    overrep_out: Option<PathBuf>,
    tile_out: Option<PathBuf>,
    adapters: Vec<Adapter>,
    kmer: usize,
    quality_format: Option<QualityFormat>,
    prefix_len: usize,
    overrep_min_pct: f64,
    stop_after: u64,
}

impl Config {
    fn from_invocation(inv: &Invocation) -> Result<Self> {
        let fastq = PathBuf::from(
            inv.get("FASTQ")
                .ok_or_else(|| Error::Usage("FASTQ is required".to_owned()))?,
        );
        let fastq2 = inv.get("FASTQ2").map(PathBuf::from);
        let overrep_out = inv.get("OVERREPRESENTED_OUTPUT").map(PathBuf::from);
        let tile_out = inv.get("TILE_QUALITY_OUTPUT").map(PathBuf::from);

        let kmer_raw: i64 = inv.parse("ADAPTER_KMER", DEFAULT_KMER as i64)?;
        let kmer = usize::try_from(kmer_raw)
            .ok()
            .filter(|k| (1..=MAX_KMER).contains(k))
            .ok_or_else(|| Error::Usage(format!("ADAPTER_KMER={kmer_raw}: 1 to {MAX_KMER}")))?;

        let given_adapters = inv.all("ADAPTER_SEQUENCE");
        if given_adapters.len() > MAX_ADAPTERS {
            return Err(Error::Usage(format!(
                "ADAPTER_SEQUENCE: {} values, at most {MAX_ADAPTERS}",
                given_adapters.len()
            )));
        }
        let adapters = if given_adapters.is_empty() {
            if kmer > DEFAULT_KMER {
                return Err(Error::Usage(format!(
                    "ADAPTER_KMER={kmer}: default adapters have {DEFAULT_KMER} bases; provide \
                     ADAPTER_SEQUENCE values of at least {kmer} bases"
                )));
            }
            DEFAULT_ADAPTERS
                .iter()
                .map(|(name, seq)| parse_adapter(&format!("{name}={seq}"), kmer))
                .collect::<Result<Vec<_>>>()?
        } else {
            given_adapters
                .iter()
                .map(|s| parse_adapter(s, kmer))
                .collect::<Result<Vec<_>>>()?
        };
        let mut seen_names = HashSet::new();
        for a in &adapters {
            if !seen_names.insert(a.name.as_str()) {
                return Err(Error::Usage(format!(
                    "ADAPTER_SEQUENCE: duplicate adapter name {}",
                    a.name
                )));
            }
        }

        let quality_format = match inv.get("QUALITY_FORMAT") {
            None => None,
            Some(v) => Some(parse_quality_format(v)?),
        };

        let prefix_raw: i64 = inv.parse(
            "OVERREPRESENTED_PREFIX_LENGTH",
            DEFAULT_PREFIX_LENGTH as i64,
        )?;
        let prefix_len = usize::try_from(prefix_raw)
            .ok()
            .filter(|v| (MIN_PREFIX_LENGTH..=MAX_PREFIX_LENGTH).contains(v))
            .ok_or_else(|| {
                Error::Usage(format!(
                    "OVERREPRESENTED_PREFIX_LENGTH={prefix_raw}: {MIN_PREFIX_LENGTH} to {MAX_PREFIX_LENGTH}"
                ))
            })?;

        let overrep_min_pct: f64 = inv.parse("OVERREPRESENTED_MIN_PCT", DEFAULT_OVERREP_MIN_PCT)?;
        if !overrep_min_pct.is_finite() || !(0.0..=100.0).contains(&overrep_min_pct) {
            return Err(Error::Usage(format!(
                "OVERREPRESENTED_MIN_PCT={overrep_min_pct}: 0 to 100"
            )));
        }

        let stop_raw: i64 = inv.parse("STOP_AFTER", 0)?;
        if stop_raw < 0 {
            return Err(Error::Usage(format!(
                "STOP_AFTER={stop_raw}: must be at least 0"
            )));
        }

        Ok(Self {
            fastq,
            fastq2,
            overrep_out,
            tile_out,
            adapters,
            kmer,
            quality_format,
            prefix_len,
            overrep_min_pct,
            stop_after: stop_raw as u64,
        })
    }
}

fn parse_quality_format(text: &str) -> Result<QualityFormat> {
    if text.eq_ignore_ascii_case("Standard") {
        Ok(QualityFormat::Standard)
    } else if text.eq_ignore_ascii_case("Illumina") {
        Ok(QualityFormat::Illumina)
    } else if text.eq_ignore_ascii_case("Solexa") {
        Ok(QualityFormat::Solexa)
    } else {
        Err(Error::Usage(format!(
            "QUALITY_FORMAT={text}: expected Standard, Illumina, or Solexa"
        )))
    }
}

#[derive(Clone, Default)]
struct CycleStats {
    a: u64,
    c: u64,
    g: u64,
    t: u64,
    n: u64,
    qual_sum: u64,
    qual_count: u64,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct TileKey {
    flowcell: String,
    lane: String,
    tile: i32,
}

#[derive(Clone, Default)]
struct TileCycle {
    qual_sum: u64,
    count: u64,
}

/// Per-read-end accumulator.
struct EndAcc {
    label: &'static str,
    total_reads: u64,
    total_bases: u64,
    min_len: u64,
    max_len: u64,
    acgt_bases: u64,
    gc_bases: u64,
    n_bases: u64,
    qual_sum: u64,
    q20_bases: u64,
    q30_bases: u64,
    reads_with_adapter: u64,
    /// Per-cycle base & quality stats (0-based cycle index, up to MAX_TABLE_CYCLES).
    cycles: Vec<CycleStats>,
    /// Per-adapter, per-cycle count of reads whose FIRST match starts at cycle `c`.
    adapter_starts: Vec<Vec<u64>>,
    /// Bounded map of upper-cased read prefixes -> count (capped at MAX_OVERREP_PREFIXES).
    prefixes: HashMap<Vec<u8>, u64>,
    tracked_prefix_reads: u64,
    /// Per-tile per-cycle quality sums, capped at MAX_TILES distinct tiles.
    tiles: BTreeMap<TileKey, Vec<TileCycle>>,
    upper_buf: Vec<u8>,
    hits_buf: Vec<(usize, usize)>,
}

impl EndAcc {
    fn new(label: &'static str, adapter_count: usize) -> Self {
        Self {
            label,
            total_reads: 0,
            total_bases: 0,
            min_len: u64::MAX,
            max_len: 0,
            acgt_bases: 0,
            gc_bases: 0,
            n_bases: 0,
            qual_sum: 0,
            q20_bases: 0,
            q30_bases: 0,
            reads_with_adapter: 0,
            cycles: Vec::new(),
            adapter_starts: vec![Vec::new(); adapter_count],
            prefixes: HashMap::new(),
            tracked_prefix_reads: 0,
            tiles: BTreeMap::new(),
            upper_buf: Vec::new(),
            hits_buf: Vec::new(),
        }
    }

    fn accept(
        &mut self,
        rec: &FastqRecord,
        format: QualityFormat,
        matcher: &Matcher,
        prefix_len: usize,
        max_prefixes: usize,
    ) -> Result<()> {
        let len = rec.bases.len();
        if rec.qualities.len() != len {
            return Err(Error::Metric(format!(
                "FASTQ record has {} bases and {} quality characters",
                len,
                rec.qualities.len()
            )));
        }
        self.total_reads += 1;
        let len_u64 = len as u64;
        self.total_bases += len_u64;
        if len_u64 < self.min_len {
            self.min_len = len_u64;
        }
        if len_u64 > self.max_len {
            self.max_len = len_u64;
        }

        let cycle_limit = len.min(MAX_TABLE_CYCLES);
        if self.cycles.len() < cycle_limit {
            self.cycles.resize_with(cycle_limit, CycleStats::default);
        }

        self.upper_buf.clear();
        self.upper_buf.reserve(len);

        let tile_key = parse_illumina_tile(&rec.name);
        let track_tile = tile_key
            .as_ref()
            .is_some_and(|k| self.tiles.contains_key(k) || self.tiles.len() < MAX_TILES);
        let tile_vec = if track_tile {
            let k = tile_key.unwrap();
            let v = self.tiles.entry(k).or_default();
            if v.len() < cycle_limit {
                v.resize_with(cycle_limit, TileCycle::default);
            }
            Some(v)
        } else {
            None
        };

        for i in 0..len {
            let b = rec.bases[i].to_ascii_uppercase();
            self.upper_buf.push(b);
            let q = quality_format::to_phred(format, rec.qualities[i])
                .map_err(|msg| Error::Metric(format!("FASTQ quality error: {msg}")))?;
            let q64 = u64::from(q);
            self.qual_sum += q64;
            if q >= 20 {
                self.q20_bases += 1;
            }
            if q >= 30 {
                self.q30_bases += 1;
            }
            match b {
                b'A' => self.acgt_bases += 1,
                b'C' | b'G' => {
                    self.acgt_bases += 1;
                    self.gc_bases += 1;
                }
                b'T' => self.acgt_bases += 1,
                _ => self.n_bases += 1,
            }
            if i < cycle_limit {
                let cs = &mut self.cycles[i];
                match b {
                    b'A' => cs.a += 1,
                    b'C' => cs.c += 1,
                    b'G' => cs.g += 1,
                    b'T' => cs.t += 1,
                    _ => cs.n += 1,
                }
                cs.qual_sum += q64;
                cs.qual_count += 1;
            }
        }
        if let Some(tv) = tile_vec {
            for (i, slot) in tv.iter_mut().enumerate().take(cycle_limit) {
                let q = quality_format::to_phred(format, rec.qualities[i])
                    .map_err(|msg| Error::Metric(format!("FASTQ quality error: {msg}")))?;
                slot.qual_sum += u64::from(q);
                slot.count += 1;
            }
        }

        // Adapter matching via FastQC rolling 2-bit k-mer scanner.
        matcher.first_starts(&self.upper_buf, &mut self.hits_buf);
        if !self.hits_buf.is_empty() {
            self.reads_with_adapter += 1;
            for &(adapter_idx, start) in &self.hits_buf {
                if start < MAX_TABLE_CYCLES {
                    let v = &mut self.adapter_starts[adapter_idx];
                    if v.len() <= start {
                        v.resize(start + 1, 0);
                    }
                    v[start] += 1;
                }
            }
        }

        // Overrepresented sequence prefix tracking (strictly capped at max_prefixes).
        if len > 0 {
            let plen = len.min(prefix_len);
            let prefix = &self.upper_buf[..plen];
            if let Some(count) = self.prefixes.get_mut(prefix) {
                *count += 1;
                self.tracked_prefix_reads += 1;
            } else if self.prefixes.len() < max_prefixes {
                self.prefixes.insert(prefix.to_vec(), 1);
                self.tracked_prefix_reads += 1;
            }
        }

        Ok(())
    }

    fn overrepresented(
        &self,
        min_pct: f64,
        matcher: &Matcher,
        adapters: &[Adapter],
    ) -> Vec<OverrepRow> {
        if self.total_reads == 0 {
            return Vec::new();
        }
        let mut out = Vec::new();
        let mut hits = Vec::new();
        for (seq, &count) in &self.prefixes {
            let pct = 100.0 * (count as f64) / (self.total_reads as f64);
            if pct >= min_pct {
                matcher.first_starts(seq, &mut hits);
                let source = hits
                    .first()
                    .map(|&(idx, _)| adapters[idx].name.clone())
                    .unwrap_or_else(|| "No Hit".to_owned());
                out.push(OverrepRow {
                    read_end: self.label.to_owned(),
                    sequence: String::from_utf8_lossy(seq).into_owned(),
                    count,
                    pct_reads: pct,
                    possible_source: source,
                });
            }
        }
        out.sort_by(|a, b| {
            b.count
                .cmp(&a.count)
                .then_with(|| a.sequence.cmp(&b.sequence))
        });
        out
    }

    fn tile_deltas(&self) -> (f64, Vec<TileRow>) {
        if self.tiles.is_empty() {
            return (0.0, Vec::new());
        }
        type LaneCycleKey<'a> = (&'a str, &'a str, usize);
        type TileMeanEntry = (i32, u64, f64);
        let mut by_lane_cycle: BTreeMap<LaneCycleKey<'_>, Vec<TileMeanEntry>> = BTreeMap::new();
        for (key, cycles) in &self.tiles {
            for (c_idx, tc) in cycles.iter().enumerate() {
                if tc.count > 0 {
                    let mean = (tc.qual_sum as f64) / (tc.count as f64);
                    by_lane_cycle
                        .entry((&key.flowcell, &key.lane, c_idx + 1))
                        .or_default()
                        .push((key.tile, tc.count, mean));
                }
            }
        }
        let mut worst_drop = 0.0_f64;
        let mut rows = Vec::new();
        for ((fc, lane, cycle), entries) in by_lane_cycle {
            let mut means: Vec<f64> = entries.iter().map(|e| e.2).collect();
            means.sort_by(|a, b| a.total_cmp(b));
            let mid = means.len() / 2;
            let median = if means.len() % 2 == 1 {
                means[mid]
            } else {
                0.5 * (means[mid - 1] + means[mid])
            };
            for (tile, count, mean) in entries {
                let delta = mean - median;
                let drop = (median - mean).max(0.0);
                if drop > worst_drop {
                    worst_drop = drop;
                }
                rows.push(TileRow {
                    read_end: self.label.to_owned(),
                    flowcell: fc.to_owned(),
                    lane: lane.to_owned(),
                    tile: i64::from(tile),
                    cycle: cycle as i64,
                    read_count: count as i64,
                    mean_quality: mean,
                    delta_from_median: delta,
                });
            }
        }
        (worst_drop, rows)
    }

    fn max_adapter_cycle_pct(&self, kmer: usize) -> f64 {
        if self.total_reads == 0 || self.max_len < kmer as u64 {
            return 0.0;
        }
        let last_cycle = ((self.max_len as usize) - kmer + 1).min(MAX_TABLE_CYCLES);
        let mut max_pct = 0.0_f64;
        for starts in &self.adapter_starts {
            let mut cum = 0u64;
            for &c in starts.iter().take(last_cycle) {
                cum += c;
            }
            let pct = 100.0 * (cum as f64) / (self.total_reads as f64);
            if pct > max_pct {
                max_pct = pct;
            }
        }
        max_pct
    }

    fn duplication_estimate_pct(&self) -> f64 {
        if self.tracked_prefix_reads == 0 {
            return 0.0;
        }
        let unique = self.prefixes.len() as f64;
        let total = self.tracked_prefix_reads as f64;
        (100.0 * (1.0 - unique / total)).clamp(0.0, 100.0)
    }

    fn summary_row(&self, kmer: usize, overrep_count: usize, worst_tile_drop: f64) -> FastqRow {
        let min_len = if self.total_reads == 0 {
            0
        } else {
            self.min_len
        };
        let mean_len = if self.total_reads == 0 {
            0.0
        } else {
            (self.total_bases as f64) / (self.total_reads as f64)
        };
        let pct_gc = if self.acgt_bases == 0 {
            0.0
        } else {
            100.0 * (self.gc_bases as f64) / (self.acgt_bases as f64)
        };
        let pct_n = if self.total_bases == 0 {
            0.0
        } else {
            100.0 * (self.n_bases as f64) / (self.total_bases as f64)
        };
        let mean_q = if self.total_bases == 0 {
            0.0
        } else {
            (self.qual_sum as f64) / (self.total_bases as f64)
        };
        let pct_q20 = if self.total_bases == 0 {
            0.0
        } else {
            (self.q20_bases as f64) / (self.total_bases as f64)
        };
        let pct_q30 = if self.total_bases == 0 {
            0.0
        } else {
            (self.q30_bases as f64) / (self.total_bases as f64)
        };
        let pct_adapter = if self.total_reads == 0 {
            0.0
        } else {
            100.0 * (self.reads_with_adapter as f64) / (self.total_reads as f64)
        };
        FastqRow {
            read_end: self.label.to_owned(),
            total_reads: self.total_reads as i64,
            total_bases: self.total_bases as i64,
            min_read_length: min_len as i64,
            max_read_length: self.max_len as i64,
            mean_read_length: mean_len,
            pct_gc,
            pct_n,
            mean_quality: mean_q,
            q20_bases: self.q20_bases as i64,
            pct_q20_bases: pct_q20,
            q30_bases: self.q30_bases as i64,
            pct_q30_bases: pct_q30,
            pct_adapter,
            max_adapter_cycle_pct: self.max_adapter_cycle_pct(kmer),
            duplication_estimate_pct: self.duplication_estimate_pct(),
            overrepresented_sequences: overrep_count as i64,
            worst_tile_quality_drop: worst_tile_drop,
        }
    }
}

/// Parses Illumina 5-field (`inst:lane:tile:x:y`) or 7-field
/// (`inst:run:flowcell:lane:tile:x:y`) read headers before the first whitespace.
fn parse_illumina_tile(raw_name: &[u8]) -> Option<TileKey> {
    let head = match raw_name.iter().position(|b| b.is_ascii_whitespace()) {
        Some(pos) => &raw_name[..pos],
        None => raw_name,
    };
    let text = std::str::from_utf8(head).ok()?;
    let text = text
        .strip_suffix("/1")
        .or_else(|| text.strip_suffix("/2"))
        .unwrap_or(text);
    let parts: Vec<&str> = text.split(':').collect();
    match parts.len() {
        5 => {
            let lane = parts[1];
            let tile: i32 = parts[2].parse().ok()?;
            let _x: i32 = parts[3].parse().ok()?;
            let _y: i32 = parts[4].parse().ok()?;
            if lane.bytes().any(|b| b < 0x20 || b == 0x7f) {
                return None;
            }
            Some(TileKey {
                flowcell: String::new(),
                lane: lane.to_owned(),
                tile,
            })
        }
        7 => {
            let flowcell = parts[2];
            let lane = parts[3];
            let tile: i32 = parts[4].parse().ok()?;
            let _x: i32 = parts[5].parse().ok()?;
            let _y: i32 = parts[6].parse().ok()?;
            if flowcell.bytes().any(|b| b < 0x20 || b == 0x7f)
                || lane.bytes().any(|b| b < 0x20 || b == 0x7f)
            {
                return None;
            }
            Some(TileKey {
                flowcell: flowcell.to_owned(),
                lane: lane.to_owned(),
                tile,
            })
        }
        _ => None,
    }
}

#[derive(Clone, Debug)]
pub struct FastqRow {
    pub read_end: String,
    pub total_reads: i64,
    pub total_bases: i64,
    pub min_read_length: i64,
    pub max_read_length: i64,
    pub mean_read_length: f64,
    pub pct_gc: f64,
    pub pct_n: f64,
    pub mean_quality: f64,
    pub q20_bases: i64,
    pub pct_q20_bases: f64,
    pub q30_bases: i64,
    pub pct_q30_bases: f64,
    pub pct_adapter: f64,
    pub max_adapter_cycle_pct: f64,
    pub duplication_estimate_pct: f64,
    pub overrepresented_sequences: i64,
    pub worst_tile_quality_drop: f64,
}

impl MetricRow for FastqRow {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "READ_END",
        "TOTAL_READS",
        "TOTAL_BASES",
        "MIN_READ_LENGTH",
        "MAX_READ_LENGTH",
        "MEAN_READ_LENGTH",
        "PCT_GC",
        "PCT_N",
        "MEAN_QUALITY",
        "Q20_BASES",
        "PCT_Q20_BASES",
        "Q30_BASES",
        "PCT_Q30_BASES",
        "PCT_ADAPTER",
        "MAX_ADAPTER_CYCLE_PCT",
        "DUPLICATION_ESTIMATE_PCT",
        "OVERREPRESENTED_SEQUENCES",
        "WORST_TILE_QUALITY_DROP",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.read_end.clone().into(),
            self.total_reads.into(),
            self.total_bases.into(),
            self.min_read_length.into(),
            self.max_read_length.into(),
            self.mean_read_length.into(),
            self.pct_gc.into(),
            self.pct_n.into(),
            self.mean_quality.into(),
            self.q20_bases.into(),
            self.pct_q20_bases.into(),
            self.q30_bases.into(),
            self.pct_q30_bases.into(),
            self.pct_adapter.into(),
            self.max_adapter_cycle_pct.into(),
            self.duplication_estimate_pct.into(),
            self.overrepresented_sequences.into(),
            self.worst_tile_quality_drop.into(),
        ]
    }
}

#[derive(Clone, Debug)]
struct OverrepRow {
    read_end: String,
    sequence: String,
    count: u64,
    pct_reads: f64,
    possible_source: String,
}

impl MetricRow for OverrepRow {
    const CLASS: &'static str = OVERREP_CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "READ_END",
        "SEQUENCE",
        "COUNT",
        "PCT_READS",
        "POSSIBLE_SOURCE",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.read_end.clone().into(),
            self.sequence.clone().into(),
            (self.count as i64).into(),
            self.pct_reads.into(),
            self.possible_source.clone().into(),
        ]
    }
}

#[derive(Clone, Debug)]
struct TileRow {
    read_end: String,
    flowcell: String,
    lane: String,
    tile: i64,
    cycle: i64,
    read_count: i64,
    mean_quality: f64,
    delta_from_median: f64,
}

impl MetricRow for TileRow {
    const CLASS: &'static str = TILE_CLASS;
    const COLUMNS: &'static [&'static str] = &[
        "READ_END",
        "FLOWCELL",
        "LANE",
        "TILE",
        "CYCLE",
        "READ_COUNT",
        "MEAN_QUALITY",
        "DELTA_FROM_MEDIAN",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.read_end.clone().into(),
            self.flowcell.clone().into(),
            self.lane.clone().into(),
            self.tile.into(),
            self.cycle.into(),
            self.read_count.into(),
            self.mean_quality.into(),
            self.delta_from_median.into(),
        ]
    }
}

/// Auto-detects Phred encoding from the first 10,000 records, preferring
/// Standard (Phred+33) when ambiguous (modern Illumina) unless scores exceed
/// Sanger Q41 (`> 74`), in which case Illumina/Solexa (Phred+64) is detected.
fn detect_format(path: &Path, explicit: Option<QualityFormat>) -> Result<QualityFormat> {
    if let Some(fmt) = explicit {
        return Ok(fmt);
    }
    let mut reader = Reader::open(path, false)?;
    let mut rec = FastqRecord::default();
    let mut min_q = u8::MAX;
    let mut max_q = 0u8;
    for _ in 0..quality_format::MAX_RECORDS {
        if !reader.next(&mut rec)? {
            break;
        }
        for &b in &rec.qualities {
            if b < min_q {
                min_q = b;
            }
            if b > max_q {
                max_q = b;
            }
        }
    }
    if min_q == u8::MAX || min_q < 59 {
        Ok(QualityFormat::Standard)
    } else if max_q > 74 {
        if min_q < 64 {
            Ok(QualityFormat::Solexa)
        } else {
            Ok(QualityFormat::Illumina)
        }
    } else {
        Ok(QualityFormat::Standard)
    }
}

fn build_histogram(
    ends: &[&EndAcc],
    adapters: &[Adapter],
    kmer: usize,
) -> Option<HistogramSection> {
    let max_cycles = ends.iter().map(|e| e.cycles.len()).max().unwrap_or(0);
    if max_cycles == 0 {
        return None;
    }
    let mut series = Vec::new();
    for end in ends {
        if end.total_reads == 0 {
            continue;
        }
        let prefix = end.label;
        let mut mean_q = Histogram::default();
        let mut pct_a = Histogram::default();
        let mut pct_c = Histogram::default();
        let mut pct_g = Histogram::default();
        let mut pct_t = Histogram::default();
        let mut pct_n = Histogram::default();
        for (idx, cs) in end.cycles.iter().enumerate() {
            let cycle = (idx + 1) as i64;
            let total = (cs.a + cs.c + cs.g + cs.t + cs.n) as f64;
            if cs.qual_count > 0 {
                mean_q.increment_by(cycle, (cs.qual_sum as f64) / (cs.qual_count as f64));
            }
            if total > 0.0 {
                pct_a.increment_by(cycle, 100.0 * (cs.a as f64) / total);
                pct_c.increment_by(cycle, 100.0 * (cs.c as f64) / total);
                pct_g.increment_by(cycle, 100.0 * (cs.g as f64) / total);
                pct_t.increment_by(cycle, 100.0 * (cs.t as f64) / total);
                pct_n.increment_by(cycle, 100.0 * (cs.n as f64) / total);
            }
        }
        series.push(HistogramSeries {
            label: format!("{prefix}.MEAN_QUALITY"),
            histogram: mean_q,
        });
        series.push(HistogramSeries {
            label: format!("{prefix}.PCT_A"),
            histogram: pct_a,
        });
        series.push(HistogramSeries {
            label: format!("{prefix}.PCT_C"),
            histogram: pct_c,
        });
        series.push(HistogramSeries {
            label: format!("{prefix}.PCT_G"),
            histogram: pct_g,
        });
        series.push(HistogramSeries {
            label: format!("{prefix}.PCT_T"),
            histogram: pct_t,
        });
        series.push(HistogramSeries {
            label: format!("{prefix}.PCT_N"),
            histogram: pct_n,
        });

        let adapter_cycles = (end.max_len as usize)
            .saturating_sub(kmer)
            .saturating_add(1)
            .min(MAX_TABLE_CYCLES);
        if end.max_len as usize >= kmer {
            for (a_idx, adapter) in adapters.iter().enumerate() {
                let mut curve = Histogram::default();
                let starts = &end.adapter_starts[a_idx];
                let mut cum = 0u64;
                for c in 0..adapter_cycles {
                    if let Some(&n) = starts.get(c) {
                        cum += n;
                    }
                    curve.increment_by(
                        (c + 1) as i64,
                        100.0 * (cum as f64) / (end.total_reads as f64),
                    );
                }
                series.push(HistogramSeries {
                    label: format!("{prefix}.{}", adapter.name),
                    histogram: curve,
                });
            }
        }
    }
    if series.is_empty() {
        None
    } else {
        Some(HistogramSection {
            key_class: KeyClass::Integer,
            key_label: KEY_LABEL,
            series,
        })
    }
}

fn run(inv: &Invocation) -> Result<ToolOutput> {
    let cfg = Config::from_invocation(inv)?;

    let fmt1 = detect_format(&cfg.fastq, cfg.quality_format)?;
    let fmt2 = match &cfg.fastq2 {
        Some(p2) => Some(detect_format(p2, cfg.quality_format)?),
        None => None,
    };

    let matcher = Matcher::new(&cfg.adapters, cfg.kmer);
    let mut r1 = Reader::open(&cfg.fastq, false)?;
    let mut r2 = match &cfg.fastq2 {
        Some(p2) => Some(Reader::open(p2, false)?),
        None => None,
    };

    let paired = r2.is_some();
    let mut acc1 = EndAcc::new(
        if paired { "FIRST" } else { "UNPAIRED" },
        cfg.adapters.len(),
    );
    let mut acc2 = paired.then(|| EndAcc::new("SECOND", cfg.adapters.len()));

    let mut rec1 = FastqRecord::default();
    let mut rec2 = FastqRecord::default();
    let mut count = 0u64;

    loop {
        if cfg.stop_after > 0 && count >= cfg.stop_after {
            break;
        }
        let has1 = r1.next(&mut rec1)?;
        if let Some(reader2) = r2.as_mut() {
            let has2 = reader2.next(&mut rec2)?;
            match (has1, has2) {
                (false, false) => break,
                (true, false) | (false, true) => {
                    return Err(Error::Metric(
                        "FASTQ and FASTQ2 contain different numbers of records".to_owned(),
                    ));
                }
                (true, true) => {
                    acc1.accept(&rec1, fmt1, &matcher, cfg.prefix_len, MAX_OVERREP_PREFIXES)?;
                    acc2.as_mut().unwrap().accept(
                        &rec2,
                        fmt2.unwrap(),
                        &matcher,
                        cfg.prefix_len,
                        MAX_OVERREP_PREFIXES,
                    )?;
                }
            }
        } else {
            if !has1 {
                break;
            }
            acc1.accept(&rec1, fmt1, &matcher, cfg.prefix_len, MAX_OVERREP_PREFIXES)?;
        }
        count += 1;
    }

    let mut rows = Vec::new();
    let mut all_overrep = Vec::new();
    let mut all_tiles = Vec::new();

    let o1 = acc1.overrepresented(cfg.overrep_min_pct, &matcher, &cfg.adapters);
    let (drop1, t1) = acc1.tile_deltas();
    let row1 = acc1.summary_row(cfg.kmer, o1.len(), drop1);
    all_overrep.extend(o1);
    all_tiles.extend(t1);
    rows.push(row1.clone());

    let histogram = if let Some(a2) = &acc2 {
        let o2 = a2.overrepresented(cfg.overrep_min_pct, &matcher, &cfg.adapters);
        let (drop2, t2) = a2.tile_deltas();
        let row2 = a2.summary_row(cfg.kmer, o2.len(), drop2);
        all_overrep.extend(o2);
        all_tiles.extend(t2);
        rows.push(row2.clone());

        let total_reads = row1.total_reads + row2.total_reads;
        let total_bases = row1.total_bases + row2.total_bases;
        let min_len = match (row1.total_reads > 0, row2.total_reads > 0) {
            (true, true) => row1.min_read_length.min(row2.min_read_length),
            (true, false) => row1.min_read_length,
            (false, true) => row2.min_read_length,
            (false, false) => 0,
        };
        let max_len = row1.max_read_length.max(row2.max_read_length);
        let acgt = acc1.acgt_bases + a2.acgt_bases;
        let gc = acc1.gc_bases + a2.gc_bases;
        let n_bases = acc1.n_bases + a2.n_bases;
        let q_sum = acc1.qual_sum + a2.qual_sum;
        let q20 = acc1.q20_bases + a2.q20_bases;
        let q30 = acc1.q30_bases + a2.q30_bases;
        let adap_reads = acc1.reads_with_adapter + a2.reads_with_adapter;
        let pair_row = FastqRow {
            read_end: "PAIR".to_owned(),
            total_reads,
            total_bases,
            min_read_length: min_len,
            max_read_length: max_len,
            mean_read_length: if total_reads == 0 {
                0.0
            } else {
                (total_bases as f64) / (total_reads as f64)
            },
            pct_gc: if acgt == 0 {
                0.0
            } else {
                100.0 * (gc as f64) / (acgt as f64)
            },
            pct_n: if total_bases == 0 {
                0.0
            } else {
                100.0 * (n_bases as f64) / (total_bases as f64)
            },
            mean_quality: if total_bases == 0 {
                0.0
            } else {
                (q_sum as f64) / (total_bases as f64)
            },
            q20_bases: q20 as i64,
            pct_q20_bases: if total_bases == 0 {
                0.0
            } else {
                (q20 as f64) / (total_bases as f64)
            },
            q30_bases: q30 as i64,
            pct_q30_bases: if total_bases == 0 {
                0.0
            } else {
                (q30 as f64) / (total_bases as f64)
            },
            pct_adapter: if total_reads == 0 {
                0.0
            } else {
                100.0 * (adap_reads as f64) / (total_reads as f64)
            },
            max_adapter_cycle_pct: row1.max_adapter_cycle_pct.max(row2.max_adapter_cycle_pct),
            duplication_estimate_pct: 0.5
                * (row1.duplication_estimate_pct + row2.duplication_estimate_pct),
            overrepresented_sequences: row1.overrepresented_sequences
                + row2.overrepresented_sequences,
            worst_tile_quality_drop: row1
                .worst_tile_quality_drop
                .max(row2.worst_tile_quality_drop),
        };
        rows.push(pair_row);
        build_histogram(&[&acc1, a2], &cfg.adapters, cfg.kmer)
    } else {
        build_histogram(&[&acc1], &cfg.adapters, cfg.kmer)
    };

    let mut extra = Vec::new();
    if let Some(p) = &cfg.overrep_out {
        extra.push((p.clone(), MetricsOutput::from_rows(&all_overrep, None)));
    }
    if let Some(p) = &cfg.tile_out {
        extra.push((p.clone(), MetricsOutput::from_rows(&all_tiles, None)));
    }

    let main = MetricsOutput::from_rows(&rows, histogram);
    Ok(ToolOutput {
        main: Some(main),
        extra,
        status: 0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_5_and_7_field_illumina_names() {
        let k7 = parse_illumina_tile(b"INST:1:FCID:2:1101:1234:5678 1:N:0:ACGT").unwrap();
        assert_eq!(k7.flowcell, "FCID");
        assert_eq!(k7.lane, "2");
        assert_eq!(k7.tile, 1101);

        let k5 = parse_illumina_tile(b"INST:3:2202:100:200/1").unwrap();
        assert_eq!(k5.flowcell, "");
        assert_eq!(k5.lane, "3");
        assert_eq!(k5.tile, 2202);

        assert!(parse_illumina_tile(b"plain_read_name").is_none());
    }

    #[test]
    fn planted_single_end_counts_adapter_and_tile_drop() {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics_fastq_metrics_test_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r1.fastq");
        let overrep = dir.join("overrep.txt");
        let tiles = dir.join("tiles.txt");
        let content = concat!(
            "@INST:1:FC1:1:1101:1:1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n",
            "@INST:1:FC1:1:1101:1:2\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n",
            "@INST:1:FC1:1:1102:1:1\nAAAAAGATCGGAAGAGTTTT\n+\nIIIIIIIIIIIIIIIIIIII\n",
            "@INST:1:FC1:1:1103:1:1\nGGGGCCCCNNNNAAAATTTT\n+\n++++++++++++++++++++\n",
        );
        std::fs::write(&fq, content).unwrap();
        let inv = TOOL
            .parse(&[
                format!("FASTQ={}", fq.display()),
                format!("OVERREPRESENTED_OUTPUT={}", overrep.display()),
                format!("TILE_QUALITY_OUTPUT={}", tiles.display()),
                "OVERREPRESENTED_PREFIX_LENGTH=20".to_owned(),
            ])
            .unwrap();
        let out = run(&inv).unwrap();
        let main = out.main.unwrap();
        assert_eq!(main.rows.len(), 1);
        let row = &main.rows[0];
        let col = |name: &str| {
            let i = main.columns.iter().position(|c| *c == name).unwrap();
            &row[i]
        };
        assert_eq!(col("READ_END"), &Value::Str("UNPAIRED".into()));
        assert_eq!(col("TOTAL_READS"), &Value::Int(4));
        assert_eq!(col("TOTAL_BASES"), &Value::Int(80));
        assert_eq!(col("MIN_READ_LENGTH"), &Value::Int(20));
        assert_eq!(col("MAX_READ_LENGTH"), &Value::Int(20));
        assert_eq!(col("Q20_BASES"), &Value::Int(60));
        assert_eq!(col("Q30_BASES"), &Value::Int(60));
        assert_eq!(col("PCT_ADAPTER"), &Value::Float(25.0));
        assert_eq!(col("MAX_ADAPTER_CYCLE_PCT"), &Value::Float(25.0));
        assert_eq!(col("DUPLICATION_ESTIMATE_PCT"), &Value::Float(25.0));
        assert_eq!(col("OVERREPRESENTED_SEQUENCES"), &Value::Int(3));
        assert_eq!(col("WORST_TILE_QUALITY_DROP"), &Value::Float(30.0));
        assert_eq!(out.extra.len(), 2);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn overrepresented_prefix_cap_is_enforced() {
        let matcher = Matcher::new(&[], DEFAULT_KMER);
        let mut acc = EndAcc::new("UNPAIRED", 0);
        for i in 0..20u32 {
            let seq = format!("{i:010}").into_bytes();
            let rec = FastqRecord {
                name: format!("r{i}").into_bytes(),
                bases: seq,
                quality_header: Vec::new(),
                qualities: vec![b'I'; 10],
            };
            acc.accept(&rec, QualityFormat::Standard, &matcher, 10, 5)
                .unwrap();
        }
        assert_eq!(acc.prefixes.len(), 5);
        assert_eq!(acc.tracked_prefix_reads, 5);
    }
}
