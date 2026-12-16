//! Shared basecalls conversion engine for `IlluminaBasecallsToFastq` and
//! `IlluminaBasecallsToSam` (wave W37), mirroring Picard 3.5.0's
//! `BasecallsConverter`, `SortedBasecallsConverter`, `UnsortedBasecallsConverter`,
//! `Casava18ReadNameEncoder`, `IlluminaReadNameEncoder`,
//! `htsjdk.samtools.util.TrimmingUtil` and
//! `htsjdk.samtools.filter.SolexaNoiseFilter`.

use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use crate::error::{Error, Result};
use crate::extract_illumina_barcodes::{self, Barcode, Counts, Row};
use crate::illumina::barcode_params::join_parts;
use crate::illumina::file_util::DataType;
use crate::illumina::matcher::{MatchOptions, Matcher};
use crate::illumina::provider::{ClusterData, Factory};
use crate::illumina::read_structure::{Kind, ReadStructure};
use crate::illumina::tile_order::sort_tiles;
use crate::illumina::{named, picard};
use crate::metric::MetricsOutput;

/// `IlluminaBasecallsToFastq.ReadNameFormat`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadNameFormat {
    Casava18,
    Illumina,
}

impl ReadNameFormat {
    pub fn parse(text: &str) -> Result<Self> {
        match text {
            "CASAVA_1_8" => Ok(Self::Casava18),
            "ILLUMINA" => Ok(Self::Illumina),
            _ => Err(Error::Usage(format!(
                "READ_NAME_FORMAT={text}: expected CASAVA_1_8 or ILLUMINA"
            ))),
        }
    }
}

/// `Casava18ReadNameEncoder` or `IlluminaReadNameEncoder`.
#[derive(Clone, Debug)]
pub enum ReadNameEncoder {
    Casava18 { prefix: String },
    Illumina { run_barcode: String },
}

impl ReadNameEncoder {
    pub fn casava18(machine: &str, run_barcode: &str, flowcell: &str) -> Self {
        Self::Casava18 {
            prefix: format!("{machine}:{run_barcode}:{flowcell}:"),
        }
    }

    pub fn illumina(run_barcode: &str) -> Self {
        Self::Illumina {
            run_barcode: run_barcode.to_owned(),
        }
    }

    /// `generateShortName`: `<prefix><lane>:<tile>:<x>:<y>` or
    /// `<run>:<lane>:<tile>:<x>:<y>`.
    pub fn short_name(&self, lane: i32, tile: i32, x: i32, y: i32) -> String {
        match self {
            Self::Casava18 { prefix } => format!("{prefix}{lane}:{tile}:{x}:{y}"),
            Self::Illumina { run_barcode } => format!("{run_barcode}:{lane}:{tile}:{x}:{y}"),
        }
    }

    /// `generateReadName`: includes pair number and (for Casava 1.8) PF flag,
    /// control field `0`, and matched barcode.
    #[allow(clippy::too_many_arguments)]
    pub fn read_name(
        &self,
        lane: i32,
        tile: i32,
        x: i32,
        y: i32,
        pf: bool,
        matched_barcode: Option<&str>,
        pair_number: Option<usize>,
    ) -> String {
        match self {
            Self::Casava18 { prefix } => {
                let fail = if pf { 'N' } else { 'Y' };
                let bc = matched_barcode.unwrap_or("");
                match pair_number {
                    Some(n) => format!("{prefix}{lane}:{tile}:{x}:{y} {n}:{fail}:0:{bc}"),
                    None => format!("{prefix}{lane}:{tile}:{x}:{y} :{fail}:0:{bc}"),
                }
            }
            Self::Illumina { run_barcode } => match pair_number {
                Some(n) => format!("{run_barcode}:{lane}:{tile}:{x}:{y}/{n}"),
                None => format!("{run_barcode}:{lane}:{tile}:{x}:{y}"),
            },
        }
    }
}

/// `htsjdk.samtools.util.TrimmingUtil.findQualityTrimPoint(byte[] quals, int trimQual)`:
/// BWA-style 3'-end quality trim index (0-based exclusive end).
pub fn find_quality_trim_point(quals: &[u8], trim_qual: i32) -> usize {
    let len = quals.len();
    if trim_qual < 1 || len == 0 {
        return 0;
    }
    let mut score: i32 = 0;
    let mut max_score: i32 = 0;
    let mut trim_point = len;
    for i in (0..len).rev() {
        // Java `byte` is signed (-128..=127); Phred qualities are 0..=93.
        score += trim_qual - i32::from(quals[i] as i8);
        if score < 0 {
            break;
        }
        if score > max_score {
            max_score = score;
            trim_point = i;
        }
    }
    trim_point
}

/// `htsjdk.samtools.filter.SolexaNoiseFilter.filterOut(SAMRecord)`:
/// true when every base is `A`, `a`, `N`, `n` or `.` (including empty).
pub fn is_solexa_noise(bases: &[u8]) -> bool {
    bases
        .iter()
        .all(|&b| matches!(b, b'A' | b'a' | b'N' | b'n' | b'.'))
}

/// Owned snapshot of one cluster for in-tile sorting or conversion.
#[derive(Clone, Debug)]
pub struct OwnedCluster {
    pub lane: i32,
    pub tile: i32,
    pub x: i32,
    pub y: i32,
    pub pf: bool,
    pub barcode: Option<String>,
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub bounds: Vec<usize>,
}

impl OwnedCluster {
    pub fn from_borrowed(lane: i32, tile: i32, c: &ClusterData, lengths: &[u32]) -> Self {
        let mut bounds = Vec::with_capacity(lengths.len() + 1);
        let mut at = 0usize;
        bounds.push(0);
        for &len in lengths {
            at += len as usize;
            bounds.push(at);
        }
        Self {
            lane,
            tile,
            x: c.qseq_x(),
            y: c.qseq_y(),
            pf: c.pf,
            barcode: c.barcode.clone(),
            bases: c.bases.clone(),
            quals: c.quals.clone(),
            bounds,
        }
    }

    pub fn reads(&self) -> usize {
        self.bounds.len().saturating_sub(1)
    }

    pub fn read_bases(&self, i: usize) -> &[u8] {
        self.bases
            .get(self.bounds[i]..self.bounds[i + 1])
            .unwrap_or(&[])
    }

    pub fn read_quals(&self, i: usize) -> &[u8] {
        self.quals
            .get(self.bounds[i]..self.bounds[i + 1])
            .unwrap_or(&[])
    }
}

/// Inline barcode matcher state (`MATCH_BARCODES_INLINE=true`) and optional
/// `METRICS_FILE` counts.
pub struct InlineMatcher {
    matcher: Matcher,
    barcode_indices: Vec<usize>,
    barcodes: Vec<Barcode>,
    key_to_row: HashMap<String, usize>,
    counts: Vec<Counts>,
    no_match: Counts,
    no_match_barcode: Barcode,
}

impl InlineMatcher {
    pub fn new(rs: &ReadStructure, barcodes: Vec<Barcode>, opts: MatchOptions) -> Result<Self> {
        let barcode_indices = rs.output_indices(Kind::Barcode);
        let lengths = extract_illumina_barcodes::barcode_lengths(rs);
        let matcher_rows: Vec<Vec<Vec<u8>>> = barcodes
            .iter()
            .map(|b| b.parts.iter().map(|p| p.as_bytes().to_vec()).collect())
            .collect();
        let matcher = Matcher::new(&matcher_rows, &lengths, opts)?;
        let mut key_to_row = HashMap::with_capacity(barcodes.len());
        for (i, bc) in barcodes.iter().enumerate() {
            key_to_row.insert(bc.without_delimiter(), i);
        }
        let no_match_parts: Vec<String> = lengths.iter().map(|&n| "N".repeat(n)).collect();
        let no_match_display = join_parts(&no_match_parts, "-");
        let no_match_key = no_match_display.replace('-', "");
        let no_match_barcode = Barcode {
            parts: no_match_parts,
            display: no_match_display,
            key: no_match_key,
            name: None,
            library: None,
        };
        let counts = vec![Counts::default(); barcodes.len()];
        Ok(Self {
            matcher,
            barcode_indices,
            barcodes,
            key_to_row,
            counts,
            no_match: Counts::default(),
            no_match_barcode,
        })
    }

    /// Match one cluster's barcode reads, update metrics, and return the
    /// matched barcode (without delimiter) or `None`.
    pub fn match_cluster(&mut self, cluster: &OwnedCluster) -> Result<Option<String>> {
        let bases: Vec<&[u8]> = self
            .barcode_indices
            .iter()
            .map(|&i| cluster.read_bases(i))
            .collect();
        let quals: Vec<&[u8]> = self
            .barcode_indices
            .iter()
            .map(|&i| cluster.read_quals(i))
            .collect();
        let found = self.matcher.find_best(&bases, Some(&quals))?;
        if found.matched {
            let bc = String::from_utf8_lossy(&found.barcode).into_owned();
            if let Some(&idx) = self.key_to_row.get(bc.as_str()) {
                self.counts[idx].add_match(found.mismatches, cluster.pf);
            }
            Ok(Some(bc))
        } else {
            self.no_match.reads += 1;
            self.no_match.pf_reads += i64::from(cluster.pf);
            Ok(None)
        }
    }

    /// Finalize and return the `BarcodeMetric` rows (barcodes in order, then
    /// the no-match row).
    ///
    /// Picard 3.5.0's `BarcodeExtractor` constructor allocates a fresh internal
    /// `noMatch` object rather than keeping the `ExtractBarcodesProgram`'s
    /// `noMatchMetric`, so `finalizeMetrics` in `IlluminaBasecallsToFastq` and
    /// `IlluminaBasecallsToSam` always sees zero counts on the no-match row.
    pub fn finalize_rows(&self) -> Vec<Row> {
        let mut rows: Vec<Row> = self
            .barcodes
            .iter()
            .zip(self.counts.iter())
            .map(|(bc, &c)| Row::new(bc, c))
            .collect();
        let mut no_match = Row::new(&self.no_match_barcode, Counts::default());
        extract_illumina_barcodes::finalize_metrics(&mut rows, &mut no_match);
        rows.push(no_match);
        rows
    }

    /// Write `METRICS_FILE` via `AtomicFile` (when `METRICS_FILE` was given).
    pub fn write_metrics(&self, path: &Path, command: &str) -> Result<MetricsOutput> {
        let rows = self.finalize_rows();
        let output = MetricsOutput::from_rows(&rows, None);
        let atomic = crate::cleanup::AtomicFile::new(path);
        let mut file = atomic.create().map_err(|source| Error::Output {
            path: path.to_path_buf(),
            source,
        })?;
        output
            .write(output.headers(command), &mut file)
            .map_err(|source| Error::Output {
                path: path.to_path_buf(),
                source,
            })?;
        drop(file);
        atomic.commit().map_err(|source| Error::Output {
            path: path.to_path_buf(),
            source,
        })?;
        Ok(output)
    }
}

/// Configuration for `BasecallsPlan`.
pub struct BasecallsConfig<'a> {
    pub basecalls_dir: &'a Path,
    pub barcodes_dir: Option<&'a Path>,
    pub lanes: &'a [i32],
    pub read_structure: &'a ReadStructure,
    pub demultiplex: bool,
    pub match_barcodes_inline: bool,
    pub first_tile: Option<i32>,
    pub tile_limit: Option<i32>,
    pub apply_eamss_filter: bool,
    pub include_non_pf_reads: bool,
    pub ignore_unexpected_barcodes: bool,
    pub sort: bool,
}

/// Prepared factories and tile list for one conversion run.
pub struct BasecallsPlan {
    pub factories: Vec<Factory>,
    pub tiles: Vec<i32>,
    pub output_descriptors: Vec<(u32, Kind)>,
}

impl BasecallsPlan {
    /// `BasecallsConverter` constructor: build one `Factory` per lane, union
    /// tiles in `TILE_NUMBER_COMPARATOR` order, and apply `FIRST_TILE` /
    /// `TILE_LIMIT`.
    pub fn new(cfg: &BasecallsConfig<'_>) -> Result<Self> {
        let read_barcodes = cfg.read_structure.has_sample_barcode()
            && cfg.demultiplex
            && !cfg.match_barcodes_inline;
        let data_types: &[DataType] = if read_barcodes {
            &[
                DataType::BaseCalls,
                DataType::QualityScores,
                DataType::Position,
                DataType::PF,
                DataType::Barcodes,
            ]
        } else {
            &[
                DataType::BaseCalls,
                DataType::QualityScores,
                DataType::Position,
                DataType::PF,
            ]
        };
        let bc_dir = if cfg.match_barcodes_inline && cfg.demultiplex {
            None
        } else {
            Some(cfg.barcodes_dir.unwrap_or(cfg.basecalls_dir))
        };

        let mut factories = Vec::with_capacity(cfg.lanes.len());
        let mut all_tiles = BTreeSet::new();
        for &lane in cfg.lanes {
            let factory = Factory::new(
                cfg.basecalls_dir,
                bc_dir,
                lane,
                cfg.read_structure,
                data_types,
            )?
            .read_cbcl_barcodes(bc_dir.is_some())
            .apply_eamss(cfg.apply_eamss_filter);
            for &t in factory.tiles() {
                all_tiles.insert(t);
            }
            factories.push(factory);
        }
        let mut tiles: Vec<i32> = all_tiles.into_iter().collect();
        sort_tiles(&mut tiles)?;

        // BasecallsConverter.setTileLimits
        if let Some(first) = cfg.first_tile {
            if let Some(pos) = tiles.iter().position(|&t| t == first) {
                tiles = tiles.split_off(pos);
            } else {
                return Err(picard(format!(
                    "firstTile={first}, but that tile was not found."
                )));
            }
        }
        if let Some(limit) = cfg.tile_limit {
            if limit < 0 {
                return Err(named(format!(
                    "IllegalArgumentException: toIndex = {limit}"
                )));
            }
            let limit = limit as usize;
            if tiles.len() > limit {
                tiles.truncate(limit);
            }
        }
        let output_descriptors = factories
            .first()
            .map(|f| f.output_descriptors().to_vec())
            .unwrap_or_else(|| cfg.read_structure.output_descriptors());
        Ok(Self {
            factories,
            tiles,
            output_descriptors,
        })
    }

    /// Process every selected tile, routing clusters to barcode keys in
    /// `expected_keys`, sorting per-tile per-barcode when `sort == true`
    /// (outer tile, inner lane — matching `SortedBasecallsConverter`) or
    /// streaming unsorted (outer lane, inner tile — matching
    /// `UnsortedBasecallsConverter`).
    ///
    /// `sink` receives `(barcode_key, cluster)` in exact output order.
    #[allow(clippy::too_many_arguments)]
    pub fn process<F, K>(
        &self,
        demultiplex: bool,
        include_non_pf_reads: bool,
        ignore_unexpected_barcodes: bool,
        sort: bool,
        expected_keys: &HashMap<Option<String>, usize>,
        mut inline: Option<&mut InlineMatcher>,
        sort_key: K,
        mut sink: F,
    ) -> Result<()>
    where
        K: Fn(&OwnedCluster) -> String,
        F: FnMut(usize, OwnedCluster) -> Result<()>,
    {
        if sort {
            for &tile in &self.tiles {
                let mut buckets: Vec<Vec<(String, OwnedCluster)>> =
                    vec![Vec::new(); expected_keys.len()];
                for factory in &self.factories {
                    if !factory.tiles().contains(&tile) {
                        continue;
                    }
                    let lane = factory.lane();
                    let lengths = factory.lengths().to_vec();
                    let mut reader = factory.open(tile, None)?;
                    while let Some(cluster) = reader.next_cluster()? {
                        if !include_non_pf_reads && !cluster.pf {
                            continue;
                        }
                        let mut owned = OwnedCluster::from_borrowed(lane, tile, cluster, &lengths);
                        let key = resolve_barcode(demultiplex, &mut owned, inline.as_deref_mut())?;
                        match expected_keys.get(&key) {
                            Some(&slot) => {
                                let k = sort_key(&owned);
                                buckets[slot].push((k, owned));
                            }
                            None if ignore_unexpected_barcodes => {}
                            None => {
                                return Err(unexpected_barcode_error(key.as_deref()));
                            }
                        }
                    }
                }
                for (slot, mut items) in buckets.into_iter().enumerate() {
                    if items.is_empty() {
                        continue;
                    }
                    items.sort_by(|a, b| a.0.cmp(&b.0));
                    for (_, owned) in items {
                        sink(slot, owned)?;
                    }
                }
            }
        } else {
            for factory in &self.factories {
                let lane = factory.lane();
                let lengths = factory.lengths().to_vec();
                for &tile in &self.tiles {
                    if !factory.tiles().contains(&tile) {
                        continue;
                    }
                    let mut reader = factory.open(tile, None)?;
                    while let Some(cluster) = reader.next_cluster()? {
                        if !include_non_pf_reads && !cluster.pf {
                            continue;
                        }
                        let mut owned = OwnedCluster::from_borrowed(lane, tile, cluster, &lengths);
                        let key = resolve_barcode(demultiplex, &mut owned, inline.as_deref_mut())?;
                        match expected_keys.get(&key) {
                            Some(&slot) => {
                                sink(slot, owned)?;
                            }
                            None if ignore_unexpected_barcodes => {}
                            None => {
                                return Err(unexpected_barcode_error(key.as_deref()));
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

fn resolve_barcode(
    demultiplex: bool,
    cluster: &mut OwnedCluster,
    inline: Option<&mut InlineMatcher>,
) -> Result<Option<String>> {
    if !demultiplex {
        return Ok(None);
    }
    if let Some(matcher) = inline {
        let matched = matcher.match_cluster(cluster)?;
        cluster.barcode = matched.clone();
        Ok(matched)
    } else {
        Ok(cluster.barcode.clone())
    }
}

fn unexpected_barcode_error(barcode: Option<&str>) -> Error {
    let shown = barcode.unwrap_or("null");
    picard(format!(
        "Read records with barcode {shown}, but this barcode was not expected.  \
         (Is it referenced in the parameters file?)"
    ))
}

/// Parse `ADAPTERS_TO_CHECK`, `FIVE_PRIME_ADAPTER` and `THREE_PRIME_ADAPTER`
/// into an `AdapterMarker` (or `None` when no adapters are active).
pub fn parse_adapters(
    names: &[String],
    five_prime: Option<&str>,
    three_prime: Option<&str>,
) -> Result<Option<crate::adapter_clip::AdapterMarker>> {
    use crate::adapter_clip::{
        AdapterMarker, AdapterPair, DEFAULT_MARKER_OPTIONS, IlluminaAdapterPair,
    };
    let mut pairs = Vec::new();
    for name in names {
        let pair = IlluminaAdapterPair::parse(name).ok_or_else(|| {
            Error::Usage(format!("ADAPTERS_TO_CHECK={name}: unknown adapter pair"))
        })?;
        pairs.push(pair.pair());
    }
    if let (Some(five), Some(three)) = (five_prime, three_prime) {
        pairs.push(AdapterPair::custom(five.as_bytes(), three.as_bytes()));
    }
    if pairs.is_empty() {
        return Ok(None);
    }
    Ok(Some(AdapterMarker::new(&pairs, &DEFAULT_MARKER_OPTIONS)?))
}

/// Format an `InputParamsFile` parse error when validating `MULTIPLEX_PARAMS` /
/// `LIBRARY_PARAMS` for `MATCH_BARCODES_INLINE`.
pub fn parse_inline_barcodes(
    path: &Path,
    rs: &ReadStructure,
    messages: &mut Vec<String>,
) -> Result<Vec<Barcode>> {
    let lengths = extract_illumina_barcodes::barcode_lengths(rs);
    let barcodes = extract_illumina_barcodes::barcodes_from_file(path, &lengths, messages)?;
    if barcodes.is_empty() {
        messages.push("No barcodes have been specified.".to_owned());
    }
    Ok(barcodes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn casava18_and_illumina_names() {
        let c = ReadNameEncoder::casava18("M001", "run15", "FC1");
        assert_eq!(
            c.short_name(1, 1101, 100, 200),
            "M001:run15:FC1:1:1101:100:200"
        );
        assert_eq!(
            c.read_name(1, 1101, 100, 200, true, Some("ACGT"), Some(1)),
            "M001:run15:FC1:1:1101:100:200 1:N:0:ACGT"
        );
        assert_eq!(
            c.read_name(1, 1101, 100, 200, false, None, None),
            "M001:run15:FC1:1:1101:100:200 :Y:0:"
        );

        let i = ReadNameEncoder::illumina("run15");
        assert_eq!(i.short_name(1, 1101, 100, 200), "run15:1:1101:100:200");
        assert_eq!(
            i.read_name(1, 1101, 100, 200, true, Some("ACGT"), Some(2)),
            "run15:1:1101:100:200/2"
        );
        assert_eq!(
            i.read_name(1, 1101, 100, 200, false, None, None),
            "run15:1:1101:100:200"
        );
    }

    #[test]
    fn quality_trim_point_matches_htsjdk() {
        assert_eq!(find_quality_trim_point(&[], 15), 0);
        assert_eq!(find_quality_trim_point(&[30, 30, 30], 0), 0);
        assert_eq!(find_quality_trim_point(&[30, 30, 30], 15), 3);
        // Trailing low qualities trimmed to index 2.
        assert_eq!(find_quality_trim_point(&[30, 30, 2, 2, 2], 15), 2);
        // Single low base at end.
        assert_eq!(find_quality_trim_point(&[30, 30, 30, 5], 15), 3);
        // All low qualities trimmed to 0.
        assert_eq!(find_quality_trim_point(&[2, 2, 2], 15), 0);
    }

    #[test]
    fn solexa_noise_filter() {
        assert!(is_solexa_noise(b""));
        assert!(is_solexa_noise(b"AAANN.an"));
        assert!(!is_solexa_noise(b"AAANC"));
        assert!(!is_solexa_noise(b"G"));
    }
}
