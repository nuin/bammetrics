//! The walk of `CollectIndependentReplicateMetrics.doWork` over the
//! duplicate sets, ported line by line with its quirks: the histograms and
//! the confusion matrix are global while the counts are per locus, a set is
//! given to the current site whether or not it covers it, the last locus
//! is merged without its evidence check, and `nThreeAllelesSites` may count
//! one bad locus twice.

use std::collections::BTreeMap;
use std::sync::Arc;

use super::Options;
use super::sites::Site;
use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::histogram::Histogram;
use crate::metric::{HistogramSection, HistogramSeries, MetricRow, MetricsOutput, Value};
use crate::metrics_file::KeyClass;
use crate::umi_graph::{binary_tag, string_attribute};

const PAIRED: u16 = 0x1;
const FIRST_OF_PAIR: u16 = 0x40;

/// The Integer fields of `IndependentReplicateMetric`, in Picard's order.
pub const COUNT_COLUMNS: [&str; 25] = [
    "nSites",
    "nThreeAllelesSites",
    "nTotalReads",
    "nDuplicateSets",
    "nExactlyTriple",
    "nExactlyDouble",
    "nReadsInBigSets",
    "nDifferentAllelesBiDups",
    "nReferenceAllelesBiDups",
    "nAlternateAllelesBiDups",
    "nDifferentAllelesTriDups",
    "nMismatchingAllelesBiDups",
    "nReferenceAllelesTriDups",
    "nAlternateAllelesTriDups",
    "nMismatchingAllelesTriDups",
    "nReferenceReads",
    "nAlternateReads",
    "nMismatchingUMIsInDiffBiDups",
    "nMatchingUMIsInDiffBiDups",
    "nMismatchingUMIsInSameBiDups",
    "nMatchingUMIsInSameBiDups",
    "nMismatchingUMIsInCoOrientedBiDups",
    "nMismatchingUMIsInContraOrientedBiDups",
    "nBadBarcodes",
    "nGoodBarcodes",
];

const N_SITES: usize = 0;
const N_THREE_ALLELES_SITES: usize = 1;
const N_TOTAL_READS: usize = 2;
const N_DUPLICATE_SETS: usize = 3;
const N_EXACTLY_TRIPLE: usize = 4;
const N_EXACTLY_DOUBLE: usize = 5;
const N_READS_IN_BIG_SETS: usize = 6;
const N_DIFFERENT_BI: usize = 7;
const N_REFERENCE_BI: usize = 8;
const N_ALTERNATE_BI: usize = 9;
const N_DIFFERENT_TRI: usize = 10;
const N_MISMATCHING_BI: usize = 11;
const N_REFERENCE_TRI: usize = 12;
const N_ALTERNATE_TRI: usize = 13;
const N_MISMATCHING_TRI: usize = 14;
const N_REFERENCE_READS: usize = 15;
const N_ALTERNATE_READS: usize = 16;
const N_MISMATCHING_UMIS_DIFF: usize = 17;
const N_MATCHING_UMIS_DIFF: usize = 18;
const N_MISMATCHING_UMIS_SAME: usize = 19;
const N_MATCHING_UMIS_SAME: usize = 20;
const N_MISMATCHING_UMIS_CO: usize = 21;
const N_MISMATCHING_UMIS_CONTRA: usize = 22;
const N_BAD_BARCODES: usize = 23;
const N_GOOD_BARCODES: usize = 24;

/// The Double fields, derived by `calculateDerivedFields`.
pub const RATE_COLUMNS: [&str; 10] = [
    "biSiteHeterogeneityRate",
    "triSiteHeterogeneityRate",
    "biSiteHomogeneityRate",
    "triSiteHomogeneityRate",
    "independentReplicationRateFromBiDups",
    "independentReplicationRateFromTriDups",
    "pSameUmiInIndependentBiDup",
    "pSameAlleleWhenMismatchingUmi",
    "independentReplicationRateFromUmi",
    "replicationRateFromReplicateSets",
];

const COLUMNS: [&str; 35] = {
    let mut all = [""; 35];
    let mut i = 0;
    while i < 25 {
        all[i] = COUNT_COLUMNS[i];
        i += 1;
    }
    while i < 35 {
        all[i] = RATE_COLUMNS[i - 25];
        i += 1;
    }
    all
};

/// One `IndependentReplicateMetric`: 25 Java `int` counts, then the ten
/// rates.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub counts: [i32; 25],
    pub rates: [f64; 10],
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.analysis.replicates.IndependentReplicateMetric";
    const COLUMNS: &'static [&'static str] = &COLUMNS;

    fn values(&self) -> Vec<Value> {
        self.counts
            .iter()
            .map(|&n| Value::Int(i64::from(n)))
            .chain(self.rates.iter().map(|&r| Value::Float(r)))
            .collect()
    }
}

/// `calculateDerivedFields`, as written: `int` sums, then a `double`
/// division (0/0 is NaN), and `numberOfBigSets` subtracting
/// `nExactlyDouble` twice.
fn derived(c: &[i32; 25]) -> [f64; 10] {
    let ratio = |num: i32, den: i32| f64::from(num) / f64::from(den);
    let bi_het = ratio(
        c[N_DIFFERENT_BI],
        c[N_DIFFERENT_BI]
            .wrapping_add(c[N_ALTERNATE_BI])
            .wrapping_add(c[N_REFERENCE_BI]),
    );
    let bi_hom = 1.0 - bi_het;
    let tri_het = ratio(
        c[N_DIFFERENT_TRI],
        c[N_DIFFERENT_TRI]
            .wrapping_add(c[N_ALTERNATE_TRI])
            .wrapping_add(c[N_REFERENCE_TRI]),
    );
    let tri_hom = 1.0 - tri_het;
    let p_same_umi = ratio(
        c[N_MATCHING_UMIS_DIFF],
        c[N_MISMATCHING_UMIS_DIFF].wrapping_add(c[N_MATCHING_UMIS_DIFF]),
    );
    let p_same_allele = ratio(
        c[N_MISMATCHING_UMIS_SAME],
        c[N_MISMATCHING_UMIS_SAME].wrapping_add(c[N_MISMATCHING_UMIS_DIFF]),
    );
    let from_umi = ratio(
        c[N_MISMATCHING_UMIS_DIFF].wrapping_add(c[N_MISMATCHING_UMIS_SAME]),
        c[N_EXACTLY_DOUBLE],
    );
    let big_sets = c[N_DUPLICATE_SETS]
        .wrapping_sub(c[N_EXACTLY_DOUBLE])
        .wrapping_sub(c[N_EXACTLY_DOUBLE]);
    let replication = ratio(
        c[N_EXACTLY_DOUBLE]
            .wrapping_add(c[N_EXACTLY_TRIPLE].wrapping_mul(2))
            .wrapping_add(c[N_READS_IN_BIG_SETS])
            .wrapping_sub(big_sets),
        c[N_TOTAL_READS],
    );
    [
        bi_het,
        tri_het,
        bi_hom,
        tri_hom,
        2.0 * bi_het,
        2.0 * (1.0 - tri_hom.sqrt()),
        p_same_umi,
        p_same_allele,
        from_umi,
        replication,
    ]
}

/// What the walk does after a set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Flow {
    Continue,
    /// No site is left (Picard's `break` on a null interval), or
    /// `STOP_AFTER` sets have been examined.
    Stop,
}

/// `SetClassification`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Mismatching,
    Different,
    Reference,
    Alternate,
}

fn classify(n_ref: i32, n_alt: i32, n_other: i32) -> Class {
    if n_other != 0 {
        Class::Mismatching
    } else if n_alt > 0 && n_ref > 0 {
        Class::Different
    } else if n_ref == 0 {
        Class::Alternate
    } else {
        Class::Reference
    }
}

/// `QueryInterval`: contig index, start, end.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Interval {
    contig: i32,
    start: i32,
    end: i32,
}

impl Interval {
    /// `QueryInterval.compareTo`, Java `int` subtraction included.
    fn compare(&self, other: &Self) -> i32 {
        let c = self.contig.wrapping_sub(other.contig);
        if c != 0 {
            return c;
        }
        let c = self.start.wrapping_sub(other.start);
        if c != 0 {
            c
        } else if self.end == other.end {
            0
        } else if self.end == 0 {
            1
        } else if other.end == 0 {
            -1
        } else {
            self.end.wrapping_sub(other.end)
        }
    }

    /// `QueryInterval.overlaps`: an end of 0 reaches the contig's end.
    fn overlaps(&self, other: &Self) -> bool {
        let end = |e: i32| if e == 0 { i32::MAX } else { e };
        self.contig == other.contig && self.start <= end(other.end) && other.start <= end(self.end)
    }

    /// `isCleanlyBefore`.
    fn cleanly_before(&self, other: &Self) -> bool {
        !self.overlaps(other) && self.compare(other) < 0
    }
}

/// The interval of a mapped record: `(getReferenceIndex, getStart,
/// getEnd)`.
fn record_interval(record: &RawRecord) -> Interval {
    let start = record.alignment_start();
    Interval {
        contig: record.reference_id(),
        start,
        end: start
            .wrapping_add(record.reference_length())
            .wrapping_sub(1),
    }
}

/// `getReadPositionAtReferencePosition(pos)`: the 1-based read position of
/// the reference base `pos` inside an alignment block (`M`, `=`, `X`), 0 in
/// a deletion, a skip or outside the blocks.
fn read_position_at(record: &RawRecord, pos: i32) -> i64 {
    if pos <= 0 {
        return 0;
    }
    let pos = i64::from(pos);
    let mut reference = i64::from(record.alignment_start());
    let mut read: i64 = 1;
    for (len, op) in record.cigar() {
        let len = i64::from(len);
        match op {
            // M, =, X
            0 | 7 | 8 => {
                if reference + len - 1 >= pos {
                    return if pos < reference {
                        0
                    } else {
                        pos - reference + read
                    };
                }
                read += len;
                reference += len;
            }
            // I, S
            1 | 4 => read += len,
            // D, N
            2 | 3 => reference += len,
            _ => {}
        }
    }
    0
}

/// `Allele.create(byte)` then its bases: the read base upper case, or
/// htsjdk's error for a base no allele holds.
fn read_allele(base: u8) -> Result<u8> {
    match base {
        b'.' | b'*' => Ok(base),
        b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' => {
            Ok(base.to_ascii_uppercase())
        }
        other => Err(Error::Metric(format!(
            "Illegal base [{}] seen in the allele",
            char::from(other)
        ))),
    }
}

/// An `Integer` option given `null`: Picard's `NullPointerException` at
/// the point it unboxes it.
pub(super) fn null_option(name: &str) -> Error {
    Error::Metric(format!(
        "{name}=null: Picard fails here with a NullPointerException"
    ))
}

/// A tag name option: its two bytes, or the error htsjdk gives the first
/// time it reads the tag.
fn tag_name(option: &str, value: Option<&str>) -> Result<(String, [u8; 2])> {
    let name = value.ok_or_else(|| null_option(option))?;
    Ok((name.to_owned(), binary_tag(name)?))
}

/// `getStringAttribute(tag)`, `""` without the tag.
fn string_or_empty(record: &RawRecord, option: &str, value: Option<&str>) -> Result<String> {
    let (name, tag) = tag_name(option, value)?;
    Ok(string_attribute(record, tag, &name)?.unwrap_or_default())
}

/// `calculateEditDistance`: the Hamming distance as a Java `byte`.
fn edit_distance(lhs: &str, rhs: &str) -> Result<i8> {
    let (a, b): (Vec<char>, Vec<char>) = (lhs.chars().collect(), rhs.chars().collect());
    if a.len() != b.len() {
        return Err(Error::Metric(format!(
            "lengths of strings must equal, found '{lhs}' and '{rhs}'."
        )));
    }
    Ok(a.iter()
        .zip(&b)
        .fold(0i8, |n, (x, y)| if x == y { n } else { n.wrapping_add(1) }))
}

/// The confusion matrix: the count and the edit distance of each pair of
/// UMIs, keyed in `ComparableTuple` order (the first text, then the second,
/// by UTF-16 unit; one character per byte here).
pub type Matrix = BTreeMap<(String, String), (u64, i8)>;

/// The walk's state between sets.
pub struct Walk {
    sites: Vec<Site>,
    next_site: usize,
    query: Option<usize>,
    metric: [i32; 25],
    locus: [i32; 25],
    use_locus: bool,
    new_locus: bool,
    sets: i64,
    allele_balance: Histogram,
    diff: Histogram,
    same: Histogram,
    matrix: Matrix,
    minimum_bq: Option<i32>,
    stop_after: Option<i32>,
    barcode_tag: Option<String>,
    barcode_bq: Option<String>,
    minimum_barcode_bq: Option<i32>,
    progress_interval: i32,
}

/// What the walk leaves: the row and the files' histograms.
#[derive(Clone, Debug)]
pub struct Report {
    pub row: Row,
    pub allele_balance: Histogram,
    pub diff: Histogram,
    pub same: Histogram,
    pub matrix: Matrix,
}

fn site_interval(site: &Site) -> Interval {
    Interval {
        contig: i32::try_from(site.contig).unwrap_or(i32::MAX),
        start: site.pos,
        end: site.end,
    }
}

impl Walk {
    pub fn new(sites: Vec<Site>, opts: &Options) -> Self {
        Self {
            sites,
            next_site: 0,
            query: None,
            metric: [0; 25],
            locus: [0; 25],
            use_locus: true,
            new_locus: false,
            sets: 0,
            allele_balance: Histogram::new(),
            diff: Histogram::new(),
            same: Histogram::new(),
            matrix: Matrix::new(),
            minimum_bq: opts.minimum_bq,
            stop_after: opts.stop_after,
            barcode_tag: opts.barcode_tag.clone(),
            barcode_bq: opts.barcode_bq.clone(),
            minimum_barcode_bq: opts.minimum_barcode_bq,
            progress_interval: opts.progress_interval,
        }
    }

    fn merge_locus(&mut self) {
        for (total, n) in self.metric.iter_mut().zip(self.locus) {
            *total = total.wrapping_add(n);
        }
    }

    /// One duplicate set, its records in `getRecords()` order; the first
    /// is the representative.
    pub fn set(&mut self, set: &[&RawRecord]) -> Result<Flow> {
        let Some(representative) = set.first() else {
            return Ok(Flow::Continue);
        };
        let rep = record_interval(representative);
        // `ProgressLogger.record`: `++processed % n`.
        if self.progress_interval == 0 {
            return Err(Error::Metric(
                "PROGRESS_STEP_INTERVAL=0: Picard divides by it at the first duplicate set"
                    .to_owned(),
            ));
        }
        self.sets += 1;
        let current = |walk: &Self| walk.query.map(|i| site_interval(&walk.sites[i]));
        if !self.use_locus || current(self).is_some_and(|q| q.cleanly_before(&rep)) {
            if !self.use_locus {
                self.metric[N_THREE_ALLELES_SITES] =
                    self.metric[N_THREE_ALLELES_SITES].wrapping_add(1);
            }
            self.query = None;
        }
        while self.next_site < self.sites.len()
            && current(self).is_none_or(|q| q.cleanly_before(&rep))
        {
            if self.locus[N_REFERENCE_READS] == 0 || self.locus[N_ALTERNATE_READS] == 0 {
                self.use_locus = false;
            }
            if self.use_locus && self.new_locus {
                self.merge_locus();
                let alt = f64::from(self.locus[N_ALTERNATE_READS]);
                let reference = f64::from(self.locus[N_REFERENCE_READS]);
                // `(byte) Math.round(...)`.
                let balance = (100.0 * (alt + 0.5) / (alt + reference + 1.0) + 0.5).floor();
                self.allele_balance
                    .increment(i64::from(balance as i64 as i8));
                self.new_locus = false;
            }
            self.query = Some(self.next_site);
            self.next_site += 1;
            self.locus = [0; 25];
            self.locus[N_SITES] = 1;
            self.use_locus = true;
        }
        self.new_locus = true;
        let Some(query) = self.query else {
            return Ok(Flow::Stop);
        };
        let site = self.sites[query];
        let size = i32::try_from(set.len()).unwrap_or(i32::MAX);
        let locus = &mut self.locus;
        locus[N_TOTAL_READS] = locus[N_TOTAL_READS].wrapping_add(size);
        if size > 1 {
            locus[N_DUPLICATE_SETS] += 1;
        }
        match size {
            2 => locus[N_EXACTLY_DOUBLE] += 1,
            3 => locus[N_EXACTLY_TRIPLE] += 1,
            s if s > 3 => locus[N_READS_IN_BIG_SETS] = locus[N_READS_IN_BIG_SETS].wrapping_add(s),
            _ => {}
        }

        let (mut n_ref, mut n_alt, mut n_other) = (0i32, 0i32, 0i32);
        for record in set {
            let offset = read_position_at(record, site.pos) - 1;
            if offset == -1 {
                return Ok(Flow::Continue);
            }
            let quality = usize::try_from(offset)
                .ok()
                .and_then(|i| qualities(record).get(i).copied())
                .ok_or_else(|| {
                    Error::Metric(format!(
                        "Read {} has no base qualities (QUAL *) at a het site",
                        String::from_utf8_lossy(record.name())
                    ))
                })?;
            let minimum_bq = self.minimum_bq.ok_or_else(|| null_option("MINIMUM_BQ"))?;
            if i32::from(quality as i8) <= minimum_bq {
                return Ok(Flow::Continue);
            }
            let base = record.bases()[usize::try_from(offset).unwrap_or(0)];
            let allele = read_allele(base)?;
            if allele == site.alleles[0] {
                n_ref += 1;
            } else if allele == site.alleles[1] {
                n_alt += 1;
            } else {
                n_other += 1;
                self.use_locus = false;
            }
        }
        let locus = &mut self.locus;
        locus[N_ALTERNATE_READS] = locus[N_ALTERNATE_READS].wrapping_add(n_alt);
        locus[N_REFERENCE_READS] = locus[N_REFERENCE_READS].wrapping_add(n_ref);
        if size == 1 || size > 3 {
            return Ok(Flow::Continue);
        }
        let class = classify(n_ref, n_alt, n_other);
        if size == 2 {
            self.doubleton(set, class)?;
        } else {
            let slot = match class {
                Class::Mismatching => N_MISMATCHING_TRI,
                Class::Different => N_DIFFERENT_TRI,
                Class::Alternate => N_ALTERNATE_TRI,
                Class::Reference => N_REFERENCE_TRI,
            };
            self.locus[slot] += 1;
        }
        let stop_after = self.stop_after.ok_or_else(|| null_option("STOP_AFTER"))?;
        if stop_after > 0 && self.sets > i64::from(stop_after) {
            return Ok(Flow::Stop);
        }
        Ok(Flow::Continue)
    }

    /// A set of two records that cover the site with good bases.
    fn doubleton(&mut self, set: &[&RawRecord], class: Class) -> Result<()> {
        // `noneMatch` stops at the first record with a low barcode quality.
        let mut use_barcodes = true;
        for record in set {
            let text = string_or_empty(record, "BARCODE_BQ", self.barcode_bq.as_deref())?;
            let mut qualities = Vec::with_capacity(text.len());
            for c in text.chars() {
                if !(33..=126).contains(&u32::from(c)) {
                    return Err(Error::Metric(format!("Invalid fastq character: {c}")));
                }
                qualities.push(i32::from(c as u8 - 33));
            }
            let mut low = false;
            for quality in qualities {
                let minimum = self
                    .minimum_barcode_bq
                    .ok_or_else(|| null_option("MINIMUM_BARCODE_BQ"))?;
                if quality < minimum {
                    low = true;
                    break;
                }
            }
            if low {
                use_barcodes = false;
                break;
            }
        }
        let locus = &mut self.locus;
        if use_barcodes {
            locus[N_GOOD_BARCODES] += 1;
        } else {
            locus[N_BAD_BARCODES] += 1;
        }
        let mut barcodes = Vec::with_capacity(2);
        for record in set {
            barcodes.push(string_or_empty(
                record,
                "BARCODE_TAG",
                self.barcode_tag.as_deref(),
            )?);
        }
        let orientation = |r: &RawRecord| r.flags() & PAIRED == 0 || r.flags() & FIRST_OF_PAIR != 0;
        let multiple_orientations = orientation(set[0]) != orientation(set[1]);
        let distance = edit_distance(&barcodes[0], &barcodes[1])?;
        let locus = &mut self.locus;
        if use_barcodes && distance != 0 {
            let slot = if multiple_orientations {
                N_MISMATCHING_UMIS_CONTRA
            } else {
                N_MISMATCHING_UMIS_CO
            };
            locus[slot] += 1;
        }
        match class {
            Class::Different => {
                locus[N_DIFFERENT_BI] += 1;
                if use_barcodes {
                    self.diff.increment(i64::from(distance));
                    let slot = if distance == 0 {
                        N_MATCHING_UMIS_DIFF
                    } else {
                        N_MISMATCHING_UMIS_DIFF
                    };
                    self.locus[slot] += 1;
                }
            }
            Class::Mismatching => locus[N_MISMATCHING_BI] += 1,
            Class::Alternate | Class::Reference => {
                locus[if class == Class::Alternate {
                    N_ALTERNATE_BI
                } else {
                    N_REFERENCE_BI
                }] += 1;
                if use_barcodes {
                    self.same.increment(i64::from(distance));
                    let [first, second]: [String; 2] = barcodes.try_into().expect("two barcodes");
                    let cell = self.matrix.entry((first, second)).or_insert((0, distance));
                    cell.0 += 1;
                    let slot = if distance == 0 {
                        N_MATCHING_UMIS_SAME
                    } else {
                        N_MISMATCHING_UMIS_SAME
                    };
                    self.locus[slot] += 1;
                }
            }
        }
        Ok(())
    }

    /// After the last set: the last locus merged without its evidence
    /// check, or one more three-allele site; then the rates.
    pub fn finish(mut self) -> Report {
        if self.use_locus && self.new_locus {
            self.merge_locus();
        } else {
            self.metric[N_THREE_ALLELES_SITES] = self.metric[N_THREE_ALLELES_SITES].wrapping_add(1);
        }
        Report {
            row: Row {
                counts: self.metric,
                rates: derived(&self.metric),
            },
            allele_balance: self.allele_balance,
            diff: self.diff,
            same: self.same,
            matrix: self.matrix,
        }
    }
}

/// `getBaseQualities`: empty when the first stored quality is `0xFF` (QUAL
/// `*`).
fn qualities(record: &RawRecord) -> &[u8] {
    let qualities = record.qualities();
    if qualities.first() == Some(&0xFF) {
        &[]
    } else {
        qualities
    }
}

impl Report {
    /// `OUTPUT`: the row and the three `Byte` histograms. `printHistogram`
    /// leaves out an empty one, and the key label is the first non-empty
    /// histogram's.
    pub fn output(&self) -> MetricsOutput {
        let key_label = if self.allele_balance.is_empty() {
            "editDistance"
        } else {
            "alleleBalance"
        };
        let series = [
            ("alleleBalanceCount", &self.allele_balance),
            ("diffAllelesCount", &self.diff),
            ("sameAllelesCount", &self.same),
        ]
        .into_iter()
        .map(|(label, histogram)| HistogramSeries {
            label: label.to_owned(),
            histogram: histogram.clone(),
        })
        .collect();
        MetricsOutput::from_rows(
            std::slice::from_ref(&self.row),
            Some(HistogramSection {
                key_label,
                key_class: KeyClass::Byte,
                series,
            }),
        )
    }

    /// `MATRIX_OUTPUT`: no metrics class, the `ComparableTuple` histograms
    /// `Count` and `EditDistance` under `ConfusionUMI`.
    pub fn matrix_output(&self) -> MetricsOutput {
        let texts: Arc<[String]> = self
            .matrix
            .keys()
            .map(|(a, b)| format!("[{a}, {b}]"))
            .collect();
        let mut count = Histogram::new();
        let mut distance = Histogram::new();
        for (i, (n, ed)) in self.matrix.values().enumerate() {
            let key = i64::try_from(i).unwrap_or(i64::MAX);
            count.increment_by(key, *n as f64);
            distance.increment_by(key, f64::from(*ed));
        }
        MetricsOutput::histogram_only(HistogramSection {
            key_label: "ConfusionUMI",
            key_class: KeyClass::Tuple(texts),
            series: vec![
                HistogramSeries {
                    label: "Count".to_owned(),
                    histogram: count,
                },
                HistogramSeries {
                    label: "EditDistance".to_owned(),
                    histogram: distance,
                },
            ],
        })
    }
}
