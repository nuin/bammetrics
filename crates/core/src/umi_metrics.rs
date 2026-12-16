//! Picard 3.5.0 `UmiMetrics`: one row per library of the UMI-aware
//! duplicate marking (`UmiAwareMarkDuplicatesWithMateCigar`).
//!
//! Each `N`-free UMI read is an observation: the observed UMI and the
//! family's assigned (inferred) UMI each go into a `Histogram<String>`, a
//! `TreeMap` in `String` order, and the observed bases (dashes included)
//! and base errors (Hamming distance to the inferred UMI) add up. A UMI
//! with an upper-case `N` only counts in `PCT_UMI_WITH_N`.
//!
//! `calculateDerivedFields` as observed on OpenJDK 27:
//! * the entropies are `Collectors.summingDouble` over the histogram in key
//!   order: a Kahan sum whose result is `sum - compensation` (JDK 18 on),
//!   divided by `Math.log(4.0)`;
//! * `UMI_BASE_QUALITIES` is `QualityUtil.getPhredScoreFromErrorProbability`,
//!   an `(int) Math.round`: 0 errors give `+Infinity`, `Long.MAX_VALUE`,
//!   whose low 32 bits print `-1`; 0 over 0 gives NaN, which rounds to 0;
//! * `PCT_UMI_WITH_N` of no UMI at all is 0 over 0 and prints `?`.
//!
//! The rows come out in the order of the tool's `HashMap<String,
//! UmiMetrics>`, filled by `computeIfAbsent` as each duplicate set names its
//! library; the null library hashes to 0.

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::metric::{MetricRow, MetricsOutput, Value};

/// The counts of one library.
#[derive(Clone, Debug, Default)]
pub struct UmiMetrics {
    /// `MEAN_UMI_LENGTH`: the length (dashes left out) of the first
    /// `N`-free UMI of the run when it fell in this library, else 0.
    pub mean_umi_length: f64,
    pub observed_base_errors: u64,
    pub duplicate_sets_ignoring_umi: u64,
    pub duplicate_sets_with_umi: u64,
    observed: BTreeMap<String, u64>,
    inferred: BTreeMap<String, u64>,
    observed_umi_bases: u64,
    without_ns: u64,
    with_ns: u64,
}

impl UmiMetrics {
    /// `addUmiObservation` plus the base errors the iterator adds: one
    /// `N`-free UMI `current` of a family whose assigned UMI is `inferred`.
    pub fn observe(&mut self, current: &str, inferred: &str) -> Result<()> {
        self.observed_base_errors += hamming(current, inferred)? as u64;
        *self.observed.entry(current.to_owned()).or_default() += 1;
        *self.inferred.entry(inferred.to_owned()).or_default() += 1;
        self.observed_umi_bases += current.chars().count() as u64;
        self.without_ns += 1;
        Ok(())
    }

    /// `addUmiObservationN`.
    pub fn observe_n(&mut self) {
        self.with_ns += 1;
    }

    /// The row after `calculateDerivedFields`.
    pub fn row(&self, library: Option<&str>) -> Row {
        let with_ns = self.with_ns as f64;
        Row {
            library: library.map(str::to_owned),
            mean_umi_length: self.mean_umi_length,
            observed_unique_umis: self.observed.len() as u64,
            inferred_unique_umis: self.inferred.len() as u64,
            observed_base_errors: self.observed_base_errors,
            duplicate_sets_ignoring_umi: self.duplicate_sets_ignoring_umi,
            duplicate_sets_with_umi: self.duplicate_sets_with_umi,
            observed_umi_entropy: effective_number_of_bases(&self.observed),
            inferred_umi_entropy: effective_number_of_bases(&self.inferred),
            umi_base_qualities: umi_base_qualities(
                self.observed_base_errors,
                self.observed_umi_bases,
            ),
            pct_umi_with_n: with_ns / (with_ns + self.without_ns as f64),
        }
    }
}

/// htsjdk `StringUtil.hammingDistance`.
pub fn hamming(a: &str, b: &str) -> Result<usize> {
    let (a, b): (Vec<u16>, Vec<u16>) = (a.encode_utf16().collect(), b.encode_utf16().collect());
    if a.len() != b.len() {
        return Err(Error::Metric(format!(
            "Attempted to determine Hamming distance of strings with differing lengths. The \
             first string has length {} and the second string has length {}.",
            a.len(),
            b.len()
        )));
    }
    Ok(a.iter().zip(&b).filter(|(x, y)| x != y).count())
}

/// `UmiMetrics.effectiveNumberOfBases`: the entropy of the histogram in
/// base 4. The total is a plain sum in key order; the entropy terms go
/// through `Collectors.summingDouble`.
pub fn effective_number_of_bases(histogram: &BTreeMap<String, u64>) -> f64 {
    let total: f64 = histogram.values().fold(0.0, |sum, &v| sum + v as f64);
    let (mut sum, mut compensation, mut simple) = (0.0f64, 0.0f64, 0.0f64);
    for &count in histogram.values() {
        let p = count as f64 / total;
        let value = -p * p.ln();
        // `Collectors.sumWithCompensation`.
        let tmp = value - compensation;
        let velvel = sum + tmp;
        compensation = (velvel - sum) - tmp;
        sum = velvel;
        simple += value;
    }
    // `Collectors.computeFinalSum`.
    let tmp = sum - compensation;
    let entropy = if tmp.is_nan() && simple.is_infinite() {
        simple
    } else {
        tmp
    };
    entropy / 4.0f64.ln()
}

/// `QualityUtil.getPhredScoreFromErrorProbability(errors / bases)` stored
/// in a double: `(int) Math.round(-10 * log10(p))`.
pub fn umi_base_qualities(errors: u64, bases: u64) -> f64 {
    let p = errors as f64 / bases as f64;
    f64::from(java_round(-10.0 * p.log10()) as i32)
}

/// `Math.round(double)`: the closest `long`, ties up, NaN 0, saturating.
fn java_round(x: f64) -> i64 {
    let floor = x.floor();
    let rounded = if x - floor >= 0.5 { floor + 1.0 } else { floor };
    rounded as i64
}

/// One `UmiMetrics` row.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    /// `None` for a read group without `LB`: an empty field.
    pub library: Option<String>,
    pub mean_umi_length: f64,
    pub observed_unique_umis: u64,
    pub inferred_unique_umis: u64,
    pub observed_base_errors: u64,
    pub duplicate_sets_ignoring_umi: u64,
    pub duplicate_sets_with_umi: u64,
    pub observed_umi_entropy: f64,
    pub inferred_umi_entropy: f64,
    pub umi_base_qualities: f64,
    pub pct_umi_with_n: f64,
}

impl MetricRow for Row {
    const CLASS: &'static str = "picard.sam.markduplicates.UmiMetrics";
    const COLUMNS: &'static [&'static str] = &[
        "LIBRARY",
        "MEAN_UMI_LENGTH",
        "OBSERVED_UNIQUE_UMIS",
        "INFERRED_UNIQUE_UMIS",
        "OBSERVED_BASE_ERRORS",
        "DUPLICATE_SETS_IGNORING_UMI",
        "DUPLICATE_SETS_WITH_UMI",
        "OBSERVED_UMI_ENTROPY",
        "INFERRED_UMI_ENTROPY",
        "UMI_BASE_QUALITIES",
        "PCT_UMI_WITH_N",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            self.library.clone().map_or(Value::Null, Value::Str),
            Value::Float(self.mean_umi_length),
            Value::Int(self.observed_unique_umis as i64),
            Value::Int(self.inferred_unique_umis as i64),
            Value::Int(self.observed_base_errors as i64),
            Value::Int(self.duplicate_sets_ignoring_umi as i64),
            Value::Int(self.duplicate_sets_with_umi as i64),
            Value::Float(self.observed_umi_entropy),
            Value::Float(self.inferred_umi_entropy),
            Value::Float(self.umi_base_qualities),
            Value::Float(self.pct_umi_with_n),
        ]
    }
}

/// The `UMI_METRICS_FILE`: `by_library` in the order each library was
/// first added, written in the `HashMap` order `computeIfAbsent` leaves.
pub fn rows(by_library: Vec<(Option<String>, UmiMetrics)>) -> MetricsOutput {
    let hashes: Vec<i32> = by_library
        .iter()
        .map(|(library, _)| library.as_deref().map_or(0, crate::java::string_hash_code))
        .collect();
    // A tree bin needs 8 libraries in one bin of a table of 64 slots or
    // more; insertion order stands in for its order.
    let order = crate::java::compute_if_absent_order(&hashes)
        .unwrap_or_else(|| (0..hashes.len()).collect());
    let rows: Vec<Row> = order
        .into_iter()
        .map(|i| by_library[i].1.row(by_library[i].0.as_deref()))
        .collect();
    MetricsOutput::from_rows(&rows, None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::metrics_file::format_double;

    fn histogram(counts: &[(&str, u64)]) -> BTreeMap<String, u64> {
        counts.iter().map(|&(k, v)| (k.to_owned(), v)).collect()
    }

    /// The observed and inferred histograms of probe `a_mi` give Picard's
    /// `1.626153` and `1.45779`.
    #[test]
    fn entropy_kahan_matches_probe() {
        let observed = histogram(&[
            ("AACCAA", 1),
            ("AACGAA", 1),
            ("AAAAAA", 7),
            ("AAAAAT", 1),
            ("AAAATT", 2),
            ("ATCCAA", 1),
            ("CCCCCA", 4),
            ("CCCCCC", 4),
            ("GGGGGG", 1),
            ("GGGGGT", 1),
            ("TTTTTA", 1),
            ("TTTTTT", 1),
            ("nAAAAA", 1),
        ]);
        assert_eq!(
            format_double(effective_number_of_bases(&observed)),
            "1.626153"
        );
        let inferred = histogram(&[
            ("AACGAA", 3),
            ("AAAAAA", 7),
            ("AAAATT", 2),
            ("CCCCCA", 4),
            ("CCCCCC", 4),
            ("GGGGGG", 2),
            ("TTTTTA", 1),
            ("TTTTTT", 1),
            ("nAAAAA", 2),
        ]);
        assert_eq!(
            format_double(effective_number_of_bases(&inferred)),
            "1.45779"
        );
        assert_eq!(effective_number_of_bases(&BTreeMap::new()), 0.0);
    }

    #[test]
    fn base_qualities_traps() {
        assert_eq!(umi_base_qualities(0, 30), -1.0);
        assert!(umi_base_qualities(0, 0) == 0.0);
        assert_eq!(umi_base_qualities(1, 18), 13.0);
        assert_eq!(umi_base_qualities(10, 78), 9.0);
        assert_eq!(java_round(0.499_999_999_999_999_94), 0);
        assert_eq!(java_round(-2.5), -2);
        assert_eq!(java_round(f64::NAN), 0);
        assert_eq!(java_round(f64::INFINITY), i64::MAX);
    }

    #[test]
    fn hamming_counts_dash_and_case() {
        assert_eq!(hamming("AC-GTA", "AC-GTT").unwrap(), 1);
        assert_eq!(hamming("nAAAAA", "NAAAAA").unwrap(), 1);
        assert_eq!(hamming("NNA", "NNA").unwrap(), 0);
        assert_eq!(
            hamming("AAA", "AAAA").unwrap_err().to_string(),
            "Attempted to determine Hamming distance of strings with differing lengths. The \
             first string has length 3 and the second string has length 4."
        );
    }

    #[test]
    fn no_umi_prints_question_mark() {
        let metrics = UmiMetrics {
            duplicate_sets_ignoring_umi: 2,
            duplicate_sets_with_umi: 2,
            ..UmiMetrics::default()
        };
        let text: Vec<String> = metrics
            .row(Some("L1"))
            .values()
            .iter()
            .map(Value::picard_text)
            .collect();
        assert_eq!(text.join(" "), "L1 0 0 0 0 2 2 0 0 0 ?");
    }
}
