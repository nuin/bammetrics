//! The pieces of Picard's `MathUtil`, htsjdk's `QualityUtil` and
//! `HaplotypeProbabilitiesUsingLogLikelihoods` that the fingerprint code
//! computes with, each in Picard's order of evaluation.
//!
//! Every `log10` and `pow` goes through `java_math`, so each value equals the
//! JVM's bit for bit, and every sum starts from 0.0 and runs left to right as
//! Picard's loops do. A LOD is a sum of such values over many blocks; a
//! different order or a last-unit difference moves its 6th printed digit.
//! `tests::no_rust_log10_in_fingerprint` keeps `f64::log10` and `f64::powf`
//! out of this file and `fingerprint/`.

use std::sync::OnceLock;

use crate::java_math::{log, log10, pow};

/// `MathUtil.MAX_PROB_BELOW_ONE`: the largest double below one.
pub const MAX_PROB_BELOW_ONE: f64 = 0.9999999999999999;

/// The floor of the clamp of `pNormalizeLogProbability` and
/// `pNormalizeVector` for three values: `(1 - MAX_PROB_BELOW_ONE) / (3 - 1)`.
const MIN_PROB: f64 = (1.0 - MAX_PROB_BELOW_ONE) / 2.0;

/// `QualityUtil.getErrorProbabilityFromPhredScore`: `1d / Math.pow(10d, q / 10d)`
/// from the table htsjdk fills for q 0 to 100. None above 100, where htsjdk
/// throws `ArrayIndexOutOfBoundsException`.
pub fn error_probability(qual: u8) -> Option<f64> {
    static TABLE: OnceLock<[f64; 101]> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        let mut table = [0.0; 101];
        for (q, cell) in table.iter_mut().enumerate() {
            *cell = 1.0 / pow(10.0, q as f64 / 10.0);
        }
        table
    });
    table.get(usize::from(qual)).copied()
}

/// `MathUtil.indexOfMax`: the first index of the largest value.
pub(crate) fn index_of_max(x: &[f64; 3]) -> usize {
    let mut index = 0;
    let mut max = x[0];
    for (i, &value) in x.iter().enumerate().skip(1) {
        if value > max {
            max = value;
            index = i;
        }
    }
    index
}

/// `Math.log10(MathUtil.sum(MathUtil.getProbabilityFromLog(x)))`: the powers
/// of ten summed from 0.0 left to right, then the logarithm.
pub fn log10_sum_log10(x: &[f64; 3]) -> f64 {
    let mut sum = 0.0;
    for &value in x {
        sum += pow(10.0, value);
    }
    log10(sum)
}

/// `MathUtil.LOG_10_MATH.sum(values)`: the first largest value as the
/// scale, `Math.pow(10, v - scale)` summed from 0.0 left to right, then
/// `log10` of the sum (the `Math.log10` override) plus the scale.
pub fn log10_math_sum(values: &[f64; 3]) -> f64 {
    let scale = values[index_of_max(values)];
    let mut sum = 0.0;
    for &value in values {
        sum += pow(10.0, value - scale);
    }
    log10_value(sum) + scale
}

/// `HaplotypeProbabilitiesUsingLogLikelihoods.setLogLikelihoods`: subtract
/// the first largest value (`subtractMax`), then add `-log10(s)`, where `s` is
/// the sum of the powers of ten of the shifted values.
pub fn set_log_likelihoods(ll: &mut [f64; 3]) {
    let max = ll[index_of_max(ll)];
    let mut shifted = [0.0; 3];
    for (out, &value) in shifted.iter_mut().zip(ll.iter()) {
        *out = value + -max;
    }
    let minus = -log10_sum_log10(&shifted);
    for (out, &value) in ll.iter_mut().zip(shifted.iter()) {
        *out = value + minus;
    }
}

/// The clamp of `pNormalizeLogProbability` and `pNormalizeVector`.
fn clamp(p: f64) -> f64 {
    p.clamp(MIN_PROB, MAX_PROB_BELOW_ONE)
}

/// `MathUtil.pNormalizeLogProbability`: every value raised to the power of
/// ten after a bump that puts the largest at 300, divided by their sum from
/// 0.0, clamped to `[(1 - MAX_PROB_BELOW_ONE) / 2, MAX_PROB_BELOW_ONE]`.
pub fn p_normalize_log_probability(ll: &[f64; 3]) -> [f64; 3] {
    let bump = 300.0 - ll[index_of_max(ll)];
    let mut out = [0.0; 3];
    let mut total = 0.0;
    for (cell, &value) in out.iter_mut().zip(ll.iter()) {
        *cell = pow(10.0, value + bump);
        total += *cell;
    }
    for cell in &mut out {
        *cell = clamp(*cell / total);
    }
    out
}

/// `MathUtil.pNormalizeVector`: each value over the sum from 0.0, clamped as
/// `p_normalize_log_probability` clamps.
pub fn p_normalize_vector(v: &[f64; 3]) -> [f64; 3] {
    let total = sum(v);
    let mut out = [0.0; 3];
    for (cell, &value) in out.iter_mut().zip(v.iter()) {
        *cell = clamp(value / total);
    }
    out
}

/// `MathUtil.pNormalizeVector` of any length: each value over the sum from
/// 0.0, clamped to `[(1 - MAX_PROB_BELOW_ONE) / (len - 1), MAX_PROB_BELOW_ONE]`.
pub fn p_normalize_slice(v: &[f64]) -> Vec<f64> {
    let mut total = 0.0;
    for &value in v {
        total += value;
    }
    let max_p = MAX_PROB_BELOW_ONE;
    let min_p = (1.0 - MAX_PROB_BELOW_ONE) / (v.len() as f64 - 1.0);
    v.iter()
        .map(|&value| {
            let p = value / total;
            if p > max_p {
                max_p
            } else if p < min_p {
                min_p
            } else {
                p
            }
        })
        .collect()
}

/// `MathUtil.klDivergance(measured, distribution)`: both normalized, then
/// `-sum(m[i] * Math.log(d[i] / m[i]))`, the sum from 0.0 left to right. A
/// sum of 0.0 comes back as `-0.0`, which Picard prints `-0`.
///
/// # Panics
///
/// When the lengths differ, where Picard's `validateArg` throws.
pub fn kl_divergence(measured: &[f64], distribution: &[f64]) -> f64 {
    assert_eq!(
        measured.len(),
        distribution.len(),
        "length of measuered and distribution differ"
    );
    let m = p_normalize_slice(measured);
    let d = p_normalize_slice(distribution);
    let mut total = 0.0;
    for (&mi, &di) in m.iter().zip(&d) {
        total += mi * log(di / mi);
    }
    -total
}

/// `MathUtil.LOG_10_MATH.getLogValue(p)`. Picard 3.5.0's `LOG_10_MATH`
/// overrides the base class's `Math.log(p) / log_of_base` with
/// `Math.log10(p)`, so this is `java_math::log10`; the array form calls it
/// per element.
pub fn log10_value(p: f64) -> f64 {
    log10(p)
}

/// htsjdk's `MathUtils.RunningStat`: Welford's mean, one division per value.
#[derive(Default)]
pub(crate) struct RunningStat {
    old_mean: f64,
    new_mean: f64,
    old_sum: f64,
    new_sum: f64,
    count: i64,
}

impl RunningStat {
    pub(crate) fn push(&mut self, x: f64) {
        self.count += 1;
        if self.count == 1 {
            self.old_mean = x;
            self.new_mean = x;
            self.old_sum = 0.0;
        } else {
            self.new_mean = self.old_mean + (x - self.old_mean) / self.count as f64;
            self.new_sum = self.old_sum + (x - self.old_mean) * (x - self.new_mean);
            self.old_mean = self.new_mean;
            self.old_sum = self.new_sum;
        }
    }

    pub(crate) fn mean(&self) -> f64 {
        if self.count > 0 { self.new_mean } else { 0.0 }
    }

    pub(crate) fn variance(&self) -> f64 {
        if self.count > 1 {
            self.new_sum / (self.count - 1) as f64
        } else {
            0.0
        }
    }
}

/// `MathUtil.multiply`: the products index by index.
pub fn multiply(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] * b[0], a[1] * b[1], a[2] * b[2]]
}

/// `MathUtil.sum(double[])`: from 0.0, left to right.
fn sum(v: &[f64; 3]) -> f64 {
    let mut total = 0.0;
    for &value in v {
        total += value;
    }
    total
}

/// `Math.log10(MathUtil.sum(MathUtil.multiply(a, b)))`, as
/// `shiftedLogEvidenceProbabilityUsingGenotypeFrequencies` computes it: the
/// products, their sum from 0.0, then the logarithm.
pub fn log10_dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    log10(sum(&multiply(a, b)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn set_log_likelihoods_keeps_first_max() {
        let mut ll = [-1.5, -0.25, -0.25];
        set_log_likelihoods(&mut ll);
        let shifted = [-1.25, 0.0, 0.0];
        let minus = -log10(pow(10.0, -1.25) + 1.0 + 1.0);
        assert_eq!(ll, [shifted[0] + minus, minus, minus]);
        assert_eq!(index_of_max(&[1.0, 2.0, 2.0]), 1);
        assert_eq!(index_of_max(&[0.0, -0.0, -1.0]), 0);
        let mut equal = [-3.0, -3.0, -7.0];
        set_log_likelihoods(&mut equal);
        assert_eq!(equal[0].to_bits(), equal[1].to_bits());
        assert!(equal[0] < 0.0 && equal[2] < equal[0]);
        let total = pow(10.0, equal[0]) + pow(10.0, equal[1]) + pow(10.0, equal[2]);
        assert!((total - 1.0).abs() < 1e-15);
    }

    #[test]
    fn normalize_clamps() {
        let out = p_normalize_log_probability(&[0.0, -400.0, -400.0]);
        let floor = (1.0 - MAX_PROB_BELOW_ONE) / 2.0;
        assert_eq!(out, [MAX_PROB_BELOW_ONE, floor, floor]);
        let middle = p_normalize_log_probability(&[-1.0, -1.0, -1.0]);
        assert_eq!(middle[0], middle[1]);
        assert_eq!(middle[1], middle[2]);
        assert!((middle[0] - 1.0 / 3.0).abs() < 1e-16);
        let vector = p_normalize_vector(&[1.0, 0.0, 0.0]);
        assert_eq!(vector, [MAX_PROB_BELOW_ONE, floor, floor]);
    }

    #[test]
    fn vector_sums_left_to_right() {
        // (1e16 + 1) + 1 loses both ones; 1e16 + (1 + 1) keeps them.
        let v = [1e16, 1.0, 1.0];
        let left = (1e16 + 1.0) + 1.0;
        assert_ne!(left, 1e16 + (1.0 + 1.0));
        assert_eq!(p_normalize_vector(&v)[0], clamp(1e16 / left));
        assert_eq!(p_normalize_vector(&v)[1], clamp(1.0 / left));
        let dot = log10_dot(&[1e16, 1.0, 1.0], &[1.0, 1.0, 1.0]);
        assert_eq!(dot, log10(left));
        let shift = log10_sum_log10(&[16.0, 0.0, 0.0]);
        assert_eq!(shift, log10((pow(10.0, 16.0) + 1.0) + 1.0));
        assert_eq!(
            multiply(&[2.0, 3.0, 4.0], &[0.5, 2.0, 0.25]),
            [1.0, 6.0, 1.0]
        );
    }

    #[test]
    fn p_normalize_slice_two() {
        let out = p_normalize_slice(&[1.0, 0.0]);
        assert_eq!(out, [MAX_PROB_BELOW_ONE, 1.1102230246251565e-16]);
        assert_eq!(out[1].to_bits(), (1.0 - MAX_PROB_BELOW_ONE).to_bits());
        let three = p_normalize_slice(&[1.0, 0.0, 0.0]);
        assert_eq!(three, p_normalize_vector(&[1.0, 0.0, 0.0]));
        assert_eq!(p_normalize_slice(&[1.0, 3.0]), [0.25, 0.75]);
    }

    #[test]
    fn kl_divergence_minus_zero() {
        // Probe one_het: the hom posteriors against the hom priors
        // normalize to equal vectors, so every log is 0 and the sum
        // negates to -0.
        let kl = kl_divergence(&[0.2, 0.2], &[0.3, 0.3]);
        assert_eq!(kl.to_bits(), (-0.0f64).to_bits());
        let kl = kl_divergence(&[1.0, 1.0, 2.0], &[1.0, 1.0, 2.0]);
        assert_eq!(kl.to_bits(), (-0.0f64).to_bits());
        let m = [0.5, 0.5];
        let d = [0.25, 0.75];
        let expected = -(0.5 * log(0.25 / 0.5) + 0.5 * log(0.75 / 0.5));
        assert_eq!(kl_divergence(&m, &d).to_bits(), expected.to_bits());
    }

    #[test]
    fn log10_value_is_math_log10() {
        for p in [0.5, 0.25, 1e-300, 0.1, 0.9999999999999999] {
            assert_eq!(log10_value(p).to_bits(), log10(p).to_bits());
        }
        assert_eq!(log10_value(0.0), f64::NEG_INFINITY);
    }

    #[test]
    fn running_stat_is_htsjdks() {
        let mut stat = RunningStat::default();
        assert_eq!((stat.mean(), stat.variance()), (0.0, 0.0));
        for x in [1.0, 2.0, 2.0, 7.0] {
            stat.push(x);
        }
        assert_eq!(stat.mean(), 3.0);
        assert_eq!(stat.variance(), 22.0 / 3.0);
        // Welford's division per value, not sum / n.
        let mut stat = RunningStat::default();
        let values = [0.1, 0.2, 0.3];
        for x in values {
            stat.push(x);
        }
        let first: f64 = 0.1;
        let second = first + (0.2 - first) / 2.0;
        let third = second + (0.3 - second) / 3.0;
        assert_eq!(stat.mean().to_bits(), third.to_bits());
    }

    #[test]
    fn no_rust_log10_in_fingerprint() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let mut files = vec![root.join("picard_math.rs")];
        // `fingerprint/` and its subdirectories (the crosscheck tests).
        let mut dirs = vec![root.join("fingerprint")];
        while let Some(dir) = dirs.pop() {
            if !dir.is_dir() {
                continue;
            }
            for entry in std::fs::read_dir(&dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    dirs.push(path);
                } else if path.extension().is_some_and(|e| e == "rs") {
                    files.push(path);
                }
            }
        }
        if root.join("fingerprint.rs").is_file() {
            files.push(root.join("fingerprint.rs"));
        }
        // Comments may quote Java's `Math.log10(`; code lines may not call Rust's.
        let banned = [concat!(".log", "10("), concat!(".pow", "f(")];
        for file in files {
            let text = std::fs::read_to_string(&file).unwrap();
            for line in text
                .lines()
                .filter(|line| !line.trim_start().starts_with("//"))
            {
                for word in banned {
                    assert!(
                        !line.contains(word),
                        "{} calls {word}: {line}",
                        file.display()
                    );
                }
            }
        }
    }
}
