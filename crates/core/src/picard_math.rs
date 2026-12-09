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

use crate::java_math::{log10, pow};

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
