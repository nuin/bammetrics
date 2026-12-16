//! commons-math 3.6.1 `ChiSquareTest.chiSquare(double[], long[])` and
//! `chiSquareTest(double[], long[])` for 2 and 3 categories, the forms
//! CalculateFingerprintMetrics calls. The p-value is `1.0 - cdf`, kept as
//! written: a p near 1e-13 moves in steps of 1.1e-16.
//! `tests::chisq_table` holds both to the JVM on 5,000 vectors.

use std::fmt;

use super::gamma::{GammaError, Shape, regularized_gamma_p};

/// `chiSquare`'s rescale threshold, written `10E-6` in Java: 1e-5.
const RESCALE: f64 = 10E-6;

/// The exceptions of `chiSquare` and `chiSquareTest`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChiSquareError {
    /// `DimensionMismatchException`: fewer than 2 categories, lengths that
    /// differ, or more than 3 categories (a shape this port lacks).
    Dimension,
    /// `NotStrictlyPositiveException`: an expected count at or below 0, or
    /// the shape of a distribution with fewer than 2 categories.
    NotStrictlyPositive(f64),
    /// `NotPositiveException`: a negative observed count.
    Negative(i64),
    /// The regularized gamma function failed (an infinite statistic).
    Gamma(GammaError),
}

impl ChiSquareError {
    /// The simple name of the Java exception class.
    pub fn java_class(&self) -> &'static str {
        match self {
            ChiSquareError::Dimension => "DimensionMismatchException",
            ChiSquareError::NotStrictlyPositive(_) => "NotStrictlyPositiveException",
            ChiSquareError::Negative(_) => "NotPositiveException",
            ChiSquareError::Gamma(e) => e.java_class(),
        }
    }
}

/// A number as `MessageFormat` prints it in these messages: an integral
/// value without a fraction.
fn message_number(x: f64) -> String {
    if x.is_finite() && x == x.trunc() && x.abs() < 1e15 {
        format!("{}", x as i64)
    } else {
        x.to_string()
    }
}

impl fmt::Display for ChiSquareError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChiSquareError::Dimension => write!(f, "dimensions mismatch"),
            ChiSquareError::NotStrictlyPositive(x) => write!(
                f,
                "{} is smaller than, or equal to, the minimum (0)",
                message_number(*x)
            ),
            ChiSquareError::Negative(x) => {
                write!(f, "{x} is smaller than the minimum (0)")
            }
            ChiSquareError::Gamma(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ChiSquareError {}

impl From<GammaError> for ChiSquareError {
    fn from(e: GammaError) -> Self {
        ChiSquareError::Gamma(e)
    }
}

/// `ChiSquareTest.chiSquare(expected, observed)`: the sums from 0 left to
/// right; when they differ by more than 1e-5 each expected count is
/// rescaled by `sumObserved / sumExpected`.
pub fn chi_square(expected: &[f64], observed: &[i64]) -> Result<f64, ChiSquareError> {
    if expected.len() < 2 || expected.len() != observed.len() {
        return Err(ChiSquareError::Dimension);
    }
    // `MathArrays.checkPositive`: NaN passes.
    if let Some(&e) = expected.iter().find(|&&e| e <= 0.0) {
        return Err(ChiSquareError::NotStrictlyPositive(e));
    }
    if let Some(&o) = observed.iter().find(|&&o| o < 0) {
        return Err(ChiSquareError::Negative(o));
    }
    let mut sum_expected = 0.0;
    let mut sum_observed = 0.0;
    for (&e, &o) in expected.iter().zip(observed) {
        sum_expected += e;
        sum_observed += o as f64;
    }
    let mut ratio = 1.0;
    let mut rescale = false;
    if (sum_expected - sum_observed).abs() > RESCALE {
        ratio = sum_observed / sum_expected;
        rescale = true;
    }
    let mut sum_sq = 0.0;
    for (&e, &o) in expected.iter().zip(observed) {
        if rescale {
            let dev = o as f64 - ratio * e;
            sum_sq += dev * dev / (ratio * e);
        } else {
            let dev = o as f64 - e;
            sum_sq += dev * dev / e;
        }
    }
    Ok(sum_sq)
}

/// `ChiSquaredDistribution(null, df).cumulativeProbability(x)`, with
/// `shape = df / 2`: 0 at or below 0, else `regularizedGammaP(shape, x / 2)`.
pub fn chi_squared_cdf(shape: Shape, x: f64) -> Result<f64, GammaError> {
    if x <= 0.0 {
        return Ok(0.0);
    }
    regularized_gamma_p(shape, x / 2.0)
}

/// `ChiSquareTest.chiSquareTest(expected, observed)`: `1.0 - cdf` of the
/// statistic with `expected.len() - 1` degrees of freedom. Java builds the
/// distribution first, so fewer than 2 categories fail on its shape.
pub fn chi_square_test(expected: &[f64], observed: &[i64]) -> Result<f64, ChiSquareError> {
    let shape = match expected.len() {
        0 => return Err(ChiSquareError::NotStrictlyPositive(-0.5)),
        1 => return Err(ChiSquareError::NotStrictlyPositive(0.0)),
        2 => Shape::Half,
        3 => Shape::One,
        _ => return Err(ChiSquareError::Dimension),
    };
    let statistic = chi_square(expected, observed)?;
    Ok(1.0 - chi_squared_cdf(shape, statistic)?)
}
