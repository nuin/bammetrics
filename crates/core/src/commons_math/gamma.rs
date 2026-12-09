//! commons-math 3.6.1 `Gamma.regularizedGammaP` and `regularizedGammaQ` with
//! the default epsilon and `Integer.MAX_VALUE` iterations,
//! `ContinuedFraction.evaluate` and `Precision.equals`, at the two shapes
//! `ChiSquareTest` reaches with 3 and 2 categories (`a` 1 and 0.5).
//!
//! `logGamma` is pinned to the JVM's bits at those two shapes; a general
//! port would need `log1p` and `invGamma1pm1` in FastMath's form, and
//! `Shape` keeps any other shape from compiling. Every `exp` and `log` is
//! `fast_math`'s. `tests::gamma_table` holds both functions to the JVM.

use std::fmt;

use super::fast_math::{exp, log};

/// `Gamma.DEFAULT_EPSILON`, written `10e-15` in Java: 1e-14.
const EPSILON: f64 = 10e-15;
/// `Integer.MAX_VALUE`, the iteration cap.
const MAX_ITERATIONS: i32 = i32::MAX;

/// The shape `a` of a regularized gamma function.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    /// 0.5: a chi-squared distribution with 1 degree of freedom.
    Half,
    /// 1.0: a chi-squared distribution with 2 degrees of freedom.
    One,
}

impl Shape {
    fn a(self) -> f64 {
        match self {
            Shape::Half => 0.5,
            Shape::One => 1.0,
        }
    }
}

/// `Gamma.logGamma(a)` at the two shapes, as the JVM computes it.
pub fn log_gamma(shape: Shape) -> f64 {
    match shape {
        Shape::Half => f64::from_bits(0x3fe2_50d0_48e7_a1bd),
        Shape::One => f64::from_bits(0x8000_0000_0000_0000),
    }
}

/// The exceptions of the regularized gamma functions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GammaError {
    /// `ConvergenceException`: the continued fraction at `x` reached an
    /// infinite (`infinite`) or NaN value.
    Convergence { infinite: bool, x: f64 },
    /// `MaxCountExceededException`: `Integer.MAX_VALUE` iterations.
    MaxCount,
}

impl GammaError {
    /// The simple name of the Java exception class.
    pub fn java_class(&self) -> &'static str {
        match self {
            GammaError::Convergence { .. } => "ConvergenceException",
            GammaError::MaxCount => "MaxCountExceededException",
        }
    }
}

/// A double as `MessageFormat` prints an argument: `∞` for infinity.
fn message_number(x: f64) -> String {
    if x == f64::INFINITY {
        "∞".to_string()
    } else if x == f64::NEG_INFINITY {
        "-∞".to_string()
    } else {
        x.to_string()
    }
}

impl fmt::Display for GammaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            GammaError::Convergence { infinite: true, x } => write!(
                f,
                "illegal state: Continued fraction convergents diverged to +/- infinity for value {}",
                message_number(x)
            ),
            GammaError::Convergence { infinite: false, x } => write!(
                f,
                "illegal state: Continued fraction diverged to NaN for value {}",
                message_number(x)
            ),
            GammaError::MaxCount => {
                write!(f, "illegal state: maximal count (2,147,483,647) exceeded")
            }
        }
    }
}

impl std::error::Error for GammaError {}

/// `Precision.equals(x, y, maxUlps)`: the raw bits within `max_ulps`, counted
/// across zero for opposite signs; false for NaN.
pub fn equals_ulps(x: f64, y: f64, max_ulps: i32) -> bool {
    let x_int = x.to_bits() as i64;
    let y_int = y.to_bits() as i64;
    let max = i64::from(max_ulps);
    let is_equal = if ((x_int ^ y_int) & i64::MIN) == 0 {
        x_int.wrapping_sub(y_int).wrapping_abs() <= max
    } else {
        // `POSITIVE_ZERO_DOUBLE_BITS` is 0, `NEGATIVE_ZERO_DOUBLE_BITS` is
        // `Long.MIN_VALUE`.
        let (delta_plus, delta_minus) = if x_int < y_int {
            (y_int, x_int.wrapping_sub(i64::MIN))
        } else {
            (x_int, y_int.wrapping_sub(i64::MIN))
        };
        delta_plus <= max && delta_minus <= max - delta_plus
    };
    is_equal && !x.is_nan() && !y.is_nan()
}

/// `Precision.equals(x, y, eps)`: one ulp apart, or within `eps`.
pub fn precision_equals(x: f64, y: f64, eps: f64) -> bool {
    equals_ulps(x, y, 1) || (y - x).abs() <= eps
}

/// `Gamma.regularizedGammaP(a, x)`.
pub fn regularized_gamma_p(shape: Shape, x: f64) -> Result<f64, GammaError> {
    let a = shape.a();
    if x.is_nan() || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    if x >= a + 1.0 {
        return Ok(1.0 - regularized_gamma_q(shape, x)?);
    }
    let max = f64::from(MAX_ITERATIONS);
    let mut n = 0.0;
    let mut an = 1.0 / a;
    let mut sum = an;
    while (an / sum).abs() > EPSILON && n < max && sum < f64::INFINITY {
        n += 1.0;
        an *= x / (a + n);
        sum += an;
    }
    if n >= max {
        Err(GammaError::MaxCount)
    } else if sum.is_infinite() {
        Ok(1.0)
    } else {
        Ok(exp(-x + (a * log(x)) - log_gamma(shape)) * sum)
    }
}

/// `Gamma.regularizedGammaQ(a, x)`.
pub fn regularized_gamma_q(shape: Shape, x: f64) -> Result<f64, GammaError> {
    let a = shape.a();
    if x.is_nan() || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(1.0);
    }
    if x < a + 1.0 {
        return Ok(1.0 - regularized_gamma_p(shape, x)?);
    }
    let ret = 1.0 / continued_fraction(a, x)?;
    Ok(exp(-x + (a * log(x)) - log_gamma(shape)) * ret)
}

/// `ContinuedFraction.evaluate(x, epsilon, maxIterations)` with the terms of
/// `regularizedGammaQ`: `a_n = ((2n + 1) - a) + x`, `b_n = n (a - n)`.
fn continued_fraction(a: f64, x: f64) -> Result<f64, GammaError> {
    let get_a = |n: i32| ((2.0 * f64::from(n)) + 1.0) - a + x;
    let get_b = |n: i32| f64::from(n) * (a - f64::from(n));
    let small = 1e-50;
    let mut h_prev = get_a(0);
    if precision_equals(h_prev, 0.0, small) {
        h_prev = small;
    }
    let mut n: i32 = 1;
    let mut d_prev = 0.0;
    let mut c_prev = h_prev;
    let mut h_n = h_prev;
    while n < MAX_ITERATIONS {
        let a_n = get_a(n);
        let b_n = get_b(n);
        let mut d_n = a_n + b_n * d_prev;
        if precision_equals(d_n, 0.0, small) {
            d_n = small;
        }
        let mut c_n = a_n + b_n / c_prev;
        if precision_equals(c_n, 0.0, small) {
            c_n = small;
        }
        d_n = 1.0 / d_n;
        let delta_n = c_n * d_n;
        h_n = h_prev * delta_n;
        if h_n.is_infinite() {
            return Err(GammaError::Convergence { infinite: true, x });
        }
        if h_n.is_nan() {
            return Err(GammaError::Convergence { infinite: false, x });
        }
        if (delta_n - 1.0).abs() < EPSILON {
            break;
        }
        d_prev = d_n;
        c_prev = c_n;
        h_prev = h_n;
        n += 1;
    }
    // Java's `n >= maxIterations`; `n` never passes `Integer.MAX_VALUE`.
    if n == MAX_ITERATIONS {
        return Err(GammaError::MaxCount);
    }
    Ok(h_n)
}
