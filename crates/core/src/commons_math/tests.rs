use super::chi_square::{ChiSquareError, chi_square, chi_square_test, chi_squared_cdf};
use super::fast_math;
use super::gamma::{
    GammaError, Shape, equals_ulps, log_gamma, precision_equals, regularized_gamma_p,
    regularized_gamma_q,
};
use super::mersenne::{
    BitsStream, MersenneTwister, next_permutation, shuffle_tail, uniform_integer_sample,
};
use super::*;
use crate::md5::{Md5, hex};

// The tables under `jvm/` were written by commons-math 3.6.1 (the copy in
// picard.jar 3.5.0) through `tests/data/CommonsMath.java`. Every double is the
// hex of its raw bits.

const MT: &str = include_str!("jvm/mt.tsv");
const MT_DIGEST: &str = include_str!("jvm/mt_digest.tsv");
const PERMUTATION: &str = include_str!("jvm/permutation.tsv");
const GAMMA: &str = include_str!("jvm/gamma.tsv");
const CHISQ: &str = include_str!("jvm/chisq.tsv");
const FASTMATH: &str = include_str!("jvm/fastmath.tsv");

fn bits(field: &str) -> u64 {
    u64::from_str_radix(field, 16).expect("a hex field")
}

fn double(field: &str) -> f64 {
    f64::from_bits(bits(field))
}

/// The generator of a seed column of `mt.tsv`.
fn twister(seed: &str) -> MersenneTwister {
    let (kind, value) = seed.split_once(':').expect("kind:value");
    match kind {
        "int" => MersenneTwister::new_int(value.parse().unwrap()),
        "long" => MersenneTwister::new_long(value.parse().unwrap()),
        _ => {
            let words: Vec<i32> = value.split(',').map(|w| w.parse().unwrap()).collect();
            MersenneTwister::new_array(&words)
        }
    }
}

/// One value of a method column of `mt.tsv` as Java prints it.
fn draw(rng: &mut MersenneTwister, method: &str, i: usize) -> String {
    match method {
        "nextInt" => rng.next_int().to_string(),
        "nextDouble" => format!("{:016x}", rng.next_double().to_bits()),
        "nextLong" => rng.next_long().to_string(),
        "nextInt(n)" => rng.next_int_bound(1 + (i % 37) as i32).to_string(),
        other => panic!("method {other}"),
    }
}

#[test]
fn mt_first_values() {
    let mut rng = MersenneTwister::new_int(42);
    let first: Vec<i32> = (0..3).map(|_| rng.next_int()).collect();
    assert_eq!(first, [1608637542, -873841229, -211680420]);
}

#[test]
fn mt_table() {
    let mut rows = 0;
    let mut streams: Vec<(String, String, Vec<String>)> = Vec::new();
    for line in MT.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f.len(), 4, "{line}");
        match streams.last_mut() {
            Some((seed, method, values)) if seed == f[0] && method == f[1] => {
                values.push(f[3].to_string());
            }
            _ => streams.push((f[0].to_string(), f[1].to_string(), vec![f[3].to_string()])),
        }
        rows += 1;
    }
    assert_eq!(rows, 20_000);
    assert_eq!(streams.len(), 20);
    let digests: Vec<Vec<&str>> = MT_DIGEST
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(digests.len(), 20);
    for ((seed, method, values), digest) in streams.iter().zip(&digests) {
        assert_eq!((seed.as_str(), method.as_str()), (digest[0], digest[1]));
        assert_eq!(values.len(), 1000);
        let mut rng = twister(seed);
        let mut md5 = Md5::new();
        for i in 0..10_000 {
            let value = draw(&mut rng, method, i);
            if let Some(jvm) = values.get(i) {
                assert_eq!(&value, jvm, "{seed} {method} index {i}");
            }
            md5.update(value.as_bytes());
            md5.update(b"\n");
        }
        assert_eq!(hex(&md5.finish()), digest[2], "{seed} {method} digest");
    }
}

#[test]
fn permutation_table() {
    let mut rng = MersenneTwister::new_int(42);
    let mut rows = 0;
    for (i, line) in PERMUTATION.lines().skip(1).enumerate() {
        let f: Vec<i32> = line.split('\t').map(|v| v.parse().unwrap()).collect();
        assert_eq!(f[0], i as i32);
        assert_eq!(next_permutation(&mut rng, 3, 3), f[1..], "row {i}");
        rows += 1;
    }
    assert_eq!(rows, 10_000);
    let mut rng = MersenneTwister::new_int(42);
    assert_eq!(next_permutation(&mut rng, 3, 3), [2, 1, 0]);
    assert_eq!(next_permutation(&mut rng, 3, 3), [1, 0, 2]);
}

/// A generator that hands out the given `next(31)` values in turn.
struct Fixed(Vec<i32>, usize);

impl BitsStream for Fixed {
    fn next(&mut self, bits: u32) -> i32 {
        assert_eq!(bits, 31);
        self.1 += 1;
        self.0[self.1 - 1]
    }
}

#[test]
fn next_int_rejects_top() {
    // `bits - val + (n - 1)` overflows an int for the two largest values.
    let mut rng = Fixed(vec![2147483647, 2147483646, 2147483645], 0);
    assert_eq!(rng.next_int_bound(3), 2147483645 % 3);
    assert_eq!(rng.1, 3);
    // A power of two takes the top bits, with no rejection.
    let mut rng = Fixed(vec![2147483647], 0);
    assert_eq!(rng.next_int_bound(2), 1);
    let mut rng = Fixed(vec![1073741823], 0);
    assert_eq!(rng.next_int_bound(2), 0);
    let mut rng = Fixed(vec![5, 7], 0);
    assert_eq!(uniform_integer_sample(&mut rng, 0, 2), 2);
    assert_eq!(uniform_integer_sample(&mut rng, 10, 11), 10);
}

#[test]
#[should_panic(expected = "NotStrictlyPositiveException")]
fn next_int_bound_refuses_zero() {
    MersenneTwister::new_int(1).next_int_bound(0);
}

#[test]
fn shuffle_draws_from_the_tail() {
    // One draw per index above 0: nextInt(3) for i = 2, nextInt(2) for i = 1.
    let mut rng = Fixed(vec![1, 1073741824], 0);
    let mut list = [0, 1, 2];
    shuffle_tail(&mut list, &mut rng);
    assert_eq!(rng.1, 2);
    // i = 2 swaps with 1: [0, 2, 1]; i = 1 swaps with 1: unchanged.
    assert_eq!(list, [0, 2, 1]);
}

#[test]
fn long_seed_differs_from_int() {
    let mut int = MersenneTwister::new_int(42);
    let mut long = MersenneTwister::new_long(42);
    assert_ne!(int.next_int(), long.next_int());
    let mut array = MersenneTwister::new_array(&[0, 42]);
    let mut long = MersenneTwister::new_long(42);
    assert_eq!(array.next_long(), long.next_long());
}

#[test]
fn well19937c_is_a_bits_stream() {
    let mut a = Well19937c::new(51);
    let mut b = Well19937c::new(51);
    assert_eq!(
        a.next_double().to_bits(),
        BitsStream::next_double(&mut b).to_bits()
    );
}

#[test]
fn fast_math_table() {
    let mut rows = 0;
    let mut wrong = Vec::new();
    for line in FASTMATH.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let x = double(f[0]);
        let exp = fast_math::exp(x).to_bits();
        let log = fast_math::log(x).to_bits();
        if exp != bits(f[1]) {
            wrong.push(format!("exp({x:e}) {exp:016x} JVM {}", f[1]));
        }
        if log != bits(f[2]) {
            wrong.push(format!("log({x:e}) {log:016x} JVM {}", f[2]));
        }
        rows += 1;
    }
    assert_eq!(rows, 12_021);
    assert!(
        wrong.is_empty(),
        "{} differences: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(10)]
    );
}

#[test]
fn fast_math_edges() {
    assert_eq!(fast_math::exp(-746.5), 0.0);
    assert!(fast_math::exp(-740.0) > 0.0);
    assert!(fast_math::exp(-740.0) < f64::MIN_POSITIVE);
    assert_eq!(fast_math::exp(709.8), f64::INFINITY);
    assert_eq!(fast_math::exp(710.0), f64::INFINITY);
    assert!(fast_math::exp(709.5).is_finite());
    assert_eq!(fast_math::exp(f64::NEG_INFINITY), 0.0);
    assert!(fast_math::exp(f64::NAN).is_nan());
    assert_eq!(fast_math::exp(0.0), 1.0);
    assert_eq!(fast_math::log(0.0), f64::NEG_INFINITY);
    assert_eq!(fast_math::log(-0.0), f64::NEG_INFINITY);
    assert!(fast_math::log(-1.0).is_nan());
    assert!(fast_math::log(f64::NAN).is_nan());
    assert_eq!(fast_math::log(f64::INFINITY), f64::INFINITY);
    assert_eq!(fast_math::log(1.0), 0.0);
    // Subnormals: the smallest is 2^-1074.
    let smallest = fast_math::log(f64::from_bits(1));
    assert!((smallest - (-1074.0 * std::f64::consts::LN_2)).abs() < 1e-12);
}

#[test]
fn log_gamma_pins() {
    assert_eq!(log_gamma(Shape::Half).to_bits(), 0x3fe250d048e7a1bd);
    assert_eq!(log_gamma(Shape::One).to_bits(), 0x8000000000000000);
}

fn shape_of(field: &str) -> Shape {
    match bits(field) {
        0x3fe0000000000000 => Shape::Half,
        0x3ff0000000000000 => Shape::One,
        other => panic!("shape {other:016x}"),
    }
}

/// A gamma result as `CommonsMath.java` prints it: the hex of the bits, or
/// `Class: message`.
fn gamma_text(result: Result<f64, GammaError>) -> String {
    match result {
        Ok(value) => format!("{:016x}", value.to_bits()),
        Err(e) => format!("{}: {e}", e.java_class()),
    }
}

#[test]
fn gamma_table() {
    let mut rows = 0;
    let mut errors = 0;
    let mut wrong = Vec::new();
    for line in GAMMA.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let shape = shape_of(f[0]);
        let x = double(f[1]);
        let p = gamma_text(regularized_gamma_p(shape, x));
        let q = gamma_text(regularized_gamma_q(shape, x));
        if f[2].contains(':') {
            errors += 1;
        }
        if p != f[2] || q != f[3] {
            wrong.push(format!(
                "a {} x {x:e}: P {p} Q {q} JVM {} {}",
                f[0], f[2], f[3]
            ));
        }
        assert_eq!(log_gamma(shape).to_bits(), bits(f[4]));
        rows += 1;
    }
    assert_eq!(rows, 5_054);
    assert_eq!(errors, 2);
    assert!(
        wrong.is_empty(),
        "{} differences: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(10)]
    );
}

fn chi_text(result: Result<f64, ChiSquareError>, with_message: bool) -> String {
    match result {
        Ok(value) => format!("{:016x}", value.to_bits()),
        Err(e) if with_message => format!("{}: {e}", e.java_class()),
        Err(e) => e.java_class().to_string(),
    }
}

#[test]
fn chisq_table() {
    let (mut rows, mut nan, mut zero, mut errors) = (0, 0, 0, 0);
    let mut wrong = Vec::new();
    for line in CHISQ.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let expected: Vec<f64> = f[0].split(',').map(double).collect();
        let observed: Vec<i64> = f[1].split(',').map(|v| v.parse().unwrap()).collect();
        let stat = chi_text(chi_square(&expected, &observed), false);
        let test = chi_text(chi_square_test(&expected, &observed), true);
        let shape = if expected.len() == 3 {
            Shape::One
        } else {
            Shape::Half
        };
        let cdf = gamma_text(chi_squared_cdf(shape, double(f[4])));
        if stat != f[2] || test != f[3] || cdf != f[5] {
            wrong.push(format!(
                "{line}: {stat} {test} {cdf} JVM {} {} {}",
                f[2], f[3], f[5]
            ));
        }
        match f[3] {
            "7ff8000000000000" => nan += 1,
            "0000000000000000" => zero += 1,
            text if text.contains(':') => errors += 1,
            _ => {}
        }
        rows += 1;
    }
    assert_eq!((rows, nan, zero, errors), (5_000, 514, 1_823, 11));
    assert!(
        wrong.is_empty(),
        "{} differences: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(10)]
    );
}

#[test]
fn chi_square_errors() {
    assert!(matches!(
        chi_square(&[1.0], &[1]),
        Err(ChiSquareError::Dimension)
    ));
    assert!(matches!(
        chi_square(&[1.0, 2.0], &[1]),
        Err(ChiSquareError::Dimension)
    ));
    assert!(matches!(
        chi_square(&[1.0, -2.0], &[1, 1]),
        Err(ChiSquareError::NotStrictlyPositive(v)) if v == -2.0
    ));
    assert!(matches!(
        chi_square(&[1.0, 2.0], &[1, -1]),
        Err(ChiSquareError::Negative(-1))
    ));
    let zero = chi_square_test(&[0.0, 1.0, 2.0], &[1, 1, 1]).unwrap_err();
    assert_eq!(
        zero.to_string(),
        "0 is smaller than, or equal to, the minimum (0)"
    );
    // An infinite statistic reaches the continued fraction, as in Java.
    assert!(matches!(
        chi_square_test(&[1e-320, 1.0], &[100, 0]),
        Err(ChiSquareError::Gamma(GammaError::Convergence { .. }))
    ));
}

#[test]
fn precision_equals_ulps() {
    assert!(equals_ulps(1.0, 1.0, 1));
    assert!(equals_ulps(1.0, f64::from_bits(1.0f64.to_bits() + 1), 1));
    assert!(!equals_ulps(1.0, f64::from_bits(1.0f64.to_bits() + 2), 1));
    assert!(equals_ulps(0.0, -0.0, 1));
    assert!(equals_ulps(f64::from_bits(1), -0.0, 1));
    assert!(!equals_ulps(
        f64::from_bits(1),
        f64::from_bits(1 | (1 << 63)),
        1
    ));
    assert!(equals_ulps(f64::from_bits(1), f64::from_bits(1 << 63), 1));
    assert!(!equals_ulps(f64::NAN, f64::NAN, 1));
    assert!(precision_equals(1e-50, 0.0, 1e-50));
    assert!(!precision_equals(2e-50, 0.0, 1e-50));
    assert!(precision_equals(-1e-51, 0.0, 1e-50));
    assert!(!precision_equals(f64::NAN, 0.0, 1e-50));
}

// The W02 checks of `Well19937c` and the binomial draws of `sensitivity.rs`.
// Expected values were printed by commons-math 3.6.1 from the same calls.

#[test]
fn well19937c_matches_commons_math() {
    let mut rng = Well19937c::new(51);
    let draws: Vec<f64> = (0..3).map(|_| rng.next_double()).collect();
    assert_eq!(
        draws,
        [0.6236127482818385, 0.31954229124778966, 0.960406052784996]
    );
}

#[test]
fn binomial_samples_match_commons_math() {
    let mut rng = Well19937c::new(51);
    let b = Binomial::new(37, 0.3);
    let draws: Vec<i32> = (0..8).map(|_| b.sample(&mut rng)).collect();
    assert_eq!(draws, [12, 10, 16, 10, 11, 18, 9, 13]);
    let mut rng = Well19937c::new(51);
    let b = Binomial::new(180, 0.005);
    let draws: Vec<i32> = (0..8).map(|_| b.sample(&mut rng)).collect();
    assert_eq!(draws, [1, 0, 3, 0, 1, 4, 0, 2]);
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 4.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn beta_and_gamma_match_commons_math() {
    assert!(close(regularized_beta(0.3, 4.0, 7.0), 0.3503892815999999));
    assert!(close(
        regularized_beta(0.005, 12.0, 169.0),
        1.8668447642726031E-10
    ));
    assert_eq!(regularized_beta(0.5, 1.0, 1.0), 0.5);
    assert!(close(log_beta(12.0, 15.0), -18.568172732389435));
    assert!(close(log_beta(3.0, 2000.0), -22.111059573441036));
    assert!(close(log_beta(1.0, 7.0), -1.9459101490553135));
    assert!(close(log_beta(2.0, 3.0), -2.4849066497880004));
    assert!(close(log_beta(5.0, 40.0), -15.50745705836549));
    assert!(close(super::log_gamma(5.0), 3.1780538303479458));
    assert!(close(super::log_gamma(0.5), 0.5723649429247001));
    assert!(close(super::log_gamma(1.7), -0.09580769740706588));
    assert!(close(super::log_gamma(30.5), 72.9534711841694));
    assert!(close(gamma(5.0), 24.0));
}

#[test]
fn inverse_cdf_brackets_the_quantile() {
    let b = Binomial::new(10, 0.3);
    assert_eq!(b.inverse_cumulative_probability(0.0), 0);
    assert_eq!(b.inverse_cumulative_probability(1.0), 10);
    assert_eq!(b.inverse_cumulative_probability(0.5), 3);
    assert_eq!(b.inverse_cumulative_probability(0.65), 4);
    assert_eq!(b.cumulative_probability(-1), 0.0);
    assert_eq!(b.cumulative_probability(10), 1.0);
    assert_eq!(Binomial::new(5, 0.0).inverse_cumulative_probability(0.5), 0);
    assert_eq!(Binomial::new(5, 1.0).inverse_cumulative_probability(0.5), 5);
}
