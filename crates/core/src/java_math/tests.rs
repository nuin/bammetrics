use super::{log, log10, pow};
use crate::picard_math::error_probability;

/// `jvm.tsv`: `x`, then `Math.log10(x)` and `Math.pow(10, x)` from the
/// interpreter and from compiled code, then `Math.log(x)` from the
/// interpreter and from compiled code, each as the hex of its raw bits.
const JVM: &str = include_str!("jvm.tsv");

fn bits(field: &str) -> u64 {
    u64::from_str_radix(field, 16).expect("a hex field")
}

#[test]
fn jvm_table() {
    let mut rows = 0;
    let mut wrong = Vec::new();
    for line in JVM.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        assert_eq!(fields.len(), 7, "{line}");
        let x = f64::from_bits(bits(fields[0]));
        let ours_log = log10(x).to_bits();
        let ours_pow = pow(10.0, x).to_bits();
        for (column, ours) in [(1, ours_log), (2, ours_pow), (3, ours_log), (4, ours_pow)] {
            if ours != bits(fields[column]) {
                wrong.push(format!(
                    "x {x:e} column {column}: {ours:016x} JVM {}",
                    fields[column]
                ));
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 20_000);
    assert!(
        wrong.is_empty(),
        "{} differences, first: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(10)]
    );
}

#[test]
fn log_table() {
    let mut rows = 0;
    let mut wrong = Vec::new();
    for line in JVM.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let x = f64::from_bits(bits(fields[0]));
        let ours = log(x).to_bits();
        for column in [5, 6] {
            if ours != bits(fields[column]) {
                wrong.push(format!(
                    "log({x:e}) column {column}: {ours:016x} JVM {}",
                    fields[column]
                ));
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 20_000);
    assert!(
        wrong.is_empty(),
        "{} differences, first: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(10)]
    );
}

#[test]
fn log10_special_values() {
    assert_eq!(log10(0.0), f64::NEG_INFINITY);
    assert_eq!(log10(-0.0), f64::NEG_INFINITY);
    assert!(log10(-1.0).is_nan());
    assert_eq!(log10(1.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(log10(10.0), 1.0);
    assert_eq!(log10(1e22), 22.0);
    assert_eq!(log10(f64::INFINITY), f64::INFINITY);
    assert!(log10(f64::NAN).is_nan());
}

#[test]
fn pow_special_values() {
    assert_eq!(pow(10.0, 0.0), 1.0);
    assert_eq!(pow(10.0, -0.0), 1.0);
    assert_eq!(pow(0.0, -1.0), f64::INFINITY);
    assert_eq!(pow(f64::NAN, 0.0), 1.0);
    assert_eq!(pow(10.0, 2.0), 100.0);
    assert_eq!(pow(10.0, 1.0), 10.0);
    assert_eq!(pow(10.0, -1.0), 0.1);
    assert_eq!(pow(10.0, 0.5), 10f64.sqrt());
    assert!(pow(-8.0, 1.0 / 3.0).is_nan());
    assert_eq!(pow(-2.0, 3.0), -8.0);
    assert_eq!(pow(10.0, f64::NEG_INFINITY), 0.0);
    assert_eq!(pow(10.0, 400.0), f64::INFINITY);
    assert_eq!(pow(10.0, -400.0), 0.0);
}

#[test]
fn quality_table() {
    assert_eq!(
        error_probability(30).unwrap().to_bits(),
        (1.0 / pow(10.0, 3.0)).to_bits()
    );
    assert_eq!(error_probability(0), Some(1.0));
    assert_eq!(
        error_probability(100).unwrap().to_bits(),
        (1.0 / pow(10.0, 10.0)).to_bits()
    );
    assert_eq!(error_probability(101), None);
    // The table divides q by 10 as a double: q 3 is 1 / 10^0.3.
    assert_eq!(
        error_probability(3).unwrap().to_bits(),
        (1.0 / pow(10.0, 0.3)).to_bits()
    );
}
