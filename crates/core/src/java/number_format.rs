//! `NumberFormat.getInstance(Locale.US)` with `setMaximumFractionDigits(4)`,
//! the format of CrosscheckFingerprints' `MATRIX_OUTPUT` cells (OpenJDK 27,
//! `DecimalFormat` `#,##0.####`), and `new DecimalFormat("#.##")` in the
//! en-US locale, CollectIlluminaBasecallingMetrics' percentages.

use std::cmp::Ordering;

/// A double as `DecimalFormat` prints it: the shortest decimal digits of the
/// value (`Double.toString`'s), rounded `HALF_EVEN` to 4 fraction digits, where a repr that ends
/// in exactly one `5` past the 4th digit rounds by the exact binary value
/// (up when it is above, down when below, to even when equal); no trailing
/// zeros, a `,` every 3 integer digits, `-` for any negative value or
/// `-0.0` (so a tiny negative prints `-0`), `NaN`, `∞` and `-∞`.
pub fn number_format_en_us(value: f64) -> String {
    decimal_format(value, 4, true, true)
}

/// `new DecimalFormat("#.##").format(value)` (en-US symbols): as
/// [`number_format_en_us`] with at most 2 fraction digits and no grouping.
pub fn decimal_format_two(value: f64) -> String {
    decimal_format(value, 2, false, true)
}

/// `DecimalFormat` with `setMaximumFractionDigits(3)` and `setGroupingSize(0)`
/// (`GtcToVcf.formatFloatForVcf`, en-US symbols).
pub fn decimal_format_three(value: f64) -> String {
    decimal_format(value, 3, false, true)
}

/// `new DecimalFormat("0.0000").format(value)` (en-US symbols): as
/// [`number_format_en_us`] with fixed 4 fraction digits (trailing zeros kept)
/// and no grouping.
pub fn decimal_format_fixed_four(value: f64) -> String {
    decimal_format(value, 4, false, false)
}

/// `Double.valueOf(new DecimalFormat("#.##").format(value))`: the value
/// rounded `HALF_EVEN` to 2 fraction digits as the text reads back; NaN
/// stays NaN and `-0` reads as `-0.0`. An infinite value has no number
/// text (Java's `∞` fails `Double.valueOf`), so it is `None`.
pub fn decimal_format_two_value(value: f64) -> Option<f64> {
    if value.is_nan() {
        return Some(f64::NAN);
    }
    if value.is_infinite() {
        return None;
    }
    decimal_format_two(value).parse().ok()
}

/// The digits of `value` rounded `HALF_EVEN` to `places` fraction digits as
/// `DecimalFormat` rounds them, with a `,` every 3 integer digits when
/// `grouping`.
fn decimal_format(value: f64, places: i64, grouping: bool, strip_zeros: bool) -> String {
    if value.is_nan() {
        return "NaN".to_owned();
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    if value.is_infinite() {
        return format!("{sign}∞");
    }
    let a = value.abs();
    let (mut digits, mut point) = if a == 0.0 {
        (Vec::new(), 0)
    } else {
        shortest(a)
    };
    let keep = point + places;
    if keep < 0 {
        digits.clear();
    } else if (keep as usize) < digits.len() {
        let keep = keep as usize;
        let next = digits[keep];
        let rest_nonzero = digits[keep + 1..].iter().any(|&d| d != 0);
        let up = match next.cmp(&5) {
            Ordering::Greater => true,
            Ordering::Less => false,
            Ordering::Equal if rest_nonzero => true,
            Ordering::Equal => match exact_vs_repr(a, &digits, point) {
                Ordering::Greater => true,
                Ordering::Less => false,
                Ordering::Equal => keep > 0 && digits[keep - 1] % 2 == 1,
            },
        };
        digits.truncate(keep);
        if up {
            let mut i = keep;
            loop {
                if i == 0 {
                    digits.insert(0, 1);
                    point += 1;
                    break;
                }
                i -= 1;
                if digits[i] == 9 {
                    digits[i] = 0;
                } else {
                    digits[i] += 1;
                    break;
                }
            }
        }
    }
    let digit = |i: i64| -> u8 {
        if i < 0 {
            0
        } else {
            digits.get(i as usize).copied().unwrap_or(0)
        }
    };
    let whole: String = if point <= 0 {
        "0".to_owned()
    } else {
        (0..point).map(|i| char::from(b'0' + digit(i))).collect()
    };
    let mut fraction: String = (point..point + places)
        .map(|i| char::from(b'0' + digit(i)))
        .collect();
    if strip_zeros {
        while fraction.ends_with('0') {
            fraction.pop();
        }
    }
    let mut grouped = String::new();
    for (i, c) in whole.chars().enumerate() {
        if grouping && i > 0 && (whole.len() - i).is_multiple_of(3) {
            grouped.push(',');
        }
        grouped.push(c);
    }
    if fraction.is_empty() {
        format!("{sign}{grouped}")
    } else {
        format!("{sign}{grouped}.{fraction}")
    }
}

/// The shortest decimal digits of a positive finite double as
/// `Double.toString` picks them, and the place of the decimal point: the
/// value is `0.d1d2... x 10^point`. Of the decimals of that length that
/// read back as the double, Java takes the one closest to its exact value,
/// the even one on a tie; Rust's shortest form gives the length.
fn shortest(a: f64) -> (Vec<u8>, i64) {
    let text = format!("{a:e}");
    let (mantissa, exponent) = text.split_once('e').expect("exponent form");
    let rust: Vec<u8> = mantissa
        .bytes()
        .filter(u8::is_ascii_digit)
        .map(|b| b - b'0')
        .collect();
    let length = rust.len();
    // Two decimals of `length` digits tie only when the exact value has
    // `length + 1` significant digits, at most 18: a value with more than 28
    // fractional bits has more than 18, so Rust's choice is Java's.
    if fractional_bits(a) > 28 {
        return (rust, exponent.parse::<i64>().expect("exponent") + 1);
    }
    let (mut digits, mut point) = exact(a);
    if digits.len() > length {
        let next = digits[length];
        let rest = digits[length + 1..].iter().any(|&d| d != 0);
        let up = next > 5 || (next == 5 && (rest || digits[length - 1] % 2 == 1));
        digits.truncate(length);
        if up {
            let mut i = length;
            loop {
                if i == 0 {
                    digits.insert(0, 1);
                    digits.truncate(length);
                    point += 1;
                    break;
                }
                i -= 1;
                if digits[i] == 9 {
                    digits[i] = 0;
                } else {
                    digits[i] += 1;
                    break;
                }
            }
        }
    }
    while digits.last() == Some(&0) {
        digits.pop();
    }
    (digits, point)
}

/// The number of binary fractional digits of a positive finite double:
/// `a = m / 2^k` with `m` odd, 0 for an integer. Its exact decimal form has
/// as many fractional digits.
fn fractional_bits(a: f64) -> u32 {
    let bits = a.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = bits & ((1 << 52) - 1);
    let (mantissa, exponent) = if biased == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), biased - 1075)
    };
    let lowest = exponent + mantissa.trailing_zeros() as i32;
    (-lowest).max(0) as u32
}

/// Every decimal digit of a positive finite double, no leading or trailing
/// zero, and the place of the decimal point.
fn exact(a: f64) -> (Vec<u8>, i64) {
    let text = format!("{a:.*}", fractional_bits(a).max(1) as usize);
    let (whole, fraction) = text.split_once('.').expect("a fraction");
    let whole = whole.trim_start_matches('0');
    let mut digits: Vec<u8> = whole
        .bytes()
        .chain(fraction.bytes())
        .map(|b| b - b'0')
        .collect();
    let mut point = whole.len() as i64;
    let lead = digits.iter().take_while(|&&d| d == 0).count();
    digits.drain(..lead);
    point -= lead as i64;
    while digits.last() == Some(&0) {
        digits.pop();
    }
    (digits, point)
}

/// The exact binary value of `a` against the decimal `0.digits x 10^point`.
fn exact_vs_repr(a: f64, digits: &[u8], point: i64) -> Ordering {
    let (exact_digits, exact_point) = exact(a);
    if exact_point != point {
        return exact_point.cmp(&point);
    }
    exact_digits.as_slice().cmp(digits)
}

#[cfg(test)]
mod tests {
    use super::{decimal_format_two, decimal_format_two_value, number_format_en_us};

    /// `crates/core/src/java/decimal_format_two.tsv` (`tests/data/JavaCrosscheck.java
    /// decimal2 3636 3000` on OpenJDK 27, en-US): every string equal.
    #[test]
    fn decimal_format_two_jvm() {
        let mut rows = 0;
        for line in include_str!("decimal_format_two.tsv").lines().skip(1) {
            let (bits, text) = line.split_once('\t').expect("two columns");
            let value = f64::from_bits(u64::from_str_radix(bits, 16).expect("hex bits"));
            assert_eq!(decimal_format_two(value), text, "{bits} ({value:e})");
            rows += 1;
        }
        assert_eq!(rows, 3000);
    }

    /// The probe percentages of CollectIlluminaBasecallingMetrics, ties and
    /// the texts `Double.valueOf` reads back.
    #[test]
    fn decimal_format_two_values() {
        assert_eq!(decimal_format_two(200.0 / 3.0), "66.67");
        assert_eq!(decimal_format_two(250.0 / 3.0), "83.33");
        assert_eq!(decimal_format_two(0.125), "0.12");
        assert_eq!(decimal_format_two(0.375), "0.38");
        assert_eq!(decimal_format_two(1234.5), "1234.5");
        assert_eq!(decimal_format_two_value(200.0 / 3.0), Some(66.67));
        assert_eq!(
            decimal_format_two_value(-0.001).map(f64::to_bits),
            Some((-0.0f64).to_bits())
        );
        assert!(decimal_format_two_value(f64::NAN).is_some_and(f64::is_nan));
        assert_eq!(decimal_format_two_value(f64::INFINITY), None);
    }

    /// `crates/core/src/java/number_format.tsv` (`tests/data/JavaCrosscheck.java
    /// number 2727 5000` on OpenJDK 27): every string equal.
    #[test]
    fn number_format_table() {
        let mut rows = 0;
        for line in include_str!("number_format.tsv").lines().skip(1) {
            let (bits, text) = line.split_once('\t').expect("two columns");
            let value = f64::from_bits(u64::from_str_radix(bits, 16).expect("hex bits"));
            assert_eq!(number_format_en_us(value), text, "{bits} ({value:e})");
            rows += 1;
        }
        assert_eq!(rows, 5000);
    }

    /// A tiny negative and `-0.0` print `-0`; `0.0` prints `0`.
    #[test]
    fn number_format_minus_zero() {
        assert_eq!(number_format_en_us(-0.00001), "-0");
        assert_eq!(number_format_en_us(-0.0), "-0");
        assert_eq!(number_format_en_us(-1e-300), "-0");
        assert_eq!(number_format_en_us(0.0), "0");
        assert_eq!(number_format_en_us(0.00004), "0");
    }

    /// The `bigmatrix` cell of Picard 3.5.0 (`MAX_EFFECT` 60): a `,` every 3
    /// digits, 4 fraction digits.
    #[test]
    fn number_format_grouping() {
        assert_eq!(number_format_en_us(-1003.10874), "-1,003.1087");
        assert_eq!(number_format_en_us(28.615429), "28.6154");
        assert_eq!(number_format_en_us(1234567.0), "1,234,567");
        assert_eq!(number_format_en_us(1e23), "100,000,000,000,000,000,000,000");
        assert_eq!(number_format_en_us(2.5), "2.5");
    }
}
