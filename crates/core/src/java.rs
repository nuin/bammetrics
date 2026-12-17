//! Java behaviour some Picard output depends on (plan item M22):
//! `String.hashCode` and the iteration order of a `HashMap<String, _>`.
//!
//! `EstimateLibraryComplexity` keeps its per-library histograms in a
//! `HashMap` and writes rows in its iteration order. That order is the
//! bucket index of each key's spread hash in the table, ties in insertion
//! order (Java 8 keeps a bucket's list order through a resize). The table
//! starts at 16 slots and doubles whenever the entry count passes three
//! quarters of it. A bucket turns into a tree only past 8 entries in one
//! bucket with 64 slots or more, which no library list reaches.

use std::collections::HashMap;

mod chm;
mod hash_map;
mod number_format;

pub use chm::concurrent_hash_map_order;
pub use hash_map::{
    JavaHash, JavaHashMap, StringHashMapOrder, TreeBin, hash_set_copy_capacity,
    integer_hash_set_order,
};
pub use number_format::{
    decimal_format_fixed_four, decimal_format_three, decimal_format_two, decimal_format_two_value,
    number_format_en_us,
};

/// `String.hashCode`: `31 * h + c` over UTF-16 code units, wrapping.
pub fn string_hash_code(text: &str) -> i32 {
    text.encode_utf16()
        .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(i32::from(c)))
}

/// `HashMap.hash`: the hash code with its upper half folded in.
fn spread(hash: i32) -> i32 {
    hash ^ ((hash as u32) >> 16) as i32
}

/// Slots of a `HashMap` holding `size` entries, grown from 16 by doubling
/// while `size` exceeds the load threshold.
fn capacity(size: usize) -> usize {
    let mut capacity = 16usize;
    while size > capacity * 3 / 4 {
        capacity *= 2;
    }
    capacity
}

/// Indices of `keys` (given in insertion order, no repeats) in the order a
/// `HashMap<String, _>` iterates them.
pub fn hash_map_order(keys: &[&str]) -> Vec<usize> {
    let hashes: Vec<i32> = keys.iter().map(|k| string_hash_code(k)).collect();
    hash_map_order_by_hash(&hashes)
}

/// [`hash_map_order`] for keys of any class: `hashes` are their `hashCode`
/// values in insertion order. A `HashSet` iterates like the `HashMap` it
/// wraps.
pub fn hash_map_order_by_hash(hashes: &[i32]) -> Vec<usize> {
    let mask = (capacity(hashes.len()) - 1) as i32;
    let mut order: Vec<usize> = (0..hashes.len()).collect();
    order.sort_by_key(|&i| spread(hashes[i]) & mask);
    order
}

/// `HashMap.TREEIFY_THRESHOLD`: a bin holding this many entries turns into
/// a tree when the next one arrives.
const TREEIFY_THRESHOLD: usize = 8;
/// `HashMap.MIN_TREEIFY_CAPACITY`: a smaller table doubles instead.
const MIN_TREEIFY_CAPACITY: usize = 64;

/// [`hash_map_order_by_hash`] with the table grown as `putVal` grows it:
/// at the load threshold, and also when a bin reaches
/// `TREEIFY_THRESHOLD` entries in a table under 64 slots. `None` when a
/// bin would become a tree, whose iteration order this does not model.
pub fn hash_map_order_checked(hashes: &[i32]) -> Option<Vec<usize>> {
    hash_map_order_sized(hashes, 16)
}

/// [`hash_map_order_checked`] for `new HashMap<>(initial)`: the table
/// starts at `tableSizeFor(initial)` slots (the power of two at or above
/// it, 1 for 0 or 1, at most 2^30).
pub fn hash_map_order_sized(hashes: &[i32], initial: usize) -> Option<Vec<usize>> {
    let mut capacity = initial.clamp(1, 1 << 30).next_power_of_two();
    let mut bins: HashMap<usize, usize> = HashMap::new();
    let bin = |hash: i32, capacity: usize| (spread(hash) & (capacity as i32 - 1)) as usize;
    let rebin = |count: usize, capacity: usize| {
        let mut bins = HashMap::new();
        for &hash in &hashes[..count] {
            *bins.entry(bin(hash, capacity)).or_default() += 1;
        }
        bins
    };
    for (size, &hash) in hashes.iter().enumerate() {
        let entries = bins.entry(bin(hash, capacity)).or_default();
        *entries += 1;
        if *entries > TREEIFY_THRESHOLD {
            if capacity >= MIN_TREEIFY_CAPACITY {
                return None;
            }
            capacity *= 2;
            bins = rebin(size + 1, capacity);
        }
        if size + 1 > capacity * 3 / 4 {
            capacity *= 2;
            bins = rebin(size + 1, capacity);
        }
    }
    let mask = (capacity - 1) as i32;
    let mut order: Vec<usize> = (0..hashes.len()).collect();
    order.sort_by_key(|&i| spread(hashes[i]) & mask);
    Some(order)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_round_matches_math_round() {
        assert_eq!(java_round(0.49999999999999994), 0);
        assert_eq!(java_round(0.5), 1);
        assert_eq!(java_round(-0.5), 0);
        assert_eq!(java_round(-1.5), -1);
        assert_eq!(java_round(2.5), 3);
        assert_eq!(java_round(-2.5), -2);
        assert_eq!(java_round(f64::NAN), 0);
        assert_eq!(java_round(1e300), i64::MAX);
        assert_eq!(java_round(-1e300), i64::MIN);
        assert_eq!(java_round(4503599627370497.0), 4503599627370497);
    }

    #[test]
    fn checked_order_finds_tree_bins() {
        let keys: Vec<String> = (0..200).map(|i| format!("k{i}")).collect();
        let hashes: Vec<i32> = keys.iter().map(|k| string_hash_code(k)).collect();
        assert_eq!(
            hash_map_order_checked(&hashes),
            Some(hash_map_order_by_hash(&hashes))
        );
        // Keys with one hash code: the 9th and 10th double the table to 32
        // and 64 slots, the 11th turns the bin into a tree.
        let same = vec![7; 11];
        assert_eq!(hash_map_order_checked(&same), None);
        assert!(hash_map_order_checked(&same[..10]).is_some());
    }

    #[test]
    fn hash_code_matches_java() {
        assert_eq!(string_hash_code(""), 0);
        assert_eq!(string_hash_code("Unknown"), 1_379_812_394);
        assert_eq!(string_hash_code("lib1"), 3_321_420);
        assert_eq!(string_hash_code("LibA"), 2_368_124);
        assert_eq!(string_hash_code("polygenelubricants"), i32::MIN);
    }

    /// `hash_map_order.tsv`: the orders OpenJDK 27 printed for
    /// `tests/data/JavaHashMapOrder.java`'s put and remove sequences.
    const HASH_MAP_ORDER: &str = include_str!("java/hash_map_order.tsv");

    #[test]
    fn string_hash_map_order_table() {
        let mut strings: std::collections::BTreeMap<&str, StringHashMapOrder> = Default::default();
        let mut ints: std::collections::BTreeMap<&str, JavaHashMap<i32, ()>> = Default::default();
        let mut checked = 0;
        for line in HASH_MAP_ORDER.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            match (f[0], f[2]) {
                ("S", "put") => strings
                    .entry(f[1])
                    .or_default()
                    .put(f[3].as_bytes())
                    .unwrap_or_else(|_| panic!("a tree at {line}")),
                ("S", "remove") => {
                    strings.entry(f[1]).or_default().remove(f[3].as_bytes());
                }
                ("S", "order") => {
                    let order: Vec<String> = strings[f[1]]
                        .order()
                        .into_iter()
                        .map(|k| String::from_utf8_lossy(k).into_owned())
                        .collect();
                    assert_eq!(order.join(" "), f[3], "{}", f[1]);
                    checked += 1;
                }
                ("M", "put") => {
                    let key = f[3].parse().expect("an int");
                    ints.entry(f[1]).or_default().put(key, ()).expect("no tree");
                }
                ("M", "remove") => {
                    let key: i32 = f[3].parse().expect("an int");
                    ints.entry(f[1]).or_default().remove(&key);
                }
                ("M", "order") => {
                    let order: Vec<String> = ints[f[1]]
                        .order()
                        .into_iter()
                        .map(|(k, _)| k.to_string())
                        .collect();
                    assert_eq!(order.join(" "), f[3], "{}", f[1]);
                    checked += 1;
                }
                ("I", "from") => {}
                other => panic!("{other:?}"),
            }
        }
        assert_eq!(checked, 8);
    }

    #[test]
    fn integer_set_order() {
        let mut checked = 0;
        for line in HASH_MAP_ORDER.lines().filter(|l| l.starts_with("I\t")) {
            let f: Vec<&str> = line.split('\t').collect();
            let mut values: Vec<i32> = f[3].split(',').map(|v| v.parse().expect("int")).collect();
            let initial = hash_set_copy_capacity(values.len());
            values.push(f[5].parse().expect("int"));
            let order: Vec<String> = integer_hash_set_order(&values, initial)
                .expect("no tree")
                .into_iter()
                .map(|v| v.to_string())
                .collect();
            assert_eq!(order.join(" "), f[7], "{}", f[1]);
            checked += 1;
        }
        assert_eq!(checked, 8);
        // `-1` spreads to bucket 0, after a `0` put before it.
        assert_eq!(integer_hash_set_order(&[0, -1, 1], 16), Ok(vec![0, -1, 1]));
        assert_eq!(hash_set_copy_capacity(3), 16);
        assert_eq!(hash_set_copy_capacity(24), 32);
    }

    #[test]
    fn peak_capacity_kept() {
        let mut map = StringHashMapOrder::new();
        let names: Vec<String> = (0..13).map(|i| format!("a{i}")).collect();
        for name in &names {
            map.put(name.as_bytes()).expect("no tree");
        }
        assert_eq!(map.capacity(), 32);
        for name in &names[..12] {
            assert!(map.remove(name.as_bytes()));
        }
        assert!(!map.remove(b"a0"));
        assert!(map.remove(b"a12"));
        assert_eq!(map.capacity(), 32);
        // "a1" and "a11" share bucket 0 of 16 slots and part at 32: the
        // emptied map keeps 32 and iterates "a11" first.
        for name in ["a1", "a11"] {
            map.put(name.as_bytes()).expect("no tree");
        }
        assert_eq!(map.order(), [&b"a11"[..], &b"a1"[..]]);
        let mut fresh = StringHashMapOrder::new();
        for name in ["a1", "a11"] {
            fresh.put(name.as_bytes()).expect("no tree");
        }
        assert_eq!(fresh.capacity(), 16);
        assert_eq!(fresh.order(), [&b"a1"[..], &b"a11"[..]]);
        let mut cleared: JavaHashMap<Box<[u8]>, ()> = JavaHashMap::new();
        for name in &names {
            cleared.put(name.as_bytes().into(), ()).expect("no tree");
        }
        cleared.clear();
        assert!(cleared.is_empty());
        assert_eq!(cleared.capacity(), 32);
    }

    #[test]
    fn tree_bin_refused() {
        // Strings of "Aa" and "BB" pairs share one hash code: the ninth and
        // tenth double 16 slots to 32 and 64, the eleventh would make a tree.
        let same: Vec<String> = (0..11)
            .map(|i: u32| {
                (0..4)
                    .map(|bit| if i >> bit & 1 == 1 { "BB" } else { "Aa" })
                    .collect()
            })
            .collect();
        let mut map = StringHashMapOrder::new();
        for name in &same[..9] {
            map.put(name.as_bytes()).expect("a list bin");
        }
        assert_eq!(map.capacity(), 32);
        map.put(same[9].as_bytes()).expect("a list bin");
        assert_eq!(map.capacity(), 64);
        assert_eq!(map.put(same[10].as_bytes()), Err(TreeBin));
        // A put into a bin of 8 makes a tree; into one of 7 it appends.
        assert!(map.remove(same[0].as_bytes()));
        assert_eq!(map.put(same[10].as_bytes()), Err(TreeBin));
        assert!(map.remove(same[1].as_bytes()));
        assert_eq!(map.put(same[10].as_bytes()), Err(TreeBin));
        assert!(map.remove(same[2].as_bytes()));
        assert_eq!(map.put(same[10].as_bytes()), Ok(()));
    }

    #[test]
    fn unordered_put_goes_on_past_a_tree_bin() {
        let same: Vec<Box<[u8]>> = (0..11)
            .map(|i: u32| {
                (0..4)
                    .map(|bit| if i >> bit & 1 == 1 { "BB" } else { "Aa" })
                    .collect::<String>()
                    .into_bytes()
                    .into_boxed_slice()
            })
            .collect();
        let mut map: JavaHashMap<Box<[u8]>, u32> = JavaHashMap::new();
        for (i, name) in same[..10].iter().enumerate() {
            assert_eq!(map.put_unordered(name.clone(), i as u32), None);
        }
        assert!(!map.left_model());
        assert_eq!(map.capacity(), 64);
        assert_eq!(map.put_unordered(same[10].clone(), 10), None);
        assert!(map.left_model());
        // `treeifyBin` keeps a table of 64 slots.
        assert_eq!(map.capacity(), 64);
        assert_eq!(map.len(), 11);
        assert_eq!(map.remove(&*same[10]), Some(10));
        assert!(map.left_model());
    }

    /// Each expectation is the `keySet()` order a JVM (OpenJDK 27) printed
    /// for a `HashMap` filled in the given order.
    #[test]
    fn iteration_order_is_by_bucket_then_insertion() {
        let order = hash_map_order(&["L2", "L1", "Unknown", "L3"]);
        assert_eq!(order, [2, 1, 0, 3]);
        let order = hash_map_order(&["LibD", "LibA", "Unknown", "LibC", "LibB"]);
        assert_eq!(order, [2, 1, 4, 3, 0]);
        // "Aa" and "BB" share a hash code: insertion order within the bucket.
        assert_eq!(hash_map_order(&["Aa", "BB"]), [0, 1]);
        assert_eq!(hash_map_order(&["BB", "Aa"]), [0, 1]);
        // 14 keys: the table has grown to 32 slots.
        let keys: Vec<String> = (1..=14).map(|i| format!("a{i}")).collect();
        let keys: Vec<&str> = keys.iter().map(String::as_str).collect();
        let order: Vec<&str> = hash_map_order(&keys).into_iter().map(|i| keys[i]).collect();
        assert_eq!(
            order,
            [
                "a11", "a10", "a13", "a12", "a14", "a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8",
                "a9"
            ]
        );
        assert_eq!(capacity(12), 16);
        assert_eq!(capacity(13), 32);
        assert_eq!(capacity(25), 64);
    }
}

/// A `java.util.HashSet<String>` reduced to its iteration order, for text
/// Picard builds by joining one (`CompareMetrics` names the columns two
/// files do not share in this order). Each key keeps its insertion number;
/// iteration is by bucket index at the current table size, then insertion.
/// Removing a key leaves the others in place.
#[derive(Clone, Debug)]
pub struct StringHashSet {
    /// Table slots, a power of two.
    capacity: usize,
    keys: Vec<(String, u64)>,
    inserted: u64,
}

impl Default for StringHashSet {
    fn default() -> Self {
        Self::new()
    }
}

impl StringHashSet {
    /// `new HashSet<>()`: 16 slots.
    pub fn new() -> Self {
        Self {
            capacity: 16,
            keys: Vec::new(),
            inserted: 0,
        }
    }

    /// `new HashSet<>(collection)`: the JDK sizes the table for
    /// `max(n, 12)` entries (`HashMap.newHashMap`, `ceil(n / 0.75)` slots
    /// rounded up to a power of two), then adds the keys in the order given.
    pub fn copy_of<'a>(keys: impl IntoIterator<Item = &'a str>) -> Self {
        let keys: Vec<&str> = keys.into_iter().collect();
        let entries = keys.len().max(12);
        let mut set = Self {
            capacity: (entries * 4).div_ceil(3).next_power_of_two(),
            ..Self::new()
        };
        for key in keys {
            set.insert(key);
        }
        set
    }

    /// `add`: false when the key is there already. The table doubles once
    /// the entry count passes three quarters of it.
    pub fn insert(&mut self, key: &str) -> bool {
        if self.contains(key) {
            return false;
        }
        self.keys.push((key.to_owned(), self.inserted));
        self.inserted += 1;
        if self.keys.len() > self.capacity * 3 / 4 {
            self.capacity *= 2;
        }
        true
    }

    pub fn remove(&mut self, key: &str) {
        self.keys.retain(|(k, _)| k != key);
    }

    pub fn contains(&self, key: &str) -> bool {
        self.keys.iter().any(|(k, _)| k == key)
    }

    pub fn len(&self) -> usize {
        self.keys.len()
    }

    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    /// `Set.equals`: the same keys, in any order.
    pub fn same_keys(&self, other: &Self) -> bool {
        self.len() == other.len() && self.keys.iter().all(|(k, _)| other.contains(k))
    }

    /// The keys in iteration order.
    pub fn iter(&self) -> Vec<&str> {
        let mask = (self.capacity - 1) as i32;
        let mut keys: Vec<&(String, u64)> = self.keys.iter().collect();
        keys.sort_by_key(|(k, n)| (spread(string_hash_code(k)) & mask, *n));
        keys.into_iter().map(|(k, _)| k.as_str()).collect()
    }
}

/// `String.trim`: every leading and trailing char up to U+0020.
pub fn trim(text: &str) -> &str {
    text.trim_matches(|c: char| c <= ' ')
}

/// `For input string: "<text>"`, the message of most `NumberFormatException`s.
fn bad_number(text: &str) -> String {
    format!("For input string: \"{text}\"")
}

/// The message `FloatingDecimal` gives a mantissa with a second `.`.
const MULTIPLE_POINTS: &str = "multiple points";

/// A Java floating-point literal after its sign: decimal text Rust parses
/// (`NaN` and `inf` included), or a hexadecimal value, which is rounded
/// once to the target type.
enum Literal {
    Decimal(String),
    Hex(HexLiteral),
}

/// `Double.parseDouble` up to the rounding: the string trimmed, an optional
/// sign, `NaN`, `Infinity`, or digits with an optional `.` and exponent and
/// an optional `f`, `F`, `d` or `D` suffix. The flag is the minus sign.
fn java_literal(text: &str) -> Result<(bool, Literal), String> {
    let trimmed = trim(text);
    if trimmed.is_empty() {
        return Err("empty String".to_owned());
    }
    let (negative, body) = match trimmed.strip_prefix(['+', '-']) {
        Some(rest) => (trimmed.starts_with('-'), rest),
        None => (false, trimmed),
    };
    match body {
        "NaN" => return Ok((negative, Literal::Decimal("NaN".to_owned()))),
        "Infinity" => return Ok((negative, Literal::Decimal("inf".to_owned()))),
        _ => {}
    }
    if let Some(hex) = body.strip_prefix("0x").or_else(|| body.strip_prefix("0X")) {
        if second_point(hex, |b| b.is_ascii_hexdigit()) {
            return Err(MULTIPLE_POINTS.to_owned());
        }
        let hex = hex.strip_suffix(['f', 'F', 'd', 'D']).unwrap_or(hex);
        let value = hex_literal(hex).ok_or_else(|| bad_number(text))?;
        return Ok((negative, Literal::Hex(value)));
    }
    if second_point(body, |b| b.is_ascii_digit()) {
        return Err(MULTIPLE_POINTS.to_owned());
    }
    let body = body.strip_suffix(['f', 'F', 'd', 'D']).unwrap_or(body);
    let (mantissa, exponent) = match body.split_once(['e', 'E']) {
        Some((m, e)) => (m, Some(e.strip_prefix(['+', '-']).unwrap_or(e))),
        None => (body, None),
    };
    let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let mantissa_ok =
        digits(whole) && digits(fraction) && !(whole.is_empty() && fraction.is_empty());
    let exponent_ok = exponent.is_none_or(|e| !e.is_empty() && digits(e));
    if !mantissa_ok || !exponent_ok {
        return Err(bad_number(text));
    }
    Ok((negative, Literal::Decimal(body.to_owned())))
}

/// Whether the leading run of digits and points holds two points, which
/// `FloatingDecimal` reports before it checks the rest (`1..5x` and
/// `0x1..p0` are `multiple points`, `1a.5.` is not).
fn second_point(text: &str, digit: impl Fn(u8) -> bool) -> bool {
    let mut seen = false;
    for byte in text.bytes() {
        if byte == b'.' {
            if seen {
                return true;
            }
            seen = true;
        } else if !digit(byte) {
            break;
        }
    }
    false
}

/// A hexadecimal literal: its first 30 significant digits, whether a digit
/// past them is nonzero, and the power of two that scales the digits.
struct HexLiteral {
    digits: u128,
    sticky: bool,
    shift: i64,
}

impl HexLiteral {
    /// The value rounded once, half to even, to a binary format of
    /// `precision` significand bits whose least subnormal is 2^`min_lsb`
    /// (53 and -1074 for a double, 24 and -149 for a float). The result is
    /// exact in a double; past the format's range it is infinite.
    fn round(&self, precision: i64, min_lsb: i64) -> f64 {
        if self.digits == 0 {
            return 0.0;
        }
        let bits = 128 - i64::from(self.digits.leading_zeros());
        let top = self.shift + bits - 1;
        let lsb = (top - (precision - 1)).max(min_lsb);
        let dropped = lsb - self.shift;
        let units = if dropped <= 0 {
            // Fewer than `precision` bits, so the shift cannot overflow.
            self.digits << dropped.unsigned_abs()
        } else if dropped >= 128 {
            // At most 120 bits, so the value is below half a unit.
            0
        } else {
            let kept = self.digits >> dropped;
            let rest = self.digits & ((1u128 << dropped) - 1);
            let half = 1u128 << (dropped - 1);
            let up = rest > half || (rest == half && (self.sticky || kept & 1 == 1));
            kept + u128::from(up)
        };
        units as f64 * pow2(lsb)
    }
}

/// 2^`exponent` as a double: infinite above 1023, zero below -1074.
fn pow2(exponent: i64) -> f64 {
    if exponent > 1023 {
        f64::INFINITY
    } else if exponent >= -1022 {
        f64::from_bits(((exponent + 1023) as u64) << 52)
    } else if exponent >= -1074 {
        f64::from_bits(1u64 << (exponent + 1074))
    } else {
        0.0
    }
}

/// `<hex digits>[.<hex digits>](p|P)[sign]<digits>`, after the `0x`.
fn hex_literal(hex: &str) -> Option<HexLiteral> {
    let (mantissa, exponent) = hex.split_once(['p', 'P'])?;
    let unsigned = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    if unsigned.is_empty() || !unsigned.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    // Past 2^40 every literal is zero or infinite; the clamp keeps the shift
    // arithmetic in range.
    let limit = 1i64 << 40;
    let fallback = if exponent.starts_with('-') {
        -limit
    } else {
        limit
    };
    let exponent = exponent
        .parse::<i64>()
        .map_or(fallback, |e| e.clamp(-limit, limit));
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits = format!("{whole}{fraction}");
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    let significant = digits.trim_start_matches('0');
    let (kept, rest) = significant.split_at(significant.len().min(30));
    let value = if kept.is_empty() {
        0
    } else {
        u128::from_str_radix(kept, 16).ok()?
    };
    Some(HexLiteral {
        digits: value,
        sticky: rest.bytes().any(|b| b != b'0'),
        shift: exponent + 4 * rest.len() as i64 - 4 * fraction.len() as i64,
    })
}

/// `Double.parseDouble`; the error is the `NumberFormatException` message.
pub fn parse_double(text: &str) -> Result<f64, String> {
    let (negative, literal) = java_literal(text)?;
    let value = match literal {
        Literal::Decimal(body) => body.parse::<f64>().map_err(|_| bad_number(text))?,
        Literal::Hex(hex) => hex.round(53, -1074),
    };
    Ok(if negative { -value } else { value })
}

/// `Float.parseFloat`, rounded once from the literal.
pub fn parse_float(text: &str) -> Result<f32, String> {
    let (negative, literal) = java_literal(text)?;
    let value = match literal {
        Literal::Decimal(body) => body.parse::<f32>().map_err(|_| bad_number(text))?,
        // Exact in a double, so the conversion does not round again.
        Literal::Hex(hex) => hex.round(24, -149) as f32,
    };
    Ok(if negative { -value } else { value })
}

/// The first code point of each run of ten decimal digits (Unicode category
/// Nd) in the Basic Multilingual Plane, as OpenJDK 27 `Character.digit`
/// reads them (370 digits). A digit outside the plane is a surrogate pair
/// in Java, and neither half is a digit.
const DIGIT_ZEROS: [u32; 37] = [
    0x0030, 0x0660, 0x06F0, 0x07C0, 0x0966, 0x09E6, 0x0A66, 0x0AE6, 0x0B66, 0x0BE6, 0x0C66, 0x0CE6,
    0x0D66, 0x0DE6, 0x0E50, 0x0ED0, 0x0F20, 0x1040, 0x1090, 0x17E0, 0x1810, 0x1946, 0x19D0, 0x1A80,
    0x1A90, 0x1B50, 0x1BB0, 0x1C40, 0x1C50, 0xA620, 0xA8D0, 0xA900, 0xA9D0, 0xA9F0, 0xAA50, 0xABF0,
    0xFF10,
];

/// `Character.digit(c, 10)`.
fn decimal_digit(c: char) -> Option<i128> {
    let code = u32::from(c);
    DIGIT_ZEROS
        .iter()
        .find(|&&zero| (zero..zero + 10).contains(&code))
        .map(|zero| i128::from(code - zero))
}

/// `Long.parseLong` (`bits` 64) or `Integer.parseInt` (32): an optional
/// ASCII sign, then decimal digits of any script (`١٢` is 12), inside the
/// type's range. Nothing is trimmed.
pub fn parse_integer(text: &str, bits: u32) -> Result<i64, String> {
    let negative = text.starts_with('-');
    let body = text.strip_prefix(['+', '-']).unwrap_or(text);
    if body.is_empty() {
        return Err(bad_number(text));
    }
    let limit = 1i128 << (bits - 1);
    let mut magnitude: i128 = 0;
    for c in body.chars() {
        let digit = decimal_digit(c).ok_or_else(|| bad_number(text))?;
        magnitude = magnitude * 10 + digit;
        if magnitude > limit {
            return Err(bad_number(text));
        }
    }
    let value = if negative { -magnitude } else { magnitude };
    if value >= limit {
        return Err(bad_number(text));
    }
    Ok(value as i64)
}

/// `Short.parseShort`: `Integer.parseInt`, then its own range message.
pub fn parse_short(text: &str) -> Result<i64, String> {
    let value = parse_integer(text, 32)?;
    if !(-32768..=32767).contains(&value) {
        return Err(format!("Value out of range. Value:\"{text}\" Radix:10"));
    }
    Ok(value)
}

/// `Math.round(double)` (Java 8 and later): the closest `long`, ties up,
/// computed on the bits so `0.49999999999999994` rounds to 0 where
/// `floor(x + 0.5)` gives 1. NaN is 0; beyond the `long` range saturates.
pub fn java_round(value: f64) -> i64 {
    const SIGNIFICAND_WIDTH: i64 = 53;
    const EXP_BIAS: i64 = 1023;
    const EXP_BIT_MASK: i64 = 0x7FF0_0000_0000_0000;
    const SIGNIF_BIT_MASK: i64 = 0x000F_FFFF_FFFF_FFFF;
    let bits = value.to_bits().cast_signed();
    let biased_exp = (bits & EXP_BIT_MASK) >> (SIGNIFICAND_WIDTH - 1);
    let shift = (SIGNIFICAND_WIDTH - 2 + EXP_BIAS) - biased_exp;
    if shift & -64 == 0 {
        let mut r = (bits & SIGNIF_BIT_MASK) | (SIGNIF_BIT_MASK + 1);
        if bits < 0 {
            r = -r;
        }
        ((r >> shift) + 1) >> 1
    } else {
        value as i64
    }
}

/// `Double.toString` (JDK 19 and later, the form string concatenation
/// prints): the shortest digits that round-trip, as a plain decimal with at
/// least one fraction digit from 10^-3 up to 10^7 (`0.001`, `123.0`), else
/// as `d.dddE<exponent>` (`1.0E7`, `9.99E-4`). Of two shortest candidates
/// equally close, the one with the even last digit is printed. Where the
/// shortest is one digit of a subnormal, the closest two-digit decimal that
/// round-trips is printed (`Double.MIN_VALUE` is `4.9E-324`, not `5.0E-324`).
pub fn double_to_string(value: f64) -> String {
    match special_text(
        value.is_nan(),
        value.is_infinite(),
        value == 0.0,
        value.is_sign_negative(),
    ) {
        Some(text) => text,
        None => {
            let (mut digits, mut exponent) = crate::metrics_file::shortest_digits(value.abs());
            if digits.len() == 1 && value.abs() < f64::MIN_POSITIVE {
                let two = format!("{:.1e}", value.abs());
                if two.parse::<f64>() == Ok(value.abs()) {
                    (digits, exponent) = scientific_digits(&two);
                }
            }
            signed_layout(value.is_sign_negative(), &digits, exponent)
        }
    }
}

/// `Float.toString`: the same rules over the digits of the float
/// (`1234567.25f` is `1234567.2`, `Float.MIN_VALUE` is `1.4E-45`).
pub fn float_to_string(value: f32) -> String {
    match special_text(
        value.is_nan(),
        value.is_infinite(),
        value == 0.0,
        value.is_sign_negative(),
    ) {
        Some(text) => text,
        None => {
            let (mut digits, mut exponent) = scientific_digits(&format!("{:e}", value.abs()));
            // A float converts to a double exactly, so its exact digits are
            // the same. Below a power of two the lower candidate can fall
            // outside the float's rounding interval; it is kept only when it
            // reads back as the same float.
            let mut even = digits.clone();
            crate::metrics_file::prefer_even_on_tie(f64::from(value.abs()), &mut even);
            let reads_back = |d: &str| {
                format!("{}.{}e{exponent}", &d[..1], &d[1..]).parse::<f32>() == Ok(value.abs())
            };
            if even != digits && reads_back(&even) {
                digits = even;
            }
            if digits.len() == 1 && value.abs() < f32::MIN_POSITIVE {
                let two = format!("{:.1e}", value.abs());
                if two.parse::<f32>() == Ok(value.abs()) {
                    (digits, exponent) = scientific_digits(&two);
                }
            }
            signed_layout(value.is_sign_negative(), &digits, exponent)
        }
    }
}

/// The digits and exponent of Rust's `d.ddde<exp>` text.
fn scientific_digits(scientific: &str) -> (String, i64) {
    let (mantissa, exponent) = scientific.split_once('e').unwrap_or((scientific, "0"));
    let digits = mantissa.chars().filter(char::is_ascii_digit).collect();
    (digits, exponent.parse().unwrap_or(0))
}

/// `NaN`, `Infinity` and the zeros, which have no digits to lay out.
fn special_text(nan: bool, infinite: bool, zero: bool, negative: bool) -> Option<String> {
    let sign = if negative { "-" } else { "" };
    if nan {
        Some("NaN".to_owned())
    } else if infinite {
        Some(format!("{sign}Infinity"))
    } else if zero {
        Some(format!("{sign}0.0"))
    } else {
        None
    }
}

/// The JDK layout of significant `digits` whose first digit has decimal
/// `exponent`.
fn signed_layout(negative: bool, digits: &str, exponent: i64) -> String {
    let sign = if negative { "-" } else { "" };
    if (-3..7).contains(&exponent) {
        if exponent < 0 {
            let zeros = "0".repeat(exponent.unsigned_abs() as usize - 1);
            return format!("{sign}0.{zeros}{digits}");
        }
        let point = exponent as usize + 1;
        if digits.len() <= point {
            let zeros = "0".repeat(point - digits.len());
            return format!("{sign}{digits}{zeros}.0");
        }
        return format!("{sign}{}.{}", &digits[..point], &digits[point..]);
    }
    let (first, rest) = digits.split_at(1);
    let rest = if rest.is_empty() { "0" } else { rest };
    format!("{sign}{first}.{rest}E{exponent}")
}

#[cfg(test)]
mod lang_tests {
    use super::*;

    /// Each expectation is what OpenJDK 27 printed for the same value.
    #[test]
    fn doubles_print_like_double_to_string() {
        let cases = [
            (0.012_000_000_000_000_01, "0.01200000000000001"),
            (1e-3, "0.001"),
            (9.99e-4, "9.99E-4"),
            (1e7, "1.0E7"),
            (9_999_999.0, "9999999.0"),
            (123_456_789.0, "1.23456789E8"),
            (1e-7, "1.0E-7"),
            (1e300, "1.0E300"),
            (f64::MAX, "1.7976931348623157E308"),
            (100.04 - 100.0, "0.04000000000000625"),
            (0.1 + 0.2, "0.30000000000000004"),
            (-0.0, "-0.0"),
            (0.0, "0.0"),
            (2e23, "2.0E23"),
            (1.0 / 3.0, "0.3333333333333333"),
            (4.35, "4.35"),
            (1e21, "1.0E21"),
            (1e16, "1.0E16"),
            (123.0, "123.0"),
            (-500.0, "-500.0"),
            (f64::from_bits(1), "4.9E-324"),
            (f64::from_bits(2), "9.9E-324"),
            (f64::from_bits(3), "1.5E-323"),
            (f64::from_bits(10), "4.9E-323"),
            (-1e-320, "-1.0E-320"),
            (2.5e-323, "2.5E-323"),
            (f64::NAN, "NaN"),
            (f64::NEG_INFINITY, "-Infinity"),
        ];
        for (value, text) in cases {
            assert_eq!(double_to_string(value), text, "{value:e}");
        }
    }

    #[test]
    fn floats_print_like_float_to_string() {
        let cases = [
            (0.1f32, "0.1"),
            (1.0f32 / 3.0, "0.33333334"),
            (1e-4f32, "1.0E-4"),
            (1e7f32, "1.0E7"),
            (16_777_216f32, "1.6777216E7"),
            (f32::MAX, "3.4028235E38"),
            (0.3f32, "0.3"),
            (1_234_567f32 + 0.25, "1234567.2"),
            (3_897_416f32 + 0.25, "3897416.2"),
            (-1_234_567f32 - 0.75, "-1234567.8"),
            (16_777_215f32, "1.6777215E7"),
            (9.5f32, "9.5"),
            (f32::from_bits(1), "1.4E-45"),
            (f32::from_bits(3), "4.2E-45"),
            (f32::from_bits(4), "5.6E-45"),
            (f32::from_bits(7), "9.8E-45"),
            (1e-40f32, "1.0E-40"),
            (1e-39f32, "1.0E-39"),
        ];
        for (value, text) in cases {
            assert_eq!(float_to_string(value), text, "{value:e}");
        }
    }

    /// The `NumberFormatException` messages OpenJDK 27 gives.
    #[test]
    fn numbers_parse_like_java() {
        assert_eq!(
            parse_integer("", 64),
            Err("For input string: \"\"".to_owned())
        );
        assert_eq!(
            parse_integer("-", 64),
            Err("For input string: \"-\"".to_owned())
        );
        assert!(parse_integer(" 5", 64).is_err());
        assert!(parse_integer("9223372036854775808", 64).is_err());
        assert_eq!(parse_integer("9223372036854775807", 64), Ok(i64::MAX));
        assert!(parse_integer("2147483648", 32).is_err());
        assert_eq!(parse_integer("+5", 32), Ok(5));
        assert_eq!(
            parse_short("70000"),
            Err("Value out of range. Value:\"70000\" Radix:10".to_owned())
        );
        assert_eq!(parse_double(""), Err("empty String".to_owned()));
        assert_eq!(parse_double("   "), Err("empty String".to_owned()));
        assert_eq!(
            parse_double("abc"),
            Err("For input string: \"abc\"".to_owned())
        );
        assert_eq!(
            parse_double("1e"),
            Err("For input string: \"1e\"".to_owned())
        );
        assert_eq!(parse_double("."), Err("For input string: \".\"".to_owned()));
        assert_eq!(
            parse_double("inf"),
            Err("For input string: \"inf\"".to_owned())
        );
        assert!(parse_double("+NaN").is_ok_and(f64::is_nan));
        assert_eq!(parse_double("-Infinity"), Ok(f64::NEG_INFINITY));
        assert_eq!(parse_double("1."), Ok(1.0));
        assert_eq!(parse_double(".5f"), Ok(0.5));
        assert_eq!(parse_double(" 1 "), Ok(1.0));
        assert_eq!(parse_double("1e400"), Ok(f64::INFINITY));
        assert_eq!(parse_float("1e40"), Ok(f32::INFINITY));
        assert_eq!(parse_double("0x1p3"), Ok(8.0));
        assert_eq!(parse_double("-0x1.8P-1d"), Ok(-0.75));
        assert_eq!(parse_double("0x0p9999"), Ok(0.0));
        assert!(parse_double("0x1").is_err());
        for text in [
            "1..5", "..5", "0.5.", "1.2.3e4", ".5.5", "-1..5", " 1..5", "0x1..p0",
        ] {
            assert_eq!(
                parse_double(text),
                Err("multiple points".to_owned()),
                "{text}"
            );
        }
        for text in ["1a.5.", "1.5e3.2", "1e5..", "0x1.p0.", "0xg..p0"] {
            assert_eq!(parse_double(text), Err(bad_number(text)), "{text}");
        }
        assert_eq!(parse_float("1..5"), Err("multiple points".to_owned()));
    }

    /// Hexadecimal literals round once, half to even, as OpenJDK 27 rounds
    /// them (the raw bits Java printed).
    #[test]
    fn hex_literals_round_like_java() {
        let doubles = [
            ("0x0.80000001p-1074", 0x1),
            ("0x1.00000000000008p0", 0x3ff0_0000_0000_0000),
            ("0x1.000000000000081p0", 0x3ff0_0000_0000_0001),
            (
                "0x1.0000000000000800000000000000000001p0",
                0x3ff0_0000_0000_0001,
            ),
            ("0x.0000000000000000000000000000000000000000001p-900", 0x4),
            ("0xfffffffffffffffffffffffffffffffffffffp-1200", 0x40_0000),
            ("0x1.fffffffffffff8p1023", 0x7ff0_0000_0000_0000),
            ("0x1.fffffffffffff7ffffp1023", 0x7fef_ffff_ffff_ffff),
            ("0x0.0000000000001p-1022", 0x1),
            ("0x0.00000000000008p-1022", 0x0),
            ("0x0.000000000000080001p-1022", 0x1),
            ("0x0.00000000000018p-1022", 0x2),
        ];
        for (text, bits) in doubles {
            assert_eq!(parse_double(text).map(f64::to_bits), Ok(bits), "{text}");
        }
        let floats = [
            ("0x1.000001p0", 0x3f80_0000),
            ("0x1.0000010000001p0", 0x3f80_0001),
            ("0x1.00000100000000000000001p0", 0x3f80_0001),
            ("0x1p-150", 0x0),
            ("0x1.0000000001p-150", 0x1),
        ];
        for (text, bits) in floats {
            assert_eq!(parse_float(text).map(f32::to_bits), Ok(bits), "{text}");
        }
    }

    /// `Long.parseLong` reads a decimal digit of any script in the Basic
    /// Multilingual Plane, as OpenJDK 27 does.
    #[test]
    fn integers_read_unicode_digits() {
        assert_eq!(parse_integer("\u{661}\u{662}", 64), Ok(12));
        assert_eq!(parse_integer("\u{96b}", 32), Ok(5));
        assert_eq!(parse_integer("\u{ff11}\u{ff12}", 64), Ok(12));
        assert_eq!(parse_integer("-\u{ff11}", 64), Ok(-1));
        assert_eq!(parse_integer("+\u{663}", 32), Ok(3));
        assert_eq!(parse_integer("1\u{662}", 64), Ok(12));
        assert_eq!(
            parse_integer("922337203685477580\u{ff17}", 64),
            Ok(i64::MAX)
        );
        assert_eq!(
            parse_integer("-922337203685477580\u{ff18}", 64),
            Ok(i64::MIN)
        );
        assert!(parse_integer("922337203685477580\u{ff18}", 64).is_err());
        assert!(parse_integer("214748364\u{ff18}", 32).is_err());
        assert_eq!(parse_integer("-214748364\u{ff18}", 32), Ok(-2_147_483_648));
        // Mathematical bold digits lie outside the plane.
        assert!(parse_integer("\u{1d7cf}\u{1d7d0}", 64).is_err());
        assert_eq!(
            parse_integer(&format!("{}1", "\u{ff10}".repeat(19)), 64),
            Ok(1)
        );
    }

    /// Orders an OpenJDK 27 `HashSet` printed for the same insertions.
    #[test]
    fn hash_set_iterates_like_java() {
        let keys =
            |n: usize| -> Vec<String> { (0..n).map(|i| format!("K{}", i * 7919 % 1000)).collect() };
        let expected = [
            (3, "K838,K919,K0"),
            (
                12,
                "K838,K271,K919,K595,K0,K352,K676,K433,K757,K109,K514,K190",
            ),
            (
                13,
                "K271,K595,K0,K352,K676,K433,K757,K109,K514,K838,K28,K919,K190",
            ),
            (
                24,
                "K380,K271,K595,K0,K299,K461,K352,K676,K137,K542,K433,K785,K757,K218,K109,K623,\
                 K514,K866,K838,K28,K704,K947,K919,K190",
            ),
            (
                25,
                "K271,K595,K0,K299,K352,K676,K137,K433,K757,K218,K514,K838,K28,K919,K380,K461,\
                 K542,K785,K109,K56,K623,K866,K704,K947,K190",
            ),
        ];
        for (n, order) in expected {
            let keys = keys(n);
            let set = StringHashSet::copy_of(keys.iter().map(String::as_str));
            assert_eq!(set.iter().join(","), order, "{n} keys");
        }
        let base: Vec<String> = (0..10).map(|i| format!("A{i}")).collect();
        let mut grown = StringHashSet::copy_of(base.iter().map(String::as_str));
        for i in 0..20 {
            grown.insert(&format!("B{i}"));
        }
        assert_eq!(
            grown.iter().join(","),
            "A0,A1,A2,A3,A4,A5,A6,A7,A8,A9,B10,B11,B12,B13,B14,B15,B16,B17,B18,B19,B0,B1,B2,B3,\
             B4,B5,B6,B7,B8,B9"
        );
    }
}

/// The UTF-8 bytes of a Java string htsjdk made one character per byte
/// (`StringUtil.bytesToString`): a byte from `0x80` up is the character of
/// that value, which UTF-8 writes as two bytes.
pub fn latin1_utf8(bytes: &[u8]) -> std::borrow::Cow<'_, [u8]> {
    if bytes.is_ascii() {
        return std::borrow::Cow::Borrowed(bytes);
    }
    let mut out = Vec::with_capacity(bytes.len() * 2);
    for &byte in bytes {
        if byte.is_ascii() {
            out.push(byte);
        } else {
            out.push(0xC0 | (byte >> 6));
            out.push(0x80 | (byte & 0x3F));
        }
    }
    std::borrow::Cow::Owned(out)
}

/// The bytes an `OutputStreamWriter` over ISO-8859-1 writes for `text`: a
/// character up to U+00FF as its one byte, any other as `?` (one `?` for a
/// character outside the Basic Multilingual Plane, a surrogate pair in
/// Java).
pub fn iso_8859_1(text: &str) -> std::borrow::Cow<'_, [u8]> {
    if text.is_ascii() {
        return std::borrow::Cow::Borrowed(text.as_bytes());
    }
    std::borrow::Cow::Owned(
        text.chars()
            .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'?'))
            .collect(),
    )
}

/// `new String(bytes, UTF_8)`: each malformed sequence becomes U+FFFD as
/// the JDK's decoder replaces it. That is Rust's `from_utf8_lossy` but for
/// an encoded surrogate: `ED` followed by `A0` to `BF` is one malformed
/// unit of 3 bytes when a continuation byte follows, else of 2.
pub fn decode_utf8(bytes: &[u8]) -> std::borrow::Cow<'_, str> {
    let first = match std::str::from_utf8(bytes) {
        Ok(text) => return std::borrow::Cow::Borrowed(text),
        Err(error) => error,
    };
    let mut out = String::with_capacity(bytes.len() + 2);
    let mut rest = bytes;
    let mut error = Some(first);
    while let Some(e) = error {
        let (valid, after) = rest.split_at(e.valid_up_to());
        out.push_str(std::str::from_utf8(valid).unwrap_or_default());
        out.push('\u{FFFD}');
        let skip = match after {
            [0xED, 0xA0..=0xBF, 0x80..=0xBF, ..] => 3,
            [0xED, 0xA0..=0xBF, ..] => 2,
            _ => e.error_len().unwrap_or(after.len()),
        };
        rest = &after[skip..];
        error = std::str::from_utf8(rest).err();
    }
    out.push_str(std::str::from_utf8(rest).unwrap_or_default());
    std::borrow::Cow::Owned(out)
}

#[cfg(test)]
mod utf8_tests {
    use super::decode_utf8;

    /// Each expectation is what `new String(bytes, UTF_8)` gave on
    /// OpenJDK 27.
    #[test]
    fn malformed_bytes_decode_as_the_jdk_decodes_them() {
        let units =
            |bytes: &[u8]| -> Vec<u32> { decode_utf8(bytes).chars().map(u32::from).collect() };
        let r = 0xFFFD;
        assert_eq!(units(&[0xED, 0xA0, 0x80]), [r]);
        assert_eq!(units(&[0xED, 0xA0, 0x41]), [r, 0x41]);
        assert_eq!(units(&[0xED, 0xA0]), [r]);
        assert_eq!(units(&[0xED, 0xBF, 0xBF]), [r]);
        assert_eq!(units(&[0xED, 0x9F, 0xBF]), [0xD7FF]);
        assert_eq!(units(&[0xED, 0xA0, 0x80, 0xED, 0xB0, 0x80]), [r, r]);
        assert_eq!(units(&[0xE0, 0x80, 0x80]), [r, r, r]);
        assert_eq!(units(&[0xE0, 0xA0]), [r]);
        assert_eq!(units(&[0xF0, 0x80, 0x80, 0x80]), [r, r, r, r]);
        assert_eq!(units(&[0xF4, 0x90, 0x80, 0x80]), [r, r, r, r]);
        assert_eq!(units(&[0xC0, 0x80]), [r, r]);
        assert_eq!(units(&[0xE2, 0x82, 0x41]), [r, 0x41]);
        assert_eq!(units(&[0x41, 0xED, 0xA0, 0x80, 0x42]), [0x41, r, 0x42]);
        assert_eq!(units(&[0xED, 0xA0, 0xC0]), [r, r]);
        assert_eq!(units(&[0xED, 0x80]), [r]);
        assert_eq!(units(&[0xED]), [r]);
        assert_eq!(decode_utf8(b"plain"), "plain");
    }
}

/// The iteration order of a `HashMap` whose keys (given in first-seen
/// order by their `hashCode`, no repeats) were added by `computeIfAbsent`,
/// as `Collectors.groupingBy` adds them: a new key goes to the head of its
/// bin, the table doubles before an insertion once the map holds more than
/// three quarters of it, and a bin that reaches 8 entries in a table under
/// 64 slots doubles the table. `None` when a bin would become a tree.
pub fn compute_if_absent_order(hashes: &[i32]) -> Option<Vec<usize>> {
    let bin = |hash: i32, capacity: usize| (spread(hash) & (capacity as i32 - 1)) as usize;
    // `resize`: each bin split in two, its order kept.
    let grow = |bins: &Vec<Vec<usize>>, capacity: usize| {
        let mut grown: Vec<Vec<usize>> = vec![Vec::new(); capacity * 2];
        for list in bins {
            for &i in list {
                grown[bin(hashes[i], capacity * 2)].push(i);
            }
        }
        grown
    };
    let mut capacity = 16;
    let mut bins: Vec<Vec<usize>> = vec![Vec::new(); capacity];
    for (size, &hash) in hashes.iter().enumerate() {
        if size > capacity * 3 / 4 {
            bins = grow(&bins, capacity);
            capacity *= 2;
        }
        let at = bin(hash, capacity);
        let before = bins[at].len();
        bins[at].insert(0, size);
        if before >= TREEIFY_THRESHOLD - 1 {
            if capacity >= MIN_TREEIFY_CAPACITY {
                return None;
            }
            bins = grow(&bins, capacity);
            capacity *= 2;
        }
    }
    Some(bins.into_iter().flatten().collect())
}

#[cfg(test)]
mod compute_if_absent_tests {
    use super::*;

    /// Each expectation is the `keySet()` order OpenJDK printed for
    /// `Stream.of(keys).collect(Collectors.groupingBy(s -> s))`.
    #[test]
    fn grouping_by_puts_a_new_key_first_in_its_bin() {
        let keys = [
            "F1|dad|mom|kid",
            "F2|father2|mother2|sib1",
            "F2|father2|mother2|sib2",
        ];
        let hashes: Vec<i32> = keys.iter().map(|k| string_hash_code(k)).collect();
        assert_eq!(compute_if_absent_order(&hashes), Some(vec![1, 0, 2]));
        assert_eq!(hash_map_order(&keys), [0, 1, 2]);
        let check = |keys: Vec<String>, java: &str| {
            let hashes: Vec<i32> = keys.iter().map(|k| string_hash_code(k)).collect();
            let order = compute_if_absent_order(&hashes).expect("no tree");
            let got: Vec<&str> = order.iter().map(|&i| keys[i].as_str()).collect();
            assert_eq!(got.join(", "), java);
        };
        // Twenty keys: the table grows to 32 slots before the 14th.
        check(
            (0..20).map(|i| format!("k{i}")).collect(),
            "k0, k1, k2, k3, k4, k11, k5, k10, k6, k13, k7, k12, k8, k15, k9, k14, k17, k16, \
             k19, k18",
        );
        // Eight keys of one hash code: reversed in their bin.
        let mut same = Vec::new();
        for x in ["Aa", "BB"] {
            for y in ["Aa", "BB"] {
                for z in ["Aa", "BB"] {
                    same.push(format!("{x}{y}{z}"));
                }
            }
        }
        check(
            same,
            "BBBBBB, BBBBAa, BBAaBB, BBAaAa, AaBBBB, AaBBAa, AaAaBB, AaAaAa",
        );
        // Thirteen keys stay in 16 slots.
        check(
            (0..13).map(|i| format!("t{}", i * 7)).collect(),
            "t63, t84, t21, t42, t7, t56, t77, t14, t35, t49, t28, t70, t0",
        );
        assert_eq!(compute_if_absent_order(&[7; 11]), None);
    }
}

/// `String.format("%.<precision>g", value)` for a finite or NaN double, as
/// `java.util.Formatter` prints it: `precision` significant digits (the
/// decimal digits of `Double.toString`, rounded half up), never stripped of
/// zeros (`0` is `0.00000`, `12.5` is `12.5000`), plain decimal from 10^-4
/// up to 10^precision and scientific (`2.00000e-05`) outside; `NaN` and
/// `Infinity` as Java prints them. A precision of 0 is 1, as in Java.
pub fn format_general(value: f64, precision: usize) -> String {
    if value.is_nan() {
        return "NaN".to_owned();
    }
    let sign = if value.is_sign_negative() && value != 0.0 {
        "-"
    } else {
        ""
    };
    if value.is_infinite() {
        return format!("{sign}Infinity");
    }
    let precision = precision.max(1);
    if value == 0.0 {
        let zeros = "0".repeat(precision - 1);
        return if precision == 1 {
            "0".to_owned()
        } else {
            format!("0.{zeros}")
        };
    }
    let (digits, mut exponent) = scientific_digits(&format!("{:e}", value.abs()));
    let mut digits: Vec<u8> = digits.bytes().map(|b| b - b'0').collect();
    if digits.len() > precision {
        let up = digits[precision] >= 5;
        digits.truncate(precision);
        if up {
            let mut i = precision;
            loop {
                if i == 0 {
                    digits.insert(0, 1);
                    digits.truncate(precision);
                    exponent += 1;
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
    digits.resize(precision, 0);
    let text: String = digits.iter().map(|d| char::from(b'0' + d)).collect();
    if exponent < -4 || exponent >= precision as i64 {
        let mantissa = if precision == 1 {
            text.clone()
        } else {
            format!("{}.{}", &text[..1], &text[1..])
        };
        let sign_e = if exponent < 0 { '-' } else { '+' };
        return format!("{sign}{mantissa}e{sign_e}{:02}", exponent.abs());
    }
    if exponent < 0 {
        let zeros = "0".repeat((-exponent - 1) as usize);
        format!("{sign}0.{zeros}{text}")
    } else {
        let whole = exponent as usize + 1;
        if whole >= text.len() {
            format!("{sign}{text}")
        } else {
            format!("{sign}{}.{}", &text[..whole], &text[whole..])
        }
    }
}

#[cfg(test)]
mod format_general_tests {
    use super::format_general;

    #[test]
    fn percent_values_print_as_java_prints_them() {
        for (value, expected) in [
            (0.0, "0.00000"),
            (100.0, "100.000"),
            (100.0 / 3.0, "33.3333"),
            (12.5, "12.5000"),
            (2.0e-5, "2.00000e-05"),
            (0.0001, "0.000100000"),
            (99.99995, "100.000"),
            (999999.5, "1.00000e+06"),
            (5.0, "5.00000"),
            (0.5, "0.500000"),
            (66.66666666666667, "66.6667"),
            (f64::NAN, "NaN"),
        ] {
            assert_eq!(format_general(value, 6), expected, "{value}");
        }
    }
}

/// `new File(input).getAbsolutePath()` on Unix: the path as given, its
/// repeated `/` collapsed and a trailing `/` dropped (`UnixFileSystem.normalize`),
/// behind the working directory and a `/` when it is relative. `.` and `..`
/// stay and no link is followed. `ValidateSamFile` names a BAM by it in the
/// `File <path>, ` slot of a header error.
pub fn absolute_path(input: &std::path::Path) -> String {
    let cwd = std::env::current_dir()
        .map(|dir| dir.to_string_lossy().into_owned())
        .unwrap_or_default();
    absolute_path_in(&cwd, &input.to_string_lossy())
}

/// [`absolute_path`] of `input` with `cwd` as `user.dir`.
pub fn absolute_path_in(cwd: &str, input: &str) -> String {
    let path = normalize_path(input);
    if path.starts_with('/') {
        return path;
    }
    if path.is_empty() {
        return normalize_path(cwd);
    }
    let parent = normalize_path(cwd);
    if parent.ends_with('/') {
        format!("{parent}{path}")
    } else {
        format!("{parent}/{path}")
    }
}

/// `UnixFileSystem.normalize`: runs of `/` as one, no trailing `/` but for
/// the root.
pub(crate) fn normalize_path(path: &str) -> String {
    let mut out = String::with_capacity(path.len());
    for c in path.chars() {
        if c == '/' && out.ends_with('/') {
            continue;
        }
        out.push(c);
    }
    if out.len() > 1 && out.ends_with('/') {
        out.pop();
    }
    out
}

#[cfg(test)]
mod absolute_path_tests {
    use super::absolute_path_in;

    /// Picard 3.5.0's `File <path>, ` for `I=./cases/x.bam`,
    /// `I=cases/../cases/x.bam` and `I=cases//x.bam` run from `CWD` (probe
    /// files `out4/dot.txt`, `dotdot.txt`, `slash.txt` of wave W30).
    const CWD: &str = "/private/tmp/claude-501/-Users-nuin-Projects-bammetrics/\
                       5ed84873-b6ae-4fd8-9226-2b0c16eefc17/scratchpad/w30probe";

    #[test]
    fn absolute_path_forms() {
        assert_eq!(
            absolute_path_in(CWD, "./cases/h_go_bad.bam"),
            format!("{CWD}/./cases/h_go_bad.bam")
        );
        assert_eq!(
            absolute_path_in(CWD, "cases/../cases/h_go_bad.bam"),
            format!("{CWD}/cases/../cases/h_go_bad.bam")
        );
        assert_eq!(
            absolute_path_in(CWD, "cases//h_go_bad.bam"),
            format!("{CWD}/cases/h_go_bad.bam")
        );
        assert_eq!(absolute_path_in(CWD, "/a//b/"), "/a/b");
        assert_eq!(absolute_path_in("/", "x.bam"), "/x.bam");
        assert_eq!(absolute_path_in(CWD, ""), CWD);
    }
}
