//! The barcode matcher of Picard 3.5.0: `BarcodeExtractor`
//! (`calculateBarcodeMatch`, `findBestBarcode`), `DistanceMetric.distance`
//! and htsjdk-era `SingleBarcodeDistanceMetric` (`hammingDistance`,
//! `lenientHammingDistance`, `freeDistance`), ported with their early
//! exits, since the partial counts are what Picard prints.
//!
//! - The barcodes are compared in the iteration order of Picard's
//!   `HashSet<ByteString>` (`new HashSet<>(n)`, hash `31 * h + byte` over
//!   every segment's bytes as signed Java bytes). The first barcode with a
//!   strictly smaller distance becomes the best, so that order decides ties,
//!   the lower-case barcode of a near miss and both printed distances. A
//!   table whose bin would turn into a tree is refused.
//! - `DistanceMetric.distance` adds segment by segment and returns once the
//!   sum exceeds `min(MAX_MISMATCHES, best so far) + MIN_MISMATCH_DELTA`;
//!   HAMMING and LENIENT_HAMMING stop per base once the count exceeds what
//!   is left of that limit.
//! - Picard's lookup table holds, before the first read, the inline result
//!   (`isInlineMatching` true, qualities 60) for each barcode's bytes and
//!   for the all-`N` read. A read equal to such a key whose qualities are
//!   all at or above `MINIMUM_BASE_QUALITY` (or not read) gets that entry.
//!   Every other entry Picard caches equals a fresh computation, so here
//!   every other read is computed.
//! - HAMMING compares IUPAC masks (`SequenceUtil.basesEqual`: case
//!   ignored, two bytes outside IUPAC equal); FREE compares bytes, so it is
//!   case-sensitive. A read no-call (`N`, `n`, `.`) never counts.
//! - A barcode shorter than its read compares its prefix; FREE fails on
//!   unequal lengths. A barcode longer than its read is refused here (R30);
//!   Picard fails on it at startup under HAMMING.
//!
//! Integer arithmetic is Java's: `int` additions wrap.

use std::collections::HashMap;

use super::named;
use crate::error::{Error, Result};
use crate::sequence::bases_equal;

/// `DistanceMetric`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DistanceMode {
    Hamming,
    LenientHamming,
    Free,
}

impl DistanceMode {
    /// The enum value by its exact name; Barclay's text otherwise.
    pub fn parse(text: &str) -> Result<Self> {
        match text {
            "HAMMING" => Ok(DistanceMode::Hamming),
            "LENIENT_HAMMING" => Ok(DistanceMode::LenientHamming),
            "FREE" => Ok(DistanceMode::Free),
            _ => Err(Error::Usage(format!(
                "'{text}' is not a valid value for DistanceMetric."
            ))),
        }
    }
}

/// The options of `BarcodeExtractor`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MatchOptions {
    pub max_mismatches: i32,
    pub min_mismatch_delta: i32,
    pub max_no_calls: i32,
    pub min_base_quality: i32,
    pub mode: DistanceMode,
}

impl Default for MatchOptions {
    /// Picard's defaults.
    fn default() -> Self {
        Self {
            max_mismatches: 1,
            min_mismatch_delta: 1,
            max_no_calls: 2,
            min_base_quality: 0,
            mode: DistanceMode::Hamming,
        }
    }
}

/// `BarcodeExtractor.BarcodeMatch`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BarcodeMatch {
    pub matched: bool,
    /// The barcode as given when matched; the best barcode in lower case
    /// for a near miss; empty otherwise.
    pub barcode: Vec<u8>,
    pub mismatches: i32,
    pub mismatches_to_second_best: i32,
}

/// The quality of Picard's prefilled lookup entries (`perfectScores`).
const PERFECT_QUALITY: u8 = 60;

/// `SequenceUtil.isNoCall`.
fn is_no_call(b: u8) -> bool {
    b == b'N' || b == b'n' || b == b'.'
}

/// `ByteString.hashCode`: `31 * h + byte` over every segment.
fn byte_string_hash(segments: &[Vec<u8>]) -> i32 {
    segments.iter().flatten().fold(0i32, |h, &b| {
        h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
    })
}

/// Picard's `ArrayIndexOutOfBoundsException`, named.
fn out_of_bounds(index: usize, length: usize) -> Error {
    named(format!(
        "ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length} while matching barcodes"
    ))
}

/// The barcode matcher of one run.
#[derive(Clone, Debug)]
pub struct Matcher {
    /// The barcodes, each one segment per barcode read, in `HashSet` order.
    barcodes: Vec<Vec<Vec<u8>>>,
    /// The prefilled lookup entries by the read's concatenated bytes.
    prefilled: HashMap<Vec<u8>, BarcodeMatch>,
    lengths: Vec<usize>,
    opts: MatchOptions,
}

impl Matcher {
    /// `new BarcodeExtractor(...)`: `barcodes` in the order of Picard's
    /// `barcodeToMetrics` values, one segment per B read of length
    /// `b_lengths`.
    pub fn new(barcodes: &[Vec<Vec<u8>>], b_lengths: &[usize], opts: MatchOptions) -> Result<Self> {
        for barcode in barcodes {
            if barcode.len() != b_lengths.len() {
                return Err(named(format!(
                    "a barcode has {} segments for {} barcode reads",
                    barcode.len(),
                    b_lengths.len()
                )));
            }
            for (segment, &length) in barcode.iter().zip(b_lengths) {
                if segment.len() > length {
                    return Err(named(format!(
                        "barcode {} is longer than its {length} barcode cycles",
                        String::from_utf8_lossy(segment)
                    )));
                }
            }
        }
        let mut distinct: Vec<Vec<Vec<u8>>> = Vec::with_capacity(barcodes.len());
        let mut kept = std::collections::HashSet::with_capacity(barcodes.len());
        for barcode in barcodes {
            if kept.insert(barcode.clone()) {
                distinct.push(barcode.clone());
            }
        }
        let hashes: Vec<i32> = distinct.iter().map(|b| byte_string_hash(b)).collect();
        let order =
            crate::java::hash_map_order_sized(&hashes, barcodes.len()).ok_or_else(|| {
                named("the barcodes collide in one Java hash bin; their order cannot be reproduced")
            })?;
        let ordered = order.into_iter().map(|i| distinct[i].clone()).collect();
        let mut matcher = Self {
            barcodes: ordered,
            prefilled: HashMap::new(),
            lengths: b_lengths.to_vec(),
            opts,
        };
        let perfect: Vec<Vec<u8>> = b_lengths
            .iter()
            .map(|&n| vec![PERFECT_QUALITY; n])
            .collect();
        let perfect_refs: Vec<&[u8]> = perfect.iter().map(Vec::as_slice).collect();
        let no_call: Vec<Vec<u8>> = b_lengths.iter().map(|&n| vec![b'N'; n]).collect();
        for key in barcodes.iter().chain(std::iter::once(&no_call)) {
            let reads: Vec<&[u8]> = key.iter().map(Vec::as_slice).collect();
            let found = matcher.calculate(&reads, Some(&perfect_refs), true)?;
            let fits = key.iter().zip(b_lengths).all(|(s, &n)| s.len() == n);
            if fits {
                matcher.prefilled.insert(key.concat(), found);
            }
        }
        Ok(matcher)
    }

    /// The barcodes in the order they are compared.
    pub fn barcodes(&self) -> &[Vec<Vec<u8>>] {
        &self.barcodes
    }

    /// `findBestBarcode(reads, quals, false)`: the B reads' bases and,
    /// when Picard reads them, their qualities.
    pub fn find_best(&self, reads: &[&[u8]], quals: Option<&[&[u8]]>) -> Result<BarcodeMatch> {
        let all_good = quals.is_none_or(|qs| {
            qs.iter()
                .flat_map(|q| q.iter())
                .all(|&q| i32::from(q as i8) >= self.opts.min_base_quality)
        });
        if all_good && reads.len() == self.lengths.len() {
            let fits = reads.iter().zip(&self.lengths).all(|(r, &n)| r.len() == n);
            if fits && !self.prefilled.is_empty() {
                let key = reads.concat();
                if let Some(found) = self.prefilled.get(&key) {
                    return Ok(found.clone());
                }
            }
        }
        self.calculate(reads, quals, false)
    }

    /// `calculateBarcodeMatch`.
    fn calculate(
        &self,
        reads: &[&[u8]],
        quals: Option<&[&[u8]]>,
        inline: bool,
    ) -> Result<BarcodeMatch> {
        let o = &self.opts;
        let mut total: i32 = 0;
        let mut no_calls: i32 = 0;
        for read in reads {
            total = total.wrapping_add(read.len() as i32);
            for &b in *read {
                if is_no_call(b) {
                    no_calls += 1;
                }
                if inline && no_calls > o.max_no_calls {
                    return Ok(BarcodeMatch {
                        matched: false,
                        barcode: Vec::new(),
                        mismatches: total,
                        mismatches_to_second_best: 0,
                    });
                }
            }
        }
        let mut best_count = total.wrapping_add(1);
        let mut second_count = total.wrapping_add(1);
        let mut best: Option<&Vec<Vec<u8>>> = None;
        for barcode in &self.barcodes {
            let limit = o
                .max_mismatches
                .min(best_count)
                .wrapping_add(o.min_mismatch_delta);
            let d = self.distance(barcode, reads, quals, limit)?;
            if d < best_count {
                if best.is_some() {
                    second_count = best_count;
                }
                best_count = d;
                best = Some(barcode);
            } else if d < second_count {
                second_count = d;
            }
        }
        let matched = best.is_some()
            && no_calls <= o.max_no_calls
            && best_count <= o.max_mismatches
            && second_count.wrapping_sub(best_count) >= o.min_mismatch_delta;
        let mut found = BarcodeMatch {
            matched,
            barcode: Vec::new(),
            mismatches: best_count,
            mismatches_to_second_best: second_count,
        };
        match best {
            Some(barcode) if matched => found.barcode = barcode.concat(),
            Some(barcode) if !inline && no_calls.wrapping_add(best_count) < total => {
                found.barcode = String::from_utf8_lossy(&barcode.concat())
                    .to_lowercase()
                    .into_bytes();
            }
            _ => found.mismatches = total,
        }
        Ok(found)
    }

    /// `DistanceMetric.distance`.
    fn distance(
        &self,
        barcode: &[Vec<u8>],
        reads: &[&[u8]],
        quals: Option<&[&[u8]]>,
        limit: i32,
    ) -> Result<i32> {
        let mut sum: i32 = 0;
        for (j, segment) in barcode.iter().enumerate() {
            let read = *reads.get(j).ok_or_else(|| out_of_bounds(j, reads.len()))?;
            let qual = match quals {
                None => None,
                Some(qs) => Some(*qs.get(j).ok_or_else(|| out_of_bounds(j, qs.len()))?),
            };
            let metric = Single::new(
                segment,
                read,
                qual,
                self.opts.min_base_quality,
                limit.wrapping_sub(sum),
            )?;
            let d = match self.opts.mode {
                DistanceMode::Hamming => metric.hamming()?,
                DistanceMode::LenientHamming => metric.lenient_hamming(),
                DistanceMode::Free => metric.free()?,
            };
            sum = sum.wrapping_add(d);
            if sum > limit {
                return Ok(sum);
            }
        }
        Ok(sum)
    }
}

/// `SingleBarcodeDistanceMetric`.
pub struct Single<'a> {
    barcode: &'a [u8],
    read: &'a [u8],
    quals: Option<&'a [u8]>,
    masked: std::borrow::Cow<'a, [u8]>,
    min_quality: i32,
    max: i32,
}

impl<'a> Single<'a> {
    /// The constructor, `maskIfAnySmaller` included: a read with a quality
    /// under `min_quality` gets `.` at each such base.
    pub fn new(
        barcode: &'a [u8],
        read: &'a [u8],
        quals: Option<&'a [u8]>,
        min_quality: i32,
        max: i32,
    ) -> Result<Self> {
        let low = |q: &u8| i32::from(*q as i8) < min_quality;
        let masked = match quals {
            Some(qs) if qs.iter().any(low) => {
                let mut copy = read.to_vec();
                for (i, q) in qs.iter().enumerate() {
                    if low(q) {
                        let slot = copy
                            .get_mut(i)
                            .ok_or_else(|| out_of_bounds(i, read.len()))?;
                        *slot = b'.';
                    }
                }
                std::borrow::Cow::Owned(copy)
            }
            _ => std::borrow::Cow::Borrowed(read),
        };
        Ok(Self {
            barcode,
            read,
            quals,
            masked,
            min_quality,
            max,
        })
    }

    /// `hammingDistance`.
    pub fn hamming(&self) -> Result<i32> {
        let mut n: i32 = 0;
        let mut i = 0;
        while i < self.barcode.len() && i < self.read.len() && n <= self.max {
            let r = self.read[i];
            if is_no_call(r) {
                i += 1;
                continue;
            }
            if !bases_equal(self.barcode[i], r) {
                n += 1;
                i += 1;
                continue;
            }
            if let Some(qs) = self.quals {
                let q = *qs.get(i).ok_or_else(|| out_of_bounds(i, qs.len()))?;
                if i32::from(q as i8) < self.min_quality {
                    n += 1;
                }
            }
            i += 1;
        }
        Ok(n)
    }

    /// `lenientHammingDistance`.
    pub fn lenient_hamming(&self) -> i32 {
        let mut n: i32 = 0;
        let mut i = 0;
        while i < self.barcode.len() && i < self.masked.len() && n <= self.max {
            let r = self.masked[i];
            if !is_no_call(r) && !bases_equal(self.barcode[i], r) {
                n += 1;
            }
            i += 1;
        }
        n
    }

    /// `freeDistance`: the banded edit distance with free leading and
    /// trailing indels on reversed copies, `max + 1` once the band passes
    /// `max`, Java `int` arithmetic throughout.
    pub fn free(&self) -> Result<i32> {
        const EDIT_COST: i32 = 1;
        let n = self.barcode.len();
        if n != self.read.len() {
            return Err(named(format!(
                "IllegalArgumentException: This version of freeDistance is specifically made for comparing strings of equal length. found {n} and {}.",
                self.read.len()
            )));
        }
        if n == 0 {
            return Ok(0);
        }
        let max = self.max;
        let barcode_rev: Vec<u8> = self.barcode.iter().rev().copied().collect();
        let read_rev: Vec<u8> = self.masked.iter().rev().copied().collect();
        let n32 = n as i32;
        let mut previous = vec![0i32; n + 1];
        let mut cost = vec![i32::MAX; n + 1];
        let boundary = n32.min(max).wrapping_add(1);
        // `Arrays.fill(previousCost, boundary, length, MAX)`: a boundary
        // outside 0..=length throws in Java; only a negative max reaches it.
        if boundary < 0 || boundary as usize > n + 1 {
            return Err(named(format!(
                "ArrayIndexOutOfBoundsException: fill from {boundary} in an array of length {}",
                n + 1
            )));
        }
        for slot in previous.iter_mut().skip(boundary as usize) {
            *slot = i32::MAX;
        }
        for j in 1..=n32 {
            let read_j = read_rev[(j - 1) as usize];
            cost[0] = 0;
            let min = 1.max(j.wrapping_sub(max));
            let high = if j > i32::MAX.wrapping_sub(max) {
                n32
            } else {
                n32.min(j.wrapping_add(max))
            };
            if min > 1 {
                let at = usize::try_from(min - 1).map_err(|_| out_of_bounds(0, n + 1))?;
                *cost.get_mut(at).ok_or_else(|| out_of_bounds(at, n + 1))? =
                    i32::MAX.wrapping_sub(max);
            }
            let mut min_cost = i32::MAX;
            let mut i = min;
            while i <= high {
                let iu = i as usize;
                let at = |k: usize, len: usize| out_of_bounds(k, len);
                let b = *barcode_rev.get(iu - 1).ok_or_else(|| at(iu - 1, n))?;
                let value = if b == read_j || is_no_call(read_j) {
                    *previous.get(iu - 1).ok_or_else(|| at(iu - 1, n + 1))?
                } else {
                    let snp = *previous.get(iu - 1).ok_or_else(|| at(iu - 1, n + 1))?;
                    let del = *cost.get(iu - 1).ok_or_else(|| at(iu - 1, n + 1))?;
                    let ins = *previous.get(iu).ok_or_else(|| at(iu, n + 1))?;
                    snp.min(del).min(ins).wrapping_add(EDIT_COST)
                };
                *cost.get_mut(iu).ok_or_else(|| at(iu, n + 1))? = value;
                let to_center = (i - j).wrapping_abs();
                min_cost = min_cost.min(value.wrapping_add(to_center.wrapping_mul(EDIT_COST)));
                i += 1;
            }
            if min_cost > max {
                return Ok(max.wrapping_add(EDIT_COST));
            }
            std::mem::swap(&mut previous, &mut cost);
        }
        if previous[n] > max {
            return Ok(max.wrapping_add(EDIT_COST));
        }
        Ok(previous[n])
    }
}

#[cfg(test)]
mod tests;
