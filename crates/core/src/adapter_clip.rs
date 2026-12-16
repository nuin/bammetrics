//! Picard 3.5.0's adapter clipping: `ClippingUtility`, `AdapterPair`, the nine
//! `IlluminaAdapterPair` values, `CustomAdapterPair` and `AdapterMarker`, as
//! MarkIlluminaAdapters runs them (wave W23).
//!
//! An adapter is matched at the highest read position where a prefix of it fits
//! with at most `(int)(length * rate)` mismatches, walking from the read end
//! ([`find_index_of_clip_sequence`]). The `XT` value is that 0-based position plus
//! one. Single reads and read 1 are matched against the 3' adapter, read 2 against
//! the 5' adapter in read order; both on the bases in sequencing order
//! ([`read_order_bases`]).
//!
//! [`AdapterMarker`] truncates every pair to the adapter length, merges equal
//! truncated pairs, tallies which pair matched until the threshold, then keeps
//! the most frequent `keep` pairs. Picard keeps the counts in a `TreeMap` keyed by
//! count, filled in `HashMap` order of the pairs, so two pairs with one count
//! collapse to the later in hash order. At the threshold call, Picard strips `XT`
//! from every record of a pair it drops that it still holds; a SAM or BAM writer
//! has encoded the earlier ones already, so only the current record or pair
//! changes, and [`AdapterMarker::mark_single`] and [`AdapterMarker::mark_pair`]
//! return the final `XT` of the call. `adapter.rs` is `AdapterUtility`, another
//! algorithm.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::java::{hash_map_order_by_hash, string_hash_code};
use crate::sequence::{bases_equal, is_no_call, reverse_complement};

/// `ClippingUtility.MIN_MATCH_BASES`.
pub const MIN_MATCH_BASES: i32 = 12;
/// `ClippingUtility.MIN_MATCH_PE_BASES`.
pub const MIN_MATCH_PE_BASES: i32 = 6;
/// `ClippingUtility.MAX_ERROR_RATE`.
pub const MAX_ERROR_RATE: f64 = 0.1;
/// `ClippingUtility.MAX_PE_ERROR_RATE`.
pub const MAX_PE_ERROR_RATE: f64 = 0.1;
/// `AdapterMarker.DEFAULT_ADAPTER_LENGTH`.
pub const DEFAULT_ADAPTER_LENGTH: i32 = 30;
/// `AdapterMarker.DEFAULT_PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN`.
pub const DEFAULT_PRUNE_AFTER: i32 = 100;
/// `AdapterMarker.DEFAULT_NUM_ADAPTERS_TO_KEEP`.
pub const DEFAULT_NUM_ADAPTERS_TO_KEEP: i32 = 1;

/// Picard's `IlluminaAdapterPair`, in enum order.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum IlluminaAdapterPair {
    PairedEnd,
    Indexed,
    SingleEnd,
    NexteraV1,
    NexteraV2,
    DualIndexed,
    Fluidigm,
    TruseqSmallrna,
    AlternativeSingleEnd,
}

/// (name, 5', 3') of each value, in enum order.
const TABLE: [(&str, &str, &str); 9] = [
    (
        "PAIRED_END",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "INDEXED",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "SINGLE_END",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "NEXTERA_V1",
        "AATGATACGGCGACCACCGAGATCTACACGCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG",
        "CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCGNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "NEXTERA_V2",
        "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
        "CTGTCTCTTATACACATCTCCGAGCCCACGAGACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "DUAL_INDEXED",
        "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "FLUIDIGM",
        "AATGATACGGCGACCACCGAGATCTACACTGACGACATGGTTCTACA",
        "AGACCAAGTCTCTGCTACCGTANNNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "TRUSEQ_SMALLRNA",
        "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC",
        "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "ALTERNATIVE_SINGLE_END",
        "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACGATC",
        "TCGTATGCCGTCTTCTGCTTG",
    ),
];

impl IlluminaAdapterPair {
    /// Every value in enum order.
    pub const ALL: [Self; 9] = [
        Self::PairedEnd,
        Self::Indexed,
        Self::SingleEnd,
        Self::NexteraV1,
        Self::NexteraV2,
        Self::DualIndexed,
        Self::Fluidigm,
        Self::TruseqSmallrna,
        Self::AlternativeSingleEnd,
    ];

    fn row(self) -> (&'static str, &'static str, &'static str) {
        TABLE[self as usize]
    }

    /// The enum name, `PAIRED_END`.
    pub fn name(self) -> &'static str {
        self.row().0
    }

    /// The value of an enum name; names are case-sensitive, as Picard's parser.
    pub fn parse(text: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|p| p.name() == text)
    }

    /// The 5' adapter as Picard declares it.
    pub fn five_prime(self) -> &'static str {
        self.row().1
    }

    /// The 3' adapter, in read order.
    pub fn three_prime(self) -> &'static str {
        self.row().2
    }

    /// The pair as `AdapterPair` holds it.
    pub fn pair(self) -> AdapterPair {
        AdapterPair::new(
            self.name(),
            self.five_prime().as_bytes(),
            self.three_prime().as_bytes(),
        )
    }
}

/// An adapter pair: the 5' adapter as given and in read order (its reverse
/// complement), and the 3' adapter.
#[derive(Clone, Debug)]
pub struct AdapterPair {
    pub name: String,
    pub five_prime: Vec<u8>,
    pub five_prime_read_order: Vec<u8>,
    pub three_prime: Vec<u8>,
}

impl AdapterPair {
    /// A pair whose 5' read order is the reverse complement of `five_prime`.
    pub fn new(name: &str, five_prime: &[u8], three_prime: &[u8]) -> Self {
        AdapterPair {
            name: name.to_owned(),
            five_prime: five_prime.to_vec(),
            five_prime_read_order: reverse_complement(five_prime),
            three_prime: three_prime.to_vec(),
        }
    }

    /// `CustomAdapterPair`: the strings as typed.
    pub fn custom(five_prime: &[u8], three_prime: &[u8]) -> Self {
        Self::new("Custom adapter pair", five_prime, three_prime)
    }
}

/// `ClippingUtility.findIndexOfClipSequence`: the highest start in `read` where
/// a prefix of `adapter` (the whole adapter when it fits) matches with at most
/// `(int)(length * max_error_rate)` mismatches. An adapter `N`, `n` or `.`
/// matches anything; a read `N` mismatches a base. A `min_match` of 0 or less
/// matches past the read end.
pub fn find_index_of_clip_sequence(
    read: &[u8],
    adapter: &[u8],
    min_match: i32,
    max_error_rate: f64,
) -> Option<usize> {
    let read_length = read.len() as i64;
    let min_match = i64::from(min_match);
    if read_length < min_match {
        return None;
    }
    let mut start = read_length - min_match;
    while start > -1 {
        let length = (read_length - start).min(adapter.len() as i64);
        let allowed = (length as f64 * max_error_rate) as i64;
        let mut mismatches = 0i64;
        let fits = (0..length.max(0) as usize).all(|i| {
            let base = adapter[i];
            if is_no_call(base) || bases_equal(base, read[start as usize + i]) {
                return true;
            }
            mismatches += 1;
            mismatches <= allowed
        });
        if fits {
            return Some(start as usize);
        }
        start -= 1;
    }
    None
}

/// The record's bases in sequencing order: reverse complemented on flag 0x10,
/// as Picard's `ClippingUtility.getReadBases`.
pub fn read_order_bases(record: &RawRecord) -> Vec<u8> {
    let bases = record.bases();
    if record.flags() & 0x10 != 0 {
        reverse_complement(&bases)
    } else {
        bases
    }
}

/// `adapterTrimIlluminaSingleRead`: the first pair whose 3' adapter matches,
/// as (pair index, `XT`).
pub fn trim_single(
    bases: &[u8],
    min_match: i32,
    rate: f64,
    adapters: &[AdapterPair],
) -> Option<(usize, i32)> {
    adapters.iter().enumerate().find_map(|(i, pair)| {
        find_index_of_clip_sequence(bases, &pair.three_prime, min_match, rate)
            .map(|index| (i, xt(index)))
    })
}

/// The `XT` of a clip position: 1-based, Java `int` arithmetic.
fn xt(index: usize) -> i32 {
    (index as i32).wrapping_add(1)
}

/// What `adapterTrimIlluminaPairedReads` sets: the matched pair and the `XT` of
/// each read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PairClip {
    pub matched: Option<usize>,
    pub xt1: Option<i32>,
    pub xt2: Option<i32>,
}

/// `adapterTrimIlluminaPairedReads`: per pair in order, read 1 against the 3'
/// adapter and read 2 against the 5' adapter in read order. Equal hits return at
/// once; a one-sided hit of at least `2 * min_match` adapter bases sets `XT` on
/// each read longer than the position and becomes the match, a later one-sided
/// hit overwriting it.
pub fn trim_pair(
    read1: &[u8],
    read2: &[u8],
    min_match: i32,
    rate: f64,
    adapters: &[AdapterPair],
) -> PairClip {
    let mut clip = PairClip {
        matched: None,
        xt1: None,
        xt2: None,
    };
    let strict = 2i64 * i64::from(min_match);
    for (i, pair) in adapters.iter().enumerate() {
        let i1 = find_index_of_clip_sequence(read1, &pair.three_prime, min_match, rate);
        let i2 = find_index_of_clip_sequence(read2, &pair.five_prime_read_order, min_match, rate);
        match (i1, i2) {
            (Some(a), Some(b)) if a == b => {
                return PairClip {
                    matched: Some(i),
                    xt1: Some(xt(a)),
                    xt2: Some(xt(b)),
                };
            }
            (Some(_), Some(_)) | (None, None) => {}
            (Some(index), None) | (None, Some(index)) => {
                let matched_length = if i1.is_some() {
                    read1.len()
                } else {
                    read2.len()
                };
                if matched_length as i64 - index as i64 >= strict {
                    if read1.len() > index {
                        clip.xt1 = Some(xt(index));
                    }
                    if read2.len() > index {
                        clip.xt2 = Some(xt(index));
                    }
                    clip.matched = Some(i);
                }
            }
        }
    }
    clip
}

/// The settings of `AdapterMarker`, as MarkIlluminaAdapters passes them.
#[derive(Clone, Copy, Debug)]
pub struct MarkerOptions {
    pub adapter_length: i32,
    pub min_match_se: i32,
    pub min_match_pe: i32,
    pub max_error_se: f64,
    pub max_error_pe: f64,
    pub prune_after: i32,
    pub keep: i32,
}

/// Default options of `new AdapterMarker(AdapterPair...)`.
pub const DEFAULT_MARKER_OPTIONS: MarkerOptions = MarkerOptions {
    adapter_length: DEFAULT_ADAPTER_LENGTH,
    min_match_se: MIN_MATCH_BASES,
    min_match_pe: MIN_MATCH_PE_BASES,
    max_error_se: MAX_ERROR_RATE,
    max_error_pe: MAX_PE_ERROR_RATE,
    prune_after: DEFAULT_PRUNE_AFTER,
    keep: DEFAULT_NUM_ADAPTERS_TO_KEEP,
};

/// `AdapterMarker`: truncated pairs, the tally before the threshold, the kept
/// pairs after it.
#[derive(Debug)]
pub struct AdapterMarker {
    opts: MarkerOptions,
    /// The current list: every truncated pair, then the kept ones.
    adapters: Vec<AdapterPair>,
    /// (pair index into `adapters`, count) in order of first sight.
    seen: Vec<(usize, i32)>,
    num_seen: i64,
    threshold_reached: bool,
    /// The last call matched a pair that its tally then dropped.
    dropped: bool,
}

/// `substringAndRemoveTrailingNs`: at most `length` characters, then trailing
/// `N`, `n` and `.` dropped. A negative length is Java's `substring` failure.
fn truncate(adapter: &[u8], length: i32) -> Result<Vec<u8>> {
    let mut end = i64::from(length).min(adapter.len() as i64);
    if end < 0 {
        return Err(Error::Metric(format!(
            "begin 0, end {end}, length {}",
            adapter.len()
        )));
    }
    while end > 0 && is_no_call(adapter[end as usize - 1]) {
        end -= 1;
    }
    Ok(adapter[..end as usize].to_vec())
}

/// `TruncatedAdapterPair.hashCode`: `31 * fivePrime.hashCode() + threePrime.hashCode()`.
fn pair_hash(pair: &AdapterPair) -> i32 {
    let text = |bytes: &[u8]| bytes.iter().map(|&b| char::from(b)).collect::<String>();
    string_hash_code(&text(&pair.five_prime))
        .wrapping_mul(31)
        .wrapping_add(string_hash_code(&text(&pair.three_prime)))
}

impl AdapterMarker {
    /// The marker of `pairs`: each truncated to `opts.adapter_length`, a pair equal
    /// to an earlier one on both adapters merged into it. `opts.keep` of 0 or less
    /// fails as `setNumAdaptersToKeep` does.
    pub fn new(pairs: &[AdapterPair], opts: &MarkerOptions) -> Result<Self> {
        let mut adapters: Vec<AdapterPair> = Vec::with_capacity(pairs.len());
        for pair in pairs {
            let read_order = truncate(&pair.five_prime_read_order, opts.adapter_length)?;
            let truncated = AdapterPair {
                name: format!("truncated {}", pair.name),
                five_prime: reverse_complement(&read_order),
                five_prime_read_order: read_order,
                three_prime: truncate(&pair.three_prime, opts.adapter_length)?,
            };
            match adapters.iter_mut().find(|p| {
                p.five_prime == truncated.five_prime && p.three_prime == truncated.three_prime
            }) {
                Some(earlier) => {
                    earlier.name.push('|');
                    earlier.name.push_str(&pair.name);
                }
                None => adapters.push(truncated),
            }
        }
        if opts.keep <= 0 {
            return Err(Error::Metric(format!(
                "numAdaptersToKeep should be positive: {}",
                opts.keep
            )));
        }
        Ok(AdapterMarker {
            opts: *opts,
            adapters,
            seen: Vec::new(),
            num_seen: 0,
            threshold_reached: false,
            dropped: false,
        })
    }

    /// The pairs matched now: every truncated pair before the threshold, the kept
    /// ones after it, highest count first.
    pub fn adapters(&self) -> &[AdapterPair] {
        &self.adapters
    }

    /// True when the last call matched a pair that reached the threshold
    /// and was dropped: Picard's `fixAlreadySeenReads` then sets every
    /// other tag of that record or pair again (`clearAttributes`, then
    /// `setAttribute` each), as well as removing `XT`.
    pub fn dropped(&self) -> bool {
        self.dropped
    }

    /// `adapterTrimIlluminaSingleRead` with the tally: the final `XT` of a single
    /// read whose bases are in sequencing order.
    pub fn mark_single(&mut self, bases: &[u8]) -> Option<i32> {
        self.dropped = false;
        let (pair, value) = trim_single(
            bases,
            self.opts.min_match_se,
            self.opts.max_error_se,
            &self.adapters,
        )?;
        self.tally(pair).then_some(value)
    }

    /// `AdapterMarker.findAdapterPairAndIndexForSingleRead(read, templateIndex)`:
    /// 0-based trim index for template read 1 (3' adapter) or 2 (5' adapter in
    /// read order), tallying without retroactive pruning (`fixAlreadySeenReads = false`).
    pub fn mark_single_indexed(
        &mut self,
        bases: &[u8],
        template_index: usize,
    ) -> Result<Option<usize>> {
        self.dropped = false;
        let mut found = None;
        for (i, pair) in self.adapters.iter().enumerate() {
            let adapter = match template_index {
                1 => &pair.three_prime,
                2 => &pair.five_prime_read_order,
                _ => return Err(Error::Metric("Read template index must be 1 or 2".into())),
            };
            if let Some(index) = find_index_of_clip_sequence(
                bases,
                adapter,
                self.opts.min_match_se,
                self.opts.max_error_se,
            ) {
                found = Some((i, index));
                break;
            }
        }
        if let Some((pair, index)) = found {
            let _ = self.tally(pair);
            return Ok(Some(index));
        }
        Ok(None)
    }

    /// `adapterTrimIlluminaPairedReads` with the tally: the final `XT` of read 1 and
    /// read 2, bases in sequencing order.
    pub fn mark_pair(&mut self, read1: &[u8], read2: &[u8]) -> (Option<i32>, Option<i32>) {
        self.dropped = false;
        let clip = trim_pair(
            read1,
            read2,
            self.opts.min_match_pe,
            self.opts.max_error_pe,
            &self.adapters,
        );
        match clip.matched {
            Some(pair) if !self.tally(pair) => (None, None),
            _ => (clip.xt1, clip.xt2),
        }
    }

    /// `tallyFoundAdapter` for the pair at `index` of the current list: false when
    /// this call reached the threshold and the pair was dropped, so its record or
    /// pair loses `XT`.
    fn tally(&mut self, index: usize) -> bool {
        if self.threshold_reached || self.opts.prune_after < 1 {
            return true;
        }
        match self.seen.iter_mut().find(|(i, _)| *i == index) {
            Some((_, count)) => *count += 1,
            None => self.seen.push((index, 1)),
        }
        self.num_seen += 1;
        if self.num_seen < i64::from(self.opts.prune_after) {
            return true;
        }
        let hashes: Vec<i32> = self
            .seen
            .iter()
            .map(|&(i, _)| pair_hash(&self.adapters[i]))
            .collect();
        let mut by_count: BTreeMap<Reverse<i32>, usize> = BTreeMap::new();
        for position in hash_map_order_by_hash(&hashes) {
            let (pair, count) = self.seen[position];
            by_count.insert(Reverse(count), pair);
        }
        let kept: Vec<usize> = by_count
            .into_values()
            .take(self.opts.keep as usize)
            .collect();
        let survives = kept.contains(&index);
        self.dropped = !survives;
        self.adapters = kept.iter().map(|&i| self.adapters[i].clone()).collect();
        self.threshold_reached = true;
        survives
    }
}

#[cfg(test)]
mod tests;
