//! The stratifiers and the left fold of `CollectionStratifier`, from
//! Picard 3.5.0 `ReadBaseStratification`.
//!
//! - `ALL` (`nonStratifier`, line 692): the String `all`, suffix `all`.
//! - `READ_ORDINALITY` (`readOrdinalityStratifier`, line 726;
//!   `ReadOrdinality.of`, lines 878 to 888): `null` for a read that is not
//!   paired, else `FIRST` when the first-of-pair flag is set, `SECOND`
//!   otherwise. Enum order: `FIRST` before `SECOND`.
//! - `CYCLE` (`baseCycleStratifier`, line 751; `stratifyCycle`, lines 1114
//!   to 1124): `offset + 1`, or `readLength - offset` on the reverse
//!   strand. A deletion entry at offset -1 gives 0 forward and
//!   `readLength + 1` reverse. An Integer: numeric order.
//! - `BASE_QUALITY` (`baseQualityStratifier`, line 766;
//!   `stratifyBaseQuality`, line 1201; htsjdk
//!   `AbstractRecordAndOffset.getBaseQuality`, line 140):
//!   `getBaseQualities()[offset]` as a signed Byte. A deletion entry reads
//!   the base before the deletion; offset -1 throws
//!   `ArrayIndexOutOfBoundsException`, which fails the run.
//! - `REFERENCE_BASE` (`referenceBaseStratifier`, line 637;
//!   `stratifyReferenceBase` and `stratifySequenceBase`, lines 1168 to
//!   1181): `null` when the reference base is a no-call (`N`, `n`, `.`);
//!   else the base, `SequenceUtil.complement` on the reverse strand (A, C,
//!   G, T in either case), then `SequenceUtil.upperCase` (32 off any byte
//!   from `a` up, as a signed byte), as a Character. Position 0 has the
//!   reference base `-`, which is a key.
//!
//! Six stratifiers of wave W33 read record values beyond the pileup
//! ([`crate::locus::ReadDetail`]):
//! - `MAPPING_QUALITY` (line 771): `getMappingQuality`, 255 kept.
//! - `INSERT_LENGTH` (lines 756, 1183): `Math.min(readLength * 10,
//!   Math.abs(TLEN))` in `int` arithmetic, so `abs(MIN_VALUE)` stays
//!   negative.
//! - `MISMATCHES_IN_READ` (line 458): `getIntegerAttribute("NM")`, `null`
//!   without it; else less 1 when `getReadBase()` differs from the
//!   reference base as bytes (case counts). A deletion entry at offset -1
//!   then throws `ArrayIndexOutOfBoundsException`.
//! - `PAIR_PROPERNESS` (lines 731, 908 to 935, `ProperPaired.of`): in
//!   order `DISCORDANT` (paired, both mapped, the mate on another
//!   reference), `CHIMERIC` (mapped, the CIGAR's first or last element S
//!   or H, an `SA` tag), `UNKNOWN` (unmapped, or paired with the mate
//!   unmapped), then `getProperPairFlag`, which throws `Inappropriate call
//!   if not paired read` for an unpaired read, `IMPROPER` without the flag,
//!   `PROPER` with it.
//! - `CONSENSUS` (line 339): `aD` and `bD` read only when both are there
//!   (else 0 and 0), `cD` when there (else 0); `cD == 1` is
//!   `SIMPLEX_SINGLETON`, `bD == 0 && cD > 1` `SIMPLEX_CONSENSUS`, both
//!   strands seen with one of them once `DUPLEX_SINGLETON`, both more than
//!   once `DUPLEX_CONSENSUS`, else `UNKNOWN`.
//! - `READ_GROUP` (lines 721, 1209): `getReadGroup().getReadGroupId()`; no
//!   `RG`, or one the header lacks, is a `NullPointerException`. The key
//!   is the ID's bytes as the engine holds them, one Java `char` each (a
//!   BAM header one char per byte; SAM text and CRAM headers are already
//!   held as the low byte of each UTF-16 unit).
//!
//! The other 21 (wave W33) read the pileup entry, the read and the
//! options ([`Context`]). "Read direction" is `offset + k` forward and
//! `offset - k` on the reverse strand, the base complemented there and
//! upper-cased (`stratifyReadBase`); outside the read is `null`.
//! - `GC_CONTENT` (line 283): `Math.round(100 * gc) / 100D`, `gc` the C and
//!   G bases (either case) over the read length in `double`; no base is 0.
//! - `READ_BASE` (line 621): the read base at the entry.
//! - `READ_DIRECTION` (line 736): `+`, `-`.
//! - `PAIR_ORIENTATION` (lines 741, 991): `null` unless paired with both
//!   mapped; `ofExplicit(first-of-pair positive, second positive)` gives
//!   `R1R2` for two positives, `F1F2` for two negatives, else `F1R2` or
//!   `F2R1` by the first.
//! - `PRE_DINUC`, `POST_DINUC` (lines 643, 650): the pair of the read base
//!   one cycle before (after) and the reference base.
//! - `HOMOPOLYMER_LENGTH` (lines 657, 1126): the run of bytes equal to the
//!   one before the entry in the read direction; `null` on a no-call
//!   reference base, then outside the read. `HOMOPOLYMER` and
//!   `BINNED_HOMOPOLYMER` pair it (or `length < LONG_HOMOPOLYMER` as
//!   `SHORT_HOMOPOLYMER`, else `LONG_HOMOPOLYMER`) with `PRE_DINUC`.
//! - `FLOWCELL_TILE`, `_Y`, `_X` (lines 486 to 531): the default
//!   `ReadNameParser`'s tile (a `short`), y and x, -1 for a name that does
//!   not parse; y and x divided by `LOCATION_BIN_SIZE` (`/ by zero` at 0).
//! - `BINNED_CYCLE` (line 438): `CYCLE / readLength` in the first quintile
//!   whose literal bounds hold it; above 1 is `IllegalArgumentException`
//!   with the value as `%g`.
//! - `SOFT_CLIPS`, `INSERTIONS_IN_READ`, `DELETIONS_IN_READ`,
//!   `INDELS_IN_READ`, `NS_IN_READ`: sums over the CIGAR or the bases.
//! - `ONE_BASE_PADDED_CONTEXT`, `TWO_BASE_PADDED_CONTEXT` (lines 680, 686,
//!   1090): the read bases around the entry and the reference base in the
//!   middle, the text `null` for a no-call.
//! - `INDEL_LENGTH` (lines 602, 1213): 0 for a match, else the length of
//!   `getIndelElement`; an element of the other operator is
//!   `IllegalStateException`.
//!
//! Each tag error is htsjdk's `getIntegerAttribute` text
//! ([`crate::locus::TagInt`]), raised only when an entry reaches the
//! stratifier.
//!
//! - `CollectionStratifier` (lines 218 to 250) folds a list left into
//!   `PairStratifier`s (lines 186 to 211): `A:B:C` is `Pair(Pair(A, B), C)`,
//!   suffix `a_and_b_and_c`. A pair evaluates both sides, then gives `null`
//!   when either is `null`. `Pair.toString` is `left + "," + right`;
//!   `Pair.compareTo` orders by the left, then the right.
//!
//! `BaseErrorAggregation.addBase` (lines 54 to 60) drops an entry whose
//! stratum is `null` from that aggregation only; any other entry makes its
//! stratum's calculator on first use, a deletion that counts no base
//! included. `getMetrics` (lines 66 to 78) writes the strata in `TreeSet`
//! order, the natural order of the key type.

use std::collections::BTreeMap;
use std::fmt;

use noodles::sam::alignment::record::cigar::op::Kind;

use crate::error::{Error, Result};
use crate::java::{double_to_string, format_general};
use crate::locus::{BaseEntry, EntryKind, PerRead, Read, ReadDetail};
use crate::optical::ReadNameParser;
use crate::sequence::{complement, is_no_call};

use super::calculators::{
    Calculator, ErrorType, Locus, MateSet, Metric, indel_element, java_index, read_base,
};
use super::walk::Aggregate;

/// A stratifier of Picard 3.5.0 `ReadBaseStratification.Stratifier`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stratifier {
    All,
    ReadOrdinality,
    Cycle,
    BaseQuality,
    ReferenceBase,
    MappingQuality,
    InsertLength,
    MismatchesInRead,
    PairProperness,
    Consensus,
    ReadGroup,
    GcContent,
    ReadBase,
    ReadDirection,
    PairOrientation,
    PreDinuc,
    PostDinuc,
    HomopolymerLength,
    Homopolymer,
    BinnedHomopolymer,
    FlowcellTile,
    FlowcellY,
    FlowcellX,
    BinnedCycle,
    SoftClips,
    OneBasePaddedContext,
    TwoBasePaddedContext,
    NsInRead,
    InsertionsInRead,
    DeletionsInRead,
    IndelsInRead,
    IndelLength,
}

/// What a stratifier reads beyond the entry and the locus: the options
/// and the header's `@RG` IDs.
#[derive(Clone, Debug)]
pub struct Context {
    /// `LONG_HOMOPOLYMER`.
    pub long_homopolymer: i32,
    /// `LOCATION_BIN_SIZE`.
    pub location_bin_size: i32,
    /// Picard's default `ReadNameParser`.
    pub names: ReadNameParser,
    /// The `@RG` IDs in header order, as the engine indexes them
    /// ([`crate::locus::Read::read_group`]).
    pub read_groups: Vec<Box<[u8]>>,
}

impl Default for Context {
    fn default() -> Self {
        Self {
            long_homopolymer: 6,
            location_bin_size: 2500,
            names: ReadNameParser::Default,
            read_groups: Vec::new(),
        }
    }
}

/// A stratum key. Within one file every key has the same shape, so the
/// derived order is Java's natural order: a String by UTF-16 unit, an
/// enum by ordinal, an Integer numeric, a Byte signed, a Character by
/// UTF-16 unit, a Pair by its left key, then its right.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Key {
    Str(&'static str),
    /// A Java `String` as its UTF-16 units.
    Text(Box<[u16]>),
    /// `Math.round(100 * gc) / 100D` as the hundredths, 0 to 100.
    Gc(u8),
    /// A Java enum: its ordinal and its `toString`.
    Enum {
        ordinal: u8,
        name: &'static str,
    },
    Int(i32),
    Byte(i8),
    /// A Java `char`.
    Char(u16),
    Pair(Box<Key>, Box<Key>),
}

impl Key {
    /// A Java `String` of one `char` per byte.
    pub fn latin1(bytes: &[u8]) -> Key {
        Key::Text(bytes.iter().map(|&b| u16::from(b)).collect())
    }
}

impl fmt::Display for Key {
    /// `toString` of the Java key.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Key::Str(text) | Key::Enum { name: text, .. } => f.write_str(text),
            Key::Text(units) => f.write_str(&String::from_utf16_lossy(units)),
            Key::Gc(hundredths) => f.write_str(&double_to_string(f64::from(*hundredths) / 100.0)),
            Key::Int(value) => write!(f, "{value}"),
            Key::Byte(value) => write!(f, "{value}"),
            Key::Char(unit) => {
                let text = String::from_utf16_lossy(&[*unit]);
                f.write_str(&text)
            }
            Key::Pair(left, right) => write!(f, "{left},{right}"),
        }
    }
}

/// `ReadOrdinality`.
const ORDINALITY: [&str; 2] = ["FIRST", "SECOND"];
/// `ProperPaired`.
const PROPER_PAIRED: [&str; 5] = ["PROPER", "IMPROPER", "CHIMERIC", "DISCORDANT", "UNKNOWN"];
/// `Consensus`.
const CONSENSUS: [&str; 5] = [
    "SIMPLEX_SINGLETON",
    "SIMPLEX_CONSENSUS",
    "DUPLEX_SINGLETON",
    "DUPLEX_CONSENSUS",
    "UNKNOWN",
];

/// `ReadDirection`, printed by its `toString`.
const DIRECTION: [&str; 2] = ["+", "-"];
/// `PairOrientation`.
const ORIENTATION: [&str; 4] = ["F1R2", "F2R1", "F1F2", "R1R2"];
/// `CycleBin` with its literal bounds.
const CYCLE_BINS: [(&str, f64, f64); 5] = [
    ("QUINTILE_1", 0.0, 0.2),
    ("QUINTILE_2", 0.2, 0.4),
    ("QUINTILE_3", 0.4, 0.6),
    ("QUINTILE_4", 0.6, 0.8),
    ("QUINTILE_5", 0.8, 1.0),
];
/// `LongShortHomopolymer`.
const LONG_SHORT: [&str; 2] = ["SHORT_HOMOPOLYMER", "LONG_HOMOPOLYMER"];

fn enum_key(names: &[&'static str], ordinal: usize) -> Key {
    Key::Enum {
        ordinal: ordinal as u8,
        name: names[ordinal],
    }
}

/// `SequenceUtil.upperCase` on a Java `byte`, then `(char)`: a byte from
/// 0x80 up is negative, stays as it is and sign-extends.
fn java_char(base: u8) -> u16 {
    let signed = base as i8;
    let upper = if signed >= b'a' as i8 {
        signed - 32
    } else {
        signed
    };
    i16::from(upper) as u16
}

fn reverse(read: &Read) -> bool {
    read.flags.is_reverse_complemented()
}

/// `stratifySequenceBase`: complemented on the reverse strand, then upper
/// case, as a Java `char`.
fn sequence_char(base: u8, reverse: bool) -> u16 {
    java_char(if reverse { complement(base) } else { base })
}

/// `stratifyReadBase(rao, k)`: the read base `k` cycles after the entry's
/// in the read direction (`offset + k` forward, `offset - k` reverse);
/// `null` outside the read.
fn read_base_at(read: &Read, offset: i32, k: i32) -> Option<u16> {
    let reverse = reverse(read);
    let at = i64::from(offset) + i64::from(if reverse { -k } else { k });
    usize::try_from(at)
        .ok()
        .and_then(|i| read.bases.get(i))
        .map(|&base| sequence_char(base, reverse))
}

/// `stratifyReferenceBase`: `null` for a no-call reference base.
fn reference_char(read: &Read, locus: &Locus) -> Option<u16> {
    let base = locus.reference_base;
    (!is_no_call(base)).then(|| sequence_char(base, reverse(read)))
}

/// `stratifyCycle`: 1-based, from the read's far end on the reverse strand.
fn cycle(read: &Read, offset: i32) -> i32 {
    if reverse(read) {
        read_length(read).wrapping_sub(offset)
    } else {
        offset.wrapping_add(1)
    }
}

/// `stratifyHomopolymerLength`: the run of equal bases (raw bytes) before
/// the entry's base in the read direction; `null` on a no-call reference
/// base, then for an offset outside the read.
fn homopolymer_length(read: &Read, offset: i32, locus: &Locus) -> Option<i32> {
    if is_no_call(locus.reference_base) {
        return None;
    }
    let bases = &read.bases;
    let at = usize::try_from(offset).ok().filter(|&i| i < bases.len())?;
    let run = if reverse(read) {
        let Some(&base) = bases.get(at + 1) else {
            return Some(0);
        };
        bases[at + 1..].iter().take_while(|&&b| b == base).count()
    } else {
        let Some(previous) = at.checked_sub(1) else {
            return Some(0);
        };
        let base = bases[previous];
        bases[..at].iter().rev().take_while(|&&b| b == base).count()
    };
    Some(i32::try_from(run).unwrap_or(i32::MAX))
}

/// `PairStratifier.stratify` for two keys already computed.
fn pair(left: Option<Key>, right: Option<Key>) -> Option<Key> {
    Some(Key::Pair(Box::new(left?), Box::new(right?)))
}

/// `preDiNucleotideStratifier`.
fn pre_dinuc(read: &Read, offset: i32, locus: &Locus) -> Option<Key> {
    pair(
        read_base_at(read, offset, -1).map(Key::Char),
        reference_char(read, locus).map(Key::Char),
    )
}

/// `stratifySurroundingContext`: the read bases around the entry with the
/// reference base (or the text `null`) in the middle; `null` when a read
/// base falls outside the read.
fn context(read: &Read, offset: i32, locus: &Locus, pad: i32) -> Option<Key> {
    let mut units: Vec<u16> = Vec::with_capacity(2 * pad as usize + 4);
    for k in -pad..=pad {
        if k == 0 {
            match reference_char(read, locus) {
                Some(unit) => units.push(unit),
                None => units.extend("null".encode_utf16()),
            }
        } else {
            units.push(read_base_at(read, offset, k)?);
        }
    }
    Some(Key::Text(units.into_boxed_slice()))
}

/// A Java `int` sum of the lengths of the CIGAR elements of `kind`.
fn cigar_sum(detail: &ReadDetail, kind: Kind) -> i32 {
    detail
        .cigar
        .iter()
        .filter(|(k, _)| *k == kind)
        .fold(0i32, |sum, &(_, len)| sum.wrapping_add(len as i32))
}

/// `Math.round(100 * SequenceUtil.calculateGc(bases))`: the C and G bases
/// (either case) over all, in `double`; NaN (no base) rounds to 0.
pub(crate) fn gc_hundredths(bases: &[u8]) -> u8 {
    let gcs = bases
        .iter()
        .filter(|&&b| matches!(b, b'C' | b'G' | b'c' | b'g'))
        .count();
    let percent = 100.0 * (gcs as f64 / bases.len() as f64);
    if percent.is_nan() {
        0
    } else {
        percent.round() as u8
    }
}

/// The record-level values of a read, computed on first use.
fn per_read<'a>(read: &'a Read, cx: &Context) -> Result<&'a PerRead> {
    let detail = detail(read)?;
    if let Some(values) = detail.per_read.get() {
        return Ok(values);
    }
    let location = cx
        .names
        .location(&String::from_utf8_lossy(&read.name))?
        .unwrap_or((-1, -1, -1));
    let values = PerRead {
        gc_hundredths: gc_hundredths(&read.bases),
        no_calls: read.bases.iter().filter(|&&b| is_no_call(b)).count() as i32,
        soft_clipped: cigar_sum(detail, Kind::SoftClip),
        inserted: cigar_sum(detail, Kind::Insertion),
        deleted: cigar_sum(detail, Kind::Deletion),
        location,
    };
    Ok(detail.per_read.get_or_init(|| values))
}

/// `location / LOCATION_BIN_SIZE` in Java `int` arithmetic.
fn location_bin(value: i32, cx: &Context) -> Result<Key> {
    if cx.location_bin_size == 0 {
        return Err(java_exception("ArithmeticException", "/ by zero"));
    }
    Ok(Key::Int(value.wrapping_div(cx.location_bin_size)))
}

/// `PairOrientation.of`.
fn pair_orientation(read: &Read) -> Option<Key> {
    let flags = read.flags;
    if !flags.is_segmented() || flags.is_unmapped() || flags.is_mate_unmapped() {
        return None;
    }
    let positive = !flags.is_reverse_complemented();
    let mate_positive = !flags.is_mate_reverse_complemented();
    let (first, second) = if flags.is_first_segment() {
        (positive, mate_positive)
    } else {
        (mate_positive, positive)
    };
    // `ofExplicit`, as written.
    let ordinal = match (first == second, first) {
        (true, true) => 3,
        (true, false) => 2,
        (false, true) => 0,
        (false, false) => 1,
    };
    Some(enum_key(&ORIENTATION, ordinal))
}

/// `CycleBin.valueOf((double) cycle / readLength)`.
fn cycle_bin(read: &Read, offset: i32) -> Result<Key> {
    let value = f64::from(cycle(read, offset)) / f64::from(read_length(read));
    CYCLE_BINS
        .iter()
        .position(|&(_, lower, upper)| value >= lower && value <= upper)
        .map(|i| Key::Enum {
            ordinal: i as u8,
            name: CYCLE_BINS[i].0,
        })
        .ok_or_else(|| {
            java_exception(
                "IllegalArgumentException",
                &format!(
                    "Value for CycleBin must be between 0 and 1 (inclusive), found: {}",
                    format_general(value, 6)
                ),
            )
        })
}

/// `stratifyIndelLength`.
fn indel_length(entry: &BaseEntry) -> Result<Option<Key>> {
    let wanted = match entry.kind {
        EntryKind::Match => return Ok(Some(Key::Int(0))),
        EntryKind::Insertion => Kind::Insertion,
        EntryKind::Deletion => Kind::Deletion,
    };
    let Some((kind, len)) = indel_element(entry)? else {
        return Ok(None);
    };
    if kind != wanted {
        return Err(java_exception(
            "IllegalStateException",
            "Wrong CIGAR operator for the given position.",
        ));
    }
    Ok(Some(Key::Int(len as i32)))
}

fn detail(read: &Read) -> Result<&ReadDetail> {
    read.detail
        .as_deref()
        .ok_or_else(|| read.malformed("a stratified entry without the record's detail"))
}

/// `getReadLength`: the bases' length.
fn read_length(read: &Read) -> i32 {
    i32::try_from(read.bases.len()).unwrap_or(i32::MAX)
}

fn java_exception(class: &str, message: &str) -> Error {
    Error::Metric(format!("java.lang.{class}: {message}"))
}

/// `ProperPaired.of`.
fn proper_paired(read: &Read, locus: &Locus) -> Result<Key> {
    let flags = read.flags;
    let detail = detail(read)?;
    if flags.is_segmented()
        && !flags.is_mate_unmapped()
        && !flags.is_unmapped()
        && detail.mate_reference != locus.contig as i64
    {
        return Ok(enum_key(&PROPER_PAIRED, 3));
    }
    let clipping = |op: Option<&(Kind, u32)>| {
        op.is_some_and(|(kind, _)| matches!(kind, Kind::SoftClip | Kind::HardClip))
    };
    let clipped = clipping(detail.cigar.first()) || clipping(detail.cigar.last());
    if !flags.is_unmapped() && clipped && detail.has_sa {
        return Ok(enum_key(&PROPER_PAIRED, 2));
    }
    if flags.is_unmapped() || (flags.is_segmented() && flags.is_mate_unmapped()) {
        return Ok(enum_key(&PROPER_PAIRED, 4));
    }
    if !flags.is_segmented() {
        return Err(java_exception(
            "IllegalStateException",
            "Inappropriate call if not paired read",
        ));
    }
    Ok(enum_key(
        &PROPER_PAIRED,
        if flags.is_properly_segmented() { 0 } else { 1 },
    ))
}

/// `ConsensusStratifier.stratify`.
fn consensus(read: &Read) -> Result<Key> {
    let [first, second, both] = &detail(read)?.consensus;
    let present = |tag: &crate::locus::TagInt| *tag != crate::locus::TagInt::Absent;
    let (a, b) = if present(first) && present(second) {
        (first.get()?.unwrap_or(0), second.get()?.unwrap_or(0))
    } else {
        (0, 0)
    };
    let c = both.get()?.unwrap_or(0);
    let ordinal = if c == 1 {
        0
    } else if b == 0 && c > 1 {
        1
    } else if a > 0 && b > 0 && (a == 1 || b == 1) {
        2
    } else if a > 1 && b > 1 {
        3
    } else {
        4
    };
    Ok(enum_key(&CONSENSUS, ordinal))
}

impl Stratifier {
    /// `getSuffix`.
    pub fn suffix(self) -> &'static str {
        match self {
            Stratifier::All => "all",
            Stratifier::ReadOrdinality => "read_ordinality",
            Stratifier::Cycle => "cycle",
            Stratifier::BaseQuality => "base_quality",
            Stratifier::ReferenceBase => "ref_base",
            Stratifier::MappingQuality => "mapping_quality",
            Stratifier::InsertLength => "insert_length",
            Stratifier::MismatchesInRead => "mismatches_in_read",
            Stratifier::PairProperness => "pair_proper",
            Stratifier::Consensus => "consensus",
            Stratifier::ReadGroup => "read_group",
            Stratifier::GcContent => "gc",
            Stratifier::ReadBase => "read_base",
            Stratifier::ReadDirection => "read_direction",
            Stratifier::PairOrientation => "pair_orientation",
            Stratifier::PreDinuc => "pre_dinuc",
            Stratifier::PostDinuc => "post_dinuc",
            Stratifier::HomopolymerLength => "homopolymer_length",
            Stratifier::Homopolymer => "homopolymer_and_following_ref_base",
            Stratifier::BinnedHomopolymer => "binned_length_homopolymer_and_following_ref_base",
            Stratifier::FlowcellTile => "tile",
            Stratifier::FlowcellY => "y",
            Stratifier::FlowcellX => "x",
            Stratifier::BinnedCycle => "binned_cycle",
            Stratifier::SoftClips => "softclipped_bases",
            Stratifier::OneBasePaddedContext => "one_base_padded_context",
            Stratifier::TwoBasePaddedContext => "two_base_padded_context",
            Stratifier::NsInRead => "ns_in_read",
            Stratifier::InsertionsInRead => "cigar_elements_I_in_read",
            Stratifier::DeletionsInRead => "cigar_elements_D_in_read",
            Stratifier::IndelsInRead => "indels_in_read",
            Stratifier::IndelLength => "indel_length",
        }
    }

    /// `stratify`: the key of `entry` at `locus`, `None` for Java's `null`.
    pub fn key(self, entry: &BaseEntry, locus: &Locus, cx: &Context) -> Result<Option<Key>> {
        let read = &entry.read;
        Ok(match self {
            Stratifier::All => Some(Key::Str("all")),
            Stratifier::ReadOrdinality => read
                .flags
                .is_segmented()
                .then(|| enum_key(&ORDINALITY, usize::from(!read.flags.is_first_segment()))),
            Stratifier::Cycle => Some(Key::Int(cycle(read, entry.offset))),
            Stratifier::BaseQuality => {
                Some(Key::Byte(java_index(&read.qualities, entry.offset)? as i8))
            }
            Stratifier::ReferenceBase => reference_char(read, locus).map(Key::Char),
            Stratifier::MappingQuality => Some(Key::Int(i32::from(detail(read)?.mapping_quality))),
            Stratifier::InsertLength => {
                let tlen = detail(read)?.template_length.wrapping_abs();
                Some(Key::Int(read_length(read).wrapping_mul(10).min(tlen)))
            }
            Stratifier::MismatchesInRead => match detail(read)?.nm.get()? {
                None => None,
                Some(nm) => {
                    let base = read_base(read, entry.offset)?;
                    Some(Key::Int(if base != locus.reference_base {
                        nm.wrapping_sub(1)
                    } else {
                        nm
                    }))
                }
            },
            Stratifier::PairProperness => Some(proper_paired(read, locus)?),
            Stratifier::Consensus => Some(consensus(read)?),
            Stratifier::ReadGroup => {
                let id = read
                    .read_group
                    .and_then(|i| cx.read_groups.get(i))
                    .ok_or_else(|| {
                        java_exception(
                            "NullPointerException",
                            "Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" \
                             because the return value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" \
                             is null",
                        )
                    })?;
                Some(Key::latin1(id))
            }
            Stratifier::GcContent => Some(Key::Gc(per_read(read, cx)?.gc_hundredths)),
            Stratifier::ReadBase => read_base_at(read, entry.offset, 0).map(Key::Char),
            Stratifier::ReadDirection => Some(enum_key(&DIRECTION, usize::from(reverse(read)))),
            Stratifier::PairOrientation => pair_orientation(read),
            Stratifier::PreDinuc => pre_dinuc(read, entry.offset, locus),
            Stratifier::PostDinuc => pair(
                reference_char(read, locus).map(Key::Char),
                read_base_at(read, entry.offset, 1).map(Key::Char),
            ),
            Stratifier::HomopolymerLength => {
                homopolymer_length(read, entry.offset, locus).map(Key::Int)
            }
            Stratifier::Homopolymer => pair(
                homopolymer_length(read, entry.offset, locus).map(Key::Int),
                pre_dinuc(read, entry.offset, locus),
            ),
            Stratifier::BinnedHomopolymer => pair(
                homopolymer_length(read, entry.offset, locus).map(|length| {
                    enum_key(&LONG_SHORT, usize::from(length >= cx.long_homopolymer))
                }),
                pre_dinuc(read, entry.offset, locus),
            ),
            Stratifier::FlowcellTile => Some(Key::Int(i32::from(per_read(read, cx)?.location.0))),
            Stratifier::FlowcellY => Some(location_bin(per_read(read, cx)?.location.2, cx)?),
            Stratifier::FlowcellX => Some(location_bin(per_read(read, cx)?.location.1, cx)?),
            Stratifier::BinnedCycle => Some(cycle_bin(read, entry.offset)?),
            Stratifier::SoftClips => Some(Key::Int(per_read(read, cx)?.soft_clipped)),
            Stratifier::OneBasePaddedContext => context(read, entry.offset, locus, 1),
            Stratifier::TwoBasePaddedContext => context(read, entry.offset, locus, 2),
            Stratifier::NsInRead => Some(Key::Int(per_read(read, cx)?.no_calls)),
            Stratifier::InsertionsInRead => Some(Key::Int(per_read(read, cx)?.inserted)),
            Stratifier::DeletionsInRead => Some(Key::Int(per_read(read, cx)?.deleted)),
            Stratifier::IndelsInRead => {
                let values = per_read(read, cx)?;
                Some(Key::Int(values.inserted.wrapping_add(values.deleted)))
            }
            Stratifier::IndelLength => indel_length(entry)?,
        })
    }
}

/// `CollectionStratifier`: the stratifiers of a directive folded left. An
/// empty list is `ALL` (`parseDirective` uses `nonStratifier`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fold(pub Vec<Stratifier>);

impl Fold {
    /// `a_and_b_and_c`.
    pub fn suffix(&self) -> String {
        if self.0.is_empty() {
            return Stratifier::All.suffix().to_owned();
        }
        let parts: Vec<&str> = self.0.iter().map(|s| s.suffix()).collect();
        parts.join("_and_")
    }

    /// The folded key: every part is evaluated, in order, before a `null`
    /// part makes the whole `null`, as `PairStratifier.stratify` does.
    pub fn key(&self, entry: &BaseEntry, locus: &Locus, cx: &Context) -> Result<Option<Key>> {
        if self.0.is_empty() {
            return Stratifier::All.key(entry, locus, cx);
        }
        let mut parts = Vec::with_capacity(self.0.len());
        for stratifier in &self.0 {
            parts.push(stratifier.key(entry, locus, cx)?);
        }
        let mut parts = parts.into_iter();
        let Some(mut key) = parts.next().flatten() else {
            return Ok(None);
        };
        for part in parts {
            let Some(right) = part else {
                return Ok(None);
            };
            key = Key::Pair(Box::new(key), Box::new(right));
        }
        Ok(Some(key))
    }
}

/// `BaseErrorAggregation`: one calculator per stratum.
#[derive(Clone, Debug)]
pub struct Stratified {
    pub error: ErrorType,
    pub fold: Fold,
    pub strata: BTreeMap<Key, Calculator>,
}

impl Stratified {
    pub fn new(error: ErrorType, fold: Fold) -> Self {
        Self {
            error,
            fold,
            strata: BTreeMap::new(),
        }
    }

    /// `getSuffix`: `<error>_by_<stratifier>`.
    pub fn suffix(&self) -> String {
        format!("{}_by_{}", self.error.suffix(), self.fold.suffix())
    }

    /// `getMetrics` with `calculateDerivedFields`: one row per stratum in
    /// key order, `COVARIATE` the key's text.
    pub fn metrics(&self, prior_q: u32) -> Vec<(String, Metric)> {
        self.strata
            .iter()
            .map(|(key, calculator)| (key.to_string(), calculator.metric(prior_q)))
            .collect()
    }
}

impl Aggregate for Stratified {
    fn add(
        &mut self,
        entry: &BaseEntry,
        locus: &Locus,
        mates: &mut MateSet,
        cx: &Context,
    ) -> Result<()> {
        let Some(key) = self.fold.key(entry, locus, cx)? else {
            return Ok(());
        };
        let error = self.error;
        self.strata
            .entry(key)
            .or_insert_with(|| error.calculator())
            .add(entry, locus, mates)
    }
}
