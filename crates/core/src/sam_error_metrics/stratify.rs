//! The five stratifiers of wave W32 and the left fold of
//! `CollectionStratifier`, from Picard 3.5.0 `ReadBaseStratification`.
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

use crate::error::Result;
use crate::locus::BaseEntry;
use crate::sequence::{complement, is_no_call};

use super::calculators::{Calculator, ErrorType, Locus, MateSet, Metric, java_index};
use super::walk::Aggregate;

/// A W32 stratifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stratifier {
    All,
    ReadOrdinality,
    Cycle,
    BaseQuality,
    ReferenceBase,
}

/// A stratum key. Within one file every key has the same shape, so the
/// derived order is Java's natural order: a String by UTF-16 unit (`all`
/// only), an enum by ordinal, an Integer numeric, a Byte signed, a
/// Character by UTF-16 unit, a Pair by its left key, then its right.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Key {
    Str(&'static str),
    /// `ReadOrdinality`: 0 for `FIRST`, 1 for `SECOND`.
    Ordinality(u8),
    Int(i32),
    Byte(i8),
    /// A Java `char`.
    Char(u16),
    Pair(Box<Key>, Box<Key>),
}

impl fmt::Display for Key {
    /// `toString` of the Java key.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Key::Str(text) => f.write_str(text),
            Key::Ordinality(0) => f.write_str("FIRST"),
            Key::Ordinality(_) => f.write_str("SECOND"),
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

impl Stratifier {
    /// `getSuffix`.
    pub fn suffix(self) -> &'static str {
        match self {
            Stratifier::All => "all",
            Stratifier::ReadOrdinality => "read_ordinality",
            Stratifier::Cycle => "cycle",
            Stratifier::BaseQuality => "base_quality",
            Stratifier::ReferenceBase => "ref_base",
        }
    }

    /// `stratify`: the key of `entry` at `locus`, `None` for Java's `null`.
    pub fn key(self, entry: &BaseEntry, locus: &Locus) -> Result<Option<Key>> {
        let read = &entry.read;
        Ok(match self {
            Stratifier::All => Some(Key::Str("all")),
            Stratifier::ReadOrdinality => read
                .flags
                .is_segmented()
                .then(|| Key::Ordinality(u8::from(!read.flags.is_first_segment()))),
            Stratifier::Cycle => {
                let length = i32::try_from(read.bases.len()).unwrap_or(i32::MAX);
                let offset = entry.offset;
                Some(Key::Int(if read.flags.is_reverse_complemented() {
                    length.wrapping_sub(offset)
                } else {
                    offset.wrapping_add(1)
                }))
            }
            Stratifier::BaseQuality => {
                Some(Key::Byte(java_index(&read.qualities, entry.offset)? as i8))
            }
            Stratifier::ReferenceBase => {
                let base = locus.reference_base;
                if is_no_call(base) {
                    None
                } else if read.flags.is_reverse_complemented() {
                    Some(Key::Char(java_char(complement(base))))
                } else {
                    Some(Key::Char(java_char(base)))
                }
            }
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
    pub fn key(&self, entry: &BaseEntry, locus: &Locus) -> Result<Option<Key>> {
        if self.0.is_empty() {
            return Stratifier::All.key(entry, locus);
        }
        let mut parts = Vec::with_capacity(self.0.len());
        for stratifier in &self.0 {
            parts.push(stratifier.key(entry, locus)?);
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
    fn add(&mut self, entry: &BaseEntry, locus: &Locus, mates: &mut MateSet) -> Result<()> {
        let Some(key) = self.fold.key(entry, locus)? else {
            return Ok(());
        };
        let error = self.error;
        self.strata
            .entry(key)
            .or_insert_with(|| error.calculator())
            .add(entry, locus, mates)
    }
}
