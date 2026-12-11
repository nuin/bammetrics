//! The three calculators of Picard 3.5.0 `CollectSamErrorMetrics`, one per
//! `ErrorType`, and the Phred score of `ErrorMetric.computeQScore`.
//!
//! - Every calculator counts bases as `BaseErrorCalculator.addBase` (lines
//!   40 to 51): a match entry whose read base is not a no-call (`N`, `n`,
//!   `.`) adds 1, an insertion entry the length of its `I` element
//!   (`ReadBaseStratification.getIndelElement`, lines 1236 to 1290), a
//!   deletion nothing. A read base is `getReadBases()[offset]`, so an
//!   offset outside the read fails as Java's array access does.
//! - `SimpleErrorCalculator` (lines 43 to 52): a match entry whose read base
//!   is called and differs from the reference base under
//!   `SequenceUtil.basesEqual` (IUPAC masks, case-blind; an `N` reference
//!   base makes every called base an error) is an error base.
//!   `BaseErrorMetric.Q_SCORE` is the score of the error bases over the
//!   counted bases.
//! - `IndelErrorCalculator` (lines 57 to 74): insertions and deletions, and
//!   the lengths of their CIGAR elements. `IndelErrorMetric` passes inserted
//!   plus deleted bases as `ERROR_BASES` and overrides
//!   `calculateDerivedFields` without calling its parent, so `Q_SCORE`
//!   stays 0; `INSERTIONS_Q` and `DELETIONS_Q` are the scores of the counts
//!   over `TOTAL_BASES`.
//! - `OverlappingReadsErrorCalculator` (lines 54 to 146): the read base is
//!   taken first (a deletion before the first read base fails there), then
//!   the mate is looked up among the match entries of the locus with the
//!   same name (`areReadsMates`). The name sets are a `static` map rebuilt
//!   only when the locus position number differs from the last rebuild
//!   (`currentPosition`, 0 at start, the contig ignored), and only when an
//!   entry reaches an overlapping calculator ([`MateSet`]). With a mate and
//!   both bases called the base overlaps; it is then counted as agreeing
//!   with the reference, as agreeing with its mate against the reference
//!   (`NUM_DISAGREES_WITH_REFERENCE_ONLY`, through `OverlappingErrorMetric`'s
//!   argument order), as differing from a mate that agrees with the
//!   reference (`NUM_DISAGREES_WITH_REF_AND_MATE`), or as a three-way
//!   disagreement. Picard takes the mate with `findFirst` over an
//!   identity-hash `HashSet`; with two candidates this takes the first in
//!   pileup order.
//! - `ErrorMetric.computeQScore` (lines 77 to 80):
//!   `QualityUtil.getPhredScoreFromErrorProbability((errors + PRIOR) /
//!   (total + 1.0))`, `(int) Math.round(-10 * log10(p))`, with `PRIOR`
//!   `1d / Math.pow(10d, PRIOR_Q / 10d)` (`QualityUtil`'s table of 101).

use crate::error::{Error, Result};
use crate::locus::{BaseEntry, EntryKind, Read};
use crate::sensitivity::phred_from_error_probability;
use crate::sequence::{bases_equal, is_no_call};
use noodles::sam::alignment::record::cigar::op::Kind;

/// `ErrorType`: the head of a directive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorType {
    Error,
    OverlappingError,
    IndelError,
}

impl ErrorType {
    /// The calculator's `getSuffix`.
    pub fn suffix(self) -> &'static str {
        match self {
            ErrorType::Error => "error",
            ErrorType::OverlappingError => "overlapping_error",
            ErrorType::IndelError => "indel_error",
        }
    }

    /// A fresh calculator of this type.
    pub fn calculator(self) -> Calculator {
        match self {
            ErrorType::Error => Calculator::Error(SimpleError::default()),
            ErrorType::OverlappingError => Calculator::Overlapping(Overlapping::default()),
            ErrorType::IndelError => Calculator::Indel(IndelError::default()),
        }
    }
}

/// One emitted locus as the calculators see it.
#[derive(Clone, Copy, Debug)]
pub struct Locus<'a> {
    pub contig: usize,
    pub position: i64,
    /// The reference base as stored (case kept), `-` at position 0.
    pub reference_base: u8,
    pub entries: &'a [BaseEntry],
}

/// `getReadBases()[offset]`, failing as Java's array access does.
pub fn read_base(read: &Read, offset: i32) -> Result<u8> {
    java_index(&read.bases, offset)
}

/// `bytes[offset]` with Java's `ArrayIndexOutOfBoundsException` text.
pub fn java_index(bytes: &[u8], offset: i32) -> Result<u8> {
    usize::try_from(offset)
        .ok()
        .and_then(|i| bytes.get(i))
        .copied()
        .ok_or_else(|| {
            Error::Metric(format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {}",
                bytes.len()
            ))
        })
}

/// `ReadBaseStratification.getIndelElement`: for an insertion the first
/// read-consuming element that starts at read position `offset`; for a
/// deletion the first element (any operation) that starts at read position
/// `offset + 1`, or element 0 when `offset` is -1. `None` for a match, an
/// empty CIGAR, or a walk past the position.
pub fn indel_element(entry: &BaseEntry) -> Result<Option<(Kind, u32)>> {
    let offset = i64::from(entry.offset);
    match entry.kind {
        EntryKind::Match => return Ok(None),
        EntryKind::Insertion if offset < 0 => {
            return Err(Error::Metric(
                "java.lang.IllegalArgumentException: offset must greater than zero for an insertion."
                    .to_owned(),
            ));
        }
        EntryKind::Deletion if offset < -1 => {
            return Err(Error::Metric(
                "java.lang.IllegalArgumentException: offset must greater than -1 for a deletion."
                    .to_owned(),
            ));
        }
        _ => {}
    }
    let cigar = entry
        .read
        .detail
        .as_ref()
        .map_or(&[][..], |d| d.cigar.as_slice());
    if cigar.is_empty() {
        return Ok(None);
    }
    if offset == -1 {
        return Ok(Some(cigar[0]));
    }
    let mut read_position: i64 = 0;
    for &(kind, len) in cigar {
        if read_position > offset + 1 {
            return Ok(None);
        }
        let found = match entry.kind {
            EntryKind::Insertion => kind.consumes_read() && read_position == offset,
            _ => read_position == offset + 1,
        };
        if found {
            return Ok(Some((kind, len)));
        }
        if kind.consumes_read() {
            read_position += i64::from(len);
        }
    }
    Ok(None)
}

/// `BaseErrorCalculator.addBase`: the base count every calculator keeps.
fn counted_bases(entry: &BaseEntry) -> Result<u64> {
    Ok(match entry.kind {
        EntryKind::Match => u64::from(!is_no_call(read_base(&entry.read, entry.offset)?)),
        EntryKind::Insertion => indel_element(entry)?.map_or(0, |(_, len)| u64::from(len)),
        EntryKind::Deletion => 0,
    })
}

/// `SimpleErrorCalculator`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SimpleError {
    pub bases: u64,
    pub mismatches: u64,
}

/// `IndelErrorCalculator`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct IndelError {
    pub bases: u64,
    pub insertions: u64,
    pub inserted_bases: u64,
    pub deletions: u64,
    pub deleted_bases: u64,
}

/// `OverlappingReadsErrorCalculator`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Overlapping {
    pub bases: u64,
    pub overlapping: u64,
    /// `nBothDisagreeWithReference`: read and mate agree, the reference
    /// differs.
    pub reference_only: u64,
    /// `nDisagreeWithRefAndMate`: the mate agrees with the reference.
    pub reference_and_mate: u64,
    pub three_way: u64,
}

/// `BaseCalculator`: one per stratum of an aggregation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Calculator {
    Error(SimpleError),
    Overlapping(Overlapping),
    Indel(IndelError),
}

/// The derived fields of one row, before `COVARIATE`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Metric {
    /// `BaseErrorMetric`.
    Error {
        error_bases: u64,
        q_score: i32,
        total_bases: u64,
    },
    /// `OverlappingErrorMetric`.
    Overlapping {
        overlapping: u64,
        reference_only: u64,
        reference_only_q: i32,
        reference_and_mate: u64,
        reference_and_mate_q: i32,
        three_way: u64,
        three_way_q: i32,
        total_bases: u64,
    },
    /// `IndelErrorMetric`.
    Indel {
        insertions: u64,
        inserted_bases: u64,
        insertions_q: i32,
        deletions: u64,
        deleted_bases: u64,
        deletions_q: i32,
        error_bases: u64,
        q_score: i32,
        total_bases: u64,
    },
}

impl Metric {
    /// `TOTAL_BASES`.
    pub fn total_bases(&self) -> u64 {
        match self {
            Metric::Error { total_bases, .. }
            | Metric::Overlapping { total_bases, .. }
            | Metric::Indel { total_bases, .. } => *total_bases,
        }
    }
}

/// `ErrorMetric.computeQScore(errors, total)` at `PRIOR_Q`.
pub fn q_score(errors: u64, total: u64, prior_q: u32) -> i32 {
    let prior = 1.0 / 10f64.powf(f64::from(prior_q) / 10.0);
    phred_from_error_probability((errors as f64 + prior) / (total as f64 + 1.0))
}

impl Calculator {
    /// `addBase` of the calculator.
    pub fn add(&mut self, entry: &BaseEntry, locus: &Locus, mates: &mut MateSet) -> Result<()> {
        let bases = counted_bases(entry)?;
        match self {
            Calculator::Error(c) => {
                c.bases += bases;
                if entry.kind == EntryKind::Match {
                    let base = read_base(&entry.read, entry.offset)?;
                    if !is_no_call(base) && !bases_equal(base, locus.reference_base) {
                        c.mismatches += 1;
                    }
                }
            }
            Calculator::Indel(c) => {
                c.bases += bases;
                match entry.kind {
                    EntryKind::Insertion => {
                        c.insertions += 1;
                        c.inserted_bases += indel_element(entry)?.map_or(0, |(_, l)| u64::from(l));
                    }
                    EntryKind::Deletion => {
                        c.deletions += 1;
                        c.deleted_bases += indel_element(entry)?.map_or(0, |(_, l)| u64::from(l));
                    }
                    EntryKind::Match => {}
                }
            }
            Calculator::Overlapping(c) => {
                c.bases += bases;
                let base = read_base(&entry.read, entry.offset)?;
                mates.update(locus);
                let Some(mate) = mates.mate_of(&entry.read) else {
                    return Ok(());
                };
                let mate_base = read_base(&mate.read, mate.offset)?;
                if is_no_call(base) || is_no_call(mate_base) {
                    return Ok(());
                }
                c.overlapping += 1;
                if bases_equal(base, locus.reference_base) {
                    return Ok(());
                }
                if bases_equal(base, mate_base) {
                    c.reference_only += 1;
                } else if bases_equal(mate_base, locus.reference_base) {
                    c.reference_and_mate += 1;
                } else {
                    c.three_way += 1;
                }
            }
        }
        Ok(())
    }

    /// `getMetric` then `calculateDerivedFields`.
    pub fn metric(&self, prior_q: u32) -> Metric {
        match self {
            Calculator::Error(c) => Metric::Error {
                error_bases: c.mismatches,
                q_score: q_score(c.mismatches, c.bases, prior_q),
                total_bases: c.bases,
            },
            Calculator::Overlapping(c) => Metric::Overlapping {
                overlapping: c.overlapping,
                reference_only: c.reference_only,
                reference_only_q: q_score(c.reference_only, c.overlapping, prior_q),
                reference_and_mate: c.reference_and_mate,
                reference_and_mate_q: q_score(c.reference_and_mate, c.overlapping, prior_q),
                three_way: c.three_way,
                three_way_q: q_score(c.three_way, c.overlapping, prior_q),
                total_bases: c.bases,
            },
            Calculator::Indel(c) => Metric::Indel {
                insertions: c.insertions,
                inserted_bases: c.inserted_bases,
                insertions_q: q_score(c.insertions, c.bases, prior_q),
                deletions: c.deletions,
                deleted_bases: c.deleted_bases,
                deletions_q: q_score(c.deletions, c.bases, prior_q),
                error_bases: c.inserted_bases + c.deleted_bases,
                q_score: 0,
                total_bases: c.bases,
            },
        }
    }
}

/// `OverlappingReadsErrorCalculator.readNameSets` and `currentPosition`:
/// the match entries of the last locus an overlapping calculator saw,
/// keyed by read name, shared by every overlapping aggregation of a run.
#[derive(Debug, Default)]
pub struct MateSet {
    /// `currentPosition`, 0 at start; the contig is not part of it.
    position: i64,
    /// The contig of the locus the set was built from: the reference index
    /// of each entry, for `areReadsMates`.
    contig: usize,
    matches: Vec<BaseEntry>,
    /// `(name hash, index into matches)`, sorted, so a name's candidates
    /// come out in pileup order.
    index: Vec<(u64, u32)>,
}

impl MateSet {
    /// `updateReadNameSet`: rebuild from `locus` when its position number
    /// differs from the last rebuild.
    pub fn update(&mut self, locus: &Locus) {
        if locus.position == self.position {
            return;
        }
        self.matches.clear();
        self.index.clear();
        for entry in locus.entries.iter().filter(|e| e.kind == EntryKind::Match) {
            self.index
                .push((entry.read.name_hash, self.matches.len() as u32));
            self.matches.push(entry.clone());
        }
        self.index.sort_unstable();
        self.contig = locus.contig;
        self.position = locus.position;
    }

    /// The first match entry, in pileup order, whose read is `read`'s mate
    /// (`areReadsMates(read, putative)`).
    pub fn mate_of(&self, read: &Read) -> Option<&BaseEntry> {
        let from = self.index.partition_point(|&(h, _)| h < read.name_hash);
        self.index[from..]
            .iter()
            .take_while(|&&(h, _)| h == read.name_hash)
            .map(|&(_, i)| &self.matches[i as usize])
            .find(|putative| are_mates(read, &putative.read, self.contig))
    }
}

/// `areReadsMates(read1, read2)`, with `read2` on reference `contig2`.
fn are_mates(read1: &Read, read2: &Read, contig2: usize) -> bool {
    let (f1, f2) = (read1.flags, read2.flags);
    let mate = read1
        .detail
        .as_ref()
        .is_some_and(|d| d.mate_start == read2.start && d.mate_reference == contig2 as i64);
    read1.name == read2.name
        && f1.is_segmented()
        && f1.is_first_segment() != f2.is_first_segment()
        && f1.is_last_segment() != f2.is_last_segment()
        && !f1.is_unmapped()
        && !f2.is_unmapped()
        && !f1.is_secondary()
        && !f2.is_secondary()
        && mate
}
