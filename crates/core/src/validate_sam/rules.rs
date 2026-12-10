//! The record rules of `ValidateSamFile` over one view of a record, so the
//! BAM walk of [`super::validate`] and, from W30, a SAM text record share one
//! copy of htsjdk's code. [`record::is_valid`] is `SAMRecord.isValid` whole;
//! [`cigar`] is `Cigar.isValid` and `validateCigar`, [`mate_cigar`]
//! `validateMateCigar`; [`quality`] holds `QUALITY_NOT_STORED` and the quality
//! detector's phred check; [`sort`] `validateSortOrder`, [`nm`] the NM
//! tag's read, [`secondary`] the `E2` and `U2` checks, [`tags`]
//! `validateTags` (W30). `sam_text::LineParser` calls [`record::is_valid`] for its own
//! stringency reports (ruling R26).
//!
//! A view touches the lazy fields of a `BAMRecord` where htsjdk touches them,
//! so a field that does not decode fails at the step htsjdk fails at: the
//! name at the first error of `isValid` (`getReadName`), the tags at its read
//! group check (`getAttribute(RG)`, which also decodes the CIGAR when a `CG`
//! tag is present), the CIGAR at its `MISMATCH_CIGAR_SEQ_LENGTH` check when
//! the read has bases.

pub mod cigar;
pub mod mate_cigar;
pub mod nm;
pub mod quality;
pub mod record;
pub mod secondary;
pub mod sort;
pub mod tags;

#[cfg(test)]
mod tests;

use std::collections::HashSet;

use super::reader::{CigarElement, CigarOp, Crash, LenientRecord, Tag, TagValue};
use crate::bam_raw::RawRecord;

/// A reference field as `SAMRecord` holds it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RefIndex {
    /// `*` (index -1).
    Star,
    /// An index of the sequence dictionary.
    Known(i32),
    /// A SAM text name the dictionary lacks (W30): the name as written.
    Unknown(Vec<u8>),
}

impl RefIndex {
    /// `hasReferenceName`.
    pub fn named(&self) -> bool {
        *self != RefIndex::Star
    }
}

/// One record as `SAMRecord.isValid` reads it. Positions are 1-based, as
/// `getAlignmentStart` returns them (0 for none).
pub trait RecordView {
    fn flag(&self) -> u16;
    fn ref_index(&self) -> RefIndex;
    fn pos(&self) -> i32;
    fn mapq(&self) -> i32;
    fn mate_ref_index(&self) -> RefIndex;
    fn mate_pos(&self) -> i32;
    fn tlen(&self) -> i64;
    /// `getCigarLength`; a BAM record answers from its fixed fields, a SAM
    /// text record decodes its CIGAR, which may throw.
    fn cigar_len(&self) -> Result<usize, Crash>;
    /// `getCigar`.
    fn cigar(&self) -> Result<Vec<CigarElement>, Crash>;
    /// `getReadLength`.
    fn read_len(&self) -> usize;
    /// The length of `getBaseQualities`, `None` for `*`.
    fn quals_len(&self) -> Option<usize>;
    /// `getAttribute(RG)` cast to a `String`: its bytes.
    fn rg(&self) -> Result<Option<Vec<u8>>, Crash>;
    /// `getReadName`, called for its failure only.
    fn touch_name(&self) -> Result<(), Crash> {
        Ok(())
    }
}

/// One record as the validator's steps read it, a BAM record or a SAM text
/// record: `validate_sam`'s steps and walk exist once, over this (W30,
/// ruling R24).
pub trait ValidatorRecord {
    /// The record as `isValid` reads it.
    type View<'v>: RecordView
    where
        Self: 'v;
    /// `getBaseQualities`, `None` for `*`: the quality detector's touch, the
    /// first of each record.
    fn qualities(&self) -> Result<Option<&[u8]>, Crash>;
    /// The view, its qualities those [`ValidatorRecord::qualities`] gave.
    fn view<'v>(&'v self, quals: Option<&'v [u8]>) -> Self::View<'v>;
    /// `getReadName`, one byte per Java character.
    fn name(&self) -> Result<&[u8], Crash>;
    fn flag(&self) -> u16;
    /// `getReferenceIndex`: -1 for `*` and for a name the header lacks.
    fn ref_id(&self) -> i32;
    /// `getMateReferenceIndex`.
    fn mate_ref_id(&self) -> i32;
    /// `getReadBases`, `None` for `*`.
    fn bases(&self) -> Result<Option<Vec<u8>>, Crash>;
    /// `getAttributes`, in htsjdk's order, one value per tag.
    fn tags(&self) -> Result<Vec<Tag<'_>>, Crash>;
    /// The record as a BAM record holds it, for the duplicate order's key.
    fn raw(&self) -> Result<RawRecord, Crash>;
}

impl ValidatorRecord for LenientRecord {
    type View<'v> = BamView<'v>;

    fn qualities(&self) -> Result<Option<&[u8]>, Crash> {
        LenientRecord::qualities(self)
    }

    fn view<'v>(&'v self, quals: Option<&'v [u8]>) -> BamView<'v> {
        BamView::new(self, quals)
    }

    fn name(&self) -> Result<&[u8], Crash> {
        LenientRecord::name(self)
    }

    fn flag(&self) -> u16 {
        LenientRecord::flag(self)
    }

    fn ref_id(&self) -> i32 {
        LenientRecord::ref_id(self)
    }

    fn mate_ref_id(&self) -> i32 {
        LenientRecord::mate_ref_id(self)
    }

    fn bases(&self) -> Result<Option<Vec<u8>>, Crash> {
        LenientRecord::bases(self)
    }

    fn tags(&self) -> Result<Vec<Tag<'_>>, Crash> {
        LenientRecord::tags(self)
    }

    fn raw(&self) -> Result<RawRecord, Crash> {
        RawRecord::from_bytes(self.bytes().to_vec())
            .map_err(|error| Crash::other(error.to_string()))
    }
}

/// The `@RG` IDs of the header, as bytes.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ReadGroups(HashSet<Vec<u8>>);

impl ReadGroups {
    pub fn from_ids<I, T>(ids: I) -> Self
    where
        I: IntoIterator<Item = T>,
        T: Into<Vec<u8>>,
    {
        Self(ids.into_iter().map(Into::into).collect())
    }

    /// The `@RG` IDs of a decoded header, each as the bytes a record's `RG`
    /// holds: the BAM header text is read one character per byte, so each
    /// character of an ID is one byte.
    pub fn from_model(header: &crate::interval_ops::Header) -> Self {
        Self::from_ids(header.read_groups.iter().map(|g| {
            g.id.chars()
                .map(|c| u32::from(c) as u8)
                .collect::<Vec<u8>>()
        }))
    }

    /// `getReadGroup(id) != null`.
    pub fn contains(&self, id: &[u8]) -> bool {
        self.0.contains(id)
    }
}

/// The text of Java bytes read one character per byte.
pub fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

/// `Cigar.getReadLength`, in Java `int` arithmetic.
pub fn cigar_read_length(cigar: &[CigarElement]) -> i32 {
    cigar
        .iter()
        .filter(|e| {
            matches!(
                e.op,
                CigarOp::M | CigarOp::I | CigarOp::S | CigarOp::Eq | CigarOp::X
            )
        })
        .fold(0i32, |sum, e| sum.wrapping_add(e.len as i32))
}

/// A BAM record whose qualities were decoded by the quality detector's add,
/// the first touch of each record.
pub struct BamView<'r> {
    record: &'r LenientRecord,
    quals: Option<&'r [u8]>,
}

impl<'r> BamView<'r> {
    pub fn new(record: &'r LenientRecord, quals: Option<&'r [u8]>) -> Self {
        Self { record, quals }
    }
}

fn bam_ref(index: i32) -> RefIndex {
    if index == -1 {
        RefIndex::Star
    } else {
        RefIndex::Known(index)
    }
}

impl RecordView for BamView<'_> {
    fn flag(&self) -> u16 {
        self.record.flag()
    }

    fn ref_index(&self) -> RefIndex {
        bam_ref(self.record.ref_id())
    }

    fn pos(&self) -> i32 {
        self.record.pos().wrapping_add(1)
    }

    fn mapq(&self) -> i32 {
        i32::from(self.record.mapq())
    }

    fn mate_ref_index(&self) -> RefIndex {
        bam_ref(self.record.mate_ref_id())
    }

    fn mate_pos(&self) -> i32 {
        self.record.mate_pos().wrapping_add(1)
    }

    fn tlen(&self) -> i64 {
        i64::from(self.record.tlen())
    }

    fn cigar_len(&self) -> Result<usize, Crash> {
        Ok(usize::from(self.record.n_cigar_op()))
    }

    fn cigar(&self) -> Result<Vec<CigarElement>, Crash> {
        self.record.cigar()
    }

    fn read_len(&self) -> usize {
        self.record.bases_len()
    }

    fn quals_len(&self) -> Option<usize> {
        self.quals.map(<[u8]>::len)
    }

    fn rg(&self) -> Result<Option<Vec<u8>>, Crash> {
        let tags = self.record.tags()?;
        // `readTags` keeps the last value of a repeated tag.
        match tags
            .iter()
            .rev()
            .find(|t| &t.name == b"RG")
            .map(|t| &t.value)
        {
            None => Ok(None),
            Some(TagValue::Text(id)) => Ok(Some(id.to_vec())),
            Some(other) => Err(Crash {
                message: format!(
                    "java.lang.ClassCastException: the RG tag is not a String ({other:?})"
                ),
                in_loop: false,
                swallowable: false,
            }),
        }
    }

    fn touch_name(&self) -> Result<(), Crash> {
        self.record.name().map(|_| ())
    }
}
