//! `SAMRecord.isValid(false)` of htsjdk 5.0.0 (SAMRecord.java lines 1969 to
//! 2254), whole (ruling R21), in raise order.
//!
//! `isValid` builds its errors in a list that `SamFileValidator` adds after it
//! returns (SamFileValidator lines 310 to 317): an exception inside `isValid`
//! loses the record's `isValid` errors, one in a later step keeps them (R20).
//! The first lazy decode of `isValid` on a BAM record is the name, at the
//! first error; then the tags, at the read group check (`getAttribute(RG)`),
//! for every record; then the CIGAR, when the read has bases. Picard 3.5.0
//! confirms the tag case: a record with a proper pair flag on an unpaired read
//! and a tag of type `q` prints only `SAMFormatException on record 11`.

use super::{ReadGroups, RecordView, RefIndex, cigar_read_length, latin1};
use crate::validate_sam::reader::{Crash, Dictionary};
use crate::validate_sam::types::Type;

pub const PAIRED: u16 = 0x1;
pub const PROPER_PAIR: u16 = 0x2;
pub const UNMAPPED: u16 = 0x4;
pub const MATE_UNMAPPED: u16 = 0x8;
pub const REVERSE: u16 = 0x10;
pub const MATE_REVERSE: u16 = 0x20;
pub const FIRST: u16 = 0x40;
pub const SECOND: u16 = 0x80;
pub const SECONDARY: u16 = 0x100;
pub const SUPPLEMENTARY: u16 = 0x800;

/// The errors of one record, the name touched at the first, as
/// `new SAMValidationError(..., getReadName())` touches it.
struct Errors<'v, V: RecordView> {
    view: &'v V,
    list: Vec<(Type, String)>,
}

impl<V: RecordView> Errors<'_, V> {
    fn push(&mut self, kind: Type, message: impl Into<String>) -> Result<(), Crash> {
        if self.list.is_empty() {
            self.view.touch_name()?;
        }
        self.list.push((kind, message.into()));
        Ok(())
    }
}

/// `SAMRecord.isValid(false)`: the errors in raise order, or the exception
/// a lazy decode throws inside it.
pub fn is_valid(
    r: &impl RecordView,
    dict: &Dictionary,
    rgs: &ReadGroups,
) -> Result<Vec<(Type, String)>, Crash> {
    let mut errors = Errors {
        view: r,
        list: Vec::new(),
    };
    let flag = r.flag();
    let has = |bit: u16| flag & bit != 0;
    let mate = r.mate_ref_index();
    if !has(PAIRED) {
        for (bit, kind, what) in [
            (PROPER_PAIR, Type::INVALID_FLAG_PROPER_PAIR, "Proper pair"),
            (
                MATE_UNMAPPED,
                Type::INVALID_FLAG_MATE_UNMAPPED,
                "Mate unmapped",
            ),
            (
                MATE_REVERSE,
                Type::INVALID_FLAG_MATE_NEG_STRAND,
                "Mate negative strand",
            ),
            (FIRST, Type::INVALID_FLAG_FIRST_OF_PAIR, "First of pair"),
            (SECOND, Type::INVALID_FLAG_SECOND_OF_PAIR, "Second of pair"),
        ] {
            if has(bit) {
                errors.push(
                    kind,
                    format!("{what} flag should not be set for unpaired read."),
                )?;
            }
        }
        if matches!(mate, RefIndex::Known(_)) {
            errors.push(
                Type::INVALID_MATE_REF_INDEX,
                "MRNM should not be set for unpaired read.",
            )?;
        }
        if mate.named() {
            errors.push(
                Type::INVALID_UNPAIRED_MATE_REFERENCE,
                format!(
                    "Unpaired read mate reference is {} not * for unpaired read",
                    reference_name(&mate, dict)
                ),
            )?;
        }
    } else {
        reference_and_position(&mut errors, &mate, r.mate_pos(), dict, true)?;
        if !mate.named() && !has(MATE_UNMAPPED) {
            errors.push(
                Type::INVALID_FLAG_MATE_UNMAPPED,
                "Mapped mate should have mate reference name",
            )?;
        }
        if !has(FIRST) && !has(SECOND) {
            errors.push(
                Type::PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND,
                "Paired read should be marked as first of pair or second of pair.",
            )?;
        }
    }
    let tlen = r.tlen();
    if tlen > i64::from(i32::MAX) || tlen < -i64::from(i32::MAX) {
        errors.push(Type::INVALID_INSERT_SIZE, "Insert size out of range")?;
    }
    let reference = r.ref_index();
    if has(UNMAPPED) {
        if has(SECONDARY) {
            errors.push(
                Type::INVALID_FLAG_NOT_PRIM_ALIGNMENT,
                "Secondary alignment flag should not be set for unmapped read.",
            )?;
        }
        if has(SUPPLEMENTARY) {
            errors.push(
                Type::INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT,
                "Supplementary alignment flag should not be set for unmapped read.",
            )?;
        }
        if r.mapq() != 0 {
            errors.push(
                Type::INVALID_MAPPING_QUALITY,
                "MAPQ should be 0 for unmapped read.",
            )?;
        }
    } else {
        if r.mapq() >= 256 {
            errors.push(Type::INVALID_MAPPING_QUALITY, "MAPQ should be < 256.")?;
        }
        if r.cigar_len()? == 0 {
            errors.push(
                Type::INVALID_CIGAR,
                "CIGAR should have > zero elements for mapped read.",
            )?;
        }
        if dict.names.is_empty() {
            errors.push(
                Type::MISSING_SEQUENCE_DICTIONARY,
                "Empty sequence dictionary.",
            )?;
        }
        if !reference.named() {
            errors.push(
                Type::INVALID_FLAG_READ_UNMAPPED,
                "Mapped read should have valid reference name",
            )?;
        }
    }
    if let Some(id) = r.rg()?
        && !rgs.contains(&id)
    {
        errors.push(
            Type::READ_GROUP_NOT_FOUND,
            format!("RG ID on SAMRecord not found in header: {}", latin1(&id)),
        )?;
    }
    reference_and_position(&mut errors, &reference, r.pos(), dict, false)?;
    let read_len = r.read_len();
    let quals_len = r.quals_len().unwrap_or(0);
    if read_len != quals_len && quals_len != 0 {
        errors.push(
            Type::MISMATCH_READ_LENGTH_AND_QUALS_LENGTH,
            "Read length does not match quals length",
        )?;
    }
    if !mate.named() && r.mate_pos() != 0 {
        errors.push(
            Type::INVALID_UNALIGNED_MATE_START,
            format!(
                "The unaligned mate start position is {}, should be 0",
                r.pos()
            ),
        )?;
    }
    if read_len != 0 {
        let covered = cigar_read_length(&r.cigar()?);
        if covered != 0 && i64::from(covered) != read_len as i64 {
            errors.push(
                Type::MISMATCH_CIGAR_SEQ_LENGTH,
                format!("CIGAR covers {covered} bases but the sequence is {read_len} read bases "),
            )?;
        }
    }
    if quals_len != 0 && read_len != quals_len {
        errors.push(
            Type::MISMATCH_SEQ_QUAL_LENGTH,
            format!("Read length is  {read_len} bases but have {quals_len} qualities "),
        )?;
    }
    Ok(errors.list)
}

/// `getReferenceName` or `getMateReferenceName`.
fn reference_name(reference: &RefIndex, dict: &Dictionary) -> String {
    match reference {
        RefIndex::Star => "*".to_owned(),
        RefIndex::Known(index) => dict.name(*index).unwrap_or("*").to_owned(),
        RefIndex::Unknown(name) => latin1(name),
    }
}

/// `isValidReferenceIndexAndPosition`; `Mate ` before each message of the
/// mate (`buildMessage`).
fn reference_and_position<V: RecordView>(
    errors: &mut Errors<'_, V>,
    reference: &RefIndex,
    start: i32,
    dict: &Dictionary,
    mate: bool,
) -> Result<(), Crash> {
    let prefix = if mate { "Mate " } else { "" };
    if !reference.named() {
        if start != 0 {
            errors.push(
                Type::INVALID_ALIGNMENT_START,
                format!("{prefix}Alignment start should be 0 because reference name = *."),
            )?;
        }
        return Ok(());
    }
    if start == 0 {
        errors.push(
            Type::INVALID_ALIGNMENT_START,
            format!("{prefix}Alignment start should != 0 because reference name != *."),
        )?;
    }
    if dict.names.is_empty() {
        return Ok(());
    }
    let sequence = match reference {
        RefIndex::Known(index) => dict.name(*index).zip(dict.length(*index)),
        _ => None,
    };
    match sequence {
        None => errors.push(
            Type::INVALID_REFERENCE_INDEX,
            format!("{prefix}Reference sequence not found in sequence dictionary."),
        ),
        Some((name, length)) if start > length => errors.push(
            Type::INVALID_ALIGNMENT_START,
            format!(
                "{prefix}Alignment start ({start}) must be <= reference sequence length \
                 ({length}) on reference {name}"
            ),
        ),
        Some(_) => Ok(()),
    }
}
