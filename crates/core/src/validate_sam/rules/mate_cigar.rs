//! `SAMUtils.validateMateCigar` (htsjdk 5.0.0 SAMUtils.java lines 972 to
//! 1012), which `SamFileValidator.validateMateFields` runs on every paired
//! primary record before it looks for the mate, `SKIP_MATE_VALIDATION` or
//! not.
//!
//! With the mate mapped, an `MC` text is decoded by `TextCigarCodec`
//! (`*` is the empty CIGAR; text it cannot read throws out of the validator:
//! Picard's -1) and checked as the read's CIGAR is, as `Mate CIGAR` against
//! the mate's reference and start. With the mate unmapped, an `MC` tag is
//! `MATE_CIGAR_STRING_INVALID_PRESENCE`; the unpaired form of that error is
//! ported though the validator never reaches it.

use std::ops::ControlFlow;

use super::record::{MATE_UNMAPPED, PAIRED};
use super::{RecordView, cigar};
use crate::sam_text::parse_cigar;
use crate::validate_sam::reader::{CigarElement, CigarOp, Crash, Dictionary};
use crate::validate_sam::types::Type;

/// `TextCigarCodec.decode` of an `MC` text, each failure the exception it
/// throws (`Malformed CIGAR string: abc`, `Unrecognized CigarOperator: 81`,
/// a length past `Integer.MAX_VALUE`).
pub fn decode_text_cigar(text: &[u8]) -> Result<Vec<CigarElement>, Crash> {
    let crash = |message: String| Crash {
        message,
        in_loop: false,
        swallowable: false,
    };
    let pairs = parse_cigar(text).map_err(crash)?;
    pairs
        .into_iter()
        .map(|(len, code)| {
            let op = CigarOp::from_code(u32::from(code))?;
            if (len as i32) < 0 {
                return Err(crash(format!(
                    "Cigar element being constructed with negative length: {} and operation: {}",
                    len as i32,
                    op_name(op)
                )));
            }
            Ok(CigarElement { len, op })
        })
        .collect()
}

/// `CigarOperator.name()`.
fn op_name(op: CigarOp) -> &'static str {
    match op {
        CigarOp::Eq => "EQ",
        CigarOp::M => "M",
        CigarOp::I => "I",
        CigarOp::D => "D",
        CigarOp::N => "N",
        CigarOp::S => "S",
        CigarOp::H => "H",
        CigarOp::P => "P",
        CigarOp::X => "X",
    }
}

/// `validateMateCigar`, each error handed to `emit`. `mc` is the `MC` tag's
/// text, `getStringAttribute(MC)`.
pub fn validate_mate_cigar_with<B>(
    r: &impl RecordView,
    mc: Option<&[u8]>,
    dict: &Dictionary,
    emit: &mut impl FnMut(Type, &str, u64) -> ControlFlow<B>,
) -> Result<ControlFlow<B>, Crash> {
    let flag = r.flag();
    let Some(text) = mc else {
        return Ok(ControlFlow::Continue(()));
    };
    if flag & PAIRED != 0 && flag & MATE_UNMAPPED == 0 {
        let mate_cigar = decode_text_cigar(text)?;
        r.touch_name()?;
        return Ok(cigar::each_validate_error(
            &mate_cigar,
            &r.mate_ref_index(),
            r.mate_pos(),
            dict,
            cigar::MATE_CIGAR,
            emit,
        ));
    }
    r.touch_name()?;
    let message = if flag & PAIRED == 0 {
        "Mate CIGAR String (MC Attribute) present for a read that is not paired"
    } else {
        "Mate CIGAR String (MC Attribute) present for a read whose mate is unmapped"
    };
    Ok(emit(Type::MATE_CIGAR_STRING_INVALID_PRESENCE, message, 1))
}

/// [`validate_mate_cigar_with`], the errors collected.
pub fn validate_mate_cigar(
    r: &impl RecordView,
    mc: Option<&[u8]>,
    dict: &Dictionary,
) -> Result<Vec<(Type, String)>, Crash> {
    let mut errors = Vec::new();
    let _: ControlFlow<()> = validate_mate_cigar_with(r, mc, dict, &mut |kind, message, times| {
        errors.extend((0..times).map(|_| (kind, message.to_owned())));
        ControlFlow::Continue(())
    })?;
    Ok(errors)
}
