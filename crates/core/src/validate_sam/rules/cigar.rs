//! The CIGAR rules: htsjdk 5.0.0's `Cigar.isValid` (Cigar.java lines 143 to
//! 261), `SAMUtils.validateCigar` (lines 927 to 962) and
//! `SAMRecord.validateCigar` (lines 1865 to 1882), the read's half of
//! `SamFileValidator.validateCigar` (ruling R26: `sam_text::LineParser` calls
//! the same code).
//!
//! `Cigar.isValid` walks the elements once, each element's errors in place:
//! a zero length, then its operator's rule. An `I` or `D` warns once for each
//! later element of the same operator before the next `M`, `N`, `=`, `X` or
//! `P`, so `3M1I1I1I4M` warns three times; the count is taken in one walk
//! from the right. `P` first is allowed (htsjdk removed that rule). An empty
//! CIGAR has no error. `SAMUtils.validateCigar` adds
//! `CIGAR_MAPS_OFF_REFERENCE` once, at the first `M`, `=` or `X` block that
//! ends past the reference, in Java `int` arithmetic, and only on a
//! reference (index not -1). The read's CIGAR is decoded first; an operator
//! code above 8 is the `IllegalArgumentException` `SAMRecord.validateCigar`
//! catches into `INVALID_CIGAR` with its message.

use std::ops::ControlFlow;

use super::{RecordView, RefIndex};
use crate::validate_sam::reader::{CigarElement, CigarOp, Crash, Dictionary};
use crate::validate_sam::types::Type;

/// `SAMRecord.validateCigar`'s type name.
pub const READ_CIGAR: &str = "Read CIGAR";
/// `SAMUtils.validateMateCigar`'s type name.
pub const MATE_CIGAR: &str = "Mate CIGAR";

/// The message start of the `IllegalArgumentException` an operator code
/// above 8 throws (`CigarOperator.binaryToEnum`).
const UNRECOGNIZED: &str = "Unrecognized CigarOperator: ";

fn real(op: CigarOp) -> bool {
    matches!(
        op,
        CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::I | CigarOp::D | CigarOp::N
    )
}

/// `Cigar.isValid`, each error handed to `emit` in htsjdk's order with the
/// number of times htsjdk raises it there (more than once only for the
/// adjacent-indel warnings of one element); `emit` may stop the walk.
pub fn each_cigar_error<B>(
    cigar: &[CigarElement],
    emit: &mut impl FnMut(Type, &str, u64) -> ControlFlow<B>,
) -> ControlFlow<B> {
    if cigar.is_empty() {
        return ControlFlow::Continue(());
    }
    const INSIDE: &str =
        "Soft clipping CIGAR operator can only be inside of hard clipping operator";
    // For each `I` or `D`: the later elements of its operator before the
    // next `M`, `N`, `=`, `X` or `P`.
    let mut later_same = vec![0u32; cigar.len()];
    let (mut insertions, mut deletions) = (0u32, 0u32);
    for (i, element) in cigar.iter().enumerate().rev() {
        match element.op {
            CigarOp::I => {
                later_same[i] = insertions;
                insertions += 1;
            }
            CigarOp::D => {
                later_same[i] = deletions;
                deletions += 1;
            }
            CigarOp::M | CigarOp::N | CigarOp::P | CigarOp::Eq | CigarOp::X => {
                (insertions, deletions) = (0, 0);
            }
            CigarOp::S | CigarOp::H => {}
        }
    }
    let last = cigar.len() - 1;
    let mut seen_real = false;
    for (i, element) in cigar.iter().enumerate() {
        if element.len == 0 {
            emit(Type::INVALID_CIGAR, "CIGAR element with zero length", 1)?;
        }
        match element.op {
            CigarOp::H => {
                if i != 0 && i != last {
                    emit(
                        Type::INVALID_CIGAR,
                        "Hard clipping operator not at start or end of CIGAR",
                        1,
                    )?;
                }
            }
            CigarOp::S => {
                if i == 0 || i == last {
                } else if i == 1 {
                    let both_ends = cigar.len() == 3 && cigar[2].op == CigarOp::H;
                    if !both_ends && cigar[0].op != CigarOp::H {
                        emit(Type::INVALID_CIGAR, INSIDE, 1)?;
                    }
                } else if i == last - 1 {
                    if cigar[last].op != CigarOp::H {
                        emit(Type::INVALID_CIGAR, INSIDE, 1)?;
                    }
                } else {
                    emit(
                        Type::INVALID_CIGAR,
                        "Soft clipping CIGAR operator can at start or end of read, or be inside of \
                         hard clipping operator",
                        1,
                    )?;
                }
            }
            CigarOp::P => {
                if i == 0 {
                } else if i == last {
                    emit(
                        Type::INVALID_CIGAR,
                        "Padding operator not valid at end of CIGAR",
                        1,
                    )?;
                } else if !real(cigar[i - 1].op) || !real(cigar[i + 1].op) {
                    emit(
                        Type::INVALID_CIGAR,
                        "Padding operator not between real operators in CIGAR",
                        1,
                    )?;
                }
            }
            op => {
                seen_real = true;
                let message = match op {
                    CigarOp::I => "No M or N operator between pair of I operators in CIGAR",
                    _ => "No M or N operator between pair of D operators in CIGAR",
                };
                if later_same[i] > 0 {
                    emit(
                        Type::ADJACENT_INDEL_IN_CIGAR,
                        message,
                        u64::from(later_same[i]),
                    )?;
                }
            }
        }
    }
    if !seen_real {
        emit(
            Type::INVALID_CIGAR,
            "No real operator (M|I|D|N) in CIGAR",
            1,
        )?;
    }
    ControlFlow::Continue(())
}

/// Whether `Cigar.isValid` finds any error, warnings included.
pub fn has_error(cigar: &[CigarElement]) -> bool {
    each_cigar_error(cigar, &mut |_, _, _| ControlFlow::Break(())).is_break()
}

/// `(length, BAM operator code)` pairs as elements; a code above 8 is no
/// operator and is left out (the callers' codes come from a decoder that
/// gives 0 to 8).
pub fn elements(cigar: &[(u32, u8)]) -> Vec<CigarElement> {
    cigar
        .iter()
        .filter_map(|&(len, code)| {
            CigarOp::from_code(u32::from(code))
                .ok()
                .map(|op| CigarElement { len, op })
        })
        .collect()
}

/// `Cigar.isValid`: the errors in order.
pub fn cigar_is_valid(cigar: &[CigarElement]) -> Vec<(Type, String)> {
    let mut errors = Vec::new();
    let _: ControlFlow<()> = each_cigar_error(cigar, &mut |kind, message, times| {
        errors.extend((0..times).map(|_| (kind, message.to_owned())));
        ControlFlow::Continue(())
    });
    errors
}

/// Whether an `M`, `=` or `X` block of `cigar` placed at `start` (1-based)
/// ends past `length`, as `SAMUtils.getAlignmentBlocks` places the blocks
/// and `validateCigar` tests them, in Java `int` arithmetic.
pub fn maps_off_reference(cigar: &[CigarElement], start: i32, length: i32) -> bool {
    let mut reference = start;
    for element in cigar {
        let len = element.len as i32;
        match element.op {
            CigarOp::M | CigarOp::Eq | CigarOp::X => {
                if reference.wrapping_add(len).wrapping_sub(1) > length {
                    return true;
                }
                reference = reference.wrapping_add(len);
            }
            CigarOp::N | CigarOp::D => reference = reference.wrapping_add(len),
            CigarOp::I | CigarOp::S | CigarOp::H | CigarOp::P => {}
        }
    }
    false
}

/// `SAMUtils.validateCigar` after its `getReadName`: `Cigar.isValid`, then
/// `<type name> M operator maps off end of reference` once when `reference`
/// is a dictionary index.
pub fn each_validate_error<B>(
    cigar: &[CigarElement],
    reference: &RefIndex,
    start: i32,
    dict: &Dictionary,
    type_name: &str,
    emit: &mut impl FnMut(Type, &str, u64) -> ControlFlow<B>,
) -> ControlFlow<B> {
    each_cigar_error(cigar, emit)?;
    if let RefIndex::Known(index) = reference {
        let length = dict.length(*index).unwrap_or(0);
        if maps_off_reference(cigar, start, length) {
            let message = format!("{type_name} M operator maps off end of reference");
            emit(Type::CIGAR_MAPS_OFF_REFERENCE, &message, 1)?;
        }
    }
    ControlFlow::Continue(())
}

/// `SAMRecord.validateCigar` of a mapped record (the caller skips an
/// unmapped one): the CIGAR decoded, the name touched, then
/// [`each_validate_error`] as `Read CIGAR`. An operator code above 8 is one
/// `INVALID_CIGAR` with the exception's message; any other failure to decode
/// is the record's exception.
pub fn validate_cigar_with<B>(
    r: &impl RecordView,
    dict: &Dictionary,
    emit: &mut impl FnMut(Type, &str, u64) -> ControlFlow<B>,
) -> Result<ControlFlow<B>, Crash> {
    let cigar = match r.cigar() {
        Ok(cigar) => cigar,
        Err(crash) if crash.message.starts_with(UNRECOGNIZED) => {
            r.touch_name()?;
            return Ok(emit(Type::INVALID_CIGAR, &crash.message, 1));
        }
        Err(crash) => return Err(crash),
    };
    r.touch_name()?;
    Ok(each_validate_error(
        &cigar,
        &r.ref_index(),
        r.pos(),
        dict,
        READ_CIGAR,
        emit,
    ))
}

/// [`validate_cigar_with`], the errors collected.
pub fn validate_cigar(
    r: &impl RecordView,
    dict: &Dictionary,
) -> Result<Vec<(Type, String)>, Crash> {
    let mut errors = Vec::new();
    let _: ControlFlow<()> = validate_cigar_with(r, dict, &mut |kind, message, times| {
        errors.extend((0..times).map(|_| (kind, message.to_owned())));
        ControlFlow::Continue(())
    })?;
    Ok(errors)
}

/// `TextCigarCodec.encode`: `*` for an empty CIGAR.
pub fn cigar_text(cigar: &[CigarElement]) -> Vec<u8> {
    if cigar.is_empty() {
        return b"*".to_vec();
    }
    let mut text = Vec::with_capacity(cigar.len() * 3);
    for element in cigar {
        text.extend_from_slice(element.len.to_string().as_bytes());
        text.push(element.op.letter() as u8);
    }
    text
}
