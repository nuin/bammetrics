//! `validateSecondaryBaseCalls` (SamFileValidator lines 438 to 474): `E2`,
//! then `U2`, each cast to `String` first (another type throws
//! `ClassCastException`, a `RuntimeException`: exit -1 with the lines
//! printed so far, so an `E2` error stands when `U2` then throws).
//!
//! `E2`: `MISMATCH_READ_LENGTH_AND_E2_LENGTH` when its length differs from
//! the read's, then over the first `min(length)` bases the first base equal
//! to the read's (`SequenceUtil.basesEqual`, case ignored), a no-call (`N`,
//! `n`, `.`) on either side skipped: `E2_BASE_EQUALS_PRIMARY_BASE` once,
//! two spaces after `call`. `U2`: `MISMATCH_READ_LENGTH_AND_U2_LENGTH` on
//! its length alone.
//!
//! A BAM `Z` text is one Java character per byte, so its length is its
//! byte count. The message prints `(char) byte` of `StringUtil.stringToBytes`:
//! a byte of 0x80 and up is a negative Java byte and prints as U+FF80 to
//! U+FFFF.

use crate::sequence::{bases_equal, is_no_call};
use crate::validate_sam::reader::{Crash, TagValue};
use crate::validate_sam::types::Type;

use super::nm::class_of;

/// `(char)` of a Java byte.
fn java_char(byte: u8) -> char {
    let unit = if byte < 0x80 {
        u32::from(byte)
    } else {
        0xFF00 | u32::from(byte)
    };
    char::from_u32(unit).expect("a BMP character")
}

/// `(String) record.getAttribute(tag)`.
fn text<'v>(tag: &str, value: Option<&'v TagValue<'_>>) -> Result<Option<&'v [u8]>, Crash> {
    match value {
        None => Ok(None),
        Some(TagValue::Text(text)) => Ok(Some(text)),
        Some(other) => Err(Crash {
            message: format!(
                "java.lang.ClassCastException: {} cannot be cast to class java.lang.String \
                 (the {tag} tag)",
                class_of(other)
            ),
            in_loop: false,
            swallowable: false,
        }),
    }
}

/// The `E2` half: its errors in order, or the cast's exception.
pub fn e2_errors(bases: &[u8], e2: Option<&TagValue<'_>>) -> Result<Vec<(Type, String)>, Crash> {
    let Some(e2) = text("E2", e2)? else {
        return Ok(Vec::new());
    };
    let mut errors = Vec::new();
    if e2.len() != bases.len() {
        errors.push((
            Type::MISMATCH_READ_LENGTH_AND_E2_LENGTH,
            format!(
                "E2 tag length ({}) != read length ({})",
                e2.len(),
                bases.len()
            ),
        ));
    }
    let equal = bases.iter().zip(e2).find(|&(&base, &secondary)| {
        !is_no_call(base) && !is_no_call(secondary) && bases_equal(base, secondary)
    });
    if let Some((&base, &secondary)) = equal {
        errors.push((
            Type::E2_BASE_EQUALS_PRIMARY_BASE,
            format!(
                "Secondary base call  ({}) == primary base call ({})",
                java_char(secondary),
                java_char(base)
            ),
        ));
    }
    Ok(errors)
}

/// The `U2` half: its error, or the cast's exception.
pub fn u2_error(
    read_len: usize,
    u2: Option<&TagValue<'_>>,
) -> Result<Option<(Type, String)>, Crash> {
    Ok(text("U2", u2)?.filter(|u2| u2.len() != read_len).map(|u2| {
        (
            Type::MISMATCH_READ_LENGTH_AND_U2_LENGTH,
            format!("U2 tag length ({}) != read length ({read_len})", u2.len()),
        )
    }))
}
