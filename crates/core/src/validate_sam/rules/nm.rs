//! The tag half of `validateNmTag` (SamFileValidator lines 537 to 561):
//! `getIntegerAttribute(NM)` (SAMRecord lines 1216 to 1231) and
//! `MISSING_TAG_NM`. The comparison with the reference (`INVALID_TAG_NM`)
//! needs `REFERENCE_SEQUENCE`: `Steps::nm_step` in `validate_sam` over
//! `reference.rs`.
//!
//! `getIntegerAttribute` returns an `Integer` as it is; any other `Number`
//! through `longValue()` (a float truncated toward zero, NaN as 0, an
//! infinity as `Long`'s bound), refused outside `int`; anything else throws
//! `Value for tag NM is not Number: <class>`. Both throws are
//! `RuntimeException`s, which the step's `catch (SAMException)` never sees:
//! exit -1 whatever the sort check said (`r_nm_type_z_out_of_order`).

use crate::validate_sam::reader::{Crash, Tag, TagValue};
use crate::validate_sam::types::Type;

/// `getIntegerAttribute(NM)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NmTag {
    Missing,
    Value(i64),
}

/// The Java class of a tag value that is not a `Number`, as
/// `Object.getClass()` prints it.
pub fn class_of(value: &TagValue<'_>) -> &'static str {
    match value {
        TagValue::Char(_) => "class java.lang.Character",
        TagValue::Int(_) => "class java.lang.Integer",
        TagValue::Long(_) => "class java.lang.Long",
        TagValue::Float(_) => "class java.lang.Float",
        TagValue::Text(_) => "class java.lang.String",
        TagValue::Hex(_) => "class [B",
        TagValue::Array { kind, .. } => match kind.to_ascii_lowercase() {
            b'c' => "class [B",
            b's' => "class [S",
            b'f' => "class [F",
            _ => "class [I",
        },
    }
}

fn not_swallowable(message: String) -> Crash {
    Crash {
        message,
        in_loop: false,
        swallowable: false,
    }
}

/// `getIntegerAttribute(NM)` over the record's tags in htsjdk's list (one
/// value per tag, the last one kept).
pub fn read_nm(tags: &[Tag<'_>]) -> Result<NmTag, Crash> {
    let Some(value) = tags.iter().find(|t| &t.name == b"NM").map(|t| &t.value) else {
        return Ok(NmTag::Missing);
    };
    let long = match value {
        TagValue::Int(v) => return Ok(NmTag::Value(i64::from(*v))),
        TagValue::Long(v) => *v,
        // `Float.longValue()`: Rust's cast saturates and maps NaN to 0, as
        // Java's narrowing does.
        TagValue::Float(f) => *f as i64,
        other => {
            return Err(not_swallowable(format!(
                "Value for tag NM is not Number: {}",
                class_of(other)
            )));
        }
    };
    if i64::from(i32::MIN) <= long && long <= i64::from(i32::MAX) {
        Ok(NmTag::Value(long))
    } else {
        Err(not_swallowable(format!(
            "Value for tag NM is not in Integer range: {long}"
        )))
    }
}

/// `MISSING_TAG_NM`'s type and message.
pub const MISSING: (Type, &str) = (
    Type::MISSING_TAG_NM,
    "NM tag (nucleotide differences) is missing",
);
