//! `validateTags` (SamFileValidator lines 404 to 436) over `getAttributes`,
//! the tag list htsjdk 5.0.0 keeps: [`crate::validate_sam::reader::LenientRecord::tags`]
//! gives it in its order, one value per tag (`readTags` replaces a repeated
//! tag), so `DUPLICATE_SAM_TAG` cannot fire (ruling R25).
//!
//! Per tag, `TAG_VALUE_TOO_LARGE` for a value held as a `Long` (a BAM `I`
//! above `Integer.MAX_VALUE`). Then once, when the list holds `CG`,
//! `CG_TAG_FOUND_IN_ATTRIBUTES` with the value as string concatenation
//! prints it (`String.valueOf`): a text as itself, a number in decimal, a
//! float through `Float.toString`, an array as `Object.toString`,
//! `[<class letter>@<identity hash>`. The hash changes from run to run;
//! this port prints `0` (`[I@0` for `CG:B:I`), and the gates compare
//! `[I@<hash>` (ruling R20, KNOWN_DIFFERENCES).

use super::latin1;
use crate::validate_sam::reader::{Tag, TagValue};
use crate::validate_sam::types::Type;

/// `String.valueOf` of an attribute value, an array's identity hash as 0.
pub fn value_text(value: &TagValue<'_>) -> String {
    match value {
        TagValue::Char(c) => char::from(*c).to_string(),
        TagValue::Int(v) => v.to_string(),
        TagValue::Long(v) => v.to_string(),
        TagValue::Float(f) => crate::java::float_to_string(*f),
        TagValue::Text(text) => latin1(text),
        TagValue::Hex(_) => "[B@0".to_owned(),
        TagValue::Array { kind, .. } => match kind.to_ascii_lowercase() {
            b'c' => "[B@0",
            b's' => "[S@0",
            b'f' => "[F@0",
            _ => "[I@0",
        }
        .to_owned(),
    }
}

/// `validateTags`: the errors in order.
pub fn validate_tags(tags: &[Tag<'_>]) -> Vec<(Type, String)> {
    let mut errors: Vec<(Type, String)> = tags
        .iter()
        .filter(|t| matches!(t.value, TagValue::Long(_)))
        .map(|t| {
            (
                Type::TAG_VALUE_TOO_LARGE,
                format!("Numeric value too large for tag {}", latin1(&t.name)),
            )
        })
        .collect();
    if let Some(cg) = tags.iter().find(|t| &t.name == b"CG") {
        errors.push((
            Type::CG_TAG_FOUND_IN_ATTRIBUTES,
            format!(
                "The CG Tag should only be used in BAM format to hold a large cigar. It was \
                 found containing the value: {}",
                value_text(&cg.value)
            ),
        ));
    }
    errors
}
