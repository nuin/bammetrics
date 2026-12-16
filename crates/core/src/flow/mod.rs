//! The flow-space layer of Picard 3.5.0 `picard.flow` that
//! `CollectQualityYieldMetricsFlow` reads: the read group's flow order and
//! maximal class (`FlowReadGroupInfo`), the key of a read's bases
//! (`FlowBasedKeyCodec.baseArrayToKey`, [`key`]), the flow probability
//! matrix (`FlowBasedRead`, [`read`]) and `SeriesStats` ([`series_stats`]).
//!
//! Every double is computed in Picard's order, `Math.pow` and `Math.log10`
//! through [`crate::java_math`], `Math.round` through
//! [`crate::java::java_round`], and `Math.max` and `Math.min` with Java's
//! NaN and signed-zero rules ([`java_max`], [`java_min`]).

pub mod key;
pub mod read;
pub mod series_stats;

use noodles::sam;
use noodles::sam::header::record::value::map::read_group::tag;

use crate::error::{Error, Result};

/// `FlowBasedRead.MAX_CLASS`: the maximal class of a read group without an
/// `mc` attribute.
pub const MAX_CLASS: i32 = 12;

/// The `mc` read group attribute (`FlowBasedRead.MAX_CLASS_READ_GROUP_TAG`).
const MAX_CLASS_TAG: [u8; 2] = *b"mc";

/// The most cells one read's matrix may hold (`maxHmer + 1` times the
/// flow count): 2^27 doubles, 1 GiB. Picard allocates what `mc` asks for
/// and runs out of memory beyond its heap.
pub const MAX_MATRIX_CELLS: usize = 1 << 27;

/// `FlowBasedArgumentCollection`: `--flow-ignore-t0-tag` and
/// `--flow-fill-empty-bins-value`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FlowArgs {
    pub ignore_t0_tag: bool,
    pub filling_value: f64,
}

/// `FlowReadGroupInfo` of a flow platform read group: its flow order and
/// maximal class. An `LS454` group may lack `FO`: Picard fails when the
/// key is made, after the `tp` check ([`read::FlowRead::new`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlowGroup {
    pub flow_order: Option<Vec<u8>>,
    pub max_class: i32,
}

/// The `FlowReadGroupInfo` of the read group `id` of `header`, or the
/// failure Picard ends with: `None` when the header has no such read group
/// (the caller prints Picard's `NullPointerException`).
pub fn group_info(header: &sam::Header, id: &[u8]) -> Option<Result<FlowGroup>> {
    let map = header.read_groups().get(id)?;
    let fields = map.other_fields();
    let platform = fields.get(&tag::PLATFORM).map(|v| v.as_slice());
    let ultima = platform == Some(b"ULTIMA".as_slice());
    let flow_platform = ultima || platform == Some(b"LS454".as_slice());
    let max_class = if flow_platform {
        let mc = fields
            .get(&MAX_CLASS_TAG)
            .map(|value| String::from_utf8_lossy(value).into_owned());
        match mc {
            None => MAX_CLASS,
            Some(text) => match crate::java::parse_integer(&text, 32) {
                Ok(value) => value as i32,
                Err(message) => {
                    return Some(Err(Error::Metric(format!(
                        "java.lang.NumberFormatException: {message}"
                    ))));
                }
            },
        }
    } else {
        0
    };
    let flow_order = fields.get(&tag::FLOW_ORDER).map(|v| v.to_vec());
    if ultima && flow_order.is_none() {
        return Some(Err(Error::Metric(format!(
            "java.lang.RuntimeException: Malformed Ultima read group identified, aborting: {}",
            read_group_text(map)
        ))));
    }
    if !flow_platform {
        return Some(Err(Error::Metric(
            "picard.PicardException: Reads should originate from a flow based platform".to_owned(),
        )));
    }
    if max_class < 0 {
        return Some(Err(Error::Metric(format!(
            "read group mc:{max_class}: CollectQualityYieldMetricsFlow needs a maximal class of \
             0 or more"
        ))));
    }
    Some(Ok(FlowGroup {
        flow_order,
        max_class,
    }))
}

/// `SAMReadGroupRecord.toString`: the class name and the attributes in
/// header order, the `ID` left out.
fn read_group_text(
    map: &sam::header::record::value::Map<sam::header::record::value::map::ReadGroup>,
) -> String {
    let fields: Vec<String> = map
        .other_fields()
        .iter()
        .map(|(key, value)| {
            format!(
                "{}={}",
                String::from_utf8_lossy(key.as_ref()),
                String::from_utf8_lossy(value)
            )
        })
        .collect();
    format!("SAMReadGroupRecord{{{}}}", fields.join(", "))
}

/// `Math.max(double, double)`: NaN if either is NaN, `0.0` over `-0.0`.
pub fn java_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a == 0.0 && b == 0.0 {
        if a.is_sign_negative() { b } else { a }
    } else if a >= b {
        a
    } else {
        b
    }
}

/// `Math.min(double, double)`: NaN if either is NaN, `-0.0` over `0.0`.
pub fn java_min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a == 0.0 && b == 0.0 {
        if a.is_sign_negative() { a } else { b }
    } else if a <= b {
        a
    } else {
        b
    }
}

#[cfg(test)]
mod tests;
