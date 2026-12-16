//! `BaitDesigner.DesignStrategy`: the three layouts of baits over one
//! target, each as Picard 3.5.0 computes it in Java `int` arithmetic
//! (wrapping sums, truncating casts of doubles).

use crate::error::{Error, Result};
use crate::interval_ops::Interval;
use crate::java::java_round;

/// `DESIGN_STRATEGY`. The enum names are case-sensitive, as in Picard.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    CenteredConstrained,
    FixedOffset,
    Simple,
}

impl Strategy {
    pub fn parse(text: &str) -> Result<Self> {
        match text {
            "CenteredConstrained" => Ok(Self::CenteredConstrained),
            "FixedOffset" => Ok(Self::FixedOffset),
            "Simple" => Ok(Self::Simple),
            other => Err(Error::Usage(format!(
                "ERROR: '{other}' is not a valid value for DesignStrategy."
            ))),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::CenteredConstrained => "CenteredConstrained",
            Self::FixedOffset => "FixedOffset",
            Self::Simple => "Simple",
        }
    }
}

/// The numbers a strategy reads from the designer.
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    pub bait_size: i32,
    pub bait_offset: i32,
    pub minimum_baits: i32,
    pub repeat_tolerance: i32,
    pub on_target_strand: bool,
}

/// One bait: its interval (the target's contig and strand, its own name)
/// and its bases, reverse complemented on a negative target when
/// `DESIGN_ON_TARGET_STRAND`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bait {
    pub interval: Interval,
    pub bases: Vec<u8>,
}

/// `getMaskedBaseCount(bases, from, until)`: the bytes that are not upper
/// case `A`, `C`, `G` or `T`. An index outside `bases` is Java's
/// `ArrayIndexOutOfBoundsException`.
pub fn masked_count(bases: &[u8], from: i32, until: i32) -> Result<i32> {
    let mut count = 0i32;
    let mut i = from;
    while i < until {
        let b = usize::try_from(i)
            .ok()
            .and_then(|at| bases.get(at))
            .ok_or_else(|| out_of_bounds(i, bases.len()))?;
        if !matches!(b, b'A' | b'C' | b'G' | b'T') {
            count = count.wrapping_add(1);
        }
        i += 1;
    }
    Ok(count)
}

fn out_of_bounds(index: i32, length: usize) -> Error {
    Error::Metric(format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    ))
}

/// `System.arraycopy(contig, start - 1, tmp, 0, length)` with HotSpot's
/// messages for a range outside the contig.
fn copy_bases(contig: &[u8], start: i32, length: i32) -> Result<Vec<u8>> {
    let src = start.wrapping_sub(1);
    let size = contig.len();
    if src < 0 {
        return Err(Error::Metric(format!(
            "java.lang.ArrayIndexOutOfBoundsException: arraycopy: source index {src} out of \
             bounds for byte[{size}]"
        )));
    }
    if length < 0 {
        return Err(Error::Metric(format!(
            "java.lang.ArrayIndexOutOfBoundsException: arraycopy: length {length} is negative"
        )));
    }
    let last = (length as u32).wrapping_add(src as u32);
    if u64::from(last) > size as u64 {
        return Err(Error::Metric(format!(
            "java.lang.ArrayIndexOutOfBoundsException: arraycopy: last source index {last} out \
             of bounds for byte[{size}]"
        )));
    }
    Ok(contig[src as usize..last as usize].to_vec())
}

/// `NumberFormat.getIntegerInstance()` under en_US: thousands grouped by
/// `,`.
fn grouped(value: i32) -> String {
    crate::java::number_format_en_us(f64::from(value))
}

/// `makeBaitName`: the index left-padded with `0` to the width of the
/// formatted total.
pub fn bait_name(target: &str, index: i32, total: i32) -> String {
    let total = grouped(total);
    let mut bait = grouped(index);
    while bait.len() < total.len() {
        bait.insert(0, '0');
    }
    format!("{target}_bait#{bait}")
}

fn make_bait(
    layout: &Layout,
    target: &Interval,
    contig: &[u8],
    start: i32,
    end: i32,
    name: String,
) -> Result<Bait> {
    let interval = Interval {
        contig: target.contig,
        start,
        end,
        negative_strand: target.negative_strand,
        name: Some(name),
    };
    let mut bases = copy_bases(contig, start, interval.length())?;
    if layout.on_target_strand && target.negative_strand {
        bases = crate::sequence::reverse_complement(&bases);
    }
    Ok(Bait { interval, bases })
}

fn target_name(target: &Interval) -> &str {
    target.name.as_deref().unwrap_or("null")
}

/// `CoordMath.getEnd(start, length)`.
fn end_of(start: i32, length: i32) -> i32 {
    start.wrapping_add(length).wrapping_sub(1)
}

/// `(int) Math.ceil(a / (double) b)`.
fn ceil_div(a: i32, b: i32) -> i32 {
    (f64::from(a) / f64::from(b)).ceil() as i32
}

/// The baits `strategy` lays over `target`, `contig` holding the whole
/// contig's bases.
pub fn design(
    strategy: Strategy,
    layout: &Layout,
    target: &Interval,
    contig: &[u8],
) -> Result<Vec<Bait>> {
    match strategy {
        Strategy::CenteredConstrained => centered(layout, target, contig),
        Strategy::FixedOffset => fixed_offset(layout, target, contig),
        Strategy::Simple => simple(layout, target, contig),
    }
}

fn centered(layout: &Layout, target: &Interval, contig: &[u8]) -> Result<Vec<Bait>> {
    let size = layout.bait_size;
    let name = target_name(target);
    let length = target.length();
    if length <= size {
        let midpoint = target.start.wrapping_add(length / 2);
        let start = midpoint.wrapping_sub(size / 2);
        let bait = make_bait(
            layout,
            target,
            contig,
            start,
            end_of(start, size),
            bait_name(name, 1, 1),
        )?;
        return Ok(vec![bait]);
    }
    let count = 1i32.wrapping_add(ceil_div(length.wrapping_sub(size), layout.bait_offset));
    let first = target.start;
    let last = target.end.wrapping_sub(size).wrapping_add(1);
    let shift = f64::from(last.wrapping_sub(first)) / f64::from(count.wrapping_sub(1));
    let mut baits = Vec::new();
    let mut index = 1i32;
    let mut start = first;
    while start <= last {
        baits.push(make_bait(
            layout,
            target,
            contig,
            start,
            end_of(start, size),
            bait_name(name, index, count),
        )?);
        start = first.wrapping_add(java_round(shift * f64::from(index)) as i32);
        index = index.wrapping_add(1);
    }
    Ok(baits)
}

fn fixed_offset(layout: &Layout, target: &Interval, contig: &[u8]) -> Result<Vec<Bait>> {
    let size = layout.bait_size;
    let offset = layout.bait_offset;
    let contig_length = contig.len() as i32;
    let minimum = size.wrapping_add(offset.wrapping_mul(layout.minimum_baits.wrapping_sub(1)));
    let t2 = if target.length() < minimum {
        let addon = minimum.wrapping_sub(target.length());
        let left = addon / 2;
        let right = addon.wrapping_sub(left);
        Interval {
            contig: target.contig,
            start: target.start.wrapping_sub(left).max(1),
            end: target.end.wrapping_add(right).min(contig_length),
            negative_strand: target.negative_strand,
            name: target.name.clone(),
        }
    } else {
        target.clone()
    };
    let count = 1i32.wrapping_add(ceil_div(t2.length().wrapping_sub(size), offset));
    let baited = size.wrapping_add(offset.wrapping_mul(count.wrapping_sub(1)));
    let first = t2
        .start
        .wrapping_sub(baited.wrapping_sub(t2.length()).wrapping_div(2))
        .max(1);
    let tolerance = layout.repeat_tolerance;
    let name = target_name(&t2);
    let mut baits = Vec::new();
    let mut i = 1i32;
    while i <= count {
        let mut start = first.wrapping_add(offset.wrapping_mul(i - 1));
        let mut end = end_of(start, size);
        if end > contig_length {
            break;
        }
        if masked_count(contig, start.wrapping_sub(1), end)? > tolerance {
            let max_move = offset.wrapping_mul(3) / 4;
            let mut step = 1i32;
            while step <= max_move {
                if start - step >= 1
                    && masked_count(contig, start - step - 1, end - step)? <= tolerance
                {
                    start -= step;
                    end -= step;
                    break;
                }
                if end.wrapping_add(step) <= contig_length
                    && masked_count(contig, start + step - 1, end + step)? <= tolerance
                {
                    start += step;
                    end += step;
                    break;
                }
                step += 1;
            }
        }
        baits.push(make_bait(
            layout,
            &t2,
            contig,
            start,
            end,
            bait_name(name, i, count),
        )?);
        if i == i32::MAX {
            break;
        }
        i += 1;
    }
    Ok(baits)
}

fn simple(layout: &Layout, target: &Interval, contig: &[u8]) -> Result<Vec<Bait>> {
    let size = layout.bait_size;
    let offset = layout.bait_offset;
    let last = target.end.min((contig.len() as i32).wrapping_sub(size));
    let count = 1i32.wrapping_add(
        (f64::from(last.wrapping_sub(target.start)) / f64::from(offset)).floor() as i32,
    );
    let name = target_name(target);
    let mut baits = Vec::new();
    let mut i = 0i32;
    let mut start = target.start;
    while start < last {
        i = i.wrapping_add(1);
        baits.push(make_bait(
            layout,
            target,
            contig,
            start,
            end_of(start, size),
            bait_name(name, i, count),
        )?);
        start = start.wrapping_add(offset);
    }
    Ok(baits)
}
