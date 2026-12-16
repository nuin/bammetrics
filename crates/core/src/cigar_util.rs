//! htsjdk 5.0.0 `CigarUtil` and the CIGAR pieces of `SAMRecord` and
//! `SAMUtils` that `CleanSam`, `RevertOriginalBaseQualitiesAndAddMateCigar`
//! and `MergeBamAlignment` share: clipping the end of a read soft or hard,
//! clips added at either end, the clip of an alignment past the end of its
//! reference, hard clips made soft, and the read position of a reference
//! position. CIGARs are `(length, op)` with op the BAM code (`MIDNSHP=X`);
//! lengths are summed as Java `int`s.

use crate::bam_raw::{Fields, RawRecord, TagValue};
use crate::error::{Error, Result};

pub const MATCH: u8 = 0;
pub const INSERTION: u8 = 1;
pub const DELETION: u8 = 2;
pub const SOFT_CLIP: u8 = 4;
pub const HARD_CLIP: u8 = 5;

const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;

/// htsjdk `CigarOperator.consumesReadBases`: `M`, `I`, `S`, `=`, `X`.
pub fn consumes_read(op: u8) -> bool {
    matches!(op, 0 | 1 | 4 | 7 | 8)
}

/// htsjdk `CigarOperator.consumesReferenceBases`: `M`, `D`, `N`, `=`, `X`.
pub fn consumes_reference(op: u8) -> bool {
    matches!(op, 0 | 2 | 3 | 7 | 8)
}

/// A CIGAR length as a Java `int`.
pub fn int(len: u32) -> i32 {
    len as i32
}

/// `Cigar.getReadLength`, summed as a Java `int`.
pub fn read_length(cigar: &[(u32, u8)]) -> i32 {
    cigar
        .iter()
        .filter(|(_, op)| consumes_read(*op))
        .fold(0i32, |sum, (len, _)| sum.wrapping_add(int(*len)))
}

/// `Cigar.getReferenceLength`, summed as a Java `int`.
pub fn reference_length(cigar: &[(u32, u8)]) -> i32 {
    cigar
        .iter()
        .filter(|(_, op)| consumes_reference(*op))
        .fold(0i32, |sum, (len, _)| sum.wrapping_add(int(*len)))
}

/// `new CigarElement(length, op)`: a negative length is an error.
pub fn element(len: i32, op: u8) -> std::result::Result<(u32, u8), String> {
    u32::try_from(len).map(|len| (len, op)).map_err(|_| {
        format!(
            "Cigar element being constructed with negative length: {len} and operation: {}",
            op_name(op)
        )
    })
}

/// htsjdk `CigarOperator.name()`.
fn op_name(op: u8) -> &'static str {
    match op {
        0 => "M",
        1 => "I",
        2 => "D",
        3 => "N",
        4 => "S",
        5 => "H",
        6 => "P",
        7 => "EQ",
        _ => "X",
    }
}

/// htsjdk `TextCigarCodec.encode`: `*` for no operator.
pub fn cigar_text(cigar: &[(u32, u8)]) -> String {
    if cigar.is_empty() {
        return "*".to_owned();
    }
    let mut text = String::new();
    for &(len, op) in cigar {
        text.push_str(&len.to_string());
        text.push(char::from(b"MIDNSHP=X"[usize::from(op.min(8))]));
    }
    text
}

/// htsjdk 5.0.0 `CigarUtil.clipEndOfRead(clipFrom, elements, op)` with
/// `op` [`SOFT_CLIP`] or [`HARD_CLIP`]: the elements before the one
/// holding read position `clip_from` (1-based), then that element merged
/// with a clip of every base from there to the end.
pub fn clip_end_of_read(
    clip_from: i32,
    cigar: &[(u32, u8)],
    op: u8,
) -> std::result::Result<Vec<(u32, u8)>, String> {
    let clipped = read_length(cigar).wrapping_sub(clip_from).wrapping_add(1);
    let trailing_hard = match cigar.last() {
        Some(&(len, HARD_CLIP)) => int(len),
        Some(_) => 0,
        None => return Err("Index -1 out of bounds for length 0".to_owned()),
    };
    let mut out = Vec::with_capacity(cigar.len() + 2);
    let mut pos = 1i32;
    for &(len, old) in cigar {
        let bases = if consumes_read(old) { int(len) } else { 0 };
        let end = pos.wrapping_add(bases).wrapping_sub(1);
        if end < clip_from.wrapping_sub(1) {
            out.push((len, old));
        } else {
            let relative = clip_from.wrapping_sub(1).wrapping_sub(pos.wrapping_sub(1));
            merge_clip(&mut out, old, relative, clipped, op, trailing_hard)?;
            break;
        }
        pos = end.wrapping_add(1);
    }
    Ok(out)
}

/// htsjdk 5.0.0 `CigarUtil.softClipEndOfRead(clipFrom, elements)`.
pub fn soft_clip_end_of_read(
    clip_from: i32,
    cigar: &[(u32, u8)],
) -> std::result::Result<Vec<(u32, u8)>, String> {
    clip_end_of_read(clip_from, cigar, SOFT_CLIP)
}

/// htsjdk 5.0.0 `CigarUtil.mergeClippingCigarElement`.
fn merge_clip(
    out: &mut Vec<(u32, u8)>,
    old: u8,
    relative: i32,
    clipped: i32,
    op: u8,
    trailing_hard: i32,
) -> std::result::Result<(), String> {
    let hard = op == HARD_CLIP;
    let mut clip = if hard {
        clipped.wrapping_add(trailing_hard)
    } else {
        clipped
    };
    if consumes_read(old) {
        if (consumes_reference(old) || hard) && relative > 0 {
            out.push(element(relative, old)?);
        }
        if !(consumes_reference(old) || hard) || old == op {
            clip = clipped.wrapping_add(relative);
        }
    } else if relative != 0 {
        return Err(format!(
            "Unexpected non-0 relativeClippedPosition {relative}"
        ));
    }
    out.push(element(clip, op)?);
    if !hard && trailing_hard > 0 {
        out.push(element(trailing_hard, HARD_CLIP)?);
    }
    Ok(())
}

/// `createNewCigarIfMapsOffEndOfReference` for a mapped alignment ending at
/// `end` on a reference of `reference_length` bases: the clipped CIGAR, or
/// `None` when nothing hangs off.
pub fn clip_off_end(
    reference_length: i32,
    end: i32,
    read_length: i32,
    cigar: &[(u32, u8)],
) -> std::result::Result<Option<Vec<(u32, u8)>>, String> {
    let overhang = end.wrapping_sub(reference_length);
    if overhang <= 0 {
        return Ok(None);
    }
    let mut clip_from = read_length.wrapping_sub(overhang).wrapping_add(1);
    match cigar.last() {
        Some(&(len, SOFT_CLIP)) => clip_from = clip_from.wrapping_sub(int(len)),
        Some(_) => {}
        None => return Err("Index -1 out of bounds for length 0".to_owned()),
    }
    soft_clip_end_of_read(clip_from, cigar).map(Some)
}

/// `CigarUtil.addSoftClippedBasesToEndsOfCigar(cigar, negative,
/// threePrime, fivePrime)`: in read order, `three_prime` bases of `S` added
/// at the 3' end (merged with a last `S`), `five_prime` at the 5' end
/// (merged with a first `S` or `H`, the sum written as `S`). A count of 0
/// or less adds nothing.
pub fn add_soft_clipped_bases_to_ends(
    cigar: &[(u32, u8)],
    negative: bool,
    three_prime: i32,
    five_prime: i32,
) -> Vec<(u32, u8)> {
    let mut out = cigar.to_vec();
    if negative {
        out.reverse();
    }
    if three_prime > 0 {
        let mut bases = three_prime;
        if let Some(&(len, SOFT_CLIP)) = out.last() {
            bases = bases.wrapping_add(int(len));
            out.pop();
        }
        out.push((bases as u32, SOFT_CLIP));
    }
    if five_prime > 0 {
        let mut bases = five_prime;
        if let Some(&(len, SOFT_CLIP | HARD_CLIP)) = out.first() {
            bases = bases.wrapping_add(int(len));
            out.remove(0);
        }
        out.insert(0, (bases as u32, SOFT_CLIP));
    }
    if negative {
        out.reverse();
    }
    out
}

/// `SAMUtils.cigarMapsNoBasesToRef`: no element consumes both read and
/// reference bases (`M`, `=`, `X`).
pub fn cigar_maps_no_bases_to_ref(cigar: impl IntoIterator<Item = (u32, u8)>) -> bool {
    !cigar.into_iter().any(|(_, op)| matches!(op, 0 | 7 | 8))
}

/// `SAMUtils.getUnclippedStart`: the start less every leading `S` and `H`.
pub fn unclipped_start(start: i32, cigar: &[(u32, u8)]) -> i32 {
    let mut out = start;
    for &(len, op) in cigar {
        if !matches!(op, SOFT_CLIP | HARD_CLIP) {
            break;
        }
        out = out.wrapping_sub(int(len));
    }
    out
}

/// `SAMUtils.getUnclippedEnd`: the end plus every trailing `S` and `H`.
pub fn unclipped_end(end: i32, cigar: &[(u32, u8)]) -> i32 {
    let mut out = end;
    for &(len, op) in cigar.iter().rev() {
        if !matches!(op, SOFT_CLIP | HARD_CLIP) {
            break;
        }
        out = out.wrapping_add(int(len));
    }
    out
}

/// htsjdk `getAlignmentEnd`: the last reference base, 0 when unmapped.
pub fn alignment_end(record: &RawRecord) -> i32 {
    if record.flags() & UNMAPPED != 0 {
        return 0;
    }
    record
        .alignment_start()
        .wrapping_add(record.reference_length())
        .wrapping_sub(1)
}

/// `SAMRecord.getReadPositionAtReferencePosition(rec, pos,
/// returnLastBaseIfDeleted)` for an alignment of `cigar` at `start`: the
/// 1-based read position of reference position `pos`, 0 for none; inside a
/// deletion the last read base before it when `last_if_deleted`.
pub fn read_position_at_reference_position(
    cigar: &[(u32, u8)],
    start: i32,
    pos: i32,
    last_if_deleted: bool,
) -> i32 {
    if pos <= 0 {
        return 0;
    }
    let (mut read, mut reference) = (1i32, start);
    let mut last = 0;
    for &(len, op) in cigar {
        let len = int(len);
        match op {
            0 | 7 | 8 => {
                let end = reference.wrapping_add(len).wrapping_sub(1);
                if end >= pos {
                    if pos < reference {
                        return if last_if_deleted { last } else { 0 };
                    }
                    return pos.wrapping_sub(reference).wrapping_add(read);
                }
                last = read.wrapping_add(len).wrapping_sub(1);
                read = read.wrapping_add(len);
                reference = reference.wrapping_add(len);
            }
            1 | 4 => read = read.wrapping_add(len),
            2 | 3 => reference = reference.wrapping_add(len),
            _ => {}
        }
    }
    0
}

/// An error naming `record`.
pub fn failure(record: &RawRecord, what: &str) -> Error {
    Error::Metric(format!(
        "record {}: {what}",
        String::from_utf8_lossy(record.name())
    ))
}

/// Whether a record holds base qualities (htsjdk's `NULL_QUALS` is a
/// first byte of `0xFF`).
pub fn has_qualities(record: &RawRecord) -> bool {
    record.qualities().first().is_some_and(|&q| q != 0xFF)
}

/// `record` rebuilt with new bases and qualities (`None` for none), every
/// other field kept.
pub fn with_bases(record: &RawRecord, bases: &[u8], qualities: Option<&[u8]>) -> Result<RawRecord> {
    let cigar: Vec<(u32, u8)> = record.cigar().collect();
    let tags = record.tags().map_err(Error::Record)?;
    RawRecord::from_fields(&Fields {
        name: record.name(),
        flags: record.flags(),
        reference_id: record.reference_id(),
        alignment_start: record.alignment_start(),
        mapping_quality: record.mapping_quality(),
        cigar: &cigar,
        mate_reference_id: record.mate_reference_id(),
        mate_alignment_start: record.mate_alignment_start(),
        template_length: record.template_length(),
        bases,
        qualities,
        tags: &tags,
    })
    .map_err(Error::Record)
}

/// `MultiHitAlignedReadIterator.replaceHardWithSoftClips`: a leading or
/// trailing `H` becomes `S`, the bases padded with `N` and the qualities
/// with 2 at that end. Only the CIGAR and the read length of the aligned
/// record reach the output; the bases come from the unmapped read.
pub fn replace_hard_with_soft_clips(record: &mut RawRecord) -> Result<()> {
    if record.flags() & UNMAPPED != 0 {
        return Ok(());
    }
    let mut cigar: Vec<(u32, u8)> = record.cigar().collect();
    let Some(&(first_len, first_op)) = cigar.first() else {
        return Ok(());
    };
    let start = if first_op == HARD_CLIP { first_len } else { 0 };
    let end = match cigar.last() {
        Some(&(len, HARD_CLIP)) if cigar.len() > 1 => len,
        _ => 0,
    };
    if start + end == 0 {
        return Ok(());
    }
    let old_bases = record.bases();
    let old_quals = record.qualities();
    let length = old_bases.len() + (start + end) as usize;
    let mut bases = vec![b'N'; length];
    bases[start as usize..start as usize + old_bases.len()].copy_from_slice(&old_bases);
    let mut quals = vec![2u8; length];
    if has_qualities(record) {
        quals[start as usize..start as usize + old_quals.len()].copy_from_slice(old_quals);
    }
    if start > 0 {
        cigar[0] = (start, SOFT_CLIP);
    }
    if end > 0 {
        let last = cigar.len() - 1;
        cigar[last] = (end, SOFT_CLIP);
    }
    let mut rebuilt = with_bases(record, &bases, Some(&quals))?;
    rebuilt.set_cigar(&cigar).map_err(Error::Record)?;
    *record = rebuilt;
    Ok(())
}

/// `CigarUtil.isValidCigar`: a CIGAR with elements, valid as
/// `Cigar.isValid` judges it (warnings count), whose read length is the
/// record's.
fn is_valid_cigar(record: &RawRecord, cigar: &[(u32, u8)]) -> bool {
    !cigar.is_empty()
        && !crate::validate_sam::rules::cigar::has_error(
            &crate::validate_sam::rules::cigar::elements(cigar),
        )
        && usize::try_from(read_length(cigar)).ok() == Some(record.sequence_length())
}

/// Remove `NM`, `MD` and `UQ`.
fn remove_nm_md_uq(record: &mut RawRecord) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    let before = tags.clone();
    for tag in [*b"NM", *b"MD", *b"UQ"] {
        tags.remove(tag);
    }
    if tags != before {
        record.set_tags(&tags).map_err(Error::Record)?;
    }
    Ok(())
}

/// htsjdk 5.0.0 `CigarUtil.clip3PrimeEndOfRead(rec, clipFrom, op)`: the
/// read clipped from read position `clip_from` (1-based, sequencing order)
/// to its 3' end, soft or `hard`. A reverse-strand record's start moves by
/// the reference bases lost; a changed reference length removes `NM`,
/// `MD` and `UQ`; a hard clip removes the bases and qualities; a CIGAR
/// left with no aligned base makes the record unmapped in place. A CIGAR
/// htsjdk judges invalid is left as it is.
pub fn clip_3prime_end_of_read(record: &mut RawRecord, clip_from: i32, hard: bool) -> Result<()> {
    let op = if hard { HARD_CLIP } else { SOFT_CLIP };
    let cigar: Vec<(u32, u8)> = record.cigar().collect();
    if !is_valid_cigar(record, &cigar) {
        return Ok(());
    }
    let negative = record.flags() & REVERSE != 0;
    let original_read_length = record.sequence_length();
    let old_reference = reference_length(&cigar);
    let mut elements = cigar.clone();
    if negative {
        elements.reverse();
    }
    let mut clipped =
        clip_end_of_read(clip_from, &elements, op).map_err(|e| failure(record, &e))?;
    if negative {
        clipped.reverse();
    }
    let new_reference = reference_length(&clipped);
    if negative {
        let change = old_reference.wrapping_sub(new_reference);
        if change > 0 {
            record.set_alignment_start(record.alignment_start().wrapping_add(change));
        } else if change < 0 {
            return Err(failure(
                record,
                &format!(
                    "The clipped length {new_reference} is longer than the old unclipped length \
                     {old_reference}"
                ),
            ));
        }
    }
    record.set_cigar(&clipped).map_err(Error::Record)?;
    if hard {
        if !has_qualities(record) {
            return Err(failure(
                record,
                &format!(
                    "length of baseQualities array (0) does not match length expected based on \
                     cigar ({})",
                    cigar_text(&cigar)
                ),
            ));
        }
        let bases = record.bases();
        let quals = record.qualities().to_vec();
        let keep = if negative {
            original_read_length
                .checked_sub(usize::try_from(clip_from - 1).unwrap_or(usize::MAX))
                .map(|from| from..original_read_length)
        } else {
            usize::try_from(clip_from - 1)
                .ok()
                .filter(|&end| end <= original_read_length)
                .map(|end| 0..end)
        };
        let Some(keep) = keep else {
            return Err(failure(
                record,
                &format!("a hard clip from {clip_from} outside a read of {original_read_length}"),
            ));
        };
        *record = with_bases(record, &bases[keep.clone()], Some(&quals[keep]))?;
    }
    if new_reference != old_reference {
        remove_nm_md_uq(record)?;
    }
    if cigar_maps_no_bases_to_ref(clipped.iter().copied()) {
        record.set_flags(record.flags() | UNMAPPED);
        record.set_cigar(&[]).map_err(Error::Record)?;
        record.set_reference_ids(-1, record.mate_reference_id());
        record.set_alignment_start(0);
        record.set_mapping_quality(0);
        record.set_template_length(0);
    } else if !is_valid_cigar(record, &clipped) {
        return Err(failure(
            record,
            &format!(
                "Invalid new Cigar: {} ({})",
                cigar_text(&clipped),
                cigar_text(&elements)
            ),
        ));
    }
    Ok(())
}

/// `setAttribute(tag, value)`, `None` removing it.
pub fn set_tag(record: &mut RawRecord, tag: [u8; 2], value: Option<TagValue>) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    match value {
        Some(value) => tags.set(tag, value),
        None if tags.get(tag).is_none() => return Ok(()),
        None => tags.remove(tag),
    }
    record.set_tags(&tags).map_err(Error::Record)
}

#[cfg(test)]
mod tests;
