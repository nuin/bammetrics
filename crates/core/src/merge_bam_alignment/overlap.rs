//! `AbstractAlignmentMerger.clipForOverlappingReads`: the two reads of a
//! pair mapped on opposite strands over one stretch of reference, each
//! soft-clipped at its 3' end where it runs past its mate's 5' end, then
//! with `HARD_CLIP_OVERLAPPING_READS` hard-clipped where its unclipped end
//! runs past its mate's unclipped start. Hard-clipped bases and qualities
//! go to `XB` and `XQ` in sequencing order.

use super::hits::{REVERSE, UNMAPPED};
use crate::bam_raw::{RawRecord, TagValue};
use crate::cigar_util::{
    MATCH, SOFT_CLIP, alignment_end, clip_3prime_end_of_read, failure, has_qualities,
    read_position_at_reference_position, unclipped_end, unclipped_start,
};
use crate::error::{Error, Result};
use crate::sequence::complement;

/// `Locatable.overlaps`: one reference, the two intervals sharing a base
/// (`CoordMath.overlaps`).
fn overlaps(a: &RawRecord, b: &RawRecord) -> bool {
    if a.reference_id() != b.reference_id() {
        return false;
    }
    let (start, end) = (a.alignment_start(), alignment_end(a));
    let (start2, end2) = (b.alignment_start(), alignment_end(b));
    (start2 >= start && start2 <= end)
        || (end2 >= start && end2 <= end)
        || (start >= start2 && end <= end2)
}

/// Clip the reads of a pair where they overlap; `hard` adds the hard clip.
pub fn clip_for_overlapping_reads(
    read1: &mut RawRecord,
    read2: &mut RawRecord,
    hard: bool,
) -> Result<()> {
    let mapped = read1.flags() & UNMAPPED == 0 && read2.flags() & UNMAPPED == 0;
    let reverse1 = read1.flags() & REVERSE != 0;
    if !mapped || reverse1 == (read2.flags() & REVERSE != 0) || !overlaps(read1, read2) {
        return Ok(());
    }
    let (pos, neg) = if reverse1 {
        (read2, read1)
    } else {
        (read1, read2)
    };
    clip_ends(pos, neg, false, false)?;
    if hard {
        clip_ends(pos, neg, true, true)?;
    }
    Ok(())
}

/// `clip3primeEndsTo5primeEnds(pos, neg, hard, unclipped)`.
fn clip_ends(pos: &mut RawRecord, neg: &mut RawRecord, hard: bool, unclipped: bool) -> Result<()> {
    let neg_cigar: Vec<(u32, u8)> = neg.cigar().collect();
    let pos_cigar: Vec<(u32, u8)> = pos.cigar().collect();
    let neg_end = if unclipped {
        unclipped_end(alignment_end(neg), &neg_cigar)
    } else {
        alignment_end(neg)
    };
    let pos_start = if unclipped {
        unclipped_start(pos.alignment_start(), &pos_cigar)
    } else {
        pos.alignment_start()
    };
    let last_kept = position_ignoring_soft_clips(pos, neg_end);
    let length = i32::try_from(pos.sequence_length()).unwrap_or(i32::MAX);
    if last_kept > 0 && last_kept < length {
        clip(pos, last_kept + 1, hard)?;
    }
    let first_clipped = position_ignoring_soft_clips(neg, pos_start.wrapping_sub(1));
    let from = if first_clipped > 0 {
        i32::try_from(neg.sequence_length())
            .unwrap_or(i32::MAX)
            .wrapping_add(1)
            .wrapping_sub(first_clipped)
    } else {
        0
    };
    if from > 0 {
        clip(neg, from, hard)?;
    }
    Ok(())
}

/// `getReadPositionAtReferencePositionIgnoreSoftClips`: every `S` read as
/// `M`, the query moved by the `S` bases before the first element that is
/// no clip.
pub(crate) fn position_ignoring_soft_clips(record: &RawRecord, pos: i32) -> i32 {
    let mut shift = 0i32;
    let mut found = false;
    let cigar: Vec<(u32, u8)> = record
        .cigar()
        .map(|(len, op)| {
            if op == SOFT_CLIP {
                if !found {
                    shift = shift.wrapping_add(len as i32);
                }
                (len, MATCH)
            } else {
                if op != 5 {
                    found = true;
                }
                (len, op)
            }
        })
        .collect();
    read_position_at_reference_position(
        &cigar,
        record.alignment_start(),
        pos.wrapping_add(shift),
        true,
    )
}

/// `clip3PrimeEndOfRead(rec, clipFrom, hard)` of the merger.
fn clip(record: &mut RawRecord, from: i32, hard: bool) -> Result<()> {
    if hard {
        move_clipped_bases_to_tag(record, from)?;
    }
    clip_3prime_end_of_read(record, from, hard)
}

/// `moveClippedBasesToTag`: the bases and qualities a hard clip from
/// `from` removes, in sequencing order, as `XB` and `XQ`.
fn move_clipped_bases_to_tag(record: &mut RawRecord, from: i32) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    if tags.get(*b"XB").is_some() || tags.get(*b"XQ").is_some() {
        return Err(Error::Metric(format!(
            "Record {} already contains tags for restoring hard-clipped bases.  This operation \
             will permanently erase information if it proceeds.",
            String::from_utf8_lossy(record.name())
        )));
    }
    let bases = record.bases();
    let length = bases.len();
    let negative = record.flags() & REVERSE != 0;
    let (begin, end) = if negative {
        (0i64, length as i64 - i64::from(from) + 1)
    } else {
        (i64::from(from) - 1, length as i64)
    };
    let quals = has_qualities(record).then(|| record.qualities().to_vec());
    let range = usize::try_from(begin)
        .ok()
        .zip(usize::try_from(end).ok())
        .filter(|(b, e)| b <= e && *e <= length && quals.is_some());
    let Some((begin, end)) = range else {
        return Err(failure(
            record,
            &format!("the hard clip from {from} lies outside the read of {length} bases"),
        ));
    };
    let quals = quals.unwrap_or_default();
    let mut clipped_bases = bases[begin..end].to_vec();
    let mut clipped_quals = Vec::with_capacity(end - begin);
    for &q in &quals[begin..end] {
        if q > 93 {
            return Err(failure(record, &format!("Cannot encode phred score: {q}")));
        }
        clipped_quals.push(q + 33);
    }
    if negative {
        clipped_bases = clipped_bases.iter().rev().map(|&b| complement(b)).collect();
        clipped_quals.reverse();
    }
    tags.set(*b"XB", TagValue::String(clipped_bases));
    tags.set(*b"XQ", TagValue::String(clipped_quals));
    record.set_tags(&tags).map_err(Error::Record)
}
