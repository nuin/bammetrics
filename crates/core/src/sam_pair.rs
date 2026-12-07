//! htsjdk 5.0.0 `SamPairUtil`: the mate fields of a pair (`setMateInfo`),
//! the insert size (`computeInsertSize`), the mate fields of a
//! supplementary record (`setMateInformationOnSupplementalAlignment`), the
//! pair orientation (`getPairOrientation`) and the proper-pair flag
//! (`setProperPairFlags`). `RevertOriginalBaseQualitiesAndAddMateCigar`,
//! `FixMateInformation` and `MergeBamAlignment` share them.

use crate::bam_raw::{RawRecord, TagValue};
use crate::cigar_util::{alignment_end, reference_length};
use crate::clean_sam::cigar_text;
use crate::error::{Error, Result};
use crate::record::Orientation;
use crate::sam_text::parse_cigar;

const PAIRED: u16 = 0x1;
const PROPER_PAIR: u16 = 0x2;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;

fn set_tag_int(record: &mut RawRecord, name: [u8; 2], value: Option<i64>) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    match value {
        Some(value) => tags.set(name, TagValue::Int(value)),
        None => tags.remove(name),
    }
    record.set_tags(&tags).map_err(Error::Record)
}

fn set_mate_cigar(record: &mut RawRecord, cigar: Option<Vec<u8>>) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    match cigar {
        Some(text) => tags.set(*b"MC", TagValue::String(text)),
        None => tags.remove(*b"MC"),
    }
    record.set_tags(&tags).map_err(Error::Record)
}

fn set_flag(record: &mut RawRecord, flag: u16, on: bool) {
    let flags = record.flags();
    record.set_flags(if on { flags | flag } else { flags & !flag });
}

/// The mate fields of `record` from `mate`: reference, start, strand, the
/// mate-unmapped flag as given.
fn mate_fields(record: &mut RawRecord, mate: &RawRecord, mate_unmapped: bool) {
    record.set_reference_ids(record.reference_id(), mate.reference_id());
    record.set_mate_alignment_start(mate.alignment_start());
    set_flag(record, MATE_REVERSE, mate.flags() & REVERSE != 0);
    set_flag(record, MATE_UNMAPPED, mate_unmapped);
}

/// `getCigarString`: `*` for no operator.
fn cigar_string(record: &RawRecord) -> Vec<u8> {
    cigar_text(&record.cigar().collect::<Vec<_>>())
}

/// `SamPairUtil.computeInsertSize`, in Java `int` arithmetic.
pub fn compute_insert_size(a: &RawRecord, b: &RawRecord) -> i32 {
    if a.flags() & UNMAPPED != 0 || b.flags() & UNMAPPED != 0 {
        return 0;
    }
    if a.reference_id() != b.reference_id() {
        return 0;
    }
    let five_prime = |r: &RawRecord| {
        if r.flags() & REVERSE != 0 {
            alignment_end(r)
        } else {
            r.alignment_start()
        }
    };
    let (first, second) = (five_prime(a), five_prime(b));
    let adjustment = if second >= first { 1 } else { -1 };
    second.wrapping_sub(first).wrapping_add(adjustment)
}

/// `SamPairUtil.setMateInfo(a, b, mate_cigar)`: without `mate_cigar` no
/// record keeps an `MC`.
pub fn set_mate_info(a: &mut RawRecord, b: &mut RawRecord, mate_cigar: bool) -> Result<()> {
    let a_unmapped = a.flags() & UNMAPPED != 0;
    let b_unmapped = b.flags() & UNMAPPED != 0;
    if !a_unmapped && !b_unmapped {
        mate_fields(a, b, false);
        set_tag_int(a, *b"MQ", Some(i64::from(b.mapping_quality())))?;
        mate_fields(b, a, false);
        set_tag_int(b, *b"MQ", Some(i64::from(a.mapping_quality())))?;
        let (a_cigar, b_cigar) = (cigar_string(a), cigar_string(b));
        set_mate_cigar(a, mate_cigar.then_some(b_cigar))?;
        set_mate_cigar(b, mate_cigar.then_some(a_cigar))?;
    } else if a_unmapped && b_unmapped {
        let (a_reverse, b_reverse) = (a.flags() & REVERSE != 0, b.flags() & REVERSE != 0);
        for (record, mate_reverse) in [(&mut *a, b_reverse), (&mut *b, a_reverse)] {
            record.set_reference_ids(-1, -1);
            record.set_alignment_start(0);
            record.set_mate_alignment_start(0);
            set_flag(record, MATE_REVERSE, mate_reverse);
            set_flag(record, MATE_UNMAPPED, true);
            set_tag_int(record, *b"MQ", None)?;
            set_mate_cigar(record, None)?;
            record.set_template_length(0);
        }
    } else {
        let (mapped, unmapped) = if a_unmapped {
            (&mut *b, &mut *a)
        } else {
            (&mut *a, &mut *b)
        };
        unmapped.set_reference_ids(mapped.reference_id(), unmapped.mate_reference_id());
        unmapped.set_alignment_start(mapped.alignment_start());
        mate_fields(mapped, unmapped, true);
        set_tag_int(mapped, *b"MQ", None)?;
        set_mate_cigar(mapped, None)?;
        mapped.set_template_length(0);
        mate_fields(unmapped, mapped, false);
        set_tag_int(unmapped, *b"MQ", Some(i64::from(mapped.mapping_quality())))?;
        set_mate_cigar(unmapped, mate_cigar.then(|| cigar_string(mapped)))?;
        unmapped.set_template_length(0);
    }
    let insert = compute_insert_size(a, b);
    a.set_template_length(insert);
    b.set_template_length(insert.wrapping_neg());
    Ok(())
}

/// `setMateInformationOnSupplementalAlignment(record, mate, mate_cigar)`.
pub fn set_mate_info_on_supplemental(
    record: &mut RawRecord,
    mate: &RawRecord,
    mate_cigar: bool,
) -> Result<()> {
    let mate_unmapped = mate.flags() & UNMAPPED != 0;
    mate_fields(record, mate, mate_unmapped);
    record.set_template_length(mate.template_length().wrapping_neg());
    set_mate_cigar(
        record,
        (mate_cigar && !mate_unmapped).then(|| cigar_string(mate)),
    )?;
    set_tag_int(record, *b"MQ", Some(i64::from(mate.mapping_quality())))
}

/// `SamPairUtil.getPairOrientation(record)` of a paired record whose mate
/// fields are set: `TANDEM` on one strand, else `FR` when the forward
/// read's 5' end is at or before the reverse read's 5' end. The mate's end
/// comes from `MC`, else from `TLEN`. An error for an unpaired or unmapped
/// record or one whose mate is on another reference, as htsjdk throws.
pub fn pair_orientation(record: &RawRecord) -> Result<Orientation> {
    let flags = record.flags();
    let name = String::from_utf8_lossy(record.name());
    if flags & UNMAPPED != 0 || flags & PAIRED == 0 || flags & MATE_UNMAPPED != 0 {
        return Err(Error::Metric(format!(
            "Invalid SAMRecord: {name}. This method only works for SAMRecords that are paired \
             reads with both reads aligned."
        )));
    }
    if record.reference_id() != record.mate_reference_id() {
        return Err(Error::Metric(format!(
            "Invalid SAMRecord: {name}. This method only works for SAMRecords that are paired \
             reads with both reads aligned to the same reference."
        )));
    }
    let reverse = flags & REVERSE != 0;
    if reverse == (flags & MATE_REVERSE != 0) {
        return Ok(Orientation::Tandem);
    }
    let positive = i64::from(if reverse {
        record.mate_alignment_start()
    } else {
        record.alignment_start()
    });
    let negative = if reverse {
        i64::from(alignment_end(record))
    } else {
        match record.tag(*b"MC").map_err(Error::Record)? {
            Some(TagValue::String(text)) => {
                let cigar = parse_cigar(&text).map_err(|e| {
                    Error::Metric(format!(
                        "record {name}: MC {}: {e}",
                        String::from_utf8_lossy(&text)
                    ))
                })?;
                i64::from(record.mate_alignment_start()) + i64::from(reference_length(&cigar)) - 1
            }
            _ => i64::from(record.alignment_start()) + i64::from(record.template_length()) - 1,
        }
    };
    Ok(if positive <= negative {
        Orientation::Fr
    } else {
        Orientation::Rf
    })
}

/// `SamPairUtil.isProperPair(first, second, orientations)`: both mapped
/// to one reference, the orientation of `first` among `orientations`.
fn is_proper_pair(
    first: &RawRecord,
    second: &RawRecord,
    orientations: &[Orientation],
) -> Result<bool> {
    if first.flags() & UNMAPPED != 0 || second.flags() & UNMAPPED != 0 {
        return Ok(false);
    }
    if first.reference_id() < 0 || first.reference_id() != second.reference_id() {
        return Ok(false);
    }
    Ok(orientations.contains(&pair_orientation(first)?))
}

/// `SamPairUtil.setProperPairFlags(rec1, rec2, orientations)`: the same
/// proper-pair flag on both records.
pub fn set_proper_pair_flags(
    rec1: &mut RawRecord,
    rec2: &mut RawRecord,
    orientations: &[Orientation],
) -> Result<()> {
    let proper = is_proper_pair(rec1, rec2, orientations)?;
    set_flag(rec1, PROPER_PAIR, proper);
    set_flag(rec2, PROPER_PAIR, proper);
    Ok(())
}

#[cfg(test)]
mod tests;
