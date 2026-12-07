//! `UNMAP_CONTAMINANT_READS`: a template whose earliest primary hit is
//! clipped on both sides around too few aligned bases
//! (`OverclippedReadFilter`) is a contaminant, and each of its records is
//! unmapped as `UNMAPPED_READ_STRATEGY` says.

use super::hits::{HitsForInsert, UNMAPPED};
use super::options::UnmappingStrategy;
use crate::bam_raw::{RawRecord, TagValue};
use crate::cigar_util::{SOFT_CLIP, cigar_text, consumes_read};
use crate::error::{Error, Result};

/// The sentence `CO` gets.
const COMMENT: &[u8] = b"Cross-species contamination";

/// `OverclippedReadFilter(threshold, false).filterOut(record)`: fewer than
/// `threshold` read bases outside `S`, and at least two runs of `S`.
pub fn overclipped(cigar: &[(u32, u8)], threshold: i32) -> bool {
    let mut aligned = 0i32;
    let mut soft_blocks = 0;
    let mut last = None;
    for &(len, op) in cigar {
        if op == SOFT_CLIP {
            if last != Some(SOFT_CLIP) {
                soft_blocks += 1;
            }
        } else if consumes_read(op) {
            aligned = aligned.wrapping_add(len as i32);
        }
        last = Some(op);
    }
    aligned < threshold && soft_blocks >= 2
}

/// `SamAlignmentMerger.isContaminant`: the earliest primary hit, either end
/// overclipped.
pub fn is_contaminant(hits: &HitsForInsert, threshold: i32) -> bool {
    let Some(at) = hits.index_of_earliest_primary() else {
        return false;
    };
    [hits.first_of_pair(at), hits.second_of_pair(at)]
        .into_iter()
        .flatten()
        .any(|record| overclipped(&record.cigar().collect::<Vec<_>>(), threshold))
}

/// `encodeMappingInformation`: `contig,start,cigar,mapq,NM;` of the
/// alignment, `NM` empty when it has none.
fn mapping_information(aligned: &RawRecord, names: &[Vec<u8>]) -> Result<Vec<u8>> {
    let contig = usize::try_from(aligned.reference_id())
        .ok()
        .and_then(|at| names.get(at))
        .map_or_else(|| b"null".to_vec(), Clone::clone);
    let nm = match aligned.tag(*b"NM").map_err(Error::Record)? {
        Some(TagValue::Int(value)) => value.to_string(),
        _ => String::new(),
    };
    let mut text = contig;
    text.extend_from_slice(
        format!(
            ",{},{},{},{};",
            aligned.alignment_start(),
            cigar_text(&aligned.cigar().collect::<Vec<_>>()),
            aligned.mapping_quality(),
            nm
        )
        .as_bytes(),
    );
    Ok(text)
}

/// The contaminant block of `transferAlignmentInfoToFragment` on `rec`,
/// whose alignment was `aligned` (names: the aligned header's).
pub fn unmap(
    rec: &mut RawRecord,
    aligned: &RawRecord,
    strategy: UnmappingStrategy,
    names: &[Vec<u8>],
) -> Result<()> {
    let mut tags = rec.tags().map_err(Error::Record)?;
    if matches!(
        strategy,
        UnmappingStrategy::CopyToTag | UnmappingStrategy::MoveToTag
    ) {
        tags.set(
            *b"OA",
            TagValue::String(mapping_information(aligned, names)?),
        );
    }
    if strategy == UnmappingStrategy::MoveToTag {
        rec.set_reference_ids(-1, rec.mate_reference_id());
        rec.set_alignment_start(0);
        tags.remove(*b"NM");
    }
    rec.set_flags(rec.flags() | UNMAPPED);
    if strategy != UnmappingStrategy::DoNotChangeInvalid {
        rec.set_mapping_quality(0);
        rec.set_cigar(&[]).map_err(Error::Record)?;
    }
    let comment = match tags.get(*b"CO") {
        Some(TagValue::String(old)) => {
            let mut text = old.clone();
            text.extend_from_slice(b" | ");
            text.extend_from_slice(COMMENT);
            text
        }
        _ => COMMENT.to_vec(),
    };
    tags.set(*b"CO", TagValue::String(comment));
    rec.set_tags(&tags).map_err(Error::Record)
}
