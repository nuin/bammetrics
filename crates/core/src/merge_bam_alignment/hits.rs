//! `HitsForInsert`: the aligned records of one read name, the hits of
//! each end lined up by index, and the supplementary records apart.

use crate::bam_raw::{Fields, RawRecord, TagValue};
use crate::error::{Error, Result};
use crate::sam_order::hit_index;

pub(crate) const PAIRED: u16 = 0x1;
pub(crate) const UNMAPPED: u16 = 0x4;
pub(crate) const REVERSE: u16 = 0x10;
pub(crate) const FIRST: u16 = 0x40;
pub(crate) const SECOND: u16 = 0x80;
pub(crate) const SECONDARY: u16 = 0x100;
pub(crate) const SUPPLEMENTARY: u16 = 0x800;

/// `isSecondaryOrSupplementary`.
pub(crate) fn secondary_or_supplementary(record: &RawRecord) -> bool {
    record.flags() & (SECONDARY | SUPPLEMENTARY) != 0
}

/// The aligned records of one read name. A `None` entry is a hit with no
/// alignment for that end.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HitsForInsert {
    /// Hits of read 1, or of the fragment.
    pub first: Vec<Option<RawRecord>>,
    pub second: Vec<Option<RawRecord>>,
    pub supplemental_first: Vec<RawRecord>,
    pub supplemental_second: Vec<RawRecord>,
}

/// Whether a list of hits holds no primary, one, or more.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Primaries {
    None,
    One,
    MoreThanOne,
}

impl HitsForInsert {
    /// `numHits`: one hit per index, a pair counted once.
    pub fn num_hits(&self) -> usize {
        self.first.len().max(self.second.len())
    }

    pub fn has_supplemental_hits(&self) -> bool {
        !(self.supplemental_first.is_empty() && self.supplemental_second.is_empty())
    }

    /// `getFirstOfPair(i)`: `None` past the list or for a missing end.
    pub fn first_of_pair(&self, i: usize) -> Option<&RawRecord> {
        self.first.get(i).and_then(Option::as_ref)
    }

    pub fn second_of_pair(&self, i: usize) -> Option<&RawRecord> {
        self.second.get(i).and_then(Option::as_ref)
    }

    /// `getRepresentativeRead`: the first record of read 1, else of read 2.
    pub fn representative(&self) -> Option<&RawRecord> {
        self.first.iter().chain(&self.second).flatten().next()
    }

    /// `getIndexOfEarliestPrimary`: the first index where either end is
    /// neither secondary nor supplementary.
    pub fn index_of_earliest_primary(&self) -> Option<usize> {
        (0..self.num_hits()).find(|&i| {
            [self.first_of_pair(i), self.second_of_pair(i)]
                .into_iter()
                .flatten()
                .any(|r| !secondary_or_supplementary(r))
        })
    }

    /// `setPrimaryAlignment(i)`: 0x100 cleared on both ends of hit `i` and
    /// set on every other hit.
    pub fn set_primary(&mut self, primary: usize) {
        for list in [&mut self.first, &mut self.second] {
            for (i, record) in list.iter_mut().enumerate() {
                if let Some(record) = record {
                    set_secondary(record, i != primary);
                }
            }
        }
    }

    /// `tallyPrimaryAlignments(firstEnd)`.
    pub(crate) fn tally_primaries(&self, first_end: bool) -> Primaries {
        let list = if first_end { &self.first } else { &self.second };
        let mut seen = false;
        for record in list.iter().flatten() {
            if !secondary_or_supplementary(record) {
                if seen {
                    return Primaries::MoreThanOne;
                }
                seen = true;
            }
        }
        if seen {
            Primaries::One
        } else {
            Primaries::None
        }
    }

    /// `coordinateByHitIndex`: each end sorted by `HI` (stable, records
    /// without one last), `None` put in so the hits of one `HI` share an
    /// index, then the hits with both ends numbered `HI:i:<index>` and the
    /// others left without `HI`.
    pub(crate) fn coordinate_by_hit_index(&mut self) -> Result<()> {
        sort_by_hit_index(&mut self.first)?;
        sort_by_hit_index(&mut self.second)?;
        let mut i = 0;
        while i < self.first.len().min(self.second.len()) {
            let left = self.first[i].as_ref().map(hit_index).transpose()?.flatten();
            let right = self.second[i]
                .as_ref()
                .map(hit_index)
                .transpose()?
                .flatten();
            match (left, right) {
                (Some(l), Some(r)) if l < r => self.second.insert(i, None),
                (Some(l), Some(r)) if r < l => self.first.insert(i, None),
                (Some(_), Some(_)) | (Some(_), None) => {}
                (None, Some(_)) => self.first.insert(i, None),
                (None, None) => self.second.insert(i, None),
            }
            i += 1;
        }
        for i in 0..self.num_hits() {
            let both = self.first_of_pair(i).is_some() && self.second_of_pair(i).is_some();
            for list in [&mut self.first, &mut self.second] {
                if let Some(Some(record)) = list.get_mut(i) {
                    let value = both.then_some(TagValue::Int(i as i64));
                    set_tag(record, *b"HI", value)?;
                }
            }
        }
        Ok(())
    }
}

/// `Collections.sort` with `HitIndexComparator`: stable, a record without
/// `HI` after any with one. The lists hold no `None` here.
fn sort_by_hit_index(list: &mut [Option<RawRecord>]) -> Result<()> {
    let mut keyed = Vec::with_capacity(list.len());
    for record in list.iter_mut() {
        let hit = record.as_ref().map(hit_index).transpose()?.flatten();
        keyed.push((hit, record.take()));
    }
    keyed.sort_by(|(a, _), (b, _)| match (a, b) {
        (None, None) => std::cmp::Ordering::Equal,
        (None, Some(_)) => std::cmp::Ordering::Greater,
        (Some(_), None) => std::cmp::Ordering::Less,
        (Some(x), Some(y)) => x.cmp(y),
    });
    for (slot, (_, record)) in list.iter_mut().zip(keyed) {
        *slot = record;
    }
    Ok(())
}

/// `setNotPrimaryAlignmentFlag`.
pub(crate) fn set_secondary(record: &mut RawRecord, secondary: bool) {
    let flags = record.flags() & !SECONDARY;
    record.set_flags(if secondary { flags | SECONDARY } else { flags });
}

/// `setAttribute(tag, value)`, `None` removing it.
pub(crate) fn set_tag(record: &mut RawRecord, tag: [u8; 2], value: Option<TagValue>) -> Result<()> {
    let mut tags = record.tags().map_err(Error::Record)?;
    match value {
        Some(value) => tags.set(tag, value),
        None if tags.get(tag).is_none() => return Ok(()),
        None => tags.remove(tag),
    }
    record.set_tags(&tags).map_err(Error::Record)
}

/// `MultiHitAlignedReadIterator.replaceHardWithSoftClips`: a leading or
/// trailing `H` becomes `S`, the bases padded with `N` and the qualities
/// with 2 at that end. Only the CIGAR and the read length of the aligned
/// record reach the output; the bases come from the unmapped read.
pub(crate) fn replace_hard_with_soft_clips(record: &mut RawRecord) -> Result<()> {
    if record.flags() & UNMAPPED != 0 {
        return Ok(());
    }
    let mut cigar: Vec<(u32, u8)> = record.cigar().collect();
    let Some(&(first_len, first_op)) = cigar.first() else {
        return Ok(());
    };
    const H: u8 = 5;
    const S: u8 = 4;
    let start = if first_op == H { first_len } else { 0 };
    let end = match cigar.last() {
        Some(&(len, H)) if cigar.len() > 1 => len,
        _ => 0,
    };
    if start + end == 0 {
        return Ok(());
    }
    let old_bases = record.bases();
    let old_quals = record.qualities();
    let has_quals = old_quals.first().is_some_and(|q| *q != 0xFF);
    let length = old_bases.len() + (start + end) as usize;
    let mut bases = vec![b'N'; length];
    bases[start as usize..start as usize + old_bases.len()].copy_from_slice(&old_bases);
    let mut quals = vec![2u8; length];
    if has_quals {
        quals[start as usize..start as usize + old_quals.len()].copy_from_slice(old_quals);
    }
    if start > 0 {
        cigar[0] = (start, S);
    }
    if end > 0 {
        let last = cigar.len() - 1;
        cigar[last] = (end, S);
    }
    let tags = record.tags().map_err(Error::Record)?;
    let rebuilt = RawRecord::from_fields(&Fields {
        name: record.name(),
        flags: record.flags(),
        reference_id: record.reference_id(),
        alignment_start: record.alignment_start(),
        mapping_quality: record.mapping_quality(),
        cigar: &cigar,
        mate_reference_id: record.mate_reference_id(),
        mate_alignment_start: record.mate_alignment_start(),
        template_length: record.template_length(),
        bases: &bases,
        qualities: Some(&quals),
        tags: &tags,
    })
    .map_err(Error::Record)?;
    *record = rebuilt;
    Ok(())
}

/// `SAMUtils.cigarMapsNoBasesToRef`: no element consumes both read and
/// reference bases (`M`, `=`, `X`).
pub(crate) fn cigar_maps_no_bases_to_ref(cigar: impl IntoIterator<Item = (u32, u8)>) -> bool {
    !cigar.into_iter().any(|(_, op)| matches!(op, 0 | 7 | 8))
}
