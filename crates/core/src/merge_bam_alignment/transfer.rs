//! What one merged record takes from its alignment, as Picard 3.5.0's
//! `AbstractAlignmentMerger` gives it: `setValuesFromAlignment` (the
//! aligner's tags that are not reserved, the alignment fields, the reverse
//! complement on the reverse strand), `updateCigarForTrimmedOrClippedBases`
//! (the clip past the end of the reference, the trimmed and unwritten
//! bases as soft clips, the adapter clip from `XT`), the unmapping of a
//! record left with no aligned base or starting past its reference, the
//! contaminant block, then for a pair the overlap clip, the mate fields
//! and the proper-pair flag. On coordinate output each mapped record gets
//! `NM`, `MD` and `UQ` from the reference just before it is written.

use std::collections::HashMap;

use noodles::sam;

use super::Transfer;
use super::contaminant;
use super::hits::{HitsForInsert, PAIRED, REVERSE, SECONDARY, SUPPLEMENTARY, UNMAPPED};
use super::options::Options;
use super::overlap;
use crate::bam_raw::{RawRecord, TagValue};
use crate::cigar_util::{
    add_soft_clipped_bases_to_ends, alignment_end, cigar_maps_no_bases_to_ref,
    clip_3prime_end_of_read, clip_off_end, failure, has_qualities, read_length, reference_length,
    with_bases,
};
use crate::error::{Error, Result};
use crate::header_merge::SortOrder;
use crate::reference::Reference;
use crate::revert_sam::edit::{reverse_complement_tag, reverse_tag};
use crate::sam_pair::{set_mate_info, set_mate_info_on_supplemental, set_proper_pair_flags};
use crate::sam_text::parse_cigar;
use crate::sequence::complement;
use crate::set_nm_md_and_uq_tags::{bisulfite_nm, md_and_nm, sum_qualities_of_mismatches};

const PROPER_PAIR: u16 = 0x2;
const MATE_UNMAPPED: u16 = 0x8;
const FIRST: u16 = 0x40;
const DUPLICATE: u16 = 0x400;

/// htsjdk's `SAMRecord.TAGS_TO_REVERSE_COMPLEMENT` and `TAGS_TO_REVERSE`,
/// the sets `makeReadUnmapped` uses whatever the options say.
const DEFAULT_REVERSE_COMPLEMENT: [[u8; 2]; 2] = [*b"E2", *b"SQ"];
const DEFAULT_REVERSE: [[u8; 2]; 2] = [*b"OQ", *b"U2"];

fn set_flag(record: &mut RawRecord, flag: u16, on: bool) {
    let flags = record.flags() & !flag;
    record.set_flags(if on { flags | flag } else { flags });
}

fn tag_name(text: &str) -> Option<[u8; 2]> {
    <[u8; 2]>::try_from(text.as_bytes()).ok()
}

/// `SAMRecord.reverseComplement(revcomp, reverse, inplace)`: the bases
/// reverse complemented, the qualities reversed, each tag of `revcomp`
/// then each of `reverse` in turn.
fn reverse_complement(
    record: &mut RawRecord,
    revcomp: &[[u8; 2]],
    reverse: &[[u8; 2]],
) -> Result<()> {
    let bases: Vec<u8> = record
        .bases()
        .iter()
        .rev()
        .map(|&b| complement(b))
        .collect();
    let mut quals = record.qualities().to_vec();
    quals.reverse();
    let mut tags = record.tags().map_err(Error::Record)?;
    for (set, edit) in [
        (
            revcomp,
            reverse_complement_tag as fn(&mut TagValue) -> std::result::Result<(), String>,
        ),
        (reverse, reverse_tag),
    ] {
        for &tag in set {
            if let Some(value) = tags.get(tag) {
                let mut value = value.clone();
                edit(&mut value).map_err(Error::Metric)?;
                tags.set(tag, value);
            }
        }
    }
    let quals = has_qualities(record).then_some(quals);
    let mut rebuilt = with_bases(record, &bases, quals.as_deref())?;
    rebuilt.set_tags(&tags).map_err(Error::Record)?;
    *record = rebuilt;
    Ok(())
}

/// `SAMUtils.makeReadUnmapped`: a reverse-strand record turned back with
/// htsjdk's default tag sets, then unplaced and flagged unmapped. The tags
/// copied from the aligner stay.
pub fn make_read_unmapped(record: &mut RawRecord) -> Result<()> {
    if record.flags() & REVERSE != 0 {
        reverse_complement(record, &DEFAULT_REVERSE_COMPLEMENT, &DEFAULT_REVERSE)?;
        set_flag(record, REVERSE, false);
    }
    set_flag(record, DUPLICATE, false);
    record.set_reference_ids(-1, record.mate_reference_id());
    record.set_alignment_start(0);
    record.set_cigar(&[]).map_err(Error::Record)?;
    record.set_mapping_quality(0);
    record.set_template_length(0);
    set_flag(record, SECONDARY | SUPPLEMENTARY | PROPER_PAIR, false);
    set_flag(record, UNMAPPED, true);
    Ok(())
}

/// `AbstractAlignmentMerger.fixNmMdAndUq` of a mapped record against the
/// bases of its contig: `MD` and `NM` (`NM` counted as for bisulfite reads
/// when `bisulfite`), and `UQ` when the record has qualities.
pub fn fix_nm_md_uq(record: &mut RawRecord, contig: &[u8], bisulfite: bool) -> Result<()> {
    let bases = record.bases();
    let cigar: Vec<(u32, u8)> = record.cigar().collect();
    let (start, negative) = (record.alignment_start(), record.flags() & REVERSE != 0);
    let (md, nm) = md_and_nm(cigar.iter().copied(), &bases, contig, start)
        .map_err(|what| failure(record, what))?;
    let nm = if bisulfite {
        bisulfite_nm(&cigar, &bases, contig, start, negative)
            .map_err(|what| failure(record, what))?
    } else {
        nm
    };
    let mut tags = record.tags().map_err(Error::Record)?;
    tags.set(*b"MD", TagValue::String(md));
    tags.set(*b"NM", TagValue::Int(nm));
    if has_qualities(record) {
        let uq = sum_qualities_of_mismatches(
            cigar.iter().copied(),
            &bases,
            record.qualities(),
            contig,
            start,
            negative,
            bisulfite,
        )
        .map_err(|what| failure(record, what))?;
        tags.set(*b"UQ", TagValue::Int(uq));
    }
    record.set_tags(&tags).map_err(Error::Record)
}

/// `isReservedTag`: a tag starting with a lower-case letter or `X`, `Y`,
/// `Z` belongs to the user and is not copied from the aligner.
fn is_reserved(tag: [u8; 2]) -> bool {
    tag[0].is_ascii_lowercase() || matches!(tag[0], b'X' | b'Y' | b'Z')
}

/// A value set with `setAttribute(tag, value)`: an unsigned array loses
/// its unsigned mark.
fn as_set(value: &TagValue) -> TagValue {
    match value {
        TagValue::Array(subtype, count, bytes) => {
            TagValue::Array(subtype.to_ascii_lowercase(), *count, bytes.clone())
        }
        other => other.clone(),
    }
}

/// The transfer of Picard 3.5.0's `MergeBamAlignment`.
pub struct PicardTransfer<'o> {
    opts: &'o Options,
    retain: Vec<[u8; 2]>,
    remove: Vec<[u8; 2]>,
    reverse_complement: Vec<[u8; 2]>,
    reverse: Vec<[u8; 2]>,
    /// The merged dictionary: index by name, and lengths.
    merged_index: HashMap<Vec<u8>, i32>,
    merged_lengths: Vec<i32>,
    /// The aligned header's names and lengths.
    aligned_names: Vec<Vec<u8>>,
    aligned_lengths: Vec<i32>,
    /// Opened at the first walk.
    reference: Option<Reference>,
    /// The FASTA index of each merged reference sequence.
    places: Vec<Option<usize>>,
    current: Option<(usize, Vec<u8>)>,
}

/// The tag names of a list option; a name of another length matches no
/// tag.
fn names<'a>(list: impl IntoIterator<Item = &'a String>) -> Vec<[u8; 2]> {
    list.into_iter().filter_map(|t| tag_name(t)).collect()
}

fn lengths(header: &sam::Header) -> Vec<i32> {
    header
        .reference_sequences()
        .values()
        .map(|sequence| i32::try_from(sequence.length().get()).unwrap_or(i32::MAX))
        .collect()
}

impl<'o> PicardTransfer<'o> {
    /// The transfer for `opts`; the reference is opened with its `.fai`
    /// when the first walk starts.
    pub fn new(opts: &'o Options) -> Self {
        let retain = names(&opts.attributes_to_retain);
        let remove = names(&opts.attributes_to_remove);
        Self {
            opts,
            retain,
            remove,
            reverse_complement: names(&opts.attributes_to_reverse_complement),
            reverse: names(&opts.attributes_to_reverse),
            merged_index: HashMap::new(),
            merged_lengths: Vec::new(),
            aligned_names: Vec::new(),
            aligned_lengths: Vec::new(),
            reference: None,
            places: Vec::new(),
            current: None,
        }
    }

    /// `setValuesFromAlignment`.
    fn set_values_from_alignment(&self, rec: &mut RawRecord, aligned: &RawRecord) -> Result<()> {
        if rec.flags() & UNMAPPED == 0 {
            return Err(Error::Metric(
                "UNMAPPED_BAM contains mapped reads.  If you would like to use this file as the \
                 UNMAPPED_BAM, first revert it using RevertSam."
                    .to_owned(),
            ));
        }
        let mut tags = rec.tags().map_err(Error::Record)?;
        for (tag, value) in aligned.tags().map_err(Error::Record)?.iter() {
            if (!is_reserved(*tag) || self.retain.contains(tag)) && !self.remove.contains(tag) {
                tags.set(*tag, as_set(value));
            }
        }
        rec.set_tags(&tags).map_err(Error::Record)?;
        let flags = aligned.flags();
        let mapped = flags & UNMAPPED == 0;
        set_flag(rec, UNMAPPED, !mapped);
        let name = usize::try_from(aligned.reference_id())
            .ok()
            .and_then(|at| self.aligned_names.get(at));
        let reference = match name {
            Some(name) => *self.merged_index.get(name).ok_or_else(|| {
                failure(
                    aligned,
                    &format!(
                        "reference {} is not in the merged sequence dictionary",
                        String::from_utf8_lossy(name)
                    ),
                )
            })?,
            None => -1,
        };
        rec.set_reference_ids(reference, rec.mate_reference_id());
        rec.set_alignment_start(aligned.alignment_start());
        for flag in [REVERSE, SECONDARY, SUPPLEMENTARY] {
            set_flag(rec, flag, flags & flag != 0);
        }
        if mapped {
            let cigar: Vec<(u32, u8)> = aligned.cigar().collect();
            rec.set_cigar(&cigar).map_err(Error::Record)?;
            rec.set_mapping_quality(aligned.mapping_quality());
        }
        if rec.flags() & PAIRED != 0 {
            set_flag(rec, PROPER_PAIR, flags & PROPER_PAIR != 0);
        }
        if rec.flags() & REVERSE != 0 {
            reverse_complement(rec, &self.reverse_complement, &self.reverse)?;
        }
        Ok(())
    }

    /// The length of merged reference sequence `index`; a missing one is
    /// Picard's `NullPointerException`.
    fn merged_length(&self, record: &RawRecord, index: i32, what: &str) -> Result<i32> {
        usize::try_from(index)
            .ok()
            .and_then(|at| self.merged_lengths.get(at).copied())
            .ok_or_else(|| {
                failure(
                    record,
                    &format!("{what} reference index {index} is not in the merged dictionary"),
                )
            })
    }

    /// `createNewCigarsIfMapsOffEndOfReference` against the merged header:
    /// the record's CIGAR and its `MC`, clipped where they end past their
    /// reference.
    fn clip_off_reference_end(&self, rec: &mut RawRecord) -> Result<()> {
        let flags = rec.flags();
        if flags & UNMAPPED == 0 {
            let length = self.merged_length(rec, rec.reference_id(), "the record's")?;
            let cigar: Vec<(u32, u8)> = rec.cigar().collect();
            let read = i32::try_from(rec.sequence_length()).unwrap_or(i32::MAX);
            let clipped = clip_off_end(length, alignment_end(rec), read, &cigar)
                .map_err(|e| failure(rec, &e))?;
            if let Some(new) = clipped {
                rec.set_cigar(&new).map_err(Error::Record)?;
            }
        }
        if flags & PAIRED == 0 || flags & MATE_UNMAPPED != 0 {
            return Ok(());
        }
        let Some(value) = rec.tag(*b"MC").map_err(Error::Record)? else {
            return Ok(());
        };
        let TagValue::String(text) = value else {
            return Err(failure(rec, "Value for tag MC is not a String"));
        };
        let cigar = parse_cigar(&text).map_err(|e| failure(rec, &e))?;
        let length = self.merged_length(rec, rec.mate_reference_id(), "the mate's")?;
        let end = rec
            .mate_alignment_start()
            .wrapping_add(reference_length(&cigar))
            .wrapping_sub(1);
        let clipped =
            clip_off_end(length, end, read_length(&cigar), &cigar).map_err(|e| failure(rec, &e))?;
        if let Some(new) = clipped {
            let mut tags = rec.tags().map_err(Error::Record)?;
            tags.set(
                *b"MC",
                TagValue::String(crate::cigar_util::cigar_text(&new).into_bytes()),
            );
            rec.set_tags(&tags).map_err(Error::Record)?;
        }
        Ok(())
    }

    /// `updateCigarForTrimmedOrClippedBases`.
    fn update_cigar(&self, rec: &mut RawRecord, aligned: &RawRecord) -> Result<()> {
        let flags = rec.flags();
        let trimmed = if flags & PAIRED == 0 || flags & FIRST != 0 {
            self.opts.read1_trim
        } else {
            self.opts.read2_trim
        };
        let original = i32::try_from(rec.sequence_length()).unwrap_or(i32::MAX);
        let alignment = i32::try_from(aligned.sequence_length()).unwrap_or(i32::MAX);
        let not_written = original.wrapping_sub(alignment.wrapping_add(trimmed));
        self.clip_off_reference_end(rec)?;
        let cigar: Vec<(u32, u8)> = rec.cigar().collect();
        let negative = rec.flags() & REVERSE != 0;
        let cigar = add_soft_clipped_bases_to_ends(&cigar, negative, not_written, trimmed);
        rec.set_cigar(&cigar).map_err(Error::Record)?;
        if self.opts.clip_adapters {
            match rec.tag(*b"XT").map_err(Error::Record)? {
                None => {}
                Some(TagValue::Int(at)) => {
                    let at = i32::try_from(at)
                        .map_err(|_| failure(rec, &format!("XT {at} is not a Java int")))?;
                    clip_3prime_end_of_read(rec, at, false)?;
                }
                Some(_) => {
                    return Err(failure(rec, "Value for tag XT is not Integer"));
                }
            }
        }
        Ok(())
    }

    /// `transferAlignmentInfoToFragment`.
    fn transfer_fragment(
        &self,
        rec: &mut RawRecord,
        aligned: &RawRecord,
        contaminant: bool,
    ) -> Result<()> {
        self.set_values_from_alignment(rec, aligned)?;
        self.update_cigar(rec, aligned)?;
        let beyond_end = usize::try_from(aligned.reference_id())
            .ok()
            .and_then(|at| self.aligned_lengths.get(at))
            .is_some_and(|&length| length < aligned.alignment_start());
        if cigar_maps_no_bases_to_ref(rec.cigar()) || beyond_end {
            make_read_unmapped(rec)?;
        } else if contaminant {
            contaminant::unmap(
                rec,
                aligned,
                self.opts.unmapped_read_strategy,
                &self.aligned_names,
            )?;
        }
        self.refuse_trim_past_read(rec)
    }

    /// A mapped record whose CIGAR covers more bases than the read
    /// (`READ1_TRIM` or `READ2_TRIM` past the read): coordinate output
    /// fails at `NM` and `MD` as Picard's does; any other order is refused
    /// here, where Picard writes the record.
    fn refuse_trim_past_read(&self, rec: &RawRecord) -> Result<()> {
        if self.opts.sort_order == SortOrder::Coordinate || rec.flags() & UNMAPPED != 0 {
            return Ok(());
        }
        let cigar: Vec<(u32, u8)> = rec.cigar().collect();
        let covered = read_length(&cigar);
        if usize::try_from(covered).ok() != Some(rec.sequence_length()) {
            return Err(failure(
                rec,
                &format!(
                    "its CIGAR {} covers {covered} read bases and the read has {}; \
                     READ1_TRIM or READ2_TRIM is past the read (Picard writes an invalid record)",
                    crate::cigar_util::cigar_text(&cigar),
                    rec.sequence_length()
                ),
            ));
        }
        Ok(())
    }

    /// The bases of merged reference sequence `index` (the walker of
    /// `fixNmMdAndUq`).
    fn contig(&mut self, record: &RawRecord) -> Result<usize> {
        let index = record.reference_id();
        let place = usize::try_from(index)
            .ok()
            .and_then(|at| self.places.get(at).copied().flatten())
            .ok_or_else(|| {
                failure(
                    record,
                    &format!("reference index {index} has no sequence in REFERENCE_SEQUENCE"),
                )
            })?;
        if self.current.as_ref().map(|(at, _)| *at) != Some(place) {
            let reference = self
                .reference
                .as_mut()
                .ok_or_else(|| failure(record, "the reference is not open"))?;
            let bases = reference.load(place)?;
            self.current = Some((place, bases));
        }
        Ok(place)
    }
}

impl Transfer for PicardTransfer<'_> {
    fn start(&mut self, merged: &sam::Header, aligned: &sam::Header) -> Result<()> {
        self.merged_index = merged
            .reference_sequences()
            .keys()
            .enumerate()
            .map(|(at, name)| (name.to_vec(), at as i32))
            .collect();
        self.merged_lengths = lengths(merged);
        self.aligned_names = aligned
            .reference_sequences()
            .keys()
            .map(|name| name.to_vec())
            .collect();
        self.aligned_lengths = lengths(aligned);
        if self.reference.is_none() {
            self.reference = Some(Reference::open_unchecked(&self.opts.reference)?);
        }
        let reference = self.reference.as_ref().expect("opened");
        self.places = reference
            .places(merged)
            .into_iter()
            .map(|place| place.map(|(at, _)| at))
            .collect();
        self.current = None;
        Ok(())
    }

    fn is_contaminant(&self, hits: &HitsForInsert) -> bool {
        contaminant::is_contaminant(hits, self.opts.min_unclipped_bases)
    }

    fn fragment(
        &mut self,
        unaligned: &mut RawRecord,
        aligned: &RawRecord,
        contaminant: bool,
    ) -> Result<()> {
        self.transfer_fragment(unaligned, aligned, contaminant)
    }

    fn pair(
        &mut self,
        first: &mut RawRecord,
        second: &mut RawRecord,
        first_aligned: Option<&RawRecord>,
        second_aligned: Option<&RawRecord>,
        contaminant: bool,
    ) -> Result<()> {
        if let Some(aligned) = first_aligned {
            self.transfer_fragment(first, aligned, contaminant)?;
        }
        if let Some(aligned) = second_aligned {
            self.transfer_fragment(second, aligned, contaminant)?;
        }
        if self.opts.clip_overlapping_reads {
            overlap::clip_for_overlapping_reads(
                first,
                second,
                self.opts.hard_clip_overlapping_reads,
            )?;
        }
        set_mate_info(second, first, self.opts.add_mate_cigar)?;
        if !self.opts.aligner_proper_pair_flags {
            set_proper_pair_flags(second, first, &self.opts.orientations)?;
        }
        Ok(())
    }

    fn supplemental(
        &mut self,
        out: &mut RawRecord,
        aligned: &RawRecord,
        mate_primary: Option<&RawRecord>,
        contaminant: bool,
    ) -> Result<()> {
        self.transfer_fragment(out, aligned, contaminant)?;
        if let Some(mate) = mate_primary {
            set_mate_info_on_supplemental(out, mate, self.opts.add_mate_cigar)?;
        }
        Ok(())
    }

    fn fix_mapped(&mut self, record: &mut RawRecord) -> Result<()> {
        self.contig(record)?;
        let contig = self.current.as_ref().map_or(&[][..], |(_, b)| b);
        fix_nm_md_uq(record, contig, self.opts.bisulfite)
    }
}

#[cfg(test)]
mod tests;
