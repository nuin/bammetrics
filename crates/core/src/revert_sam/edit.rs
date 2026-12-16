//! The edit of one record (`RevertSam.revertSamRecord`) and the output
//! header (`createOutHeader`).

use noodles::sam;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::ReadGroup;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
use noodles::sam::header::record::value::map::tag::Other;

use crate::bam_raw::{Fields, RawRecord, TagValue, Tags};
use crate::error::{Error, Result};
use crate::header_merge::{HeaderTag, SortOrder, set_header_tag};
use crate::record_edit::{Outcome, RecordEdit};

pub(super) const PAIRED: u16 = 0x1;
pub(super) const PROPER_PAIR: u16 = 0x2;
pub(super) const UNMAPPED: u16 = 0x4;
pub(super) const MATE_UNMAPPED: u16 = 0x8;
pub(super) const REVERSE: u16 = 0x10;
pub(super) const MATE_REVERSE: u16 = 0x20;
pub(super) const FIRST: u16 = 0x40;
pub(super) const SECOND: u16 = 0x80;
pub(super) const SECONDARY: u16 = 0x100;
pub(super) const DUPLICATE: u16 = 0x400;
pub(super) const SUPPLEMENTARY: u16 = 0x800;

/// The hard-clip tags `RESTORE_HARDCLIPS` reads: the bases and the FASTQ
/// qualities an aligner clipped.
const CLIPPED_BASES: [u8; 2] = *b"XB";
const CLIPPED_QUALITIES: [u8; 2] = *b"XQ";
/// Picard stops warning about a bad `XB` or `XQ` after this many.
const MAX_CLIP_WARNINGS: u32 = 100;
/// `SAMUtils.MAX_PHRED_SCORE`.
const MAX_PHRED: u8 = 93;

/// The record options of RevertSam.
#[derive(Clone, Debug)]
pub struct EditOptions {
    pub restore_qualities: bool,
    pub remove_duplicates: bool,
    pub remove_alignment: bool,
    pub restore_hardclips: bool,
    /// `ATTRIBUTE_TO_CLEAR`, as given.
    pub clear: Vec<String>,
    /// `ATTRIBUTE_TO_REVERSE`.
    pub reverse: Vec<String>,
    /// `ATTRIBUTE_TO_REVERSE_COMPLEMENT`.
    pub reverse_complement: Vec<String>,
    /// `SANITIZE`: a record whose bases and qualities differ in length is
    /// kept for the sanitize step to discard, with its qualities missing.
    pub sanitize: bool,
}

/// `SAMTag.makeBinaryTag`: a tag name of two characters, else htsjdk's
/// `IllegalArgumentException` as a sentence that names the record.
fn tag_name(record: &RawRecord, name: &str) -> Result<[u8; 2]> {
    match name.as_bytes() {
        [a, b] => Ok([*a, *b]),
        _ => Err(failure(
            record,
            &format!("the tag name {name} does not have two characters"),
        )),
    }
}

pub(super) fn failure(record: &RawRecord, what: &str) -> Error {
    Error::Metric(format!(
        "RevertSam: record {}: {what}",
        String::from_utf8_lossy(record.name())
    ))
}

/// `SequenceUtil.complement`: `A`, `C`, `G`, `T` in either case; any other
/// byte stays.
pub(super) fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        other => other,
    }
}

fn reverse_complement(bytes: &mut [u8]) {
    bytes.reverse();
    bytes.iter_mut().for_each(|b| *b = complement(*b));
}

/// A tag value as Java's `toString` prints it, for an error.
fn shown(value: &TagValue) -> String {
    match value {
        TagValue::Char(c) => char::from(*c).to_string(),
        TagValue::Int(v) => v.to_string(),
        TagValue::Float(f) => crate::java::float_to_string(*f),
        TagValue::String(text) => String::from_utf8_lossy(text).into_owned(),
        TagValue::Hex(_) => "a byte array".to_owned(),
        TagValue::Array(subtype, ..) => format!("an array of B:{}", char::from(*subtype)),
    }
}

/// Reverse the elements of a `B` array of `width` bytes each.
fn reverse_elements(bytes: &mut [u8], width: usize) {
    let mut elements: Vec<&[u8]> = bytes.chunks(width).collect();
    elements.reverse();
    let reversed: Vec<u8> = elements.concat();
    bytes.copy_from_slice(&reversed);
}

/// The width of one element of a `B` array of `subtype`.
fn element_width(subtype: u8) -> usize {
    match subtype {
        b'c' | b'C' => 1,
        b's' | b'S' => 2,
        _ => 4,
    }
}

/// `SAMRecord.reverseComplement`'s tag part for one tag of
/// `ATTRIBUTE_TO_REVERSE_COMPLEMENT`: a string or a byte array reverse
/// complemented. htsjdk sets the value back with `setAttribute`, so an
/// unsigned array is written signed (`B:C` as `B:c`).
pub(crate) fn reverse_complement_tag(value: &mut TagValue) -> std::result::Result<(), String> {
    match value {
        TagValue::String(text) | TagValue::Hex(text) => reverse_complement(text),
        TagValue::Array(subtype @ (b'c' | b'C'), _, bytes) => {
            reverse_complement(bytes);
            *subtype = b'c';
        }
        other => {
            return Err(format!(
                "Don't know how to reverse complement: {}",
                shown(other)
            ));
        }
    }
    Ok(())
}

/// The same for a tag of `ATTRIBUTE_TO_REVERSE`: a string, a byte, short,
/// int or float array reversed.
pub(crate) fn reverse_tag(value: &mut TagValue) -> std::result::Result<(), String> {
    match value {
        TagValue::String(text) | TagValue::Hex(text) => text.reverse(),
        TagValue::Array(subtype, _, bytes) => {
            reverse_elements(bytes, element_width(*subtype));
            *subtype = subtype.to_ascii_lowercase();
        }
        other => return Err(format!("Don't know how to reverse: {}", shown(other))),
    }
    Ok(())
}

/// `getOriginalBaseQualities`: `OQ` as Phred scores; `None` without it or
/// for an empty one.
fn original_qualities(record: &RawRecord, tags: &Tags) -> Result<Option<Vec<u8>>> {
    match tags.get(*b"OQ") {
        None => Ok(None),
        Some(TagValue::String(text)) if text.is_empty() => Ok(None),
        Some(TagValue::String(text)) => fastq_to_phred(record, text).map(Some),
        Some(other) => Err(failure(
            record,
            &format!("OQ is not a String: {}", shown(other)),
        )),
    }
}

/// `SAMUtils.fastqToPhred`: each character less 33; one outside `!` to
/// `~` fails.
fn fastq_to_phred(record: &RawRecord, text: &[u8]) -> Result<Vec<u8>> {
    text.iter()
        .map(|&c| match c {
            b'!'..=b'~' => Ok(c - 33),
            _ => Err(failure(
                record,
                &format!("Invalid fastq character: {}", char::from(c)),
            )),
        })
        .collect()
}

/// `SAMUtils.phredToFastq`: each score plus 33; one above 93 fails.
fn phred_to_fastq(record: &RawRecord, scores: &[u8]) -> Result<Vec<u8>> {
    scores
        .iter()
        .map(|&q| {
            if q > MAX_PHRED {
                Err(failure(record, &format!("Cannot encode phred score: {q}")))
            } else {
                Ok(q + 33)
            }
        })
        .collect()
}

/// The qualities of a record as htsjdk decodes them: none when the first
/// byte is 0xFF.
fn qualities_of(record: &RawRecord) -> Option<Vec<u8>> {
    let quals = record.qualities();
    match quals.first() {
        Some(0xFF) => None,
        _ if quals.is_empty() => None,
        _ => Some(quals.to_vec()),
    }
}

/// True for a record whose qualities are missing while it has bases: what
/// htsjdk sees as bases and qualities of two lengths.
pub(super) fn mismatched(record: &RawRecord) -> bool {
    record.sequence_length() > 0 && record.qualities().first() == Some(&0xFF)
}

/// `revertSamRecord`: one record of RevertSam.
pub struct Revert {
    options: EditOptions,
    header: sam::Header,
    warnings: u32,
}

impl Revert {
    /// The edit whose output header is `header`.
    pub fn new(options: EditOptions, header: sam::Header) -> Self {
        Self {
            options,
            header,
            warnings: 0,
        }
    }

    /// `Problem with tag XB or XQ, in read NAME`, Picard's warning, at most
    /// [`MAX_CLIP_WARNINGS`] times.
    fn warn_clip(&mut self, record: &RawRecord) {
        self.warnings += 1;
        if self.warnings <= MAX_CLIP_WARNINGS {
            crate::note!(
                "RevertSam: Problem with tag XB or XQ, in read {}",
                String::from_utf8_lossy(record.name())
            );
        }
        if self.warnings == MAX_CLIP_WARNINGS {
            crate::note!(
                "RevertSam: No more such warnings will be issued, even if problem persists."
            );
        }
    }

    /// The qualities `quals` for bases of length `bases`: equal lengths, or
    /// under `SANITIZE` none (the sanitize step discards the read), else
    /// htsjdk's error of a BAM writer.
    fn fitted(
        &self,
        record: &RawRecord,
        bases: usize,
        quals: Option<Vec<u8>>,
    ) -> Result<Option<Vec<u8>>> {
        match quals {
            Some(q) if q.len() != bases => {
                if self.options.sanitize {
                    return Ok(None);
                }
                Err(failure(
                    record,
                    &format!(
                        "Mismatch between read length and quals length writing read; read \
                         length: {bases}; quals length: {}",
                        q.len()
                    ),
                ))
            }
            other => Ok(other),
        }
    }

    fn revert(&mut self, record: &mut RawRecord) -> Result<()> {
        let options = &self.options;
        let mut tags = record.tags().map_err(Error::Record)?;
        let mut quals = qualities_of(record);
        // htsjdk writes the tag bytes of a BAM record as read until a tag
        // is set: with the alignment kept only the restore of `OQ` sets one.
        let mut tags_set = false;
        if options.restore_qualities
            && let Some(original) = original_qualities(record, &tags)?
        {
            quals = Some(original);
            tags.remove(*b"OQ");
            tags_set = true;
        }
        let mut flags = record.flags();
        if options.remove_duplicates {
            flags &= !DUPLICATE;
        }
        if !options.remove_alignment {
            let quals = self.fitted(record, record.sequence_length(), quals)?;
            record.set_flags(flags);
            match quals {
                Some(q) => record.qualities_mut().copy_from_slice(&q),
                None => record.qualities_mut().fill(0xFF),
            }
            if tags_set {
                record.set_tags(&tags).map_err(Error::Record)?;
            }
            return Ok(());
        }
        let mut bases = record.bases();
        if flags & REVERSE != 0 {
            reverse_complement(&mut bases);
            if let Some(q) = quals.as_mut() {
                q.reverse();
            }
            for name in &options.reverse_complement {
                let key = tag_name(record, name)?;
                if let Some(value) = tags.get(key).cloned() {
                    let mut value = value;
                    reverse_complement_tag(&mut value).map_err(|e| failure(record, &e))?;
                    tags.set(key, value);
                }
            }
            for name in &options.reverse {
                let key = tag_name(record, name)?;
                if let Some(value) = tags.get(key).cloned() {
                    let mut value = value;
                    reverse_tag(&mut value).map_err(|e| failure(record, &e))?;
                    tags.set(key, value);
                }
            }
            flags &= !REVERSE;
        }
        flags &= !(SECONDARY | PROPER_PAIR | MATE_REVERSE);
        flags |= UNMAPPED;
        if flags & PAIRED != 0 {
            flags |= MATE_UNMAPPED;
        } else {
            flags &= !MATE_UNMAPPED;
        }
        if options.restore_hardclips {
            match (tags.get(CLIPPED_BASES), tags.get(CLIPPED_QUALITIES)) {
                (Some(TagValue::String(clipped)), Some(TagValue::String(clipped_quals))) => {
                    if bases.is_empty() {
                        return Err(failure(
                            record,
                            "SEQ is * and XB and XQ hold clipped bases: Picard writes the bases \
                             *, then XB, which a BAM cannot hold; remove XB and XQ or set \
                             RESTORE_HARDCLIPS=false",
                        ));
                    }
                    bases.extend_from_slice(clipped);
                    let mut text = match &quals {
                        Some(q) => phred_to_fastq(record, q)?,
                        None => Vec::new(),
                    };
                    text.extend_from_slice(clipped_quals);
                    quals = Some(fastq_to_phred(record, &text)?);
                    tags.remove(CLIPPED_BASES);
                    tags.remove(CLIPPED_QUALITIES);
                }
                (Some(_), Some(_)) => self.warn_clip(record),
                _ => {}
            }
        }
        for name in &self.options.clear {
            tags.remove(tag_name(record, name)?);
        }
        let quals = self.fitted(record, bases.len(), quals)?;
        let name = record.name().to_vec();
        *record = RawRecord::from_fields(&Fields {
            name: &name,
            flags,
            reference_id: -1,
            alignment_start: 0,
            mapping_quality: 0,
            cigar: &[],
            mate_reference_id: -1,
            mate_alignment_start: 0,
            template_length: 0,
            bases: &bases,
            qualities: quals.as_deref(),
            tags: &tags,
        })
        .map_err(|e| failure(record, &e.to_string()))?;
        Ok(())
    }
}

impl RecordEdit for Revert {
    fn header(&self, _input: &sam::Header) -> Result<sam::Header> {
        Ok(self.header.clone())
    }

    fn record(&mut self, record: &mut RawRecord) -> Result<Outcome> {
        if record.flags() & (SECONDARY | SUPPLEMENTARY) != 0 {
            return Ok(Outcome::Dropped);
        }
        self.revert(record)?;
        Ok(Outcome::Changed)
    }

    fn rewrites(&self) -> bool {
        true
    }
}

/// The header options of RevertSam.
#[derive(Clone, Debug)]
pub struct HeaderOptions {
    pub order: SortOrder,
    pub remove_alignment: bool,
    pub sample_alias: Option<String>,
    pub library_name: Option<String>,
}

/// The `SM` or `LB` of a read group.
fn field(group: &Map<ReadGroup>, tag: Other<rg_tag::Standard>) -> Option<Vec<u8>> {
    group.other_fields().get(&tag).map(|value| value.to_vec())
}

/// `validateHeaderOverrides`: with `SAMPLE_ALIAS`, every read group's `SM`
/// must equal the first's; with `LIBRARY_NAME`, every `LB`. A first read
/// group without the field and a second read group is Picard's
/// `NullPointerException`.
pub fn check_overrides(input: &sam::Header, options: &HeaderOptions) -> Result<()> {
    let checks = [
        (
            options.sample_alias.is_some(),
            rg_tag::SAMPLE,
            "SM",
            "Read groups have multiple values for sample.  A value for SAMPLE_ALIAS cannot be \
             supplied.",
        ),
        (
            options.library_name.is_some(),
            rg_tag::LIBRARY,
            "LB",
            "Read groups have multiple values for library name.  A value for library name \
             cannot be supplied.",
        ),
    ];
    let groups: Vec<_> = input.read_groups().values().collect();
    for (asked, tag, key, message) in checks {
        if !asked || groups.len() < 2 {
            continue;
        }
        let first = field(groups[0], tag);
        if first.is_none() {
            return Err(Error::Usage(format!(
                "the first @RG line has no {key}, so the value of each read group cannot be \
                 compared with it (Picard: NullPointerException)"
            )));
        }
        if groups[1..].iter().any(|group| field(group, tag) != first) {
            return Err(Error::Metric(message.to_owned()));
        }
    }
    Ok(())
}

/// `createOutHeader`: `@HD VN:1.6 SO:<order>`, the input's `@SQ` and `@PG`
/// lines only when alignments are kept, its `@RG` lines with `SM` and `LB`
/// replaced when asked, no `@CO`.
pub fn out_header(input: &sam::Header, options: &HeaderOptions) -> sam::Header {
    let mut header = sam::Header::default();
    set_header_tag(&mut header, HeaderTag::SortOrder, options.order.name());
    if !options.remove_alignment {
        *header.reference_sequences_mut() = input.reference_sequences().clone();
        *header.programs_mut() = input.programs().clone();
    }
    let mut groups = input.read_groups().clone();
    for group in groups.values_mut() {
        if let Some(sample) = &options.sample_alias {
            group
                .other_fields_mut()
                .insert(rg_tag::SAMPLE, crate::record_edit::java_text(sample).into());
        }
        if let Some(library) = &options.library_name {
            group.other_fields_mut().insert(
                rg_tag::LIBRARY,
                crate::record_edit::java_text(library).into(),
            );
        }
    }
    *header.read_groups_mut() = groups;
    header
}

/// The header of the file of read group `id` (`OUTPUT_BY_READGROUP`):
/// `header` with that `@RG` line alone.
pub fn group_header(header: &sam::Header, id: &[u8]) -> sam::Header {
    let mut out = header.clone();
    out.read_groups_mut().retain(|key, _| key.as_slice() == id);
    out
}
