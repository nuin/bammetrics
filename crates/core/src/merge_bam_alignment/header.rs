//! The output header of `MergeBamAlignment`, built new as
//! `AbstractAlignmentMerger` builds it: `@HD VN:1.6 SO:<SORT_ORDER>`, the
//! aligned dictionary merged with the reference `.dict`
//! (`SAMSequenceDictionary.mergeDictionaries`), the unmapped BAM's read
//! groups, and at most one `@PG`: the one of the options, else the one
//! `@PG` of the first aligned file that has exactly one.

use noodles::sam;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::header::Version;
use noodles::sam::header::record::value::map::program::tag as program_tag;
use noodles::sam::header::record::value::map::{Program, ReferenceSequence};

use super::options::Options;
use crate::error::{Error, Result};
use crate::header_merge::{HeaderTag, set_header_tag};
use crate::java_hash_set::HashSetOrder;

/// The merged header, and the `@PG` ID set on every read (`None` without a
/// program record). `aligned` holds the header of each aligned file, or
/// for separate ends the one merged header of them all.
pub fn merged_header(
    ubam: &sam::Header,
    aligned: &[sam::Header],
    reference_dict: &sam::Header,
    opts: &Options,
) -> Result<(sam::Header, Option<String>)> {
    let first = aligned
        .first()
        .ok_or_else(|| Error::Usage("no aligned file".to_owned()))?;
    let dictionary = merge_dictionaries(
        first.reference_sequences(),
        reference_dict.reference_sequences(),
        &opts.matching_dictionary_tags,
    )?;
    let program = program_record(aligned, opts);
    if let Some((id, _)) = &program
        && ubam.programs().as_ref().contains_key(id.as_bytes())
    {
        return Err(Error::Metric(
            "Program Record ID already in use in unmapped BAM file.".to_owned(),
        ));
    }
    let mut header = sam::Header::default();
    *header.header_mut() = Some(Map::<sam::header::record::value::map::Header>::new(
        Version::new(1, 6),
    ));
    set_header_tag(&mut header, HeaderTag::SortOrder, opts.sort_order.name());
    *header.reference_sequences_mut() = dictionary;
    *header.read_groups_mut() = ubam.read_groups().clone();
    let id = program.map(|(id, map)| {
        header
            .programs_mut()
            .as_mut()
            .insert(id.clone().into_bytes().into(), map);
        id
    });
    Ok((header, id))
}

/// The program record: `PROGRAM_RECORD_ID` with `VN`, `CL` and `PN` when
/// given, else the one `@PG` of the first aligned header that has exactly
/// one, as read.
fn program_record(aligned: &[sam::Header], opts: &Options) -> Option<(String, Map<Program>)> {
    if let Some(id) = &opts.program_record_id {
        let mut map = Map::<Program>::default();
        let fields = map.other_fields_mut();
        for (tag, value) in [
            (program_tag::VERSION, &opts.program_group_version),
            (program_tag::COMMAND_LINE, &opts.program_group_command_line),
            (program_tag::NAME, &opts.program_group_name),
        ] {
            if let Some(value) = value {
                fields.insert(tag, value.as_str().into());
            }
        }
        return Some((id.clone(), map));
    }
    aligned.iter().find_map(|header| {
        let programs = header.programs();
        let programs = programs.as_ref();
        if programs.len() != 1 {
            return None;
        }
        let (id, map) = programs.iter().next()?;
        Some((String::from_utf8_lossy(id).into_owned(), map.clone()))
    })
}

/// `SAMSequenceDictionary.mergeDictionaries(aligned, reference, tags)`.
pub fn merge_dictionaries(
    aligned: &sam::header::ReferenceSequences,
    reference: &sam::header::ReferenceSequences,
    tags_to_match: &[String],
) -> Result<sam::header::ReferenceSequences> {
    if !tags_to_match.iter().any(|t| t == "M5") || !tags_to_match.iter().any(|t| t == "LN") {
        return Err(Error::Metric(format!(
            "Both M5 and LN must be matched when merging dictionaries. Found: {}",
            tags_to_match.join(",")
        )));
    }
    let names = |dict: &sam::header::ReferenceSequences| {
        dict.keys()
            .map(|n| String::from_utf8_lossy(n).into_owned())
            .collect::<Vec<_>>()
    };
    let (aligned_names, reference_names) = (names(aligned), names(reference));
    if aligned_names != reference_names {
        return Err(Error::Metric(format!(
            "Do not use this function to merge dictionaries with different sequences in them. \
             Sequences must be in the same order as well. Found [{}] and [{}].",
            aligned_names.join(", "),
            reference_names.join(", ")
        )));
    }
    let mut merged = sam::header::ReferenceSequences::default();
    for ((name, a), (_, r)) in aligned.iter().zip(reference) {
        merged.insert(name.clone(), merge_sequence(name, a, r, tags_to_match)?);
    }
    Ok(merged)
}

/// One merged `@SQ`: every tag of either record in the iteration order of
/// a `HashSet<String>` filled with the aligned record's tags then the
/// reference's, the aligned value first; the lengths must agree.
fn merge_sequence(
    name: &[u8],
    aligned: &Map<ReferenceSequence>,
    reference: &Map<ReferenceSequence>,
    tags_to_match: &[String],
) -> Result<Map<ReferenceSequence>> {
    let mut keys = Vec::new();
    for key in aligned
        .other_fields()
        .keys()
        .chain(reference.other_fields().keys())
    {
        if !keys.contains(key) {
            keys.push(*key);
        }
    }
    let mut set = HashSetOrder::new();
    for key in &keys {
        set.insert(key.as_ref());
    }
    let name_text = String::from_utf8_lossy(name);
    let (length_a, length_r) = (aligned.length(), reference.length());
    let mut merged = Map::<ReferenceSequence>::new(length_a);
    for at in set.order() {
        let key = keys[at];
        let tag = String::from_utf8_lossy(key.as_ref()).into_owned();
        let (first, second) = (
            aligned.other_fields().get(&key),
            reference.other_fields().get(&key),
        );
        if let (Some(x), Some(y)) = (first, second)
            && x != y
            && tags_to_match.contains(&tag)
        {
            return Err(Error::Metric(format!(
                "Cannot merge dictionaries. Found sequence entry for which tags differ: \
                 {name_text} and tag {tag} has the two values: {x} and {y}."
            )));
        }
        if let Some(value) = first.or(second) {
            merged.other_fields_mut().insert(key, value.clone());
        }
    }
    if length_a != length_r {
        return Err(Error::Metric(format!(
            "Cannot merge the two dictionaries. Found sequence entry for which lengths differ: \
             {name_text} has lengths {length_a} and {length_r}"
        )));
    }
    Ok(merged)
}
