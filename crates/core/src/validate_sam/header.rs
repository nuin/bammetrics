//! The header of `ValidateSamFile` (wave W30, rulings R12 to R17): htsjdk
//! 5.0.0's `SAMTextHeaderCodec.decode` at `SILENT` with its errors kept
//! ([`decode`]), then `SamFileValidator.validateHeader` ([`validate_header`]).
//!
//! [`decode`] runs `sam_text::decode_collecting`, the codec's line checks with
//! each error kept as `getValidationErrors` keeps it (and an `@RG` `DT` through
//! `TextTagCodec.decodeDate`), then `interval_ops::Header::decode_validating`,
//! the `SAMFileHeader` the codec builds: a second `@RG` with an ID is kept
//! (`setReadGroups`), and the codec's exceptions at open stay exceptions (a
//! second `@PG` ID, an `LN` `Integer.parseInt` refuses, a second `@SQ` name, a
//! name outside `SAMSequenceRecord`'s pattern). An exception there is a
//! [`Crash`]: Picard exits -1 before the termination check, its `OUTPUT` empty.
//!
//! [`validate_header`] adds the codec errors in the order the codec raised
//! them (line by line; inside a line, the fields left to right, then the
//! required tags, then `@HD` `GO` or `@RG` `SM`, `PI`, `DT`), each as
//! `Error parsing SAM header. <reason>. Line:\n<line>` with no record number
//! (`SAMUtils.processValidationErrors` sets -1) and, for a BAM, the source
//! `File <getAbsolutePath()>, `; then the version, the reference dictionary
//! (`MISMATCH_FILE_SEQ_DICT`), `REF_SEQ_TOO_LONG_FOR_BAI`, `MISSING_READ_GROUP`
//! and, per `@RG` in header order, `DUPLICATE_READ_GROUP_ID` then
//! `MISSING_PLATFORM_VALUE` or `INVALID_PLATFORM_VALUE`. A codec error of two
//! lines counts once toward `MAX_OUTPUT`, as one `addError`.
//!
//! The alternate names of `REF_SEQ_TOO_LONG_FOR_BAI` are
//! `SAMSequenceRecord.getAlternativeSequenceNames` of htsjdk 5.0.0 (lines 177
//! to 183): `new LinkedHashSet<>(Arrays.asList(an.split(",")))`. A
//! `LinkedHashSet`, so the names print in the order the `AN` tag lists them,
//! a repeated name at its first place; no Java hash order reaches the line.

use std::collections::HashSet;

use super::Failure;
use super::reader::Crash;
use super::report::{Report, Stop};
use super::types::{Type, ValidationError};
use crate::interval_ops::{Header, Sequence, hex_value};
use crate::sam_text::{CodecError, CodecKind, decode_collecting};

#[cfg(test)]
mod tests;

/// `SAMFileHeader.ACCEPTABLE_VERSIONS`, in the order the message lists them.
pub const ACCEPTABLE_VERSIONS: [&str; 5] = ["1.0", "1.3", "1.4", "1.5", "1.6"];

/// `GenomicIndexUtil.BIN_GENOMIC_SPAN`: a reference longer than this is too
/// long for a BAI index.
pub const BIN_GENOMIC_SPAN: i32 = 1 << 29;

/// `SAMReadGroupRecord.PlatformValue`.
const PLATFORMS: [&str; 14] = [
    "BGI",
    "CAPILLARY",
    "DNBSEQ",
    "ELEMENT",
    "HELICOS",
    "ILLUMINA",
    "IONTORRENT",
    "LS454",
    "ONT",
    "OTHER",
    "PACBIO",
    "SINGULAR",
    "SOLID",
    "ULTIMA",
];

/// A header as `SamReader.getFileHeader` holds it, with the codec's errors.
#[derive(Clone, Debug)]
pub struct Decoded {
    pub header: Header,
    pub codec: Vec<CodecError>,
}

/// `SAMTextHeaderCodec.decode` at `SILENT` of the header `text` (a BAM's
/// text one character per byte, SAM text as UTF-8). The codec's exception
/// at open is a [`Crash`].
pub fn decode(text: &str) -> Result<Decoded, Crash> {
    let mut codec = Vec::new();
    let kept = decode_collecting(text, &mut codec).map_err(Crash::other)?;
    let header = Header::decode_validating(&kept).map_err(Crash::other)?;
    Ok(Decoded { header, codec })
}

/// The `SAMValidationError.Type` of a codec error.
fn codec_type(kind: CodecKind) -> Type {
    match kind {
        CodecKind::UnrecognizedType => Type::UNRECOGNIZED_HEADER_TYPE,
        CodecKind::PoorlyFormatted => Type::POORLY_FORMATTED_HEADER_TAG,
        CodecKind::MultiplyDefined => Type::HEADER_TAG_MULTIPLY_DEFINED,
        CodecKind::InvalidKey => Type::HEADER_TAG_INVALID_KEY,
        CodecKind::MissingRequiredTag => Type::HEADER_RECORD_MISSING_REQUIRED_TAG,
        CodecKind::NonConformingValue => Type::HEADER_TAG_NON_CONFORMING_VALUE,
        CodecKind::InvalidMedianInsertSize => Type::INVALID_PREDICTED_MEDIAN_INSERT_SIZE,
        CodecKind::InvalidDate => Type::INVALID_DATE_STRING,
    }
}

/// `SamFileValidator.validateHeader` of `decoded` (its dictionary the one
/// `readHeader` keeps: the text `@SQ` lines, or the binary references when
/// the text has none). `source` is the `File` slot of the codec errors (a
/// BAM's path, `None` for SAM text); `reference` the dictionary of
/// `REFERENCE_SEQUENCE`, when it has one. A `MAX_OUTPUT` stop comes back as
/// [`Stop`]; a non-hexadecimal `M5` is the `NumberFormatException` htsjdk
/// throws.
pub fn validate_header(
    decoded: &Decoded,
    source: Option<&str>,
    reference: Option<&[Sequence]>,
    report: &mut Report,
) -> Result<Option<Stop>, Failure> {
    for error in &decoded.codec {
        let kind = codec_type(error.kind);
        // The text of a line SUMMARY counts, or IGNORE drops, is never
        // built: a line of many bad fields would cost its length per field.
        let message = if report.writes(kind) {
            format!(
                "Error parsing SAM header. {}. Line:\n{}",
                error.reason(),
                error.line
            )
        } else {
            String::new()
        };
        let mut line = ValidationError::new(kind, message);
        if let Some(source) = source {
            line = line.from_source(source);
        }
        if let Some(stop) = report.add(line)? {
            return Ok(Some(stop));
        }
    }
    let header = &decoded.header;
    let mut errors = Vec::new();
    match header.hd_attribute("VN") {
        // `new SAMFileHeader()` sets `VN`: unreachable from the codec.
        None => errors.push(ValidationError::new(
            Type::MISSING_VERSION_NUMBER,
            "Header has no version number",
        )),
        Some(version) if !ACCEPTABLE_VERSIONS.contains(&version) => {
            errors.push(ValidationError::new(
                Type::INVALID_VERSION_NUMBER,
                format!(
                    "Header version: {version} does not match any of the acceptable versions: {}",
                    ACCEPTABLE_VERSIONS.join(", ")
                ),
            ));
        }
        Some(_) => {}
    }
    // Each error is added as it is raised: the reference comparison can
    // throw after earlier lines were written.
    for error in errors.drain(..) {
        if let Some(stop) = report.add(error)? {
            return Ok(Some(stop));
        }
    }
    let sequences = &header.sequences;
    if !sequences.is_empty() {
        if let Some(reference) = reference
            && !is_same_dictionary(sequences, reference).map_err(Crash::other)?
        {
            errors.push(ValidationError::new(
                Type::MISMATCH_FILE_SEQ_DICT,
                "Mismatch between file and sequence dictionary",
            ));
        }
        let long: Vec<String> = sequences
            .iter()
            .enumerate()
            .filter(|(_, s)| s.length > BIN_GENOMIC_SPAN)
            .map(|(index, s)| sequence_text(index, s))
            .collect();
        if !long.is_empty() {
            errors.push(ValidationError::new(
                Type::REF_SEQ_TOO_LONG_FOR_BAI,
                format!(
                    "Reference sequences are too long for BAI indexing: {}",
                    long.join(", ")
                ),
            ));
        }
    }
    if header.read_groups.is_empty() {
        errors.push(ValidationError::new(
            Type::MISSING_READ_GROUP,
            "Read groups is empty",
        ));
    }
    // `DUPLICATE_PROGRAM_GROUP_ID` needs two `@PG` lines with one ID, which
    // `decode` refuses at open (`addProgramRecord`): the pair loop finds none.
    let mut seen = HashSet::new();
    for group in &header.read_groups {
        let id = group.id.as_str();
        if !seen.insert(id) {
            errors.push(ValidationError::new(
                Type::DUPLICATE_READ_GROUP_ID,
                format!("Duplicate read group id: {id}"),
            ));
        }
        let platform = group
            .attributes
            .iter()
            .find(|(key, _)| key == "PL")
            .map(|(_, value)| value.as_str());
        match platform {
            None | Some("") => errors.push(named(
                Type::MISSING_PLATFORM_VALUE,
                "A platform (PL) attribute was not found for read group ",
                id,
            )),
            Some(platform) if !PLATFORMS.contains(&platform.to_uppercase().as_str()) => {
                errors.push(named(
                    Type::INVALID_PLATFORM_VALUE,
                    &format!(
                        "The platform (PL) attribute ({platform}) + was not one of the valid \
                         values for read group "
                    ),
                    id,
                ));
            }
            Some(_) => {}
        }
    }
    for error in errors {
        if let Some(stop) = report.add(error)? {
            return Ok(Some(stop));
        }
    }
    Ok(None)
}

/// An error whose read name slot holds a read group ID. The slot prints a
/// name's bytes one Java character each; an ID with a character beyond
/// U+00FF (SAM text) has no such bytes and goes into the message behind the
/// same `Read name <id>, `, which prints the same line.
fn named(kind: Type, message: &str, id: &str) -> ValidationError {
    match java_bytes(id) {
        Some(bytes) => ValidationError::new(kind, message).named(bytes),
        None => ValidationError::new(kind, format!("Read name {id}, {message}")),
    }
}

/// The one-byte Java characters of `text`, `None` when one is above U+00FF.
pub fn java_bytes(text: &str) -> Option<Vec<u8>> {
    text.chars()
        .map(|c| u8::try_from(u32::from(c)).ok())
        .collect()
}

/// `SAMSequenceRecord.toString`.
fn sequence_text(index: usize, sequence: &Sequence) -> String {
    let attribute = |key: &str| {
        sequence
            .attributes
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    };
    format!(
        "SAMSequenceRecord(name={},length={},dict_index={index},assembly={},alternate_names=[{}])",
        sequence.name,
        sequence.length,
        attribute("AS").unwrap_or("null"),
        alternative_names(attribute("AN")).join(", ")
    )
}

/// `getAlternativeSequenceNames`: `String.split(",")` (trailing empty
/// strings dropped) into a `LinkedHashSet` (the first of a repeated name
/// kept, in its place).
fn alternative_names(tag: Option<&str>) -> Vec<&str> {
    let Some(tag) = tag else {
        return Vec::new();
    };
    let mut parts: Vec<&str> = tag.split(',').collect();
    while parts.len() > 1 && parts.last() == Some(&"") {
        parts.pop();
    }
    if parts == [""] && tag.contains(',') {
        parts.clear();
    }
    let mut seen = HashSet::new();
    parts.retain(|name| seen.insert(*name));
    parts
}

/// `SAMSequenceDictionary.isSameDictionary` of the file's dictionary against
/// the reference's: each file sequence against the reference's at its index
/// (`isSameSequence`), then no reference sequence left over. An `Err` is
/// `BigInteger`'s `NumberFormatException` for an `M5` that is not
/// hexadecimal.
pub fn is_same_dictionary(file: &[Sequence], reference: &[Sequence]) -> Result<bool, String> {
    for (index, sequence) in file.iter().enumerate() {
        match reference.get(index) {
            None => return Ok(false),
            Some(other) if !same_sequence(other, sequence)? => return Ok(false),
            Some(_) => {}
        }
    }
    Ok(reference.len() == file.len())
}

/// `SAMSequenceRecord.isSameSequence` of two records at one index: lengths
/// equal unless one is 0; with an `M5` on both, the two as hexadecimal
/// numbers; else the names, or one's name among the other's alternate names.
fn same_sequence(this: &Sequence, that: &Sequence) -> Result<bool, String> {
    if this.length != 0 && that.length != 0 && this.length != that.length {
        return Ok(false);
    }
    let attribute = |s: &'_ Sequence, key: &str| -> Option<String> {
        s.attributes
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.clone())
    };
    if let (Some(a), Some(b)) = (attribute(this, "M5"), attribute(that, "M5")) {
        return Ok(hex_value(&a)? == hex_value(&b)?);
    }
    if this.name == that.name {
        return Ok(true);
    }
    let (this_an, that_an) = (attribute(this, "AN"), attribute(that, "AN"));
    Ok(
        alternative_names(this_an.as_deref()).contains(&that.name.as_str())
            || alternative_names(that_an.as_deref()).contains(&this.name.as_str()),
    )
}
