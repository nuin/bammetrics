//! `SAMLineParser`, `TextTagCodec.decode`, `TextCigarCodec.decode` and
//! `SAMRecord.isValid`: one SAM text line into a [`RawRecord`].

use std::borrow::Cow;
use std::collections::HashMap;
use std::io;
use std::ops::ControlFlow;
use std::path::Path;
use std::sync::Arc;

use noodles::sam;

use super::{Stringency, invalid, java_bytes};
use crate::bam_raw::{Fields, RawRecord, TagValue, Tags};
use crate::java;
use crate::validate_sam::reader::{CigarElement, CigarOp, Crash, Dictionary};
use crate::validate_sam::rules::{ReadGroups, RecordView, RefIndex, cigar, record::is_valid};
use crate::validate_sam::types::Type;

/// htsjdk's `mFields` array: a line is cut into at most this many fields.
const MAX_FIELDS: usize = 10_000;
const REQUIRED_FIELDS: usize = 11;

const PAIRED: i32 = 0x1;
const PROPER_PAIR: i32 = 0x2;
const UNMAPPED: i32 = 0x4;
const MATE_UNMAPPED: i32 = 0x8;
const MATE_REVERSE: i32 = 0x20;
const FIRST: i32 = 0x40;
const SECOND: i32 = 0x80;
const SECONDARY: i32 = 0x100;
const SUPPLEMENTARY: i32 = 0x800;

/// `TextCigarCodec.decode`: `(length, op)` pairs with op the BAM code
/// (`MIDNSHP=X`), empty for `*`. The error is htsjdk's message.
pub fn parse_cigar(text: &[u8]) -> Result<Vec<(u32, u8)>, String> {
    let mut cigar = Vec::new();
    parse_cigar_into(text, &mut cigar)?;
    Ok(cigar)
}

fn parse_cigar_into(text: &[u8], cigar: &mut Vec<(u32, u8)>) -> Result<(), String> {
    cigar.clear();
    if text == b"*" {
        return Ok(());
    }
    let malformed = || format!("Malformed CIGAR string: {}", String::from_utf8_lossy(text));
    let mut at = 0;
    while at < text.len() {
        if !text[at].is_ascii_digit() {
            return Err(malformed());
        }
        let mut length: u32 = 0;
        while at < text.len() && text[at].is_ascii_digit() {
            length = length
                .wrapping_mul(10)
                .wrapping_add(u32::from(text[at] - b'0'));
            at += 1;
        }
        let op = match text.get(at) {
            Some(b'M') => 0,
            Some(b'I') => 1,
            Some(b'D') => 2,
            Some(b'N') => 3,
            Some(b'S') => 4,
            Some(b'H') => 5,
            Some(b'P') => 6,
            Some(b'=') => 7,
            Some(b'X') => 8,
            Some(other) => return Err(format!("Unrecognized CigarOperator: {other}")),
            None => return Err(malformed()),
        };
        cigar.push((length, op));
        at += 1;
    }
    Ok(())
}

/// The `ADJACENT_INDEL_IN_CIGAR` errors reported for one CIGAR at most.
/// htsjdk reports one per pair of operators, a number that grows with the
/// square of the CIGAR's length.
const MAX_ADJACENT_INDEL_ERRORS: usize = 100;

/// A reference field as `SAMRecord` holds it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reference {
    /// `*`.
    None,
    /// A name of the sequence dictionary: its index.
    Known(i32),
    /// A name the dictionary lacks.
    Unknown,
}

impl Reference {
    /// `getReferenceIndex`.
    fn index(self) -> i32 {
        match self {
            Reference::Known(index) => index,
            _ => -1,
        }
    }
}

/// Why a tag field was not read.
enum TagError {
    /// A `SAMFormatException`: reported by the stringency.
    Format(String),
    /// Any other exception: fatal at every stringency.
    Fatal(String),
}

/// `Long.parseLong`.
fn parse_long(text: &[u8]) -> Option<i64> {
    std::str::from_utf8(text).ok()?.parse().ok()
}

/// `Integer.parseInt`.
fn parse_int(text: &[u8]) -> Option<i32> {
    std::str::from_utf8(text).ok()?.parse().ok()
}

/// `Float.parseFloat`.
fn parse_float(text: &[u8]) -> Option<f32> {
    java::parse_float(std::str::from_utf8(text).ok()?).ok()
}

/// `StringUtil.splitConcatenateExcessTokens(text, [_; 2], delimiter)`: the
/// text before the first delimiter and the rest, `None` when the rest is
/// empty or there is no delimiter.
fn split_two(text: &[u8], delimiter: u8) -> (&[u8], Option<&[u8]>) {
    match text.iter().position(|&b| b == delimiter) {
        Some(at) => {
            let rest = &text[at + 1..];
            (&text[..at], (!rest.is_empty()).then_some(rest))
        }
        None => (text, None),
    }
}

/// `TextTagCodec.covertStringArrayToObject`.
fn parse_array(text: &[u8]) -> Result<TagValue, String> {
    let (kind, values) = split_two(text, b',');
    let &[subtype] = kind else {
        return Err(format!(
            "Unrecognized element type for array tag value: {}",
            String::from_utf8_lossy(kind)
        ));
    };
    // Java's `String.split(",")` drops trailing empty strings.
    let mut items: Vec<&[u8]> = values.map_or_else(Vec::new, |v| v.split(|&b| b == b',').collect());
    while items.last().is_some_and(|item| item.is_empty()) {
        items.pop();
    }
    let count = u32::try_from(items.len()).map_err(|_| "Array tag too long".to_owned())?;
    let mut bytes = Vec::new();
    if subtype == b'f' {
        for item in items {
            let value = parse_float(item).ok_or_else(|| {
                "Array tag of type f should have single-precision floating point value".to_owned()
            })?;
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        return Ok(TagValue::Array(b'f', count, bytes));
    }
    let (min, max, width) = match subtype {
        b'c' => (i64::from(i8::MIN), i64::from(i8::MAX), 1),
        b'C' => (0, i64::from(u8::MAX), 1),
        b's' => (i64::from(i16::MIN), i64::from(i16::MAX), 2),
        b'S' => (0, i64::from(u16::MAX), 2),
        b'i' => (i64::from(i32::MIN), i64::from(i32::MAX), 4),
        b'I' => (0, i64::from(u32::MAX), 4),
        _ => {
            return Err(format!(
                "Unrecognized array tag element type: {}",
                char::from(subtype)
            ));
        }
    };
    for item in items {
        let value = parse_long(item).ok_or_else(|| {
            format!(
                "Array tag of type {} should have integral value",
                char::from(subtype)
            )
        })?;
        if value < min || value > max {
            return Err(format!(
                "Value for element of array tag of type {} is out of allowed range: {value}",
                char::from(subtype)
            ));
        }
        bytes.extend_from_slice(&value.to_le_bytes()[..width]);
    }
    Ok(TagValue::Array(subtype, count, bytes))
}

/// `StringUtil.hexStringToBytes`.
fn parse_hex(text: &[u8]) -> Option<Vec<u8>> {
    if !text.len().is_multiple_of(2) {
        return None;
    }
    let digit = |c: u8| char::from(c).to_digit(16).map(|d| d as u8);
    text.as_chunks::<2>()
        .0
        .iter()
        .map(|pair| Some(digit(pair[0])? << 4 | digit(pair[1])?))
        .collect()
}

/// `TextTagCodec.decode` and `SAMTag.makeBinaryTag`.
fn parse_tag(field: &[u8]) -> Result<([u8; 2], TagValue), TagError> {
    let format = |message: &str| TagError::Format(message.to_owned());
    let (key, rest) = split_two(field, b':');
    let Some(rest) = rest else {
        return Err(TagError::Format(format!(
            "Not enough fields in tag '{}'",
            String::from_utf8_lossy(field)
        )));
    };
    let (kind, value) = split_two(rest, b':');
    let value = value.unwrap_or_default();
    let decoded = match kind {
        b"Z" => TagValue::String(value.to_vec()),
        b"A" => match value {
            &[c] => TagValue::Char(c),
            _ => return Err(format("Tag of type A should have a single-character value")),
        },
        b"i" => {
            let number = parse_long(value)
                .ok_or_else(|| format("Tag of type i should have signed decimal value"))?;
            if number < i64::from(i32::MIN) || number > i64::from(u32::MAX) {
                return Err(TagError::Format(format!(
                    "Integer is out of range for both a 32-bit signed and unsigned integer: {}",
                    String::from_utf8_lossy(value)
                )));
            }
            TagValue::Int(number)
        }
        b"f" => TagValue::Float(parse_float(value).ok_or_else(|| {
            format("Tag of type f should have single-precision floating point value")
        })?),
        b"H" => TagValue::Hex(parse_hex(value).ok_or_else(|| {
            format("Tag of type H should have valid hex string with even number of digits")
        })?),
        b"B" => parse_array(value).map_err(TagError::Format)?,
        other => {
            return Err(TagError::Format(format!(
                "Unrecognized tag type: {}",
                String::from_utf8_lossy(other)
            )));
        }
    };
    let &[first, second] = key else {
        return Err(TagError::Fatal(format!(
            "String tag does not have length() == 2: {}",
            String::from_utf8_lossy(key)
        )));
    };
    Ok(([first, second], decoded))
}

/// `SamFlagField.parseDefault`: decimal, `0x` hexadecimal, `0` octal, or
/// the letter form. `Err(None)` is a `NumberFormatException`.
fn parse_flag(text: &[u8]) -> Result<i32, Option<String>> {
    let radix = |digits: &[u8], radix: u32| {
        std::str::from_utf8(digits)
            .ok()
            .and_then(|digits| i32::from_str_radix(digits, radix).ok())
            .ok_or(None)
    };
    match text {
        [] => Err(Some(
            "Could not determine flag field type; saw an empty flag field".to_owned(),
        )),
        [b'0', b'x' | b'X', digits @ ..] => radix(digits, 16),
        [b'0', _, ..] => radix(text, 8),
        [first, ..] if first.is_ascii_digit() => radix(text, 10),
        _ => {
            let mut flags = 0;
            for &c in text {
                flags |= match c {
                    b'p' => PAIRED,
                    b'P' => PROPER_PAIR,
                    b'u' => UNMAPPED,
                    b'U' => MATE_UNMAPPED,
                    b'r' => 0x10,
                    b'R' => MATE_REVERSE,
                    b'1' => FIRST,
                    b'2' => SECOND,
                    b's' => SECONDARY,
                    b'x' => 0x200,
                    b'd' => 0x400,
                    b'S' => SUPPLEMENTARY,
                    b'f' | b'F' | b'm' | b'M' | b'_' => 0,
                    other => {
                        return Err(Some(format!(
                            "Unknown flag character '{}' in flag '{}'",
                            char::from(other),
                            String::from_utf8_lossy(text)
                        )));
                    }
                };
            }
            Ok(flags)
        }
    }
}

/// `SAMSequenceRecord.truncateSequenceName`: the name up to its first
/// whitespace character.
fn truncate_name(name: &[u8]) -> &[u8] {
    let end = name
        .iter()
        .position(|b| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'))
        .unwrap_or(name.len());
    &name[..end]
}

fn is_valid_base(base: u8) -> bool {
    matches!(
        base.to_ascii_uppercase(),
        b'A' | b'C'
            | b'M'
            | b'G'
            | b'R'
            | b'S'
            | b'V'
            | b'T'
            | b'W'
            | b'Y'
            | b'H'
            | b'K'
            | b'D'
            | b'B'
            | b'N'
            | b'.'
            | b'='
    )
}

/// One line being parsed: the text and number for an error message.
struct Line<'a> {
    stringency: Stringency,
    file_message: &'a str,
    text: &'a [u8],
    number: u64,
}

impl Line<'_> {
    /// `makeErrorString`.
    fn message(&self, reason: &str) -> String {
        let number = if self.number == 0 {
            "unknown".to_owned()
        } else {
            self.number.to_string()
        };
        format!(
            "Error parsing text SAM file. {reason}; {}Line {number}\nLine: {}",
            self.file_message,
            String::from_utf8_lossy(self.text)
        )
    }

    /// `reportFatalErrorParsingLine`.
    fn fatal(&self, reason: &str) -> io::Error {
        invalid(self.message(reason))
    }

    /// `reportErrorParsingLine`: an error under `STRICT`, a warning under
    /// `LENIENT`, nothing under `SILENT`.
    fn report(&self, reason: &str) -> io::Result<()> {
        match self.stringency {
            Stringency::Strict => Err(self.fatal(reason)),
            Stringency::Lenient => {
                crate::note!("Ignoring SAM validation error due to lenient parsing:");
                crate::note!("{}", self.message(reason));
                Ok(())
            }
            Stringency::Silent => Ok(()),
        }
    }

    /// `parseInt`.
    fn int(&self, text: &[u8], column: &str) -> io::Result<i32> {
        parse_int(text).ok_or_else(|| self.fatal(&format!("Non-numeric value in {column} column")))
    }
}

/// The fields of a line as `SAMRecord` holds them before `isValid`.
#[derive(Clone, Debug)]
struct Parsed<'a> {
    name: Cow<'a, [u8]>,
    flags: i32,
    reference: Reference,
    reference_name: Cow<'a, [u8]>,
    start: i32,
    mapq: i32,
    mate: Reference,
    mate_name: Cow<'a, [u8]>,
    mate_start: i32,
    template_length: i32,
    /// `None` for `*`.
    bases: Option<Cow<'a, [u8]>>,
    /// Phred scores; `None` for `*`.
    qualities: Option<Vec<u8>>,
    tags: Tags,
}

impl Parsed<'_> {
    /// The fields with every borrowed text copied.
    fn into_owned(self) -> Parsed<'static> {
        let own = |text: Cow<'_, [u8]>| Cow::Owned(text.into_owned());
        Parsed {
            name: own(self.name),
            flags: self.flags,
            reference: self.reference,
            reference_name: own(self.reference_name),
            start: self.start,
            mapq: self.mapq,
            mate: self.mate,
            mate_name: own(self.mate_name),
            mate_start: self.mate_start,
            template_length: self.template_length,
            bases: self.bases.map(own),
            qualities: self.qualities,
            tags: self.tags,
        }
    }

    fn has(&self, flag: i32) -> bool {
        self.flags & flag != 0
    }

    fn read_len(&self) -> usize {
        self.bases.as_ref().map_or(0, |bases| bases.len())
    }
}

/// A parsed line as `SAMRecord.isValid` reads it.
pub struct SamView<'p, 'a> {
    parsed: &'p Parsed<'a>,
    cigar_text: &'p [u8],
    /// The CIGAR when the line's mapped record has decoded it.
    decoded: Option<&'p [(u32, u8)]>,
}

impl SamView<'_, '_> {
    fn reference(reference: Reference, name: &[u8]) -> RefIndex {
        match reference {
            Reference::None => RefIndex::Star,
            Reference::Known(index) => RefIndex::Known(index),
            Reference::Unknown => RefIndex::Unknown(name.to_vec()),
        }
    }
}

fn elements(cigar: &[(u32, u8)]) -> Result<Vec<CigarElement>, Crash> {
    cigar
        .iter()
        .map(|&(len, op)| {
            Ok(CigarElement {
                len,
                op: CigarOp::from_code(u32::from(op))?,
            })
        })
        .collect()
}

impl RecordView for SamView<'_, '_> {
    fn flag(&self) -> u16 {
        self.parsed.flags as u16
    }

    fn ref_index(&self) -> RefIndex {
        Self::reference(self.parsed.reference, &self.parsed.reference_name)
    }

    fn pos(&self) -> i32 {
        self.parsed.start
    }

    fn mapq(&self) -> i32 {
        self.parsed.mapq
    }

    fn mate_ref_index(&self) -> RefIndex {
        Self::reference(self.parsed.mate, &self.parsed.mate_name)
    }

    fn mate_pos(&self) -> i32 {
        self.parsed.mate_start
    }

    fn tlen(&self) -> i64 {
        i64::from(self.parsed.template_length)
    }

    /// `getCigarLength`, which decodes the text when it is not decoded yet.
    fn cigar_len(&self) -> Result<usize, Crash> {
        match self.decoded {
            Some(cigar) => Ok(cigar.len()),
            None => self.cigar().map(|cigar| cigar.len()),
        }
    }

    /// `TextCigarCodec.decode`, as `getCigar` decodes the text on first use.
    fn cigar(&self) -> Result<Vec<CigarElement>, Crash> {
        match self.decoded {
            Some(cigar) => elements(cigar),
            None => {
                let cigar = parse_cigar(&java_bytes(self.cigar_text)).map_err(|message| Crash {
                    message,
                    in_loop: false,
                    swallowable: false,
                })?;
                elements(&cigar)
            }
        }
    }

    fn read_len(&self) -> usize {
        self.parsed.read_len()
    }

    fn quals_len(&self) -> Option<usize> {
        self.parsed.qualities.as_ref().map(Vec::len)
    }

    fn rg(&self) -> Result<Option<Vec<u8>>, Crash> {
        match self.parsed.tags.get(*b"RG") {
            Some(TagValue::String(id)) => Ok(Some(id.clone())),
            Some(_) => Err(Crash {
                message: "the RG tag is not a string (java.lang.ClassCastException)".to_owned(),
                in_loop: false,
                swallowable: false,
            }),
            None => Ok(None),
        }
    }
}

/// `SAMLineParser` for one file: the sequence dictionary and read groups
/// of its header, and the stringency.
pub struct LineParser {
    stringency: Stringency,
    /// `File <path>; `, empty without a file.
    file_message: Arc<str>,
    references: HashMap<Vec<u8>, i32>,
    /// The dictionary as `SAMRecord.isValid` reads it.
    dictionary: Dictionary,
    read_groups: ReadGroups,
    /// The CIGAR of the line being parsed, once [`LineParser::decode_cigar`]
    /// has run for it.
    cigar: Vec<(u32, u8)>,
    cigar_decoded: bool,
}

impl LineParser {
    /// `file` is named in error messages, as htsjdk names the `File`.
    pub fn new(header: &sam::Header, stringency: Stringency, file: Option<&Path>) -> Self {
        let references = header
            .reference_sequences()
            .keys()
            .enumerate()
            .map(|(index, name)| (java_bytes(name).into_owned(), index as i32))
            .collect();
        let read_groups = ReadGroups::from_ids(
            header
                .read_groups()
                .keys()
                .map(|id| java_bytes(id).into_owned()),
        );
        let dictionary = Dictionary {
            names: header
                .reference_sequences()
                .keys()
                .map(|name| String::from_utf8_lossy(name).into_owned())
                .collect(),
            lengths: header
                .reference_sequences()
                .values()
                .map(|map| i32::try_from(usize::from(map.length())).unwrap_or(i32::MAX))
                .collect(),
        };
        Self {
            stringency,
            file_message: file
                .map_or_else(String::new, |f| format!("File {}; ", f.display()))
                .into(),
            references,
            dictionary,
            read_groups,
            cigar: Vec::new(),
            cigar_decoded: false,
        }
    }

    /// The parser of a header decoded as htsjdk decodes it (`ValidateSamFile`,
    /// W30): the dictionary's names and lengths in `@SQ` order, the read
    /// group IDs, no file named in messages.
    pub fn from_dictionary(
        dictionary: &Dictionary,
        read_groups: ReadGroups,
        stringency: Stringency,
    ) -> Self {
        let references = dictionary
            .names
            .iter()
            .enumerate()
            .map(|(index, name)| (super::held_bytes(name.as_bytes()), index as i32))
            .collect();
        Self {
            stringency,
            file_message: "".into(),
            references,
            dictionary: dictionary.clone(),
            read_groups,
            cigar: Vec::new(),
            cigar_decoded: false,
        }
    }

    /// `TextCigarCodec.decode` of the line's CIGAR, once per line.
    fn decode_cigar(&mut self, text: &[u8]) -> io::Result<()> {
        if !self.cigar_decoded {
            parse_cigar_into(&java_bytes(text), &mut self.cigar).map_err(invalid)?;
            self.cigar_decoded = true;
        }
        Ok(())
    }

    /// `resolveIndexFromName`.
    fn resolve(&self, name: &[u8]) -> Reference {
        if name == b"*" {
            return Reference::None;
        }
        self.references
            .get(name)
            .map_or(Reference::Unknown, |&index| Reference::Known(index))
    }

    /// `validateReferenceName`.
    fn validate_reference(&self, line: &Line<'_>, name: &[u8], field: &str) -> io::Result<()> {
        if name == b"=" {
            if field == "MRNM" {
                return Ok(());
            }
            line.report(&format!("= is not a valid value for {field} field."))?;
        }
        if !self.references.is_empty() && !self.references.contains_key(name) {
            line.report(&format!(
                "{field} '{}' not found in any SQ record",
                String::from_utf8_lossy(name)
            ))?;
        }
        Ok(())
    }

    /// `parseLine`: the record of `line` (without its line end), or the
    /// error htsjdk raises for it. `line_number` is 1-based; 0 for unknown.
    pub fn parse(&mut self, line: &[u8], line_number: u64) -> io::Result<RawRecord> {
        let file_message = Arc::clone(&self.file_message);
        let at = Line {
            stringency: self.stringency,
            file_message: &file_message,
            text: line,
            number: line_number,
        };
        let parsed = self.parse_line(&at, line)?;
        self.encode(&at, &parsed.0, parsed.1)
    }

    /// `parseLine` of `line` into a [`TextRecord`] that keeps what a BAM
    /// record cannot hold (a `MAPQ` over 255, a reference name the
    /// dictionary lacks, a `QUAL` of another length than `SEQ`), with the
    /// CIGAR text and its decoded form, `None` when it does not decode
    /// (`ValidateSamFile` at `SILENT`, W30).
    pub fn parse_fields(&mut self, line: &[u8], line_number: u64) -> Result<TextRecord, LineError> {
        let file_message = Arc::clone(&self.file_message);
        let at = Line {
            stringency: self.stringency,
            file_message: &file_message,
            text: line,
            number: line_number,
        };
        let (parsed, cigar_text) = self.parse_line(&at, line).map_err(LineError::of)?;
        let cigar = parse_cigar(&java_bytes(cigar_text)).ok();
        Ok(TextRecord {
            parsed: parsed.into_owned(),
            cigar_text: cigar_text.to_vec(),
            cigar,
        })
    }

    /// The fields of `line` and its CIGAR text, checked at the stringency.
    fn parse_line<'a>(
        &mut self,
        at: &Line<'_>,
        line: &'a [u8],
    ) -> io::Result<(Parsed<'a>, &'a [u8])> {
        let mut fields: Vec<&[u8]> = line
            .splitn(MAX_FIELDS + 1, |&b| b == b'\t')
            .take(MAX_FIELDS)
            .collect();
        // `StringUtil.split` drops an empty last token.
        if fields.len() > 1 && fields.last().is_some_and(|field| field.is_empty()) {
            fields.pop();
        }
        if fields.len() < REQUIRED_FIELDS {
            return Err(at.fatal("Not enough fields"));
        }
        if fields.len() == MAX_FIELDS {
            at.report("Too many fields in SAM text record.")?;
        }
        for (i, field) in fields.iter().enumerate() {
            if field.is_empty() {
                at.report(&format!("Empty field at position {i} (zero-based)"))?;
            }
        }
        self.cigar_decoded = false;
        let parsed = self.fields(at, &fields)?;
        if self.stringency != Stringency::Silent {
            self.validate(at, &parsed, fields[5])?;
        }
        Ok((parsed, fields[5]))
    }

    /// The eleven mandatory fields and the tags, with the checks
    /// `parseLine` makes on the way.
    fn fields<'a>(&self, at: &Line<'_>, fields: &[&'a [u8]]) -> io::Result<Parsed<'a>> {
        let flags = parse_flag(fields[1]).map_err(|e| match e {
            None => at.fatal("Non-numeric value in FLAG column"),
            Some(message) => at.fatal(&format!("Error in FLAG column: {message}")),
        })?;
        let unmapped = flags & UNMAPPED != 0;
        let paired = flags & PAIRED != 0;

        let mut reference = Reference::None;
        let mut reference_name = Cow::Borrowed(b"*".as_slice());
        if fields[2] != b"*" {
            let name = match java_bytes(fields[2]) {
                Cow::Borrowed(name) => Cow::Borrowed(truncate_name(name)),
                Cow::Owned(name) => Cow::Owned(truncate_name(&name).to_vec()),
            };
            self.validate_reference(at, &name, "RNAME")?;
            reference = self.resolve(&name);
            reference_name = name;
        } else if !unmapped {
            at.report("RNAME is not specified but flags indicate mapped")?;
        }

        let start = at.int(fields[3], "POS")?;
        let mapq = at.int(fields[4], "MAPQ")?;
        let cigar = fields[5];
        if reference_name.as_ref() != b"*" {
            if start == 0 {
                at.report("POS must be non-zero if RNAME is specified")?;
            }
            if !unmapped && cigar == b"*" {
                at.report("CIGAR must not be '*' if RNAME is specified")?;
            }
        } else {
            if start != 0 {
                at.report("POS must be zero if RNAME is not specified")?;
            }
            if mapq != 0 {
                at.report("MAPQ must be zero if RNAME is not specified")?;
            }
            if cigar != b"*" {
                at.report("CIGAR must be '*' if RNAME is not specified")?;
            }
        }

        let mut mate = Reference::None;
        let mut mate_name = Cow::Borrowed(b"*".as_slice());
        if fields[6] == b"*" {
            if paired && flags & MATE_UNMAPPED == 0 {
                at.report("MRNM not specified but flags indicate mate mapped")?;
            }
        } else {
            if !paired {
                at.report("MRNM specified but flags indicate unpaired")?;
            }
            if fields[6] == b"=" {
                mate = reference;
                mate_name = reference_name.clone();
            } else {
                let name = match java_bytes(fields[6]) {
                    Cow::Borrowed(name) => Cow::Borrowed(truncate_name(name)),
                    Cow::Owned(name) => Cow::Owned(truncate_name(&name).to_vec()),
                };
                self.validate_reference(at, &name, "MRNM")?;
                mate = self.resolve(&name);
                mate_name = name;
            }
        }

        let mate_start = at.int(fields[7], "MPOS")?;
        let template_length = at.int(fields[8], "ISIZE")?;
        if mate_name.as_ref() != b"*" {
            if mate_start == 0 {
                at.report("MPOS must be non-zero if MRNM is specified")?;
            }
        } else {
            if mate_start != 0 {
                at.report("MPOS must be zero if MRNM is not specified")?;
            }
            if template_length != 0 {
                at.report("ISIZE must be zero if MRNM is not specified")?;
            }
        }

        let bases = if fields[9] == b"*" {
            None
        } else {
            let bases = java_bytes(fields[9]);
            if !bases.iter().copied().all(is_valid_base) {
                at.report("Invalid character in read bases")?;
            }
            Some(bases)
        };
        let qualities = if fields[10] == b"*" {
            None
        } else {
            if bases.is_none() {
                at.report("QUAL should not be specified if SEQ is not specified")?;
            }
            // `getReadString` of a record without bases is `*`: length 1.
            let read_string_len = bases.as_ref().map_or(1, |b| b.len());
            let quals = java_bytes(fields[10]);
            if read_string_len != quals.len() {
                at.report("length(QUAL) != length(SEQ)")?;
            }
            // `fastqToPhred` tests the character, so one outside ASCII
            // fails whatever its low byte is.
            if let Some(bad) = String::from_utf8_lossy(fields[10])
                .chars()
                .find(|c| !('!'..='~').contains(c))
            {
                return Err(invalid(format!("Invalid fastq character: {bad}")));
            }
            Some(quals.iter().map(|q| q - 33).collect())
        };

        let mut tags = Vec::with_capacity(fields.len() - REQUIRED_FIELDS);
        for field in &fields[REQUIRED_FIELDS..] {
            match parse_tag(&java_bytes(field)) {
                Ok(tag) => tags.push(tag),
                Err(TagError::Format(message)) => at.report(&message)?,
                Err(TagError::Fatal(message)) => return Err(invalid(message)),
            }
        }
        let tags = Tags::from_unsorted(tags);

        Ok(Parsed {
            name: java_bytes(fields[0]),
            flags,
            reference,
            reference_name,
            start,
            mapq,
            mate,
            mate_name,
            mate_start,
            template_length,
            bases,
            qualities,
            tags,
        })
    }

    /// `SAMRecord.getCigar` of a mapped record under `STRICT` or
    /// `LENIENT`: decode, then `validateCigar` (`validate_sam::rules::cigar`,
    /// the one copy), whose errors do not go through the line parser's
    /// report. At most [`MAX_ADJACENT_INDEL_ERRORS`] adjacent-indel warnings
    /// are reported.
    fn validate_cigar(&mut self, parsed: &Parsed<'_>, text: &[u8]) -> io::Result<()> {
        self.decode_cigar(text)?;
        let cigar = cigar::elements(&self.cigar);
        let reference = match parsed.reference {
            Reference::Known(index) => RefIndex::Known(index),
            Reference::None => RefIndex::Star,
            Reference::Unknown => RefIndex::Unknown(parsed.reference_name.to_vec()),
        };
        let mut adjacent = 0;
        let mut errors: Vec<(Type, String)> = Vec::new();
        let _: ControlFlow<()> = cigar::each_validate_error(
            &cigar,
            &reference,
            parsed.start,
            &self.dictionary,
            cigar::READ_CIGAR,
            &mut |kind, message, times| {
                let mut times = times as usize;
                if kind == Type::ADJACENT_INDEL_IN_CIGAR {
                    times = times.min(MAX_ADJACENT_INDEL_ERRORS - adjacent);
                    adjacent += times;
                }
                errors.extend((0..times).map(|_| (kind, message.to_owned())));
                ControlFlow::Continue(())
            },
        );
        for (kind, message) in errors {
            let text = format!(
                "{}::{}:Read name {}, {message}",
                kind.severity().name(),
                kind.name(),
                String::from_utf8_lossy(&parsed.name)
            );
            if self.stringency == Stringency::Strict {
                return Err(invalid(format!("SAM validation error: {text}")));
            }
            crate::note!("Ignoring SAM validation error: {text}");
        }
        Ok(())
    }

    /// `SAMRecord.isValid` (`validate_sam::rules::record::is_valid`, the
    /// one copy), each error reported in order. A mapped record's
    /// `getCigarLength` decodes and checks its CIGAR first (`getCigar` under
    /// `STRICT` or `LENIENT`); no error is reported before that, so it may run
    /// ahead of the list.
    fn validate(&mut self, at: &Line<'_>, parsed: &Parsed<'_>, cigar: &[u8]) -> io::Result<()> {
        if !parsed.has(UNMAPPED) {
            self.validate_cigar(parsed, cigar)?;
        }
        let view = SamView {
            parsed,
            cigar_text: cigar,
            decoded: self.cigar_decoded.then_some(self.cigar.as_slice()),
        };
        let errors = is_valid(&view, &self.dictionary, &self.read_groups)
            .map_err(|crash| invalid(crash.message))?;
        errors.iter().try_for_each(|(_, error)| at.report(error))
    }

    /// The BAM bytes of the record.
    fn encode(
        &mut self,
        at: &Line<'_>,
        parsed: &Parsed<'_>,
        cigar: &[u8],
    ) -> io::Result<RawRecord> {
        self.decode_cigar(cigar)?;
        let bases: &[u8] = parsed.bases.as_deref().unwrap_or_default();
        if parsed
            .qualities
            .as_ref()
            .is_some_and(|quals| quals.len() != bases.len())
        {
            return Err(at.fatal("length(QUAL) != length(SEQ), which a BAM record cannot hold"));
        }
        RawRecord::from_fields(&Fields {
            name: &parsed.name,
            flags: parsed.flags as u16,
            reference_id: parsed.reference.index(),
            alignment_start: parsed.start,
            mapping_quality: parsed.mapq as u8,
            cigar: &self.cigar,
            mate_reference_id: parsed.mate.index(),
            mate_alignment_start: parsed.mate_start,
            template_length: parsed.template_length,
            bases,
            qualities: parsed.qualities.as_deref(),
            tags: &parsed.tags,
        })
        .map_err(|e| at.fatal(&e.to_string()))
    }
}

/// Why [`LineParser::parse_fields`] gave no record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LineError {
    /// `reportFatalErrorParsingLine`: a `SAMFormatException`.
    Format(String),
    /// Any other exception: `Invalid fastq character` (`fastqToPhred`), a
    /// tag name that is not two characters (`makeBinaryTag`).
    Other(String),
}

impl LineError {
    /// The class of an error the line parser raised: every
    /// `reportFatalErrorParsingLine` message starts with `makeErrorString`'s
    /// text, and no other error does.
    fn of(error: io::Error) -> Self {
        let message = error.to_string();
        if message.starts_with("Error parsing text SAM file. ") {
            LineError::Format(message)
        } else {
            LineError::Other(message)
        }
    }
}

/// One SAM text record as `SAMLineParser` sets its fields at `SILENT`,
/// before anything decodes the CIGAR: the fields as written (a `MAPQ` over
/// 255, a reference name the header lacks, any `QUAL` length), the bases
/// and qualities as htsjdk holds them, the tags in htsjdk's order.
#[derive(Clone, Debug)]
pub struct TextRecord {
    parsed: Parsed<'static>,
    cigar_text: Vec<u8>,
    /// `TextCigarCodec.decode` of the text, `None` when it throws.
    cigar: Option<Vec<(u32, u8)>>,
}

impl TextRecord {
    /// The record as `SAMRecord.isValid` reads it.
    pub fn view(&self) -> SamView<'_, 'static> {
        SamView {
            parsed: &self.parsed,
            cigar_text: &self.cigar_text,
            decoded: self.cigar.as_deref(),
        }
    }

    /// `getReadName`, one byte per Java character.
    pub fn name(&self) -> &[u8] {
        &self.parsed.name
    }

    pub fn flag(&self) -> u16 {
        self.parsed.flags as u16
    }

    /// `getReferenceIndex`: -1 for `*` and for a name the header lacks.
    pub fn reference_index(&self) -> i32 {
        self.parsed.reference.index()
    }

    /// `getMateReferenceIndex`.
    pub fn mate_reference_index(&self) -> i32 {
        self.parsed.mate.index()
    }

    /// `getReadBases`, `None` for `*`.
    pub fn bases(&self) -> Option<&[u8]> {
        self.parsed.bases.as_deref()
    }

    /// `getBaseQualities` as phred scores, `None` for `*`.
    pub fn qualities(&self) -> Option<&[u8]> {
        self.parsed.qualities.as_deref()
    }

    /// The tags, in htsjdk's order, the last value of a repeated tag kept
    /// (`setAttribute`).
    pub fn tags(&self) -> &Tags {
        &self.parsed.tags
    }

    /// The BAM record htsjdk would encode: an error for what a BAM record
    /// cannot hold.
    pub fn raw_record(&self) -> Result<RawRecord, String> {
        let cigar = self.cigar.as_deref().ok_or_else(|| {
            format!(
                "Malformed CIGAR string: {}",
                String::from_utf8_lossy(&self.cigar_text)
            )
        })?;
        let parsed = &self.parsed;
        let bases: &[u8] = parsed.bases.as_deref().unwrap_or_default();
        if parsed
            .qualities
            .as_ref()
            .is_some_and(|q| q.len() != bases.len())
            || !(0..=255).contains(&parsed.mapq)
        {
            return Err("a record a BAM cannot hold".to_owned());
        }
        RawRecord::from_fields(&Fields {
            name: &parsed.name,
            flags: parsed.flags as u16,
            reference_id: parsed.reference.index(),
            alignment_start: parsed.start,
            mapping_quality: parsed.mapq as u8,
            cigar,
            mate_reference_id: parsed.mate.index(),
            mate_alignment_start: parsed.mate_start,
            template_length: parsed.template_length,
            bases,
            qualities: parsed.qualities.as_deref(),
            tags: &parsed.tags,
        })
        .map_err(|error| error.to_string())
    }
}
