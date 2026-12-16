//! `Gff3Codec` at `DecodeDepth.SHALLOW` and its `canDecode`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use super::url::url_decode;
use super::{Feature, GFF3_EXTENSIONS, GffError, MAX_LINE_BYTES, SequenceRegion, Strand};
use crate::java;
use crate::text_input::{LineReader, is_java_space, split_java_spaces};

/// The message of `toDirective(null)`: `canDecode` on an empty file.
const NULL_LINE: &str =
    "Cannot invoke \"java.lang.CharSequence.length()\" because \"this.text\" is null";

/// The decoding state of one GFF3 file.
pub struct Codec<'w> {
    comments: Vec<String>,
    regions: Vec<SequenceRegion>,
    /// Region index by contig, and the region's circular flag.
    region_index: HashMap<String, (usize, bool)>,
    reached_fasta: bool,
    line: u64,
    warn: Box<dyn FnMut(&str) + 'w>,
}

/// A `##` line, as `Gff3Directive.toDirective` names it.
enum Directive {
    Version,
    SequenceRegion,
    Flush,
    Fasta,
}

impl<'w> Codec<'w> {
    /// A codec whose `WARN` lines (`ignoring directive <line>`) go to
    /// `warn`.
    pub fn new(warn: impl FnMut(&str) + 'w) -> Self {
        Self {
            comments: Vec::new(),
            regions: Vec::new(),
            region_index: HashMap::new(),
            reached_fasta: false,
            line: 0,
            warn: Box::new(warn),
        }
    }

    /// `decode` on the next line of the file: the feature it holds, if
    /// any.
    pub fn decode_line(&mut self, line: &str) -> Result<Option<Feature>, GffError> {
        self.line += 1;
        if self.reached_fasta {
            return Ok(None);
        }
        if line.starts_with('>') {
            self.reached_fasta = true;
            return Ok(None);
        }
        if let Some(comment) = line.strip_prefix('#')
            && !comment.starts_with('#')
        {
            self.comments.push(comment.to_owned());
            return Ok(None);
        }
        if line.starts_with("##") {
            match directive(line) {
                None => (self.warn)(&format!("ignoring directive {line}")),
                Some(Directive::Version | Directive::Flush) => {}
                Some(Directive::Fasta) => self.reached_fasta = true,
                Some(Directive::SequenceRegion) => self.sequence_region(line)?,
            }
            return Ok(None);
        }
        let feature = parse_line(line, self.line)?;
        self.validate(&feature)?;
        Ok(Some(feature))
    }

    /// `getCommentTexts`: each comment's text after its `#`, in file order.
    pub fn comments(&self) -> &[String] {
        &self.comments
    }

    /// `getSequenceRegions`, in the order they were read.
    pub fn sequence_regions(&self) -> &[SequenceRegion] {
        &self.regions
    }

    /// The `SEQUENCE_REGION_DIRECTIVE` decode and its duplicate check.
    fn sequence_region(&mut self, line: &str) -> Result<(), GffError> {
        let fields = split_java_spaces(line);
        let field = |i: usize| {
            fields.get(i).copied().ok_or_else(|| {
                GffError::Raw(format!(
                    "Index {i} out of bounds for length {}",
                    fields.len()
                ))
            })
        };
        let contig = url_decode(field(1)?).map_err(GffError::Raw)?;
        let int = |text: &str| {
            java::parse_integer(text, 32)
                .map(|n| n as i32)
                .map_err(GffError::Number)
        };
        let start = int(field(2)?)?;
        let end = int(field(3)?)?;
        if self.region_index.contains_key(&contig) {
            return Err(GffError::Tribble(format!(
                "directive for sequence-region {contig} included more than once."
            )));
        }
        self.region_index
            .insert(contig.clone(), (self.regions.len(), false));
        self.regions.push(SequenceRegion { contig, start, end });
        Ok(())
    }

    /// `validateFeature`: a landmark sets its region's circular flag; a
    /// feature must lie inside a linear region, or overlap a circular one.
    fn validate(&mut self, feature: &Feature) -> Result<(), GffError> {
        let Some(entry) = self.region_index.get_mut(&feature.contig) else {
            return Ok(());
        };
        let region = &self.regions[entry.0];
        if feature.start == region.start && feature.end == region.end {
            entry.1 = single(feature.attribute("Is_circular"))?
                .is_some_and(|v| v.eq_ignore_ascii_case("true"));
        }
        let inside = if entry.1 {
            feature.start <= region.end && region.start <= feature.end
        } else {
            region.start <= feature.start && feature.end <= region.end
        };
        if inside {
            Ok(())
        } else {
            Err(GffError::Tribble(format!(
                "feature at {}:{}-{} not contained in specified sequence region ({}:{}-{}",
                feature.contig, feature.start, feature.end, region.contig, region.start, region.end
            )))
        }
    }
}

/// `extractSingleAttribute`.
fn single(values: &[String]) -> Result<Option<&str>, GffError> {
    match values {
        [] => Ok(None),
        [one] => Ok(Some(one)),
        _ => Err(GffError::Tribble(
            "Attribute has multiple values when only one expected".to_owned(),
        )),
    }
}

/// Java's `.` outside `DOTALL`: anything but a line terminator.
fn is_line_terminator(c: char) -> bool {
    matches!(c, '\n' | '\r' | '\u{85}' | '\u{2028}' | '\u{2029}')
}

/// `Gff3Directive.toDirective`: the four patterns, each matched against
/// the whole line.
fn directive(line: &str) -> Option<Directive> {
    if is_version_line(line) {
        Some(Directive::Version)
    } else if is_sequence_region_line(line) {
        Some(Directive::SequenceRegion)
    } else if line == "###" {
        Some(Directive::Flush)
    } else if line == "##FASTA" {
        Some(Directive::Fasta)
    } else {
        None
    }
}

/// `##gff-version\s+3(?:\.\d*)*$`.
fn is_version_line(line: &str) -> bool {
    let Some(rest) = line.strip_prefix("##gff-version") else {
        return false;
    };
    let version = rest.trim_start_matches(is_java_space);
    if version.len() == rest.len() {
        return false;
    }
    match version.strip_prefix('3') {
        Some(tail) => {
            tail.is_empty()
                || (tail.starts_with('.') && tail.bytes().all(|b| b == b'.' || b.is_ascii_digit()))
        }
        None => false,
    }
}

/// `##sequence-region\s+.+ \d+ \d+$`: after the keyword, a space then
/// at least one more character up to ` <digits> <digits>` at the end, no
/// line terminator among them.
fn is_sequence_region_line(line: &str) -> bool {
    let Some(rest) = line.strip_prefix("##sequence-region") else {
        return false;
    };
    let digits = |text: &str| -> Option<usize> {
        let n = text.len() - text.trim_end_matches(|c: char| c.is_ascii_digit()).len();
        (n > 0).then_some(n)
    };
    let Some(end_digits) = digits(rest) else {
        return false;
    };
    let Some(rest) = rest[..rest.len() - end_digits].strip_suffix(' ') else {
        return false;
    };
    let Some(start_digits) = digits(rest) else {
        return false;
    };
    let Some(head) = rest[..rest.len() - start_digits].strip_suffix(' ') else {
        return false;
    };
    let mut chars = head.chars();
    chars.next().is_some_and(is_java_space)
        && head.chars().count() >= 2
        && !head.chars().any(is_line_terminator)
}

/// `Gff3Codec.parseLine`, then `Gff3BaseData`'s `ID` and `Name` checks.
fn parse_line(line: &str, number: u64) -> Result<Feature, GffError> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() != 9 {
        return Err(GffError::Tribble(format!(
            "Found an invalid number of columns in the given Gff3 file at line + {number} - Given: {} Expected: 9 : {line}",
            fields.len()
        )));
    }
    let number_error = || {
        GffError::Tribble(format!(
            "Cannot read integer value for start/end position from line {number}.  Line is: {line}"
        ))
    };
    let int = |text: &str| {
        java::parse_integer(text, 32)
            .map(|n| n as i32)
            .map_err(|_| number_error())
    };
    let contig = url_decode(fields[0]).map_err(GffError::Raw)?;
    let source = url_decode(fields[1]).map_err(GffError::Raw)?;
    let kind = url_decode(fields[2]).map_err(GffError::Raw)?;
    let start = int(fields[3])?;
    let end = int(fields[4])?;
    let score = if fields[5] == "." {
        -1.0
    } else {
        java::parse_double(fields[5]).map_err(|_| number_error())?
    };
    let phase = if fields[7] == "." {
        -1
    } else {
        int(fields[7])?
    };
    let strand = Strand::decode(fields[6]);
    let attributes = parse_attributes(fields[8])?;
    let feature = Feature {
        contig,
        source,
        kind,
        start,
        end,
        score,
        strand,
        phase,
        attributes,
    };
    single(feature.attribute("ID"))?;
    single(feature.attribute("Name"))?;
    Ok(feature)
}

/// `parseAttributes`: `.` is none; else `key=v1,v2` pieces split on `;`.
fn parse_attributes(text: &str) -> Result<Vec<(String, Vec<String>)>, GffError> {
    let mut attributes: Vec<(String, Vec<String>)> = Vec::new();
    if text == "." {
        return Ok(attributes);
    }
    for piece in text.split(';') {
        let parts: Vec<&str> = piece.split('=').collect();
        let [key, value] = parts[..] else {
            return Err(GffError::Tribble(format!(
                "Attribute string {text} is invalid"
            )));
        };
        let key = url_decode(java::trim(key)).map_err(GffError::Raw)?;
        let values = java::trim(value)
            .split(',')
            .map(|v| url_decode(java::trim(v)).map_err(GffError::Raw))
            .collect::<Result<Vec<_>, _>>()?;
        match attributes.iter_mut().find(|(k, _)| *k == key) {
            Some(entry) => entry.1 = values,
            None => attributes.push((key, values)),
        }
    }
    Ok(attributes)
}

/// `Gff3Codec.canDecode(path)`: a GFF3 name, a version line first, and a
/// first feature line of 9 fields with integer coordinates and a known
/// strand. An empty file is htsjdk's `NullPointerException`.
pub fn can_decode(path: &Path) -> Result<bool, GffError> {
    let text = path.to_string_lossy();
    if !GFF3_EXTENSIONS.iter().any(|e| text.ends_with(e)) {
        return Ok(false);
    }
    let Ok(file) = File::open(path) else {
        return Ok(false);
    };
    let reader: Box<dyn BufRead> = if text.ends_with(".gz") {
        Box::new(BufReader::new(crate::gzip::GzipReader::new(
            BufReader::new(file),
        )))
    } else {
        Box::new(BufReader::new(file))
    };
    let mut lines = LineReader::new(reader, MAX_LINE_BYTES);
    let mut next = || lines.next_line();
    let mut line = match next() {
        Err(_) => return Ok(false),
        Ok(None) => return Err(GffError::Raw(NULL_LINE.to_owned())),
        Ok(Some(line)) => line,
    };
    if !is_version_line(&line) {
        return Ok(false);
    }
    while line.starts_with('#') {
        line = match next() {
            Ok(Some(line)) => line,
            _ => return Ok(false),
        };
    }
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() != 9 {
        return Ok(false);
    }
    if java::parse_integer(fields[3], 32).is_err() || java::parse_integer(fields[4], 32).is_err() {
        return Ok(false);
    }
    Ok(matches!(fields[6], "+" | "-" | "." | "?"))
}
