//! SAM text input of `ValidateSamFile` (wave W30, ruling R24): htsjdk 5.0.0's
//! `SAMTextReader` at `SILENT`, as `ValidateSamFile` opens it, plain or in gzip
//! members (gzip or BGZF; `pass.rs` decompresses the same way). Plain SAM text
//! with an index beside it is an exception at open ([`text_index_crash`], W31).
//!
//! The header is every leading line that starts with `@`, decoded as UTF-8
//! and handed to [`super::header::decode`]; its codec errors carry no `File`
//! slot (the 4-argument `SAMTextReader` constructor reads the header before it
//! sets its file). Each record line goes through
//! `sam_text::LineParser::parse_fields` at `SILENT`: `reportErrorParsingLine`
//! drops every error, and `isValid` runs only in the validator, so a SAM text
//! record meets the BAM steps over a [`TextRecord`] (MAPQ over 255, a
//! reference name the header lacks, a `QUAL` of another length kept).
//!
//! `SAMTextReader.RecordIterator.next` parses the current line and, in a
//! `finally`, reads the next raw line: no record is parsed ahead. A
//! `SAMFormatException` (`reportFatalErrorParsingLine`: too few fields, a
//! number that does not parse) on record N therefore leaves N - 1 records
//! validated, and Picard prints `SAMFormatException on record <N-1>1` (`01` for
//! record 1); any other exception (`Invalid fastq character`, a read failure of
//! the next line, a gzip member cut short) ends the run with no line. A read
//! failure of the next line loses the record just parsed, as the `finally`
//! throws over it.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use super::header;
use super::reader::{Crash, Dictionary, Event, OpenFailure, Opened, Tag, TagValue};
use super::rules::{ReadGroups, ValidatorRecord};
use crate::bam_raw::{self, RawRecord};
use crate::gzip::GzipReader;
use crate::sam_text::{LineError, LineParser, LineReader, SamView, Stringency, TextRecord};

#[cfg(test)]
mod tests;

/// Bytes of SAM text buffered.
const BUFFER: usize = 1 << 16;

/// The SAM text reader of the validator.
pub struct TextReader {
    lines: LineReader<Box<dyn BufRead>>,
    parser: LineParser,
    /// The raw line `advanceLine` read and its line number; `None` at the end.
    pending: Option<(Vec<u8>, u64)>,
    /// Records parsed and handed on: Picard's `progress.getCount()` when a
    /// record fails to parse.
    count: u64,
}

/// An exception at open: exit -1, nothing printed.
fn crash(message: impl Into<String>) -> OpenFailure {
    OpenFailure::Crash(Crash::other(message))
}

impl TextReader {
    /// Open the SAM text at `path` (`gzip`: in gzip members) and read its
    /// header and its first record line.
    pub fn open(path: &Path, gzip: bool) -> Result<(TextReader, Opened), OpenFailure> {
        let file = File::open(path).map_err(|e| crash(format!("{}: {e}", path.display())))?;
        let inner: Box<dyn BufRead> = if gzip {
            Box::new(BufReader::with_capacity(
                BUFFER,
                GzipReader::new(BufReader::new(file)),
            ))
        } else {
            Box::new(BufReader::with_capacity(BUFFER, file))
        };
        let mut lines = LineReader::new(inner);
        let io = |e: std::io::Error| crash(e.to_string());
        // The header lines, decoded as `BufferedLineReader` decodes them.
        let mut text = String::new();
        let mut fields_left = crate::interval_ops::MAX_HEADER_FIELDS;
        let mut line = Vec::new();
        while lines.peek().map_err(io)? == Some(b'@') {
            lines.read_line(&mut line).map_err(io)?;
            // The cap `decode_collecting` applies, before the text is held.
            let fields = 1 + line.iter().filter(|&&b| b == b'\t').count();
            fields_left = fields_left.checked_sub(fields).ok_or_else(|| {
                crash(format!(
                    "the header holds more than {} lines and fields, the most read",
                    crate::interval_ops::MAX_HEADER_FIELDS
                ))
            })?;
            text.push_str(&String::from_utf8_lossy(&line));
            text.push('\n');
        }
        let decoded = header::decode(&text).map_err(OpenFailure::Crash)?;
        let sequences = &decoded.header.sequences;
        let dictionary = Dictionary {
            names: sequences.iter().map(|s| s.name.clone()).collect(),
            lengths: sequences.iter().map(|s| s.length).collect(),
        };
        let parser = LineParser::from_dictionary(
            &dictionary,
            ReadGroups::from_model(&decoded.header),
            Stringency::Silent,
        );
        let sort_order = decoded.header.sort_order();
        let mut reader = TextReader {
            lines,
            parser,
            pending: None,
            count: 0,
        };
        // The constructor's `advanceLine`: the first record line.
        reader.advance().map_err(OpenFailure::Crash)?;
        Ok((
            reader,
            Opened {
                header: decoded,
                dictionary,
                sort_order,
            },
        ))
    }

    /// `advanceLine`: the next raw line, held for the next record.
    fn advance(&mut self) -> Result<(), Crash> {
        let mut line = Vec::new();
        self.pending = match self.lines.read_line(&mut line) {
            Ok(true) => Some((line, self.lines.number)),
            Ok(false) => None,
            Err(error) => return Err(Crash::other(error.to_string())),
        };
        Ok(())
    }

    /// The records handed on so far.
    pub fn count(&self) -> u64 {
        self.count
    }

    /// `next`: the record of the line held, parsed, then the next line read.
    pub fn next_event(&mut self) -> Event<TextRecord> {
        let Some((line, number)) = self.pending.take() else {
            return Event::End;
        };
        let parsed = self.parser.parse_fields(&line, number);
        if let Err(crash) = self.advance() {
            return Event::Fatal(crash);
        }
        match parsed {
            Ok(record) => {
                self.count += 1;
                Event::Record(record)
            }
            Err(LineError::Format(message)) => Event::FormatError(Crash {
                message,
                in_loop: true,
                swallowable: false,
            }),
            Err(LineError::Other(message)) => Event::Fatal(Crash::other(message)),
        }
    }
}

/// `SamReaderFactory.open` on SAM text with an index beside it (R43): plain
/// SAM text with an index `SamFiles.findIndex` finds (`x.sam.bai`,
/// `x.sam.csi`) throws `Cannot use index file with textual SAM file` at
/// open; gzip and BGZF SAM text open before that test.
pub(crate) fn text_index_crash(input: &Path, kind: crate::cram::Kind) -> Option<Crash> {
    (kind == crate::cram::Kind::Sam && super::cram_input::find_index(input).is_some())
        .then(|| Crash::other("Cannot use index file with textual SAM file"))
}

/// A SAM text tag value as the validator reads one: an `i` outside the Java
/// `int` range is a `Long` (`TextTagCodec` 193 to 199).
fn tag_value(value: &bam_raw::TagValue) -> TagValue<'_> {
    match value {
        bam_raw::TagValue::Char(c) => TagValue::Char(*c),
        bam_raw::TagValue::Int(v) => match i32::try_from(*v) {
            Ok(v) => TagValue::Int(v),
            Err(_) => TagValue::Long(*v),
        },
        bam_raw::TagValue::Float(f) => TagValue::Float(*f),
        bam_raw::TagValue::String(text) => TagValue::Text(text),
        bam_raw::TagValue::Hex(bytes) => TagValue::Hex(bytes.clone()),
        bam_raw::TagValue::Array(kind, _, values) => TagValue::Array {
            kind: *kind,
            unsigned: kind.is_ascii_uppercase(),
            values,
        },
    }
}

impl ValidatorRecord for TextRecord {
    type View<'v> = SamView<'v, 'static>;

    fn qualities(&self) -> Result<Option<&[u8]>, Crash> {
        Ok(TextRecord::qualities(self))
    }

    fn view<'v>(&'v self, _quals: Option<&'v [u8]>) -> SamView<'v, 'static> {
        TextRecord::view(self)
    }

    fn name(&self) -> Result<&[u8], Crash> {
        Ok(TextRecord::name(self))
    }

    fn flag(&self) -> u16 {
        TextRecord::flag(self)
    }

    fn ref_id(&self) -> i32 {
        self.reference_index()
    }

    fn mate_ref_id(&self) -> i32 {
        self.mate_reference_index()
    }

    fn bases(&self) -> Result<Option<Vec<u8>>, Crash> {
        Ok(TextRecord::bases(self).map(<[u8]>::to_vec))
    }

    fn tags(&self) -> Result<Vec<Tag<'_>>, Crash> {
        Ok(TextRecord::tags(self)
            .iter()
            .map(|(name, value)| Tag {
                name: *name,
                value: tag_value(value),
            })
            .collect())
    }

    fn raw(&self) -> Result<RawRecord, Crash> {
        self.raw_record().map_err(Crash::other)
    }
}
