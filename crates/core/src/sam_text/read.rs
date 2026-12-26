//! `SAMTextReader`: the header lines, then one record per line, and the
//! same records as a BAM record stream for [`crate::pass`].

use std::collections::{HashMap, VecDeque};
use std::io::{self, BufRead, Read};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::sam;

use super::{LineParser, Stringency, invalid};
use crate::bam_raw::RawRecord;

/// The sort orders htsjdk's `SAMFileHeader.SortOrder` names.
const SORT_ORDERS: [&[u8]; 5] = [
    b"unsorted",
    b"queryname",
    b"coordinate",
    b"duplicate",
    b"unknown",
];
/// `SAMFileHeader.GroupOrder`.
const GROUP_ORDERS: [&[u8]; 3] = [b"none", b"query", b"reference"];

/// The bytes of one line held at most: a line is read whole into memory,
/// grown as it is read. 256 MiB holds a read of over 100 million bases
/// with its qualities and tags; a longer line is refused before it costs
/// more. htsjdk reads a line into a Java `String` of up to 2^31 characters.
pub(crate) const MAX_LINE_BYTES: usize = 256 << 20;

/// Lines as `BufferedReader.readLine` ends them: at `\n`, `\r` or `\r\n`.
pub(crate) struct LineReader<R> {
    inner: R,
    /// Lines read so far: the number of the last one, from 1.
    pub(crate) number: u64,
    /// The last line ended at `\r`: a `\n` next belongs to that line end.
    after_cr: bool,
    /// The bytes of one line held at most.
    max_line: usize,
}

impl<R: BufRead> LineReader<R> {
    pub(crate) fn new(inner: R) -> Self {
        Self::with_max_line(inner, MAX_LINE_BYTES)
    }

    /// A reader that refuses a line over `max_line` bytes.
    pub(crate) fn with_max_line(inner: R, max_line: usize) -> Self {
        Self {
            inner,
            number: 0,
            after_cr: false,
            max_line,
        }
    }

    /// The first byte of the next line; `None` at the end.
    pub(crate) fn peek(&mut self) -> io::Result<Option<u8>> {
        if self.after_cr {
            if self.inner.fill_buf()?.first() == Some(&b'\n') {
                self.inner.consume(1);
            }
            self.after_cr = false;
        }
        Ok(self.inner.fill_buf()?.first().copied())
    }

    /// Read the next line into `line` without its end. False at the end.
    pub(crate) fn read_line(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        if self.peek()?.is_none() {
            return Ok(false);
        }
        loop {
            let buffer = self.inner.fill_buf()?;
            if buffer.is_empty() {
                break;
            }
            match buffer.iter().position(|&b| b == b'\n' || b == b'\r') {
                Some(end) => {
                    line.extend_from_slice(&buffer[..end]);
                    self.after_cr = buffer[end] == b'\r';
                    self.inner.consume(end + 1);
                    break;
                }
                None => {
                    line.extend_from_slice(buffer);
                    let taken = buffer.len();
                    self.inner.consume(taken);
                }
            }
            if line.len() > self.max_line {
                return Err(invalid(format!(
                    "SAM text line {} is over {} bytes",
                    self.number + 1,
                    self.max_line
                )));
            }
        }
        self.number += 1;
        Ok(true)
    }
}

/// The `SAMValidationError.Type` of a header error `SAMTextHeaderCodec`
/// raises.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CodecKind {
    UnrecognizedType,
    PoorlyFormatted,
    MultiplyDefined,
    InvalidKey,
    MissingRequiredTag,
    NonConformingValue,
    InvalidMedianInsertSize,
    InvalidDate,
}

/// Why the codec reports a line. Every piece of text it quotes is a span of
/// the line, so an error holds no copy of the line and no value of it: a
/// line of many bad fields costs memory linear in its fields.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Reason {
    UnrecognizedType,
    PoorlyFormatted,
    /// `KEY:VALUE` against an earlier value of the key; `earlier` is `None`
    /// for an `SO` the codec read as `unknown`.
    Clash {
        key: Range<usize>,
        value: Range<usize>,
        earlier: Option<Range<usize>>,
    },
    InvalidKey(Range<usize>),
    Missing(&'static str),
    GroupOrder(Range<usize>),
    MedianInsertSize(Range<usize>),
    Date(Range<usize>),
}

impl Reason {
    /// The reason text `reportErrorParsingLine` gets for `line`.
    fn text(&self, line: &[u8]) -> String {
        let show = |span: &Range<usize>| String::from_utf8_lossy(&line[span.clone()]).into_owned();
        let tab = line.iter().position(|&b| b == b'\t').unwrap_or(line.len());
        let kind = String::from_utf8_lossy(&line[..tab]);
        match self {
            Reason::UnrecognizedType => "Unrecognized header record type".to_owned(),
            Reason::PoorlyFormatted => format!("Problem parsing {kind} key:value pair"),
            Reason::Clash {
                key,
                value,
                earlier,
            } => format!(
                "Problem parsing {kind} key:value pair {0}:{1} clashes with {0}:{2}",
                show(key),
                show(value),
                earlier.as_ref().map_or_else(|| "unknown".to_owned(), show)
            ),
            Reason::InvalidKey(key) => format!(
                "Problem parsing {kind} key:value pair {}:<value> key is not two characters",
                show(key)
            ),
            Reason::Missing(tag) => format!("{kind} line missing {tag} tag"),
            Reason::GroupOrder(value) => {
                format!("@HD line has non-conforming GO tag value: {}.", show(value))
            }
            Reason::MedianInsertSize(value) => format!("PI is not numeric: {}", show(value)),
            Reason::Date(value) => {
                format!("DT tag value '{}' is not parseable as a date", show(value))
            }
        }
    }
}

/// One header error the codec keeps at `SILENT` (`reportErrorParsingLine`
/// adds it to `getValidationErrors`): its type, the line as read without
/// its line end (one copy for every error of the line), and the reason,
/// rendered from the line by [`CodecError::reason`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CodecError {
    pub kind: CodecKind,
    pub line: Arc<str>,
    reason: Reason,
}

impl CodecError {
    /// The reason text: `<reason>` of `Error parsing SAM header. <reason>.
    /// Line:\n<line>`.
    pub fn reason(&self) -> String {
        self.reason.text(self.line.as_bytes())
    }
}

/// The span of `part`, a slice of `text`, in `text`; `None` for a slice
/// of other bytes.
fn span(text: &[u8], part: &[u8]) -> Option<Range<usize>> {
    let start = (part.as_ptr() as usize).checked_sub(text.as_ptr() as usize)?;
    (start + part.len() <= text.len()).then(|| start..start + part.len())
}

/// The fields of one header line read at most, the `KEY:VALUE` cap of
/// `interval_ops::Header::decode`.
const MAX_LINE_FIELDS: usize = crate::interval_ops::MAX_HEADER_FIELDS;

/// The codec errors [`decode_collecting`] keeps at most: about 90 bytes
/// each, so a header of a million short bad lines holds about 100 MB of
/// errors before it is refused. Picard keeps every error.
pub(crate) const MAX_CODEC_ERRORS: usize = 1_000_000;

/// One header line under `SAMTextHeaderCodec`'s checks.
struct HeaderLine<'a> {
    stringency: Stringency,
    file: Option<&'a Path>,
    text: &'a [u8],
    number: u64,
    /// Where the errors go at `SILENT` in collecting mode, which also
    /// checks an `@RG` `DT` ([`decode_collecting`]).
    errors: Option<&'a mut Vec<CodecError>>,
    /// The line the collected errors share, made at the first.
    shared: Option<Arc<str>>,
}

impl<'a> HeaderLine<'a> {
    /// `reportErrorParsingLine`: an error under `STRICT`, a warning under
    /// `LENIENT`, nothing under `SILENT` unless the errors are collected.
    fn report(&mut self, kind: CodecKind, reason: Reason) -> io::Result<()> {
        if let Some(errors) = self.errors.as_deref_mut() {
            if errors.len() >= MAX_CODEC_ERRORS {
                return Err(invalid(format!(
                    "the header holds more than {MAX_CODEC_ERRORS} errors, the most kept"
                )));
            }
            let text = self.text;
            let line = self
                .shared
                .get_or_insert_with(|| Arc::from(String::from_utf8_lossy(text).as_ref()));
            errors.push(CodecError {
                kind,
                line: Arc::clone(line),
                reason,
            });
            return Ok(());
        }
        // The message holds the whole line: built for every field of a long
        // line under `SILENT` it would cost time quadratic in the line.
        if self.stringency == Stringency::Silent {
            return Ok(());
        }
        let reason = format!(
            "Error parsing SAM header. {}. Line:\n{}",
            reason.text(self.text),
            String::from_utf8_lossy(self.text)
        );
        match self.stringency {
            Stringency::Strict => {
                let file = self
                    .file
                    .map_or_else(String::new, |f| format!("File {}", f.display()));
                Err(invalid(format!(
                    "{reason}; {file}; Line number {}",
                    self.number
                )))
            }
            Stringency::Lenient => {
                crate::note!("Ignoring SAM validation error: {reason}");
                Ok(())
            }
            Stringency::Silent => Ok(()),
        }
    }

    /// The line as htsjdk keeps it: `None` for a line it drops, else the
    /// line without the fields it drops and with a non-conforming `SO`
    /// read as `unknown`. A line of more than [`MAX_LINE_FIELDS`] fields
    /// is refused before any of them is read.
    fn clean(&mut self) -> io::Result<Option<Vec<u8>>> {
        let text: &'a [u8] = self.text;
        let mut fields = text.split(|&b| b == b'\t');
        let kind = fields.next().unwrap_or_default();
        let required: &[&'static str] = match kind {
            b"@CO" => return Ok(Some(text.to_vec())),
            b"@HD" => &["VN"],
            b"@SQ" => &["SN", "LN"],
            b"@RG" | b"@PG" => &["ID"],
            _ => {
                self.report(CodecKind::UnrecognizedType, Reason::UnrecognizedType)?;
                return Ok(None);
            }
        };
        let kind = String::from_utf8_lossy(kind);
        let mut fields: Vec<&[u8]> = fields.take(MAX_LINE_FIELDS.saturating_add(2)).collect();
        // `StringUtil.split` drops an empty last token.
        if fields.last().is_some_and(|field| field.is_empty()) {
            fields.pop();
        }
        if fields.len() > MAX_LINE_FIELDS {
            return Err(invalid(format!(
                "the SAM header line {} holds more than {MAX_LINE_FIELDS} fields, the most read",
                self.number
            )));
        }
        let at = |part: &[u8]| span(text, part).expect("a slice of the line");
        let mut kept: Vec<(&[u8], &[u8])> = Vec::new();
        let mut index: HashMap<&[u8], usize> = HashMap::new();
        for field in fields {
            let colon = field.iter().position(|&b| b == b':');
            let Some((key, value)) = colon
                .map(|at| (&field[..at], &field[at + 1..]))
                .filter(|(_, value)| !value.is_empty())
            else {
                self.report(CodecKind::PoorlyFormatted, Reason::PoorlyFormatted)?;
                continue;
            };
            let show = |text: &[u8]| String::from_utf8_lossy(text).into_owned();
            let earlier = index.get(key).map(|&at| kept[at].1);
            if let Some(earlier) = earlier.filter(|earlier| *earlier != value) {
                self.report(
                    CodecKind::MultiplyDefined,
                    Reason::Clash {
                        key: at(key),
                        value: at(value),
                        earlier: span(text, earlier),
                    },
                )?;
                continue;
            }
            if utf16_units(key) != 2 {
                self.report(CodecKind::InvalidKey, Reason::InvalidKey(at(key)))?;
                continue;
            }
            let value = if key == b"SO" && !SORT_ORDERS.contains(&value) {
                match self.stringency {
                    Stringency::Strict => {
                        return Err(invalid(format!(
                            "Found non-conforming header SO tag: {}, exiting because \
                             VALIDATION_STRINGENCY=STRICT",
                            show(value)
                        )));
                    }
                    Stringency::Lenient => crate::note!(
                        "Found non-conforming header SO tag: {}. Treating as 'unknown'.",
                        show(value)
                    ),
                    Stringency::Silent => {}
                }
                b"unknown".as_slice()
            } else {
                value
            };
            if earlier.is_none() {
                index.insert(key, kept.len());
                kept.push((key, value));
            }
        }
        let value_of = |tag: &[u8]| index.get(tag).map(|&at| kept[at].1);
        for tag in required {
            if value_of(tag.as_bytes()).is_none() {
                self.report(CodecKind::MissingRequiredTag, Reason::Missing(tag))?;
                return Ok(None);
            }
        }
        match kind.as_ref() {
            "@HD" => {
                if let Some(order) = value_of(b"GO").filter(|v| !GROUP_ORDERS.contains(v)) {
                    self.report(CodecKind::NonConformingValue, Reason::GroupOrder(at(order)))?;
                }
            }
            "@RG" => {
                if value_of(b"SM").is_none() {
                    self.report(CodecKind::MissingRequiredTag, Reason::Missing("SM"))?;
                }
                if let Some(size) = value_of(b"PI")
                    && std::str::from_utf8(size)
                        .ok()
                        .and_then(|size| size.parse::<i32>().ok())
                        .is_none()
                {
                    self.report(
                        CodecKind::InvalidMedianInsertSize,
                        Reason::MedianInsertSize(at(size)),
                    )?;
                }
                // `decodeDate` of the `DT`, checked only when the errors are
                // collected: the other readers keep the text as it is.
                if self.errors.is_some()
                    && let Some(date) = value_of(b"DT")
                {
                    match crate::java_date::decode_date(&String::from_utf8_lossy(date)) {
                        Ok(Some(_)) => {}
                        Ok(None) => self.report(CodecKind::InvalidDate, Reason::Date(at(date)))?,
                        Err(crash) => return Err(invalid(crash)),
                    }
                }
            }
            _ => {}
        }
        let mut line = kind.as_bytes().to_vec();
        for (key, value) in kept {
            line.push(b'\t');
            line.extend_from_slice(key);
            line.push(b':');
            line.extend_from_slice(value);
        }
        Ok(Some(line))
    }
}

/// The length of `text` as Java counts it: UTF-16 code units.
fn utf16_units(text: &[u8]) -> usize {
    if text.is_ascii() {
        return text.len();
    }
    String::from_utf8_lossy(text).encode_utf16().count()
}

/// The bytes held for decoded header text (UTF-8, one line or several):
/// the low byte of each UTF-16 code unit, as htsjdk writes the text into a
/// BAM. A character above U+00FF whose low byte is a tab, a line end or a
/// NUL is held as `?`: htsjdk writes that byte into the BAM, where it ends
/// the field, the line or the text (KNOWN_DIFFERENCES.md). The SAM text
/// reader and the CRAM header reader (`cram::read_header`) both call it.
pub(crate) fn held_bytes(text: &[u8]) -> Vec<u8> {
    if text.is_ascii() {
        return text.to_vec();
    }
    String::from_utf8_lossy(text)
        .encode_utf16()
        .map(|unit| match unit as u8 {
            b'\t' | b'\n' | b'\r' | 0 if unit > 0xFF => b'?',
            low => low,
        })
        .collect()
}

/// The header of `text`, lines ended by `\n`, as noodles holds it. htsjdk
/// takes the `@HD` line wherever it stands; noodles wants it first, so it
/// is given first.
fn parse_header(text: &[u8]) -> io::Result<sam::Header> {
    let mut parser = sam::header::Parser::default();
    let lines = || text.split(|&b| b == b'\n').filter(|line| !line.is_empty());
    let is_hd = |line: &&[u8]| line.starts_with(b"@HD");
    for line in lines()
        .filter(is_hd)
        .chain(lines().filter(|line| !is_hd(line)))
    {
        parser.parse_partial(line).map_err(|e| {
            let mut causes = e.to_string();
            let mut source = std::error::Error::source(&e);
            while let Some(cause) = source {
                causes.push_str(&format!(": {cause}"));
                source = cause.source();
            }
            invalid(format!(
                "the SAM header line {:?} cannot be read: {causes}",
                String::from_utf8_lossy(line)
            ))
        })?;
    }
    Ok(parser.finish())
}

/// The read names of a SAM text file with a character above U+00FF, each
/// as the file spells it and with the index of its record from 0, in file
/// order. A BAM record holds the low byte of each UTF-16 code unit of a
/// name, so two such names may hold the same bytes. The reader of the
/// records takes each entry as its record comes.
pub type WideNames = Arc<Mutex<VecDeque<(u64, String)>>>;

/// One header line as `SAMTextHeaderCodec.decode` keeps it at
/// `stringency`: `None` for a line it drops, else the line without the
/// fields it drops and with a non-conforming `SO` read as `unknown`. The
/// interval list reader of `interval_ops` decodes its header with it.
pub(crate) fn clean_header_line(
    text: &[u8],
    stringency: Stringency,
) -> io::Result<Option<Vec<u8>>> {
    HeaderLine {
        stringency,
        file: None,
        text,
        number: 0,
        errors: None,
        shared: None,
    }
    .clean()
}

/// `SAMTextHeaderCodec.decode` at `SILENT` of a header `text` with its
/// errors kept, as `getValidationErrors` keeps them: lines end at `\n`,
/// `\r` or `\r\n` (`BufferedReader.readLine`) and the header ends at the
/// first line that does not start with `@` (`advanceLine`). Each line is
/// checked as [`clean_header_line`] checks it, plus an `@RG` `DT` through
/// `TextTagCodec.decodeDate`. Returns the kept lines, each ended by `\n`;
/// an `Err` is the exception `decode` throws (a `DT` `DateParser` fails on
/// with `NoSuchElementException`).
pub(crate) fn decode_collecting(
    text: &str,
    errors: &mut Vec<CodecError>,
) -> Result<String, String> {
    let mut kept = String::new();
    let mut fields_left = crate::interval_ops::MAX_HEADER_FIELDS;
    for line in header_lines(text) {
        // The cap of the whole header, before a field of the line is read:
        // a line costs one plus its tabs, so lines with no tab count too.
        let fields = 1 + line.bytes().filter(|&b| b == b'\t').count();
        fields_left = fields_left.checked_sub(fields).ok_or_else(|| {
            format!(
                "the header holds more than {} lines and fields, the most read",
                crate::interval_ops::MAX_HEADER_FIELDS
            )
        })?;
        let cleaned = HeaderLine {
            stringency: Stringency::Silent,
            file: None,
            text: line.as_bytes(),
            number: 0,
            errors: Some(errors),
            shared: None,
        }
        .clean()
        .map_err(|e| e.to_string())?;
        if let Some(cleaned) = cleaned {
            kept.push_str(&String::from_utf8_lossy(&cleaned));
            kept.push('\n');
        }
    }
    Ok(kept)
}

/// The lines of a header text as `SAMTextHeaderCodec.decode` reads them:
/// ended by `\n`, `\r` or `\r\n`, up to the first that does not start
/// with `@`.
fn header_lines(text: &str) -> impl Iterator<Item = &str> {
    let mut rest = text;
    std::iter::from_fn(move || {
        if !rest.starts_with('@') {
            return None;
        }
        let end = rest.find(['\n', '\r']).unwrap_or(rest.len());
        let line = &rest[..end];
        rest = &rest[end..];
        if let Some(after) = rest.strip_prefix("\r\n") {
            rest = after;
        } else if !rest.is_empty() {
            rest = &rest[1..];
        }
        Some(line)
    })
}

/// A SAM text file: [`Reader::new`] reads the header, [`Reader::records`]
/// gives the records.
pub struct Reader<R> {
    lines: LineReader<R>,
    header: Vec<u8>,
    /// The kept lines as UTF-8; `None` while every line is ASCII.
    decoded: Option<Vec<u8>>,
    wide: Vec<String>,
    stringency: Stringency,
    file: Option<PathBuf>,
}

impl<R: BufRead> Reader<R> {
    /// Read the header of `inner`: every leading line that starts with
    /// `@`, checked as `SAMTextHeaderCodec.decode` checks it under
    /// `stringency`. `file` is the name error messages give.
    pub fn new(inner: R, stringency: Stringency, file: Option<&Path>) -> io::Result<Self> {
        let mut lines = LineReader::new(inner);
        let mut header = Vec::new();
        let mut decoded: Option<Vec<u8>> = None;
        let mut wide = Vec::new();
        let mut line = Vec::new();
        while lines.peek()? == Some(b'@') {
            lines.read_line(&mut line)?;
            // htsjdk decodes the line, then splits it: a tab or a colon is
            // a character of the text, never the low byte of another.
            let text = String::from_utf8_lossy(&line);
            let ascii = line.is_ascii();
            if !ascii && text.chars().any(|c| u32::from(c) > 0xFF) {
                wide.push(text.clone().into_owned());
            }
            let mut checked = HeaderLine {
                stringency,
                file,
                text: text.as_bytes(),
                number: lines.number,
                errors: None,
                shared: None,
            };
            let Some(clean) = checked.clean()? else {
                continue;
            };
            if !ascii && decoded.is_none() {
                decoded = Some(header.clone());
            }
            if let Some(decoded) = &mut decoded {
                decoded.extend_from_slice(&clean);
                decoded.push(b'\n');
            }
            header.extend_from_slice(&held_bytes(&clean));
            header.push(b'\n');
        }
        Ok(Self {
            lines,
            header,
            decoded,
            wide,
            stringency,
            file: file.map(Path::to_path_buf),
        })
    }

    /// The header lines htsjdk keeps, each ended by `\n`.
    pub fn header_text(&self) -> &[u8] {
        &self.header
    }

    /// The header lines with a character above U+00FF, as the file spells
    /// them: [`Reader::header_text`] keeps the low byte of each UTF-16
    /// unit, and a file named after a header value (`SplitSamByLibrary`)
    /// takes the whole character, as Java names it.
    pub fn wide_lines(&self) -> &[String] {
        &self.wide
    }

    /// The header as noodles holds it, its values the bytes htsjdk writes
    /// into a BAM.
    pub fn header(&self) -> io::Result<sam::Header> {
        parse_header(&self.header)
    }

    /// The header with every value as UTF-8, the text htsjdk holds, for a
    /// tool that prints or compares header values (`CompareSAMs`). `None`
    /// for an ASCII header: [`Reader::header`] is then that header.
    pub fn decoded_header(&self) -> io::Result<Option<sam::Header>> {
        self.decoded.as_deref().map(parse_header).transpose()
    }

    /// The records, parsed against `header` (the value of
    /// [`Reader::header`]).
    pub fn records(self, header: &sam::Header) -> Records<R> {
        Records {
            parser: LineParser::new(header, self.stringency, self.file.as_deref()),
            lines: self.lines,
            line: Vec::new(),
            wide_names: None,
            count: 0,
        }
    }
}

/// The record lines of a SAM text file, in file order.
pub struct Records<R> {
    lines: LineReader<R>,
    parser: LineParser,
    line: Vec<u8>,
    /// Where the names a BAM record cannot hold go, when asked for.
    wide_names: Option<WideNames>,
    /// Records parsed so far: the index of the next one.
    count: u64,
}

impl<R: BufRead> Records<R> {
    /// From here on every read name with a character above U+00FF is also
    /// put into the queue returned, with the index of its record. The
    /// caller takes the entries as it reads the records, so the queue
    /// holds the names of the records read ahead and no more.
    pub fn wide_names(&mut self) -> WideNames {
        Arc::clone(self.wide_names.get_or_insert_with(WideNames::default))
    }

    /// The next record; `None` at the end of the file.
    pub fn next_record(&mut self) -> io::Result<Option<RawRecord>> {
        if !self.lines.read_line(&mut self.line)? {
            return Ok(None);
        }
        let record = self.parser.parse(&self.line, self.lines.number)?;
        if let Some(names) = &self.wide_names {
            let name = self.line.split(|&b| b == b'\t').next().unwrap_or_default();
            if !name.is_ascii() {
                let text = String::from_utf8_lossy(name);
                if text.chars().any(|c| u32::from(c) > 0xFF) {
                    names
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .push_back((self.count, text.into_owned()));
                }
            }
        }
        self.count += 1;
        Ok(Some(record))
    }
}

/// Bytes of BAM records a [`RecordStream`] holds before it parses more.
const STREAM_BUFFER: usize = 1 << 16;

/// The records of a SAM text file as the stream a BAM holds after its
/// header: `block_size` and the record, one after another. The loop that
/// reads a BAM then reads a SAM.
pub struct RecordStream<R> {
    records: Records<R>,
    buffer: Vec<u8>,
    at: usize,
    done: bool,
}

impl<R: BufRead> RecordStream<R> {
    pub fn new(records: Records<R>) -> Self {
        Self {
            records,
            buffer: Vec::with_capacity(STREAM_BUFFER),
            at: 0,
            done: false,
        }
    }

    /// [`Records::wide_names`] of the records this stream reads.
    pub fn wide_names(&mut self) -> WideNames {
        self.records.wide_names()
    }

    fn refill(&mut self) -> io::Result<()> {
        self.buffer.clear();
        self.at = 0;
        while !self.done && self.buffer.len() < STREAM_BUFFER {
            match self.records.next_record()? {
                Some(record) => record.write_to(&mut self.buffer)?,
                None => self.done = true,
            }
        }
        Ok(())
    }
}

impl<R: BufRead> Read for RecordStream<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.at == self.buffer.len() {
            self.refill()?;
        }
        let n = out.len().min(self.buffer.len() - self.at);
        out[..n].copy_from_slice(&self.buffer[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}
