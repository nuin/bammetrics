//! The barcode list files: `ExtractIlluminaBarcodes` `BARCODE_FILE` (and
//! the `MULTIPLEX_PARAMS` and `LIBRARY_PARAMS` files of Picard's other
//! basecall tools) and `CollectIlluminaBasecallingMetrics` `INPUT`
//! (`barcodeData.<lane>`), read as Picard 3.5.0 reads them through
//! `TabbedTextFileWithHeaderParser` and `ExtractBarcodesProgram.parseInputFile`.
//!
//! [`InputParser`] is htsjdk's `BasicInputParser(false, file)`: lines as
//! `BufferedReader.readLine` splits them (`\n`, `\r\n`, `\r`) after UTF-8
//! decoding, a `.gz`, `.gzip` or `.bfq` name inflated, empty lines and lines
//! that start with `#` skipped, each line split at every delimiter (two in
//! a row give an empty field, Java's `null`). The field count comes from
//! the first line parsed; a shorter line is padded with `null`, a longer
//! one fails with Picard's message, and fails while the row before it is
//! handed out (`AbstractIterator` reads one row ahead). `getCurrentLine()`
//! lags as htsjdk's does: it is the last line read before the row ahead
//! that is no comment, so an empty line after a row stands in for it.
//!
//! Caps (R30): a line of at most [`MAX_LINE_BYTES`], at most
//! [`MAX_COLUMNS`] fields, at most [`MAX_BARCODES`] barcodes kept, at most
//! [`MAX_MESSAGE_BYTES`] of validation messages. A file is never read whole.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use super::{absolute, java_path, named, picard};
use crate::error::{Error, Result};

/// The longest line of a barcode list or barcode file, in bytes.
pub const MAX_LINE_BYTES: usize = 1 << 20;
/// The most fields of a line (the header's columns).
pub const MAX_COLUMNS: usize = 1_000;
/// The most barcodes kept from one barcode list.
pub const MAX_BARCODES: usize = 100_000;
/// The most bytes of validation messages kept from one barcode list: a
/// null barcode message holds its whole line, and repeated rows add one
/// message each, so a compressed list could otherwise hold gigabytes.
pub const MAX_MESSAGE_BYTES: usize = 16 << 20;

/// `ExtractBarcodesProgram` column names.
const BARCODE_NAME_COLUMN: &str = "barcode_name";
const LIBRARY_NAME_COLUMN: &str = "library_name";
/// `BARCODE_PREFIXES`, upper case.
const BARCODE_PREFIXES: [&str; 2] = ["BARCODE_SEQUENCE", "BARCODE"];

/// Which bytes split a line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Delimiters {
    /// `TabbedInputParser`.
    Tab,
    /// `AbstractInputParser.isDelimiter`: space and tab.
    SpaceOrTab,
}

impl Delimiters {
    fn is(self, b: u8) -> bool {
        b == b'\t' || (self == Delimiters::SpaceOrTab && b == b' ')
    }
}

/// `IOUtil.hasGzipFileExtension`.
fn gzip_name(path: &Path) -> bool {
    let name = super::file_name(path);
    [".gz", ".gzip", ".bfq"].iter().any(|e| name.ends_with(e))
}

/// Lines as `BufferedReader.readLine` hands them out, each at most
/// [`MAX_LINE_BYTES`].
struct LineReader {
    reader: Box<dyn BufRead + Send>,
    raw: Vec<u8>,
    shown: String,
}

impl LineReader {
    fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        let reader: Box<dyn Read + Send> = if gzip_name(path) {
            Box::new(crate::gzip::GzipReader::new(BufReader::new(file)))
        } else {
            Box::new(file)
        };
        Ok(Self {
            reader: Box::new(BufReader::with_capacity(1 << 16, reader)),
            raw: Vec::new(),
            shown: absolute(path),
        })
    }

    fn next_line(&mut self) -> Result<Option<String>> {
        self.raw.clear();
        let shown = &self.shown;
        let error = |_| picard(format!("Error reading from file {shown}"));
        let mut any = false;
        loop {
            let buffer = self.reader.fill_buf().map_err(error)?;
            if buffer.is_empty() {
                break;
            }
            any = true;
            let end = buffer.iter().position(|&b| b == b'\n' || b == b'\r');
            let take = end.unwrap_or(buffer.len());
            if self.raw.len() + take > MAX_LINE_BYTES {
                return Err(named(format!(
                    "{shown}: a line is longer than {MAX_LINE_BYTES} bytes"
                )));
            }
            self.raw.extend_from_slice(&buffer[..take]);
            match end {
                Some(at) => {
                    let cr = buffer[at] == b'\r';
                    self.reader.consume(at + 1);
                    if cr {
                        let next = self.reader.fill_buf().map_err(error)?;
                        if next.first() == Some(&b'\n') {
                            self.reader.consume(1);
                        }
                    }
                    break;
                }
                None => self.reader.consume(take),
            }
        }
        if !any {
            return Ok(None);
        }
        Ok(Some(String::from_utf8_lossy(&self.raw).into_owned()))
    }
}

/// htsjdk `BasicInputParser(false, file)` with its `AbstractIterator`
/// look-ahead of one row.
pub(crate) struct InputParser {
    lines: LineReader,
    delimiters: Delimiters,
    word_count: usize,
    current_line: Option<String>,
    next_line: Option<String>,
    started: bool,
    ahead: Option<Vec<Option<String>>>,
}

impl InputParser {
    pub(crate) fn open(path: &Path, delimiters: Delimiters) -> Result<Self> {
        Ok(Self {
            lines: LineReader::open(path)?,
            delimiters,
            word_count: 0,
            current_line: None,
            next_line: None,
            started: false,
            ahead: None,
        })
    }

    /// `getFileName`: the absolute path.
    pub(crate) fn file_name(&self) -> &str {
        &self.lines.shown
    }

    /// `getCurrentLine`.
    pub(crate) fn current_line(&self) -> Option<&str> {
        self.current_line.as_deref()
    }

    /// `readNextLine`.
    fn read_next_line(&mut self) -> Result<Option<String>> {
        let line = self.lines.next_line()?;
        if let Some(previous) = &self.next_line
            && !previous.starts_with('#')
        {
            self.current_line = Some(previous.clone());
        }
        if let Some(line) = &line {
            self.next_line = Some(line.clone());
        }
        Ok(line)
    }

    /// `advance`: the next line that is neither empty nor a comment, split.
    fn advance(&mut self) -> Result<Option<Vec<Option<String>>>> {
        loop {
            match self.read_next_line()? {
                None => return Ok(None),
                Some(line) if line.is_empty() || line.starts_with('#') => continue,
                Some(line) => return self.parse_line(&line).map(Some),
            }
        }
    }

    /// `parseLine` with grouped delimiters kept apart.
    fn parse_line(&mut self, line: &str) -> Result<Vec<Option<String>>> {
        if self.word_count == 0 {
            self.word_count = self.calculate_word_count(line.as_bytes());
            if self.word_count > MAX_COLUMNS {
                return Err(named(format!(
                    "{}: a line holds {} fields, more than {MAX_COLUMNS}",
                    self.file_name(),
                    self.word_count
                )));
            }
        }
        let count = self.word_count;
        let bytes = line.as_bytes();
        let mut parts: Vec<Option<String>> = vec![None; count];
        let mut delimiter = true;
        let mut index = 0;
        let mut start = 0;
        let too_many = |index: usize| {
            picard(format!(
                "Unexpected number of elements found when parsing file {}: {index}.  Expected a maximum of {count} elements per line:{line}",
                self.lines.shown
            ))
        };
        for (i, &b) in bytes.iter().enumerate() {
            if self.delimiters.is(b) {
                // `parts[index++] = ...`: the index moves before the store fails.
                if index >= count {
                    return Err(too_many(index + 1));
                }
                parts[index] = (!delimiter).then(|| line[start..i].to_owned());
                index += 1;
                delimiter = true;
            } else {
                if delimiter {
                    start = i;
                }
                delimiter = false;
            }
        }
        if !delimiter {
            if index >= count {
                return Err(too_many(index));
            }
            parts[index] = Some(line[start..].to_owned());
        }
        Ok(parts)
    }

    /// `calculateWordCount` with grouped delimiters kept apart.
    fn calculate_word_count(&self, line: &[u8]) -> usize {
        let mut words = 0;
        let mut delimiter = true;
        for &b in line {
            if self.delimiters.is(b) {
                if delimiter {
                    words += 1;
                }
                delimiter = true;
            } else {
                if delimiter {
                    words += 1;
                }
                delimiter = false;
            }
        }
        if delimiter {
            words += 1;
        }
        words
    }

    /// `hasNext`.
    pub(crate) fn has_next(&mut self) -> Result<bool> {
        if !self.started {
            self.ahead = self.advance()?;
            self.started = true;
        }
        Ok(self.ahead.is_some())
    }

    /// `next`: the row ahead, after reading the one behind it; `None` where
    /// Java throws `NoSuchElementException`.
    pub(crate) fn next(&mut self) -> Result<Option<Vec<Option<String>>>> {
        if !self.has_next()? {
            return Ok(None);
        }
        let row = self.ahead.take();
        self.ahead = self.advance()?;
        Ok(row)
    }
}

/// One row of a [`TabbedFile`]: its fields and `getCurrentLine()` when it
/// was handed out.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub fields: Vec<Option<String>>,
    pub line: Option<String>,
}

/// `TabbedTextFileWithHeaderParser`: the first row is the header, each
/// label mapped to its column (`HashMap`: a repeated label keeps its last
/// column, its first place in the key order). A header cell that is empty
/// is Java's `null` label.
pub struct TabbedFile {
    parser: InputParser,
    indices: HashMap<Option<String>, usize>,
    /// The distinct labels in the order they were first put.
    labels: Vec<Option<String>>,
}

impl TabbedFile {
    pub fn open(path: &Path) -> Result<Self> {
        let mut parser = InputParser::open(path, Delimiters::Tab)?;
        if !parser.has_next()? {
            return Err(picard(format!(
                "No header line found in file {}",
                parser.file_name()
            )));
        }
        let header = parser.next()?.unwrap_or_default();
        let mut indices = HashMap::new();
        let mut labels = Vec::new();
        for (i, label) in header.into_iter().enumerate() {
            if indices.insert(label.clone(), i).is_none() {
                labels.push(label);
            }
        }
        Ok(Self {
            parser,
            indices,
            labels,
        })
    }

    /// `getFileName`: the absolute path.
    pub fn file_name(&self) -> &str {
        self.parser.file_name()
    }

    /// `hasColumn`.
    pub fn has_column(&self, label: &str) -> bool {
        self.indices.contains_key(&Some(label.to_owned()))
    }

    /// `columnLabels()` in `HashMap` key order; a tree bin is refused.
    pub fn column_labels(&self) -> Result<Vec<Option<&str>>> {
        let hashes: Vec<i32> = self
            .labels
            .iter()
            .map(|label| label.as_deref().map_or(0, crate::java::string_hash_code))
            .collect();
        let order = crate::java::hash_map_order_checked(&hashes).ok_or_else(|| {
            named(format!(
                "the column labels of {} collide in one Java hash bin",
                self.file_name()
            ))
        })?;
        Ok(order
            .into_iter()
            .map(|i| self.labels[i].as_deref())
            .collect())
    }

    /// The next row; `None` at the end.
    pub fn next_row(&mut self) -> Result<Option<Row>> {
        let Some(fields) = self.parser.next()? else {
            return Ok(None);
        };
        Ok(Some(Row {
            fields,
            line: self.parser.current_line().map(str::to_owned),
        }))
    }

    /// `Row.getField`: the cell, `None` for an empty one; Java's
    /// `NoSuchElementException` text for a label the header lacks.
    pub fn field<'r>(&self, row: &'r Row, label: &str) -> Result<Option<&'r str>> {
        let index = self.indices.get(&Some(label.to_owned())).ok_or_else(|| {
            named(format!(
                "NoSuchElementException: column {label} in {}",
                self.file_name()
            ))
        })?;
        Ok(row.fields.get(*index).and_then(|f| f.as_deref()))
    }
}

/// One barcode of a parsed barcode list (`BarcodeMetric`'s inputs).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BarcodeRow {
    /// One sequence per barcode read (`""` for a `null` cell).
    pub parts: Vec<String>,
    /// `BARCODE`: the parts joined by `-`, as `stringSeqsToString` joins
    /// them (no `-` before a part while the text is still empty).
    pub display: String,
    /// `barcode_name`: `""` without the column, `None` for an empty cell.
    pub name: Option<String>,
    /// `library_name`, as `name`.
    pub library: Option<String>,
}

impl BarcodeRow {
    /// The map key: the parts joined with nothing.
    pub fn key(&self) -> String {
        self.parts.concat()
    }
}

/// `IlluminaUtil.stringSeqsToString`.
pub fn join_parts(parts: &[String], delimiter: &str) -> String {
    let mut out = String::new();
    for part in parts {
        if !out.is_empty() {
            out.push_str(delimiter);
        }
        out.push_str(part);
    }
    out
}

/// `^(.*)_\d` matched against the whole label: the base name of a numbered
/// barcode column.
fn numbered_base(label: &str) -> Option<&str> {
    let (base, digit) = label.rsplit_once('_')?;
    // Java's `.` matches no line terminator.
    if base.contains(['\u{85}', '\u{2028}', '\u{2029}']) {
        return None;
    }
    let mut chars = digit.chars();
    match (chars.next(), chars.next()) {
        (Some(c), None) if c.is_ascii_digit() => Some(base),
        _ => None,
    }
}

/// `^[Nn]+$`.
fn only_ns(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|b| b == b'N' || b == b'n')
}

/// `String.compareTo`: by UTF-16 unit.
fn java_compare(a: &str, b: &str) -> std::cmp::Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}

/// `ExtractBarcodesProgram.parseInputFile` for a read structure with
/// `barcode_reads` B reads: the barcodes in the order of its
/// `LinkedHashMap` (a key met again replaces the earlier row in its
/// place), and the validation messages. A repeated barcode names the file
/// as given (`File.toString`); the other messages name it absolute.
pub fn parse_input_file(
    path: &Path,
    barcode_reads: usize,
) -> Result<(Vec<BarcodeRow>, Vec<String>)> {
    let mut file = TabbedFile::open(path)?;
    let shown = java_path(path);
    let mut messages = Messages::default();
    let mut valid = Vec::new();
    for label in file.column_labels()? {
        let label = label.ok_or_else(|| {
            named(format!(
                "NullPointerException: the header of {} has an empty column label",
                file.file_name()
            ))
        })?;
        let upper = label.to_uppercase();
        let prefixed = BARCODE_PREFIXES.iter().any(|p| upper.starts_with(p));
        if prefixed && !label.eq_ignore_ascii_case(BARCODE_NAME_COLUMN) {
            valid.push(label.to_owned());
        }
    }
    if barcode_reads != valid.len() {
        messages.push(
            format!(
                "Expected {barcode_reads} valid barcode columns, but found {}",
                valid.join(",")
            ),
            &file,
        )?;
    }
    valid.sort_by(|s, t| {
        let a = s.encode_utf16().count();
        let b = t.encode_utf16().count();
        a.cmp(&b).then_with(|| java_compare(s, t))
    });
    let first = valid.first().ok_or_else(|| {
        named(format!(
            "IndexOutOfBoundsException: {} has no barcode column (Index 0 out of bounds for length 0)",
            file.file_name()
        ))
    })?;
    let numbered = numbered_base(first).map(str::to_owned);
    let sequence_column = numbered.clone().unwrap_or_else(|| first.clone());
    let has_name = file.has_column(BARCODE_NAME_COLUMN);
    let has_library = file.has_column(LIBRARY_NAME_COLUMN);
    let mut seen = std::collections::HashSet::new();
    let mut rows: Vec<BarcodeRow> = Vec::new();
    let mut slot: HashMap<String, usize> = HashMap::new();
    while let Some(row) = file.next_row()? {
        let mut parts = Vec::with_capacity(barcode_reads);
        for i in 0..barcode_reads {
            let header = match &numbered {
                Some(base) => format!("{base}_{}", i + 1),
                None => sequence_column.clone(),
            };
            match file.field(&row, &header)? {
                None => {
                    messages.push(
                        format!(
                            "Null barcode in column {header} of row: {}",
                            row.line.as_deref().unwrap_or("null")
                        ),
                        &file,
                    )?;
                    parts.push(String::new());
                }
                Some(field) => {
                    if !field.is_ascii() {
                        return Err(named(format!(
                            "barcode {field} in column {header} of {} is not ASCII text",
                            file.file_name()
                        )));
                    }
                    parts.push(field.to_owned());
                }
            }
        }
        let display = join_parts(&parts, "-");
        if only_ns(&join_parts(&parts, "")) {
            continue;
        }
        if !seen.insert(display.clone()) {
            messages.push(
                format!("Barcode {display} specified more than once in {shown}"),
                &file,
            )?;
        }
        let name = if has_name {
            file.field(&row, BARCODE_NAME_COLUMN)?.map(str::to_owned)
        } else {
            Some(String::new())
        };
        let library = if has_library {
            file.field(&row, LIBRARY_NAME_COLUMN)?.map(str::to_owned)
        } else {
            Some(String::new())
        };
        let barcode = BarcodeRow {
            parts,
            display,
            name,
            library,
        };
        let key = barcode.key();
        match slot.get(&key) {
            Some(&at) => rows[at] = barcode,
            None => {
                if rows.len() == MAX_BARCODES {
                    return Err(named(format!(
                        "{} holds more than {MAX_BARCODES} barcodes",
                        file.file_name()
                    )));
                }
                slot.insert(key, rows.len());
                rows.push(barcode);
            }
        }
    }
    Ok((rows, messages.list))
}

/// The validation messages of one barcode list, at most
/// [`MAX_MESSAGE_BYTES`] of text.
#[derive(Default)]
struct Messages {
    list: Vec<String>,
    bytes: usize,
}

impl Messages {
    fn push(&mut self, message: String, file: &TabbedFile) -> Result<()> {
        self.bytes += message.len();
        if self.bytes > MAX_MESSAGE_BYTES {
            return Err(named(format!(
                "{} holds more than {MAX_MESSAGE_BYTES} bytes of barcode validation messages",
                file.file_name()
            )));
        }
        self.list.push(message);
        Ok(())
    }
}

#[cfg(test)]
mod tests;
