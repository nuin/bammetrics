//! htsjdk 5.0.0 `FastqReader.readNextRecord` over any buffered input.

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};

use super::FastqRecord;
use crate::error::{Error, Result};
use crate::gzip::GzipReader;

/// The longest line read, in bytes: the cap of the VCF line readers. A
/// longer line fails naming it.
pub const MAX_LINE_BYTES: usize = 16 * 1024 * 1024;

/// The buffer each input is read through.
const BUFFER_BYTES: usize = 1 << 16;

/// The first byte of a gzip member.
const GZIP_MAGIC: u8 = 0x1f;

/// The record htsjdk has read ahead of the one it hands out.
enum Ahead {
    Record(FastqRecord),
    End,
}

/// A FASTQ file read record by record as `FastqReader` reads it.
pub struct Reader {
    inner: Box<dyn BufRead + Send>,
    /// The file named by I/O errors.
    path: PathBuf,
    /// The text after `in fastq ` in a record's error: empty, as
    /// FastqToSam's readers print it (htsjdk builds them without a file).
    label: String,
    allow_empty_lines: bool,
    /// The first line of the next record read, counting four lines per
    /// record read before it, as htsjdk counts (skipped blank lines are not
    /// counted).
    line: u64,
    /// The last line ended at `\r`: a `\n` next is part of that line end.
    after_cr: bool,
    raw: Vec<u8>,
    ahead: Ahead,
}

impl std::fmt::Debug for Reader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Reader")
            .field("path", &self.path)
            .field("line", &self.line)
            .finish_non_exhaustive()
    }
}

impl Reader {
    /// Open `path`, or standard input for `-` and `/dev/stdin`, and read its
    /// first record (htsjdk's constructor does, so a bad first record fails
    /// here). Gzip when the first byte is gzip's.
    pub fn open(path: &Path, allow_empty_lines: bool) -> Result<Reader> {
        let input = |source| Error::Input {
            path: path.to_path_buf(),
            source,
        };
        let mut inner: Box<dyn BufRead + Send> = if path == Path::new("-") {
            Box::new(BufReader::with_capacity(BUFFER_BYTES, io::stdin()))
        } else {
            Box::new(BufReader::with_capacity(
                BUFFER_BYTES,
                File::open(path).map_err(input)?,
            ))
        };
        let gzip = inner.fill_buf().map_err(input)?.first() == Some(&GZIP_MAGIC);
        if gzip {
            inner = Box::new(BufReader::with_capacity(
                BUFFER_BYTES,
                GzipReader::new(inner),
            ));
        }
        Self::start(inner, path.to_path_buf(), allow_empty_lines)
    }

    /// A reader of `inner` as it is, its first record read.
    pub fn new(inner: Box<dyn BufRead + Send>, allow_empty_lines: bool) -> Result<Reader> {
        Self::start(inner, PathBuf::from("-"), allow_empty_lines)
    }

    fn start(
        inner: Box<dyn BufRead + Send>,
        path: PathBuf,
        allow_empty_lines: bool,
    ) -> Result<Reader> {
        let mut reader = Reader {
            inner,
            path,
            label: String::new(),
            allow_empty_lines,
            line: 1,
            after_cr: false,
            raw: Vec::new(),
            ahead: Ahead::End,
        };
        let mut first = FastqRecord::default();
        if reader.read_record(&mut first)? {
            reader.ahead = Ahead::Record(first);
        }
        Ok(reader)
    }

    /// The reader with `label` after `in fastq ` in the errors of the
    /// records it reads from now on.
    #[must_use]
    pub fn labelled(mut self, label: impl Into<String>) -> Reader {
        self.label = label.into();
        self
    }

    /// True while a record is waiting: htsjdk's `hasNext`.
    pub fn has_next(&self) -> bool {
        !matches!(self.ahead, Ahead::End)
    }

    /// The next record into `rec`; false at the end of the input. The record
    /// after it is read first, so its failure is this call's.
    pub fn next(&mut self, rec: &mut FastqRecord) -> Result<bool> {
        match std::mem::replace(&mut self.ahead, Ahead::End) {
            Ahead::End => Ok(false),
            Ahead::Record(record) => {
                *rec = record;
                let mut following = FastqRecord::default();
                if self.read_record(&mut following)? {
                    self.ahead = Ahead::Record(following);
                }
                Ok(true)
            }
        }
    }

    /// `readNextRecord`: false at the end of the input.
    fn read_record(&mut self, rec: &mut FastqRecord) -> Result<bool> {
        if !self.read_line()? {
            return Ok(false);
        }
        if is_blank(&self.raw) {
            return Err(self.error("Missing sequence header"));
        }
        if self.raw.first() != Some(&b'@') {
            let text = String::from_utf8_lossy(&self.raw).into_owned();
            return Err(self.error(&format!("Sequence header must start with @: {text}")));
        }
        rec.name.clear();
        rec.name.extend_from_slice(&self.raw[1..]);

        self.checked_line("Sequence Line")?;
        rec.bases.clear();
        rec.bases.extend_from_slice(&self.raw);

        self.checked_line("Quality Header")?;
        if self.raw.first() != Some(&b'+') {
            let text = String::from_utf8_lossy(&self.raw).into_owned();
            return Err(self.error(&format!("Quality header must start with +: {text}")));
        }
        rec.quality_header.clear();
        rec.quality_header.extend_from_slice(&self.raw[1..]);

        self.checked_line("Quality Line")?;
        rec.qualities.clear();
        rec.qualities.extend_from_slice(&self.raw);

        if utf16_len(&rec.bases) != utf16_len(&rec.qualities) {
            return Err(self.error("Sequence and quality line must be the same length"));
        }
        self.line += 4;
        Ok(true)
    }

    /// `checkLine`: the next line, present and not blank.
    fn checked_line(&mut self, kind: &str) -> Result<()> {
        if !self.read_line()? {
            return Err(self.error(&format!("File is too short - missing {kind}")));
        }
        if is_blank(&self.raw) {
            return Err(self.error(&format!("Missing {kind}")));
        }
        Ok(())
    }

    /// `FastqReader.error`: the message, the record's first line and the
    /// label.
    fn error(&self, message: &str) -> Error {
        Error::Metric(format!(
            "{message} at line {} in fastq {}",
            self.line, self.label
        ))
    }

    /// `readLineConditionallySkippingBlanks` into `raw`, decoded: false at
    /// the end of the input.
    fn read_line(&mut self) -> Result<bool> {
        loop {
            if !self.read_raw_line()? {
                return Ok(false);
            }
            decode(&mut self.raw);
            if !(self.allow_empty_lines && is_blank(&self.raw)) {
                return Ok(true);
            }
        }
    }

    /// `BufferedReader.readLine` as bytes: ended by `\n`, `\r` or `\r\n`;
    /// false when the input ends before any byte of a line.
    fn read_raw_line(&mut self) -> Result<bool> {
        self.raw.clear();
        let mut any = false;
        loop {
            let buf = self.inner.fill_buf().map_err(|source| Error::Input {
                path: self.path.clone(),
                source,
            })?;
            if buf.is_empty() {
                return Ok(any);
            }
            if self.after_cr {
                self.after_cr = false;
                if buf[0] == b'\n' {
                    self.inner.consume(1);
                    continue;
                }
            }
            any = true;
            match buf.iter().position(|&b| b == b'\n' || b == b'\r') {
                Some(end) => {
                    self.after_cr = buf[end] == b'\r';
                    self.raw.extend_from_slice(&buf[..end]);
                    self.inner.consume(end + 1);
                    self.check_length()?;
                    return Ok(true);
                }
                None => {
                    let length = buf.len();
                    self.raw.extend_from_slice(buf);
                    self.inner.consume(length);
                    self.check_length()?;
                }
            }
        }
    }

    fn check_length(&self) -> Result<()> {
        if self.raw.len() > MAX_LINE_BYTES {
            return Err(Error::Metric(format!(
                "{}: a line of the record at line {} is over {MAX_LINE_BYTES} bytes, the most a FASTQ line may hold",
                self.path.display(),
                self.line
            )));
        }
        Ok(())
    }
}

/// `line` as Java's decoder gives it, encoded as UTF-8 again: unchanged
/// unless it is not valid UTF-8.
fn decode(line: &mut Vec<u8>) {
    if line.is_ascii() || std::str::from_utf8(line).is_ok() {
        return;
    }
    let text = crate::text_input::java_utf8(line);
    line.clear();
    line.extend_from_slice(text.as_bytes());
}

/// `String.isBlank` of decoded text: empty or Java whitespace only.
fn is_blank(line: &[u8]) -> bool {
    std::str::from_utf8(line).is_ok_and(|text| text.chars().all(java_whitespace))
}

/// `Character.isWhitespace`.
fn java_whitespace(c: char) -> bool {
    matches!(c, '\t'..='\r' | '\u{1c}'..='\u{1f}')
        || (c.is_whitespace() && !matches!(c, '\u{85}' | '\u{a0}' | '\u{2007}' | '\u{202f}'))
}

/// `String.length`: UTF-16 units of UTF-8 text.
fn utf16_len(text: &[u8]) -> usize {
    if text.is_ascii() {
        return text.len();
    }
    String::from_utf8_lossy(text).encode_utf16().count()
}
