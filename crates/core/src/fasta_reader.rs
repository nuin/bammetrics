//! htsjdk 5.0.0 `FastaSequenceFile.nextSequence`: a FASTA read from start
//! to end, one sequence at a time, its bases handed on as they are read.
//!
//! - The file name must end in one of [`FASTA_EXTENSIONS`]. A name ending
//!   in `.gz` (or `.gzip`, `.bgz`, `.bgzf`) is inflated member by member,
//!   so plain gzip and bgzip both work; a gzip file under another name is
//!   read as text.
//! - Line ends are `\n` or `\r`, so `\r\n` is a line end and an empty
//!   line. Empty lines are skipped. A sequence starts at a `>` that starts
//!   a line.
//! - The name is the header text read as one character per byte, trimmed
//!   of characters up to `U+0020` at both ends and, with `truncate`, cut at
//!   the first space, tab, line feed, vertical tab, form feed or carriage
//!   return. An empty header or one over [`NAME_LIMIT`] bytes fails.
//! - Bases are read into a buffer in chunks: up to the line end or up to
//!   the room the buffer has left. Each chunk loses its trailing Java
//!   whitespace (tab to carriage return, `0x1C` to `0x1F`, space). The
//!   buffer holds [`BASES_BUFFER`] bytes and doubles when full, so a line
//!   longer than it loses the whitespace at each buffer end too (Picard
//!   3.5.0 `CreateSequenceDictionary` on a line of 131,070 bases, two
//!   spaces and two bases counts 131,072).
//! - With a known length (the `.dict` beside the FASTA), the buffer holds
//!   exactly that many bytes: the read stops when it is full, skips to the
//!   line end, and the next line must start a sequence; a shorter sequence
//!   is cut to what it holds.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::gzip::GzipReader;

/// htsjdk `FileExtensions.FASTA`: the FASTA name must end in one, case and
/// all.
pub const FASTA_EXTENSIONS: [&str; 10] = [
    ".fasta",
    ".fasta.gz",
    ".fas",
    ".fas.gz",
    ".fa",
    ".fa.gz",
    ".fna",
    ".fna.gz",
    ".txt",
    ".txt.gz",
];

/// htsjdk `FileExtensions.GZIP`: `IOUtil.openFileForReading` inflates a
/// file whose name ends in one.
const GZIP_EXTENSIONS: [&str; 4] = [".gz", ".gzip", ".bgz", ".bgzf"];

/// `FastaSequenceFile.readSequenceName` reads a name into 4096 bytes.
pub const NAME_LIMIT: usize = 4096;

/// `Defaults.NON_ZERO_BUFFER_SIZE`: the first size of the bases buffer of
/// a sequence of unknown length.
pub const BASES_BUFFER: u64 = 128 * 1024;

/// The absolute form of `path` (`File.getAbsolutePath`): joined to the
/// working directory, nothing resolved.
pub(crate) fn absolute(path: &Path) -> Result<PathBuf> {
    if path.is_absolute() {
        return Ok(path.to_path_buf());
    }
    let cwd = std::env::current_dir().map_err(|source| Error::Input {
        path: PathBuf::from("."),
        source,
    })?;
    Ok(cwd.join(path))
}

/// The extension of [`FASTA_EXTENSIONS`] that `name` ends in.
pub(crate) fn fasta_extension(name: &str) -> Option<&'static str> {
    FASTA_EXTENSIONS.iter().copied().find(|e| name.ends_with(e))
}

/// `ReferenceSequenceFileFactory.getFastaExtension` failing.
pub(crate) fn unsupported(path: &Path) -> Result<Error> {
    Ok(Error::Metric(format!(
        "File is not a supported reference file type: {}",
        absolute(path)?.display()
    )))
}

/// `Character.isWhitespace` of a byte read as Latin-1.
pub(crate) fn java_whitespace(b: u8) -> bool {
    matches!(b, b'\t'..=b'\r' | 0x1c..=0x1f | b' ')
}

/// A line ends at `\n` or `\r`, as `FastLineReader` ends lines.
fn line_end(b: u8) -> bool {
    b == b'\n' || b == b'\r'
}

fn read_error(source: &str, e: &std::io::Error) -> Error {
    Error::Metric(format!("Error reading FASTA {source}: {e}"))
}

/// `readToEndOfOutputBufferOrEoln`: at most `room` bytes up to the line
/// end, which is not consumed, each piece passed to `piece`.
fn read_chunk(
    input: &mut dyn BufRead,
    source: &str,
    room: u64,
    mut piece: impl FnMut(&[u8]),
) -> Result<()> {
    let mut read = 0u64;
    while read < room {
        let buf = input.fill_buf().map_err(|e| read_error(source, &e))?;
        if buf.is_empty() {
            break;
        }
        let left = usize::try_from(room - read).unwrap_or(usize::MAX);
        let span = &buf[..buf.len().min(left)];
        let (take, at_end) = match span.iter().position(|&b| line_end(b)) {
            Some(end) => (end, true),
            None => (span.len(), false),
        };
        piece(&span[..take]);
        input.consume(take);
        read += take as u64;
        if at_end {
            break;
        }
    }
    Ok(())
}

/// `FastaSequenceFile` over a plain or gzip stream. A line is scanned in
/// the pieces the read buffer holds, so memory stays at the buffer size
/// whatever the line length.
pub struct FastaReader {
    input: Box<dyn BufRead>,
    /// The absolute path, for messages (`getSource`).
    source: String,
    truncate: bool,
    /// `sequenceIndex`: the sequence being read, from 0.
    index: usize,
    /// Java whitespace of the current chunk not yet followed by a base.
    blanks: Vec<u8>,
}

impl FastaReader {
    /// Open `path`, which must end in one of [`FASTA_EXTENSIONS`].
    pub fn open(path: &Path, truncate: bool) -> Result<Self> {
        let name = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        if fasta_extension(&name).is_none() {
            return Err(unsupported(path)?);
        }
        let file = File::open(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        let capacity = 1 << 16;
        let input: Box<dyn BufRead> = if GZIP_EXTENSIONS.iter().any(|e| name.ends_with(e)) {
            Box::new(BufReader::with_capacity(
                capacity,
                GzipReader::new(BufReader::with_capacity(capacity, file)),
            ))
        } else {
            Box::new(BufReader::with_capacity(capacity, file))
        };
        Ok(Self {
            input,
            source: absolute(path)?.display().to_string(),
            truncate,
            index: 0,
            blanks: Vec::new(),
        })
    }

    /// The FASTA's absolute path as htsjdk names it in messages.
    pub fn source(&self) -> &str {
        &self.source
    }

    fn peek(&mut self) -> Result<Option<u8>> {
        let source = &self.source;
        let buf = self.input.fill_buf().map_err(|e| read_error(source, &e))?;
        Ok(buf.first().copied())
    }

    /// `FastLineReader.skipNewlines`: every line end here consumed; true
    /// when there was one.
    fn skip_newlines(&mut self) -> Result<bool> {
        let mut saw = false;
        loop {
            let source = &self.source;
            let buf = self.input.fill_buf().map_err(|e| read_error(source, &e))?;
            let n = buf.iter().take_while(|&&b| line_end(b)).count();
            if n == 0 {
                return Ok(saw);
            }
            let whole = n == buf.len();
            self.input.consume(n);
            saw = true;
            if !whole {
                return Ok(saw);
            }
        }
    }

    /// `readSequenceName`: `None` at the end of the file.
    fn sequence_name(&mut self) -> Result<Option<String>> {
        self.skip_newlines()?;
        let Some(first) = self.peek()? else {
            return Ok(None);
        };
        self.input.consume(1);
        if first != b'>' {
            return Err(Error::Metric(format!(
                "Format exception reading FASTA {}.  Expected > but saw chr({}) at start of \
                 sequence with index {}",
                self.source,
                first.cast_signed(),
                self.index
            )));
        }
        let mut header = Vec::new();
        read_chunk(&mut self.input, &self.source, u64::MAX, |bytes| {
            let room = (NAME_LIMIT + 1).saturating_sub(header.len());
            header.extend_from_slice(&bytes[..bytes.len().min(room)]);
        })?;
        if header.is_empty() {
            return Err(Error::Metric(format!(
                "Missing sequence name in FASTA {}",
                self.source
            )));
        }
        if header.len() > NAME_LIMIT {
            return Err(Error::Metric(format!(
                "Sequence name too long in FASTA {}",
                self.source
            )));
        }
        // `StringUtil.bytesToString` maps each byte to one char.
        let text: String = header.iter().map(|&b| char::from(b)).collect();
        let mut name = text.trim_matches(|c: char| c <= ' ').to_owned();
        if self.truncate
            && let Some(cut) = name.find([' ', '\t', '\n', '\u{b}', '\u{c}', '\r'])
        {
            name.truncate(cut);
        }
        Ok(Some(name))
    }

    /// The next sequence: its name (one character per byte), each kept
    /// piece of its bases passed to `sink` in order; `None` at the end of
    /// the file. `known_length` is the length the dictionary beside the
    /// FASTA gives the sequence.
    pub fn next_sequence_with(
        &mut self,
        known_length: Option<u64>,
        sink: impl FnMut(&[u8]),
    ) -> Result<Option<String>> {
        let Some(name) = self.begin_sequence()? else {
            return Ok(None);
        };
        self.sequence_bases(known_length, sink)?;
        Ok(Some(name))
    }

    /// The name of the next sequence (one character per byte), `None` at
    /// the end of the file. Its bases are read next by
    /// [`Self::sequence_bases`], so a caller can write the name first.
    pub fn begin_sequence(&mut self) -> Result<Option<String>> {
        self.sequence_name()
    }

    /// The bases of the sequence [`Self::begin_sequence`] named, each kept
    /// piece passed to `sink` in order.
    pub fn sequence_bases(
        &mut self,
        known_length: Option<u64>,
        mut sink: impl FnMut(&[u8]),
    ) -> Result<()> {
        let mut capacity = known_length.unwrap_or(BASES_BUFFER);
        let mut length = 0u64;
        loop {
            let saw = self.skip_newlines()?;
            let Some(next) = self.peek()? else {
                break;
            };
            if saw && next == b'>' {
                break;
            }
            let blanks = &mut self.blanks;
            blanks.clear();
            read_chunk(
                &mut self.input,
                &self.source,
                capacity - length,
                |bytes| match bytes.iter().rposition(|&b| !java_whitespace(b)) {
                    None => blanks.extend_from_slice(bytes),
                    Some(last) => {
                        if !blanks.is_empty() {
                            sink(blanks);
                        }
                        length += blanks.len() as u64;
                        blanks.clear();
                        sink(&bytes[..=last]);
                        length += last as u64 + 1;
                        blanks.extend_from_slice(&bytes[last + 1..]);
                    }
                },
            )?;
            if Some(length) == known_length {
                // `skipToEoln`.
                read_chunk(&mut self.input, &self.source, u64::MAX, |_| {})?;
                break;
            }
            if length == capacity {
                capacity = capacity.saturating_mul(2);
            }
        }
        self.index += 1;
        Ok(())
    }
}

#[cfg(test)]
mod tests;
