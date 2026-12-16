//! Picard 3.5.0's FASTA write loop, which `NormalizeFasta` and
//! `ExtractSequences` each write out by hand over a `BufferedWriter`:
//!
//! - `>`, the name and a line end; then base `i` preceded by a line end
//!   when `i > 0 && i % LINE_LENGTH == 0`; then a line end. A sequence
//!   whose length is a multiple of `LINE_LENGTH` gets no empty line.
//! - Java's `%` keeps the dividend's sign, so a negative `LINE_LENGTH`
//!   wraps at its absolute value. `LINE_LENGTH=0` throws
//!   `ArithmeticException: / by zero` at the second base of a sequence,
//!   after the first is written; a sequence of one base goes through.
//! - A sequence of no base: `NormalizeFasta` writes the name line alone
//!   ([`Empty::NameOnly`]), `ExtractSequences` the name line and an empty
//!   line ([`Empty::BlankLine`]).
//! - The writer encodes UTF-8 (the JVM's default charset on the Picard
//!   host). A name is a Java string: [`FastaRecordWriter::begin`] takes it
//!   as text, [`FastaRecordWriter::begin_latin1`] as the bytes htsjdk read
//!   one character each. A base is `Writer.write(int)` of a signed byte,
//!   so a byte from `0x80` is the character `0xFF00 | b`, three UTF-8
//!   bytes ([`java_char_bytes`]).
//!
//! The writer takes the bases in chunks of any size, so no caller holds a
//! contig, and writes through to `out`: a caller passes a buffered
//! writer.

use std::io::Write;
use std::path::Path;

use crate::error::{Error, Result};

/// What a sequence of no base writes after its name line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Empty {
    /// `NormalizeFasta`: nothing.
    NameOnly,
    /// `ExtractSequences`: an empty line.
    BlankLine,
}

/// UTF-8 of the char `Writer.write(int)` writes for each byte value.
const JAVA_CHARS: [[u8; 3]; 256] = {
    let mut table = [[0u8; 3]; 256];
    let mut b = 0;
    while b < 256 {
        table[b] = if b < 0x80 {
            [b as u8, 0, 0]
        } else {
            let c = 0xff00 | b;
            [
                0xe0 | (c >> 12) as u8,
                0x80 | ((c >> 6) & 0x3f) as u8,
                0x80 | (c & 0x3f) as u8,
            ]
        };
        b += 1;
    }
    table
};

/// The bytes Picard's writer puts out for base byte `b`: the byte itself
/// below `0x80`, else the UTF-8 of the char `0xFF00 | b`
/// (`EF BE xx` or `EF BF xx`).
pub fn java_char_bytes(b: u8) -> &'static [u8] {
    let bytes = &JAVA_CHARS[usize::from(b)];
    if b < 0x80 { &bytes[..1] } else { bytes }
}

/// One FASTA record after another, as Picard's loop writes them.
pub struct FastaRecordWriter<'w> {
    out: &'w mut dyn Write,
    path: &'w Path,
    /// `|LINE_LENGTH|`; 0 throws at the second base.
    wrap: u64,
    empty: Empty,
    /// Bases of the current record written.
    column: u64,
}

impl<'w> FastaRecordWriter<'w> {
    /// Records to `out`, the file `path` (for messages), wrapped at
    /// `line_length` bases.
    pub fn new(out: &'w mut dyn Write, path: &'w Path, line_length: i32, empty: Empty) -> Self {
        Self {
            out,
            path,
            wrap: u64::from(line_length.unsigned_abs()),
            empty,
            column: 0,
        }
    }

    fn write(&mut self, bytes: &[u8]) -> Result<()> {
        self.out.write_all(bytes).map_err(|source| Error::Output {
            path: self.path.to_path_buf(),
            source,
        })
    }

    /// The name line of the next record; `name` is written as UTF-8.
    pub fn begin(&mut self, name: &str) -> Result<()> {
        self.column = 0;
        self.write(b">")?;
        self.write(name.as_bytes())?;
        self.write(b"\n")
    }

    /// [`Self::begin`] with a name of one character per byte.
    pub fn begin_latin1(&mut self, name: &[u8]) -> Result<()> {
        self.column = 0;
        self.write(b">")?;
        self.write(&crate::java::latin1_utf8(name))?;
        self.write(b"\n")
    }

    /// The next bases of the record.
    pub fn bases(&mut self, mut chunk: &[u8]) -> Result<()> {
        while !chunk.is_empty() {
            let take = if self.column == 0 {
                if self.wrap == 0 { 1 } else { self.wrap }
            } else if self.wrap == 0 {
                return Err(Error::Metric(
                    "java.lang.ArithmeticException: / by zero".to_owned(),
                ));
            } else {
                let into = self.column % self.wrap;
                if into == 0 {
                    self.write(b"\n")?;
                }
                self.wrap - into
            };
            let take = usize::try_from(take).unwrap_or(usize::MAX).min(chunk.len());
            let (line, rest) = chunk.split_at(take);
            if line.is_ascii() {
                self.write(line)?;
            } else {
                for &b in line {
                    self.write(java_char_bytes(b))?;
                }
            }
            self.column += take as u64;
            chunk = rest;
        }
        Ok(())
    }

    /// The record's last line end; true when it held no base.
    pub fn end(&mut self) -> Result<bool> {
        let empty = self.column == 0;
        if !empty || self.empty == Empty::BlankLine {
            self.write(b"\n")?;
        }
        self.column = 0;
        Ok(empty)
    }
}

#[cfg(test)]
mod tests;
