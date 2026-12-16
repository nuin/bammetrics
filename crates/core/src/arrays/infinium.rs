//! Little-endian binary reader and writer primitives for Illumina Infinium
//! data files (`.bpm`, `.egt`, `.gtc`, `.adpc.bin`), matching Picard 3.5.0's
//! `picard.arrays.illumina.InfiniumDataFile`.
//!
//! Every allocation is capped before allocating so truncated or hostile binary
//! files fail with an informative error instead of exhausting memory.

use std::fs::File;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};

/// Maximum binary file size read into memory (1 GiB).
pub const MAX_FILE_BYTES: u64 = 1 << 30;
/// Maximum length of a single .NET 7-bit-encoded string (64 MiB).
pub const MAX_STRING_BYTES: usize = 64 << 20;
/// Maximum element count for array allocations (50 million loci/codes).
pub const MAX_ARRAY_LEN: usize = 50_000_000;
/// Maximum TOC entry count in a GTC file.
pub const MAX_TOC_ENTRIES: usize = 4096;

/// One GTC table-of-contents entry `(id, offset)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FileToc {
    pub id: i16,
    pub offset: i32,
}

/// Cursor over a cached binary Infinium file.
pub struct InfiniumReader {
    path: PathBuf,
    data: Vec<u8>,
    pos: usize,
}

impl InfiniumReader {
    /// Read a regular file into memory under [`MAX_FILE_BYTES`].
    pub fn open(path: &Path) -> Result<Self> {
        let meta = std::fs::metadata(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        if meta.is_dir() {
            return Err(Error::Input {
                path: path.to_path_buf(),
                source: io::Error::other("Cannot read file because it is a directory"),
            });
        }
        if !meta.is_file() {
            return Err(Error::Metric(format!(
                "{}: not a regular file",
                path.display()
            )));
        }
        let mut data = Vec::new();
        File::open(path)
            .map_err(|source| Error::Input {
                path: path.to_path_buf(),
                source,
            })?
            .take(MAX_FILE_BYTES + 1)
            .read_to_end(&mut data)
            .map_err(|source| Error::Input {
                path: path.to_path_buf(),
                source,
            })?;
        if data.len() as u64 > MAX_FILE_BYTES {
            return Err(Error::Metric(format!(
                "{}: file exceeds {MAX_FILE_BYTES}-byte cap",
                path.display()
            )));
        }
        Ok(Self {
            path: path.to_path_buf(),
            data,
            pos: 0,
        })
    }

    /// Wrap an in-memory byte slice (for unit tests).
    #[cfg(test)]
    pub fn from_bytes(path: PathBuf, data: Vec<u8>) -> Self {
        Self { path, data, pos: 0 }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn len(&self) -> usize {
        self.data.len()
    }

    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    pub fn remaining(&self) -> usize {
        self.data.len().saturating_sub(self.pos)
    }

    pub fn format_err(&self, message: impl Into<String>) -> Error {
        Error::Metric(format!("{}: {}", self.path.display(), message.into()))
    }

    /// Seek to an absolute offset from the start of the file (matching
    /// `stream.reset(); stream.skipBytes(offset)`).
    pub fn seek_to(&mut self, offset: i32) -> Result<()> {
        if offset < 0 {
            return Err(self.format_err(format!("negative file offset {offset}")));
        }
        let target = offset as usize;
        if target > self.data.len() {
            return Err(self.format_err(format!(
                "offset {target} past end of file ({} bytes)",
                self.data.len()
            )));
        }
        self.pos = target;
        Ok(())
    }

    /// Advance by `n` bytes; fails if the file ends early (matching
    /// `DataInputStream.skipBytes` followed by a read, or exact skip).
    pub fn skip_bytes(&mut self, n: usize) -> Result<()> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or_else(|| self.format_err("byte skip overflow"))?;
        if end > self.data.len() {
            return Err(self.format_err(format!(
                "unexpected end of file skipping {n} bytes at offset {}",
                self.pos
            )));
        }
        self.pos = end;
        Ok(())
    }

    pub fn read_bytes(&mut self, n: usize) -> Result<&[u8]> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or_else(|| self.format_err("byte read overflow"))?;
        if end > self.data.len() {
            return Err(self.format_err(format!(
                "unexpected end of file reading {n} bytes at offset {}",
                self.pos
            )));
        }
        let slice = &self.data[self.pos..end];
        self.pos = end;
        Ok(slice)
    }

    pub fn read_u8(&mut self) -> Result<u8> {
        let b = self.read_bytes(1)?[0];
        Ok(b)
    }

    pub fn read_i8(&mut self) -> Result<i8> {
        Ok(self.read_u8()? as i8)
    }

    pub fn read_u16_le(&mut self) -> Result<u16> {
        let b = self.read_bytes(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    pub fn read_i16_le(&mut self) -> Result<i16> {
        let b = self.read_bytes(2)?;
        Ok(i16::from_le_bytes([b[0], b[1]]))
    }

    pub fn read_i32_le(&mut self) -> Result<i32> {
        let b = self.read_bytes(4)?;
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    pub fn read_f32_le(&mut self) -> Result<f32> {
        let b = self.read_bytes(4)?;
        Ok(f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    /// Read a .NET 7-bit-encoded length-prefixed string
    /// (`InfiniumDataFile.parseString`).
    pub fn read_string(&mut self) -> Result<String> {
        let mut total_length: usize = 0;
        let mut shift: u32 = 0;
        loop {
            let partial = self.read_u8()?;
            if shift >= 28 && (partial & 0x7F) > 0x0F {
                return Err(self.format_err("7-bit string length overflow"));
            }
            total_length |= ((partial & 0x7F) as usize) << shift;
            if (partial & 0x80) == 0 {
                break;
            }
            shift += 7;
            if shift > 35 {
                return Err(self.format_err("7-bit string length exceeds 5 bytes"));
            }
        }
        if total_length == 0 {
            return Ok(String::new());
        }
        if total_length > MAX_STRING_BYTES {
            return Err(self.format_err(format!(
                "string length {total_length} exceeds {MAX_STRING_BYTES}-byte cap"
            )));
        }
        let bytes = self.read_bytes(total_length)?;
        // Picard's byteArrayToCharArray maps each signed byte to Java char;
        // for ASCII (all standard BPM/EGT/GTC strings) this is direct.
        if bytes.is_ascii() {
            // Safe: validated ASCII is valid UTF-8.
            Ok(String::from_utf8(bytes.to_vec()).expect("ASCII is UTF-8"))
        } else {
            let utf16: Vec<u16> = bytes.iter().map(|&b| (b as i8) as i16 as u16).collect();
            Ok(String::from_utf16_lossy(&utf16))
        }
    }

    /// `InfiniumDataFile.skipString`: reads one signed byte length and skips
    /// that many bytes (negative skips 0, matching Java's `skipBytes`).
    pub fn skip_string_u8(&mut self) -> Result<()> {
        let len = self.read_i8()?;
        if len > 0 {
            self.skip_bytes(len as usize)?;
        }
        Ok(())
    }

    /// Validate a non-negative array length against [`MAX_ARRAY_LEN`] and the
    /// remaining bytes (`element_size` bytes per item).
    pub fn check_array_len(&self, raw_len: i32, element_size: usize, what: &str) -> Result<usize> {
        if raw_len < 0 {
            return Err(self.format_err(format!("negative {what} count: {raw_len}")));
        }
        let len = raw_len as usize;
        if len > MAX_ARRAY_LEN {
            return Err(self.format_err(format!("{what} count {len} exceeds {MAX_ARRAY_LEN} cap")));
        }
        if let Some(min_bytes) = len.checked_mul(element_size) {
            if min_bytes > self.remaining() {
                return Err(self.format_err(format!(
                    "{what} count {len} ({min_bytes} bytes) exceeds remaining {} bytes",
                    self.remaining()
                )));
            }
        } else {
            return Err(self.format_err(format!("{what} size overflow")));
        }
        Ok(len)
    }

    /// Parse a signed byte array returned as `i32`s (`parseByteArrayAsInts`).
    pub fn read_i8_array_as_i32(&mut self, count: usize) -> Result<Vec<i32>> {
        let bytes = self.read_bytes(count)?;
        Ok(bytes.iter().map(|&b| i32::from(b as i8)).collect())
    }

    /// Parse a length-prefixed signed byte array at `toc.offset` (`parseByteArray`).
    pub fn read_i8_array_at(&mut self, toc: FileToc) -> Result<Vec<i8>> {
        self.seek_to(toc.offset)?;
        let raw_len = self.read_i32_le()?;
        let len = self.check_array_len(raw_len, 1, "byte array")?;
        let bytes = self.read_bytes(len)?;
        Ok(bytes.iter().map(|&b| b as i8).collect())
    }

    /// Parse a length-prefixed unsigned 16-bit array promoted to `i32` at
    /// `toc.offset` (`parseUnsignedShortArray`).
    pub fn read_u16_array_at(&mut self, toc: FileToc) -> Result<Vec<i32>> {
        self.seek_to(toc.offset)?;
        let raw_len = self.read_i32_le()?;
        let len = self.check_array_len(raw_len, 2, "unsigned short array")?;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            out.push(i32::from(self.read_u16_le()?));
        }
        Ok(out)
    }

    /// Parse a length-prefixed `f32` array at `toc.offset` (`parseFloatArray`).
    pub fn read_f32_array_at(&mut self, toc: FileToc) -> Result<Vec<f32>> {
        self.seek_to(toc.offset)?;
        let raw_len = self.read_i32_le()?;
        let len = self.check_array_len(raw_len, 4, "float array")?;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            out.push(self.read_f32_le()?);
        }
        Ok(out)
    }

    pub fn read_string_at(&mut self, toc: FileToc) -> Result<String> {
        self.seek_to(toc.offset)?;
        self.read_string()
    }

    pub fn read_i32_at(&mut self, toc: FileToc) -> Result<i32> {
        self.seek_to(toc.offset)?;
        self.read_i32_le()
    }

    pub fn read_u16_at(&mut self, toc: FileToc) -> Result<u16> {
        self.seek_to(toc.offset)?;
        self.read_u16_le()
    }

    pub fn read_f32_at(&mut self, toc: FileToc) -> Result<f32> {
        self.seek_to(toc.offset)?;
        self.read_f32_le()
    }

    /// Read `count` TOC entries (`getTableOfContents`).
    pub fn read_toc(&mut self, count: i32) -> Result<Vec<FileToc>> {
        if count < 0 || count as usize > MAX_TOC_ENTRIES {
            return Err(self.format_err(format!(
                "invalid GTC TOC entry count {count} (max {MAX_TOC_ENTRIES})"
            )));
        }
        let n = count as usize;
        if n * 6 > self.remaining() {
            return Err(self.format_err(format!(
                "GTC TOC ({} bytes) exceeds remaining {} bytes",
                n * 6,
                self.remaining()
            )));
        }
        let mut out = Vec::with_capacity(n);
        for _ in 0..n {
            let id = self.read_i16_le()?;
            let offset = self.read_i32_le()?;
            out.push(FileToc { id, offset });
        }
        Ok(out)
    }
}

/// Write an unsigned 16-bit value in little-endian format
/// (`InfiniumDataFile.writeUnsignedShort`).
pub fn write_unsigned_short(out: &mut impl Write, value: i32) -> Result<()> {
    if !(0..=65535).contains(&value) {
        return Err(Error::Usage(format!(
            "Value {value} is out of range for a unsigned short"
        )));
    }
    let bytes = (value as u16).to_le_bytes();
    out.write_all(&bytes).map_err(|source| Error::Output {
        path: PathBuf::from("<stream>"),
        source,
    })
}

/// Write a 32-bit float in little-endian format (`InfiniumDataFile.writeFloat`).
pub fn write_f32_le(out: &mut impl Write, value: f32) -> io::Result<()> {
    out.write_all(&value.to_bits().to_le_bytes())
}

/// Encode a string with .NET 7-bit length prefix (used in tests).
#[cfg(test)]
pub(crate) fn encode_string(buf: &mut Vec<u8>, s: &str) {
    let mut len = s.len();
    loop {
        let mut byte = (len & 0x7F) as u8;
        len >>= 7;
        if len > 0 {
            byte |= 0x80;
        }
        buf.push(byte);
        if len == 0 {
            break;
        }
    }
    buf.extend_from_slice(s.as_bytes());
}
