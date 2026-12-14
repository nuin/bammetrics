//! Little-endian reads over a byte slice (`ByteBuffer` with
//! `ByteOrder.LITTLE_ENDIAN`) and the checks of Picard's
//! `MMapBackedIteratorFactory` before a binary file is read whole.

use std::io::Read;
use std::path::Path;

use super::{absolute, assert_readable, named, picard};
use crate::error::{Error, Result};

/// A read position in a byte slice. A read past the end is Java's
/// `BufferUnderflowException`, named.
pub struct Cursor<'a> {
    bytes: &'a [u8],
    at: usize,
    /// What the bytes are, for the underflow error.
    what: &'a str,
}

impl<'a> Cursor<'a> {
    pub fn new(bytes: &'a [u8], what: &'a str) -> Self {
        Self { bytes, at: 0, what }
    }

    pub fn remaining(&self) -> usize {
        self.bytes.len() - self.at
    }

    pub fn position(&self) -> usize {
        self.at
    }

    pub fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if self.remaining() < n {
            return Err(named(format!(
                "{} ends after {} bytes, {} more were expected",
                self.what,
                self.bytes.len(),
                n - self.remaining()
            )));
        }
        let out = &self.bytes[self.at..self.at + n];
        self.at += n;
        Ok(out)
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        Ok(self.take(N)?.try_into().expect("N bytes taken"))
    }

    pub fn u8(&mut self) -> Result<u8> {
        Ok(self.array::<1>()?[0])
    }

    /// `ByteBuffer.get`: a signed byte.
    pub fn i8(&mut self) -> Result<i8> {
        Ok(self.u8()? as i8)
    }

    /// `UnsignedTypeUtil.uShortToInt(getShort())`.
    pub fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.array()?))
    }

    pub fn i16(&mut self) -> Result<i16> {
        Ok(i16::from_le_bytes(self.array()?))
    }

    pub fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.array()?))
    }

    /// `UnsignedTypeUtil.uIntToLong(getInt())`.
    pub fn u32(&mut self) -> Result<i64> {
        Ok(i64::from(u32::from_le_bytes(self.array()?)))
    }

    pub fn f32(&mut self) -> Result<f32> {
        Ok(f32::from_le_bytes(self.array()?))
    }
}

/// The length of `path`, as `File.length` (0 when it cannot be read).
pub fn file_len(path: &Path) -> u64 {
    std::fs::metadata(path).map_or(0, |m| m.len())
}

/// `MMapBackedIteratorFactory.checkFactoryVars`, then the whole file under
/// `cap` bytes: `assertFileIsReadable`, `Header size(H) is greater than
/// file size(S) for file /abs`.
pub fn read_binary(path: &Path, header_size: u64, cap: u64) -> Result<Vec<u8>> {
    assert_readable(path)?;
    let len = file_len(path);
    if header_size > len {
        return Err(picard(format!(
            "Header size({header_size}) is greater than file size({len}) for file {}",
            absolute(path)
        )));
    }
    read_capped(path, cap)
}

/// The whole of `path`, refused past `cap` bytes before a buffer is made.
pub fn read_capped(path: &Path, cap: u64) -> Result<Vec<u8>> {
    let len = file_len(path);
    if len > cap {
        return Err(over_cap(path, len, cap));
    }
    let file = std::fs::File::open(path).map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })?;
    let mut bytes = Vec::with_capacity(usize::try_from(len).unwrap_or(0));
    file.take(cap + 1)
        .read_to_end(&mut bytes)
        .map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
    if bytes.len() as u64 > cap {
        return Err(over_cap(path, bytes.len() as u64, cap));
    }
    Ok(bytes)
}

fn over_cap(path: &Path, len: u64, cap: u64) -> Error {
    named(format!(
        "{} holds {len} bytes, more than the {cap} this reader takes",
        absolute(path)
    ))
}

/// `BinaryFileIterator.assertTotalElementsEqual`: the element count, then
/// the bytes left over.
pub fn assert_total_elements(
    path: &Path,
    len: u64,
    header: u64,
    element: u64,
    expected: i64,
) -> Result<()> {
    let found = (len - header) / element;
    if i64::try_from(found).ok() != Some(expected) {
        return Err(picard(format!(
            "Expected {expected} elements in file but found {found} elements! File({})",
            absolute(path)
        )));
    }
    if !(len - header).is_multiple_of(element) {
        return Err(picard(format!(
            "Malformed file, expected {} bytes in file, found {len} bytes for file({})",
            header as i64 + expected * element as i64,
            absolute(path)
        )));
    }
    Ok(())
}
