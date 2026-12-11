//! BGZF blocks as htsjdk 5.0.0's `BlockCompressedInputStream` reads them for
//! `BAMFileReader`: one block per `available()` call, the block header
//! checked by `processNextBlock`, the block inflated and checked by
//! `BlockGunzipper.unzipBlock`.
//!
//! Each failure carries the Java exception htsjdk throws, so the reader can
//! tell the `SAMFormatException` the validator catches from the
//! `FileTruncatedException` it reports and from everything else, which ends
//! the run. The CRC is checked only once [`Bgzf::check_crcs`] is called:
//! `BAMFileReader` reads the header before `enableCrcChecking`, so the blocks
//! the header read pulled are never checked (probes `badcrc`, `badcrc_hdr`).
//!
//! [`Bgzf::seek`] and [`Bgzf::file_pointer`] are `seek` and `getFilePointer`
//! (W31, R38), for the index check: the block read last is kept with its
//! address and compressed size, and reused when a seek names its address.

use std::io::{Read, Seek, SeekFrom};

use zlib_rs::{Inflate, InflateFlush, Status};

use super::Thrown;

/// `BLOCK_HEADER_LENGTH`.
const HEADER_BYTES: usize = 18;
/// `BLOCK_FOOTER_LENGTH`.
const FOOTER_BYTES: usize = 8;
/// `MAX_COMPRESSED_BLOCK_SIZE`, the largest block `processNextBlock` takes.
const MAX_BLOCK_BYTES: usize = 1 << 16;
/// The output of one inflate call: a block's buffer grows in these steps up
/// to its ISIZE, so an ISIZE the data does not back costs no memory.
const INFLATE_STEP: usize = 1 << 16;

pub(super) struct Bgzf<R> {
    inner: R,
    /// `getSource()`: the file name for the messages that carry it.
    source: String,
    /// The block handed out, and the bytes of it already read.
    block: Vec<u8>,
    at: usize,
    /// The compressed block being read.
    compressed: Vec<u8>,
    inflate: Inflate,
    check_crcs: bool,
    /// `mCurrentBlock != null`: a block was read (or failed to be).
    has_block: bool,
    /// `mBlockAddress` and `mBlockCompressedSize` of the block held.
    address: u64,
    compressed_size: u64,
    /// `mStreamOffset`: the file offset of the next block read.
    stream_offset: u64,
    /// The file's length, read at the first `eof()`.
    length: Option<u64>,
}

impl<R: Read> Bgzf<R> {
    pub(super) fn new(inner: R, source: String) -> Self {
        Self {
            inner,
            source,
            block: Vec::new(),
            at: 0,
            compressed: vec![0; MAX_BLOCK_BYTES],
            inflate: Inflate::new(false, 15),
            check_crcs: false,
            has_block: false,
            address: 0,
            compressed_size: 0,
            stream_offset: 0,
            length: None,
        }
    }

    /// `setCheckCrcs(true)`: every block read from now on has its CRC checked.
    pub(super) fn check_crcs(&mut self) {
        self.check_crcs = true;
    }

    /// `InputStream.read(byte[], int, int)`: `None` is Java's -1, returned
    /// when the first `available()` finds no byte (the end of the file, or
    /// an empty block). A read that copied some bytes returns them.
    pub(super) fn read(&mut self, out: &mut [u8]) -> Result<Option<usize>, Thrown> {
        let mut done = 0;
        while done < out.len() {
            let available = self.available()?;
            if available == 0 {
                if done == 0 {
                    return Ok(None);
                }
                break;
            }
            let n = available.min(out.len() - done);
            out[done..done + n].copy_from_slice(&self.block[self.at..self.at + n]);
            self.at += n;
            done += n;
        }
        Ok(Some(done))
    }

    /// `available()`: the next block is read when the current one is spent.
    fn available(&mut self) -> Result<usize, Thrown> {
        if self.at == self.block.len() {
            self.read_block()?;
        }
        Ok(self.block.len() - self.at)
    }

    /// `readBytes` on the underlying stream: as many bytes as it gives, up to `len`.
    fn fill(&mut self, from: usize, len: usize) -> Result<usize, Thrown> {
        let mut got = 0;
        while got < len {
            match self
                .inner
                .read(&mut self.compressed[from + got..from + len])
            {
                Ok(0) => break,
                Ok(n) => got += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(Thrown::Io(e.to_string())),
            }
        }
        Ok(got)
    }

    /// `readBlock`: `processNextBlock`, then its exception rethrown.
    fn read_block(&mut self) -> Result<(), Thrown> {
        self.block.clear();
        self.at = 0;
        self.has_block = true;
        self.address = self.stream_offset;
        self.compressed_size = 0;
        let header = self.fill(0, HEADER_BYTES)?;
        self.stream_offset += header as u64;
        self.compressed_size = header as u64;
        if header == 0 {
            return Ok(());
        }
        if header != HEADER_BYTES {
            return Err(Thrown::Io(format!(
                "Incorrect header size for file: {}",
                self.source
            )));
        }
        let length = usize::from(u16::from_le_bytes([
            self.compressed[16],
            self.compressed[17],
        ])) + 1;
        self.compressed_size = length as u64;
        if length < HEADER_BYTES {
            return Err(Thrown::Io(format!(
                "Unexpected compressed block length: {length} for {}",
                self.source
            )));
        }
        let rest = length - HEADER_BYTES;
        let got = self.fill(HEADER_BYTES, rest)?;
        self.stream_offset += got as u64;
        if got != rest {
            return Err(Thrown::Truncated(format!(
                "Premature end of file: {}",
                self.source
            )));
        }
        self.inflate_block(length)
    }

    /// `inflateBlock` and `BlockGunzipper.unzipBlock`.
    fn inflate_block(&mut self, length: usize) -> Result<(), Thrown> {
        let block = &self.compressed[..length];
        let word = |at: usize| u32::from_le_bytes(block[at..at + 4].try_into().expect("4 bytes"));
        let isize = word(length - 4) as i32;
        if isize < 0 {
            return Err(Thrown::Other(format!(
                "{} has invalid uncompressedLength: {isize}",
                self.source
            )));
        }
        if block[..4] != [0x1f, 0x8b, 0x08, 0x04] || block[10..12] != [6, 0] {
            return Err(Thrown::Format("Invalid GZIP header".to_owned()));
        }
        let Some(deflated) = length.checked_sub(HEADER_BYTES + FOOTER_BYTES) else {
            // `Inflater.setInput` with a negative length.
            return Err(Thrown::Other(format!(
                "java.lang.ArrayIndexOutOfBoundsException: Range [{HEADER_BYTES}, {HEADER_BYTES} + {}) out of bounds for length {}",
                length as i64 - (HEADER_BYTES + FOOTER_BYTES) as i64,
                MAX_BLOCK_BYTES
            )));
        };
        let expected_crc = word(length - 8);
        let input = &block[HEADER_BYTES..HEADER_BYTES + deflated];
        let wanted = isize as usize;
        self.inflate.reset(false);
        let mut out = std::mem::take(&mut self.block);
        loop {
            let produced = self.inflate.total_out() as usize;
            if produced == wanted {
                break;
            }
            let grow = (wanted - produced).min(INFLATE_STEP);
            out.resize(produced + grow, 0);
            let consumed = self.inflate.total_in() as usize;
            let status = self
                .inflate
                .decompress(
                    &input[consumed..],
                    &mut out[produced..],
                    InflateFlush::NoFlush,
                )
                .map_err(|e| {
                    let text = self.inflate.error_message().unwrap_or(e.as_str());
                    Thrown::Other(format!("java.util.zip.DataFormatException: {text}"))
                })?;
            let progress = self.inflate.total_out() as usize > produced;
            if status == Status::StreamEnd || !progress {
                break;
            }
        }
        out.truncate(self.inflate.total_out() as usize);
        self.block = out;
        if self.block.len() != wanted {
            self.block.clear();
            return Err(Thrown::Format("Did not inflate expected amount".to_owned()));
        }
        if self.check_crcs && crc32(&self.block) != expected_crc {
            self.block.clear();
            return Err(Thrown::Format("CRC mismatch".to_owned()));
        }
        Ok(())
    }
}

impl<R: Read + Seek> Bgzf<R> {
    /// `seek(pos)`: the block at the address of `vfp`, the one held when the
    /// address is its own, else read anew. An `IOException` stored in the
    /// block read (a cut header, a bad length, a block cut short, a read
    /// error) is dropped, as `nextBlock` drops it, and `available()` reads
    /// the block after; an exception out of the inflate leaves at once. An
    /// offset past the block's bytes, or at their end when the file goes
    /// on, is `Invalid file pointer`.
    pub(super) fn seek(&mut self, vfp: u64) -> Result<(), Thrown> {
        let address = vfp >> 16;
        let offset = (vfp & 0xFFFF) as usize;
        let available = if self.has_block && self.address == address {
            self.block.len()
        } else {
            self.inner
                .seek(SeekFrom::Start(address))
                .map_err(|e| Thrown::Io(e.to_string()))?;
            self.stream_offset = address;
            match self.read_block() {
                Ok(()) | Err(Thrown::Io(_) | Thrown::Truncated(_)) => {}
                Err(thrown) => return Err(thrown),
            }
            self.at = 0;
            self.available()?
        };
        if offset > available || (offset == available && !self.eof()?) {
            return Err(Thrown::Io(format!(
                "Invalid file pointer: {} for {}",
                vfp as i64, self.source
            )));
        }
        self.at = offset;
        Ok(())
    }

    /// `eof()`: the file read to its end, or only the 28-byte end-of-file
    /// block left after the block held.
    fn eof(&mut self) -> Result<bool, Thrown> {
        let length = match self.length {
            Some(length) => length,
            None => {
                let io = |e: std::io::Error| Thrown::Io(e.to_string());
                let length = self.inner.seek(SeekFrom::End(0)).map_err(io)?;
                self.inner
                    .seek(SeekFrom::Start(self.stream_offset))
                    .map_err(io)?;
                self.length = Some(length);
                length
            }
        };
        Ok(self.stream_offset == length
            || length as i64 - (self.address + self.compressed_size) as i64 == 28)
    }
}

impl<R> Bgzf<R> {
    /// `getFilePointer()`: the start of the next block once the block held
    /// is read to its end.
    pub(super) fn file_pointer(&self) -> u64 {
        if !self.has_block {
            return 0;
        }
        if self.at > 0 && self.at == self.block.len() {
            return (self.address + self.compressed_size) << 16;
        }
        (self.address << 16) | self.at as u64
    }
}

/// CRC-32 (IEEE), `java.util.zip.CRC32`.
fn crc32(bytes: &[u8]) -> u32 {
    zlib_rs::crc32::crc32(0, bytes)
}
