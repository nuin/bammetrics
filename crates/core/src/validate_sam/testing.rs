//! A raw-bytes BAM writer for tests and fixture generators (wave W29, ruling R28).
//!
//! [`Fields`] is one BAM record with every field free of the bytes behind it:
//! `l_read_name`, `n_cigar_op` and `l_seq` may disagree with the name, the CIGAR
//! words and the bases that follow, and `block_size` takes a delta. [`RawBam`]
//! writes the header and the records as BGZF blocks and breaks chosen blocks
//! ([`Breaker`]): a wrong CRC or ISIZE, a payload that does not inflate, a block
//! cut short, no end-of-file block. Blocks are deflated by `bgzf_copy::write_blocks`
//! at level 6; the bytes differ from Python's zlib, the inflated payloads do not
//! (`tests/concordance/raw_bam.py` is the twin, and the test `python_and_rust_agree`
//! holds the two to the same payloads, CRC and ISIZE).
//!
//! Positions are the BAM's own: `pos` 99 is SAM position 100, -1 is none.

use std::io;
use std::path::Path;

use crate::bgzf_copy::{EOF_BLOCK, write_blocks};

/// The most inflated bytes of one block the writer cuts, as the Python twin.
pub const BLOCK_BYTES: usize = 0xFF00;
/// The base letters of a 4-bit code.
const NT: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// The bin of the zero-based half-open interval `[beg, end)` (SAM specification 5.3).
pub fn reg2bin(beg: i32, end: i32) -> u16 {
    let end = end - 1;
    for (shift, first) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return (first + (beg >> shift)) as u16;
        }
    }
    0
}

/// `RG:Z:rg1`, the tag every base record carries.
pub fn tag_z(tag: &str, value: &str) -> Vec<u8> {
    let mut out = tag.as_bytes().to_vec();
    out.push(b'Z');
    out.extend_from_slice(value.as_bytes());
    out.push(0);
    out
}

/// One BAM record, each fixed field as written to the file.
#[derive(Clone, Debug)]
pub struct Fields {
    /// The name field as written, its NUL included (empty for none).
    pub name: Vec<u8>,
    pub ref_id: i32,
    /// Zero-based; -1 for none.
    pub pos: i32,
    pub mapq: u8,
    pub bin: u16,
    pub flag: u16,
    /// CIGAR words, `length << 4 | operator`; an operator above 8 is no operator.
    pub cigar: Vec<u32>,
    /// The bases as letters.
    pub seq: Vec<u8>,
    /// The quality bytes as written (0xFF for none).
    pub qual: Vec<u8>,
    pub mate_ref_id: i32,
    pub mate_pos: i32,
    pub tlen: i32,
    /// The tag bytes as written.
    pub tags: Vec<u8>,
    /// Replaces `name.len()` in the fixed fields.
    pub l_read_name: Option<u8>,
    /// Replaces `cigar.len()` in the fixed fields.
    pub n_cigar_op: Option<u16>,
    /// Replaces `seq.len()` in the fixed fields.
    pub l_seq: Option<i32>,
    /// Added to the `block_size` the body has.
    pub block_size_delta: i32,
}

impl Fields {
    /// A mapped read of ten bases at SAM position 100 of reference 0: flag 0, MAPQ 60,
    /// `10M`, quality 30, no mate, `RG:Z:rg1` and `NM:C:0`.
    pub fn mapped(name: &str) -> Self {
        let mut tags = tag_z("RG", "rg1");
        tags.extend_from_slice(b"NMC\0");
        Fields {
            name: name_field(name),
            ref_id: 0,
            pos: 99,
            mapq: 60,
            bin: reg2bin(99, 109),
            flag: 0,
            cigar: vec![10 << 4],
            seq: b"ACGTACGTAC".to_vec(),
            qual: vec![30; 10],
            mate_ref_id: -1,
            mate_pos: -1,
            tlen: 0,
            tags,
            l_read_name: None,
            n_cigar_op: None,
            l_seq: None,
            block_size_delta: 0,
        }
    }

    /// An unmapped read: flag 4, no reference, no position, no CIGAR, ten bases of
    /// quality 30, `RG:Z:rg1`.
    pub fn unmapped(name: &str) -> Self {
        Fields {
            ref_id: -1,
            pos: -1,
            mapq: 0,
            bin: 4680,
            flag: 4,
            cigar: Vec::new(),
            tags: tag_z("RG", "rg1"),
            ..Fields::mapped(name)
        }
    }

    /// The record with its `block_size` prefix.
    pub fn bytes(&self) -> Vec<u8> {
        let mut body = Vec::new();
        body.extend_from_slice(&self.ref_id.to_le_bytes());
        body.extend_from_slice(&self.pos.to_le_bytes());
        body.push(self.l_read_name.unwrap_or(self.name.len() as u8));
        body.push(self.mapq);
        body.extend_from_slice(&self.bin.to_le_bytes());
        body.extend_from_slice(
            &self
                .n_cigar_op
                .unwrap_or(self.cigar.len() as u16)
                .to_le_bytes(),
        );
        body.extend_from_slice(&self.flag.to_le_bytes());
        body.extend_from_slice(&self.l_seq.unwrap_or(self.seq.len() as i32).to_le_bytes());
        body.extend_from_slice(&self.mate_ref_id.to_le_bytes());
        body.extend_from_slice(&self.mate_pos.to_le_bytes());
        body.extend_from_slice(&self.tlen.to_le_bytes());
        body.extend_from_slice(&self.name);
        for word in &self.cigar {
            body.extend_from_slice(&word.to_le_bytes());
        }
        let mut packed = vec![0u8; self.seq.len().div_ceil(2)];
        for (i, base) in self.seq.iter().enumerate() {
            let code = NT.iter().position(|b| b == base).unwrap_or(15) as u8;
            packed[i / 2] |= code << if i % 2 == 0 { 4 } else { 0 };
        }
        body.extend_from_slice(&packed);
        body.extend_from_slice(&self.qual);
        body.extend_from_slice(&self.tags);
        let size = body.len() as i32 + self.block_size_delta;
        let mut out = size.to_le_bytes().to_vec();
        out.extend_from_slice(&body);
        out
    }
}

/// `name` and a NUL.
pub fn name_field(name: &str) -> Vec<u8> {
    let mut out = name.as_bytes().to_vec();
    out.push(0);
    out
}

/// A way to break the BGZF stream of a [`RawBam`]; block indexes count every block
/// written, the header's first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Breaker {
    /// Drop this many bytes from the end of the last data block (its BSIZE still
    /// names the whole block).
    CutLastBlock(usize),
    /// A CRC-32 of 0 in this block.
    BadCrc(usize),
    /// An ISIZE one too long in this block.
    BadIsize(usize),
    /// A payload whose first byte is a reserved block type, so it does not inflate.
    BadDeflate(usize),
    /// No end-of-file block.
    NoEof,
}

/// A BAM written as raw bytes: a header, records, block boundaries and breakers.
#[derive(Clone, Debug)]
pub struct RawBam {
    chunks: Vec<Vec<u8>>,
    breakers: Vec<Breaker>,
}

impl RawBam {
    /// A BAM with this SAM header text and binary reference list; records follow in
    /// the same block until [`RawBam::break_block`].
    pub fn new(text: &str, refs: &[(&str, u32)]) -> Self {
        Self::with_text_bytes(text.as_bytes(), refs)
    }

    /// [`RawBam::new`] with the header text as bytes (one Java character
    /// each when htsjdk reads them).
    pub fn with_text_bytes(text: &[u8], refs: &[(&str, u32)]) -> Self {
        let mut head = b"BAM\x01".to_vec();
        head.extend_from_slice(&(text.len() as i32).to_le_bytes());
        head.extend_from_slice(text);
        head.extend_from_slice(&(refs.len() as i32).to_le_bytes());
        for (name, length) in refs {
            head.extend_from_slice(&(name.len() as i32 + 1).to_le_bytes());
            head.extend_from_slice(name.as_bytes());
            head.push(0);
            head.extend_from_slice(&(*length as i32).to_le_bytes());
        }
        RawBam {
            chunks: vec![head],
            breakers: Vec::new(),
        }
    }

    /// Append a record.
    pub fn record(self, fields: Fields) -> Self {
        self.raw(fields.bytes())
    }

    /// Append bytes as they are (a record with its `block_size`, or a part of one).
    pub fn raw(mut self, bytes: Vec<u8>) -> Self {
        self.chunks
            .last_mut()
            .expect("a chunk")
            .extend_from_slice(&bytes);
        self
    }

    /// End the current block: what follows starts a block of its own.
    pub fn break_block(mut self) -> Self {
        self.chunks.push(Vec::new());
        self
    }

    /// Break the stream.
    pub fn breaker(mut self, breaker: Breaker) -> Self {
        self.breakers.push(breaker);
        self
    }

    /// The file's bytes.
    pub fn bytes(&self) -> Vec<u8> {
        let mut blocks: Vec<Vec<u8>> = Vec::new();
        for chunk in &self.chunks {
            if chunk.is_empty() {
                blocks.push(EOF_BLOCK.to_vec());
            }
            for piece in chunk.chunks(BLOCK_BYTES) {
                blocks.push(block(piece));
            }
        }
        let mut eof = true;
        for breaker in &self.breakers {
            match *breaker {
                Breaker::CutLastBlock(n) => {
                    let last = blocks.last_mut().expect("a block");
                    last.truncate(last.len().saturating_sub(n));
                }
                Breaker::BadCrc(i) => {
                    let b = &mut blocks[i];
                    let at = b.len() - 8;
                    b[at..at + 4].copy_from_slice(&0u32.to_le_bytes());
                }
                Breaker::BadIsize(i) => {
                    let b = &mut blocks[i];
                    let at = b.len() - 4;
                    let isize = u32::from_le_bytes(b[at..].try_into().expect("4 bytes")) + 1;
                    b[at..].copy_from_slice(&isize.to_le_bytes());
                }
                Breaker::BadDeflate(i) => blocks[i][18] = 0x07,
                Breaker::NoEof => eof = false,
            }
        }
        let mut out: Vec<u8> = blocks.concat();
        if eof {
            out.extend_from_slice(&EOF_BLOCK);
        }
        out
    }

    /// Write [`RawBam::bytes`] to `path`.
    pub fn write(&self, path: &Path) -> io::Result<()> {
        std::fs::write(path, self.bytes())
    }
}

/// One BGZF block holding `data`, at most [`BLOCK_BYTES`] bytes.
fn block(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    write_blocks(&mut out, data, 6).expect("a Vec takes the bytes");
    out
}

#[cfg(test)]
mod tests;
