//! CRAM input of `ValidateSamFile` (wave W31, rulings R39 to R42): htsjdk
//! 5.0.0's `CRAMFileReader` at `SILENT`, as `ValidateSamFile` opens it, its
//! records handed to the same steps as a BAM's ([`super::walk`]).
//!
//! What htsjdk does, read from its source:
//!
//! - File definition (`CramIO.readCramHeader` 184 to 199): the magic, then
//!   the version; 2.1, 3.0 and 3.1 are read, any other version throws
//!   `CRAM version <v> is not supported` at open. noodles decodes 3.0 and
//!   3.1 only, so 2.1 is a usage error here (R39, owner question 1).
//! - Header: the text of the header container, decoded as UTF-8, goes
//!   through the codec as SAM text does ([`super::header::decode`]); its
//!   errors carry no `File` slot (`readSAMFileHeaderContainer(..., null)`).
//!   The decoder gets a header of the `@SQ` names and lengths and the `@RG`
//!   IDs in their order, since a CRAM stores a record's read group as an
//!   index into the header's. A repeated `@RG` ID (htsjdk keeps both lines)
//!   cannot sit in that header: a usage error (R39, owner question 2).
//! - Index at open (`CRAMFileReader` 197 to 223, `SamIndexes` 85 to 109): the
//!   file [`find_index`] finds (`SamFiles.findIndex`) is sniffed by its
//!   bytes, its name ignored. `BAI\1`: `CachingBAMFileIndex` reads the magic
//!   and the reference count (`initParameters`), nothing more, so a cut
//!   body passes. gzip (`1f 8b`): `CRAIIndex.openCraiFileAsBaiStream`
//!   converts the CRAI to a BAI in memory ([`check_crai`]). `CSI\1`: kept by
//!   the sniff, then `verifyIndexMagicNumber` wants the BAI magic and throws.
//!   Anything else: `CRAM index must be a BAI or CRAI stream`. Each throw is
//!   an exception at open: exit -1, nothing printed. `VALIDATE_INDEX` is set
//!   false for a CRAM (ValidateSamFile 238), so the index is never checked
//!   against the file.
//! - CRAI conversion (`CRAMCRAIIndexer.readIndex`, `CRAIEntry`, `BAIEntry`,
//!   `CRAMBAIIndexer`): a gzip header `GZIPInputStream` refuses throws
//!   `Error reading CRAI index from output stream`; after it a `Scanner`
//!   reads lines, and the `IOException` of a cut or damaged member ends the
//!   input silently (`c_crai_cut`: half a real `.crai`, clean). Each line
//!   must split into 6 tab fields (`Malformed CRAI index entry: expecting 6
//!   columns but got <n>`), each an `Integer.parseInt` (the container offset a
//!   `Long.parseLong`). The entries are sorted (`CRAIEntry.compareTo`), then
//!   each becomes a `BAIEntry`: a reference id below -2 is refused (`Invalid
//!   reference sequence ID`), -2 is a multi-reference context (`Attempt to
//!   create BAI entry from a multi ref context`), and -1, an unmapped slice,
//!   must have a start of 0 or -1 and a span of 0 or 1 (`Attempt to create a
//!   bai entry for an unmapped slice with unexpected alignment start (<s>) or
//!   span (<n>) values`, the refusal Picard meets on samtools `.crai` files
//!   with unplaced reads). The indexer then puts a mapped entry in a bin of an
//!   array sized for its contig (37451 bins for a contig the header lacks) and
//!   marks its linear windows in an array of 32770: a bin or window past them
//!   is an `ArrayIndexOutOfBoundsException`.
//! - Records (`CRAMIterator`, `CramContainerIterator`): a container is read
//!   and decoded whole before its records go out, so a failure in container
//!   N comes after every record of the containers before it. Reading a
//!   container at the end of the file with no EOF container throws (an
//!   `EOFException`, message `null`): `c_no_eof`, whose last 38 bytes (its one
//!   EOF container) were cut, ends -1 after its records. A cut inside a
//!   container, a bad block CRC, a slice whose reference MD5 differs and a
//!   slice that needs reference bases without `R` all throw a
//!   `RuntimeException`: no `SAMFormatException` line, no `TRUNCATED_FILE`,
//!   and no termination check (`isBlockCompressed` is false for a CRAM).
//! - Record fields (`CRAMCompressionRecord.toSAMRecord` 330 to 380,
//!   `copyFlags` 998 to 1009): an unplaced record gets MAPQ 0, an unpaired
//!   one no mate reference, mate start, mate-unmapped or mate-reverse flag
//!   (the two flags come from the CRAM mate flags, set only on a paired
//!   record). `cram.rs` writes the first two; [`CramRecords`] clears the
//!   flags.
//! - NM and MD (`CRAMCompressionRecord.restoreBasesAndTags` 541 to 598, run
//!   by `Slice.normalizeCRAMRecords` on every mapped record): a `cF` tag is
//!   dropped and its bits 1 and 2 suppress MD and NM; each tag the record
//!   lacks is computed when the read length is above 0, its bases are known
//!   and the decoder holds reference bases: the `R` contig of a slice whose
//!   compression header requires the reference, or the slice's embedded
//!   bases. A `no_ref` slice holds none, so its records keep no NM and meet
//!   `MISSING_TAG_NM` (`c_nm_no_ref`), and an embedded one gets NM without
//!   `R` (`c_nm_embed_ref@noref`). [`cram::decode_restoring`] does this at
//!   decode from the bases each record was read against
//!   (`noodles` `Record::reference_bases`). htsjdk's `CRAMReferenceRegion`
//!   outlives a slice, so a `no_ref` slice after a slice with bases sees the
//!   earlier bases there; that case is not ported.
//! - SAM text (`SamReaderFactory` 433 to 475): gzip and BGZF SAM text open
//!   before the index test; plain SAM text with an index found beside it
//!   throws `Cannot use index file with textual SAM file`
//!   ([`super::sam_input::text_index_crash`]).

use std::cmp::Ordering;
use std::fs::File;
use std::io::{BufReader, Read};
use std::num::NonZero;
use std::path::{Path, PathBuf};

use noodles::sam;

use super::header::{self, Decoded};
use super::reader::{Crash, Dictionary, Event, FIXED_BYTES, LenientRecord, OpenFailure, Opened};
use super::report::Report;
use super::{Records, Steps, Walked, walk};
use crate::bai::MAX_INDEX_BYTES;
use crate::cram;
use crate::gzip::GzipReader;

#[cfg(test)]
mod tests;

/// Decoder threads.
const WORKERS: usize = 2;

/// The CRAM file definition: magic, major, minor.
const DEFINITION: usize = 6;

/// An exception at open: exit -1, nothing printed.
fn crash(message: impl Into<String>) -> OpenFailure {
    OpenFailure::Crash(Crash::other(message))
}

/// The index found beside a CRAM, as `CRAMFileReader` keeps it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CramIndex {
    None,
    /// A stream with the BAI magic and a reference count.
    Bai,
    /// A CRAI that converts: its entries, sorted.
    Crai(Vec<CraiEntry>),
}

/// One CRAI line (`CRAIEntry`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CraiEntry {
    pub sequence_id: i32,
    pub alignment_start: i32,
    pub alignment_span: i32,
    pub container_offset: i64,
    pub slice_offset: i32,
    pub slice_size: i32,
}

impl CraiEntry {
    /// `CRAIEntry.compareTo`: unmapped (-1) last, then the start for a placed
    /// entry, then the container and slice offsets.
    fn compare(&self, other: &Self) -> Ordering {
        if self.sequence_id != other.sequence_id {
            if self.sequence_id == -1 {
                return Ordering::Greater;
            }
            if other.sequence_id == -1 {
                return Ordering::Less;
            }
            return self.sequence_id.cmp(&other.sequence_id);
        }
        if self.sequence_id != -1 && self.alignment_start != other.alignment_start {
            return self.alignment_start.cmp(&other.alignment_start);
        }
        self.container_offset
            .cmp(&other.container_offset)
            .then(self.slice_offset.cmp(&other.slice_offset))
    }
}

/// `SamFiles.findIndex`: `lookForIndex` beside `input`, then beside the file
/// its symbolic links resolve to. For `x.bam`: `x.bai`, `x.csi`; for
/// `x.cram`: `x.crai`, `x.cram.crai`; then for any name `<name>.bai`,
/// `<name>.csi`. The first regular file (links followed) wins.
pub fn find_index(input: &Path) -> Option<PathBuf> {
    look_for_index(input).or_else(|| {
        let real = std::fs::canonicalize(input).ok()?;
        look_for_index(&real)
    })
}

fn look_for_index(input: &Path) -> Option<PathBuf> {
    let name = input.file_name()?.to_string_lossy().into_owned();
    let sibling = |file: String| {
        let path = input.with_file_name(file);
        path.is_file().then_some(path)
    };
    let found = if let Some(stem) = name.strip_suffix(".bam") {
        sibling(format!("{stem}.bai")).or_else(|| sibling(format!("{stem}.csi")))
    } else if let Some(stem) = name.strip_suffix(".cram") {
        sibling(format!("{stem}.crai")).or_else(|| sibling(format!("{name}.crai")))
    } else {
        None
    };
    found
        .or_else(|| sibling(format!("{name}.bai")))
        .or_else(|| sibling(format!("{name}.csi")))
}

/// `SamIndexes.asBaiSeekableStreamOrNull` and the `CachingBAMFileIndex`
/// constructor over the index [`find_index`] finds beside `cram`, against
/// the CRAM header's `sequences` (names and lengths). An `Err` is the
/// exception `CRAMFileReader` throws at open.
pub fn open_index(cram: &Path, sequences: &[(String, i32)]) -> Result<CramIndex, Crash> {
    let Some(path) = find_index(cram) else {
        return Ok(CramIndex::None);
    };
    let file = File::open(&path).map_err(|e| Crash::other(format!("{}: {e}", path.display())))?;
    let mut reader = BufReader::new(file);
    let mut head = Vec::with_capacity(8);
    (&mut reader)
        .take(4)
        .read_to_end(&mut head)
        .map_err(|e| Crash::other(e.to_string()))?;
    if head == b"BAI\x01" {
        // `initParameters`: `new long[n_ref + 1]` after `getNumberOfReferences`.
        let mut count = [0u8; 4];
        reader
            .read_exact(&mut count)
            .map_err(|_| Crash::other("java.io.EOFException"))?;
        let count = i32::from_le_bytes(count);
        if count < -1 || count == i32::MAX {
            return Err(Crash::other(format!(
                "java.lang.NegativeArraySizeException: {}",
                count.wrapping_add(1)
            )));
        }
        return Ok(CramIndex::Bai);
    }
    if head.starts_with(&[0x1f, 0x8b]) {
        let text = read_crai(head, reader)?;
        return check_crai(&text, sequences)
            .map(CramIndex::Crai)
            .map_err(Crash::other);
    }
    if head == b"CSI\x01" {
        let source = crate::java::absolute_path(&path);
        return Err(Crash::other(format!(
            "Invalid file header in BAM index {source}: CSI\u{1}"
        )));
    }
    Err(Crash::other("CRAM index must be a BAI or CRAI stream"))
}

/// `CRAMCRAIIndexer.readIndex` up to the lines: `new GZIPInputStream`, whose
/// header read throws `Error reading CRAI index from output stream`, then
/// the text a `Scanner` gets, an inflate error ending it. At most
/// [`MAX_INDEX_BYTES`] are inflated: past them the open throws (exit 255),
/// where Picard reads on until its heap runs out (a departure).
fn read_crai(head: Vec<u8>, rest: impl Read) -> Result<String, Crash> {
    read_crai_capped(head, rest, MAX_INDEX_BYTES)
}

/// [`read_crai`] with the cap on the inflated bytes given.
fn read_crai_capped(head: Vec<u8>, rest: impl Read, cap: u64) -> Result<String, Crash> {
    let mut source = std::io::Cursor::new(head).chain(rest);
    let mut header = Vec::new();
    if !gzip_header(&mut source, &mut header) {
        return Err(Crash::other("Error reading CRAI index from output stream"));
    }
    let mut inflated = Vec::new();
    let mut gzip = GzipReader::new(BufReader::new(std::io::Cursor::new(header).chain(source)));
    let mut buffer = [0u8; 1 << 16];
    let failed = loop {
        match gzip.read(&mut buffer) {
            Ok(0) => break false,
            Err(_) => break true,
            Ok(n) => {
                if (inflated.len() + n) as u64 > cap {
                    return Err(Crash::other(format!(
                        "the CRAI index is longer than {cap} bytes inflated"
                    )));
                }
                inflated.extend_from_slice(&buffer[..n]);
            }
        }
    };
    let text = crate::java::decode_utf8(&inflated);
    Ok(if failed {
        scanner_read(&text).to_owned()
    } else {
        text.into_owned()
    })
}

/// `Scanner`'s first buffer, in characters.
const SCANNER_BUFFER: usize = 1024;

/// A place in a text: the count of characters before it and its byte offset.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Mark {
    chars: usize,
    byte: usize,
}

/// `from` moved on by `n` characters of `text`.
fn advance(text: &str, from: Mark, n: usize) -> Mark {
    let byte = text[from.byte..]
        .char_indices()
        .nth(n)
        .map_or(text.len(), |(at, _)| from.byte + at);
    Mark {
        chars: from.chars + n,
        byte,
    }
}

/// The first line end after `from` inside the first `delivered` characters,
/// when it is decided: a carriage return as the last delivered character
/// waits for the character after it.
fn line_end(text: &str, from: Mark, delivered: usize) -> Option<Mark> {
    let mut rest = text[from.byte..].char_indices().peekable();
    let mut chars = from.chars;
    while chars < delivered {
        let (at, c) = rest.next()?;
        let byte = from.byte + at;
        match c {
            '\n' | '\u{2028}' | '\u{2029}' | '\u{85}' => {
                return Some(Mark {
                    chars: chars + 1,
                    byte: byte + c.len_utf8(),
                });
            }
            '\r' if chars + 1 < delivered => {
                let crlf = rest.peek().is_some_and(|&(_, next)| next == '\n');
                return Some(if crlf {
                    Mark {
                        chars: chars + 2,
                        byte: byte + 2,
                    }
                } else {
                    Mark {
                        chars: chars + 1,
                        byte: byte + 1,
                    }
                });
            }
            _ => {}
        }
        chars += 1;
    }
    None
}

/// The part of `text` a `Scanner` reads line by line when the stream throws
/// after it. `Scanner.readInput` asks the `InputStreamReader` for the room
/// left in its buffer, and `StreamDecoder` fills that room whole (an
/// `InflaterInputStream` reports a byte available until its end), so a read
/// returns a full buffer or throws: the characters of the read that meets
/// the throw are lost, the `IOException` ends the input. The buffer is
/// compacted once a line was consumed, else doubled, when it is full and a
/// line runs to its end (a carriage return there waits for its line feed).
/// The text is walked in place: no per-character table is built.
fn scanner_read(text: &str) -> &str {
    let total = text.chars().count();
    let origin = Mark { chars: 0, byte: 0 };
    let (mut start, mut capacity, mut position, mut delivered) =
        (0, SCANNER_BUFFER, origin, origin);
    loop {
        if let Some(end) = line_end(text, position, delivered.chars) {
            position = end;
            continue;
        }
        if delivered.chars - start == capacity {
            if position.chars > start {
                start = position.chars;
            } else {
                capacity *= 2;
            }
        }
        let room = capacity - (delivered.chars - start);
        if total - delivered.chars < room {
            break;
        }
        delivered = advance(text, delivered, room);
    }
    &text[..delivered.byte]
}

/// `GZIPInputStream.readHeader` of the first member: true when it reads.
/// The bytes read are kept in `kept`, so the inflater reads them again.
fn gzip_header(source: &mut impl Read, kept: &mut Vec<u8>) -> bool {
    let mut take = |n: usize, kept: &mut Vec<u8>| -> Option<Vec<u8>> {
        let mut bytes = vec![0u8; n];
        source.read_exact(&mut bytes).ok()?;
        kept.extend_from_slice(&bytes);
        Some(bytes)
    };
    let Some(fixed) = take(10, kept) else {
        return false;
    };
    // The magic, then `CM` 8 (`Unsupported compression method`).
    if fixed[..2] != [0x1f, 0x8b] || fixed[2] != 8 {
        return false;
    }
    let flags = fixed[3];
    if flags & 4 != 0 {
        let Some(length) = take(2, kept) else {
            return false;
        };
        let length = usize::from(u16::from_le_bytes([length[0], length[1]]));
        if take(length, kept).is_none() {
            return false;
        }
    }
    for bit in [8, 16] {
        if flags & bit != 0 {
            loop {
                match take(1, kept) {
                    None => return false,
                    Some(byte) if byte[0] == 0 => break,
                    Some(_) => {}
                }
            }
        }
    }
    if flags & 2 != 0 {
        let header_crc = zlib_rs::crc32::crc32(0, kept) & 0xFFFF;
        match take(2, kept) {
            Some(crc) if u32::from(u16::from_le_bytes([crc[0], crc[1]])) == header_crc => {}
            _ => return false,
        }
    }
    true
}

/// The lines a `Scanner` reads: split at `\r\n`, `\n`, `\r`, U+2028, U+2029,
/// U+0085; a last line without its end counts.
fn scanner_lines(text: &str) -> Vec<&str> {
    let mut lines = Vec::new();
    let mut start = 0;
    let mut chars = text.char_indices().peekable();
    while let Some((at, c)) = chars.next() {
        if matches!(c, '\n' | '\r' | '\u{2028}' | '\u{2029}' | '\u{85}') {
            lines.push(&text[start..at]);
            let mut end = at + c.len_utf8();
            if c == '\r' && chars.peek().is_some_and(|&(_, n)| n == '\n') {
                chars.next();
                end += 1;
            }
            start = end;
        }
    }
    if start < text.len() {
        lines.push(&text[start..]);
    }
    lines
}

/// `String.split("\t")`: the fields, trailing empty ones dropped; an empty
/// line is one empty field.
fn java_split(line: &str) -> Vec<&str> {
    if line.is_empty() {
        return vec![line];
    }
    let mut fields: Vec<&str> = line.split('\t').collect();
    while fields.last() == Some(&"") {
        fields.pop();
    }
    fields
}

/// `GenomicIndexUtil.regionToBin(beg, end)`, Java `int` arithmetic.
fn region_to_bin(beg: i32, end: i32) -> i32 {
    let end = end.wrapping_sub(1);
    for (shift, first) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return first + (beg >> shift);
        }
    }
    0
}

/// `LinearIndex.convertToLinearIndexOffset`.
fn linear_offset(position: i32) -> i32 {
    if position <= 0 {
        0
    } else {
        (position - 1) >> 14
    }
}

/// `GenomicIndexUtil.MAX_BINS`.
const MAX_BINS: i64 = 37450;
/// `LinearIndex.MAX_LINEAR_INDEX_SIZE`.
const MAX_LINEAR_INDEX_SIZE: i32 = 32770;

/// The CRAI-to-BAI conversion of `openCraiFileAsBaiStream` over the CRAI's
/// inflated `text`, for its failures: the entries sorted, or the message
/// of the first exception.
pub fn check_crai(text: &str, sequences: &[(String, i32)]) -> Result<Vec<CraiEntry>, String> {
    let mut entries = Vec::new();
    for line in scanner_lines(text) {
        let fields = java_split(line);
        if fields.len() != 6 {
            return Err(format!(
                "Malformed CRAI index entry: expecting 6 columns but got {}",
                fields.len()
            ));
        }
        let int = |text: &str| -> Result<i32, String> {
            crate::java::parse_integer(text, 32)
                .map(|v| v as i32)
                .map_err(|e| format!("java.lang.NumberFormatException: {e}"))
        };
        entries.push(CraiEntry {
            sequence_id: int(fields[0])?,
            alignment_start: int(fields[1])?,
            alignment_span: int(fields[2])?,
            container_offset: crate::java::parse_integer(fields[3], 64)
                .map_err(|e| format!("java.lang.NumberFormatException: {e}"))?,
            slice_offset: int(fields[4])?,
            slice_size: int(fields[5])?,
        });
    }
    entries.sort_by(CraiEntry::compare);
    for entry in &entries {
        bai_entry(entry, sequences)?;
    }
    Ok(entries)
}

/// `new BAIEntry(craiEntry)` then `CRAMBAIIndexer.processBAIEntry` of one
/// sorted entry: its failures.
fn bai_entry(entry: &CraiEntry, sequences: &[(String, i32)]) -> Result<(), String> {
    let (id, start, span) = (
        entry.sequence_id,
        entry.alignment_start,
        entry.alignment_span,
    );
    match id {
        -2 => return Err("Attempt to create BAI entry from a multi ref context".to_owned()),
        -1 => {
            if !matches!(start, 0 | -1) || !matches!(span, 0 | 1) {
                return Err(format!(
                    "Attempt to create a bai entry for an unmapped slice with unexpected \
                     alignment start ({start}) or span ({span}) values"
                ));
            }
            return Ok(());
        }
        id if id < -2 => return Err(format!("Invalid reference sequence ID: {id}")),
        _ => {}
    }
    // `computeIndexingBin` into `new Bin[...]` sized for the contig.
    let bins = match usize::try_from(id).ok().and_then(|i| sequences.get(i)) {
        Some((_, length)) => 4681 + i64::from(*length >> 14) + 1,
        None => MAX_BINS + 1,
    };
    if bins < 0 {
        return Err(format!("java.lang.NegativeArraySizeException: {bins}"));
    }
    let beg = start.wrapping_sub(1);
    let mut end = start.wrapping_add(span).wrapping_sub(1);
    if end <= beg {
        end = beg.wrapping_add(1);
    }
    let bin = region_to_bin(beg, end);
    if bin < 0 || i64::from(bin) >= bins {
        return Err(format!("Index {bin} out of bounds for length {bins}"));
    }
    // The linear windows of `[start, start + span]`.
    let end = start.wrapping_add(span);
    let (first, last) = if end == 0 {
        let window = linear_offset(start.wrapping_sub(1));
        (window, window)
    } else {
        (linear_offset(start), linear_offset(end))
    };
    if first <= last && last >= MAX_LINEAR_INDEX_SIZE {
        return Err(format!(
            "Index {} out of bounds for length {MAX_LINEAR_INDEX_SIZE}",
            first.max(MAX_LINEAR_INDEX_SIZE)
        ));
    }
    Ok(())
}

/// An opened CRAM: the decoder at the first data container and the header
/// it decodes against.
pub(super) struct CramInput {
    reader: noodles::cram::io::Reader<cram::Peek<BufReader<File>>>,
    header: sam::Header,
}

/// What the first bytes of `path` say: the file definition's major and
/// minor version when it starts with the CRAM magic.
pub(super) fn version(path: &Path) -> Option<(Option<u8>, Option<u8>)> {
    let mut head = Vec::with_capacity(DEFINITION);
    File::open(path)
        .ok()?
        .take(DEFINITION as u64)
        .read_to_end(&mut head)
        .ok()?;
    head.starts_with(&cram::MAGIC)
        .then(|| (head.get(4).copied(), head.get(5).copied()))
}

/// `CRAMFileReader`'s constructor: the version, the header, the decoder's
/// header, the index.
pub(super) fn open(path: &Path) -> Result<(CramInput, Opened), OpenFailure> {
    match version(path) {
        Some((Some(3), Some(0 | 1))) => {}
        Some((Some(2), Some(1))) => {
            return Err(OpenFailure::Refused(format!(
                "ValidateSamFile reads CRAM 3.0 and 3.1: {} is CRAM 2.1",
                path.display()
            )));
        }
        Some((major, minor)) => {
            // `CRAMVersion(read(), read())`: -1 past the end.
            let shown = |v: Option<u8>| v.map_or(-1, i32::from);
            return Err(crash(format!(
                "CRAM version {}.{} is not supported",
                shown(major),
                shown(minor)
            )));
        }
        None => return Err(crash(format!("{}: not a CRAM file", path.display()))),
    }
    let file = File::open(path).map_err(|e| crash(format!("{}: {e}", path.display())))?;
    let mut reader = noodles::cram::io::Reader::new(cram::Peek::new(BufReader::new(file)));
    let text = cram::read_header_text(&mut reader)
        .map_err(|e| crash(cram::truncated(e, true).to_string()))?;
    let decoded = header::decode(&crate::java::decode_utf8(&text)).map_err(OpenFailure::Crash)?;
    let header = decoder_header(&decoded)?;
    let sequences: Vec<(String, i32)> = decoded
        .header
        .sequences
        .iter()
        .map(|s| (s.name.clone(), s.length))
        .collect();
    open_index(path, &sequences).map_err(OpenFailure::Crash)?;
    let dictionary = Dictionary {
        names: sequences.iter().map(|(name, _)| name.clone()).collect(),
        lengths: sequences.iter().map(|&(_, length)| length).collect(),
    };
    let sort_order = decoded.header.sort_order();
    Ok((
        CramInput { reader, header },
        Opened {
            header: decoded,
            dictionary,
            sort_order,
        },
    ))
}

/// The header the decoder reads: the `@SQ` names (their UTF-8, as the FASTA
/// is searched) and lengths (at least 1, which noodles needs), the `@RG`
/// IDs one byte per Java character, as the validator compares an `RG` tag.
fn decoder_header(decoded: &Decoded) -> Result<sam::Header, OpenFailure> {
    use sam::header::record::value::Map;
    use sam::header::record::value::map::{ReadGroup, ReferenceSequence};
    let mut builder = sam::Header::builder();
    for sequence in &decoded.header.sequences {
        let length = usize::try_from(sequence.length).unwrap_or(0).max(1);
        let length = NonZero::new(length).expect("at least 1");
        builder = builder.add_reference_sequence(
            sequence.name.as_bytes(),
            Map::<ReferenceSequence>::new(length),
        );
    }
    let mut seen = std::collections::HashSet::new();
    for group in &decoded.header.read_groups {
        if !seen.insert(group.id.as_str()) {
            return Err(OpenFailure::Refused(format!(
                "ValidateSamFile cannot decode a CRAM whose header repeats @RG ID {}",
                group.id
            )));
        }
        let id: Vec<u8> = group.id.chars().map(|c| u32::from(c) as u8).collect();
        builder = builder.add_read_group(id, Map::<ReadGroup>::default());
    }
    Ok(builder.build())
}

/// The records of a CRAM as the decoder hands them on, in file order.
struct CramRecords<'a> {
    stream: &'a mut cram::Stream,
    count: u64,
    done: bool,
}

/// `SAMRecord` flag bits `copyFlags` leaves unset on an unpaired record:
/// mate unmapped, mate reverse strand.
const UNPAIRED_MATE_FLAGS: u16 = 0x8 | 0x20;

impl CramRecords<'_> {
    fn fail(&mut self, message: String) -> Event {
        self.done = true;
        Event::Fatal(Crash::other(message))
    }
}

impl Records for CramRecords<'_> {
    type Record = LenientRecord;

    fn next_event(&mut self) -> Event {
        if self.done {
            return Event::End;
        }
        let mut size = [0u8; 4];
        let mut got = 0;
        while got < size.len() {
            match self.stream.read(&mut size[got..]) {
                Ok(0) if got == 0 => {
                    self.done = true;
                    return Event::End;
                }
                Ok(0) => return self.fail("a CRAM record cut short".to_owned()),
                Ok(n) => got += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return self.fail(e.to_string()),
            }
        }
        let size = u32::from_le_bytes(size) as usize;
        if size < FIXED_BYTES {
            return self.fail(format!("a CRAM record of {size} bytes"));
        }
        let mut body = vec![0u8; size];
        if let Err(e) = self.stream.read_exact(&mut body) {
            return self.fail(e.to_string());
        }
        let flag = u16::from_le_bytes([body[14], body[15]]);
        if flag & 1 == 0 {
            body[14..16].copy_from_slice(&(flag & !UNPAIRED_MATE_FLAGS).to_le_bytes());
        }
        self.count += 1;
        Event::Record(LenientRecord::from_body(body))
    }

    fn count(&self) -> u64 {
        self.count
    }
}

/// `validateSamRecordsAndQualityFormat` and the pair pass over the records
/// of `input`, decoded against `reference` (`REFERENCE_SEQUENCE`, also the
/// decode reference). A failure to start the decoder is a crash.
pub(super) fn walk_cram(
    input: CramInput,
    reference: Option<&Path>,
    steps: &mut Steps<'_>,
    report: &mut Report,
) -> std::io::Result<Walked> {
    let CramInput { reader, header } = input;
    let workers = NonZero::new(WORKERS).expect("workers");
    let walked = cram::decode_restoring(reader, &header, reference, workers, |records| {
        let mut records = CramRecords {
            stream: records.get_mut(),
            count: 0,
            done: false,
        };
        Ok(walk(steps, &mut records, report))
    });
    match walked {
        Ok(walked) => walked,
        Err(error) => Ok(Walked::Crashed(error.to_string())),
    }
}
