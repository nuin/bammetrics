//! The lenient BAM reader of `ValidateSamFile` (wave W29, rulings R14, R15,
//! R18, R19, R23).
//!
//! Picard opens its input at `VALIDATION_STRINGENCY=SILENT`, so htsjdk's
//! reader checks almost nothing and the validator sees records every other
//! tool refuses. This reader hands each record on as its bytes
//! ([`LenientRecord`]) and fails only where htsjdk 5.0.0 fails, with the
//! Java exception's text:
//!
//! - BGZF ([`bgzf`]): a block header cut or of a bad length, a block cut
//!   short (`FileTruncatedException`, which the validator reports as
//!   `TRUNCATED_FILE`), a bad GZIP header, ISIZE or CRC (`SAMFormatException`),
//!   data that does not inflate. The CRC is checked on every block read after
//!   the header, as `BAMFileReader` turns CRC checks on once its header is read.
//! - `BAMRecordCodec.decode`: 0 to 3 bytes where a `block_size` starts end
//!   the records; a `block_size` below 32 is `Invalid record length: N`; a
//!   file that ends inside a record is `Premature EOF. Expected N but only
//!   received M`. The body is read in 1 MiB steps, never sized from
//!   `block_size` up front.
//! - The `BAMRecord` constructor: a reference or mate reference index
//!   outside the dictionary (other than -1).
//!
//! The variable fields are decoded on demand, as `BAMRecord` decodes them
//! lazily; each accessor computes its offset from the fixed fields with
//! Java's `int` arithmetic and fails as htsjdk fails ([`Crash`]), so the
//! caller's order of access decides which failure a broken record shows.
//!
//! [`Reader::next_event`] reads one record ahead, as `BAMFileIterator` does: a
//! failure while decoding record N+1 loses record N, and a failure while
//! decoding record 1 happens in `iterator()`, outside the validator's `try`,
//! so it is [`Event::Fatal`] whatever it is.

mod bgzf;

use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;

use super::header::{self, Decoded};
use crate::bgzf_copy;
use crate::create_sequence_dictionary::file_uri;
use crate::interval_ops::{Sequence, SortOrder};
use crate::{Error, Result};

use bgzf::Bgzf;

/// `BAMFileConstants.FIXED_BLOCK_SIZE`.
pub(crate) const FIXED_BYTES: usize = 32;
/// The bytes a record body grows by while it is read.
const READ_STEP: usize = 1 << 20;
/// `BAMFileConstants.BAM_MAGIC`.
const BAM_MAGIC: [u8; 4] = *b"BAM\x01";
/// The sentence for a file the BAM reader finds no BAM in that is no CRAM
/// and no SAM text either: BGZF or gzip data without the BAM magic, an
/// empty file (R24; htsjdk reads such a file as SAM text).
pub const KIND_REFUSAL: &str =
    "ValidateSamFile reads BAM, CRAM and SAM text, and the input is none of them";

/// The reference dictionary of the binary header: names and lengths by index.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Dictionary {
    pub names: Vec<String>,
    /// `SAMSequenceRecord.getSequenceLength`, a Java `int`.
    pub lengths: Vec<i32>,
}

impl Dictionary {
    /// The name of reference `index`, `None` outside the dictionary.
    pub fn name(&self, index: i32) -> Option<&str> {
        usize::try_from(index)
            .ok()
            .and_then(|i| self.names.get(i))
            .map(String::as_str)
    }

    /// The length of reference `index`, `None` outside the dictionary.
    pub fn length(&self, index: i32) -> Option<i32> {
        usize::try_from(index)
            .ok()
            .and_then(|i| self.lengths.get(i))
            .copied()
    }
}

/// What the header of an opened BAM holds.
#[derive(Clone, Debug)]
pub struct Opened {
    /// The header as `readHeader` keeps it, with the codec's errors: the
    /// text `@SQ` lines, or the binary references when the text has none.
    pub header: Decoded,
    pub dictionary: Dictionary,
    /// `getSortOrder`: a value the codec does not know is `unknown`.
    pub sort_order: SortOrder,
}

/// How the file ends (`SamFileValidator.validateBamFileTermination`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Termination {
    /// The end-of-file block, or a file that is not block compressed.
    Healthy,
    /// `BAM_FILE_MISSING_TERMINATOR_BLOCK`: a whole last block, no end-of-file block.
    MissingTerminator { uri: String },
    /// `TRUNCATED_FILE`: the last block cut short.
    Defective { uri: String },
}

/// `validateBamFileTermination`: nothing for a file that does not start
/// with a BGZF block (`IOUtil.isBlockCompressed`), else
/// `BlockCompressedInputStream.checkTermination` with the file's URI
/// (`Path.toUri`) for the read name slot.
pub fn termination(path: &Path) -> Result<Termination> {
    let input = |source| Error::Input {
        path: path.to_path_buf(),
        source,
    };
    let mut file = File::open(path).map_err(input)?;
    let mut head = Vec::new();
    (&mut file).take(18).read_to_end(&mut head).map_err(input)?;
    if !is_bgzf_header(&head) {
        return Ok(Termination::Healthy);
    }
    let size = file.metadata().map_err(input)?.len();
    let state = bgzf_copy::termination(&mut file, size).map_err(input)?;
    Ok(match state {
        bgzf_copy::Termination::Terminator => Termination::Healthy,
        bgzf_copy::Termination::HealthyLastBlock => Termination::MissingTerminator {
            uri: file_uri(path)?,
        },
        bgzf_copy::Termination::Defective => Termination::Defective {
            uri: file_uri(path)?,
        },
    })
}

/// `BlockCompressedInputStream.isValidFile` on the first 18 bytes.
fn is_bgzf_header(head: &[u8]) -> bool {
    head.len() == 18
        && head[0] == 0x1f
        && head[1] == 0x8b
        && head[3] & 4 != 0
        && head[10] == 6
        && head[12] == b'B'
        && head[13] == b'C'
}

/// A Java exception out of a read or a lazy decode: its message, and
/// whether it is a `SAMFormatException`, which `validateSamRecordsAndQualityFormat`
/// catches: Picard then prints `SAMFormatException on record <count>1`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Crash {
    pub message: String,
    pub in_loop: bool,
    /// A `SAMException` out of the NM step's reference walk (W30, ruling
    /// R22): `validateSamRecordsAndQualityFormat` swallows it on a record
    /// that failed the sort check. A `RuntimeException` (a tag that is no
    /// `Integer`, any decode failure) is never swallowed: false everywhere
    /// else.
    pub swallowable: bool,
}

impl Crash {
    fn format(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
            in_loop: true,
            swallowable: false,
        }
    }

    pub(crate) fn other(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
            in_loop: false,
            swallowable: false,
        }
    }
}

/// What a read throws, by the Java class that decides what Picard does.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Thrown {
    /// `RuntimeEOFException` (`decode` turns one at a `block_size` into the end).
    Eof(String),
    /// `FileTruncatedException`: a block cut short.
    Truncated(String),
    /// `SAMFormatException`.
    Format(String),
    /// An `IOException` of the block stream, which `BinaryCodec` wraps as `Read error`.
    Io(String),
    /// Any other exception.
    Other(String),
}

/// Why [`Reader::open`] gave no reader.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum OpenFailure {
    /// An input the validator does not read (no BAM, CRAM or SAM text, a
    /// CRAM 2.1, a CRAM header that repeats an `@RG` ID): a usage error,
    /// exit 1.
    Refused(String),
    /// What Picard throws before the first record: exit 255.
    Crash(Crash),
}

/// The operator of a CIGAR element.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CigarOp {
    M,
    I,
    D,
    N,
    S,
    H,
    P,
    Eq,
    X,
}

impl CigarOp {
    /// `CigarOperator.binaryToEnum`.
    pub fn from_code(code: u32) -> std::result::Result<Self, Crash> {
        Ok(match code {
            0 => Self::M,
            1 => Self::I,
            2 => Self::D,
            3 => Self::N,
            4 => Self::S,
            5 => Self::H,
            6 => Self::P,
            7 => Self::Eq,
            8 => Self::X,
            _ => return Err(Crash::other(format!("Unrecognized CigarOperator: {code}"))),
        })
    }

    /// The SAM letter.
    pub fn letter(self) -> char {
        match self {
            Self::M => 'M',
            Self::I => 'I',
            Self::D => 'D',
            Self::N => 'N',
            Self::S => 'S',
            Self::H => 'H',
            Self::P => 'P',
            Self::Eq => '=',
            Self::X => 'X',
        }
    }
}

/// One CIGAR element, `BinaryCigarCodec`'s `length >>> 4` and operator.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CigarElement {
    pub len: u32,
    pub op: CigarOp,
}

/// A tag value as `BinaryTagCodec.readTags` decodes it.
#[derive(Clone, Debug, PartialEq)]
pub enum TagValue<'a> {
    /// `A`.
    Char(u8),
    /// `c`, `C`, `s`, `S`, `i`, and `I` up to `Integer.MAX_VALUE`.
    Int(i32),
    /// `I` above `Integer.MAX_VALUE`: htsjdk keeps a `Long`.
    Long(i64),
    /// `f`.
    Float(f32),
    /// `Z`, without its NUL.
    Text(&'a [u8]),
    /// `H`, its digits decoded.
    Hex(Vec<u8>),
    /// `B`: the subtype letter, whether it is upper case, and the element bytes.
    Array {
        kind: u8,
        unsigned: bool,
        values: &'a [u8],
    },
}

/// One tag of a record.
#[derive(Clone, Debug, PartialEq)]
pub struct Tag<'a> {
    pub name: [u8; 2],
    pub value: TagValue<'a>,
}

/// One record as read: the 32 fixed bytes and the rest of its body.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LenientRecord {
    body: Vec<u8>,
}

/// `Range [from, from + len) out of bounds for length n`, the JDK's bounds text.
fn range(from: i64, len: i64, n: usize) -> Crash {
    Crash::other(format!(
        "Range [{from}, {from} + {len}) out of bounds for length {n}"
    ))
}

impl LenientRecord {
    /// The record whose bytes after `block_size` are `body`, as a CRAM
    /// decode hands them on: at least the 32 fixed bytes, the variable
    /// fields decoded on demand as for a BAM record.
    pub(crate) fn from_body(body: Vec<u8>) -> Self {
        debug_assert!(body.len() >= FIXED_BYTES);
        Self { body }
    }

    fn i32_at(&self, at: usize) -> i32 {
        i32::from_le_bytes(self.body[at..at + 4].try_into().expect("4 bytes"))
    }

    fn u16_at(&self, at: usize) -> u16 {
        u16::from_le_bytes([self.body[at], self.body[at + 1]])
    }

    pub fn ref_id(&self) -> i32 {
        self.i32_at(0)
    }

    /// Zero-based, as stored (`getAlignmentStart` is this plus 1).
    pub fn pos(&self) -> i32 {
        self.i32_at(4)
    }

    pub fn l_read_name(&self) -> u8 {
        self.body[8]
    }

    pub fn mapq(&self) -> u8 {
        self.body[9]
    }

    pub fn bin(&self) -> u16 {
        self.u16_at(10)
    }

    pub fn n_cigar_op(&self) -> u16 {
        self.u16_at(12)
    }

    pub fn flag(&self) -> u16 {
        self.u16_at(14)
    }

    /// `getReadLength`: the stored `l_seq`, which may be negative.
    pub fn l_seq(&self) -> i32 {
        self.i32_at(16)
    }

    pub fn mate_ref_id(&self) -> i32 {
        self.i32_at(20)
    }

    /// Zero-based, as stored.
    pub fn mate_pos(&self) -> i32 {
        self.i32_at(24)
    }

    pub fn tlen(&self) -> i32 {
        self.i32_at(28)
    }

    /// The record's bytes after its `block_size`.
    pub fn body(&self) -> &[u8] {
        &self.body
    }

    /// `mRestOfBinaryData`, the bytes after the fixed fields.
    fn rest(&self) -> &[u8] {
        &self.body[FIXED_BYTES..]
    }

    /// The bytes `[from, from + len)` of the rest, or the JDK's bounds failure.
    fn slice(&self, from: i64, len: i64) -> std::result::Result<&[u8], Crash> {
        let n = self.rest().len();
        if from < 0 || len < 0 || from + len > n as i64 {
            return Err(range(from, len, n));
        }
        Ok(&self.rest()[from as usize..(from + len) as usize])
    }

    /// `readNameSize`, `cigarSize`, `basesSize`, `qualsSize`: Java `int`s.
    fn sizes(&self) -> [i32; 4] {
        let l_seq = self.l_seq();
        [
            i32::from(self.l_read_name()),
            i32::from(self.n_cigar_op()) * 4,
            l_seq.wrapping_add(1) / 2,
            l_seq,
        ]
    }

    /// `decodeReadName`: `l_read_name - 1` bytes, one character each
    /// (`StringUtil.bytesToString`); no stop at a NUL.
    pub fn name(&self) -> std::result::Result<&[u8], Crash> {
        self.slice(0, i64::from(self.l_read_name()) - 1)
    }

    /// `getCigar`: the stored elements, or the CIGAR of a `CG` tag behind
    /// the sentinel `<l_seq>S<m>N`. An operator code above 8 fails with
    /// `Unrecognized CigarOperator: N`.
    pub fn cigar(&self) -> std::result::Result<Vec<CigarElement>, Crash> {
        let [name, cigar, _, _] = self.sizes();
        let bytes = self.slice(i64::from(name), i64::from(cigar))?;
        let elements = decode_cigar(bytes)?;
        if self.n_cigar_op() == 2 && is_sentinel(&elements, self.l_seq()) {
            return self.cigar_from_cg(elements);
        }
        Ok(elements)
    }

    /// `extractCigarFromCGAttribute`.
    fn cigar_from_cg(
        &self,
        sentinel: Vec<CigarElement>,
    ) -> std::result::Result<Vec<CigarElement>, Crash> {
        let tags = self.tags_with_cg()?;
        let Some(tag) = tags.iter().find(|t| &t.name == b"CG") else {
            return Ok(sentinel);
        };
        let TagValue::Array {
            kind: b'i' | b'I',
            values,
            ..
        } = tag.value
        else {
            return Err(Crash::other(
                "java.lang.ClassCastException: CG is not an int[]",
            ));
        };
        let decoded = decode_cigar(values)?;
        let (read, reference) = lengths(&decoded);
        let (sentinel_read, sentinel_reference) = lengths(&sentinel);
        if decoded.len() <= 0xFFFF || reference != sentinel_reference || read != sentinel_read {
            return Err(Crash::other(
                "java.lang.IllegalStateException: CG tag does not match its sentinel CIGAR",
            ));
        }
        Ok(decoded)
    }

    /// The record's bytes after its `block_size`, as a `bam_raw::RawRecord`
    /// holds them (the duplicate order's key reads them).
    pub(crate) fn bytes(&self) -> &[u8] {
        &self.body
    }

    /// The number of bases (`l_seq`, 0 when negative).
    pub fn bases_len(&self) -> usize {
        usize::try_from(self.l_seq()).unwrap_or(0)
    }

    /// `decodeReadBases`: the base letters, `None` for `l_seq` 0 (`*`).
    pub fn bases(&self) -> std::result::Result<Option<Vec<u8>>, Crash> {
        const NT: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
        let l_seq = self.l_seq();
        if l_seq == 0 {
            return Ok(None);
        }
        let [name, cigar, bases, _] = self.sizes();
        let from = i64::from(name) + i64::from(cigar);
        if l_seq < 0 {
            return Err(Crash::other(format!(
                "java.lang.NegativeArraySizeException: {l_seq}"
            )));
        }
        let packed = self.slice(from, i64::from(bases)).map_err(|_| {
            Crash::other(format!(
                "Index {} out of bounds for length {}",
                from + i64::from(bases),
                self.rest().len()
            ))
        })?;
        let letters = (0..l_seq as usize)
            .map(|i| {
                let byte = packed[i / 2];
                NT[usize::from(if i % 2 == 0 { byte >> 4 } else { byte & 15 })]
            })
            .collect();
        Ok(Some(letters))
    }

    /// `decodeBaseQualities`: `None` for `*` (`l_seq` 0, or a first byte 0xFF).
    pub fn qualities(&self) -> std::result::Result<Option<&[u8]>, Crash> {
        let l_seq = self.l_seq();
        if l_seq == 0 {
            return Ok(None);
        }
        if l_seq < 0 {
            return Err(Crash::other(format!(
                "java.lang.NegativeArraySizeException: {l_seq}"
            )));
        }
        let [name, cigar, bases, quals] = self.sizes();
        let from = i64::from(name.wrapping_add(cigar).wrapping_add(bases));
        let n = self.rest().len();
        if from < 0 || from + i64::from(quals) > n as i64 {
            return Err(Crash::other(format!(
                "arraycopy: last source index {} out of bounds for byte[{n}]",
                from + i64::from(quals)
            )));
        }
        let bytes = &self.rest()[from as usize..from as usize + quals as usize];
        Ok(if bytes.first() == Some(&0xFF) {
            None
        } else {
            Some(bytes)
        })
    }

    /// `getBinaryAttributes`: every tag, in the order of htsjdk's list (by
    /// the signed 16-bit tag value; a repeated tag as `readTags` keeps it);
    /// the `CG` of a sentinel CIGAR left out, as `getCigar` removes it.
    pub fn tags(&self) -> std::result::Result<Vec<Tag<'_>>, Crash> {
        let tags = self.tags_with_cg()?;
        if tags.iter().any(|t| &t.name == b"CG") {
            let [name, cigar, _, _] = self.sizes();
            let bytes = self.slice(i64::from(name), i64::from(cigar))?;
            let elements = decode_cigar(bytes)?;
            if self.n_cigar_op() == 2 && is_sentinel(&elements, self.l_seq()) {
                self.cigar_from_cg(elements)?;
                return Ok(tags.into_iter().filter(|t| &t.name != b"CG").collect());
            }
        }
        Ok(tags)
    }

    /// `decodeAttributes` before the `CG` step.
    fn tags_with_cg(&self) -> std::result::Result<Vec<Tag<'_>>, Crash> {
        let [name, cigar, bases, quals] = self.sizes();
        let from = name
            .wrapping_add(cigar)
            .wrapping_add(bases)
            .wrapping_add(quals);
        let n = self.rest().len();
        let size = n as i64 - i64::from(from);
        let bytes = self.slice(i64::from(from), size)?;
        let fields = read_tags(bytes)?;
        let mut order = crate::bam_raw::HtsjdkTags::default();
        order.load(fields.iter().map(|t| t.name));
        let mut keys: Vec<(i16, usize)> = Vec::new();
        for (index, tag) in fields.iter().enumerate() {
            if order.position(tag.name) == Some(index) {
                keys.push((i16::from_le_bytes(tag.name), index));
            }
        }
        keys.sort_unstable();
        let mut fields: Vec<Option<Tag<'_>>> = fields.into_iter().map(Some).collect();
        Ok(keys
            .into_iter()
            .map(|(_, index)| fields[index].take().expect("each index once"))
            .collect())
    }
}

/// `BinaryCigarCodec.decode`.
fn decode_cigar(bytes: &[u8]) -> std::result::Result<Vec<CigarElement>, Crash> {
    let (words, _) = bytes.as_chunks::<4>();
    words
        .iter()
        .map(|word| {
            let word = u32::from_le_bytes(*word);
            Ok(CigarElement {
                len: word >> 4,
                op: CigarOp::from_code(word & 0xF)?,
            })
        })
        .collect()
}

/// `BAMRecord.isSentinelCigar`.
fn is_sentinel(cigar: &[CigarElement], l_seq: i32) -> bool {
    cigar.len() == 2
        && cigar[1].op == CigarOp::N
        && cigar[0].op == CigarOp::S
        && (i64::from(cigar[0].len) == i64::from(l_seq) || l_seq == 0)
}

/// The read and reference lengths of a CIGAR.
fn lengths(cigar: &[CigarElement]) -> (u64, u64) {
    let mut read = 0;
    let mut reference = 0;
    for e in cigar {
        let len = u64::from(e.len);
        match e.op {
            CigarOp::M | CigarOp::Eq | CigarOp::X => {
                read += len;
                reference += len;
            }
            CigarOp::I | CigarOp::S => read += len,
            CigarOp::D | CigarOp::N => reference += len,
            CigarOp::H | CigarOp::P => {}
        }
    }
    (read, reference)
}

/// A little-endian `ByteBuffer` over a tag block.
struct Buffer<'a> {
    bytes: &'a [u8],
    at: usize,
}

/// `BufferUnderflowException`, which carries no message.
fn underflow() -> Crash {
    Crash::other("java.nio.BufferUnderflowException")
}

impl<'a> Buffer<'a> {
    fn take(&mut self, n: usize) -> std::result::Result<&'a [u8], Crash> {
        if self.bytes.len() - self.at < n {
            return Err(underflow());
        }
        let out = &self.bytes[self.at..self.at + n];
        self.at += n;
        Ok(out)
    }

    fn u8(&mut self) -> std::result::Result<u8, Crash> {
        Ok(self.take(1)?[0])
    }

    fn i32(&mut self) -> std::result::Result<i32, Crash> {
        Ok(i32::from_le_bytes(
            self.take(4)?.try_into().expect("4 bytes"),
        ))
    }

    /// `readNullTerminatedString`.
    fn text(&mut self) -> std::result::Result<&'a [u8], Crash> {
        let rest = &self.bytes[self.at..];
        let Some(end) = rest.iter().position(|&b| b == 0) else {
            return Err(Crash::format(
                "Null-terminated string tag value is not null terminated.",
            ));
        };
        self.at += end + 1;
        Ok(&rest[..end])
    }
}

/// The text of a byte as Java's `(char) byte` prints it.
fn java_char(byte: u8) -> char {
    if byte < 0x80 {
        char::from(byte)
    } else {
        char::from_u32(0xFF00 | u32::from(byte)).unwrap_or('?')
    }
}

/// `BinaryTagCodec.readTags`: the tags in file order.
fn read_tags(bytes: &[u8]) -> std::result::Result<Vec<Tag<'_>>, Crash> {
    let mut buffer = Buffer { bytes, at: 0 };
    let mut tags = Vec::new();
    while buffer.at < bytes.len() {
        let name: [u8; 2] = buffer.take(2)?.try_into().expect("2 bytes");
        let kind = buffer.u8()?;
        let value = match kind {
            b'Z' => TagValue::Text(buffer.text()?),
            b'A' => TagValue::Char(buffer.u8()?),
            b'I' => {
                let value = buffer.i32()? as u32;
                match i32::try_from(value) {
                    Ok(v) => TagValue::Int(v),
                    Err(_) => TagValue::Long(i64::from(value)),
                }
            }
            b'i' => TagValue::Int(buffer.i32()?),
            b's' => TagValue::Int(i32::from(i16::from_le_bytes(
                buffer.take(2)?.try_into().expect("2 bytes"),
            ))),
            b'S' => TagValue::Int(i32::from(u16::from_le_bytes(
                buffer.take(2)?.try_into().expect("2 bytes"),
            ))),
            b'c' => TagValue::Int(i32::from(buffer.u8()? as i8)),
            b'C' => TagValue::Int(i32::from(buffer.u8()?)),
            b'f' => TagValue::Float(f32::from_le_bytes(
                buffer.take(4)?.try_into().expect("4 bytes"),
            )),
            b'H' => TagValue::Hex(hex(buffer.text()?)?),
            b'B' => {
                let sub = buffer.u8()?;
                let length = buffer.i32()?;
                let size = match sub.to_ascii_lowercase() {
                    b'c' => 1,
                    b's' => 2,
                    b'i' | b'f' => 4,
                    _ => {
                        return Err(Crash::format(format!(
                            "Unrecognized tag array type: {}",
                            java_char(sub)
                        )));
                    }
                };
                if length < 0 {
                    return Err(Crash::other(format!(
                        "java.lang.NegativeArraySizeException: {length}"
                    )));
                }
                let values = buffer.take(length as usize * size)?;
                TagValue::Array {
                    kind: sub,
                    unsigned: sub.is_ascii_uppercase(),
                    values,
                }
            }
            other => {
                return Err(Crash::format(format!(
                    "Unrecognized tag type: {}",
                    java_char(other)
                )));
            }
        };
        tags.push(Tag { name, value });
    }
    Ok(tags)
}

/// `StringUtil.hexStringToBytes`.
fn hex(text: &[u8]) -> std::result::Result<Vec<u8>, Crash> {
    let shown = || text.iter().map(|&b| char::from(b)).collect::<String>();
    if !text.len().is_multiple_of(2) {
        return Err(Crash::other(format!(
            "java.lang.NumberFormatException: Hex representation of byte string does not have even number of hex chars: {}",
            shown()
        )));
    }
    let (pairs, _) = text.as_chunks::<2>();
    pairs
        .iter()
        .map(|pair| {
            let digit = |b: u8| {
                char::from(b).to_digit(16).ok_or_else(|| {
                    Crash::other(format!(
                        "java.lang.NumberFormatException: Not a valid hex digit: {}",
                        char::from(b)
                    ))
                })
            };
            Ok((digit(pair[0])? << 4 | digit(pair[1])?) as u8)
        })
        .collect()
}

/// What [`Reader::next_event`] hands on.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Event<R = LenientRecord> {
    Record(R),
    /// No more records.
    End,
    /// A block cut short after the first record: `TRUNCATED_FILE`, `File is
    /// truncated`; the record held is lost and the run goes on after the walk.
    Truncated,
    /// A `SAMFormatException` while decoding a record after the first: Picard
    /// prints `SAMFormatException on record <count>1` and exits -1. The
    /// record held is lost.
    FormatError(Crash),
    /// Any other exception, and every failure while decoding the first
    /// record: nothing more is printed, exit -1.
    Fatal(Crash),
}

/// The lenient BAM reader.
pub struct Reader {
    stream: Bgzf<BufReader<File>>,
    /// `BinaryCodec`'s file name, for the `Premature EOF` messages.
    file: String,
    dictionary: Dictionary,
    /// The record decoded ahead, `None` once the records ended.
    held: Option<LenientRecord>,
    started: bool,
    done: bool,
    count: u64,
}

impl Reader {
    /// Open a BAM and read its header. A file with no BAM in it (the caller
    /// routes SAM text and CRAM before) is [`OpenFailure::Refused`];
    /// a missing file and a header htsjdk fails on are [`OpenFailure::Crash`].
    pub fn open(path: &Path) -> std::result::Result<(Reader, Opened), OpenFailure> {
        let crash = |message: String| OpenFailure::Crash(Crash::other(message));
        let file = match File::open(path) {
            Ok(file) => file,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                let uri = file_uri(path).unwrap_or_else(|_| path.display().to_string());
                return Err(crash(format!("Cannot read non-existent file: {uri}")));
            }
            Err(e) => return Err(crash(format!("{}: {e}", path.display()))),
        };
        let mut head = Vec::new();
        (&file)
            .take(18)
            .read_to_end(&mut head)
            .map_err(|e| crash(format!("{}: {e}", path.display())))?;
        if !is_bgzf_header(&head) {
            return Err(OpenFailure::Refused(KIND_REFUSAL.to_owned()));
        }
        let file = File::open(path).map_err(|e| crash(format!("{}: {e}", path.display())))?;
        let absolute = std::path::absolute(path)
            .map_or_else(|_| path.display().to_string(), |p| p.display().to_string());
        let mut reader = Reader {
            stream: Bgzf::new(BufReader::new(file), absolute.clone()),
            file: absolute,
            dictionary: Dictionary::default(),
            held: None,
            started: false,
            done: false,
            count: 0,
        };
        let opened = reader.read_header()?;
        reader.stream.check_crcs();
        reader.dictionary = opened.dictionary.clone();
        Ok((reader, opened))
    }

    /// The BAM at `path` read again at virtual offsets, for the index check
    /// (W31, R38): no header read, every block's CRC checked, as the stream
    /// `BAMFileReader` hands `BamIndexValidator` after the walk. The file name
    /// of the messages is `java::absolute_path`.
    pub(crate) fn at_pointers(path: &Path, dictionary: Dictionary) -> std::io::Result<Reader> {
        let file = File::open(path)?;
        let absolute = crate::java::absolute_path(path);
        let mut stream = Bgzf::new(BufReader::new(file), absolute.clone());
        stream.check_crcs();
        Ok(Reader {
            stream,
            file: absolute,
            dictionary,
            held: None,
            started: true,
            done: false,
            count: 0,
        })
    }

    /// `BlockCompressedInputStream.seek`: the exception's own message.
    pub(crate) fn seek(&mut self, vfp: u64) -> std::result::Result<(), String> {
        self.stream.seek(vfp).map_err(|thrown| match thrown {
            Thrown::Eof(m)
            | Thrown::Truncated(m)
            | Thrown::Format(m)
            | Thrown::Io(m)
            | Thrown::Other(m) => m,
        })
    }

    /// `getFilePointer`.
    pub(crate) fn file_pointer(&self) -> u64 {
        self.stream.file_pointer()
    }

    /// `BAMRecordCodec.decode` at the stream's position: true for a record,
    /// false at the end of the records, else the message Picard prints. The
    /// variable part of the record is read and dropped 1 MiB at a time, so a
    /// `block_size` the file does not back costs no memory and still gives
    /// `Premature EOF` with the bytes the file held.
    pub(crate) fn decode_at(&mut self) -> std::result::Result<bool, String> {
        match self.decode_with(false) {
            Ok(record) => Ok(record.is_some()),
            Err(thrown) => Err(self.message(thrown)),
        }
    }

    /// The records handed on so far: Picard's `progress.getCount()` when an
    /// [`Event::FormatError`] comes.
    pub fn count(&self) -> u64 {
        self.count
    }

    /// The next record, or how the records end. Each record is handed on
    /// only after the one behind it decoded.
    pub fn next_event(&mut self) -> Event {
        if self.done {
            return Event::End;
        }
        if !self.started {
            self.started = true;
            match self.decode() {
                Ok(first) => self.held = first,
                Err(thrown) => {
                    self.done = true;
                    return Event::Fatal(Crash::other(self.message(thrown)));
                }
            }
        }
        let Some(held) = self.held.take() else {
            self.done = true;
            return Event::End;
        };
        match self.decode() {
            Ok(next) => {
                self.held = next;
                self.count += 1;
                Event::Record(held)
            }
            Err(thrown) => {
                self.done = true;
                match thrown {
                    Thrown::Format(message) => Event::FormatError(Crash::format(message)),
                    Thrown::Truncated(_) => Event::Truncated,
                    other => Event::Fatal(Crash::other(self.message(other))),
                }
            }
        }
    }

    /// The message Picard logs for `thrown`.
    fn message(&self, thrown: Thrown) -> String {
        match thrown {
            Thrown::Io(_) => self.codec_message("Read error"),
            Thrown::Eof(m) | Thrown::Truncated(m) | Thrown::Format(m) | Thrown::Other(m) => m,
        }
    }

    /// `BinaryCodec.constructErrorMessage`.
    fn codec_message(&self, message: &str) -> String {
        format!("{message}; BinaryCodec in readmode; file: {}", self.file)
    }

    /// `BinaryCodec.readBytes`: `len` bytes, read in 1 MiB steps.
    fn read_bytes(&mut self, len: usize, out: &mut Vec<u8>) -> std::result::Result<(), Thrown> {
        out.clear();
        while out.len() < len {
            let filled = out.len();
            out.resize(len.min(filled + READ_STEP), 0);
            let mut at = filled;
            while at < out.len() {
                match self.stream.read(&mut out[at..])? {
                    Some(n) => at += n,
                    None => {
                        return Err(Thrown::Eof(self.codec_message(&format!(
                            "Premature EOF. Expected {len} but only received {at}"
                        ))));
                    }
                }
            }
        }
        Ok(())
    }

    fn read_fixed<const N: usize>(&mut self) -> std::result::Result<[u8; N], Thrown> {
        let mut out = Vec::with_capacity(N);
        self.read_bytes(N, &mut out)?;
        Ok(out.try_into().expect("N bytes"))
    }

    fn read_i32(&mut self) -> std::result::Result<i32, Thrown> {
        Ok(i32::from_le_bytes(self.read_fixed::<4>()?))
    }

    /// `BinaryCodec.readBytes` of `len` bytes that are dropped, read
    /// [`READ_STEP`] at a time into one buffer.
    fn skip_bytes(&mut self, len: usize) -> std::result::Result<(), Thrown> {
        let mut buffer = vec![0; len.min(READ_STEP)];
        let mut got = 0;
        while got < len {
            let step = (len - got).min(READ_STEP);
            match self.stream.read(&mut buffer[..step])? {
                Some(n) => got += n,
                None => {
                    return Err(Thrown::Eof(self.codec_message(&format!(
                        "Premature EOF. Expected {len} but only received {got}"
                    ))));
                }
            }
        }
        Ok(())
    }

    /// `BAMRecordCodec.decode` and the `BAMRecord` constructor's reference checks.
    fn decode(&mut self) -> std::result::Result<Option<LenientRecord>, Thrown> {
        self.decode_with(true)
    }

    /// [`Reader::decode`]; without `keep` the record holds its fixed fields
    /// only and the rest is read past.
    fn decode_with(&mut self, keep: bool) -> std::result::Result<Option<LenientRecord>, Thrown> {
        let block_size = match self.read_i32() {
            Ok(size) => size,
            Err(Thrown::Eof(_)) => return Ok(None),
            Err(other) => return Err(other),
        };
        if block_size < FIXED_BYTES as i32 {
            return Err(Thrown::Format(format!(
                "Invalid record length: {block_size}"
            )));
        }
        let mut body = Vec::with_capacity(FIXED_BYTES);
        // The fixed fields, each read on its own as the codec reads them.
        for width in [4, 4, 1, 1, 2, 2, 2, 4, 4, 4, 4] {
            let mut field = Vec::with_capacity(4);
            self.read_bytes(width, &mut field)?;
            body.extend_from_slice(&field);
        }
        if keep {
            let mut rest = Vec::new();
            self.read_bytes(block_size as usize - FIXED_BYTES, &mut rest)?;
            body.extend_from_slice(&rest);
        } else {
            self.skip_bytes(block_size as usize - FIXED_BYTES)?;
        }
        let record = LenientRecord { body };
        for index in [record.ref_id(), record.mate_ref_id()] {
            if index != -1 && self.dictionary.name(index).is_none() {
                return Err(Thrown::Other(format!(
                    "Reference name for '{index}' not found in sequence dictionary."
                )));
            }
        }
        Ok(Some(record))
    }

    /// `BAMFileReader.readHeader`.
    fn read_header(&mut self) -> std::result::Result<Opened, OpenFailure> {
        let crash = |reader: &Reader, thrown: Thrown| {
            OpenFailure::Crash(Crash::other(reader.message(thrown)))
        };
        let magic = match self.read_fixed::<4>() {
            Ok(magic) => magic,
            // htsjdk's type sniff finds no BAM magic: the file is read as SAM text.
            Err(Thrown::Eof(_)) => return Err(OpenFailure::Refused(KIND_REFUSAL.to_owned())),
            Err(thrown) => return Err(crash(self, thrown)),
        };
        if magic != BAM_MAGIC {
            return Err(OpenFailure::Refused(KIND_REFUSAL.to_owned()));
        }
        let text_length = self.read_i32().map_err(|t| crash(self, t))?;
        if text_length < 0 {
            return Err(OpenFailure::Crash(Crash::other(format!(
                "java.lang.NegativeArraySizeException: {text_length}"
            ))));
        }
        let mut text = Vec::new();
        self.read_bytes(text_length as usize, &mut text)
            .map_err(|t| crash(self, t))?;
        // `readString`: one character per byte; `decode` reads its lines.
        let mut header = header::decode(&latin1(&text)).map_err(OpenFailure::Crash)?;
        let count = self.read_i32().map_err(|t| crash(self, t))?;
        let source = self.file.clone();
        let listed: Vec<(String, i32)> = header
            .header
            .sequences
            .iter()
            .map(|s| (s.name.clone(), s.length))
            .collect();
        if !listed.is_empty() && count as i64 != listed.len() as i64 {
            return Err(OpenFailure::Crash(Crash::other(format!(
                "Number of sequences in text header ({}) != number of sequences in binary header ({count}) for file {source}",
                listed.len()
            ))));
        }
        let mut dictionary = Dictionary::default();
        for i in 0..count.max(0) {
            let name_length = self.read_i32().map_err(|t| crash(self, t))?;
            if name_length <= 1 {
                return Err(OpenFailure::Crash(Crash::other(format!(
                    "Invalid BAM file header: missing sequence name in file {source}"
                ))));
            }
            let mut name = Vec::new();
            self.read_bytes(name_length as usize - 1, &mut name)
                .map_err(|t| crash(self, t))?;
            self.read_fixed::<1>().map_err(|t| crash(self, t))?;
            let length = self.read_i32().map_err(|t| crash(self, t))?;
            let name = latin1(&name);
            if let Some((text_name, text_length)) = listed.get(i as usize) {
                if *text_name != name {
                    return Err(OpenFailure::Crash(Crash::other(format!(
                        "For sequence {i}, text and binary have different names in file {source}"
                    ))));
                }
                if *text_length != length {
                    return Err(OpenFailure::Crash(Crash::other(format!(
                        "For sequence {i}, text and binary have different lengths in file {source}"
                    ))));
                }
            }
            dictionary.names.push(name);
            dictionary.lengths.push(length);
        }
        if listed.is_empty() {
            // Only binary references: `readHeader` copies them into the header.
            header.header.sequences = dictionary
                .names
                .iter()
                .zip(&dictionary.lengths)
                .map(|(name, &length)| Sequence::new(name, length))
                .collect();
        }
        let sort_order = header.header.sort_order();
        Ok(Opened {
            header,
            dictionary,
            sort_order,
        })
    }
}

/// One character per byte, as `StringUtil.bytesToString`.
fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

#[cfg(test)]
pub(crate) mod tests;
