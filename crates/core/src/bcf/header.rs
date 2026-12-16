//! The start of a BCF 2.1 file as htsjdk 5.0.0's `BCF2Codec.readHeader`
//! reads it: the magic `BCF`, major version 2 and minor version 1 only,
//! the header length (at most `0x08000000`), the header text read by
//! `VCFCodec` up to its `#CHROM` line, the contig list and the string
//! dictionary.

use std::collections::HashSet;
use std::io::Read;

use crate::vcf::VcfHeader;

/// `BCF2Codec.MAX_HEADER_SIZE`.
pub(super) const MAX_HEADER_SIZE: i32 = 0x0800_0000;

/// `BCF2Utils.makeDictionary`: `PASS` at 0, then the `ID` of each
/// `##FILTER`, `##INFO` and `##FORMAT` line in the order the header was
/// read, each once; an `IDX` field is ignored.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Dictionary(Vec<String>);

impl Dictionary {
    pub fn of(header: &VcfHeader) -> Self {
        let mut seen = HashSet::new();
        let mut out = vec!["PASS".to_owned()];
        seen.insert("PASS".to_owned());
        for id in header.id_lines_in_input_order() {
            if seen.insert(id.clone()) {
                out.push(id);
            }
        }
        Self(out)
    }

    /// The string at `offset`, as `ArrayList.get` fails out of range.
    pub fn get(&self, offset: i32) -> Result<&str, String> {
        usize::try_from(offset)
            .ok()
            .and_then(|at| self.0.get(at))
            .map(String::as_str)
            .ok_or_else(|| out_of_bounds(offset, self.0.len()))
    }

    /// The offset of `id`, for a writer.
    pub fn offset(&self, id: &str) -> Option<usize> {
        self.0.iter().position(|s| s == id)
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn names(&self) -> &[String] {
        &self.0
    }
}

/// The contig names of the `##contig` lines in order, the first line of
/// each `ID` (`header.getContigLines()`); `IDX` is ignored.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Contigs(Vec<String>);

impl Contigs {
    /// The contigs of `header`; none, or one with an empty `ID`, is
    /// htsjdk's error (without its record suffix).
    pub fn of(header: &VcfHeader) -> Result<Self, String> {
        let lines = header.contig_lines();
        if lines.is_empty() {
            return Err("Didn't find any contig lines in BCF2 file header".to_owned());
        }
        if let Some(line) = lines.iter().find(|line| line.id.is_empty()) {
            let length = line
                .length
                .as_deref()
                .map(|l| format!(",length={l}"))
                .unwrap_or_default();
            return Err(format!(
                "found a contig with an invalid ID contig=<ID={}{length}>",
                line.id
            ));
        }
        Ok(Self(lines.into_iter().map(|line| line.id).collect()))
    }

    pub fn get(&self, index: i32) -> Result<&str, String> {
        usize::try_from(index)
            .ok()
            .and_then(|at| self.0.get(at))
            .map(String::as_str)
            .ok_or_else(|| out_of_bounds(index, self.0.len()))
    }

    /// The index of `name`, for a writer.
    pub fn index(&self, name: &str) -> Option<usize> {
        self.0.iter().position(|c| c == name)
    }

    pub fn names(&self) -> &[String] {
        &self.0
    }
}

/// `IndexOutOfBoundsException`'s message.
pub(super) fn out_of_bounds(index: i32, length: usize) -> String {
    format!("Index {index} out of bounds for length {length}")
}

/// `InputStream.read()` of one byte: -1 at the end.
pub(super) fn read_byte(input: &mut impl Read) -> Result<i32, String> {
    let mut byte = [0u8; 1];
    loop {
        match input.read(&mut byte) {
            Ok(0) => return Ok(-1),
            Ok(_) => return Ok(i32::from(byte[0])),
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e.to_string()),
        }
    }
}

/// `BCF2Type.INT32.read`: four bytes little-endian, a byte past the end
/// read as `0xFF`.
pub(super) fn read_int32(input: &mut impl Read) -> Result<i32, String> {
    let mut value: u32 = 0;
    for shift in [0, 8, 16, 24] {
        let byte = (read_byte(input)? & 0xFF) as u32;
        value |= byte << shift;
    }
    Ok(value as i32)
}

/// Read at most `want` bytes into `out` (cleared first); the count read.
/// Nothing is reserved ahead of the bytes, so a length the file does not
/// hold costs only the bytes present.
pub(super) fn read_up_to(
    input: &mut impl Read,
    want: usize,
    out: &mut Vec<u8>,
) -> Result<usize, String> {
    out.clear();
    input
        .take(want as u64)
        .read_to_end(out)
        .map_err(|e| e.to_string())
}

/// The header of a BCF read from its first byte: the decoded header, its
/// contigs and dictionary. The error is htsjdk's message without the
/// `Unable to parse header with error:` frame.
pub(super) fn read(input: &mut impl Read) -> Result<(VcfHeader, Contigs, Dictionary), String> {
    let error = |message: String| format!("{message}, at record 0 with position 0:");
    let mut magic = Vec::new();
    read_up_to(input, 3, &mut magic)?;
    if magic != b"BCF" {
        return Err(error(
            "Input stream does not contain a BCF encoded file; BCF magic header info not found"
                .to_owned(),
        ));
    }
    let major = read_byte(input)?;
    let minor = read_byte(input)?;
    if major != 2 {
        return Err(error(format!(
            "BCF2Codec can only process BCF2 files, this file has major version {major}"
        )));
    }
    if minor != 1 {
        return Err(error(format!(
            "BCF2Codec can only process BCF2 files with minor version = 1 but this file has \
             minor version {minor}"
        )));
    }
    let length = read_int32(input)?;
    if length <= 0 || length > MAX_HEADER_SIZE {
        return Err(error(format!(
            "BCF2 header has invalid length: {length} must be >= 0 and < {MAX_HEADER_SIZE}"
        )));
    }
    let mut text = Vec::new();
    if read_up_to(input, length as usize, &mut text)? != length as usize {
        return Err(error(format!(
            "Couldn't read all of the bytes specified in the header length = {length}"
        )));
    }
    let header = VcfHeader::read(&mut text.as_slice())?;
    let contigs = Contigs::of(&header).map_err(error)?;
    let dictionary = Dictionary::of(&header);
    Ok((header, contigs, dictionary))
}
