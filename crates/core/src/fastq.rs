//! FASTQ as htsjdk 5.0.0 reads and writes it (wave W22).
//!
//! - [`Reader`] is `FastqReader`: four lines per record, line ends `\n`,
//!   `\r` or `\r\n`, a last line without a line end read, blank lines skipped
//!   only when asked (`ALLOW_AND_IGNORE_EMPTY_LINES`), every failure with
//!   htsjdk's sentence and the record's first line number. It reads one
//!   record ahead, as htsjdk does, so a bad record fails the call that hands
//!   out the record before it. A gzip input is told by its magic bytes
//!   (htsjdk goes by the name, docs/07); gzip members are read in turn, so
//!   bgzip reads too.
//! - [`Writer`] is `BasicFastqWriter`: `@name`, bases, `+`, qualities, each
//!   ended by `\n`; a name ending `.gz`, `.gzip` or `.bfq` is written as one
//!   gzip member with Java's header ([`GzipWriter`]). Written under a
//!   temporary name and renamed on commit; `CREATE_MD5_FILE` writes beside
//!   it the MD5 of the FASTQ text, before any gzip, as htsjdk's
//!   `Md5CalculatingOutputStream` sits above the gzip stream.
//! - [`quality_format`] is `QualityEncodingDetector`, the Solexa table and
//!   FastqToSam's conversion of a quality character.
//!
//! Text is decoded as Java's UTF-8 decoder decodes it (a malformed sequence
//! becomes U+FFFD), so a record holds valid UTF-8. [`java_low_bytes`] gives
//! the bytes htsjdk puts in a SAM record for such text.

mod reader;
mod writer;

pub mod quality_format;

pub use reader::{MAX_LINE_BYTES, Reader};
pub use writer::{GzipWriter, Writer, gzip_name};

/// One FASTQ record as `FastqRecord` holds it, each field the text after
/// its line's first character (`@`, `+`) or the whole line, as UTF-8. An
/// empty `name` is htsjdk's null name (a header line of `@` alone).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FastqRecord {
    pub name: Vec<u8>,
    pub bases: Vec<u8>,
    pub quality_header: Vec<u8>,
    pub qualities: Vec<u8>,
}

/// `StringUtil.stringToBytes` of decoded text: the low byte of each UTF-16
/// unit. ASCII text is returned as it is.
pub fn java_low_bytes(text: &[u8]) -> std::borrow::Cow<'_, [u8]> {
    crate::sam_text::java_bytes(text)
}

#[cfg(test)]
mod tests;
