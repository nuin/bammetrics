//! BCF 2.1 read as htsjdk 5.0.0's `BCF2Codec` reads it (wave W20, docs/07
//! D301 on): uncompressed, magic `BCF\2\1`, little-endian, the only BCF
//! Picard 3.5.0 reads and writes. BCF 2.2 and BGZF BCF (what bcftools
//! writes) fail with htsjdk's sentences.
//!
//! [`BcfReader`] decodes each record ([`record`]) and prints it as the
//! record line htsjdk's `VCFEncoder` writes for the decoded
//! `VariantContext` ([`render`]), so every VCF tool reads a BCF through the
//! text it already parses (`crate::vcf` routes a file whose first bytes are
//! `BCF` here, whatever its name). [`SideRecord`] keeps what the line
//! loses: each float as stored, each `GQ` uncapped, the samples with no
//! alleles.
//!
//! Errors carry htsjdk's message: a header error framed as
//! `Unable to parse header with error: ...`, a record error from `error()`
//! with `, at record N with position P:`, and the others as the exception's
//! own text; the `, for input source: file://...` tail is left to the path
//! the error names.

mod decode;
mod encode;
mod header;
mod record;
mod render;
mod side;
#[cfg(test)]
mod tests;
mod write;

use std::fs::File;
use std::io::{self, BufRead, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;

pub use header::{Contigs, Dictionary};
pub use side::{GenotypeLayout, RawGenotypes, RenamedFrom, SideRecord, text_hash};
pub use write::{BcfWriter, Filters, Genotype, Qual, Value, Vc, header_bytes};

use crate::error::{Error, Result};
use crate::vcf::VcfHeader;
use record::{Context, Failure};

/// True when `first` starts with the BCF magic `BCF` (any version).
pub fn is_bcf(first: &[u8]) -> bool {
    first.starts_with(b"BCF")
}

/// The sentence htsjdk gives for a file with no BCF magic, a BGZF BCF
/// among them.
pub fn magic_not_found() -> String {
    header_error(
        "Input stream does not contain a BCF encoded file; BCF magic header info not found, at \
         record 0 with position 0:",
    )
}

fn header_error(message: &str) -> String {
    format!("Unable to parse header with error: {message}")
}

/// A BCF read record by record.
pub struct BcfReader {
    path: PathBuf,
    input: Box<dyn Read + Send>,
    header: VcfHeader,
    header_text: String,
    contigs: Contigs,
    dictionary: Dictionary,
    record_no: i32,
    pos: i32,
    sites: Vec<u8>,
    genotypes: Vec<u8>,
    /// The header's layout when its samples are in sorted order, so the
    /// genotype blocks are handed on undecoded as htsjdk leaves them.
    layout: Option<Arc<GenotypeLayout>>,
    /// A genotype block that does not decode is kept in the side record
    /// instead of failing the read.
    defer_genotype_errors: bool,
    /// The longest record line printed: a longer one fails as it grows.
    max_line_bytes: usize,
}

impl BcfReader {
    /// Leave the failure of decoding a record's genotypes to the writer:
    /// the side record holds it and the line prints no genotype.
    pub fn defer_genotype_errors(&mut self) {
        self.defer_genotype_errors = true;
    }

    /// Open `path` and read its header.
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|source| Error::Input {
            path: path.to_path_buf(),
            source,
        })?;
        Self::from_reader(path, Box::new(io::BufReader::new(file)))
    }

    /// Read the header of `input`, the bytes of `path` from its first.
    pub fn from_reader(path: &Path, mut input: Box<dyn Read + Send>) -> Result<Self> {
        let (header, contigs, dictionary) = header::read(&mut input)
            .map_err(|message| input_error(path, header_error(&message)))?;
        let header_text = header.text();
        let samples = header.samples();
        let sorted = samples
            .windows(2)
            .all(|w| w[0].encode_utf16().le(w[1].encode_utf16()));
        let layout = sorted.then(|| {
            Arc::new(GenotypeLayout {
                samples: samples.to_vec(),
                id_lines: header.id_line_layout(),
            })
        });
        Ok(Self {
            path: path.to_path_buf(),
            input,
            header,
            header_text,
            contigs,
            dictionary,
            record_no: 0,
            pos: 0,
            sites: Vec::new(),
            genotypes: Vec::new(),
            layout,
            defer_genotype_errors: false,
            max_line_bytes: crate::vcf::MAX_LINE_BYTES,
        })
    }

    /// Fail a record whose line is over `max` bytes, in place of
    /// [`crate::vcf::MAX_LINE_BYTES`].
    #[cfg(test)]
    fn with_max_line_bytes(mut self, max: usize) -> Self {
        self.max_line_bytes = max;
        self
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The header as `VCFCodec` read its text.
    pub fn header(&self) -> &VcfHeader {
        &self.header
    }

    /// The VCF header htsjdk's `VCFWriter` writes from the decoded header.
    pub fn header_text(&self) -> &str {
        &self.header_text
    }

    pub fn contigs(&self) -> &Contigs {
        &self.contigs
    }

    pub fn dictionary(&self) -> &Dictionary {
        &self.dictionary
    }

    /// Replace `out` by the next record's line (no line end) and `side` by
    /// its side record; false at the end of the file.
    pub fn next_line(&mut self, out: &mut String, side: &mut Option<SideRecord>) -> Result<bool> {
        self.next_line_text(out, side)
            .map_err(|message| input_error(&self.path, message))
    }

    /// [`BcfReader::next_line`] with the error as its message alone.
    fn next_line_text(
        &mut self,
        out: &mut String,
        side: &mut Option<SideRecord>,
    ) -> std::result::Result<bool, String> {
        let first = header::read_byte(&mut self.input)?;
        if first < 0 {
            return Ok(false);
        }
        self.record_no += 1;
        let mut chained = io::Cursor::new([first as u8]).chain(&mut self.input);
        let sites_size = header::read_int32(&mut chained)?;
        let genotypes_size = header::read_int32(&mut self.input)?;
        read_block(&mut self.input, sites_size, &mut self.sites)?;
        let context = Context {
            header: &self.header,
            contigs: &self.contigs,
            dictionary: &self.dictionary,
        };
        let (mut record, n_format, samples) =
            match record::decode_sites(&self.sites, &context, &mut self.pos) {
                Ok(decoded) => decoded,
                Err(Failure::Plain(message)) => return Err(message),
                Err(Failure::Framed(message)) => return Err(self.framed(&message)),
            };
        read_block(&mut self.input, genotypes_size, &mut self.genotypes)?;
        record::validate(&record)?;
        let mut deferred = None;
        if samples > 0 {
            match record::decode_genotypes(
                &self.genotypes,
                n_format,
                samples,
                record.alleles.len(),
                &self.dictionary,
            ) {
                Ok(genotypes) => record.genotypes = genotypes,
                Err(message) if self.defer_genotype_errors => {
                    record.genotypes = vec![Default::default(); samples];
                    deferred = Some(message);
                }
                Err(message) => return Err(message),
            }
        }
        let side = SideRecord::reset(side);
        side.genotype_error = deferred;
        render::render(&record, &self.header, out, side, self.max_line_bytes)?;
        side.qual = record
            .log10_p_error
            .filter(|&log10| log10 != 1.0)
            .map(|log10| ((log10 * -10.0) as f32).to_bits());
        side.info = record
            .info
            .iter()
            .map(|(key, value)| (key.clone(), value.to_value()))
            .collect();
        side.info_hash = text_hash(out.split('\t').nth(7).unwrap_or(""));
        if let record::Filters::Names(names) = &record.filters {
            side.filter_order = names.clone();
        }
        if samples > 0
            && let Some(layout) = &self.layout
        {
            let columns = out.splitn(9, '\t').nth(8).unwrap_or("");
            side.raw_genotypes = Some(RawGenotypes {
                fields: n_format.max(0) as usize,
                bytes: self.genotypes.clone(),
                layout: Arc::clone(layout),
                text_hash: text_hash(columns),
            });
        }
        Ok(true)
    }

    /// htsjdk's `error()`: the message, then the record and position.
    fn framed(&self, message: &str) -> String {
        format!(
            "{message}, at record {} with position {}:",
            self.record_no, self.pos
        )
    }
}

fn input_error(path: &Path, message: String) -> Error {
    Error::Input {
        path: path.to_path_buf(),
        source: io::Error::other(message),
    }
}

/// `readNextBlock`: `size` bytes into `out`, a negative size or a short
/// read htsjdk's error.
fn read_block(
    input: &mut impl Read,
    size: i32,
    out: &mut Vec<u8>,
) -> std::result::Result<(), String> {
    if size < 0 {
        return Err(format!("Invalid block size {size}"));
    }
    let read = header::read_up_to(input, size as usize, out)?;
    if read != size as usize {
        return Err(format!(
            "Failed to read next complete record: expected {size} bytes but read only {read} \
             after 0 iterations"
        ));
    }
    Ok(())
}

/// A BCF as the VCF text htsjdk writes from it: the header, then one line
/// per record, each ended by `\n`. The text readers of `crate::vcf` read a
/// BCF through it.
pub(crate) struct BcfText {
    reader: BcfReader,
    buffer: Vec<u8>,
    at: usize,
    line: String,
    side: Option<SideRecord>,
    done: bool,
    /// The uncapped `GQ` of the record handed out last, for a reader of
    /// the text that wants the stored value ([`BcfText::gq_handle`]).
    gq: Option<GqSlot>,
}

/// The stored `GQ` of each sample of the record a [`BcfText`] handed out
/// last ([`SideRecord::gq_uncapped`]), shared with the reader of its text.
pub(crate) type GqSlot = std::sync::Arc<std::sync::Mutex<Vec<Option<i32>>>>;

impl BcfText {
    pub(crate) fn new(reader: BcfReader) -> Self {
        let buffer = reader.header_text().as_bytes().to_vec();
        Self {
            reader,
            buffer,
            at: 0,
            line: String::new(),
            side: None,
            done: false,
            gq: None,
        }
    }

    /// The slot that holds the stored `GQ` of each record once its line is
    /// handed out: a line holds at most 99.
    pub(crate) fn gq_handle(&mut self) -> GqSlot {
        self.gq.get_or_insert_with(GqSlot::default).clone()
    }
}

impl Read for BcfText {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let n = available.len().min(buf.len());
        buf[..n].copy_from_slice(&available[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for BcfText {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.at == self.buffer.len() && !self.done {
            self.buffer.clear();
            self.at = 0;
            match self.reader.next_line_text(&mut self.line, &mut self.side) {
                Ok(true) => {
                    self.buffer.extend_from_slice(self.line.as_bytes());
                    self.buffer.push(b'\n');
                    if let Some(slot) = &self.gq {
                        let stored = self.side.as_ref().map(|s| s.gq_uncapped.clone());
                        *slot
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner) =
                            stored.unwrap_or_default();
                    }
                }
                Ok(false) => self.done = true,
                Err(message) => {
                    self.done = true;
                    return Err(io::Error::other(message));
                }
            }
        }
        Ok(&self.buffer[self.at..])
    }

    fn consume(&mut self, amount: usize) {
        self.at = (self.at + amount).min(self.buffer.len());
    }
}
