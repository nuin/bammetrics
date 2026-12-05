//! The VCF writer (wave W16): records written as htsjdk 5.0.0's `VCFWriter`
//! writes them for Picard 3.5.0, the header through
//! [`crate::vcf::VcfHeader`] and each record line through
//! [`crate::vcf::Encoder`], one line in memory at a time.
//!
//! - The kind follows the name as `VariantContextWriterBuilder` decides it:
//!   a name ending in `.bcf` (lower case) is BCF 2.1 ([`crate::bcf`], wave
//!   W20), each line read as the codec reads it and written as htsjdk's
//!   `BCF2Writer` writes the record; a name ending in `.gz`,
//!   `.gzip`, `.bgz` or `.bgzf` in any case is block-compressed text
//!   (BGZF on worker threads, its end-of-file block last); a name ending
//!   in `.vcf` (lower case) is plain text; any other name fails with
//!   htsjdk's `Output format type is not set` sentence before a file is
//!   made.
//! - The index of a block-compressed VCF is the `.tbi` beside it
//!   (`out.vcf.gz.tbi`), built as `TabixIndexCreator` builds it
//!   ([`tabix`]) from the finished file read back, so each record's offset
//!   is where the file holds it. The records must be sorted by contig and
//!   start. A contig takes its length from its `##contig` line; a header
//!   without any gives an index of the record contigs in file order, each
//!   of length 0, as `TabixIndexCreator` without a dictionary writes it.
//!   Tools that refuse that case (`A sequence dictionary must be available
//!   ...`, [`no_dictionary_refusal`]) check before the writer.
//! - The index of a plain VCF is tribble's `.idx` beside it
//!   (`out.vcf.idx`, docs/07 decision D238), built as htsjdk's
//!   `DynamicIndexCreator` builds it ([`tribble`]) from the finished file
//!   read back. It names the file's URI, size and time, and takes its
//!   `DICT:` lines from the dictionary; with no dictionary at all the
//!   writer fails before any file is made, as htsjdk's builder does (`A
//!   reference dictionary is required for creating Tribble indices on the
//!   fly`). Records out of order are indexed, as htsjdk indexes them. A
//!   BCF's `.idx` (`out.bcf.idx`) is the same index, each record's offset
//!   the byte before its block lengths.
//! - `md5` writes `OUTPUT.md5`, the hex MD5 of the file.
//! - The text is written as ISO-8859-1, as htsjdk's `VCFWriter` writes it
//!   (`VCFEncoder.VCF_CHARSET`): a character up to U+00FF as its one byte,
//!   any other as `?`. The reader decodes UTF-8, a malformed byte becoming
//!   U+FFFD, so it too is written `?`.
//! - Every file is written under a temporary name in its directory and
//!   renamed into place when the last one is whole
//!   ([`crate::cleanup::AtomicFile`]), the index and MD5 first and the VCF
//!   last, as one set ([`crate::split_sam::commit_all`]): a failed run or
//!   rename leaves none of them.

use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::bgzf;

use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::java::iso_8859_1;
use crate::vcf::{Encoder, VcfHeader};

mod tabix;
#[cfg(test)]
mod tests;
pub mod tribble;

/// How a VCF is written, from its name.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VcfFormat {
    /// Text.
    Plain,
    /// BGZF-compressed text.
    Bgzf,
    /// BCF 2.1, uncompressed.
    Bcf,
}

impl VcfFormat {
    /// The kind of `path` (`determineOutputTypeFromFile`): `.bcf` (lower
    /// case) is BCF, a block-compressed suffix in any case is BGZF text
    /// (`x.bcf.gz` too), `.vcf` plain text, any other name a usage error.
    pub fn of(path: &Path) -> Result<Self> {
        let name = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        if name.ends_with(".bcf") {
            return Ok(Self::Bcf);
        }
        let lower = name.to_ascii_lowercase();
        if [".gz", ".gzip", ".bgz", ".bgzf"]
            .iter()
            .any(|e| lower.ends_with(e))
        {
            return Ok(Self::Bgzf);
        }
        if name.ends_with(".vcf") {
            return Ok(Self::Plain);
        }
        Err(Error::Usage(format!(
            "{}: Output format type is not set, or could not be inferred from the output path. \
             If a path was used, does it have a valid VCF extension (.vcf, .vcf.gz, .vcf.bgz, \
             .bcf)?",
            path.display()
        )))
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Plain => "vcf",
            Self::Bgzf => "vcf.gz",
            Self::Bcf => "bcf",
        }
    }
}

/// The index beside `output`: `Tribble.indexFile`, the `.idx` of a plain
/// VCF or a BCF, else `Tribble.tabixIndexFile`, the `.tbi` of a
/// block-compressed one.
pub fn index_path(output: &Path) -> PathBuf {
    let mut name = output.as_os_str().to_owned();
    if VcfFormat::of(output).is_ok_and(|format| format != VcfFormat::Bgzf) {
        name.push(".idx");
    } else {
        name.push(".tbi");
    }
    PathBuf::from(name)
}

/// Where `CREATE_MD5_FILE` writes: the VCF's path with `.md5` appended.
pub fn md5_path(output: &Path) -> PathBuf {
    crate::bam_writer::md5_path(output)
}

/// What [`VcfWriter`] writes and beside it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VcfOptions {
    /// BGZF compression level, 0 to 9 (Picard's `COMPRESSION_LEVEL`
    /// default 5).
    pub compression_level: u8,
    /// BGZF workers.
    pub threads: usize,
    /// The `.tbi` of a block-compressed VCF, the `.idx` of a plain one or
    /// a BCF.
    pub index: bool,
    pub md5: bool,
}

impl Default for VcfOptions {
    fn default() -> Self {
        Self {
            compression_level: 5,
            threads: 1,
            index: false,
            md5: false,
        }
    }
}

impl VcfOptions {
    /// A usage error for a name [`VcfFormat::of`] refuses, or for a
    /// compression level out of range.
    pub fn check(&self, path: &Path) -> Result<()> {
        if self.compression_level > 9 {
            return Err(Error::Usage(format!(
                "compression level {} is not 0 to 9",
                self.compression_level
            )));
        }
        VcfFormat::of(path)?;
        Ok(())
    }

    /// The files written for `path`: the VCF, then its index and MD5 when
    /// asked for.
    pub fn files(&self, path: &Path) -> Vec<PathBuf> {
        let mut files = vec![path.to_path_buf()];
        if self.index {
            files.push(index_path(path));
        }
        if self.md5 {
            files.push(md5_path(path));
        }
        files
    }
}

/// htsjdk's `VariantContextWriterBuilder` asked for the `.idx` of a plain
/// VCF with no dictionary.
pub fn no_reference_dictionary(path: &Path) -> Error {
    Error::Metric(format!(
        "{}: A reference dictionary is required for creating Tribble indices on the fly",
        path.display()
    ))
}

/// `VcfFormatConverter`'s refusal of an index of `path` under a header with
/// no `##contig` line, before any file is made.
pub fn no_dictionary_refusal(path: &Path) -> Error {
    Error::Usage(format!(
        "{}: A sequence dictionary must be available in the input file when creating indexed \
         output (the header has no ##contig line)",
        path.display()
    ))
}

/// `VCFEncoder` writes each genotype under its sample's name: the input
/// column of each output sample when the input names the same samples in
/// another order, `None` when the orders agree or the sets differ.
fn picks_by_name(input: &[String], output: &[String]) -> Option<Vec<usize>> {
    if input == output || input.len() != output.len() {
        return None;
    }
    output
        .iter()
        .map(|name| input.iter().position(|n| n == name))
        .collect()
}

/// The open output.
enum Output {
    Plain(BufWriter<File>),
    Bgzf(bgzf::io::MultithreadedWriter<BufWriter<File>>),
}

impl Output {
    fn writer(&mut self) -> &mut dyn Write {
        match self {
            Self::Plain(out) => out,
            Self::Bgzf(out) => out,
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut out) => out.flush(),
            Self::Bgzf(mut out) => out.finish()?.flush(),
        }
    }
}

/// What a BCF output holds besides its file: htsjdk's writer once its
/// header is set, the index fed as each record is written, the byte
/// offset of the next record and one record's bytes.
struct BcfState {
    writer: crate::bcf::BcfWriter,
    index: Option<tribble::IndexBuilder>,
    offset: u64,
    record: Vec<u8>,
}

impl BcfState {
    /// `BCF2Writer.add` of `line`, read by `encoder` with its side record:
    /// false for a line the codec skips.
    fn add(
        &mut self,
        encoder: &Encoder,
        header: &VcfHeader,
        line: &str,
        side: Option<&crate::bcf::SideRecord>,
        out: &mut dyn Write,
    ) -> std::result::Result<bool, String> {
        let Some(vc) = crate::vcf::typed_record(encoder, header, line, side)? else {
            return Ok(false);
        };
        if let Some(index) = &mut self.index {
            index.add(&iso_8859_1(&vc.contig), vc.start, vc.end, self.offset);
        }
        self.record.clear();
        self.writer.record(&vc, &mut self.record)?;
        out.write_all(&self.record).map_err(|e| e.to_string())?;
        self.offset += self.record.len() as u64;
        Ok(true)
    }
}

/// A VCF being written under its temporary name.
pub struct VcfWriter {
    path: PathBuf,
    file: AtomicFile,
    out: Output,
    format: VcfFormat,
    header: Arc<VcfHeader>,
    encoder: Encoder,
    /// Lines already encoded under the writer's header are read by it.
    own: Encoder,
    bcf: Option<BcfState>,
    /// One encoder per input of a merge ([`VcfWriter::read_inputs`]).
    encoders: Vec<Encoder>,
    /// The encoder of the lines a rename left under their input header
    /// ([`crate::bcf::RenamedFrom`]), with that header.
    renamed: Option<(Arc<VcfHeader>, Encoder)>,
    options: VcfOptions,
    /// The dictionary of the `.tbi` when it is not the header's
    /// (`SplitVcfs SEQUENCE_DICTIONARY`).
    dictionary: Option<Arc<crate::vcf::Dictionary>>,
    /// The index takes no contig from the header's `##contig` lines
    /// ([`VcfWriter::index_without_dictionary`]).
    no_header_dictionary: bool,
    line: String,
    records: u64,
}

/// A closed VCF and its companions under their temporary names: the paths
/// they take, the VCF's first, and the files to rename into place.
pub struct Staged {
    pub written: Vec<PathBuf>,
    pub files: Vec<AtomicFile>,
}

impl VcfWriter {
    /// Start `path` under its temporary name and write `header` as htsjdk
    /// writes it.
    pub fn create(path: &Path, header: &VcfHeader, options: VcfOptions) -> Result<Self> {
        Self::create_shared(path, Arc::new(header.clone()), options)
    }

    /// [`VcfWriter::create`] holding the caller's copy of the header.
    pub fn create_shared(path: &Path, header: Arc<VcfHeader>, options: VcfOptions) -> Result<Self> {
        Self::create_indexed_by(path, header, options, None)
    }

    /// [`VcfWriter::create_shared`] whose index takes its contigs from
    /// `dictionary` when one is given (Picard's `setReferenceDictionary`),
    /// else from the header's `##contig` lines. With neither, the `.tbi` is
    /// `TabixIndexCreator`'s without a dictionary: the record contigs in
    /// file order, each of length 0; the `.idx` of a plain VCF fails here
    /// ([`no_reference_dictionary`]). A tool that refuses an index without
    /// a dictionary checks before.
    pub fn create_indexed_by(
        path: &Path,
        header: Arc<VcfHeader>,
        options: VcfOptions,
        dictionary: Option<Arc<crate::vcf::Dictionary>>,
    ) -> Result<Self> {
        options.check(path)?;
        let format = VcfFormat::of(path)?;
        if format != VcfFormat::Bgzf
            && options.index
            && dictionary.is_none()
            && header.dictionary().is_none()
        {
            return Err(no_reference_dictionary(path));
        }
        let bcf = if format == VcfFormat::Bcf {
            let writer = crate::bcf::BcfWriter::new(&header)
                .map_err(|message| Error::Metric(format!("{}: {message}", path.display())))?;
            let index = if options.index {
                Some(tribble::IndexBuilder::new(
                    path,
                    dictionary.as_deref().or(header.dictionary()),
                )?)
            } else {
                None
            };
            Some(BcfState {
                writer,
                index,
                offset: 0,
                record: Vec::new(),
            })
        } else {
            None
        };
        let output = |source| Error::Output {
            path: path.to_path_buf(),
            source,
        };
        let file = AtomicFile::new(path);
        let handle = BufWriter::with_capacity(1 << 20, file.create().map_err(output)?);
        let mut out = match format {
            VcfFormat::Plain | VcfFormat::Bcf => Output::Plain(handle),
            VcfFormat::Bgzf => {
                let level = bgzf::io::writer::CompressionLevel::try_from(options.compression_level)
                    .map_err(|e| output(io::Error::new(io::ErrorKind::InvalidInput, e)))?;
                let workers = NonZero::new(options.threads).unwrap_or(NonZero::<usize>::MIN);
                Output::Bgzf(
                    bgzf::io::multithreaded_writer::Builder::default()
                        .set_compression_level(level)
                        .set_worker_count(workers)
                        .build_from_writer(handle),
                )
            }
        };
        let writer = out.writer();
        let mut bcf = bcf;
        match &mut bcf {
            Some(state) => {
                let bytes = crate::bcf::header_bytes(&header);
                writer.write_all(&bytes).map_err(output)?;
                state.offset = bytes.len() as u64;
            }
            None => header
                .each_line(&mut |piece| writer.write_all(&iso_8859_1(piece)))
                .map_err(output)?,
        }
        Ok(Self {
            path: path.to_path_buf(),
            file,
            out,
            format,
            encoder: Encoder::new(&header),
            own: Encoder::new(&header),
            bcf,
            encoders: Vec::new(),
            renamed: None,
            header,
            options,
            dictionary,
            no_header_dictionary: false,
            line: String::new(),
            records: 0,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Write an `INFO`, `FILTER` or `FORMAT` key the header lacks as read
    /// ([`Encoder::allow_missing_fields`]).
    pub fn allow_missing_fields(&mut self, allow: bool) {
        self.encoder.allow_missing_fields(allow);
        for encoder in &mut self.encoders {
            encoder.allow_missing_fields(allow);
        }
    }

    /// Build the `.tbi` without a dictionary even when the header has
    /// `##contig` lines: the record contigs in file order, each of length 0,
    /// as `TabixIndexCreator` writes it for a builder given no reference
    /// dictionary (`FilterVcf` on a `.vcf.gz`).
    pub fn index_without_dictionary(&mut self) {
        self.no_header_dictionary = true;
    }

    /// Write one record line already encoded under the writer's header (no
    /// line end), as a tool that builds the record itself hands it on.
    pub fn write_encoded(&mut self, encoded: &str) -> Result<()> {
        self.write_encoded_with(encoded, None)
    }

    /// [`VcfWriter::write_encoded`] of a line read from a BCF with its
    /// side record: into a BCF, the stored values while the line prints
    /// them ([`VcfWriter::write_record`]).
    pub fn write_encoded_with(
        &mut self,
        encoded: &str,
        side: Option<&crate::bcf::SideRecord>,
    ) -> Result<()> {
        if self.bcf.is_some() {
            return Self::put(
                &self.own,
                &self.header,
                &self.path,
                &mut self.out,
                &mut self.bcf,
                &mut self.line,
                &mut self.records,
                encoded,
                side,
            );
        }
        self.records += 1;
        let out = self.out.writer();
        out.write_all(&iso_8859_1(encoded))
            .and_then(|()| out.write_all(b"\n"))
            .map_err(|source| Error::Output {
                path: self.path.clone(),
                source,
            })
    }

    /// Read each line under `input`, a header other than the one written
    /// ([`Encoder::new_for`]), with decoded genotypes written in the order
    /// of `picks` ([`Encoder::reorder`]). It resets the missing-key rule:
    /// call [`VcfWriter::allow_missing_fields`] after it.
    pub fn read_under(&mut self, input: &VcfHeader, picks: Option<Vec<usize>>) {
        self.encoder = Encoder::new_for(input, &self.header);
        if let Some(picks) = picks {
            self.encoder.reorder(picks);
        }
    }

    /// Read the lines written from now on by the rules of `input`, the
    /// header of the file they come from, and write them under this
    /// writer's header ([`Encoder::new_for`]): `GatherVcfs` decodes each
    /// input's records under its own header and writes them under the
    /// first's.
    pub fn read_by(&mut self, input: &VcfHeader) {
        let allow = self.encoder.allows_missing_fields();
        self.encoder = Encoder::new_for(input, &self.header);
        self.encoder.allow_missing_fields(allow);
    }

    /// Read the lines of input `i` of a merge by the rules of `headers[i]`
    /// and write them under this writer's header ([`Encoder::new_for`]),
    /// one encoder per input made once, so records of the inputs may come
    /// in any order ([`VcfWriter::write_line_from`]). An input that names
    /// the writer's samples in another order has its genotypes written
    /// under their names. The missing-key rule set so far holds for each.
    pub fn read_inputs(&mut self, headers: &[&VcfHeader]) {
        let allow = self.encoder.allows_missing_fields();
        self.encoders = headers
            .iter()
            .map(|input| {
                let mut encoder = Encoder::new_for(input, &self.header);
                encoder.allow_missing_fields(allow);
                if let Some(picks) = picks_by_name(input.samples(), self.header.samples()) {
                    encoder.reorder(picks);
                }
                encoder
            })
            .collect();
    }

    /// [`VcfWriter::write_line`] of a line of input `input` of
    /// [`VcfWriter::read_inputs`].
    pub fn write_line_from(&mut self, input: usize, line: &str) -> Result<()> {
        self.write_line_from_with(input, line, None)
    }

    /// [`VcfWriter::write_line_from`] of a line read from a BCF with its
    /// side record.
    pub fn write_line_from_with(
        &mut self,
        input: usize,
        line: &str,
        side: Option<&crate::bcf::SideRecord>,
    ) -> Result<()> {
        let Some(encoder) = self.encoders.get(input) else {
            return Err(Error::Metric(format!(
                "{}: no input {input} to read a record by",
                self.path.display()
            )));
        };
        Self::put(
            encoder,
            &self.header,
            &self.path,
            &mut self.out,
            &mut self.bcf,
            &mut self.line,
            &mut self.records,
            line,
            side,
        )
    }

    /// The records written so far.
    pub fn records(&self) -> u64 {
        self.records
    }

    /// Write one record line (no line end) as the encoder writes it. A
    /// line that starts with `#` is skipped, as the codec skips it.
    pub fn write_line(&mut self, line: &str) -> Result<()> {
        self.write_line_with(line, None)
    }

    /// [`VcfWriter::write_line`] of a line read from a BCF with its side
    /// record: into a BCF, the record it was read from while the line
    /// prints the same ([`crate::bcf::SideRecord`]).
    pub fn write_line_with(
        &mut self,
        line: &str,
        side: Option<&crate::bcf::SideRecord>,
    ) -> Result<()> {
        Self::put(
            &self.encoder,
            &self.header,
            &self.path,
            &mut self.out,
            &mut self.bcf,
            &mut self.line,
            &mut self.records,
            line,
            side,
        )
    }

    /// [`VcfWriter::write_line`] of a line of a variant stream: into a
    /// BCF, a line read from a BCF writes the record it was read from
    /// while it prints the same ([`crate::bcf::SideRecord`]).
    pub fn write_record(&mut self, line: &crate::stage::variant::VcfLine) -> Result<()> {
        let renamed = line
            .side
            .as_ref()
            .and_then(|side| side.renamed.as_ref())
            .filter(|r| self.bcf.is_some() && r.text_hash == crate::bcf::text_hash(&line.text));
        if let Some(renamed) = renamed {
            // As the staged tool writes a BCF from a BCF: the line as read,
            // under the header it was read under.
            let fresh = !matches!(&self.renamed, Some((h, _)) if Arc::ptr_eq(h, &renamed.header));
            if fresh {
                let mut encoder = Encoder::new_for(&renamed.header, &self.header);
                encoder.allow_missing_fields(self.encoder.allows_missing_fields());
                self.renamed = Some((Arc::clone(&renamed.header), encoder));
            }
            let (_, encoder) = self.renamed.as_ref().expect("set above");
            return Self::put(
                encoder,
                &self.header,
                &self.path,
                &mut self.out,
                &mut self.bcf,
                &mut self.line,
                &mut self.records,
                &renamed.line,
                line.side.as_deref(),
            );
        }
        Self::put(
            &self.encoder,
            &self.header,
            &self.path,
            &mut self.out,
            &mut self.bcf,
            &mut self.line,
            &mut self.records,
            &line.text,
            line.side.as_deref(),
        )
    }

    /// Encode `line` by `encoder` under `header` into `buffer` and write
    /// it, or into a BCF the record it reads as.
    #[allow(clippy::too_many_arguments)]
    fn put(
        encoder: &Encoder,
        header: &VcfHeader,
        path: &Path,
        out: &mut Output,
        bcf: &mut Option<BcfState>,
        buffer: &mut String,
        records: &mut u64,
        line: &str,
        side: Option<&crate::bcf::SideRecord>,
    ) -> Result<()> {
        if bcf.is_none()
            && let Some(message) = side.and_then(|s| s.genotype_error.as_ref())
        {
            return Err(Error::Metric(message.clone()));
        }
        if let Some(state) = bcf {
            let written = state
                .add(encoder, header, line, side, out.writer())
                .map_err(|message| {
                    Error::Metric(format!(
                        "{}: record {}: {message}",
                        path.display(),
                        *records + 1
                    ))
                })?;
            if written {
                *records += 1;
            }
            return Ok(());
        }
        // `VCFEncoder` refuses a sample with no alleles beside called ones, a record that a
        // BCF writer copies as it is (docs/07 R6).
        if side.is_some_and(|s| !s.ploidy_zero.is_empty()) && line.split('\t').nth(9).is_some() {
            return Err(Error::Metric(format!(
                "{}: record {}: GTs cannot be missing for some samples if they are available \
                 for others in the record",
                path.display(),
                *records + 1
            )));
        }
        buffer.clear();
        let encoded = match encoder.encode(header, line, buffer) {
            Ok(encoded) => encoded,
            Err(message) => match Self::printed_info(encoder, header, line, side, buffer) {
                Some(encoded) => encoded,
                None => {
                    return Err(Error::Metric(format!(
                        "{}: record {}: {message}",
                        path.display(),
                        *records + 1
                    )));
                }
            },
        };
        if encoded.is_none() {
            return Ok(());
        }
        buffer.push('\n');
        *records += 1;
        out.writer()
            .write_all(&iso_8859_1(buffer))
            .map_err(|source| Error::Output {
                path: path.to_path_buf(),
                source,
            })
    }

    /// A line read from a BCF whose `INFO` column is still the text
    /// htsjdk printed for the decoded record is encoded with that column
    /// as it stands: the line cannot be parsed back when a string value
    /// holds a `;` (`STR=a;b`), which `VCFEncoder` prints as it is. `None`
    /// when the line does not qualify or fails for another reason.
    fn printed_info(
        encoder: &Encoder,
        header: &VcfHeader,
        line: &str,
        side: Option<&crate::bcf::SideRecord>,
        buffer: &mut String,
    ) -> Option<Option<crate::vcf::Site>> {
        let side = side?;
        let mut fields: Vec<&str> = line.split('\t').collect();
        let info = *fields.get(7)?;
        if crate::bcf::text_hash(info) != side.info_hash {
            return None;
        }
        fields[7] = ".";
        let stripped = fields.join("\t");
        buffer.clear();
        let encoded = encoder.encode(header, &stripped, buffer).ok()?;
        encoded.as_ref()?;
        // The INFO column is the eighth of the encoded line.
        let mut at = 0;
        for _ in 0..7 {
            at += buffer[at..].find('\t')? + 1;
        }
        let end = at + buffer[at..].find('\t').unwrap_or(buffer.len() - at);
        buffer.replace_range(at..end, info);
        Some(encoded)
    }

    /// Close the VCF, write its index and MD5 from the finished file, then
    /// rename every file into place. The VCF's path first.
    pub fn finish(self) -> Result<Vec<PathBuf>> {
        let Staged { written, files } = self.stage()?;
        crate::split_sam::commit_all(files)?;
        Ok(written)
    }

    /// Close the VCF and write its index and MD5 from the finished file,
    /// every file left under its temporary name for the caller to rename
    /// with others as one set ([`crate::split_sam::commit_all`]).
    pub fn stage(self) -> Result<Staged> {
        let output = |path: &Path| {
            let path = path.to_path_buf();
            move |source| Error::Output {
                path: path.clone(),
                source,
            }
        };
        self.out.finish().map_err(output(&self.path))?;
        let header_dictionary = if self.no_header_dictionary {
            None
        } else {
            self.header.dictionary()
        };
        let dictionary = self.dictionary.as_deref().or(header_dictionary);
        let index = match (self.options.index, self.format) {
            (false, _) => None,
            (true, VcfFormat::Bcf) => match self.bcf.and_then(|state| state.index) {
                Some(builder) => Some(tribble::write_built(
                    builder,
                    self.file.writing(),
                    &self.path,
                    &index_path(&self.path),
                )?),
                None => None,
            },
            (true, VcfFormat::Bgzf) => Some(write_tabix(
                self.file.writing(),
                &self.path,
                dictionary,
                &index_path(&self.path),
            )?),
            (true, VcfFormat::Plain) => Some(tribble::write_index(
                self.file.writing(),
                &self.path,
                dictionary,
                &index_path(&self.path),
            )?),
        };
        let md5 = if self.options.md5 {
            Some(crate::bam_writer::write_md5(
                self.file.writing(),
                &md5_path(&self.path),
            )?)
        } else {
            None
        };
        // The companions first and the VCF last, as one set: a failed
        // rename leaves none of them and puts back each file it replaced.
        let mut staged: Vec<AtomicFile> = index.into_iter().chain(md5).collect();
        let mut written = vec![self.path.clone()];
        written.extend(staged.iter().map(|file| file.path().to_path_buf()));
        staged.push(self.file);
        Ok(Staged {
            written,
            files: staged,
        })
    }
}

/// The `.tbi` of the block-compressed VCF at `vcf` (renamed to `shown`
/// later), into a file to be renamed to `target`. Each record line is read
/// back for `CHROM`, `POS` and its end ([`tabix::record_span`]); the writer
/// checked the rest.
fn write_tabix(
    vcf: &Path,
    shown: &Path,
    dictionary: Option<&crate::vcf::Dictionary>,
    target: &Path,
) -> Result<AtomicFile> {
    let read = |source| Error::Input {
        path: shown.to_path_buf(),
        source,
    };
    let failed = |message: String| Error::Metric(format!("{}: {message}", shown.display()));
    let mut reader = bgzf::io::Reader::new(io::BufReader::new(File::open(vcf).map_err(read)?));
    let mut builder = tabix::TabixBuilder::new(dictionary);
    let mut line = Vec::new();
    let mut end = 0u64;
    loop {
        if reader.fill_buf().map_err(read)?.is_empty() {
            break;
        }
        let start = u64::from(reader.virtual_position());
        line.clear();
        reader.read_until(b'\n', &mut line).map_err(read)?;
        end = u64::from(reader.virtual_position());
        if line.first() == Some(&b'#') {
            continue;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        let (contig, first, last) = tabix::record_span(&line).map_err(failed)?;
        builder.add(contig, first, last, start).map_err(failed)?;
    }
    let bytes = builder.finish(end).map_err(failed)?;
    let file = AtomicFile::new(target);
    let written = |source| Error::Output {
        path: target.to_path_buf(),
        source,
    };
    let out = BufWriter::new(file.create().map_err(written)?);
    tabix::write_compressed(out, &bytes).map_err(written)?;
    Ok(file)
}
