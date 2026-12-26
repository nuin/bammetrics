//! The sinks of a chain: the tap adapter over a [`Collector`] and the
//! `write` step.

use std::io::{self, Read};
use std::path::{Path, PathBuf};

use noodles::{bam, sam};

use super::{Frame, Products, Sink};
use crate::bam_raw::RawRecord;
use crate::bam_writer::{self, BamWriter, Companions};
use crate::cleanup::AtomicFile;
use crate::cram_writer::{self, CramOptions, CramWriter};
use crate::error::{Error, Result};
use crate::mark_duplicates::{self, SortOrder};
use crate::metric::ToolOutput;
use crate::pass::Collector;
use crate::sam_text::{self, SamWriter};
use crate::split_sam::{commit_all, prepared};

/// A collector that takes its first `left` records and ignores the rest:
/// a tap's `STOP_AFTER` on a read shared with other taps.
pub(super) struct Limited {
    pub(super) inner: Box<dyn Collector>,
    pub(super) left: u64,
}

impl Collector for Limited {
    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        if self.left == 0 {
            return Ok(());
        }
        self.left -= 1;
        self.inner.accept(record)
    }

    fn finish(self: Box<Self>) -> Result<ToolOutput> {
        self.inner.finish()
    }
}

/// `block_size` and then the bytes of one record, the form
/// `bam::io::Reader::read_record` reads.
struct Framed<'a> {
    size: [u8; 4],
    body: &'a [u8],
    at: usize,
}

impl Read for Framed<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let (from, offset) = if self.at < 4 {
            (self.size.as_slice(), self.at)
        } else {
            (self.body, self.at - 4)
        };
        let n = buf.len().min(from.len() - offset);
        buf[..n].copy_from_slice(&from[offset..offset + n]);
        self.at += n;
        Ok(n)
    }
}

/// Fill `record` from the bytes of `raw`.
pub(crate) fn fill(record: &mut bam::Record, raw: &RawRecord) -> io::Result<()> {
    let body = raw.as_bytes();
    let size = u32::try_from(body.len())
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?
        .to_le_bytes();
    let mut reader = bam::io::Reader::from(Framed { size, body, at: 0 });
    reader.read_record(record).map(|_| ())
}

/// The tap adapter: an existing [`Collector`] as a [`Sink`]. Each raw
/// record is copied into one reused `bam::Record` and accepted, so the
/// collector sees what it sees when it reads a BAM holding these records.
pub struct CollectorSink {
    collector: Box<dyn Collector>,
    record: bam::Record,
    /// Records still to take under `STOP_AFTER`; `None` takes all.
    left: Option<u64>,
}

impl CollectorSink {
    /// `stop_after` 0 takes every record.
    pub fn new(collector: Box<dyn Collector>, stop_after: u64) -> Self {
        Self {
            collector,
            record: bam::Record::default(),
            left: (stop_after > 0).then_some(stop_after),
        }
    }
}

// A collector is built on the chain's thread and moved to the tap's thread
// once, before its first record, as `pass` moves it to its worker.
impl Sink for CollectorSink {
    fn accept_batch(&mut self, batch: &[RawRecord]) -> Result<()> {
        for raw in batch {
            if self.left == Some(0) {
                break;
            }
            fill(&mut self.record, raw)?;
            self.collector.accept(&self.record)?;
            if let Some(left) = self.left.as_mut() {
                *left -= 1;
            }
        }
        Ok(())
    }

    fn done(&self) -> bool {
        self.left == Some(0)
    }

    fn finish(self: Box<Self>) -> Result<Products> {
        self.collector.finish().map(Products::metrics)
    }
}

/// The lower-case endings of a name the VCF writer writes as a VCF or a
/// BCF (`vcf_writer::VcfFormat::of`) that say `.vcf` or `.bcf`: the
/// `write` step of an alignment stream refuses them, as `-o` on such a
/// chain does.
const VCF_NAMES: [&str; 6] = [
    ".vcf",
    ".vcf.gz",
    ".vcf.bgz",
    ".vcf.gzip",
    ".vcf.bgzf",
    ".bcf",
];

/// True for a name that asks for FASTQ (`out.fastq`, `r.fq.gz`): the
/// extension `fastq` or `fq`, any case, after one `.gz` is taken off. The
/// `write` step refuses it, and so does the `OUTPUT` of a tool that writes
/// BAM, SAM text or a CRAM ([`fastq_output_refusal`]): a `sam-to-fastq`
/// step or `SamToFastq` writes FASTQ.
pub fn fastq_name(path: &Path) -> bool {
    let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
        return false;
    };
    let name = name.to_ascii_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    name.rsplit_once('.')
        .is_some_and(|(_, extension)| matches!(extension, "fastq" | "fq"))
}

/// The refusal of a FASTQ name as the `OUTPUT` of a tool that writes BAM,
/// SAM text or a CRAM. Picard writes BAM bytes under that name (docs/07).
pub fn fastq_output_refusal(output: &Path) -> Error {
    Error::Usage(format!(
        "OUTPUT={}: this tool writes BAM, SAM or CRAM, and Picard writes BAM bytes under a \
         FASTQ name: name the OUTPUT .bam, then run sam-to-fastq (SamToFastq) on it for FASTQ",
        output.display()
    ))
}

/// The kind of file the `write` step writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WriteFormat {
    Bam,
    /// SAM text, as htsjdk's `SAMFileWriter` writes it
    /// ([`crate::sam_text`]): the header with `VN:1.6`.
    Sam,
    /// A CRAM against the reference ([`crate::cram_writer`]).
    Cram,
}

impl WriteFormat {
    /// `bam`, `sam` or `cram`, the values of `--output-format`.
    pub fn parse(text: &str) -> Option<Self> {
        match text {
            "bam" => Some(Self::Bam),
            "sam" => Some(Self::Sam),
            "cram" => Some(Self::Cram),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Bam => "bam",
            Self::Sam => "sam",
            Self::Cram => "cram",
        }
    }

    /// The format a path asks for by its name: SAM for a name ending in
    /// `.sam`, CRAM for one ending in `.cram`, both lower case, else BAM,
    /// as htsjdk's `SAMFileWriterFactory` tells them (`out.SAM` and
    /// `out.CRAM` are BAMs).
    pub fn of(path: &Path) -> Self {
        use std::os::unix::ffi::OsStrExt;
        let ends = |suffix: &[u8]| {
            path.file_name()
                .is_some_and(|name| name.as_bytes().ends_with(suffix))
        };
        if ends(b".sam") {
            Self::Sam
        } else if ends(b".cram") {
            Self::Cram
        } else {
            Self::Bam
        }
    }
}

/// The file the `write` step writes.
#[derive(Clone, Debug)]
pub struct WriteOptions {
    /// The file. Written under a temporary name and renamed when complete.
    pub path: PathBuf,
    /// BAM, SAM text or CRAM.
    pub format: WriteFormat,
    /// The FASTA a CRAM is written against: the chain's `-R`.
    pub reference: Option<PathBuf>,
    /// BGZF level of a BAM and gzip level of a CRAM's blocks, 0 to 9.
    /// Picard's default is 5.
    pub compression_level: u8,
    /// A `.bai` beside a coordinate-sorted BAM.
    pub create_index: bool,
    /// `<path>.md5`.
    pub create_md5: bool,
}

impl WriteOptions {
    pub fn new(path: &Path) -> Self {
        Self {
            path: path.to_path_buf(),
            format: WriteFormat::of(path),
            reference: None,
            compression_level: 5,
            create_index: false,
            create_md5: false,
        }
    }

    /// A usage error for a name the step cannot write: the file is a BAM,
    /// SAM text or a CRAM, and a FASTQ name is refused with the
    /// `sam-to-fastq` step that writes FASTQ. A `.bai` beside SAM text or a
    /// CRAM is refused too. The caller of a chain asks before the first read; the step
    /// asks again when it is built.
    pub fn check(&self) -> Result<()> {
        if fastq_name(&self.path) {
            return Err(Error::Usage(format!(
                "{}: the write step writes BAM, SAM or CRAM, and a sam-to-fastq step writes \
                 FASTQ: + sam-to-fastq -o r_1.fastq --second-end-fastq r_2.fastq",
                self.path.display()
            )));
        }
        let name = self.path.to_string_lossy().to_ascii_lowercase();
        if VCF_NAMES.iter().any(|extension| name.ends_with(extension)) {
            return Err(Error::Usage(format!(
                "{} names a VCF, and this chain's source is no VCF: its stream holds alignments",
                self.path.display()
            )));
        }
        if name.ends_with(".sam.gz") {
            return Err(Error::Usage(format!(
                "{}: SAM text is written uncompressed: name the file .sam, or .bam for a BAM",
                self.path.display()
            )));
        }
        if self.format == WriteFormat::Sam && self.create_index {
            return Err(Error::Usage(format!(
                "{}: an index needs a BAM: SAM text has none",
                self.path.display()
            )));
        }
        if self.format == WriteFormat::Cram && self.create_index {
            return Err(cram_writer::index_refusal(&self.path.to_string_lossy()));
        }
        Ok(())
    }

    /// Every file the step may write: the BAM or SAM, then the `.bai` and
    /// the `.md5` when asked for.
    pub fn files(&self) -> Vec<PathBuf> {
        let mut files = vec![self.path.clone()];
        if self.create_index {
            files.push(bam_writer::index_path(&self.path));
        }
        if self.create_md5 {
            files.push(bam_writer::md5_path(&self.path));
        }
        files
    }
}

/// The `write` step: a BAM of the records at its position.
struct WriteSink {
    /// `None` once prepared.
    writer: Option<BamWriter>,
    header: sam::Header,
    companions: Companions,
    /// The files under their temporary names, once prepared.
    staged: Vec<AtomicFile>,
}

pub(super) fn write_sink(
    options: &WriteOptions,
    threads: usize,
    frame: &Frame,
) -> Result<Box<dyn Sink>> {
    options.check()?;
    let path = &options.path;
    if let Some(read) = frame
        .reads
        .iter()
        .find(|read| mark_duplicates::same_file(read, path))
    {
        return Err(Error::Usage(format!(
            "{}: it is the input {}; writing it would destroy it",
            path.display(),
            read.display()
        )));
    }
    if options.format == WriteFormat::Sam {
        let text = sam_text::header_text(&frame.header, false);
        return Ok(Box::new(SamSink {
            writer: Some(SamWriter::create(path, &frame.header, &text)?),
            md5: options.create_md5,
            staged: Vec::new(),
        }));
    }
    if options.format == WriteFormat::Cram {
        let cram = CramOptions {
            compression_level: options.compression_level,
            threads,
        };
        return Ok(Box::new(CramSink {
            writer: Some(CramWriter::create(
                path,
                options.reference.as_deref(),
                &frame.header,
                &cram,
            )?),
            md5: options.create_md5,
            staged: Vec::new(),
        }));
    }
    Ok(Box::new(WriteSink {
        writer: Some(BamWriter::create(
            path,
            options.compression_level,
            threads,
            &frame.header,
        )?),
        header: frame.header.clone(),
        staged: Vec::new(),
        companions: Companions {
            index: options.create_index,
            md5: options.create_md5,
        },
    }))
}

/// The `write` step for SAM text: one line per record at its position,
/// under the header htsjdk's `SAMFileWriter` writes.
struct SamSink {
    /// `None` once prepared.
    writer: Option<SamWriter>,
    md5: bool,
    staged: Vec<AtomicFile>,
}

impl Sink for SamSink {
    fn accept_batch(&mut self, batch: &[RawRecord]) -> Result<()> {
        let writer = self.writer.as_mut().ok_or_else(prepared)?;
        batch.iter().try_for_each(|record| writer.write(record))
    }

    fn prepare(&mut self) -> Result<()> {
        let Some(writer) = self.writer.take() else {
            return Ok(());
        };
        let output = writer.close()?;
        let target = output.path().to_path_buf();
        let md5 = self
            .md5
            .then(|| bam_writer::write_md5(output.writing(), &bam_writer::md5_path(&target)))
            .transpose()?;
        self.staged = std::iter::once(output).chain(md5).collect();
        Ok(())
    }

    fn finish(mut self: Box<Self>) -> Result<Products> {
        self.prepare()?;
        Ok(Products {
            files: commit_all(std::mem::take(&mut self.staged))?,
            ..Products::default()
        })
    }
}

/// The `write` step for a CRAM: the records at its position against the
/// chain's reference.
struct CramSink {
    /// `None` once prepared.
    writer: Option<CramWriter>,
    md5: bool,
    staged: Vec<AtomicFile>,
}

impl Sink for CramSink {
    fn accept_batch(&mut self, batch: &[RawRecord]) -> Result<()> {
        let writer = self.writer.as_mut().ok_or_else(prepared)?;
        batch.iter().try_for_each(|record| writer.write(record))
    }

    fn prepare(&mut self) -> Result<()> {
        if let Some(writer) = self.writer.take() {
            self.staged = cram_writer::stage(writer, self.md5)?;
        }
        Ok(())
    }

    fn finish(mut self: Box<Self>) -> Result<Products> {
        self.prepare()?;
        Ok(Products {
            files: commit_all(std::mem::take(&mut self.staged))?,
            ..Products::default()
        })
    }
}

impl Sink for WriteSink {
    fn accept_batch(&mut self, batch: &[RawRecord]) -> Result<()> {
        let writer = self.writer.as_mut().ok_or_else(prepared)?;
        batch.iter().try_for_each(|record| writer.write(record))
    }

    fn prepare(&mut self) -> Result<()> {
        if let Some(writer) = self.writer.take() {
            self.staged = bam_writer::stage(writer, &self.header, self.companions)?;
        }
        Ok(())
    }

    fn finish(mut self: Box<Self>) -> Result<Products> {
        self.prepare()?;
        let files = commit_all(std::mem::take(&mut self.staged))?;
        let order = SortOrder::of(&self.header);
        let mut notes = Vec::new();
        if self.companions.index && order != SortOrder::Coordinate {
            notes.push(format!(
                "CREATE_INDEX: no index written, the sort order is {} and a .bai needs coordinate",
                order.name()
            ));
        }
        Ok(Products {
            files,
            notes,
            ..Products::default()
        })
    }
}
