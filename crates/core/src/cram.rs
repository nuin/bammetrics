//! CRAM input (docs/04 section 5.9: BAM, SAM and CRAM with reference).
//!
//! A file whose first four bytes are `CRAM` is read as CRAM whatever its
//! name; every other file goes to the BAM reader. The records of a CRAM
//! reach the tools as `bam::Record`s: each container is decoded with the
//! `REFERENCE_SEQUENCE` FASTA on a worker thread and its records are
//! encoded as BAM records into one buffer. The buffers come back in file
//! order, so a tool sees the records of a CRAM in the order the BAM of the
//! same data gives them, and the `Accumulator` and `Collector` traits stay
//! as they are.
//!
//! Reference bases are read as htsjdk's `ReferenceSource` hands them to the
//! CRAM decoder: whole contigs, upper case. A container is decoded only
//! with the contig it names, and a contig is dropped once no container in
//! flight uses it, so at most two contigs are held at a time (a container
//! over several contigs holds every contig it touched). Errors come where
//! htsjdk raises them: a CRAM read without a reference fails at the first
//! slice that needs reference bases, and a slice whose reference MD5 does
//! not match the bases fails there.

use std::fs::File;
use std::io::{self, Chain, Cursor, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::panic::{self, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread;

use noodles::core::Region;
use noodles::cram::io::reader::Container;
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, cram, fasta, sam};

use crate::error::{Error, Result};
use crate::pass;

/// The CRAM file definition starts with these bytes.
pub const MAGIC: [u8; 4] = *b"CRAM";

/// What a file holds, told from its first bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Bam,
    Cram,
    /// SAM text.
    Sam,
    /// SAM text in gzip members (`bgzip` or `gzip`).
    GzipSam,
}

/// A reader whose first bytes were looked at and are put back in front.
pub(crate) struct Sniffed<R> {
    pub(crate) kind: Kind,
    pub(crate) reader: Chain<Cursor<Vec<u8>>, R>,
}

/// The magic and the major and minor version of the file definition.
const DEFINITION_HEAD: usize = MAGIC.len() + 2;

/// The bytes looked at to tell a BAM from compressed SAM text, and SAM
/// text from anything else: one BGZF block at most.
const SNIFF_HEAD: usize = 1 << 16;

/// The magic of a BAM: the first bytes its first BGZF block inflates to.
const BAM_MAGIC: [u8; 4] = *b"BAM\x01";

/// Tabs in a SAM record line: 11 mandatory fields.
const SAM_TABS: usize = 10;

/// True when `text` starts as SAM text does: a header line (`@`), or a
/// first line with the tabs of a record and no NUL. A first line longer
/// than `text` is judged on the part at hand.
fn looks_like_sam(text: &[u8]) -> bool {
    if text.first() == Some(&b'@') {
        return true;
    }
    let line = text
        .split(|&b| b == b'\n' || b == b'\r')
        .next()
        .unwrap_or_default();
    line.iter().filter(|&&b| b == b'\t').count() >= SAM_TABS && !line.contains(&0)
}

/// Read the first bytes of `inner` (fewer for a shorter file) and tell
/// what it holds, as htsjdk's `SamReaderFactory` does: a CRAM by its
/// magic, a BAM by the magic its first gzip member inflates to, any other
/// gzip file as compressed SAM text. htsjdk reads every other file as SAM
/// text; here it must also start as SAM text does ([`looks_like_sam`]), so
/// a file of another kind is named as such. Nothing is lost: the bytes
/// read come first again. A CRAM of a version other than 3.0 or 3.1 is an
/// error, as htsjdk raises for 4.x; htsjdk reads 2.1, which noodles does
/// not.
pub(crate) fn sniff<R: Read>(mut inner: R) -> io::Result<Sniffed<R>> {
    let mut head = Vec::with_capacity(DEFINITION_HEAD);
    (&mut inner)
        .take(DEFINITION_HEAD as u64)
        .read_to_end(&mut head)?;
    let cram = head.starts_with(&MAGIC);
    if cram
        && let Some(&[major, minor]) = head.get(MAGIC.len()..)
        && !matches!((major, minor), (3, 0 | 1))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("CRAM {major}.{minor} is not supported (3.0 and 3.1 are)"),
        ));
    }
    if !cram && head.len() == DEFINITION_HEAD {
        (&mut inner)
            .take((SNIFF_HEAD - DEFINITION_HEAD) as u64)
            .read_to_end(&mut head)?;
    }
    let kind = if cram {
        Kind::Cram
    } else if head.starts_with(&GZIP_MAGIC) {
        let mut inflated = crate::gzip::GzipReader::new(head.as_slice());
        let mut start = Vec::new();
        // An error here (a cut or damaged member) leaves what was
        // inflated before it; the reader of the kind chosen reports it.
        let _ = (&mut inflated)
            .take(BAM_MAGIC.len() as u64)
            .read_to_end(&mut start);
        if start == BAM_MAGIC {
            Kind::Bam
        } else {
            let _ = inflated.take(SNIFF_HEAD as u64).read_to_end(&mut start);
            if looks_like_sam(&start) {
                Kind::GzipSam
            } else {
                Kind::Bam
            }
        }
    } else if looks_like_sam(&head) {
        Kind::Sam
    } else {
        let cut_cram = MAGIC.starts_with(&head[..head.len().min(MAGIC.len())]);
        if !cut_cram && head.len() >= 2 {
            return Err(not_bam_or_cram());
        }
        Kind::Bam
    };
    Ok(Sniffed {
        kind,
        reader: Cursor::new(head).chain(inner),
    })
}

/// A BGZF file, as every BAM, starts with the gzip magic.
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// The error for a file that is not BAM, CRAM or SAM text.
fn not_bam_or_cram() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "not a BAM or CRAM file (and not SAM text: the first line is no header line and has \
         fewer than 11 tab-separated fields)",
    )
}

/// The SAM header of a CRAM, read from the start of the file as htsjdk's
/// `CramIO.readSAMFileHeader` reads it: the text decoded as UTF-8, each
/// character held as the low byte of its UTF-16 code unit
/// ([`crate::java::decode_utf8`]), the one-byte-per-character form a BAM
/// or SAM header is held in. `café` stored as UTF-8 is held as `caf\xE9`,
/// which a SAM or BAM writer writes back as htsjdk's does. Lines and fields
/// are those of the decoded text: a character above U+00FF whose low byte
/// is a line end, a tab or a NUL is held as `?`. The text is read
/// whole, at most [`crate::doctor::input::MAX_HEADER_BYTES`] bytes.
pub(crate) fn read_header<R: Read>(reader: &mut cram::io::Reader<R>) -> io::Result<sam::Header> {
    read_header_decoded(reader).map(|(held, _)| held)
}

/// [`read_header`], and the header with its values as the UTF-8 of the
/// characters htsjdk holds when the text is not ASCII, for a tool that
/// compares header values as htsjdk's strings (`CompareSAMs`): two
/// characters that share their low byte stay apart there.
pub(crate) fn read_header_decoded<R: Read>(
    reader: &mut cram::io::Reader<R>,
) -> io::Result<(sam::Header, Option<sam::Header>)> {
    let mut text = read_header_text(reader)?;
    let mut decoded = None;
    if !text.is_ascii() {
        let utf8 = crate::java::decode_utf8(&text).into_owned();
        // htsjdk splits the decoded text into lines and fields, so a
        // character whose low byte is a line end, a tab or a NUL (U+010A,
        // U+0109, U+0100) stays inside its field; `held_bytes` holds `?`
        // for it, never a byte that would end the field or the line.
        text = crate::sam_text::held_bytes(utf8.as_bytes());
        // Only `CompareSAMs` reads it; a line noodles refuses here leaves
        // that tool the held header, and no other tool fails on it.
        decoded = parse_header_lines(utf8.as_bytes()).ok();
    }
    Ok((parse_header_lines(&text)?, decoded))
}

/// The bytes of the SAM header text of a CRAM, read from the start of the
/// file definition through the header container, as stored: what
/// [`read_header`] parses, for a caller that decodes the text itself
/// (`ValidateSamFile`, as htsjdk's codec). At most
/// [`crate::doctor::input::MAX_HEADER_BYTES`]; the reader is left at the
/// first data container.
pub(crate) fn read_header_text<R: Read>(reader: &mut cram::io::Reader<R>) -> io::Result<Vec<u8>> {
    let cap = crate::doctor::input::MAX_HEADER_BYTES;
    let mut definition = reader.header_reader();
    definition.read_magic_number()?;
    definition.read_format_version()?;
    definition.read_file_id()?;
    let mut container = definition.container_reader()?;
    let mut text = Vec::new();
    {
        let mut raw = container.raw_sam_header_reader()?;
        (&mut raw).take(cap as u64 + 1).read_to_end(&mut text)?;
        if text.len() > cap {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("the CRAM header text is over the {cap}-byte cap"),
            ));
        }
        raw.discard_to_end()?;
    }
    container.discard_to_end()?;
    Ok(text)
}

/// The header of `text`, cut into lines as noodles' `read_sam_header` cuts
/// them: at each line feed, with a carriage return before it dropped.
fn parse_header_lines(text: &[u8]) -> io::Result<sam::Header> {
    let mut parser = sam::header::Parser::default();
    let mut rest: &[u8] = text;
    while !rest.is_empty() {
        let end = rest.iter().position(|&b| b == b'\n');
        let (mut line, after) = match end {
            Some(i) => (&rest[..i], &rest[i + 1..]),
            None => (rest, &[][..]),
        };
        if end.is_some() {
            line = line.strip_suffix(b"\r").unwrap_or(line);
        }
        rest = after;
        parser
            .parse_partial(line)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    }
    Ok(parser.finish())
}

/// The error of a BAM header read: noodles' `invalid BAM header` (a BGZF
/// file without the BAM magic that holds no SAM text either) named as
/// [`not_bam_or_cram`] names it; any other failure (an empty file, a file
/// cut inside its header) named in place of `failed to fill whole buffer`.
pub(crate) fn bam_header_error(e: io::Error) -> io::Error {
    if e.kind() == io::ErrorKind::InvalidData && e.to_string() == "invalid BAM header" {
        return not_bam_or_cram();
    }
    io::Error::new(
        e.kind(),
        format!("not a BAM or CRAM file (the header could not be read: {e})"),
    )
}

/// Whether the first bytes of `path` can be read ahead of the pass: a
/// regular file outside `/dev`, told by `stat` without opening it. Opening
/// a named pipe takes its read end, and opening `/dev/stdin` redirected
/// from a file shares its offset (macOS), so either loses the bytes read.
/// `None` when there is no such file.
fn sniffable(path: &Path) -> Option<bool> {
    let regular = std::fs::metadata(path).ok()?.is_file();
    let device = path.canonicalize().is_ok_and(|p| p.starts_with("/dev"));
    Some(regular && !device)
}

/// What the regular file at `path` holds; `None` for a pipe, a device, a
/// missing file or one of no known kind.
fn kind_of(path: &Path) -> Option<Kind> {
    (sniffable(path) == Some(true))
        .then(|| File::open(path).ok())
        .flatten()
        .and_then(|file| sniff(file).ok())
        .map(|sniffed| sniffed.kind)
}

/// True when `path` is a regular file holding a BAM, a CRAM or SAM text.
pub fn holds_alignments(path: &Path) -> bool {
    kind_of(path).is_some()
}

/// True when `path` is a regular file that starts with the gzip magic and
/// fails to inflate before its first `SNIFF_HEAD` bytes, with no BAM magic
/// at the start of what did inflate: cut or damaged gzip or BGZF data. A
/// cut `.vcf.gz` is such a file; [`sniff`] calls it a BAM, whose reader
/// then reports the cut.
pub fn cut_gzip(path: &Path) -> bool {
    if sniffable(path) != Some(true) {
        return false;
    }
    let Ok(mut file) = File::open(path) else {
        return false;
    };
    let mut magic = Vec::with_capacity(GZIP_MAGIC.len());
    let read = (&mut file)
        .take(GZIP_MAGIC.len() as u64)
        .read_to_end(&mut magic);
    if read.is_err() || magic != GZIP_MAGIC {
        return false;
    }
    let source = Cursor::new(magic).chain(file);
    let mut inflated = Vec::new();
    let result = crate::gzip::GzipReader::new(io::BufReader::new(source))
        .take(SNIFF_HEAD as u64)
        .read_to_end(&mut inflated);
    result.is_err() && !inflated.starts_with(&BAM_MAGIC)
}

/// True when `path` is a regular file that starts with the CRAM magic.
pub fn is_cram(path: &Path) -> bool {
    kind_of(path) == Some(Kind::Cram)
}

/// True when `path` is a regular file holding SAM text, plain or in gzip
/// members.
pub fn is_sam(path: &Path) -> bool {
    matches!(kind_of(path), Some(Kind::Sam | Kind::GzipSam))
}

/// True for SAM text, a pipe, a device, and `-` when no file has that name:
/// only a regular file that holds no SAM text is known to hold none before
/// the pass reads it.
pub fn may_be_sam(path: &Path) -> bool {
    match sniffable(path) {
        None => path == Path::new("-"),
        Some(false) => true,
        Some(true) => is_sam(path),
    }
}

/// True for a pipe, a device, a CRAM, and `-` when no file has that name
/// (the verbs read it from standard input): only a regular file that is no
/// CRAM, or a missing one, is known to hold none before the pass reads it.
pub fn may_be_cram(path: &Path) -> bool {
    match sniffable(path) {
        None => path == Path::new("-"),
        Some(false) => true,
        Some(true) => is_cram(path),
    }
}

/// A read error of the CRAM at hand, with a cut file named as such.
/// `inside` tells whether the cut came inside a container or at a
/// container boundary, where only the EOF container is missing.
pub(crate) fn truncated(e: io::Error, inside: bool) -> io::Error {
    if e.kind() != io::ErrorKind::UnexpectedEof {
        return e;
    }
    let message = if inside {
        "truncated CRAM: the file ends inside a container"
    } else {
        "truncated CRAM: the file ends without its EOF container"
    };
    io::Error::new(io::ErrorKind::UnexpectedEof, message)
}

/// A FASTA with its `.fai`. A plain file gives a contig with one
/// `read_exact` and its line ends dropped in place, so a contig costs one
/// buffer of its size; a bgzipped one (`.gz`, `.bgz`) goes through the
/// noodles indexed reader.
enum Fasta {
    Plain {
        file: File,
        index: fasta::fai::Index,
    },
    Compressed(fasta::io::IndexedReader<fasta::io::BufReader<File>>),
}

impl Fasta {
    fn open(path: &Path) -> io::Result<Self> {
        if matches!(
            path.extension().and_then(|e| e.to_str()),
            Some("gz" | "bgz")
        ) {
            return fasta::io::indexed_reader::Builder::default()
                .build_from_path(path)
                .map(Self::Compressed);
        }
        let mut index = path.as_os_str().to_owned();
        index.push(".fai");
        Ok(Self::Plain {
            index: fasta::fai::fs::read(index)?,
            file: File::open(path)?,
        })
    }

    /// The bases of contig `name` as the file has them, `None` when the
    /// index has no such contig.
    fn bases(&mut self, name: &[u8]) -> io::Result<Option<Vec<u8>>> {
        let (file, index) = match self {
            Self::Plain { file, index } => (file, index),
            Self::Compressed(reader) => {
                if !reader.index().as_ref().iter().any(|r| r.name() == name) {
                    return Ok(None);
                }
                let record = reader.query(&Region::new(name, ..))?;
                return Ok(Some(record.sequence().as_ref().to_vec()));
            }
        };
        let Some(record) = index.as_ref().iter().find(|r| r.name() == name) else {
            return Ok(None);
        };
        let length = record.length();
        let full_lines = length.saturating_sub(1) / record.line_base_count();
        // The bytes the `.fai` line says the contig takes, which must lie
        // inside the file before a buffer of that size is made.
        let span = if length == 0 {
            Some(0)
        } else {
            (record.line_width().get())
                .checked_sub(record.line_base_count().get())
                .and_then(|end| full_lines.checked_mul(end))
                .and_then(|ends| ends.checked_add(length))
        };
        let size = file.metadata()?.len();
        let Some(span) = span.filter(|span| {
            record
                .position()
                .checked_add(*span)
                .is_some_and(|end| end <= size)
        }) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "the .fai line of {} reaches past the end of the FASTA ({size} bytes)",
                    String::from_utf8_lossy(name)
                ),
            ));
        };
        let too_long = |e| io::Error::new(io::ErrorKind::InvalidData, e);
        let mut bases = vec![0; usize::try_from(span).map_err(too_long)?];
        file.seek(SeekFrom::Start(record.position()))?;
        file.read_exact(&mut bases)?;
        bases.retain(|b| !matches!(b, b'\n' | b'\r'));
        if bases.len() as u64 != length {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "the .fai line lengths do not match the FASTA",
            ));
        }
        Ok(Some(bases))
    }
}

/// The reference FASTA the decoder reads contigs from, shared by every
/// [`fasta::Repository`] of one read. `None` without `REFERENCE_SEQUENCE`.
#[derive(Clone)]
struct Bases {
    reader: Option<Arc<Mutex<Fasta>>>,
    path: PathBuf,
}

impl Bases {
    fn open(reference: Option<&Path>) -> Result<Self> {
        let Some(path) = reference else {
            return Ok(Self {
                reader: None,
                path: PathBuf::new(),
            });
        };
        let reader = Fasta::open(path).map_err(|e| Error::Reference {
            path: path.to_path_buf(),
            message: format!("cannot open with its .fai index: {e}"),
        })?;
        Ok(Self {
            reader: Some(Arc::new(Mutex::new(reader))),
            path: path.to_path_buf(),
        })
    }

    /// A repository with an empty cache over the same FASTA.
    fn repository(&self) -> fasta::Repository {
        fasta::Repository::new(self.clone())
    }

    /// Contig `name` upper case, as htsjdk's `ReferenceSource` gives it.
    fn contig(&self, name: &[u8]) -> io::Result<fasta::Record> {
        let shown = String::from_utf8_lossy(name);
        let Some(reader) = &self.reader else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "the records on {shown} need reference bases: a CRAM input needs \
                     REFERENCE_SEQUENCE (R)"
                ),
            ));
        };
        let mut reader = reader
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let context = |e: io::Error| {
            io::Error::new(
                e.kind(),
                format!("{}: contig {shown}: {e}", self.path.display()),
            )
        };
        let Some(mut bases) = reader.bases(name).map_err(context)? else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "{}: no contig {shown} in the reference",
                    self.path.display()
                ),
            ));
        };
        bases.make_ascii_uppercase();
        Ok(fasta::Record::new(
            fasta::record::Definition::new(name, None),
            fasta::record::Sequence::from(bases),
        ))
    }
}

impl fasta::repository::Adapter for Bases {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        Some(self.contig(name))
    }
}

/// One container's records as a BAM record stream (each record with its
/// `block_size`), or the error that stopped it.
type Decoded = io::Result<Vec<u8>>;

/// The decoded records of every container in file order: what a
/// `bam::io::Reader` reads after the header.
pub(crate) struct Stream {
    order: Receiver<Receiver<Decoded>>,
    current: Cursor<Vec<u8>>,
}

impl Read for Stream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            let n = self.current.read(buf)?;
            if n > 0 || buf.is_empty() {
                return Ok(n);
            }
            let Ok(next) = self.order.recv() else {
                return Ok(0);
            };
            let bytes = next
                .recv()
                .map_err(|_| io::Error::other("a CRAM decoder thread stopped"))??;
            self.current = Cursor::new(bytes);
        }
    }
}

/// A container to decode, the repository holding its contig, and where its
/// records go.
struct Job {
    container: Container,
    repository: fasta::Repository,
    done: SyncSender<Decoded>,
}

/// Read the containers of `reader` (positioned after the header) and hand
/// `consume` their records as a BAM record stream. Containers are decoded
/// on `workers` threads, at most two per worker queued ahead of `consume`.
/// When `consume` returns early (`STOP_AFTER`), reading stops.
pub(crate) fn decode<R, T>(
    reader: cram::io::Reader<Peek<R>>,
    header: &sam::Header,
    reference: Option<&Path>,
    workers: NonZero<usize>,
    consume: impl FnOnce(&mut bam::io::Reader<Stream>) -> Result<T>,
) -> Result<T>
where
    R: Read + Send,
{
    decode_with(reader, header, reference, workers, false, consume)
}

/// [`decode`], each record handed on as htsjdk 5.0.0's decoder hands it to
/// `ValidateSamFile`: a `CG` field kept (noodles' BAM encoder drops it), and
/// a mapped record given the `MD` and `NM` htsjdk's decoder adds
/// (`CRAMCompressionRecord.restoreBasesAndTags`): when
/// the record's slice holds reference bases (the `REFERENCE_SEQUENCE`
/// contig, or the slice's embedded bases) and the record has bases, each tag
/// it lacks is computed against those bases ([`restore_md_nm`]); a `cF` tag
/// is dropped and its bits suppress the tags. A slice with no reference bases
/// (`no_ref`) leaves the record as stored. For `ValidateSamFile`, which
/// checks NM as Picard sees it; every other tool reads [`decode`].
pub(crate) fn decode_restoring<R, T>(
    reader: cram::io::Reader<Peek<R>>,
    header: &sam::Header,
    reference: Option<&Path>,
    workers: NonZero<usize>,
    consume: impl FnOnce(&mut bam::io::Reader<Stream>) -> Result<T>,
) -> Result<T>
where
    R: Read + Send,
{
    decode_with(reader, header, reference, workers, true, consume)
}

fn decode_with<R, T>(
    mut reader: cram::io::Reader<Peek<R>>,
    header: &sam::Header,
    reference: Option<&Path>,
    workers: NonZero<usize>,
    restore: bool,
    consume: impl FnOnce(&mut bam::io::Reader<Stream>) -> Result<T>,
) -> Result<T>
where
    R: Read + Send,
{
    let bases = Bases::open(reference)?;
    let ahead = 2 * workers.get();
    let (order_tx, order) = mpsc::sync_channel::<Receiver<Decoded>>(ahead);
    let (job_tx, jobs) = mpsc::sync_channel::<Job>(ahead);
    let jobs = Mutex::new(jobs);
    // The threads write their notes, and a panic's message, to the sink
    // of the call that reads.
    let notes = crate::log::current();
    thread::scope(|scope| {
        let handed = notes.clone();
        scope.spawn(move || {
            let _notes = crate::log::enter(handed);
            dispatch(&mut reader, header, &bases, &order_tx, &job_tx)
        });
        for _ in 0..workers.get() {
            let handed = notes.clone();
            let jobs = &jobs;
            // Returning on a failed spawn drops `order`, which ends the
            // dispatcher and with it the workers already started.
            thread::Builder::new()
                .stack_size(DECODER_STACK)
                .spawn_scoped(scope, move || {
                    let _notes = crate::log::enter(handed);
                    decode_jobs(jobs, header, restore)
                })
                .map_err(Error::Record)?;
        }
        let mut records = bam::io::Reader::from(Stream {
            order,
            current: Cursor::new(Vec::new()),
        });
        let result = consume(&mut records);
        // Dropping the stream ends the dispatcher at its next send, and with
        // it the job queue, so every thread of the scope returns.
        drop(records);
        result
    })
}

/// A worker: decode queued containers until the queue closes. A panic in
/// the decoder (a reference shorter than a slice) becomes that
/// container's error.
fn decode_jobs(jobs: &Mutex<Receiver<Job>>, header: &sam::Header, restore: bool) {
    loop {
        let job = match jobs.lock() {
            Ok(queue) => queue.recv(),
            Err(_) => return,
        };
        let Ok(job) = job else { return };
        let decoded = panic::catch_unwind(AssertUnwindSafe(|| {
            decode_container(&job.container, header, &job.repository, restore)
        }))
        .unwrap_or_else(|panic| {
            Err(io::Error::other(format!(
                "decoding a CRAM container failed: {}",
                pass::panic_text(panic.as_ref())
            )))
        });
        // The receiver is gone only after `consume` stopped early.
        let _ = job.done.send(decoded);
    }
}

/// The dispatcher: each container read is queued for a worker, its result
/// slot queued for the stream in the same order. A read error ends the
/// stream with that error.
fn dispatch<R: Read>(
    reader: &mut cram::io::Reader<Peek<R>>,
    header: &sam::Header,
    bases: &Bases,
    order: &SyncSender<Receiver<Decoded>>,
    jobs: &SyncSender<Job>,
) {
    let mut contig: Option<(i32, fasta::Repository)> = None;
    let mut several: Option<fasta::Repository> = None;
    loop {
        let mut container = Container::default();
        reader.get_mut().head.clear();
        let read = reader.read_container(&mut container);
        let (done, result) = mpsc::sync_channel(1);
        match read {
            Ok(0) => return,
            Ok(_) => {}
            Err(e) => {
                let inside = !reader.get_ref().head.is_empty();
                let _ = done.send(Err(truncated(e, inside)));
                let _ = order.send(result);
                return;
            }
        }
        if order.send(result).is_err() {
            return;
        }
        let repository = match reader.get_ref().reference_sequence_id() {
            Some(MANY) => several.get_or_insert_with(|| bases.repository()).clone(),
            Some(id) if id >= 0 => match &contig {
                Some((current, repository)) if *current == id => repository.clone(),
                _ => {
                    let repository = bases.repository();
                    preload(&repository, header, id);
                    contig = Some((id, repository.clone()));
                    repository
                }
            },
            // Unmapped records need no bases; the FASTA stays at hand anyway.
            _ => bases.repository(),
        };
        let job = Job {
            container,
            repository,
            done,
        };
        if jobs.send(job).is_err() {
            return;
        }
    }
}

/// Stack of a decoder thread. The CRAM 3.1 codecs recurse deeper than the
/// 2 MiB a spawned thread gets by default.
const DECODER_STACK: usize = 16 << 20;

/// The container header's reference sequence id for several contigs.
const MANY: i32 = -2;

/// The container length (4 bytes) and an ITF8 of at most 5 bytes.
const HEAD: usize = 9;

/// The input, keeping the first bytes read since `head` was cleared: the
/// start of a container header, whose reference sequence id noodles reads
/// but does not expose.
pub(crate) struct Peek<R> {
    inner: R,
    head: Vec<u8>,
}

impl<R> Peek<R> {
    pub(crate) fn new(inner: R) -> Self {
        Self {
            inner,
            head: Vec::with_capacity(HEAD),
        }
    }

    /// The ITF8 after the `i32` length: the contig id, -1 for unmapped
    /// records, -2 for several contigs (CRAM 3.1 sections 2.3 and 7.1).
    fn reference_sequence_id(&self) -> Option<i32> {
        let bytes = self.head.get(4..)?;
        let b = |i: usize| bytes.get(i).copied().map(u32::from);
        let lead = bytes.first()?.leading_ones();
        let first = b(0)?;
        let value = match lead {
            0 => first,
            1 => (first & 0x7f) << 8 | b(1)?,
            2 => (first & 0x3f) << 16 | b(1)? << 8 | b(2)?,
            3 => (first & 0x1f) << 24 | b(1)? << 16 | b(2)? << 8 | b(3)?,
            _ => (first & 0x0f) << 28 | b(1)? << 20 | b(2)? << 12 | b(3)? << 4 | (b(4)? & 0x0f),
        };
        Some(value.cast_signed())
    }
}

impl<R: Read> Read for Peek<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        let wanted = HEAD.saturating_sub(self.head.len()).min(n);
        self.head.extend_from_slice(&buf[..wanted]);
        Ok(n)
    }
}

/// Load contig `id` once, before the workers of its containers ask for it
/// at the same time. A failure is left for the decoder to report when it
/// needs the bases.
fn preload(repository: &fasta::Repository, header: &sam::Header, id: i32) {
    let found = usize::try_from(id)
        .ok()
        .and_then(|i| header.reference_sequences().get_index(i));
    if let Some((name, _)) = found {
        let _ = repository.get(name);
    }
}

/// Every record of `container` encoded as a BAM record with its
/// `block_size`, in slice order.
fn decode_container(
    container: &Container,
    header: &sam::Header,
    repository: &fasta::Repository,
    restore: bool,
) -> io::Result<Vec<u8>> {
    let compression_header = container.compression_header()?;
    let mut writer = bam::io::Writer::from(Vec::new());
    for slice in container.slices() {
        let slice = slice?;
        let (core, external) = slice.decode_blocks()?;
        let mut records = slice
            .records(
                repository.clone(),
                header,
                &compression_header,
                &core,
                &external,
            )
            .map_err(checksum)?;
        for record in &mut records {
            let start = writer.get_ref().len();
            if let Err(error) = writer.write_alignment_record(header, record) {
                // noodles' BAM encoder refuses a read name with a byte
                // outside `!` to `~` or an `@`, a `Z` byte outside ` ` to
                // `~` and an `H` text that is not hex pairs. A BAM and a
                // CRAM hold each, and htsjdk and htslib read them: the
                // record is written with stand-in texts, then given its own.
                let (name, texts) = record.mask_texts();
                if name.is_none() && texts.is_empty() {
                    return Err(error);
                }
                writer.get_mut().truncate(start);
                writer.write_alignment_record(header, record)?;
                crate::bam_raw::restore_texts(
                    &mut writer.get_mut()[start + 4..],
                    name.as_deref(),
                    &texts,
                )?;
            }
            let flags = sam::alignment::Record::flags(record)?;
            if flags.is_unmapped() {
                // CRAM stores no mapping quality for an unmapped record.
                // htsjdk gives it 0; noodles leaves it missing, which BAM
                // writes as 255.
                writer.get_mut()[start + BAM_MAPQ_OFFSET] = 0;
            }
            if !flags.is_segmented() {
                // htsjdk's `CRAMCompressionRecord.toSAMRecord` gives a
                // record without the paired flag no mate reference and
                // no mate start, whatever the CRAM stores; noodles keeps
                // them. The template length stays in both.
                let mate = start + BAM_MATE_OFFSET;
                writer.get_mut()[mate..mate + 8].copy_from_slice(&[0xFF; 8]);
            }
            crate::bam_raw::sign_unsigned_arrays(&mut writer.get_mut()[start + 4..])?;
            if restore {
                // noodles' BAM encoder drops a `CG` field; htsjdk keeps it
                // as an attribute.
                if let Some(cg) = cg_field(&*record)? {
                    let buf = writer.get_mut();
                    buf.extend_from_slice(&cg);
                    let size = u32::try_from(buf.len() - start - 4).map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidData, "a record over 4 GiB")
                    })?;
                    buf[start..start + 4].copy_from_slice(&size.to_le_bytes());
                }
                if !flags.is_unmapped() {
                    restore_md_nm(writer.get_mut(), start, record.reference_bases())?;
                }
            }
        }
    }
    Ok(writer.into_inner())
}

/// The `CG` field of a decoded CRAM record as BAM bytes (tag, type, value),
/// `None` without one.
fn cg_field(record: &dyn sam::alignment::Record) -> io::Result<Option<Vec<u8>>> {
    use sam::alignment::record::data::field::{Tag, Value, value::Array};
    for result in record.data().iter() {
        let (tag, value) = result?;
        if tag != Tag::CIGAR {
            continue;
        }
        let mut out = b"CG".to_vec();
        match value {
            Value::Character(c) => out.extend_from_slice(&[b'A', c]),
            Value::Int8(v) => out.extend_from_slice(&[b'c', v as u8]),
            Value::UInt8(v) => out.extend_from_slice(&[b'C', v]),
            Value::Int16(v) => {
                out.push(b's');
                out.extend_from_slice(&v.to_le_bytes());
            }
            Value::UInt16(v) => {
                out.push(b'S');
                out.extend_from_slice(&v.to_le_bytes());
            }
            Value::Int32(v) => {
                out.push(b'i');
                out.extend_from_slice(&v.to_le_bytes());
            }
            Value::UInt32(v) => {
                out.push(b'I');
                out.extend_from_slice(&v.to_le_bytes());
            }
            Value::Float(v) => {
                out.push(b'f');
                out.extend_from_slice(&v.to_le_bytes());
            }
            Value::String(text) | Value::Hex(text) => {
                out.push(if matches!(value, Value::Hex(_)) {
                    b'H'
                } else {
                    b'Z'
                });
                out.extend_from_slice(text);
                out.push(0);
            }
            Value::Array(array) => {
                fn items<N, const W: usize>(
                    out: &mut Vec<u8>,
                    kind: u8,
                    values: impl Iterator<Item = io::Result<N>>,
                    bytes: fn(N) -> [u8; W],
                ) -> io::Result<()> {
                    let values = values.collect::<io::Result<Vec<N>>>()?;
                    let count = u32::try_from(values.len())
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "a CG array"))?;
                    out.extend_from_slice(&[b'B', kind]);
                    out.extend_from_slice(&count.to_le_bytes());
                    for value in values {
                        out.extend_from_slice(&bytes(value));
                    }
                    Ok(())
                }
                match array {
                    Array::Int8(v) => items(&mut out, b'c', v.iter(), i8::to_le_bytes)?,
                    Array::UInt8(v) => items(&mut out, b'C', v.iter(), u8::to_le_bytes)?,
                    Array::Int16(v) => items(&mut out, b's', v.iter(), i16::to_le_bytes)?,
                    Array::UInt16(v) => items(&mut out, b'S', v.iter(), u16::to_le_bytes)?,
                    Array::Int32(v) => items(&mut out, b'i', v.iter(), i32::to_le_bytes)?,
                    Array::UInt32(v) => items(&mut out, b'I', v.iter(), u32::to_le_bytes)?,
                    Array::Float(v) => items(&mut out, b'f', v.iter(), f32::to_le_bytes)?,
                }
            }
        }
        return Ok(Some(out));
    }
    Ok(None)
}

/// The `cF` tag of htslib's `embed_ref=2`, which htsjdk's decoder reads and drops.
const CF: [u8; 2] = *b"cF";

/// `restoreBasesAndTags` on the mapped BAM record at `start` of `buf` (its
/// `block_size` first): a `cF` tag dropped, its bits kept (1: no `MD`, 2: no
/// `NM`); with `reference` (the bases and the 0-based contig position of the
/// first), `MD` then `NM` appended where the record lacks them
/// (`md_nm::restore_with`). The tags already there keep their bytes; a
/// record that had a `cF` tag gets its tag block written again.
fn restore_md_nm(
    buf: &mut Vec<u8>,
    start: usize,
    reference: Option<(usize, &[u8])>,
) -> io::Result<()> {
    use crate::bam_raw::{RawRecord, TagValue};
    let mut raw = RawRecord::from_bytes(buf[start + 4..].to_vec())?;
    let mut tags = raw.tags()?;
    let cf = tags.get(CF).cloned();
    let suppress = match &cf {
        Some(TagValue::Int(bits)) => (*bits & 3) as u8,
        Some(_) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "the cF tag is not a number",
            ));
        }
        None => 0,
    };
    tags.remove(CF);
    let had = (tags.get(*b"MD").is_some(), tags.get(*b"NM").is_some());
    if let Some((first, bases)) = reference {
        crate::mark_duplicates::md_nm::restore_with(&raw, &mut tags, bases, first, suppress)
            .map_err(|e| io::Error::other(e.to_string()))?;
    }
    if cf.is_some() {
        raw.set_tags(&tags)?;
        buf.truncate(start + 4);
        buf.extend_from_slice(raw.as_bytes());
    } else {
        if let (false, Some(TagValue::String(md))) = (had.0, tags.get(*b"MD")) {
            buf.extend_from_slice(b"MDZ");
            buf.extend_from_slice(md);
            buf.push(0);
        }
        if let (false, Some(TagValue::Int(nm))) = (had.1, tags.get(*b"NM")) {
            let nm = i32::try_from(*nm).map_err(|_| io::Error::other("NM out of range"))?;
            buf.extend_from_slice(b"NMi");
            buf.extend_from_slice(&nm.to_le_bytes());
        }
    }
    let size = u32::try_from(buf.len() - start - 4)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "a record over 4 GiB"))?;
    buf[start..start + 4].copy_from_slice(&size.to_le_bytes());
    Ok(())
}

/// The mapping quality byte of a BAM record, after `block_size`, `refID`,
/// `pos` and `l_read_name`.
const BAM_MAPQ_OFFSET: usize = 13;

/// `next_refID` then `next_pos` of a BAM record (-1 and -1 for none),
/// after `block_size`.
const BAM_MATE_OFFSET: usize = 24;

/// The slice MD5 check in the words of htsjdk's `CRAMException`.
fn checksum(e: io::Error) -> io::Error {
    if e.to_string().contains("checksum mismatch") {
        io::Error::new(
            e.kind(),
            "the MD5 of the reference bases does not match the CRAM slice: the reference is \
             not the one the CRAM was written with",
        )
    } else {
        e
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sniffing_puts_the_bytes_back() {
        for data in [
            &b"CRAM\x03\x00rest"[..],
            b"CRAM\x03\x01",
            b"\x1f\x8b\x08\x04",
            b"CR",
            b"",
        ] {
            let mut sniffed = sniff(data).expect("read");
            assert_eq!(sniffed.kind == Kind::Cram, data.starts_with(&MAGIC));
            let mut all = Vec::new();
            sniffed.reader.read_to_end(&mut all).expect("read");
            assert_eq!(all, data);
        }
    }

    #[test]
    fn sam_text_is_told_by_its_first_line() {
        let record = b"r1\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n";
        let long: Vec<u8> = std::iter::repeat_n(b"@CO\tx\n".as_slice(), 20_000)
            .flatten()
            .copied()
            .collect();
        for (data, kind) in [
            (&b"@HD\tVN:1.6\n"[..], Some(Kind::Sam)),
            (b"@", Some(Kind::Sam)),
            (record, Some(Kind::Sam)),
            (long.as_slice(), Some(Kind::Sam)),
            // Ten fields are no record line, and a NUL is no text.
            (b"r1\t4\t*\t0\t0\t*\t*\t0\t0\t*\n", None),
            (b"r1\t4\t*\t0\t0\t*\t*\t0\t0\t*\t\0\n", None),
            (b"hello world\n", None),
            (b"", Some(Kind::Bam)),
        ] {
            match (sniff(data), kind) {
                (Ok(mut sniffed), Some(kind)) => {
                    assert_eq!(sniffed.kind, kind);
                    let mut all = Vec::new();
                    sniffed.reader.read_to_end(&mut all).expect("read");
                    assert_eq!(all, data);
                }
                (Err(e), None) => assert!(e.to_string().contains("not a BAM or CRAM file")),
                (found, expected) => panic!(
                    "{:?}: expected {expected:?}, found {:?}",
                    String::from_utf8_lossy(&data[..data.len().min(20)]),
                    found.map(|s| s.kind).map_err(|e| e.to_string())
                ),
            }
        }
    }

    #[test]
    fn a_wide_character_never_ends_a_header_line_or_field() {
        use noodles::cram::io::writer::raw;
        // U+010A, U+0109, U+010D and U+0100 have the low bytes of a line
        // feed, a tab, a carriage return and a NUL.
        let text = "@HD\tVN:1.6\tSO:unsorted\n\
                    @SQ\tSN:chr1\tLN:100\n\
                    @RG\tID:rg1\tSM:x\u{109}y\u{10A}@RG\u{109}ID:rg2\n\
                    @CO\ta\u{10A}@SQ\u{109}SN:chr2\u{109}LN:50\u{10D}\u{100}z\u{E9}\n";
        let mut bytes = Vec::new();
        raw::write_file_definition(&mut bytes, &raw::Options::gzip(5)).expect("definition");
        raw::write_header_text(&mut bytes, text.as_bytes()).expect("header");
        raw::write_eof(&mut bytes).expect("eof");
        let mut reader = cram::io::Reader::new(&bytes[..]);
        let header = read_header(&mut reader).expect("header");
        assert_eq!(header.reference_sequences().len(), 1);
        assert_eq!(header.read_groups().len(), 1);
        assert_eq!(header.comments().len(), 1);
        let held = crate::sam_text::header_text(&header, true);
        assert_eq!(
            held.split(|&b| b == b'\n')
                .filter(|l| !l.is_empty())
                .count(),
            text.lines().count()
        );
        let line = b"@RG\tID:rg1\tSM:x?y?@RG?ID:rg2\n";
        assert!(held.windows(line.len()).any(|w| w == line));
        let comment: &[u8] = header.comments()[0].as_ref();
        assert_eq!(comment, b"a?@SQ?SN:chr2?LN:50??z\xE9");
    }

    #[test]
    fn a_file_of_no_known_kind_is_named_as_such() {
        let err = sniff(&b"hello world\n"[..]).err().expect("not BAM");
        assert!(err.to_string().contains("and not SAM text"), "{err}");
        let header = io::Error::new(io::ErrorKind::InvalidData, "invalid BAM header");
        assert!(
            bam_header_error(header)
                .to_string()
                .contains("not a BAM or CRAM")
        );
    }

    #[test]
    fn only_cram_3_0_and_3_1_are_read() {
        for (data, version) in [
            (&b"CRAM\x02\x01"[..], "2.1"),
            (b"CRAM\x04\x00", "4.0"),
            (b"CRAM\x03\x02", "3.2"),
        ] {
            let err = sniff(data).err().expect("unsupported");
            assert!(
                err.to_string()
                    .contains(&format!("CRAM {version} is not supported")),
                "{err}"
            );
        }
    }

    #[test]
    fn a_cut_file_is_named_truncated() {
        let eof = || io::Error::from(io::ErrorKind::UnexpectedEof);
        assert!(
            truncated(eof(), true)
                .to_string()
                .contains("inside a container")
        );
        assert!(
            truncated(eof(), false)
                .to_string()
                .contains("without its EOF container")
        );
        assert_eq!(truncated(io::Error::other("x"), true).to_string(), "x");
    }

    #[cfg(unix)]
    #[test]
    fn a_named_pipe_is_not_opened() {
        let dir = std::env::temp_dir().join(format!("bammetrics-fifo-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("dir");
        let fifo = dir.join("in.bam");
        let made = std::process::Command::new("mkfifo")
            .arg(&fifo)
            .status()
            .expect("mkfifo");
        assert!(made.success());
        // Opening a pipe without a writer blocks: a test that opens it
        // never sends.
        let (tx, rx) = mpsc::channel();
        let path = fifo.clone();
        thread::spawn(move || {
            let _ = tx.send((is_cram(&path), may_be_cram(&path)));
        });
        let answer = rx.recv_timeout(std::time::Duration::from_secs(5));
        std::fs::remove_file(&fifo).expect("remove the pipe");
        std::fs::remove_dir(&dir).expect("remove the directory");
        assert_eq!(answer, Ok((false, true)));
    }

    #[test]
    fn the_container_contig_id_is_the_itf8_after_the_length() {
        let id = |itf8: &[u8]| {
            let mut peek = Peek::new(io::empty());
            peek.head = [&[9, 0, 0, 0][..], itf8, &[0; 5]].concat();
            peek.head.truncate(HEAD);
            peek.reference_sequence_id()
        };
        assert_eq!(id(&[0]), Some(0));
        assert_eq!(id(&[0x7f]), Some(127));
        assert_eq!(id(&[0x80, 200]), Some(200));
        assert_eq!(id(&[0xc1, 0x02, 0x03]), Some(0x01_0203));
        assert_eq!(id(&[0xff, 0xff, 0xff, 0xff, 0x0f]), Some(-1));
        assert_eq!(id(&[0xff, 0xff, 0xff, 0xff, 0x0e]), Some(MANY));
        assert_eq!(Peek::new(io::empty()).reference_sequence_id(), None);
    }

    #[test]
    fn a_missing_reference_fails_when_bases_are_needed() {
        let bases = Bases::open(None).expect("no reference opens");
        let err = bases.contig(b"chr1").expect_err("no reference");
        assert!(err.to_string().contains("REFERENCE_SEQUENCE (R)"), "{err}");
    }

    #[test]
    fn contigs_come_upper_case_and_unknown_names_fail() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/ref_100k.fa");
        let bases = Bases::open(Some(&path)).expect("opens");
        let chr1 = bases.contig(b"chr1").expect("chr1");
        assert_eq!(chr1.sequence().len(), 100_000);
        assert!(!chr1.sequence().as_ref().iter().any(u8::is_ascii_lowercase));
        let err = bases.contig(b"chrZ").expect_err("no chrZ");
        assert!(err.to_string().contains("no contig chrZ"), "{err}");
    }

    /// A `.fai` length past the end of the FASTA fails before a buffer of
    /// that length is made: 2^60 bases would abort the allocation.
    #[test]
    fn a_fai_longer_than_the_fasta_fails_before_it_allocates() {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-cram-fai-{}-{:016x}",
            std::process::id(),
            crate::cleanup::nonce(0)
        ));
        std::fs::create_dir(&dir).expect("dir");
        let fasta = dir.join("ref.fa");
        std::fs::write(&fasta, b">c1\nACGT\n").expect("fasta");
        for (length, width) in [(1u64 << 60, 5u64), (u64::MAX, u64::MAX)] {
            std::fs::write(
                dir.join("ref.fa.fai"),
                format!("c1\t{length}\t4\t4\t{width}\n"),
            )
            .expect("fai");
            let bases = Bases::open(Some(&fasta)).expect("opens");
            let err = bases.contig(b"c1").expect_err("too long");
            assert!(err.to_string().contains(".fai"), "{err}");
        }
        std::fs::remove_dir_all(dir).expect("clean");
    }
}
