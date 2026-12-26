//! The reader loop every metric shares. A BAM is read once; BGZF blocks are
//! inflated on worker threads (`noodles` `MultithreadedReader`), and records
//! are decoded and handed to an [`Accumulator`] on the calling thread, in
//! file order. Results therefore do not depend on the worker count. A CRAM
//! (told by its magic bytes) is decoded by [`crate::cram`] into the same
//! record stream, its containers on worker threads. SAM text, plain or in
//! gzip members, is parsed by [`crate::sam_text`] into the same stream, one
//! record at a time on the reading thread.
//!
//! Several tools can share one read ([`run_many`]): each one is a boxed
//! [`Collector`] fed from batches on a thread of its own, the way Picard's
//! `SinglePassSamProgram.makeItSo` hands every record to every program of
//! `CollectMultipleMetrics`. [`run_isolated`] is the same read for `qc`:
//! a collector that fails or panics fails alone, and the others finish.

use std::any::Any;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::num::NonZero;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{self, SyncSender};
use std::thread::{self, JoinHandle};

use noodles::sam::header::record::value::map::header::tag::SORT_ORDER;
use noodles::{bam, bgzf, sam};

use crate::bam_raw::BoundedRecords;
use crate::cancel;
use crate::cram::{self, Kind};
use crate::error::{Error, Result};
use crate::gzip::GzipReader;
use crate::log;
use crate::metric::ToolOutput;
use crate::sam_text::{self, Stringency};

mod block_ends;

pub(crate) use block_ends::{BlockEnds, CutBlockHeader};

/// Cap on the default worker count. BGZF inflation stops being the
/// bottleneck well before this on the corpus benchmark (docs/benchmarks.md).
pub const MAX_DEFAULT_THREADS: usize = 8;

/// The most threads a run may ask for. Each read, each `write` and each
/// CRAM decode starts that many workers at once. A count the system cannot
/// start panics inside `noodles-bgzf` (exit 101), so it is refused here.
pub const MAX_THREADS: usize = 256;

/// `threads` when a run may ask for it, else what is wrong with it, for a
/// usage error that names the value in front (`--threads 300 is ...`).
/// Every place that parses a thread count (the verbs, `chain`, a plan file,
/// `qc`, `collect`, `threads=` on the Picard face, Python) asks here.
pub fn check_threads(threads: usize) -> std::result::Result<usize, String> {
    if threads > MAX_THREADS {
        return Err(format!("more than the maximum of {MAX_THREADS} threads"));
    }
    Ok(threads)
}

/// A metric computed from one pass over the records of a BAM, the role of
/// Picard's `SinglePassSamProgram.acceptRead` and `finish`.
pub trait Accumulator {
    type Output;

    /// Take one record, in file order.
    fn accept(&mut self, record: &bam::Record) -> Result<()>;

    /// True once the accumulator wants no more records (`STOP_AFTER`); the
    /// pass then stops reading.
    fn done(&self) -> bool {
        false
    }

    /// The metric after the last record.
    fn finish(self) -> Result<Self::Output>;
}

/// An [`Accumulator`] behind a trait object, so tools of different types can
/// share one pass. Its result is the tool's files.
pub trait Collector: Send {
    fn accept(&mut self, record: &bam::Record) -> Result<()>;
    fn finish(self: Box<Self>) -> Result<ToolOutput>;
}

impl Accumulator for Box<dyn Collector> {
    type Output = ToolOutput;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        (**self).accept(record)
    }

    fn finish(self) -> Result<ToolOutput> {
        Collector::finish(self)
    }
}

/// An accumulator plus the step from its output to the files: the way a
/// tool becomes a [`Collector`].
struct Adapter<A, F> {
    accumulator: A,
    finish: Option<F>,
}

impl<A, F> Collector for Adapter<A, F>
where
    A: Accumulator + Send,
    F: FnOnce(A::Output) -> Result<ToolOutput> + Send,
{
    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        self.accumulator.accept(record)
    }

    fn finish(mut self: Box<Self>) -> Result<ToolOutput> {
        let finish = self.finish.take().expect("finish runs once");
        finish(self.accumulator.finish()?)
    }
}

/// `accumulator` as a [`Collector`] whose files `finish` builds from its
/// output.
pub fn boxed<A, F>(accumulator: A, finish: F) -> Box<dyn Collector>
where
    A: Accumulator + Send + 'static,
    F: FnOnce(A::Output) -> Result<ToolOutput> + Send + 'static,
{
    Box::new(Adapter {
        accumulator,
        finish: Some(finish),
    })
}

/// The available cores, at most [`MAX_DEFAULT_THREADS`].
pub fn default_threads() -> usize {
    thread::available_parallelism()
        .map_or(1, NonZero::get)
        .min(MAX_DEFAULT_THREADS)
}

/// Read `path` once with `threads` BGZF workers (0 counts as 1), build the
/// accumulator from the header, feed it every record and finish it. A
/// CRAM needs [`run_limited`] with its reference.
pub fn run<A, F>(path: &Path, threads: usize, build: F) -> Result<A::Output>
where
    A: Accumulator,
    F: FnOnce(&sam::Header) -> Result<A>,
{
    run_limited(path, None, threads, Limits::default(), build)
}

/// The `SinglePassSamProgram` options every pass takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    /// `STOP_AFTER`: stop after this many records, every flag counted; 0
    /// reads them all.
    pub stop_after: u64,
    /// `ASSUME_SORTED`: when false, a header whose sort order is not
    /// `coordinate` (or that has none) is an error, as Picard throws.
    pub assume_sorted: bool,
    /// `VALIDATION_STRINGENCY` for SAM text input ([`crate::sam_text`]). A
    /// BAM or a CRAM is read the same at every value.
    pub stringency: Stringency,
    /// A CRAM is decoded as htsjdk 5.0.0 hands its records on
    /// ([`cram::decode_restoring`]): each mapped record gets the `MD` and
    /// `NM` htsjdk rebuilds where it lacks them. `CollectSamErrorMetrics`
    /// reads that `NM`; every other tool reads the CRAM as stored.
    pub restore_cram_tags: bool,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            stop_after: 0,
            assume_sorted: true,
            stringency: Stringency::Strict,
            restore_cram_tags: false,
        }
    }
}

/// Bytes of SAM text read from the file at a time.
const SAM_BUFFER: usize = 1 << 20;

/// The SAM text reader over a sniffed input, its header read: plain text,
/// or gzip members inflated first. `path` is named in htsjdk's messages.
fn sam_reader<R: Read + 'static>(
    sniffed: cram::Sniffed<R>,
    stringency: Stringency,
    path: &Path,
) -> io::Result<sam_text::Reader<Box<dyn BufRead>>> {
    let inner: Box<dyn BufRead> = if sniffed.kind == Kind::GzipSam {
        Box::new(BufReader::with_capacity(
            SAM_BUFFER,
            CutGzip(GzipReader::new(BufReader::new(sniffed.reader))),
        ))
    } else {
        Box::new(BufReader::with_capacity(SAM_BUFFER, sniffed.reader))
    };
    sam_text::Reader::new(inner, stringency, Some(path))
}

/// A gzip stream of SAM text that ends inside a member: named as such, so
/// [`read_error`] does not call it a truncated BAM.
#[derive(Debug)]
pub(crate) struct TruncatedGzip;

impl std::fmt::Display for TruncatedGzip {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("truncated gzip stream: the file ends inside a gzip member")
    }
}

impl std::error::Error for TruncatedGzip {}

/// The gzip reader of SAM text, a cut stream reported as [`TruncatedGzip`].
struct CutGzip<R>(GzipReader<R>);

impl<R: BufRead> Read for CutGzip<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        self.0.read(out).map_err(|e| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                io::Error::new(io::ErrorKind::UnexpectedEof, TruncatedGzip)
            } else {
                e
            }
        })
    }
}

/// The header of the BAM, CRAM or SAM at `path`, no record read. A CRAM
/// header needs no reference. A SAM header is checked at `STRICT`.
pub fn read_header(path: &Path) -> Result<sam::Header> {
    read_header_at(path, Stringency::Strict)
}

/// [`read_header`] with a SAM header checked at `stringency`.
pub fn read_header_at(path: &Path, stringency: Stringency) -> Result<sam::Header> {
    let input = |source| cancel::input_error(path, source);
    let sniffed = cram::sniff(File::open(path).map_err(input)?).map_err(input)?;
    match sniffed.kind {
        Kind::Cram => cram::read_header(&mut noodles::cram::io::Reader::new(BufReader::new(
            sniffed.reader,
        )))
        .map_err(|e| input(cram::truncated(e, true))),
        Kind::Bam => bam::io::Reader::new(sniffed.reader)
            .read_header()
            .map_err(|e| input(cram::bam_header_error(e))),
        Kind::Sam | Kind::GzipSam => sam_reader(sniffed, stringency, path)
            .and_then(|reader| reader.header())
            .map_err(input),
    }
}

/// [`run`] with `STOP_AFTER` and `ASSUME_SORTED` applied, and the
/// `REFERENCE_SEQUENCE` a CRAM is decoded with (a BAM ignores it).
pub fn run_limited<A, F>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    limits: Limits,
    build: F,
) -> Result<A::Output>
where
    A: Accumulator,
    F: FnOnce(&sam::Header) -> Result<A>,
{
    read(path, reference, threads, limits, None, build)
}

/// Open the BAM, CRAM or SAM at `path` and hand `consume` its header and
/// the inflated record stream: each record as `block_size` and its bytes
/// ([`crate::bam_raw::RawRecord::read_from`]). A BAM is inflated by
/// `threads` BGZF workers, a CRAM decoded by `threads` container workers
/// with `reference`, SAM text parsed at `STRICT`. The second flag is true
/// for a CRAM.
pub fn with_record_stream<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), bool) -> Result<T>,
) -> Result<T> {
    with_record_stream_at(path, reference, threads, Stringency::Strict, consume)
}

/// [`with_record_stream`] with SAM text parsed at `stringency`.
pub fn with_record_stream_at<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    stringency: Stringency,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), bool) -> Result<T>,
) -> Result<T> {
    let bytes = Arc::new(AtomicU64::new(0));
    with_counted_stream(path, reference, threads, stringency, &bytes, consume)
}

/// [`with_record_stream`], adding the compressed bytes read from the file
/// to `bytes` as the reader takes them. SAM text is parsed at `stringency`.
pub(crate) fn with_counted_stream<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    stringency: Stringency,
    bytes: &Arc<AtomicU64>,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), bool) -> Result<T>,
) -> Result<T> {
    with_stream_of_kind(
        path,
        reference,
        threads,
        stringency,
        false,
        bytes,
        |header, reader, kind, _| consume(header, reader, kind == Kind::Cram),
    )
}

/// [`with_record_stream_at`], telling `consume` what the file holds: a
/// tool that copies the records of a BAM (`AddCommentsToBam`) refuses the
/// other kinds.
pub(crate) fn with_record_stream_kind<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    stringency: Stringency,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), Kind) -> Result<T>,
) -> Result<T> {
    with_record_stream_wide(
        path,
        reference,
        threads,
        stringency,
        |header, reader, kind, _| consume(header, reader, kind),
    )
}

/// What SAM text says that the BAM form of its header and records cannot
/// hold. Every part is empty for a BAM; a CRAM has only `decoded_header`.
#[derive(Default)]
pub(crate) struct Text {
    /// The header lines with a character above U+00FF, as the file spells
    /// them ([`sam_text::Reader::wide_lines`]).
    pub wide_lines: Vec<String>,
    /// The header with its values as UTF-8, when a line is not ASCII
    /// ([`sam_text::Reader::decoded_header`]).
    pub decoded_header: Option<sam::Header>,
    /// The read names with a character above U+00FF, when asked for
    /// ([`sam_text::Records::wide_names`]).
    pub wide_names: Option<sam_text::WideNames>,
}

/// [`with_record_stream_kind`], also handing `consume` the header lines of
/// SAM text with a character above U+00FF as the file spells them
/// ([`sam_text::Reader::wide_lines`]); empty for the other kinds.
pub(crate) fn with_record_stream_wide<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    stringency: Stringency,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), Kind, &[String]) -> Result<T>,
) -> Result<T> {
    let bytes = Arc::new(AtomicU64::new(0));
    with_stream_of_kind(
        path,
        reference,
        threads,
        stringency,
        false,
        &bytes,
        |header, reader, kind, text| consume(header, reader, kind, &text.wide_lines),
    )
}

/// [`with_record_stream_kind`], also handing `consume` what SAM text says
/// beyond its BAM form, the read names included ([`Text`]): for a tool
/// that compares names and header values as htsjdk's strings
/// (`CompareSAMs`).
pub(crate) fn with_record_stream_text<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    stringency: Stringency,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), Kind, &Text) -> Result<T>,
) -> Result<T> {
    let bytes = Arc::new(AtomicU64::new(0));
    with_stream_of_kind(path, reference, threads, stringency, true, &bytes, consume)
}

/// `names`: the wide read names of SAM text are kept for `consume`.
fn with_stream_of_kind<T>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    stringency: Stringency,
    names: bool,
    bytes: &Arc<AtomicU64>,
    consume: impl FnOnce(&sam::Header, &mut (dyn Read + 'static), Kind, &Text) -> Result<T>,
) -> Result<T> {
    let input = |source| cancel::input_error(path, source);
    let file = Counted::new(File::open(path).map_err(input)?, bytes);
    let sniffed = cram::sniff(file).map_err(input)?;
    let workers = NonZero::new(threads).unwrap_or(NonZero::<usize>::MIN);
    match sniffed.kind {
        Kind::Cram => {
            let mut reader =
                noodles::cram::io::Reader::new(cram::Peek::new(BufReader::new(sniffed.reader)));
            let (header, decoded_header) = cram::read_header_decoded(&mut reader)
                .map_err(|e| input(cram::truncated(e, true)))?;
            let text = Text {
                decoded_header,
                ..Text::default()
            };
            cram::decode(reader, &header, reference, workers, |records| {
                consume(&header, records.get_mut(), Kind::Cram, &text)
            })
        }
        Kind::Bam => {
            let mut reader =
                bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
                    workers,
                    BlockEnds::new(sniffed.reader),
                ));
            let header = reader
                .read_header()
                .map_err(|e| input(cram::bam_header_error(e)))?;
            consume(&header, reader.get_mut(), Kind::Bam, &Text::default())
        }
        Kind::Sam | Kind::GzipSam => {
            let kind = sniffed.kind;
            let reader = sam_reader(sniffed, stringency, path).map_err(input)?;
            let header = reader.header().map_err(input)?;
            let mut text = Text {
                wide_lines: reader.wide_lines().to_vec(),
                decoded_header: reader.decoded_header().map_err(input)?,
                wide_names: None,
            };
            let mut records = sam_text::RecordStream::new(reader.records(&header));
            if names {
                text.wide_names = Some(records.wide_names());
            }
            consume(&header, &mut records, kind, &text)
        }
    }
}

/// How far a pass has got: records handed to the accumulator and
/// compressed bytes read from the file.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Progress {
    pub records: u64,
    pub bytes: u64,
}

/// A progress callback: called every [`BATCH_RECORDS`] records and once
/// after the last.
pub type OnProgress<'a> = &'a mut dyn FnMut(Progress);

/// The file, counting the bytes the BGZF or CRAM reader takes from it.
/// The cancel flag of the call that opened it ([`cancel::current`] at
/// construction: the BGZF and CRAM readers read it on threads of their
/// own) stops every read once set.
struct Counted {
    file: File,
    bytes: Arc<AtomicU64>,
    cancel: Option<cancel::Flag>,
}

impl Counted {
    fn new(file: File, bytes: &Arc<AtomicU64>) -> Self {
        Self {
            file,
            bytes: Arc::clone(bytes),
            cancel: cancel::current(),
        }
    }
}

impl Read for Counted {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.cancel.as_ref().is_some_and(cancel::set) {
            return Err(cancel::read_cancelled());
        }
        let n = self.file.read(buf)?;
        self.bytes.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// The read loop behind [`run_limited`] and [`run_isolated`]. A BAM is
/// inflated by `threads` BGZF workers; a CRAM ([`crate::cram`]) is decoded
/// by `threads` container workers into the same BAM record stream; SAM
/// text ([`crate::sam_text`]) is parsed into it at `limits.stringency`.
fn read<A, F>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    limits: Limits,
    progress: Option<OnProgress>,
    build: F,
) -> Result<A::Output>
where
    A: Accumulator,
    F: FnOnce(&sam::Header) -> Result<A>,
{
    let input = |source| cancel::input_error(path, source);
    let bytes = Arc::new(AtomicU64::new(0));
    let file = Counted::new(File::open(path).map_err(input)?, &bytes);
    let sniffed = cram::sniff(file).map_err(input)?;
    let workers = NonZero::new(threads).unwrap_or(NonZero::<usize>::MIN);
    let pass = Pass {
        path,
        cram: sniffed.kind == Kind::Cram,
        limits,
        progress,
        bytes: &bytes,
    };
    match sniffed.kind {
        Kind::Cram => {
            let mut reader =
                noodles::cram::io::Reader::new(cram::Peek::new(BufReader::new(sniffed.reader)));
            let header =
                cram::read_header(&mut reader).map_err(|e| input(cram::truncated(e, true)))?;
            let drive =
                |records: &mut bam::io::Reader<cram::Stream>| pass.drive(records, &header, build);
            if limits.restore_cram_tags {
                cram::decode_restoring(reader, &header, reference, workers, drive)
            } else {
                cram::decode(reader, &header, reference, workers, drive)
            }
        }
        Kind::Bam => {
            let mut reader =
                bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
                    workers,
                    BlockEnds::new(sniffed.reader),
                ));
            let header = reader
                .read_header()
                .map_err(|e| input(cram::bam_header_error(e)))?;
            let mut reader = bam::io::Reader::from(BoundedRecords::new(reader.into_inner()));
            pass.drive(&mut reader, &header, build)
        }
        Kind::Sam | Kind::GzipSam => {
            let reader = sam_reader(sniffed, limits.stringency, path).map_err(input)?;
            let header = reader.header().map_err(input)?;
            let mut records =
                bam::io::Reader::from(sam_text::RecordStream::new(reader.records(&header)));
            pass.drive(&mut records, &header, build)
        }
    }
}

/// One read's settings: the record loop over a BAM record stream.
struct Pass<'a, 'p> {
    path: &'a Path,
    cram: bool,
    limits: Limits,
    progress: Option<OnProgress<'p>>,
    bytes: &'a AtomicU64,
}

impl Pass<'_, '_> {
    /// Build the accumulator from `header`, feed it the records of
    /// `reader` in file order and finish it. A CRAM decoding error names
    /// the input file; a BAM one stays a bad record.
    fn drive<R, A, F>(
        mut self,
        reader: &mut bam::io::Reader<R>,
        header: &sam::Header,
        build: F,
    ) -> Result<A::Output>
    where
        R: Read,
        A: Accumulator,
        F: FnOnce(&sam::Header) -> Result<A>,
    {
        if !self.limits.assume_sorted {
            check_coordinate_sorted(self.path, header)?;
        }
        let mut accumulator = build(header)?;
        let mut record = bam::Record::default();
        let mut records = 0;
        let mut report = |records: u64| {
            if let Some(callback) = self.progress.as_mut() {
                callback(Progress {
                    records,
                    bytes: self.bytes.load(Ordering::Relaxed),
                });
            }
        };
        let read_error = |source: io::Error| read_error(self.path, self.cram, source);
        while !accumulator.done() && reader.read_record(&mut record).map_err(read_error)? != 0 {
            accumulator.accept(&record)?;
            records += 1;
            if records % BATCH_RECORDS as u64 == 0 {
                report(records);
                cancel::check()?;
            }
            if self.limits.stop_after > 0 && records >= self.limits.stop_after {
                break;
            }
        }
        report(records);
        accumulator.finish()
    }
}

/// The error of a failed record read. A CRAM decoding error names the
/// input file, as does a cut gzip stream of SAM text; a BAM that ends
/// inside a record, a block or a block header ([`CutBlockHeader`]) was cut;
/// any other BAM error stays a bad record.
pub(crate) fn read_error(path: &Path, cram: bool, source: io::Error) -> Error {
    if cancel::is_cancelled(&source) || cancel::is_set() {
        return Error::Cancelled;
    }
    let names_input = source
        .get_ref()
        .is_some_and(|inner| inner.is::<TruncatedGzip>() || inner.is::<CutBlockHeader>());
    if cram || names_input {
        Error::Input {
            path: path.to_path_buf(),
            source,
        }
    } else if source.kind() == io::ErrorKind::UnexpectedEof {
        // A BAM ends with an empty BGZF block, so a stream that ends
        // inside a record or a block was cut.
        Error::Input {
            path: path.to_path_buf(),
            source: io::Error::new(
                source.kind(),
                "truncated BAM: the file ends inside a record or a block",
            ),
        }
    } else {
        Error::Record(source)
    }
}

/// One pass over `path` shared by every collector `build` returns, each on a
/// thread of its own. The outputs come back in the same order. The first
/// collector to fail fails the run, and no file of any of them is written,
/// as one exception ends a Picard `CollectMultipleMetrics` run.
pub fn run_many<F>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    limits: Limits,
    build: F,
) -> Result<Vec<ToolOutput>>
where
    F: FnOnce(&sam::Header) -> Result<Vec<Box<dyn Collector>>>,
{
    let results = run_limited(path, reference, threads, limits, |header| {
        Ok(Fanout::new(
            build(header)?.into_iter().map(Ok).collect(),
            false,
        ))
    })?;
    results.into_iter().collect()
}

/// One pass over `path` shared by the collectors `build` returns, each
/// isolated from the others: a collector that fails to build, fails on a
/// record, fails to finish or panics gives its own `Err`, and the others
/// finish. Only a failure to open or read the BAM fails the pass. The
/// results come back in the order of `build`.
pub fn run_isolated<F>(
    path: &Path,
    reference: Option<&Path>,
    threads: usize,
    limits: Limits,
    progress: Option<OnProgress>,
    build: F,
) -> Result<Vec<Result<ToolOutput>>>
where
    F: FnOnce(&sam::Header) -> Vec<Result<Box<dyn Collector>>>,
{
    read(path, reference, threads, limits, progress, |header| {
        Ok(Fanout::new(build(header), true))
    })
}

/// Records per batch handed to the collector threads.
pub(crate) const BATCH_RECORDS: usize = 4096;
/// Batches a collector thread may have queued before the reader waits.
const QUEUED_BATCHES: usize = 8;

pub(crate) type Batch = Arc<Vec<bam::Record>>;

/// An accumulator, or the error that stopped it. Once failed it takes no
/// more records.
pub(crate) enum Slot<A> {
    Running(A),
    Failed(Error),
}

impl<A: Accumulator> Slot<A> {
    pub(crate) fn accept(&mut self, record: &bam::Record) {
        if let Slot::Running(accumulator) = self
            && let Err(e) = accumulator.accept(record)
        {
            *self = Slot::Failed(e);
        }
    }

    pub(crate) fn finish(self) -> Result<A::Output> {
        match self {
            Slot::Running(accumulator) => accumulator.finish(),
            Slot::Failed(e) => Err(e),
        }
    }
}

/// One accumulator on its own thread. It takes every batch in file order,
/// so it sees the records exactly as a single-metric run does, then
/// finishes there too.
pub(crate) struct Worker<A: Accumulator> {
    sender: SyncSender<Batch>,
    /// The number of the record the accumulator failed on, counted from
    /// 0; `u64::MAX` while it has not failed.
    failed_at: Arc<AtomicU64>,
    handle: JoinHandle<Result<A::Output>>,
}

impl<A> Worker<A>
where
    A: Accumulator + Send + 'static,
    A::Output: Send + 'static,
{
    pub(crate) fn spawn(accumulator: A) -> Self {
        let (sender, batches) = mpsc::sync_channel::<Batch>(QUEUED_BATCHES);
        let (flag, sink) = (cancel::current(), log::current());
        let failed_at = Arc::new(AtomicU64::new(u64::MAX));
        let seen = Arc::clone(&failed_at);
        let handle = thread::spawn(move || {
            let _call = (cancel::enter(flag), log::enter(sink));
            let mut slot = Slot::Running(accumulator);
            let mut records = 0u64;
            for batch in batches {
                for record in batch.iter() {
                    if let Slot::Failed(_) = slot {
                        break;
                    }
                    slot.accept(record);
                    if let Slot::Failed(_) = slot {
                        seen.store(records, Ordering::Release);
                    }
                    records += 1;
                }
            }
            slot.finish()
        });
        Self {
            sender,
            failed_at,
            handle,
        }
    }

    /// The number of the record the accumulator failed on, if it failed
    /// on one.
    fn failed_at(&self) -> Option<u64> {
        Some(self.failed_at.load(Ordering::Acquire)).filter(|&n| n != u64::MAX)
    }

    pub(crate) fn send(&self, batch: &Batch) {
        // The receiver is gone only when the thread panicked; `finish`
        // re-raises that panic, so the batch can be dropped here.
        let _ = self.sender.send(Arc::clone(batch));
    }

    /// Close the queue and wait for the metric. A panic on its thread
    /// carries on here.
    pub(crate) fn finish(self) -> Result<A::Output> {
        self.join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
    }

    /// Close the queue and wait for the thread: the metric, or the panic
    /// that ended the thread.
    fn join(self) -> thread::Result<Result<A::Output>> {
        drop(self.sender);
        self.handle.join()
    }
}

/// The text of a panic payload, for the error that replaces it.
pub(crate) fn panic_text(panic: &(dyn Any + Send)) -> String {
    panic
        .downcast_ref::<&str>()
        .map(|s| (*s).to_owned())
        .or_else(|| panic.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "no message".to_owned())
}

/// Collectors of one pass, each on its own thread, fed in batches. A
/// collector that failed to build holds its error and gets no batch.
struct Fanout {
    batch: Vec<bam::Record>,
    workers: Vec<Result<Worker<Box<dyn Collector>>>>,
    /// True: a panic on a collector thread becomes that collector's error.
    /// False: it carries on to the caller, as a Picard exception would.
    isolate: bool,
}

impl Fanout {
    fn new(collectors: Vec<Result<Box<dyn Collector>>>, isolate: bool) -> Self {
        Self {
            batch: Vec::with_capacity(BATCH_RECORDS),
            workers: collectors
                .into_iter()
                .map(|c| c.map(Worker::spawn))
                .collect(),
            isolate,
        }
    }

    fn flush(&mut self) {
        let batch: Batch = Arc::new(std::mem::replace(
            &mut self.batch,
            Vec::with_capacity(BATCH_RECORDS),
        ));
        for worker in self.workers.iter().flatten() {
            worker.send(&batch);
        }
    }
}

impl Accumulator for Fanout {
    type Output = Vec<Result<ToolOutput>>;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        self.batch.push(record.clone());
        if self.batch.len() == BATCH_RECORDS {
            self.flush();
        }
        Ok(())
    }

    /// Without isolation the pass stops once a collector failed on a
    /// record: the run fails with that error, so the rest of the input is
    /// not read.
    fn done(&self) -> bool {
        !self.isolate
            && self
                .workers
                .iter()
                .any(|worker| worker.as_ref().is_ok_and(|w| w.failed_at().is_some()))
    }

    fn finish(mut self) -> Result<Vec<Result<ToolOutput>>> {
        if !self.batch.is_empty() {
            self.flush();
        }
        let isolate = self.isolate;
        let marks: Vec<Option<Arc<AtomicU64>>> = self
            .workers
            .iter()
            .map(|worker| worker.as_ref().ok().map(|w| Arc::clone(&w.failed_at)))
            .collect();
        // Every thread is joined before a panic carries on, so a collector
        // that panicked on the records it took never hides the failure
        // that stopped the read.
        let joined: Vec<Result<thread::Result<Result<ToolOutput>>>> = self
            .workers
            .into_iter()
            .map(|worker| worker.map(Worker::join))
            .collect();
        // Without isolation the run fails with the collector that failed on
        // the earliest record, the first in collector order on a tie:
        // Picard's `CollectMultipleMetrics` hands each record to its
        // programs in turn and ends at the first exception.
        let first = marks
            .iter()
            .enumerate()
            .filter_map(|(i, mark)| {
                let n = mark.as_ref()?.load(Ordering::Acquire);
                (n != u64::MAX).then_some((n, i))
            })
            .min();
        let mut results: Vec<Result<ToolOutput>> = Vec::with_capacity(joined.len());
        for result in joined {
            results.push(match result {
                Err(e) => Err(e),
                Ok(Ok(result)) => result,
                Ok(Err(panic)) if isolate => Err(Error::Metric(format!(
                    "the collector stopped: {}",
                    panic_text(panic.as_ref())
                ))),
                Ok(Err(panic)) if first.is_none() => std::panic::resume_unwind(panic),
                Ok(Err(panic)) => Err(Error::Metric(panic_text(panic.as_ref()))),
            });
        }
        match first {
            Some((_, i)) if !isolate => match results.swap_remove(i) {
                Err(e) => Err(e),
                Ok(_) => Err(Error::Metric("a collector failed".to_owned())),
            },
            _ => Ok(results),
        }
    }
}

/// The header's `@HD SO` value, `unsorted` without one (htsjdk's
/// `getSortOrder` on a header without the tag).
pub fn sort_order(header: &sam::Header) -> String {
    header
        .header()
        .and_then(|h| h.other_fields().get(&SORT_ORDER))
        .map_or_else(|| "unsorted".to_owned(), ToString::to_string)
}

/// `SinglePassSamProgram.makeItSo` with `ASSUME_SORTED=false`: the header
/// must say `SO:coordinate`.
pub(crate) fn check_coordinate_sorted(path: &Path, header: &sam::Header) -> Result<()> {
    let order = sort_order(header);
    if order == "coordinate" {
        return Ok(());
    }
    Err(Error::Usage(format!(
        "{} should be coordinate sorted but the header says the sort order is {order}; \
         pass ASSUME_SORTED=true to read it anyway",
        path.display()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Fails on its second record and counts the records it took.
    struct FailsSecond(usize);

    impl Accumulator for FailsSecond {
        type Output = usize;

        fn accept(&mut self, _: &bam::Record) -> Result<()> {
            self.0 += 1;
            if self.0 == 2 {
                return Err(Error::Metric("second record".to_owned()));
            }
            Ok(())
        }

        fn finish(self) -> Result<usize> {
            Ok(self.0)
        }
    }

    #[test]
    fn a_failed_slot_keeps_its_error_and_takes_no_more_records() {
        let record = bam::Record::default();
        let mut slot = Slot::Running(FailsSecond(0));
        for _ in 0..3 {
            slot.accept(&record);
        }
        assert!(matches!(slot.finish(), Err(Error::Metric(m)) if m == "second record"));
        let mut healthy = Slot::Running(FailsSecond(5));
        healthy.accept(&record);
        assert_eq!(healthy.finish().expect("ok"), 6);
    }

    #[test]
    fn a_boxed_collector_runs_its_finish_once_on_the_output() {
        let record = bam::Record::default();
        let mut collector = boxed(FailsSecond(0), |n| {
            assert_eq!(n, 1);
            Ok(ToolOutput::NONE)
        });
        collector.accept(&record).expect("first");
        assert!(Collector::finish(collector).expect("finish").main.is_none());
        let mut fanout = Fanout::new(
            vec![
                Ok(boxed(FailsSecond(0), |_| Ok(ToolOutput::NONE))),
                Ok(boxed(FailsSecond(10), |n| {
                    assert_eq!(n, 12);
                    Ok(ToolOutput::NONE)
                })),
            ],
            false,
        );
        fanout.accept(&record).expect("one");
        fanout.accept(&record).expect("two");
        // Without isolation the run fails with the collector's own error;
        // the other still finishes on the records it took.
        let err = fanout.finish().expect_err("the first collector failed");
        assert!(matches!(err, Error::Metric(m) if m == "second record"));
    }

    /// Fails on record `at` (from 0) and counts the records it took.
    struct FailsAt {
        at: usize,
        seen: usize,
        name: &'static str,
    }

    impl Accumulator for FailsAt {
        type Output = usize;

        fn accept(&mut self, _: &bam::Record) -> Result<()> {
            self.seen += 1;
            if Some(self.seen) == self.at.checked_add(1) {
                return Err(Error::Metric(self.name.to_owned()));
            }
            Ok(())
        }

        fn finish(self) -> Result<usize> {
            Ok(self.seen)
        }
    }

    /// A collector that fails on its first record stops the pass of
    /// `CollectMultipleMetrics` (no isolation): the reader sees `done`
    /// long before the end, and the error is the one of the collector that
    /// failed on the earliest record, whatever their order.
    #[test]
    fn without_isolation_the_first_failure_stops_the_read() {
        let record = bam::Record::default();
        let fails = |at, name| -> Result<Box<dyn Collector>> {
            Ok(boxed(FailsAt { at, seen: 0, name }, |_| {
                Ok(ToolOutput::NONE)
            }))
        };
        let mut fanout = Fanout::new(
            vec![
                fails(BATCH_RECORDS + 7, "later"),
                fails(usize::MAX, "never"),
                fails(3, "earliest"),
            ],
            false,
        );
        let cap = 1000 * BATCH_RECORDS;
        let mut read = 0;
        while !fanout.done() && read < cap {
            fanout.accept(&record).expect("accept");
            read += 1;
        }
        assert!(read < cap, "the pass read all {cap} records");
        let err = fanout.finish().expect_err("failed");
        assert!(matches!(&err, Error::Metric(m) if m == "earliest"), "{err}");
        let isolated = Fanout::new(vec![fails(0, "first")], true);
        assert!(!isolated.done());
    }

    /// Counts records and panics on the second when asked to.
    struct Counter {
        seen: usize,
        panic_on_second: bool,
    }

    impl Accumulator for Counter {
        type Output = usize;

        fn accept(&mut self, _: &bam::Record) -> Result<()> {
            self.seen += 1;
            assert!(!(self.panic_on_second && self.seen == 2), "planted panic");
            Ok(())
        }

        fn finish(self) -> Result<usize> {
            Ok(self.seen)
        }
    }

    fn fixture() -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/insert_size.bam")
    }

    /// A collector whose finish reports its record count as a note.
    fn counting(panic_on_second: bool) -> Box<dyn Collector> {
        boxed(
            Counter {
                seen: 0,
                panic_on_second,
            },
            |n| Err(Error::Metric(format!("{n} records"))),
        )
    }

    #[test]
    fn an_isolated_pass_keeps_each_failure_to_its_own_collector() {
        let mut updates = Vec::new();
        let mut on_progress = |p: Progress| updates.push(p);
        let results = run_isolated(
            &fixture(),
            None,
            2,
            Limits::default(),
            Some(&mut on_progress),
            |_| {
                vec![
                    Ok(boxed(FailsSecond(0), |_| Ok(ToolOutput::NONE))),
                    Err(Error::Usage("no such interval file".to_owned())),
                    Ok(counting(true)),
                    Ok(counting(false)),
                ]
            },
        )
        .expect("the BAM reads");
        assert_eq!(results.len(), 4);
        assert!(matches!(&results[0], Err(Error::Metric(m)) if m == "second record"));
        assert!(matches!(&results[1], Err(Error::Usage(m)) if m == "no such interval file"));
        assert!(
            matches!(&results[2], Err(Error::Metric(m)) if m == "the collector stopped: planted panic")
        );
        assert!(matches!(&results[3], Err(Error::Metric(m)) if m == "10 records"));
        let last = updates.last().expect("a final update");
        assert_eq!(last.records, 10);
        assert!(last.bytes > 0);
    }

    #[test]
    fn an_unreadable_bam_still_fails_the_isolated_pass() {
        let missing = fixture().with_file_name("no_such.bam");
        let err = run_isolated(&missing, None, 1, Limits::default(), None, |_| {
            vec![Ok(counting(false))]
        })
        .expect_err("no file");
        assert!(matches!(err, Error::Input { .. }));
    }

    /// A file that is not a BAM (plain text that is no SAM, an empty file)
    /// and a BAM cut inside its records name the failure, in place of
    /// `failed to fill whole buffer`.
    #[test]
    fn a_file_without_a_bam_header_and_a_cut_bam_name_the_failure() {
        use std::io::Write as _;
        use std::os::unix::fs::{DirBuilderExt, OpenOptionsExt};

        let dir = std::env::temp_dir().join(format!("bammetrics-pass-{}", std::process::id()));
        std::fs::DirBuilder::new()
            .mode(0o700)
            .create(&dir)
            .expect("temp dir");
        let write = |name: &str, bytes: &[u8]| {
            let path = dir.join(name);
            std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .mode(0o600)
                .open(&path)
                .and_then(|mut f| f.write_all(bytes))
                .expect(name);
            path
        };
        let text = write("notes.txt", b"reads of sample 1\nreads of sample 2\n");
        let empty = write("empty.bam", b"");
        let whole = std::fs::read(fixture()).expect("fixture");
        let cut = write("cut.bam", &whole[..whole.len() - 40]);
        for (path, text) in [
            (&text, "not a BAM or CRAM file"),
            (&empty, "not a BAM or CRAM file"),
            (&cut, "truncated BAM"),
        ] {
            let err = run(path, 1, |_| {
                Ok(Counter {
                    seen: 0,
                    panic_on_second: false,
                })
            })
            .expect_err("fails");
            assert!(
                matches!(err, Error::Input { .. }),
                "{}: {err}",
                path.display()
            );
            assert!(err.to_string().contains(text), "{}: {err}", path.display());
        }
        std::fs::remove_dir_all(&dir).expect("cleanup");
    }

    /// SAM text, plain and in BGZF blocks, reaches an accumulator as the
    /// records of a BAM do; a bad line fails under `STRICT` and is read
    /// under `SILENT`.
    #[test]
    fn sam_text_is_read_plain_and_compressed_at_the_stringency_given() {
        use std::io::Write as _;
        use std::os::unix::fs::{DirBuilderExt, OpenOptionsExt};

        let dir = std::env::temp_dir().join(format!("bammetrics-pass-sam-{}", std::process::id()));
        std::fs::DirBuilder::new()
            .mode(0o700)
            .create(&dir)
            .expect("temp dir");
        let write = |name: &str, bytes: &[u8]| {
            let path = dir.join(name);
            std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .mode(0o600)
                .open(&path)
                .and_then(|mut f| f.write_all(bytes))
                .expect(name);
            path
        };
        let text = b"@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n\
                     r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
                     r2\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n";
        let mut blocks = bgzf::io::Writer::new(Vec::new());
        blocks.write_all(text).expect("bgzf");
        let compressed = blocks.finish().expect("bgzf");
        let header_only = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
        let count = |path: &Path, stringency| {
            let limits = Limits {
                stringency,
                ..Limits::default()
            };
            run_limited(path, None, 1, limits, |header| {
                assert_eq!(header.reference_sequences().len(), 1);
                Ok(Counter {
                    seen: 0,
                    panic_on_second: false,
                })
            })
        };
        for (name, bytes, records) in [
            ("plain.sam", text.as_slice(), 2),
            ("blocks.sam.gz", compressed.as_slice(), 2),
            ("header.sam", header_only.as_slice(), 0),
        ] {
            let path = write(name, bytes);
            assert_eq!(count(&path, Stringency::Strict).expect(name), records);
            assert_eq!(
                sort_order(&read_header(&path).expect(name)),
                if records == 0 {
                    "unsorted"
                } else {
                    "queryname"
                }
            );
        }
        // An unpaired read that names a mate reference.
        let bad = write(
            "bad.sam",
            b"@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t10\t60\t4M\tchr1\t9\t0\tACGT\tIIII\n",
        );
        let error = count(&bad, Stringency::Strict).expect_err("strict");
        assert!(
            error
                .to_string()
                .contains("MRNM specified but flags indicate unpaired"),
            "{error}"
        );
        assert_eq!(count(&bad, Stringency::Silent).expect("silent"), 1);
        // A gzip stream cut inside its member is no truncated BAM.
        let cut = write("cut.sam.gz", &compressed[..compressed.len() - 40]);
        let error = count(&cut, Stringency::Strict).expect_err("cut");
        assert!(matches!(error, Error::Input { .. }), "{error}");
        assert!(
            error.to_string().contains("truncated gzip stream")
                && !error.to_string().contains("BAM"),
            "{error}"
        );
        std::fs::remove_dir_all(&dir).expect("cleanup");
    }
}
