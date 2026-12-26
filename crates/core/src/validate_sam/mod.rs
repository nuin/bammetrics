//! ValidateSamFile, part 1 (wave W29, docs/07 rows W29 to W31): Picard 3.5.0's
//! `ValidateSamFile` over htsjdk 5.0.0's `SamFileValidator`, `SAMRecord.isValid`
//! and `SAMUtils`, for the record, flag, CIGAR, mate and quality rules.
//!
//! The module grows over the wave: a lenient BAM reader that hands every record
//! on as bytes and fails where htsjdk fails, the rule framework (the 68
//! `SAMValidationError.Type` values, their messages and severities, the counts
//! and the output of `MODE=VERBOSE` and `MODE=SUMMARY`), the rules, and the pair
//! maps. [`reader`] is the lenient BAM reader, [`sam_input`] the SAM text
//! reader (W30), [`cram_input`] the CRAM input (W31), [`reference`] the
//! `REFERENCE_SEQUENCE` walker of the NM check (W30); [`header`] decodes the header as
//! htsjdk's codec does and holds `validateHeader` (W30); [`types`] and [`report`] are the
//! rule framework; [`rules`] holds `SAMRecord.isValid`, the CIGAR and mate
//! CIGAR checks and the quality steps; [`mates`] the pair maps and the pair
//! checks; [`options`] reads the command line; [`testing`] is a
//! raw-bytes BAM writer that writes one broken record per rule, any field of it
//! wrong, for the unit tests and the corpus generators. It writes the bytes
//! `tests/concordance/raw_bam.py` writes.
//!
//! [`validate`] runs `ValidateSamFile.doWork` in its order: the `OUTPUT` file
//! is opened (by [`run_cli`]), the BAM's header is read, the termination check
//! adds its line, then `validateSamFile`: the header rules (W30), each record's
//! steps, `TRUNCATED_FILE` when a block is cut, the unmatched pairs, and
//! `No errors found` or the `SUMMARY` table. An exception out of `doWork` is
//! exit 255 (Picard's -1) with the lines printed so far, and the `OUTPUT` file
//! is dropped (R13). A usage error is exit 1.
//!
//! [`TOOL`] is registry tool 114 (W31). The Picard face streams through
//! [`run_cli`] and returns Picard's exit code; the verb, Python and the
//! embedded API hold the report through [`check`]; the core example
//! `validate_sam` calls [`run_cli`] too. `tests/concordance/test_validate_sam_file.py`
//! holds it to Picard's output byte for byte.

pub mod cram_input;
pub mod header;
pub mod index;
pub mod mates;
pub mod options;
pub mod reader;
pub mod reference;
pub mod report;
pub mod rules;
pub mod sam_input;
pub mod testing;
pub mod types;

#[cfg(test)]
mod tests;

use std::io::{self, BufWriter, Write};
use std::ops::ControlFlow;
use std::path::{Path, PathBuf};

use crate::cleanup::AtomicFile;
use crate::cram::Kind;
use crate::interval_ops::SortOrder;
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Status, Tool, write_files};
use crate::sam_order;
use crate::spill::TempDir;
use crate::{Error, Result};

use mates::{PairEndInfo, PairMap, validate_mates};
pub use options::Options;
use reader::{
    Crash, Dictionary, Event, LenientRecord, OpenFailure, Opened, Reader, TagValue, Termination,
};
use reference::Walker;
use report::{Report, Stop};
use rules::nm::{NmTag, read_nm};
use rules::quality::QualityChecks;
use rules::record::UNMAPPED;
use rules::sort::SortChecker;
use rules::{ReadGroups, RecordView, ValidatorRecord};
use sam_input::TextReader;
use types::{Type, ValidationError};

/// The columns of the rows [`TOOL`] returns, the `SUMMARY` counts.
pub const COLUMNS: [&str; 3] = ["type", "severity", "count"];

/// `ValidateSamFile`, registry tool 114 (W31).
pub const TOOL: Tool = Tool {
    name: "ValidateSamFile",
    summary: "the header, record, flag, CIGAR, mate, sort-order, tag and quality errors of a \
              BAM, CRAM or SAM text as Picard's \
              ValidateSamFile reports them: one line per error (MODE=VERBOSE) or a count per \
              type (MODE=SUMMARY), exit 0 clean, 1 warnings, 2 errors and warnings, 3 errors.",
    options: &[
        Opt::text(&["MODE", "M"], "VERBOSE or SUMMARY (default VERBOSE)."),
        Opt::int(
            &["MAX_OUTPUT", "MO"],
            "VERBOSE stops after this many errors, warnings included (default 100).",
        ),
        Opt::text(&["IGNORE"], "An error type to drop uncounted.").repeated(),
        Opt::bool(
            &["IGNORE_WARNINGS"],
            "Drop every warning uncounted (default false).",
        ),
        Opt::bool(
            &["SKIP_MATE_VALIDATION", "SMV"],
            "Do not pair the mates; the mate CIGAR checks still run (default false).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the pair map of a coordinate-sorted BAM (default: the system \
             temporary directory).",
        )
        .repeated(),
        Opt::ignored_int(&["MAX_OPEN_TEMP_FILES"], "changes no output"),
        Opt::ignored(
            &["VALIDATION_STRINGENCY"],
            "the BAM is read leniently whatever the value, as Picard reads it",
        ),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "An indexed FASTA (.fai beside it): each mapped record's NM tag is checked \
             against it, and the header's dictionary against its .dict when it has one; a \
             CRAM is decoded against it.",
        ),
        Opt::bool(
            &["IS_BISULFITE_SEQUENCED", "BISULFITE"],
            "The NM check counts a read T on a reference C (an A on a G for a reverse-strand \
             read) as no mismatch (default false).",
        ),
        Opt::bool(
            &["VALIDATE_INDEX"],
            "Check the index beside a BAM (default true; never for CRAM or SAM text); false \
             needs INDEX_VALIDATION_STRINGENCY=NONE.",
        ),
        Opt::text(
            &["INDEX_VALIDATION_STRINGENCY"],
            "EXHAUSTIVE, LESS_EXHAUSTIVE (run as EXHAUSTIVE, as Picard runs it) or NONE \
             (default EXHAUSTIVE); NONE needs VALIDATE_INDEX=false.",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: Some(status),
};

/// The registry `run`: the report as the main file's text and one row per
/// type counted (`type`, `severity`, `count`), whatever the mode. A crash
/// (Picard's -1) is an error and writes nothing (R13, R46).
fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let checked = check(inv)?;
    match checked.outcome.crash {
        Some(message) => Err(Error::Metric(message)),
        None => Ok(checked.output),
    }
}

/// A run of [`TOOL`] on an [`Invocation`]: how it ended and the output (the
/// report text and the count rows; none after a crash).
pub struct Checked {
    pub outcome: Outcome,
    pub output: ToolOutput,
}

impl Checked {
    /// Picard's exit code: 0 to 3, or 255 for an exception.
    pub fn status(&self) -> u8 {
        u8::try_from(self.outcome.status).unwrap_or(u8::MAX)
    }
}

/// Validate `inv`'s `INPUT` with the report held as text. A usage error is
/// an `Err`; a crash is an [`Outcome`] with status 255, its message and no
/// output. `OUTPUT` is not written here: the caller writes `output`.
pub fn check(inv: &Invocation) -> Result<Checked> {
    for note in &inv.notes {
        crate::note!("bammetrics: {note}");
    }
    let opts = Options::from_invocation(inv)?;
    let mut text = Vec::new();
    let outcome = validate(&opts, &mut text)?;
    if outcome.crash.is_some() {
        return Ok(Checked {
            outcome,
            output: ToolOutput::NONE,
        });
    }
    let rows = outcome
        .counts
        .iter()
        .map(|(kind, count)| {
            vec![
                Value::Str(kind.name().to_owned()),
                Value::Str(kind.severity().name().to_owned()),
                Value::Int(i64::try_from(*count).unwrap_or(i64::MAX)),
            ]
        })
        .collect();
    let report = String::from_utf8_lossy(&text).into_owned();
    let mut output: ToolOutput = MetricsOutput::text(&COLUMNS, rows, report).into();
    // Python's `Rows.exit_code` and `Tool::run_cli` read the status here.
    output.status = u8::try_from(outcome.status).unwrap_or(u8::MAX);
    Ok(Checked { outcome, output })
}

/// The Picard face without printing (`Tool::call`): the report is
/// [`Status::stdout`] without `OUTPUT`, else it is written there; a crash
/// writes no file and gives code 255.
fn status(inv: &Invocation) -> Result<Status> {
    let checked = check(inv)?;
    if let Some(message) = &checked.outcome.crash {
        crate::note!("bammetrics ValidateSamFile: {message}");
    }
    let code = checked.status();
    if inv.output.is_some() {
        write_files(inv, &checked.output)?;
        return Ok(Status {
            code,
            output: checked.output,
            stdout: None,
            usage: false,
        });
    }
    let stdout = checked
        .output
        .main
        .as_ref()
        .and_then(|main| main.text.clone());
    Ok(Status {
        code,
        output: checked.output,
        stdout,
        usage: false,
    })
}

/// How a run ended: `doWork`'s return (255 for -1) and, for 255, the message
/// Picard logs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Outcome {
    pub status: i32,
    pub crash: Option<String>,
    /// The types counted, in the order of the `SUMMARY` table.
    pub counts: Vec<(Type, u64)>,
}

impl Outcome {
    fn crashed(message: impl Into<String>) -> Self {
        Self {
            status: 255,
            crash: Some(message.into()),
            counts: Vec::new(),
        }
    }
}

/// The Picard face: parse `args`, write the report to `OUTPUT` or `stdout`
/// as it is found, write `<prefix><message>` to `stderr` for a usage error
/// (exit 1) or an exception (exit 255), and return the exit status.
pub fn run_cli(
    args: &[String],
    stdout: &mut dyn Write,
    stderr: &mut dyn Write,
    prefix: &str,
) -> i32 {
    match run(args, stdout) {
        Ok(outcome) => {
            if let Some(message) = &outcome.crash {
                let _ = writeln!(stderr, "{prefix}{message}");
            }
            outcome.status
        }
        Err(error) => {
            let _ = writeln!(stderr, "{prefix}{error}");
            1
        }
    }
}

/// [`run_cli`] without its error line. `OUTPUT` is opened before the BAM, as
/// `doWork` opens it: a missing directory is Picard's exception (255). The
/// report goes through an [`AtomicFile`], committed on exit 0 to 3 and dropped
/// otherwise (R13); an `OUTPUT` that is the input is refused (exit 1).
fn run(args: &[String], stdout: &mut dyn Write) -> Result<Outcome> {
    let inv = TOOL.parse(args)?;
    let opts = Options::from_invocation(&inv)?;
    let Some(path) = opts.output.clone() else {
        return validate(&opts, stdout);
    };
    let mut inputs = vec![opts.input.clone()];
    if let Some(reference) = &opts.reference {
        inputs.extend(crate::indexed_fasta::files_read(reference));
    }
    match crate::registry::check_writable([path.as_path()], &inputs) {
        Ok(()) => {}
        Err(Error::Usage(message)) => return Err(Error::Usage(message)),
        Err(error) => return Ok(Outcome::crashed(error.to_string())),
    }
    let file = AtomicFile::new(&path);
    let handle = match file.create() {
        Ok(handle) => handle,
        Err(error) => return Ok(Outcome::crashed(format!("{}: {error}", path.display()))),
    };
    let mut writer = BufWriter::new(handle);
    let outcome = validate(&opts, &mut writer)?;
    if outcome.status == 255 {
        return Ok(outcome);
    }
    let output = |source| Error::Output {
        path: path.clone(),
        source,
    };
    writer.flush().map_err(output)?;
    drop(writer);
    file.commit().map_err(output)?;
    Ok(outcome)
}

/// A report that could not be written: exit 1, as a failed run (R8).
fn unwritten(source: io::Error) -> Error {
    Error::Metric(format!("the report could not be written: {source}"))
}

/// The input as `SamReaderFactory` opens it: a BAM through the lenient
/// reader, SAM text (plain, gzip or BGZF) through the text reader, a CRAM
/// through the CRAM decoder (W31).
enum Input {
    Bam(Reader),
    Sam(TextReader),
    Cram(cram_input::CramInput),
}

/// Open `path` by what its first bytes hold: a CRAM by its magic
/// (`SamStreams.isCRAMFile`, whatever its version and name), else
/// `cram::sniff` (R24); a missing file, a pipe and anything that is no SAM
/// text go to the BAM reader, which fails or refuses as in W29. Plain SAM
/// text with an index beside it is an exception at open (R43).
fn open_input(path: &Path) -> std::result::Result<(Input, Opened), OpenFailure> {
    let regular = std::fs::metadata(path).is_ok_and(|m| m.is_file());
    if regular && cram_input::version(path).is_some() {
        return cram_input::open(path).map(|(c, o)| (Input::Cram(c), o));
    }
    let kind = match std::fs::File::open(path) {
        Ok(file) if regular => crate::cram::sniff(file).ok().map(|sniffed| sniffed.kind),
        _ => None,
    };
    if let Some(kind) = kind
        && let Some(crash) = sam_input::text_index_crash(path, kind)
    {
        return Err(OpenFailure::Crash(crash));
    }
    match kind {
        Some(Kind::Cram) => cram_input::open(path).map(|(c, o)| (Input::Cram(c), o)),
        Some(Kind::Sam) => TextReader::open(path, false).map(|(r, o)| (Input::Sam(r), o)),
        Some(Kind::GzipSam) => TextReader::open(path, true).map(|(r, o)| (Input::Sam(r), o)),
        Some(Kind::Bam) | None => Reader::open(path).map(|(r, o)| (Input::Bam(r), o)),
    }
}

/// `doWork` from the header read on: the termination check, then
/// `validateSamFile` and its report on `out`. A refused input (a file that
/// is no BAM, CRAM or SAM text, a CRAM 2.1, a CRAM header that repeats an
/// `@RG` ID) and a `REFERENCE_SEQUENCE` without its index are usage errors.
pub fn validate(opts: &Options, out: &mut dyn Write) -> Result<Outcome> {
    let reference = opts.reference.as_deref().map(Walker::open).transpose()?;
    let (input, opened) = match open_input(&opts.input) {
        Ok(opened) => opened,
        Err(OpenFailure::Refused(message)) => return Err(Error::Usage(message)),
        Err(OpenFailure::Crash(crash)) => return Ok(Outcome::crashed(crash.message)),
    };
    let mut report = Report::new(out, opts.mode, &opts.ignore, opts.ignore_warnings);
    // `validateBamFileTermination` runs outside `validateSamFile`'s catch of
    // `MaxOutputExceededException`: a stop there escapes `doWork` (R14). A
    // plain or gzip SAM text is healthy; a BGZF one is checked as a BAM.
    if std::fs::metadata(&opts.input).is_ok_and(|m| m.is_file()) {
        let error = match reader::termination(&opts.input) {
            Ok(Termination::Healthy) => None,
            Ok(Termination::Defective { uri }) => Some(
                ValidationError::new(
                    Type::TRUNCATED_FILE,
                    "BAM file has defective last gzip block",
                )
                .named(uri),
            ),
            Ok(Termination::MissingTerminator { uri }) => Some(
                ValidationError::new(
                    Type::BAM_FILE_MISSING_TERMINATOR_BLOCK,
                    "Older BAM file -- does not have terminator block",
                )
                .named(uri),
            ),
            Err(error) => return Ok(Outcome::crashed(format!("IOException: {error}"))),
        };
        if let Some(error) = error
            && report.add(error).map_err(unwritten)?.is_some()
        {
            return Ok(Outcome::crashed("maxVerboseOutput exceeded."));
        }
    }
    // `validateHeader`, inside `validateSamFile`: a `MAX_OUTPUT` stop there
    // is caught, and neither the records nor the pairs are read (R16). Only
    // a BAM's codec errors name the file (R14); a CRAM's do not (R39).
    let source = match input {
        Input::Bam(_) => Some(crate::java::absolute_path(&opts.input)),
        Input::Sam(_) | Input::Cram(_) => None,
    };
    let dictionary = reference
        .as_ref()
        .and_then(Walker::dictionary)
        .map(|header| header.sequences.as_slice());
    match header::validate_header(&opened.header, source.as_deref(), dictionary, &mut report) {
        Ok(None) => {}
        Ok(Some(stop)) => {
            let counts = report.counts();
            return Ok(Outcome {
                status: report.finish(Some(stop)).map_err(unwritten)?,
                crash: None,
                counts,
            });
        }
        Err(Failure::Crash(crash)) => return Ok(Outcome::crashed(crash.message)),
        Err(Failure::Write(error)) => return Err(unwritten(error)),
        Err(Failure::TreeBin) => return Err(Error::Metric(mates::TREE_BIN.to_owned())),
    }
    let temp = TempDir::new(opts.tmp_dirs.first().map(PathBuf::as_path), "validate-sam");
    let coordinate = opened.sort_order == SortOrder::Coordinate;
    let mut steps = Steps {
        sort: SortChecker::new(opened.sort_order, &opened.header.header),
        read_groups: ReadGroups::from_model(&opened.header.header),
        empty_dictionary: opened.header.header.sequences.is_empty(),
        dictionary: opened.dictionary,
        quality: QualityChecks::new(),
        mates: Some(PairMap::new(coordinate, &temp)),
        skip_mates: opts.skip_mate_validation,
        reference,
        bisulfite: opts.bisulfite,
    };
    let bam = matches!(input, Input::Bam(_));
    let dictionary = steps.dictionary.clone();
    let walked = match input {
        Input::Bam(mut reader) => walk(&mut steps, &mut reader, &mut report),
        Input::Sam(mut reader) => walk(&mut steps, &mut reader, &mut report),
        Input::Cram(input) => {
            cram_input::walk_cram(input, opts.reference.as_deref(), &mut steps, &mut report)
        }
    };
    let stopped = match walked.map_err(unwritten)? {
        Walked::Crashed(message) => return Ok(Outcome::crashed(message)),
        Walked::TreeBin => return Err(Error::Metric(mates::TREE_BIN.to_owned())),
        Walked::Finished(stopped) => stopped,
    };
    // `exhaustivelyTestIndex` (SamFileValidator 240 to 250, R35): after the
    // pairs, only when nothing stopped the run; `doWork` sets `VALIDATE_INDEX`
    // false for SAM text and CRAM. Its `addError` may raise the stop.
    let stopped = match stopped {
        None if bam && opts.validate_index => match index::find(&opts.input) {
            Some((path, kind)) => match index::check(&opts.input, &path, kind, &dictionary) {
                Ok(Some(message)) => report
                    .add(ValidationError::new(
                        Type::INVALID_INDEX_FILE_POINTER,
                        message,
                    ))
                    .map_err(unwritten)?,
                Ok(None) => None,
                Err(crash) => return Ok(Outcome::crashed(crash.message)),
            },
            None => None,
        },
        stopped => stopped,
    };
    let counts = report.counts();
    Ok(Outcome {
        status: report.finish(stopped).map_err(unwritten)?,
        crash: None,
        counts,
    })
}

/// How `validateSamFile` ended.
enum Walked {
    /// The walk and the pair pass ran, or `MAX_OUTPUT` stopped them.
    Finished(Option<Stop>),
    /// An exception escaped: Picard's -1, with its message.
    Crashed(String),
    /// A pending-mate map would hold a tree bin (ruling R25): exit 1.
    TreeBin,
}

/// What stops a record's steps besides `MAX_OUTPUT`.
pub enum Failure {
    /// A Java exception out of a lazy decode or a rule.
    Crash(Crash),
    /// The report could not be written.
    Write(io::Error),
    /// A pending-mate map would hold a tree bin.
    TreeBin,
}

impl From<io::Error> for Failure {
    fn from(error: io::Error) -> Self {
        Failure::Write(error)
    }
}

impl From<Crash> for Failure {
    fn from(crash: Crash) -> Self {
        Failure::Crash(crash)
    }
}

/// The records of an input, as the walk reads them.
trait Records {
    type Record: ValidatorRecord;
    fn next_event(&mut self) -> Event<Self::Record>;
    /// The records handed on so far.
    fn count(&self) -> u64;
}

impl Records for Reader {
    type Record = LenientRecord;

    fn next_event(&mut self) -> Event {
        Reader::next_event(self)
    }

    fn count(&self) -> u64 {
        Reader::count(self)
    }
}

impl Records for TextReader {
    type Record = crate::sam_text::TextRecord;

    fn next_event(&mut self) -> Event<Self::Record> {
        TextReader::next_event(self)
    }

    fn count(&self) -> u64 {
        TextReader::count(self)
    }
}

/// The per-record steps of `validateSamRecordsAndQualityFormat` and the pair
/// pass, and the state they carry.
struct Steps<'d> {
    dictionary: Dictionary,
    /// `orderChecker`: the header's sort order and the last record read.
    sort: SortChecker,
    read_groups: ReadGroups,
    /// `sequenceDictionaryEmptyAndNoWarningEmitted`: the header's dictionary
    /// is empty and its line not yet written.
    empty_dictionary: bool,
    quality: QualityChecks,
    /// `pairEndInfoByName`; taken by the pair pass.
    mates: Option<PairMap<'d>>,
    /// `SKIP_MATE_VALIDATION`: the mate CIGAR checks run, the map stays empty.
    skip_mates: bool,
    /// `refFileWalker`: `REFERENCE_SEQUENCE`, when given.
    reference: Option<Walker>,
    /// `IS_BISULFITE_SEQUENCED`.
    bisulfite: bool,
}

/// `addError` of each CIGAR error of `record` as a rule hands it on, with
/// the record's name and number; a stop or a write failure breaks the walk.
fn adder<'a, R: ValidatorRecord>(
    report: &'a mut Report<'_>,
    record: &'a R,
    number: u64,
) -> impl FnMut(Type, &str, u64) -> ControlFlow<io::Result<Stop>> + 'a {
    move |kind, message, times| {
        let name = record.name().map(<[u8]>::to_vec).unwrap_or_default();
        let error = ValidationError::new(kind, message).named(name).at(number);
        match report.add_times(error, times) {
            Ok(None) => ControlFlow::Continue(()),
            Ok(Some(stop)) => ControlFlow::Break(Ok(stop)),
            Err(error) => ControlFlow::Break(Err(error)),
        }
    }
}

/// What an [`adder`] walk ended with.
fn settle(flow: ControlFlow<io::Result<Stop>>) -> std::result::Result<Option<Stop>, Failure> {
    match flow {
        ControlFlow::Continue(()) => Ok(None),
        ControlFlow::Break(Ok(stop)) => Ok(Some(stop)),
        ControlFlow::Break(Err(error)) => Err(Failure::Write(error)),
    }
}

/// `addError` of each `(type, message)` with the record's name and number,
/// in order, up to a stop.
fn add_all(
    report: &mut Report,
    record: &impl ValidatorRecord,
    number: u64,
    errors: impl IntoIterator<Item = (Type, String)>,
) -> std::result::Result<Option<Stop>, Failure> {
    for (kind, message) in errors {
        let error = ValidationError::new(kind, message)
            .named(record.name()?)
            .at(number);
        if let Some(stop) = report.add(error)? {
            return Ok(Some(stop));
        }
    }
    Ok(None)
}

/// The BAM code of a CIGAR operator (`MIDNSHP=X`).
fn op_code(op: reader::CigarOp) -> u8 {
    use reader::CigarOp;
    match op {
        CigarOp::M => 0,
        CigarOp::I => 1,
        CigarOp::D => 2,
        CigarOp::N => 3,
        CigarOp::S => 4,
        CigarOp::H => 5,
        CigarOp::P => 6,
        CigarOp::Eq => 7,
        CigarOp::X => 8,
    }
}

/// `SAMUtils.getMateCigarString`, `getStringAttribute(MC)`: a tag of
/// another type throws `SAMException`.
fn mate_cigar_text(tags: &[reader::Tag<'_>]) -> std::result::Result<Option<Vec<u8>>, Crash> {
    let class = match tags.iter().find(|t| &t.name == b"MC").map(|t| &t.value) {
        None => return Ok(None),
        Some(TagValue::Text(text)) => return Ok(Some(text.to_vec())),
        Some(TagValue::Char(_)) => "java.lang.Character",
        Some(TagValue::Int(_)) => "java.lang.Integer",
        Some(TagValue::Long(_)) => "java.lang.Long",
        Some(TagValue::Float(_)) => "java.lang.Float",
        Some(TagValue::Hex(_)) | Some(TagValue::Array { .. }) => "an array",
    };
    Err(Crash {
        message: format!("Value for tag MC is not a String: class {class}"),
        in_loop: false,
        swallowable: false,
    })
}

impl Steps<'_> {
    /// One record's steps, in htsjdk's order (spec-rules section 2): the
    /// quality detector's add, `isValid`, `validateMateFields`, the sort order
    /// (W30), the read group (W30), `validateCigar`, the NM tag (W30), E2 and
    /// U2 (W30), the tags (W30), the validator's empty dictionary (W30),
    /// `QUALITY_NOT_STORED`. `number` is the record's 1-based number. The NM
    /// step runs on a mapped record whose CIGAR step raised nothing; a
    /// `SAMException` out of it (a `MAX_OUTPUT` stop among them) is
    /// swallowed when the sort check failed.
    ///
    /// `isValid` decodes the tags of every BAM record (`getAttribute(RG)`),
    /// so a tag that does not decode fails inside it and loses its errors;
    /// the read group step after it (`getReadGroup`) decodes nothing more.
    fn record<R: ValidatorRecord>(
        &mut self,
        record: &R,
        number: u64,
        report: &mut Report,
    ) -> std::result::Result<Option<Stop>, Failure> {
        let quals = record.qualities()?;
        self.quality.detector(quals)?;
        let view = record.view(quals);
        let errors = rules::record::is_valid(&view, &self.dictionary, &self.read_groups)?;
        for (kind, message) in errors {
            let error = ValidationError::new(kind, message)
                .named(record.name()?)
                .at(number);
            if let Some(stop) = report.add(error)? {
                return Ok(Some(stop));
            }
        }
        let flag = record.flag();
        if mates::takes_part(flag)
            && let Some(stop) = self.mate_fields(record, &view, number, report)?
        {
            return Ok(Some(stop));
        }
        let duplicate = |libraries: &sam_order::Libraries| {
            let raw = record.raw()?;
            sam_order::DuplicateKey::of(&raw, libraries)
                .map(sam_order::DuplicateKey::into_owned)
                .map_err(|error| Crash::other(error.to_string()))
        };
        let sorted = match self.sort.check(&view, record.name(), duplicate)? {
            None => true,
            Some((kind, message)) => {
                let error = ValidationError::new(kind, message)
                    .named(record.name()?)
                    .at(number);
                if let Some(stop) = report.add(error)? {
                    return Ok(Some(stop));
                }
                false
            }
        };
        if let Some(stop) = self.read_group(record, &view, report)? {
            return Ok(Some(stop));
        }
        // `cigarIsValid`: no error from the CIGAR step, an ignored one
        // included (it counts before `addError` drops it).
        let mut cigar_errors = false;
        if flag & UNMAPPED == 0 {
            let mut add = adder(report, record, number);
            let flow = rules::cigar::validate_cigar_with(
                &view,
                &self.dictionary,
                &mut |kind, message, times| {
                    cigar_errors = true;
                    add(kind, message, times)
                },
            )?;
            if let Some(stop) = settle(flow)? {
                return Ok(Some(stop));
            }
        }
        if !cigar_errors && flag & UNMAPPED == 0 {
            // `catch (SAMException e)`, rethrown on a record in order:
            // `MaxOutputExceededException` is a `SAMException` too, so a
            // stop at an NM line of a record out of order is swallowed and
            // the walk goes on (Picard 3.5.0 probe, `MAX_OUTPUT=4` on
            // `r_all_steps`: five lines). The reference walker's throws are
            // swallowed the same way (`reference.rs`). A `RuntimeException`
            // is never swallowed.
            match self.nm_step(record, &view, number, report) {
                Ok(None) => {}
                Ok(Some(stop)) if sorted => return Ok(Some(stop)),
                Ok(Some(_)) => {}
                Err(Failure::Crash(crash)) if crash.swallowable && !sorted => {}
                Err(failure) => return Err(failure),
            }
        }
        let tags = record.tags()?;
        let tag = |name: &[u8; 2]| tags.iter().find(|t| &t.name == name).map(|t| &t.value);
        let bases = record.bases()?.unwrap_or_default();
        let secondary = rules::secondary::e2_errors(&bases, tag(b"E2"))?;
        if let Some(stop) = add_all(report, record, number, secondary)? {
            return Ok(Some(stop));
        }
        let u2 = rules::secondary::u2_error(bases.len(), tag(b"U2"))?;
        if let Some(stop) = add_all(report, record, number, u2)? {
            return Ok(Some(stop));
        }
        let tag_errors = rules::tags::validate_tags(&tags);
        if let Some(stop) = add_all(report, record, number, tag_errors)? {
            return Ok(Some(stop));
        }
        if self.empty_dictionary && flag & UNMAPPED == 0 {
            self.empty_dictionary = false;
            let error = ValidationError::new(
                Type::MISSING_SEQUENCE_DICTIONARY,
                "Sequence dictionary is empty",
            );
            if let Some(stop) = report.add(error)? {
                return Ok(Some(stop));
            }
        }
        if let Some((kind, message)) = self.quality.not_stored(quals) {
            let error = ValidationError::new(kind, message)
                .named(record.name()?)
                .at(number);
            if let Some(stop) = report.add(error)? {
                return Ok(Some(stop));
            }
        }
        Ok(None)
    }

    /// `validateNmTag` on a mapped record: `getIntegerAttribute(NM)` and
    /// `MISSING_TAG_NM`; with `REFERENCE_SEQUENCE`, the walker's contig of
    /// the record's reference and `calculateSamNmTag` against the tag
    /// (`INVALID_TAG_NM`). The walker's throws and a `countMismatches`
    /// failure are swallowable `SAMException`s.
    fn nm_step<R: ValidatorRecord>(
        &mut self,
        record: &R,
        view: &impl RecordView,
        number: u64,
        report: &mut Report,
    ) -> std::result::Result<Option<Stop>, Failure> {
        let tag = match read_nm(&record.tags()?)? {
            NmTag::Missing => {
                let (kind, message) = rules::nm::MISSING;
                return add_all(report, record, number, [(kind, message.to_owned())]);
            }
            NmTag::Value(tag) => tag,
        };
        let Some(walker) = self.reference.as_mut() else {
            return Ok(None);
        };
        let reference = walker.get(record.ref_id())?;
        let cigar: Vec<(u32, u8)> = view
            .cigar()?
            .iter()
            .map(|e| (e.len, op_code(e.op)))
            .collect();
        let read = record.bases()?.unwrap_or_default();
        let actual = crate::set_nm_md_and_uq_tags::sam_nm(
            &cigar,
            &read,
            reference,
            view.pos(),
            record.flag() & rules::record::REVERSE != 0,
            self.bisulfite,
        )
        .map_err(|_| Crash {
            message: format!(
                "Exception counting mismatches for read {}",
                rules::latin1(record.name().unwrap_or_default())
            ),
            in_loop: false,
            swallowable: true,
        })?;
        if tag == actual {
            return Ok(None);
        }
        let message = format!(
            "NM tag (nucleotide differences) in file [{tag}] does not match reality [{actual}]"
        );
        add_all(report, record, number, [(Type::INVALID_TAG_NM, message)])
    }

    /// `validateReadGroup`: `getReadGroup()` is null for a record without an
    /// `RG` and for an ID the header lacks, so both give
    /// `RECORD_MISSING_READ_GROUP`, with the name and no record number. The
    /// `RG` cast already ran in `isValid`; it throws there for a tag that is
    /// not a `String`.
    fn read_group(
        &self,
        record: &impl ValidatorRecord,
        view: &impl RecordView,
        report: &mut Report,
    ) -> std::result::Result<Option<Stop>, Failure> {
        let found = view.rg()?.is_some_and(|id| self.read_groups.contains(&id));
        if found {
            return Ok(None);
        }
        let error = ValidationError::new(
            Type::RECORD_MISSING_READ_GROUP,
            "A record is missing a read group",
        )
        .named(record.name()?);
        Ok(report.add(error)?)
    }

    /// `validateMateFields` of a paired primary record: `validateMateCigar`,
    /// then, unless `SKIP_MATE_VALIDATION`, the waiting end of its name
    /// taken (`remove` by its reference) and checked against it, or the
    /// record put to wait (by its mate's reference).
    fn mate_fields<R: ValidatorRecord>(
        &mut self,
        record: &R,
        view: &impl RecordView,
        number: u64,
        report: &mut Report,
    ) -> std::result::Result<Option<Stop>, Failure> {
        let mc = mate_cigar_text(&record.tags()?)?;
        let flow = rules::mate_cigar::validate_mate_cigar_with(
            view,
            mc.as_deref(),
            &self.dictionary,
            &mut adder(report, record, number),
        )?;
        if let Some(stop) = settle(flow)? {
            return Ok(Some(stop));
        }
        if self.skip_mates {
            return Ok(None);
        }
        let name = record.name()?;
        let map = self
            .mates
            .as_mut()
            .expect("the pair map until the pair pass");
        let stored = map.remove(record.ref_id(), name)?;
        let current = PairEndInfo::new(view, mc.as_deref(), number)?;
        match stored {
            None => map.put(record.mate_ref_id(), name, current)?,
            Some(stored) => {
                for error in validate_mates(&stored, &current, name) {
                    if let Some(stop) = report.add(error)? {
                        return Ok(Some(stop));
                    }
                }
            }
        }
        Ok(None)
    }

    /// `validateUnmatchedPairs`, after the walk or a cut block.
    fn unmatched_pairs(
        &mut self,
        report: &mut Report,
    ) -> std::result::Result<Option<Stop>, Failure> {
        match self.mates.take() {
            Some(map) => map.sweep(report),
            None => Ok(None),
        }
    }
}

/// `validateSamRecordsAndQualityFormat` then `validateUnmatchedPairs`. A
/// `SAMFormatException` prints `SAMFormatException on record <count>1`, where
/// `count` is the records validated so far, and ends the run; any other
/// exception ends it with no line; a cut block adds `File is truncated` and
/// goes on to the pairs.
fn walk<S: Records>(
    steps: &mut Steps<'_>,
    reader: &mut S,
    report: &mut Report,
) -> io::Result<Walked> {
    loop {
        match reader.next_event() {
            Event::Record(record) => {
                let number = reader.count();
                match steps.record(&record, number, report) {
                    Ok(None) => {}
                    Ok(Some(stop)) => return Ok(Walked::Finished(Some(stop))),
                    Err(Failure::Write(error)) => return Err(error),
                    Err(Failure::TreeBin) => return Ok(Walked::TreeBin),
                    Err(Failure::Crash(crash)) => {
                        if crash.in_loop {
                            report.write_crash_line(number - 1)?;
                        }
                        return Ok(Walked::Crashed(crash.message));
                    }
                }
            }
            Event::End => break,
            Event::Truncated => {
                let truncated = ValidationError::new(Type::TRUNCATED_FILE, "File is truncated");
                if let Some(stop) = report.add(truncated)? {
                    return Ok(Walked::Finished(Some(stop)));
                }
                break;
            }
            Event::FormatError(crash) => {
                report.write_crash_line(reader.count())?;
                return Ok(Walked::Crashed(crash.message));
            }
            Event::Fatal(crash) => return Ok(Walked::Crashed(crash.message)),
        }
    }
    match steps.unmatched_pairs(report) {
        Ok(stopped) => Ok(Walked::Finished(stopped)),
        Err(Failure::Write(error)) => Err(error),
        Err(Failure::TreeBin) => Ok(Walked::TreeBin),
        Err(Failure::Crash(crash)) => Ok(Walked::Crashed(crash.message)),
    }
}
