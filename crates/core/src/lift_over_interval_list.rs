//! `LiftOverIntervalList`, mirroring Picard 3.5.0
//! (`picard.util.LiftOverIntervalList`) over the chain reader
//! [`crate::liftover`] and the interval layer [`crate::interval_ops`].
//!
//! The steps of `doWork`, in order (error priority follows it): `INPUT`,
//! `SEQUENCE_DICTIONARY` and `CHAIN` must be readable, `OUTPUT` and `REJECT`
//! writable; the chain file is read and validated; `INPUT` is read; the
//! dictionary of `SEQUENCE_DICTIONARY` is extracted and every chain's target
//! must be in it; each interval is lifted in file order (an interval no
//! chain, or more than one, holds `MIN_LIFTOVER_PCT` of goes to `REJECT`);
//! `OUTPUT` is the lifted intervals sorted under the dictionary's header,
//! `REJECT` the rejected intervals in input order under the input's header.
//! Nothing is uniqued or merged. Both files are written whole before the
//! exit status 1 of a run that rejected an interval (the Picard face and
//! the verb; Python returns the rows).
//!
//! The log lines are Picard's, without the timestamp field:
//! `LEVEL\tClass\tmessage` (`LiftOverIntervalList`, `LiftOver`), filtered by
//! `VERBOSITY`. The summary is one message of two lines, as Picard logs it.
//!
//! Departures (docs/07): an `OUTPUT` or `REJECT` that is `INPUT`, `CHAIN`,
//! `SEQUENCE_DICTIONARY` or the other output is refused before any file is
//! made; both files are written as one set through `AtomicFile`, so a
//! failed run leaves neither and keeps an earlier file; a gzip name is
//! BGZF; a chain is searched by block ends, not walked.

use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::compare_metrics::JavaFile;
use crate::error::{Error, Result};
use crate::interval_ops::{
    Header, Interval, IntervalList, ListFile, Sequence, SortOrder, write_lists,
};
use crate::java;
use crate::liftover::{ChainSet, Lifter, Query};
use crate::metric::{MetricsOutput, RowSource, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Status, Tool};

pub const TOOL: Tool = Tool {
    name: "LiftOverIntervalList",
    summary: "one row per lifted interval (contig, start, end, strand, name), sorted under the \
              dictionary of SEQUENCE_DICTIONARY; OUTPUT gets the interval list and REJECT the \
              intervals no chain lifted. The command line exits 1 when any interval was \
              rejected.",
    options: &[
        Opt::path(&["INPUT", "I"], "The interval list to lift.").required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The lifted interval list, sorted, with the header of SEQUENCE_DICTIONARY.",
        )
        .required()
        .written(),
        Opt::path(
            &["SEQUENCE_DICTIONARY", "SD"],
            "A .dict, FASTA with its .dict, SAM, BAM, CRAM, VCF or interval list whose \
             dictionary is the target's.",
        )
        .required(),
        Opt::path(
            &["CHAIN"],
            "The UCSC chain file; a name ending .gz, .gzip or .bfq is gunzipped.",
        )
        .required(),
        Opt::float(
            &["MIN_LIFTOVER_PCT"],
            "The fraction (0 to 1) of an interval's bases a chain must map (default 0.95).",
        ),
        Opt::path(
            &["REJECT"],
            "The intervals that could not be lifted, as an interval list in input order; \
             written, header only if none, whenever given.",
        )
        .written(),
        Opt::text(
            &["VERBOSITY"],
            "ERROR drops the INFO and WARNING log lines, WARNING the INFO lines (default INFO).",
        ),
        Opt::ignored_int(
            &["COMPRESSION_LEVEL"],
            "a .gz list is written as BGZF at the default level",
        ),
        Opt::ignored_bool(&["USE_JDK_DEFLATER"], "no JDK codec"),
        Opt::ignored_bool(&["USE_JDK_INFLATER"], "no JDK codec"),
        registry::REFERENCE_NOT_DECODED,
        registry::STRINGENCY_NO_RECORDS,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        Opt::rejected(&["GA4GH_CLIENT_SECRETS"]),
    ],
    run: run_tool,
    collector: None,
    status: Some(status),
};

/// The columns of the rows Python gets.
pub const COLUMNS: [&str; 5] = ["contig", "start", "end", "strand", "name"];

/// `LiftOver.DEFAULT_LIFTOVER_MINMATCH`.
const DEFAULT_MIN_MATCH: f64 = 0.95;

const TOOL_CLASS: &str = "LiftOverIntervalList";
const LIFT_CLASS: &str = "LiftOver";

/// A log level; the order is Picard's (`ERROR` lowest).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    Error,
    Warning,
    Info,
}

impl Level {
    pub fn name(self) -> &'static str {
        match self {
            Level::Error => "ERROR",
            Level::Warning => "WARNING",
            Level::Info => "INFO",
        }
    }
}

struct Options {
    input: PathBuf,
    output: PathBuf,
    dictionary: PathBuf,
    chain: PathBuf,
    min_match: f64,
    reject: Option<PathBuf>,
    verbosity: Level,
}

fn required(inv: &Invocation, name: &str) -> Result<PathBuf> {
    inv.get(name)
        .filter(|v| *v != "null")
        .map(PathBuf::from)
        .ok_or_else(|| Error::Usage(format!("{name} is required")))
}

impl Options {
    fn from_invocation(inv: &Invocation) -> Result<Self> {
        let min_match = match inv.get("MIN_LIFTOVER_PCT") {
            None => DEFAULT_MIN_MATCH,
            Some(text) => java::parse_double(text)
                .map_err(|_| Error::Usage(format!("MIN_LIFTOVER_PCT={text}: not a valid value")))?,
        };
        let verbosity = match inv.get("VERBOSITY") {
            None | Some("INFO" | "DEBUG") => Level::Info,
            Some("WARNING") => Level::Warning,
            Some("ERROR") => Level::Error,
            Some(other) => {
                return Err(Error::Usage(format!(
                    "VERBOSITY={other}: one of ERROR, WARNING, INFO, DEBUG"
                )));
            }
        };
        Ok(Self {
            input: required(inv, "INPUT")?,
            output: required(inv, "OUTPUT")?,
            dictionary: required(inv, "SEQUENCE_DICTIONARY")?,
            chain: required(inv, "CHAIN")?,
            min_match,
            reject: inv
                .get("REJECT")
                .filter(|v| *v != "null")
                .map(PathBuf::from),
            verbosity,
        })
    }
}

/// `IOUtil.assertFileIsWritable`.
fn assert_writable(path: &Path) -> Result<()> {
    use std::os::unix::fs::PermissionsExt;
    let file = JavaFile::new(&path.to_string_lossy());
    let abs = Path::new(&file.absolute);
    let fail = |why: &str| {
        Err(Error::Metric(format!(
            "Cannot write file: {}. {why}",
            file.absolute
        )))
    };
    if abs.is_dir() {
        return Err(Error::Metric(format!(
            "Cannot write file because it is a directory: {}",
            file.absolute
        )));
    }
    if abs.exists() {
        if std::fs::OpenOptions::new().write(true).open(abs).is_err() {
            return Err(Error::Metric(format!(
                "File exists but is not writable: {}",
                file.absolute
            )));
        }
        return Ok(());
    }
    let parent = abs.parent().map(Path::to_path_buf).unwrap_or_default();
    match std::fs::metadata(&parent) {
        Err(_) => fail("Neither file nor parent directory exist."),
        Ok(m) if !m.is_dir() => fail("File does not exist and parent is not a directory."),
        Ok(m) if m.permissions().mode() & 0o222 == 0 => {
            fail("File does not exist and parent directory is not writable..")
        }
        Ok(_) => Ok(()),
    }
}

/// An output that is an input or the other output, refused before any file
/// is made.
fn check_distinct(opts: &Options) -> Result<()> {
    let inputs = [&opts.input, &opts.dictionary, &opts.chain];
    let outputs = std::iter::once(&opts.output).chain(opts.reject.as_ref());
    for output in outputs {
        if inputs
            .iter()
            .any(|i| crate::mark_duplicates::same_file(i, output))
        {
            return Err(Error::Usage(format!(
                "{} is an input; writing it would destroy it",
                output.display()
            )));
        }
    }
    if let Some(reject) = &opts.reject
        && crate::mark_duplicates::same_file(reject, &opts.output)
    {
        return Err(Error::Usage(format!(
            "REJECT {} is OUTPUT too; one file cannot hold both",
            reject.display()
        )));
    }
    Ok(())
}

/// What a run leaves: the rows and the counts.
pub struct Lift {
    pub output: ToolOutput,
    pub rejected: usize,
}

impl Lift {
    /// Picard's exit code: 1 when any interval was rejected.
    pub fn status(&self) -> u8 {
        u8::from(self.rejected > 0)
    }
}

/// The summary message of `doWork`: two lines, the second with no prefix.
fn summary(rejected: usize, count: usize, rejected_bases: i64, bases: i64) -> String {
    let intervals = f64::from(100 * (rejected as i32)) / count as f64;
    let base_pct = (100 * rejected_bases) as f64 / bases as f64;
    format!(
        "Liftover Complete. \n{rejected} of {count} intervals failed ({}%) to liftover, \
         encompassing {rejected_bases} of {bases} bases ({}%).",
        java::format_general(intervals, 6),
        java::format_general(base_pct, 6),
    )
}

/// The target header: `new SAMFileHeader(extractDictionary(SD))`.
pub(crate) fn target_header(
    sequences: Vec<crate::bed_to_interval_list::Sequence>,
    path: &Path,
) -> Result<Header> {
    let mut out = Vec::with_capacity(sequences.len());
    for entry in sequences {
        let length = i32::try_from(entry.length).map_err(|_| Error::Intervals {
            path: path.to_path_buf(),
            message: format!("For input string: \"{}\"", entry.length),
        })?;
        let mut sequence = Sequence::new(&entry.name, length);
        sequence.attributes = entry
            .other_fields
            .iter()
            .map(|f| match f.split_once(':') {
                Some((k, v)) => (k.to_owned(), v.to_owned()),
                None => (f.clone(), String::new()),
            })
            .collect();
        out.push(sequence);
    }
    Ok(Header::new(out))
}

/// Run the tool: the steps of `doWork`. Each log line goes to `log` as
/// level, class and message; every file is written before `Ok`.
pub fn lift(inv: &Invocation, log: &mut dyn FnMut(Level, &str, &str)) -> Result<Lift> {
    let opts = Options::from_invocation(inv)?;
    let mut say = |level: Level, class: &str, message: &str| {
        if level <= opts.verbosity {
            log(level, class, message);
        }
    };
    for path in [&opts.input, &opts.dictionary, &opts.chain] {
        crate::merge_ped_into_vcf::assert_readable(path)?;
    }
    assert_writable(&opts.output)?;
    if let Some(reject) = &opts.reject {
        assert_writable(reject)?;
    }
    check_distinct(&opts)?;

    let chains = ChainSet::read(&opts.chain)?;
    let list = IntervalList::read(&opts.input)?;
    let bases = list.base_count();
    say(
        Level::Info,
        TOOL_CLASS,
        &format!(
            "Lifting over {} intervals, encompassing {bases} bases.",
            list.len()
        ),
    );
    let sequences = crate::update_vcf_sequence_dictionary::extract_dictionary(
        &opts.dictionary,
        inv.stringency()?,
        false,
    )?
    .ok_or_else(|| Error::Metric("java.lang.NullPointerException".to_owned()))?;
    let mut header = target_header(sequences, &opts.dictionary)?;
    chains.validate_to_sequences(|name| header.sequence_index(name).is_some())?;

    let pending: RefCell<Vec<String>> = RefCell::new(Vec::new());
    let mut lifter = Lifter::new(&chains, |line: &str| {
        pending.borrow_mut().push(line.to_owned())
    });
    let mut lifted: Vec<Interval> = Vec::new();
    let mut rejected: Vec<Interval> = Vec::new();
    let mut rejected_bases = 0i64;
    for interval in &list.intervals {
        let query = Query {
            contig: list.contig_name(interval),
            start: interval.start,
            end: interval.end,
            negative: interval.negative_strand,
            name: Some(interval.name.as_deref().unwrap_or(".")),
        };
        let result = lifter.lift(&query, opts.min_match);
        for line in pending.borrow_mut().drain(..) {
            say(Level::Info, LIFT_CLASS, &line);
        }
        match result? {
            Some(to) => lifted.push(Interval {
                contig: header
                    .sequence_index(&to.contig)
                    .expect("validate_to_sequences checked every chain target"),
                start: to.start,
                end: to.end,
                negative_strand: to.negative,
                name: interval.name.clone(),
            }),
            None => {
                rejected_bases += i64::from(interval.length());
                rejected.push(interval.clone());
                say(
                    Level::Warning,
                    TOOL_CLASS,
                    &format!(
                        "Liftover failed for {}:{}-{}\t{}\t{} (len {})",
                        query.contig,
                        interval.start,
                        interval.end,
                        if interval.negative_strand { '-' } else { '+' },
                        interval.name.as_deref().unwrap_or("."),
                        interval.length()
                    ),
                );
                for partial in lifter.diagnostic(&query)? {
                    say(Level::Info, TOOL_CLASS, &partial);
                }
            }
        }
    }
    drop(lifter);

    header.set_sort_order(SortOrder::Coordinate);
    let sorted = IntervalList {
        header,
        intervals: lifted,
    }
    .into_sorted();
    let mut files = vec![ListFile {
        header: &sorted.header,
        intervals: &sorted.intervals,
        path: &opts.output,
    }];
    if let Some(path) = &opts.reject {
        files.push(ListFile {
            header: &list.header,
            intervals: &rejected,
            path,
        });
    }
    let inputs = [
        opts.input.clone(),
        opts.dictionary.clone(),
        opts.chain.clone(),
    ];
    write_lists(&files, &inputs)?;
    say(
        Level::Info,
        TOOL_CLASS,
        &summary(rejected.len(), list.len(), rejected_bases, bases),
    );

    let rejected_count = rejected.len();
    let mut file = MetricsOutput::text(&COLUMNS, Vec::new(), String::new());
    file.source = Some(Arc::new(Rows(sorted)));
    Ok(Lift {
        output: file.into(),
        rejected: rejected_count,
    })
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    Ok(lift(inv, &mut |_, _, _| {})?.output)
}

/// The Picard face: the log lines on standard error, Picard's exit code.
pub fn run_cli(args: &[String]) -> Result<u8> {
    Ok(status(&TOOL.parse(args)?)?.code)
}

/// The Picard face without printing: each log line goes through
/// [`crate::log::note`] as `LEVEL\tClass\tmessage`.
fn status(inv: &Invocation) -> Result<Status> {
    for note in &inv.notes {
        crate::note!("bammetrics: {note}");
    }
    let lift = lift(inv, &mut |level, class, message| {
        crate::note!("{}\t{class}\t{message}", level.name());
    })?;
    Ok(Status {
        code: lift.status(),
        output: lift.output,
        stdout: None,
        usage: false,
    })
}

/// The rows Python gets: the lifted intervals in output order.
#[derive(Debug)]
struct Rows(IntervalList);

impl RowSource for Rows {
    fn len(&self) -> usize {
        self.0.len()
    }

    fn each(&self, row: &mut dyn FnMut(&[Value]) -> std::io::Result<()>) -> std::io::Result<()> {
        for interval in &self.0.intervals {
            row(&[
                Value::Str(self.0.contig_name(interval).to_owned()),
                Value::Int(i64::from(interval.start)),
                Value::Int(i64::from(interval.end)),
                Value::Str(if interval.negative_strand { "-" } else { "+" }.to_owned()),
                interval.name.clone().map_or(Value::Null, Value::Str),
            ])?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
