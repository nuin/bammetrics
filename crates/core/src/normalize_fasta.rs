//! `NormalizeFasta`, mirroring Picard 3.5.0 `picard.reference.NormalizeFasta`:
//! a FASTA rewritten with every sequence in lines of `LINE_LENGTH` bases
//! (default 100), the last line shorter, case and bases kept.
//!
//! Picard reads through htsjdk's `getReferenceSequenceFile(INPUT,
//! TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE)`, which picks one of two readers:
//!
//! - With `TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE=true` and a `.fai` (and a
//!   `.gzi` for BGZF) beside `INPUT`, the indexed reader: sequences in
//!   `.fai` order, names from the `.fai`, bases by its geometry
//!   ([`crate::indexed_fasta`]).
//! - Otherwise `FastaSequenceFile` ([`crate::fasta_reader`]): names from
//!   the header lines (cut at whitespace under the option), bases from the
//!   text. A `.dict` beside `INPUT` sets each sequence's known length: the
//!   read stops there, so a shorter entry cuts the sequence (and the rest
//!   must start a header or end the file) and a dictionary with fewer
//!   entries than the FASTA fails.
//!
//! A sequence of no base writes its name line alone and logs
//! `WARNING NormalizeFasta Sequence NAME contains 0 bases.` The writer is
//! [`crate::fasta_writer`] (Java's UTF-8 `Writer`, `|LINE_LENGTH|`, a
//! `LINE_LENGTH` of 0 failing at the second base).
//!
//! What bammetrics does differently: the FASTA is streamed, so no
//! sequence is held (Picard fails on 2^30 bases); an `OUTPUT` that names
//! an input by device and inode is refused (Picard compares absolute
//! names); a failed run leaves no `OUTPUT` (Picard leaves an empty or
//! partial file); a gzip `OUTPUT` is BGZF (Picard writes plain gzip). The
//! Python function returns one row per sequence: its name and bases.

use std::path::{Path, PathBuf};

use crate::compare_metrics::JavaFile;
use crate::error::{Error, Result};
use crate::fasta_reader::{FASTA_EXTENSIONS, FastaReader};
use crate::fasta_writer::{Empty, FastaRecordWriter};
use crate::indexed_fasta::{self, IndexedFasta, Opened};
use crate::interval_ops::write_text;
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Tool};

pub const TOOL: Tool = Tool {
    name: "NormalizeFasta",
    summary: "rewrites a FASTA with every sequence in lines of LINE_LENGTH bases (default 100), \
              the last line shorter, case kept; TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE cuts each \
              name at its first whitespace. A .dict beside INPUT sets each sequence's length \
              as Picard reads it. Returns one row per sequence: its name and bases.",
    options: &[
        Opt::path(
            &["OUTPUT", "O"],
            "The FASTA to write; gzip under .gz, .gzip or .bfq.",
        )
        .written(),
        Opt::int(
            &["LINE_LENGTH"],
            "Bases per output line (default 100). A negative value wraps at its absolute \
             value; 0 fails at the second base of a sequence.",
        ),
        Opt::bool(
            &["TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE"],
            "Cut each sequence name at its first whitespace (default false). With a .fai \
             beside INPUT, the names and sequences come from the .fai.",
        ),
        Opt::text(
            &["VERBOSITY"],
            "ERROR drops the warning of an empty sequence (default INFO).",
        ),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        Opt::rejected(&["GA4GH_CLIENT_SECRETS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The columns of the rows returned to Python, one per sequence.
pub const COLUMNS: [&str; 2] = ["sequence", "bases"];

/// Picard's default `LINE_LENGTH`.
pub const DEFAULT_LINE_LENGTH: i32 = 100;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub line_length: i32,
    pub truncate: bool,
    /// False under `VERBOSITY=ERROR`: the warning is dropped (`QUIET` does not drop it).
    pub warnings: bool,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let output = inv
            .get("OUTPUT")
            .ok_or_else(|| Error::Usage("NormalizeFasta: OUTPUT is required".to_owned()))?;
        let line_length = match inv.get("LINE_LENGTH") {
            None => DEFAULT_LINE_LENGTH,
            Some(text) => crate::java::parse_integer(text, 32)
                .map(|v| v as i32)
                .map_err(|_| {
                    Error::Usage(format!(
                        "LINE_LENGTH={text}: Problem constructing Integer from the string \
                         '{text}'"
                    ))
                })?,
        };
        let verbose = match inv.get("VERBOSITY") {
            None | Some("WARNING" | "INFO" | "DEBUG") => true,
            Some("ERROR") => false,
            Some(other) => {
                return Err(Error::Usage(format!(
                    "VERBOSITY={other}: one of ERROR, WARNING, INFO, DEBUG"
                )));
            }
        };
        Ok(Self {
            input: inv.input.clone(),
            output: PathBuf::from(output),
            line_length,
            truncate: inv.flag("TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE", false)?,
            warnings: verbose,
        })
    }
}

/// `IOUtil.assertFileIsReadable`.
pub(crate) fn assert_readable(path: &Path) -> Result<()> {
    let file = JavaFile::new(&path.to_string_lossy());
    let on_disk = Path::new(&file.absolute);
    let message = if !on_disk.exists() {
        "Cannot read non-existent file"
    } else if on_disk.is_dir() {
        "Cannot read file because it is a directory"
    } else if std::fs::File::open(on_disk).is_err() {
        "File exists but is not readable"
    } else {
        return Ok(());
    };
    Err(Error::Metric(format!("{message}: {}", file.uri())))
}

/// `IOUtil.assertFileIsWritable`, with htsjdk's messages.
pub(crate) fn assert_writable(path: &Path) -> Result<()> {
    let file = JavaFile::new(&path.to_string_lossy());
    let target = Path::new(&file.absolute);
    let fail = |message: String| Err(Error::Metric(message));
    if target.exists() {
        if target.is_dir() {
            return fail(format!(
                "Cannot write file because it is a directory: {}",
                file.absolute
            ));
        }
        if std::fs::OpenOptions::new()
            .write(true)
            .open(target)
            .is_err()
        {
            return fail(format!(
                "File exists but is not writable: {}",
                file.absolute
            ));
        }
        return Ok(());
    }
    let Some(parent) = target.parent() else {
        return Ok(());
    };
    if !parent.exists() {
        return fail(format!(
            "Cannot write file: {}. Neither file nor parent directory exist.",
            file.absolute
        ));
    }
    if !parent.is_dir() {
        return fail(format!(
            "Cannot write file: {}. File does not exist and parent is not a directory.",
            file.absolute
        ));
    }
    if std::fs::metadata(parent).is_ok_and(|m| m.permissions().readonly()) {
        return fail(format!(
            "Cannot write file: {}. File does not exist and parent directory is not writable..",
            file.absolute
        ));
    }
    Ok(())
}

fn warn(options: &Options, name: &str) {
    if options.warnings {
        crate::note!("WARNING\tNormalizeFasta\tSequence {name} contains 0 bases.");
    }
}

/// Hands each piece of bases to the writer and keeps the first error, which
/// the caller returns once the read of the sequence ends.
struct Sink<'a, 'w> {
    writer: &'a mut FastaRecordWriter<'w>,
    error: Option<Error>,
    count: u64,
}

impl Sink<'_, '_> {
    fn take(&mut self, bases: &[u8]) {
        self.count += bases.len() as u64;
        if self.error.is_none()
            && let Err(e) = self.writer.bases(bases)
        {
            self.error = Some(e);
        }
    }
}

/// `FastaSequenceFile` path: names from the header lines, each sequence cut
/// at the length of the `.dict` beside the FASTA.
fn normalize_text(
    options: &Options,
    out: &mut FastaRecordWriter<'_>,
) -> Result<Vec<(String, u64)>> {
    let lengths: Option<Vec<i64>> = indexed_fasta::dictionary_path(&options.input)?
        .map(|dict| indexed_fasta::read_dictionary(&dict))
        .transpose()?
        .filter(|header| !header.sequences.is_empty())
        .map(|header| {
            header
                .sequences
                .iter()
                .map(|s| i64::from(s.length))
                .collect()
        });
    let mut reader = FastaReader::open(&options.input, options.truncate)?;
    let mut written = Vec::new();
    while let Some(name) = reader.begin_sequence()? {
        let known = match &lengths {
            None => None,
            Some(lengths) => match lengths.get(written.len()) {
                Some(&length) => Some(u64::try_from(length).unwrap_or(0)),
                None => {
                    return Err(Error::Metric(
                        "java.lang.NullPointerException: Cannot invoke \
                         \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the \
                         return value of \
                         \"htsjdk.samtools.SAMSequenceDictionary.getSequence(int)\" is null"
                            .to_owned(),
                    ));
                }
            },
        };
        let bytes: Vec<u8> = name.chars().map(|c| c as u32 as u8).collect();
        out.begin_latin1(&bytes)?;
        let mut sink = Sink {
            writer: &mut *out,
            error: None,
            count: 0,
        };
        reader.sequence_bases(known, |bases| sink.take(bases))?;
        let (error, count) = (sink.error.take(), sink.count);
        if let Some(error) = error {
            return Err(error);
        }
        if out.end()? {
            warn(options, &name);
        }
        written.push((name, count));
    }
    Ok(written)
}

/// Indexed path: the `.fai`'s sequences in order.
fn normalize_indexed(
    options: &Options,
    mut fasta: IndexedFasta,
    out: &mut FastaRecordWriter<'_>,
) -> Result<Vec<(String, u64)>> {
    let mut written = Vec::new();
    for index in 0..fasta.entries().len() {
        let name = fasta.entries()[index].name.clone();
        out.begin(&name)?;
        let mut sink = Sink {
            writer: &mut *out,
            error: None,
            count: 0,
        };
        fasta.walk(index, |bases| sink.take(bases))?;
        let (error, count) = (sink.error.take(), sink.count);
        if let Some(error) = error {
            return Err(error);
        }
        if out.end()? {
            warn(options, &name);
        }
        written.push((name, count));
    }
    Ok(written)
}

/// Write the normalized FASTA to `options.output`; returns each sequence's
/// name and number of bases.
pub fn normalize(options: &Options) -> Result<Vec<(String, u64)>> {
    assert_readable(&options.input)?;
    assert_writable(&options.output)?;
    let input = JavaFile::new(&options.input.to_string_lossy());
    let output = JavaFile::new(&options.output.to_string_lossy());
    if input.absolute == output.absolute {
        return Err(Error::Metric(
            "Input and output cannot be the same file.".to_owned(),
        ));
    }
    let name = options
        .input
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if !FASTA_EXTENSIONS.iter().any(|e| name.ends_with(e)) {
        return Err(Error::Metric(format!(
            "File is not a supported reference file type: {}",
            input.absolute
        )));
    }
    let mut indexed = if options.truncate {
        match indexed_fasta::open(&options.input)? {
            Opened::Indexed(fasta) => Some(fasta),
            Opened::Unindexed { .. } => None,
        }
    } else {
        None
    };
    let files = indexed_fasta::files_read(&options.input);
    let mut result = Vec::new();
    write_text(&options.output, &files, |sink| {
        let mut writer =
            FastaRecordWriter::new(sink, &options.output, options.line_length, Empty::NameOnly);
        result = match indexed.take() {
            Some(fasta) => normalize_indexed(options, fasta, &mut writer)?,
            None => normalize_text(options, &mut writer)?,
        };
        Ok(())
    })?;
    Ok(result)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let options = Options::from_invocation(inv)?;
    let rows = normalize(&options)?
        .into_iter()
        .map(|(name, bases)| vec![Value::Str(name), Value::Int(bases as i64)])
        .collect();
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

#[cfg(test)]
mod tests;
