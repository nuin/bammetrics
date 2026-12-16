//! `ExtractSequences`, mirroring Picard 3.5.0 `picard.reference.ExtractSequences`:
//! the bases of each interval of an interval list, written as a FASTA.
//!
//! Picard reads `INTERVAL_LIST` with `IntervalList.fromFile`
//! ([`IntervalList::read`]), opens `REFERENCE_SEQUENCE` through
//! `ReferenceSequenceFileFactory` ([`indexed_fasta::open`]) and, when the
//! reference has a `.dict`, requires the list's dictionary to equal it
//! (`assertSequenceDictionariesEqual`: same size, each `@SQ` the same
//! sequence). Then, for each interval in file order (no sort, no merge,
//! duplicates repeat), it takes `getSubsequenceAt(contig, start, end)`,
//! reverse-complements a negative-strand interval (`SequenceUtil`: only
//! `ACGTacgt` change; `N`, IUPAC codes and every other byte stay, case is
//! kept) and writes `>name`, the bases wrapped every `LINE_LENGTH`
//! ([`crate::fasta_writer`], [`Empty::BlankLine`]) and a line end. A
//! zero-length interval gives the name line and an empty line.
//!
//! A reference without `.fai` is not an error until the first interval
//! is read; a list with no interval gives an empty file. Without a
//! `.dict` the list's dictionary is not compared and each contig is found
//! by name in the `.fai`.
//!
//! Where this differs from Picard (KNOWN_DIFFERENCES.md):
//!
//! - A failed run leaves no `OUTPUT`: the file is written under a
//!   temporary name and renamed once complete. Picard leaves a file of the
//!   bytes its 128 KiB buffer flushed, empty for a run of less output.
//! - `OUTPUT` named like an input (`INTERVAL_LIST`, the reference and its
//!   index files) is refused before any file is opened, by device and
//!   inode. A name ending in `.gz`, `.gzip` or `.bfq` is written as BGZF,
//!   where Picard writes plain gzip; both inflate to the same bytes.
//! - A negative-strand interval is read last piece first, one
//!   [`indexed_fasta::CHUNK`] at a time, so no interval is held whole.
//! - `Header::same_as` compares names even when both `M5` values are
//!   equal (docs/07 interval layer); Picard compares names only when the
//!   two records do not both hold an `M5`.
//!
//! The Python function returns one row: the number of sequences written.

use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::fasta_writer::{Empty, FastaRecordWriter};
use crate::indexed_fasta::{self, Opened};
use crate::interval_ops::{self, Header, IntervalList};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{Invocation, Opt, Tool};

pub const TOOL: Tool = Tool {
    name: "ExtractSequences",
    summary: "writes the bases of each interval of an interval list as a FASTA record named \
              by the interval, in file order, a negative-strand interval reverse-complemented \
              (ACGT only), wrapped every LINE_LENGTH bases. Returns one row: the number of \
              sequences written.",
    options: &[
        Opt::path(
            &["INTERVAL_LIST"],
            "The interval list whose intervals are extracted; its dictionary must equal the \
             reference's .dict when there is one.",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The FASTA file to write (BGZF when its name ends in .gz, .gzip or .bfq).",
        )
        .written()
        .required(),
        Opt::int(
            &["LINE_LENGTH"],
            "Bases per line (default 80). A negative value wraps at its absolute value; 0 \
             fails at the second base of a sequence.",
        ),
        crate::registry::REFERENCE_OPTION.required(),
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        Opt::rejected(&["GA4GH_CLIENT_SECRETS"]),
        crate::registry::STRINGENCY_NO_RECORDS,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The column of the one row returned to Python.
pub const COLUMNS: [&str; 1] = ["sequences"];

/// `File.getAbsolutePath()`: the working directory in front of a relative
/// path, nothing resolved or normalized.
fn absolute(path: &Path) -> PathBuf {
    std::env::current_dir().map_or_else(|_| path.to_path_buf(), |dir| dir.join(path))
}

/// `SequenceDictionaryUtils.assertSequenceDictionariesEqual` of the list
/// and the reference, with its `PicardException` wording. A malformed `M5`
/// is the uncaught `NumberFormatException`.
fn check_dictionaries(
    list: &IntervalList,
    reference: Option<&Header>,
    names: [&Path; 2],
) -> Result<()> {
    let Some(reference) = reference else {
        return Ok(());
    };
    check_dictionary_pair(
        &list.header,
        reference,
        [
            &absolute(names[0]).display().to_string(),
            &absolute(names[1]).display().to_string(),
        ],
    )
}

/// `SequenceDictionaryUtils.assertSequenceDictionariesEqual(first,
/// names[0], second, names[1])`: the `PicardException` naming both
/// sources, caused by htsjdk's first difference. `BaitDesigner` passes the
/// reference first, `ExtractSequences` the list.
pub(crate) fn check_dictionary_pair(
    first: &Header,
    second: &Header,
    names: [&str; 2],
) -> Result<()> {
    match first.assert_same_dictionary(second) {
        Ok(()) => Ok(()),
        Err(cause) if cause.starts_with("Sequence") => Err(Error::Metric(format!(
            "picard.PicardException: Sequence dictionary for ({}) does not match sequence \
             dictionary for ({})\nCaused by: {cause}",
            names[0], names[1]
        ))),
        Err(exception) => Err(Error::Metric(format!(
            "java.lang.NumberFormatException: {exception}"
        ))),
    }
}

/// Write the FASTA of `list`'s intervals from `fasta`; the count of
/// sequences.
fn extract(
    list: &IntervalList,
    fasta: &mut Opened,
    reference: &Path,
    line_length: i32,
    out: &mut dyn std::io::Write,
    output: &Path,
) -> Result<i64> {
    let mut writer = FastaRecordWriter::new(out, output, line_length, Empty::BlankLine);
    let mut count = 0;
    for interval in &list.intervals {
        let name = &list.header.sequences[interval.contig].name;
        let fasta = match fasta {
            Opened::Indexed(fasta) => fasta,
            Opened::Unindexed { .. } => {
                return Err(Error::Metric(format!(
                    "java.lang.UnsupportedOperationException: Index does not appear to exist \
                     for {}.  samtools faidx can be used to create an index",
                    absolute(reference).display()
                )));
            }
        };
        let index = fasta.find(name).ok_or_else(|| {
            Error::Metric(format!(
                "htsjdk.samtools.SAMException: Unable to find entry for contig: {name}"
            ))
        })?;
        writer.begin(interval.name.as_deref().unwrap_or("."))?;
        let negative = interval.negative_strand;
        let mut written = Ok(());
        fasta.subsequence(
            index,
            i64::from(interval.start),
            i64::from(interval.end),
            negative,
            |piece| {
                if written.is_ok() {
                    written = if negative {
                        writer.bases(&crate::sequence::reverse_complement(piece))
                    } else {
                        writer.bases(piece)
                    };
                }
            },
        )?;
        written?;
        writer.end()?;
        count += 1;
    }
    Ok(count)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let line_length = match inv.get("LINE_LENGTH") {
        None => 80,
        Some(text) => crate::java::parse_integer(text, 32)
            .map_err(|message| Error::Usage(format!("LINE_LENGTH={text}: {message}")))?
            as i32,
    };
    let missing = |name: &str| Error::Usage(format!("ExtractSequences: {name} is required"));
    let list_path = PathBuf::from(
        inv.get("INTERVAL_LIST")
            .ok_or_else(|| missing("INTERVAL_LIST"))?,
    );
    let reference = PathBuf::from(
        inv.get("REFERENCE_SEQUENCE")
            .ok_or_else(|| missing("REFERENCE_SEQUENCE (R)"))?,
    );
    let output = PathBuf::from(inv.get("OUTPUT").ok_or_else(|| missing("OUTPUT (O)"))?);
    let mut inputs = indexed_fasta::files_read(&reference);
    inputs.push(list_path.clone());
    interval_ops::check_target(&output, &inputs)?;
    let list = IntervalList::read(&list_path)?;
    let mut fasta = indexed_fasta::open(&reference)?;
    let dictionary = match &fasta {
        Opened::Indexed(indexed) => indexed.dictionary(),
        Opened::Unindexed { dictionary } => dictionary.as_ref(),
    };
    check_dictionaries(&list, dictionary, [&list_path, &reference])?;
    let mut count = 0;
    interval_ops::write_text(&output, &inputs, |out| {
        count = extract(&list, &mut fasta, &reference, line_length, out, &output)?;
        Ok(())
    })?;
    let rows = vec![vec![Value::Int(count)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

#[cfg(test)]
mod tests;
