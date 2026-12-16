//! What `SamFileValidator.addError` does with an error, and what the validator
//! prints at the end: the counts by type, `IGNORE` and `IGNORE_WARNINGS`, the
//! `MODE=VERBOSE` line per error with its `MAX_OUTPUT` stop, the
//! `MODE=SUMMARY` table, `No errors found`, and `doWork`'s exit status.

use std::io::{self, Write};

use super::types::{Severity, Type, ValidationError};

/// `ValidateSamFile.MODE`, with `MAX_OUTPUT` for `VERBOSE`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// One line per error, flushed when raised; the run stops once the count
    /// of errors reaches `max_output` (`setVerbose(true, MAX_OUTPUT)`).
    Verbose { max_output: i32 },
    /// The table after the walk; no stop (`setVerbose(false, 0)`).
    Summary,
}

/// Why the walk ended early.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// `MaxOutputExceededException`: the error count reached `MAX_OUTPUT`.
    MaxOutput,
}

/// The validator's counts and its output.
pub struct Report<'w> {
    out: &'w mut dyn Write,
    mode: Mode,
    ignored: [bool; 68],
    ignore_warnings: bool,
    /// `errorsByType`, by ordinal.
    counts: [u64; 68],
    /// `errorsByType.getCount()`.
    total: u64,
    errors: u64,
    warnings: u64,
}

impl<'w> Report<'w> {
    pub fn new(out: &'w mut dyn Write, mode: Mode, ignore: &[Type], ignore_warnings: bool) -> Self {
        let mut ignored = [false; 68];
        for kind in ignore {
            ignored[kind.ordinal()] = true;
        }
        Self {
            out,
            mode,
            ignored,
            ignore_warnings,
            counts: [0; 68],
            total: 0,
            errors: 0,
            warnings: 0,
        }
    }

    /// `addError`: an ignored type, or a warning under `IGNORE_WARNINGS`, is
    /// dropped uncounted. Otherwise the error is counted; in `VERBOSE` its line
    /// is written and flushed, and [`Stop::MaxOutput`] comes back once the
    /// count of every error so far, warnings included, reaches `MAX_OUTPUT`.
    pub fn add(&mut self, error: ValidationError) -> io::Result<Option<Stop>> {
        if self.ignored[error.kind.ordinal()] {
            return Ok(None);
        }
        match error.kind.severity() {
            Severity::Warning if self.ignore_warnings => return Ok(None),
            Severity::Warning => self.warnings += 1,
            Severity::Error => self.errors += 1,
        }
        self.counts[error.kind.ordinal()] += 1;
        self.total += 1;
        if let Mode::Verbose { max_output } = self.mode {
            error.write_line(self.out)?;
            self.out.flush()?;
            if i64::try_from(self.total).unwrap_or(i64::MAX) >= i64::from(max_output) {
                return Ok(Some(Stop::MaxOutput));
            }
        }
        Ok(None)
    }

    /// Whether an error of `kind` would be written: `VERBOSE`, and the type
    /// neither in `IGNORE` nor a warning under `IGNORE_WARNINGS`. A caller
    /// builds a costly message only then.
    pub fn writes(&self, kind: Type) -> bool {
        matches!(self.mode, Mode::Verbose { .. })
            && !self.ignored[kind.ordinal()]
            && !(self.ignore_warnings && kind.severity() == Severity::Warning)
    }

    /// Whether `addError` drops `error` uncounted: its type in `IGNORE`, or
    /// a warning under `IGNORE_WARNINGS`.
    fn dropped(&self, error: &ValidationError) -> bool {
        self.ignored[error.kind.ordinal()]
            || (self.ignore_warnings && error.kind.severity() == Severity::Warning)
    }

    /// [`Report::add`] of `times` copies of `error`: nothing for a dropped
    /// error; in `VERBOSE` a line each up to the `MAX_OUTPUT` stop; in
    /// `SUMMARY`, where no line is written and nothing stops, one step.
    pub fn add_times(&mut self, error: ValidationError, times: u64) -> io::Result<Option<Stop>> {
        if times == 0 || self.dropped(&error) {
            return Ok(None);
        }
        if let Mode::Verbose { max_output } = self.mode {
            // `add` stops once the count reaches `MAX_OUTPUT`, after at
            // least one line.
            let room =
                (i64::from(max_output) - i64::try_from(self.total).unwrap_or(i64::MAX)).max(1);
            for _ in 0..times.min(room as u64) {
                if let Some(stop) = self.add(error.clone())? {
                    return Ok(Some(stop));
                }
            }
            return Ok(None);
        }
        match error.kind.severity() {
            Severity::Warning => self.warnings += times,
            Severity::Error => self.errors += times,
        }
        self.counts[error.kind.ordinal()] += times;
        self.total += times;
        Ok(None)
    }

    /// The line `validateSamRecordsAndQualityFormat` prints before it rethrows
    /// a `SAMFormatException`: `"SAMFormatException on record " +
    /// progress.getCount() + 1`, Java string concatenation, so a count of 2
    /// prints `21`.
    pub fn write_crash_line(&mut self, count: u64) -> io::Result<()> {
        writeln!(self.out, "SAMFormatException on record {count}1")?;
        self.out.flush()
    }

    /// The types counted and their counts, in the order of the `SUMMARY`
    /// table (`SEVERITY:TYPE` in byte order).
    pub fn counts(&self) -> Vec<(Type, u64)> {
        let mut rows: Vec<(Type, u64)> = Type::ALL
            .into_iter()
            .filter(|kind| self.counts[kind.ordinal()] > 0)
            .map(|kind| (kind, self.counts[kind.ordinal()]))
            .collect();
        rows.sort_by(|a, b| {
            a.0.histogram_string()
                .as_bytes()
                .cmp(b.0.histogram_string().as_bytes())
        });
        rows
    }

    /// Errors counted so far.
    pub fn errors(&self) -> u64 {
        self.errors
    }

    /// Warnings counted so far.
    pub fn warnings(&self) -> u64 {
        self.warnings
    }

    /// `doWork`'s return from the counts: 0 nothing counted, 1 warnings only,
    /// 2 errors and warnings, 3 errors only.
    pub fn status(&self) -> i32 {
        match (self.errors, self.warnings) {
            (0, 0) => 0,
            (0, _) => 1,
            (_, 0) => 3,
            _ => 2,
        }
    }

    /// The end of a walk that threw nothing but `MaxOutputExceededException`:
    /// after a stop, `Maximum output of [N] errors reached.`; else
    /// `No errors found` when nothing was counted, and in `SUMMARY` the
    /// table of the counts. Returns [`Report::status`].
    pub fn finish(mut self, stopped: Option<Stop>) -> io::Result<i32> {
        let status = self.status();
        match (stopped, self.mode) {
            (Some(Stop::MaxOutput), Mode::Verbose { max_output }) => {
                writeln!(self.out, "Maximum output of [{max_output}] errors reached.")?;
            }
            _ if self.total == 0 => self.out.write_all(b"No errors found\n")?,
            (_, Mode::Summary) => self.write_summary()?,
            _ => {}
        }
        self.out.flush()?;
        Ok(status)
    }

    /// `MetricsFile.write` of one `Histogram<String>` and nothing else: two
    /// empty lines (no header, no metrics), the histogram's class line and
    /// labels, one row per type in `TreeMap` order of `SEVERITY:TYPE` (byte
    /// order: every key is ASCII), the count through `FormatUtil`, and an
    /// empty line.
    fn write_summary(&mut self) -> io::Result<()> {
        let mut rows: Vec<(String, u64)> = Type::ALL
            .into_iter()
            .filter(|kind| self.counts[kind.ordinal()] > 0)
            .map(|kind| (kind.histogram_string(), self.counts[kind.ordinal()]))
            .collect();
        rows.sort_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()));
        let mut text = String::from("\n\n## HISTOGRAM\tjava.lang.String\nError Type\tCount\n");
        for (key, count) in rows {
            // The histogram holds doubles: a count past 2^53 prints as the
            // double Java holds.
            let value = crate::metrics_file::format_double(count as f64);
            text.push_str(&format!("{key}\t{value}\n"));
        }
        text.push('\n');
        self.out.write_all(text.as_bytes())
    }
}
