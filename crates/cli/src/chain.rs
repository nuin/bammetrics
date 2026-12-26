//! `bammetrics chain` (docs/chaining.md): several steps on one BAM in one
//! process. Records move from step to step in memory, with no shell pipe
//! and no intermediate file.
//!
//! ```text
//! bammetrics chain [OPTIONS] BAM + STEP [STEP OPTIONS] [+ STEP ...]
//! bammetrics chain --plan FILE [OPTIONS] [BAM]
//! ```
//!
//! The chain's options and its source come first. Every `+` starts a
//! step. A step is a tool verb with a stage (a transform: it changes the
//! records later steps see), a one-pass tool verb (a tap: it reads the
//! records of its position and changes nothing), or `write [PATH]` (a tap
//! that writes those records as a BAM). Each step is parsed by its verb's
//! own flags, so kebab flags, `--PICARD_KEY`, `KEY=VALUE` and did-you-mean
//! work per step.
//!
//! The pieces, in the order a run uses them:
//! * [`args`]: the command line into a [`Spec`].
//! * [`planfile`]: a TOML plan file into the same [`Spec`].
//! * [`prepare`]: a [`Spec`] into a [`Chain`]. Every usage error is found
//!   here, before the first read: nothing is opened for records and
//!   nothing is written.
//! * [`claims`]: the files the steps write and the files the chain reads
//!   (the plan file among them), by device and inode: two steps never
//!   write one file and no step writes an input.
//! * [`describe`]: the plan text of `--dry-run` and of the `plan` verb.
//! * [`run`]: [`execute`], which runs a [`Chain`] through
//!   [`bammetrics_core::stage::run_chain`], writes every file and returns
//!   the [`Outcome`] with one [`StepOutcome`] per step.
//! * [`python`]: the keyword tables of the Python `chain` and `step`, and
//!   their `bammetrics.pyi` entries.
//! * [`keywords`]: keyword values into the argv of a chain and its steps.
//! * [`result`]: [`result::run_argv`], a run from its argv as plain values.
//!
//! A caller that is not the command line builds a [`Spec`], calls
//! [`prepare`] and then [`execute`]. The Python module spells the argv of
//! its keywords, so [`parse`] builds its [`Spec`].

mod args;
mod bare;
mod claims;
mod describe;
mod keep;
pub mod keywords;
pub(crate) mod lock;
mod planfile;
mod planner;
mod prepare;
pub mod python;
mod qc_step;
pub mod recipes;
mod resolve;
pub mod result;
mod resume;
mod run;

use crate::error::VerbError;

pub use args::{Asked, global_flags, help, parse, step_flags, step_help, write_flags};
pub use describe::text as plan_text;
pub use planfile::{parse as parse_plan, read as read_plan};
pub use planner::bytes_or_why;
pub(crate) use prepare::role_of;
pub use prepare::{Chain, Planned, PlannedFile, PrefixOrigin, Role, prepare};
pub use resolve::DICTIONARY_DEFAULTS;
pub use run::{
    Outcome, StepOutcome, StepStatus, Written, execute, notes_before, sample_name, summary,
};

/// The verb.
pub const VERB: &str = "chain";
/// The argument that starts a step.
pub const STEP: &str = "+";
/// The step that is not a tool verb.
pub const WRITE: &str = "write";
/// The last step that evaluates a preset and writes the report.
pub const QC: &str = "qc";

/// A chain as asked for: the source, the chain's options and the steps,
/// each still as text. The command line and a plan file both make one.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Spec {
    /// The BAM or CRAM, or `-` for standard input.
    pub source: Option<String>,
    /// The FASTA a CRAM is decoded with, handed to every step that reads
    /// a reference and names none.
    pub reference: Option<String>,
    /// The output prefix of every step that names no file of its own.
    pub prefix: Option<String>,
    pub threads: Option<usize>,
    /// Where a transform spills and a piped source is copied.
    pub tmp_dir: Option<String>,
    /// The `--format` list (`picard,json`) of every step without its own.
    pub formats: Option<String>,
    /// The `--also` list (`csv,markdown`).
    pub also: Option<String>,
    /// The sample name of the json and jsonl forms.
    pub sample: Option<String>,
    pub quiet: bool,
    pub verbose: bool,
    /// Run a chain of taps through the stage executor in place of the
    /// shared read of `qc`, to measure the executor.
    pub stage_executor: bool,
    /// The plan file the chain was read from. The chain reads it, so no
    /// step may write it.
    pub plan_file: Option<String>,
    pub steps: Vec<StepSpec>,
    /// `--sort-memory`: the bytes a sort step holds, as given (`2G`).
    pub sort_memory: Option<String>,
    /// `--force-space`: run when the estimate exceeds the free space.
    pub force_space: bool,
    /// `--validation-stringency`: how a SAM text source is checked.
    pub stringency: Option<String>,
    /// The free bytes the planner assumes in every directory, in place of
    /// the file system's answer (a test hook, not in `--help`).
    pub free_space: Option<u64>,
    /// `--no-config`: leave the user config file unread
    /// ([`crate::config`]).
    pub no_config: bool,
    /// The recipe whose `-o` must name the BAM it writes.
    pub recipe_bam: Option<String>,
    /// The files the chain was read from beside the plan file: the user
    /// config file and a user recipe. No step may write one.
    pub reads: Vec<String>,
    /// `--resume`: skip the steps `PREFIX.manifest.json` proves done.
    pub resume: bool,
    /// Lines printed before the run unless `--quiet`: what a recipe set
    /// that the command line did not.
    pub notes: Vec<String>,
}

/// One step as asked for: its verb and its own arguments.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct StepSpec {
    /// A tool verb (`insert-size`), its Picard class, or `write`.
    pub verb: String,
    /// The step's arguments, in any spelling its verb takes.
    pub args: Vec<String>,
    /// Where a plan file names the step (`plan.toml:12`), for errors.
    pub origin: Option<String>,
}

impl StepSpec {
    pub fn new(verb: &str, args: &[&str]) -> Self {
        Self {
            verb: verb.to_owned(),
            args: args.iter().map(|a| (*a).to_owned()).collect(),
            origin: None,
        }
    }
}

/// The hint of the error for an empty output prefix, which would name
/// hidden files (`.insert_size_metrics`) in the working directory.
pub(crate) const EMPTY_PREFIX_HINT: &str =
    "leave the prefix out and the files go to ./ plus the source name";

/// A usage error of the chain itself.
pub(crate) fn usage(what: impl Into<String>) -> VerbError {
    VerbError::usage(VERB, what)
}

/// The most bytes of a plan file: 1 MiB. The longer plan of the two in
/// docs/chaining.md (`tests/data/chain_taps.toml`) holds 839 bytes; a file
/// over the cap is no plan.
pub const PLAN_FILE_CAP: u64 = 1 << 20;

/// The most bytes of one metrics file `--also markdown` reads back: 64 MiB.
/// The report holds every table in memory at once.
pub const REPORT_FILE_CAP: u64 = 64 << 20;

/// The text of the file at `path`, read whole, when it holds at most `cap`
/// bytes. A longer file is a [`std::io::ErrorKind::FileTooLarge`] error
/// after `cap + 1` bytes, so no file a user names is read without a bound.
/// The length is not asked first: a pipe has none.
pub(crate) fn read_capped(path: &std::path::Path, cap: u64) -> std::io::Result<String> {
    use std::io::{Error, ErrorKind, Read as _};
    let mut bytes = Vec::new();
    std::fs::File::open(path)?
        .take(cap.saturating_add(1))
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > cap {
        let size = if cap >= 1 << 20 {
            format!("{} MiB", cap >> 20)
        } else {
            format!("{cap} bytes")
        };
        return Err(Error::new(
            ErrorKind::FileTooLarge,
            format!("larger than {size}"),
        ));
    }
    String::from_utf8(bytes).map_err(|e| Error::new(ErrorKind::InvalidData, e.utf8_error()))
}

/// True when the arguments of `plan` describe a chain: they hold a `+`
/// step or name a plan file. `plan` with `qc` arguments has neither.
pub fn is_chain(args: &[String]) -> bool {
    args.iter().any(|arg| {
        arg == STEP
            || arg == "--plan"
            || arg.starts_with("--plan=")
            || arg == "--recipe"
            || arg.starts_with("--recipe=")
    })
}

/// `bammetrics chain ARGS`: the exit code. 0 when every step finished, 1
/// when a step failed (the others still write their files), 2 for a usage
/// error (found before the first read).
pub fn run(args: &[String]) -> Result<u8, VerbError> {
    dispatch(args, false)
}

/// `bammetrics plan ARGS` for a chain: what `chain ARGS` would run.
pub fn run_plan(args: &[String]) -> Result<u8, VerbError> {
    dispatch(args, true)
}

fn dispatch(args: &[String], plan_only: bool) -> Result<u8, VerbError> {
    let (spec, dry_run) = match parse(args)? {
        Asked::Help(text) => {
            crate::events::print_stdout(&text);
            return Ok(0);
        }
        Asked::Chain { spec, dry_run } => (spec, dry_run),
    };
    let chain = prepare(&spec)?;
    if dry_run || plan_only {
        crate::events::print_stdout(&plan_text(&chain)?);
        return Ok(0);
    }
    run::command(chain)
}
