//! A chain run from its argv, as plain values: the Python `chain` and
//! the embedding library build their results from [`Finished`].

use bammetrics_core::metrics_file::MetricsDoc;

use super::python as table;
use super::{Asked, Outcome, StepStatus, VERB, execute, parse, plan_text, prepare, sample_name};
use crate::error::VerbError;

/// One step of a chain after the run.
#[derive(Clone, Debug, PartialEq)]
pub struct Stage {
    /// Its place in the chain, from 1.
    pub number: usize,
    /// The verb as the command spells it: `insert-size`, or `write`.
    pub verb: String,
    /// `transform`, `tap`, `write`, `split` or `materialize`.
    pub role: String,
    /// [`status_name`] of how it ended.
    pub status: String,
    /// Why a step that is not `ok` ended as it did.
    pub error: Option<String>,
    /// The stream it reads: `in`, or the name a transform in front left.
    pub reads: String,
    /// The stream a transform leaves (`marked`); `None` otherwise.
    pub leaves: Option<String>,
    /// The segment it ran in, from 1.
    pub segment: usize,
    /// The files it wrote, in write order.
    pub files: Vec<String>,
    /// A transform's record counts; `None` for a tap and for `write`.
    pub records_in: Option<u64>,
    pub records_out: Option<u64>,
    pub changed: Option<u64>,
}

impl Stage {
    /// `step 2 (insert-size)`, as every message of the command names it.
    pub fn label(&self) -> String {
        format!("step {} ({})", self.number, self.verb)
    }

    /// [`Stage::error`], or nothing.
    pub fn cause(&self) -> &str {
        self.error.as_deref().unwrap_or_default()
    }
}

/// How a step ended, as `Stage.status` names it: `ok`, `failed`,
/// `stopped` (another step of its segment failed), `not_run` (a step in
/// front of it failed) or `skipped` (resumed).
pub fn status_name(status: StepStatus) -> &'static str {
    match status {
        StepStatus::Ok => "ok",
        StepStatus::Failed => "failed",
        StepStatus::Stopped => "stopped",
        StepStatus::NotRun => "not_run",
        StepStatus::Skipped => "skipped",
    }
}

/// A finished chain as plain values. `plan` holds the plan text of
/// `--dry-run` (or the help text): nothing ran, and every other field is
/// empty.
#[derive(Clone, Debug, Default)]
pub struct Finished {
    pub plan: Option<String>,
    pub sample: String,
    pub prefix: String,
    /// Every file written: each step's in step order, then the chain's.
    pub files: Vec<String>,
    /// `PREFIX.manifest.json` of a run that resumes, keeps a stream or
    /// ends in qc.
    pub manifest: Option<String>,
    /// The command's exit code: 1 when a step failed, 10 or 11 from a qc
    /// step's verdict.
    pub code: u8,
    pub stages: Vec<Stage>,
    /// `(key, parsed file)` of every metrics file written.
    pub metrics: Vec<(String, MetricsDoc)>,
}

/// `key` when no file has it, else `key#N` with the step's number: two
/// taps of one tool on one stream keep both files.
fn free_key(taken: &[(String, MetricsDoc)], key: String, number: usize) -> String {
    if taken.iter().any(|(other, _)| *other == key) {
        format!("{key}#{number}")
    } else {
        key
    }
}

/// The values of a finished run, with every metrics file read back.
pub fn finished(outcome: &Outcome) -> Result<Finished, VerbError> {
    let chain = &outcome.chain;
    let mut stages = Vec::with_capacity(outcome.steps.len());
    let mut metrics = Vec::new();
    let mut files = Vec::new();
    for (step, planned) in outcome.steps.iter().zip(&chain.steps) {
        let written: Vec<String> = step
            .files
            .iter()
            .map(|file| file.path.display().to_string())
            .collect();
        for file in step.files.iter().filter(|file| file.kind == "metrics") {
            let doc = MetricsDoc::read(&file.path).map_err(|e| VerbError::core(VERB, &e))?;
            let key = table::metric_key(chain, planned, &file.path);
            metrics.push((free_key(&metrics, key, step.number), doc));
        }
        files.extend(written.iter().cloned());
        stages.push(Stage {
            number: step.number,
            verb: planned.verb.to_owned(),
            role: planned.role.name().to_owned(),
            status: status_name(step.status).to_owned(),
            error: step.error.clone(),
            reads: planned.reads.clone(),
            leaves: planned.leaves.clone(),
            segment: planned.segment,
            files: written,
            records_in: step.counters.map(|c| c.records_in),
            records_out: step.counters.map(|c| c.records_out),
            changed: step.counters.map(|c| c.changed),
        });
    }
    files.extend(outcome.files.iter().map(|f| f.path.display().to_string()));
    Ok(Finished {
        plan: None,
        sample: sample_name(chain),
        prefix: chain.prefix.display().to_string(),
        files,
        manifest: chain.manifest.as_ref().map(|m| m.display().to_string()),
        code: outcome.code,
        stages,
        metrics,
    })
}

/// The command `bammetrics chain ARGV` without printing: parse, prepare,
/// then the plan text or the run with every file written.
pub fn run_argv(argv: &[String]) -> Result<Finished, VerbError> {
    let plan = |text: String| Finished {
        plan: Some(text),
        ..Finished::default()
    };
    let (spec, dry_run) = match parse(argv)? {
        Asked::Chain { spec, dry_run } => (spec, dry_run),
        Asked::Help(text) => return Ok(plan(text)),
    };
    let chain = prepare(&spec)?;
    if dry_run {
        return plan_text(&chain).map(plan);
    }
    let outcome = execute(chain)?;
    finished(&outcome)
}
