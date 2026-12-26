//! The Python faces of `bammetrics chain` (docs/python.md): `chain`,
//! `step`, and the `Step` and `Stage` classes. A call runs the command's
//! own code: the keywords spell the argv of the command
//! ([`bammetrics_cli::chain::python`]), the command's parser and
//! `prepare` check it, and `execute` writes the files the command writes.

use std::hash::{DefaultHasher, Hash, Hasher};

use bammetrics_cli::chain::keywords::{self, KwError, KwValue, StepArgv};
use bammetrics_cli::chain::result::{self, Finished, run_argv, status_name};
use bammetrics_cli::chain::{self as cli, StepStatus, VERB};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString, PyTuple};

use crate::doc_dict;
use crate::verbs::{self, Run, input_error, usage_error};

/// True for a list or a tuple: several values of one keyword.
fn is_listed(value: &Bound<'_, PyAny>) -> bool {
    value.is_instance_of::<PyList>() || value.is_instance_of::<PyTuple>()
}

/// A keyword value as the plain value the command's keyword builders take
/// ([`bammetrics_cli::chain::keywords`]): an `os.PathLike` as the text of
/// its path, a list or tuple as a list, an int too large for 64 bits as
/// its text, any other type by its name.
fn kw_value(value: &Bound<'_, PyAny>) -> PyResult<KwValue> {
    if value.is_none() {
        return Ok(KwValue::Null);
    }
    if value.is_instance_of::<PyBool>() {
        return Ok(KwValue::Bool(value.extract()?));
    }
    if value.is_instance_of::<PyInt>() {
        return Ok(value
            .extract::<i64>()
            .map_or_else(|_| KwValue::Text(value.to_string()), KwValue::Int));
    }
    if value.is_instance_of::<PyFloat>() {
        return Ok(KwValue::Float(value.extract()?));
    }
    if value.is_instance_of::<PyString>() || value.hasattr("__fspath__")? {
        return Ok(KwValue::Text(verbs::text(value)?));
    }
    if is_listed(value) {
        let items = value
            .try_iter()?
            .map(|item| kw_value(&item?))
            .collect::<PyResult<_>>()?;
        return Ok(KwValue::List(items));
    }
    Ok(KwValue::Other(value.get_type().name()?.to_string()))
}

/// The keywords of a call as `(name, value)` pairs, in the order given.
fn kw_pairs(options: Option<&Bound<'_, PyDict>>) -> PyResult<Vec<(String, KwValue)>> {
    options
        .into_iter()
        .flat_map(|o| o.iter())
        .map(|(key, value)| Ok((key.extract()?, kw_value(&value)?)))
        .collect()
}

/// The Python exception of a keyword that cannot be spelled.
fn kw_error(error: KwError) -> PyErr {
    match error {
        KwError::Usage(message) => usage_error(message),
        KwError::Type(message) => PyTypeError::new_err(message),
        KwError::Verb(error) => verbs::verb_error(&error),
    }
}

/// One step of a chain: a verb and its options, checked when it is made.
#[pyclass(module = "bammetrics", frozen)]
pub struct Step {
    /// The verb as the command spells it: `insert-size`, or `write`.
    #[pyo3(get)]
    verb: String,
    /// `transform`, `tap`, `write`, `split` or `materialize`.
    #[pyo3(get)]
    role: String,
    /// The options as the command takes them: `["--minimum-pct=0.1"]`.
    #[pyo3(get)]
    args: Vec<String>,
    /// The keywords as given, without those that were `None`; a list is
    /// kept as a tuple.
    options: Py<PyDict>,
}

/// A [`Step`] as pickle stores it: the verb and the keywords.
type StepState<'py> = (String, Bound<'py, PyDict>);

impl Step {
    /// `name` and `options` checked against the verb's keywords
    /// ([`keywords::step_argv`]).
    fn build(py: Python<'_>, name: &str, options: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        let StepArgv { verb, role, args } =
            keywords::step_argv(name, &kw_pairs(options)?).map_err(kw_error)?;
        let kept = PyDict::new(py);
        for (key, value) in options.into_iter().flat_map(|o| o.iter()) {
            if value.is_none() {
                continue;
            }
            if value.is_instance_of::<PyList>() {
                kept.set_item(
                    key,
                    PyTuple::new(py, value.try_iter()?.collect::<PyResult<Vec<_>>>()?)?,
                )?;
            } else {
                kept.set_item(key, value)?;
            }
        }
        Ok(Step {
            verb: verb.to_owned(),
            role: role.to_owned(),
            args,
            options: kept.unbind(),
        })
    }
}

#[pymethods]
impl Step {
    #[new]
    #[pyo3(signature = (verb, /, **options))]
    fn new(py: Python<'_>, verb: &str, options: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        Step::build(py, verb, options)
    }

    /// What pickle and copy rebuild from: the verb and the keywords.
    #[staticmethod]
    fn _restore(py: Python<'_>, verb: &str, options: &Bound<'_, PyDict>) -> PyResult<Self> {
        Step::build(py, verb, Some(options))
    }

    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<(Bound<'py, PyAny>, StepState<'py>)> {
        let step = slf.get();
        Ok((
            slf.get_type().getattr("_restore")?,
            (step.verb.clone(), step.options.bind(slf.py()).copy()?),
        ))
    }

    /// The keywords the step was made with, as a new dict.
    #[getter]
    fn options<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.options.bind(py).copy()
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        other
            .cast::<Step>()
            .is_ok_and(|other| other.get().verb == self.verb && other.get().args == self.args)
    }

    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        (&self.verb, &self.args).hash(&mut hasher);
        hasher.finish()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let mut text = format!("Step({:?}", self.verb);
        for (key, value) in self.options.bind(py).iter() {
            text.push_str(&format!(", {}={}", key.str()?, value.repr()?));
        }
        text.push(')');
        Ok(text)
    }
}

/// One step of chain(): a tool verb in snake case (insert_size), its Picard
/// class, or write. The keywords are those of the tool's function
/// (minimum_pct=0.1) without its input, plus output (the step's own file,
/// or prefix for a tool that writes several), format, panel on hs_metrics
/// (baits and targets in one file), and as_ and keep on a transform (the
/// name of the stream it leaves; keep=True writes it as PREFIX.STREAM.bam).
/// write takes output, index, md5, compression_level and output_format
/// ("bam" or "sam"). qc, the last step, takes preset, report, also, fail_on,
/// panel, ref_flat, strand, ribosomal_intervals, sex, all_plots, date,
/// pdf_font and page_size. An unknown verb or keyword raises UsageError
/// here, with the closest name; so does a float that is NaN or infinite, and
/// a list of texts with an item that is not a str.
//
// The docstring above is the stub's (tests/python/test_mirror.py compares
// them).
#[pyfunction]
#[pyo3(name = "step", signature = (verb, /, **options), text_signature = "(verb, /, **options)")]
pub fn py_step(py: Python<'_>, verb: &str, options: Option<&Bound<'_, PyDict>>) -> PyResult<Step> {
    Step::build(py, verb, options)
}

/// One step of a chain after the run.
#[pyclass(module = "bammetrics", get_all, frozen)]
#[derive(Clone)]
pub struct Stage {
    /// Its place in the chain, from 1.
    number: usize,
    /// The verb as the command spells it: `insert-size`, or `write`.
    verb: String,
    /// `transform`, `tap`, `write`, `split` or `materialize`.
    role: String,
    /// `ok`, `failed`, `stopped` (another step of its segment failed) or
    /// `not_run` (a step in front of it failed).
    status: String,
    /// Why a step that is not `ok` ended as it did.
    error: Option<String>,
    /// The stream it reads: `in`, or the name a transform in front left.
    reads: String,
    /// The stream a transform leaves (`marked`); `None` otherwise.
    leaves: Option<String>,
    /// The segment it ran in, from 1.
    segment: usize,
    /// The files it wrote, in write order.
    files: Vec<String>,
    /// A transform's record counts; `None` for a tap and for `write`.
    records_in: Option<u64>,
    records_out: Option<u64>,
    changed: Option<u64>,
}

impl From<&result::Stage> for Stage {
    fn from(stage: &result::Stage) -> Self {
        Stage {
            number: stage.number,
            verb: stage.verb.clone(),
            role: stage.role.clone(),
            status: stage.status.clone(),
            error: stage.error.clone(),
            reads: stage.reads.clone(),
            leaves: stage.leaves.clone(),
            segment: stage.segment,
            files: stage.files.clone(),
            records_in: stage.records_in,
            records_out: stage.records_out,
            changed: stage.changed,
        }
    }
}

/// The fields of a [`Stage`] in declaration order, as pickle stores them.
type StageState = (
    usize,
    String,
    String,
    String,
    Option<String>,
    String,
    Option<String>,
    usize,
    Vec<String>,
    Option<u64>,
    Option<u64>,
    Option<u64>,
);

#[pymethods]
impl Stage {
    #[staticmethod]
    fn _restore(state: StageState) -> Self {
        let (
            number,
            verb,
            role,
            status,
            error,
            reads,
            leaves,
            segment,
            files,
            records_in,
            records_out,
            changed,
        ) = state;
        Stage {
            number,
            verb,
            role,
            status,
            error,
            reads,
            leaves,
            segment,
            files,
            records_in,
            records_out,
            changed,
        }
    }

    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<(Bound<'py, PyAny>, (StageState,))> {
        let s = slf.get().clone();
        let state = (
            s.number,
            s.verb,
            s.role,
            s.status,
            s.error,
            s.reads,
            s.leaves,
            s.segment,
            s.files,
            s.records_in,
            s.records_out,
            s.changed,
        );
        Ok((slf.get_type().getattr("_restore")?, (state,)))
    }

    fn __repr__(&self) -> String {
        let mut text = format!(
            "Stage(number={}, verb={:?}, role={:?}, status={:?}",
            self.number, self.verb, self.role, self.status
        );
        if let (Some(read), Some(out), Some(changed)) =
            (self.records_in, self.records_out, self.changed)
        {
            text.push_str(&format!(
                ", records_in={read}, records_out={out}, changed={changed}"
            ));
        }
        text.push(')');
        text
    }
}

/// The steps of a call as `Step`s: each item a `Step` or a verb name.
fn steps_of<'py>(
    py: Python<'py>,
    steps: Option<&Bound<'py, PyAny>>,
) -> PyResult<Vec<Bound<'py, Step>>> {
    let Some(steps) = steps.filter(|steps| !steps.is_none()) else {
        return Ok(Vec::new());
    };
    let items: Vec<Bound<'py, PyAny>> = if is_listed(steps) {
        steps.try_iter()?.collect::<PyResult<_>>()?
    } else {
        vec![steps.clone()]
    };
    items
        .into_iter()
        .map(|item| {
            if let Ok(step) = item.cast::<Step>() {
                return Ok(step.clone());
            }
            if let Ok(name) = item.cast::<PyString>() {
                return Bound::new(py, Step::build(py, name.to_str()?, None)?);
            }
            Err(PyTypeError::new_err(format!(
                "bammetrics {VERB}: steps takes verb names and step(...) objects, not {}",
                item.get_type().name()?
            )))
        })
        .collect()
}

/// The argv the call spells: the chain's options, the source, then
/// `+ VERB OPTIONS` per step ([`keywords::chain_argv`]).
fn argv<'py>(
    py: Python<'py>,
    source: Option<&Bound<'py, PyAny>>,
    steps: Option<&Bound<'py, PyAny>>,
    options: Option<&Bound<'py, PyDict>>,
) -> PyResult<Vec<String>> {
    let source = source.map(kw_value).transpose()?;
    let mut argv =
        keywords::chain_argv(source.as_ref(), &[], &kw_pairs(options)?).map_err(kw_error)?;
    for step in steps_of(py, steps)? {
        let step = step.get();
        argv.push(cli::STEP.to_owned());
        argv.push(step.verb.clone());
        argv.extend(step.args.iter().cloned());
    }
    Ok(argv)
}

/// `InputError` for a run with a step that did not finish, with `.run`
/// set. The message names each step that failed by itself with its cause,
/// then counts the steps it halted; `Run.errors` holds every message.
fn failed_steps(py: Python<'_>, run: Py<Run>, done: &Finished) -> PyErr {
    let with_status = |status: StepStatus| {
        let name = status_name(status);
        done.stages.iter().filter(move |stage| stage.status == name)
    };
    let failed: Vec<String> = with_status(StepStatus::Failed)
        .map(|stage| format!("{}: {}", stage.label(), stage.cause()))
        .collect();
    let mut message = format!(
        "bammetrics {VERB}: {} step(s) failed: {}",
        failed.len(),
        failed.join("; ")
    );
    for (status, words) in [
        (StepStatus::Stopped, "stopped"),
        (StepStatus::NotRun, "not run"),
    ] {
        let count = with_status(status).count();
        if count > 0 {
            message.push_str(&format!("; {count} {words}"));
        }
    }
    let err = input_error(message);
    if let Err(e) = err.value(py).setattr("run", run) {
        return e;
    }
    err
}

/// The `Run` of a finished chain: no verdict; the manifest when the run
/// wrote one.
fn run_object(py: Python<'_>, done: &Finished) -> PyResult<Py<Run>> {
    let errors = PyDict::new(py);
    for stage in done.stages.iter().filter(|stage| stage.error.is_some()) {
        errors.set_item(stage.label(), stage.cause())?;
    }
    let metrics = PyDict::new(py);
    for (key, doc) in &done.metrics {
        metrics.set_item(key, doc_dict(py, doc)?)?;
    }
    let stages = done
        .stages
        .iter()
        .map(|stage| Py::new(py, Stage::from(stage)))
        .collect::<PyResult<_>>()?;
    Py::new(
        py,
        Run {
            sample: done.sample.clone(),
            prefix: done.prefix.clone(),
            files: done.files.clone(),
            manifest: done.manifest.clone(),
            exit_code: done.code,
            errors: errors.unbind(),
            metrics: metrics.unbind(),
            verdict: None,
            stages,
            inputs: Vec::new(),
            rust_verdict: None,
            all_plots: false,
            date: String::new(),
        },
    )
}

/// The chain on `argv` without the GIL ([`run_argv`]): the plan text, or
/// the `Run`. 10 and 11 are the qc step's verdict and a tap's own exit
/// code is its tool's, not a failed step: the Run holds the code.
fn run_call(py: Python<'_>, argv: Vec<String>) -> PyResult<Py<PyAny>> {
    let done = py
        .detach(move || crate::fresh_thread::run(move || run_argv(&argv)))?
        .map_err(|e| verbs::verb_error(&e))?;
    if let Some(text) = &done.plan {
        return Ok(PyString::new(py, text).into_any().unbind());
    }
    let run = run_object(py, &done)?;
    // A step that did not finish raises; a tool's own exit code
    // (CheckFingerprint) stays in Run.exit_code.
    let unfinished = done
        .stages
        .iter()
        .any(|stage| !matches!(stage.status.as_str(), "ok" | "skipped"));
    if done.code == 1 && unfinished {
        return Err(failed_steps(py, run, &done));
    }
    Ok(run.into_any())
}

/// bammetrics chain: several steps on one BAM in one process, the records
/// handed from step to step in memory. steps holds verb names (insert_size)
/// or step(...) objects, in order: mark_duplicates and sort_sam are
/// transforms, a one-pass tool is a tap on the records of its position,
/// write writes them as a BAM, or as SAM text for a .sam name or
/// output_format "sam". plan names a TOML plan file in place of steps; a keyword given
/// replaces the file's. Returns a Run: files, metrics (keyed by verb,
/// STREAM.verb in front of a transform) and stages (one Stage per step).
/// dry_run=True returns the plan text and runs nothing. resume=True skips
/// the steps PREFIX.manifest.json proves done. A failed step raises
/// InputError after the other steps wrote their files (its .run holds the
/// Run). output ending in .bam on a chain with a transform and no write step
/// adds write OUTPUT with its index and names the metrics files from OUTPUT
/// without .bam. recipe names a recipe in place of steps. config=False leaves
/// the user config file unread.
//
// Runs `chain::prepare` and `chain::execute` without the GIL. The text
// signature and the docstring above are the stub's
// (tests/python/test_mirror.py compares them).
#[pyfunction]
#[pyo3(
    name = "chain",
    signature = (source = None, steps = None, **options),
    text_signature = "(source=None, steps=None, *, output=None, reference=None, threads=None, \
                      tmp_dir=None, format=None, also=None, sample=None, sort_memory=None, \
                      force_space=None, validation_stringency=None, resume=None, plan=None, \
                      recipe=None, config=True, dry_run=False)"
)]
pub fn py_chain<'py>(
    py: Python<'py>,
    source: Option<&Bound<'py, PyAny>>,
    steps: Option<&Bound<'py, PyAny>>,
    options: Option<&Bound<'py, PyDict>>,
) -> PyResult<Py<PyAny>> {
    let argv = argv(py, source, steps, options)?;
    run_call(py, argv)
}

/// bammetrics recipe: run the named chain name (prep, qc-only, downsample, or
/// one of yours; bammetrics recipes lists them) on source, as bammetrics NAME
/// BAM does. set holds STEP.option values ({"downsample-sam.probability":
/// 0.1}); each replaces the recipe's value of that option. qc=True or
/// qc=step("qc", preset=...) adds qc as the last step: the verdict and the
/// report over the recipe's metrics. The keywords are those of chain()
/// (resume=True skips the steps the manifest proves done). Returns the Run of
/// chain(), or the plan text with dry_run=True.
//
// The argv of `chain(source, recipe=name, **options)` plus one
// `STEP.option=value` word per item of `set`, then `+ qc ...` for `qc`.
#[pyfunction]
#[pyo3(
    name = "recipe",
    signature = (name, source = None, *, set = None, qc = None, **options),
    text_signature = "(name, source=None, *, set=None, qc=None, config=True, dry_run=False, \
                      **options)"
)]
pub fn py_recipe<'py>(
    py: Python<'py>,
    name: &str,
    source: Option<&Bound<'py, PyAny>>,
    set: Option<&Bound<'py, PyDict>>,
    qc: Option<&Bound<'py, PyAny>>,
    options: Option<&Bound<'py, PyDict>>,
) -> PyResult<Py<PyAny>> {
    if options.is_some_and(|o| o.contains("recipe").unwrap_or(false)) {
        return Err(usage_error(format!(
            "bammetrics {VERB}: recipe() takes the recipe as name, not as recipe="
        )));
    }
    let mut argv = argv(py, source, None, options)?;
    argv.push("--recipe".to_owned());
    argv.push(name.to_owned());
    for (key, value) in set.into_iter().flat_map(|s| s.iter()) {
        let target: String = key.extract()?;
        let text = if value.is_instance_of::<PyBool>() {
            value.extract::<bool>()?.to_string()
        } else {
            value.str()?.to_str()?.to_owned()
        };
        argv.push(format!("{target}={text}"));
    }
    argv.extend(recipe_qc(py, qc)?);
    run_call(py, argv)
}

/// The words of `recipe(..., qc=...)`: `+ qc OPTIONS` for `True` or a
/// `step("qc", ...)`, none for `None` and `False`. Any other step is
/// refused: a recipe gives its steps.
fn recipe_qc<'py>(py: Python<'py>, qc: Option<&Bound<'py, PyAny>>) -> PyResult<Vec<String>> {
    let Some(qc) = qc.filter(|qc| !qc.is_none()) else {
        return Ok(Vec::new());
    };
    let step = if qc.is_instance_of::<PyBool>() {
        if !qc.extract::<bool>()? {
            return Ok(Vec::new());
        }
        Bound::new(py, Step::build(py, cli::QC, None)?)?
    } else if let Ok(step) = qc.cast::<Step>() {
        step.clone()
    } else {
        return Err(PyTypeError::new_err(format!(
            "bammetrics {VERB}: qc takes True or step(\"qc\", ...), not {}",
            qc.get_type().name()?
        )));
    };
    let step = step.get();
    if step.verb != cli::QC {
        return Err(usage_error(format!(
            "bammetrics {VERB}: qc takes the qc step, not {}: a recipe gives its other steps",
            step.verb
        )));
    }
    let mut words = vec![cli::STEP.to_owned(), step.verb.clone()];
    words.extend(step.args.iter().cloned());
    Ok(words)
}
