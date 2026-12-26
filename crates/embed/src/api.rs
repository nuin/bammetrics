//! The Rust API under the C exports: one function per export, each taking
//! the export's texts and returning a [`Reply`]. Every function runs its
//! call on a thread of its own in the frame of [`crate::job`]: no flag, the
//! notes captured, the config file ignored unless `"config": true`, a panic
//! caught. The parity tests of Task 5 call these.
//!
//! [`Job`] runs a [`Call`] the same way with a cancel flag: the job API of
//! `bm_start`, `bm_cancel`, `bm_wait` and `bm_job_free` for a Rust host
//! (the R and Elixir bindings).

use std::fs;
use std::path::{Path, PathBuf};

use bammetrics_cli::chain::keywords::{self, KwError, KwValue};
use bammetrics_cli::chain::{self, Asked, Chain, result};
use bammetrics_cli::config::{self, Mode};
use bammetrics_cli::error::{Error as CliError, VerbError};
use bammetrics_cli::{check, engine, info, python, qc, report};
use bammetrics_core::cancel;
use bammetrics_formats::json::Json;

use crate::job;
pub use crate::job::Job;
use crate::reply::{File, Refused, Reply, refused};

/// One call of a [`Job`], its arguments the texts of the export of the
/// same name: `RunTool` is `bm_run_tool(tool, args)` with `args` the JSON
/// object of Picard keys, `Chain` is `bm_chain(source, steps, options)`,
/// `Qc`, `Check` and `Report` take the JSON array of the command's
/// arguments, `ReadTable` the path of a metrics file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Call {
    Version,
    Tools,
    RunTool {
        tool: String,
        args: String,
    },
    Chain {
        source: String,
        steps: String,
        options: String,
    },
    Qc {
        args: String,
    },
    Check {
        args: String,
    },
    Report {
        args: String,
    },
    ReadTable {
        path: String,
    },
}

impl From<Call> for Work {
    fn from(call: Call) -> Self {
        match call {
            Call::Version => Work::Version,
            Call::Tools => Work::Tools,
            Call::RunTool { tool, args } => Work::RunTool {
                name: tool,
                options: args,
            },
            Call::Chain {
                source,
                steps,
                options,
            } => Work::Chain {
                source: Some(source),
                steps,
                options,
            },
            Call::Qc { args } => Work::Qc(args),
            Call::Check { args } => Work::Check(args),
            Call::Report { args } => Work::Report(args),
            Call::ReadTable { path } => Work::ReadTable(path),
        }
    }
}

/// One call, its arguments as the export took them.
pub(crate) enum Work {
    Version,
    Tools,
    RunTool {
        name: String,
        options: String,
    },
    Chain {
        source: Option<String>,
        steps: String,
        options: String,
    },
    ChainArgv(Vec<String>),
    Qc(String),
    Check(String),
    Report(String),
    ReadTable(String),
}

impl Work {
    /// The call's body, inside the frame.
    pub(crate) fn body(self) -> Reply {
        match self {
            Work::Version => Reply::done(0).with_rows(&info::version_object()),
            Work::Tools => Reply::done(0).with_rows(&info::tools_listing()),
            Work::RunTool { name, options } => run_tool_body(&name, &options),
            Work::Chain {
                source,
                steps,
                options,
            } => chain_body(source.as_deref(), &steps, &options),
            Work::ChainArgv(argv) => chain_argv_body(&argv),
            Work::Qc(argv) => qc_body(&argv),
            Work::Check(argv) => check_body(&argv),
            Work::Report(argv) => report_body(&argv),
            Work::ReadTable(path) => read_table_body(&path),
        }
    }

    /// The call `{"call": NAME, "args": [...]}` of `bm_start`: NAME is an
    /// export without `bm_`, the arguments its arguments as JSON values
    /// (a text a string, the JSON of a JSON argument as it is).
    pub(crate) fn decode(call_json: &str) -> Result<Self, Refused> {
        let call = parse_json("call_json", call_json)?;
        let name = call
            .get("call")
            .and_then(Json::as_str)
            .ok_or_else(|| refused("bammetrics: call_json: no \"call\" name"))?;
        let args = match call.get("args") {
            None => &[][..],
            Some(args) => args
                .as_array()
                .ok_or_else(|| refused("bammetrics: call_json: \"args\" is not an array"))?,
        };
        let arg = |at: usize| args.get(at);
        let text = |at: usize, what: &str| match arg(at) {
            Some(Json::Str(text)) => Ok(text.clone()),
            _ => Err(refused(format!(
                "bammetrics: call_json: {name} takes {what} as argument {}, a string",
                at + 1
            ))),
        };
        let json = |at: usize, default: &str| arg(at).map_or(default.to_owned(), Json::render_line);
        let (least, most) = match name {
            "version" | "tools" => (0, 0),
            "read_table" | "qc" | "check" | "report" => (1, 1),
            "run_tool" => (1, 2),
            "chain" => (2, 3),
            other => {
                return Err(refused(format!(
                    "bammetrics: call_json: {other} is not a call (version, tools, run_tool, \
                     chain, qc, check, report, read_table)"
                )));
            }
        };
        if !(least..=most).contains(&args.len()) {
            return Err(refused(format!(
                "bammetrics: call_json: {name} takes {least} to {most} arguments, not {}",
                args.len()
            )));
        }
        Ok(match name {
            "version" => Work::Version,
            "tools" => Work::Tools,
            "run_tool" => Work::RunTool {
                name: text(0, "the tool name")?,
                options: json(1, "{}"),
            },
            "read_table" => Work::ReadTable(text(0, "the path")?),
            "qc" => Work::Qc(json(0, "[]")),
            "check" => Work::Check(json(0, "[]")),
            "report" => Work::Report(json(0, "[]")),
            _ => Work::Chain {
                source: match arg(0) {
                    Some(Json::Null) => None,
                    _ => Some(text(0, "the source")?),
                },
                steps: json(1, "[]"),
                options: json(2, "{}"),
            },
        })
    }
}

/// `bm_version`: the `--version --json` object in `rows`.
pub fn version() -> Reply {
    job::run(Work::Version)
}

/// `bm_tools`: the `tools-1` listing in `rows`.
pub fn tools() -> Reply {
    job::run(Work::Tools)
}

/// `bm_run_tool`: `bammetrics NAME KEY=VALUE ...` with each member of the
/// `options_json` object a `KEY=VALUE` (a list gives the key once per
/// item, `null` leaves it out; `"config": true` reads the config file).
pub fn run_tool(name: &str, options_json: &str) -> Reply {
    job::run(Work::RunTool {
        name: name.to_owned(),
        options: options_json.to_owned(),
    })
}

/// `bm_chain`: `bammetrics chain SOURCE [options] + VERB ...`; `steps_json`
/// an array of `{"verb": ..., "options": {...}}` or verb names, the
/// options the keywords of the Python `chain`.
pub fn chain(source: &str, steps_json: &str, options_json: &str) -> Reply {
    chain_from(Some(source), steps_json, options_json)
}

/// [`chain`] with no source (a plan file names it).
pub fn chain_from(source: Option<&str>, steps_json: &str, options_json: &str) -> Reply {
    job::run(Work::Chain {
        source: source.map(str::to_owned),
        steps: steps_json.to_owned(),
        options: options_json.to_owned(),
    })
}

/// The body of `bm_chain` after its argv is built: `bammetrics chain
/// ARGV`.
pub fn chain_argv(argv: &[String]) -> Reply {
    job::run(Work::ChainArgv(argv.to_vec()))
}

/// `bm_qc`: `bammetrics qc ARGV`, `argv_json` an array of strings.
pub fn qc(argv_json: &str) -> Reply {
    job::run(Work::Qc(argv_json.to_owned()))
}

/// `bm_check`: `bammetrics check ARGV`.
pub fn check(argv_json: &str) -> Reply {
    job::run(Work::Check(argv_json.to_owned()))
}

/// `bm_report`: `bammetrics report ARGV`.
pub fn report(argv_json: &str) -> Reply {
    job::run(Work::Report(argv_json.to_owned()))
}

/// `bm_read_table`: the `metrics-1` document of a Picard text, JSON or
/// Parquet metrics file in `rows`.
pub fn read_table(path: &str) -> Reply {
    job::run(Work::ReadTable(path.to_owned()))
}

fn parse_json(what: &str, text: &str) -> Result<Json, Refused> {
    Json::parse(text).map_err(|e| refused(format!("bammetrics: {what}: not JSON: {e}")))
}

/// The error the command prints for `e`, with its exit code.
fn cli_failure(e: &CliError) -> Reply {
    let message = match e {
        CliError::Verb(inner) => inner.to_string(),
        other => format!("bammetrics: {other}"),
    };
    Reply::failed(e.exit_code(), message)
}

/// The last note of this call: the message a tool notes before it returns
/// a `Status` with exit code 2 (`SplitSamByLibrary` with no library).
fn last_note() -> Option<String> {
    let sink = bammetrics_core::log::current()?;
    let lines = sink
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    lines.last().cloned()
}

fn verb_failure(e: &VerbError) -> Reply {
    Reply::failed(e.code, e.to_string())
}

fn keyword_failure(e: &KwError) -> Reply {
    match e {
        KwError::Verb(inner) => verb_failure(inner),
        KwError::Usage(message) | KwError::Type(message) => Reply::usage(message.clone()),
    }
}

/// A JSON value as a keyword value: an integer number an `Int`, any other
/// number a `Float`, an object `Other`.
fn keyword_value(value: &Json) -> KwValue {
    match value {
        Json::Null => KwValue::Null,
        Json::Bool(flag) => KwValue::Bool(*flag),
        Json::Number(text) => match text.parse::<i64>() {
            Ok(n) => KwValue::Int(n),
            Err(_) => text
                .parse::<f64>()
                .map_or_else(|_| KwValue::Text(text.clone()), KwValue::Float),
        },
        Json::Str(text) => KwValue::Text(text.clone()),
        Json::Array(items) => KwValue::List(items.iter().map(keyword_value).collect()),
        Json::Object(_) => KwValue::Other("object".to_owned()),
    }
}

/// The members of an options object, `what` naming it in the error.
fn object_members(what: &str, text: &str) -> Result<Vec<(String, Json)>, Refused> {
    match parse_json(what, text)? {
        Json::Object(members) => Ok(members),
        _ => Err(refused(format!("bammetrics: {what}: not a JSON object"))),
    }
}

/// `"config": true` read the config file (a `Mode::Read` scope); `false`
/// or absent leaves it ignored.
fn config_scope(members: &[(String, Json)]) -> Option<config::ModeScope> {
    members
        .iter()
        .any(|(key, value)| key == "config" && *value == Json::Bool(true))
        .then(|| config::enter(Mode::Read))
}

/// The arguments of `qc`, `check` or `report`: a JSON array of strings, or
/// an object `{"args": [...], "config": true}` whose `config` reads the
/// config file as `run_tool` and `chain` read it (ER5). The scope returned
/// holds `Mode::Read` while it lives; `None` leaves the file ignored.
fn argv_of(what: &str, text: &str) -> Result<(Vec<String>, Option<config::ModeScope>), Refused> {
    let refuse = || {
        refused(format!(
            "bammetrics: {what}: not a JSON array of strings, or an object with \"args\" and \
             \"config\""
        ))
    };
    let strings = |items: &[Json]| {
        items
            .iter()
            .map(|item| item.as_str().map(str::to_owned).ok_or_else(refuse))
            .collect::<Result<Vec<_>, _>>()
    };
    match parse_json(what, text)? {
        Json::Array(items) => Ok((strings(&items)?, None)),
        Json::Object(members) => {
            if let Some((key, _)) = members
                .iter()
                .find(|(key, _)| key != "args" && key != "config")
            {
                return Err(refused(format!(
                    "bammetrics: {what}: unknown member {key:?} (args, config)"
                )));
            }
            let args = match members.iter().find(|(key, _)| key == "args") {
                Some((_, Json::Array(items))) => strings(items)?,
                None => Vec::new(),
                Some(_) => return Err(refuse()),
            };
            match members.iter().find(|(key, _)| key == "config") {
                None | Some((_, Json::Bool(_))) => Ok((args, config_scope(&members))),
                Some(_) => Err(refused(format!(
                    "bammetrics: {what}: \"config\" takes true or false"
                ))),
            }
        }
        _ => Err(refuse()),
    }
}

fn path_text(path: &Path) -> String {
    path.display().to_string()
}

fn file(path: &Path, kind: &str) -> File {
    File {
        path: path_text(path),
        kind: kind.to_owned(),
    }
}

/// The text of one value of a Picard option: a JSON number as written.
fn picard_text(key: &str, value: &Json) -> Result<Vec<String>, Refused> {
    match value {
        Json::Null => Ok(Vec::new()),
        Json::Bool(flag) => Ok(vec![flag.to_string()]),
        Json::Number(text) | Json::Str(text) => Ok(vec![text.clone()]),
        Json::Array(items) => {
            let mut texts = Vec::new();
            for item in items {
                if matches!(item, Json::Array(_)) {
                    return Err(refused(format!(
                        "bammetrics: options_json: {key} holds a list in a list"
                    )));
                }
                texts.extend(picard_text(key, item)?);
            }
            Ok(texts)
        }
        Json::Object(_) => Err(refused(format!(
            "bammetrics: options_json: {key} takes a string, a number, a boolean or a list, \
             not an object"
        ))),
    }
}

fn run_tool_body(name: &str, options: &str) -> Reply {
    let members = match object_members("options_json", options) {
        Ok(members) => members,
        Err(reply) => return *reply,
    };
    let _config = config_scope(&members);
    let mut picard_args = Vec::new();
    for (key, value) in members.iter().filter(|(key, _)| key != "config") {
        match picard_text(key, value) {
            Ok(texts) => picard_args.extend(texts.into_iter().map(|t| format!("{key}={t}"))),
            Err(reply) => return *reply,
        }
    }
    #[cfg(feature = "test-panic")]
    if name == "__panic" {
        panic!("a test panic from __panic");
    }
    #[cfg(feature = "test-panic")]
    if name == "__panic_worker" {
        return panic_on_workers();
    }
    let (tool, args) = match bammetrics_cli::tool_arguments(name, &picard_args) {
        Ok(found) => found,
        Err(e) => return cli_failure(&e),
    };
    let status = match tool.call(&args) {
        Ok(status) => status,
        Err(e) => return cli_failure(&CliError::Core(e)),
    };
    // Only a tool's own usage error is a usage reply: an exit code that is
    // the tool's answer (`CheckFingerprint` 2, `ValidateSamFile` 2) keeps
    // its files and rows (ER4).
    if status.usage {
        return Reply::usage(last_note().unwrap_or_else(|| format!("bammetrics: {name}: usage")));
    }
    // The run parsed these arguments already, so this parse succeeds.
    let output = tool.parse(&args).ok().and_then(|inv| inv.output);
    let mut files = Vec::new();
    let mut rows = Vec::new();
    let member = |key: &str, value: Json| (key.to_owned(), value);
    if let Some(main) = &status.output.main {
        // With no OUTPUT the file's text is the call's standard output.
        let path = output.as_deref();
        if let Some(path) = path {
            files.push(file(path, "metrics"));
        }
        let doc = bammetrics_formats::Document::from_output(tool.name, Vec::new(), main);
        rows.push(Json::Object(vec![
            member(
                "path",
                path.map_or(Json::Null, |p| Json::text(&path_text(p))),
            ),
            member("metrics", metrics_json(&doc)),
        ]));
    } else if let Some(path) = output.as_deref().filter(|p| p.is_file()) {
        files.push(file(path, "output"));
    }
    if let Some(written) = value_output(tool, &args) {
        for path in with_companions(&written) {
            let text = path_text(&path);
            if !files.iter().any(|f| f.path == text) {
                files.push(file(&path, output_kind(&path)));
            }
        }
    }
    for (path, extra) in &status.output.extra {
        files.push(file(path, "metrics"));
        let doc = bammetrics_formats::Document::from_output(tool.name, Vec::new(), extra);
        rows.push(Json::Object(vec![
            member("path", Json::text(&path_text(path))),
            member("metrics", metrics_json(&doc)),
        ]));
    }
    Reply::done(status.code)
        .with_files(files)
        .with_rows(&Json::Array(rows))
        .with_stdout(status.stdout)
}

/// The `OUTPUT` of a tool whose `OUTPUT` is a value option of its own
/// (the BAM of `MarkDuplicates`, the index of `BuildBamIndex`), as given.
fn value_output(tool: &bammetrics_core::registry::Tool, args: &[String]) -> Option<PathBuf> {
    if !tool.value_options().any(|name| name == "OUTPUT") {
        return None;
    }
    let inv = tool.parse(args).ok()?;
    inv.get("OUTPUT").map(PathBuf::from)
}

/// `path` and the companions a writer puts beside it (`x.bai` for
/// `x.bam` or `x.cram`, `x.bam.bai`, `x.bam.md5`, `x.vcf.gz.tbi`), each
/// one that is a regular file after the run.
fn with_companions(path: &Path) -> Vec<PathBuf> {
    let mut paths = vec![path.to_path_buf()];
    if is_alignment(path) {
        paths.push(path.with_extension("bai"));
    }
    for suffix in [".bai", ".md5", ".tbi"] {
        let mut name = path.as_os_str().to_owned();
        name.push(suffix);
        paths.push(PathBuf::from(name));
    }
    paths.retain(|p| p.symlink_metadata().is_ok_and(|m| m.is_file()));
    paths
}

/// True for a path whose extension is `bam` or `cram`: a file an index
/// named `x.bai` belongs to.
fn is_alignment(path: &Path) -> bool {
    matches!(
        path.extension().and_then(|e| e.to_str()),
        Some("bam" | "cram")
    )
}

/// The kind of a file a tool wrote at its `OUTPUT`, by its extension (the
/// kinds of a chain's `write`).
fn output_kind(path: &Path) -> &'static str {
    match path.extension().and_then(|e| e.to_str()) {
        Some("bai" | "tbi" | "csi") => "index",
        Some("md5") => "md5",
        Some("bam") => "bam",
        Some("sam") => "sam",
        Some("cram") => "cram",
        _ => "output",
    }
}

/// `__panic_worker`: a thread that carries the call's sink panics, as a
/// step thread or a CRAM decoder would, then a thread with no sink, as a
/// BGZF worker of noodles would; the call itself returns.
#[cfg(feature = "test-panic")]
fn panic_on_workers() -> Reply {
    let handed = bammetrics_core::log::current();
    let with_sink = std::thread::Builder::new()
        .name("a step".to_owned())
        .spawn(move || {
            let _notes = bammetrics_core::log::enter(handed);
            panic!("a test panic on a thread with the sink");
        })
        .map(std::thread::JoinHandle::join);
    let without_sink =
        std::thread::spawn(|| panic!("a test panic on a thread with no sink")).join();
    match (with_sink, without_sink) {
        (Ok(Err(_)), Err(_)) => Reply::done(0),
        _ => Reply::internal("a worker of __panic_worker did not panic".to_owned()),
    }
}

/// The `metrics-1` document of `doc` as a JSON value.
fn metrics_json(doc: &bammetrics_formats::Document) -> Json {
    let text = bammetrics_formats::metrics_json::write(doc);
    Json::parse(&text).unwrap_or(Json::Null)
}

fn chain_body(source: Option<&str>, steps: &str, options: &str) -> Reply {
    let members = match object_members("options_json", options) {
        Ok(members) => members,
        Err(reply) => return *reply,
    };
    let _config = config_scope(&members);
    let items = match parse_json("steps_json", steps) {
        Ok(Json::Array(items)) => items,
        Ok(_) => return Reply::usage("bammetrics: steps_json: not a JSON array"),
        Err(reply) => return *reply,
    };
    let mut planned = Vec::with_capacity(items.len());
    for (at, item) in items.iter().enumerate() {
        let (verb, step_options) = match item {
            Json::Str(verb) => (verb.as_str(), &[][..]),
            Json::Object(_) => {
                let Some(verb) = item.get("verb").and_then(Json::as_str) else {
                    return Reply::usage(format!(
                        "bammetrics: steps_json: step {} has no \"verb\"",
                        at + 1
                    ));
                };
                let step_options = match item.get("options") {
                    None | Some(Json::Null) => &[][..],
                    Some(Json::Object(members)) => members.as_slice(),
                    Some(_) => {
                        return Reply::usage(format!(
                            "bammetrics: steps_json: the options of step {} are not an object",
                            at + 1
                        ));
                    }
                };
                (verb, step_options)
            }
            _ => {
                return Reply::usage(format!(
                    "bammetrics: steps_json: step {} is neither a verb nor an object",
                    at + 1
                ));
            }
        };
        let values: Vec<(String, KwValue)> = step_options
            .iter()
            .map(|(key, value)| (key.clone(), keyword_value(value)))
            .collect();
        match keywords::step_argv(verb, &values) {
            Ok(step) => planned.push(step),
            Err(e) => return keyword_failure(&e),
        }
    }
    let values: Vec<(String, KwValue)> = members
        .iter()
        .map(|(key, value)| (key.clone(), keyword_value(value)))
        .collect();
    let source = source.map(|text| KwValue::Text(text.to_owned()));
    match keywords::chain_argv(source.as_ref(), &planned, &values) {
        Ok(argv) => chain_argv_body(&argv),
        Err(e) => keyword_failure(&e),
    }
}

/// The files a cancelled chain may leave: every planned file and its
/// companions that did not exist before the run (docs/07 ER1). Only these
/// names are removed. A sweep of `PREFIX.*` would also match the files of
/// a longer prefix (`s.x.insert_size_metrics` under the prefix `s`) that
/// another call writes at the same time.
struct Before {
    planned: Vec<PathBuf>,
}

impl Before {
    fn take(chain: &Chain) -> Self {
        let mut planned = Vec::new();
        let paths = chain
            .steps
            .iter()
            .flat_map(|step| step.files.iter().map(|f| f.path.clone()))
            .chain(chain.manifest.iter().cloned())
            .chain(chain.report.iter().cloned());
        for path in paths {
            let mut with = |p: PathBuf| {
                if !p.exists() {
                    planned.push(p);
                }
            };
            for suffix in [".bai", ".md5", ".tbi", ".csi"] {
                let mut name = path.clone().into_os_string();
                name.push(suffix);
                with(PathBuf::from(name));
            }
            if is_alignment(&path) {
                with(path.with_extension("bai"));
            }
            with(path);
        }
        Self { planned }
    }

    /// Remove the planned files the run made, regular files only.
    fn remove_new(&self) {
        for path in &self.planned {
            if path.symlink_metadata().is_ok_and(|m| m.is_file()) {
                let _ = fs::remove_file(path);
            }
        }
    }
}

fn chain_argv_body(argv: &[String]) -> Reply {
    let (spec, dry_run) = match chain::parse(argv) {
        Ok(Asked::Help(text)) => return Reply::done(0).with_stdout(Some(text)),
        Ok(Asked::Chain { spec, dry_run }) => (spec, dry_run),
        Err(e) => return verb_failure(&e),
    };
    let planned = match chain::prepare(&spec) {
        Ok(planned) => planned,
        Err(e) => return verb_failure(&e),
    };
    if dry_run {
        return match chain::plan_text(&planned) {
            Ok(text) => Reply::done(0).with_stdout(Some(text)),
            Err(e) => verb_failure(&e),
        };
    }
    if let Some(step) = planned.steps.iter().find(|step| step.stdout) {
        return Reply::usage(format!(
            "bammetrics chain: step {} ({}) writes standard output; the library writes nothing to \
             file descriptors 1 and 2, so name a file",
            step.number, step.verb
        ));
    }
    for line in chain::notes_before(&planned) {
        bammetrics_core::note!("bammetrics {}: {line}", chain::VERB);
    }
    let before = Before::take(&planned);
    let outcome = match chain::execute(planned) {
        Ok(outcome) => outcome,
        Err(e) => {
            if cancel::is_set() {
                before.remove_new();
            }
            return verb_failure(&e);
        }
    };
    let finished = match result::finished(&outcome) {
        Ok(finished) => finished,
        Err(e) => return verb_failure(&e),
    };
    let mut files = Vec::new();
    let mut metric_paths = Vec::new();
    for step in &outcome.steps {
        for written in &step.files {
            files.push(file(&written.path, written.kind));
            if written.kind == "metrics" {
                metric_paths.push(path_text(&written.path));
            }
        }
    }
    files.extend(outcome.files.iter().map(|w| file(&w.path, w.kind)));
    let rows = chain_rows(&finished, &metric_paths);
    let reply = Reply::done(finished.code)
        .with_files(files)
        .with_rows(&rows);
    // A tool's own exit code (CheckFingerprint) with every step finished
    // is a finished call.
    let unfinished = finished
        .stages
        .iter()
        .any(|stage| !matches!(stage.status.as_str(), "ok" | "skipped"));
    if finished.code != 1 || !unfinished {
        return reply;
    }
    let failed: Vec<String> = finished
        .stages
        .iter()
        .filter(|stage| stage.status == "failed")
        .map(|stage| format!("bammetrics chain: {}: {}", stage.label(), stage.cause()))
        .collect();
    let mut failure = Reply::failed(1, failed.join("\n"));
    failure.files = reply.files;
    failure.rows = reply.rows;
    failure
}

/// `rows` of a chain: sample, prefix, manifest, one object per step and
/// the path of every metrics file by its key.
fn chain_rows(finished: &result::Finished, metric_paths: &[String]) -> Json {
    let member = |key: &str, value: Json| (key.to_owned(), value);
    let count = |n: Option<u64>| n.map_or(Json::Null, |n| Json::Number(n.to_string()));
    let stages = finished
        .stages
        .iter()
        .map(|stage| {
            Json::Object(vec![
                member("number", Json::Number(stage.number.to_string())),
                member("verb", Json::text(&stage.verb)),
                member("role", Json::text(&stage.role)),
                member("status", Json::text(&stage.status)),
                member("error", Json::option_text(stage.error.as_deref())),
                member("reads", Json::text(&stage.reads)),
                member("leaves", Json::option_text(stage.leaves.as_deref())),
                member("segment", Json::Number(stage.segment.to_string())),
                member(
                    "files",
                    Json::strings(stage.files.iter().map(String::as_str)),
                ),
                member("records_in", count(stage.records_in)),
                member("records_out", count(stage.records_out)),
                member("changed", count(stage.changed)),
            ])
        })
        .collect();
    let metrics = finished
        .metrics
        .iter()
        .zip(metric_paths)
        .map(|((key, _), path)| (key.clone(), Json::text(path)))
        .collect();
    Json::Object(vec![
        member("sample", Json::text(&finished.sample)),
        member("prefix", Json::text(&finished.prefix)),
        member("manifest", Json::option_text(finished.manifest.as_deref())),
        member("stages", Json::Array(stages)),
        member("metrics", Json::Object(metrics)),
    ])
}

fn qc_body(argv_json: &str) -> Reply {
    let (argv, _config) = match argv_of("argv_json", argv_json) {
        Ok(found) => found,
        Err(reply) => return *reply,
    };
    let (argv, no_config) = config::strip_no_config(&argv);
    let mut args: qc::QcArgs = match python::verb("qc").map(|verb| verb.parse(&argv)) {
        Some(Ok(args)) => args,
        Some(Err(e)) => return verb_failure(&e),
        None => return Reply::internal("bammetrics: no qc verb"),
    };
    if let Err(e) = qc::reference_from_config(&mut args, "qc", no_config) {
        return verb_failure(&e);
    }
    let outcome = match engine::execute(&args) {
        Ok(outcome) => outcome,
        Err(e) => return Reply::failed(e.exit_code(), format!("bammetrics qc: {e}")),
    };
    let mut files: Vec<File> = outcome
        .records
        .iter()
        .flat_map(|record| &record.outputs)
        .map(|output| file(&output.path, &output.kind))
        .collect();
    files.push(file(&qc::manifest_path(&outcome.plan.prefix), "manifest"));
    let rows = Json::parse(&outcome.verdict.to_json()).unwrap_or(Json::Null);
    let reply = Reply::done(outcome.code).with_files(files).with_rows(&rows);
    if outcome.code != 1 {
        return reply;
    }
    let failed: Vec<String> = outcome
        .records
        .iter()
        .filter_map(|record| {
            let error = record.error.as_deref()?;
            Some(format!("bammetrics qc: {}: {error}", record.id))
        })
        .collect();
    let mut failure = Reply::failed(1, failed.join("\n"));
    failure.files = reply.files;
    failure.rows = reply.rows;
    failure
}

fn check_body(argv_json: &str) -> Reply {
    let (argv, _config) = match argv_of("argv_json", argv_json) {
        Ok(found) => found,
        Err(reply) => return *reply,
    };
    let args: check::CheckArgs = match python::verb("check").map(|verb| verb.parse(&argv)) {
        Some(Ok(args)) => args,
        Some(Err(e)) => return verb_failure(&e),
        None => return Reply::internal("bammetrics: no check verb"),
    };
    let rendered = match check::compute(&args).and_then(|r| r.write().map(|()| r)) {
        Ok(rendered) => rendered,
        Err(e) => return cli_failure(&e),
    };
    let files = rendered
        .files
        .iter()
        .map(|(path, _)| file(path, "check"))
        .collect();
    Reply::done(rendered.code)
        .with_files(files)
        .with_stdout(rendered.stdout)
}

/// The kind of a file `report` writes, by its name.
fn report_kind(path: &Path) -> &'static str {
    let name = path.to_string_lossy();
    if name.ends_with(".verdict.json") {
        "verdict"
    } else if name.ends_with("index.html") {
        "index"
    } else if name.ends_with(".html") {
        "page"
    } else if name.ends_with(".pdf") {
        "pdf"
    } else {
        "file"
    }
}

fn report_body(argv_json: &str) -> Reply {
    let (argv, _config) = match argv_of("argv_json", argv_json) {
        Ok(found) => found,
        Err(reply) => return *reply,
    };
    let args: report::ReportArgs = match python::verb("report").map(|verb| verb.parse(&argv)) {
        Some(Ok(args)) => args,
        Some(Err(e)) => return verb_failure(&e),
        None => return Reply::internal("bammetrics: no report verb"),
    };
    let written = match report::write(&args) {
        Ok(written) => written,
        Err(e) => return cli_failure(&e),
    };
    for line in &written.skipped {
        bammetrics_core::note!("{line}");
    }
    let files = written
        .files
        .iter()
        .map(|path| file(path, report_kind(path)))
        .collect();
    Reply::done(0).with_files(files)
}

fn read_table_body(path: &str) -> Reply {
    match bammetrics_formats::read_path(Path::new(path)) {
        Ok(doc) => Reply::done(0).with_rows(&metrics_json(&doc)),
        Err(e) => Reply::failed(1, format!("bammetrics: {e}")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cancelled chain with the prefix `s` leaves the files of the
    /// prefix `s.x`, which another call may write while it runs.
    #[test]
    fn a_cancel_leaves_a_longer_prefix_alone() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let dir =
            std::env::temp_dir().join(format!("bammetrics-embed-unit-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("scratch dir");
        let argv: Vec<String> = [
            root.join("tests/data/insert_size.bam")
                .display()
                .to_string(),
            "-o".to_owned(),
            dir.join("s").display().to_string(),
            "+".to_owned(),
            "insert-size".to_owned(),
        ]
        .into();
        let Ok(Asked::Chain { spec, .. }) = chain::parse(&argv) else {
            panic!("the chain parses");
        };
        let planned = chain::prepare(&spec).expect("the chain prepares");
        let before = Before::take(&planned);
        let ours = dir.join("s.insert_size_metrics");
        assert!(before.planned.contains(&ours), "{:?}", before.planned);
        let theirs = dir.join("s.x.insert_size_metrics");
        fs::write(&ours, "made by the cancelled run").expect("write");
        fs::write(&theirs, "made by another call").expect("write");
        before.remove_new();
        assert!(!ours.exists());
        assert!(theirs.is_file());
        let _ = fs::remove_dir_all(&dir);
    }
}
