//! The non-printing entry points: a tool's Picard face, `check`, a chain
//! and the keyword builders give what the command prints and writes,
//! without printing it.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use bammetrics_cli::chain::keywords::{KwError, KwValue, chain_argv, step_argv};
use bammetrics_cli::chain::result::run_argv;
use bammetrics_cli::check::{self, CheckArgs};
use bammetrics_core::registry;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// A new empty directory for one test.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-entry-points-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

/// One golden record: the argv, the exit code and standard output.
struct Golden {
    argv: Vec<String>,
    exit: u8,
    stdout: String,
}

fn golden(case: &str) -> Golden {
    let path = root().join("tests/golden").join(format!("{case}.txt"));
    let text = fs::read_to_string(&path).expect("a golden record");
    let section = |name: &str| -> String {
        let head = format!("## {name}\n");
        let start = text.find(&head).expect("the section") + head.len();
        let rest = &text[start..];
        let end = if rest.starts_with("## ") {
            0
        } else {
            rest.find("\n## ").map_or(rest.len(), |at| at + 1)
        };
        rest[..end].to_owned()
    };
    Golden {
        argv: section("argv").lines().map(str::to_owned).collect(),
        exit: section("exit").trim().parse().expect("an exit code"),
        stdout: section("stdout"),
    }
}

/// `arg` with `OUT` as `out` and a path under `tests/` from the
/// repository root, so the record runs from this test's directory.
fn localized(arg: &str, out: &Path) -> String {
    let (key, value) = match arg.split_once('=') {
        Some((key, value)) => (format!("{key}="), value),
        None => (String::new(), arg),
    };
    if value == "OUT" {
        format!("{key}{}", out.display())
    } else if let Some(rest) = value.strip_prefix("OUT/") {
        format!("{key}{}", out.join(rest).display())
    } else if value.starts_with("tests/") {
        format!("{key}{}", root().join(value).display())
    } else {
        arg.to_owned()
    }
}

/// `run_tool` on the Picard-face record `case`: its exit code, its
/// standard output and the log lines it sent.
fn run_case(
    case: &str,
) -> (
    Golden,
    bammetrics_core::Result<registry::Status>,
    Vec<String>,
) {
    let record = golden(case);
    let out = scratch(case);
    let args: Vec<String> = record.argv[1..]
        .iter()
        .map(|arg| localized(arg, &out))
        .collect();
    let capture = bammetrics_core::log::capture();
    let status = bammetrics_cli::run_tool(&record.argv[0], &args).map_err(|e| match e {
        bammetrics_cli::error::Error::Core(core) => core,
        other => bammetrics_core::Error::Usage(other.to_string()),
    });
    (record, status, capture.lines())
}

#[test]
fn run_tool_gives_the_picard_face_exit_code_and_standard_output() {
    for case in [
        "picard_compare_metrics_differ",
        "picard_check_duplicate_marking",
        "picard_split_sam_by_library",
        "error_split_sam_by_library_no_library",
        "picard_view_sam_header_only",
        "picard_compare_sams",
        "picard_check_terminator_block_cut",
    ] {
        let (record, status, _) = run_case(case);
        let status = status.unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(status.code, record.exit, "{case}");
        assert_eq!(
            status.stdout.unwrap_or_default(),
            record.stdout,
            "{case}: standard output"
        );
    }
}

#[test]
fn run_tool_sends_the_picard_log_lines_to_the_capture() {
    let (_, status, log) = run_case("picard_check_terminator_block_cut");
    assert_eq!(status.expect("a status").code, 100);
    assert!(log.iter().any(|line| line == "DEFECTIVE"), "{log:?}");
}

#[test]
fn run_tool_refuses_fifo_buffer_as_the_python_function_does() {
    let (_, status, _) = run_case("picard_fifo_buffer");
    let error = status.expect_err("no rows");
    assert!(matches!(error, bammetrics_core::Error::Usage(_)), "{error}");
    assert_eq!(error.to_string(), bammetrics_core::fifo_buffer::NO_ROWS);
}

#[test]
fn check_render_gives_the_bytes_check_prints() {
    for case in [
        "check_clinical_panel_text",
        "check_clinical_panel_jsonl",
        "check_generic_junit",
    ] {
        let record = golden(case);
        let argv: Vec<String> = record.argv[1..]
            .iter()
            .map(|arg| localized(arg, Path::new("OUT")))
            .collect();
        let args: CheckArgs = bammetrics_cli::python::verb("check")
            .expect("the check verb")
            .parse(&argv)
            .expect("check arguments");
        let verdicts = check::verdicts(&args.inputs, &args.preset).expect("verdicts");
        let rendered = check::render(&args, &verdicts).expect("rendered");
        assert_eq!(rendered.code, record.exit, "{case}");
        assert_eq!(
            rendered.stdout.as_deref(),
            Some(record.stdout.as_str()),
            "{case}"
        );
        assert!(rendered.files.is_empty(), "{case}");
    }
}

/// Every file under `dir` by name, each line that is not a `#` header.
fn bodies(dir: &Path) -> Vec<(String, String)> {
    let mut files: Vec<(String, String)> = fs::read_dir(dir)
        .expect("a directory")
        .map(|entry| {
            let path = entry.expect("an entry").path();
            let text = fs::read_to_string(&path).expect("text");
            let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
            (
                path.file_name()
                    .expect("a name")
                    .to_string_lossy()
                    .into_owned(),
                body.join("\n"),
            )
        })
        .collect();
    files.sort();
    files
}

#[test]
fn run_argv_writes_the_files_the_command_writes() {
    let bam = root().join("tests/data/insert_size.bam");
    let cli = scratch("chain-cli");
    let status = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(["chain", &bam.display().to_string(), "-o"])
        .arg(cli.join("s"))
        .args(["+", "insert-size"])
        .env("XDG_CONFIG_HOME", &cli)
        .env_remove("BAMMETRICS_REFERENCE")
        .output()
        .expect("the binary runs");
    assert_eq!(status.status.code(), Some(0));
    let lib = scratch("chain-lib");
    let _config = bammetrics_cli::config::enter(bammetrics_cli::config::Mode::Ignore);
    let argv: Vec<String> = [
        bam.display().to_string(),
        "-o".to_owned(),
        lib.join("s").display().to_string(),
        "+".to_owned(),
        "insert-size".to_owned(),
    ]
    .into();
    let finished = run_argv(&argv).expect("the chain runs");
    assert_eq!(finished.code, 0);
    assert!(finished.plan.is_none());
    assert_eq!(
        finished.files,
        [lib.join("s.insert_size_metrics").display().to_string()]
    );
    assert_eq!(finished.stages.len(), 1);
    assert_eq!(finished.stages[0].status, "ok");
    assert_eq!(finished.metrics.len(), 1);
    assert_eq!(bodies(&lib), bodies(&cli));
}

fn text(value: &str) -> KwValue {
    KwValue::Text(value.to_owned())
}

fn options(pairs: &[(&str, KwValue)]) -> Vec<(String, KwValue)> {
    pairs
        .iter()
        .map(|(name, value)| ((*name).to_owned(), value.clone()))
        .collect()
}

/// The argv `bm.step(...)` built in tests/python/test_chain.py.
#[test]
fn step_argv_spells_what_the_python_step_spelled() {
    let marked = step_argv(
        "mark_duplicates",
        &options(&[
            ("remove_duplicates", KwValue::Bool(true)),
            ("comment", KwValue::List(vec![text("a b"), text("c")])),
            ("as_", text("dedup")),
            ("barcode_tag", KwValue::Null),
        ]),
    )
    .expect("a step");
    assert_eq!((marked.verb, marked.role), ("mark-duplicates", "transform"));
    assert_eq!(
        marked.args,
        [
            "--remove-duplicates=true",
            "--comment=a b",
            "--comment=c",
            "--as=dedup"
        ]
    );
    let write = step_argv(
        "write",
        &options(&[
            ("output", text("out/x.bam")),
            ("index", KwValue::Bool(true)),
            ("compression_level", KwValue::Int(9)),
        ]),
    )
    .expect("a write step");
    assert_eq!(
        (write.role, write.args.as_slice()),
        (
            "write",
            &[
                "--output=out/x.bam".to_owned(),
                "--index=true".to_owned(),
                "--compression-level=9".to_owned()
            ][..]
        )
    );
    let insert = step_argv(
        "insert_size",
        &options(&[
            ("minimum_pct", KwValue::Float(1e-7)),
            ("histogram_width", KwValue::Int(400)),
            (
                "metric_accumulation_level",
                KwValue::List(vec![text("SAMPLE"), text("LIBRARY")]),
            ),
        ]),
    )
    .expect("an insert-size step");
    assert_eq!(
        insert.args,
        [
            "--minimum-pct=1e-07",
            "--histogram-width=400",
            "--metric-accumulation-level=SAMPLE",
            "--metric-accumulation-level=LIBRARY"
        ]
    );
    let refused = step_argv(
        "insert_size",
        &options(&[("histogram_width", KwValue::Float(1.5))]),
    );
    assert!(
        matches!(&refused, Err(KwError::Usage(m)) if m.ends_with("histogram_width takes an int, not float")),
        "{refused:?}"
    );
    let nan = step_argv(
        "insert_size",
        &options(&[("minimum_pct", KwValue::Float(f64::NAN))]),
    );
    assert!(
        matches!(&nan, Err(KwError::Usage(m)) if m.ends_with("minimum_pct takes a finite number, not nan")),
        "{nan:?}"
    );
    let path = step_argv("insert_size", &options(&[("output", KwValue::Int(3))]));
    assert!(
        matches!(&path, Err(KwError::Type(m)) if m.ends_with("output takes a str or os.PathLike, not int")),
        "{path:?}"
    );
}

#[test]
fn chain_argv_puts_the_options_the_source_then_the_steps() {
    let steps = [step_argv("insert_size", &[]).expect("a step")];
    let argv = chain_argv(
        Some(&text("a.bam")),
        &steps,
        &options(&[
            ("output", text("o/s")),
            ("config", KwValue::Bool(false)),
            ("threads", KwValue::Int(2)),
            ("also", KwValue::List(vec![text("json"), text("csv")])),
        ]),
    )
    .expect("an argv");
    assert_eq!(
        argv,
        [
            "--output-prefix=o/s",
            "--no-config",
            "--threads=2",
            "--also=json,csv",
            "--input=a.bam",
            "+",
            "insert-size"
        ]
    );
    let refused = chain_argv(None, &[], &options(&[("config", text("no"))]));
    assert!(
        matches!(&refused, Err(KwError::Usage(m)) if m.ends_with("config takes True or False, not str")),
        "{refused:?}"
    );
}

/// The Picard argv the Python function of a registry tool built
/// (crates/py/src/lib.rs `keyword_arguments`) for the keyword sets of
/// tests/python/test_api.py.
#[test]
fn picard_argv_spells_what_the_python_function_spelled() {
    let tool = |name| registry::find(name).expect("a tool");
    assert_eq!(
        bammetrics_cli::python::picard_argv(
            tool("CollectInsertSizeMetrics"),
            &options(&[
                ("minimum_pct", text("0.1")),
                (
                    "metric_accumulation_level",
                    KwValue::List(vec![text("SAMPLE"), text("LIBRARY")]),
                ),
                ("include_duplicates", KwValue::Bool(true)),
            ]),
        ),
        [
            "MINIMUM_PCT=0.1",
            "METRIC_ACCUMULATION_LEVEL=SAMPLE",
            "METRIC_ACCUMULATION_LEVEL=LIBRARY",
            "INCLUDE_DUPLICATES=true"
        ]
    );
    assert_eq!(
        bammetrics_cli::python::picard_argv(
            tool("CollectDuplicateMetrics"),
            &options(&[("output", text("x.txt")), ("bogus_key", KwValue::Int(1))]),
        ),
        ["METRICS_FILE=x.txt", "BOGUS_KEY=1"]
    );
    assert_eq!(
        bammetrics_cli::python::picard_argv(
            tool("MarkDuplicates"),
            &options(&[
                ("output", text("o.bam")),
                ("metrics_file", text("m.txt")),
                ("remove_duplicates", KwValue::Bool(true)),
                ("barcode_tag", KwValue::Null),
            ]),
        ),
        [
            "OUTPUT=o.bam",
            "METRICS_FILE=m.txt",
            "REMOVE_DUPLICATES=true"
        ]
    );
}

#[test]
fn ignore_mode_reads_neither_the_file_nor_the_variable() {
    let dir = scratch("config-ignore");
    let _scope = bammetrics_cli::config::enter(bammetrics_cli::config::Mode::Ignore);
    let config = bammetrics_cli::config::load(true).expect("a config");
    assert!(config.path.is_none() && config.reference.is_none() && !config.read);
    let _ = fs::remove_dir_all(dir);
}
