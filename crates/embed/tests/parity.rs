//! Every call equals the CLI: for each golden case the library can take,
//! the same argv runs through `bammetrics_embed::api` and through
//! `target/release/bammetrics`, each in a fresh directory. The exit code,
//! the standard output and every written file must be equal after the
//! golden suite's `normalize`. The cases are listed in
//! `tests/embed/parity_cases.txt`; this test fails when that list is not
//! the rule below applied to the golden tables, or names a case that does
//! not exist. A `qc` case compares the exit code and the files only: the
//! library leaves the run summary out (ER3).

#[path = "../../cli/tests/common/golden_cases.rs"]
mod golden_cases;

use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;
use std::process::Command;

use bammetrics_embed::{Reply, api};
use bammetrics_formats::json::Json;
use golden_cases::{Case, all_cases, binary, files_text, normalize, resolve, root};

const LIST: &str = "tests/embed/parity_cases.txt";

/// The first word of a case: a registry tool by its Picard name.
fn tool_names() -> BTreeSet<&'static str> {
    bammetrics_core::registry::TOOLS
        .iter()
        .map(|tool| tool.name)
        .collect()
}

/// A case whose argv the library takes: a Picard tool, `qc`, `check`,
/// `report` or `chain` (not `FifoBuffer`), with no working directory, `TZ`,
/// config file, standard input or PDF, and, for a Picard tool, no bare word
/// (a JSON object holds `KEY=VALUE` and `--KEY VALUE`, nothing else).
fn eligible(case: &Case, tools: &BTreeSet<&str>) -> bool {
    let argv = case.argv;
    let Some(first) = argv.first() else {
        return false;
    };
    let picard = tools.contains(first);
    if !(picard || ["qc", "check", "report", "chain"].contains(first)) {
        return false;
    }
    if case.in_out || case.utc || case.config.is_some() || *first == "FifoBuffer" {
        return false;
    }
    // The library reads no standard input: a `-` source or `/dev/stdin`
    // is out. A `-` output of a chain step is in: the library refuses it
    // (`refused_stdout`).
    let stdin = argv.get(1) == Some(&"-") || argv.iter().any(|a| a.contains("/dev/stdin"));
    let pdf = argv.iter().any(|a| a.to_lowercase().contains("pdf"));
    if stdin || pdf {
        return false;
    }
    !picard || picard_options(&argv[1..]).is_some()
}

/// The options object of a Picard-face argv: `KEY=VALUE`, or `--KEY` and
/// `-K` with the next word as value; a key given twice becomes a list.
fn picard_options(words: &[&str]) -> Option<String> {
    let mut members: Vec<(String, Vec<String>)> = Vec::new();
    let mut at = 0;
    while at < words.len() {
        let word = words[at];
        let (key, value) = if let Some((key, value)) = word.split_once('=') {
            at += 1;
            (key.trim_start_matches('-'), value)
        } else if word.starts_with('-') && word.len() > 1 {
            let value = words.get(at + 1)?;
            at += 2;
            (word.trim_start_matches('-'), *value)
        } else {
            return None;
        };
        match members.iter_mut().find(|(k, _)| k == key) {
            Some((_, values)) => values.push(value.to_owned()),
            None => members.push((key.to_owned(), vec![value.to_owned()])),
        }
    }
    let object = members
        .into_iter()
        .map(|(key, mut values)| {
            let value = if values.len() == 1 {
                Json::text(&values.remove(0))
            } else {
                Json::Array(values.iter().map(|v| Json::text(v)).collect())
            };
            (key, value)
        })
        .collect();
    Some(Json::Object(object).render_line())
}

/// The call the library makes for the resolved argv of a case.
fn call(argv: &[String], tools: &BTreeSet<&str>) -> Reply {
    let words: Vec<&str> = argv.iter().map(String::as_str).collect();
    let json = |rest: &[&str]| Json::strings(rest.iter().copied()).render_line();
    match words[0] {
        "qc" => api::qc(&json(&words[1..])),
        "check" => api::check(&json(&words[1..])),
        "report" => api::report(&json(&words[1..])),
        "chain" => api::chain_argv(&argv[1..]),
        name if tools.contains(name) => {
            let options = picard_options(&words[1..]).expect("a mappable Picard argv");
            api::run_tool(name, &options)
        }
        other => panic!("{other}: not a call"),
    }
}

fn fresh(name: &str, side: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-parity-{}-{side}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("output directory");
    dir
}

/// What one side did: exit code, standard output, written files.
fn text(code: i32, stdout: &str, dir: &std::path::Path, case: &Case) -> String {
    let out = dir.to_str().expect("utf-8 temp dir");
    let stdout = if matches!(case.argv.first().copied(), Some("qc" | "report")) {
        ""
    } else {
        stdout
    };
    let files = files_text(dir, out, case.argv.first().copied());
    normalize(&format!("## exit\n{code}\n## stdout\n{stdout}{files}"), out)
}

fn run_cli(case: &Case) -> String {
    let dir = fresh(case.name, "cli");
    let out = dir.to_str().expect("utf-8 temp dir").to_owned();
    let argv: Vec<String> = case.argv.iter().map(|a| resolve(a, &out, "")).collect();
    let result = Command::new(binary())
        .args(&argv)
        .current_dir(root())
        .env("XDG_CONFIG_HOME", &dir)
        .env_remove("BAMMETRICS_REFERENCE")
        .output()
        .expect("run bammetrics");
    let stdout = String::from_utf8_lossy(&result.stdout).into_owned();
    let text = text(result.status.code().unwrap_or(-1), &stdout, &dir, case);
    let _ = fs::remove_dir_all(&dir);
    text
}

fn run_embed(case: &Case, tools: &BTreeSet<&str>) -> String {
    let dir = fresh(case.name, "embed");
    let out = dir.to_str().expect("utf-8 temp dir").to_owned();
    let argv: Vec<String> = case.argv.iter().map(|a| resolve(a, &out, "")).collect();
    let reply = call(&argv, tools);
    let text = text(
        i32::from(reply.exit_code),
        reply.stdout.as_deref().unwrap_or(""),
        &dir,
        case,
    );
    let _ = fs::remove_dir_all(&dir);
    text
}

/// A chain case whose step writes standard output (`-o -`, `write -`): the
/// library refuses it with exit 2, no standard output and no file, where
/// the CLI prints the step's text.
fn refused_stdout(case: &Case, tools: &BTreeSet<&str>) -> bool {
    if case.argv.first() != Some(&"chain") || !case.argv.iter().skip(2).any(|a| *a == "-") {
        return false;
    }
    let dir = fresh(case.name, "refused");
    let out = dir.to_str().expect("utf-8 temp dir").to_owned();
    let argv: Vec<String> = case.argv.iter().map(|a| resolve(a, &out, "")).collect();
    let reply = call(&argv, tools);
    let message = reply.error.as_ref().map_or("", |e| e.message.as_str());
    let refused = message.contains("writes standard output");
    if refused {
        assert_eq!(reply.exit_code, 2, "{}: usage error", case.name);
        assert!(reply.stdout.is_none(), "{}: no standard output", case.name);
        assert!(
            files_text(&dir, &out, Some("chain")).is_empty(),
            "{}: files written",
            case.name
        );
    }
    let _ = fs::remove_dir_all(&dir);
    refused
}

fn first_difference(cli: &str, embed: &str) -> String {
    let (mut a, mut b) = (cli.lines(), embed.lines());
    let mut number = 0;
    loop {
        number += 1;
        match (a.next(), b.next()) {
            (Some(x), Some(y)) if x == y => {}
            (x, y) => {
                return format!(
                    "line {number}: cli {:?}, embed {:?}",
                    x.unwrap_or("<end>"),
                    y.unwrap_or("<end>")
                );
            }
        }
    }
}

fn picked(tools: &BTreeSet<&str>) -> Vec<&'static Case> {
    all_cases()
        .into_iter()
        .filter(|case| eligible(case, tools))
        .collect()
}

/// The list file: a header that states the case count and the command that
/// recounts it, then one case name per line.
fn list_text(expected: &[String]) -> String {
    let header = format!(
        "# {} golden cases the library runs as the CLI does (crates/embed/tests/parity.rs).\n\
         # Rule: the argv starts with a registry tool's Picard name, qc, check, report or chain;\n\
         # no working directory, TZ, config file, standard input or PDF; a Picard tool takes only\n\
         # KEY=VALUE and --KEY VALUE words. A qc case compares exit code and files only (ER3).\n\
         # Recount: grep -cv '^#' tests/embed/parity_cases.txt\n",
        expected.len()
    );
    header + &expected.join("\n") + "\n"
}

fn listed() -> Vec<String> {
    fs::read_to_string(root().join(LIST))
        .expect("tests/embed/parity_cases.txt")
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(str::to_owned)
        .collect()
}

#[test]
fn the_list_is_the_rule() {
    let tools = tool_names();
    let all = all_cases();
    let names: BTreeSet<&str> = all.iter().map(|c| c.name).collect();
    let mut expected: Vec<String> = picked(&tools).iter().map(|c| c.name.to_owned()).collect();
    expected.sort();
    let text = list_text(&expected);
    if std::env::var_os("UPDATE_PARITY").is_some() {
        fs::write(root().join(LIST), &text).expect("write the list");
    }
    for name in listed() {
        assert!(
            names.contains(name.as_str()),
            "{name}: no golden case of that name"
        );
    }
    let mut listed = listed();
    listed.sort();
    assert_eq!(
        listed, expected,
        "{LIST} is not the rule applied to the golden tables"
    );
    let on_disk = fs::read_to_string(root().join(LIST)).expect("tests/embed/parity_cases.txt");
    assert!(
        on_disk == text,
        "{LIST}: the header does not state {} cases as UPDATE_PARITY=1 writes it",
        expected.len()
    );
}

#[test]
fn embed_calls_equal_the_cli_on_the_golden_cases() {
    assert!(
        binary().is_file(),
        "build the CLI first: cargo build --release"
    );
    // Relative paths resolve against the process's working directory (ER5).
    std::env::set_current_dir(root()).expect("cd to the repository root");
    let tools = tool_names();
    let wanted = listed();
    let all = all_cases();
    let cases: Vec<&Case> = wanted
        .iter()
        .map(|name| {
            *all.iter()
                .find(|c| c.name == name)
                .unwrap_or_else(|| panic!("{name}: no golden case of that name"))
        })
        .collect();
    let mut failures = Vec::new();
    let mut refused = 0;
    for case in &cases {
        let (cli, embed) = (run_cli(case), run_embed(case, &tools));
        if refused_stdout(case, &tools) {
            refused += 1;
            continue;
        }
        if cli != embed {
            failures.push(format!("{}: {}", case.name, first_difference(&cli, &embed)));
        }
    }
    assert!(
        refused >= 1,
        "no case writes a step's text to standard output"
    );
    assert!(
        failures.is_empty(),
        "{} of {} cases differ:\n{}",
        failures.len(),
        cases.len(),
        failures.join("\n")
    );
}
