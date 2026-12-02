//! The Rust API of `crates/embed` (`bammetrics_embed::api`), the functions
//! the C exports and the parity tests call: one `Reply` per call, rendered
//! as `embed-1`.

mod common;

use std::process::Command;

use bammetrics_embed::api;
use bammetrics_formats::json::Json;
use common::{data, error, fresh_dir, int, ok, parse, quoted, root, valid};

/// The `bammetrics` binary of the release build, else the debug one.
fn cli() -> std::path::PathBuf {
    ["release", "debug"]
        .iter()
        .map(|profile| root().join("target").join(profile).join("bammetrics"))
        .find(|path| path.is_file())
        .expect("build bammetrics first: cargo build --release")
}

/// `--version --json` without `commit`, which names the commit the binary
/// was built from: a binary older than HEAD still matches.
fn without_commit(json: &Json) -> Vec<(String, Json)> {
    match json {
        Json::Object(members) => members
            .iter()
            .filter(|(key, _)| key != "commit")
            .cloned()
            .collect(),
        other => panic!("not an object: {other:?}"),
    }
}

#[test]
fn version_matches_cli() {
    let reply = parse(&api::version().render());
    assert!(ok(&reply));
    assert_eq!(int(&reply, "exit_code"), 0);
    let rows = reply.get("rows").expect("rows");
    let output = Command::new(cli())
        .args(["--version", "--json"])
        .output()
        .expect("run bammetrics");
    assert!(output.status.success());
    let printed = Json::parse(&String::from_utf8(output.stdout).expect("UTF-8")).expect("JSON");
    assert_eq!(without_commit(rows), without_commit(&printed));
    // The library's commit is the checkout's HEAD: cargo rebuilds it when
    // HEAD moves (crates/cli/build.rs). Without git it is null.
    let head = Command::new("git")
        .args(["rev-parse", "--short", "HEAD"])
        .current_dir(root())
        .output()
        .ok()
        .filter(|out| out.status.success())
        .map(|out| String::from_utf8_lossy(&out.stdout).trim().to_owned());
    match head {
        Some(head) => assert_eq!(
            rows.get("commit").and_then(Json::as_str),
            Some(head.as_str())
        ),
        None => assert_eq!(rows.get("commit"), Some(&Json::Null)),
    }
}

#[test]
fn tools_lists_77() {
    let reply = parse(&api::tools().render());
    assert!(ok(&reply));
    let tools = reply
        .get("rows")
        .and_then(|rows| rows.get("tools"))
        .and_then(Json::as_array)
        .expect("rows.tools");
    assert_eq!(tools.len(), 77);
}

#[test]
fn bad_json_is_usage() {
    for reply in [
        api::chain(&data("insert_size.bam"), "[", "{}"),
        api::chain(&data("insert_size.bam"), "[]", "{\"output\": "),
        api::run_tool("CollectInsertSizeMetrics", "[1]"),
        api::qc("{}"),
        api::check("[1, 2]"),
    ] {
        let reply = parse(&reply.render());
        assert!(!ok(&reply), "{reply:?}");
        assert_eq!(error(&reply).0, "usage");
        assert_eq!(int(&reply, "exit_code"), 2);
        valid(&reply, "bad JSON");
    }
}

/// ER4: a tool `Status` with exit code 2 is a `usage` error, its message
/// the note the tool wrote (`SplitSamByLibrary` on a header with no
/// library).
#[test]
fn a_tool_status_of_2_is_usage() {
    let dir = fresh_dir("split-no-library");
    let options = format!(
        "{{\"I\": {}, \"O\": {}}}",
        quoted(&data("insert_size.bam")),
        quoted(&dir.display().to_string())
    );
    let reply = parse(&api::run_tool("SplitSamByLibrary", &options).render());
    valid(&reply, "SplitSamByLibrary with no library");
    assert!(!ok(&reply), "{reply:?}");
    assert_eq!(int(&reply, "exit_code"), 2);
    let (kind, message) = error(&reply);
    assert_eq!(kind, "usage");
    assert!(message.contains("No individual libraries"), "{message}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn pdf_is_usage() {
    let dir = fresh_dir("pdf");
    let prefix = dir.join("q").display().to_string();
    let argv = format!(
        "[{}, \"-o\", {}, \"--report\", \"pdf\"]",
        quoted(&data("insert_size.bam")),
        quoted(&prefix)
    );
    let reply = parse(&api::qc(&argv).render());
    assert_eq!(int(&reply, "exit_code"), 2);
    let (kind, message) = error(&reply);
    assert_eq!(kind, "usage");
    assert!(
        message.contains("this binary was built without the cargo feature pdf"),
        "{message}"
    );
    valid(&reply, "pdf");
    let left: Vec<_> = std::fs::read_dir(&dir).expect("dir").collect();
    assert!(left.is_empty(), "{left:?}");
}

#[test]
fn schema() {
    let dir = fresh_dir("schema");
    let bam = data("insert_size.bam");
    let out = |name: &str| dir.join(name).display().to_string();
    let replies = [
        api::version(),
        api::tools(),
        api::run_tool(
            "CollectInsertSizeMetrics",
            &format!(
                "{{\"INPUT\": {}, \"OUTPUT\": {}, \"HISTOGRAM_FILE\": {}}}",
                quoted(&bam),
                quoted(&out("is.txt")),
                quoted(&out("is.pdf"))
            ),
        ),
        api::run_tool("CollectInsertSizeMetrics", "{\"INPUT\": \"/no/such.bam\"}"),
        api::run_tool("NoSuchTool", "{}"),
        api::chain(
            &bam,
            "[{\"verb\": \"insert-size\"}, \"quality_yield\"]",
            &format!("{{\"output\": {}}}", quoted(&out("c"))),
        ),
        api::chain(&bam, "[\"insert_size\"]", "{\"dry_run\": true}"),
        api::chain_argv(&[
            bam.clone(),
            "-o".to_owned(),
            out("argv"),
            "+".to_owned(),
            "insert-size".to_owned(),
        ]),
        api::qc(&format!(
            "[{}, \"-o\", {}]",
            quoted(&bam),
            quoted(&out("q"))
        )),
        api::check(&format!(
            "[{}, \"--format\", \"jsonl\"]",
            quoted(&dir.display().to_string())
        )),
        api::report(&format!(
            "[{}, \"-o\", {}]",
            quoted(&dir.display().to_string()),
            quoted(&out("r"))
        )),
        api::read_table(&out("is.txt")),
        api::read_table("/no/such/file"),
    ];
    for (i, reply) in replies.iter().enumerate() {
        let text = reply.render();
        let json = parse(&text);
        valid(&json, &format!("reply {i}: {text}"));
        assert_eq!(ok(&json), reply.error.is_none(), "reply {i}");
    }
    for at in [2, 5, 7, 8, 9, 10] {
        assert!(replies[at].ok(), "reply {at}: {}", replies[at].render());
    }
    assert!(replies[9].stdout.is_some());
    let table = parse(&replies[11].render());
    assert_eq!(
        table.get("rows").and_then(|r| r.get("schema")),
        Some(&Json::text("bammetrics.metrics/1"))
    );
    let tool = parse(&replies[2].render());
    let log = tool.get("log").and_then(Json::as_array).expect("log");
    assert!(!log.is_empty(), "{tool:?}");
    let _ = std::fs::remove_dir_all(&dir);
}
