//! The Rust API of `crates/embed` (`bammetrics_embed::api`), the functions
//! the C exports and the parity tests call: one `Reply` per call, rendered
//! as `embed-1`.

mod common;

use std::process::Command;
use std::time::Duration;

use bammetrics_embed::Reply;
use bammetrics_embed::api::{self, Call, Job};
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
    let reply = parse(&api::version().to_json());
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
fn tools_lists_110() {
    let reply = parse(&api::tools().to_json());
    assert!(ok(&reply));
    let tools = reply
        .get("rows")
        .and_then(|rows| rows.get("tools"))
        .and_then(Json::as_array)
        .expect("rows.tools");
    assert_eq!(tools.len(), 136);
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
        let reply = parse(&reply.to_json());
        assert!(!ok(&reply), "{reply:?}");
        assert_eq!(error(&reply).0, "usage");
        assert_eq!(int(&reply, "exit_code"), 2);
        valid(&reply, "bad JSON");
    }
}

/// ER4: a tool `Status` that reports a usage error of its own is a
/// `usage` error, its message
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
    let reply = parse(&api::run_tool("SplitSamByLibrary", &options).to_json());
    valid(&reply, "SplitSamByLibrary with no library");
    assert!(!ok(&reply), "{reply:?}");
    assert_eq!(int(&reply, "exit_code"), 2);
    let (kind, message) = error(&reply);
    assert_eq!(kind, "usage");
    assert!(message.contains("No individual libraries"), "{message}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `ValidateSamFile` exits 2 for a report with errors and warnings: that is
/// its result, not a usage error (ER4).
#[test]
fn a_validate_sam_file_status_of_2_is_a_result() {
    let options = format!("{{\"I\": {}}}", quoted(&data("markdup.bam")));
    let reply = parse(&api::run_tool("ValidateSamFile", &options).to_json());
    valid(&reply, "ValidateSamFile with errors and warnings");
    assert!(ok(&reply), "{reply:?}");
    assert_eq!(int(&reply, "exit_code"), 2);
}

/// ER4: `CheckFingerprint`'s exit 2 (every `LOD_EXPECTED_SAMPLE` 0) is its
/// answer: ok, exit code 2, both files listed and their rows returned.
#[test]
fn a_check_fingerprint_status_of_2_keeps_its_files() {
    let dir = fresh_dir("check-fingerprint-swap");
    let options = format!(
        "{{\"I\": {}, \"G\": {}, \"H\": {}, \"O\": {}, \"EXPECTED_SAMPLE_ALIAS\": \"P0\"}}",
        quoted(&data("fingerprint/p1.bam")),
        quoted(&data("fingerprint/people.vcf")),
        quoted(&data("fingerprint/map.haplotype_map.txt")),
        quoted(&dir.join("p1").display().to_string())
    );
    let reply = api::run_tool("CheckFingerprint", &options);
    assert!(reply.ok(), "{}", reply.to_json());
    assert_eq!(reply.exit_code, 2);
    let mut kinds: Vec<&str> = reply
        .files
        .iter()
        .map(|f| f.path.rsplit('/').next().unwrap_or(""))
        .collect();
    kinds.sort_unstable();
    assert_eq!(
        kinds,
        [
            "p1.fingerprinting_detail_metrics",
            "p1.fingerprinting_summary_metrics"
        ]
    );
    let rows = parse(&reply.to_json());
    match rows.get("rows") {
        Some(Json::Array(items)) => assert_eq!(items.len(), 2, "{rows:?}"),
        other => panic!("rows: {other:?}"),
    }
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
    let reply = parse(&api::qc(&argv).to_json());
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
        let text = reply.to_json();
        let json = parse(&text);
        valid(&json, &format!("reply {i}: {text}"));
        assert_eq!(ok(&json), reply.error.is_none(), "reply {i}");
    }
    for at in [2, 5, 7, 8, 9, 10] {
        assert!(replies[at].ok(), "reply {at}: {}", replies[at].to_json());
    }
    assert!(replies[9].stdout.is_some());
    let table = parse(&replies[11].to_json());
    assert_eq!(
        table.get("rows").and_then(|r| r.get("schema")),
        Some(&Json::text("bammetrics.metrics/1"))
    );
    let tool = parse(&replies[2].to_json());
    let log = tool.get("log").and_then(Json::as_array).expect("log");
    assert!(!log.is_empty(), "{tool:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The steps of the fixture chain of the language bindings: mark
/// duplicates, two taps and the marked BAM with its index.
fn fixture_steps(prefix: &str) -> String {
    format!(
        "[\"mark-duplicates\", \"insert-size\", \"quality-yield\", {{\"verb\": \"write\", \
         \"options\": {{\"output\": {}, \"index\": true}}}}]",
        quoted(&format!("{prefix}.marked.bam"))
    )
}

/// Every file of `dir` with its bytes, the `# Started on:` lines dropped.
fn contents(dir: &std::path::Path) -> Vec<(String, Vec<u8>)> {
    common::listing(dir)
        .into_iter()
        .map(|name| {
            let bytes = std::fs::read(dir.join(&name)).expect("read a file");
            let kept = match String::from_utf8(bytes.clone()) {
                Ok(text) => text
                    .split_inclusive('\n')
                    .filter(|line| !line.starts_with("# Started on:"))
                    .collect::<String>()
                    .into_bytes(),
                Err(_) => bytes,
            };
            (name, kept)
        })
        .collect()
}

/// A job's reply equals the synchronous call's: `Version`, then the
/// fixture chain run twice into the same prefix.
#[test]
fn job_start_then_wait_equals_the_sync_call() {
    assert_eq!(Job::start(Call::Version).wait(), api::version());
    let dir = fresh_dir("job-equals-sync");
    let prefix = dir.join("s").display().to_string();
    let options = format!("{{\"output\": {}}}", quoted(&prefix));
    let sync = api::chain(&data("markdup.bam"), &fixture_steps(&prefix), &options);
    assert!(sync.ok(), "{}", sync.to_json());
    let written = contents(&dir);
    assert_eq!(written.len(), 5, "{written:?}");
    std::fs::remove_dir_all(&dir).expect("empty the directory");
    std::fs::create_dir_all(&dir).expect("the directory again");
    let job = Job::start(Call::Chain {
        source: data("markdup.bam"),
        steps: fixture_steps(&prefix),
        options,
    });
    let reply = job.wait();
    assert_eq!(reply, sync);
    assert_eq!(contents(&dir), written);
    let _ = std::fs::remove_dir_all(&dir);
}

/// `wait_timeout` gives nothing while the call runs and the reply once
/// it ended; `is_finished` follows.
#[test]
fn wait_timeout_is_none_then_some() {
    let input = fresh_dir("wait-timeout-input");
    let dir = fresh_dir("wait-timeout");
    let sam = common::big_sam(&input, 600_000);
    let job = Job::start(Call::RunTool {
        tool: "CollectWgsMetrics".to_owned(),
        args: format!(
            "{{\"I\": {}, \"O\": {}, \"R\": {}}}",
            quoted(&sam.display().to_string()),
            quoted(&dir.join("wgs.txt").display().to_string()),
            quoted(&data("ref_100k.fa"))
        ),
    });
    assert_eq!(job.wait_timeout(Duration::from_millis(20)), None);
    assert!(!job.is_finished());
    job.cancel();
    let reply = job
        .wait_timeout(Duration::from_secs(60))
        .expect("the reply after the cancel");
    assert!(job.is_finished());
    assert_eq!(reply.exit_code, 130, "{}", reply.to_json());
    assert_eq!(job.wait_timeout(Duration::ZERO), Some(reply.clone()));
    assert_eq!(job.wait(), reply);
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&input);
}

/// The paths and kinds of a reply's `files`.
fn listed_files(reply: &Reply) -> Vec<(String, String)> {
    reply
        .files
        .iter()
        .map(|file| {
            let name = std::path::Path::new(&file.path)
                .file_name()
                .expect("a file name")
                .to_string_lossy()
                .into_owned();
            (name, file.kind.clone())
        })
        .collect()
}

/// A tool whose `OUTPUT` is a value option lists that file and the
/// companions on disk: the BAM, `.bai` and `.md5` of `MarkDuplicates`,
/// the index of `BuildBamIndex`.
#[test]
fn run_tool_lists_the_bam_outputs() {
    let dir = fresh_dir("run-tool-bam");
    let out = |name: &str| dir.join(name).display().to_string();
    let reply = api::run_tool(
        "MarkDuplicates",
        &format!(
            "{{\"I\": {}, \"O\": {}, \"M\": {}, \"CREATE_INDEX\": true, \
             \"CREATE_MD5_FILE\": true}}",
            quoted(&data("markdup.bam")),
            quoted(&out("md.bam")),
            quoted(&out("md.txt"))
        ),
    );
    assert!(reply.ok(), "{}", reply.to_json());
    let pairs = |names: &[(&str, &str)]| -> Vec<(String, String)> {
        names
            .iter()
            .map(|(name, kind)| ((*name).to_owned(), (*kind).to_owned()))
            .collect()
    };
    assert_eq!(
        listed_files(&reply),
        pairs(&[
            ("md.txt", "metrics"),
            ("md.bam", "bam"),
            ("md.bai", "index"),
            ("md.bam.md5", "md5"),
        ])
    );
    assert_eq!(
        common::listing(&dir),
        ["md.bai", "md.bam", "md.bam.md5", "md.txt"]
    );
    let reply = api::run_tool(
        "BuildBamIndex",
        &format!(
            "{{\"I\": {}, \"O\": {}}}",
            quoted(&out("md.bam")),
            quoted(&out("ix.bai"))
        ),
    );
    assert!(reply.ok(), "{}", reply.to_json());
    assert_eq!(listed_files(&reply), pairs(&[("ix.bai", "index")]));
    let _ = std::fs::remove_dir_all(&dir);
}
