//! `umi-aware-mark-duplicates-with-mate-cigar` (wave W25): the verb equals
//! the Picard face; the step of a chain equals the staged verb at the
//! first, a middle and the last position, both metrics files included; the
//! plan counts two sorts, as for the Simple step; the step needs
//! `--umi-metrics-file` and refuses the options of the BAM; both sorts
//! spill and the output does not change; a failed run leaves no file;
//! `UMI_METRICS_FILE` is required; the `MarkDuplicatesWithMateCigar`
//! options and `ASSIGNED_UMI_TAG` are unknown, as in Picard.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use bammetrics_core::bam_raw::RawRecord;
use bammetrics_core::pass;
use bammetrics_core::sam_text::Stringency;

const UMI: &str = "tests/data/umi_aware.bam";
const MD: &str = "tests/data/markdup.bam";
const TOOL: &str = "UmiAwareMarkDuplicatesWithMateCigar";
const VERB: &str = "umi-aware-mark-duplicates-with-mate-cigar";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn bammetrics(args: &[String]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn run(args: &[String]) -> Output {
    let output = bammetrics(args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(|a| (*a).to_owned()).collect()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-umi-aware-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

/// A metrics file without its `StringHeader` lines.
fn body(path: &Path) -> String {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.split_inclusive('\n')
        .skip_while(|line| line.starts_with('#'))
        .collect()
}

/// The header lines of a BAM without the `CL` of `@PG`, and every record
/// as its bytes.
fn bam(path: &Path) -> (Vec<String>, Vec<RawRecord>) {
    pass::with_record_stream_at(path, None, 1, Stringency::Silent, |header, reader, _| {
        let text = bammetrics_core::bam_writer::header_bytes(header);
        let lines = String::from_utf8_lossy(&text)
            .lines()
            .map(|line| {
                line.split('\t')
                    .filter(|field| !(line.starts_with("@PG") && field.starts_with("CL:")))
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect();
        let mut records = Vec::new();
        let mut record = RawRecord::default();
        while record.read_from(reader)? {
            records.push(record.clone());
        }
        Ok((lines, records))
    })
    .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The Picard face on umi_aware.bam with `extra`, into `out`, `metrics`
/// and `umi`.
fn picard(out: &Path, metrics: &Path, umi: &Path, extra: &[&str]) {
    let mut argv = vec![
        TOOL.to_owned(),
        format!("I={UMI}"),
        format!("O={}", path(out)),
        format!("M={}", path(metrics)),
        format!("UMI_METRICS={}", path(umi)),
    ];
    argv.extend(strings(extra));
    run(&argv);
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    let (picard_bam, picard_metrics, picard_umi) =
        (dir.join("p.bam"), dir.join("p.txt"), dir.join("p.umi"));
    picard(
        &picard_bam,
        &picard_metrics,
        &picard_umi,
        &["MOLECULAR_IDENTIFIER_TAG=MI", "MAX_EDIT_DISTANCE_TO_JOIN=2"],
    );
    let (verb, verb_metrics, verb_umi) = (dir.join("v.bam"), dir.join("v.txt"), dir.join("v.umi"));
    let mut argv = strings(&[VERB, UMI, "-q", "-o"]);
    argv.push(path(&verb));
    argv.push("--metrics-file".to_owned());
    argv.push(path(&verb_metrics));
    argv.push("--umi-metrics-file".to_owned());
    argv.push(path(&verb_umi));
    argv.extend(strings(&[
        "--molecular-identifier-tag",
        "MI",
        "--max-edit-distance-to-join",
        "2",
    ]));
    run(&argv);
    assert_eq!(bam(&picard_bam), bam(&verb));
    assert_eq!(body(&picard_metrics), body(&verb_metrics));
    assert_eq!(body(&picard_umi), body(&verb_umi));
    assert!(
        body(&verb_umi).contains("## METRICS CLASS\tpicard.sam.markduplicates.UmiMetrics\n"),
        "{}",
        body(&verb_umi)
    );
    let (_, marked) = bam(&verb);
    assert_eq!(marked.len(), 36);
    let tagged = marked
        .iter()
        .filter(|r| r.tag(*b"MI").expect("tags").is_some())
        .count();
    assert_eq!(tagged, 36);
    let _ = fs::remove_dir_all(&dir);
}

/// The steps in front of the tool and after it at each position.
fn helpers(n: usize) -> Vec<String> {
    match n {
        0 => vec![],
        1 => strings(&["+", "add-comments-to-bam", "--comment", "before"]),
        _ => strings(&["+", "add-comments-to-bam", "--comment", "after"]),
    }
}

#[test]
fn chained_equals_staged_first_middle_last() {
    for (position, before, after) in [("first", 0, 0), ("middle", 1, 2), ("last", 1, 0)] {
        let dir = fresh_dir(position);
        let chained = dir.join("chained.bam");
        let (chained_metrics, chained_umi) = (dir.join("chained.txt"), dir.join("chained.umi"));
        let mut argv = strings(&["chain", UMI, "-q"]);
        argv.extend(helpers(before));
        argv.extend(strings(&["+", VERB, "--metrics-file"]));
        argv.push(path(&chained_metrics));
        argv.push("--umi-metrics-file".to_owned());
        argv.push(path(&chained_umi));
        argv.extend(strings(&[
            "--remove-duplicates",
            "--molecular-identifier-tag",
            "MI",
        ]));
        argv.extend(helpers(after));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&chained));
        run(&argv);
        let mut input = UMI.to_owned();
        if before > 0 {
            let stream = dir.join("in.bam");
            let mut argv = strings(&["chain", UMI, "-q"]);
            argv.extend(helpers(before));
            argv.extend(strings(&["+", "write"]));
            argv.push(path(&stream));
            run(&argv);
            input = path(&stream);
        }
        let marked = dir.join("marked.bam");
        let (staged_metrics, staged_umi) = (dir.join("staged.txt"), dir.join("staged.umi"));
        let mut argv = strings(&[VERB, &input, "--metrics-file"]);
        argv.push(path(&staged_metrics));
        argv.push("--umi-metrics-file".to_owned());
        argv.push(path(&staged_umi));
        argv.extend(strings(&[
            "--remove-duplicates",
            "--molecular-identifier-tag",
            "MI",
            "-q",
            "-o",
        ]));
        argv.push(path(&marked));
        run(&argv);
        let staged = dir.join("staged.bam");
        let mut argv = vec!["chain".to_owned(), path(&marked), "-q".to_owned()];
        argv.extend(helpers(after));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&staged));
        run(&argv);
        let (chained_header, chained_records) = bam(&chained);
        let (staged_header, staged_records) = bam(&staged);
        assert_eq!(chained_header, staged_header, "{position}: header");
        assert_eq!(chained_records.len(), 25, "{position}: duplicates removed");
        assert_eq!(chained_records, staged_records, "{position}: records");
        assert_eq!(
            body(&chained_metrics),
            body(&staged_metrics),
            "{position}: metrics"
        );
        assert_eq!(
            body(&chained_umi),
            body(&staged_umi),
            "{position}: UMI metrics"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

/// The barrier line of a one-step plan with `MAX_RECORDS_IN_RAM` 5.
fn barrier(dir: &Path, step: &[&str]) -> String {
    let mut argv = strings(&["chain", UMI, "--dry-run", "-o"]);
    argv.push(path(&dir.join("s")));
    argv.push("+".to_owned());
    argv.extend(strings(step));
    argv.extend(strings(&["--max-records-in-ram", "5", "+", "insert-size"]));
    let plan = String::from_utf8_lossy(&run(&argv).stdout).into_owned();
    let line = plan
        .lines()
        .find(|line| line.starts_with("barrier"))
        .unwrap_or_else(|| panic!("no barrier line: {plan}"));
    line.split_once(": ").expect("step name").1.to_owned()
}

#[test]
fn plan_counts_two_sorts() {
    let dir = fresh_dir("plan");
    let metrics = path(&dir.join("m.txt"));
    let umi = path(&dir.join("u.txt"));
    let aware = barrier(
        &dir,
        &[VERB, "--metrics-file", &metrics, "--umi-metrics-file", &umi],
    );
    let simple = barrier(
        &dir,
        &[
            "simple-mark-duplicates-with-mate-cigar",
            "--metrics-file",
            &metrics,
        ],
    );
    let sort = barrier(&dir, &["sort-sam", "--sort-order", "coordinate"]);
    assert!(
        aware.starts_with("holds its records; spills about"),
        "{aware}"
    );
    assert_eq!(aware, simple);
    assert_ne!(aware, sort);
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn step_without_umi_metrics_file_is_refused() {
    let dir = fresh_dir("no-umi-file");
    let mut argv = strings(&["chain", UMI, "+", VERB, "--metrics-file"]);
    argv.push(path(&dir.join("m.txt")));
    argv.extend(strings(&["+", "write"]));
    argv.push(path(&dir.join("out.bam")));
    let output = bammetrics(&argv);
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--umi-metrics-file"), "{stderr}");
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn step_refuses_output_options() {
    let dir = fresh_dir("output-options");
    for option in [
        ["--compression-level", "5"],
        ["--create-index", "true"],
        ["--create-md5-file", "true"],
    ] {
        let mut argv = strings(&["chain", UMI, "+", VERB, "--metrics-file"]);
        argv.push(path(&dir.join("m.txt")));
        argv.push("--umi-metrics-file".to_owned());
        argv.push(path(&dir.join("u.txt")));
        argv.extend(strings(&option));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&dir.join("out.bam")));
        let output = bammetrics(&argv);
        assert_eq!(output.status.code(), Some(2), "{option:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("belongs to the write step"), "{stderr}");
        assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn spills_in_both_sorts() {
    let dir = fresh_dir("spill");
    let tmp = dir.join("tmp");
    fs::create_dir_all(&tmp).expect("tmp");
    let mi = ["MOLECULAR_IDENTIFIER_TAG=MI"];
    picard(
        &dir.join("whole.bam"),
        &dir.join("whole.txt"),
        &dir.join("whole.umi"),
        &mi,
    );
    picard(
        &dir.join("spilled.bam"),
        &dir.join("spilled.txt"),
        &dir.join("spilled.umi"),
        &[
            "MOLECULAR_IDENTIFIER_TAG=MI",
            "MAX_RECORDS_IN_RAM=3",
            &format!("TMP_DIR={}", path(&tmp)),
        ],
    );
    assert_eq!(bam(&dir.join("whole.bam")), bam(&dir.join("spilled.bam")));
    assert_eq!(body(&dir.join("whole.txt")), body(&dir.join("spilled.txt")));
    assert_eq!(body(&dir.join("whole.umi")), body(&dir.join("spilled.umi")));
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let chain = |memory: &str, out: &str| {
        let mut argv = strings(&["chain", UMI, "--sort-memory", memory, "--tmp-dir"]);
        argv.push(path(&tmp));
        argv.extend(strings(&[
            "+",
            VERB,
            "--molecular-identifier-tag",
            "MI",
            "--metrics-file",
        ]));
        argv.push(path(&dir.join(format!("{out}.txt"))));
        argv.push("--umi-metrics-file".to_owned());
        argv.push(path(&dir.join(format!("{out}.umi"))));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&dir.join(format!("{out}.bam"))));
        String::from_utf8_lossy(&run(&argv).stderr).into_owned()
    };
    let spilled = chain("2K", "small");
    let held = chain("1G", "large");
    assert!(spilled.contains("bytes in sorted runs"), "{spilled}");
    assert!(!held.contains("sorted runs"), "{held}");
    assert_eq!(bam(&dir.join("small.bam")), bam(&dir.join("whole.bam")));
    assert_eq!(bam(&dir.join("large.bam")), bam(&dir.join("whole.bam")));
    assert_eq!(body(&dir.join("small.txt")), body(&dir.join("whole.txt")));
    assert_eq!(body(&dir.join("small.umi")), body(&dir.join("whole.umi")));
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let tmp = dir.join("tmp");
    fs::create_dir_all(&tmp).expect("tmp");
    let output = bammetrics(&[
        TOOL.to_owned(),
        format!("I={MD}"),
        format!("O={}", path(&dir.join("out.bam"))),
        format!("M={}", path(&dir.join("m.txt"))),
        format!("UMI_METRICS={}", path(&dir.join("u.txt"))),
        format!("TMP_DIR={}", path(&tmp)),
        "MAX_RECORDS_IN_RAM=2".to_owned(),
    ]);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("does not contain a UMI with the RX attribute."),
        "{stderr}"
    );
    assert_eq!(files(&dir), ["tmp"]);
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn missing_umi_metrics_is_usage_error() {
    let dir = fresh_dir("required");
    // The Picard face exits 1 on a usage error, as Picard does.
    let output = bammetrics(&[
        TOOL.to_owned(),
        format!("I={UMI}"),
        format!("O={}", path(&dir.join("out.bam"))),
        format!("M={}", path(&dir.join("m.txt"))),
    ]);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Option 'UMI_METRICS_FILE' is required."),
        "{stderr}"
    );
    // The verb exits 2 on a usage error.
    let mut argv = strings(&[VERB, UMI, "-o"]);
    argv.push(path(&dir.join("out.bam")));
    argv.push("--metrics-file".to_owned());
    argv.push(path(&dir.join("m.txt")));
    let output = bammetrics(&argv);
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--umi-metrics-file"), "{stderr}");
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn mate_cigar_options_unknown() {
    let dir = fresh_dir("unknown");
    for option in [
        "MINIMUM_DISTANCE=10",
        "ASSIGNED_UMI_TAG=XA",
        "BLOCK_SIZE=10",
    ] {
        let output = bammetrics(&[
            TOOL.to_owned(),
            format!("I={UMI}"),
            format!("O={}", path(&dir.join("out.bam"))),
            format!("M={}", path(&dir.join("m.txt"))),
            format!("UMI_METRICS={}", path(&dir.join("u.txt"))),
            option.to_owned(),
        ]);
        assert_eq!(output.status.code(), Some(1), "{option}");
        let name = option.split_once('=').expect("key").0;
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains(name), "{stderr}");
        assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    }
    let _ = fs::remove_dir_all(&dir);
}
