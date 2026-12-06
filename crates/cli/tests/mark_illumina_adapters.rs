//! `mark-illumina-adapters` (wave W23): the step of a chain equals the
//! staged verb at the first, a middle and the last position beside
//! `sort-sam` and `add-comments-to-bam`, its `--metrics` file included; the
//! step wants `--metrics` and leaves the BAM options to `write`; the verb
//! without `-o` writes the metrics file alone; a failed run leaves no file.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use bammetrics_core::bam_raw::RawRecord;
use bammetrics_core::pass;
use bammetrics_core::sam_text::Stringency;

const UBAM: &str = "tests/data/illumina_adapters/ubam.bam";
const PAIRED: &str = "tests/data/illumina_adapters/paired.sam";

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
    let dir =
        std::env::temp_dir().join(format!("bammetrics-adapters-{}-{name}", std::process::id()));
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

/// The steps in front of the tool and after it at each position.
fn helpers(n: usize) -> Vec<String> {
    match n {
        0 => vec![],
        1 => strings(&["+", "sort-sam", "--sort-order", "queryname"]),
        _ => strings(&["+", "add-comments-to-bam", "--comment", "after"]),
    }
}

#[test]
fn chained_equals_staged_first_middle_last() {
    for (position, before, after) in [("first", 0, 0), ("middle", 1, 2), ("last", 1, 0)] {
        let dir = fresh_dir(position);
        // Chained.
        let chained = dir.join("chained.bam");
        let chained_metrics = dir.join("chained.txt");
        let mut argv = strings(&["chain", UBAM, "-q"]);
        argv.extend(helpers(before));
        argv.extend(strings(&["+", "mark-illumina-adapters", "--metrics"]));
        argv.push(path(&chained_metrics));
        argv.extend(strings(&["--apt", "6"]));
        argv.extend(helpers(after));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&chained));
        run(&argv);
        // Staged.
        let mut input = UBAM.to_owned();
        if before > 0 {
            let stream = dir.join("in.bam");
            let mut argv = strings(&["chain", UBAM, "-q"]);
            argv.extend(helpers(before));
            argv.extend(strings(&["+", "write"]));
            argv.push(path(&stream));
            run(&argv);
            input = path(&stream);
        }
        let marked = dir.join("marked.bam");
        let staged_metrics = dir.join("staged.txt");
        let mut argv = strings(&["mark-illumina-adapters", &input, "--metrics"]);
        argv.push(path(&staged_metrics));
        argv.extend(strings(&["--apt", "6", "-q", "-o"]));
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
        assert_eq!(chained_header, staged_header, "{position}");
        assert!(
            chained_records == staged_records,
            "{position}: records differ"
        );
        assert!(
            chained_records
                .iter()
                .any(|r| r.tag(*b"XT").expect("tags").is_some()),
            "{position}: no XT"
        );
        assert_eq!(body(&chained_metrics), body(&staged_metrics), "{position}");
        assert!(body(&chained_metrics).contains("## HISTOGRAM"));
        let _ = fs::remove_dir_all(&dir);
    }
}

#[test]
fn step_without_metrics_is_refused() {
    let dir = fresh_dir("no-metrics");
    let mut argv = strings(&["chain", UBAM, "+", "mark-illumina-adapters", "+", "write"]);
    argv.push(path(&dir.join("out.bam")));
    let output = bammetrics(&argv);
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--metrics"), "{stderr}");
    assert!(!dir.join("out.bam").exists());
}

#[test]
fn step_refuses_output_options() {
    let dir = fresh_dir("writer-options");
    for option in [
        "--compression-level=1",
        "--create-index",
        "--create-md5-file",
    ] {
        let mut argv = strings(&["chain", UBAM, "+", "mark-illumina-adapters", "--metrics"]);
        argv.push(path(&dir.join("m.txt")));
        argv.push(option.to_owned());
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&dir.join("out.bam")));
        let output = bammetrics(&argv);
        assert_eq!(output.status.code(), Some(2), "{option}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("write step"), "{option}: {stderr}");
    }
    assert!(!dir.join("m.txt").exists());
}

#[test]
fn verb_without_output_writes_metrics_only() {
    let dir = fresh_dir("metrics-only");
    let metrics = dir.join("m.txt");
    let mut argv = strings(&["mark-illumina-adapters", PAIRED, "-q", "--metrics"]);
    argv.push(path(&metrics));
    run(&argv);
    let names: Vec<String> = fs::read_dir(&dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(names, vec!["m.txt".to_owned()]);
    let text = body(&metrics);
    assert!(text.contains("clipped_bases\tread_count\n"), "{text}");
    // The metrics equal those of a run that also writes the records.
    let with_output = dir.join("m2.txt");
    let mut argv = strings(&["MarkIlluminaAdapters", &format!("I={PAIRED}")]);
    argv.push(format!("M={}", with_output.display()));
    argv.push(format!("O={}", dir.join("o.sam").display()));
    run(&argv);
    assert_eq!(body(&with_output), text);
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    // Paired records under a coordinate header.
    let mut argv = strings(&["MarkIlluminaAdapters", "I=tests/data/markdup.bam"]);
    argv.push(format!("O={}", dir.join("out.bam").display()));
    argv.push(format!("M={}", dir.join("m.txt").display()));
    let output = bammetrics(&argv);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Input file must be sorted by queryname"),
        "{stderr}"
    );
    // NUM_ADAPTERS_TO_KEEP=0 fails before the input opens.
    let mut argv = strings(&["MarkIlluminaAdapters", &format!("I={UBAM}")]);
    argv.push(format!("O={}", dir.join("out.bam").display()));
    argv.push(format!("M={}", dir.join("m.txt").display()));
    argv.push("NUM_ADAPTERS_TO_KEEP=0".to_owned());
    let output = bammetrics(&argv);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("numAdaptersToKeep should be positive: 0"),
        "{stderr}"
    );
    // METRICS in a missing directory fails before OUTPUT is written.
    let mut argv = strings(&["MarkIlluminaAdapters", &format!("I={UBAM}")]);
    argv.push(format!("O={}", dir.join("out.bam").display()));
    argv.push(format!("M={}", dir.join("missing/m.txt").display()));
    let output = bammetrics(&argv);
    assert_ne!(output.status.code(), Some(0));
    let left: Vec<_> = fs::read_dir(&dir).expect("dir").collect();
    assert!(left.is_empty(), "{left:?}");
}
