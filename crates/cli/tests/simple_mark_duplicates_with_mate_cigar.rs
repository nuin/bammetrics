//! `simple-mark-duplicates-with-mate-cigar` (wave W24): the verb equals the
//! Picard face; the step of a chain equals the staged verb at the first, a
//! middle and the last position, its `--metrics-file` included; the plan
//! counts two sorts, as for the reverting step; both sorts spill and the
//! output does not change; a failed run leaves no file; the MarkDuplicates
//! options Picard accepts change nothing.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use bammetrics_core::bam_raw::RawRecord;
use bammetrics_core::pass;
use bammetrics_core::sam_text::Stringency;

const MD: &str = "tests/data/markdup.bam";
const TOOL: &str = "SimpleMarkDuplicatesWithMateCigar";
const VERB: &str = "simple-mark-duplicates-with-mate-cigar";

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
    let dir = std::env::temp_dir().join(format!("bammetrics-smdwmc-{}-{name}", std::process::id()));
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

/// The Picard face on markdup.bam with `extra`, into `out` and `metrics`.
fn picard(out: &Path, metrics: &Path, extra: &[&str]) {
    let mut argv = vec![
        TOOL.to_owned(),
        format!("I={MD}"),
        format!("O={}", path(out)),
        format!("M={}", path(metrics)),
    ];
    argv.extend(strings(extra));
    run(&argv);
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    let (picard_bam, picard_metrics) = (dir.join("p.bam"), dir.join("p.txt"));
    picard(
        &picard_bam,
        &picard_metrics,
        &["DUPLICATE_SCORING_STRATEGY=RANDOM"],
    );
    let (verb, verb_metrics) = (dir.join("v.bam"), dir.join("v.txt"));
    let mut argv = strings(&[VERB, MD, "-q", "-o"]);
    argv.push(path(&verb));
    argv.push("--metrics-file".to_owned());
    argv.push(path(&verb_metrics));
    argv.extend(strings(&["--duplicate-scoring-strategy", "RANDOM"]));
    run(&argv);
    assert_eq!(bam(&picard_bam), bam(&verb));
    assert_eq!(body(&picard_metrics), body(&verb_metrics));
    let (header, marked) = bam(&verb);
    assert!(
        !header
            .iter()
            .any(|line| line.starts_with("@PG\tID:MarkDuplicates")),
        "{header:?}"
    );
    let duplicates = marked.iter().filter(|r| r.flags() & 0x400 != 0).count();
    assert_eq!(marked.len(), 36);
    assert!(duplicates > 0);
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
        let chained_metrics = dir.join("chained.txt");
        let mut argv = strings(&["chain", MD, "-q"]);
        argv.extend(helpers(before));
        argv.extend(strings(&["+", VERB, "--metrics-file"]));
        argv.push(path(&chained_metrics));
        argv.extend(strings(&["--remove-duplicates"]));
        argv.extend(helpers(after));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&chained));
        run(&argv);
        let mut input = MD.to_owned();
        if before > 0 {
            let stream = dir.join("in.bam");
            let mut argv = strings(&["chain", MD, "-q"]);
            argv.extend(helpers(before));
            argv.extend(strings(&["+", "write"]));
            argv.push(path(&stream));
            run(&argv);
            input = path(&stream);
        }
        let marked = dir.join("marked.bam");
        let staged_metrics = dir.join("staged.txt");
        let mut argv = strings(&[VERB, &input, "--metrics-file"]);
        argv.push(path(&staged_metrics));
        argv.extend(strings(&["--remove-duplicates", "-q", "-o"]));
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
        assert_eq!(chained_records.len(), 19, "{position}: duplicates removed");
        assert_eq!(chained_records, staged_records, "{position}: records");
        assert_eq!(
            body(&chained_metrics),
            body(&staged_metrics),
            "{position}: metrics"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

/// The barrier line of a one-step plan with `MAX_RECORDS_IN_RAM` 5.
fn barrier(dir: &Path, step: &[&str]) -> String {
    let mut argv = strings(&["chain", MD, "--dry-run", "-o"]);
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
    let simple = barrier(&dir, &[VERB, "--metrics-file", &metrics]);
    let revert = barrier(&dir, &["revert-original-base-qualities-and-add-mate-cigar"]);
    let sort = barrier(&dir, &["sort-sam", "--sort-order", "coordinate"]);
    assert!(
        simple.starts_with("holds its records; spills about"),
        "{simple}"
    );
    assert_eq!(simple, revert);
    assert_ne!(simple, sort);
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn spills_in_both_sorts() {
    let dir = fresh_dir("spill");
    let tmp = dir.join("tmp");
    fs::create_dir_all(&tmp).expect("tmp");
    picard(&dir.join("whole.bam"), &dir.join("whole.txt"), &[]);
    picard(
        &dir.join("spilled.bam"),
        &dir.join("spilled.txt"),
        &["MAX_RECORDS_IN_RAM=5", &format!("TMP_DIR={}", path(&tmp))],
    );
    assert_eq!(bam(&dir.join("whole.bam")), bam(&dir.join("spilled.bam")));
    assert_eq!(body(&dir.join("whole.txt")), body(&dir.join("spilled.txt")));
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let chain = |memory: &str, out: &str| {
        let mut argv = strings(&["chain", MD, "--sort-memory", memory, "--tmp-dir"]);
        argv.push(path(&tmp));
        argv.extend(strings(&["+", VERB, "--metrics-file"]));
        argv.push(path(&dir.join(format!("{out}.txt"))));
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
        format!("TMP_DIR={}", path(&tmp)),
        "DS=TOTAL_MAPPED_REFERENCE_LENGTH".to_owned(),
        "MAX_RECORDS_IN_RAM=2".to_owned(),
    ]);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(
            "Read mateless has a mapped mate but no mate cigar (\"MC\") tag, which \
             DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH needs"
        ),
        "{stderr}"
    );
    assert_eq!(files(&dir), ["tmp"]);
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn ignored_options_change_nothing() {
    let dir = fresh_dir("ignored");
    picard(&dir.join("plain.bam"), &dir.join("plain.txt"), &[]);
    picard(
        &dir.join("ignored.bam"),
        &dir.join("ignored.txt"),
        &[
            "TAGGING_POLICY=All",
            "TAG_DUPLICATE_SET_MEMBERS=true",
            "REMOVE_SEQUENCING_DUPLICATES=true",
            "BARCODE_TAG=RX",
            "DUPLEX_UMI=true",
            "CLEAR_DT=false",
            "ADD_PG_TAG_TO_READS=false",
            "PG_VERSION=9",
            "PG_COMMAND=x",
            "PG_NAME=y",
            "MAX_SEQS=10",
            "MAX_FILE_HANDLES=10",
            "SORTING_COLLECTION_SIZE_RATIO=0.5",
            "FLOW_MODE=true",
            "FLOW_EFFECTIVE_QUALITY_THRESHOLD=20",
        ],
    );
    assert_eq!(bam(&dir.join("plain.bam")), bam(&dir.join("ignored.bam")));
    assert_eq!(body(&dir.join("plain.txt")), body(&dir.join("ignored.txt")));
    let _ = fs::remove_dir_all(&dir);
}
