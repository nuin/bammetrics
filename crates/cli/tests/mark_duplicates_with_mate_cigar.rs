//! `mark-duplicates-with-mate-cigar` (wave W24): the verb equals the Picard
//! face; the step of a chain equals the staged verb at the first, a middle
//! and the last position, its `--metrics-file` included; the step wants
//! `--metrics-file`, leaves the BAM options to `write` and refuses a
//! stream that is not coordinate sorted before the first read; held
//! records spill under `--sort-memory`; a failed run leaves no file; a CRAM
//! goes in and out.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use bammetrics_core::bam_raw::RawRecord;
use bammetrics_core::pass;
use bammetrics_core::sam_text::Stringency;

const MD: &str = "tests/data/markdup.bam";
const CRAM: &str = "tests/data/insert_size.cram";
const BAM: &str = "tests/data/insert_size.bam";
const REF: &str = "tests/data/ref_100k.fa";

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

fn fails(args: &[String], code: i32) -> String {
    let output = bammetrics(args);
    assert_eq!(output.status.code(), Some(code), "{args:?}");
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(|a| (*a).to_owned()).collect()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-mdwmc-{}-{name}", std::process::id()));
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

/// The header lines of a SAM, BAM or CRAM without the `CL` of `@PG`, and
/// every record as its bytes.
fn records(path: &Path, reference: Option<&Path>) -> (Vec<String>, Vec<RawRecord>) {
    pass::with_record_stream_at(
        path,
        reference,
        1,
        Stringency::Silent,
        |header, reader, _| {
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
        },
    )
    .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn bam(path: &Path) -> (Vec<String>, Vec<RawRecord>) {
    records(path, None)
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    let (picard, picard_metrics) = (dir.join("p.bam"), dir.join("p.txt"));
    run(&[
        "MarkDuplicatesWithMateCigar".to_owned(),
        format!("I={MD}"),
        format!("O={}", path(&picard)),
        format!("M={}", path(&picard_metrics)),
        "MINIMUM_DISTANCE=300".to_owned(),
    ]);
    let (verb, verb_metrics) = (dir.join("v.bam"), dir.join("v.txt"));
    let mut argv = strings(&["mark-duplicates-with-mate-cigar", MD, "-q", "-o"]);
    argv.push(path(&verb));
    argv.push("--metrics-file".to_owned());
    argv.push(path(&verb_metrics));
    argv.extend(strings(&["--minimum-distance", "300"]));
    run(&argv);
    assert_eq!(bam(&picard), bam(&verb));
    assert_eq!(body(&picard_metrics), body(&verb_metrics));
    let (_, marked) = bam(&verb);
    let duplicates = marked.iter().filter(|r| r.flags() & 0x400 != 0).count();
    assert_eq!((marked.len(), duplicates), (36, 17));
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
        argv.extend(strings(&[
            "+",
            "mark-duplicates-with-mate-cigar",
            "--metrics-file",
        ]));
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
        let mut argv = strings(&["mark-duplicates-with-mate-cigar", &input, "--metrics-file"]);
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
        assert_eq!(
            chained_records.len(),
            36 - 17,
            "{position}: duplicates removed"
        );
        assert_eq!(chained_records, staged_records, "{position}: records");
        assert_eq!(
            body(&chained_metrics),
            body(&staged_metrics),
            "{position}: metrics"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

#[test]
fn chain_with_mark_duplicates_takes_as() {
    let dir = fresh_dir("as");
    let plan = |name: Option<&str>| {
        let mut argv = strings(&["chain", MD, "--dry-run", "-o"]);
        argv.push(path(&dir.join("s")));
        argv.extend(strings(&[
            "+",
            "mark-duplicates",
            "+",
            "mark-duplicates-with-mate-cigar",
            "--metrics-file",
        ]));
        argv.push(path(&dir.join("mc.txt")));
        if let Some(name) = name {
            argv.extend(strings(&["--as", name]));
        }
        argv.extend(strings(&["+", "insert-size"]));
        String::from_utf8_lossy(&run(&argv).stdout).into_owned()
    };
    assert!(plan(None).contains("tap on marked-2"), "{}", plan(None));
    assert!(
        plan(Some("mc")).contains("tap on mc"),
        "{}",
        plan(Some("mc"))
    );
    let mut argv = strings(&["chain", MD, "-q", "-o"]);
    argv.push(path(&dir.join("s")));
    argv.extend(strings(&[
        "+",
        "mark-duplicates",
        "+",
        "mark-duplicates-with-mate-cigar",
        "--metrics-file",
    ]));
    argv.push(path(&dir.join("mc.txt")));
    argv.extend(strings(&["--as", "mc", "+", "write"]));
    argv.push(path(&dir.join("both.bam")));
    run(&argv);
    let (_, marked) = bam(&dir.join("both.bam"));
    let duplicates = marked.iter().filter(|r| r.flags() & 0x400 != 0).count();
    assert_eq!(duplicates, 17);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn step_without_metrics_file_is_refused() {
    let dir = fresh_dir("no-metrics");
    let mut argv = strings(&["chain", MD, "-o"]);
    argv.push(path(&dir.join("s")));
    argv.extend(strings(&[
        "+",
        "mark-duplicates-with-mate-cigar",
        "+",
        "write",
    ]));
    argv.push(path(&dir.join("out.bam")));
    let stderr = fails(&argv, 2);
    assert!(stderr.contains("missing --metrics-file"), "{stderr}");
    assert!(files(&dir).is_empty());
}

#[test]
fn step_refuses_output_options() {
    let dir = fresh_dir("writer-options");
    for option in [
        &["--compression-level", "1"][..],
        &["--create-index"],
        &["--create-md5-file"],
    ] {
        let mut argv = strings(&["chain", MD, "-o"]);
        argv.push(path(&dir.join("s")));
        argv.extend(strings(&[
            "+",
            "mark-duplicates-with-mate-cigar",
            "--metrics-file",
        ]));
        argv.push(path(&dir.join("m.txt")));
        argv.extend(strings(option));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&dir.join("out.bam")));
        let stderr = fails(&argv, 2);
        assert!(stderr.contains("belongs to the write step"), "{stderr}");
    }
    assert!(files(&dir).is_empty());
}

/// The step holds `--sort-memory` bytes, so `MAX_RECORDS_IN_RAM` would be
/// read and ignored: it is refused before the first read (D387).
#[test]
fn step_refuses_max_records_in_ram() {
    let dir = fresh_dir("max-records");
    for option in [
        &["--max-records-in-ram", "10"][..],
        &["--MAX_RECORDS_IN_RAM", "10"],
    ] {
        let mut argv = strings(&["chain", MD, "-o"]);
        argv.push(path(&dir.join("s")));
        argv.extend(strings(&[
            "+",
            "mark-duplicates-with-mate-cigar",
            "--metrics-file",
        ]));
        argv.push(path(&dir.join("m.txt")));
        argv.extend(strings(option));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&dir.join("out.bam")));
        let stderr = fails(&argv, 2);
        assert!(
            stderr.contains("MAX_RECORDS_IN_RAM does not apply"),
            "{stderr}"
        );
        assert!(stderr.contains("--sort-memory"), "{stderr}");
    }
    assert!(files(&dir).is_empty());
}

#[test]
fn step_after_queryname_sort_fails_before_its_read() {
    let dir = fresh_dir("queryname");
    let mut argv = strings(&["chain", MD, "-o"]);
    argv.push(path(&dir.join("s")));
    argv.extend(strings(&[
        "+",
        "sort-sam",
        "--sort-order",
        "queryname",
        "+",
        "mark-duplicates-with-mate-cigar",
        "--metrics-file",
    ]));
    argv.push(path(&dir.join("m.txt")));
    argv.extend(strings(&["+", "write"]));
    argv.push(path(&dir.join("out.bam")));
    let output = bammetrics(&argv);
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("This program requires inputs in coordinate SortOrder"),
        "{stderr}"
    );
    // Built when its segment starts, before it reads a record of the sorted
    // stream.
    assert!(
        stderr.contains("step 2 (mark-duplicates-with-mate-cigar): failed and stopped its segment"),
        "{stderr}"
    );
    assert!(!stderr.contains("cigar): 36 records in"), "{stderr}");
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
}

#[test]
fn chain_spills_under_sort_memory() {
    let dir = fresh_dir("spill");
    let tmp = dir.join("tmp");
    fs::create_dir_all(&tmp).expect("tmp");
    let chain = |memory: &str, out: &str| {
        let mut argv = strings(&["chain", MD, "--sort-memory", memory, "--tmp-dir"]);
        argv.push(path(&tmp));
        argv.extend(strings(&[
            "+",
            "mark-duplicates-with-mate-cigar",
            "--metrics-file",
        ]));
        argv.push(path(&dir.join(format!("{out}.txt"))));
        argv.extend(strings(&["+", "write"]));
        argv.push(path(&dir.join(format!("{out}.bam"))));
        String::from_utf8_lossy(&run(&argv).stderr).into_owned()
    };
    let spilled = chain("1K", "small");
    let held = chain("1G", "large");
    assert!(
        spilled.contains("held records to the temporary directory"),
        "{spilled}"
    );
    assert!(!held.contains("temporary directory"), "{held}");
    assert_eq!(bam(&dir.join("small.bam")), bam(&dir.join("large.bam")));
    assert_eq!(body(&dir.join("small.txt")), body(&dir.join("large.txt")));
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let tmp = dir.join("tmp");
    fs::create_dir_all(&tmp).expect("tmp");
    let stderr = fails(
        &[
            "MarkDuplicatesWithMateCigar".to_owned(),
            format!("I={MD}"),
            format!("O={}", path(&dir.join("out.bam"))),
            format!("M={}", path(&dir.join("m.txt"))),
            format!("TMP_DIR={}", path(&tmp)),
            "SKIP_PAIRS_WITH_NO_MATE_CIGAR=false".to_owned(),
            "MAX_RECORDS_IN_RAM=1".to_owned(),
            "BLOCK_SIZE=1".to_owned(),
        ],
        1,
    );
    assert!(
        stderr.contains(
            "Read mateless was mapped and had a mapped mate, but no mate cigar (\"MC\") tag."
        ),
        "{stderr}"
    );
    assert_eq!(files(&dir), ["tmp"]);
    assert!(files(&tmp).is_empty(), "{:?}", files(&tmp));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cram_input_and_output() {
    let dir = fresh_dir("cram");
    let reference = root().join(REF);
    run(&[
        "MarkDuplicatesWithMateCigar".to_owned(),
        format!("I={CRAM}"),
        format!("O={}", path(&dir.join("out.cram"))),
        format!("M={}", path(&dir.join("cram.txt"))),
        format!("R={REF}"),
    ]);
    run(&[
        "MarkDuplicatesWithMateCigar".to_owned(),
        format!("I={BAM}"),
        format!("O={}", path(&dir.join("out.bam"))),
        format!("M={}", path(&dir.join("bam.txt"))),
    ]);
    assert_eq!(body(&dir.join("cram.txt")), body(&dir.join("bam.txt")));
    let (_, cram) = records(&dir.join("out.cram"), Some(&reference));
    let (_, bam) = bam(&dir.join("out.bam"));
    let flags = |records: &[RawRecord]| -> Vec<(Vec<u8>, u16)> {
        records
            .iter()
            .map(|r| (r.name().to_vec(), r.flags()))
            .collect()
    };
    assert_eq!(flags(&cram), flags(&bam));
    assert_eq!(cram.len(), 10);
    let _ = fs::remove_dir_all(&dir);
}
