//! Wave W17 (docs/chaining.md section 34): `update-vcf-sequence-dictionary` as
//! a transform of a variant stream. Chained equals staged at the first, a
//! middle and the last position before `write`, for `.vcf` and `.vcf.gz`;
//! an index after it follows the new dictionary; each misuse exits before
//! the first read.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const CALLS: &str = "tests/data/vcf_writer/calls.vcf";
const CALLS_GZ: &str = "tests/data/vcf_writer/calls.vcf.gz";
const DICT: &str = "tests/data/vcf_tools/updated.dict";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn bammetrics(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-update-dictionary-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The header and record lines of a VCF, plain or BGZF.
fn text(path: &Path) -> String {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = lines.header().text();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        out.push_str(&line);
        out.push('\n');
    }
    out
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn ok(args: &[&str]) {
    let run = bammetrics(args);
    assert!(run.status.success(), "{args:?}: {}", stderr(&run));
}

#[test]
fn the_transform_changes_the_contig_lines_and_no_record() {
    let dir = fresh_dir("lines");
    let out = dir.join("r.vcf");
    ok(&[
        "chain",
        CALLS,
        "-q",
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        DICT,
        "write",
        out.to_str().expect("path"),
    ]);
    let after = text(&out);
    let contigs: Vec<&str> = after
        .lines()
        .filter(|l| l.starts_with("##contig"))
        .collect();
    assert_eq!(
        contigs,
        [
            "##contig=<ID=c1,length=6000,assembly=GRCh99>",
            "##contig=<ID=c2,length=3000>",
            "##contig=<ID=c3,length=1000>",
            "##contig=<ID=c4,length=500>",
        ]
    );
    let before = text(Path::new(&root().join(CALLS)));
    let records = |t: &str| -> Vec<String> {
        t.lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_owned)
            .collect()
    };
    assert_eq!(records(&after), records(&before));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn chained_equals_staged_at_every_position() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    for (source, suffix) in [(CALLS, ".vcf"), (CALLS_GZ, ".vcf.gz")] {
        let index: &[&str] = if suffix == ".vcf.gz" {
            &["--create-index"]
        } else {
            &[]
        };
        // First: the transform, then the write.
        let (chained, staged) = (
            d(&format!("first_c{suffix}")),
            d(&format!("first_s{suffix}")),
        );
        ok(&[
            "chain",
            source,
            "-q",
            "update-vcf-sequence-dictionary",
            "--sequence-dictionary",
            DICT,
            "-o",
            &chained,
        ]);
        let mut args = vec![
            "update-vcf-sequence-dictionary",
            source,
            "-q",
            "--sequence-dictionary",
            DICT,
            "-o",
            &staged,
        ];
        args.extend(index);
        ok(&args);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "first {suffix}"
        );
        // Middle: a transform on each side.
        let (chained, staged) = (d(&format!("mid_c{suffix}")), d(&format!("mid_s{suffix}")));
        let (sites, updated) = (d(&format!("mid_a{suffix}")), d(&format!("mid_b{suffix}")));
        ok(&[
            "chain",
            source,
            "-q",
            "make-sites-only-vcf",
            "update-vcf-sequence-dictionary",
            "--sequence-dictionary",
            DICT,
            "make-sites-only-vcf",
            "--sample",
            "S1",
            "-o",
            &chained,
        ]);
        ok(&[
            "make-sites-only-vcf",
            source,
            "-q",
            "--create-index",
            "false",
            "-o",
            &sites,
        ]);
        ok(&[
            "update-vcf-sequence-dictionary",
            &sites,
            "-q",
            "--sequence-dictionary",
            DICT,
            "-o",
            &updated,
        ]);
        let mut args = vec![
            "make-sites-only-vcf",
            &updated,
            "-q",
            "--sample",
            "S1",
            "-o",
            &staged,
        ];
        args.extend([
            "--create-index",
            if suffix == ".vcf.gz" { "true" } else { "false" },
        ]);
        ok(&args);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "middle {suffix}"
        );
        // Last: after a transform, before the write.
        let (chained, staged) = (d(&format!("last_c{suffix}")), d(&format!("last_s{suffix}")));
        let sites = d(&format!("last_a{suffix}"));
        ok(&[
            "chain",
            source,
            "-q",
            "make-sites-only-vcf",
            "update-vcf-sequence-dictionary",
            "--sequence-dictionary",
            DICT,
            "-o",
            &chained,
        ]);
        ok(&[
            "make-sites-only-vcf",
            source,
            "-q",
            "--create-index",
            "false",
            "-o",
            &sites,
        ]);
        let mut args = vec![
            "update-vcf-sequence-dictionary",
            &sites,
            "-q",
            "--sequence-dictionary",
            DICT,
            "-o",
            &staged,
        ];
        args.extend(index);
        ok(&args);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "last {suffix}"
        );
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn an_index_after_the_transform_follows_the_new_dictionary() {
    let dir = fresh_dir("index");
    let gz = dir.join("r.vcf.gz");
    ok(&[
        "chain",
        CALLS_GZ,
        "-q",
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        DICT,
        "write",
        gz.to_str().expect("path"),
        "--index",
    ]);
    assert_eq!(listing(&dir), ["r.vcf.gz", "r.vcf.gz.tbi"]);
    let plain = dir.join("r.vcf");
    ok(&[
        "chain",
        CALLS,
        "-q",
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        DICT,
        "write",
        plain.to_str().expect("path"),
        "--index",
    ]);
    assert!(dir.join("r.vcf.idx").exists(), "{:?}", listing(&dir));
    // A dictionary without c2 and c3: the index fails on the first record of c2 and no
    // file is left.
    let short = dir.join("short.dict");
    fs::write(&short, "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:5000\n").expect("dict");
    let out = dir.join("n.vcf.gz");
    let run = bammetrics(&[
        "chain",
        CALLS_GZ,
        "-q",
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        short.to_str().expect("path"),
        "write",
        out.to_str().expect("path"),
        "--index",
    ]);
    assert!(!run.status.success());
    assert!(!out.exists(), "{:?}", listing(&dir));
    assert!(!dir.join("n.vcf.gz.tbi").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn misuse_exits_before_the_first_read() {
    let dir = fresh_dir("misuse");
    let out = dir.join("r.vcf.gz").display().to_string();
    let missing = dir.join("none.dict").display().to_string();
    let bad = dir.join("bad.dict");
    fs::write(&bad, "@SQ\tSN:c1\tLN:abc\n").expect("dict");
    let bad = bad.display().to_string();
    for (args, code) in [
        (
            vec!["chain", CALLS, "update-vcf-sequence-dictionary", "-o", &out],
            2,
        ),
        (
            vec![
                "chain",
                CALLS,
                "update-vcf-sequence-dictionary",
                "--sequence-dictionary",
                DICT,
                "--create-index",
                "-o",
                &out,
            ],
            2,
        ),
        (
            vec![
                "chain",
                CALLS,
                "update-vcf-sequence-dictionary",
                "--sequence-dictionary",
                DICT,
                "--keep",
                "-o",
                &out,
            ],
            2,
        ),
        (
            vec![
                "chain",
                CALLS,
                "update-vcf-sequence-dictionary",
                "--sequence-dictionary",
                &missing,
                "-o",
                &out,
            ],
            1,
        ),
        (
            vec![
                "chain",
                CALLS,
                "update-vcf-sequence-dictionary",
                "--sequence-dictionary",
                &bad,
                "-o",
                &out,
            ],
            1,
        ),
    ] {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(code), "{args:?}: {}", stderr(&run));
        assert!(
            listing(&dir).iter().all(|n| n.ends_with(".dict")),
            "{args:?}"
        );
    }
    // On a BAM stream the step is refused naming the stream's kind.
    let run = bammetrics(&[
        "chain",
        "tests/data/markdup.bam",
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        DICT,
        "-o",
        &out,
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_plan_names_the_stream() {
    let run = bammetrics(&[
        "chain",
        CALLS,
        "update-vcf-sequence-dictionary",
        "--sequence-dictionary",
        DICT,
        "-o",
        "/tmp/bammetrics-never-written/r.vcf.gz",
        "--dry-run",
    ]);
    let plan = String::from_utf8_lossy(&run.stdout).into_owned();
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(plan.contains("update-vcf-sequence-dictionary"), "{plan}");
    assert!(plan.contains("dictionary"), "{plan}");
}
