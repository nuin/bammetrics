//! Wave W17: `gather-vcfs`, Picard's `GatherVcfs`, as a verb and on the
//! Picard face, and its refusal as a step of either stream kind (it reads
//! several VCF files).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const DIR: &str = "tests/data/vcf_gather";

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
        "bammetrics-gather-vcfs-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn fixture(name: &str) -> String {
    format!("{DIR}/{name}")
}

/// The record lines of a VCF, plain or BGZF.
fn records(path: &Path) -> Vec<String> {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = Vec::new();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        out.push(line.clone());
    }
    out
}

#[test]
fn the_verb_and_the_picard_face_gather_the_same_records() {
    let dir = fresh_dir("faces");
    let verb_out = dir.join("verb.vcf");
    let picard_out = dir.join("picard.vcf");
    let verb = bammetrics(&[
        "gather-vcfs",
        &fixture("c1.vcf"),
        &fixture("c3.vcf"),
        &fixture("c2.vcf"),
        "-o",
        verb_out.to_str().expect("utf-8"),
    ]);
    assert!(verb.status.success(), "{}", stderr(&verb));
    let picard = bammetrics(&[
        "GatherVcfs",
        &format!("I={}", fixture("c1.vcf")),
        &format!("I={}", fixture("c3.vcf")),
        &format!("I={}", fixture("c2.vcf")),
        &format!("O={}", picard_out.display()),
    ]);
    assert!(picard.status.success(), "{}", stderr(&picard));
    assert_eq!(
        fs::read(&verb_out).expect("verb"),
        fs::read(&picard_out).expect("picard")
    );
    let mut expected = records(&root().join(fixture("c1.vcf")));
    expected.extend(records(&root().join(fixture("c2.vcf"))));
    assert_eq!(records(&verb_out).len(), expected.len());
    assert!(dir.join("verb.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_list_reordered_block_copies_into_a_vcf_gz() {
    let dir = fresh_dir("list");
    let out = dir.join("all.vcf.gz");
    let run = bammetrics(&[
        "gather-vcfs",
        &fixture("shards.list"),
        "--reorder-input-by-first-variant",
        "true",
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("Index creation not currently supported"),
        "{}",
        stderr(&run)
    );
    let first = fs::read(root().join(fixture("c1.vcf.gz"))).expect("c1");
    let bytes = fs::read(&out).expect("out");
    assert!(bytes.starts_with(&first[..first.len() - 28]));
    assert_eq!(records(&out).len(), 113 + 51);
    assert!(!dir.join("all.vcf.gz.tbi").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn failures_keep_an_earlier_output_and_refuse_an_input() {
    let dir = fresh_dir("failures");
    let out = dir.join("out.vcf");
    fs::write(&out, "earlier").expect("earlier");
    let reversed = bammetrics(&[
        "gather-vcfs",
        &fixture("c2.vcf"),
        &fixture("c1.vcf"),
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert_eq!(reversed.status.code(), Some(1), "{}", stderr(&reversed));
    assert!(stderr(&reversed).contains("is not after first record"));
    assert_eq!(fs::read(&out).expect("kept"), b"earlier");
    let copy = dir.join("c1.vcf");
    fs::copy(root().join(fixture("c1.vcf")), &copy).expect("copy");
    let same = bammetrics(&[
        "GatherVcfs",
        &format!("I={}", copy.display()),
        &format!("O={}", copy.display()),
    ]);
    assert!(!same.status.success());
    assert!(stderr(&same).contains("is an input"), "{}", stderr(&same));
    assert_eq!(
        fs::read(&copy).expect("kept"),
        fs::read(root().join(fixture("c1.vcf"))).expect("fixture")
    );
    let bare = bammetrics(&[
        "GatherVcfs",
        &format!("I={}", fixture("nocontigs.vcf")),
        &format!("O={}", dir.join("bare.vcf").display()),
    ]);
    assert!(
        stderr(&bare).contains("must contain ##contig lines"),
        "{}",
        stderr(&bare)
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn it_is_refused_as_a_step_of_either_stream() {
    let dir = fresh_dir("chain");
    let prefix = dir.join("r").display().to_string();
    for source in ["tests/data/markdup.bam", "tests/data/vcf_writer/calls.vcf"] {
        let run = bammetrics(&["chain", source, "gather-vcfs", "-o", &prefix]);
        assert_eq!(run.status.code(), Some(2), "{source}: {}", stderr(&run));
        assert!(
            stderr(&run).contains("reads several VCFs"),
            "{source}: {}",
            stderr(&run)
        );
        assert!(stderr(&run).contains("it cannot be a step"));
    }
    assert!(fs::read_dir(&dir).expect("dir").next().is_none());
    fs::remove_dir_all(dir).expect("clean");
}
