//! Wave W18: `merge-vcfs`, Picard's `MergeVcfs`, as a verb and on the Picard
//! face, and its refusal as a step of either stream kind (it reads several VCF
//! files).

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
        "bammetrics-merge-vcfs-{}-{name}",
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

fn records(path: &Path) -> Vec<String> {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = Vec::new();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        if !line.starts_with('#') {
            out.push(line.clone());
        }
    }
    out
}

#[test]
fn the_verb_and_the_picard_face_merge_the_same_records() {
    let dir = fresh_dir("faces");
    let verb_out = dir.join("verb.vcf");
    let picard_out = dir.join("picard.vcf");
    let verb = bammetrics(&[
        "merge-vcfs",
        &fixture("c2.vcf"),
        &fixture("c3.vcf"),
        &fixture("c1.vcf"),
        "-o",
        verb_out.to_str().expect("utf-8"),
    ]);
    assert!(verb.status.success(), "{}", stderr(&verb));
    let picard = bammetrics(&[
        "MergeVcfs",
        &format!("I={}", fixture("c2.vcf")),
        &format!("I={}", fixture("c3.vcf")),
        &format!("I={}", fixture("c1.vcf")),
        &format!("O={}", picard_out.display()),
    ]);
    assert!(picard.status.success(), "{}", stderr(&picard));
    assert_eq!(
        fs::read(&verb_out).expect("verb"),
        fs::read(&picard_out).expect("picard")
    );
    // The shards come out in contig order whatever the order given.
    let mut expected = records(&root().join(fixture("c1.vcf")));
    expected.extend(records(&root().join(fixture("c2.vcf"))));
    assert_eq!(records(&verb_out), expected);
    assert!(dir.join("verb.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_gz_output_gets_a_tbi_and_create_index_false_none() {
    let dir = fresh_dir("index");
    let out = dir.join("m.vcf.gz");
    let run = bammetrics(&[
        "merge-vcfs",
        &fixture("shards.list"),
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(dir.join("m.vcf.gz.tbi").exists());
    assert_eq!(records(&out).len(), 113 + 51);
    let bare = dir.join("bare.vcf");
    let run = bammetrics(&[
        "MergeVcfs",
        &format!("I={}", fixture("c1.vcf")),
        &format!("O={}", bare.display()),
        "CREATE_INDEX=false",
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(!dir.join("bare.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn failures_keep_an_earlier_output_and_refuse_an_input() {
    let dir = fresh_dir("failures");
    let out = dir.join("out.vcf");
    fs::write(&out, "earlier").expect("earlier");
    let bare = bammetrics(&[
        "merge-vcfs",
        &fixture("nocontigs.vcf"),
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert_eq!(bare.status.code(), Some(1), "{}", stderr(&bare));
    assert!(
        stderr(&bare).contains("A sequence dictionary must be available"),
        "{}",
        stderr(&bare)
    );
    assert_eq!(fs::read(&out).expect("kept"), b"earlier");
    assert!(!dir.join("out.vcf.idx").exists());
    let copy = dir.join("c1.vcf");
    fs::copy(root().join(fixture("c1.vcf")), &copy).expect("copy");
    let same = bammetrics(&[
        "MergeVcfs",
        &format!("I={}", copy.display()),
        &format!("O={}", copy.display()),
    ]);
    assert!(!same.status.success(), "{}", stderr(&same));
    assert!(stderr(&same).contains("is an input"), "{}", stderr(&same));
    assert_eq!(
        fs::read(&copy).expect("kept"),
        fs::read(root().join(fixture("c1.vcf"))).expect("fixture")
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn it_is_refused_as_a_step_of_either_stream() {
    let dir = fresh_dir("chain");
    let prefix = dir.join("r").display().to_string();
    for source in ["tests/data/markdup.bam", "tests/data/vcf_writer/calls.vcf"] {
        let run = bammetrics(&["chain", source, "merge-vcfs", "-o", &prefix]);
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
