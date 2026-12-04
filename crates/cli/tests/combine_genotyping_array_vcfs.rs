//! Wave W18: `combine-genotyping-array-vcfs`, Picard's
//! `CombineGenotypingArrayVcfs`, as a verb and on the Picard face, and its
//! refusal as a step of either stream kind (it reads several VCF files).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const DIR: &str = "tests/data/vcf_combine";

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
        "bammetrics-combine-arrays-{}-{name}",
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

/// The lines of a VCF, plain or BGZF, header lines included.
fn lines(path: &Path) -> Vec<String> {
    let mut reader = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out: Vec<String> = reader.header().text().lines().map(str::to_owned).collect();
    let mut line = String::new();
    while reader.next_line(&mut line).expect("reads") {
        out.push(line.clone());
    }
    out
}

#[test]
fn the_verb_and_the_picard_face_combine_the_same_records() {
    let dir = fresh_dir("faces");
    let verb_out = dir.join("verb.vcf");
    let picard_out = dir.join("picard.vcf");
    let verb = bammetrics(&[
        "combine-genotyping-array-vcfs",
        &fixture("well_0.vcf"),
        &fixture("well_1.vcf.gz"),
        "-o",
        verb_out.to_str().expect("utf-8"),
    ]);
    assert!(verb.status.success(), "{}", stderr(&verb));
    let picard = bammetrics(&[
        "CombineGenotypingArrayVcfs",
        &format!("I={}", fixture("well_0.vcf")),
        &format!("I={}", fixture("well_1.vcf.gz")),
        &format!("O={}", picard_out.display()),
    ]);
    assert!(picard.status.success(), "{}", stderr(&picard));
    assert_eq!(
        fs::read(&verb_out).expect("verb"),
        fs::read(&picard_out).expect("picard")
    );
    let out = lines(&verb_out);
    let input = lines(&root().join(fixture("well_0.vcf")));
    let records = |lines: &[String]| lines.iter().filter(|l| !l.starts_with('#')).count();
    assert_eq!(records(&out), records(&input));
    assert!(out.iter().any(|l| l.ends_with("\tFORMAT\tA1\tB1\tB2")));
    assert!(!out.iter().any(|l| l.starts_with("##sampleAlias=")));
    assert!(dir.join("verb.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_list_into_a_vcf_gz_gets_a_tbi_without_create_index() {
    let dir = fresh_dir("list");
    let out = dir.join("all.vcf.gz");
    let run = bammetrics(&[
        "combine-genotyping-array-vcfs",
        &fixture("wells.list"),
        "--create-index",
        "false",
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(
        lines(&out)
            .iter()
            .any(|l| l.ends_with("\tFORMAT\tB1\tB2\tA1"))
    );
    assert!(dir.join("all.vcf.gz.tbi").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn failures_keep_an_earlier_output_and_refuse_an_input() {
    let dir = fresh_dir("failures");
    let out = dir.join("out.vcf");
    fs::write(&out, "earlier").expect("earlier");
    let short = bammetrics(&[
        "combine-genotyping-array-vcfs",
        &fixture("well_1.vcf"),
        &fixture("short.vcf"),
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert_eq!(short.status.code(), Some(1), "{}", stderr(&short));
    assert!(stderr(&short).contains("Mismatch in number of variants among input VCFs"));
    assert_eq!(fs::read(&out).expect("kept"), b"earlier");
    assert!(!dir.join("out.vcf.idx").exists());
    let copy = dir.join("well_0.vcf");
    fs::copy(root().join(fixture("well_0.vcf")), &copy).expect("copy");
    let same = bammetrics(&[
        "combine-genotyping-array-vcfs",
        copy.to_str().expect("utf-8"),
        "-o",
        copy.to_str().expect("utf-8"),
    ]);
    assert_eq!(same.status.code(), Some(2), "{}", stderr(&same));
    assert!(stderr(&same).contains("is an input"), "{}", stderr(&same));
    assert_eq!(
        fs::read(&copy).expect("kept"),
        fs::read(root().join(fixture("well_0.vcf"))).expect("fixture")
    );
    let bare = bammetrics(&[
        "CombineGenotypingArrayVcfs",
        &format!("I={}", fixture("nocontigs.vcf")),
        &format!("O={}", dir.join("bare.vcf").display()),
    ]);
    assert!(
        stderr(&bare).contains("A sequence dictionary must be available"),
        "{}",
        stderr(&bare)
    );
    let twice = bammetrics(&[
        "CombineGenotypingArrayVcfs",
        &format!("I={}", fixture("well_0.vcf")),
        &format!("I={}", fixture("well_0.vcf.gz")),
        &format!("O={}", dir.join("twice.vcf").display()),
    ]);
    assert!(
        stderr(&twice).contains("contains a sample entry (A1) that appears in another input file."),
        "{}",
        stderr(&twice)
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn it_is_refused_as_a_step_of_either_stream() {
    let dir = fresh_dir("chain");
    let prefix = dir.join("r").display().to_string();
    for source in ["tests/data/markdup.bam", "tests/data/vcf_writer/calls.vcf"] {
        let run = bammetrics(&[
            "chain",
            source,
            "combine-genotyping-array-vcfs",
            "-o",
            &prefix,
        ]);
        assert_eq!(run.status.code(), Some(2), "{source}: {}", stderr(&run));
        assert!(
            stderr(&run).contains("reads several arrays VCFs in lock step"),
            "{source}: {}",
            stderr(&run)
        );
        assert!(stderr(&run).contains("it cannot be a step"));
    }
    assert!(fs::read_dir(&dir).expect("dir").next().is_none());
    fs::remove_dir_all(dir).expect("clean");
}
