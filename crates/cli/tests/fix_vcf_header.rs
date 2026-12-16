//! Wave W17: `fix-vcf-header` as a transform of a variant stream in
//! replace mode. Chained equals staged at the first, a middle and the last
//! position before the write, for a `.vcf` and a `.vcf.gz`; a bare key
//! after the step reads back as a reader of the step's file reads it
//! (docs/07, the `FLG=.` decision); rebuild mode and a BAM stream are
//! refused.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const CALLS: &str = "tests/data/vcf_writer/calls.vcf";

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

fn run(args: &[&str]) {
    let output = bammetrics(args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-fix-vcf-header-chain-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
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

/// `calls.vcf` with its sample columns `S1 S2 S3` swapped to `S2 S1 S3`,
/// so the codec decodes the genotypes and the step writes them by name.
fn unsorted(dir: &Path) -> PathBuf {
    let source = fs::read_to_string(root().join(CALLS)).expect("calls");
    let mut out = String::new();
    for line in source.lines() {
        if line.starts_with("##") {
            out.push_str(line);
        } else {
            let mut fields: Vec<&str> = line.split('\t').collect();
            if fields.len() > 10 {
                fields.swap(9, 10);
            }
            out.push_str(&fields.join("\t"));
        }
        out.push('\n');
    }
    let path = dir.join("unsorted.vcf");
    fs::write(&path, out).expect("unsorted input");
    path
}

/// A header with lines `calls.vcf` lacks, a changed description and the
/// samples `samples`.
fn header(dir: &Path, name: &str, samples: &[&str]) -> PathBuf {
    let source = fs::read_to_string(root().join(CALLS)).expect("calls");
    let mut out: String = source
        .lines()
        .filter(|l| l.starts_with("##"))
        .map(|l| l.replace("\"Depth\"", "\"Read depth\"") + "\n")
        .collect();
    out.push_str(
        "##INFO=<ID=FLG,Number=.,Type=String,Description=\"Bare\">\n\
         ##FILTER=<ID=extra,Description=\"Not used\">\n##zextra=1\n",
    );
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if !samples.is_empty() {
        out.push_str("\tFORMAT");
        for sample in samples {
            out.push('\t');
            out.push_str(sample);
        }
    }
    out.push('\n');
    let path = dir.join(name);
    fs::write(&path, out).expect("header");
    path
}

#[test]
fn fix_vcf_header_chained_equals_staged() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    let input = unsorted(&dir).display().to_string();
    let whole = header(&dir, "whole.vcf", &["S3", "S2", "S1"])
        .display()
        .to_string();
    let two = header(&dir, "two.vcf", &["T"]).display().to_string();
    for suffix in ["vcf", "vcf.gz"] {
        // First position: the step reads the source.
        let chained = d(&format!("first.{suffix}"));
        let staged = d(&format!("first_staged.{suffix}"));
        run(&[
            "chain",
            &input,
            "-q",
            "fix-vcf-header",
            "--header",
            &whole,
            "-o",
            &chained,
        ]);
        run(&[
            "fix-vcf-header",
            &input,
            "-q",
            "--header",
            &whole,
            "-o",
            &staged,
        ]);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "first {suffix}"
        );

        // A middle position: a transform on each side.
        let chained = d(&format!("middle.{suffix}"));
        let (a, b, c) = (d("m1.vcf.gz"), d("m2.vcf.gz"), d(&format!("m3.{suffix}")));
        run(&[
            "chain",
            &input,
            "-q",
            "make-sites-only-vcf",
            "--sample",
            "S2",
            "--sample",
            "S1",
            "fix-vcf-header",
            "--header",
            &two,
            "--enforce-same-samples",
            "false",
            "make-sites-only-vcf",
            "--sample",
            "S1",
            "-o",
            &chained,
        ]);
        run(&[
            "make-sites-only-vcf",
            &input,
            "-q",
            "--sample",
            "S2",
            "--sample",
            "S1",
            "-o",
            &a,
        ]);
        run(&[
            "fix-vcf-header",
            &a,
            "-q",
            "--header",
            &two,
            "--enforce-same-samples",
            "false",
            "-o",
            &b,
        ]);
        run(&["make-sites-only-vcf", &b, "-q", "--sample", "S1", "-o", &c]);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&c)),
            "middle {suffix}"
        );

        // The last position before an explicit write step with its index.
        let chained = d(&format!("last.{suffix}"));
        let (a, b) = (d("l1.vcf.gz"), d(&format!("l2.{suffix}")));
        run(&[
            "chain",
            &input,
            "-q",
            "make-sites-only-vcf",
            "--sample",
            "S3",
            "--sample",
            "S1",
            "--sample",
            "S2",
            "fix-vcf-header",
            "--header",
            &whole,
            "write",
            &chained,
            "--index",
        ]);
        run(&[
            "make-sites-only-vcf",
            &input,
            "-q",
            "--sample",
            "S3",
            "--sample",
            "S1",
            "--sample",
            "S2",
            "-o",
            &a,
        ]);
        run(&["fix-vcf-header", &a, "-q", "--header", &whole, "-o", &b]);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&b)),
            "last {suffix}"
        );
        let index = if suffix == "vcf" { ".idx" } else { ".tbi" };
        assert!(
            Path::new(&format!("{chained}{index}")).exists(),
            "{chained}{index}"
        );
    }
    let first = text(&dir.join("first.vcf"));
    assert!(first.contains("##zextra=1\n"), "{first}");
    assert!(
        first.contains("\tFORMAT\tS3\tS2\tS1\n"),
        "the header's columns"
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// A key alone the input does not declare stays bare in the tool's file;
/// the chain hands the steps after the step what a reader of that file
/// reads, `FLG=.` under the header's `Number=.` line.
#[test]
fn a_bare_key_reads_back_as_the_file_of_the_step_reads() {
    let dir = fresh_dir("flag");
    let d = |name: &str| dir.join(name).display().to_string();
    let source = fs::read_to_string(root().join(CALLS)).expect("calls");
    let input = dir.join("flag.vcf");
    let with_flag = source.replacen("\t50\tPASS\t.\t", "\t50\tPASS\tFLG\t", 1);
    assert_ne!(with_flag, source, "one record gets FLG");
    fs::write(&input, with_flag).expect("input");
    let input = input.display().to_string();
    let head = header(&dir, "h.vcf", &["S1", "S2", "S3"])
        .display()
        .to_string();
    let (staged, read_back, chained) = (d("staged.vcf"), d("read_back.vcf"), d("chained.vcf"));
    run(&[
        "fix-vcf-header",
        &input,
        "-q",
        "--header",
        &head,
        "-o",
        &staged,
    ]);
    run(&["chain", &staged, "-q", "-o", &read_back]);
    run(&[
        "chain",
        &input,
        "-q",
        "fix-vcf-header",
        "--header",
        &head,
        "-o",
        &chained,
    ]);
    let staged = text(Path::new(&staged));
    let chained = text(Path::new(&chained));
    assert!(staged.contains("\tPASS\tFLG\t"), "the tool writes it bare");
    assert!(
        chained.contains("\tPASS\tFLG=.\t"),
        "the chain reads it back"
    );
    assert_eq!(chained, text(Path::new(&read_back)));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn rebuild_mode_and_a_bam_stream_are_refused() {
    let dir = fresh_dir("refused");
    let out = dir.join("r.vcf.gz").display().to_string();
    let output = bammetrics(&["chain", CALLS, "fix-vcf-header", "-o", &out]);
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("FixVcfHeader without HEADER reads the VCF twice; run it on its own"),
        "{stderr}"
    );
    let output = bammetrics(&[
        "chain",
        CALLS,
        "fix-vcf-header",
        "--header",
        CALLS,
        "--check-first-n-records",
        "3",
        "-o",
        &out,
    ]);
    assert_eq!(output.status.code(), Some(2));
    let prefix = dir.join("r").display().to_string();
    let output = bammetrics(&[
        "chain",
        "tests/data/markdup.bam",
        "fix-vcf-header",
        "--header",
        CALLS,
        "-o",
        &prefix,
    ]);
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("FixVcfHeader reads VCF records"),
        "{stderr}"
    );
    assert!(fs::read_dir(&dir).expect("dir").next().is_none(), "no file");
    fs::remove_dir_all(dir).expect("clean");
}
