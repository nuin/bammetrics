//! Wave W17: `filter-vcf` as a transform of a variant stream. Chained
//! equals staged at the first, a middle and the last position before
//! `write`, for a `.vcf` and a `.vcf.gz`; a BAM source refuses it; the
//! verb writes what the Picard face writes.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const CALLS: &str = "tests/data/vcf_writer/calls.vcf";
const EDGES: &str = "tests/data/vcf_tools/filter_edges.vcf";
const THRESHOLDS: [&str; 6] = ["--min-gq", "10", "--min-dp", "5", "--min-ab", "0.3"];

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
        "bammetrics-filter-vcf-{}-{name}",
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

fn ok(output: &Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// A staged step: `verb SOURCE ARGS --create-index false -q -o OUT`.
fn stage(verb: &str, source: &str, args: &[&str], out: &str) {
    let mut argv = vec![verb, source, "-q", "--create-index", "false", "-o", out];
    argv.extend(args);
    ok(&bammetrics(&argv));
}

#[test]
fn filter_vcf_chained_equals_staged_at_each_position() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    let sites: &[&str] = &["--sample", "S3", "--sample", "S1"];
    for source in [CALLS, EDGES] {
        let sites: &[&str] = if source == EDGES {
            &["--sample", "A"]
        } else {
            sites
        };
        for suffix in ["vcf", "vcf.gz"] {
            // First: filter-vcf, then make-sites-only-vcf.
            let chained = d(&format!("first.{suffix}"));
            let mut argv = vec!["chain", source, "-q", "filter-vcf"];
            argv.extend(THRESHOLDS);
            argv.push("make-sites-only-vcf");
            argv.extend(sites);
            argv.extend(["write", &chained]);
            ok(&bammetrics(&argv));
            let a = d("first_a.vcf");
            let b = d(&format!("first_b.{suffix}"));
            stage("filter-vcf", source, &THRESHOLDS, &a);
            stage("make-sites-only-vcf", &a, sites, &b);
            assert_eq!(text(Path::new(&chained)), text(Path::new(&b)), "{source}");
            // Last: make-sites-only-vcf, then filter-vcf.
            let chained = d(&format!("last.{suffix}"));
            let mut argv = vec!["chain", source, "-q", "make-sites-only-vcf"];
            argv.extend(sites);
            argv.push("filter-vcf");
            argv.extend(THRESHOLDS);
            argv.extend(["write", &chained]);
            ok(&bammetrics(&argv));
            let a = d("last_a.vcf");
            let b = d(&format!("last_b.{suffix}"));
            stage("make-sites-only-vcf", source, sites, &a);
            stage("filter-vcf", &a, &THRESHOLDS, &b);
            assert_eq!(text(Path::new(&chained)), text(Path::new(&b)), "{source}");
            // Middle: between two make-sites-only-vcf steps, the first
            // keeping every sample in sorted order (of the edges, A alone:
            // B holds an FT the header lacks, which MakeSitesOnlyVcf refuses).
            let all: &[&str] = if source == EDGES {
                &["--sample", "A"]
            } else {
                &["--sample", "S2", "--sample", "S3", "--sample", "S1"]
            };
            let chained = d(&format!("middle.{suffix}"));
            let mut argv = vec!["chain", source, "-q", "make-sites-only-vcf"];
            argv.extend(all);
            argv.push("filter-vcf");
            argv.extend(THRESHOLDS);
            argv.push("make-sites-only-vcf");
            argv.extend(sites);
            argv.extend(["write", &chained]);
            ok(&bammetrics(&argv));
            let a = d("middle_a.vcf");
            let b = d("middle_b.vcf");
            let c = d(&format!("middle_c.{suffix}"));
            stage("make-sites-only-vcf", source, all, &a);
            stage("filter-vcf", &a, &THRESHOLDS, &b);
            stage("make-sites-only-vcf", &b, sites, &c);
            assert_eq!(text(Path::new(&chained)), text(Path::new(&c)), "{source}");
            if suffix == "vcf" {
                assert_eq!(
                    fs::read(&chained).expect("chained"),
                    fs::read(&c).expect("staged")
                );
            }
        }
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_verb_writes_what_the_picard_face_writes() {
    let dir = fresh_dir("faces");
    let verb = dir.join("verb.vcf.gz").display().to_string();
    let picard = dir.join("picard.vcf.gz").display().to_string();
    let mut argv = vec!["filter-vcf", EDGES, "-q", "-o", &verb];
    argv.extend(THRESHOLDS);
    ok(&bammetrics(&argv));
    let output = format!("O={picard}");
    ok(&bammetrics(&[
        "FilterVcf",
        &format!("I={EDGES}"),
        &output,
        "MIN_GQ=10",
        "MIN_DP=5",
        "MIN_AB=0.3",
    ]));
    assert_eq!(text(Path::new(&verb)), text(Path::new(&picard)));
    assert!(dir.join("verb.vcf.gz.tbi").exists());
    let chained = dir.join("chained.vcf.gz").display().to_string();
    let mut argv = vec!["chain", EDGES, "-q", "filter-vcf"];
    argv.extend(THRESHOLDS);
    argv.extend(["-o", &chained]);
    ok(&bammetrics(&argv));
    assert_eq!(text(Path::new(&chained)), text(Path::new(&picard)));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_bam_source_and_the_write_options_are_refused() {
    let dir = fresh_dir("refused");
    let out = dir.join("x").display().to_string();
    let run = bammetrics(&[
        "chain",
        "tests/data/insert_size.bam",
        "filter-vcf",
        "-o",
        &out,
    ]);
    assert_eq!(run.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(stderr.contains("FilterVcf reads VCF records"), "{stderr}");
    for option in [
        &["--create-index", "true"][..],
        &["--javascript-file", "x.js"],
    ] {
        let mut argv = vec!["chain", CALLS, "filter-vcf"];
        argv.extend(option);
        argv.extend(["-o", "/dev/null/x.vcf.gz"]);
        let run = bammetrics(&argv);
        assert_eq!(run.status.code(), Some(2), "{option:?}");
    }
    assert_eq!(fs::read_dir(&dir).expect("dir").count(), 0);
    fs::remove_dir_all(dir).expect("clean");
}

/// docs/07 D264: on a header with no `##contig` line, `-o r.vcf.gz` after
/// `filter-vcf`, `rename-sample-in-vcf` or `fix-vcf-header --header` writes
/// the VCF and the `.tbi` the staged tool writes (the record contigs at
/// length 0). A chain with no transform in front still refuses the index,
/// as `VcfFormatConverter` does.
#[test]
fn a_header_with_no_contig_line_gets_the_tools_tbi_in_a_chain() {
    let dir = fresh_dir("nocontig");
    let source = "tests/data/vcf_tools/filter_nocontig.vcf";
    let one = dir.join("one.vcf");
    let lines: String = fs::read_to_string(root().join(source))
        .expect("fixture")
        .lines()
        .map(|line| {
            let mut fields: Vec<&str> = line.split('\t').collect();
            if !line.starts_with("##") {
                fields.truncate(10);
            }
            fields.join("\t") + "\n"
        })
        .collect();
    fs::write(&one, lines).expect("one-sample fixture");
    let one = one.display().to_string();
    // The fixture's header with the `FT` line `filter-vcf` adds, which its
    // records use.
    let header = dir.join("header.vcf");
    let text_of_source = fs::read_to_string(root().join(source)).expect("fixture");
    let ft = "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">\n";
    fs::write(
        &header,
        text_of_source.replacen("##INFO", &format!("{ft}##INFO"), 1),
    )
    .expect("header fixture");
    let header = header.display().to_string();
    let cases: [(&str, &str, &[&str]); 3] = [
        ("filter", source, &["filter-vcf"]),
        (
            "rename",
            &one,
            &["rename-sample-in-vcf", "--new-sample-name", "Z"],
        ),
        ("fix", source, &["fix-vcf-header", "--header", &header]),
    ];
    for (name, input, step) in cases {
        let staged = dir.join(format!("{name}.staged.vcf.gz"));
        let chained = dir.join(format!("{name}.chained.vcf.gz"));
        let mut argv = vec![step[0], input, "-q"];
        if name == "rename" {
            argv.push("--create-index");
        }
        argv.extend(&step[1..]);
        let staged_text = staged.display().to_string();
        argv.extend(["-o", &staged_text]);
        ok(&bammetrics(&argv));
        let chained_text = chained.display().to_string();
        let mut argv = vec!["chain", input, "-q"];
        argv.extend(step);
        argv.extend(["-o", &chained_text]);
        ok(&bammetrics(&argv));
        assert_eq!(text(&chained), text(&staged), "{name}");
        let tbi = |path: &Path| fs::read(format!("{}.tbi", path.display())).expect("tbi");
        assert_eq!(tbi(&chained), tbi(&staged), "{name}");
    }
    let copy = dir.join("copy.vcf.gz").display().to_string();
    let run = bammetrics(&["chain", source, "-q", "-o", &copy]);
    assert_eq!(run.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("A sequence dictionary must be available")
    );
    assert!(!Path::new(&copy).exists());
    fs::remove_dir_all(dir).expect("clean");
}
