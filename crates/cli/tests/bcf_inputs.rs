//! Wave W20: a BCF as the input of the VCF tools and the source of a chain.
//! A chain from a BCF writes the bytes the tool writes on its own (chained
//! equals staged), `-o r.bcf` included; the side record of each record
//! (stored floats, uncapped `GQ`) reaches the tools that compute on it; a
//! tool Picard runs with `VCFCodec` alone fails on a BCF.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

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
        "bammetrics-bcf-inputs-{}-{name}",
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

fn ok(run: &Output) {
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
}

fn read(path: &Path) -> Vec<u8> {
    fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The record lines of a VCF or BCF, as bammetrics reads them.
fn records(path: &Path) -> Vec<String> {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = Vec::new();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        out.push(line.clone());
    }
    out
}

/// `chain X.bcf + make-sites-only-vcf + write s.bcf` writes the bytes of
/// `MakeSitesOnlyVcf I=X.bcf O=s.bcf`, and so does the short form with
/// `-o r.bcf`; the floats are the ones the BCF stores.
#[test]
fn sites_only_bcf_chained_equals_staged() {
    let dir = fresh_dir("sites");
    for name in ["calls", "ifloat", "u", "edge"] {
        let source = format!("tests/data/bcf/{name}.bcf");
        let staged = dir.join(format!("{name}.staged.bcf"));
        ok(&bammetrics(&[
            "MakeSitesOnlyVcf",
            &format!("I={source}"),
            &format!("O={}", staged.display()),
        ]));
        let chained = dir.join(format!("{name}.chained.bcf"));
        ok(&bammetrics(&[
            "chain",
            &source,
            "+",
            "make-sites-only-vcf",
            "+",
            "write",
            &chained.display().to_string(),
        ]));
        assert_eq!(read(&chained), read(&staged), "{name}: + write");
        let short = dir.join(format!("{name}.short.bcf"));
        ok(&bammetrics(&[
            "chain",
            &source,
            "make-sites-only-vcf",
            "-o",
            &short.display().to_string(),
        ]));
        assert_eq!(read(&short), read(&staged), "{name}: -o r.bcf");
        // The same records as the VCF the tool writes from the BCF (`edge`
        // holds a string the VCF text prints as `?`, ISO-8859-1).
        if name == "edge" {
            continue;
        }
        let text = dir.join(format!("{name}.vcf"));
        ok(&bammetrics(&[
            "MakeSitesOnlyVcf",
            &format!("I={source}"),
            &format!("O={}", text.display()),
        ]));
        assert_eq!(records(&staged), records(&text), "{name}: records");
    }
    fs::remove_dir_all(dir).expect("clean");
}

/// FilterVcf reads `QD=1.9999999` as the stored float 1.99999988, under
/// `MIN_QD=2`, chained and staged; the printed `QD=2.00` would pass.
#[test]
fn filter_vcf_reads_the_stored_float() {
    let dir = fresh_dir("filter");
    let staged = dir.join("staged.vcf");
    ok(&bammetrics(&[
        "FilterVcf",
        "I=tests/data/bcf/qd.bcf",
        "MIN_QD=2",
        &format!("O={}", staged.display()),
    ]));
    let chained = dir.join("chained.vcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/qd.bcf",
        "+",
        "filter-vcf",
        "--min-qd",
        "2",
        "+",
        "write",
        &chained.display().to_string(),
    ]));
    let staged_records = records(&staged);
    assert_eq!(records(&chained), staged_records);
    assert!(
        staged_records
            .iter()
            .any(|r| r.split('\t').nth(6).is_some_and(|f| f.contains("LowQD"))),
        "{staged_records:?}"
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// RenameSampleInVcf on a BCF: htsjdk's decoded genotype keeps the BCF's
/// name, so the renamed sample is written missing, chained and staged.
#[test]
fn rename_sample_of_a_bcf_writes_missing_genotypes() {
    let dir = fresh_dir("rename");
    let staged = dir.join("staged.vcf");
    ok(&bammetrics(&[
        "RenameSampleInVcf",
        "I=tests/data/bcf/truth.bcf",
        "NEW_SAMPLE_NAME=X",
        &format!("O={}", staged.display()),
    ]));
    let chained = dir.join("chained.vcf");
    ok(&bammetrics(&[
        "chain",
        "tests/data/bcf/truth.bcf",
        "+",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "+",
        "write",
        &chained.display().to_string(),
    ]));
    let lines = records(&staged);
    assert_eq!(records(&chained), lines);
    assert!(
        lines.iter().all(|r| r
            .split('\t')
            .nth(9)
            .is_some_and(|s| s.starts_with("./.") || s.starts_with('.'))),
        "{lines:?}"
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// MakeVcfSampleNameMap reads every input with `VCFCodec` in Picard: a BCF
/// has no `#CHROM` line to it. Exit 1, no file.
#[test]
fn make_vcf_sample_name_map_fails_on_a_bcf() {
    let dir = fresh_dir("map");
    let out = dir.join("map.txt");
    let run = bammetrics(&[
        "MakeVcfSampleNameMap",
        "INPUT=tests/data/bcf/truth.bcf",
        &format!("OUTPUT={}", out.display()),
    ]);
    assert_eq!(run.status.code(), Some(1), "{run:?}");
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(
        stderr.contains("Failed to create reader from file://"),
        "{stderr}"
    );
    assert!(
        stderr.contains("We never saw the required CHROM header line"),
        "{stderr}"
    );
    assert!(listing(&dir).is_empty());
    fs::remove_dir_all(dir).expect("clean");
}

/// Each VCF tool that refused a `.bcf` name before wave W20 reads one.
#[test]
fn every_vcf_tool_reads_a_bcf() {
    let dir = fresh_dir("tools");
    let o = |name: &str| format!("O={}", dir.join(name).display());
    let runs: Vec<Vec<String>> = vec![
        vec![
            "SortVcf".into(),
            "I=tests/data/bcf/ooo.bcf".into(),
            o("sort.vcf"),
        ],
        vec![
            "MergeVcfs".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("merge.vcf"),
        ],
        vec![
            "GatherVcfs".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("gather.vcf"),
        ],
        vec![
            "FixVcfHeader".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("fix.vcf"),
        ],
        vec![
            "UpdateVcfSequenceDictionary".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            "SD=tests/data/bcf/calls.bcf".into(),
            o("update.vcf"),
        ],
        vec![
            "SplitVcfs".into(),
            "I=tests/data/bcf/types.bcf".into(),
            format!("SNP_OUTPUT={}", dir.join("snp.vcf").display()),
            format!("INDEL_OUTPUT={}", dir.join("indel.vcf").display()),
            "STRICT=false".into(),
        ],
        vec![
            "VcfToIntervalList".into(),
            "I=tests/data/bcf/calls.bcf".into(),
            o("calls.interval_list"),
        ],
    ];
    for args in &runs {
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        ok(&bammetrics(&args));
    }
    // The records of a BCF sorted equal the records of its VCF sorted.
    let from_vcf = dir.join("sort_text.vcf");
    ok(&bammetrics(&[
        "SortVcf",
        "I=tests/data/bcf/ooo.pk.vcf",
        &format!("O={}", from_vcf.display()),
    ]));
    assert_eq!(records(&dir.join("sort.vcf")), records(&from_vcf));
    fs::remove_dir_all(dir).expect("clean");
}
