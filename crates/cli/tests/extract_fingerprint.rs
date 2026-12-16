//! Wave W28: `extract-fingerprint` and `identify-contaminant` against the
//! Picard face of `ExtractFingerprint` and `IdentifyContaminant`, and the
//! two tools as chain taps. The verb, the face and the tap write the same
//! VCF (apart from `##fileDate`) and its index; a failed run leaves no file.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const P0: &str = "tests/data/fingerprint/p0.bam";
const P0_CRAM: &str = "tests/data/fingerprint/p0.cram";
const MIX: &str = "tests/data/fingerprint/mix.bam";
const PEOPLE: &str = "tests/data/fingerprint/people.vcf";
const MAP: &str = "tests/data/fingerprint/map.haplotype_map.txt";
const NOALLELE: &str = "tests/data/fingerprint/ref_noallele.haplotype_map.txt";
const REF: &str = "tests/data/fingerprint/ref.fa";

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
        "bammetrics-extract-fingerprint-cli-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn ok(output: &Output) {
    assert!(output.status.success(), "{}", stderr(output));
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("read dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// A VCF's text without `##fileDate`, the time it was written.
fn vcf(path: &Path) -> String {
    fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|l| !l.starts_with("##fileDate="))
        .map(|l| format!("{l}\n"))
        .collect()
}

fn records(path: &Path) -> Vec<String> {
    vcf(path)
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

fn path(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

#[test]
fn verb_equals_picard_face() {
    for (class, verb, input, extra) in [
        (
            "ExtractFingerprint",
            "extract-fingerprint",
            P0,
            "LOCUS_MAX_READS=5",
        ),
        ("IdentifyContaminant", "identify-contaminant", MIX, "C=0.3"),
    ] {
        let dir = fresh_dir(verb);
        let face = path(&dir, "face.vcf");
        ok(&bammetrics(&[
            class,
            &format!("I={input}"),
            &format!("H={MAP}"),
            &format!("R={REF}"),
            extra,
            &format!("O={face}"),
        ]));
        let (key, value) = extra.split_once('=').unwrap();
        let flag = if key == "C" {
            "--contamination".to_owned()
        } else {
            format!("--{}", key.to_ascii_lowercase().replace('_', "-"))
        };
        let verb_out = path(&dir, "verb.vcf");
        ok(&bammetrics(&[
            verb, input, "-H", MAP, "-R", REF, &flag, value, "-o", &verb_out,
        ]));
        assert_eq!(vcf(Path::new(&face)), vcf(Path::new(&verb_out)), "{verb}");
        assert_eq!(
            files(&dir),
            ["face.vcf", "face.vcf.idx", "verb.vcf", "verb.vcf.idx"]
        );
    }
}

#[test]
fn vcf_gz_writes_tbi() {
    let dir = fresh_dir("gz");
    ok(&bammetrics(&[
        "extract-fingerprint",
        P0,
        "-H",
        MAP,
        "-R",
        REF,
        "-o",
        &path(&dir, "fp.vcf.gz"),
    ]));
    assert_eq!(files(&dir), ["fp.vcf.gz", "fp.vcf.gz.tbi"]);
}

#[test]
fn index_always_written_and_no_md5() {
    let dir = fresh_dir("index");
    ok(&bammetrics(&[
        "ExtractFingerprint",
        &format!("I={P0}"),
        &format!("H={MAP}"),
        &format!("R={REF}"),
        "CREATE_INDEX=false",
        "CREATE_MD5_FILE=true",
        &format!("O={}", path(&dir, "fp.vcf")),
    ]));
    assert_eq!(files(&dir), ["fp.vcf", "fp.vcf.idx"]);
}

/// One record per SNP of the 25 of the map; each block's records carry
/// its counts, reversed where the SNP's allele 2 is the reference base.
#[test]
fn non_representatives() {
    let dir = fresh_dir("nonrep");
    let all = path(&dir, "all.vcf");
    ok(&bammetrics(&[
        "ExtractFingerprint",
        &format!("I={P0}"),
        &format!("H={MAP}"),
        &format!("R={REF}"),
        "EXTRACT_NON_REPRESENTATIVES_TOO=true",
        &format!("O={all}"),
    ]));
    let reps = path(&dir, "reps.vcf");
    ok(&bammetrics(&[
        "ExtractFingerprint",
        &format!("I={P0}"),
        &format!("H={MAP}"),
        &format!("R={REF}"),
        &format!("O={reps}"),
    ]));
    let all = records(Path::new(&all));
    let reps = records(Path::new(&reps));
    assert_eq!((all.len(), reps.len()), (25, 12));
    for line in &reps {
        assert!(all.contains(line), "{line}");
    }
    // Every DP of the full file is a DP of some block.
    let dp = |l: &String| {
        l.split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .nth(1)
            .unwrap()
            .to_owned()
    };
    let block_dps: Vec<String> = reps.iter().map(dp).collect();
    assert!(all.iter().all(|l| block_dps.contains(&dp(l))));
}

#[test]
fn tap_equals_stand_alone() {
    for (verb, input, contamination, extension) in [
        ("extract-fingerprint", P0, "0", "fingerprint.vcf"),
        ("identify-contaminant", MIX, "0.3", "contaminant.vcf"),
    ] {
        let dir = fresh_dir(&format!("tap-{verb}"));
        let alone = path(&dir, "alone.vcf");
        ok(&bammetrics(&[
            verb,
            input,
            "-H",
            MAP,
            "-R",
            REF,
            "--contamination",
            contamination,
            "-o",
            &alone,
        ]));
        let output = bammetrics(&[
            "chain",
            input,
            "-R",
            REF,
            "-o",
            &path(&dir, "c"),
            "+",
            verb,
            "-H",
            MAP,
            "--contamination",
            contamination,
        ]);
        ok(&output);
        assert!(
            stderr(&output).contains("2 files written"),
            "{}",
            stderr(&output)
        );
        let chained = dir.join(format!("c.{extension}"));
        assert_eq!(vcf(Path::new(&alone)), vcf(&chained), "{verb}");
        assert!(dir.join(format!("c.{extension}.idx")).is_file());
    }
}

#[test]
fn tap_needs_reference() {
    for verb in ["extract-fingerprint", "identify-contaminant"] {
        let dir = fresh_dir(&format!("noref-{verb}"));
        let output = bammetrics(&["chain", P0, "-o", &path(&dir, "c"), "+", verb, "-H", MAP]);
        assert_eq!(output.status.code(), Some(2));
        assert!(
            stderr(&output).contains(&format!(
                "{verb} as a chain step needs the chain's -R: it writes REF from the reference"
            )),
            "{}",
            stderr(&output)
        );
        assert!(files(&dir).is_empty());
    }
}

#[test]
fn tap_with_insert_size() {
    let dir = fresh_dir("with-insert-size");
    let output = bammetrics(&[
        "chain",
        P0,
        "-R",
        REF,
        "-o",
        &path(&dir, "c"),
        "+",
        "extract-fingerprint",
        "-H",
        MAP,
        "+",
        "insert-size",
    ]);
    ok(&output);
    assert_eq!(
        files(&dir),
        [
            "c.fingerprint.vcf",
            "c.fingerprint.vcf.idx",
            "c.insert_size_metrics"
        ]
    );
    let alone = path(&dir, "alone.txt");
    ok(&bammetrics(&["insert-size", P0, "-o", &alone]));
    let body = |p: &Path| -> String {
        fs::read_to_string(p)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(
        body(&dir.join("c.insert_size_metrics")),
        body(Path::new(&alone))
    );
}

#[test]
fn refused_on_vcf_stream() {
    for verb in ["extract-fingerprint", "identify-contaminant"] {
        let dir = fresh_dir(&format!("vcf-{verb}"));
        let output = bammetrics(&[
            "chain",
            PEOPLE,
            "-R",
            REF,
            "-o",
            &path(&dir, "c"),
            "+",
            verb,
            "-H",
            MAP,
        ]);
        assert_eq!(output.status.code(), Some(2));
        assert!(
            stderr(&output).contains(&format!(
                "{verb} reads a BAM stream in a chain: a VCF stream holds no reads"
            )),
            "{}",
            stderr(&output)
        );
    }
}

/// IdentifyContaminant refuses a CRAM INPUT on its own; as a tap it reads
/// the records the chain decoded, the BAM's VCF.
#[test]
fn tap_on_cram_source_runs() {
    let dir = fresh_dir("cram");
    let refused = bammetrics(&[
        "identify-contaminant",
        P0_CRAM,
        "-H",
        MAP,
        "-R",
        REF,
        "-o",
        &path(&dir, "x.vcf"),
    ]);
    assert_eq!(refused.status.code(), Some(1));
    assert!(stderr(&refused).contains("IdentifyContaminant reads no CRAM"));
    assert!(files(&dir).is_empty());
    ok(&bammetrics(&[
        "chain",
        P0_CRAM,
        "-R",
        REF,
        "-o",
        &path(&dir, "cram"),
        "+",
        "identify-contaminant",
        "-H",
        MAP,
    ]));
    ok(&bammetrics(&[
        "identify-contaminant",
        P0,
        "-H",
        MAP,
        "-R",
        REF,
        "-o",
        &path(&dir, "bam.vcf"),
    ]));
    assert_eq!(
        records(&dir.join("cram.contaminant.vcf")),
        records(&dir.join("bam.vcf"))
    );
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let picard = bammetrics(&[
        "ExtractFingerprint",
        &format!("I={P0}"),
        &format!("H={NOALLELE}"),
        &format!("R={REF}"),
        &format!("O={}", path(&dir, "fp.vcf")),
    ]);
    assert_eq!(picard.status.code(), Some(1));
    assert!(stderr(&picard).contains("Picard 3.5.0 logs this and exits 0"));
    let chained = bammetrics(&[
        "chain",
        P0,
        "-R",
        REF,
        "-o",
        &path(&dir, "c"),
        "+",
        "extract-fingerprint",
        "-H",
        NOALLELE,
        "+",
        "insert-size",
    ]);
    assert_ne!(chained.status.code(), Some(0));
    assert!(
        !files(&dir)
            .iter()
            .any(|f| f.starts_with("fp.vcf") || f.starts_with("c.fingerprint")),
        "{:?}",
        files(&dir)
    );
}
