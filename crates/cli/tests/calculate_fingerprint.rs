//! Wave W28: `calculate-fingerprint` against the Picard face of
//! `CalculateFingerprintMetrics`, and the tool as a chain tap. The verb, the
//! face and the tap write the same rows (the tap's `SOURCE` is the chain
//! source, so its rows are compared sorted with `SOURCE` blanked); a failed
//! run leaves no file.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const P0: &str = "tests/data/fingerprint/p0.bam";
const P1: &str = "tests/data/fingerprint/p1.bam";
const P0_CRAM: &str = "tests/data/fingerprint/p0.cram";
const MIX_3RG: &str = "tests/data/fingerprint/mix_3rg.bam";
const PEOPLE: &str = "tests/data/fingerprint/people.vcf";
const EMPTY_PEOPLE: &str = "tests/data/fingerprint/empty_people.vcf";
const MAP: &str = "tests/data/fingerprint/map.haplotype_map.txt";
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
        "bammetrics-calculate-fingerprint-cli-{}-{name}",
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

/// A metrics file without its `StringHeader` lines.
fn body(path: &Path) -> String {
    fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|l| !l.starts_with("# "))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// The rows of a metrics file with `SOURCE` blanked, sorted.
fn sorted_rows(path: &Path) -> Vec<String> {
    let mut rows: Vec<String> = body(path)
        .lines()
        .filter(|l| l.split('\t').count() == 24)
        .map(|l| {
            let mut f: Vec<&str> = l.split('\t').collect();
            f[1] = "";
            f.join("\t")
        })
        .collect();
    rows.sort();
    rows
}

fn path(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("face");
    let verb = path(&dir, "verb.txt");
    let face = path(&dir, "face.txt");
    ok(&bammetrics(&[
        "calculate-fingerprint",
        MIX_3RG,
        "-H",
        MAP,
        "--calculate-by",
        "SAMPLE",
        "-o",
        &verb,
    ]));
    ok(&bammetrics(&[
        "CalculateFingerprintMetrics",
        &format!("I={MIX_3RG}"),
        &format!("H={MAP}"),
        "CALCULATE_BY=SAMPLE",
        &format!("O={face}"),
    ]));
    let rows = body(Path::new(&verb));
    assert_eq!(rows, body(Path::new(&face)));
    assert!(rows.contains("## METRICS CLASS\tpicard.fingerprint.FingerprintMetrics"));
    // One merged row: no SOURCE, the sample as INFO.
    assert_eq!(sorted_rows(Path::new(&verb)).len(), 2);
}

/// `INPUT` given twice reads both files; the verb takes them as two
/// arguments.
#[test]
fn list_input() {
    let dir = fresh_dir("list");
    let verb = path(&dir, "verb.txt");
    let face = path(&dir, "face.txt");
    ok(&bammetrics(&[
        "calculate-fingerprint",
        P0,
        P1,
        "-H",
        MAP,
        "-o",
        &verb,
    ]));
    ok(&bammetrics(&[
        "CalculateFingerprintMetrics",
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        &format!("O={face}"),
    ]));
    assert_eq!(body(Path::new(&verb)), body(Path::new(&face)));
    // Three read groups: two of P0, one of P1.
    assert_eq!(sorted_rows(Path::new(&verb)).len(), 4);
}

#[test]
fn vcf_and_bam_inputs() {
    let dir = fresh_dir("vcf-bam");
    let out = path(&dir, "m.txt");
    ok(&bammetrics(&[
        "CalculateFingerprintMetrics",
        &format!("I={P0}"),
        &format!("I={PEOPLE}"),
        &format!("H={MAP}"),
        &format!("O={out}"),
    ]));
    let rows = sorted_rows(Path::new(&out));
    // Two read groups and three VCF samples; a VCF sample has no INFO.
    assert_eq!(rows.len(), 1 + 5);
    assert_eq!(
        rows.iter()
            .filter(|r| r.split('\t').nth(2) == Some(""))
            .count(),
        3
    );
    // Merging a read group's evidence with a VCF sample's genotypes fails
    // with Picard's sentence.
    let failed = path(&dir, "f.txt");
    let output = bammetrics(&[
        "CalculateFingerprintMetrics",
        &format!("I={P0}"),
        &format!("I={PEOPLE}"),
        &format!("H={MAP}"),
        "CALCULATE_BY=SAMPLE",
        &format!("O={failed}"),
    ]);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        stderr(&output).contains("Can only merge HaplotypeProbabilities of same class."),
        "{}",
        stderr(&output)
    );
    assert!(!Path::new(&failed).exists());
}

/// Picard never gives its reader the reference, so a CRAM fails there; it
/// is refused before the read, with or without `-R`. As a tap it reads the
/// records the chain decoded.
#[test]
fn cram_refused_and_tap_on_cram_runs() {
    let dir = fresh_dir("cram");
    for extra in [&["-R", REF][..], &[]] {
        let mut args = vec!["calculate-fingerprint", P0_CRAM, "-H", MAP];
        args.extend_from_slice(extra);
        let out = path(&dir, "x.txt");
        args.extend_from_slice(&["-o", &out]);
        let output = bammetrics(&args);
        assert_eq!(output.status.code(), Some(1), "{}", stderr(&output));
        assert!(
            stderr(&output).contains(
                "CalculateFingerprintMetrics reads no CRAM: Picard 3.5.0 never passes \
                 REFERENCE_SEQUENCE to its reader and fails with Failure getting reference \
                 bases for sequence chr1"
            ),
            "{}",
            stderr(&output)
        );
    }
    assert!(files(&dir).is_empty());
    ok(&bammetrics(&[
        "chain",
        P0_CRAM,
        "-R",
        REF,
        "-o",
        &path(&dir, "cram"),
        "+",
        "calculate-fingerprint",
        "-H",
        MAP,
    ]));
    let bam = path(&dir, "bam.txt");
    ok(&bammetrics(&[
        "calculate-fingerprint",
        P0,
        "-H",
        MAP,
        "-o",
        &bam,
    ]));
    assert_eq!(
        sorted_rows(&dir.join("cram.fingerprint_metrics")),
        sorted_rows(Path::new(&bam))
    );
}

#[test]
fn tap_equals_stand_alone() {
    for by in ["READGROUP", "SAMPLE"] {
        let dir = fresh_dir(&format!("tap-{by}"));
        let alone = path(&dir, "alone.txt");
        ok(&bammetrics(&[
            "calculate-fingerprint",
            MIX_3RG,
            "-H",
            MAP,
            "--calculate-by",
            by,
            "-o",
            &alone,
        ]));
        let output = bammetrics(&[
            "chain",
            MIX_3RG,
            "-o",
            &path(&dir, "c"),
            "+",
            "calculate-fingerprint",
            "-H",
            MAP,
            "--calculate-by",
            by,
            "+",
            "insert-size",
        ]);
        ok(&output);
        let chained = dir.join("c.fingerprint_metrics");
        assert_eq!(
            sorted_rows(Path::new(&alone)),
            sorted_rows(&chained),
            "{by}"
        );
        assert!(dir.join("c.insert_size_metrics").is_file());
    }
}

#[test]
fn tap_refuses_further_input() {
    let dir = fresh_dir("further");
    let output = bammetrics(&[
        "chain",
        P0,
        "-o",
        &path(&dir, "c"),
        "+",
        "calculate-fingerprint",
        "-H",
        MAP,
        "--input",
        P1,
    ]);
    assert_eq!(output.status.code(), Some(2), "{}", stderr(&output));
    // The chain grammar refuses a step's input first; the tap's own check
    // (`check_tap`) stands behind it for a caller that builds the step.
    assert!(
        stderr(&output).contains("--input belongs to the chain"),
        "{}",
        stderr(&output)
    );
    assert!(files(&dir).is_empty());
    let check = bammetrics_core::tap_options::check(
        &bammetrics_core::calculate_fingerprint_metrics::TOOL,
        &bammetrics_core::calculate_fingerprint_metrics::TOOL
            .parse(&[
                format!("I={P0}"),
                format!("I={P1}"),
                format!("H={MAP}"),
                "O=o.txt".to_owned(),
            ])
            .unwrap(),
    );
    assert_eq!(
        check.unwrap_err().to_string(),
        "calculate-fingerprint as a chain step reads the chain's stream alone: INPUT names \
         further files; run it on its own"
    );
}

#[test]
fn refused_on_vcf_stream() {
    let dir = fresh_dir("vcf-stream");
    let output = bammetrics(&[
        "chain",
        PEOPLE,
        "-o",
        &path(&dir, "c"),
        "+",
        "calculate-fingerprint",
        "-H",
        MAP,
    ]);
    assert_eq!(output.status.code(), Some(2));
    assert!(
        stderr(&output).contains(
            "calculate-fingerprint reads a BAM stream in a chain; run it on its own for a VCF \
             INPUT"
        ),
        "{}",
        stderr(&output)
    );
    assert!(files(&dir).is_empty());
}

/// A fingerprint with no block fails its chi-squared test: exit 1, no file,
/// an earlier file left whole.
#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let out = path(&dir, "m.txt");
    let output = bammetrics(&["calculate-fingerprint", EMPTY_PEOPLE, "-H", MAP, "-o", &out]);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        stderr(&output).contains(
            "Fingerprint P0 has an expected count of 0 in a chi-squared test: Picard 3.5.0 \
             fails with NotStrictlyPositiveException (0 is smaller than, or equal to, the \
             minimum (0))"
        ),
        "{}",
        stderr(&output)
    );
    assert!(files(&dir).is_empty());
    fs::write(&out, "earlier\n").unwrap();
    let output = bammetrics(&["calculate-fingerprint", EMPTY_PEOPLE, "-H", MAP, "-o", &out]);
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(fs::read_to_string(&out).unwrap(), "earlier\n");
    assert_eq!(files(&dir), ["m.txt"]);
}
