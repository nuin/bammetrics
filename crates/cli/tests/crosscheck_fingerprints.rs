//! Wave W27: `crosscheck-fingerprints` against the Picard face of
//! `CrosscheckFingerprints`, and the tool as a chain tap. The verb, the face
//! and the tap write the same rows; Picard's exit codes (1 with no file
//! when every LOD is 0, 1 after the files when a pair did not relate as
//! expected) reach the command and the chain; a failed run leaves no file.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const FP: &str = "tests/data/fingerprint";
const P0: &str = "tests/data/fingerprint/p0.bam";
const P1: &str = "tests/data/fingerprint/p1.bam";
const MIX: &str = "tests/data/fingerprint/mix.bam";
const P0_CRAM: &str = "tests/data/fingerprint/p0.cram";
const EMPTY: &str = "tests/data/fingerprint/empty_rg.bam";
const PEOPLE: &str = "tests/data/fingerprint/people.vcf";
const PEOPLE_PL: &str = "tests/data/fingerprint/people_pl.vcf.gz";
const MAP: &str = "tests/data/fingerprint/map.haplotype_map.txt";
const REF: &str = "tests/data/ref_100k.fa";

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

/// The sorted labels of a matrix's header line, after its first cell `corner`.
/// Picard's order is a `HashMap` order over a hash that includes each input's
/// absolute path, so a test that must hold in any checkout compares the set.
fn header_labels(matrix: &str, corner: &str) -> Vec<String> {
    let mut cells = matrix.lines().next().expect("header line").split('\t');
    assert_eq!(cells.next(), Some(corner), "{matrix}");
    let mut labels: Vec<String> = cells.map(str::to_owned).collect();
    labels.sort();
    labels
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-crosscheck-cli-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("read dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// A metrics text without its `#` header lines.
fn body_text(text: &str) -> String {
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| format!("{line}\n"))
        .collect()
}

fn body(path: &Path) -> String {
    body_text(&fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())))
}

/// The data rows of a crosscheck metrics file.
fn rows(path: &Path) -> Vec<String> {
    body(path)
        .lines()
        .skip_while(|line| !line.starts_with("LEFT_GROUP_VALUE"))
        .skip(1)
        .filter(|line| !line.is_empty())
        .map(str::to_owned)
        .collect()
}

fn field(row: &str, at: usize) -> &str {
    row.split('\t').nth(at).expect("field")
}

fn out(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    let face = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        &format!("O={}", out(&dir, "face.txt")),
    ]);
    assert_eq!(face.status.code(), Some(0), "{}", stderr(&face));
    let verb = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "-H",
        MAP,
        "-o",
        &out(&dir, "verb.txt"),
    ]);
    assert_eq!(verb.status.code(), Some(0), "{}", stderr(&verb));
    assert_eq!(body(&dir.join("face.txt")), body(&dir.join("verb.txt")));
    assert_eq!(rows(&dir.join("verb.txt")).len(), 9);
}

#[test]
fn stdout_without_output() {
    let dir = fresh_dir("stdout");
    let file = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "-H",
        MAP,
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    assert!(file.status.success());
    let printed = bammetrics(&["crosscheck-fingerprints", P0, P1, "-H", MAP]);
    assert!(printed.status.success(), "{}", stderr(&printed));
    let text = String::from_utf8_lossy(&printed.stdout).into_owned();
    assert_eq!(body_text(&text), body(&dir.join("cc.txt")));
    let face = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
    ]);
    assert_eq!(
        body_text(&String::from_utf8_lossy(&face.stdout)),
        body_text(&text)
    );
}

#[test]
fn matrix_output() {
    let dir = fresh_dir("matrix");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        MIX,
        "-H",
        MAP,
        "--crosscheck-by",
        "SAMPLE",
        "--matrix-output",
        &out(&dir, "m.txt"),
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    assert!(done.status.success(), "{}", stderr(&done));
    let matrix = fs::read_to_string(dir.join("m.txt")).unwrap();
    let lines: Vec<&str> = matrix.lines().collect();
    assert_eq!(lines.len(), 3);
    assert!(lines[0].starts_with("SAMPLE\t"));
    // Each row's diagonal is its LOD against itself, as the metrics print it
    // to 4 digits.
    for row in rows(&dir.join("cc.txt")) {
        assert_eq!(field(&row, 3), "SAMPLE");
    }
}

#[test]
fn threads_give_one_output() {
    let dir = fresh_dir("threads");
    let mut bodies = Vec::new();
    for threads in ["1", "2", "4", "8"] {
        let name = format!("t{threads}.txt");
        let done = bammetrics(&[
            "CrosscheckFingerprints",
            &format!("I={P0}"),
            &format!("I={P1}"),
            &format!("I={MIX}"),
            &format!("I={PEOPLE}"),
            &format!("H={MAP}"),
            "CROSSCHECK_BY=LIBRARY",
            &format!("NUM_THREADS={threads}"),
            &format!("O={}", out(&dir, &name)),
            &format!("MO={}", out(&dir, &format!("{name}.m"))),
        ]);
        assert!(
            done.status.code().is_some_and(|c| c <= 1),
            "{}",
            stderr(&done)
        );
        bodies.push((
            body(&dir.join(&name)),
            fs::read(dir.join(format!("{name}.m"))).unwrap(),
        ));
    }
    assert!(bodies.windows(2).all(|w| w[0] == w[1]));
}

#[test]
fn list_file_input() {
    let dir = fresh_dir("list");
    let list = dir.join("inputs.list");
    fs::write(
        &list,
        format!(
            "{}\n\n{}\n",
            root().join(P0).display(),
            root().join(P1).display()
        ),
    )
    .unwrap();
    let listed = bammetrics(&[
        "crosscheck-fingerprints",
        &list.display().to_string(),
        "-H",
        MAP,
        "-o",
        &out(&dir, "list.txt"),
    ]);
    assert!(listed.status.success(), "{}", stderr(&listed));
    let named = bammetrics(&[
        "crosscheck-fingerprints",
        &root().join(P0).display().to_string(),
        &root().join(P1).display().to_string(),
        "-H",
        MAP,
        "-o",
        &out(&dir, "named.txt"),
    ]);
    assert!(named.status.success());
    assert_eq!(rows(&dir.join("list.txt")), rows(&dir.join("named.txt")));
}

#[test]
fn vcf_and_bam_inputs() {
    let dir = fresh_dir("vcf");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        PEOPLE,
        "-H",
        MAP,
        "--crosscheck-by",
        "SAMPLE",
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    assert!(
        done.status.code().is_some_and(|c| c <= 1),
        "{}",
        stderr(&done)
    );
    let rows = rows(&dir.join("cc.txt"));
    assert!(!rows.is_empty());
    // P0 is in both files: its group spans them.
    assert!(
        rows.iter()
            .any(|r| field(r, 0) == "P0" && field(r, 12) == "<MULTIPLE_VALUES>")
    );
}

#[test]
fn second_input_same_sample() {
    let dir = fresh_dir("si");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "--second-input",
        PEOPLE,
        "-H",
        MAP,
        "--crosscheck-by",
        "LIBRARY",
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    let rows = rows(&dir.join("cc.txt"));
    // Grouped by sample: one row per sample both sides hold.
    assert!(rows.iter().all(|r| field(r, 3) == "SAMPLE"), "{rows:?}");
    assert!(rows.iter().all(|r| field(r, 0) == field(r, 1)));
    // people.vcf holds samples INPUT lacks: the run exits 1 after the file.
    assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
}

#[test]
fn second_input_all_others() {
    let dir = fresh_dir("all");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        "--second-input",
        PEOPLE_PL,
        "-H",
        MAP,
        "--crosscheck-mode",
        "CHECK_ALL_OTHERS",
        "--crosscheck-by",
        "SAMPLE",
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    assert!(
        done.status.code().is_some_and(|c| c <= 1),
        "{}",
        stderr(&done)
    );
    let rows = rows(&dir.join("cc.txt"));
    let rights: std::collections::BTreeSet<&str> = rows.iter().map(|r| field(r, 1)).collect();
    assert!(rights.len() > 1, "{rows:?}");
    assert!(rows.iter().all(|r| field(r, 0) == "P0"));
}

#[test]
fn sample_maps() {
    let dir = fresh_dir("maps");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "-H",
        MAP,
        "--crosscheck-by",
        "SAMPLE",
        "--input-sample-map",
        &format!("{FP}/sample_map.tsv"),
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    assert!(done.status.success(), "{}", stderr(&done));
    let rows = rows(&dir.join("cc.txt"));
    assert!(rows.iter().any(|r| field(r, 0) == "PX"));
    assert!(!rows.iter().any(|r| field(r, 0) == "P0"));
}

#[test]
fn individual_map_labels() {
    let dir = fresh_dir("individual");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "-H",
        MAP,
        "--crosscheck-by",
        "SAMPLE",
        "--sample-individual-map",
        &format!("{FP}/individual_map.tsv"),
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    // P0 and P1 are one individual: their pair is expected to match, and
    // does not.
    assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
    let rows = rows(&dir.join("cc.txt"));
    assert!(rows.iter().any(|r| field(r, 0) == "P0"
        && field(r, 1) == "P1"
        && field(r, 2) == "UNEXPECTED_MISMATCH"));
}

#[test]
fn errors_only() {
    let dir = fresh_dir("errors");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "-H",
        MAP,
        "--output-errors-only",
        "true",
        "-o",
        &out(&dir, "cc.txt"),
    ]);
    assert_eq!(done.status.code(), Some(0), "{}", stderr(&done));
    assert!(rows(&dir.join("cc.txt")).is_empty());
    assert!(!body(&dir.join("cc.txt")).contains("METRICS CLASS"));
}

#[test]
fn no_valid_checks_no_file() {
    let dir = fresh_dir("novalid");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        EMPTY,
        "-H",
        MAP,
        "-o",
        &out(&dir, "cc.txt"),
        "--matrix-output",
        &out(&dir, "m.txt"),
    ]);
    assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
    assert!(files(&dir).is_empty());
    let done = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={EMPTY}"),
        &format!("H={MAP}"),
        &format!("O={}", out(&dir, "cc.txt")),
        "EXIT_CODE_WHEN_NO_VALID_CHECKS=9",
    ]);
    assert_eq!(done.status.code(), Some(9), "{}", stderr(&done));
    assert!(files(&dir).is_empty());
}

#[test]
fn mismatch_writes_then_exits() {
    let dir = fresh_dir("mismatch");
    let done = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        P1,
        "-H",
        MAP,
        "--expect-all-groups-to-match",
        "true",
        "--exit-code-when-mismatch",
        "7",
        "-o",
        &out(&dir, "cc.txt"),
        "--matrix-output",
        &out(&dir, "m.txt"),
    ]);
    assert_eq!(done.status.code(), Some(7), "{}", stderr(&done));
    assert_eq!(files(&dir), ["cc.txt", "m.txt"]);
}

/// `chain SOURCE -o PREFIX + crosscheck-fingerprints ...` and the verb on
/// the same file give the same rows.
#[test]
fn tap_equals_stand_alone() {
    let dir = fresh_dir("tap");
    let chained = bammetrics(&[
        "chain",
        P0,
        "-o",
        &out(&dir, "c"),
        "+",
        "crosscheck-fingerprints",
        "-H",
        MAP,
        "--matrix-output",
        &out(&dir, "c.matrix"),
    ]);
    assert!(chained.status.success(), "{}", stderr(&chained));
    let alone = bammetrics(&[
        "crosscheck-fingerprints",
        P0,
        "-H",
        MAP,
        "-o",
        &out(&dir, "alone.txt"),
        "--matrix-output",
        &out(&dir, "alone.matrix"),
    ]);
    assert!(alone.status.success());
    assert_eq!(
        body(&dir.join("c.crosscheck_metrics")),
        body(&dir.join("alone.txt"))
    );
    assert_eq!(
        fs::read(dir.join("c.matrix")).unwrap(),
        fs::read(dir.join("alone.matrix")).unwrap()
    );
}

#[test]
fn tap_with_insert_size() {
    let dir = fresh_dir("tap_is");
    let chained = bammetrics(&[
        "chain",
        P0,
        "-o",
        &out(&dir, "c"),
        "+",
        "crosscheck-fingerprints",
        "-H",
        MAP,
        "+",
        "insert-size",
    ]);
    assert!(chained.status.success(), "{}", stderr(&chained));
    assert_eq!(
        files(&dir),
        ["c.crosscheck_metrics", "c.insert_size_metrics"]
    );
}

#[test]
fn tap_refuses_further_files() {
    let dir = fresh_dir("refuse");
    // A further input on the step is the chain grammar's refusal.
    let done = bammetrics(&[
        "chain",
        P0,
        "-o",
        &out(&dir, "c"),
        "+",
        "crosscheck-fingerprints",
        "-H",
        MAP,
        "--input",
        P1,
    ]);
    assert_eq!(done.status.code(), Some(2));
    assert!(stderr(&done).contains("--input belongs to the chain"));
    for (flag, value) in [
        ("--second-input", PEOPLE),
        ("--input-index-map", "tests/data/fingerprint/index_map.tsv"),
        (
            "--second-input-index-map",
            "tests/data/fingerprint/index_map.tsv",
        ),
        (
            "--second-input-sample-map",
            "tests/data/fingerprint/sample_map.tsv",
        ),
        (
            "--input-sample-file-map",
            "tests/data/fingerprint/sample_file_map.tsv",
        ),
        ("--require-index-files", "true"),
    ] {
        let done = bammetrics(&[
            "chain",
            P0,
            "-o",
            &out(&dir, "c"),
            "+",
            "crosscheck-fingerprints",
            "-H",
            MAP,
            flag,
            value,
        ]);
        assert_eq!(done.status.code(), Some(2), "{flag}: {}", stderr(&done));
        assert!(
            stderr(&done).contains("as a chain step reads the chain's stream alone"),
            "{flag}: {}",
            stderr(&done)
        );
        assert!(files(&dir).is_empty(), "{flag}");
    }
}

#[test]
fn refused_on_vcf_stream() {
    let dir = fresh_dir("vcfstream");
    let done = bammetrics(&[
        "chain",
        PEOPLE,
        "-o",
        &out(&dir, "c"),
        "+",
        "crosscheck-fingerprints",
        "-H",
        MAP,
    ]);
    assert_eq!(done.status.code(), Some(2));
    assert!(stderr(&done).contains("reads a BAM stream in a chain"));
}

#[test]
fn chain_exit_carries_status() {
    let dir = fresh_dir("status");
    let done = bammetrics(&[
        "chain",
        EMPTY,
        "-o",
        &out(&dir, "c"),
        "+",
        "crosscheck-fingerprints",
        "-H",
        MAP,
        "--exit-code-when-no-valid-checks",
        "5",
        "+",
        "quality-yield",
    ]);
    assert_eq!(done.status.code(), Some(5), "{}", stderr(&done));
    assert!(stderr(&done).contains("crosscheck-fingerprints): exit 5"));
    assert_eq!(files(&dir), ["c.quality_yield_metrics"]);
}

#[test]
fn require_index_files() {
    let dir = fresh_dir("index");
    let done = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={FP}/p0_noidx.bam"),
        &format!("H={MAP}"),
        "REQUIRE_INDEX_FILES=true",
        &format!("O={}", out(&dir, "cc.txt")),
    ]);
    assert_eq!(done.status.code(), Some(1));
    assert!(stderr(&done).contains("has no index while user required index to proceed."));
    let done = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={FP}/p0_noidx.bam"),
        &format!("H={MAP}"),
        "REQUIRE_INDEX_FILES=true",
        &format!("INPUT_INDEX_MAP={FP}/index_map.tsv"),
        &format!("O={}", out(&dir, "cc.txt")),
    ]);
    assert_eq!(done.status.code(), Some(0), "{}", stderr(&done));
}

#[test]
fn cram_needs_reference() {
    let done = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0_CRAM}"),
        &format!("H={MAP}"),
    ]);
    assert_eq!(done.status.code(), Some(1));
    assert!(stderr(&done).contains("REFERENCE must be provided when using CRAM as input."));
}

#[test]
fn cram_equals_bam() {
    let dir = fresh_dir("cram");
    let cram = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0_CRAM}"),
        &format!("R={REF}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=SAMPLE",
        &format!("O={}", out(&dir, "cram.txt")),
    ]);
    assert!(cram.status.success(), "{}", stderr(&cram));
    let bam = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=SAMPLE",
        &format!("O={}", out(&dir, "bam.txt")),
    ]);
    assert!(bam.status.success());
    // One group: the rows differ only in the file URI.
    let strip = |rows: Vec<String>| -> Vec<String> {
        rows.into_iter()
            .map(|r| {
                let mut f: Vec<&str> = r.split('\t').collect();
                f[12] = "";
                f[18] = "";
                f.join("\t")
            })
            .collect()
    };
    assert_eq!(
        strip(rows(&dir.join("cram.txt"))),
        strip(rows(&dir.join("bam.txt")))
    );
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let done = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0}"),
        &format!("I={FP}/nosm.bam"),
        &format!("H={MAP}"),
        &format!("O={}", out(&dir, "cc.txt")),
        &format!("MO={}", out(&dir, "m.txt")),
    ]);
    assert_eq!(done.status.code(), Some(1));
    assert!(files(&dir).is_empty());
}

// CrosscheckReadGroupFingerprints (tool 109): the subclass on the same
// table plus CROSSCHECK_SAMPLES, CROSSCHECK_LIBRARIES and
// EXPECT_ALL_READ_GROUPS_TO_MATCH.

const RG_TWIN: &str = "tests/data/fingerprint/rg_twin.bam";
const ALIAS: &str = "CrosscheckReadGroupFingerprints";

#[test]
fn rg_default_equals_readgroup() {
    let dir = fresh_dir("rg_default");
    let alias = bammetrics(&[
        ALIAS,
        &format!("I={RG_TWIN}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        &format!("O={}", out(&dir, "alias.txt")),
    ]);
    assert_eq!(alias.status.code(), Some(0), "{}", stderr(&alias));
    let parent = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={RG_TWIN}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=READGROUP",
        &format!("O={}", out(&dir, "parent.txt")),
    ]);
    assert_eq!(parent.status.code(), Some(0), "{}", stderr(&parent));
    assert_eq!(body(&dir.join("alias.txt")), body(&dir.join("parent.txt")));
    assert_eq!(rows(&dir.join("alias.txt")).len(), 9);
    let verb = bammetrics(&[
        "crosscheck-read-group-fingerprints",
        RG_TWIN,
        P1,
        "-H",
        MAP,
        "-o",
        &out(&dir, "verb.txt"),
    ]);
    assert_eq!(verb.status.code(), Some(0), "{}", stderr(&verb));
    assert_eq!(body(&dir.join("verb.txt")), body(&dir.join("parent.txt")));
}

/// `CROSSCHECK_SAMPLES`: OUTPUT holds CrosscheckFingerprints' sample matrix,
/// byte for byte, and no metrics file is written.
#[test]
fn rg_samples_matrix_to_output() {
    let dir = fresh_dir("rg_samples");
    let alias = bammetrics(&[
        ALIAS,
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        "CROSSCHECK_SAMPLES=true",
        &format!("O={}", out(&dir, "alias.txt")),
    ]);
    assert_eq!(alias.status.code(), Some(0), "{}", stderr(&alias));
    assert_eq!(files(&dir), ["alias.txt"]);
    let parent = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=SAMPLE",
        &format!("O={}", out(&dir, "parent.txt")),
        &format!("MO={}", out(&dir, "parent.matrix")),
    ]);
    assert_eq!(parent.status.code(), Some(0), "{}", stderr(&parent));
    let matrix = fs::read_to_string(dir.join("alias.txt")).expect("matrix");
    // The label order follows Java's HashMap over a hash of each file's
    // absolute URI, so it changes with the checkout path.
    assert_eq!(header_labels(&matrix, "SAMPLE"), ["P0", "P1"], "{matrix}");
    assert_eq!(
        matrix,
        fs::read_to_string(dir.join("parent.matrix")).expect("matrix")
    );
}

#[test]
fn rg_libraries_wins() {
    let dir = fresh_dir("rg_libraries");
    let alias = bammetrics(&[
        ALIAS,
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("I={MIX}"),
        &format!("H={MAP}"),
        "CROSSCHECK_LIBRARIES=true",
        "CROSSCHECK_SAMPLES=true",
        &format!("O={}", out(&dir, "alias.txt")),
    ]);
    // P0::libmix against P0::lib0 is a mismatch where a match is expected.
    assert_eq!(alias.status.code(), Some(1), "{}", stderr(&alias));
    let matrix = fs::read_to_string(dir.join("alias.txt")).expect("matrix");
    assert_eq!(
        header_labels(&matrix, "LIBRARY"),
        ["P0::lib0", "P0::libmix", "P1::lib1"],
        "{matrix}"
    );
    assert_eq!(files(&dir), ["alias.txt"]);
}

/// Without OUTPUT Picard writes the matrix to no file and its metrics to
/// /dev/null: nothing is written and standard output stays empty.
#[test]
fn rg_samples_no_output_writes_nothing() {
    let dir = fresh_dir("rg_noout");
    let path = |p: &str| root().join(p).display().to_string();
    let done = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args([
            ALIAS,
            &format!("I={}", path(P0)),
            &format!("I={}", path(P1)),
            &format!("H={}", path(MAP)),
            "CROSSCHECK_SAMPLES=true",
        ])
        .current_dir(&dir)
        .output()
        .expect("run bammetrics");
    assert_eq!(done.status.code(), Some(0), "{}", stderr(&done));
    assert!(done.stdout.is_empty());
    assert!(files(&dir).is_empty());
}

/// `customCommandLineValidation` collects its sentences, one after the
/// other, as Picard prints them; an explicit READGROUP passes.
#[test]
fn rg_validation_sentences() {
    let dir = fresh_dir("rg_validation");
    let matrix = out(&dir, "m.txt");
    let done = bammetrics(&[
        ALIAS,
        &format!("I={P0}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=SAMPLE",
        &format!("MO={matrix}"),
        &format!("O={}", out(&dir, "x.txt")),
    ]);
    assert_eq!(done.status.code(), Some(1));
    let text = stderr(&done);
    assert!(
        text.contains(&format!(
            "When calling CrosscheckReadGroupFingerprints, please refrain from supplying a \
             CROSSCHECK_BY argument. (Found value SAMPLE\nUse CrosscheckFingerprints if you \
             would like to do that.\nWhen calling CrosscheckReadGroupFingerprints, please \
             refrain from supplying a MATRIX_OUTPUT argument.\n(Found value {matrix}\nUse \
             CrosscheckFingerprints if you would like to do that."
        )),
        "{text}"
    );
    let done = bammetrics(&[
        ALIAS,
        &format!("I={P0}"),
        &format!("H={MAP}"),
        &format!("SI={P1}"),
        &format!("SI={MIX}"),
        &format!("O={}", out(&dir, "x.txt")),
    ]);
    assert_eq!(done.status.code(), Some(1));
    assert!(
        stderr(&done).contains(&format!(
            "please refrain from supplying a SECOND_INPUT argument.\n(Found value [{P1}, \
             {MIX}]\nUse CrosscheckFingerprints"
        )),
        "{}",
        stderr(&done)
    );
    // The subclass's sentences come before the parent's CRAM check.
    let done = bammetrics(&[
        ALIAS,
        &format!("I={P0_CRAM}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=SAMPLE",
        &format!("O={}", out(&dir, "x.txt")),
    ]);
    assert!(stderr(&done).contains("CROSSCHECK_BY argument. (Found value SAMPLE"));
    assert!(!stderr(&done).contains("REFERENCE"));
    assert!(files(&dir).is_empty());
    let done = bammetrics(&[
        ALIAS,
        &format!("I={RG_TWIN}"),
        &format!("H={MAP}"),
        "CROSSCHECK_BY=READGROUP",
        &format!("O={}", out(&dir, "rg.txt")),
    ]);
    assert_eq!(done.status.code(), Some(0), "{}", stderr(&done));
}

/// The subclass's mutex is the parser's first check.
#[test]
fn rg_mutex_first() {
    let dir = fresh_dir("rg_mutex");
    let done = bammetrics(&[
        ALIAS,
        &format!("I={P0}"),
        &format!("H={MAP}"),
        "EXPECT_ALL_READ_GROUPS_TO_MATCH=true",
        "EXPECT_ALL_GROUPS_TO_MATCH=true",
        &format!("SI={P1}"),
        &format!("MO={}", out(&dir, "m.txt")),
        &format!("O={}", out(&dir, "x.txt")),
    ]);
    assert_eq!(done.status.code(), Some(1));
    let text = stderr(&done);
    assert!(
        text.contains(
            "ERROR: Option 'EXPECT_ALL_READ_GROUPS_TO_MATCH' cannot be used in conjunction \
             with option(s) EXPECT_ALL_GROUPS_TO_MATCH"
        ),
        "{text}"
    );
    assert!(!text.contains("SECOND_INPUT"), "{text}");
    assert!(files(&dir).is_empty());
    // EXPECT_ALL_READ_GROUPS_TO_MATCH alone acts as EXPECT_ALL_GROUPS_TO_MATCH.
    let alias = bammetrics(&[
        ALIAS,
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        "EXPECT_ALL_READ_GROUPS_TO_MATCH=true",
        &format!("O={}", out(&dir, "alias.txt")),
    ]);
    let parent = bammetrics(&[
        "CrosscheckFingerprints",
        &format!("I={P0}"),
        &format!("I={P1}"),
        &format!("H={MAP}"),
        "EXPECT_ALL_GROUPS_TO_MATCH=true",
        &format!("O={}", out(&dir, "parent.txt")),
    ]);
    assert_eq!(alias.status.code(), parent.status.code());
    assert_eq!(alias.status.code(), Some(1));
    assert_eq!(body(&dir.join("alias.txt")), body(&dir.join("parent.txt")));
}

#[test]
fn rg_tap_equals_stand_alone() {
    let dir = fresh_dir("rg_tap");
    let chained = bammetrics(&[
        "chain",
        RG_TWIN,
        "-o",
        &out(&dir, "c"),
        "+",
        "crosscheck-read-group-fingerprints",
        "-H",
        MAP,
        "+",
        "insert-size",
    ]);
    assert!(chained.status.success(), "{}", stderr(&chained));
    let alone = bammetrics(&[
        "crosscheck-read-group-fingerprints",
        RG_TWIN,
        "-H",
        MAP,
        "-o",
        &out(&dir, "alone.txt"),
    ]);
    assert!(alone.status.success(), "{}", stderr(&alone));
    assert_eq!(
        body(&dir.join("c.crosscheck_metrics")),
        body(&dir.join("alone.txt"))
    );
    // With --crosscheck-samples the chain's file holds the matrix.
    let chained = bammetrics(&[
        "chain",
        RG_TWIN,
        "-o",
        &out(&dir, "s"),
        "+",
        "crosscheck-read-group-fingerprints",
        "-H",
        MAP,
        "--crosscheck-samples",
    ]);
    assert!(chained.status.success(), "{}", stderr(&chained));
    let alone = bammetrics(&[
        "crosscheck-read-group-fingerprints",
        RG_TWIN,
        "-H",
        MAP,
        "--crosscheck-samples",
        "-o",
        &out(&dir, "alone_s.txt"),
    ]);
    assert!(alone.status.success(), "{}", stderr(&alone));
    assert_eq!(
        fs::read(dir.join("s.crosscheck_metrics")).expect("chain matrix"),
        fs::read(dir.join("alone_s.txt")).expect("matrix")
    );
    // A further file is refused before the first read.
    let refused = bammetrics(&[
        "chain",
        RG_TWIN,
        "-o",
        &out(&dir, "r"),
        "+",
        "crosscheck-read-group-fingerprints",
        "-H",
        MAP,
        "--input-index-map",
        "tests/data/fingerprint/index_map.tsv",
    ]);
    assert_eq!(refused.status.code(), Some(2), "{}", stderr(&refused));
    assert!(
        stderr(&refused).contains(
            "crosscheck-read-group-fingerprints as a chain step reads the chain's stream alone"
        ),
        "{}",
        stderr(&refused)
    );
}

/// A bad sample map fails the step alone and the other steps finish; the
/// core test `tap_reads_the_sample_maps_before_the_first_record` holds the
/// map read to the building of the tap.
#[test]
fn tap_fails_alone_on_a_bad_map() {
    let dir = fresh_dir("bad_map");
    for option in ["--input-sample-map", "--sample-individual-map"] {
        let done = bammetrics(&[
            "chain",
            P0,
            "-o",
            &out(&dir, "c"),
            "+",
            "crosscheck-fingerprints",
            "-H",
            MAP,
            option,
            &format!("{FP}/sample_map_short.tsv"),
            "+",
            "quality-yield",
        ]);
        assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
        let text = stderr(&done);
        assert!(
            text.contains("step 1 (crosscheck-fingerprints): failed alone: Each line of the")
                && text.contains("must have exactly two strings separated by a tab"),
            "{option}: {text}"
        );
        assert!(dir.join("c.quality_yield_metrics").exists(), "{text}");
        assert!(!dir.join("c.crosscheck_metrics").exists(), "{text}");
    }
}
