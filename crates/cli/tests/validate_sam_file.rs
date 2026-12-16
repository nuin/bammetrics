//! `ValidateSamFile` end to end, without Picard: the Picard face and the verb
//! print the same report, exit with Picard's code (0 to 3, 255 for an
//! exception, 1 for a usage error on the face and 2 on the verb), write no
//! file after an exception, and the verb takes `--format picard` only.
//! Picard's own bytes for the same files are in
//! `tests/concordance/test_validate_sam_file.py`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::time::{SystemTime, UNIX_EPOCH};

const DIR: &str = "tests/data/validate_sam";
const CLEAN: &str = "tests/data/validate_sam/clean_unpaired.bam";
const ERROR: &str = "tests/data/validate_sam/flag_proper_pair_unpaired.bam";
const CRASH: &str = "tests/data/validate_sam/cigar_bad_op_code_with_seq.bam";
const INDEXED: &str = "tests/data/validate_sam/w31/b_bai_chunk_mid/x.bam";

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
        .stdin(Stdio::null())
        .output()
        .expect("run bammetrics")
}

fn out(run: &Output) -> String {
    String::from_utf8_lossy(&run.stdout).into_owned()
}

fn err(run: &Output) -> String {
    String::from_utf8_lossy(&run.stderr).into_owned()
}

fn code(run: &Output) -> i32 {
    run.status.code().expect("an exit code")
}

fn fresh_dir(name: &str) -> PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-validate-sam-{}-{name}-{nanos}",
        std::process::id()
    ));
    fs::create_dir(&dir).expect("a new temp dir");
    dir
}

#[test]
fn the_face_and_the_verb_print_one_report_and_one_code() {
    for (file, status) in [(CLEAN, 0), (ERROR, 3), (INDEXED, 3)] {
        for mode in ["VERBOSE", "SUMMARY"] {
            let face = bammetrics(&[
                "ValidateSamFile",
                &format!("I={file}"),
                &format!("MODE={mode}"),
            ]);
            let verb = bammetrics(&["validate-sam-file", file, "--mode", mode]);
            assert_eq!(code(&face), status, "{file} {mode}: {}", err(&face));
            assert_eq!(code(&verb), status, "{file} {mode}: {}", err(&verb));
            assert_eq!(out(&face), out(&verb), "{file} {mode}");
        }
    }
    let clean = bammetrics(&["ValidateSamFile", &format!("I={CLEAN}")]);
    assert_eq!(out(&clean), "No errors found\n");
    let error = bammetrics(&["ValidateSamFile", &format!("I={ERROR}")]);
    assert_eq!(
        out(&error),
        "ERROR::INVALID_FLAG_PROPER_PAIR:Record 1, Read name r1, Proper pair flag should \
         not be set for unpaired read.\n"
    );
    assert_eq!(
        fs::read_to_string(
            root()
                .join(DIR)
                .join("expected/flag_proper_pair_unpaired.VERBOSE.txt")
        )
        .expect("expected"),
        out(&error)
    );
}

#[test]
fn an_exception_exits_255_with_its_prefix_and_no_file() {
    let dir = fresh_dir("crash");
    let file = dir.join("report.txt");
    let face = bammetrics(&[
        "ValidateSamFile",
        &format!("I={CRASH}"),
        &format!("O={}", file.display()),
    ]);
    assert_eq!(code(&face), 255, "{}", err(&face));
    assert!(
        err(&face).starts_with("bammetrics ValidateSamFile: "),
        "{}",
        err(&face)
    );
    assert!(!file.exists());
    let verb = bammetrics(&["validate-sam-file", CRASH, "-o", file.to_str().unwrap()]);
    assert_eq!(code(&verb), 255, "{}", err(&verb));
    assert!(
        err(&verb).starts_with("bammetrics validate-sam-file: "),
        "{}",
        err(&verb)
    );
    assert!(!file.exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn the_report_goes_to_o_and_nothing_to_standard_output() {
    let dir = fresh_dir("file");
    let file = dir.join("report.txt");
    let verb = bammetrics(&["validate-sam-file", ERROR, "-o", file.to_str().unwrap()]);
    assert_eq!(code(&verb), 3, "{}", err(&verb));
    assert_eq!(out(&verb), "");
    assert!(
        fs::read_to_string(&file)
            .expect("the report")
            .starts_with("ERROR::INVALID_FLAG_PROPER_PAIR:")
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn the_index_options_agree_or_exit_1_on_the_face_and_2_on_the_verb() {
    let face = bammetrics(&[
        "ValidateSamFile",
        &format!("I={INDEXED}"),
        "VALIDATE_INDEX=false",
    ]);
    assert_eq!(code(&face), 1);
    assert_eq!(out(&face), "");
    assert!(
        err(&face).contains(
            "VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: \
             VALIDATE_INDEX is false and INDEX_VALIDATION_STRINGENCY is EXHAUSTIVE"
        ),
        "{}",
        err(&face)
    );
    let verb = bammetrics(&["validate-sam-file", INDEXED, "--validate-index", "false"]);
    assert_eq!(code(&verb), 2, "{}", err(&verb));
    let both = bammetrics(&[
        "ValidateSamFile",
        &format!("I={INDEXED}"),
        "VALIDATE_INDEX=false",
        "INDEX_VALIDATION_STRINGENCY=NONE",
    ]);
    assert_eq!(code(&both), 0, "{}", err(&both));
    assert_eq!(out(&both), "No errors found\n");
}

#[test]
fn the_verb_takes_the_picard_format_only() {
    let json = bammetrics(&["validate-sam-file", ERROR, "--format", "json"]);
    assert_eq!(code(&json), 2, "{}", err(&json));
    assert_eq!(out(&json), "");
    let picard = bammetrics(&["validate-sam-file", ERROR, "--format", "picard"]);
    assert_eq!(code(&picard), 3, "{}", err(&picard));
}

#[test]
fn a_chain_refuses_it_as_a_step() {
    let run = bammetrics(&["chain", CLEAN, "validate-sam-file"]);
    assert_eq!(code(&run), 2, "{}", err(&run));
    assert!(err(&run).contains("checks a whole file"), "{}", err(&run));
    assert!(
        err(&run).contains("write the stream, then validate it"),
        "{}",
        err(&run)
    );
}
