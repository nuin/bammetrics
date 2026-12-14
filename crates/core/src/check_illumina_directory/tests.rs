//! `CheckIlluminaDirectory` on the committed folders, against the log
//! lines Picard 3.5.0 printed for them.

use std::fs;
use std::path::{Path, PathBuf};

use super::*;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

fn basecalls(folder: &str) -> PathBuf {
    data().join(folder).join("Data/Intensities/BaseCalls")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-check-illumina-{name}-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

/// The check's log lines as Picard prints them without the timestamp, and
/// its result; `./errors.count` goes to `errors`.
fn run(args: &[String], errors: &Path) -> (Vec<String>, Result<Check>) {
    let mut lines = Vec::new();
    let result = TOOL.parse(args).and_then(|inv| {
        check_with(
            &inv,
            &mut |level, class, message| {
                lines.push(format!("{}\t{class}\t{message}", level.name()))
            },
            errors,
        )
    });
    (lines, result)
}

fn args(folder: &str, rest: &[&str]) -> Vec<String> {
    let mut out = vec![format!("B={}", basecalls(folder).display())];
    out.extend(rest.iter().map(|s| (*s).to_owned()));
    out
}

fn cycles(n: u32) -> String {
    let all: Vec<String> = (1..=n).map(|c| c.to_string()).collect();
    format!(
        "INFO\tCheckIlluminaDirectory\tExpected cycles: {}",
        all.join(", ")
    )
}

fn opening(folder: &str, lanes: &str) -> String {
    format!(
        "INFO\tCheckIlluminaDirectory\tChecking lanes({lanes} in basecalls directory ({})\n",
        absolute(&basecalls(folder))
    )
}

fn rows(check: &Check) -> Vec<Vec<Value>> {
    check.output.main.as_ref().expect("rows").rows.clone()
}

#[test]
fn check_log_lines_success() {
    let errors = scratch("success").join("errors.count");
    let (lines, result) = run(&args("25T8B25T", &["RS=25T8B25T", "L=1"]), &errors);
    let check = result.expect("the check runs");
    assert_eq!(check.status(), 0);
    assert_eq!(
        lines,
        [
            opening("25T8B25T", "1"),
            cycles(58),
            "INFO\tCheckIlluminaDirectory\tChecking lane 1".to_owned(),
            "INFO\tCheckIlluminaDirectory\tExpected tiles: 1101, 1201, 2101".to_owned(),
            "INFO\tCheckIlluminaDirectory\tLane 1 SUCCEEDED ".to_owned(),
            "INFO\tCheckIlluminaDirectory\tSUCCEEDED!  All required files are present and \
             non-empty."
                .to_owned(),
        ]
    );
    assert_eq!(rows(&check), [vec![Value::Int(1), Value::Int(0)]]);
    assert!(!errors.exists());
}

#[test]
fn check_log_lines_failure_and_count() {
    let errors = scratch("failure").join("errors.count");
    let (lines, result) = run(&args("synthetic/bcl_gap", &["RS=25T8B25T", "L=1"]), &errors);
    let check = result.expect("the check runs");
    assert_eq!(check.status(), 1);
    assert_eq!(check.failures, 61);
    let base = absolute(&basecalls("synthetic/bcl_gap").join("L001"));
    assert_eq!(
        lines[3],
        "INFO\tCheckIlluminaDirectory\tExpected tiles: 1101, 1201, 1301"
    );
    assert_eq!(
        lines[4],
        "INFO\tCheckIlluminaDirectory\tFile type .bcl is missing a file for cycle 1 and tile 1301"
    );
    assert_eq!(
        lines[6],
        "INFO\tCheckIlluminaDirectory\tFile type .bcl is missing a file for cycle 3 and tile 1201"
    );
    assert_eq!(
        lines[15],
        format!(
            "INFO\tCheckIlluminaDirectory\tMissing file for cycle 11 in directory {base} for \
             file type .bcl"
        )
    );
    assert_eq!(
        lines[lines.len() - 2],
        "INFO\tCheckIlluminaDirectory\tLane 1 FAILED  Total Errors: 61"
    );
    assert_eq!(
        lines[lines.len() - 1],
        "INFO\tCheckIlluminaDirectory\tFAILED! There were 61 in the following lanes: 1"
    );
    assert_eq!(fs::read_to_string(&errors).unwrap(), "61");
    assert_eq!(rows(&check), [vec![Value::Int(1), Value::Int(61)]]);
}

#[test]
fn check_data_type_barcodes() {
    let errors = scratch("barcodes").join("errors.count");
    let (lines, result) = run(
        &args("25T8B25T", &["RS=25T8B25T", "L=1", "DT=Barcodes"]),
        &errors,
    );
    assert_eq!(result.expect("the check runs").failures, 1);
    assert_eq!(
        lines[4..],
        [
            "INFO\tCheckIlluminaDirectory\tCould not find a format with available files for the \
             following data types: Barcodes",
            "INFO\tCheckIlluminaDirectory\tLane 1 FAILED  Total Errors: 1",
            "INFO\tCheckIlluminaDirectory\tFAILED! There were 1 in the following lanes: 1",
        ]
    );
    assert_eq!(fs::read_to_string(&errors).unwrap(), "1");
}

#[test]
fn check_cbcl_size_text() {
    let errors = scratch("cbcl-size").join("errors.count");
    let (lines, result) = run(
        &args("synthetic/cbcl_bad_size", &["RS=12T2B10T", "L=1"]),
        &errors,
    );
    let error = result.unwrap_err().to_string();
    let base = java_path(&basecalls("synthetic/cbcl_bad_size").join("L001/C1.1"));
    assert_eq!(
        error,
        format!(
            "File [{base}/L001_1.cbcl, {base}/L001_2.cbcl] is not the expected size of 66 \
             instead it is 67"
        )
    );
    assert_eq!(lines[2], "INFO\tCbclReader\tProcessing tile 1101");
    assert_eq!(lines.len(), 3);
    assert!(!errors.exists());
}

#[test]
fn check_cbcl_ignores_tiles() {
    let errors = scratch("cbcl-tiles").join("errors.count");
    let (lines, result) = run(
        &args("synthetic/cbcl_ok", &["RS=12T2B10T", "L=1", "T=9999"]),
        &errors,
    );
    let check = result.expect("the check runs");
    assert_eq!(check.status(), 0);
    assert_eq!(
        lines[2..],
        [
            "INFO\tCbclReader\tProcessing tile 1101",
            "INFO\tCbclReader\tProcessing tile 2101",
            "INFO\tCheckIlluminaDirectory\tSUCCEEDED!  All required files are present and \
             non-empty.",
        ]
    );
    assert_eq!(rows(&check), [vec![Value::Int(1), Value::Int(0)]]);
}

#[test]
fn check_lane_zero_text() {
    let errors = scratch("lane-zero").join("errors.count");
    let (lines, result) = run(&args("25T8B25T", &["RS=25T8B25T", "L=0"]), &errors);
    let error = result.unwrap_err();
    assert!(matches!(error, Error::Usage(_)));
    assert_eq!(
        error.to_string(),
        "LANES must be greater than or equal to 1.  LANES passed in 0"
    );
    assert!(lines.is_empty());
}

#[test]
fn check_missing_lane_dir_text() {
    let errors = scratch("lane-two").join("errors.count");
    let (lines, result) = run(&args("25T8B25T", &["RS=25T8B25T", "L=1", "L=2"]), &errors);
    assert_eq!(
        result.unwrap_err().to_string(),
        format!(
            "Directory does not exist: {}",
            absolute(&basecalls("25T8B25T").join("L002"))
        )
    );
    assert_eq!(lines[0], opening("25T8B25T", "1,2"));
    assert_eq!(
        lines.last().unwrap(),
        "INFO\tCheckIlluminaDirectory\tLane 1 SUCCEEDED "
    );
}

#[test]
fn check_fake_files_refused() {
    for option in ["FAKE_FILES=true", "F=true", "LINK_LOCS=true", "X=TRUE"] {
        let errors = scratch("fake").join("errors.count");
        let (lines, result) = run(&args("25T8B25T", &["RS=25T8B25T", "L=1", option]), &errors);
        let error = result.unwrap_err();
        assert!(matches!(error, Error::Usage(_)), "{option}");
        assert!(
            error
                .to_string()
                .ends_with("=true writes into the run folder and is not supported")
        );
        assert!(lines.is_empty());
    }
    let errors = scratch("fake-false").join("errors.count");
    let (_, result) = run(
        &args(
            "25T8B25T",
            &["RS=25T8B25T", "L=1", "FAKE_FILES=false", "LINK_LOCS=false"],
        ),
        &errors,
    );
    assert!(result.is_ok());
}

#[test]
fn check_errors_count_in_cwd() {
    assert_eq!(ERRORS_FILE, "./errors.count");
    let errors = scratch("verbosity").join("errors.count");
    let (lines, result) = run(
        &args(
            "synthetic/bcl_gap",
            &["RS=25T8B25T", "L=1", "VERBOSITY=ERROR"],
        ),
        &errors,
    );
    assert_eq!(result.unwrap().failures, 61);
    assert!(lines.is_empty());
    assert_eq!(fs::read_to_string(&errors).unwrap(), "61");
    // A directory in the file's place: Picard's ERROR line, exit 1 kept.
    let blocked = scratch("blocked");
    fs::create_dir_all(blocked.join("errors.count/x")).unwrap();
    let (lines, result) = run(
        &args("synthetic/bcl_gap", &["RS=25T8B25T", "L=1"]),
        &blocked.join("errors.count"),
    );
    assert_eq!(result.unwrap().status(), 1);
    assert!(lines.contains(
        &"ERROR\tCheckIlluminaDirectory\tUnable to write number of errors to file".to_owned()
    ));
}

#[test]
fn check_bad_data_type_text() {
    let errors = scratch("bad-type").join("errors.count");
    let (_, result) = run(
        &args("25T8B25T", &["RS=25T8B25T", "L=1", "DT=basecalls"]),
        &errors,
    );
    assert_eq!(
        result.unwrap_err().to_string(),
        "'basecalls' is not a valid value for IlluminaDataType."
    );
}

#[test]
fn check_tile_numbers_cut_the_expected_tiles() {
    let errors = scratch("tiles").join("errors.count");
    let (lines, result) = run(
        &args("25T8B8B25T_hiseqx", &["RS=25T8B8B25T", "L=1", "T=1101"]),
        &errors,
    );
    assert_eq!(result.unwrap().status(), 0);
    assert_eq!(
        lines[3],
        "INFO\tCheckIlluminaDirectory\tExpected tiles: 1101"
    );
}
