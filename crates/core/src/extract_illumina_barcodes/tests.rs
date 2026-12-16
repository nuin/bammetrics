//! `ExtractIlluminaBarcodes` on the committed folders, against the files
//! Picard 3.5.0 wrote for them (data spike run a1 and the probes of
//! spec-rules section 1).

use std::fs;
use std::path::{Path, PathBuf};

use super::*;
use crate::md5::{Md5, hex};

/// The 13 barcodes of Picard's `ExtractIlluminaBarcodesTest`, in its order.
const BARCODES: [&str; 13] = [
    "CAACTCTC", "CAACTCTG", "ACAGGTAT", "GACCGTTG", "ATTATCAA", "TGCTGCTG", "AACAATGG", "TGTAATCA",
    "GCCGTCGA", "GTCCACAG", "TTGTCTAT", "GTGGAGAC", "TTGCAAAT",
];

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

fn basecalls(folder: &str) -> PathBuf {
    data().join(folder).join("Data/Intensities/BaseCalls")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-eib-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

fn copy_tree(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_tree(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), &target).unwrap();
        }
    }
}

fn invocation(basecalls: &Path, out: &Path, rest: &[&str]) -> Invocation {
    let mut args = vec![
        format!("B={}", basecalls.display()),
        format!("OUTPUT_DIR={}", out.display()),
        format!("M={}", out.join("m").display()),
    ];
    args.extend(rest.iter().map(|s| (*s).to_owned()));
    TOOL.parse(&args).expect("arguments parse")
}

fn thirteen() -> Vec<String> {
    BARCODES.iter().map(|b| format!("BARCODE={b}")).collect()
}

fn with_thirteen<'a>(rest: &[&'a str], owned: &'a [String]) -> Vec<&'a str> {
    rest.iter()
        .copied()
        .chain(owned.iter().map(String::as_str))
        .collect()
}

fn done(inv: &Invocation) -> ToolOutput {
    match collect(inv).expect("the run completes") {
        Outcome::Done(output) => output,
        Outcome::Failed(failed) => panic!("tiles failed: {failed:?}"),
    }
}

/// The rows as Picard text cells.
fn rows(output: &ToolOutput) -> Vec<Vec<String>> {
    let main = output.main.as_ref().expect("the metrics");
    main.rows
        .iter()
        .map(|row| row.iter().map(Value::picard_text).collect())
        .collect()
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .map(|d| {
            d.flatten()
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    names
}

fn md5_of(path: &Path) -> String {
    let mut md5 = Md5::new();
    md5.update(&fs::read(path).expect("the tile file"));
    hex(&md5.finish())
}

fn error_text(inv: &Invocation) -> String {
    match collect(inv) {
        Err(e) => e.to_string(),
        Ok(Outcome::Done(_)) => panic!("the run completed"),
        Ok(Outcome::Failed(failed)) => panic!("tiles failed: {failed:?}"),
    }
}

#[test]
fn eib_tile_file_name() {
    assert_eq!(tile_file_name(1, 101, false), "s_1_0101_barcode.txt");
    assert_eq!(tile_file_name(1, 1101, false), "s_1_1101_barcode.txt");
    assert_eq!(tile_file_name(2, 11101, true), "s_2_11101_barcode.txt.gz");
}

#[test]
fn eib_finalize_metrics() {
    let out = scratch("finalize");
    let owned = thirteen();
    let inv = invocation(
        &basecalls("25T8B25T"),
        &out,
        &with_thirteen(&["L=1", "RS=25T8B25T"], &owned),
    );
    let output = done(&inv);
    let rows = rows(&output);
    assert_eq!(
        rows[0],
        [
            "CAACTCTC", "CAACTCTC", "", "", "5", "3", "5", "3", "0", "0", "0.027778", "1",
            "0.02027", "0.75", "1.083333"
        ]
    );
    assert_eq!(
        rows[13],
        [
            "NNNNNNNN", "NNNNNNNN", "", "", "140", "112", "0", "0", "0", "0", "0.777778", "28",
            "0.756757", "28", "0"
        ]
    );
    let reads: Vec<&str> = rows.iter().map(|r| r[4].as_str()).collect();
    assert_eq!(
        reads,
        [
            "5", "0", "4", "4", "5", "4", "4", "3", "5", "2", "4", "0", "0", "140"
        ]
    );
    // Picard 3.5.0's s_1_1101_barcode.txt of run a1, byte for byte.
    let tile = out.join("s_1_1101_barcode.txt");
    let text = fs::read_to_string(&tile).unwrap();
    let lines: Vec<&str> = text.lines().take(3).collect();
    assert_eq!(
        lines,
        [
            "CAACTCTC\tY\tCAACTCTC\t0\t1",
            "ACAGGTAT\tY\tACAGGTAT\t0\t2",
            "NNNANNNN\tN\tattatcaa\t0\t0"
        ]
    );
    assert_eq!(md5_of(&tile), "975d0d1876b4accccdd819670f894a2c");
    assert_eq!(
        files(&out),
        [
            "s_1_1101_barcode.txt",
            "s_1_1201_barcode.txt",
            "s_1_2101_barcode.txt"
        ]
    );
}

#[test]
fn eib_rows_order_no_match_last() {
    let out = scratch("order");
    let inv = invocation(
        &basecalls("25T8B25T"),
        &out,
        &[
            "L=1",
            "RS=25T8B25T",
            "BARCODE=TTGCAAAT",
            "BARCODE=AACAATGG",
            "BARCODE=CAACTCTC",
        ],
    );
    let rows = rows(&done(&inv));
    let names: Vec<&str> = rows.iter().map(|r| r[0].as_str()).collect();
    assert_eq!(names, ["TTGCAAAT", "AACAATGG", "CAACTCTC", "NNNNNNNN"]);
    // The no-match row's PF_NORMALIZED_MATCHES stays 0.
    assert_eq!(rows[3][14], "0");
}

#[test]
fn eib_reads_template_cycles() {
    // Finding 1: a missing template BCL fails its tile (exit 4).
    let root = scratch("template");
    copy_tree(&data().join("25T8B25T"), &root.join("run"));
    let bc = root.join("run/Data/Intensities/BaseCalls");
    fs::remove_file(bc.join("L001/C40.1/s_1_1201.bcl")).unwrap();
    let out = root.join("out");
    fs::create_dir_all(&out).unwrap();
    let inv = invocation(&bc, &out, &["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC"]);
    match collect(&inv).expect("the run ends") {
        Outcome::Failed(failed) => {
            let tiles: Vec<i32> = failed.iter().map(|(t, _)| *t).collect();
            assert_eq!(tiles, [1201]);
            assert!(
                failed[0].1.to_string().contains("cycle 39"),
                "{}",
                failed[0].1
            );
        }
        Outcome::Done(_) => panic!("the run completed"),
    }
    assert!(files(&out).is_empty(), "{:?}", files(&out));
}

#[test]
fn eib_no_file_on_tile_failure() {
    let root = scratch("tilefail");
    copy_tree(&data().join("25T8B25T"), &root.join("run"));
    let bc = root.join("run/Data/Intensities/BaseCalls");
    fs::remove_file(bc.join("L001/C3.1/s_1_2101.bcl")).unwrap();
    let out = root.join("out");
    fs::create_dir_all(&out).unwrap();
    fs::write(out.join("s_1_1101_barcode.txt"), "old\n").unwrap();
    let inv = invocation(&bc, &out, &["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC"]);
    let status = status(&inv).expect("a status");
    assert_eq!(status.code, 4);
    assert_eq!(files(&out), ["s_1_1101_barcode.txt"]);
    assert_eq!(
        fs::read_to_string(out.join("s_1_1101_barcode.txt")).unwrap(),
        "old\n"
    );
}

#[test]
fn eib_no_file_on_low_quality() {
    let out = scratch("lowq");
    let inv = invocation(
        &basecalls("synthetic/bcl_low_quality"),
        &out,
        &["L=1", "RS=4T4B4T", "BARCODE=ACGT", "MINIMUM_QUALITY=0"],
    );
    assert_eq!(
        error_text(&inv),
        "Found BCL qualities that fell beneath minimum threshold of 2: quality 0 observed 2 \
         times; quality 1 observed 1 times."
    );
    assert!(files(&out).is_empty(), "{:?}", files(&out));
}

#[test]
fn eib_lane_multiplicity() {
    let bc = basecalls("25T8B8B25T");
    let file = format!(
        "BARCODE_FILE={}",
        data().join("barcode_params/25T8B8B25T_dual.txt").display()
    );
    let run = |lanes: &[&str]| {
        let out = scratch(&format!("lanes{}", lanes.join("")));
        let mut rest = vec!["RS=25T8B8B25T", file.as_str()];
        rest.extend_from_slice(lanes);
        rows(&done(&invocation(&bc, &out, &rest)))
    };
    let count = |rows: &[Vec<String>], column: usize| -> Vec<i64> {
        rows.iter().map(|r| r[column].parse().unwrap()).collect()
    };
    let one = run(&["L=1"]);
    let two = run(&["L=2"]);
    let both = run(&["L=1", "L=2"]);
    let twice = run(&["L=1", "L=1"]);
    for column in 4..10 {
        let (a, b) = (count(&one, column), count(&two, column));
        let expected: Vec<i64> = a.iter().zip(&b).map(|(x, y)| 2 * x + y).collect();
        assert_eq!(count(&both, column), expected, "column {column}");
        let tripled: Vec<i64> = a.iter().map(|x| 3 * x).collect();
        assert_eq!(count(&twice, column), tripled, "column {column}");
    }
    assert!(count(&one, 4).iter().sum::<i64>() > 0);
}

#[test]
fn eib_metrics_file_null_text() {
    let out = scratch("nometrics");
    let args = [
        format!("B={}", basecalls("25T8B25T").display()),
        format!("OUTPUT_DIR={}", out.display()),
        "L=1".to_owned(),
        "RS=25T8B25T".to_owned(),
        "BARCODE=CAACTCTC".to_owned(),
    ];
    let inv = TOOL.parse(&args).unwrap();
    assert_eq!(error_text(&inv), "Cannot check readability of null file.");
    assert!(files(&out).is_empty());
}

#[test]
fn eib_validation_messages() {
    let out = scratch("validation");
    let bc = basecalls("25T8B25T");
    let usage = |rest: &[&str]| match Options::from_invocation(&invocation(&bc, &out, rest)) {
        Err(Error::Usage(text)) => text,
        other => panic!("not a usage error: {other:?}"),
    };
    assert_eq!(
        usage(&["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", "BARCODE=CAACTCTC"]),
        "Barcode CAACTCTC specified more than once."
    );
    let file = out.join("all_n.txt");
    fs::write(&file, "barcode_sequence_1\tbarcode_name\nNNNNNNNN\tx\n").unwrap();
    let with_file = format!("BARCODE_FILE={}", file.display());
    assert_eq!(
        usage(&["L=1", "RS=25T8B25T", &with_file]),
        "No barcodes have been specified.\nNo barcodes have been specified."
    );
    assert_eq!(
        usage(&["L=1", "RS=25T8B25T", &with_file, "BARCODE=CAACTCTC"]),
        "ERROR: Option 'BARCODE_FILE' cannot be used in conjunction with option(s) BARCODE"
    );
    assert_eq!(
        usage(&["L=1", "RS=25T8B25T"]),
        "ERROR: Option 'BARCODE_FILE' is required unless any of [BARCODE] are specified."
    );
    assert_eq!(
        usage(&[
            "L=1",
            "RS=25T8B25T",
            "BARCODE=CAACTCTC",
            "DISTANCE_MODE=BOGUS"
        ]),
        "'BOGUS' is not a valid value for DistanceMetric."
    );
    // A short BARCODE throws during validation, before any message.
    let short = Options::from_invocation(&invocation(
        &bc,
        &out,
        &["L=1", "RS=25T8B25T", "BARCODE=ACG"],
    ))
    .unwrap_err()
    .to_string();
    assert_eq!(
        short,
        "bammetrics: StringIndexOutOfBoundsException: Range [0, 8) out of bounds for length 3"
    );
    // The subclass parses the structure with T and M as S.
    let bad = Options::from_invocation(&invocation(
        &bc,
        &out,
        &["L=1", "RS=25T8X", "BARCODE=CAACTCTC"],
    ))
    .unwrap_err()
    .to_string();
    assert!(
        bad.starts_with("25S8X cannot be parsed as a ReadStructure!"),
        "{bad}"
    );
}

#[test]
fn eib_long_barcode_refused() {
    let out = scratch("long");
    let inv = invocation(
        &basecalls("25T8B25T"),
        &out,
        &["L=1", "RS=25T8B25T", "BARCODE=CAACTCTCA"],
    );
    let text = error_text(&inv);
    assert!(
        text.contains("NullPointerException") && text.contains("CAACTCTCA is longer than its 8"),
        "{text}"
    );
    assert!(files(&out).is_empty());
}

#[test]
fn eib_dash_in_cell_refused() {
    let out = scratch("dash");
    let file = out.join("dash.txt");
    fs::write(&file, "barcode_sequence_1\tbarcode_name\nCAAC-TCT\tx\n").unwrap();
    let with_file = format!("BARCODE_FILE={}", file.display());
    let inv = invocation(
        &basecalls("25T8B25T"),
        &out,
        &["L=1", "RS=25T8B25T", &with_file],
    );
    let text = error_text(&inv);
    assert!(
        text.contains("NullPointerException") && text.contains("holds a '-'"),
        "{text}"
    );
    assert_eq!(files(&out), ["dash.txt"]);
}

#[test]
fn eib_num_processors_rows_equal() {
    let owned = thirteen();
    let run = |np: &str| {
        let out = scratch(&format!("np{np}"));
        let rest = with_thirteen(&["L=1", "RS=25T8B25T", "COMPRESS_OUTPUTS=true", np], &owned);
        let rows = rows(&done(&invocation(&basecalls("25T8B25T"), &out, &rest)));
        let texts: Vec<Vec<u8>> = files(&out)
            .iter()
            .map(|name| {
                let mut text = Vec::new();
                use std::io::Read;
                crate::gzip::GzipReader::new(std::io::BufReader::new(
                    fs::File::open(out.join(name)).unwrap(),
                ))
                .read_to_end(&mut text)
                .unwrap();
                text
            })
            .collect();
        (rows, files(&out), texts)
    };
    let one = run("NUM_PROCESSORS=1");
    assert_eq!(
        one.1,
        [
            "s_1_1101_barcode.txt.gz",
            "s_1_1201_barcode.txt.gz",
            "s_1_2101_barcode.txt.gz"
        ]
    );
    assert_eq!(run("NUM_PROCESSORS=4"), one);
    assert_eq!(run("NUM_PROCESSORS=0"), one);
    assert_eq!(run("NUM_PROCESSORS=100000"), one);
}

#[test]
fn eib_pool_texts() {
    let out = scratch("pool");
    let cores = std::thread::available_parallelism().map_or(1, usize::from);
    let negative = format!("NUM_PROCESSORS=-{}", cores + 5);
    let zero = format!("NUM_PROCESSORS=-{cores}");
    let bc = basecalls("25T8B25T");
    let text = |np: &str| {
        error_text(&invocation(
            &bc,
            &out,
            &["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", np],
        ))
    };
    assert_eq!(
        text(&negative),
        "IllegalArgumentException: corePoolSize must be non-negative"
    );
    assert_eq!(
        text(&zero),
        "IllegalArgumentException: maximumPoolSize must be positive"
    );
    assert!(files(&out).is_empty());
}

#[test]
fn eib_output_dir_texts() {
    let out = scratch("outdir");
    let missing = out.join("none");
    let args = [
        format!("B={}", basecalls("25T8B25T").display()),
        format!("OUTPUT_DIR={}", missing.display()),
        format!("M={}", out.join("m").display()),
        "L=1".to_owned(),
        "RS=25T8B25T".to_owned(),
        "BARCODE=CAACTCTC".to_owned(),
    ];
    let text = error_text(&TOOL.parse(&args).unwrap());
    assert_eq!(
        text,
        format!("Directory does not exist: file://{}", missing.display())
    );
}

#[test]
fn eib_list_texts() {
    let out = scratch("listtexts");
    let bc = basecalls("25T8B25T");
    let long = out.join("long.txt");
    fs::write(&long, "barcode_sequence_1\tbarcode_name\nCAACTCTCA\tx\n").unwrap();
    let text = error_text(&invocation(
        &bc,
        &out,
        &[
            "L=1",
            "RS=25T8B25T",
            &format!("BARCODE_FILE={}", long.display()),
        ],
    ));
    assert!(
        text.starts_with("ArrayIndexOutOfBoundsException: Index 8 out of bounds for length 8"),
        "{text}"
    );
    let missing = out.join("none.txt");
    let text = error_text(&invocation(
        &bc,
        &out,
        &[
            "L=1",
            "RS=25T8B25T",
            &format!("BARCODE_FILE={}", missing.display()),
        ],
    ));
    assert!(
        text.starts_with(&format!("Error opening file: {}", missing.display())),
        "{text}"
    );
    assert_eq!(files(&out), ["long.txt"]);
}
