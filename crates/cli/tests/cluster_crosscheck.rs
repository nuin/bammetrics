//! Wave W27: `cluster-crosscheck` against the Picard face of
//! `ClusterCrosscheckMetrics`. The verb and the face write the same rows;
//! the reader's failures carry htsjdk's messages, Picard's two crashes and
//! a missing `OUTPUT` carry sentences; a failed run leaves no file; the
//! tool is no chain step.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const TIES: &str = "tests/data/fingerprint/cluster_ties.txt";
const NULL_LOD: &str = "tests/data/fingerprint/cluster_null_lod.txt";
const OTHER: &str = "tests/data/fingerprint/cluster_other_class.txt";
const OTHER_EMPTY: &str = "tests/data/fingerprint/cluster_other_empty.txt";
const UNKNOWN_COLUMN: &str = "tests/data/fingerprint/cluster_unknown_column.txt";
const CLASS_LINE: &str = "## METRICS CLASS\tpicard.fingerprint.CrosscheckMetric";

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
        "bammetrics-cluster-cli-{}-{name}",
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
fn body(path: &Path) -> String {
    fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| format!("{line}\n"))
        .collect()
}

fn out(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

/// The Picard face on `input` into `dir/out.txt`.
fn face(dir: &Path, input: &str) -> Output {
    bammetrics(&[
        "ClusterCrosscheckMetrics",
        &format!("I={input}"),
        &format!("O={}", out(dir, "out.txt")),
    ])
}

/// The first `CrosscheckMetric` row of the committed fixture with its
/// group values and LOD, for a hand-made input.
fn crosscheck_text(rows: &[&str]) -> String {
    let fixture = fs::read_to_string(root().join(TIES)).expect("fixture");
    let mut lines: Vec<&str> = fixture.lines().collect();
    let at = lines
        .iter()
        .position(|l| *l == CLASS_LINE)
        .expect("class line");
    lines.truncate(at + 2);
    let mut text = lines.join("\n") + "\n";
    for row in rows {
        text.push_str(row);
        text.push('\n');
    }
    text + "\n"
}

/// A row of 19 cells with the given first five.
fn row(cells: &[&str]) -> String {
    let mut all: Vec<&str> = cells.to_vec();
    all.resize(19, "");
    all.join("\t")
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    let picard = face(&dir, TIES);
    assert_eq!(picard.status.code(), Some(0), "{}", stderr(&picard));
    let verb = bammetrics(&["cluster-crosscheck", TIES, "-o", &out(&dir, "verb.txt")]);
    assert_eq!(verb.status.code(), Some(0), "{}", stderr(&verb));
    assert_eq!(body(&dir.join("out.txt")), body(&dir.join("verb.txt")));
    let text = body(&dir.join("verb.txt"));
    assert!(
        text.starts_with("\nCLUSTER\tCLUSTER_SIZE\tLEFT_GROUP_VALUE\t"),
        "{text}"
    );
    assert_eq!(
        text.lines().filter(|l| l.contains("INCONCLUSIVE")).count(),
        7
    );
    // LOD_THRESHOLD in both spellings.
    let lod = bammetrics(&[
        "cluster-crosscheck",
        TIES,
        "--lod-threshold",
        "50",
        "-o",
        &out(&dir, "lod.txt"),
    ]);
    assert_eq!(lod.status.code(), Some(0), "{}", stderr(&lod));
    let picard = bammetrics(&[
        "ClusterCrosscheckMetrics",
        &format!("I={TIES}"),
        "LOD=50",
        &format!("O={}", out(&dir, "lod_face.txt")),
    ]);
    assert_eq!(picard.status.code(), Some(0), "{}", stderr(&picard));
    assert_eq!(body(&dir.join("lod.txt")), body(&dir.join("lod_face.txt")));
    // Above 50: C (Infinity) alone, E and F (100) with F's own row at 0.
    assert_eq!(
        body(&dir.join("lod.txt"))
            .lines()
            .filter(|l| l.contains("INCONCLUSIVE"))
            .count(),
        3
    );
}

/// Picard reads and clusters, then fails on a null OUTPUT: bammetrics
/// refuses it before the read, so a bad input gives the same sentence.
#[test]
fn no_output_refused_before_read() {
    let sentence = "ClusterCrosscheckMetrics needs OUTPUT: Picard 3.5.0 reads and clusters, then \
                    fails with a NullPointerException";
    for input in [TIES, UNKNOWN_COLUMN] {
        let done = bammetrics(&["ClusterCrosscheckMetrics", &format!("I={input}")]);
        assert_eq!(done.status.code(), Some(1));
        assert!(stderr(&done).contains(sentence), "{}", stderr(&done));
        assert!(done.stdout.is_empty());
        let null = bammetrics(&["ClusterCrosscheckMetrics", &format!("I={input}"), "O=null"]);
        assert_eq!(null.status.code(), Some(1));
        assert!(stderr(&null).contains(sentence), "{}", stderr(&null));
        assert!(!root().join("null").exists());
        let verb = bammetrics(&["cluster-crosscheck", input]);
        assert_eq!(verb.status.code(), Some(2));
        assert!(stderr(&verb).contains(sentence), "{}", stderr(&verb));
    }
    // A missing input is reported first, as Picard's readable check is.
    let done = bammetrics(&["ClusterCrosscheckMetrics", "I=no/such.txt"]);
    assert_eq!(done.status.code(), Some(1));
    assert!(
        stderr(&done).contains("Cannot read non-existent file: file://"),
        "{}",
        stderr(&done)
    );
}

#[test]
fn null_lod_sentence() {
    let dir = fresh_dir("null_lod");
    let done = face(&dir, NULL_LOD);
    assert_eq!(done.status.code(), Some(1));
    assert!(
        stderr(&done).contains(&format!(
            "Row 3 of {NULL_LOD} has no LOD_SCORE: Picard 3.5.0 fails with a \
             NullPointerException"
        )),
        "{}",
        stderr(&done)
    );
    assert!(files(&dir).is_empty());
}

#[test]
fn other_class_sentence() {
    let dir = fresh_dir("other");
    let done = face(&dir, OTHER);
    assert_eq!(done.status.code(), Some(1));
    assert!(
        stderr(&done).contains(&format!(
            "{OTHER} holds picard.analysis.InsertSizeMetrics rows, not \
             picard.fingerprint.CrosscheckMetric: Picard 3.5.0 fails with a ClassCastException"
        )),
        "{}",
        stderr(&done)
    );
    assert!(files(&dir).is_empty());
}

/// Another class with no row: the empty file, as Picard writes it.
#[test]
fn other_class_empty_ok() {
    let dir = fresh_dir("other_empty");
    let done = face(&dir, OTHER_EMPTY);
    assert_eq!(done.status.code(), Some(0), "{}", stderr(&done));
    let text = fs::read_to_string(dir.join("out.txt")).expect("output");
    assert!(
        text.starts_with("## htsjdk.samtools.metrics.StringHeader\n# ClusterCrosscheckMetrics ")
    );
    assert!(text.ends_with("\n\n\n"), "{text:?}");
    assert!(!text.contains("METRICS CLASS"));
    assert_eq!(text.lines().count(), 7);
}

/// htsjdk's `MetricsFile.read` messages, as CompareMetrics prints them
/// (spec-Cluster section 5 rows 3, 4 and 6 to 11).
#[test]
fn reader_messages_verbatim() {
    let dir = fresh_dir("reader");
    let good = row(&["P00", "P00", "EXPECTED_MATCH", "SAMPLE", "30"]);
    let lane = {
        let mut cells = vec!["P00", "P00", "EXPECTED_MATCH", "SAMPLE", "30"];
        cells.resize(8, "");
        cells.push("x");
        row(&cells)
    };
    let header = |text: String, class: &str| text.replace(CLASS_LINE, class);
    let cases: Vec<(&str, String, &str)> = vec![
        (
            "unknown_column",
            fs::read_to_string(root().join(UNKNOWN_COLUMN)).expect("fixture"),
            "Could not get field with name FOO from class picard.fingerprint.CrosscheckMetric",
        ),
        (
            "short_row",
            crosscheck_text(&[&good, "P02\tP01\tEXPECTED_MISMATCH\tSAMPLE\t-79.395057"]),
            "Index 5 out of bounds for length 5",
        ),
        (
            "bad_double",
            crosscheck_text(&[&row(&["P00", "P00", "EXPECTED_MATCH", "SAMPLE", "abc"])]),
            "For input string: \"abc\"",
        ),
        (
            "bad_enum",
            crosscheck_text(&[&row(&["P00", "P00", "FOO", "SAMPLE", "30"])]),
            "No enum constant picard.fingerprint.CrosscheckMetric.FingerprintResult.FOO",
        ),
        (
            "bad_int",
            crosscheck_text(&[&lane]),
            "For input string: \"x\"",
        ),
        (
            "unknown_class",
            header(
                crosscheck_text(&[&good]),
                "## METRICS CLASS\tpicard.nope.Foo",
            ),
            "Could not locate class with name picard.nope.Foo",
        ),
        (
            "short_class",
            header(
                crosscheck_text(&[&good]),
                "## METRICS CLASS\tCrosscheckMetric",
            ),
            "Range [-1, 16) out of bounds for length 16",
        ),
        (
            "no_column_line",
            {
                let text = crosscheck_text(&[]);
                let at = text.find(CLASS_LINE).expect("class line") + CLASS_LINE.len();
                text[..at].to_owned()
            },
            "Cannot invoke \"String.split(String)\" because the return value of \
             \"java.io.BufferedReader.readLine()\" is null",
        ),
    ];
    for (name, text, message) in cases {
        let input = dir.join(format!("{name}.txt"));
        fs::write(&input, text).expect("input");
        let output = dir.join(format!("{name}.out"));
        let done = bammetrics(&[
            "ClusterCrosscheckMetrics",
            &format!("I={}", input.display()),
            &format!("O={}", output.display()),
        ]);
        assert_eq!(done.status.code(), Some(1), "{name}");
        assert!(stderr(&done).contains(message), "{name}: {}", stderr(&done));
        assert!(!output.exists(), "{name} left a file");
    }
}

#[test]
fn bom_message() {
    let dir = fresh_dir("bom");
    let input = dir.join("bom.txt");
    let text = fs::read_to_string(root().join(TIES)).expect("fixture");
    fs::write(&input, format!("\u{feff}{text}")).expect("input");
    let done = bammetrics(&[
        "ClusterCrosscheckMetrics",
        &format!("I={}", input.display()),
        &format!("O={}", out(&dir, "out.txt")),
    ]);
    assert_eq!(done.status.code(), Some(1));
    assert!(
        stderr(&done).contains(
            "Illegal state. Found following string in metrics file header: \
             \u{feff}## htsjdk.samtools.metrics.StringHeader"
        ),
        "{}",
        stderr(&done)
    );
    assert_eq!(files(&dir), ["bom.txt"]);
}

#[test]
fn crlf_reads() {
    let dir = fresh_dir("crlf");
    let input = dir.join("crlf.txt");
    let text = fs::read_to_string(root().join(TIES)).expect("fixture");
    fs::write(&input, text.replace('\n', "\r\n")).expect("input");
    let done = bammetrics(&[
        "ClusterCrosscheckMetrics",
        &format!("I={}", input.display()),
        &format!("O={}", out(&dir, "crlf_out.txt")),
    ]);
    assert_eq!(done.status.code(), Some(0), "{}", stderr(&done));
    let lf = face(&dir, TIES);
    assert_eq!(lf.status.code(), Some(0));
    assert_eq!(body(&dir.join("crlf_out.txt")), body(&dir.join("out.txt")));
}

#[test]
fn refused_as_chain_step() {
    let dir = fresh_dir("chain");
    let done = bammetrics(&[
        "chain",
        "tests/data/fingerprint/p0.bam",
        "-o",
        &out(&dir, "c"),
        "+",
        "cluster-crosscheck",
    ]);
    assert_eq!(done.status.code(), Some(2), "{}", stderr(&done));
    assert!(
        stderr(&done).contains("cluster-crosscheck"),
        "{}",
        stderr(&done)
    );
    assert!(files(&dir).is_empty());
}

/// A failed run leaves no file, and an earlier OUTPUT stays whole.
#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let output = dir.join("out.txt");
    fs::write(&output, "earlier\n").expect("earlier output");
    let done = face(&dir, NULL_LOD);
    assert_eq!(done.status.code(), Some(1));
    assert_eq!(fs::read_to_string(&output).expect("kept"), "earlier\n");
    assert_eq!(files(&dir), ["out.txt"]);
}
