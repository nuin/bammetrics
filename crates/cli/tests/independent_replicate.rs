//! `independent-replicate` (wave W25): the verb equals the Picard face;
//! the chain tap equals the stand-alone tool, needs no index, counts
//! `STOP_AFTER` in duplicate sets and refuses a stream that is not in
//! coordinate order; the stand-alone tool refuses an input without an
//! index (a BAM, SAM text, standard input) and reads a CRAM only with its
//! `.crai`; a failed run leaves no file.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const SETS: &str = "tests/data/replicates/sets.bam";
const VCF: &str = "tests/data/replicates/sets.vcf";
const TOOL: &str = "CollectIndependentReplicateMetrics";
const VERB: &str = "independent-replicate";
const INDEX: &str = "INPUT file must have an index.";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn bammetrics(args: &[String]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn run(args: &[String]) -> Output {
    let output = bammetrics(args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn fails(args: &[String]) -> String {
    let output = bammetrics(args);
    assert!(!output.status.success(), "{args:?} should fail");
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(|a| (*a).to_owned()).collect()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-replicate-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

/// A metrics file without its `StringHeader` lines.
fn body(path: &Path) -> String {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.split_inclusive('\n')
        .skip_while(|line| line.starts_with('#'))
        .collect()
}

/// The Picard face on `input`: the bodies of `OUTPUT` and `MATRIX_OUTPUT`.
fn picard(dir: &Path, input: &str, extra: &[&str]) -> (String, String) {
    let (out, matrix) = (dir.join("picard.txt"), dir.join("picard.matrix"));
    let mut args = vec![
        TOOL.to_owned(),
        format!("I={input}"),
        format!("V={VCF}"),
        format!("O={}", path(&out)),
        format!("MO={}", path(&matrix)),
    ];
    args.extend(strings(extra));
    run(&args);
    (body(&out), body(&matrix))
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    let picard = picard(&dir, SETS, &[]);
    let (out, matrix) = (dir.join("verb.txt"), dir.join("verb.matrix"));
    run(&strings(&[
        VERB,
        SETS,
        "--vcf",
        VCF,
        "-o",
        &path(&out),
        "--matrix-output",
        &path(&matrix),
    ]));
    assert_eq!((body(&out), body(&matrix)), picard);
}

/// `--sample` is the tool's `SAMPLE` (the VCF column), so the verb takes
/// no json sample name: `two.vcf` holds samples `S` and `T`.
#[test]
fn verb_sample_is_the_vcf_sample() {
    let dir = fresh_dir("sample");
    let two = "tests/data/replicates/two.vcf";
    let (picard_out, verb_out) = (dir.join("picard.txt"), dir.join("verb.txt"));
    run(&strings(&[
        TOOL,
        &format!("I={SETS}"),
        &format!("V={two}"),
        &format!("O={}", path(&picard_out)),
        "SAMPLE=T",
    ]));
    run(&strings(&[
        VERB,
        SETS,
        "--vcf",
        two,
        "--sample",
        "T",
        "-o",
        &path(&verb_out),
    ]));
    assert_eq!(body(&verb_out), body(&picard_out));
    let error = fails(&strings(&[
        VERB,
        SETS,
        "--vcf",
        two,
        "-o",
        &path(&dir.join("none.txt")),
    ]));
    assert!(
        error.contains("VCF must have exactly 1 sample. found 2"),
        "{error}"
    );
}

/// `chain SETS + C + independent-replicate ...`: the tap's two files.
fn chained(dir: &Path, before: &[&str], extra: &[&str]) -> Output {
    let (out, matrix) = (dir.join("tap.txt"), dir.join("tap.matrix"));
    let mut args = strings(&["chain", SETS, "-o", &path(&dir.join("s"))]);
    for step in before {
        args.push("+".to_owned());
        args.extend(step.split(' ').map(str::to_owned));
    }
    args.extend(strings(&[
        "+",
        VERB,
        "--vcf",
        VCF,
        "-o",
        &path(&out),
        "--matrix-output",
        &path(&matrix),
    ]));
    args.extend(strings(extra));
    bammetrics(&args)
}

#[test]
fn tap_equals_stand_alone() {
    let dir = fresh_dir("tap");
    let picard = picard(&dir, SETS, &[]);
    for before in [&[][..], &["add-comments-to-bam --comment c"][..]] {
        let output = chained(&dir, before, &[]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(
            (body(&dir.join("tap.txt")), body(&dir.join("tap.matrix"))),
            picard
        );
    }
}

#[test]
fn tap_stop_after_counts_sets() {
    let dir = fresh_dir("stop");
    let picard = picard(&dir, SETS, &["STOP_AFTER=3"]);
    let output = chained(&dir, &[], &["--stop-after", "3"]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let tap = body(&dir.join("tap.txt"));
    assert_eq!(tap, picard.0);
    // nTotalReads 8: three sets after the sort, not three records.
    let row: Vec<&str> = tap.lines().nth(3).expect("row").split('\t').collect();
    assert_eq!(row[2], "8");
}

#[test]
fn tap_refuses_unsorted_stream() {
    let dir = fresh_dir("unsorted");
    let output = chained(&dir, &["sort-sam --sort-order queryname"], &[]);
    assert!(!output.status.success());
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(
        error.contains("reads a coordinate-sorted stream"),
        "{error}"
    );
    assert!(!dir.join("tap.txt").exists());
}

#[test]
fn no_index_refused() {
    let dir = fresh_dir("noindex");
    let out = dir.join("o.txt");
    let refused = |input: &str| {
        fails(&strings(&[
            TOOL,
            &format!("I={input}"),
            &format!("V={VCF}"),
            &format!("O={}", path(&out)),
        ]))
    };
    assert!(refused("tests/data/replicates/sets_noindex.bam").contains(INDEX));
    // SAM text with an index-like file beside it is still refused.
    let sam = dir.join("sets.sam");
    run(&strings(&["view-sam", SETS, "-o", &path(&sam)]));
    fs::copy(
        root().join("tests/data/replicates/sets.bam.bai"),
        dir.join("sets.sam.bai"),
    )
    .expect("copy");
    assert!(refused(&path(&sam)).contains(INDEX));
    // Standard input has no index.
    let mut child = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(strings(&[VERB, "-", "--vcf", VCF, "-o", &path(&out)]))
        .current_dir(root())
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .stdout(Stdio::null())
        .spawn()
        .expect("spawn");
    let bytes = fs::read(root().join(SETS)).expect("read");
    let _ = child.stdin.take().expect("stdin").write_all(&bytes);
    let output = child.wait_with_output().expect("wait");
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains(INDEX));
    assert!(!out.exists());
}

#[test]
fn cram_needs_crai() {
    let dir = fresh_dir("cram");
    let cram = dir.join("sets.cram");
    fs::copy(root().join("tests/data/replicates/sets.cram"), &cram).expect("copy");
    let reference = "R=tests/data/replicates/ref.fa";
    let out = dir.join("o.txt");
    let args = strings(&[
        TOOL,
        &format!("I={}", path(&cram)),
        reference,
        &format!("V={VCF}"),
        &format!("O={}", path(&out)),
    ]);
    assert!(fails(&args).contains(INDEX));
    fs::copy(
        root().join("tests/data/replicates/sets.cram.crai"),
        dir.join("sets.cram.crai"),
    )
    .expect("copy");
    run(&args);
    let bam = picard(&dir, SETS, &[]);
    assert_eq!(body(&out), bam.0);
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    let (out, matrix) = (dir.join("o.txt"), dir.join("m.txt"));
    let error = fails(&strings(&[
        TOOL,
        "I=tests/data/replicates/rxlen.bam",
        &format!("V={VCF}"),
        &format!("O={}", path(&out)),
        &format!("MO={}", path(&matrix)),
    ]));
    assert!(
        error.contains("lengths of strings must equal, found 'AAAA' and 'AAAAA'."),
        "{error}"
    );
    assert!(!out.exists() && !matrix.exists());
}
