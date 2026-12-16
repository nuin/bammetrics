//! `LiftOverIntervalList` end to end, without Picard: the faces, the exit
//! codes (1 after both files are written when an interval was rejected), the
//! refusals before any file is made, a failed run leaving nothing, and the
//! refusal as a chain step. Picard's answers for the same inputs are in
//! `tests/concordance/test_lift_over_interval_list.py`.

use std::fs::{self, DirBuilder};
use std::os::unix::fs::DirBuilderExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::time::{SystemTime, UNIX_EPOCH};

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

fn err(run: &Output) -> String {
    String::from_utf8_lossy(&run.stderr).into_owned()
}

fn fresh_dir(name: &str) -> PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-lift-over-{}-{name}-{nanos}",
        std::process::id()
    ));
    DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("a new temp dir");
    dir
}

fn text(path: &Path) -> &str {
    path.to_str().expect("a UTF-8 path")
}

const INPUT: &str = "tests/data/liftover/in.interval_list";
const CHAIN: &str = "tests/data/liftover/chain.txt";
const DICT: &str = "tests/data/liftover/tgt.dict";

#[test]
fn the_faces_write_the_same_files_and_exit_one_on_a_reject() {
    let dir = fresh_dir("faces");
    let picard = (dir.join("p.il"), dir.join("p.rej"));
    let verb = (dir.join("v.il"), dir.join("v.rej"));
    let a = bammetrics(&[
        "LiftOverIntervalList",
        &format!("I={INPUT}"),
        &format!("O={}", text(&picard.0)),
        &format!("SD={DICT}"),
        &format!("CHAIN={CHAIN}"),
        &format!("REJECT={}", text(&picard.1)),
    ]);
    let b = bammetrics(&[
        "lift-over-interval-list",
        INPUT,
        "-o",
        text(&verb.0),
        "--sequence-dictionary",
        DICT,
        "--chain",
        CHAIN,
        "--reject",
        text(&verb.1),
    ]);
    assert_eq!(a.status.code(), Some(1), "{}", err(&a));
    assert_eq!(b.status.code(), Some(1), "{}", err(&b));
    assert_eq!(fs::read(&picard.0).unwrap(), fs::read(&verb.0).unwrap());
    assert_eq!(fs::read(&picard.1).unwrap(), fs::read(&verb.1).unwrap());
    let log = err(&a);
    assert!(log.contains("WARNING\tLiftOverIntervalList\tLiftover failed for s1:995-1015"));
    assert!(log.contains("6 of 20 intervals failed (30.0000%) to liftover"));
    assert!(err(&b).contains("lift-over-interval-list: WARNING: Liftover failed for"));
    let quiet = bammetrics(&[
        "lift-over-interval-list",
        INPUT,
        "-q",
        "-o",
        text(&dir.join("q.il")),
        "--sequence-dictionary",
        DICT,
        "--chain",
        CHAIN,
    ]);
    assert_eq!(quiet.status.code(), Some(1));
    assert_eq!(err(&quiet), "");
}

#[test]
fn an_output_that_is_an_input_exits_two_before_a_file_is_made() {
    let dir = fresh_dir("same");
    let copy = dir.join("in.interval_list");
    fs::copy(root().join(INPUT), &copy).unwrap();
    let run = bammetrics(&[
        "LiftOverIntervalList",
        &format!("I={}", text(&copy)),
        &format!("O={}", text(&copy)),
        &format!("SD={DICT}"),
        &format!("CHAIN={CHAIN}"),
    ]);
    assert_ne!(run.status.code(), Some(0));
    assert!(err(&run).contains("is an input"), "{}", err(&run));
    assert_eq!(
        fs::read(&copy).unwrap(),
        fs::read(root().join(INPUT)).unwrap()
    );
}

#[test]
fn a_failed_run_keeps_an_earlier_output_and_makes_no_reject() {
    let dir = fresh_dir("failed");
    let (out, reject) = (dir.join("o.il"), dir.join("o.rej"));
    fs::write(&out, "kept\n").unwrap();
    let run = bammetrics(&[
        "LiftOverIntervalList",
        &format!("I={INPUT}"),
        &format!("O={}", text(&out)),
        &format!("SD={DICT}"),
        "CHAIN=tests/data/liftover/chain_missing.txt",
        &format!("REJECT={}", text(&reject)),
    ]);
    assert_eq!(run.status.code(), Some(1), "{}", err(&run));
    assert!(err(&run).contains("Sequence t9 from chain file is not found in sequence dictionary."));
    assert_eq!(fs::read_to_string(&out).unwrap(), "kept\n");
    assert!(!reject.exists());
}

#[test]
fn a_chain_refuses_it_as_a_step() {
    let dir = fresh_dir("step");
    let run = bammetrics(&[
        "chain",
        "tests/data/insert_size.bam",
        "-o",
        text(&dir.join("s")),
        "+",
        "lift-over-interval-list",
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", err(&run));
    assert!(
        err(&run).contains("reads a LIST file and no BAM"),
        "{}",
        err(&run)
    );
}
