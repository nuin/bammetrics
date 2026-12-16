//! Wave W19: `sort-gff` and the Picard face of `SortGff`. Every spelling
//! of `nRecordsInMemory` reaches the tool; the verb and the face write
//! Picard's file; a decode failure exits 1 and a usage error 2, neither
//! leaving a file; the tool is refused as a chain step on both stream
//! kinds.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BASIC: &str = "tests/data/sort_gff/basic.unsorted.gff3";
const BASIC_SORTED: &str = "tests/data/sort_gff/basic.sorted.gff3";
const REVERSE: &str = "tests/data/sort_gff/reverse.dict";
const REVERSE_SORTED: &str = "tests/data/sort_gff/basic.sorted.reverse.dict.gff3";
const KEYS: &str = "tests/data/sort_gff/keys_pct41.gff3";
const KEYS_SPILLED: &str = "tests/data/sort_gff/expected/keys_pct41.n1.gff3";
const KEYS_KEPT: &str = "tests/data/sort_gff/expected/keys_pct41.gff3";
const TRAILING: &str = "tests/data/sort_gff/b_fail.gff3";
const MD: &str = "tests/data/markdup.bam";
const VCF: &str = "tests/data/vcf_sort/shuffled.vcf";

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
        "bammetrics-sort-gff-cli-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn read(path: impl AsRef<Path>) -> String {
    let path = path.as_ref();
    let path = if path.is_absolute() {
        path.to_path_buf()
    } else {
        root().join(path)
    };
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

#[test]
fn the_verb_and_the_face_write_picards_file() {
    let dir = fresh_dir("faces");
    let out = dir.join("a.gff3");
    let out_text = out.display().to_string();
    for args in [
        vec!["sort-gff", BASIC, "-o", &out_text],
        vec!["SortGff", &format!("I={BASIC}"), &format!("O={out_text}")],
        vec!["SortGff", "--INPUT", BASIC, "--OUTPUT", &out_text],
    ] {
        let _ = fs::remove_file(&out);
        let done = bammetrics(&args);
        assert!(done.status.success(), "{args:?}: {}", stderr(&done));
        assert_eq!(read(&out), read(BASIC_SORTED), "{args:?}");
    }
    let done = bammetrics(&[
        "sort-gff",
        BASIC,
        "--sequence-dictionary",
        REVERSE,
        "-o",
        &out_text,
    ]);
    assert!(done.status.success(), "{}", stderr(&done));
    assert_eq!(read(&out), read(REVERSE_SORTED));
}

/// `nRecordsInMemory=1` spills: the key `a%2541` comes back as `aA`. Each
/// spelling the registry takes reaches the option.
#[test]
fn every_spelling_of_n_records_in_memory_spills() {
    let dir = fresh_dir("spellings");
    let out = dir.join("k.gff3");
    let out_text = out.display().to_string();
    let input = format!("I={KEYS}");
    let output = format!("O={out_text}");
    for args in [
        vec!["SortGff", &input, &output, "nRecordsInMemory=1"],
        vec!["SortGff", &input, &output, "NRECORDSINMEMORY=1"],
        vec!["SortGff", &input, &output, "nrecordsinmemory=1"],
        vec![
            "sort-gff",
            KEYS,
            "--n-records-in-memory",
            "1",
            "-o",
            &out_text,
        ],
        vec!["sort-gff", KEYS, "--nrecordsinmemory", "1", "-o", &out_text],
    ] {
        let _ = fs::remove_file(&out);
        let done = bammetrics(&args);
        assert!(done.status.success(), "{args:?}: {}", stderr(&done));
        assert_eq!(read(&out), read(KEYS_SPILLED), "{args:?}");
    }
    let done = bammetrics(&["sort-gff", KEYS, "-o", &out_text]);
    assert!(done.status.success(), "{}", stderr(&done));
    assert_eq!(read(&out), read(KEYS_KEPT));
}

#[test]
fn failures_exit_and_leave_no_file() {
    let dir = fresh_dir("failures");
    let out = dir.join("x.gff3");
    let out_text = out.display().to_string();
    let done = bammetrics(&["sort-gff", TRAILING, "-o", &out_text]);
    assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
    assert!(stderr(&done).contains("Attribute string ID=b; is invalid, for input source: /"));
    assert!(!out.exists());
    let done = bammetrics(&[
        "sort-gff",
        BASIC,
        "--n-records-in-memory",
        "0",
        "-o",
        &out_text,
    ]);
    assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
    assert!(stderr(&done).contains("maxRecordsInRam must be > 0"));
    let done = bammetrics(&[
        "sort-gff",
        BASIC,
        "--n-records-in-memory",
        "x",
        "-o",
        &out_text,
    ]);
    assert_eq!(done.status.code(), Some(2), "{}", stderr(&done));
    let txt = dir.join("x.txt").display().to_string();
    let done = bammetrics(&["sort-gff", BASIC, "-o", &txt]);
    assert_eq!(done.status.code(), Some(1), "{}", stderr(&done));
    assert!(stderr(&done).contains("does not have extension consistent with gff3"));
    assert!(!dir.join("x.txt").exists() && !out.exists());
}

/// Picard sorts in place; bammetrics refuses an output that is the input
/// before reading it.
#[test]
fn the_input_as_output_exits_2() {
    let dir = fresh_dir("in_place");
    let input = dir.join("in.gff3");
    fs::copy(root().join(BASIC), &input).expect("copy");
    let text = input.display().to_string();
    let done = bammetrics(&["sort-gff", &text, "-o", &text]);
    assert_eq!(done.status.code(), Some(2), "{}", stderr(&done));
    assert!(stderr(&done).contains("is an input"), "{}", stderr(&done));
    assert_eq!(read(&input), read(BASIC));
}

#[test]
fn sort_gff_is_no_chain_step() {
    let dir = fresh_dir("chain");
    let prefix = dir.join("r").display().to_string();
    let done = bammetrics(&["chain", MD, "sort-gff", "-o", &prefix]);
    assert_eq!(done.status.code(), Some(2), "{}", stderr(&done));
    assert!(
        stderr(&done).contains("SortGff reads a GFF file and no BAM"),
        "{}",
        stderr(&done)
    );
    let vcf_out = dir.join("r.vcf").display().to_string();
    let done = bammetrics(&["chain", VCF, "sort-gff", "-o", &vcf_out]);
    assert_eq!(done.status.code(), Some(2), "{}", stderr(&done));
    assert!(fs::read_dir(&dir).expect("dir").next().is_none());
}
