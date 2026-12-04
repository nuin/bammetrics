//! Wave W19: `extract-sequences`, Picard's `ExtractSequences`. The two
//! spellings write the same file; the checks that need no Picard (the
//! dictionary comparison, the refusal of an output that is an input, no
//! file left by a failed run, standard output); and the refusal as a chain
//! step on both stream kinds.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const FASTA: &str = "tests/data/n_runs.fa";
const LIST: &str = "tests/data/extract_sequences.interval_list";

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
        "bammetrics-extract-sequences-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

#[test]
fn the_verb_and_the_picard_face_write_the_same_file() {
    let dir = fresh_dir("spellings");
    let face = dir.join("face.fa");
    let verb = dir.join("verb.fa");
    let (face_arg, verb_arg) = (format!("O={}", face.display()), verb.display().to_string());
    let list = format!("INTERVAL_LIST={LIST}");
    let reference = format!("R={FASTA}");
    assert!(
        bammetrics(&[
            "ExtractSequences",
            &list,
            &reference,
            &face_arg,
            "LINE_LENGTH=20"
        ])
        .status
        .success()
    );
    let output = bammetrics(&[
        "extract-sequences",
        "--interval-list",
        LIST,
        "-R",
        FASTA,
        "-o",
        &verb_arg,
        "--line-length",
        "20",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    let text = fs::read_to_string(&face).expect("output");
    assert_eq!(text, fs::read_to_string(&verb).expect("output"));
    // c1 1-12 forward, c2 5-20 reverse (16 bases wrapped at 20 stay on one
    // line), an empty interval, c1 31-66 reverse, all of c3.
    let records: Vec<&str> = text.split('>').skip(1).collect();
    assert_eq!(records.len(), 5);
    assert!(records[0].starts_with("first\n"));
    assert_eq!(records[2], "empty\n\n");
    assert!(records[4].starts_with("whole c3\n"));
}

#[test]
fn a_dictionary_that_differs_is_refused_and_no_file_is_left() {
    let dir = fresh_dir("dictionary");
    let out = dir.join("e.fa");
    let out_arg = out.display().to_string();
    let output = bammetrics(&[
        "extract-sequences",
        "--interval-list",
        "tests/data/extract_sequences_short_dict.interval_list",
        "-R",
        FASTA,
        "-o",
        &out_arg,
    ]);
    assert_eq!(output.status.code(), Some(1));
    assert!(stderr(&output).contains("does not match sequence dictionary"));
    assert!(!out.exists());
}

#[test]
fn an_output_that_is_an_input_is_refused_before_it_is_opened() {
    let dir = fresh_dir("same");
    let list = dir.join("l.interval_list");
    fs::copy(root().join(LIST), &list).expect("copy");
    let before = fs::read(&list).expect("list");
    let list_arg = list.display().to_string();
    let output = bammetrics(&[
        "extract-sequences",
        "--interval-list",
        &list_arg,
        "-R",
        FASTA,
        "-o",
        &list_arg,
    ]);
    assert!(!output.status.success());
    assert_eq!(fs::read(&list).expect("list"), before);
}

#[test]
fn line_length_zero_fails_and_keeps_an_earlier_output() {
    let dir = fresh_dir("zero");
    let out = dir.join("e.fa");
    fs::write(&out, "earlier\n").expect("earlier");
    let out_arg = out.display().to_string();
    let output = bammetrics(&[
        "extract-sequences",
        "--interval-list",
        LIST,
        "-R",
        FASTA,
        "-o",
        &out_arg,
        "--line-length",
        "0",
    ]);
    assert_eq!(output.status.code(), Some(1));
    assert!(stderr(&output).contains("/ by zero"));
    assert_eq!(fs::read_to_string(&out).expect("kept"), "earlier\n");
}

#[test]
fn a_gzip_name_is_written_as_bgzf_that_inflates_to_the_plain_file() {
    let dir = fresh_dir("gzip");
    let (plain, packed) = (dir.join("e.fa"), dir.join("e.fa.gz"));
    for out in [&plain, &packed] {
        let out_arg = out.display().to_string();
        let output = bammetrics(&[
            "extract-sequences",
            "--interval-list",
            LIST,
            "-R",
            FASTA,
            "-o",
            &out_arg,
        ]);
        assert!(output.status.success(), "{}", stderr(&output));
    }
    let bytes = fs::read(&packed).expect("gzip");
    assert_eq!(&bytes[..2], &[0x1f, 0x8b]);
    let inflated = Command::new("gzip")
        .args(["-dc", &packed.display().to_string()])
        .output()
        .expect("gzip");
    assert_eq!(inflated.stdout, fs::read(&plain).expect("plain"));
}

#[test]
fn it_is_refused_as_a_step_on_both_stream_kinds() {
    for source in ["tests/data/markdup.bam", "tests/data/zcall/sample.vcf"] {
        let dir = fresh_dir("chain");
        let prefix = dir.join("s").display().to_string();
        let output = bammetrics(&["chain", source, "-o", &prefix, "+", "extract-sequences"]);
        assert_eq!(output.status.code(), Some(2), "{source}");
        assert!(
            stderr(&output).contains("extract-sequences"),
            "{}",
            stderr(&output)
        );
    }
}
