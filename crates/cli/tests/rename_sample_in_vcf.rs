//! Wave W17 (docs/chaining.md section 34): `rename-sample-in-vcf` as a
//! transform of a variant stream. Chained equals staged at the first, a
//! middle and the last position before `write`, for a plain and a BGZF
//! VCF, with and without an index; the checks and the refusals that need
//! no Picard.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const U: &str = "tests/data/vcf_tools/u.vcf";
const CALLS_GZ: &str = "tests/data/vcf_writer/calls.vcf.gz";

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
        "bammetrics-rename-chain-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The header and record lines of a VCF, plain or BGZF.
fn text(path: &Path) -> String {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("opens");
    let mut out = lines.header().text();
    let mut line = String::new();
    while lines.next_line(&mut line).expect("reads") {
        out.push_str(&line);
        out.push('\n');
    }
    out
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn ok(args: &[&str]) {
    let run = bammetrics(args);
    assert!(run.status.success(), "{args:?}: {}", stderr(&run));
}

/// Each chain (its steps after the source) against the same verbs run one
/// after the other on files.
#[test]
fn chained_equals_staged_at_every_position() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    let chains: [(&str, &[&[&str]]); 4] = [
        (
            "first",
            &[&["rename-sample-in-vcf", "--new-sample-name", "X"]],
        ),
        (
            "middle",
            &[
                &["rename-sample-in-vcf", "--new-sample-name", "X"],
                &[
                    "rename-sample-in-vcf",
                    "--old-sample-name",
                    "X",
                    "--new-sample-name",
                    "Y",
                ],
                &["make-sites-only-vcf", "--sample", "Y"],
            ],
        ),
        (
            "last",
            &[
                &["make-sites-only-vcf"],
                &["rename-sample-in-vcf", "--new-sample-name", "Z"],
            ],
        ),
        (
            "after_cut",
            &[
                &["make-sites-only-vcf", "--sample", "U"],
                &["rename-sample-in-vcf", "--new-sample-name", "W"],
            ],
        ),
    ];
    let mut expected = Vec::new();
    for (label, steps) in chains {
        for ext in ["vcf", "vcf.gz"] {
            let chained = d(&format!("{label}_chained.{ext}"));
            let staged = d(&format!("{label}_staged.{ext}"));
            let mut args = vec!["chain", U, "-q"];
            for step in steps {
                args.extend(*step);
            }
            args.extend(["-o", &chained]);
            ok(&args);
            let mut from = U.to_owned();
            for (i, step) in steps.iter().enumerate() {
                let to = if i + 1 == steps.len() {
                    staged.clone()
                } else {
                    d(&format!("{label}_{i}.vcf"))
                };
                let mut args = vec![step[0], from.as_str(), "-q", "-o", to.as_str()];
                args.extend(&step[1..]);
                ok(&args);
                from = to;
            }
            assert_eq!(
                text(Path::new(&chained)),
                text(Path::new(&staged)),
                "{label} {ext}"
            );
            expected.extend([
                format!("{label}_chained.{ext}"),
                format!("{label}_staged.{ext}"),
            ]);
        }
    }
    let names = listing(&dir);
    for name in &expected {
        assert!(names.contains(name), "{name} in {names:?}");
    }
    // The tool's CREATE_INDEX defaults to false; a chain's -o indexes.
    for name in ["first_staged.vcf", "first_staged.vcf.gz"] {
        assert!(!names.contains(&format!("{name}.tbi")), "{names:?}");
        assert!(!names.contains(&format!("{name}.idx")), "{names:?}");
    }
    let first = text(&dir.join("first_chained.vcf"));
    assert!(first.contains("\tFORMAT\tX\n"), "{first}");
    let last = text(&dir.join("last_chained.vcf"));
    assert!(
        last.contains("\tINFO\tFORMAT\tZ\n") && last.contains("\tGT\t./.\n"),
        "{last}"
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_write_step_indexes_the_renamed_stream() {
    let dir = fresh_dir("index");
    let d = |name: &str| dir.join(name).display().to_string();
    let chained = d("w.vcf.gz");
    ok(&[
        "chain",
        U,
        "-q",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "+",
        "write",
        &chained,
        "--index",
    ]);
    let staged = d("s.vcf.gz");
    ok(&[
        "rename-sample-in-vcf",
        U,
        "-q",
        "-o",
        &staged,
        "--new-sample-name",
        "X",
        "--create-index",
    ]);
    assert_eq!(text(Path::new(&chained)), text(Path::new(&staged)));
    assert_eq!(
        fs::read(dir.join("w.vcf.gz.tbi")).expect("chain index"),
        fs::read(dir.join("s.vcf.gz.tbi")).expect("staged index")
    );
    let plain = d("p.vcf");
    ok(&[
        "chain",
        U,
        "-q",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "+",
        "write",
        &plain,
        "--index",
    ]);
    let staged = d("q.vcf");
    ok(&[
        "rename-sample-in-vcf",
        U,
        "-q",
        "-o",
        &staged,
        "--new-sample-name",
        "X",
        "--create-index",
    ]);
    assert_eq!(text(Path::new(&plain)), text(Path::new(&staged)));
    assert!(dir.join("p.vcf.idx").exists() && dir.join("q.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_checks_and_refusals_leave_no_file() {
    let dir = fresh_dir("refused");
    let d = |name: &str| dir.join(name).display().to_string();
    let out = d("o.vcf");
    // Three samples.
    let run = bammetrics(&[
        "rename-sample-in-vcf",
        CALLS_GZ,
        "-q",
        "-o",
        &out,
        "--new-sample-name",
        "X",
    ]);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("Input VCF must be single-sample."),
        "{}",
        stderr(&run)
    );
    let run = bammetrics(&[
        "chain",
        CALLS_GZ,
        "-q",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "-o",
        &out,
    ]);
    assert!(!run.status.success());
    assert!(stderr(&run).contains("single-sample"), "{}", stderr(&run));
    // A wrong old name, a line feed, a tab in a chain.
    let run = bammetrics(&[
        "rename-sample-in-vcf",
        U,
        "-q",
        "-o",
        &out,
        "--new-sample-name",
        "X",
        "--old-sample-name",
        "T",
    ]);
    assert_eq!(run.status.code(), Some(1));
    assert!(stderr(&run).contains("Contained: U"), "{}", stderr(&run));
    let run = bammetrics(&[
        "rename-sample-in-vcf",
        U,
        "-q",
        "-o",
        &out,
        "--new-sample-name",
        "a\nb",
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    let run = bammetrics(&[
        "chain",
        U,
        "-q",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "a\tb",
        "-o",
        &out,
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    // Write-step options and a BAM stream.
    let run = bammetrics(&[
        "chain",
        U,
        "-q",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "--create-index",
        "-o",
        &out,
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    let run = bammetrics(&[
        "chain",
        "tests/data/markdup.bam",
        "-q",
        "rename-sample-in-vcf",
        "--new-sample-name",
        "X",
        "-o",
        &d("pre"),
    ]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("reads VCF records"),
        "{}",
        stderr(&run)
    );
    assert!(listing(&dir).is_empty(), "{:?}", listing(&dir));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn an_output_that_is_the_input_is_refused_and_an_earlier_output_stays() {
    let dir = fresh_dir("same");
    let input = dir.join("in.vcf");
    fs::copy(root().join(U), &input).expect("copy");
    let before = fs::read(&input).expect("input");
    let name = input.display().to_string();
    let run = bammetrics(&[
        "rename-sample-in-vcf",
        &name,
        "-q",
        "-o",
        &name,
        "--new-sample-name",
        "X",
    ]);
    assert!(!run.status.success());
    assert_eq!(fs::read(&input).expect("kept"), before);
    let out = dir.join("o.vcf");
    fs::write(&out, "earlier\n").expect("earlier");
    let run = bammetrics(&[
        "rename-sample-in-vcf",
        &name,
        "-q",
        "-o",
        &out.display().to_string(),
        "--new-sample-name",
        "X",
        "--old-sample-name",
        "T",
    ]);
    assert!(!run.status.success());
    assert_eq!(fs::read_to_string(&out).expect("kept"), "earlier\n");
    assert_eq!(listing(&dir), ["in.vcf", "o.vcf"]);
    fs::remove_dir_all(dir).expect("clean");
}
