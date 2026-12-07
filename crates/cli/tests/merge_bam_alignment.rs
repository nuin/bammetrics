//! `merge-bam-alignment` (wave W23): the verb writes the bytes the Picard
//! face writes under every spelling of an option, the tool is refused as a
//! chain step, a failed run leaves no file, and CRAM output reads back with
//! the records of the BAM.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const DATA: &str = "tests/data/merge_alignment";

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

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(|a| (*a).to_owned()).collect()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn data(name: &str) -> String {
    format!("{DATA}/{name}")
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-mba-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

/// The Picard face's SAM text for `extra`.
fn picard_face(dir: &Path, extra: &[&str]) -> Vec<u8> {
    let out = dir.join("picard.sam");
    let mut args = strings(&[
        "MergeBamAlignment",
        &format!("UNMAPPED_BAM={}", data("ubam.bam")),
        &format!("ALIGNED_BAM={}", data("aligned.bam")),
        &format!("R={}", data("ref.fa")),
        &format!("O={}", path(&out)),
    ]);
    args.extend(strings(extra));
    run(&args);
    fs::read(&out).expect("picard face output")
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("verb");
    for (picard, verbs) in [
        (vec![], vec![vec![]]),
        (
            vec!["SORT_ORDER=queryname"],
            vec![
                vec!["--sort-order", "queryname"],
                vec!["--SORT_ORDER", "queryname"],
                vec!["SO=queryname"],
            ],
        ),
        (
            vec!["CLIP_ADAPTERS=false"],
            vec![
                vec!["--clip-adapters", "false"],
                vec!["CLIP_ADAPTERS=false"],
            ],
        ),
        (
            vec!["HARD_CLIP_OVERLAPPING_READS=true"],
            vec![
                vec!["--hard-clip-overlapping-reads"],
                vec!["--hard-clip-overlapping-reads", "true"],
            ],
        ),
    ] {
        let expected = picard_face(&dir, &picard);
        for form in verbs {
            let out = dir.join("verb.sam");
            let mut args = strings(&[
                "merge-bam-alignment",
                "--unmapped-bam",
                &data("ubam.bam"),
                "--aligned-bam",
                &data("aligned.bam"),
                "-R",
                &data("ref.fa"),
                "-o",
                &path(&out),
            ]);
            args.extend(strings(&form));
            run(&args);
            assert_eq!(
                fs::read(&out).expect("verb output"),
                expected,
                "{picard:?} as {form:?}"
            );
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn refused_as_chain_step() {
    let dir = fresh_dir("chain");
    let output = bammetrics(&strings(&[
        "chain",
        &data("ubam.bam"),
        "-o",
        &path(&dir.join("c")),
        "+",
        "merge-bam-alignment",
        "--aligned-bam",
        &data("aligned.bam"),
    ]));
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("reads an unmapped BAM and aligned BAMs together"),
        "{stderr}"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    for (ubam, aligned, extra) in [
        ("ubam_mapped.sam", "aligned.bam", vec![]),
        ("ubam.bam", "dict_mismatch.sam", vec![]),
        (
            "ubam_xb.sam",
            "overlap.sam",
            vec!["HARD_CLIP_OVERLAPPING_READS=true", "SORT_ORDER=queryname"],
        ),
        (
            "ubam.bam",
            "trimmed.sam",
            vec!["READ1_TRIM=50", "READ2_TRIM=50"],
        ),
        (
            "ubam.bam",
            "trimmed.sam",
            vec!["READ1_TRIM=50", "SORT_ORDER=queryname"],
        ),
    ] {
        let out = dir.join("out.bam");
        let mut args = strings(&[
            "MergeBamAlignment",
            &format!("UNMAPPED_BAM={}", data(ubam)),
            &format!("ALIGNED_BAM={}", data(aligned)),
            &format!("R={}", data("ref.fa")),
            &format!("O={}", path(&out)),
        ]);
        args.extend(strings(&extra));
        let output = bammetrics(&args);
        assert_eq!(output.status.code(), Some(1), "{ubam} {aligned} {extra:?}");
        assert!(!out.exists(), "{ubam} {aligned} {extra:?} left a file");
        let left: Vec<_> = fs::read_dir(&dir).expect("list").collect();
        assert!(left.is_empty(), "{ubam} {aligned} {extra:?}: {left:?}");
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cram_output_reads_back() {
    let dir = fresh_dir("cram");
    let mut lines = Vec::new();
    for name in ["out.sam", "out.cram"] {
        let out = dir.join(name);
        run(&strings(&[
            "merge-bam-alignment",
            "--unmapped-bam",
            &data("ubam.bam"),
            "--aligned-bam",
            &data("aligned.bam"),
            "-R",
            &data("ref.fa"),
            "-o",
            &path(&out),
        ]));
        let text = run(&strings(&[
            "view-sam",
            &path(&out),
            "-R",
            &data("ref.fa"),
            "--records-only",
        ]))
        .stdout;
        let mut records: Vec<String> = String::from_utf8_lossy(&text)
            .lines()
            .map(|line| {
                let mut fields: Vec<&str> = line.split('\t').collect();
                let tags = fields.split_off(11.min(fields.len()));
                let mut tags: Vec<&str> = tags.into_iter().collect();
                tags.sort_unstable();
                fields.extend(tags);
                fields.join("\t")
            })
            .collect();
        records.retain(|line| !line.is_empty());
        lines.push(records);
    }
    assert_eq!(lines[0].len(), 36);
    assert_eq!(lines[0], lines[1]);
    let _ = fs::remove_dir_all(&dir);
}
