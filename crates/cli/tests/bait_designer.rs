//! `BaitDesigner` and `bait-designer` without an output directory: each
//! face writes into `DESIGN_NAME` under the current directory and prints
//! `OUTPUT_DIRECTORY=DESIGN_NAME` in the parameters file, as Picard 3.5.0
//! does. A failed run leaves no directory. The golden suite covers every
//! other form; none of its cases can use the current directory.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn fresh_dir(name: &str) -> PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-bait-designer-{}-{name}-{nanos}",
        std::process::id()
    ));
    fs::create_dir(&dir).expect("fresh directory");
    dir
}

fn run_in(cwd: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(cwd)
        .output()
        .expect("run bammetrics")
}

fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("a directory")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

const FILES: [&str; 6] = [
    "d.baits.interval_list",
    "d.design.fasta",
    "d.design_parameters.txt",
    "d.pool0.design.fasta",
    "d.pool0.design.txt",
    "d.targets.interval_list",
];

#[test]
fn without_an_output_directory_both_faces_write_design_name_here() {
    let data = root().join("tests/data/bait_designer");
    let targets = data.join("targets.interval_list");
    let reference = data.join("ref.fa");
    let picard = fresh_dir("picard");
    let run = run_in(
        &picard,
        &[
            "BaitDesigner",
            &format!("T={}", targets.display()),
            &format!("R={}", reference.display()),
            "DESIGN_NAME=d",
            "POOL_SIZE=40",
        ],
    );
    assert_eq!(run.status.code(), Some(0), "{run:?}");
    assert_eq!(listing(&picard), vec!["d"]);
    assert_eq!(listing(&picard.join("d")), FILES);
    let parameters =
        fs::read_to_string(picard.join("d/d.design_parameters.txt")).expect("parameters");
    assert!(
        parameters.contains("\nOUTPUT_DIRECTORY=d\n"),
        "{parameters}"
    );
    let verb = fresh_dir("verb");
    let run = run_in(
        &verb,
        &[
            "bait-designer",
            &targets.to_string_lossy(),
            "-R",
            &reference.to_string_lossy(),
            "--design-name",
            "d",
            "--pool-size",
            "40",
        ],
    );
    assert_eq!(run.status.code(), Some(0), "{run:?}");
    assert_eq!(listing(&verb), vec!["d"]);
    for name in FILES {
        assert_eq!(
            fs::read(picard.join("d").join(name)).expect("Picard face"),
            fs::read(verb.join("d").join(name)).expect("verb"),
            "{name}"
        );
    }
    let _ = fs::remove_dir_all(&picard);
    let _ = fs::remove_dir_all(&verb);
}

#[test]
fn a_failed_run_leaves_no_directory() {
    let data = root().join("tests/data/bait_designer");
    let cwd = fresh_dir("failed");
    for (list, code) in [("reversed.interval_list", 1), ("empty.interval_list", 1)] {
        let run = run_in(
            &cwd,
            &[
                "BaitDesigner",
                &format!("T={}", data.join(list).display()),
                &format!("R={}", data.join("ref.fa").display()),
                "DESIGN_NAME=d",
            ],
        );
        assert_eq!(run.status.code(), Some(code), "{list}: {run:?}");
        assert!(listing(&cwd).is_empty(), "{list}: {:?}", listing(&cwd));
    }
    // DESIGN_NAME with a slash and no O: the directory rel/sub is made and
    // the first file, rel/sub/rel/sub.targets.interval_list, cannot be
    // opened, as in Picard; the made directories go.
    let run = run_in(
        &cwd,
        &[
            "BaitDesigner",
            &format!("T={}", data.join("targets.interval_list").display()),
            &format!("R={}", data.join("ref.fa").display()),
            "DESIGN_NAME=rel/sub",
        ],
    );
    assert_eq!(run.status.code(), Some(1), "{run:?}");
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(
        stderr.contains("htsjdk.samtools.SAMException: Error opening file for writing: file:///"),
        "{stderr}"
    );
    assert!(
        stderr.contains("/rel/sub/rel/sub.targets.interval_list"),
        "{stderr}"
    );
    assert!(listing(&cwd).is_empty(), "{:?}", listing(&cwd));
    let _ = fs::remove_dir_all(&cwd);
}
