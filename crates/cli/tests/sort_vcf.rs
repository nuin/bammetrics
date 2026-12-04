//! Wave W18: `sort-vcf` on its own and as a transform of a variant stream.
//! Chained equals staged at the first, a middle and the last position
//! before `write`, for `.vcf` and `.vcf.gz`; the misuses of the step exit
//! 2 before the first read; the verb's failures leave no file.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SHUFFLED: &str = "tests/data/vcf_sort/shuffled.vcf";
const SHUFFLED_GZ: &str = "tests/data/vcf_sort/shuffled.vcf.gz";
const PART_A: &str = "tests/data/vcf_sort/part_a.vcf";
const PART_B: &str = "tests/data/vcf_sort/part_b.vcf";
const NO_CONTIGS: &str = "tests/data/vcf_sort/nocontigs.vcf";
const DICT: &str = "tests/data/vcf_sort/ref.dict";
const DBSNP: &str = "tests/data/vcf_writer/dbsnp.vcf";
const MD: &str = "tests/data/markdup.bam";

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
        "bammetrics-sort-vcf-cli-{}-{name}",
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

/// The (contig, position) of each record line, in file order.
fn places(text: &str) -> Vec<(String, u32)> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let mut fields = l.split('\t');
            let contig = fields.next().expect("contig").to_owned();
            (contig, fields.next().expect("pos").parse().expect("pos"))
        })
        .collect()
}

#[test]
fn the_verb_sorts_and_moves_the_sample_columns() {
    let dir = fresh_dir("verb");
    let out = dir.join("s.vcf.gz");
    ok(&[
        "sort-vcf",
        SHUFFLED,
        "-q",
        "-o",
        out.to_str().expect("path"),
    ]);
    assert_eq!(listing(&dir), ["s.vcf.gz", "s.vcf.gz.tbi"]);
    let sorted = text(&out);
    assert!(sorted.contains("FORMAT\tS1\tS2\tS3\n"), "{sorted}");
    let got = places(&sorted);
    assert_eq!(got.len(), 300);
    let rank = |c: &str| ["c1", "c2", "c3"].iter().position(|x| *x == c).expect("c");
    assert!(
        got.windows(2)
            .all(|w| (rank(&w[0].0), w[0].1) <= (rank(&w[1].0), w[1].1))
    );
    // Two inputs give the records of one, places tied across them in input
    // order; an input without contigs takes the dictionary file's.
    let two = dir.join("two.vcf");
    ok(&[
        "sort-vcf",
        PART_A,
        NO_CONTIGS,
        "--sequence-dictionary",
        DICT,
        "-q",
        "-o",
        two.to_str().expect("path"),
    ]);
    assert_eq!(places(&text(&two)), got);
    assert!(dir.join("two.vcf.idx").exists());
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn chained_equals_staged_at_every_position() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    for (source, suffix) in [(SHUFFLED, ".vcf"), (SHUFFLED_GZ, ".vcf.gz")] {
        // First: the transform, then the write.
        let (chained, staged) = (
            d(&format!("first_c{suffix}")),
            d(&format!("first_s{suffix}")),
        );
        ok(&["chain", source, "-q", "sort-vcf", "-o", &chained]);
        ok(&["sort-vcf", source, "-q", "-o", &staged]);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "first {suffix}"
        );
        // Middle: a transform on each side, the sort spilling every 50
        // records.
        let (chained, staged) = (d(&format!("mid_c{suffix}")), d(&format!("mid_s{suffix}")));
        let (sites, sorted) = (d(&format!("mid_a{suffix}")), d(&format!("mid_b{suffix}")));
        ok(&[
            "chain",
            source,
            "-q",
            "make-sites-only-vcf",
            "--sample",
            "S2",
            "--sample",
            "S3",
            "sort-vcf",
            "--max-records-in-ram",
            "50",
            "make-sites-only-vcf",
            "--sample",
            "S3",
            "-o",
            &chained,
        ]);
        for args in [
            vec![
                "make-sites-only-vcf",
                source,
                "-q",
                "--sample",
                "S2",
                "--sample",
                "S3",
                "--create-index",
                "false",
                "-o",
                &sites,
            ],
            vec![
                "sort-vcf",
                &sites,
                "-q",
                "--max-records-in-ram",
                "50",
                "-o",
                &sorted,
            ],
            vec![
                "make-sites-only-vcf",
                &sorted,
                "-q",
                "--sample",
                "S3",
                "-o",
                &staged,
            ],
        ] {
            ok(&args);
        }
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "middle {suffix}"
        );
        // Last: after a transform, before the write.
        let (chained, staged) = (d(&format!("last_c{suffix}")), d(&format!("last_s{suffix}")));
        let sites = d(&format!("last_a{suffix}"));
        ok(&[
            "chain",
            source,
            "-q",
            "make-sites-only-vcf",
            "sort-vcf",
            "-o",
            &chained,
        ]);
        ok(&[
            "make-sites-only-vcf",
            source,
            "-q",
            "--create-index",
            "false",
            "-o",
            &sites,
        ]);
        ok(&["sort-vcf", &sites, "-q", "-o", &staged]);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "last {suffix}"
        );
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_tap_after_the_sort_reads_the_sorted_stream() {
    let dir = fresh_dir("tap");
    let prefix = dir.join("r");
    let out = dir.join("r.vcf.gz");
    ok(&[
        "chain",
        SHUFFLED,
        "-q",
        "-o",
        prefix.to_str().expect("path"),
        "+",
        "sort-vcf",
        "+",
        "variant-calling",
        "--dbsnp",
        DBSNP,
        "+",
        "write",
        out.to_str().expect("path"),
        "--index",
    ]);
    let names = listing(&dir);
    assert!(
        names.contains(&"r.vcf.gz.tbi".to_owned())
            && names
                .iter()
                .any(|n| n.ends_with(".variant_calling_detail_metrics")),
        "{names:?}"
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn each_misuse_exits_before_the_first_read() {
    let dir = fresh_dir("misuse");
    let out = dir.join("r.vcf.gz");
    let o = out.to_str().expect("path");
    for (args, says) in [
        (
            vec!["chain", SHUFFLED, "-o", o, "+", "sort-vcf", PART_B],
            "a step takes no input",
        ),
        (
            vec![
                "chain",
                SHUFFLED,
                "sort-vcf",
                "--create-index",
                "true",
                "-o",
                o,
            ],
            "CREATE_INDEX belongs to the VCF a write step writes",
        ),
        (
            vec![
                "chain",
                SHUFFLED,
                "sort-vcf",
                "--max-records-in-ram",
                "0",
                "-o",
                o,
            ],
            "MAX_RECORDS_IN_RAM=0",
        ),
        (
            vec!["chain", MD, "-o", "OUT/r", "+", "sort-vcf"],
            "SortVcf reads VCF records",
        ),
    ] {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(2), "{args:?}: {}", stderr(&run));
        assert!(stderr(&run).contains(says), "{args:?}: {}", stderr(&run));
    }
    // The verb: an input without contigs and no dictionary exits 1 and
    // leaves nothing; an output that is an input exits 2.
    let run = bammetrics(&["sort-vcf", NO_CONTIGS, "-o", o]);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert!(stderr(&run).contains("Sequence dictionary was missing or empty"));
    let copy = dir.join("copy.vcf");
    fs::copy(root().join(SHUFFLED), &copy).expect("copy");
    let c = copy.to_str().expect("path");
    let run = bammetrics(&["sort-vcf", c, "-o", c]);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert_eq!(listing(&dir), ["copy.vcf"]);
    fs::remove_dir_all(dir).expect("clean");
}

/// The chain's `--tmp-dir` holds the runs of `sort-vcf`: a directory the
/// sort cannot write fails the step, a writable one is left empty, and
/// the plan counts the runs under it.
#[cfg(unix)]
#[test]
fn the_sort_spills_under_the_chain_tmp_dir() {
    use std::os::unix::fs::PermissionsExt;
    let dir = fresh_dir("tmp-dir");
    let locked = dir.join("locked");
    let open = dir.join("open");
    fs::create_dir(&locked).expect("locked");
    fs::create_dir(&open).expect("open");
    fs::set_permissions(&locked, fs::Permissions::from_mode(0o500)).expect("mode");
    let run = |tmp: &Path, out: &str| {
        let out = dir.join(out);
        bammetrics(&[
            "chain",
            SHUFFLED,
            "-q",
            "--tmp-dir",
            tmp.to_str().expect("path"),
            "sort-vcf",
            "--max-records-in-ram",
            "1",
            "-o",
            out.to_str().expect("path"),
        ])
    };
    let failed = run(&locked, "locked.vcf.gz");
    assert_eq!(failed.status.code(), Some(1), "{}", stderr(&failed));
    assert!(
        stderr(&failed).contains(&format!("{}/bammetrics-sort-vcf.", locked.display())),
        "{}",
        stderr(&failed)
    );
    assert!(!dir.join("locked.vcf.gz").exists());
    let done = run(&open, "open.vcf.gz");
    assert!(done.status.success(), "{}", stderr(&done));
    assert!(listing(&open).is_empty(), "{:?}", listing(&open));
    let plan = bammetrics(&[
        "chain",
        SHUFFLED,
        "--dry-run",
        "--tmp-dir",
        open.to_str().expect("path"),
        "sort-vcf",
        "--max-records-in-ram",
        "1",
        "-o",
        dir.join("plan.vcf.gz").to_str().expect("path"),
    ]);
    let text = String::from_utf8_lossy(&plan.stdout);
    assert!(
        text.contains("barrier    step 1 sort-vcf: holds its records; spills about"),
        "{text}"
    );
    assert!(
        text.contains(&format!("temp disk  about 10.9 KiB in {}", open.display())),
        "{text}"
    );
    fs::set_permissions(&locked, fs::Permissions::from_mode(0o700)).expect("mode");
    fs::remove_dir_all(dir).expect("clean");
}
