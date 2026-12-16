//! Wave W19: `liftover-vcf` on its own and as a transform of a variant
//! stream. Chained equals staged at the first, a middle and the last
//! position before `write`, for `.vcf` and `.vcf.gz`, the reject file
//! included; the misuses of the step exit 2 before the first read; a failed
//! run leaves no file.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const CALLS: &str = "tests/data/liftover/calls.vcf";
const CALLS_GZ: &str = "tests/data/liftover/calls.vcf.gz";
const MISSING: &str = "tests/data/liftover/missing.vcf";
const CHAIN: &str = "tests/data/liftover/chain.txt";
const CHAIN_MISSING: &str = "tests/data/liftover/chain_missing.txt";
const TARGET: &str = "tests/data/liftover/tgt.fa";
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
        "bammetrics-liftover-vcf-cli-{}-{name}",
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

/// The step's own options: the chain, the target and a reject file.
fn lift(reject: &str) -> Vec<&str> {
    vec![
        "liftover-vcf",
        "--chain",
        CHAIN,
        "--reference-sequence",
        TARGET,
        "--reject",
        reject,
    ]
}

#[test]
fn the_verb_lifts_and_rejects() {
    let dir = fresh_dir("verb");
    let out = dir.join("l.vcf.gz");
    let reject = dir.join("r.vcf");
    ok(&[
        "liftover-vcf",
        CALLS,
        "--chain",
        CHAIN,
        "-R",
        TARGET,
        "--reject",
        reject.to_str().expect("path"),
        "-q",
        "-o",
        out.to_str().expect("path"),
    ]);
    assert_eq!(listing(&dir), ["l.vcf.gz", "l.vcf.gz.tbi", "r.vcf"]);
    let lifted = text(&out);
    assert!(
        lifted.contains("##contig=<ID=t1,length=5000,assembly=tgt>\n"),
        "{lifted}"
    );
    assert!(
        lifted.contains("\nt2\t697\tminus_del_run5\tAG\tA\t"),
        "{lifted}"
    );
    let rejected = text(&reject);
    assert!(
        rejected.contains("\ts2\t550\ttwo_chains\t")
            || rejected.contains("\ns2\t550\ttwo_chains\tA\tG\t50\tNoTarget\t")
    );
    fs::remove_dir_all(dir).expect("clean");
}

/// The verb's spellings and the Picard face's write the same files.
#[test]
fn the_verb_and_the_picard_face_write_the_same_files() {
    let dir = fresh_dir("faces");
    let d = |name: &str| dir.join(name).display().to_string();
    ok(&[
        "LiftoverVcf",
        &format!("I={CALLS_GZ}"),
        &format!("O={}", d("p.vcf")),
        &format!("REJECT={}", d("p_rej.vcf")),
        &format!("C={CHAIN}"),
        &format!("R={TARGET}"),
        "WRITE_ORIGINAL_POSITION=true",
        "RECOVER_SWAPPED_REF_ALT=true",
        "TAGS_TO_REVERSE=AF2",
        "LIFTOVER_MIN_MATCH=0.5",
        "VERBOSITY=ERROR",
    ]);
    ok(&[
        "liftover-vcf",
        "-i",
        CALLS_GZ,
        "-C",
        CHAIN,
        "--reference",
        TARGET,
        "--reject",
        &d("v_rej.vcf"),
        "--write-original-position",
        "--recover-swapped-ref-alt=true",
        "--TAGS_TO_REVERSE",
        "AF2",
        "LIFTOVER_MIN_MATCH=0.5",
        "-q",
        "-o",
        &d("v.vcf"),
    ]);
    assert_eq!(text(Path::new(&d("p.vcf"))), text(Path::new(&d("v.vcf"))));
    assert_eq!(
        text(Path::new(&d("p_rej.vcf"))),
        text(Path::new(&d("v_rej.vcf")))
    );
    assert_eq!(
        fs::read(d("p.vcf.idx")).map(|b| b.len()).ok(),
        fs::read(d("v.vcf.idx")).map(|b| b.len()).ok()
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn chained_equals_staged_at_every_position() {
    let dir = fresh_dir("positions");
    let d = |name: &str| dir.join(name).display().to_string();
    for (source, suffix) in [(CALLS, ".vcf"), (CALLS_GZ, ".vcf.gz")] {
        // First: the lift, then the write.
        let (chained, staged) = (
            d(&format!("first_c{suffix}")),
            d(&format!("first_s{suffix}")),
        );
        let (chained_rej, staged_rej) = (d("first_cr.vcf"), d("first_sr.vcf"));
        let mut args = vec!["chain", source, "-q", "-o", &chained, "+"];
        args.extend(lift(&chained_rej));
        ok(&args);
        let mut args = lift(&staged_rej);
        args.extend([source, "-q", "-o", &staged]);
        ok(&args);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "first {suffix}"
        );
        assert_eq!(
            text(Path::new(&chained_rej)),
            text(Path::new(&staged_rej)),
            "first {suffix}"
        );

        // Middle: sites only, the lift, then a sort by the target.
        let (chained, staged) = (d(&format!("mid_c{suffix}")), d(&format!("mid_s{suffix}")));
        let (chained_rej, staged_rej) = (d("mid_cr.vcf"), d("mid_sr.vcf"));
        let mut args = vec![
            "chain",
            source,
            "-q",
            "-o",
            &chained,
            "+",
            "make-sites-only-vcf",
            "+",
        ];
        args.extend(lift(&chained_rej));
        args.extend(["+", "sort-vcf"]);
        ok(&args);
        let (sites, lifted) = (d("mid_sites.vcf"), d("mid_lifted.vcf"));
        ok(&["make-sites-only-vcf", source, "-q", "-o", &sites]);
        let mut args = lift(&staged_rej);
        args.extend([sites.as_str(), "-q", "-o", &lifted]);
        ok(&args);
        ok(&["sort-vcf", &lifted, "-q", "-o", &staged]);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "middle {suffix}"
        );
        assert_eq!(
            text(Path::new(&chained_rej)),
            text(Path::new(&staged_rej)),
            "middle {suffix}"
        );

        // Last: sites only, then the lift with DISABLE_SORT, then the write.
        let (chained, staged) = (d(&format!("last_c{suffix}")), d(&format!("last_s{suffix}")));
        let (chained_rej, staged_rej) = (d("last_cr.vcf"), d("last_sr.vcf"));
        // A stream out of order takes no index: write names the file.
        let mut args = vec!["chain", source, "-q", "+", "make-sites-only-vcf", "+"];
        args.extend(lift(&chained_rej));
        args.extend(["--disable-sort", "+", "write", &chained]);
        ok(&args);
        let sites = d("last_sites.vcf");
        ok(&["make-sites-only-vcf", source, "-q", "-o", &sites]);
        let mut args = lift(&staged_rej);
        args.extend([sites.as_str(), "--disable-sort", "-q", "-o", &staged]);
        ok(&args);
        assert_eq!(
            text(Path::new(&chained)),
            text(Path::new(&staged)),
            "last {suffix}"
        );
        assert_eq!(
            text(Path::new(&chained_rej)),
            text(Path::new(&staged_rej)),
            "last {suffix}"
        );
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn misuses_of_the_step_exit_2_before_the_first_read() {
    let dir = fresh_dir("misuse");
    let o = dir.join("r.vcf.gz").display().to_string();
    let reject = dir.join("rej.vcf").display().to_string();
    for (args, says) in [
        // The chain's -R is never the target.
        (
            vec![
                "chain",
                CALLS,
                "liftover-vcf",
                "--chain",
                CHAIN,
                "--reject",
                &reject,
                "-R",
                TARGET,
                "-o",
                &o,
            ],
            "the target reference is the step's own --reference-sequence",
        ),
        (
            vec![
                "chain",
                CALLS,
                "-o",
                &o,
                "+",
                "liftover-vcf",
                "--chain",
                CHAIN,
                "--reference-sequence",
                TARGET,
                "--reject",
                &reject,
                "--output",
                "x.vcf",
            ],
            "names a VCF, and a transform writes none",
        ),
        (
            vec![
                "chain",
                CALLS,
                "-o",
                &o,
                "+",
                "liftover-vcf",
                "--chain",
                CHAIN,
                "--reference-sequence",
                TARGET,
                "--reject",
                &reject,
                "--disable-sort",
                "--create-index",
            ],
            "CREATE_INDEX belongs to the VCF a write step writes",
        ),
        (
            vec![
                "chain",
                MD,
                "-o",
                "OUT/r",
                "+",
                "liftover-vcf",
                "--chain",
                CHAIN,
                "--reference-sequence",
                TARGET,
                "--reject",
                &reject,
            ],
            "LiftoverVcf reads VCF records",
        ),
    ] {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(2), "{args:?}: {}", stderr(&run));
        assert!(stderr(&run).contains(says), "{args:?}: {}", stderr(&run));
    }
    assert!(listing(&dir).is_empty(), "{:?}", listing(&dir));
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn a_failed_run_leaves_no_file_and_keeps_an_earlier_output() {
    let dir = fresh_dir("failed");
    let out = dir.join("l.vcf");
    let reject = dir.join("r.vcf");
    fs::write(&out, "earlier").expect("writes");
    let run = bammetrics(&[
        "LiftoverVcf",
        &format!("I={MISSING}"),
        &format!("O={}", out.display()),
        &format!("REJECT={}", reject.display()),
        &format!("C={CHAIN_MISSING}"),
        &format!("R={TARGET}"),
    ]);
    assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("Encountered a contig, t9 that is not part of the target reference.")
    );
    assert_eq!(fs::read_to_string(&out).expect("reads"), "earlier");
    assert_eq!(listing(&dir), ["l.vcf"]);
    // An output that is an input is refused and kept.
    let copy = dir.join("in.vcf");
    fs::copy(root().join(CALLS), &copy).expect("copies");
    let run = bammetrics(&[
        "LiftoverVcf",
        &format!("I={}", copy.display()),
        &format!("O={}", copy.display()),
        &format!("REJECT={}", reject.display()),
        &format!("C={CHAIN}"),
        &format!("R={TARGET}"),
    ]);
    assert!(stderr(&run).contains("is an input"), "{}", stderr(&run));
    assert_eq!(
        fs::read(&copy).expect("reads"),
        fs::read(root().join(CALLS)).expect("reads")
    );
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn an_index_on_a_stream_left_unsorted_is_refused_before_the_read() {
    let dir = fresh_dir("unsorted-index");
    let reject = dir.join("rej.vcf").display().to_string();
    let result = dir.join("r.vcf.gz").display().to_string();
    let lift = [
        "liftover-vcf",
        "--chain",
        CHAIN,
        "--reference-sequence",
        TARGET,
        "--reject",
        reject.as_str(),
        "--disable-sort",
    ];
    let mut implicit = vec!["chain", CALLS, "-o", result.as_str(), "+"];
    implicit.extend(lift);
    let mut explicit = vec!["chain", CALLS, "+"];
    explicit.extend(lift);
    explicit.extend(["+", "write", result.as_str(), "--index"]);
    for args in [implicit.clone(), explicit] {
        for dry in [false, true] {
            let mut args = args.clone();
            if dry {
                args.insert(2, "--dry-run");
            }
            let run = bammetrics(&args);
            assert_eq!(run.status.code(), Some(2), "{args:?}: {}", stderr(&run));
            assert!(
                stderr(&run).contains("liftover-vcf --disable-sort leaves the records unsorted"),
                "{args:?}: {}",
                stderr(&run)
            );
        }
    }
    assert!(listing(&dir).is_empty(), "{:?}", listing(&dir));
    // sort-vcf after the lift sorts the stream again, and a write with no
    // index takes the records as lifted.
    let mut sorted = implicit.clone();
    sorted.extend(["+", "sort-vcf"]);
    let mut plain = vec!["chain", CALLS, "+"];
    plain.extend(lift);
    plain.extend(["+", "write", result.as_str()]);
    for args in [sorted, plain] {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(0), "{args:?}: {}", stderr(&run));
        for name in listing(&dir) {
            fs::remove_file(dir.join(name)).expect("clean");
        }
    }
    fs::remove_dir_all(dir).expect("clean");
}

#[test]
fn the_manifest_names_the_reject_file_as_a_reject_and_a_resume_keeps_it() {
    let dir = fresh_dir("manifest-reject");
    let reject = dir.join("rej.vcf").display().to_string();
    let result = dir.join("r.vcf.gz").display().to_string();
    let mut args = vec!["chain", CALLS, "-q", "-o", result.as_str(), "--resume", "+"];
    args.extend(lift(reject.as_str()));
    ok(&args);
    let manifest = fs::read_to_string(dir.join("r.manifest.json")).expect("manifest");
    let at = manifest
        .find(&format!("\"path\": \"{reject}\""))
        .expect("reject listed as an output");
    let record = &manifest[at..manifest[at..]
        .find('}')
        .map_or(manifest.len(), |end| at + end)];
    assert!(record.contains("\"kind\": \"reject\""), "{record}");
    let first = fs::read(&reject).expect("reject");
    let rerun = bammetrics(&args);
    assert!(rerun.status.success(), "{}", stderr(&rerun));
    assert_eq!(fs::read(&reject).expect("reject kept"), first);
    fs::remove_dir_all(dir).expect("clean");
}
