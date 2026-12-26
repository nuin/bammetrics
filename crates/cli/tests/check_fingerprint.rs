//! Wave W26: `check-fingerprint` against the Picard face of
//! `CheckFingerprint`, and the tool as a chain tap. The verb, the face and
//! the tap write the same rows; the exit codes of Picard (1 with no file
//! when the expected sample is missing, 2 after both files when every LOD
//! is 0) reach the command and the chain; a failed run leaves no file.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const P0: &str = "tests/data/fingerprint/p0.bam";
const P1: &str = "tests/data/fingerprint/p1.bam";
const P0_CRAM: &str = "tests/data/fingerprint/p0.cram";
const RG20: &str = "tests/data/fingerprint/rg20.bam";
const TWIN: &str = "tests/data/fingerprint/rg_twin.bam";
const PEOPLE: &str = "tests/data/fingerprint/people.vcf";
const MAP: &str = "tests/data/fingerprint/map.haplotype_map.txt";
const REF: &str = "tests/data/ref_100k.fa";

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
        "bammetrics-check-fingerprint-cli-{}-{name}",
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

/// A metrics file without its `#` header lines.
fn body(path: &Path) -> String {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| format!("{line}\n"))
        .collect()
}

/// The data rows of a metrics file.
fn rows(path: &Path) -> Vec<String> {
    body(path)
        .lines()
        .skip_while(|line| !line.starts_with("READ_GROUP"))
        .skip(1)
        .filter(|line| !line.is_empty())
        .map(str::to_owned)
        .collect()
}

fn summary(prefix: &Path) -> PathBuf {
    PathBuf::from(format!(
        "{}.fingerprinting_summary_metrics",
        prefix.display()
    ))
}

fn detail(prefix: &Path) -> PathBuf {
    PathBuf::from(format!(
        "{}.fingerprinting_detail_metrics",
        prefix.display()
    ))
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

/// The Picard face on `input` with `G` and `H`, `O=prefix` and `extra`.
fn face(input: &str, prefix: &Path, extra: &[&str]) -> Output {
    let output = format!("O={}", prefix.display());
    let mut args = vec![
        "CheckFingerprint",
        "I=",
        "G=tests/data/fingerprint/people.vcf",
        "H=tests/data/fingerprint/map.haplotype_map.txt",
        output.as_str(),
    ];
    let input = format!("I={input}");
    args[1] = &input;
    args.extend_from_slice(extra);
    bammetrics(&args)
}

fn assert_same_files(a: &Path, b: &Path) {
    assert_eq!(body(&summary(a)), body(&summary(b)));
    assert_eq!(body(&detail(a)), body(&detail(b)));
}

#[test]
fn verb_equals_picard_face() {
    let dir = fresh_dir("faces");
    let picard = dir.join("picard");
    let out = face(P0, &picard, &[]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert!(stderr(&out).is_empty(), "{}", stderr(&out));
    let verb = dir.join("verb");
    let out = bammetrics(&[
        "check-fingerprint",
        P0,
        "--genotypes",
        PEOPLE,
        "-H",
        MAP,
        "-o",
        &path(&verb),
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert_same_files(&picard, &verb);
    assert_eq!(rows(&summary(&picard)).len(), 2);
    assert_eq!(rows(&detail(&picard)).len(), 24);
}

#[test]
fn summary_and_detail_outputs() {
    let dir = fresh_dir("s-and-d");
    let prefix = dir.join("p");
    assert_eq!(face(P0, &prefix, &[]).status.code(), Some(0));
    let s = dir.join("s.txt");
    let d = dir.join("d.txt");
    let out = bammetrics(&[
        "CheckFingerprint",
        &format!("I={P0}"),
        &format!("G={PEOPLE}"),
        &format!("H={MAP}"),
        &format!("S={}", s.display()),
        &format!("D={}", d.display()),
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert_eq!(body(&s), body(&summary(&prefix)));
    assert_eq!(body(&d), body(&detail(&prefix)));
    // The verb with both files named needs no -o and writes no other file.
    let verb_dir = fresh_dir("s-and-d-verb");
    let vs = verb_dir.join("s.txt");
    let vd = verb_dir.join("d.txt");
    let out = bammetrics(&[
        "check-fingerprint",
        P0,
        "--genotypes",
        PEOPLE,
        "-H",
        MAP,
        "--summary-output",
        &path(&vs),
        "--detail-output",
        &path(&vd),
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert!(stderr(&out).is_empty(), "{}", stderr(&out));
    assert_eq!(files(&verb_dir), ["d.txt", "s.txt"]);
    assert_eq!(body(&vs), body(&s));
}

fn chain(source: &str, prefix: &Path, steps: &[&str]) -> Output {
    let mut args = vec!["chain", source, "-o"];
    let prefix = path(prefix);
    args.push(&prefix);
    args.extend_from_slice(steps);
    bammetrics(&args)
}

const TAP: &[&str] = &[
    "+",
    "check-fingerprint",
    "--genotypes",
    PEOPLE,
    "--haplotype-map",
    MAP,
];

#[test]
fn tap_equals_stand_alone() {
    let dir = fresh_dir("tap");
    let alone = dir.join("alone");
    assert_eq!(face(P0, &alone, &[]).status.code(), Some(0));
    let chained = dir.join("c");
    let out = chain(P0, &chained, TAP);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert_same_files(&alone, &chained);
}

#[test]
fn tap_with_insert_size() {
    let dir = fresh_dir("tap-insert");
    let alone = dir.join("alone");
    assert_eq!(face(P0, &alone, &[]).status.code(), Some(0));
    let chained = dir.join("c");
    let mut steps = TAP.to_vec();
    steps.extend_from_slice(&["+", "insert-size"]);
    let out = chain(P0, &chained, &steps);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert_same_files(&alone, &chained);
    assert!(dir.join("c.insert_size_metrics").exists());
}

#[test]
fn tap_refuses_queryname_stream() {
    let dir = fresh_dir("tap-queryname");
    let mut steps = vec!["+", "sort-sam", "--sort-order", "queryname"];
    steps.extend_from_slice(TAP);
    let out = chain(P0, &dir.join("c"), &steps);
    assert_eq!(out.status.code(), Some(1));
    assert!(
        stderr(&out).contains(
            "step 2 (check-fingerprint): failed alone: SamLocusIterator cannot operate on a \
             SAM file that is not coordinate sorted."
        ),
        "{}",
        stderr(&out)
    );
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
}

#[test]
fn refused_on_vcf_stream() {
    let dir = fresh_dir("vcf-stream");
    let out = chain(PEOPLE, &dir.join("c"), TAP);
    assert_eq!(out.status.code(), Some(2));
    assert!(
        stderr(&out).contains(
            "step 1 (check-fingerprint): CheckFingerprint reads a BAM stream; on a VCF it \
             queries an index: it cannot be a step of this chain"
        ),
        "{}",
        stderr(&out)
    );
}

#[test]
fn not_found_exit_1_no_file() {
    let dir = fresh_dir("not-found");
    let out = face(P0, &dir.join("p"), &["EXPECTED_SAMPLE_ALIAS=S9"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(stderr(&out).is_empty(), "{}", stderr(&out));
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
}

#[test]
fn not_found_custom_code() {
    let dir = fresh_dir("not-found-7");
    let out = face(
        P0,
        &dir.join("p"),
        &[
            "SAMPLE_ALIAS=S9",
            "EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND=7",
        ],
    );
    assert_eq!(out.status.code(), Some(7));
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
}

#[test]
fn no_valid_checks_exit_2_with_files() {
    let dir = fresh_dir("no-valid");
    let prefix = dir.join("p");
    // P1's reads against P0: the empty fingerprint of P1 in GENOTYPES has
    // LOD 0 and comes first, so every row is 0.
    let out = face(P1, &prefix, &["EXPECTED_SAMPLE_ALIAS=P0"]);
    assert_eq!(out.status.code(), Some(2), "{}", stderr(&out));
    assert!(stderr(&out).is_empty(), "{}", stderr(&out));
    assert_eq!(
        rows(&summary(&prefix)),
        ["FC2.1\tP0\t0\t0\t0\t0\t0\t0\t0\t0\t0"]
    );
    assert!(rows(&detail(&prefix)).is_empty());
    let verb = bammetrics(&[
        "check-fingerprint",
        P1,
        "-G",
        PEOPLE,
        "-H",
        MAP,
        "--expected-sample-alias",
        "P0",
        "--exit-code-when-no-valid-checks",
        "9",
        "-o",
        &path(&dir.join("v")),
    ]);
    assert_eq!(verb.status.code(), Some(9), "{}", stderr(&verb));
}

#[test]
fn chain_exit_carries_status() {
    let dir = fresh_dir("chain-status");
    let mut steps = TAP.to_vec();
    steps.extend_from_slice(&["--expected-sample-alias", "P0", "+", "insert-size"]);
    let out = chain(P1, &dir.join("c"), &steps);
    assert_eq!(out.status.code(), Some(2), "{}", stderr(&out));
    assert!(
        stderr(&out).contains("step 1 (check-fingerprint): exit 2"),
        "{}",
        stderr(&out)
    );
    assert!(summary(&dir.join("c")).exists());
    assert!(dir.join("c.insert_size_metrics").exists());
    let mut steps = TAP.to_vec();
    steps.extend_from_slice(&["--expected-sample-alias", "Z"]);
    let out = chain(P0, &dir.join("n"), &steps);
    assert_eq!(out.status.code(), Some(1), "{}", stderr(&out));
    assert!(!summary(&dir.join("n")).exists());
}

/// An `EXIT_CODE_*` value that is one of bammetrics' own codes (2, 10, 11,
/// above 128) is refused on the verb and the chain with exit 2 and no
/// file; the Picard face takes it, as Picard does.
#[test]
fn a_reserved_exit_code_is_refused_off_the_picard_face() {
    let dir = fresh_dir("reserved");
    for code in ["2", "10", "11", "130", "-1"] {
        let verb = bammetrics(&[
            "check-fingerprint",
            P1,
            "-G",
            PEOPLE,
            "-H",
            MAP,
            "--exit-code-when-no-valid-checks",
            code,
            "-o",
            &path(&dir.join("v")),
        ]);
        assert_eq!(verb.status.code(), Some(2), "{code}: {}", stderr(&verb));
        assert!(
            stderr(&verb).contains("is bammetrics' own"),
            "{}",
            stderr(&verb)
        );
        let mut steps = TAP.to_vec();
        steps.extend_from_slice(&["--exit-code-when-no-valid-checks", code]);
        let out = chain(P1, &dir.join("c"), &steps);
        assert_eq!(out.status.code(), Some(2), "{code}: {}", stderr(&out));
        assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    }
    let face = bammetrics(&[
        "CheckFingerprint",
        &format!("I={P1}"),
        &format!("G={PEOPLE}"),
        &format!("H={MAP}"),
        "EXPECTED_SAMPLE_ALIAS=P0",
        "EXIT_CODE_WHEN_NO_VALID_CHECKS=10",
        &format!("O={}", path(&dir.join("f"))),
    ]);
    assert_eq!(face.status.code(), Some(10), "{}", stderr(&face));
}

/// A rerun with `--resume` skips the tap and keeps its exit code: the
/// manifest records it per step, so a no-valid-checks run still exits 2.
#[test]
fn resume_keeps_tap_status() {
    let dir = fresh_dir("resume-status");
    let prefix = dir.join("c");
    let mut steps = vec!["--resume"];
    steps.extend_from_slice(TAP);
    steps.extend_from_slice(&["--expected-sample-alias", "P0", "+", "insert-size"]);
    let first = chain(P1, &prefix, &steps);
    assert_eq!(first.status.code(), Some(2), "{}", stderr(&first));
    let manifest =
        fs::read_to_string(dir.join("c.manifest.json")).expect("manifest of the first run");
    // The run's exit and the tap's.
    assert_eq!(manifest.matches("\"exit\": 2").count(), 2, "{manifest}");
    let again = chain(P1, &prefix, &steps);
    let text = stderr(&again);
    assert_eq!(again.status.code(), Some(2), "{text}");
    assert!(
        text.contains("step 1 (check-fingerprint): skipped"),
        "{text}"
    );
    assert!(
        text.contains("step 1 (check-fingerprint): exit 2"),
        "{text}"
    );
    let manifest = fs::read_to_string(dir.join("c.manifest.json")).expect("manifest of the rerun");
    assert_eq!(manifest.matches("\"exit\": 2").count(), 2, "{manifest}");
}

fn usage_error(extra: &[&str]) -> String {
    let mut args = vec![
        "CheckFingerprint",
        "I=tests/data/fingerprint/p0.bam",
        "G=tests/data/fingerprint/people.vcf",
        "H=tests/data/fingerprint/map.haplotype_map.txt",
    ];
    args.extend_from_slice(extra);
    let out = bammetrics(&args);
    assert_ne!(out.status.code(), Some(0));
    stderr(&out)
}

#[test]
fn barclay_sentences() {
    assert!(
        usage_error(&["O=/nonexistent/p", "S=/nonexistent/s"]).contains(
            "ERROR: Option 'OUTPUT' cannot be used in conjunction with option(s) SUMMARY_OUTPUT"
        )
    );
    assert!(usage_error(&[]).contains(
        "ERROR: Option 'OUTPUT' is required unless any of [SUMMARY_OUTPUT, DETAIL_OUTPUT] are \
         specified."
    ));
    assert!(usage_error(&["S=/nonexistent/s"]).contains(
        "ERROR: Option 'DETAIL_OUTPUT' is required unless any of [OUTPUT] are specified."
    ));
}

#[test]
fn validation_sentences() {
    let vcf = bammetrics(&[
        "CheckFingerprint",
        "I=tests/data/fingerprint/people.vcf",
        "G=tests/data/fingerprint/people.vcf",
        "H=tests/data/fingerprint/map.haplotype_map.txt",
        "O=/nonexistent/p",
        "IGNORE_READ_GROUPS=true",
    ]);
    assert!(
        stderr(&vcf).contains(
            "The parameter IGNORE_READ_GROUPS can only be used with BAM/SAM/CRAM inputs."
        )
    );
    assert!(
        usage_error(&["O=/nonexistent/p", "OBSERVED_SAMPLE_ALIAS=P1"])
            .contains("The parameter OBSERVED_SAMPLE_ALIAS can only be used with a VCF input.")
    );
    let cram = bammetrics(&[
        "CheckFingerprint",
        &format!("I={P0_CRAM}"),
        &format!("G={PEOPLE}"),
        &format!("H={MAP}"),
        "O=/nonexistent/p",
    ]);
    assert!(stderr(&cram).contains("REFERENCE must be provided when using CRAM as input."));
}

#[test]
fn test_expected_sample_alias_unknown() {
    let text = usage_error(&["O=/nonexistent/p", "TEST_EXPECTED_SAMPLE_ALIAS=P0"]);
    assert!(text.contains("TEST_EXPECTED_SAMPLE_ALIAS"), "{text}");
}

#[test]
fn cram_needs_reference() {
    let dir = fresh_dir("cram-ref");
    let out = face(P0_CRAM, &dir.join("p"), &[]);
    assert_ne!(out.status.code(), Some(0));
    assert!(files(&dir).is_empty());
}

#[test]
fn cram_equals_bam() {
    let dir = fresh_dir("cram");
    let bam = dir.join("bam");
    let cram = dir.join("cram");
    assert_eq!(face(P0, &bam, &[]).status.code(), Some(0));
    let out = face(P0_CRAM, &cram, &[&format!("R={REF}")]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    // The rows hash the file URI: the CRAM's may order the read groups
    // differently, so the rows are compared as sets.
    let set = |p: PathBuf| rows(&p).into_iter().collect::<BTreeSet<_>>();
    assert_eq!(set(summary(&bam)), set(summary(&cram)));
    assert_eq!(set(detail(&bam)), set(detail(&cram)));
}

#[test]
fn failed_run_leaves_no_file() {
    let dir = fresh_dir("failed");
    for (input, extra) in [
        ("tests/data/fingerprint/norg.bam", &[][..]),
        ("tests/data/fingerprint/queryname.bam", &[][..]),
        ("tests/data/fingerprint/nope.bam", &[][..]),
    ] {
        let out = face(input, &dir.join("p"), extra);
        assert_eq!(out.status.code(), Some(1), "{input}: {}", stderr(&out));
        assert!(files(&dir).is_empty(), "{input}: {:?}", files(&dir));
    }
}

#[test]
fn rg20_row_order() {
    // Picard's order of the 20 rows hashes the file URI, which holds the
    // checkout's path: the order itself is held to Picard by the core test
    // `check_fingerprint::tests::rg20_row_order` with Picard's URI. Here
    // the rows themselves equal Picard's.
    let dir = fresh_dir("rg20");
    let prefix = dir.join("p");
    let out = face(RG20, &prefix, &[]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    let got: BTreeSet<String> = rows(&summary(&prefix)).into_iter().collect();
    let picard: BTreeSet<String> = [
        "FC4.14\tP0\t-2.860538\t-3.6189\t0.758362\t12\t0\t0\t0\t0\t0",
        "FC4.6\tP0\t-3.897447\t-5.23307\t1.335623\t12\t0\t0\t0\t0\t0",
        "FC4.8\tP0\t-0.832664\t-1.145975\t0.313311\t12\t0\t0\t0\t0\t0",
        "FC4.16\tP0\t-3.342597\t-4.663211\t1.320615\t12\t0\t0\t0\t0\t0",
        "FC4.19\tP0\t-5.954024\t-7.456548\t1.502524\t12\t0\t0\t0\t0\t0",
        "FC4.11\tP0\t-4.571522\t-6.488289\t1.916768\t12\t0\t0\t0\t0\t0",
        "FC4.17\tP0\t-3.548439\t-4.695296\t1.146857\t12\t0\t0\t0\t0\t0",
        "FC4.12\tP0\t-3.717272\t-4.253301\t0.53603\t12\t0\t0\t0\t0\t0",
        "FC4.18\tP0\t-2.843285\t-4.021204\t1.177919\t12\t0\t0\t0\t0\t0",
        "FC4.3\tP0\t-3.492109\t-5.247694\t1.755585\t12\t0\t0\t0\t0\t0",
        "FC4.20\tP0\t-4.228468\t-5.451686\t1.223219\t12\t0\t0\t0\t0\t0",
        "FC4.2\tP0\t-1.986147\t-2.154067\t0.16792\t12\t0\t0\t0\t0\t0",
        "FC4.9\tP0\t-4.867931\t-5.378413\t0.510482\t12\t0\t0\t0\t0\t0",
        "FC4.7\tP0\t-4.837652\t-6.673242\t1.835591\t12\t0\t0\t0\t0\t0",
        "FC4.13\tP0\t-4.597628\t-5.050911\t0.453282\t12\t0\t0\t0\t0\t0",
        "FC4.15\tP0\t-5.639741\t-7.222179\t1.582438\t12\t0\t0\t0\t0\t0",
        "FC4.5\tP0\t-4.395253\t-5.490678\t1.095425\t12\t0\t0\t0\t0\t0",
        "FC4.4\tP0\t-3.478052\t-4.67368\t1.195627\t12\t0\t0\t0\t0\t0",
        "FC4.10\tP0\t-3.941064\t-5.182462\t1.241398\t12\t0\t0\t0\t0\t0",
        "FC4.1\tP0\t-4.103104\t-5.968276\t1.865172\t12\t0\t0\t0\t0\t0",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    assert_eq!(got, picard);
}

#[test]
fn rg_twin_rows() {
    let dir = fresh_dir("twin");
    let prefix = dir.join("p");
    let out = face(TWIN, &prefix, &[]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    let got: BTreeSet<String> = rows(&summary(&prefix)).into_iter().collect();
    let picard: BTreeSet<String> = [
        "FC5.2\tP0\t-4.528719\t-8.368558\t3.83984\t12\t2\t2\t0\t0\t0",
        "FC5.1\tP0\t-4.283026\t-8.398452\t4.115426\t12\t4\t4\t0\t0\t0",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    assert_eq!(got, picard);
}

/// `check-fingerprint -` on the VCF `feed` gives as standard input.
fn verb_on_stdin(prefix: &Path, feed: std::process::Stdio) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args([
            "check-fingerprint",
            "-",
            "--observed-sample-alias",
            "P0",
            "--genotypes",
            PEOPLE,
            "-H",
            MAP,
            "-o",
            &path(prefix),
        ])
        .current_dir(root())
        .stdin(feed)
        .output()
        .expect("run bammetrics")
}

#[test]
fn vcf_on_standard_input_equals_path() {
    let dir = fresh_dir("vcf-stdin");
    let by_path = dir.join("path");
    let out = bammetrics(&[
        "check-fingerprint",
        PEOPLE,
        "--observed-sample-alias",
        "P0",
        "--genotypes",
        PEOPLE,
        "-H",
        MAP,
        "-o",
        &path(&by_path),
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert!(!rows(&summary(&by_path)).is_empty());

    let redirected = dir.join("redirect");
    let file = fs::File::open(root().join(PEOPLE)).expect("open VCF");
    let out = verb_on_stdin(&redirected, file.into());
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert_same_files(&by_path, &redirected);

    let piped = dir.join("pipe");
    let mut cat = Command::new("cat")
        .arg(root().join(PEOPLE))
        .stdout(std::process::Stdio::piped())
        .spawn()
        .expect("run cat");
    let pipe = cat.stdout.take().expect("cat stdout");
    let out = verb_on_stdin(&piped, pipe.into());
    assert!(cat.wait().expect("cat").success());
    assert_eq!(out.status.code(), Some(0), "{}", stderr(&out));
    assert_same_files(&by_path, &piped);
}
