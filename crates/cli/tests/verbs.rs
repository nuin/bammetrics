//! `report` and `check` end to end on `tests/data/picard`, a directory
//! Picard 3.5.0 wrote (CollectMultipleMetrics, CollectHsMetrics and
//! CollectDuplicateMetrics on the fixture BAM, plus the per-base coverage
//! file as a decoy). The exit codes, the files written, the verdict.json
//! round trip, a two-sample tree, and a file that looks like metrics but
//! does not parse. The byte-exact text and jsonl forms of `check` are in
//! the golden suite.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use bammetrics_verdict::{Band, Verdict};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

const PICARD: &str = "tests/data/picard";

fn bammetrics(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn code(output: &Output) -> i32 {
    output.status.code().expect("an exit code")
}

fn stdout(output: &Output) -> String {
    String::from_utf8_lossy(&output.stdout).into_owned()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-verbs-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    dir
}

#[test]
fn report_on_a_picard_directory_writes_three_files_and_exits_zero() {
    let out = fresh_dir("report");
    let run = bammetrics(&[
        "report",
        PICARD,
        "--preset",
        "clinical-panel",
        "-o",
        out.to_str().expect("utf-8"),
        "--date",
        "2026-01-02 03:04:05 UTC",
    ]);
    assert_eq!(code(&run), 0, "{}", stderr(&run));
    let text = stdout(&run);
    assert!(text.starts_with("1 sample, preset clinical-panel v3 (6f0d59), bammetrics "));
    // A Picard directory has no sex check or coverage gaps file: those four
    // rules of clinical-panel version 3 read not measured.
    assert!(text.contains("FAIL        NA12878  5 fail, 8 pass, 5 not measured\n"));
    assert!(
        text.contains("  FAIL  Mean target coverage is 0.377778, below the fail limit of 100\n")
    );
    assert!(text.contains("  +2 more, see NA12878.report.html\n"));
    assert!(text.contains("wrote 3 files to "));
    assert!(text.ends_with("bammetrics check gates on it\n"));

    let mut names: Vec<String> = fs::read_dir(&out)
        .expect("output directory")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(
        names,
        ["NA12878.report.html", "NA12878.verdict.json", "index.html"]
    );

    let verdict = Verdict::from_json(
        &fs::read_to_string(out.join("NA12878.verdict.json")).expect("verdict.json"),
    )
    .expect("parses");
    assert_eq!(verdict.sample, "NA12878");
    assert_eq!(verdict.status, Band::Fail);
    assert_eq!(verdict.counts.fail, 5);
    assert_eq!(
        verdict.files.len(),
        10,
        "every Picard metrics file, the per-base file left out"
    );
    assert!(
        verdict
            .files
            .iter()
            .all(|f| !f.path.ends_with(".per_base_coverage"))
    );
    assert!(
        verdict
            .files
            .iter()
            .any(|f| f.path.ends_with("NA12878.quality_by_cycle_metrics"))
    );

    let page = fs::read_to_string(out.join("NA12878.report.html")).expect("page");
    assert!(page.contains("<title>NA12878: FAIL (BAMmetrics)</title>"));
    assert!(page.contains("2026-01-02 03:04:05 UTC"));
    assert!(page.contains("id=\"plot-coverage\""));
    let index = fs::read_to_string(out.join("index.html")).expect("index");
    assert!(index.contains("<title>1 sample: FAIL (BAMmetrics)</title>"));
    assert!(index.contains("<a href=\"NA12878.report.html\">NA12878</a>"));
    assert!(index.contains("2026-01-02 03:04:05 UTC"));

    // check reads the verdict.json back and gates on it.
    let json_path = out.join("NA12878.verdict.json");
    let gate = bammetrics(&["check", json_path.to_str().expect("utf-8")]);
    assert_eq!(code(&gate), 10);
    assert!(stdout(&gate).ends_with("exit 10: a sample reaches --fail-on fail\n"));

    // A second run overwrites in place.
    let again = bammetrics(&["report", PICARD, "-o", out.to_str().expect("utf-8")]);
    assert_eq!(code(&again), 0);
    assert!(stdout(&again).contains("PASS        NA12878  6 pass\n"));
    assert!(!out.join("NA12878.report.html.tmp").exists());
    let _ = fs::remove_dir_all(&out);
}

#[test]
fn report_defaults_to_the_directory_given_and_makes_the_output_directory() {
    let base = fresh_dir("tree");
    let a = base.join("runs/A");
    let b = base.join("runs/B");
    fs::create_dir_all(&a).expect("mkdir");
    fs::create_dir_all(&b).expect("mkdir");
    // Files named by tool, not by sample, so each directory names its sample.
    for (name, copy) in [
        ("NA12878.insert_size_metrics", "insert_size.txt"),
        ("NA12878.quality_yield_metrics", "quality_yield.txt"),
    ] {
        let text =
            fs::read_to_string(root().join(PICARD).join("NA12878").join(name)).expect("fixture");
        fs::write(a.join(copy), &text).expect("copy");
        // B lacks the insert size file, so it is incomplete under generic.
        if copy != "insert_size.txt" {
            fs::write(b.join(copy), &text).expect("copy");
        }
    }
    // A file that looks like metrics and does not parse is skipped.
    fs::write(
        a.join("broken.txt"),
        "## htsjdk.samtools.metrics.StringHeader\n# x\n\n## METRICS CLASS\tX\n",
    )
    .expect("write");
    let runs = base.join("runs");
    let run = bammetrics(&["report", runs.to_str().expect("utf-8")]);
    assert_eq!(code(&run), 0, "{}", stderr(&run));
    assert!(stderr(&run).contains("bammetrics: skipped "));
    assert!(stderr(&run).contains("broken.txt"));
    let text = stdout(&run);
    assert!(text.starts_with("2 samples, preset generic v1"));
    let index = fs::read_to_string(runs.join("index.html")).expect("index in DIR");
    assert!(runs.join("A.report.html").exists());
    assert!(runs.join("B.verdict.json").exists());
    let b_at = index
        .find("<a href=\"B.report.html\">B</a>")
        .expect("B row");
    let a_at = index
        .find("<a href=\"A.report.html\">A</a>")
        .expect("A row");
    assert!(a_at < b_at, "both incomplete with no fail, so by name");

    let nested = base.join("site/deeper");
    let run = bammetrics(&[
        "report",
        runs.to_str().expect("utf-8"),
        "-o",
        nested.to_str().expect("utf-8"),
    ]);
    assert_eq!(code(&run), 0, "{}", stderr(&run));
    assert!(nested.join("index.html").exists());

    let gate = bammetrics(&["check", runs.to_str().expect("utf-8")]);
    assert_eq!(code(&gate), 11, "both samples are incomplete under generic");
    let _ = fs::remove_dir_all(&base);
}

#[test]
fn check_formats_and_exit_codes() {
    let json = bammetrics(&[
        "check",
        PICARD,
        "--format",
        "json",
        "--preset",
        "clinical-panel",
    ]);
    assert_eq!(code(&json), 10);
    let text = stdout(&json);
    assert!(text.starts_with("[{\n  \"schema\": \"bammetrics.verdict/1\""));
    assert!(text.trim_end().ends_with("}]"));

    let jsonl = bammetrics(&["check", PICARD, "--format", "jsonl"]);
    assert_eq!(code(&jsonl), 0);
    let lines: Vec<String> = stdout(&jsonl).lines().map(str::to_owned).collect();
    assert_eq!(lines.len(), 7, "6 checks and 1 verdict");
    assert!(lines[0].starts_with(
        "{\"event\":\"check\",\"sample\":\"NA12878\",\"rule\":\"alignment.pf-reads-aligned\""
    ));
    assert!(
        lines[6].starts_with("{\"event\":\"verdict\",\"sample\":\"NA12878\",\"status\":\"pass\"")
    );

    let warn = bammetrics(&["check", PICARD, "--fail-on", "warn"]);
    assert_eq!(code(&warn), 0, "the fixture passes generic outright");
    let wgs = bammetrics(&["check", PICARD, "--preset", "wgs"]);
    assert_eq!(code(&wgs), 11);
    assert!(stdout(&wgs).ends_with("exit 11: a sample is incomplete\n"));
    let usage = bammetrics(&["report", PICARD, PICARD]);
    assert_eq!(code(&usage), 2);
    let missing = bammetrics(&["check", "tests/data/nope"]);
    assert_eq!(code(&missing), 1);
    assert!(stderr(&missing).contains("tests/data/nope"));
    let no_preset = bammetrics(&["check", PICARD, "--preset", "nope"]);
    assert_eq!(code(&no_preset), 1);
}

/// A sample name the built-in Latin fonts cannot set fails `report --pdf`
/// before any file is written: no verdict.json, no page, no index. Every
/// PDF is rendered before the first write.
#[cfg(feature = "pdf")]
#[test]
fn report_pdf_with_a_cyrillic_sample_writes_nothing() {
    let dir = fresh_dir("cyrillic");
    let input = dir.join("in");
    fs::create_dir_all(&input).expect("input directory");
    let picard = root().join(PICARD).join("NA12878");
    for entry in fs::read_dir(&picard).expect("fixture directory") {
        let name = entry
            .expect("entry")
            .file_name()
            .into_string()
            .expect("utf-8");
        let renamed = name.replacen("NA12878", "Пример-7", 1);
        fs::copy(picard.join(&name), input.join(renamed)).expect("copy");
    }
    let out = dir.join("out");
    let run = bammetrics(&[
        "report",
        input.to_str().expect("utf-8"),
        "--pdf",
        "-o",
        out.to_str().expect("utf-8"),
    ]);
    assert_eq!(code(&run), 1, "{}", stderr(&run));
    let message = stderr(&run);
    assert!(message.contains("U+041F (П) in \"Пример-7\""), "{message}");
    let written: Vec<_> = fs::read_dir(&out).map_or_else(|_| Vec::new(), |d| d.collect());
    assert!(written.is_empty(), "{written:?}");
    fs::remove_dir_all(&dir).expect("clean up");
}

/// The table records of a TrueType file: record offset, tag, data offset
/// and length.
#[cfg(feature = "pdf")]
fn table_records(font: &[u8]) -> Vec<(usize, [u8; 4], usize, usize)> {
    let be = |at: usize| u32::from_be_bytes(font[at..at + 4].try_into().expect("4 bytes")) as usize;
    let count = usize::from(u16::from_be_bytes([font[4], font[5]]));
    let record = |i: usize| {
        let at = 12 + 16 * i;
        let tag = font[at..at + 4].try_into().expect("tag");
        (at, tag, be(at + 8), be(at + 12))
    };
    (0..count).map(record).collect()
}

/// `font` with the checksum of `tag` recomputed, so the damage behind it
/// reaches the readers past the checksum test.
#[cfg(feature = "pdf")]
fn resum(mut font: Vec<u8>, tag: &[u8; 4]) -> Vec<u8> {
    let records = table_records(&font);
    let (at, _, offset, length) = *records.iter().find(|r| &r.1 == tag).expect("table");
    let words = font[offset..offset + length].chunks(4).map(|word| {
        let mut padded = [0; 4];
        padded[..word.len()].copy_from_slice(word);
        u32::from_be_bytes(padded)
    });
    let sum = words.fold(0u32, u32::wrapping_add);
    font[at + 4..at + 8].copy_from_slice(&sum.to_be_bytes());
    font
}

/// Damaged copies of a built-in font, as `--pdf-font` meets them: cut at
/// four offsets, a zeroed table directory, a wrong checksum, glyph offsets
/// past the glyph table, random bytes after a valid header, and a `maxp`
/// version the text shaper refuses while skrifa reads it (the damage that
/// aborted 0.24.0 inside krilla with exit 134).
#[cfg(feature = "pdf")]
fn damaged_fonts() -> Vec<(String, Vec<u8>)> {
    let font = fs::read(root().join("crates/pdf/fonts/DejaVuSans-Latin.ttf")).expect("font");
    let records = table_records(&font);
    let table = |tag: &[u8; 4]| *records.iter().find(|r| &r.1 == tag).expect("table");
    let mut cases: Vec<(String, Vec<u8>)> = [1, 2, 3, 4]
        .map(|q| (format!("cut-{q}"), font[..font.len() * q / 5].to_vec()))
        .into();
    let header = 12 + 16 * records.len();
    let mut zeroed = font.clone();
    zeroed[12..header].fill(0);
    cases.push(("zeroed-directory".into(), zeroed));
    let mut checksum = font.clone();
    checksum[table(b"glyf").0 + 4] ^= 0x5A;
    cases.push(("wrong-checksum".into(), checksum));
    let (_, _, loca, loca_length) = table(b"loca");
    let mut offsets = font.clone();
    for entry in offsets[loca + 8..loca + loca_length].chunks_mut(4) {
        entry.fill(0x7F);
    }
    cases.push(("glyph-offsets".into(), resum(offsets, b"loca")));
    let mut random = font[..header].to_vec();
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    random.extend((header..font.len()).map(|_| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state as u8
    }));
    cases.push(("random-after-header".into(), random));
    let mut maxp = font.clone();
    maxp[table(b"maxp").2 + 3] = 0xC2;
    cases.push(("maxp-version".into(), resum(maxp, b"maxp")));
    cases
}

/// Every damaged font fails `report --pdf` with exit 1 and a `--pdf-font`
/// reason before a file is written; none aborts the process (134).
#[cfg(feature = "pdf")]
#[test]
fn a_damaged_pdf_font_is_an_error_never_an_abort() {
    let dir = fresh_dir("damaged-fonts");
    fs::create_dir_all(&dir).expect("scratch directory");
    for (name, bytes) in damaged_fonts() {
        let path = dir.join(format!("{name}.ttf"));
        fs::write(&path, bytes).expect("font");
        let out = dir.join(&name);
        let run = bammetrics(&[
            "report",
            PICARD,
            "--pdf-only",
            "-o",
            out.to_str().expect("utf-8"),
            "--pdf-font",
            path.to_str().expect("utf-8"),
        ]);
        assert_eq!(code(&run), 1, "{name}: {}", stderr(&run));
        assert!(
            stderr(&run).starts_with("bammetrics: --pdf-font "),
            "{name}: {}",
            stderr(&run)
        );
        assert!(!out.exists(), "{name}: nothing written");
    }
    fs::remove_dir_all(&dir).expect("clean up");
}

/// A TrueType collection is refused with the way out, a 40 MiB one too:
/// the magic is read before the size limit, so the 55 MB system CJK
/// collections get the same message.
#[cfg(feature = "pdf")]
#[test]
fn a_font_collection_is_refused_with_the_way_out() {
    let dir = fresh_dir("collection");
    fs::create_dir_all(&dir).expect("scratch directory");
    let font = fs::read(root().join("crates/pdf/fonts/DejaVuSans-Latin.ttf")).expect("font");
    let mut collection = b"ttcf\x00\x01\x00\x00\x00\x00\x00\x01\x00\x00\x00\x10".to_vec();
    collection.extend(&font);
    let small = dir.join("small.ttc");
    fs::write(&small, collection).expect("collection");
    let big = dir.join("big.ttc");
    let mut file = fs::File::create(&big).expect("big collection");
    std::io::Write::write_all(&mut file, b"ttcf").expect("magic");
    file.set_len(40 << 20).expect("40 MiB");
    for path in [small, big] {
        let run = bammetrics(&[
            "report",
            PICARD,
            "--pdf",
            "-o",
            dir.join("out").to_str().expect("utf-8"),
            "--pdf-font",
            path.to_str().expect("utf-8"),
        ]);
        assert_eq!(code(&run), 1, "{}", stderr(&run));
        assert!(
            stderr(&run).contains("a font collection (TTC) holds several faces; extract one face"),
            "{}",
            stderr(&run)
        );
    }
    fs::remove_dir_all(&dir).expect("clean up");
}

/// `-o missing/../DIR/FILE` names an input once `missing` is made: `check`
/// and `report` refuse it before they write, and make no directory.
#[test]
fn check_and_report_refuse_a_dot_dot_behind_a_missing_directory() {
    let dir = fresh_dir("dotdot");
    let data = dir.join("NA12878");
    fs::create_dir_all(&data).expect("scratch directory");
    let metrics = data.join("NA12878.insert_size_metrics");
    fs::copy(
        root()
            .join(PICARD)
            .join("NA12878/NA12878.insert_size_metrics"),
        &metrics,
    )
    .expect("copy");
    let before = fs::read(&metrics).expect("read");
    let data_text = data.to_str().expect("utf-8");
    let through = format!("{}/missing/../NA12878.insert_size_metrics", data_text);
    let run = bammetrics(&["check", data_text, "-o", &through]);
    assert_eq!(code(&run), 2, "{}", stderr(&run));
    assert!(
        stderr(&run).contains("does not exist, so the .. behind it names no directory"),
        "{}",
        stderr(&run)
    );
    assert_eq!(fs::read(&metrics).expect("read"), before);
    assert!(!data.join("missing").exists());
    let out = format!("{}/missing/..", data_text);
    let run = bammetrics(&["report", data_text, "-o", &out]);
    assert_eq!(code(&run), 2, "{}", stderr(&run));
    assert!(
        stderr(&run).contains("does not exist, so the .. behind it names no directory"),
        "{}",
        stderr(&run)
    );
    assert!(!data.join("missing").exists());
    fs::remove_dir_all(&dir).expect("clean up");
}
