//! BamToBfq on SAM text: the record layout, the filters, the chunk files and
//! the failures, with the values Picard 3.5.0 wrote for the same inputs
//! (spec of wave W22).

use std::path::{Path, PathBuf};

use super::*;

fn scratch(name: &str) -> PathBuf {
    use std::os::unix::fs::DirBuilderExt;
    let dir = std::env::temp_dir().join(format!("bammetrics-bfq-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new()
        .mode(0o700)
        .create(&dir)
        .expect("scratch dir");
    dir
}

fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".bfq"))
        .collect();
    names.sort();
    names
}

fn inflate(path: &Path) -> Vec<u8> {
    let file = std::io::BufReader::new(File::open(path).expect("open"));
    let mut data = Vec::new();
    std::io::Read::read_to_end(&mut crate::gzip::GzipReader::new(file), &mut data)
        .expect("inflate");
    data
}

/// A SAM line of an unmapped read.
fn line(name: &str, flag: u16, bases: &str, quals: &str, tags: &str) -> String {
    format!("{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quals}{tags}\n")
}

fn sam(order: &str, lines: &[String]) -> String {
    format!("@HD\tVN:1.6\tSO:{order}\n{}", lines.concat())
}

fn run(dir: &Path, text: &str, args: &[&str]) -> Result<PathBuf> {
    let input = dir.join("in.sam");
    std::fs::write(&input, text).expect("write");
    let mut argv = vec![
        format!("INPUT={}", input.display()),
        format!("ANALYSIS_DIR={}", dir.display()),
        "OUTPUT_FILE_PREFIX=p".to_owned(),
    ];
    argv.extend(args.iter().map(|a| (*a).to_owned()));
    let inv = TOOL.parse(&argv)?;
    run_tool(&inv)?;
    Ok(dir.to_path_buf())
}

/// The decoded records of one bfq file: (name, bytes).
fn records(data: &[u8]) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut at = 0;
    let mut out = Vec::new();
    while at < data.len() {
        let n = i32::from_le_bytes(data[at..at + 4].try_into().expect("4")) as usize;
        let name = data[at + 4..at + 4 + n - 1].to_vec();
        assert_eq!(data[at + 4 + n - 1], 0);
        at += 4 + n;
        let len = i32::from_le_bytes(data[at..at + 4].try_into().expect("4")) as usize;
        out.push((name, data[at + 4..at + 4 + len].to_vec()));
        at += 4 + len;
    }
    out
}

fn pairs(data: &[u8]) -> Vec<(String, Vec<u8>)> {
    records(data)
        .into_iter()
        .map(|(n, b)| (String::from_utf8(n).expect("utf8"), b))
        .collect()
}

#[test]
fn a_record_is_name_length_bases_and_one_byte_per_base() {
    let dir = scratch("layout");
    let text = sam("queryname", &[line("a", 4, "ACGTN", "!5?I~", "")]);
    run(&dir, &text, &["PAIRED_RUN=false"]).expect("run");
    assert_eq!(names(&dir), ["p.0.1.bfq"]);
    let data = inflate(&dir.join("p.0.1.bfq"));
    assert_eq!(&data[..4], &[4, 0, 0, 0]);
    assert_eq!(&data[4..8], b"a/1\0");
    // A 0 quality 0, C 1 quality 20, G 2 quality 30, T 3 quality 40, N a
    // no-call (the first two in the seed region keep quality 1).
    let expected = [0x00, 0x40 | 20, 0x80 | 30, 0xc0 | 40, 0x01];
    assert_eq!(pairs(&data), [("a/1".to_owned(), expected.to_vec())]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn no_calls_keep_quality_one_for_two_in_the_seed_region_and_all_past_it() {
    let dir = scratch("nocalls");
    let bases = "N".repeat(32);
    let quals = "I".repeat(32);
    let text = sam("queryname", &[line("a", 4, &bases, &quals, "")]);
    run(&dir, &text, &["PAIRED_RUN=false"]).expect("run");
    let records = records(&inflate(&dir.join("p.0.1.bfq")));
    let mut want = vec![1, 1];
    want.extend([0; 26]);
    want.extend([1; 4]);
    assert_eq!(records[0].1, want);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn xt_clips_to_at_least_28_and_the_count_stays_whole() {
    let dir = scratch("clip");
    let bases = "A".repeat(40);
    let quals = "I".repeat(40);
    let text = sam(
        "queryname",
        &[
            line("a", 4, &bases, &quals, "\tXT:i:5"),
            line("b", 4, &bases, &quals, "\tXT:i:35"),
        ],
    );
    run(&dir, &text, &["PAIRED_RUN=false"]).expect("run");
    let got = records(&inflate(&dir.join("p.0.1.bfq")));
    assert_eq!(got[0].1.len(), 40);
    assert_eq!(got[0].1.iter().filter(|b| **b == 40).count(), 28);
    assert_eq!(got[0].1.iter().filter(|b| **b == 1).count(), 12);
    assert_eq!(got[1].1.iter().filter(|b| **b == 40).count(), 34);
    let whole = scratch("clip-off");
    run(&whole, &text, &["PAIRED_RUN=false", "CLIP_ADAPTERS=false"]).expect("run");
    let got = records(&inflate(&whole.join("p.0.1.bfq")));
    assert_eq!(got[0].1.iter().filter(|b| **b == 40).count(), 40);
    std::fs::remove_dir_all(&dir).ok();
    std::fs::remove_dir_all(&whole).ok();
}

#[test]
fn bases_to_write_cuts_or_pads_with_a_quality_one_a() {
    let dir = scratch("btw");
    let text = sam("queryname", &[line("a", 4, "ACGT", "IIII", "")]);
    run(&dir, &text, &["PAIRED_RUN=false", "BASES_TO_WRITE=6"]).expect("run");
    let got = records(&inflate(&dir.join("p.0.1.bfq")));
    assert_eq!(got[0].1, [40, 0x40 | 40, 0x80 | 40, 0xc0 | 40, 1, 1]);
    run(&dir, &text, &["PAIRED_RUN=false", "BASES_TO_WRITE=2"]).expect("run");
    let got = records(&inflate(&dir.join("p.0.1.bfq")));
    assert_eq!(got[0].1, [40, 0x40 | 40]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_filters_drop_xn_one_xt_one_and_non_pf() {
    let dir = scratch("filters");
    let text = sam(
        "queryname",
        &[
            line("a", 4, "AC", "II", "\tXN:i:1"),
            line("b", 4, "AC", "II", "\tXN:i:2"),
            line("c", 4, "AC", "II", "\tXT:i:1"),
            line("d", 4 | 0x200, "AC", "II", ""),
            line("e", 4, "AC", "II", ""),
        ],
    );
    run(&dir, &text, &["PAIRED_RUN=false"]).expect("run");
    let got = pairs(&inflate(&dir.join("p.0.1.bfq")));
    assert_eq!(
        got.iter().map(|g| g.0.as_str()).collect::<Vec<_>>(),
        ["b/1", "e/1"]
    );
    run(
        &dir,
        &text,
        &["PAIRED_RUN=false", "INCLUDE_NON_PF_READS=true"],
    )
    .expect("run");
    let got = pairs(&inflate(&dir.join("p.0.1.bfq")));
    assert_eq!(
        got.iter().map(|g| g.0.as_str()).collect::<Vec<_>>(),
        ["b/1", "d/1", "e/1"]
    );
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_string_xt_is_a_failure_and_leaves_no_file() {
    let dir = scratch("xt-string");
    let text = sam("queryname", &[line("a", 4, "AC", "II", "\tXT:Z:5")]);
    let error = run(&dir, &text, &["PAIRED_RUN=false"]).expect_err("fails");
    assert!(error.to_string().contains("XT"), "{error}");
    assert!(names(&dir).is_empty());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn pairs_go_to_the_file_of_their_own_flag() {
    let dir = scratch("pairs");
    // 77 and 141: paired, unmapped, first and second. The second-of-pair
    // record comes first.
    let text = sam(
        "queryname",
        &[
            line("p", 141, "AC", "II", ""),
            line("p", 77, "GT", "II", ""),
        ],
    );
    run(&dir, &text, &["PAIRED_RUN=true"]).expect("run");
    assert_eq!(names(&dir), ["p.0.1.bfq", "p.0.2.bfq"]);
    let one = pairs(&inflate(&dir.join("p.0.1.bfq")));
    let two = pairs(&inflate(&dir.join("p.0.2.bfq")));
    assert_eq!(one[0].0, "p/2");
    assert_eq!(two[0].0, "p/1");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn pair_errors_name_the_input_and_the_names() {
    let dir = scratch("pair-errors");
    let odd = sam("queryname", &[line("p", 77, "AC", "II", "")]);
    let error = run(&dir, &odd, &["PAIRED_RUN=true"]).expect_err("fails");
    assert!(
        error
            .to_string()
            .contains("Mismatched number of records in /"),
        "{error}"
    );
    let unmatched = sam(
        "queryname",
        &[
            line("p", 77, "AC", "II", ""),
            line("q", 141, "AC", "II", ""),
        ],
    );
    let error = run(&dir, &unmatched, &["PAIRED_RUN=true"]).expect_err("fails");
    assert!(error.to_string().ends_with("in.sam: p, q."), "{error}");
    assert!(names(&dir).is_empty());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_full_chunk_opens_one_more_file() {
    let dir = scratch("chunks");
    let lines: Vec<String> = (0..9)
        .map(|n| line(&format!("r{n}"), 4, "AC", "II", ""))
        .collect();
    let text = sam("queryname", &lines);
    run(&dir, &text, &["PAIRED_RUN=false", "READ_CHUNK_SIZE=3"]).expect("run");
    assert_eq!(
        names(&dir),
        ["p.0.1.bfq", "p.1.1.bfq", "p.2.1.bfq", "p.3.1.bfq"]
    );
    assert_eq!(records(&inflate(&dir.join("p.2.1.bfq"))).len(), 3);
    assert!(inflate(&dir.join("p.3.1.bfq")).is_empty());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn reads_to_align_writes_every_nth_of_a_queryname_input() {
    let dir = scratch("num");
    let lines: Vec<String> = (0..10)
        .map(|n| {
            line(
                &format!("r{n}"),
                4,
                "AC",
                "II",
                if n == 0 { "\tXN:i:1" } else { "" },
            )
        })
        .collect();
    let text = sam("queryname", &lines);
    run(&dir, &text, &["PAIRED_RUN=false", "READS_TO_ALIGN=3"]).expect("run");
    let got = pairs(&inflate(&dir.join("p.0.1.bfq")));
    // 9 records are counted, the stride is 3: the 3rd, 6th and 9th pass.
    assert_eq!(
        got.iter().map(|g| g.0.as_str()).collect::<Vec<_>>(),
        ["r3/1", "r6/1", "r9/1"]
    );
    let unsorted = sam("coordinate", &lines);
    let error = run(&dir, &unsorted, &["PAIRED_RUN=false", "READS_TO_ALIGN=3"]).expect_err("fails");
    assert!(
        error
            .to_string()
            .contains("needs to be sorted by queryname."),
        "{error}"
    );
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_read_name_prefix_is_cut_after_the_end_is_added() {
    let dir = scratch("prefix");
    let text = sam(
        "queryname",
        &[
            line("run:a", 4, "AC", "II", ""),
            line("run:", 4, "AC", "II", ""),
        ],
    );
    run(&dir, &text, &["PAIRED_RUN=false", "READ_NAME_PREFIX=run:"]).expect("run");
    let got = pairs(&inflate(&dir.join("p.0.1.bfq")));
    assert_eq!(got[0].0, "a/1");
    assert_eq!(got[1].0, "/1");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn parser_errors_use_pickards_sentences() {
    let dir = scratch("parser");
    let input = dir.join("in.sam");
    std::fs::write(&input, sam("queryname", &[])).expect("write");
    let base = [
        format!("INPUT={}", input.display()),
        format!("ANALYSIS_DIR={}", dir.display()),
    ];
    let check = |extra: &[&str], message: &str| {
        let mut argv = base.to_vec();
        argv.extend(extra.iter().map(|a| (*a).to_owned()));
        let error = run_tool(&TOOL.parse(&argv).expect("parse")).expect_err("fails");
        assert!(error.to_string().contains(message), "{extra:?}: {error}");
    };
    check(
        &["PAIRED_RUN=true", "F=x", "OUTPUT_FILE_PREFIX=y"],
        "Option 'FLOWCELL_BARCODE' cannot be used in conjunction with option(s) OUTPUT_FILE_PREFIX",
    );
    check(
        &["PAIRED_RUN=true"],
        "Option 'FLOWCELL_BARCODE' is required unless any of [OUTPUT_FILE_PREFIX] are specified.",
    );
    check(&["F=x"], "Option 'PAIRED_RUN' is required.");
    check(
        &["F=x", "PE=true", "RB=a", "READ_NAME_PREFIX=b"],
        "Option 'RUN_BARCODE' cannot be used in conjunction with option(s) READ_NAME_PREFIX",
    );
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_empty_input_writes_empty_gzip_files() {
    let dir = scratch("empty");
    run(&dir, &sam("queryname", &[]), &["PAIRED_RUN=true"]).expect("run");
    assert_eq!(names(&dir), ["p.0.1.bfq", "p.0.2.bfq"]);
    assert!(inflate(&dir.join("p.0.1.bfq")).is_empty());
    let bytes = std::fs::read(dir.join("p.0.1.bfq")).expect("read");
    assert_eq!(&bytes[..10], &[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_default_prefix_is_flowcell_dot_lane_with_null_for_no_lane() {
    let dir = scratch("flowcell");
    let input = dir.join("in.sam");
    std::fs::write(&input, sam("queryname", &[])).expect("write");
    let argv = [
        format!("INPUT={}", input.display()),
        format!("ANALYSIS_DIR={}", dir.display()),
        "F=FC".to_owned(),
        "PE=false".to_owned(),
    ];
    run_tool(&TOOL.parse(&argv).expect("parse")).expect("run");
    assert_eq!(names(&dir), ["FC.null.0.1.bfq"]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_count_pass_never_counts_a_read_that_fails_the_vendor_check() {
    let dir = scratch("count-non-pf");
    let lines: Vec<String> = (0..6)
        .map(|n| line(&format!("r{n}"), 4 | 0x200, "AC", "II", ""))
        .collect();
    let text = sam("queryname", &lines);
    // Count 0 gives stride 1, so every read is written under INCLUDE_NON_PF_READS.
    run(
        &dir,
        &text,
        &[
            "PAIRED_RUN=false",
            "READS_TO_ALIGN=1",
            "INCLUDE_NON_PF_READS=true",
        ],
    )
    .expect("run");
    assert_eq!(records(&inflate(&dir.join("p.0.1.bfq"))).len(), 6);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn data_errors_are_run_failures_and_a_read_without_seq_names_its_base() {
    let dir = scratch("data-errors");
    let star = sam("queryname", &[line("a", 4, "*", "*", "")]);
    let error = run(&dir, &star, &["PAIRED_RUN=false"]).expect_err("no SEQ");
    assert!(matches!(error, Error::Metric(_)), "{error}");
    assert!(
        error
            .to_string()
            .contains("Unknown base when writing bfq file: *"),
        "{error}"
    );
    let bad = sam("queryname", &[line("a", 4, "ACRT", "IIII", "")]);
    let error = run(&dir, &bad, &["PAIRED_RUN=false"]).expect_err("R");
    assert!(matches!(error, Error::Metric(_)), "{error}");
    let unmatched = sam(
        "queryname",
        &[
            line("p", 77, "AC", "II", ""),
            line("q", 141, "AC", "II", ""),
        ],
    );
    let error = run(&dir, &unmatched, &["PAIRED_RUN=true"]).expect_err("names differ");
    assert!(matches!(error, Error::Metric(_)), "{error}");
    let coordinate = sam("coordinate", &[line("a", 4, "AC", "II", "")]);
    let error = run(&dir, &coordinate, &["PAIRED_RUN=false", "NUM=1"]).expect_err("sort order");
    assert!(matches!(error, Error::Metric(_)), "{error}");
    let error = run(&dir, &star, &["PAIRED_RUN=false", "COMPRESSION_LEVEL=10"]).expect_err("level");
    assert!(matches!(error, Error::Usage(_)), "{error}");
    std::fs::remove_dir_all(&dir).ok();
}
