use std::collections::HashMap;
use std::path::{Path, PathBuf};

use super::*;
use crate::validate_sam::reader::tests::Largest;
use crate::validate_sam::run_cli;
use crate::validate_sam::testing::{Fields, RawBam};

fn corpus() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/validate_sam")
}

/// The input and the arguments of `case` in `cases.tsv`.
fn row(case: &str) -> (PathBuf, Vec<String>) {
    let text = std::fs::read_to_string(corpus().join("cases.tsv")).expect("cases.tsv");
    let line = text
        .lines()
        .find(|line| line.split('\t').next() == Some(case))
        .unwrap_or_else(|| panic!("{case} is no row of cases.tsv"));
    let fields: Vec<&str> = line.split('\t').collect();
    let input = std::path::absolute(corpus().join(fields[2])).expect("absolute path");
    let args = fields[3]
        .split_whitespace()
        .map(|arg| match arg.split_once('=') {
            Some((key, value)) if corpus().join(value).is_file() => {
                let path = std::path::absolute(corpus().join(value)).expect("absolute path");
                format!("{key}={}", path.display())
            }
            _ => arg.to_owned(),
        })
        .collect();
    (input, args)
}

fn codes() -> HashMap<String, i32> {
    std::fs::read_to_string(corpus().join("expected/codes.tsv"))
        .expect("codes.tsv")
        .lines()
        .map(|line| {
            let (key, code) = line.split_once('\t').expect("key and code");
            let code: i32 = code.parse().expect("a code");
            (key.to_owned(), if code == -1 { 255 } else { code })
        })
        .collect()
}

/// The example's exit status and standard output for `case` in `mode`.
fn run(case: &str, mode: &str) -> (i32, String) {
    let (input, extra) = row(case);
    let mut args = vec![format!("I={}", input.display()), format!("MODE={mode}")];
    args.extend(extra);
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let status = run_cli(&args, &mut stdout, &mut stderr, "validate_sam: ");
    (status, String::from_utf8(stdout).expect("UTF-8 report"))
}

/// Picard's exit status and `OUTPUT` for `case` in `mode`, `<path>` put back.
fn picard(case: &str, mode: &str) -> (i32, String) {
    let (input, _) = row(case);
    let text = std::fs::read_to_string(corpus().join(format!("expected/{case}.{mode}.txt")))
        .expect("expected report")
        .replace("<path>", &input.display().to_string());
    (codes()[&format!("{case}.{mode}")], text)
}

fn assert_cases(cases: &[&str]) {
    let mut problems = Vec::new();
    for case in cases {
        for mode in ["VERBOSE", "SUMMARY"] {
            let ours = run(case, mode);
            let theirs = picard(case, mode);
            if ours != theirs {
                problems.push(format!(
                    "{case} {mode}: ours {} {:?}, Picard {} {:?}",
                    ours.0, ours.1, theirs.0, theirs.1
                ));
            }
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

#[test]
fn bad_magic() {
    assert_cases(&["b_bai_magic", "b_csi_magic"]);
}

#[test]
fn short_index_prints_null() {
    assert_cases(&["b_bai_cut", "b_bai_empty"]);
}

#[test]
fn record_length_under_32() {
    assert_cases(&[
        "b_bai_chunk_u1",
        "b_bai_chunk_u2",
        "b_bai_chunk_u3",
        "b_bai_chunk_u4",
        "b_bai_chunk_u5",
        "b_bai_chunk_u6",
        "b_bai_chunk_u8",
        "b_bai_chunk_mid",
        "b_bai_chunk_ref2",
        "b_csi_chunk_mid",
        "b_bai_bad_csi_ok",
    ]);
}

#[test]
fn record_past_the_data() {
    assert_cases(&[
        "b_bai_chunk_u12",
        "b_bai_chunk_u33",
        "b_bai_chunk_u50",
        "b_bai_chunk_u100",
        "b_bai_chunk_u151",
        "b_bai_chunk_u300",
    ]);
}

#[test]
fn reference_outside_the_dictionary() {
    assert_cases(&["b_bai_chunk_u20"]);
}

#[test]
fn seek_messages() {
    assert_cases(&["b_bai_chunk_past_eof", "b_bai_chunk_not_block"]);
}

#[test]
fn wrapped_messages() {
    assert_cases(&[
        "b_bai_last_good",
        "b_bai_linear_mid",
        "b_bai_linear_past_eof",
        "b_bai_other",
    ]);
}

#[test]
fn clean_cases() {
    assert_cases(&[
        "b_ok",
        "b_csi_ok",
        "b_bambai_ok",
        "b_noindex",
        "b_empty_ref",
        "b_unplaced_tail",
        "b_bai_nref_fewer",
        "b_bai_nref_more",
        "b_bai_chunk_at_eof",
        "b_bai_chunk_end_zero",
        "b_bai_chunk_later_record",
    ]);
}

#[test]
fn options() {
    assert_cases(&[
        "b_bai_chunk_mid@vi_false",
        "b_bai_magic_vf@vi_false",
        "b_bai_chunk_mid@vi_false_only",
        "b_bai_chunk_mid@ivs_none_only",
        "b_bai_chunk_mid@less",
        "b_empty_ref@less",
        "b_bai_chunk_mid@vi_true_exh",
        "b_bai_chunk_mid@ignore",
        "b_bai_chunk_mid@ignore_warnings",
    ]);
}

#[test]
fn max_output() {
    assert_cases(&[
        "b_record_err_bad_bai",
        "b_record_err_bad_bai@mo1",
        "b_record_err_bad_bai@mo2",
        "b_record_err_bad_bai@mo3",
    ]);
}

#[test]
fn bam_twins_of_the_cram_cases() {
    assert_cases(&[
        "b_nm",
        "b_nm@ref",
        "b_mate_start",
        "b_unmapped_mapq",
        "b_unpaired_mate",
    ]);
}

#[test]
fn index_kind_by_name() {
    let (input, _) = row("b_csi_ok");
    let (path, kind) = find(&input).expect("an index");
    assert_eq!(path.file_name().and_then(|n| n.to_str()), Some("x.csi"));
    assert_eq!(kind, IndexKind::Csi);
    let (input, _) = row("b_bambai_ok");
    let (path, kind) = find(&input).expect("an index");
    assert_eq!(path.file_name().and_then(|n| n.to_str()), Some("x.bam.bai"));
    assert_eq!(kind, IndexKind::Bai);
    let (input, _) = row("b_noindex");
    assert_eq!(find(&input), None);
}

/// A scratch directory of its own, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir =
            std::env::temp_dir().join(format!("bammetrics-index-{}-{test}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n";
const REFS: [(&str, u32); 1] = [("chr1", 1000)];

fn dictionary() -> Dictionary {
    Dictionary {
        names: vec!["chr1".to_owned()],
        lengths: vec![1000],
    }
}

/// A BAM whose second block starts with a record of `block_size` 0x7FFFFF00
/// and 3 MiB of bytes after it, and the virtual offset of that record.
fn forged(scratch: &Scratch) -> (PathBuf, u64) {
    let head = RawBam::new(HEADER, &REFS).bytes();
    let address = (head.len() - 28) as u64;
    let mut record = 0x7FFF_FF00_i32.to_le_bytes().to_vec();
    let fields = Fields::mapped("a").bytes();
    record.extend_from_slice(&fields[4..36]);
    record.extend((0..3 << 20).map(|i: u32| (i % 251) as u8));
    let bam = RawBam::new(HEADER, &REFS).break_block().raw(record);
    let path = scratch.0.join("x.bam");
    bam.write(&path).expect("BAM written");
    (path, address << 16)
}

#[test]
fn premature_eof_does_not_allocate() {
    let scratch = Scratch::new("premature");
    let (path, start) = forged(&scratch);
    let mut reader = Reader::at_pointers(&path, dictionary()).expect("opened");
    let (outcome, largest) = Largest::watch(|| {
        reader.seek(start).expect("seek");
        reader.decode_at()
    });
    let message = outcome.expect_err("Premature EOF");
    let received = 3 << 20;
    assert_eq!(
        message,
        format!(
            "Premature EOF. Expected {} but only received {received}; BinaryCodec in readmode; file: {}",
            0x7FFF_FF00 - 32,
            crate::java::absolute_path(&path)
        )
    );
    assert!(
        largest <= 1 << 20,
        "a block_size of 0x7FFFFF00 over 3 MiB allocated {largest} bytes at once"
    );
}

/// A `.bai` of one reference with one chunk.
fn one_chunk_bai(start: u64, end: u64) -> Vec<u8> {
    let mut out = b"BAI\x01".to_vec();
    out.extend_from_slice(&1i32.to_le_bytes());
    out.extend_from_slice(&1i32.to_le_bytes()); // n_bin
    out.extend_from_slice(&4681u32.to_le_bytes());
    out.extend_from_slice(&1i32.to_le_bytes()); // n_chunk
    out.extend_from_slice(&start.to_le_bytes());
    out.extend_from_slice(&end.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes()); // n_intv
    out
}

#[test]
fn premature_eof_through_the_check() {
    let scratch = Scratch::new("check_premature");
    let (path, start) = forged(&scratch);
    let index = scratch.0.join("x.bai");
    std::fs::write(&index, one_chunk_bai(start, start + (1 << 16))).expect("index");
    let message = check(&path, &index, IndexKind::Bai, &dictionary()).expect("no crash");
    assert!(
        message
            .as_deref()
            .is_some_and(|m| m.starts_with("Premature EOF. Expected 2147483360 but only received")),
        "{message:?}"
    );
}

#[test]
fn index_over_cap_exits_255() {
    let scratch = Scratch::new("cap");
    let (path, start) = forged(&scratch);
    let index = scratch.0.join("x.bai");
    let bytes = one_chunk_bai(start, start + 1);
    std::fs::write(&index, &bytes).expect("index");
    let crash = check_capped(
        &path,
        &index,
        IndexKind::Bai,
        &dictionary(),
        bytes.len() as u64 - 1,
    )
    .expect_err("over the cap");
    assert!(
        crash.message.contains("is longer than"),
        "{}",
        crash.message
    );
    assert!(
        check_capped(
            &path,
            &index,
            IndexKind::Bai,
            &dictionary(),
            bytes.len() as u64
        )
        .is_ok()
    );
    assert_eq!(MAX_INDEX_BYTES, 1 << 30);
}

#[test]
fn a_bin_past_the_reference_is_an_array_index_message() {
    let scratch = Scratch::new("bin_past");
    let (path, _) = forged(&scratch);
    let index = scratch.0.join("x.bai");
    // chr1 of 1000 bases: bins 0 to 4681 + (1000 >> 14) = 4681.
    let mut bytes = one_chunk_bai(0, 0);
    bytes[12..16].copy_from_slice(&4682u32.to_le_bytes());
    std::fs::write(&index, &bytes).expect("index");
    assert_eq!(
        check(&path, &index, IndexKind::Bai, &dictionary()).expect("no crash"),
        Some("Index 4682 out of bounds for length 4682".to_owned())
    );
}

#[test]
fn chunk_text_is_chunk_to_string() {
    assert_eq!(
        chunk_text(11792 << 16 | 58094, 23444 << 16 | 58558),
        "11792:58094-23444:58558"
    );
}

/// A `.csi` of `depth` with one reference holding one chunk in `bin`, as BGZF.
fn one_chunk_csi(depth: i32, bin: u32, start: u64, end: u64) -> Vec<u8> {
    let mut raw = b"CSI\x01".to_vec();
    raw.extend_from_slice(&14i32.to_le_bytes()); // min_shift
    raw.extend_from_slice(&depth.to_le_bytes());
    raw.extend_from_slice(&0i32.to_le_bytes()); // l_aux
    raw.extend_from_slice(&1i32.to_le_bytes()); // n_ref
    raw.extend_from_slice(&1i32.to_le_bytes()); // n_bin
    raw.extend_from_slice(&bin.to_le_bytes());
    raw.extend_from_slice(&0u64.to_le_bytes()); // loffset
    raw.extend_from_slice(&1i32.to_le_bytes()); // n_chunk
    raw.extend_from_slice(&start.to_le_bytes());
    raw.extend_from_slice(&end.to_le_bytes());
    let mut out = Vec::new();
    crate::bgzf_copy::write_blocks(&mut out, &raw, 6).expect("BGZF");
    out
}

#[test]
fn a_deep_csi_walks_its_leaf_bins_past_37448() {
    let scratch = Scratch::new("deep_csi");
    let (path, start) = forged(&scratch);
    let index = scratch.0.join("x.csi");
    // Depth 6: the leaf bins start at (8^6 - 1) / 7 = 37449.
    for bin in [37449u32, 37449 + 4681] {
        std::fs::write(&index, one_chunk_csi(6, bin, start, start + (1 << 16))).expect("index");
        let message = check(&path, &index, IndexKind::Csi, &dictionary()).expect("no crash");
        assert!(
            message
                .as_deref()
                .is_some_and(|m| m.starts_with("Premature EOF. Expected 2147483360")),
            "bin {bin}: {message:?}"
        );
    }
    // A `.bai` never reads a chunk of a bin past 37448.
    let bai = scratch.0.join("x.bai");
    let mut bytes = one_chunk_bai(start, start + (1 << 16));
    bytes[12..16].copy_from_slice(&37449u32.to_le_bytes());
    std::fs::write(&bai, &bytes).expect("index");
    let length = Dictionary {
        names: vec!["chr1".to_owned()],
        lengths: vec![i32::MAX],
    };
    assert_eq!(
        check(&path, &bai, IndexKind::Bai, &length).expect("no crash"),
        None
    );
}
