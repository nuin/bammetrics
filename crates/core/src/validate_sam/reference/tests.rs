//! The reference walker against `ReferenceSequenceFileWalker.get`, and the NM
//! and dictionary checks against Picard 3.5.0's reports of the corpus.

use std::path::{Path, PathBuf};

use super::Walker;
use crate::indexed_fasta::testing::{scratch, write_fasta};
use crate::validate_sam::run_cli;
use crate::validate_sam::tests::assert_corpus;

const A: &[u8] = b"ACGTACGTAC";
const B: &[u8] = b"ggggcccc";
const C: &[u8] = b"TTTT";

/// A FASTA of three contigs with its `.fai` and `.dict`.
fn fasta(test: &str) -> (PathBuf, PathBuf) {
    let dir = scratch(&format!("validate-sam-{test}"));
    let path = write_fasta(&dir, "ref.fa", &[("a", A), ("b", B), ("c", C)], 4, "\n");
    (dir, path)
}

fn message(walker: &mut Walker, index: i32) -> (String, bool) {
    let crash = walker.get(index).expect_err("a throw");
    (crash.message, crash.swallowable)
}

#[test]
fn walker_by_dictionary() {
    let (dir, path) = fasta("by_dict");
    let mut walker = Walker::open(&path).expect("opened");
    assert!(walker.dictionary().is_some());
    assert_eq!(walker.get(0).expect("a"), A);
    assert_eq!(walker.get(0).expect("held"), A);
    // Bases as stored: case kept.
    assert_eq!(walker.get(1).expect("b"), B);
    assert_eq!(
        message(&mut walker, 0),
        (
            "Requesting earlier reference sequence: 0 < 1".to_owned(),
            true
        )
    );
    // The throw keeps the contig held.
    assert_eq!(walker.get(1).expect("still held"), B);
    let source = crate::java::absolute_path(&path);
    assert_eq!(
        message(&mut walker, 7),
        (
            format!("Reference sequence (7) not found in {source}"),
            true
        )
    );
    // Nothing held after a contig not found: no backward check.
    assert_eq!(walker.get(0).expect("a again"), A);
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn get_minus_one() {
    // `getSequence(-1)` is null: not found when nothing is held, earlier
    // once a contig is.
    let (dir, path) = fasta("minus_one");
    let mut walker = Walker::open(&path).expect("opened");
    let source = crate::java::absolute_path(&path);
    assert_eq!(
        message(&mut walker, -1),
        (
            format!("Reference sequence (-1) not found in {source}"),
            true
        )
    );
    walker.get(2).expect("c");
    assert_eq!(
        message(&mut walker, -1).0,
        "Requesting earlier reference sequence: -1 < 2"
    );
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn nodict_by_fai_position() {
    // Without a `.dict`, `nextSequence` reads the `.fai` entries in order,
    // and the last one read stays held even when it is not the one asked.
    let (dir, path) = fasta("nodict");
    std::fs::remove_file(dir.join("ref.dict")).expect("no .dict");
    let mut walker = Walker::open(&path).expect("opened");
    assert!(walker.dictionary().is_none());
    let source = crate::java::absolute_path(&path);
    assert_eq!(
        message(&mut walker, -1).0,
        format!("Reference sequence (-1) not found in {source}")
    );
    assert_eq!(walker.get(0).expect("a, held"), A);
    assert_eq!(walker.get(2).expect("c"), C);
    // Past the last entry: nothing held, and `nextSequence` stays at the end.
    assert!(
        message(&mut walker, 3)
            .0
            .starts_with("Reference sequence (3)")
    );
    assert!(
        message(&mut walker, 2)
            .0
            .starts_with("Reference sequence (2)")
    );
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn unindexed_refused() {
    let (dir, path) = fasta("unindexed");
    let fai = crate::indexed_fasta::fai_path(&path);
    std::fs::remove_file(&fai).expect("no .fai");
    let bam = dir.join("in.bam");
    crate::validate_sam::testing::RawBam::new(
        "@HD\tVN:1.6\n@SQ\tSN:a\tLN:10\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n",
        &[("a", 10)],
    )
    .write(&bam)
    .expect("BAM");
    let args = [
        format!("I={}", bam.display()),
        format!("R={}", path.display()),
    ];
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(run_cli(&args, &mut out, &mut err, "validate_sam: "), 1);
    assert_eq!(out, b"");
    assert_eq!(
        String::from_utf8(err).expect("UTF-8"),
        format!(
            "validate_sam: REFERENCE_SEQUENCE needs an index: {} not found\n",
            fai.display()
        )
    );
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn output_may_not_be_the_reference() {
    let (dir, path) = fasta("output");
    let bam = dir.join("in.bam");
    crate::validate_sam::testing::RawBam::new(
        "@HD\tVN:1.6\n@SQ\tSN:a\tLN:10\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n",
        &[("a", 10)],
    )
    .write(&bam)
    .expect("BAM");
    let before = std::fs::read(Path::new(&path)).expect("FASTA");
    for output in [path.clone(), crate::indexed_fasta::fai_path(&path)] {
        let args = [
            format!("I={}", bam.display()),
            format!("R={}", path.display()),
            format!("O={}", output.display()),
        ];
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(
            run_cli(&args, &mut out, &mut err, "validate_sam: "),
            1,
            "{}",
            output.display()
        );
    }
    assert_eq!(std::fs::read(&path).expect("FASTA"), before);
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn nm_rows() {
    // INVALID_TAG_NM: a wrong tag, a base mismatch, an insertion, a float
    // tag truncated (BAM and SAM text), the `.fai` position without a
    // `.dict`; clean with the reference.
    assert_corpus(&[
        "r_nm_wrong@ref",
        "r_nm_mismatch_base@ref",
        "r_nm_with_indel@ref",
        "r_nm_float@ref",
        "s_nm_float@ref",
        "r_nm_wrong@ref_nodict",
        "h_clean@ref",
        "s_clean@ref",
        "s_no_nm@ref",
        "r_nm_type_z@ref",
    ]);
}

#[test]
fn bisulfite_forward_and_reverse() {
    assert_corpus(&[
        "r_nm_bisulfite@ref",
        "r_nm_bisulfite@ref_bis",
        "r_nm_bisulfite_rev@ref",
        "r_nm_bisulfite_rev@ref_bis",
    ]);
}

#[test]
fn bisulfite_keeps_c_to_a() {
    assert_corpus(&["r_nm_mismatch_base@ref_bis"]);
}

#[test]
fn walker_back_unsorted_crash() {
    // Record 1's line, then the backward request ends the run (-1).
    assert_corpus(&["r_nm_walker_back@ref", "r_nm_type_z_out_of_order@ref"]);
}

#[test]
fn walker_back_coordinate_swallowed() {
    assert_corpus(&["r_nm_walker_back_coord@ref"]);
}

#[test]
fn reference_longer_mismatch() {
    // MISMATCH_FILE_SEQ_DICT from the reference's `.dict`.
    assert_corpus(&["h_clean@ref_long", "r_nm_wrong@ref_long"]);
}

#[test]
fn r_all_steps_with_ref() {
    assert_corpus(&["r_all_steps@ref"]);
}

/// The `.fai` of `fasta(test)` rewritten with contig `a` at `length`, and
/// no `.dict`, whose lengths would refuse the `.fai` at open.
fn forged(test: &str, length: u64) -> (PathBuf, PathBuf) {
    let (dir, path) = fasta(test);
    let fai = crate::indexed_fasta::fai_path(&path);
    let text = std::fs::read_to_string(&fai).expect(".fai");
    let rest: Vec<&str> = text.lines().skip(1).collect();
    std::fs::write(
        &fai,
        format!("a\t{length}\t15\t4\t5\n{}\n", rest.join("\n")),
    )
    .expect(".fai");
    for entry in std::fs::read_dir(&dir).expect("dir").flatten() {
        if entry.path().extension().is_some_and(|e| e == "dict") {
            std::fs::remove_file(entry.path()).expect("no .dict");
        }
    }
    (dir, path)
}

#[test]
fn forged_fai_length_fails_without_a_reserve() {
    // 10^15 bases: reserved whole, the allocation aborts the process.
    let (dir, path) = forged("forged_huge", 1_000_000_000_000_000);
    let mut walker = Walker::open(&path).expect("opened");
    assert!(walker.dictionary().is_none());
    let crash = walker.get(0).expect_err("refused");
    assert!(
        crash.message.contains("longer than a Java array holds"),
        "{}",
        crash.message
    );
    let _ = std::fs::remove_dir_all(dir);

    // Under `i32::MAX` but past the file: the FASTA ends first.
    let (dir, path) = forged("forged_long", 2_000_000_000);
    let mut walker = Walker::open(&path).expect("opened");
    let crash = walker.get(0).expect_err("refused");
    assert!(
        crash.message.contains("the FASTA ends before"),
        "{}",
        crash.message
    );
    let _ = std::fs::remove_dir_all(dir);
}
