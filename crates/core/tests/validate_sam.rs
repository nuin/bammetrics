//! The JVM-free gate of ValidateSamFile part 1 (wave W29, ruling R32): every
//! `wave = 29` case of `tests/data/validate_sam/cases.tsv` with Picard 3.5.0's
//! report in `expected/` runs through `validate_sam::run_cli` in both modes;
//! standard output must equal Picard's `OUTPUT` file byte for byte (the file
//! URI written as `<uri>` there) and the exit status Picard's `doWork` return
//! (-1 as 255). `wave = 30` cases need rules of W30 and are skipped.
//!
//! [`ENABLED`] lists the cases task by task as their rules landed;
//! `every_wave_29_case` runs every `wave = 29` case of the table.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use bammetrics_core::create_sequence_dictionary::file_uri;
use bammetrics_core::validate_sam::run_cli;

/// The cases the framework, the reader and the rules built so far reproduce:
/// the reader's ends and crashes, the clean cases, which hold every rule to
/// printing nothing where Picard prints nothing, and the `isValid` and quality
/// cases.
const ENABLED: &[&str] = &[
    "clean_unpaired",
    "clean_unmapped",
    "clean_pair",
    "unmapped_with_cigar",
    "mapq_255",
    "cigar_soft_clip_inside_hard_ok",
    "cigar_soft_one_from_both_ends_ok",
    "cigar_insertion_then_deletion",
    "mate_cigar_matches",
    "mate_cigar_unpaired",
    "mate_secondary_skipped",
    "ref_id_out_of_range",
    "ref_id_out_of_range_second",
    "mate_ref_id_out_of_range",
    "block_size_too_small",
    "quality_format_high",
    "no_eof_block",
    "truncated_block",
    "truncated_record",
    "x_truncated_last_block",
    "x_truncated_middle_block",
    "x_bad_crc",
    "x_block_size_after_one",
    "x_block_size_after_three",
    "x_cut_record_after_one",
    "x_quality_93",
    "x_quality_mixed_low",
    "x_wrong_bin",
    "x_paired_unmapped_both_unplaced",
    "x_mate_unmapped_pair_ok",
    "x_insert_size_max_int",
    "y_qns_after_100_clean",
    "y_negative_pos",
    "flag_bad_then_short",
    // Task 4: `isValid`, the quality detector and `QUALITY_NOT_STORED`.
    "flag_proper_pair_unpaired",
    "flag_mate_unmapped_unpaired",
    "flag_mate_neg_strand_unpaired",
    "flag_first_of_pair_unpaired",
    "flag_second_of_pair_unpaired",
    "flag_all_unpaired_bits",
    "mate_ref_index_unpaired",
    "mate_ref_index_unpaired_with_pos",
    "unaligned_mate_start_unpaired",
    "insert_size_min_int",
    "unmapped_secondary",
    "unmapped_supplementary",
    "unmapped_mapq",
    "unmapped_all_three",
    "unmapped_start_without_ref",
    "unmapped_placed_past_end",
    "mapped_no_cigar",
    "mapped_no_ref",
    "mapped_no_ref_with_pos",
    "mapped_pos_zero",
    "cigar_seq_length",
    "qual_missing",
    "qual_first_ff_only",
    "empty_read_mapped",
    "empty_read_unmapped",
    "cigar_bad_op_code_with_seq",
    "record_numbers",
    "quality_not_stored_cap",
    "max_output_reached",
    "x_quality_94",
    "x_quality_100",
    "x_quality_200",
    "x_many_in_one_unmapped",
    "x_empty_name",
    "x_star_name",
    "y_qns_after_99_clean",
    "y_qual_0x80",
    "y_qual_ff_second",
    "y_unmapped_bad_cigar_seq_len",
    "y_negative_pos_unmapped",
    "crash_flag_then_bad_op",
    "crash_quality_94_second",
    "crash_tag_type",
    "name_length_zero_tag_after",
    // Task 5: the CIGAR, mate CIGAR and pair rules.
    "mapped_mate_without_mate_ref",
    "paired_not_first_or_second",
    "mate_start_nonzero_mate_ref_star",
    "mate_start_zero_mate_ref_set",
    "mate_start_past_mate_ref_end",
    "mapped_past_end",
    "cigar_zero_length",
    "cigar_hard_clip_middle",
    "cigar_soft_clip_second",
    "cigar_soft_clip_second_last",
    "cigar_soft_clip_middle",
    "cigar_pad_end",
    "cigar_pad_not_between_real",
    "cigar_no_real_operator",
    "cigar_adjacent_insertions",
    "cigar_adjacent_deletions",
    "cigar_three_insertions",
    "cigar_maps_off_reference",
    "cigar_bad_op_code_empty_seq",
    "cigar_two_errors",
    "mismatch_mate_start",
    "mismatch_mate_neg_strand",
    "mismatch_mate_unmapped",
    "mismatch_mate_cigar",
    "mate_cigar_mate_unmapped",
    "mate_cigar_invalid_ops",
    "mate_cigar_off_reference",
    "mate_cigar_unparsable",
    "mates_both_first",
    "mates_both_second",
    "mate_not_found",
    "mate_not_found_order",
    "mate_three_records",
    "mate_neg_and_start",
    "mismatch_mate_ref_index",
    "mismatch_mate_ref_index_coord",
    "mate_not_found_coord",
    "x_mate_cigar_off_reference",
    "x_mate_cigar_off_reference_lone",
    "x_mate_cigar_no_real_op",
    "x_mate_cigar_star",
    "x_max_output_with_mates",
    "y_negative_mate_pos",
    "crash_cspi_put_twice",
    "mate_not_found_unmatched3",
    "name_length_zero_cigar_after",
];

/// The `wave = 30` cases: their Picard output holds a line of a W30 rule.
const WAVE_30: &[&str] = &[
    "empty_dictionary_mapped",
    "no_hd_no_rg",
    "x_many_in_one_record",
    "y_no_nm",
    "y_no_nm_bad_cigar",
];

fn corpus() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/validate_sam")
}

struct Case {
    name: String,
    wave: u32,
}

fn cases() -> Vec<Case> {
    let text = std::fs::read_to_string(corpus().join("cases.tsv")).expect("cases.tsv");
    text.lines()
        .skip(1)
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().expect("case").to_owned();
            let wave = fields.next().expect("wave").parse().expect("a wave number");
            Case { name, wave }
        })
        .collect()
}

/// `expected/codes.tsv`: Picard's `doWork` return by `case.MODE`, -1 as 255.
fn codes() -> HashMap<String, i32> {
    let text =
        std::fs::read_to_string(corpus().join("expected/codes.tsv")).expect("expected/codes.tsv");
    text.lines()
        .map(|line| {
            let (key, code) = line.split_once('\t').expect("key and code");
            let code: i32 = code.parse().expect("a code");
            (key.to_owned(), if code == -1 { 255 } else { code })
        })
        .collect()
}

/// The differences of one case in both modes, empty when it matches Picard.
/// `None` when the case has no expected report.
fn check(name: &str, codes: &HashMap<String, i32>) -> Option<Vec<String>> {
    let bam = std::path::absolute(corpus().join(format!("{name}.bam"))).expect("absolute path");
    let uri = file_uri(&bam).expect("URI");
    let mut problems = Vec::new();
    for mode in ["VERBOSE", "SUMMARY"] {
        let expected = corpus().join(format!("expected/{name}.{mode}.txt"));
        let expected = std::fs::read_to_string(&expected)
            .ok()?
            .replace("<uri>", &uri);
        let code = *codes.get(&format!("{name}.{mode}"))?;
        let mut stdout = Vec::new();
        let mut stderr = Vec::new();
        let args = [format!("I={}", bam.display()), format!("MODE={mode}")];
        let status = run_cli(&args, &mut stdout, &mut stderr);
        let stdout = String::from_utf8_lossy(&stdout);
        if stdout != expected || status != code {
            problems.push(format!(
                "{name} {mode}: status {status} (Picard {code})\n--- bammetrics\n{stdout}--- Picard\n{expected}--- stderr\n{}",
                String::from_utf8_lossy(&stderr)
            ));
        }
    }
    Some(problems)
}

fn run_cases(names: &[&str]) {
    let codes = codes();
    let mut problems = Vec::new();
    for name in names {
        match check(name, &codes) {
            Some(found) => problems.extend(found),
            None => problems.push(format!("{name}: no expected report")),
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

#[test]
fn enabled_cases_equal_picard() {
    let known: Vec<String> = cases().into_iter().map(|c| c.name).collect();
    for name in ENABLED {
        assert!(
            known.iter().any(|k| k == name),
            "{name} is not in cases.tsv"
        );
    }
    run_cases(ENABLED);
}

#[test]
fn wave_30_cases_are_skipped() {
    let mut wave_30: Vec<String> = cases()
        .into_iter()
        .filter(|c| c.wave == 30)
        .map(|c| c.name)
        .collect();
    wave_30.sort();
    assert_eq!(
        wave_30, WAVE_30,
        "skipped: their reports need the W30 rules"
    );
    for name in WAVE_30 {
        assert!(!ENABLED.contains(name), "{name} needs W30");
    }
}

#[test]
fn every_wave_29_case() {
    let names: Vec<String> = cases()
        .into_iter()
        .filter(|c| c.wave == 29)
        .map(|c| c.name)
        .collect();
    let codes = codes();
    let mut problems = Vec::new();
    let mut passed = 0;
    for name in &names {
        match check(name, &codes) {
            Some(found) if found.is_empty() => passed += 1,
            Some(found) => problems.push(format!("{name}: {}", found.len())),
            None => problems.push(format!("{name}: no expected report")),
        }
    }
    assert!(
        problems.is_empty(),
        "{passed} of {} cases equal Picard; differing:\n{}",
        names.len(),
        problems.join("\n")
    );
}
