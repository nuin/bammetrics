//! The JVM-free gate of ValidateSamFile (waves W29 and W30): every case of
//! `tests/data/validate_sam/cases.tsv` with Picard 3.5.0's report in
//! `expected/` runs through `validate_sam::run_cli` in both modes, on its
//! `input` under its `args` (a file name after `=` is a file of the corpus);
//! standard output must equal Picard's `OUTPUT` file byte for byte (the file
//! URI written as `<uri>`, the file path as `<path>` and an array hash as
//! `[I@<hash>` there) and the exit status Picard's `doWork` return (-1 as 255).
//!
//! [`ENABLED`] lists the wave 29 cases task by task as their rules landed;
//! `every_wave_29_case` runs every `wave = 29` case of the table.
//! `every_wave_30_case` runs every `wave = 30` case that has an expected
//! report and is not in [`IGNORED_UNTIL`], which names the task of W30 that
//! enables each case; a case with no expected report (the six cases added in
//! W30 before their Picard run) is listed as skipped, not failed.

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

/// The `wave = 30` cases and the task of wave W30 that enables each: the header,
/// read-group and program-record rules (2), the sort-order and tag rules (3), SAM text
/// input and the reference checks (4). A task removes its rows when its rules land.
const IGNORED_UNTIL: &[(&str, u8)] = &[
    ("empty_dictionary_mapped", 2),
    ("no_hd_no_rg", 2),
    ("x_many_in_one_record", 2),
    ("y_no_nm", 3),
    ("y_no_nm_bad_cigar", 3),
    ("h_clean", 2),
    ("h_unrecognized_type", 2),
    ("h_unrecognized_lower", 2),
    ("h_poorly_formatted", 2),
    ("h_trailing_tab", 2),
    ("h_multiply_defined", 2),
    ("h_same_value_twice", 2),
    ("h_invalid_key", 2),
    ("h_one_char_key", 2),
    ("h_colon_in_value", 2),
    ("h_sq_missing_ln", 2),
    ("h_sq_missing_sn", 2),
    ("h_rg_missing_id", 2),
    ("h_rg_missing_sm", 2),
    ("h_pg_missing_id", 2),
    ("h_hd_missing_vn", 2),
    ("h_hd_vn_bad", 2),
    ("h_hd_vn_empty", 2),
    ("h_no_hd", 2),
    ("h_so_bad", 2),
    ("h_go_bad", 2),
    ("h_pi_bad", 2),
    ("h_dt_bad", 2),
    ("h_dt_good", 2),
    ("h_long_ref", 2),
    ("h_long_ref_edge", 2),
    ("h_long_ref_two", 2),
    ("h_no_rg", 2),
    ("h_dup_rg", 2),
    ("h_dup_rg_three", 2),
    ("h_rg_no_pl", 2),
    ("h_rg_pl_empty", 2),
    ("h_rg_pl_bad", 2),
    ("h_rg_pl_lower", 2),
    ("h_dup_pg", 2),
    ("h_dup_pg_two_rgs", 2),
    ("h_many", 2),
    ("h_then_record", 2),
    ("h_text_dict_empty_binary_one", 2),
    ("h_line_three_errors", 2),
    ("h_sq_ln_text", 2),
    ("h_sq_ln_negative", 2),
    ("h_text_binary_name_differs", 2),
    ("h_no_eof_and_header", 2),
    ("h_long_ref_alt_order", 2),
    ("r_rg_not_found", 2),
    ("r_rg_missing", 2),
    ("r_rg_missing_unmapped", 2),
    ("r_rg_int", 2),
    ("r_order_coord", 3),
    ("r_order_coord_unmapped_first", 3),
    ("r_order_coord_three", 3),
    ("r_order_qname", 3),
    ("r_order_qname_natural", 3),
    ("r_order_unknown", 3),
    ("r_order_so_bogus", 3),
    ("r_order_duplicate", 3),
    ("r_order_duplicate_unscored", 3),
    ("r_nm_wrong", 3),
    ("r_nm_mismatch_base", 3),
    ("r_nm_bisulfite", 3),
    ("r_nm_bisulfite_rev", 3),
    ("r_nm_type_z", 3),
    ("r_nm_unmapped_none", 3),
    ("r_nm_with_indel", 3),
    ("r_e2_len", 3),
    ("r_e2_equal", 3),
    ("r_e2_no_call", 3),
    ("r_e2_lower", 3),
    ("r_e2_short_equal", 3),
    ("r_u2_len", 3),
    ("r_tag_too_large", 3),
    ("r_tag_max_int", 3),
    ("r_dup_tag", 3),
    ("r_dup_tag_three", 3),
    ("r_dup_rg_tag", 2),
    ("r_cg_z", 3),
    ("r_cg_b", 3),
    ("r_all_steps", 3),
    ("r_nm_type_z_out_of_order", 3),
    ("r_nm_walker_back", 3),
    ("r_nm_walker_back_coord", 3),
    ("r_rg_no_header_rgs", 2),
    ("r_nm_too_large", 3),
    ("r_nm_float", 3),
    ("r_nm_mapped_star@ref", 4),
    ("s_clean", 4),
    ("s_header_errors", 4),
    ("s_header_line_numbers", 4),
    ("s_mapq_300", 4),
    ("s_unknown_rname", 4),
    ("s_unknown_mate_rname", 4),
    ("s_qual_short", 4),
    ("s_not_enough_fields_first", 4),
    ("s_not_enough_fields_third", 4),
    ("s_bad_pos", 4),
    ("s_bad_flag", 4),
    ("s_dup_tag", 4),
    ("s_tag_too_large", 4),
    ("s_cg_z", 4),
    ("s_cg_b", 4),
    ("s_bad_tag", 4),
    ("s_rg_not_found", 4),
    ("s_unknown_rname_second", 4),
    ("s_no_nm", 4),
    ("s_crlf", 4),
    ("s_header_only", 4),
    ("s_dup_pg", 4),
    ("s_order_coord2", 4),
    ("s_empty_dict_mapped", 4),
    ("s_tag_too_small", 4),
    ("s_header_after_co_errors", 4),
    ("s_order_coord", 4),
    ("s_order_qname", 4),
    ("s_e2_u2", 4),
    ("s_nm_float", 4),
    ("s_gz_header_errors", 4),
    ("s_bgzf_header_errors", 4),
    ("s_gz_truncated", 4),
    ("h_clean@ref", 4),
    ("h_clean@ref_long", 4),
    ("r_nm_wrong@ref", 4),
    ("r_nm_wrong@ref_long", 4),
    ("r_nm_wrong@ref_nodict", 4),
    ("r_nm_mismatch_base@ref", 4),
    ("r_nm_mismatch_base@ref_bis", 4),
    ("r_nm_bisulfite@ref", 4),
    ("r_nm_bisulfite@ref_bis", 4),
    ("r_nm_bisulfite_rev@ref", 4),
    ("r_nm_bisulfite_rev@ref_bis", 4),
    ("r_nm_type_z@ref", 4),
    ("r_nm_with_indel@ref", 4),
    ("r_all_steps@ref", 4),
    ("s_clean@ref", 4),
    ("s_no_nm@ref", 4),
    ("s_nm_float@ref", 4),
    ("r_nm_float@ref", 4),
    ("h_many@mo2", 2),
    ("r_nm_walker_back@ref", 4),
    ("r_nm_walker_back_coord@ref", 4),
    ("r_nm_type_z_out_of_order@ref", 4),
];

fn corpus() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/validate_sam")
}

struct Case {
    name: String,
    wave: u32,
    input: String,
    args: Vec<String>,
}

fn cases() -> Vec<Case> {
    let text = std::fs::read_to_string(corpus().join("cases.tsv")).expect("cases.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("case\twave\tinput\targs\trules\tnote"),
        "cases.tsv columns"
    );
    lines
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().expect("case").to_owned();
            let wave = fields.next().expect("wave").parse().expect("a wave number");
            let input = fields.next().expect("input").to_owned();
            let args = fields
                .next()
                .expect("args")
                .split_whitespace()
                .map(str::to_owned)
                .collect();
            Case {
                name,
                wave,
                input,
                args,
            }
        })
        .collect()
}

/// The argument as the example takes it: the value of `KEY=value` that names a
/// file of the corpus becomes its absolute path.
fn resolve(arg: &str) -> String {
    match arg.split_once('=') {
        Some((key, value)) if corpus().join(value).is_file() => {
            let path = std::path::absolute(corpus().join(value)).expect("absolute path");
            format!("{key}={}", path.display())
        }
        _ => arg.to_owned(),
    }
}

/// `text` with the hexadecimal hash after each `[I@` written as `<hash>`: the
/// identity hash of a Java `int[]` differs from run to run.
fn mask_hash(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.find("[I@") {
        out.push_str(&rest[..at + 3]);
        rest = &rest[at + 3..];
        let digits = rest
            .find(|c: char| !c.is_ascii_hexdigit())
            .unwrap_or(rest.len());
        if digits > 0 {
            out.push_str("<hash>");
        }
        rest = &rest[digits..];
    }
    out.push_str(rest);
    out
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
fn check(case: &Case, codes: &HashMap<String, i32>) -> Option<Vec<String>> {
    let name = &case.name;
    let input = std::path::absolute(corpus().join(&case.input)).expect("absolute path");
    let uri = file_uri(&input).expect("URI");
    let mut problems = Vec::new();
    for mode in ["VERBOSE", "SUMMARY"] {
        let expected = corpus().join(format!("expected/{name}.{mode}.txt"));
        let expected = std::fs::read_to_string(&expected)
            .ok()?
            .replace("<uri>", &uri)
            .replace("<path>", &input.display().to_string());
        let code = *codes.get(&format!("{name}.{mode}"))?;
        let mut stdout = Vec::new();
        let mut stderr = Vec::new();
        let mut args = vec![format!("I={}", input.display()), format!("MODE={mode}")];
        args.extend(case.args.iter().map(|arg| resolve(arg)));
        let status = run_cli(&args, &mut stdout, &mut stderr);
        let stdout = mask_hash(&String::from_utf8_lossy(&stdout));
        let expected = mask_hash(&expected);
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
    let all = cases();
    let codes = codes();
    let mut problems = Vec::new();
    for name in names {
        let case = all.iter().find(|c| c.name == *name);
        match case.and_then(|case| check(case, &codes)) {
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
fn every_wave_29_case() {
    let wave_29: Vec<Case> = cases().into_iter().filter(|c| c.wave == 29).collect();
    let codes = codes();
    let mut problems = Vec::new();
    let mut passed = 0;
    for case in &wave_29 {
        match check(case, &codes) {
            Some(found) if found.is_empty() => passed += 1,
            Some(found) => problems.push(format!("{}: {}", case.name, found.len())),
            None => problems.push(format!("{}: no expected report", case.name)),
        }
    }
    assert!(
        problems.is_empty(),
        "{passed} of {} cases equal Picard; differing:\n{}",
        wave_29.len(),
        problems.join("\n")
    );
}

#[test]
fn ignored_until_lists_every_wave_30_case() {
    let wave_30: Vec<String> = cases()
        .into_iter()
        .filter(|c| c.wave == 30)
        .map(|c| c.name)
        .collect();
    let mut listed: Vec<&str> = IGNORED_UNTIL.iter().map(|(name, _)| *name).collect();
    for (name, task) in IGNORED_UNTIL {
        assert!((2..=4).contains(task), "{name}: task {task}");
        assert!(wave_30.iter().any(|w| w == name), "{name} is not wave 30");
    }
    listed.sort_unstable();
    listed.dedup();
    assert_eq!(listed.len(), IGNORED_UNTIL.len(), "a case twice");
}

#[test]
fn every_wave_30_case() {
    let wave_30: Vec<Case> = cases().into_iter().filter(|c| c.wave == 30).collect();
    assert_eq!(wave_30.len(), 146, "the wave 30 rows");
    let codes = codes();
    let mut problems = Vec::new();
    let (mut passed, mut ignored, mut skipped) = (0, 0, 0);
    for case in &wave_30 {
        if IGNORED_UNTIL.iter().any(|(name, _)| *name == case.name) {
            ignored += 1;
            continue;
        }
        match check(case, &codes) {
            Some(found) if found.is_empty() => passed += 1,
            Some(found) => problems.push(format!("{}: {}", case.name, found.join("\n"))),
            None => {
                eprintln!("{}: no expected report, skipped", case.name);
                skipped += 1;
            }
        }
    }
    assert!(
        problems.is_empty(),
        "{passed} wave 30 cases equal Picard ({ignored} ignored until their task, {skipped} skipped); differing:\n{}",
        problems.join("\n")
    );
}
