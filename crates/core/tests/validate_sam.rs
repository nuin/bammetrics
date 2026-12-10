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
//! `every_wave_30_case` runs every `wave = 30` case; each has an expected report,
//! the six cases added in W30 included (their Picard outcomes are recorded in
//! `tests/concordance/test_validate_sam_file.py`). `every_wave_31_case` runs
//! every `wave = 31` case that is not in [`IGNORED_UNTIL`] (the CRAM and SAM text
//! rows until W31 task 2, the index and option rows until task 3; empty after
//! task 3). Inputs sit in `w31/<case>/`; `departures.tsv` lists the runs where
//! bammetrics differs from Picard on purpose: its exit status is the row's and
//! its standard output empty. A row with no expected report is skipped
//! ([`NEW_31`], until the Picard run of W31 task 5).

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

/// The `wave = 31` cases and the task of wave W31 that enables each: CRAM input and
/// SAM text (2), the index check and the options (3). A task removes its rows when its
/// rules land.
const IGNORED_UNTIL: &[(&str, u8)] = &[
    ("b_bai_bad_csi_ok", 3),
    ("b_bai_chunk_at_eof", 3),
    ("b_bai_chunk_end_zero", 3),
    ("b_bai_chunk_later_record", 3),
    ("b_bai_chunk_mid", 3),
    ("b_bai_chunk_not_block", 3),
    ("b_bai_chunk_past_eof", 3),
    ("b_bai_chunk_ref2", 3),
    ("b_bai_chunk_u1", 3),
    ("b_bai_chunk_u100", 3),
    ("b_bai_chunk_u12", 3),
    ("b_bai_chunk_u151", 3),
    ("b_bai_chunk_u2", 3),
    ("b_bai_chunk_u20", 3),
    ("b_bai_chunk_u3", 3),
    ("b_bai_chunk_u300", 3),
    ("b_bai_chunk_u33", 3),
    ("b_bai_chunk_u4", 3),
    ("b_bai_chunk_u5", 3),
    ("b_bai_chunk_u50", 3),
    ("b_bai_chunk_u6", 3),
    ("b_bai_chunk_u8", 3),
    ("b_bai_cut", 3),
    ("b_bai_empty", 3),
    ("b_bai_last_good", 3),
    ("b_bai_linear_mid", 3),
    ("b_bai_linear_past_eof", 3),
    ("b_bai_magic", 3),
    ("b_bai_nref_fewer", 3),
    ("b_bai_nref_more", 3),
    ("b_bai_other", 3),
    ("b_bambai_ok", 3),
    ("b_csi_chunk_mid", 3),
    ("b_csi_magic", 3),
    ("b_csi_ok", 3),
    ("b_empty_ref", 3),
    ("b_mate_start", 3),
    ("b_nm", 3),
    ("b_noindex", 3),
    ("b_ok", 3),
    ("b_record_err_bad_bai", 3),
    ("b_unmapped_mapq", 3),
    ("b_unpaired_mate", 3),
    ("b_unplaced_tail", 3),
    ("c_21", 2),
    ("c_31", 2),
    ("c_bai_beside", 2),
    ("c_cg", 2),
    ("c_crai_cut", 2),
    ("c_crai_gz_garbage", 2),
    ("c_crai_ok", 2),
    ("c_cut", 2),
    ("c_e2_len", 2),
    ("c_flip", 2),
    ("c_header_err", 2),
    ("c_mate_start", 2),
    ("c_mate_start_detached", 2),
    ("c_md5", 2),
    ("c_named_bam", 2),
    ("c_nm", 2),
    ("c_nm_embed_ref", 2),
    ("c_nm_no_ref", 2),
    ("c_nm_store", 2),
    ("c_no_eof", 2),
    ("c_no_rg_header", 2),
    ("c_ok", 2),
    ("c_ok_crai_bad", 2),
    ("c_order", 2),
    ("c_qual_star", 2),
    ("c_rg_missing", 2),
    ("c_rg_notfound", 2),
    ("c_tag_large", 2),
    ("c_unmapped_mapq", 2),
    ("c_unpaired_mate", 2),
    ("c_xcrai_bad", 2),
    ("s_sambai", 2),
    ("s_samcsi", 2),
    ("s_with_bai", 2),
    ("s_xbai", 2),
    ("b_bai_chunk_mid@vi_false", 3),
    ("b_bai_chunk_mid@less", 3),
    ("b_bai_chunk_mid@vi_false_only", 3),
    ("b_bai_chunk_mid@ivs_none_only", 3),
    ("b_bai_chunk_mid@ignore", 3),
    ("b_bai_chunk_mid@ignore_warnings", 3),
    ("b_bai_chunk_mid@vi_true_exh", 3),
    ("b_empty_ref@less", 3),
    ("b_record_err_bad_bai@mo1", 3),
    ("b_nm@ref", 3),
    ("c_ok@noref", 2),
    ("c_nm@bis", 2),
    ("c_ok@vi_false", 2),
    ("b_bai_magic_vf@vi_false", 3),
    ("c_nm_no_ref@noref", 2),
    ("c_nm_embed_ref@noref", 2),
    ("b_record_err_bad_bai@mo3", 3),
    ("b_record_err_bad_bai@mo2", 3),
    ("c_order@smv", 2),
    ("c_no_eof_small", 2),
    ("c_crai_unmapped", 2),
];

/// The wave 31 cases added before their Picard run: no expected report until task 5.
const NEW_31: &[&str] = &["c_no_eof_small", "c_crai_unmapped"];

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

struct Departure {
    case: String,
    mode: String,
    exit: i32,
    reason: String,
}

/// `departures.tsv`: the runs where bammetrics differs from Picard on purpose.
fn departures() -> Vec<Departure> {
    let text = std::fs::read_to_string(corpus().join("departures.tsv")).expect("departures.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("case\tmode\texit\treason"),
        "departures.tsv columns"
    );
    lines
        .map(|line| {
            let mut fields = line.split('\t');
            Departure {
                case: fields.next().expect("case").to_owned(),
                mode: fields.next().expect("mode").to_owned(),
                exit: fields
                    .next()
                    .expect("exit")
                    .parse()
                    .expect("an exit status"),
                reason: fields.next().expect("reason").to_owned(),
            }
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
fn check(case: &Case, codes: &HashMap<String, i32>) -> Option<Vec<String>> {
    let name = &case.name;
    let input = std::path::absolute(corpus().join(&case.input)).expect("absolute path");
    let uri = file_uri(&input).expect("URI");
    let mut problems = Vec::new();
    let departed = departures();
    for mode in ["VERBOSE", "SUMMARY"] {
        if let Some(departure) = departed.iter().find(|d| d.case == *name && d.mode == mode) {
            let mut stdout = Vec::new();
            let mut stderr = Vec::new();
            let mut args = vec![format!("I={}", input.display()), format!("MODE={mode}")];
            args.extend(case.args.iter().map(|arg| resolve(arg)));
            let status = run_cli(&args, &mut stdout, &mut stderr);
            if status != departure.exit || !stdout.is_empty() {
                problems.push(format!(
                    "{name} {mode}: status {status} (departure {}: {}), {} bytes on standard output\n--- stderr\n{}",
                    departure.exit,
                    departure.reason,
                    stdout.len(),
                    String::from_utf8_lossy(&stderr)
                ));
            }
            continue;
        }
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
fn every_wave_30_case() {
    let wave_30: Vec<Case> = cases().into_iter().filter(|c| c.wave == 30).collect();
    assert_eq!(wave_30.len(), 146, "the wave 30 rows");
    let codes = codes();
    let mut problems = Vec::new();
    let mut passed = 0;
    for case in &wave_30 {
        match check(case, &codes) {
            Some(found) if found.is_empty() => passed += 1,
            Some(found) => problems.push(format!("{}: {}", case.name, found.join("\n"))),
            None => problems.push(format!("{}: no expected report", case.name)),
        }
    }
    assert!(
        problems.is_empty(),
        "{passed} wave 30 cases equal Picard; differing:\n{}",
        problems.join("\n")
    );
}

#[test]
fn ignored_until_lists_every_wave_31_case() {
    let wave_31: Vec<String> = cases()
        .into_iter()
        .filter(|c| c.wave == 31)
        .map(|c| c.name)
        .collect();
    assert_eq!(wave_31.len(), 100, "the wave 31 rows");
    let mut listed: Vec<&str> = IGNORED_UNTIL.iter().map(|(name, _)| *name).collect();
    for (name, task) in IGNORED_UNTIL {
        assert!((2..=3).contains(task), "{name}: task {task}");
        assert!(wave_31.iter().any(|w| w == name), "{name} is not wave 31");
        assert_eq!(*task == 3, name.starts_with("b_"), "{name}: task {task}");
    }
    listed.sort_unstable();
    listed.dedup();
    assert_eq!(listed.len(), IGNORED_UNTIL.len(), "a case twice");
    for name in NEW_31 {
        assert!(wave_31.iter().any(|w| w == name), "{name} is not wave 31");
    }
}

#[test]
fn departures_name_wave_31_cases() {
    let all = cases();
    let departed = departures();
    assert_eq!(departed.len(), 2, "c_21 in both modes");
    for departure in &departed {
        let case = all
            .iter()
            .find(|c| c.name == departure.case)
            .expect("a case");
        assert_eq!(case.wave, 31, "{}", departure.case);
        assert!(!departure.reason.is_empty());
    }
}

#[test]
fn every_wave_31_case() {
    let wave_31: Vec<Case> = cases().into_iter().filter(|c| c.wave == 31).collect();
    assert_eq!(wave_31.len(), 100, "the wave 31 rows");
    let codes = codes();
    let mut problems = Vec::new();
    let (mut passed, mut ignored) = (0, 0);
    let mut skipped = Vec::new();
    for case in &wave_31 {
        if IGNORED_UNTIL.iter().any(|(name, _)| *name == case.name) {
            ignored += 1;
            continue;
        }
        match check(case, &codes) {
            Some(found) if found.is_empty() => passed += 1,
            Some(found) => problems.push(format!("{}: {}", case.name, found.join("\n"))),
            None => skipped.push(case.name.as_str()),
        }
    }
    for name in &skipped {
        assert!(NEW_31.contains(name), "{name}: no expected report");
    }
    assert!(
        problems.is_empty(),
        "{passed} wave 31 cases equal Picard ({ignored} ignored, {} skipped); differing:\n{}",
        skipped.len(),
        problems.join("\n")
    );
}
