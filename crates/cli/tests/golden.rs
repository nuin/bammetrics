//! The golden suite: every documented command form, run on the committed
//! fixtures (and on corpus BAM t1 when `tests/corpus/out` exists), with its
//! argv, exit code, stdout, stderr and every written file recorded under
//! `tests/golden/`. Any byte change fails. `UPDATE_GOLDEN=1` rewrites the
//! records; `BAMMETRICS_BIN` runs another binary against the same records.
//!
//! Commands run from the repository root. In an argument, a fixture name
//! from [`FIXTURES`] or [`T1_FIXTURES`] (`IS`, `REF`, `T1`, ...) stands for
//! its relative path, and `OUT` for a fresh directory per case, written
//! back as `OUT` in the record. The `Started on` header line is replaced by
//! a fixed text, because it carries the clock.

// One iterator chain over every case table nests one `Chain` type per table.
#![recursion_limit = "256"]

use std::fs;

#[path = "common/golden_cases.rs"]
mod golden_cases;
use golden_cases::*;

/// Compare (or rewrite) every case's record; one failure message per case
/// that differs.
fn check(cases: &[Case]) {
    let runs: Vec<(&Case, &[&[&str]])> = cases.iter().map(|case| (case, &[][..])).collect();
    check_runs(&runs);
}

/// [`check`] for cases that run after earlier commands.
fn check_runs(cases: &[(&Case, &[&[&str]])]) {
    let golden_dir = root().join("tests/golden");
    let update = std::env::var_os("UPDATE_GOLDEN").is_some();
    let mut failures = Vec::new();
    for (case, before) in cases {
        let actual = record_after(case, before);
        let path = golden_dir.join(format!("{}.txt", case.name));
        if update {
            fs::write(&path, &actual).expect("write golden");
            continue;
        }
        match fs::read_to_string(&path) {
            Ok(expected) if expected == actual => {}
            Ok(expected) => failures.push(format!(
                "{}: {}",
                case.name,
                first_difference(&expected, &actual)
            )),
            Err(_) => failures.push(format!(
                "{}: no record at {} (run `make golden-update`)",
                case.name,
                path.display()
            )),
        }
    }
    assert!(
        failures.is_empty(),
        "{} golden record(s) differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

fn first_difference(expected: &str, actual: &str) -> String {
    let mut expected_lines = expected.lines();
    let mut actual_lines = actual.lines();
    let mut number = 0;
    loop {
        number += 1;
        match (expected_lines.next(), actual_lines.next()) {
            (Some(e), Some(a)) if e == a => {}
            (e, a) => {
                return format!(
                    "line {number} expected {:?}, got {:?}",
                    e.unwrap_or("<end>"),
                    a.unwrap_or("<end>")
                );
            }
        }
    }
}

#[test]
fn documented_commands_on_the_fixtures() {
    for (_, path) in FIXTURES {
        assert!(root().join(path).exists(), "{path} is absent");
    }
    check(FIXTURE_CASES);
}

#[test]
fn documented_format_commands_on_the_fixtures() {
    check(FORMAT_CASES);
}

#[cfg(feature = "parquet")]
#[test]
fn documented_parquet_commands_on_the_fixtures() {
    check(PARQUET_CASES);
}

#[test]
fn documented_doctor_commands_on_the_fixtures() {
    check(DOCTOR_CASES);
}

#[test]
fn pdf_option_errors_on_the_fixtures() {
    check(PDF_OPTION_CASES);
}

#[test]
fn documented_record_edit_commands_on_the_fixtures() {
    check(RECORD_EDIT_CASES);
}

#[test]
fn documented_clean_sam_commands_on_the_fixtures() {
    check(CLEAN_SAM_CASES);
}

#[test]
fn documented_set_nm_commands_on_the_fixtures() {
    check(SET_NM_CASES);
}

#[test]
fn documented_read_group_commands_on_the_fixtures() {
    check(READ_GROUP_CASES);
}

#[test]
fn documented_revert_sam_commands_on_the_fixtures() {
    check(REVERT_SAM_CASES);
}

#[test]
fn documented_split_commands_on_the_fixtures() {
    check(SPLIT_CASES);
}

#[test]
fn documented_gather_and_checksum_commands_on_the_fixtures() {
    check(GATHER_CHECKSUM_CASES);
}

#[test]
fn documented_snvq_and_umi_commands_on_the_fixtures() {
    check(SNVQ_UMI_CASES);
}

#[test]
fn documented_rrbs_commands_on_the_fixtures() {
    check(RRBS_CASES);
}

#[test]
fn documented_arrays_commands_on_the_fixtures() {
    check(ARRAYS_CASES);
}

#[test]
fn documented_interval_list_tools_commands_on_the_fixtures() {
    check(INTERVAL_LIST_TOOLS_CASES);
}

#[test]
fn documented_interval_converter_commands_on_the_fixtures() {
    check(INTERVAL_CONVERT_CASES);
}

#[test]
fn documented_n_runs_and_panel_commands_on_the_fixtures() {
    check(N_RUNS_CASES);
}

#[test]
fn documented_extract_sequences_commands_on_the_fixtures() {
    check(EXTRACT_CASES);
}

#[test]
fn documented_normalize_fasta_commands_on_the_fixtures() {
    check(NORMALIZE_FASTA_CASES);
}

#[test]
fn documented_merge_and_reorder_commands_on_the_fixtures() {
    check(MERGE_REORDER_CASES);
}

#[test]
fn documented_fix_mate_and_filter_commands_on_the_fixtures() {
    check(MATE_FILTER_CASES);
}

#[test]
fn documented_downsample_commands_on_the_fixtures() {
    check(DOWNSAMPLE_CASES);
}

/// The W14 chain records: kept streams, qc as the last step, resume. The
/// qc step writes the verdict and report the `qc` verb writes for the same
/// taps; a resume that skips every step reads nothing.
#[test]
fn documented_chain_manifest_commands_on_the_fixtures() {
    check(CHAIN_MANIFEST_CASES);
    check_sequences(RESUME_CASES);
    // The qc step and the qc verb: one prefix, one date, the same taps.
    let (chain, qc) = (recorded("chain_qc_step"), recorded("qc_generic"));
    for extension in [
        "quality_yield_metrics",
        "alignment_summary_metrics",
        "insert_size_metrics",
        "duplicate_metrics",
        "verdict.json",
    ] {
        let name = format!("sample.{extension}");
        assert_eq!(file_in(&chain, &name), file_in(&qc, &name), "{name}");
    }
    let skipped = recorded("chain_resume_skips");
    assert!(skipped.contains("5 steps finished, 5 of them skipped by --resume"));
    let changed = recorded("chain_resume_option_change");
    for (step, verb) in [(1, "quality-yield"), (2, "mark-duplicates")] {
        assert!(
            changed.contains(&format!("step {step} ({verb}): skipped")),
            "{verb}"
        );
    }
}

#[test]
fn documented_materialize_commands_on_the_fixtures() {
    check(MATERIALIZE_CASES);
}

#[test]
fn documented_cram_output_commands_on_the_fixtures() {
    check(CRAM_WRITER_CASES);
}

#[test]
fn documented_vcf_writer_commands_on_the_fixtures() {
    check(VCF_WRITER_CASES);
}

#[test]
fn documented_vcf_tool_commands_on_the_fixtures() {
    check(VCF_TOOLS_CASES);
}

#[test]
fn documented_filter_vcf_commands_on_the_fixtures() {
    check(FILTER_VCF_CASES);
}

#[test]
fn documented_vcf_format_converter_commands_on_the_fixtures() {
    check(VCF_FORMAT_CONVERTER_CASES);
}

#[test]
fn documented_fix_vcf_header_commands_on_the_fixtures() {
    check(FIX_VCF_HEADER_CASES);
}

#[test]
fn documented_zcall_commands_on_the_fixtures() {
    check(ZCALL_CASES);
}

#[test]
fn documented_lift_over_commands_on_the_fixtures() {
    check(LIFT_OVER_CASES);
}

#[test]
fn documented_vcf_gather_commands_on_the_fixtures() {
    check(VCF_GATHER_CASES);
    check(MERGE_VCFS_CASES);
}

#[test]
fn documented_sort_vcf_commands_on_the_fixtures() {
    check(SORT_VCF_CASES);
}

#[test]
fn documented_liftover_vcf_commands_on_the_fixtures() {
    check(LIFTOVER_VCF_CASES);
}

#[test]
fn documented_sort_gff_commands_on_the_fixtures() {
    check(SORT_GFF_CASES);
}

#[test]
fn documented_fastq_to_sam_commands_on_the_fixtures() {
    check(FASTQ_TO_SAM_CASES);
}

#[test]
fn documented_sam_to_fastq_commands_on_the_fixtures() {
    check(SAM_TO_FASTQ_CASES);
}

#[test]
fn documented_bam_to_bfq_commands_on_the_fixtures() {
    check(BAM_TO_BFQ_CASES);
}

#[test]
fn documented_mark_illumina_adapters_commands_on_the_fixtures() {
    check(MARK_ILLUMINA_ADAPTERS_CASES);
}

#[test]
fn documented_merge_bam_alignment_commands_on_the_fixtures() {
    check(MERGE_BAM_ALIGNMENT_CASES);
}

#[test]
fn documented_mate_cigar_commands_on_the_fixtures() {
    check(MATE_CIGAR_CASES);
}

#[test]
fn documented_umi_aware_commands_on_the_fixtures() {
    check(UMI_AWARE_CASES);
}

#[test]
fn documented_replicate_commands_on_the_fixtures() {
    check(REPLICATE_CASES);
}

#[test]
fn documented_haplotype_map_commands_on_the_fixtures() {
    check(HAPLOTYPE_MAP_CASES);
}

#[test]
fn documented_check_fingerprint_commands_on_the_fixtures() {
    check(FINGERPRINT_CASES);
}

#[test]
fn documented_crosscheck_commands_on_the_fixtures() {
    check(CROSSCHECK_CASES);
}

#[test]
fn documented_crosscheck_read_group_commands_on_the_fixtures() {
    check(CROSSCHECK_RG_CASES);
}

#[test]
fn documented_cluster_crosscheck_commands_on_the_fixtures() {
    check(CLUSTER_CROSSCHECK_CASES);
}

#[test]
fn documented_extract_fingerprint_commands_on_the_fixtures() {
    check(EXTRACT_FINGERPRINT_CASES);
}

#[test]
fn documented_calculate_fingerprint_commands_on_the_fixtures() {
    check(CALCULATE_FINGERPRINT_CASES);
}

#[test]
fn documented_fastq_chain_commands_on_the_fixtures() {
    check(FASTQ_CHAIN_CASES);
}

#[test]
fn documented_find_mendelian_violations_commands_on_the_fixtures() {
    check(MENDELIAN_CASES);
}

#[test]
fn documented_combine_arrays_commands_on_the_fixtures() {
    check(COMBINE_ARRAYS_CASES);
}

#[test]
fn documented_sam_format_converter_commands_on_the_fixtures() {
    check(SAM_FORMAT_CONVERTER_CASES);
}

#[test]
fn documented_compare_and_terminator_commands_on_the_fixtures() {
    check(COMPARE_TERMINATOR_CASES);
    check(VALIDATE_SAM_CASES);
}

#[test]
fn documented_sam_error_commands_on_the_fixtures() {
    check(SAM_ERROR_CASES);
}

#[test]
fn documented_bait_designer_commands_on_the_fixtures() {
    check(BAIT_DESIGNER_CASES);
}

#[test]
fn documented_quality_yield_flow_commands_on_the_fixtures() {
    check(FLOW_CASES);
}

#[test]
fn documented_illumina_lane_commands_on_the_fixtures() {
    check(ILLUMINA_LANE_CASES);
}

#[test]
fn documented_check_illumina_commands_on_the_fixtures() {
    check(CHECK_ILLUMINA_CASES);
}

#[test]
fn documented_hiseqx_pf_fail_commands_on_the_fixtures() {
    check(HISEQX_PF_FAIL_CASES);
}

#[test]
fn documented_extract_barcodes_commands_on_the_fixtures() {
    check(EXTRACT_BARCODES_CASES);
}

#[test]
fn documented_basecalling_commands_on_the_fixtures() {
    check(BASECALLING_CASES);
}

#[test]
fn documented_basecalls_to_fastq_commands_on_the_fixtures() {
    check(BASECALLS_TO_FASTQ_CASES);
}

#[test]
fn documented_basecalls_to_sam_commands_on_the_fixtures() {
    check(BASECALLS_TO_SAM_CASES);
}

#[test]
fn documented_array_readers_commands_on_the_fixtures() {
    check(ARRAY_READERS_CASES);
}

#[test]
fn documented_array_vcf_adpc_commands_on_the_fixtures() {
    check(ARRAY_VCF_ADPC_CASES);
}

#[test]
fn documented_fastq_metrics_commands_on_the_fixtures() {
    check(FASTQ_METRICS_CASES);
}

#[test]
fn documented_vcf_qc_bench_commands_on_the_fixtures() {
    check(VCF_QC_BENCH_CASES);
}

#[test]
fn documented_identity_contamination_commands_on_the_fixtures() {
    check(IDENTITY_CONTAM_CASES);
}

#[test]
fn documented_relatedness_fragment_commands_on_the_fixtures() {
    check(RELATEDNESS_FRAGMENT_CASES);
}

#[test]
fn documented_cohort_report_commands_on_the_fixtures() {
    check(COHORT_REPORT_CASES);
}

/// `make golden` runs this with `--features pdf` and the test below without.
#[cfg(feature = "pdf")]
#[test]
fn documented_pdf_commands_on_the_fixtures() {
    check(PDF_CASES);
}

#[cfg(not(feature = "pdf"))]
#[test]
fn pdf_commands_without_the_feature() {
    check(NO_PDF_CASES);
}

/// The record of case `name`, as committed.
fn recorded(name: &str) -> String {
    let path = root().join("tests/golden").join(format!("{name}.txt"));
    fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// A record from its exit code on: stdout, stderr and every file.
fn result_of(record: &str) -> &str {
    &record[record.find("## exit\n").expect("an exit section")..]
}

/// The content of the file `name` in a record.
fn file_in<'a>(record: &'a str, name: &str) -> &'a str {
    let header = format!("## file {name}\n");
    let start = record
        .find(&header)
        .unwrap_or_else(|| panic!("no file {name} in the record"))
        + header.len();
    let end = record[start..]
        .find("\n## file ")
        .map_or(record.len(), |offset| start + offset + 1);
    &record[start..end]
}

/// The chain records, and what they prove about each other. The plan file
/// of a chain and its command line give the same exit code, the same text
/// and the same files, byte for byte (the clock line is `<time>` in every
/// record). A chain without a transform writes the four metrics files `qc`
/// writes for the same BAM and prefix.
#[test]
fn documented_chain_commands_on_the_fixtures() {
    check(CHAIN_CASES);
    for (from_file, from_line) in [
        ("chain_plan_file", "chain_mark_duplicates"),
        ("chain_taps_plan_file", "chain_taps_formats"),
        ("chain_dry_run_plan_file", "chain_dry_run"),
    ] {
        let (file, line) = (recorded(from_file), recorded(from_line));
        assert_eq!(result_of(&file), result_of(&line), "{from_file}");
        assert!(result_of(&file).starts_with("## exit\n0\n"), "{from_file}");
    }
    let written = recorded("chain_plan_file");
    assert!(written.contains("## file sample.marked.bam\n"));
    assert!(written.contains("## file sample.insert_size_metrics\n"));
    let (chain, qc) = (recorded("chain_taps"), recorded("qc_generic"));
    for extension in [
        "quality_yield_metrics",
        "alignment_summary_metrics",
        "insert_size_metrics",
        "duplicate_metrics",
    ] {
        let name = format!("sample.{extension}");
        let file = file_in(&chain, &name);
        assert_eq!(file, file_in(&qc, &name), "{name}");
        assert!(file.contains("## METRICS CLASS"), "{name}");
    }
}

/// The t1 records were written from one machine's bwa alignments, so a bwa
/// version difference on CI would fail them. They run only when asked for.
#[test]
fn documented_commands_on_corpus_t1() {
    if std::env::var_os("GOLDEN_CORPUS").is_none() {
        skip_t1("set GOLDEN_CORPUS=1 to check them");
        return;
    }
    let present = T1_FIXTURES
        .iter()
        .filter(|(_, path)| root().join(path).exists())
        .count();
    if present == 0 {
        skip_t1("tests/corpus/out is absent (make corpus)");
        return;
    }
    assert_eq!(present, T1_FIXTURES.len(), "corpus is incomplete");
    check(T1_CASES);
}

/// The line a skipped t1 run prints. It goes to standard error past the
/// test harness's capture (a direct write, not `eprintln!`), so `cargo test`
/// shows it beside the `ok` of a test that checked nothing.
fn skip_t1(why: &str) {
    use std::io::Write;
    let line = format!(
        "SKIPPED documented_commands_on_corpus_t1: {} golden records (t1_*) unchecked; {why}\n",
        T1_CASES.len()
    );
    let _ = std::io::stderr().write_all(line.as_bytes());
}

#[test]
fn case_names_are_unique() {
    #[cfg(feature = "pdf")]
    let pdf_cases = PDF_CASES;
    #[cfg(not(feature = "pdf"))]
    let pdf_cases = NO_PDF_CASES;
    let mut names: Vec<&str> = FIXTURE_CASES
        .iter()
        .chain(FORMAT_CASES)
        .chain(PARQUET_CASES)
        .chain(CHAIN_CASES)
        .chain(CHAIN_GRAMMAR_CASES)
        .chain(T1_CASES)
        .chain(PDF_OPTION_CASES)
        .chain(DOCTOR_CASES)
        .chain(RECORD_EDIT_CASES)
        .chain(CLEAN_SAM_CASES)
        .chain(SET_NM_CASES)
        .chain(READ_GROUP_CASES)
        .chain(REVERT_SAM_CASES)
        .chain(SPLIT_CASES)
        .chain(GATHER_CHECKSUM_CASES)
        .chain(SNVQ_UMI_CASES)
        .chain(RRBS_CASES)
        .chain(ARRAYS_CASES)
        .chain(INTERVAL_LIST_TOOLS_CASES)
        .chain(INTERVAL_CONVERT_CASES)
        .chain(N_RUNS_CASES)
        .chain(EXTRACT_CASES)
        .chain(NORMALIZE_FASTA_CASES)
        .chain(MERGE_REORDER_CASES)
        .chain(MATE_FILTER_CASES)
        .chain(DOWNSAMPLE_CASES)
        .chain(CHAIN_MANIFEST_CASES)
        .chain(MATERIALIZE_CASES)
        .chain(CHAIN_COMBINED_CASES)
        .chain(CRAM_WRITER_CASES)
        .chain(SAM_FORMAT_CONVERTER_CASES)
        .chain(COMPARE_TERMINATOR_CASES)
        .chain(VALIDATE_SAM_CASES)
        .chain(SAM_ERROR_CASES)
        .chain(BAIT_DESIGNER_CASES)
        .chain(FLOW_CASES)
        .chain(ILLUMINA_LANE_CASES)
        .chain(CHECK_ILLUMINA_CASES)
        .chain(HISEQX_PF_FAIL_CASES)
        .chain(EXTRACT_BARCODES_CASES)
        .chain(BASECALLING_CASES)
        .chain(BASECALLS_TO_FASTQ_CASES)
        .chain(BASECALLS_TO_SAM_CASES)
        .chain(ARRAY_READERS_CASES)
        .chain(ARRAY_VCF_ADPC_CASES)
        .chain(FASTQ_METRICS_CASES)
        .chain(VCF_QC_BENCH_CASES)
        .chain(IDENTITY_CONTAM_CASES)
        .chain(RELATEDNESS_FRAGMENT_CASES)
        .chain(COHORT_REPORT_CASES)
        .chain(VCF_WRITER_CASES)
        .chain(VCF_TOOLS_CASES)
        .chain(FILTER_VCF_CASES)
        .chain(FIX_VCF_HEADER_CASES)
        .chain(VCF_FORMAT_CONVERTER_CASES)
        .chain(VCF_GATHER_CASES)
        .chain(SORT_VCF_CASES)
        .chain(LIFTOVER_VCF_CASES)
        .chain(SORT_GFF_CASES)
        .chain(FASTQ_TO_SAM_CASES)
        .chain(SAM_TO_FASTQ_CASES)
        .chain(BAM_TO_BFQ_CASES)
        .chain(MARK_ILLUMINA_ADAPTERS_CASES)
        .chain(MERGE_BAM_ALIGNMENT_CASES)
        .chain(MATE_CIGAR_CASES)
        .chain(UMI_AWARE_CASES)
        .chain(REPLICATE_CASES)
        .chain(HAPLOTYPE_MAP_CASES)
        .chain(FINGERPRINT_CASES)
        .chain(CROSSCHECK_CASES)
        .chain(CROSSCHECK_RG_CASES)
        .chain(CLUSTER_CROSSCHECK_CASES)
        .chain(
            EXTRACT_FINGERPRINT_CASES
                .iter()
                .chain(CALCULATE_FINGERPRINT_CASES),
        )
        .chain(FASTQ_CHAIN_CASES)
        .chain(MERGE_VCFS_CASES)
        .chain(MENDELIAN_CASES)
        .chain(COMBINE_ARRAYS_CASES)
        .chain(ZCALL_CASES)
        .chain(LIFT_OVER_CASES)
        .chain(pdf_cases)
        .map(|c| c.name)
        .chain(RESUME_CASES.iter().map(|s| s.name))
        .chain(COMBINED_RESUME_CASES.iter().map(|s| s.name))
        .collect();
    let count = names.len();
    names.sort_unstable();
    names.dedup();
    assert_eq!(count, names.len(), "case names repeat");
}

/// What the grammar records prove: each new form writes the files of the
/// old form it stands for, byte for byte (the stderr notes aside).
#[test]
fn documented_chain_grammar_commands_on_the_fixtures() {
    check(CHAIN_GRAMMAR_CASES);
    let files_of = |record: &str| -> Vec<(String, String)> {
        let mut files = Vec::new();
        for part in record.split("\n## file ").skip(1) {
            let (name, body) = part.split_once('\n').unwrap_or((part, ""));
            if !name.starts_with("bammetrics/") {
                files.push((name.to_owned(), body.to_owned()));
            }
        }
        files
    };
    for (short, long) in [
        ("chain_short_form", "chain_short_form_long"),
        ("chain_bare_steps", "chain_bare_and_plus"),
        ("recipe_prep", "recipe_prep_long"),
        ("recipe_qc_only", "chain_taps"),
    ] {
        let (a, b) = (recorded(short), recorded(long));
        assert!(result_of(&a).starts_with("## exit\n0\n"), "{short}");
        assert_eq!(files_of(&a), files_of(&b), "{short} against {long}");
    }
}

/// The cases of `sequences`, each with the commands it runs first.
fn check_sequences(sequences: &[Sequence]) {
    let cases: Vec<Case> = sequences
        .iter()
        .map(|s| Case {
            name: s.name,
            argv: s.argv,
            in_out: false,
            utc: false,
            config: None,
        })
        .collect();
    let runs: Vec<(&Case, &[&[&str]])> = cases
        .iter()
        .zip(sequences)
        .map(|(case, s)| (case, s.before))
        .collect();
    check_runs(&runs);
}

#[test]
fn documented_combined_chain_commands_on_the_fixtures() {
    check(CHAIN_COMBINED_CASES);
    check_sequences(COMBINED_RESUME_CASES);
    // The short form with qc and the recipe with qc hold the verdict of
    // their taps; the resumed short form skips every step, then all but
    // the changed one.
    assert!(recorded("chain_short_form_qc").contains("step 4 (qc): verdict"));
    assert!(recorded("recipe_prep_qc").contains("step 9 (qc): verdict pass"));
    assert!(
        recorded("chain_short_form_resume_skips")
            .contains("3 steps finished, 3 of them skipped by --resume")
    );
    let changed = recorded("chain_short_form_resume_option_change");
    for step in ["step 1 (reorder-sam): skipped", "step 3 (write): skipped"] {
        assert!(changed.contains(step), "{step}");
    }
    assert!(
        recorded("recipe_prep_resume_option_change")
            .contains("8 steps finished, 7 of them skipped by --resume")
    );
}
