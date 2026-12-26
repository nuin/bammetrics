//! The golden cases and what runs them: the case tables, the fixture
//! names, the argument and output normalizers and the text of a written
//! file. `golden.rs` checks the committed records with it; the parity
//! test of `crates/embed` runs the same cases through the library.
//!
//! Commands run from the repository root. In an argument, a fixture name
//! from [`FIXTURES`] or [`T1_FIXTURES`] (`IS`, `REF`, `T1`, ...) stands for
//! its relative path, and `OUT` for a fresh directory per case, written
//! back as `OUT` in the record. The `Started on` header line is replaced by
//! a fixed text, because it carries the clock.

#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// Fixture names and the committed files they stand for.
pub const FIXTURES: &[(&str, &str)] = &[
    ("IS", "tests/data/insert_size.bam"),
    ("OR", "tests/data/orientation.bam"),
    ("REF", "tests/data/ref_100k.fa"),
    ("IL", "tests/data/targets.interval_list"),
    ("BED", "tests/data/targets.bed"),
    ("DICT", "tests/data/chr1.dict"),
    ("QY_A", "tests/data/quality_yield_a.txt"),
    ("QY_B", "tests/data/quality_yield_b.txt"),
    ("PICARD", "tests/data/picard"),
    (
        "PIC_ASM",
        "tests/data/picard/NA12878/NA12878.alignment_summary_metrics",
    ),
    (
        "PIC_DUP",
        "tests/data/picard/NA12878/NA12878.duplicate_metrics",
    ),
    ("IS_CRAM", "tests/data/insert_size.cram"),
    ("MD", "tests/data/markdup.bam"),
    ("ART", "tests/data/artifact.bam"),
    ("OXOG", "tests/data/oxog.bam"),
    ("IS_BAI", "tests/data/insert_size.bam.bai"),
    ("DM", "tests/data/duplicate_marking.bam"),
    (
        "PIC_INS",
        "tests/data/picard/NA12878/NA12878.insert_size_metrics",
    ),
    ("INS_JSON", "tests/data/insert_size_metrics.json"),
    ("INS_PQ", "tests/data/insert_size_metrics.parquet"),
    ("INS_PQ_LONG", "tests/data/insert_size_metrics.long.parquet"),
    ("INS_XLSX", "tests/data/insert_size_metrics.xlsx"),
    ("NO_READS", "tests/data/no_reads.bam"),
    ("INS_SQL", "tests/data/insert_size_metrics.sql"),
    ("PLAN_MD", "tests/data/chain_markdup.toml"),
    ("PLAN_TAPS", "tests/data/chain_taps.toml"),
    ("PLAN_BAD", "tests/data/chain_bad_key.toml"),
    ("PLAN_SELF", "tests/data/chain_writes_plan.toml"),
    ("PLAN_KEEP_TAP", "tests/data/chain_keep_on_tap.toml"),
    ("MD_SAM", "tests/data/markdup.sam"),
    ("UBAM", "tests/data/ubam_tags.bam"),
    ("REVERT", "tests/data/revert.bam"),
    ("MT", "tests/data/mt_copy_number.bam"),
    ("MT_TARGETS", "tests/data/mt_targets.bed"),
    ("MT_NUMTS", "tests/data/mt_numts.bed"),
    ("EXONS", "tests/data/exons.gtf"),
    ("EXONS_BED", "tests/data/exons.bed"),
    ("EXON_GENES", "tests/data/exon_genes.txt"),
    ("AD", "tests/data/adapter_content.bam"),
    ("DBT", "tests/data/duplicate_by_tile.bam"),
    ("TEL", "tests/data/telomere.bam"),
    ("ID", "tests/data/index_depth.bam"),
    ("CS", "tests/data/clean_sam.bam"),
    ("CS_SAM", "tests/data/clean_sam.sam"),
    ("CS_PAST", "tests/data/clean_sam_past.sam"),
    ("RV", "tests/data/revert.bam"),
    ("RV_SAM", "tests/data/revert.sam"),
    ("MF", "tests/data/mate_filter.bam"),
    ("MF_SAM", "tests/data/mate_filter.sam"),
    ("MF_QN", "tests/data/mate_filter.queryname.bam"),
    ("MF_NAMES", "tests/data/mate_filter_names.txt"),
    ("SNVQ", "tests/data/snvq.bam"),
    ("UMI", "tests/data/umi_prevalence.bam"),
    ("RRBS", "tests/data/rrbs.bam"),
    ("BAF", "tests/data/arrays/bafregress.txt"),
    ("BAF_BAD", "tests/data/arrays/bafregress_bad.txt"),
    ("VID", "tests/data/arrays/verifyidintensity.txt"),
    ("VID_BAD", "tests/data/arrays/verifyidintensity_bad.txt"),
    ("AVCF", "tests/data/arrays/arrays.vcf.gz"),
    ("AVCF_PLAIN", "tests/data/arrays/arrays.vcf"),
    ("ADBSNP", "tests/data/arrays/dbsnp.vcf"),
    ("ILA", "tests/data/intervals_a.interval_list"),
    ("ILO", "tests/data/intervals_other.interval_list"),
    ("IVL", "tests/data/intervals.interval_list"),
    ("IVCF", "tests/data/intervals.vcf"),
    ("IVCF_BAD", "tests/data/intervals_bad.vcf"),
    ("NR", "tests/data/n_runs.fa"),
    ("NR_IL", "tests/data/n_runs.interval_list"),
    ("NR_PANEL", "tests/data/n_runs_panel.interval_list"),
    ("IL_GZ", "tests/data/targets.interval_list.gz"),
    ("BED_GZ", "tests/data/targets.bed.gz"),
    ("BED_BGZ", "tests/data/targets_bed.bgz"),
    ("BED_AS_IL", "tests/data/targets_bed.interval_list"),
    ("MRG_SAM", "tests/data/merge_other_dict.sam"),
    ("RO_EXTRA", "tests/data/reorder_extra.dict"),
    ("RO_DROPPED", "tests/data/reorder_dropped.dict"),
    ("RO_LENGTH", "tests/data/reorder_length.dict"),
    ("CSL", "tests/data/compare_sams_left.bam"),
    ("CSR", "tests/data/compare_sams_right.bam"),
    ("CSO", "tests/data/compare_sams_other.bam"),
    ("NO_EOF", "tests/data/doctor/no_eof.bam"),
    ("CUT", "tests/data/doctor/cut.bam"),
    ("DS", "tests/data/downsampled.bam"),
    ("VW_CALLS", "tests/data/vcf_writer/calls.vcf"),
    ("VW_CALLS_GZ", "tests/data/vcf_writer/calls.vcf.gz"),
    ("VW_CUT", "tests/data/vcf_writer/cut.vcf.gz"),
    ("VW_DBSNP", "tests/data/vcf_writer/dbsnp.vcf"),
    ("VW_TRUTH", "tests/data/vcf_writer/truth.vcf"),
    ("VW_CALL", "tests/data/vcf_writer/call.vcf"),
    ("VW_CORNERS", "tests/data/vcf_writer/corners.vcf"),
    ("VW_BAD", "tests/data/vcf_writer/bad_filter.vcf"),
    ("VT_TYPES", "tests/data/vcf_tools/types.vcf"),
    ("VT_ONE", "tests/data/vcf_tools/u.vcf"),
    ("VT_DICT", "tests/data/vcf_tools/updated.dict"),
    ("VT_EDGES", "tests/data/vcf_tools/filter_edges.vcf"),
    ("VT_NOCONTIG", "tests/data/vcf_tools/filter_nocontig.vcf"),
    ("VT_FIX", "tests/data/vcf_tools/fix_header.vcf"),
    ("BCF_TRUTH", "tests/data/bcf/truth.bcf"),
    ("BCF_TRUTH_VCF", "tests/data/bcf/truth.vcf"),
    ("VFC_CALLS", "tests/data/vcf_tools/idx/calls.vcf"),
    ("ZC_VCF", "tests/data/zcall/sample.vcf"),
    ("ZC_VCF_GZ", "tests/data/zcall/sample.vcf.gz"),
    ("ZC_TWO", "tests/data/zcall/two_samples.vcf"),
    ("ZC_PED", "tests/data/zcall/z.ped"),
    (
        "SG_BASIC",
        "tests/data/sort_gff/basic.unsorted.with.comments.and.directives.gff3",
    ),
    ("SG_BASIC_PLAIN", "tests/data/sort_gff/basic.unsorted.gff3"),
    ("SG_REVERSE", "tests/data/sort_gff/reverse.dict"),
    ("SG_H", "tests/data/sort_gff/h.gff3"),
    ("SG_A", "tests/data/sort_gff/a.gff3"),
    ("SG_WS", "tests/data/sort_gff/ws.gff3"),
    ("SG_TRAILING", "tests/data/sort_gff/b_fail.gff3"),
    ("SG_NO_VERSION", "tests/data/sort_gff/d_fail.gff3"),
    ("HM_MAP", "tests/data/fingerprint/map.haplotype_map.txt"),
    (
        "HM_MAP_GZ",
        "tests/data/fingerprint/map.haplotype_map.txt.gz",
    ),
    ("HM_VCF", "tests/data/fingerprint/map.vcf"),
    ("HM_REF", "tests/data/fingerprint/ref.fa"),
    ("HM_NOHEADER", "tests/data/fingerprint/err/noheader.txt"),
    ("HM_DUPLOCUS", "tests/data/fingerprint/err/duplocus.txt"),
    (
        "HM_REFMISMATCH",
        "tests/data/fingerprint/err/refmismatch.txt",
    ),
    ("HM_VCF_INDEL", "tests/data/fingerprint/verr/indel.vcf"),
    ("HM_LIFT_CHAIN", "tests/data/fingerprint/lift.chain"),
    ("HM_LIFT_ALL_CHAIN", "tests/data/fingerprint/lift_all.chain"),
    ("HM_LIFT_DICT", "tests/data/fingerprint/lift_target.dict"),
    ("FP_P0_CRAM", "tests/data/fingerprint/p0.cram"),
    ("FP_P0", "tests/data/fingerprint/p0.bam"),
    ("FP_P0_NOIDX", "tests/data/fingerprint/p0_noidx.bam"),
    ("FP_NOSM", "tests/data/fingerprint/nosm.bam"),
    ("FP_SAMPLE_MAP", "tests/data/fingerprint/sample_map.tsv"),
    (
        "FP_SAMPLE_MAP_SHORT",
        "tests/data/fingerprint/sample_map_short.tsv",
    ),
    (
        "FP_SAMPLE_MAP_DUP",
        "tests/data/fingerprint/sample_map_dup.tsv",
    ),
    (
        "FP_SAMPLE_FILE_MAP",
        "tests/data/fingerprint/sample_file_map.tsv",
    ),
    (
        "FP_INDIVIDUAL_MAP",
        "tests/data/fingerprint/individual_map.tsv",
    ),
    ("FP_P1", "tests/data/fingerprint/p1.bam"),
    (
        "EF_NOALLELE_MAP",
        "tests/data/fingerprint/ref_noallele.haplotype_map.txt",
    ),
    (
        "EF_DUP_MAP",
        "tests/data/fingerprint/dup_name.haplotype_map.txt",
    ),
    ("EF_TWO", "tests/data/fingerprint/two_samples.bam"),
    ("CL_CHAIN3", "tests/data/fingerprint/cluster_chain3.txt"),
    ("CL_TIES", "tests/data/fingerprint/cluster_ties.txt"),
    ("CL_NAMES", "tests/data/fingerprint/cluster_names.txt"),
    ("CL_WRAP5", "tests/data/fingerprint/cluster_wrap5.txt"),
    (
        "CL_CLUSTERED_IN",
        "tests/data/fingerprint/cluster_clustered_in.txt",
    ),
    ("CL_NULL_LOD", "tests/data/fingerprint/cluster_null_lod.txt"),
    ("CL_OTHER", "tests/data/fingerprint/cluster_other_class.txt"),
    (
        "CL_OTHER_EMPTY",
        "tests/data/fingerprint/cluster_other_empty.txt",
    ),
    (
        "CL_UNKNOWN_COLUMN",
        "tests/data/fingerprint/cluster_unknown_column.txt",
    ),
    ("FP_NORG", "tests/data/fingerprint/norg.bam"),
    ("FP_QUERYNAME", "tests/data/fingerprint/queryname.bam"),
    ("FP_PEOPLE_PL", "tests/data/fingerprint/people_pl.vcf.gz"),
    ("FP_PEOPLE", "tests/data/fingerprint/people.vcf"),
    ("CF_MAF0", "tests/data/fingerprint/maf0.haplotype_map.txt"),
    ("CF_EMPTY_PEOPLE", "tests/data/fingerprint/empty_people.vcf"),
    ("FP_PROBE_IN", "tests/data/fingerprint/probe/in.sam"),
    ("FP_PROBE_MAP", "tests/data/fingerprint/probe/map.txt"),
    ("FP_PROBE_BADG", "tests/data/fingerprint/probe/badg.vcf"),
    (
        "FP_PROBE_NOCONTIG",
        "tests/data/fingerprint/probe/nocontig.vcf",
    ),
    (
        "HM_SPLITBLOCK",
        "tests/data/fingerprint/lift_split.haplotype_map.txt",
    ),
    ("ZC_BAD_PED", "tests/data/zcall/bad.ped"),
    ("ZC_MAP", "tests/data/zcall/z.map"),
    ("ZC_THR", "tests/data/zcall/z.thresholds"),
    ("LO_IN", "tests/data/liftover/in.interval_list"),
    ("LO_CHAIN", "tests/data/liftover/chain.txt"),
    ("LO_CHAIN_MISSING", "tests/data/liftover/chain_missing.txt"),
    ("LO_DICT", "tests/data/liftover/tgt.dict"),
    (
        "LO_ZERO_BLOCK",
        "tests/data/liftover/zero_block.interval_list",
    ),
    ("VG_C1_GZ", "tests/data/vcf_gather/c1.vcf.gz"),
    ("VG_C2_GZ", "tests/data/vcf_gather/c2.vcf.gz"),
    ("VG_C3_GZ", "tests/data/vcf_gather/c3.vcf.gz"),
    ("VG_C1", "tests/data/vcf_gather/c1.vcf"),
    ("VG_C2", "tests/data/vcf_gather/c2.vcf"),
    ("VG_C3", "tests/data/vcf_gather/c3.vcf"),
    ("VG_LIST", "tests/data/vcf_gather/shards.list"),
    ("VG_NOCONTIGS", "tests/data/vcf_gather/nocontigs.vcf"),
    ("LV_CALLS_GZ", "tests/data/liftover/calls.vcf.gz"),
    ("LV_CALLS", "tests/data/liftover/calls.vcf"),
    ("LV_MISSING", "tests/data/liftover/missing.vcf"),
    ("LV_CHAIN_MISSING", "tests/data/liftover/chain_missing.txt"),
    ("LV_CHAIN", "tests/data/liftover/chain.txt"),
    ("LV_TGT", "tests/data/liftover/tgt.fa"),
    ("VS_SHUFFLED_GZ", "tests/data/vcf_sort/shuffled.vcf.gz"),
    ("VS_SHUFFLED", "tests/data/vcf_sort/shuffled.vcf"),
    ("VS_PART_A", "tests/data/vcf_sort/part_a.vcf"),
    ("VS_PART_B", "tests/data/vcf_sort/part_b.vcf"),
    ("VS_NOCONTIGS", "tests/data/vcf_sort/nocontigs.vcf"),
    ("VS_DICT", "tests/data/vcf_sort/ref.dict"),
    ("MV_TRIO_GZ", "tests/data/mendelian/trio.vcf.gz"),
    ("MV_TRIO", "tests/data/mendelian/trio.vcf"),
    ("MV_NO_PL", "tests/data/mendelian/no_pl.vcf.gz"),
    ("MV_FAMILIES", "tests/data/mendelian/families.ped"),
    ("MV_PRESENT", "tests/data/mendelian/present.ped"),
    ("MV_FOUNDERS", "tests/data/mendelian/founders.ped"),
    ("VC_WELL0", "tests/data/vcf_combine/well_0.vcf"),
    ("VC_WELL1_GZ", "tests/data/vcf_combine/well_1.vcf.gz"),
    ("VC_WELL1", "tests/data/vcf_combine/well_1.vcf"),
    ("VC_LIST", "tests/data/vcf_combine/wells.list"),
    ("VC_SHORT", "tests/data/vcf_combine/short.vcf"),
    ("VC_NOCONTIGS", "tests/data/vcf_combine/nocontigs.vcf"),
    ("FQ_P1", "tests/data/fastq/pair_1.fastq"),
    ("FQ_P2", "tests/data/fastq/pair_2.fastq"),
    ("FQ_P1_GZ", "tests/data/fastq/pair_1.fastq.gz"),
    ("FQ_SINGLE", "tests/data/fastq/single.fastq"),
    ("FQ_SOLEXA", "tests/data/fastq/solexa.fastq"),
    ("FQ_EMPTY", "tests/data/fastq/empty.fastq"),
    ("FQ_X001", "tests/data/fastq/x_001.fastq"),
    ("FQ_CUT", "tests/data/fastq/cut_record.fastq"),
    ("FQ_DIFFER", "tests/data/fastq/names_differ_2.fastq"),
    ("FQ_EXCLUDED", "tests/data/fastq/all_excluded.fastq"),
    ("MIA_UBAM", "tests/data/illumina_adapters/ubam.bam"),
    ("MIA_SE", "tests/data/illumina_adapters/single.sam"),
    ("MIA_PE", "tests/data/illumina_adapters/paired.sam"),
    ("MIA_PRUNE", "tests/data/illumina_adapters/prune.sam"),
    ("MIA_UNSIGNED", "tests/data/illumina_adapters/unsigned.sam"),
    ("MIA_LONE", "tests/data/illumina_adapters/lone_mate.sam"),
    (
        "MIA_RENAMED",
        "tests/data/illumina_adapters/renamed_mate.sam",
    ),
    ("MIA_FIRST", "tests/data/illumina_adapters/both_first.sam"),
    (
        "MIA_COORD",
        "tests/data/illumina_adapters/coordinate_pairs.sam",
    ),
    ("MC_CLIP", "tests/data/mate_cigar/clip.sam"),
    ("MC_SKIP_N", "tests/data/mate_cigar/skip_n.sam"),
    ("MC_BAD", "tests/data/mate_cigar/bad_mc.sam"),
    ("MC_NOMC", "tests/data/mate_cigar/nomc.bam"),
    ("MC_SPLIT", "tests/data/mate_cigar/split.sam"),
    ("UMI_BAM", "tests/data/umi_aware.bam"),
    ("UMI_DUPLEX", "tests/data/umi_aware/duplex.sam"),
    ("UMI_MISSING", "tests/data/umi_aware/missing.sam"),
    ("UMI_D", "tests/data/umi_aware/d.sam"),
    ("UMI_D2", "tests/data/umi_aware/d2.sam"),
    ("UMI_E", "tests/data/umi_aware/e.sam"),
    ("UMI_F1", "tests/data/umi_aware/f1.sam"),
    ("UMI_F3", "tests/data/umi_aware/f3.sam"),
    ("UMI_G1", "tests/data/umi_aware/g1.sam"),
    ("IRM_SETS", "tests/data/replicates/sets.bam"),
    ("IRM_SETS_VCF", "tests/data/replicates/sets.vcf"),
    ("IRM_SETS_CRAM", "tests/data/replicates/sets.cram"),
    ("IRM_REF", "tests/data/replicates/ref.fa"),
    ("IRM_NOINDEX", "tests/data/replicates/sets_noindex.bam"),
    ("IRM_ORDER", "tests/data/replicates/order.bam"),
    ("IRM_ORDER_VCF", "tests/data/replicates/order.vcf"),
    ("IRM_TWO_VCF", "tests/data/replicates/two.vcf"),
    ("IRM_EMPTY_VCF", "tests/data/replicates/empty.vcf"),
    ("IRM_NOCONTIG_VCF", "tests/data/replicates/nocontig.vcf"),
    ("IRM_NORX", "tests/data/replicates/norx.bam"),
    ("IRM_DICTLEN", "tests/data/replicates/dictlen.bam"),
    ("IRM_RXLEN", "tests/data/replicates/rxlen.bam"),
    ("IRM_NOQUAL", "tests/data/replicates/noqual.bam"),
    ("MBA_UBAM", "tests/data/merge_alignment/ubam.bam"),
    ("MBA_ALIGNED", "tests/data/merge_alignment/aligned.bam"),
    ("MBA_R1", "tests/data/merge_alignment/r1.aligned.bam"),
    ("MBA_R2", "tests/data/merge_alignment/r2.aligned.bam"),
    ("MBA_REF", "tests/data/merge_alignment/ref.fa"),
    ("MBA_OVERLAP", "tests/data/merge_alignment/overlap.sam"),
    ("MBA_CONTAM", "tests/data/merge_alignment/contaminants.sam"),
    ("MBA_MULTI", "tests/data/merge_alignment/multi_hits.sam"),
    ("MBA_TRIMMED", "tests/data/merge_alignment/trimmed.sam"),
    ("MBA_DICT", "tests/data/merge_alignment/dict_mismatch.sam"),
    ("MBA_MAPPED", "tests/data/merge_alignment/ubam_mapped.sam"),
    ("MBA_XB", "tests/data/merge_alignment/ubam_xb.sam"),
    // Wave W35: BaseCalls directories of tests/data/illumina, for the
    // failed checks that run in OUT (./errors.count lands there).
    (
        "ILLUMINA_GAP",
        "tests/data/illumina/synthetic/bcl_gap/Data/Intensities/BaseCalls",
    ),
    (
        "ILLUMINA_25T8B25T",
        "tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls",
    ),
];

/// Corpus files (`make corpus`), present only after the harness built them.
pub const T1_FIXTURES: &[(&str, &str)] = &[
    ("T1", "tests/corpus/out/t1.bam"),
    ("T1_REF", "tests/corpus/out/reference.fa"),
    ("T1_BAITS", "tests/corpus/out/baits.interval_list"),
    ("T1_TARGETS", "tests/corpus/out/targets.interval_list"),
];

/// One recorded command: the record's file stem and the argv.
pub struct Case {
    pub name: &'static str,
    pub argv: &'static [&'static str],
    /// Run in the output directory, with fixtures by absolute path
    /// (recorded as `ROOT/...`): for a command that writes into `.`.
    pub in_out: bool,
    /// Run with `TZ=UTC`: for a tool that prints dates in the zone of the
    /// process.
    pub utc: bool,
    /// The text of `OUT/bammetrics/config.toml`, the user config file of
    /// the run (`ROOT/` reads the repository root).
    pub config: Option<&'static str>,
}

macro_rules! case {
    ($name:literal, $($arg:expr),+ $(,)?) => {
        Case { name: $name, argv: &[$($arg),+], in_out: false, utc: false, config: None }
    };
}

/// A case run with a user config file of the given text.
macro_rules! case_config {
    ($name:literal, $config:expr, $($arg:expr),+ $(,)?) => {
        Case { name: $name, argv: &[$($arg),+], in_out: false, utc: false, config: Some($config) }
    };
}

macro_rules! case_in_out {
    ($name:literal, $($arg:expr),+ $(,)?) => {
        Case { name: $name, argv: &[$($arg),+], in_out: true, utc: false, config: None }
    };
}

macro_rules! case_utc {
    ($name:literal, $($arg:expr),+ $(,)?) => {
        Case { name: $name, argv: &[$($arg),+], in_out: false, utc: true, config: None }
    };
}

/// The documented forms on the committed fixtures: every registry tool and
/// CollectHsMetrics in Picard syntax with and without `O=`, the five 0.12
/// subcommands with and without `-O`, `check` on the Picard 3.5.0 directory
/// in its text and jsonl forms with every exit code, and the documented
/// error paths. `report` writes pages that carry the tool version, so its
/// files are checked in `verbs.rs` instead.
#[rustfmt::skip]
pub const FIXTURE_CASES: &[Case] = &[
    // Picard syntax, registry tools.
    case!("picard_insert_size", "CollectInsertSizeMetrics", "I=IS", "O=OUT/insert_size.txt"),
    case!("picard_insert_size_stdout", "CollectInsertSizeMetrics", "I=IS"),
    case!("picard_insert_size_hist_and_pct", "CollectInsertSizeMetrics", "I=IS", "O=OUT/insert_size.txt", "H=OUT/hist.pdf", "M=0.5"),
    case!("picard_insert_size_dashed_levels", "CollectInsertSizeMetrics", "--INPUT", "IS", "--OUTPUT", "OUT/insert_size.txt", "--METRIC_ACCUMULATION_LEVEL", "SAMPLE", "--METRIC_ACCUMULATION_LEVEL", "READ_GROUP"),
    case!("picard_insert_size_orientations", "CollectInsertSizeMetrics", "I=OR", "O=OUT/insert_size.txt", "W=100"),
    case!("picard_alignment_summary", "CollectAlignmentSummaryMetrics", "I=IS", "O=OUT/alignment_summary.txt"),
    case!("picard_alignment_summary_stdout", "CollectAlignmentSummaryMetrics", "I=IS"),
    case!("picard_alignment_summary_reference", "CollectAlignmentSummaryMetrics", "I=IS", "O=OUT/alignment_summary.txt", "R=REF", "LEVEL=SAMPLE"),
    case!("picard_quality_yield", "CollectQualityYieldMetrics", "I=IS", "O=OUT/quality_yield.txt"),
    case!("picard_quality_yield_stdout", "CollectQualityYieldMetrics", "I=IS"),
    case!("picard_quality_yield_no_oq", "CollectQualityYieldMetrics", "I=OR", "O=OUT/quality_yield.txt", "OQ=false", "R=REF"),
    case!("picard_quality_score_distribution", "QualityScoreDistribution", "I=IS", "O=OUT/qsd.txt", "CHART=OUT/qsd.pdf"),
    case!("picard_quality_score_distribution_stdout", "QualityScoreDistribution", "I=IS"),
    case!("picard_mean_quality_by_cycle", "MeanQualityByCycle", "I=IS", "O=OUT/mqbc.txt", "CHART=OUT/mqbc.pdf"),
    case!("picard_mean_quality_by_cycle_stdout", "MeanQualityByCycle", "I=IS"),
    case!("picard_base_distribution_by_cycle", "CollectBaseDistributionByCycle", "I=IS", "O=OUT/bdbc.txt", "CHART=OUT/bdbc.pdf"),
    case!("picard_base_distribution_by_cycle_stdout", "CollectBaseDistributionByCycle", "I=IS"),
    case!("picard_duplicate_metrics", "CollectDuplicateMetrics", "I=IS", "M=OUT/duplicate_metrics.txt"),
    case!("picard_duplicate_metrics_stdout", "CollectDuplicateMetrics", "I=IS"),
    case!("picard_duplicate_metrics_rejects_output", "CollectDuplicateMetrics", "I=IS", "O=OUT/duplicate_metrics.txt"),
    case!("picard_accumulate_quality_yield", "AccumulateQualityYieldMetrics", "I=QY_A", "I=QY_B", "O=OUT/accumulated.txt"),
    case!("picard_accumulate_quality_yield_stdout", "AccumulateQualityYieldMetrics", "I=QY_A", "I=QY_B"),
    case!("picard_gc_bias", "CollectGcBiasMetrics", "I=IS", "O=OUT/gc_bias.txt", "S=OUT/gc_bias_summary.txt", "CHART=OUT/gc_bias.pdf", "R=REF"),
    case!("picard_gc_bias_stdout", "CollectGcBiasMetrics", "I=IS", "S=OUT/gc_bias_summary.txt", "R=REF"),
    case!("picard_gc_bias_no_reference", "CollectGcBiasMetrics", "I=IS", "O=OUT/gc_bias.txt", "S=OUT/gc_bias_summary.txt"),
    case!("picard_multiple_metrics", "CollectMultipleMetrics", "I=IS", "O=OUT/sample"),
    case!("picard_multiple_metrics_programs", "CollectMultipleMetrics", "I=IS", "O=OUT/sample", "R=REF", "PROGRAM=CollectGcBiasMetrics", "PROGRAM=CollectQualityYieldMetrics"),
    case!("picard_multiple_metrics_no_output", "CollectMultipleMetrics", "I=IS"),
    case!("picard_library_complexity", "EstimateLibraryComplexity", "I=IS", "O=OUT/library_complexity.txt"),
    case!("picard_library_complexity_stdout", "EstimateLibraryComplexity", "I=IS"),
    // Picard syntax, CollectHsMetrics (the registry path).
    case!("picard_hs_metrics", "CollectHsMetrics", "I=IS", "O=OUT/hs_metrics.txt", "BAIT_INTERVALS=IL", "TARGET_INTERVALS=IL", "R=REF"),
    case!("picard_hs_metrics_stdout", "CollectHsMetrics", "I=IS", "BAIT_INTERVALS=IL", "TARGET_INTERVALS=IL", "SAMPLE_SIZE=1000"),
    case!("picard_hs_metrics_per_base", "CollectHsMetrics", "I=IS", "O=OUT/hs_metrics.txt", "BI=IL", "TI=IL", "N=panel", "PER_BASE_COVERAGE=OUT/per_base.txt", "SAMPLE_SIZE=1000", "VALIDATION_STRINGENCY=SILENT"),
    // The two clinical checks of docs/06 (not Picard tools).
    case!("picard_coverage_gaps", "CollectCoverageGaps", "I=IS", "O=OUT/coverage_gaps.txt", "TI=IL", "GAPS_FILE=OUT/gaps.bed", "MIN_DEPTH=1"),
    case!("picard_coverage_gaps_stdout", "CollectCoverageGaps", "I=IS", "TI=BED"),
    case!("picard_sex_check", "CollectSexCheckMetrics", "I=IS", "O=OUT/sex_check.txt", "EXPECTED_SEX=female", "TI=IL"),
    case!("picard_sex_check_stdout", "CollectSexCheckMetrics", "I=IS", "X_CONTIG=chr1", "MQ=0"),
    // The five 0.12 subcommands, verbs since 0.13.0.
    case!("insert_size_stdout", "insert-size", "IS"),
    case!("insert_size_output", "insert-size", "IS", "-O", "OUT/insert_size.txt", "-M", "0.05"),
    case!("insert_size_long_flags", "insert-size", "--input", "IS", "--output", "OUT/insert_size.txt", "--level", "SAMPLE", "--level", "READ_GROUP", "--deviations", "3"),
    case!("insert_size_orientations", "insert-size", "OR", "--include-duplicates", "--histogram-width", "100"),
    case!("alignment_summary_stdout", "alignment-summary", "IS"),
    case!("alignment_summary_output", "alignment-summary", "IS", "-R", "REF", "-O", "OUT/alignment_summary.txt"),
    case!("alignment_summary_options", "alignment-summary", "IS", "--collect-alignment-information", "false", "--level", "LIBRARY", "--stop-after", "4"),
    case!("quality_yield_stdout", "quality-yield", "IS"),
    case!("quality_yield_output", "quality-yield", "IS", "-O", "OUT/quality_yield.txt", "--use-original-qualities", "false"),
    case!("hs_metrics_stdout", "hs-metrics", "IS", "--bait-intervals", "IL", "--target-intervals", "IL", "--sample-size", "1000"),
    case!("hs_metrics_output", "hs-metrics", "IS", "-O", "OUT/hs_metrics.txt", "-R", "REF", "--bait-intervals", "IL", "--target-intervals", "IL", "--per-base-coverage", "OUT/per_base.txt", "--sample-size", "1000"),
    case!("collect_default", "collect", "IS", "-O", "OUT/sample"),
    case!("collect_with_hs", "collect", "IS", "-O", "OUT/sample", "-R", "REF", "--hs", "IL", "IL", "--hs-per-base"),
    case!("collect_subset", "collect", "IS", "-O", "OUT/sample", "--metric", "quality-yield,insert-size"),
    // Without -o, collect writes ./<bam stem>.* (0.13.0; it was a usage error).
    case_in_out!("collect_no_output", "collect", "IS"),
    // The verb grammar (0.13.0): Picard spellings, formats, prefixes, info verbs.
    case!("verb_insert_size_spellings", "insert-size", "IS", "--MINIMUM_PCT", "0.1", "DEVIATIONS=5", "--include-duplicates=false", "-o", "OUT/insert_size.txt"),
    case!("verb_insert_size_json", "insert-size", "IS", "--format", "json", "--sample", "S1"),
    case!("verb_insert_size_tsv", "insert-size", "IS", "--format", "tsv", "-o", "OUT/insert_size.tsv"),
    case!("verb_quality_score_distribution_human", "quality-score-distribution", "IS", "--format", "human"),
    case!("verb_quality_yield_jsonl", "quality-yield", "IS", "--no-use-original-qualities", "--format", "jsonl"),
    case!("verb_gc_bias_prefix", "gc-bias", "IS", "-R", "REF", "-o", "OUT/sample"),
    case!("verb_multiple_metrics_directory", "multiple-metrics", "IS", "-o", "OUT/", "--program", "CollectQualityYieldMetrics"),
    case!("verb_duplicate_metrics", "duplicate-metrics", "IS", "-o", "OUT/duplicate_metrics.txt"),
    case!("verb_accumulate_quality_yield", "accumulate-quality-yield", "QY_A", "QY_B"),
    case!("verb_hs_metrics_panel", "hs-metrics", "IS", "--panel", "IL", "--sample-size", "1000", "--no-clip-overlapping-reads"),
    case!("verb_coverage_gaps_tsv", "coverage-gaps", "IS", "--panel", "BED", "--min-depth", "1", "--format", "tsv"),
    case!("verb_coverage_gaps_output", "coverage-gaps", "IS", "--targets", "IL", "-o", "OUT/gaps.txt", "--gaps-file", "OUT/gaps.bed", "--no-clip-overlapping-reads"),
    case!("verb_sex_check_json", "sex-check", "IS", "--sex", "male", "--format", "json"),
    case!("verb_sex_check_targets", "sex-check", "IS", "--targets", "BED", "-o", "OUT/sex_check.txt"),
    case!("error_verb_coverage_gaps_no_targets", "coverage-gaps", "IS"),
    case!("error_verb_sex_check_bad_sex", "sex-check", "IS", "--sex", "unknown"),
    case!("verb_tools", "tools"),
    case!("verb_tools_json", "tools", "--format", "json"),
    case!("verb_tools_help", "tools", "--help"),
    case!("verb_tools_text", "tools", "--format", "text"),
    case!("verb_help_insert_size_json", "help", "insert-size", "--format", "json"),
    case!("verb_help_class_json", "help", "--format=json", "CollectHsMetrics"),
    case!("error_tools_format_yaml", "tools", "--format", "yaml"),
    case!("error_help_format_upper", "help", "insert-size", "--format", "JSON"),
    case!("error_help_qc_json", "help", "qc", "--format", "json"),
    case!("verb_presets", "presets"),
    case!("error_verb_unknown_option", "insert-size", "IS", "--minmum-pct", "0.1"),
    case!("error_verb_hs_no_targets", "hs-metrics", "IS", "--baits", "IL", "-R", "REF"),
    case!("error_verb_missing_bam", "quality-yield", "tests/data/nope.bam"),
    case!("error_verb_bool_value", "quality-yield", "IS", "--use-original-qualities=maybe"),
    case!("error_verb_two_bams", "insert-size", "IS", "OR"),
    case!("error_verb_format", "insert-size", "IS", "--format", "jsn"),
    // Values attached to a one-letter flag, as clap read them in 0.12.
    case!("verb_insert_size_attached", "insert-size", "IS", "-OOUT/insert_size.txt", "-M0.05", "-@2"),
    case!("verb_alignment_summary_attached", "alignment-summary", "-Itests/data/insert_size.bam", "-Rtests/data/ref_100k.fa", "-OOUT/alignment_summary.txt"),
    case!("verb_insert_size_ignored_bool", "insert-size", "--create-index", "IS", "-o", "OUT/insert_size.txt"),
    case!("error_verb_bool_space_value", "quality-yield", "IS", "--use-original-qualities", "maybe"),
    case!("error_verb_bool_took_input", "quality-yield", "--include-secondary-alignments", "true"),
    case!("error_verb_no_bam", "insert-size"),
    case!("error_verb_bad_number", "insert-size", "IS", "--minimum-pct", "abc"),
    case!("error_collect_hs_per_base_without_hs", "collect", "IS", "-O", "OUT/sample", "--hs-per-base"),
    case!("error_collect_stdout", "collect", "IS", "-o", "-"),
    case!("error_unknown_verb", "inser-size", "IS"),
    case!("error_qc_bad_threads", "qc", "IS", "--threads", "x"),
    // A thread count over 256 is a usage error where it is parsed (exit 1 on the Picard
    // face); an output through a missing directory and back names no file yet.
    case!("error_qc_threads_maximum", "qc", "IS", "--threads", "257"),
    case!("error_verb_threads_maximum", "insert-size", "IS", "--threads", "100000000"),
    case!("error_picard_threads_maximum", "CollectInsertSizeMetrics", "I=IS", "threads=100000000"),
    case!("error_verb_output_through_missing_directory", "insert-size", "IS", "-o", "OUT/missing/../x.txt"),
    // The same path rule on a prefix, and a window of no base (a panic before).
    case!("error_qc_output_through_missing_directory", "qc", "IS", "-o", "OUT/missing/../q"),
    case!("error_collect_output_through_missing_directory", "collect", "IS", "-o", "OUT/missing/../q"),
    case!("error_verb_scan_window_size", "gc-bias", "IS", "-R", "REF", "-o", "OUT/s", "--scan-window-size", "0"),
    case!("error_qc_no_bam", "qc"),
    case!("error_check_bad_fail_on", "check", "PICARD", "--fail-on", "bad"),
    // Documented error paths.
    case!("error_unknown_option", "CollectInsertSizeMetrics", "I=IS", "STOP_AFTER=10"),
    case!("error_no_input", "CollectInsertSizeMetrics", "O=OUT/insert_size.txt"),
    case!("error_bare_word", "CollectInsertSizeMetrics", "IS"),
    case!("error_missing_file", "CollectQualityYieldMetrics", "I=tests/data/nope.bam"),
    case!("error_unknown_tool", "NoSuchTool", "I=IS"),
    case!("error_hs_no_targets", "CollectHsMetrics", "I=IS", "BAIT_INTERVALS=IL"),
    // check on a directory Picard 3.5.0 wrote: exit 10, 0 and 11.
    case!("check_clinical_panel_text", "check", "PICARD", "--preset", "clinical-panel"),
    case!("check_generic_text", "check", "PICARD"),
    case!("check_generic_fail_on_warn", "check", "PICARD", "--fail-on", "warn"),
    case!("check_clinical_panel_jsonl", "check", "PICARD", "--preset", "clinical-panel", "--format", "jsonl"),
    case!("check_wgs_incomplete", "check", "PICARD", "--preset", "wgs"),
    case!("error_report_several_dirs", "report", "PICARD", "PICARD"),
    case!("error_report_not_a_directory", "report", "tests/data/nope"),
    case!("error_check_no_metrics", "check", "crates/cli"),
    case!("error_check_unknown_preset", "check", "PICARD", "--preset", "nope"),
    // qc and plan: the summary, every file but the page, the exit codes.
    case!("qc_generic", "qc", "IS", "-o", "OUT/sample", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_clinical_panel_jsonl", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--panel", "IL", "-R", "REF", "--format", "jsonl", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_fail_on_incomplete", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--fail-on", "fail", "--sample", "NA12878", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_clinical_panel_sex", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--panel", "IL", "--sex", "male", "--date", "2026-01-02 03:04:05 UTC"),
    case!("plan_generic", "plan", "IS", "-o", "OUT/sample"),
    case!("plan_sex", "plan", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--sex", "female", "--format", "jsonl"),
    case!("error_qc_sex_without_rule", "qc", "IS", "-o", "OUT/sample", "--sex", "female"),
    case!("plan_wgs_jsonl", "plan", "IS", "-o", "OUT/sample", "-R", "REF", "--preset", "wgs", "--format", "jsonl"),
    case!("error_qc_missing_bam", "qc", "tests/data/nope.bam", "-o", "OUT/sample"),
    // bed-to-interval-list (0.14.0): docs/05 example 7, and qc --panel BED.
    case!("picard_bed_to_interval_list", "BedToIntervalList", "I=BED", "SD=IS", "O=OUT/panel.interval_list"),
    case!("verb_bed_to_interval_list_from_bam", "bed-to-interval-list", "BED", "--from-bam", "IS", "-o", "OUT/panel.interval_list"),
    case!("verb_bed_to_interval_list_dict_stdout", "bed-to-interval-list", "BED", "--dict", "DICT", "-o", "-"),
    case!("verb_bed_to_interval_list_tsv", "bed-to-interval-list", "BED", "--dict", "DICT", "--unique", "--format", "tsv"),
    case!("error_verb_bed_to_interval_list_two_dictionaries", "bed-to-interval-list", "BED", "--from-bam", "IS", "--dict", "DICT"),
    case!("error_verb_bed_to_interval_list_no_dictionary", "bed-to-interval-list", "BED"),
    case!("qc_panel_bed", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--panel", "BED", "-R", "REF", "--date", "2026-01-02 03:04:05 UTC"),
    case!("plan_panel_bed", "plan", "IS", "-o", "OUT/sample", "--panel", "BED"),
    // CompareMetrics: exit 0 equal, 1 NOT equal; the OUTPUT names both files by absolute path.
    case!("picard_compare_metrics_equal", "CompareMetrics", "I=PIC_ASM", "I=PIC_ASM", "O=OUT/compare.txt"),
    case!("picard_compare_metrics_differ", "CompareMetrics", "I=QY_A", "I=QY_B", "O=OUT/compare.txt", "OUTPUT_TABLE=OUT/table.txt"),
    case!("picard_compare_metrics_allowance", "CompareMetrics", "I=QY_A", "I=QY_B", "MARC=TOTAL_READS:8", "MI=PF_READS", "VERBOSITY=ERROR"),
    case!("verb_compare_metrics_stdout", "compare-metrics", "QY_A", "QY_B"),
    case!("verb_compare_metrics_output", "compare-metrics", "PIC_ASM", "PIC_ASM", "-o", "OUT/compare.txt", "--output-table", "OUT/table.txt"),
    case!("verb_compare_metrics_key_tsv", "compare-metrics", "QY_A", "QY_B", "--key", "TOTAL_READS", "--format", "tsv"),
    case!("error_compare_metrics_one_input", "CompareMetrics", "I=QY_A"),
    case!("error_compare_metrics_classes", "CompareMetrics", "I=QY_A", "I=PIC_DUP"),
    // create-sequence-dictionary: the .dict and .md5 Picard 3.5.0 writes. The default
    // name beside the FASTA is checked in tests/create_sequence_dictionary.rs.
    case!("picard_create_sequence_dictionary", "CreateSequenceDictionary", "R=REF", "O=OUT/ref.dict"),
    case!("picard_create_sequence_dictionary_options", "CreateSequenceDictionary", "-R", "REF", "-O", "OUT/ref.dict", "AS=GRCh38", "SP=Homo sapiens", "UR=ref_100k.fa", "CREATE_MD5_FILE=true"),
    case!("verb_create_sequence_dictionary_stdout", "create-sequence-dictionary", "REF"),
    case!("verb_create_sequence_dictionary_json", "create-sequence-dictionary", "REF", "--format", "json", "--uri", "ref_100k.fa"),
    case!("error_create_sequence_dictionary_exists", "CreateSequenceDictionary", "R=REF", "O=DICT"),
    case!("error_verb_create_sequence_dictionary_no_fasta", "create-sequence-dictionary"),
    // BamIndexStats: Picard's text on standard output from the .bai beside the BAM
    // (tests/data/insert_size.bam.bai); no OUTPUT option; a CRAM is counted.
    case!("picard_bam_index_stats", "BamIndexStats", "I=IS"),
    case!("picard_bam_index_stats_cram", "BamIndexStats", "I=IS_CRAM", "R=REF"),
    case!("verb_bam_index_stats_output", "bam-index-stats", "IS", "-o", "OUT/index_stats.txt"),
    case!("verb_bam_index_stats_tsv", "bam-index-stats", "IS", "--format", "tsv"),
    case!("verb_bam_index_stats_json", "bam-index-stats", "IS", "--format", "json", "--sample", "S1"),
    case!("error_bam_index_stats_no_index", "BamIndexStats", "I=OR"),
    case!("error_bam_index_stats_output", "BamIndexStats", "I=IS", "O=OUT/index_stats.txt"),
    case!("error_bam_index_stats_overwrites_index", "bam-index-stats", "IS", "-o", "IS_BAI"),
    // CRAM input (tests/data/make_cram.py): told by its magic, decoded with R=.
    case!("picard_quality_yield_cram", "CollectQualityYieldMetrics", "I=IS_CRAM", "O=OUT/quality_yield.txt", "R=REF"),
    case!("picard_multiple_metrics_cram", "CollectMultipleMetrics", "I=IS_CRAM", "O=OUT/sample", "R=REF"),
    case!("picard_wgs_metrics_cram", "CollectWgsMetrics", "I=IS_CRAM", "O=OUT/wgs_metrics.txt", "R=REF"),
    case!("picard_bed_to_interval_list_cram", "BedToIntervalList", "I=BED", "SD=IS_CRAM", "O=OUT/panel.interval_list"),
    case!("error_cram_no_reference", "CollectQualityYieldMetrics", "I=IS_CRAM"),
    case!("verb_quality_yield_cram", "quality-yield", "IS_CRAM", "-R", "REF"),
    case!("verb_insert_size_cram_json", "insert-size", "IS_CRAM", "-R", "REF", "--format", "json"),
    case!("qc_generic_cram", "qc", "IS_CRAM", "-R", "REF", "-o", "OUT/sample", "--date", "2026-01-02 03:04:05 UTC"),
    case!("plan_cram", "plan", "IS_CRAM", "-R", "REF", "-o", "OUT/sample"),
    case!("error_qc_cram_no_reference", "qc", "IS_CRAM", "-o", "OUT/sample"),
    // MarkDuplicates (0.18.0): the BAM recorded as text, the metrics, the error paths.
    case!("picard_mark_duplicates", "MarkDuplicates", "I=MD", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt"),
    case!("picard_mark_duplicates_tags", "MarkDuplicates", "I=MD", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt", "TAGGING_POLICY=All", "TAG_DUPLICATE_SET_MEMBERS=true", "BARCODE_TAG=RX", "MOLECULAR_IDENTIFIER_TAG=MI", "COMMENT=marked", "PROGRAM_RECORD_ID=bwa", "CREATE_INDEX=true"),
    case!("picard_mark_duplicates_remove", "MarkDuplicates", "I=MD", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt", "REMOVE_DUPLICATES=true", "READ_NAME_REGEX=null", "DUPLICATE_SCORING_STRATEGY=RANDOM", "CLEAR_DT=false", "ADD_PG_TAG_TO_READS=false"),
    case!("picard_mark_duplicates_two_inputs", "MarkDuplicates", "--INPUT", "MD", "-I", "MD", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt", "ASSUME_SORT_ORDER=coordinate", "REMOVE_SEQUENCING_DUPLICATES=true"),
    case!("verb_mark_duplicates", "mark-duplicates", "MD", "-o", "OUT/marked.bam", "--metrics", "OUT/markdup_metrics.txt", "--tagging-policy", "OpticalOnly"),
    case!("error_mark_duplicates_no_metrics", "MarkDuplicates", "I=MD", "O=OUT/marked.bam"),
    case!("error_mark_duplicates_no_read_group", "MarkDuplicates", "I=IS", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt"),
    case!("error_mark_duplicates_flow_mode", "MarkDuplicates", "I=MD", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt", "FLOW_MODE=true"),
    case!("picard_mark_duplicates_cram_output", "MarkDuplicates", "I=MD", "O=OUT/marked.cram", "M=OUT/markdup_metrics.txt", "R=REF"),
    case!("error_mark_duplicates_assume_both", "MarkDuplicates", "I=MD", "O=OUT/marked.bam", "M=OUT/markdup_metrics.txt", "AS=true", "ASO=coordinate"),
    case!("error_verb_mark_duplicates_no_output", "mark-duplicates", "MD", "--metrics", "OUT/markdup_metrics.txt"),
    case!("error_verb_mark_duplicates_format", "mark-duplicates", "MD", "-o", "OUT/marked.bam", "--metrics", "OUT/markdup_metrics.txt", "--format", "json"),
    // CollectSequencingArtifactMetrics on tests/data/artifact.bam (make_artifact_bam.py), and
    // ConvertSequencingArtifactToOxoG on Picard 3.5.0's files for it in tests/data/artifact.
    case!("picard_sequencing_artifact", "CollectSequencingArtifactMetrics", "I=ART", "O=OUT/artifact", "R=REF"),
    case!("picard_sequencing_artifact_options", "CollectSequencingArtifactMetrics", "I=ART", "O=OUT/artifact", "R=REF", "CONTEXT_SIZE=0", "CONTEXTS_TO_PRINT=G", "CONTEXTS_TO_PRINT=C", "EXT=.txt", "TANDEM_READS=true", "INCLUDE_DUPLICATES=true", "Q=10"),
    case!("picard_multiple_metrics_artifact", "CollectMultipleMetrics", "I=ART", "O=OUT/sample", "R=REF", "PROGRAM=null", "PROGRAM=CollectSequencingArtifactMetrics", "EXTRA_ARGUMENT=CollectSequencingArtifactMetrics::CONTEXT_SIZE=0", "EXTRA_ARGUMENT=CollectSequencingArtifactMetrics::R=tests/data/ref_100k.fa"),
    case!("picard_convert_sequencing_artifact_to_oxog", "ConvertSequencingArtifactToOxoG", "I=tests/data/artifact/artifact", "O=OUT/artifact"),
    case!("verb_sequencing_artifact", "sequencing-artifact", "ART", "-R", "REF", "-o", "OUT/sample", "--min-ins", "100"),
    case!("verb_convert_sequencing_artifact_to_oxo_g", "convert-sequencing-artifact-to-oxo-g", "tests/data/artifact/artifact", "-o", "OUT/sample"),
    case!("error_sequencing_artifact_no_reference", "CollectSequencingArtifactMetrics", "I=ART", "O=OUT/artifact"),
    case!("error_sequencing_artifact_no_read_group", "CollectSequencingArtifactMetrics", "I=IS", "O=OUT/artifact", "R=REF"),
    case!("error_sequencing_artifact_context_length", "CollectSequencingArtifactMetrics", "I=ART", "O=OUT/artifact", "R=REF", "CONTEXTS_TO_PRINT=AC"),
    case!("error_convert_sequencing_artifact_no_input", "ConvertSequencingArtifactToOxoG", "O=OUT/artifact"),
    // CollectOxoGMetrics on tests/data/oxog.bam (make_oxog.py): two libraries, read 1 G>T damage.
    case!("picard_oxog_metrics", "CollectOxoGMetrics", "I=OXOG", "O=OUT/oxog_metrics.txt", "R=REF"),
    case!("picard_oxog_metrics_contexts_stdout", "CollectOxoGMetrics", "I=OXOG", "R=REF", "CONTEXT_SIZE=2", "CONTEXTS=AACGT", "CONTEXTS=TGCAC", "Q=30", "STOP_AFTER=50"),
    case!("verb_oxo_g_tsv", "oxo-g", "OXOG", "-R", "REF", "--context-size", "0", "--format", "tsv"),
    case!("verb_oxo_g_output", "oxo-g", "OXOG", "-R", "REF", "--no-use-oq", "--minimum-insert-size", "0", "--maximum-insert-size", "0", "-o", "OUT/oxog_metrics.txt"),
    case!("error_oxog_no_read_groups", "CollectOxoGMetrics", "I=IS", "R=REF"),
    case!("error_oxog_contexts", "CollectOxoGMetrics", "I=OXOG", "R=REF", "CONTEXTS=AC", "CONTEXTS=AGA"),
    case!("error_verb_oxo_g_no_reference", "oxo-g", "OXOG"),
    // CheckDuplicateMarking: exit 0 when every queryname agrees, 1 otherwise; the
    // Picard face writes O= only, the verb prints the bad querynames without -o.
    // tests/data/duplicate_marking.bam (tests/data/make_duplicate_marking.py) has six
    // bad records; the coordinate-sorted fixture is sorted first and agrees.
    case!("picard_check_duplicate_marking", "CheckDuplicateMarking", "I=DM", "O=OUT/bad_querynames.txt"),
    case!("picard_check_duplicate_marking_mode", "CheckDuplicateMarking", "I=DM", "MODE=PRIMARY_MAPPED_ONLY", "VERBOSITY=WARNING"),
    case!("picard_check_duplicate_marking_sorted", "CheckDuplicateMarking", "I=IS", "O=OUT/bad_querynames.txt"),
    case!("picard_check_duplicate_marking_cram", "CheckDuplicateMarking", "I=IS_CRAM", "R=REF", "VERBOSITY=ERROR"),
    case!("verb_check_duplicate_marking_stdout", "check-duplicate-marking", "DM"),
    case!("verb_check_duplicate_marking_json", "check-duplicate-marking", "DM", "--mode", "PRIMARY_ONLY", "--format", "json"),
    case!("verb_check_duplicate_marking_output", "check-duplicate-marking", "IS", "-o", "OUT/bad_querynames.txt", "--format", "tsv"),
    case!("error_check_duplicate_marking_mode", "CheckDuplicateMarking", "I=DM", "MODE=NOPE"),
    case!("error_check_duplicate_marking_proper_pair", "CheckDuplicateMarking", "I=DM", "MODE=PRIMARY_PROPER_PAIR_ONLY", "O=OUT/bad_querynames.txt"),
    case!("error_verb_check_duplicate_marking_assume_sorted", "check-duplicate-marking", "DM", "--assume-sorted"),
    // CollectJumpingLibraryMetrics: one row over every INPUT, read in turn.
    case!("picard_jumping_library", "CollectJumpingLibraryMetrics", "I=IS", "O=OUT/jumping_library.txt"),
    case!("picard_jumping_library_stdout", "CollectJumpingLibraryMetrics", "I=IS"),
    case!("picard_jumping_library_two_inputs", "CollectJumpingLibraryMetrics", "I=OR", "I=IS", "O=OUT/jumping_library.txt", "MQ=20", "T=100", "CHIMERA_KB_MIN=1000"),
    case!("picard_jumping_library_cram", "CollectJumpingLibraryMetrics", "I=IS_CRAM", "O=OUT/jumping_library.txt", "R=REF"),
    case!("verb_jumping_library_json", "jumping-library", "OR", "IS", "--tail-limit", "100", "--format", "json"),
    case!("error_jumping_library_assume_sorted", "CollectJumpingLibraryMetrics", "I=IS", "ASSUME_SORTED=true"),
    // FifoBuffer: standard input (closed here, so no byte) to standard output. The log
    // line of DEBUG_FREQUENCY, the verb's note about chain, the options Picard refuses.
    // crates/cli/tests/fifo_buffer.rs copies bytes through pipes.
    case!("picard_fifo_buffer", "FifoBuffer"),
    case!("picard_fifo_buffer_debug", "FifoBuffer", "BUFFER_SIZE=1024", "IO_SIZE=16", "DEBUG_FREQUENCY=1", "NAME=lane1", "VALIDATION_STRINGENCY=SILENT"),
    case!("verb_fifo_buffer", "fifo-buffer", "--buffer-size", "1024", "--debug-frequency", "1"),
    case!("verb_fifo_buffer_quiet", "fifo-buffer", "-q", "--io-size", "16", "--verbosity", "ERROR", "--debug-frequency", "1"),
    case!("error_fifo_buffer_output", "FifoBuffer", "O=OUT/copy.bin"),
    case!("error_fifo_buffer_size", "FifoBuffer", "BUFFER_SIZE=0"),
    case!("error_verb_fifo_buffer_positional", "fifo-buffer", "IS"),
    case!("error_verb_fifo_buffer_io_size", "fifo-buffer", "--io-size", "64k"),
    // BuildBamIndex: the .bai of a fixture BAM, recorded as hex (the BAM's bytes fix it);
    // crates/cli/tests/build_bam_index.rs holds Picard's files and the default name.
    case!("picard_build_bam_index", "BuildBamIndex", "I=IS", "O=OUT/insert_size.bai"),
    case!("picard_build_bam_index_options", "BuildBamIndex", "--INPUT", "MD", "-O", "OUT/markdup.bai", "VALIDATION_STRINGENCY=SILENT", "CREATE_MD5_FILE=true", "R=REF"),
    case!("verb_build_bam_index", "build-bam-index", "OR", "-o", "OUT/orientation.bai", "-v"),
    case!("verb_build_bam_index_no_reads", "build-bam-index", "NO_READS", "-o", "OUT/sub/no_reads.bai"),
    case!("error_build_bam_index_queryname", "BuildBamIndex", "I=DM", "O=OUT/x.bai"),
    case!("error_build_bam_index_assume_sorted", "BuildBamIndex", "I=IS", "O=OUT/x.bai", "ASSUME_SORTED=true"),
    case!("error_verb_build_bam_index_cram", "build-bam-index", "IS_CRAM", "-o", "OUT/x.bai"),
    case!("error_verb_build_bam_index_format", "build-bam-index", "IS", "-o", "OUT/x.bai", "--format", "picard,json"),
    case!("error_verb_build_bam_index_overwrites_input", "build-bam-index", "IS", "-o", "IS"),
    // CollectMtCopyNumberMetrics (docs/06 section 6): tests/data/mt_copy_number.bam
    // (tests/data/make_mt_bams.py) plants chrM depth 100 over autosomal depth 2, so 100;
    // libraries L1 and L2 carry 120 and 80.
    case!("picard_mt_copy_number", "CollectMtCopyNumberMetrics", "I=MT", "O=OUT/mt_copy_number.txt", "LEVEL=LIBRARY", "LEVEL=READ_GROUP"),
    case!("picard_mt_copy_number_stdout", "CollectMtCopyNumberMetrics", "I=MT", "MQ=0", "Q=0"),
    case!("picard_mt_copy_number_multiple_metrics", "CollectMultipleMetrics", "I=MT", "O=OUT/s", "PROGRAM=null", "PROGRAM=CollectMtCopyNumberMetrics", "LEVEL=SAMPLE"),
    case!("verb_mt_copy_number_json", "mt-copy-number", "MT", "--format", "json"),
    case!("verb_mt_copy_number_regions", "mt-copy-number", "MT", "--targets", "MT_TARGETS", "--exclude", "MT_NUMTS", "-o", "OUT/mt_copy_number.txt"),
    case!("chain_mt_copy_number", "chain", "MT", "-o", "OUT/s", "+", "mt-copy-number", "--level", "LIBRARY"),
    case!("error_mt_copy_number_no_mt_contig", "CollectMtCopyNumberMetrics", "I=IS"),
    case!("error_verb_mt_copy_number_mt_contig", "mt-copy-number", "MT", "--mt-contig", "chrQ"),
    case!("error_verb_mt_copy_number_autosome", "mt-copy-number", "MT", "--autosomes", "chrM"),
    case!("error_verb_mt_copy_number_base_quality", "mt-copy-number", "MT", "-Q", "300"),
    // CollectExonCoverageMetrics (docs/exon_coverage.md): a contig the BAM lacks, the chr
    // alias of a BED12 file, the filters and both files.
    case!("picard_exon_coverage", "CollectExonCoverageMetrics", "I=IS", "O=OUT/exons.txt", "ANNOTATION=EXONS", "SUMMARY_OUTPUT=OUT/genes.txt", "MIN_DEPTH=1"),
    case!("picard_exon_coverage_bed12_stdout", "CollectExonCoverageMetrics", "I=IS", "ANNOTATION=EXONS_BED", "MIN_DEPTH=1", "MIN_DEPTH=2"),
    case!("verb_exon_coverage_canonical_cds", "exon-coverage", "IS", "--annotation", "EXONS", "--canonical", "--feature", "CDS", "--format", "tsv"),
    case!("verb_exon_coverage_genes", "exon-coverage", "MD", "--annotation", "EXONS", "--gene-list", "EXON_GENES", "--gene", "GENE_A", "--min-depth", "1", "--min-depth", "3", "-o", "OUT/exons.txt", "--summary-output", "OUT/genes.txt"),
    case!("verb_exon_coverage_transcript_json", "exon-coverage", "IS", "--annotation", "EXONS", "--transcript", "TA2", "--min-depth", "1", "--format", "json"),
    case!("error_exon_coverage_no_annotation", "CollectExonCoverageMetrics", "I=IS"),
    case!("error_exon_coverage_feature", "CollectExonCoverageMetrics", "I=IS", "ANNOTATION=EXONS", "FEATURE=gene"),
    case!("error_verb_exon_coverage_unknown_gene", "exon-coverage", "IS", "--annotation", "EXONS", "--gene", "GENE_E"),
    case!("error_verb_exon_coverage_summary_is_input", "exon-coverage", "IS", "--annotation", "EXONS", "--summary-output", "EXONS"),
    // CollectAdapterContentMetrics (docs/06 section 7): tests/data/adapter_content.bam
    // (tests/data/make_adapter_bams.py --fixture), both read ends, two libraries.
    case!("picard_adapter_content", "CollectAdapterContentMetrics", "I=AD", "O=OUT/adapter_content.txt", "LEVEL=LIBRARY"),
    case!("picard_adapter_content_stdout", "CollectAdapterContentMetrics", "I=AD", "ADAPTER_SEQUENCE=Universal=AGATCGGAAGAGC", "ADAPTER_SEQUENCE=CTGTCTCTTATAC", "ADAPTER_KMER=13", "INCLUDE_DUPLICATES=false"),
    case!("picard_adapter_content_multiple_metrics", "CollectMultipleMetrics", "I=AD", "O=OUT/s", "PROGRAM=null", "PROGRAM=CollectAdapterContentMetrics"),
    case!("verb_adapter_content_json", "adapter-content", "AD", "--adapter-sequence", "U=AGATCGGAAGAG", "--pf-reads-only", "--format", "json"),
    case!("chain_adapter_content", "chain", "AD", "-o", "OUT/s", "+", "adapter-content", "--level", "READ_GROUP", "--adapter-kmer", "8"),
    case!("error_adapter_content_kmer", "CollectAdapterContentMetrics", "I=AD", "ADAPTER_KMER=13"),
    case!("error_verb_adapter_content_sequence", "adapter-content", "AD", "--adapter-sequence", "x=ACGTNACGTACGT"),
    // CollectDuplicateByTileMetrics (docs/06 section 8): the planted tiles of
    // tests/data/make_tile_bams.py, markdup.bam before and after marking, a BAM
    // whose names give no tile and that was never marked.
    case!("picard_duplicate_by_tile", "CollectDuplicateByTileMetrics", "I=DBT", "O=OUT/duplicate_by_tile.txt"),
    case!("picard_duplicate_by_tile_stdout", "CollectDuplicateByTileMetrics", "I=MD", "OUTLIER_SD=1"),
    case!("verb_duplicate_by_tile_json", "duplicate-by-tile", "DBT", "--outlier-sd", "0.5", "--format", "json"),
    case!("verb_duplicate_by_tile_unmarked", "duplicate-by-tile", "IS", "-o", "OUT/duplicate_by_tile.txt"),
    case!("verb_duplicate_by_tile_no_names", "duplicate-by-tile", "MD", "--read-name-regex", "null", "-q"),
    case!("chain_duplicate_by_tile", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "--tagging-policy", "All", "+", "duplicate-by-tile", "+", "duplicate-metrics"),
    case!("error_duplicate_by_tile_level", "CollectDuplicateByTileMetrics", "I=DBT", "METRIC_ACCUMULATION_LEVEL=SAMPLE"),
    case!("error_verb_duplicate_by_tile_outlier_sd", "duplicate-by-tile", "DBT", "--outlier-sd", "-1"),
    case!("error_verb_duplicate_by_tile_regex", "duplicate-by-tile", "DBT", "--read-name-regex", "(x"),
    // CollectTelomereMetrics (docs/telomere.md): tests/data/telomere.bam holds
    // the planted reads of tests/data/make_telomere_bams.py, two read groups.
    case!("picard_telomere", "CollectTelomereMetrics", "I=TEL", "O=OUT/telomere.txt", "LEVEL=SAMPLE", "LEVEL=READ_GROUP"),
    case!("picard_telomere_stdout_duplicates", "CollectTelomereMetrics", "I=TEL", "COUNT_DUPLICATES=true", "K=20"),
    case!("picard_telomere_multiple_metrics", "CollectMultipleMetrics", "I=TEL", "O=OUT/s", "PROGRAM=null", "PROGRAM=CollectTelomereMetrics", "LEVEL=LIBRARY"),
    case!("verb_telomere_json", "telomere", "TEL", "--repeat", "ttaggg", "--format", "json"),
    case!("verb_telomere_no_estimate", "telomere", "IS", "-o", "OUT/telomere.txt"),
    case!("chain_telomere", "chain", "TEL", "-o", "OUT/s", "+", "telomere", "--level", "READ_GROUP"),
    case!("error_verb_telomere_repeat", "telomere", "TEL", "--repeat", "TTAGGN"),
    case!("error_verb_telomere_threshold", "telomere", "TEL", "-K", "0"),
    case!("error_telomere_ends", "CollectTelomereMetrics", "I=TEL", "TELOMERE_ENDS=0"),
    // CollectIndexDepthMetrics (docs/06 section 10): the planted counts of
    // tests/data/index_depth.bam from its .bai; a BAM without an index, a
    // CRAM and an option that needs a whole read are refused.
    case!("picard_index_depth", "CollectIndexDepthMetrics", "I=ID", "O=OUT/index_depth.txt"),
    case!("verb_index_depth_read_length_tsv", "index-depth", "ID", "--read-length", "150", "--format", "tsv"),
    case!("verb_index_depth_one_contig_json", "index-depth", "IS", "--format", "json"),
    case!("error_index_depth_cram", "CollectIndexDepthMetrics", "I=IS_CRAM"),
    case!("error_index_depth_stop_after", "CollectIndexDepthMetrics", "I=ID", "STOP_AFTER=10"),
    case!("error_verb_index_depth_no_index", "index-depth", "MD"),
    case!("error_verb_index_depth_sample", "index-depth", "ID", "--read-length-sample", "0"),
];

/// Formats (docs/formats.md): `convert` in both directions and to every
/// format, `--format` lists on a single-file, a multi-file and a BAM verb,
/// the new formats of `check`, and `qc --also`. `tests/data/insert_size_metrics.json`
/// is `convert` of Picard 3.5.0's insert size file for the fixture BAM;
/// `tests/data/no_reads.bam` is that BAM's header and no read.
#[rustfmt::skip]
pub const FORMAT_CASES: &[Case] = &[
    case!("convert_picard_to_json", "convert", "PIC_ASM"),
    case!("convert_json_to_picard", "convert", "INS_JSON"),
    case!("convert_csv_histogram", "convert", "PIC_INS", "--format", "csv", "--table", "histogram"),
    case!("convert_markdown", "convert", "PIC_DUP", "--format", "md"),
    case!("convert_jsonl_sample", "convert", "INS_JSON", "--format", "jsonl", "--sample", "S1"),
    case!("convert_list_output", "convert", "PIC_INS", "--format", "tsv,json,csv,jsonl,markdown,human,picard", "-o", "OUT/insert_size.tsv"),
    case!("error_convert_not_metrics", "convert", "REF"),
    case!("error_convert_missing", "convert", "tests/data/nope.txt"),
    case!("error_convert_list_stdout", "convert", "PIC_INS", "--format", "json,csv"),
    case!("error_convert_table", "convert", "PIC_INS", "--format", "tsv", "--table", "HsMetrics"),
    case!("error_convert_overwrites_input", "convert", "INS_JSON", "-o", "INS_JSON"),
    case!("verb_insert_size_csv", "insert-size", "IS", "--format", "csv"),
    case!("verb_insert_size_jsonl", "insert-size", "IS", "--format", "jsonl", "--sample", "S1"),
    case!("verb_quality_yield_markdown", "quality-yield", "IS", "--format", "markdown"),
    case!("verb_insert_size_format_list", "insert-size", "IS", "--format", "picard,json,tsv", "-o", "OUT/insert_size.txt", "--sample", "S1"),
    case!("verb_multiple_metrics_format_list", "multiple-metrics", "IS", "-o", "OUT/sample", "--program", "CollectQualityYieldMetrics", "--program", "CollectInsertSizeMetrics", "--format", "picard,csv"),
    case!("verb_mark_duplicates_format_list", "mark-duplicates", "MD", "-o", "OUT/marked.bam", "--metrics", "OUT/markdup_metrics.txt", "--format", "picard,json"),
    case!("error_verb_format_list_stdout", "insert-size", "IS", "--format", "json,tsv"),
    case!("error_verb_format_twice", "insert-size", "IS", "--format", "tsv,tsv", "-o", "OUT/insert_size.tsv"),
    case!("error_verb_multiple_metrics_format", "multiple-metrics", "IS", "-o", "OUT/sample", "--format", "json,picard"),
    case!("check_generic_junit", "check", "PICARD", "--format", "junit"),
    case!("check_junit_fail_on_warn", "check", "PICARD", "--format", "junit", "--fail-on", "warn"),
    case!("check_clinical_panel_markdown", "check", "PICARD", "--preset", "clinical-panel", "--format", "markdown"),
    case!("check_generic_multiqc", "check", "PICARD", "--format", "multiqc"),
    case!("check_format_list", "check", "PICARD", "--format", "text,junit,markdown,multiqc,json,jsonl", "-o", "OUT/check.txt"),
    case!("error_check_format_list_stdout", "check", "PICARD", "--format", "text,junit"),
    case!("error_check_format", "check", "PICARD", "--format", "xml"),
    case!("qc_also", "qc", "IS", "-o", "OUT/sample", "--also", "json,tsv,markdown,junit,multiqc", "--date", "2026-01-02 03:04:05 UTC"),
    case!("error_qc_also", "qc", "IS", "-o", "OUT/sample", "--also", "prquet"),
    case!("plan_also", "plan", "IS", "-o", "OUT/sample", "--also", "json,markdown"),
    case!("plan_also_jsonl", "plan", "IS", "-o", "OUT/sample", "--also", "csv,junit,multiqc", "--format", "jsonl"),
    case!("verb_insert_size_json_picard", "insert-size", "IS", "--format", "json,picard", "-o", "OUT/insert_size.json"),
    case!("error_check_overwrites_input", "check", "PICARD", "-o", "PIC_INS"),
    case!("qc_also_no_reads", "qc", "NO_READS", "-o", "OUT/sample", "--also", "json,csv,junit", "--date", "2026-01-02 03:04:05 UTC"),
    // XLSX and DOCX (wave W21): each recorded as its size and its parts.
    case!("convert_xlsx_docx", "convert", "PIC_INS", "--format", "xlsx,docx", "-o", "OUT/insert_size.xlsx"),
    case!("convert_hs_xlsx_docx", "convert", "tests/data/picard/NA12878/NA12878.hs_metrics", "--format", "xlsx,docx", "-o", "OUT/hs.xlsx"),
    case!("verb_insert_size_xlsx_docx", "insert-size", "IS", "--format", "picard,xlsx,docx", "-o", "OUT/insert_size.txt", "--sample", "S1"),
    case!("verb_multiple_metrics_docx", "multiple-metrics", "IS", "-o", "OUT/sample", "--program", "CollectQualityYieldMetrics", "--format", "picard,docx"),
    case!("qc_also_xlsx_docx", "qc", "NO_READS", "-o", "OUT/sample", "--also", "xlsx,docx", "--date", "2026-01-02 03:04:05 UTC"),
    case!("chain_also_xlsx", "chain", "IS", "-o", "OUT/s", "--also", "xlsx", "+", "quality-yield"),
    case!("error_convert_reads_xlsx", "convert", "INS_XLSX"),
    case!("error_verb_xlsx_stdout_list", "insert-size", "IS", "--format", "xlsx,docx"),
    case!("error_convert_unresolved_output", "convert", "PIC_INS", "--format", "xlsx", "-o", "OUT/nodir/../insert_size.xlsx"),
    // The SQL dump (docs/formats.md "SQL dump"); tests/data/insert_size_metrics.sql is
    // `convert PIC_INS --format sql`.
    case!("convert_sql", "convert", "PIC_INS", "--format", "sql", "--sample", "NA12878"),
    case!("convert_sql_list", "convert", "INS_JSON", "--format", "picard,sql", "-o", "OUT/insert_size.txt"),
    case!("error_convert_reads_sql", "convert", "INS_SQL"),
    case!("verb_insert_size_sql", "insert-size", "IS", "--format", "picard,sql", "-o", "OUT/insert_size.txt", "--sample", "S1"),
    case!("verb_multiple_metrics_sql", "multiple-metrics", "IS", "-o", "OUT/sample", "--program", "CollectQualityYieldMetrics", "--program", "CollectInsertSizeMetrics", "--format", "picard,sql"),
    case!("qc_also_sql", "qc", "IS", "-o", "OUT/sample", "--also", "sql", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_also_sql_no_reads", "qc", "NO_READS", "-o", "OUT/sample", "--also", "sql", "--date", "2026-01-02 03:04:05 UTC"),
    case!("plan_also_sql", "plan", "IS", "-o", "OUT/sample", "--also", "sql,markdown"),
    case!("chain_also_sql", "chain", "IS", "-o", "OUT/s", "--also", "sql", "+", "insert-size", "+", "quality-yield"),
];

/// The forms that write or read Parquet, run only in a build with the
/// feature `parquet` (a cli feature, on by default).
#[rustfmt::skip]
pub const PARQUET_CASES: &[Case] = &[
    // Parquet (wave W21): tests/data/insert_size_metrics.parquet and its two
    // companions are `convert` of Picard's insert size file.
    case!("convert_picard_to_parquet", "convert", "PIC_INS", "--format", "parquet", "-o", "OUT/insert_size.parquet"),
    case!("convert_parquet_to_picard", "convert", "INS_PQ"),
    case!("convert_parquet_list", "convert", "INS_PQ", "--format", "json,csv,parquet", "-o", "OUT/insert_size.json", "--sample", "S1"),
    case!("verb_insert_size_parquet", "insert-size", "IS", "--format", "parquet", "-o", "OUT/insert_size.parquet", "--sample", "S1"),
    case!("verb_quality_distribution_parquet", "quality-score-distribution", "IS", "--format", "picard,parquet", "-o", "OUT/quality.txt"),
    case!("verb_multiple_metrics_parquet", "multiple-metrics", "IS", "-o", "OUT/sample", "--program", "CollectQualityYieldMetrics", "--program", "CollectInsertSizeMetrics", "--format", "picard,parquet"),
    case!("qc_also_parquet", "qc", "IS", "-o", "OUT/sample", "--also", "parquet,json", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_also_no_reads_parquet", "qc", "NO_READS", "-o", "OUT/sample", "--also", "parquet", "--date", "2026-01-02 03:04:05 UTC"),
    case!("chain_taps_parquet", "chain", "IS", "-o", "OUT/sample", "--format", "picard,parquet", "+", "quality-yield", "+", "insert-size"),
    case!("plan_also_parquet", "plan", "IS", "-o", "OUT/sample", "--also", "parquet"),
    case!("error_verb_parquet_stdout", "insert-size", "IS", "--format", "parquet"),
    case!("error_convert_parquet_stdout", "convert", "PIC_INS", "--format", "parquet"),
    case!("error_convert_parquet_long", "convert", "INS_PQ_LONG"),
    case!("error_convert_overwrites_parquet_companion", "convert", "INS_PQ", "-o", "tests/data/insert_size_metrics.histogram.parquet"),
    // The four W21 formats in one list: one file set with the Parquet companions.
    case!("verb_insert_size_w21_list", "insert-size", "IS", "--format", "picard,parquet,xlsx,docx,sql", "-o", "OUT/insert_size.txt", "--sample", "S1"),
    case!("verb_multiple_metrics_w21_list", "multiple-metrics", "IS", "-o", "OUT/sample", "--program", "CollectInsertSizeMetrics", "--format", "picard,parquet,xlsx,sql"),
];

/// `chain` (docs/chaining.md): the two documented examples from the command
/// line and from their plan files, names and formats, both spellings, a
/// CRAM, standard output, a failing tap and a failing transform; the plan
/// text of `--dry-run` and `plan`; and the usage errors, each found before
/// the first read. `tests/data/chain_markdup.toml` and `chain_taps.toml`
/// are the plan files of the two examples; `chain_bad_key.toml` has a
/// misspelled option and `chain_writes_plan.toml` names itself as the
/// output of its step.
#[rustfmt::skip]
pub const CHAIN_CASES: &[Case] = &[
    // Example 1: mark-duplicates, four collectors on the marked records, the marked BAM.
    case!("chain_mark_duplicates", "chain", "MD", "-R", "REF", "-o", "OUT/sample", "+", "mark-duplicates", "+", "alignment-summary", "+", "insert-size", "+", "quality-yield", "+", "duplicate-metrics", "+", "write", "--index"),
    case!("chain_plan_file", "chain", "--plan", "PLAN_MD", "-o", "OUT/sample"),
    // Example 2: four collectors on one read, no transform (the pass of qc_generic).
    case!("chain_taps", "chain", "IS", "-o", "OUT/sample", "+", "quality-yield", "+", "alignment-summary", "+", "insert-size", "+", "duplicate-metrics"),
    case!("chain_taps_formats", "chain", "IS", "-o", "OUT/sample", "--format", "picard,json", "--sample", "S1", "+", "quality-yield", "--no-use-original-qualities", "+", "alignment-summary", "--level", "SAMPLE", "--level", "LIBRARY", "--stop-after", "8", "+", "insert-size", "--minimum-pct", "0.1", "+", "duplicate-metrics"),
    case!("chain_taps_plan_file", "chain", "--plan", "PLAN_TAPS", "-o", "OUT/sample"),
    // Names: a tap in front of the transform, --as, a step's own -o and --format, --also.
    case!("chain_names", "chain", "MD", "-o", "OUT/s", "--also", "csv,markdown", "+", "quality-yield", "+", "mark-duplicates", "--as", "dedup", "--remove-duplicates", "+", "insert-size", "+", "quality-yield", "-o", "OUT/own.txt", "--format", "picard,tsv", "+", "write", "OUT/kept.bam", "--compression-level", "9"),
    case!("chain_picard_spellings", "chain", "I=MD", "O=OUT/s", "+", "MarkDuplicates", "TAGGING_POLICY=All", "M=OUT/dup.txt", "+", "CollectInsertSizeMetrics", "M=0.1", "+", "write", "O=OUT/marked.bam", "CREATE_INDEX=true", "COMPRESSION_LEVEL=1"),
    case!("chain_cram", "chain", "IS_CRAM", "-R", "REF", "-o", "OUT/s", "+", "insert-size", "+", "write"),
    case!("chain_stdout_tap", "chain", "IS", "-q", "+", "quality-yield", "-o", "-"),
    case!("chain_gc_bias_and_hs", "chain", "IS", "-R", "REF", "-o", "OUT/s", "+", "gc-bias", "+", "hs-metrics", "--panel", "IL", "--sample-size", "1000"),
    case!("chain_sequencing_artifact", "chain", "ART", "-R", "REF", "-o", "OUT/s", "+", "sequencing-artifact", "+", "quality-yield"),
    case!("chain_verbose", "chain", "MD", "-o", "OUT/s", "-v", "+", "mark-duplicates", "+", "write"),
    case!("chain_write_no_index", "chain", "DM", "+", "write", "OUT/q.bam", "--index"),
    case_in_out!("chain_no_output", "chain", "IS", "+", "quality-yield"),
    // A failing tap fails alone; a failing transform stops its segment. Exit 1.
    case!("chain_failing_tap", "chain", "DM", "-o", "OUT/s", "+", "quality-yield", "--no-assume-sorted", "+", "mark-duplicates", "+", "insert-size", "+", "write"),
    case!("chain_failing_transform", "chain", "IS", "-o", "OUT/s", "+", "quality-yield", "+", "mark-duplicates", "+", "insert-size", "+", "write"),
    // The plan: --dry-run, the plan file, the plan verb, a pipe, a spill estimate.
    case!("chain_dry_run", "chain", "MD", "-R", "REF", "-o", "OUT/sample", "--dry-run", "+", "mark-duplicates", "+", "alignment-summary", "+", "insert-size", "+", "quality-yield", "+", "duplicate-metrics", "+", "write", "--index"),
    case!("chain_dry_run_plan_file", "chain", "--plan", "PLAN_MD", "-o", "OUT/sample", "--dry-run"),
    case!("plan_chain", "plan", "MD", "-o", "OUT/s", "+", "quality-yield", "+", "mark-duplicates", "--as", "dedup", "+", "insert-size", "+", "write"),
    case!("plan_chain_taps", "plan", "chain", "IS", "-o", "OUT/s", "--format", "picard,json", "--also", "markdown", "+", "quality-yield", "+", "insert-size", "-o", "-"),
    case!("plan_chain_plan_file", "plan", "--plan", "PLAN_TAPS"),
    case!("chain_dry_run_stdin", "chain", "-", "--tmp-dir", "OUT/tmp", "--dry-run", "+", "mark-duplicates", "+", "quality-yield", "+", "write", "-"),
    case!("chain_dry_run_spill", "chain", "IS_CRAM", "-R", "REF", "--dry-run", "+", "mark-duplicates", "--max-records-in-ram", "5", "+", "sequencing-artifact", "+", "write", "-"),
    // Usage errors: exit 2 before the first read, the step named by number and verb.
    case!("error_chain_unknown_option", "chain", "IS", "+", "quality-yield", "+", "insert-size", "--minmum-pct", "0.1"),
    case!("error_chain_unknown_step", "chain", "IS", "+", "inser-size"),
    case!("error_chain_no_step", "chain", "IS"),
    case!("error_chain_no_source", "chain", "+", "write", "OUT/x.bam"),
    case!("error_chain_empty_step", "chain", "IS", "+", "+", "write"),
    case!("error_chain_two_sources", "chain", "IS", "OR", "+", "insert-size"),
    case!("error_chain_unknown_chain_option", "chain", "IS", "--thread", "2", "+", "insert-size"),
    case!("error_chain_write_cram", "chain", "IS", "+", "write", "OUT/x.cram"),
    case!("error_chain_write_fastq", "chain", "IS", "+", "write", "OUT/x.fastq.gz"),
    case!("error_chain_write_option", "chain", "IS", "+", "write", "OUT/x.bam", "--indx"),
    case!("chain_two_mark_duplicates", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "+", "quality-yield", "+", "mark-duplicates"),
    case!("error_chain_one_file_twice", "chain", "IS", "-o", "OUT/s", "+", "insert-size", "+", "insert-size"),
    case!("error_chain_overwrites_input", "chain", "MD", "+", "mark-duplicates", "+", "write", "MD"),
    case!("error_chain_not_a_step", "chain", "IS", "+", "non-n-fasta-size"),
    case!("error_chain_fifo_buffer", "chain", "MD", "+", "mark-duplicates", "+", "fifo-buffer", "--buffer-size", "1024", "+", "write", "-"),
    case!("error_chain_build_bam_index", "chain", "MD", "+", "mark-duplicates", "+", "build-bam-index", "+", "write", "OUT/marked.bam"),
    case!("error_chain_bad_number", "chain", "IS", "+", "insert-size", "--minimum-pct", "abc"),
    case!("error_chain_step_input", "chain", "IS", "+", "insert-size", "OR"),
    case!("error_chain_step_threads", "chain", "IS", "+", "insert-size", "--threads", "2"),
    // From the 0.22.0 review: the help of an unknown step names its number, a thread count
    // over 256, a value only the tool can judge (behind a transform too), an output
    // through a missing directory and back.
    case!("error_chain_unknown_step_help", "chain", "IS", "+", "quality-yield", "+", "inser-size", "--help"),
    case!("error_chain_threads_maximum", "chain", "IS", "--threads", "100000000", "+", "insert-size"),
    case!("error_chain_tap_level", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "+", "insert-size", "--level", "NOPE"),
    case!("error_chain_output_through_missing_directory", "chain", "IS", "+", "write", "OUT/missing/../x.bam"),
    // A number the tool refuses without a header, and a check only the stand-alone tool ran.
    case!("error_chain_tap_context_size", "chain", "MD", "-R", "REF", "-o", "OUT/s", "+", "mark-duplicates", "+", "sequencing-artifact", "--context-size", "99"),
    case!("error_chain_tap_insert_sizes", "chain", "ART", "-R", "REF", "-o", "OUT/s", "+", "sequencing-artifact", "--maximum-insert-size", "10"),
    case!("error_chain_missing_required", "chain", "IS", "+", "hs-metrics", "--baits", "IL"),
    case!("error_chain_transform_output", "chain", "MD", "+", "mark-duplicates", "-o", "OUT/x.bam"),
    case!("error_chain_transform_option", "chain", "MD", "+", "mark-duplicates", "--tagging-policy", "Some"),
    case!("error_chain_format_first", "chain", "IS", "--format", "json", "+", "insert-size"),
    case!("error_chain_also_junit", "chain", "IS", "--also", "junit", "+", "insert-size"),
    case!("error_chain_two_stdout", "chain", "IS", "+", "quality-yield", "-o", "-", "+", "write", "-"),
    case!("error_chain_cram_no_reference", "chain", "IS_CRAM", "+", "insert-size"),
    case!("error_chain_plan_unknown_key", "chain", "--plan", "PLAN_BAD"),
    case!("error_chain_plan_and_steps", "chain", "--plan", "PLAN_MD", "+", "write"),
    case!("error_chain_plan_overwrites_itself", "chain", "--plan", "PLAN_SELF"),
    case!("error_chain_empty_prefix", "chain", "IS", "-o", "", "+", "insert-size"),
    case!("error_chain_step_also", "chain", "IS", "+", "insert-size", "--also", "json"),
    case!("error_chain_step_empty_output", "chain", "IS", "+", "gc-bias", "-o", ""),
    case!("error_plan_chain_unknown_step", "plan", "IS", "+", "inser-size"),
    // An input that is not there: exit 1, as on every verb.
    case!("error_chain_missing_source", "chain", "tests/data/nope.bam", "+", "quality-yield"),
    case!("error_chain_plan_missing", "chain", "--plan", "tests/data/nope.toml"),
    // ViewSam: SAM text on standard output as htsjdk writes it; no OUTPUT option. The
    // interval list is applied as Picard's index query (insert_size.bam.bai is there).
    case!("picard_view_sam", "ViewSam", "I=MD"),
    case!("picard_view_sam_header_only", "ViewSam", "I=IS", "HEADER_ONLY=true"),
    case!("picard_view_sam_filters", "ViewSam", "I=MD", "RECORDS_ONLY=true", "ALIGNMENT_STATUS=Unaligned", "PF_STATUS=PF"),
    case!("picard_view_sam_intervals", "ViewSam", "I=IS", "INTERVAL_LIST=IL", "RECORDS_ONLY=true"),
    case!("picard_view_sam_cram", "ViewSam", "I=IS_CRAM", "R=REF", "RECORDS_ONLY=true"),
    case!("verb_view_sam_output", "view-sam", "MD", "-o", "OUT/view.sam", "--alignment-status", "Aligned"),
    case!("verb_view_sam_tsv", "view-sam", "IS", "--format", "tsv"),
    case!("error_view_sam_header_and_records", "ViewSam", "I=IS", "HEADER_ONLY=true", "RECORDS_ONLY=true"),
    case!("error_view_sam_output", "ViewSam", "I=IS", "O=OUT/view.sam"),
    case!("error_view_sam_status", "ViewSam", "I=IS", "ALIGNMENT_STATUS=aligned"),
    // SAM text input (tests/data/markdup.sam, the text ViewSam prints for markdup.bam):
    // told by its first line, read at VALIDATION_STRINGENCY, no note about the option.
    case!("picard_view_sam_sam", "ViewSam", "I=MD_SAM", "VALIDATION_STRINGENCY=LENIENT", "RECORDS_ONLY=true"),
    case!("picard_insert_size_sam", "CollectInsertSizeMetrics", "I=MD_SAM", "O=OUT/insert_size.txt"),
    case!("picard_mark_duplicates_sam", "MarkDuplicates", "I=MD_SAM", "O=OUT/marked.bam", "M=OUT/marked.txt", "PROGRAM_GROUP_COMMAND_LINE=pinned"),
    case!("chain_sam_source", "chain", "MD_SAM", "-o", "OUT/s", "+", "quality-yield", "+", "insert-size"),
    case!("error_input_not_sam", "CollectQualityYieldMetrics", "I=REF"),
    // `write` to SAM text: by the name, or on standard output with --output-format sam.
    case!("chain_write_sam", "chain", "IS", "+", "write", "OUT/x.sam"),
    case!("chain_write_sam_stdout", "chain", "MD", "-q", "-o", "OUT/s", "+", "mark-duplicates", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "write", "-", "--output-format", "sam"),
    case!("error_chain_write_sam_index", "chain", "IS", "+", "write", "OUT/x.sam", "--index"),
    case!("error_chain_write_output_format", "chain", "IS", "+", "write", "OUT/x.bam", "--output-format", "fastq"),
    // SortSam: the Picard face, the verb, SAM text by the name, and the errors Picard gives.
    case!("picard_sort_sam_queryname", "SortSam", "I=MD", "O=OUT/sorted.bam", "SORT_ORDER=queryname"),
    case!("picard_sort_sam_coordinate_index", "SortSam", "I=DM", "O=OUT/sorted.bam", "SO=coordinate", "CREATE_INDEX=true", "CREATE_MD5_FILE=true", "MAX_RECORDS_IN_RAM=2"),
    case!("picard_sort_sam_sam_output", "SortSam", "I=MD_SAM", "O=OUT/sorted.sam", "SORT_ORDER=queryname"),
    case!("picard_sort_sam_duplicate", "SortSam", "I=IS", "O=OUT/sorted.bam", "SORT_ORDER=duplicate"),
    case!("verb_sort_sam", "sort-sam", "MD", "-o", "OUT/sorted.bam", "--sort-order", "queryname", "--max-records-in-ram", "5"),
    case!("error_sort_sam_unsorted", "SortSam", "I=MD", "O=OUT/sorted.bam", "SORT_ORDER=unsorted"),
    case!("error_sort_sam_missing_mc", "SortSam", "I=MD", "O=OUT/sorted.bam", "SORT_ORDER=duplicate"),
    case!("error_sort_sam_cram_output", "SortSam", "I=MD", "O=OUT/sorted.cram", "SORT_ORDER=queryname"),
    // Two barriers in one chain: sort, mark (spooled), sort, write.
    case!("chain_two_barriers", "chain", "MD", "-o", "OUT/s", "+", "sort-sam", "--sort-order", "queryname", "+", "mark-duplicates", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "sort-sam", "--sort-order", "coordinate", "+", "write", "OUT/out.bam", "--index"),
    case!("chain_dry_run_two_barriers", "chain", "MD", "-o", "OUT/s", "--sort-memory", "4K", "--dry-run", "+", "sort-sam", "--sort-order", "queryname", "+", "mark-duplicates", "+", "sort-sam", "--sort-order", "coordinate", "+", "write", "OUT/out.bam", "--index"),
    case!("error_chain_free_space", "chain", "MD", "-o", "OUT/s", "--free-space", "100", "+", "sort-sam", "-SO", "queryname", "+", "write"),
];

/// Manifest 2, kept streams and qc as the last step (W14, docs/chaining.md
/// sections 27 to 29): single runs, the plan text and every new error.
#[rustfmt::skip]
pub const CHAIN_MANIFEST_CASES: &[Case] = &[
    case!("chain_keep", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "--keep", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "insert-size"),
    case!("chain_keep_queryname", "chain", "MD", "-o", "OUT/s", "+", "sort-sam", "--sort-order", "queryname", "--keep", "+", "quality-yield"),
    case!("chain_resume_first_run", "chain", "MD", "-o", "OUT/s", "--resume", "+", "quality-yield", "+", "mark-duplicates", "+", "insert-size"),
    case!("chain_qc_step", "chain", "IS", "-o", "OUT/sample", "+", "insert-size", "+", "qc", "--date", "2026-01-02 03:04:05 UTC"),
    case!("chain_qc_step_transform", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "qc", "--date", "2026-01-01 00:00:00 UTC", "--also", "junit,markdown", "--fail-on", "warn"),
    case!("chain_qc_step_wgs", "chain", "IS", "-R", "REF", "-o", "OUT/s", "+", "qc", "--preset", "wgs", "--date", "2026-01-01 00:00:00 UTC"),
    case!("chain_qc_step_wgs_kept", "chain", "MD", "-R", "REF", "-o", "OUT/s", "+", "mark-duplicates", "--keep", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "qc", "--preset", "wgs", "--date", "2026-01-01 00:00:00 UTC"),
    case!("chain_dry_run_qc", "chain", "MD", "-o", "OUT/s", "--dry-run", "+", "mark-duplicates", "+", "insert-size", "+", "qc", "--preset", "wgs"),
    case!("plan_chain_keep", "plan", "MD", "-o", "OUT/s", "+", "mark-duplicates", "--keep", "+", "sort-sam", "-SO", "queryname", "--keep", "+", "write"),
    case!("chain_qc_step_help", "chain", "IS", "+", "qc", "--help"),
    case!("error_chain_resume_stdin", "chain", "-", "--resume", "+", "insert-size"),
    case!("error_chain_keep_on_tap", "chain", "MD", "+", "insert-size", "--keep"),
    case!("error_chain_keep_and_write", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "--keep", "+", "write"),
    case!("error_chain_keep_on_chain", "chain", "MD", "-o", "OUT/s", "--keep", "+", "mark-duplicates"),
    case!("error_chain_plan_keep_on_tap", "chain", "--plan", "PLAN_KEEP_TAP", "-o", "OUT/s"),
    case!("chain_dry_run_qc_hs", "chain", "IS", "-R", "REF", "-o", "OUT/s", "--dry-run", "+", "hs-metrics", "--bait-intervals", "IL", "--target-intervals", "IL", "+", "qc", "--preset", "clinical-panel"),
    case!("error_chain_qc_not_last", "chain", "IS", "+", "qc", "+", "insert-size"),
    case!("error_chain_qc_also_json", "chain", "IS", "+", "qc", "--also", "json"),
    case!("error_chain_qc_preset", "chain", "IS", "+", "qc", "--preset", "nope"),
    case!("error_chain_qc_output", "chain", "IS", "+", "qc", "-o", "OUT/s"),
    case!("error_chain_qc_input", "chain", "IS", "+", "qc", "OR"),
    case!("error_chain_qc_strand", "chain", "IS", "+", "qc", "--strand", "NONE"),
];

/// Commands recorded after earlier commands ran in the same output
/// directory: `chain --resume` against the manifest of the run before.
pub struct Sequence {
    pub name: &'static str,
    /// The commands run first, unrecorded.
    pub before: &'static [&'static [&'static str]],
    pub argv: &'static [&'static str],
}

/// The gate of docs/07 W14: five steps, step 2 keeps its stream; the same
/// chain again skips every step; a changed option of step 3 reruns steps
/// 3, 4 and 5 and reads the kept stream of step 2.
pub const RESUME_FIRST: &[&str] = &[
    "chain",
    "MD",
    "-o",
    "OUT/s",
    "--resume",
    "+",
    "quality-yield",
    "+",
    "mark-duplicates",
    "--keep",
    "--program-group-command-line",
    "pinned",
    "--program-group-version",
    "pinned",
    "+",
    "sort-sam",
    "-SO",
    "queryname",
    "--max-records-in-ram",
    "5",
    "+",
    "insert-size",
    "+",
    "write",
];

#[rustfmt::skip]
pub const RESUME_CASES: &[Sequence] = &[
    Sequence { name: "chain_resume_skips", before: &[RESUME_FIRST], argv: RESUME_FIRST },
    Sequence { name: "chain_resume_option_change", before: &[RESUME_FIRST], argv: &["chain", "MD", "-o", "OUT/s", "--resume", "+", "quality-yield", "+", "mark-duplicates", "--keep", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "sort-sam", "-SO", "queryname", "--max-records-in-ram", "7", "+", "insert-size", "+", "write"] },
    Sequence { name: "plan_chain_resume_option_change", before: &[RESUME_FIRST], argv: &["plan", "MD", "-o", "OUT/s", "--resume", "+", "quality-yield", "+", "mark-duplicates", "--keep", "--program-group-command-line", "pinned", "--program-group-version", "pinned", "+", "sort-sam", "-SO", "queryname", "--max-records-in-ram", "7", "+", "insert-size", "+", "write"] },
    Sequence { name: "chain_resume_qc", before: &[&["chain", "IS", "-o", "OUT/s", "--resume", "+", "insert-size", "+", "qc", "--date", "2026-01-01 00:00:00 UTC"]], argv: &["chain", "IS", "-o", "OUT/s", "--resume", "+", "insert-size", "+", "qc", "--date", "2026-01-01 00:00:00 UTC"] },
    Sequence { name: "chain_resume_removes_stale", before: &[&["chain", "MD", "-o", "OUT/s", "--resume", "+", "insert-size", "+", "quality-yield", "+", "write", "OUT/out.bam", "--index"]], argv: &["chain", "MD", "-o", "OUT/s", "--resume", "+", "insert-size", "+", "write", "OUT/out.bam"] },
    Sequence { name: "chain_resume_leaves_a_write", before: &[&["chain", "MD", "-o", "OUT/s", "--resume", "+", "mark-duplicates", "+", "write", "OUT/deliver/final.bam", "--index", "+", "insert-size"]], argv: &["chain", "MD", "-o", "OUT/s", "--resume", "+", "mark-duplicates", "+", "insert-size"] },
    Sequence { name: "chain_resume_qc_manifest", before: &[&["qc", "IS", "-o", "OUT/s", "--date", "2026-01-01 00:00:00 UTC"]], argv: &["chain", "IS", "-o", "OUT/s", "--resume", "+", "insert-size"] },
];

/// The record-editing tools (`crates/core/src/record_edit.rs`): the Picard
/// face, the verb, the errors Picard gives, and each tool as a chain step.
#[rustfmt::skip]
pub const RECORD_EDIT_CASES: &[Case] = &[
    case!("picard_add_comments_to_bam", "AddCommentsToBam", "I=MD", "O=OUT/commented.bam", "C=first comment", "COMMENT=@CO\tsecond"),
    case!("picard_add_comments_to_bam_index", "AddCommentsToBam", "I=MD", "O=OUT/commented.bam", "C=x", "CREATE_INDEX=true", "CREATE_MD5_FILE=true", "COMPRESSION_LEVEL=1"),
    case!("verb_add_comments_to_bam", "add-comments-to-bam", "MD", "-o", "OUT/commented.bam", "-C", "one", "--comment", "two"),
    case!("error_add_comments_to_bam_sam", "AddCommentsToBam", "I=MD_SAM", "O=OUT/commented.bam", "C=x"),
    case!("error_add_comments_to_bam_cram", "AddCommentsToBam", "I=IS_CRAM", "R=REF", "O=OUT/commented.bam", "C=x"),
    case!("picard_add_comments_to_bam_no_comment", "AddCommentsToBam", "I=MD", "O=OUT/commented.bam"),
    case!("error_add_comments_to_bam_sam_output", "AddCommentsToBam", "I=MD", "O=OUT/commented.sam", "C=x"),
    case!("error_add_comments_to_bam_input_output", "AddCommentsToBam", "I=MD", "O=MD", "C=x"),
    case!("picard_replace_sam_header", "ReplaceSamHeader", "I=MD", "HEADER=OXOG", "O=OUT/reheadered.bam"),
    case!("picard_replace_sam_header_sam", "ReplaceSamHeader", "I=MD_SAM", "HEADER=IS", "O=OUT/reheadered.sam"),
    case!("picard_replace_sam_header_cram_header", "ReplaceSamHeader", "I=MD", "HEADER=IS_CRAM", "O=OUT/reheadered.bam", "CREATE_INDEX=true"),
    case!("verb_replace_sam_header", "replace-sam-header", "MD_SAM", "--header", "OXOG", "-o", "OUT/reheadered.bam", "--create-index"),
    case!("error_replace_sam_header_sort_order", "ReplaceSamHeader", "I=DM", "HEADER=MD", "O=OUT/reheadered.bam"),
    case!("error_replace_sam_header_missing_header", "ReplaceSamHeader", "I=MD", "HEADER=tests/data/nope.sam", "O=OUT/reheadered.bam"),
    case!("error_replace_sam_header_header_output", "ReplaceSamHeader", "I=IS", "HEADER=MD", "O=MD"),
    case!("chain_record_edit", "chain", "MD", "-o", "OUT/s", "+", "add-comments-to-bam", "-C", "note", "+", "replace-sam-header", "--header", "OXOG", "+", "insert-size", "+", "write", "OUT/out.bam"),
    case!("chain_dry_run_record_edit", "chain", "MD", "-o", "OUT/s", "--dry-run", "+", "add-comments-to-bam", "-C", "note", "+", "mark-duplicates", "+", "replace-sam-header", "--header", "OXOG", "+", "write", "OUT/out.bam"),
    case!("error_chain_add_comments_index", "chain", "MD", "+", "add-comments-to-bam", "-C", "note", "--create-index", "+", "write", "OUT/out.bam"),
    case!("picard_add_o_a_tag", "AddOATag", "I=MD", "O=OUT/oa.bam"),
    case!("picard_add_o_a_tag_intervals", "AddOATag", "I=MD", "L=tests/data/targets.interval_list", "O=OUT/oa.bam", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"),
    case!("picard_add_o_a_tag_cram", "AddOATag", "I=IS_CRAM", "R=REF", "O=OUT/oa.sam"),
    case!("verb_add_o_a_tag", "add-o-a-tag", "MD_SAM", "-o", "OUT/oa.bam", "-L", "tests/data/targets.interval_list"),
    case!("error_add_o_a_tag_bed", "AddOATag", "I=MD", "L=tests/data/targets.bed", "O=OUT/oa.bam"),
    case!("error_add_o_a_tag_input_output", "AddOATag", "I=MD", "O=MD"),
    case!("chain_add_o_a_tag", "chain", "MD", "-o", "OUT/s", "+", "add-o-a-tag", "+", "insert-size", "+", "write", "OUT/out.bam"),
];

/// `CleanSam` (`crates/core/src/clean_sam.rs`) on `tests/data/clean_sam.bam`:
/// the Picard face, the verb, SAM text in and out, the errors, a chain step.
#[rustfmt::skip]
pub const CLEAN_SAM_CASES: &[Case] = &[
    case!("picard_clean_sam", "CleanSam", "I=CS", "O=OUT/cleaned.bam"),
    case!("picard_clean_sam_index", "CleanSam", "I=CS", "O=OUT/cleaned.bam", "CREATE_INDEX=true", "CREATE_MD5_FILE=true", "COMPRESSION_LEVEL=1"),
    case!("picard_clean_sam_sam", "CleanSam", "I=CS_SAM", "O=OUT/cleaned.sam"),
    case!("verb_clean_sam", "clean-sam", "CS", "-o", "OUT/cleaned.sam"),
    case!("picard_clean_sam_markdup", "CleanSam", "I=MD", "O=OUT/cleaned.bam"),
    case!("error_clean_sam_past", "CleanSam", "I=CS_PAST", "O=OUT/cleaned.bam"),
    case!("error_clean_sam_assume_sorted", "CleanSam", "I=CS", "O=OUT/cleaned.bam", "ASSUME_SORTED=true"),
    case!("error_clean_sam_input_output", "CleanSam", "I=CS", "O=CS"),
    case!("error_clean_sam_cram_output", "CleanSam", "I=CS", "O=OUT/cleaned.cram"),
    case!("chain_clean_sam", "chain", "CS", "-o", "OUT/s", "+", "clean-sam", "+", "quality-yield", "+", "write", "OUT/out.sam"),
    case!("error_chain_clean_sam_output", "chain", "CS", "+", "clean-sam", "--compression-level", "1", "+", "write", "OUT/out.bam"),
];

/// `SetNmMdAndUqTags` and its deprecated name `SetNmAndUqTags`: the Picard
/// face on a BAM, SAM text and a CRAM, the verbs, the errors Picard gives,
/// and the step in a chain after `sort-sam`.
#[rustfmt::skip]
pub const SET_NM_CASES: &[Case] = &[
    case!("picard_set_nm_md_and_uq_tags", "SetNmMdAndUqTags", "I=MD", "R=REF", "O=OUT/tagged.bam"),
    case!("picard_set_nm_md_and_uq_tags_sam", "SetNmMdAndUqTags", "I=MD_SAM", "R=REF", "O=OUT/tagged.sam", "IS_BISULFITE_SEQUENCE=true"),
    case!("picard_set_nm_md_and_uq_tags_cram", "SetNmMdAndUqTags", "I=IS_CRAM", "R=REF", "O=OUT/tagged.bam", "SET_ONLY_UQ=true", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"),
    case!("picard_set_nm_and_uq_tags", "SetNmAndUqTags", "I=IS", "R=REF", "O=OUT/tagged.sam"),
    case!("verb_set_nm_md_and_uq_tags", "set-nm-md-and-uq-tags", "MD", "-R", "REF", "-o", "OUT/tagged.sam", "--set-only-uq"),
    case!("verb_set_nm_and_uq_tags", "set-nm-and-uq-tags", "IS", "-R", "REF", "-o", "OUT/tagged.bam", "--create-index"),
    case!("error_set_nm_md_and_uq_tags_queryname", "SetNmMdAndUqTags", "I=DM", "R=REF", "O=OUT/tagged.bam"),
    case!("error_set_nm_md_and_uq_tags_no_reference", "SetNmMdAndUqTags", "I=MD", "O=OUT/tagged.bam"),
    case!("error_verb_set_nm_md_and_uq_tags_no_reference", "set-nm-md-and-uq-tags", "MD", "-o", "OUT/tagged.bam"),
    case!("error_set_nm_md_and_uq_tags_input_output", "SetNmMdAndUqTags", "I=MD", "R=REF", "O=MD"),
    case!("chain_set_nm_md_and_uq_tags", "chain", "MD", "-R", "REF", "-o", "OUT/s", "+", "sort-sam", "-SO", "coordinate", "+", "set-nm-md-and-uq-tags", "+", "insert-size", "+", "write", "OUT/out.bam"),
    case!("chain_dry_run_set_nm_md_and_uq_tags", "chain", "MD", "-R", "REF", "-o", "OUT/s", "--dry-run", "+", "mark-duplicates", "+", "set-nm-md-and-uq-tags", "--is-bisulfite-sequence", "+", "write", "OUT/out.bam"),
    case!("error_chain_set_nm_md_and_uq_tags_no_reference", "chain", "MD", "+", "set-nm-md-and-uq-tags", "+", "write", "OUT/out.bam"),
];

/// `AddOrReplaceReadGroups` and `RevertOriginalBaseQualitiesAndAddMateCigar`
/// (wave W10): the Picard face on a BAM, SAM text and a CRAM, the verbs,
/// the errors Picard gives, a file the early exit skips, and the steps in a
/// chain, streaming and sorting.
#[rustfmt::skip]
pub const READ_GROUP_CASES: &[Case] = &[
    case!("picard_add_or_replace_read_groups", "AddOrReplaceReadGroups", "I=MD", "O=OUT/rg.bam", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1"),
    case!("picard_add_or_replace_read_groups_every_field", "AddOrReplaceReadGroups", "I=RV_SAM", "O=OUT/rg.sam", "RGID=g7", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1", "RGCN=a center", "RGDS=a description", "RGDT=2020-01-02T03:04:05.123+05:30", "RGPI=+350", "RGPG=bwa", "RGPM=HiSeq", "RGKS=TCAG", "RGFO=TACG", "SORT_ORDER=queryname"),
    case!("picard_add_or_replace_read_groups_cram", "AddOrReplaceReadGroups", "I=IS_CRAM", "R=REF", "O=OUT/rg.bam", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"),
    case!("picard_add_or_replace_read_groups_null_id", "AddOrReplaceReadGroups", "I=RV", "O=OUT/rg.sam", "RGID=null", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1"),
    case!("verb_add_or_replace_read_groups", "add-or-replace-read-groups", "DM", "-o", "OUT/rg.sam", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1", "--rgsm", "sample1", "--sort-order", "coordinate", "--max-records-in-ram", "3"),
    case!("error_add_or_replace_read_groups_no_rgsm", "AddOrReplaceReadGroups", "I=MD", "O=OUT/rg.bam", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1"),
    case!("error_verb_add_or_replace_read_groups_no_rgsm", "add-or-replace-read-groups", "MD", "-o", "OUT/rg.bam", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1"),
    case!("error_add_or_replace_read_groups_values", "AddOrReplaceReadGroups", "I=MD", "O=OUT/rg.bam", "RGID=a\tb", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=s\u{e9}"),
    case!("error_add_or_replace_read_groups_date", "AddOrReplaceReadGroups", "I=MD", "O=OUT/rg.bam", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1", "RGDT=2020-01-02 03:04"),
    case!("error_add_or_replace_read_groups_unknown_order", "AddOrReplaceReadGroups", "I=MD", "O=OUT/rg.bam", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1", "SORT_ORDER=unknown"),
    case!("error_add_or_replace_read_groups_input_output", "AddOrReplaceReadGroups", "I=MD", "O=MD", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sample1"),
    case!("chain_add_or_replace_read_groups", "chain", "MD", "-o", "OUT/s", "+", "add-or-replace-read-groups", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1", "--rgsm", "sample1", "+", "insert-size", "+", "write", "OUT/out.bam"),
    case!("chain_add_or_replace_read_groups_sorted", "chain", "MD", "-o", "OUT/s", "+", "add-or-replace-read-groups", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1", "--rgsm", "sample1", "--sort-order", "queryname", "+", "quality-yield", "+", "write", "OUT/out.sam"),
    case!("chain_dry_run_add_or_replace_read_groups_sorted", "chain", "MD", "-o", "OUT/s", "--dry-run", "+", "add-or-replace-read-groups", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1", "--rgsm", "sample1", "--sort-order", "queryname", "+", "write", "OUT/out.bam"),
    case!("error_chain_add_or_replace_read_groups_unknown", "chain", "MD", "+", "add-or-replace-read-groups", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1", "--rgsm", "sample1", "--sort-order", "unknown", "+", "write", "OUT/out.bam"),
    case!("picard_revert_original_base_qualities", "RevertOriginalBaseQualitiesAndAddMateCigar", "I=RV", "O=OUT/reverted.bam"),
    case!("picard_revert_original_base_qualities_sam", "RevertOriginalBaseQualitiesAndAddMateCigar", "I=RV_SAM", "O=OUT/reverted.sam", "SORT_ORDER=queryname", "RESTORE_ORIGINAL_QUALITIES=false"),
    case!("picard_revert_original_base_qualities_skip", "RevertOriginalBaseQualitiesAndAddMateCigar", "I=OXOG", "O=OUT/reverted.bam"),
    case!("verb_revert_original_base_qualities", "revert-original-base-qualities-and-add-mate-cigar", "OXOG", "-o", "OUT/reverted.bam", "--max-records-to-examine", "0", "--sort-order", "unsorted", "--create-index=false"),
    case!("error_revert_original_base_qualities_two_first", "RevertOriginalBaseQualitiesAndAddMateCigar", "I=MD", "O=OUT/reverted.bam", "MAX_RECORDS_TO_EXAMINE=0"),
    case!("error_revert_original_base_qualities_input_output", "RevertOriginalBaseQualitiesAndAddMateCigar", "I=RV", "O=RV"),
    case!("chain_revert_original_base_qualities", "chain", "RV", "-o", "OUT/s", "+", "revert-original-base-qualities-and-add-mate-cigar", "+", "mark-duplicates", "+", "write", "OUT/out.bam"),
    case!("chain_dry_run_revert_original_base_qualities", "chain", "RV", "-o", "OUT/s", "--dry-run", "+", "revert-original-base-qualities-and-add-mate-cigar", "--sort-order", "queryname", "+", "write", "OUT/out.bam"),
    case!("error_chain_revert_original_base_qualities_examine", "chain", "RV", "+", "revert-original-base-qualities-and-add-mate-cigar", "--max-records-to-examine", "0", "+", "write", "OUT/out.bam"),
];

/// `RevertSam` (`crates/core/src/revert_sam.rs`): the Picard face on BAM,
/// SAM text and CRAM, every order, the tag lists, the header overrides,
/// `SANITIZE`, a file per read group, the verb, the errors.
#[rustfmt::skip]
pub const REVERT_SAM_CASES: &[Case] = &[
    case!("picard_revert_sam", "RevertSam", "I=RV", "O=OUT/reverted.bam"),
    case!("picard_revert_sam_sam_text", "RevertSam", "I=RV_SAM", "O=OUT/reverted.sam", "SORT_ORDER=coordinate"),
    case!("picard_revert_sam_markdup", "RevertSam", "I=MD", "O=OUT/reverted.sam", "SORT_ORDER=unsorted", "ATTRIBUTE_TO_CLEAR=RX", "RV=null", "SAMPLE_ALIAS=sample9"),
    case!("picard_revert_sam_keep_alignment", "RevertSam", "I=MD", "O=OUT/reverted.sam", "REMOVE_ALIGNMENT_INFORMATION=false", "RESTORE_HARDCLIPS=false", "REMOVE_DUPLICATE_INFORMATION=false", "RESTORE_ORIGINAL_QUALITIES=false"),
    case!("picard_revert_sam_cram", "RevertSam", "I=IS_CRAM", "R=REF", "O=OUT/reverted.bam", "SORT_ORDER=duplicate", "CREATE_MD5_FILE=true"),
    case!("picard_revert_sam_sanitize", "RevertSam", "I=MD", "O=OUT/reverted.sam", "SANITIZE=true", "KEEP_FIRST_DUPLICATE=true", "MAX_DISCARD_FRACTION=0.5"),
    case!("picard_revert_sam_by_read_group", "RevertSam", "I=RV", "O=OUT", "OUTPUT_BY_READGROUP=true"),
    case!("picard_revert_sam_by_read_group_sam", "RevertSam", "I=MD", "O=OUT", "OBR=true", "OBRFF=sam", "SORT_ORDER=coordinate"),
    case!("verb_revert_sam", "revert-sam", "OXOG", "-o", "OUT/reverted.bam", "--sort-order", "queryname", "--max-records-in-ram", "7"),
    case!("verb_revert_sam_by_read_group", "revert-sam", "RV_SAM", "-o", "OUT", "--output-by-readgroup", "--sanitize", "--max-discard-fraction", "1"),
    case!("error_revert_sam_no_output", "RevertSam", "I=RV"),
    case!("error_revert_sam_validation", "RevertSam", "I=RV", "O=OUT", "SANITIZE=true", "SORT_ORDER=coordinate", "KEEP_FIRST_DUPLICATE=true"),
    case!("error_revert_sam_unknown_order", "RevertSam", "I=RV", "O=OUT/reverted.bam", "SORT_ORDER=unknown"),
    case!("error_revert_sam_hardclips", "RevertSam", "I=RV", "O=OUT/reverted.bam", "REMOVE_ALIGNMENT_INFORMATION=false"),
    case!("error_revert_sam_library_name", "RevertSam", "I=MD", "O=OUT/reverted.bam", "LIBRARY_NAME=lib9"),
    case!("error_revert_sam_sanitize_discards", "RevertSam", "I=MD", "O=OUT/reverted.bam", "SANITIZE=true"),
    case!("error_revert_sam_reverse_integer", "RevertSam", "I=RV", "O=OUT/reverted.bam", "RV=MQ", "SORT_ORDER=unsorted"),
    case!("error_revert_sam_input_output", "RevertSam", "I=RV", "O=RV"),
    case!("error_revert_sam_by_read_group_file", "RevertSam", "I=RV", "O=OUT/reverted.bam", "OBR=true"),
    case!("error_verb_revert_sam_cram_per_read_group", "revert-sam", "RV", "-o", "OUT", "--output-by-readgroup", "--output-by-readgroup-file-format", "cram"),
];

/// `SplitSamByLibrary` and `SplitSamByNumberOfReads`
/// (`crates/core/src/split_sam.rs`): the Picard face, the verbs, SAM text
/// and CRAM in, the errors, the split as a chain step.
#[rustfmt::skip]
pub const SPLIT_CASES: &[Case] = &[
    case!("picard_split_sam_by_library", "SplitSamByLibrary", "I=MD", "O=OUT"),
    case!("picard_split_sam_by_library_sam", "SplitSamByLibrary", "I=MD_SAM", "O=OUT", "CREATE_MD5_FILE=true"),
    case!("picard_split_sam_by_library_index", "SplitSamByLibrary", "I=OXOG", "O=OUT", "CREATE_INDEX=true", "COMPRESSION_LEVEL=1"),
    case!("verb_split_sam_by_library", "split-sam-by-library", "OXOG", "-o", "OUT/libs"),
    case!("error_split_sam_by_library_no_library", "SplitSamByLibrary", "I=IS", "O=OUT"),
    case!("error_split_sam_by_library_cram", "SplitSamByLibrary", "I=IS_CRAM", "R=REF", "O=OUT"),
    case!("error_split_sam_by_library_missing_directory", "SplitSamByLibrary", "I=MD", "O=OUT/missing"),
    case!("picard_split_sam_by_number_of_reads", "SplitSamByNumberOfReads", "I=MD", "O=OUT", "N_FILES=3"),
    case!("picard_split_sam_by_number_of_reads_reads", "SplitSamByNumberOfReads", "I=DM", "O=OUT", "SPLIT_TO_N_READS=4", "OUT_PREFIX=part"),
    case!("picard_split_sam_by_number_of_reads_cram", "SplitSamByNumberOfReads", "I=IS_CRAM", "R=REF", "O=OUT", "N_FILES=2", "CREATE_INDEX=true"),
    case!("picard_split_sam_by_number_of_reads_total", "SplitSamByNumberOfReads", "I=MD_SAM", "O=OUT", "N_READS=10", "TOTAL_READS=20"),
    case!("verb_split_sam_by_number_of_reads", "split-sam-by-number-of-reads", "MD", "-o", "OUT/shards", "--n-files", "2"),
    case!("error_split_sam_by_number_of_reads_both", "SplitSamByNumberOfReads", "I=MD", "O=OUT", "N_FILES=2", "N_READS=5"),
    case!("error_split_sam_by_number_of_reads_none", "SplitSamByNumberOfReads", "I=MD", "O=OUT"),
    case!("chain_split_sam_by_library", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "+", "split-sam-by-library", "-o", "OUT/libs"),
    case!("chain_dry_run_split", "chain", "MD", "-o", "OUT/s", "--dry-run", "+", "mark-duplicates", "+", "split-sam-by-library", "-o", "OUT/libs", "+", "split-sam-by-number-of-reads", "-o", "OUT/shards", "--n-files", "2", "--total-reads", "36"),
    case!("error_chain_split_no_total", "chain", "MD", "+", "split-sam-by-number-of-reads", "-o", "OUT/shards", "--n-files", "2"),
    case!("error_chain_two_splits_one_directory", "chain", "MD", "+", "split-sam-by-library", "-o", "OUT/libs", "+", "split-sam-by-library", "-o", "OUT/libs"),
];

/// Wave W10: `GatherBamFiles` (a block copy of BAMs, SAM text record by
/// record) and `CalculateReadGroupChecksum` on the fixtures.
#[rustfmt::skip]
pub const GATHER_CHECKSUM_CASES: &[Case] = &[
    case!("picard_gather_bam_files", "GatherBamFiles", "I=IS", "I=MD", "O=OUT/gathered.bam", "COMPRESSION_LEVEL=0", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"),
    case!("verb_gather_bam_files", "gather-bam-files", "OXOG", "-i", "ART", "-o", "OUT/gathered.bam"),
    case!("picard_gather_bam_files_sam", "GatherBamFiles", "I=MD_SAM", "O=OUT/gathered.sam"),
    case!("error_gather_bam_files_sam_name", "GatherBamFiles", "I=MD", "I=MD", "O=OUT/gathered.sam"),
    case!("error_gather_bam_files_missing", "GatherBamFiles", "I=MD", "I=tests/data/nope.bam", "O=OUT/gathered.bam"),
    case!("error_verb_gather_bam_files_input_output", "gather-bam-files", "MD", "-o", "MD"),
    case!("picard_calculate_read_group_checksum", "CalculateReadGroupChecksum", "I=OXOG", "O=OUT/oxog.read_group_md5"),
    case!("picard_calculate_read_group_checksum_cram", "CalculateReadGroupChecksum", "I=IS_CRAM", "O=OUT/cram.read_group_md5"),
    case!("verb_calculate_read_group_checksum", "calculate-read-group-checksum", "ART", "-o", "OUT/artifact.md5"),
    case!("verb_calculate_read_group_checksum_sam", "calculate-read-group-checksum", "MD_SAM", "-o", "OUT/markdup.md5", "--validation-stringency", "SILENT"),
    case!("error_calculate_read_group_checksum_input_output", "CalculateReadGroupChecksum", "I=OXOG", "O=OXOG"),
    case!("error_calculate_read_group_checksum_missing", "CalculateReadGroupChecksum", "I=tests/data/nope.bam", "O=OUT/x.md5"),
];

/// `CollectQualityYieldMetricsSNVQ` and `CollectUmiPrevalenceMetrics`
/// (wave W11) on the fixtures of `tests/data/make_snvq_umi_fixtures.py`.
#[rustfmt::skip]
pub const SNVQ_UMI_CASES: &[Case] = &[
    case!("picard_quality_yield_snvq", "CollectQualityYieldMetricsSNVQ", "I=SNVQ", "O=OUT/snvq.txt"),
    case!("picard_quality_yield_snvq_histogram_stdout", "CollectQualityYieldMetricsSNVQ", "I=SNVQ", "INCLUDE_BQ_HISTOGRAM=true", "AQA=XQ"),
    case!("verb_quality_yield_snvq", "quality-yield-s-n-v-q", "SNVQ", "-o", "OUT/snvq.txt", "--include-bq-histogram", "--stop-after", "5"),
    case!("chain_quality_yield_snvq", "chain", "SNVQ", "-o", "OUT/s", "+", "sort-sam", "--sort-order", "queryname", "+", "quality-yield-s-n-v-q", "+", "quality-yield"),
    case!("error_quality_yield_snvq_secondary", "CollectQualityYieldMetricsSNVQ", "I=SNVQ", "O=OUT/snvq.txt", "INCLUDE_SECONDARY_ALIGNMENTS=true"),
    case!("error_verb_quality_yield_snvq_no_tags", "quality-yield-s-n-v-q", "IS", "-o", "OUT/snvq.txt"),
    case!("picard_umi_prevalence", "CollectUmiPrevalenceMetrics", "I=UMI", "O=OUT/umi.txt"),
    case!("picard_umi_prevalence_stdout_unpaired", "CollectUmiPrevalenceMetrics", "I=UMI", "FUR=false", "BQ=100"),
    case!("verb_umi_prevalence", "umi-prevalence", "UMI", "-o", "OUT/umi.txt", "--minimum-mq", "10", "--max-records-in-ram", "3"),
    case!("verb_umi_prevalence_json", "umi-prevalence", "UMI", "--format", "json"),
    case!("picard_umi_prevalence_no_umis", "CollectUmiPrevalenceMetrics", "I=MD", "O=OUT/umi.txt", "BARCODE_TAG=ZZ"),
    case!("error_umi_prevalence_assume_sorted", "CollectUmiPrevalenceMetrics", "I=UMI", "O=OUT/umi.txt", "ASSUME_SORTED=true"),
    case!("error_verb_umi_prevalence_progress", "umi-prevalence", "UMI", "-o", "OUT/umi.txt", "--progress-step-interval", "0"),
];

/// Wave W11: `CollectRrbsMetrics` on the bisulfite fixture of
/// tests/data/make_rrbs_bam.py, the Picard face, the verb, a chain tap and
/// the errors.
#[rustfmt::skip]
pub const RRBS_CASES: &[Case] = &[
    case!("picard_rrbs", "CollectRrbsMetrics", "I=RRBS", "M=OUT/rrbs", "R=REF", "LEVEL=SAMPLE"),
    case!("picard_rrbs_options", "CollectRrbsMetrics", "I=RRBS", "M=OUT/rrbs.", "R=REF", "C_QUALITY_THRESHOLD=0", "MINIMUM_READ_LENGTH=40", "MAX_MISMATCH_RATE=0.2", "SEQUENCE_NAMES=chr1", "DO_NOT_CREATE_PLOTS=true", "LEVEL=null", "LEVEL=LIBRARY"),
    case!("verb_rrbs_json", "rrbs", "RRBS", "-R", "REF", "-o", "OUT/rrbs", "--next-base-quality-threshold", "30", "--format", "picard,json"),
    case!("verb_rrbs_cram", "rrbs", "IS_CRAM", "-R", "REF", "-o", "OUT/cram", "--max-mismatch-rate", "1"),
    case!("chain_rrbs", "chain", "RRBS", "-R", "REF", "-o", "OUT/s", "+", "rrbs", "--level", "READ_GROUP", "--minimum-read-length", "60", "+", "mark-duplicates", "+", "rrbs", "--sequence-names", "none"),
    case!("error_rrbs_rate", "CollectRrbsMetrics", "I=RRBS", "M=OUT/x", "R=REF", "MAX_MISMATCH_RATE=1.5", "MINIMUM_READ_LENGTH=0"),
    case!("error_rrbs_no_reference", "CollectRrbsMetrics", "I=RRBS", "M=OUT/x"),
    case!("error_rrbs_reference_sequence", "CollectRrbsMetrics", "I=RRBS", "M=OUT/x", "REFERENCE_SEQUENCE=REF"),
    case!("error_verb_rrbs_unsorted", "rrbs", "DM", "-R", "REF", "-o", "OUT/x"),
    case!("error_chain_rrbs_no_reference", "chain", "RRBS", "-o", "OUT/s", "+", "rrbs"),
];

/// Wave W11: the three picard.arrays tools on `tests/data/arrays`
/// (`tests/data/make_arrays_fixtures.py`). The arrays VCF records print
/// dates in the zone of the process, so they run with `TZ=UTC`.
#[rustfmt::skip]
pub const ARRAYS_CASES: &[Case] = &[
    case!("picard_create_baf_regress_metrics_file", "CreateBafRegressMetricsFile", "I=BAF", "O=OUT/baf"),
    case!("verb_create_baf_regress_file", "create-baf-regress-file", "BAF", "-o", "OUT/baf", "--format", "picard,json"),
    case!("error_create_baf_regress_metrics_file_bad_row", "CreateBafRegressMetricsFile", "I=BAF_BAD", "O=OUT/baf"),
    case!("picard_create_verify_id_intensity_contamination_metrics_file", "CreateVerifyIDIntensityContaminationMetricsFile", "I=VID", "O=OUT/vid"),
    case!("verb_create_verify_id_intensity_contamination_file", "create-verify-i-d-intensity-contamination-file", "VID", "-o", "OUT/vid"),
    case!("error_create_verify_id_intensity_contamination_metrics_file_bad_llk", "CreateVerifyIDIntensityContaminationMetricsFile", "I=VID_BAD", "O=OUT/vid"),
    case_utc!("picard_collect_arrays_variant_calling_metrics", "CollectArraysVariantCallingMetrics", "I=AVCF", "DBSNP=ADBSNP", "O=OUT/arrays"),
    case_utc!("verb_arrays_variant_calling", "arrays-variant-calling", "AVCF", "--dbsnp", "ADBSNP", "-o", "OUT/arrays", "--call-rate-pf-threshold", "0.5", "--num-processors", "4"),
    case!("error_collect_arrays_variant_calling_metrics_no_index", "CollectArraysVariantCallingMetrics", "I=AVCF_PLAIN", "DBSNP=ADBSNP", "O=OUT/arrays"),
    case!("error_collect_arrays_variant_calling_metrics_threshold", "CollectArraysVariantCallingMetrics", "I=AVCF", "DBSNP=ADBSNP", "O=OUT/arrays", "CALL_RATE_PF_THRESHOLD=0"),
    case!("error_verb_arrays_variant_calling_no_dbsnp", "arrays-variant-calling", "AVCF", "-o", "OUT/arrays"),
    case!("error_chain_arrays_variant_calling", "chain", "MD", "-o", "OUT/s", "+", "arrays-variant-calling"),
];

/// Wave W12: `IntervalListTools` on `tests/data/intervals_a.interval_list`
/// and `targets.interval_list` (`tests/data/make_interval_list_fixtures.py`):
/// the Picard face in both syntaxes, the verb, a scatter directory, the
/// counts and the errors.
#[rustfmt::skip]
pub const INTERVAL_LIST_TOOLS_CASES: &[Case] = &[
    case!("picard_interval_list_tools_union", "IntervalListTools", "I=ILA", "I=IL", "ACTION=UNION", "O=OUT/union.interval_list", "COMMENT=golden"),
    case!("picard_interval_list_tools_subtract_bases", "IntervalListTools", "ACTION=SUBTRACT", "I=IL", "SI=ILA", "PADDING=10", "O=OUT/subtract.interval_list", "OUTPUT_VALUE=BASES"),
    case!("picard_interval_list_tools_count_only", "IntervalListTools", "I=ILA", "OUTPUT_VALUE=INTERVALS"),
    case!("picard_interval_list_tools_scatter", "IntervalListTools", "I=ILA", "I=IL", "SCATTER_COUNT=3", "M=INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER", "O=OUT/scatter", "OUTPUT_VALUE=BASES", "COUNT_OUTPUT=OUT/count.txt"),
    case!("picard_interval_list_tools_invert_bands", "IntervalListTools", "I=ILA", "INVERT=true", "BRK=20000", "O=OUT/inverted.interval_list"),
    case!("picard_interval_list_tools_dashed", "IntervalListTools", "--INPUT", "ILA", "--ACTION", "OVERLAPS", "--SECOND_INPUT", "IL", "--OUTPUT", "OUT/overlaps.interval_list"),
    case!("verb_interval_list_tools", "interval-list-tools", "ILA", "-i", "IL", "--action", "INTERSECT", "--unique", "-o", "OUT/intersect.interval_list"),
    case!("verb_interval_list_tools_stdout", "interval-list-tools", "ILA", "--no-sort", "--dont-merge-abutting", "--comment", "unsorted", "-o", "-"),
    case!("verb_interval_list_tools_scatter_content", "interval-list-tools", "ILA", "--scatter-content", "2", "-M", "INTERVAL_COUNT", "-o", "OUT/by_count", "--output-value", "INTERVALS"),
    case!("error_interval_list_tools_no_second_input", "IntervalListTools", "I=ILA", "ACTION=SUBTRACT", "O=OUT/x.interval_list"),
    case!("error_interval_list_tools_padding", "IntervalListTools", "I=ILA", "PADDING=-5", "O=OUT/x.interval_list"),
    case!("error_interval_list_tools_count_output_none", "IntervalListTools", "I=ILA", "COUNT_OUTPUT=OUT/c.txt"),
    case!("error_interval_list_tools_vcf", "IntervalListTools", "I=AVCF_PLAIN", "O=OUT/x.interval_list"),
    case!("error_interval_list_tools_dictionary", "IntervalListTools", "I=ILA", "I=ILO", "ACTION=INTERSECT", "O=OUT/x.interval_list"),
    case!("error_verb_interval_list_tools_input_output", "interval-list-tools", "ILA", "-o", "ILA"),
    case!("error_chain_interval_list_tools", "chain", "MD", "-o", "OUT/s", "+", "interval-list-tools"),
];

/// Wave W12: `IntervalListToBed` and `VcfToIntervalList` on the fixtures of
/// `tests/data/make_interval_fixtures.py`.
#[rustfmt::skip]
pub const INTERVAL_CONVERT_CASES: &[Case] = &[
    case!("picard_interval_list_to_bed", "IntervalListToBed", "I=IVL", "O=OUT/intervals.bed"),
    case!("picard_interval_list_to_bed_unsorted", "IntervalListToBed", "I=IVL", "O=OUT/intervals.bed", "SORT=false", "SCORE=-7"),
    case!("verb_interval_list_to_bed", "interval-list-to-bed", "IL", "-o", "-", "--score", "1000"),
    case!("error_interval_list_to_bed_input_output", "IntervalListToBed", "I=IVL", "O=IVL"),
    case!("error_verb_interval_list_to_bed_no_output", "interval-list-to-bed", "IVL"),
    case!("picard_vcf_to_interval_list", "VcfToIntervalList", "I=IVCF", "O=OUT/intervals.interval_list"),
    case!("picard_vcf_to_interval_list_use_first", "VcfToIntervalList", "I=IVCF", "O=OUT/intervals.interval_list", "INCLUDE_FILTERED=true", "VARIANT_ID_METHOD=USE_FIRST"),
    case!("verb_vcf_to_interval_list", "vcf-to-interval-list", "IVCF", "-o", "-", "--include-filtered"),
    case!("error_vcf_to_interval_list_bad_record", "VcfToIntervalList", "I=IVCF_BAD", "O=OUT/bad.interval_list"),
    case!("error_vcf_to_interval_list_method", "VcfToIntervalList", "I=IVCF", "O=OUT/x.interval_list", "VARIANT_ID_METHOD=ALL"),
    case!("error_chain_vcf_to_interval_list", "chain", "MD", "-o", "OUT/s", "+", "vcf-to-interval-list"),
    case!("error_chain_interval_list_to_bed", "chain", "MD", "-o", "OUT/s", "+", "interval-list-to-bed"),
];

/// `FixMateInformation` and `FilterSamReads` (wave W13) on
/// `tests/data/mate_filter.bam`, its SAM text and queryname forms
/// (`tests/data/make_mate_filter_fixtures.py`): the Picard face, the verbs,
/// the errors, each tool as a chain step.
#[rustfmt::skip]
pub const MATE_FILTER_CASES: &[Case] = &[
    case!("picard_fix_mate_information", "FixMateInformation", "I=MF", "O=OUT/fixed.bam"),
    case!("picard_fix_mate_information_sam", "FixMateInformation", "I=MF_SAM", "O=OUT/fixed.sam", "SORT_ORDER=queryname", "ADD_MATE_CIGAR=false"),
    case!("picard_fix_mate_information_merged", "FixMateInformation", "I=MF", "I=RV", "O=OUT/merged.bam", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"),
    case!("picard_fix_mate_information_queryname", "FixMateInformation", "I=MF_QN", "O=OUT/fixed.sam", "ASSUME_SORTED=true"),
    case!("verb_fix_mate_information", "fix-mate-information", "MF", "-o", "OUT/fixed.sam", "--sort-order", "coordinate", "--max-records-in-ram", "3"),
    case!("error_fix_mate_information_missing_mate", "FixMateInformation", "I=MF", "O=OUT/fixed.bam", "IGNORE_MISSING_MATES=false"),
    case!("error_fix_mate_information_index_order", "FixMateInformation", "I=MF", "O=OUT/fixed.bam", "SORT_ORDER=queryname", "CREATE_INDEX=true"),
    case!("error_fix_mate_information_two_inputs_in_place", "FixMateInformation", "I=MF", "I=RV"),
    case!("error_verb_fix_mate_information_in_place_sam", "fix-mate-information", "MF_SAM"),
    case!("chain_fix_mate_information", "chain", "MF_QN", "-o", "OUT/s", "+", "fix-mate-information", "--sort-order", "coordinate", "+", "filter-sam-reads", "--filter", "includePairedIntervals", "--interval-list", "IL", "+", "insert-size", "+", "write", "OUT/out.bam"),
    case!("chain_dry_run_fix_mate_information", "chain", "MF", "-o", "OUT/s", "--dry-run", "+", "fix-mate-information", "--sort-order", "queryname", "+", "write", "OUT/out.bam"),
    case!("error_chain_fix_mate_information_assume_sorted", "chain", "MF", "+", "fix-mate-information", "--assume-sorted", "+", "write", "OUT/out.bam"),
    case!("picard_filter_sam_reads_read_list", "FilterSamReads", "I=MF", "O=OUT/kept.bam", "FILTER=includeReadList", "READ_LIST_FILE=MF_NAMES", "WRITE_READS_FILES=true"),
    case!("picard_filter_sam_reads_aligned", "FilterSamReads", "I=MF_QN", "O=OUT/aligned.sam", "FILTER=includeAligned", "SORT_ORDER=coordinate"),
    case!("picard_filter_sam_reads_tags", "FilterSamReads", "I=MF", "O=OUT/tags.bam", "FILTER=excludeTagValues", "TAG=XZ", "TAG_VALUE=a", "TAG_VALUE=b", "CREATE_INDEX=true"),
    case!("verb_filter_sam_reads", "filter-sam-reads", "MF_QN", "-o", "OUT/unmapped.bam", "--filter", "excludeAligned"),
    case!("verb_filter_sam_reads_integer_tag", "filter-sam-reads", "MF_SAM", "-o", "OUT/none.sam", "--filter", "includeTagValues", "--tag", "XI", "--tag-value", "7"),
    case!("error_filter_sam_reads_intervals_without_mc", "FilterSamReads", "I=MF", "O=OUT/x.bam", "FILTER=includePairedIntervals", "INTERVAL_LIST=IL"),
    case!("error_filter_sam_reads_no_list", "FilterSamReads", "I=MF", "O=OUT/x.bam", "FILTER=includeReadList"),
    case!("error_filter_sam_reads_javascript", "FilterSamReads", "I=MF", "O=OUT/x.bam", "FILTER=includeJavascript"),
    case!("error_filter_sam_reads_pairs_on_coordinate", "FilterSamReads", "I=MF", "O=OUT/x.bam", "FILTER=includeAligned"),
    case!("error_verb_filter_sam_reads_tag_for_another", "filter-sam-reads", "MF", "-o", "OUT/x.bam", "--filter", "includeAligned", "--tag", "RG"),
    case!("chain_filter_sam_reads", "chain", "MF_QN", "-o", "OUT/s", "+", "filter-sam-reads", "--filter", "includeAligned", "+", "quality-yield", "+", "write", "OUT/out.bam"),
    case!("chain_filter_sam_reads_sorted", "chain", "MF", "-o", "OUT/s", "+", "filter-sam-reads", "--filter", "includeReadList", "--read-list-file", "MF_NAMES", "--sort-order", "queryname", "+", "write", "OUT/out.sam"),
    case!("error_chain_filter_sam_reads_reads_files", "chain", "MF_QN", "+", "filter-sam-reads", "--filter", "includeAligned", "--write-reads-files", "+", "write", "OUT/out.bam"),
];

/// Wave W19: `NormalizeFasta` on `tests/data/n_runs.fa` (with its `.fai` and
/// `.dict`): the Picard face, the verb, a name cut at whitespace through the
/// `.fai`, and the errors.
#[rustfmt::skip]
pub const NORMALIZE_FASTA_CASES: &[Case] = &[
    case!("picard_normalize_fasta", "NormalizeFasta", "I=NR", "O=OUT/normalized.fa", "LINE_LENGTH=60"),
    case!("verb_normalize_fasta", "normalize-fasta", "NR", "-o", "OUT/v.fa", "--line-length", "30"),
    case!("verb_normalize_fasta_truncate", "normalize-fasta", "NR", "-o", "OUT/t.fa", "--truncate-sequence-names-at-whitespace"),
    case!("error_normalize_fasta_line_length_zero", "NormalizeFasta", "I=NR", "O=OUT/z.fa", "LINE_LENGTH=0"),
    case!("error_normalize_fasta_same_file", "NormalizeFasta", "I=NR", "O=NR"),
    case!("error_chain_normalize_fasta", "chain", "MD", "-o", "OUT/s", "+", "normalize-fasta"),
];

/// Wave W12: `ScatterIntervalsByNs` and `NonNFastaSize` on
/// `tests/data/n_runs.fa` (`tests/concordance/n_run_refs.py --fixtures`),
/// and `qc --panel` with an interval list: gzip, and the ACGTmer list
/// `ScatterIntervalsByNs` writes for the masked `ref_100k.fa`.
#[rustfmt::skip]
pub const N_RUNS_CASES: &[Case] = &[
    case!("picard_scatter_intervals_by_ns", "ScatterIntervalsByNs", "R=NR", "O=OUT/n_runs.interval_list"),
    case!("picard_scatter_intervals_by_ns_acgt", "ScatterIntervalsByNs", "R=NR", "O=OUT/acgt.interval_list", "MAX_TO_MERGE=2", "OUTPUT_TYPE=ACGT"),
    case!("verb_scatter_intervals_by_ns", "scatter-intervals-by-ns", "NR", "-o", "OUT/n.interval_list", "--output-type", "N", "-N", "4"),
    case!("verb_scatter_intervals_by_ns_stdout", "scatter-intervals-by-ns", "NR", "-o", "-"),
    case!("error_scatter_intervals_by_ns_no_dict", "ScatterIntervalsByNs", "R=REF", "O=OUT/ref.interval_list"),
    case!("error_scatter_intervals_by_ns_output_type", "ScatterIntervalsByNs", "R=NR", "O=OUT/x.interval_list", "OT=acgt"),
    case!("error_verb_scatter_intervals_by_ns_no_output", "scatter-intervals-by-ns", "NR"),
    case!("error_chain_scatter_intervals_by_ns", "chain", "MD", "-o", "OUT/s", "+", "scatter-intervals-by-ns"),
    case!("picard_non_n_fasta_size", "NonNFastaSize", "I=NR", "O=OUT/n_runs.non_n"),
    case!("picard_non_n_fasta_size_intervals", "NonNFastaSize", "I=NR", "INTERVALS=NR_IL", "O=OUT/masked.non_n"),
    case!("verb_non_n_fasta_size", "non-n-fasta-size", "NR"),
    case!("verb_non_n_fasta_size_json", "non-n-fasta-size", "NR", "--intervals", "NR_IL", "--format", "json"),
    case!("error_non_n_fasta_size_no_dict", "NonNFastaSize", "I=REF", "O=OUT/ref.non_n"),
    case!("error_chain_non_n_fasta_size", "chain", "MD", "-o", "OUT/s", "+", "non-n-fasta-size"),
    case!("qc_panel_interval_list_gz", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--panel", "IL_GZ", "-R", "REF", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_panel_scatter_intervals", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--panel", "NR_PANEL", "--date", "2026-01-02 03:04:05 UTC"),
    case!("plan_panel_interval_list", "plan", "IS", "-o", "OUT/sample", "--panel", "NR_PANEL"),
    case!("verb_hs_metrics_panel_gz", "hs-metrics", "IS", "--panel", "IL_GZ", "--sample-size", "1000"),
    case!("error_qc_panel_vcf", "qc", "IS", "-o", "OUT/sample", "--panel", "AVCF_PLAIN"),
    case!("picard_bed_to_interval_list_gzip", "BedToIntervalList", "I=BED_GZ", "SD=DICT", "O=OUT/gz.interval_list"),
    case!("qc_panel_bed_gz", "qc", "IS", "-o", "OUT/sample", "--preset", "clinical-panel", "--panel", "BED_GZ", "-R", "REF", "--date", "2026-01-02 03:04:05 UTC"),
    case!("error_qc_panel_gzip_misnamed", "qc", "IS", "-o", "OUT/sample", "--panel", "BED_BGZ"),
    case!("error_qc_panel_bed_as_interval_list", "qc", "IS", "-o", "OUT/sample", "--panel", "BED_AS_IL"),
];

/// Wave W19: `ExtractSequences` on `tests/data/n_runs.fa` and
/// `tests/data/extract_sequences.interval_list` (both strands, an empty
/// interval, a whole contig, names with spaces).
#[rustfmt::skip]
pub const EXTRACT_CASES: &[Case] = &[
    case!("picard_extract_sequences", "ExtractSequences", "INTERVAL_LIST=tests/data/extract_sequences.interval_list", "R=NR", "O=OUT/e.fa", "LINE_LENGTH=20"),
    case!("verb_extract_sequences", "extract-sequences", "--interval-list", "tests/data/extract_sequences.interval_list", "-R", "NR", "-o", "OUT/e.fa"),
    case!("picard_extract_sequences_gz", "ExtractSequences", "INTERVAL_LIST=tests/data/extract_sequences.interval_list", "R=NR", "O=OUT/e.fa.gz", "LINE_LENGTH=-7"),
    case!("error_verb_extract_sequences_format", "extract-sequences", "--interval-list", "tests/data/extract_sequences.interval_list", "-R", "NR", "-o", "OUT/e.fa", "--line-length", "1000", "--format", "json"),
    case!("error_extract_sequences_dictionary", "ExtractSequences", "INTERVAL_LIST=tests/data/extract_sequences_short_dict.interval_list", "R=NR", "O=OUT/e.fa"),
    case!("error_extract_sequences_line_length_zero", "ExtractSequences", "INTERVAL_LIST=tests/data/extract_sequences.interval_list", "R=NR", "O=OUT/e.fa", "LINE_LENGTH=0"),
    case!("error_chain_extract_sequences", "chain", "MD", "-o", "OUT/s", "+", "extract-sequences"),
];

/// Wave W13: `MergeSamFiles` and `ReorderSam` on the fixture BAMs and the
/// fixtures of `tests/data/make_merge_reorder_fixtures.py`.
pub const MERGE_REORDER_CASES: &[Case] = &[
    case!(
        "picard_merge_sam_files",
        "MergeSamFiles",
        "I=MD",
        "I=ART",
        "O=OUT/merged.bam",
        "COMMENT=lane 1",
        "CREATE_INDEX=true",
        "CREATE_MD5_FILE=true"
    ),
    case!(
        "picard_merge_sam_files_queryname",
        "MergeSamFiles",
        "I=MD",
        "I=OXOG",
        "I=IS",
        "O=OUT/merged.bam",
        "SO=queryname"
    ),
    case!(
        "picard_merge_sam_files_dictionaries",
        "MergeSamFiles",
        "I=MD",
        "I=MRG_SAM",
        "O=OUT/merged.sam",
        "MERGE_SEQUENCE_DICTIONARIES=true"
    ),
    case!(
        "verb_merge_sam_files",
        "merge-sam-files",
        "MD",
        "-i",
        "OXOG",
        "-o",
        "OUT/merged.bam",
        "--comment",
        "lane 1"
    ),
    case!(
        "error_merge_sam_files_dictionaries",
        "MergeSamFiles",
        "I=MD",
        "I=MRG_SAM",
        "O=OUT/merged.bam"
    ),
    case!(
        "error_merge_sam_files_index_order",
        "MergeSamFiles",
        "I=MD",
        "O=OUT/merged.bam",
        "SO=queryname",
        "CREATE_INDEX=true"
    ),
    case!(
        "error_merge_sam_files_intervals_no_index",
        "MergeSamFiles",
        "I=MD",
        "O=OUT/merged.bam",
        "INTERVALS=IL"
    ),
    case!(
        "picard_reorder_sam",
        "ReorderSam",
        "I=MD",
        "O=OUT/reordered.bam",
        "SD=RO_EXTRA",
        "CREATE_INDEX=true"
    ),
    case!(
        "picard_reorder_sam_dropped",
        "ReorderSam",
        "I=MD",
        "O=OUT/reordered.sam",
        "SD=RO_DROPPED",
        "ALLOW_INCOMPLETE_DICT_CONCORDANCE=true"
    ),
    case!(
        "verb_reorder_sam",
        "reorder-sam",
        "IS_CRAM",
        "-R",
        "REF",
        "--sequence-dictionary",
        "RO_EXTRA",
        "-o",
        "OUT/reordered.bam"
    ),
    case!(
        "error_reorder_sam_dropped",
        "ReorderSam",
        "I=MD",
        "O=OUT/reordered.bam",
        "SD=RO_DROPPED"
    ),
    case!(
        "error_reorder_sam_length",
        "reorder-sam",
        "MD",
        "--sequence-dictionary",
        "RO_LENGTH",
        "-o",
        "OUT/reordered.bam"
    ),
    case!(
        "error_reorder_sam_fasta_without_dict",
        "ReorderSam",
        "I=MD",
        "O=OUT/reordered.bam",
        "SD=REF"
    ),
    case!(
        "chain_reorder_sam",
        "chain",
        "MD",
        "-o",
        "OUT/s",
        "+",
        "reorder-sam",
        "--sequence-dictionary",
        "RO_EXTRA",
        "+",
        "quality-yield",
        "+",
        "write",
        "OUT/chained.bam"
    ),
    case!(
        "chain_dry_run_reorder_sam",
        "chain",
        "MD",
        "-o",
        "OUT/s",
        "--dry-run",
        "+",
        "reorder-sam",
        "--sequence-dictionary",
        "RO_EXTRA",
        "+",
        "write",
        "OUT/out.bam"
    ),
    case!(
        "chain_dry_run_reorder_sam_stdin",
        "chain",
        "-",
        "--tmp-dir",
        "OUT/tmp",
        "--dry-run",
        "+",
        "reorder-sam",
        "--sequence-dictionary",
        "RO_EXTRA",
        "+",
        "write",
        "-"
    ),
];

/// Wave W13: `DownsampleSam` and `PositionBasedDownsampleSam` on
/// `markdup.bam` and on `downsampled.bam` (tests/data/make_downsampled_bam.py:
/// its header says both tools ran before), the Picard face, the verbs, a
/// chain step and the errors.
#[rustfmt::skip]
pub const DOWNSAMPLE_CASES: &[Case] = &[
    case!("picard_downsample_sam", "DownsampleSam", "I=MD", "O=OUT/ds.bam", "P=0.5", "M=OUT/ds.quality_yield_metrics"),
    case!("picard_downsample_sam_high_accuracy_sam", "DownsampleSam", "I=MD", "O=OUT/ds.sam", "P=0.4", "STRATEGY=HighAccuracy", "ACCURACY=0.1", "RANDOM_SEED=7"),
    case!("picard_downsample_sam_chained_index", "DownsampleSam", "I=MD", "O=OUT/ds.bam", "P=0.3", "S=Chained", "A=0.2", "CREATE_INDEX=true"),
    case!("picard_downsample_sam_again", "DownsampleSam", "I=DS", "O=OUT/again.bam", "P=0.5"),
    case!("verb_downsample_sam", "downsample-sam", "MD", "-o", "OUT/ds.bam", "-P", "0.6", "--strategy", "HighAccuracy", "--metrics-file", "OUT/ds.txt"),
    case!("verb_downsample_sam_cram", "downsample-sam", "IS_CRAM", "--reference-sequence", "REF", "-o", "OUT/ds.sam", "--probability", "0.5", "-R", "-3"),
    case!("chain_downsample_sam", "chain", "MD", "-o", "OUT/s", "+", "downsample-sam", "--probability", "0.5", "--strategy", "Chained", "--metrics-file", "OUT/s.downsampled.txt", "+", "mark-duplicates", "+", "quality-yield", "+", "write", "OUT/out.bam"),
    case!("error_downsample_sam_probability", "DownsampleSam", "I=MD", "O=OUT/ds.bam", "P=1.5"),
    case!("error_downsample_sam_strategy", "DownsampleSam", "I=MD", "O=OUT/ds.bam", "STRATEGY=constantmemory"),
    case!("error_downsample_sam_accuracy", "DownsampleSam", "I=MD", "O=OUT/ds.bam", "S=HighAccuracy", "A=1"),
    case!("error_downsample_sam_cram_output", "DownsampleSam", "I=MD", "O=OUT/ds.cram", "P=0.5"),
    case!("error_verb_downsample_sam_metrics_input", "downsample-sam", "MD", "-o", "OUT/ds.bam", "--metrics-file", "MD"),
    case!("picard_position_based_downsample_sam", "PositionBasedDownsampleSam", "I=MD", "O=OUT/pb.bam", "F=0.5"),
    case!("picard_position_based_downsample_sam_options", "PositionBasedDownsampleSam", "I=MD", "O=OUT/pb.sam", "F=0.8", "REMOVE_DUPLICATE_INFORMATION=false", "STOP_AFTER=30"),
    case!("picard_position_based_downsample_sam_allow", "PositionBasedDownsampleSam", "I=DS", "O=OUT/pb.bam", "F=0.5", "ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS=true"),
    case!("verb_position_based_downsample_sam", "position-based-downsample-sam", "MD", "-o", "OUT/pb.bam", "--fraction", "0.3", "--read-name-regex", "null"),
    case!("error_position_based_downsample_sam_again", "PositionBasedDownsampleSam", "I=DS", "O=OUT/pb.bam", "F=0.5"),
    case!("error_position_based_downsample_sam_fraction", "PositionBasedDownsampleSam", "I=MD", "O=OUT/pb.bam", "F=2"),
    case!("error_verb_position_based_downsample_sam_stdin", "position-based-downsample-sam", "-", "--fraction", "0.5", "-o", "OUT/pb.bam"),
];

/// A CRAM written (wave W15, `cram_writer.rs`): recorded as its header and
/// records, decoded against `tests/data/ref_100k.fa`. An MD5 is recorded
/// only where the header holds no path: `mark-duplicates` writes its
/// command line, with the output directory, into `@PG`, so the bytes of
/// that CRAM differ from run to run.
#[rustfmt::skip]
pub const CRAM_WRITER_CASES: &[Case] = &[
    case!("picard_sort_sam_cram", "SortSam", "I=MD", "O=OUT/sorted.cram", "SORT_ORDER=queryname", "R=REF", "CREATE_MD5_FILE=true"),
    case!("verb_sort_sam_cram", "sort-sam", "MD_SAM", "-o", "OUT/sorted.cram", "--sort-order", "coordinate", "-R", "REF", "--validation-stringency", "SILENT"),
    case!("picard_clean_sam_cram", "CleanSam", "I=CS", "O=OUT/cleaned.cram", "R=REF"),
    case!("picard_merge_sam_files_cram", "MergeSamFiles", "I=MD", "I=IS_CRAM", "O=OUT/merged.cram", "R=REF", "MERGE_SEQUENCE_DICTIONARIES=true"),
    case!("verb_add_or_replace_read_groups_cram", "add-or-replace-read-groups", "IS_CRAM", "-R", "REF", "-o", "OUT/rg.cram", "--rglb", "lib1", "--rgpl", "ILLUMINA", "--rgpu", "unit1", "--rgsm", "sample1"),
    case!("chain_write_cram", "chain", "MD", "-R", "REF", "-o", "OUT/s", "+", "mark-duplicates", "+", "write", "OUT/marked.cram"),
    case!("chain_write_cram_format", "chain", "IS_CRAM", "-R", "REF", "+", "write", "OUT/x.dat", "--output-format", "cram", "--compression-level", "9", "--md5"),
    case!("plan_chain_write_cram", "plan", "MD", "-R", "REF", "-o", "OUT/s", "+", "sort-sam", "--sort-order", "queryname", "+", "write", "OUT/q.cram"),
    case!("error_sort_sam_cram_index", "SortSam", "I=MD", "O=OUT/sorted.cram", "SORT_ORDER=coordinate", "R=REF", "CREATE_INDEX=true"),
    case!("error_verb_mark_duplicates_cram_index", "mark-duplicates", "MD", "-o", "OUT/marked.cram", "--metrics", "OUT/m.txt", "-R", "REF", "--create-index"),
    case!("error_chain_write_cram_index", "chain", "MD", "-R", "REF", "+", "write", "OUT/x.cram", "--index"),
    case!("error_add_comments_to_bam_cram_output", "AddCommentsToBam", "I=MD", "O=OUT/commented.cram", "C=one"),
    case!("error_gather_bam_files_cram_name", "GatherBamFiles", "I=MD", "O=OUT/gathered.cram"),
    // The FASTA is searched by name: it has c1 to c3 and no chr1.
    case!("error_sort_sam_cram_absent_contig", "SortSam", "I=MD", "O=OUT/sorted.cram", "SORT_ORDER=coordinate", "R=NR"),
    // CREATE_INDEX and CREATE_MD5_FILE default to true for this tool: a CRAM gets the MD5 and no index.
    case!("picard_revert_original_base_qualities_cram", "RevertOriginalBaseQualitiesAndAddMateCigar", "I=RV", "O=OUT/reverted.cram", "R=REF"),
];

/// The VCF writer and the variant stream of the chain (wave W16,
/// docs/chaining.md section 33): `-o` naming a VCF, `write` with its
/// index and MD5, the two taps, the plan, and the refusals of a step of
/// the other kind.
#[rustfmt::skip]
pub const VCF_WRITER_CASES: &[Case] = &[
    case!("chain_vcf_out_gz", "chain", "VW_CALLS", "-o", "OUT/r.vcf.gz"),
    case!("chain_vcf_out_plain", "chain", "VW_CALLS_GZ", "-o", "OUT/r.vcf"),
    case!("chain_vcf_corners", "chain", "VW_CORNERS", "-o", "OUT/c.vcf"),
    case!("chain_vcf_write_md5", "chain", "VW_CALLS", "write", "OUT/w.vcf.bgz", "--index", "--md5", "--compression-level", "1"),
    case!("chain_vcf_taps", "chain", "VW_CALLS_GZ", "variant-calling", "--dbsnp", "VW_DBSNP", "write", "OUT/w.vcf", "-o", "OUT/s"),
    case!("chain_vcf_concordance", "chain", "VW_CALL", "-o", "OUT/g", "+", "genotype-concordance", "--truth-vcf", "VW_TRUTH", "--truth-sample", "T", "--call-sample", "C"),
    case!("plan_chain_vcf", "chain", "VW_CALLS", "variant-calling", "--dbsnp", "VW_DBSNP", "-o", "OUT/r.vcf.gz", "--dry-run"),
    case!("error_chain_vcf_bam_step", "chain", "VW_CALLS", "insert-size", "-o", "OUT/s"),
    case!("error_chain_vcf_tap_on_bam", "chain", "MD", "-o", "OUT/s", "+", "variant-calling", "--dbsnp", "VW_DBSNP"),
    case!("error_chain_vcf_out_on_bam", "chain", "MD", "mark-duplicates", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_write_vcf_on_bam", "chain", "MD", "write", "OUT/c.vcf.gz"),
    case!("error_chain_vcf_out_cut_gzip", "chain", "VW_CUT", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_split_vcfs_cut_gzip", "chain", "VW_CUT", "split-vcfs", "-o", "OUT/s"),
    case!("error_chain_bam_out_on_vcf", "chain", "VW_CALLS", "-o", "OUT/r.bam"),
    case!("chain_vcf_plain_index", "chain", "VW_CALLS", "write", "OUT/r.vcf", "--index"),
    case!("error_chain_vcf_undeclared_filter", "chain", "VW_BAD", "-o", "OUT/r.vcf"),
    case!("error_chain_vcf_qc", "chain", "VW_CALLS", "-o", "OUT/s", "+", "qc"),
];

/// SplitVcfs, MakeSitesOnlyVcf and MakeVcfSampleNameMap (wave W16) on
/// tests/data/vcf_tools (tests/data/make_vcf_tools_fixtures.py) and the
/// writer's fixtures: the Picard faces, the verbs, the chain steps and the
/// errors.
#[rustfmt::skip]
pub const VCF_TOOLS_CASES: &[Case] = &[
    case!("picard_split_vcfs", "SplitVcfs", "I=VW_CALLS", "SNP_OUTPUT=OUT/snp.vcf.gz", "INDEL_OUTPUT=OUT/indel.vcf.gz", "STRICT=false"),
    // Plain outputs under the default CREATE_INDEX: each with its .idx; Picard's DEBUG line.
    case!("picard_split_vcfs_plain_debug", "SplitVcfs", "I=VT_TYPES", "SNP_OUTPUT=OUT/snp.vcf", "INDEL_OUTPUT=OUT/indel.vcf", "STRICT=false", "VERBOSITY=DEBUG", "CREATE_MD5_FILE=true"),
    case!("verb_split_vcfs", "split-vcfs", "VT_TYPES", "-o", "OUT/t", "--strict", "false"),
    case!("error_split_vcfs_strict", "SplitVcfs", "I=VT_TYPES", "SNP_OUTPUT=OUT/snp.vcf.gz", "INDEL_OUTPUT=OUT/indel.vcf.gz"),
    case!("picard_split_vcfs_plain_index", "SplitVcfs", "I=VT_TYPES", "SNP_OUTPUT=OUT/snp.vcf", "INDEL_OUTPUT=OUT/indel.vcf.gz", "STRICT=false", "CREATE_INDEX=true"),
    case!("error_split_vcfs_one_file", "split-vcfs", "VT_TYPES", "--snp-output", "OUT/x.vcf.gz", "--indel-output", "OUT/x.vcf.gz"),
    case!("picard_make_sites_only_vcf", "MakeSitesOnlyVcf", "I=VW_CALLS", "O=OUT/sites.vcf.gz"),
    case!("picard_make_sites_only_vcf_samples", "MakeSitesOnlyVcf", "I=VT_TYPES", "O=OUT/sites.vcf", "SAMPLE=S1", "SAMPLE=NOPE", "CREATE_INDEX=false"),
    case!("verb_make_sites_only_vcf", "make-sites-only-vcf", "VW_CALLS_GZ", "-o", "OUT/sites.vcf", "--create-index", "false", "--sample", "S2"),
    case!("error_make_sites_only_vcf_missing", "MakeSitesOnlyVcf", "I=tests/data/vcf_tools/none.vcf", "O=OUT/sites.vcf.gz"),
    // The W16 tools review: an undeclared FILTER written as read below STRICT, and an
    // output name htsjdk cannot type.
    case!("picard_make_sites_only_vcf_lenient", "MakeSitesOnlyVcf", "I=tests/data/vcf_writer/bad_filter.vcf", "O=OUT/sites.vcf", "CREATE_INDEX=false", "VALIDATION_STRINGENCY=LENIENT"),
    case!("error_make_sites_only_vcf_name", "make-sites-only-vcf", "VW_CALLS", "-o", "OUT/sites.txt"),
    case!("picard_make_vcf_sample_name_map", "MakeVcfSampleNameMap", "I=VW_TRUTH", "I=VT_ONE", "O=OUT/cohort.sample_map"),
    // The sample T twice: both lines and Picard's warning.
    case!("verb_make_vcf_sample_name_map", "make-vcf-sample-name-map", "VW_TRUTH", "VT_ONE", "tests/data/vcf_writer/../vcf_writer/truth.vcf", "-o", "OUT/cohort.sample_map"),
    case!("error_make_vcf_sample_name_map_two_samples", "MakeVcfSampleNameMap", "I=VW_CALL", "O=OUT/cohort.sample_map"),
    case!("chain_vcf_sites_split", "chain", "VW_CALLS", "make-sites-only-vcf", "split-vcfs", "--strict", "false", "-o", "OUT/r"),
    case!("chain_vcf_sites_samples", "chain", "VT_TYPES", "make-sites-only-vcf", "--sample", "S1", "-o", "OUT/s.vcf.gz"),
    case!("plan_chain_vcf_sites_split", "chain", "VW_CALLS", "make-sites-only-vcf", "--sample", "S1", "split-vcfs", "--strict", "false", "variant-calling", "--dbsnp", "VW_DBSNP", "-o", "OUT/r", "--dry-run"),
    case!("error_chain_vcf_sites_keep", "chain", "VW_CALLS", "make-sites-only-vcf", "--keep", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_vcf_sample_map", "chain", "VW_CALLS", "make-vcf-sample-name-map", "-o", "OUT/r"),
    case!("error_chain_split_vcfs_on_bam", "chain", "MD", "split-vcfs", "-o", "OUT/r"),
    // Wave W17: RenameSampleInVcf. CREATE_INDEX defaults to false.
    case!("picard_rename_sample_in_vcf", "RenameSampleInVcf", "I=VT_ONE", "O=OUT/renamed.vcf", "NEW_SAMPLE_NAME=RENAMED"),
    case!("picard_rename_sample_in_vcf_index", "RenameSampleInVcf", "I=VW_TRUTH", "O=OUT/renamed.vcf.gz", "NEW_SAMPLE_NAME=RENAMED", "OLD_SAMPLE_NAME=T", "CREATE_INDEX=true"),
    case!("verb_rename_sample_in_vcf", "rename-sample-in-vcf", "VT_ONE", "-o", "OUT/renamed.vcf", "--new-sample-name", "X"),
    case!("error_rename_sample_in_vcf_two_samples", "RenameSampleInVcf", "I=VW_CALLS", "O=OUT/renamed.vcf", "NEW_SAMPLE_NAME=X"),
    case!("error_rename_sample_in_vcf_old_name", "rename-sample-in-vcf", "VT_ONE", "-o", "OUT/renamed.vcf", "--new-sample-name", "X", "--old-sample-name", "T"),
    case!("chain_vcf_rename_sites", "chain", "VT_ONE", "rename-sample-in-vcf", "--new-sample-name", "X", "make-sites-only-vcf", "rename-sample-in-vcf", "--new-sample-name", "Y", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_rename_on_bam", "chain", "MD", "rename-sample-in-vcf", "--new-sample-name", "X", "-o", "OUT/r"),
    // UpdateVcfSequenceDictionary (wave W17): the Picard face writes no index by default.
    case!("picard_update_vcf_sequence_dictionary", "UpdateVcfSequenceDictionary", "I=VW_CALLS", "O=OUT/updated.vcf.gz", "SD=VT_DICT"),
    case!("verb_update_vcf_sequence_dictionary", "update-vcf-sequence-dictionary", "VW_CALLS_GZ", "-o", "OUT/updated.vcf", "--sequence-dictionary", "VT_DICT", "--create-index"),
    case!("chain_vcf_update_dictionary", "chain", "VW_CALLS", "update-vcf-sequence-dictionary", "--sequence-dictionary", "VT_DICT", "-o", "OUT/r.vcf.gz"),
    case!("error_update_vcf_sequence_dictionary_missing", "UpdateVcfSequenceDictionary", "I=VW_CALLS", "O=OUT/updated.vcf.gz", "SD=tests/data/vcf_tools/none.dict"),
    case!("error_update_vcf_sequence_dictionary_bad_length", "update-vcf-sequence-dictionary", "VW_CALLS", "-o", "OUT/updated.vcf", "--sequence-dictionary", "tests/data/vcf_tools/bad_length.dict"),
];

/// `FilterVcf` (wave W17) on tests/data/vcf_tools/filter_edges.vcf
/// (tests/data/make_vcf_tools_fixtures.py): the Picard face with every
/// threshold, a plain output with its `.idx`, a `.vcf.gz` of a header with
/// no `##contig` line, the verb, the chain transform and the errors.
#[rustfmt::skip]
pub const FILTER_VCF_CASES: &[Case] = &[
    case!("picard_filter_vcf", "FilterVcf", "I=VT_EDGES", "O=OUT/f.vcf.gz", "MIN_GQ=10", "MIN_DP=5", "MIN_AB=0.3", "MAX_FS=60", "MIN_QD=2"),
    case!("picard_filter_vcf_plain", "FilterVcf", "I=VW_CALLS", "O=OUT/f.vcf"),
    case!("picard_filter_vcf_no_contigs", "FilterVcf", "I=VT_NOCONTIG", "O=OUT/f.vcf.gz"),
    case!("verb_filter_vcf", "filter-vcf", "VT_EDGES", "-o", "OUT/f.vcf", "--create-index", "false", "--min-gq", "10", "--max-fs", "8"),
    case!("error_filter_vcf_no_contigs", "FilterVcf", "I=VT_NOCONTIG", "O=OUT/f.vcf", "CREATE_INDEX=false"),
    case!("error_filter_vcf_javascript", "FilterVcf", "I=VT_EDGES", "O=OUT/f.vcf.gz", "JS=filter.js"),
    case!("chain_vcf_filter_no_contigs", "chain", "VT_NOCONTIG", "filter-vcf", "-o", "OUT/f.vcf.gz"),
    case!("error_chain_vcf_no_contigs_index", "chain", "VT_NOCONTIG", "-o", "OUT/f.vcf.gz"),
    case!("chain_vcf_filter", "chain", "VT_EDGES", "filter-vcf", "--min-dp", "5", "--min-ab", "0.3", "-o", "OUT/f.vcf.gz"),
    case!("error_chain_filter_vcf_on_bam", "chain", "MD", "filter-vcf", "-o", "OUT/r"),
];

/// FixVcfHeader (wave W17) on tests/data/vcf_tools/fix_header.vcf and the
/// writer's fixtures: rebuild and replace mode on the Picard face, the verb,
/// the chain transform, and the errors.
#[rustfmt::skip]
pub const FIX_VCF_HEADER_CASES: &[Case] = &[
    case!("picard_fix_vcf_header", "FixVcfHeader", "I=VT_FIX", "O=OUT/fixed.vcf.gz"),
    case!("picard_fix_vcf_header_replace", "FixVcfHeader", "I=VT_TYPES", "H=VW_TRUTH", "ENFORCE_SAME_SAMPLES=false", "O=OUT/fixed.vcf"),
    case!("verb_fix_vcf_header", "fix-vcf-header", "VW_CALLS_GZ", "--header", "VW_CALLS", "-o", "OUT/fixed.vcf"),
    case!("error_fix_vcf_header_samples", "FixVcfHeader", "I=VW_CALLS", "H=VW_TRUTH", "O=OUT/fixed.vcf.gz"),
    case!("error_fix_vcf_header_first_n", "fix-vcf-header", "VT_FIX", "--header", "VW_CALLS", "-N", "1", "-o", "OUT/fixed.vcf.gz"),
    case!("chain_vcf_fix_header", "chain", "VT_TYPES", "fix-vcf-header", "--header", "VW_TRUTH", "--enforce-same-samples", "false", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_vcf_fix_header_rebuild", "chain", "VT_FIX", "fix-vcf-header", "-o", "OUT/r.vcf.gz"),
];

/// VcfFormatConverter (wave W20): a VCF to a BCF, a BCF to a VCF, to a BCF and
/// to a block-compressed VCF, the chain's `write` into a BCF, the refusals. A
/// `.bcf` is recorded as bammetrics' own decode of it; the bytes are held to
/// Picard's in tests/concordance/test_vcf_format_converter.py.
#[rustfmt::skip]
pub const VCF_FORMAT_CONVERTER_CASES: &[Case] = &[
    case!("picard_vcf_format_converter_vcf_to_bcf", "VcfFormatConverter", "I=VFC_CALLS", "O=OUT/c.bcf"),
    case!("picard_vcf_format_converter_bcf_to_vcf", "VcfFormatConverter", "I=BCF_TRUTH", "O=OUT/t.vcf"),
    case!("picard_vcf_format_converter_bcf_to_gz", "VcfFormatConverter", "I=BCF_TRUTH", "O=OUT/t.vcf.gz", "CREATE_INDEX=false"),
    case!("verb_vcf_format_converter_bcf_to_bcf", "vcf-format-converter", "BCF_TRUTH", "-o", "OUT/t.bcf"),
    case!("verb_vcf_format_converter_no_index_check", "vcf-format-converter", "BCF_TRUTH_VCF", "--require-index", "false", "-o", "OUT/t.bcf"),
    case!("error_vcf_format_converter_no_index", "VcfFormatConverter", "I=BCF_TRUTH_VCF", "O=OUT/t.bcf"),
    case!("error_vcf_format_converter_no_dictionary", "VcfFormatConverter", "I=VT_NOCONTIG", "REQUIRE_INDEX=false", "O=OUT/x.bcf"),
    case!("error_vcf_format_converter_bad_name", "VcfFormatConverter", "I=BCF_TRUTH", "O=OUT/t.txt"),
    case!("chain_vcf_out_bcf", "chain", "VT_TYPES", "-o", "OUT/r.bcf"),
    case!("error_chain_vcf_format_converter_step", "chain", "VT_TYPES", "vcf-format-converter", "-o", "OUT/r.vcf.gz"),
];

/// `GatherVcfs` (wave W17) on tests/data/vcf_gather
/// (tests/data/make_vcf_gather_fixtures.py): the Picard face and the verb,
/// a record gather and a block copy, a list file, `RI`, `COMMENT`, the
/// errors and the chain refusal on both stream kinds.
#[rustfmt::skip]
pub const VCF_GATHER_CASES: &[Case] = &[
    case!("picard_gather_vcfs", "GatherVcfs", "I=VG_C1", "I=VG_C3", "I=VG_C2", "O=OUT/all.vcf", "COMMENT=joined", "COMMENT=dropped"),
    case!("picard_gather_vcfs_reorder", "GatherVcfs", "I=VG_C2", "I=VG_C1", "RI=true", "O=OUT/all.vcf.gz"),
    case!("verb_gather_vcfs_blocks", "gather-vcfs", "VG_C1_GZ", "VG_C3_GZ", "VG_C2_GZ", "-o", "OUT/all.vcf.gz"),
    case!("verb_gather_vcfs_list", "gather-vcfs", "VG_LIST", "--reorder-input-by-first-variant", "true", "-o", "OUT/all.vcf.gz", "-q"),
    case!("error_gather_vcfs_order", "GatherVcfs", "I=VG_C2", "I=VG_C1", "O=OUT/all.vcf"),
    case!("error_gather_vcfs_contigs", "gather-vcfs", "VG_NOCONTIGS", "VG_C2", "-o", "OUT/all.vcf"),
    case!("error_gather_vcfs_output", "GatherVcfs", "I=VG_C1", "O=OUT/all.txt"),
    case!("error_chain_gather_vcfs", "chain", "VW_CALLS", "gather-vcfs", "-o", "OUT/r"),
    case!("error_chain_gather_vcfs_on_bam", "chain", "MD", "gather-vcfs", "-o", "OUT/r"),
];

/// `SortVcf` (wave W18) on tests/data/vcf_sort
/// (tests/data/make_vcf_sort_fixtures.py): the Picard face and the verb,
/// two inputs with ties, a dictionary file, the round trip past
/// `MAX_RECORDS_IN_RAM`, two errors, a chain step and its refusal on a BAM.
#[rustfmt::skip]
pub const SORT_VCF_CASES: &[Case] = &[
    case!("picard_sort_vcf", "SortVcf", "I=VS_SHUFFLED", "O=OUT/sorted.vcf"),
    case!("picard_sort_vcf_two", "SortVcf", "I=VS_PART_B", "I=VS_PART_A", "O=OUT/sorted.vcf.gz", "MAX_RECORDS_IN_RAM=40"),
    case!("verb_sort_vcf", "sort-vcf", "VS_SHUFFLED_GZ", "-o", "OUT/sorted.vcf.gz"),
    case!("verb_sort_vcf_dictionary", "sort-vcf", "VS_NOCONTIGS", "VS_PART_A", "--sequence-dictionary", "VS_DICT", "--create-index", "false", "-o", "OUT/sorted.vcf"),
    case!("error_sort_vcf_no_dictionary", "SortVcf", "I=VS_NOCONTIGS", "O=OUT/sorted.vcf"),
    case!("error_sort_vcf_records_in_ram", "sort-vcf", "VS_SHUFFLED", "--max-records-in-ram", "0", "-o", "OUT/sorted.vcf"),
    case!("chain_vcf_sort", "chain", "VS_SHUFFLED", "sort-vcf", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_sort_vcf_on_bam", "chain", "MD", "sort-vcf", "-o", "OUT/r"),
];

/// `LiftoverVcf` (wave W19) on tests/data/liftover
/// (tests/data/make_liftover_vcf_fixtures.py): the Picard face, the verb,
/// the chain transform and its plan, the errors and the refusals.
#[rustfmt::skip]
pub const LIFTOVER_VCF_CASES: &[Case] = &[
    case!("picard_liftover_vcf", "LiftoverVcf", "I=LV_CALLS", "O=OUT/lifted.vcf", "REJECT=OUT/rejected.vcf", "C=LV_CHAIN", "R=LV_TGT"),
    case!("picard_liftover_vcf_recover", "LiftoverVcf", "I=LV_CALLS_GZ", "O=OUT/lifted.vcf.gz", "REJECT=OUT/rejected.vcf.gz", "C=LV_CHAIN", "R=LV_TGT", "RECOVER_SWAPPED_REF_ALT=true", "WRITE_ORIGINAL_POSITION=true", "WRITE_ORIGINAL_ALLELES=true", "MAX_RECORDS_IN_RAM=7"),
    case!("verb_liftover_vcf", "liftover-vcf", "LV_CALLS", "--chain", "LV_CHAIN", "-R", "LV_TGT", "--reject", "OUT/rejected.vcf", "--disable-sort", "--verbosity", "WARNING", "-o", "OUT/lifted.vcf"),
    case!("error_liftover_vcf_missing_contig", "LiftoverVcf", "I=LV_MISSING", "O=OUT/lifted.vcf", "REJECT=OUT/rejected.vcf", "C=LV_CHAIN_MISSING", "R=LV_TGT"),
    case!("error_liftover_vcf_index_disable_sort", "liftover-vcf", "LV_CALLS", "--chain", "LV_CHAIN", "-R", "LV_TGT", "--reject", "OUT/rejected.vcf", "--disable-sort", "--create-index", "-o", "OUT/lifted.vcf"),
    case!("error_liftover_vcf_same_files", "LiftoverVcf", "I=LV_CALLS", "O=OUT/lifted.vcf", "REJECT=OUT/lifted.vcf", "C=LV_CHAIN", "R=LV_TGT"),
    case!("chain_vcf_liftover", "chain", "LV_CALLS", "-o", "OUT/r.vcf.gz", "+", "liftover-vcf", "--chain", "LV_CHAIN", "--reference-sequence", "LV_TGT", "--reject", "OUT/rejected.vcf", "--verbosity", "ERROR"),
    case!("plan_chain_vcf_liftover", "chain", "LV_CALLS", "-o", "OUT/r.vcf.gz", "+", "liftover-vcf", "--chain", "LV_CHAIN", "--reference-sequence", "LV_TGT", "--reject", "OUT/rejected.vcf", "--dry-run"),
    case!("error_chain_liftover_vcf_reference", "chain", "LV_CALLS", "liftover-vcf", "--chain", "LV_CHAIN", "--reject", "OUT/rejected.vcf", "-R", "LV_TGT", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_liftover_vcf_on_bam", "chain", "MD", "liftover-vcf", "--chain", "LV_CHAIN", "--reject", "OUT/rejected.vcf", "-o", "OUT/r"),
];

/// `SortGff` (wave W19) on tests/data/sort_gff
/// (tests/data/make_sort_gff_fixtures.py): the Picard face and the verb,
/// a dictionary, the round trip past `nRecordsInMemory`, the errors, and
/// the chain refusal.
#[rustfmt::skip]
pub const SORT_GFF_CASES: &[Case] = &[
    case!("picard_sort_gff", "SortGff", "I=SG_BASIC", "O=OUT/sorted.gff3"),
    case!("picard_sort_gff_spilled", "SortGff", "I=SG_A", "O=OUT/sorted.gff3", "nRecordsInMemory=1"),
    case!("verb_sort_gff", "sort-gff", "SG_H", "-o", "OUT/sorted.gff3"),
    case!("verb_sort_gff_dictionary", "sort-gff", "SG_BASIC_PLAIN", "--sequence-dictionary", "SG_REVERSE", "--n-records-in-memory", "2", "-o", "OUT/sorted.gff3"),
    case!("error_sort_gff_trailing_semicolon", "SortGff", "I=SG_TRAILING", "O=OUT/sorted.gff3"),
    case!("error_sort_gff_spilled_id", "sort-gff", "SG_WS", "--nrecordsinmemory", "1", "-o", "OUT/sorted.gff3"),
    case!("error_sort_gff_no_version", "SortGff", "I=SG_NO_VERSION", "O=OUT/sorted.gff3"),
    case!("error_sort_gff_extension", "SortGff", "I=SG_H", "O=OUT/sorted.txt"),
    case!("error_chain_sort_gff", "chain", "MD", "sort-gff", "-o", "OUT/r"),
];

/// `FastqToSam` (wave W22) on tests/data/fastq
/// (tests/data/make_fastq_fixtures.py): the Picard face with every read group
/// field, SAM text, the index and MD5 of a coordinate sort, Solexa and
/// sequential input, the verb with a gzip pair and an empty file, the errors
/// and the refusal on a BAM stream.
#[rustfmt::skip]
pub const FASTQ_TO_SAM_CASES: &[Case] = &[
    case!("picard_fastq_to_sam", "FastqToSam", "F1=FQ_P1", "F2=FQ_P2", "O=OUT/u.bam", "SM=s1", "RG=rg1", "LB=lib", "PL=ILLUMINA", "PU=fc.1", "CN=bi", "PI=300", "DS=desc", "DT=2024-01-02T03:04:05+0200", "PM=nova", "PG=pg", "CO=first", "CO=second"),
    case!("picard_fastq_to_sam_sam_unsorted", "FastqToSam", "FASTQ=FQ_SINGLE", "OUTPUT=OUT/u.sam", "SAMPLE_NAME=s1", "SORT_ORDER=unsorted"),
    case!("picard_fastq_to_sam_coordinate_index", "FastqToSam", "FASTQ=FQ_SINGLE", "OUTPUT=OUT/u.bam", "SAMPLE_NAME=s1", "SORT_ORDER=coordinate", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"),
    case!("picard_fastq_to_sam_solexa", "FastqToSam", "FASTQ=FQ_SOLEXA", "OUTPUT=OUT/u.sam", "SAMPLE_NAME=s1", "QUALITY_FORMAT=Solexa", "MAX_Q=40"),
    case!("picard_fastq_to_sam_sequential", "FastqToSam", "FASTQ=FQ_X001", "OUTPUT=OUT/u.sam", "SAMPLE_NAME=s1", "USE_SEQUENTIAL_FASTQS=true", "MAX_RECORDS_IN_RAM=1"),
    case!("verb_fastq_to_sam", "fastq-to-sam", "FQ_P1_GZ", "FQ_P2", "-o", "OUT/u.bam", "--sample-name", "s1", "--sort-order", "duplicate"),
    case!("verb_fastq_to_sam_empty", "fastq-to-sam", "FQ_EMPTY", "-o", "OUT/u.sam", "--sample-name", "s1", "--allow-empty-fastq"),
    case!("error_fastq_to_sam_names_differ", "FastqToSam", "F1=FQ_P1", "F2=FQ_DIFFER", "O=OUT/u.bam", "SM=s1"),
    case!("error_fastq_to_sam_lengths_differ", "FastqToSam", "F1=FQ_X001", "F2=FQ_SINGLE", "O=OUT/u.bam", "SM=s1"),
    case!("error_fastq_to_sam_empty", "FastqToSam", "F1=FQ_EMPTY", "O=OUT/u.bam", "SM=s1"),
    case!("error_fastq_to_sam_cut_record", "FastqToSam", "F1=FQ_CUT", "O=OUT/u.bam", "SM=s1"),
    case!("error_fastq_to_sam_all_excluded", "FastqToSam", "F1=FQ_EXCLUDED", "O=OUT/u.bam", "SM=s1"),
    case!("error_fastq_to_sam_min_q", "FastqToSam", "F1=FQ_SINGLE", "O=OUT/u.bam", "SM=s1", "MIN_Q=30"),
    case!("error_fastq_to_sam_no_sample", "FastqToSam", "F1=FQ_SINGLE", "O=OUT/u.bam"),
    case!("error_fastq_to_sam_unknown_order", "FastqToSam", "F1=FQ_SINGLE", "O=OUT/u.bam", "SM=s1", "SO=unknown"),
    case!("error_fastq_to_sam_sequential_name", "FastqToSam", "F1=FQ_SINGLE", "O=OUT/u.bam", "SM=s1", "USE_SEQUENTIAL_FASTQS=true"),
    case!("error_verb_fastq_to_sam_three_inputs", "fastq-to-sam", "FQ_P1", "FQ_P2", "FQ_SINGLE", "-o", "OUT/u.bam", "--sample-name", "s1"),
    case!("error_chain_fastq_to_sam", "chain", "MD", "-o", "OUT/s", "+", "fastq-to-sam"),
];

/// `SamToFastq` and `SamToFastqWithTags` (wave W22) on tests/data/ubam_tags.bam
/// (tests/data/make_ubam_fixtures.py), `revert.bam` and `markdup.bam`: the
/// Picard face and the verbs, each output shape, the clipping and trims,
/// gzip and MD5 files, the files per read group, the tag groups, the errors
/// and the chain refusal.
#[rustfmt::skip]
pub const SAM_TO_FASTQ_CASES: &[Case] = &[
    case!("picard_sam_to_fastq", "SamToFastq", "I=UBAM", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "FU=OUT/u.fastq"),
    case!("picard_sam_to_fastq_interleave", "SamToFastq", "I=REVERT", "F=OUT/r.fastq", "INTERLEAVE=true", "RE_REVERSE=false"),
    case!("picard_sam_to_fastq_clip", "SamToFastq", "I=UBAM", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=N", "CLIPPING_MIN_LENGTH=8", "READ2_TRIM=2", "QUALITY=20"),
    case!("picard_sam_to_fastq_gzip_md5", "SamToFastq", "I=MD", "F=OUT/r1.fastq.gz", "F2=OUT/r2.fastq", "CREATE_MD5_FILE=true", "COMPRESSION_LEVEL=1"),
    case!("picard_sam_to_fastq_per_rg", "SamToFastq", "I=UBAM", "OUTPUT_PER_RG=true", "RG_TAG=ID", "OUTPUT_DIR=OUT"),
    case!("picard_sam_to_fastq_with_tags", "SamToFastqWithTags", "I=UBAM", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "STG=CR,UR", "QTG=CY,UY", "SEP=AA", "STG=CB"),
    case!("verb_sam_to_fastq", "sam-to-fastq", "REVERT", "-o", "OUT/r1.fastq", "--second-end-fastq", "OUT/r2.fastq", "--unpaired-fastq", "OUT/u.fastq"),
    case!("verb_sam_to_fastq_per_rg", "sam-to-fastq", "MD", "--output-per-rg", "true", "--output-dir", "OUT", "--compress-outputs-per-rg", "true"),
    case!("verb_sam_to_fastq_with_tags", "sam-to-fastq-with-tags", "UBAM", "-o", "OUT/r.fastq", "--interleave", "true", "--sequence-tag-group", "UR", "--compress-outputs-per-tag-group", "true"),
    case!("verb_sam_to_fastq_lenient", "sam-to-fastq", "MD", "-o", "OUT/r1.fastq", "--second-end-fastq", "OUT/r2.fastq", "--include-non-primary-alignments", "true", "--validation-stringency", "LENIENT"),
    case!("error_sam_to_fastq_no_second_end", "SamToFastq", "I=UBAM", "F=OUT/r.fastq"),
    case!("error_sam_to_fastq_unpaired_mates", "SamToFastq", "I=MD", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "INCLUDE_NON_PRIMARY_ALIGNMENTS=true"),
    case!("error_sam_to_fastq_rg_tag_pu", "SamToFastq", "I=UBAM", "OUTPUT_PER_RG=true", "OUTPUT_DIR=OUT"),
    case!("error_sam_to_fastq_clip_range", "SamToFastq", "I=UBAM", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "READ1_TRIM=21"),
    case!("error_sam_to_fastq_mutex", "SamToFastq", "I=UBAM", "F=OUT/r.fastq", "OUTPUT_PER_RG=true", "OUTPUT_DIR=OUT"),
    case!("error_sam_to_fastq_validation", "SamToFastq", "I=UBAM", "F=OUT/r.fastq", "FU=OUT/u.fastq", "CLIPPING_ACTION=x"),
    case!("error_sam_to_fastq_same_file", "SamToFastq", "I=UBAM", "F=OUT/r.fastq", "F2=OUT/r2.fastq", "FU=OUT/r.fastq"),
    case!("error_sam_to_fastq_with_tags_missing_tag", "SamToFastqWithTags", "I=MD", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "STG=CR"),
    case!("error_sam_to_fastq_with_tags_counts", "SamToFastqWithTags", "I=UBAM", "F=OUT/r1.fastq", "F2=OUT/r2.fastq", "STG=CR", "STG=UR", "QTG=CY"),
    case!("error_chain_sam_to_fastq", "chain", "MD", "sam-to-fastq", "-o", "OUT/r"),
];

/// `BamToBfq` (wave W22): the Picard face and the verb on a single-end and a
/// paired fixture, chunk files, a CRAM with `R=`, and the errors Picard
/// gives before or at the first record. Each `.bfq` is recorded decoded.
#[rustfmt::skip]
pub const BAM_TO_BFQ_CASES: &[Case] = &[
    case!("picard_bam_to_bfq", "BamToBfq", "I=MD", "ANALYSIS_DIR=OUT", "F=FC", "L=1", "PE=false"),
    case!("picard_bam_to_bfq_paired_chunks", "BamToBfq", "I=IS", "ANALYSIS_DIR=OUT", "OUTPUT_FILE_PREFIX=ins", "PE=true", "CHUNK=2"),
    case!("picard_bam_to_bfq_options", "BamToBfq", "I=MD_SAM", "ANALYSIS_DIR=OUT", "F=FC", "PE=false", "RB=M1", "BASES_TO_WRITE=40", "CLIP_ADAPTERS=false", "NONPF=true", "COMPRESSION_LEVEL=1"),
    case!("picard_bam_to_bfq_cram", "BamToBfq", "I=IS_CRAM", "R=REF", "ANALYSIS_DIR=OUT", "F=FC", "PE=true"),
    case!("verb_bam_to_bfq", "bam-to-bfq", "IS", "-o", "OUT/bfq", "--output-file-prefix", "v", "--paired-run", "--read-chunk-size", "5"),
    case!("verb_bam_to_bfq_analysis_dir", "bam-to-bfq", "MD", "--analysis-dir", "OUT", "-F", "FC", "--no-paired-run", "--read-name-prefix", "M1:"),
    case!("error_bam_to_bfq_paired_names", "BamToBfq", "I=MD", "ANALYSIS_DIR=OUT", "F=FC", "PE=true"),
    case!("error_bam_to_bfq_reads_to_align", "BamToBfq", "I=MD", "ANALYSIS_DIR=OUT", "F=FC", "PE=false", "NUM=5"),
    case!("error_bam_to_bfq_no_paired_run", "BamToBfq", "I=MD", "ANALYSIS_DIR=OUT", "F=FC"),
    case!("error_bam_to_bfq_prefix_and_flowcell", "BamToBfq", "I=MD", "ANALYSIS_DIR=OUT", "F=FC", "OUTPUT_FILE_PREFIX=x", "PE=false"),
    case!("error_bam_to_bfq_missing_directory", "BamToBfq", "I=MD", "ANALYSIS_DIR=OUT/missing", "F=FC", "PE=false"),
    case!("error_bam_to_bfq_no_directory", "bam-to-bfq", "MD", "-F", "FC", "--no-paired-run"),
];

/// `MarkIlluminaAdapters` (wave W23) on tests/data/illumina_adapters: the
/// Picard face and the verb, with and without `OUTPUT`, `ADAPTERS=null`, a
/// custom pair, pruning at the tie of `APT=6`, SAM output, the step of a
/// chain, and the errors Picard gives.
#[rustfmt::skip]
pub const MARK_ILLUMINA_ADAPTERS_CASES: &[Case] = &[
    case!("picard_mark_illumina_adapters", "MarkIlluminaAdapters", "I=MIA_UBAM", "O=OUT/marked.bam", "M=OUT/adapters.txt"),
    case!("picard_mark_illumina_adapters_metrics_only", "MarkIlluminaAdapters", "I=MIA_SE", "M=OUT/adapters.txt"),
    case!("picard_mark_illumina_adapters_single_sam", "MarkIlluminaAdapters", "I=MIA_SE", "O=OUT/marked.sam", "M=OUT/adapters.txt"),
    case!("picard_mark_illumina_adapters_paired_sam", "MarkIlluminaAdapters", "I=MIA_PE", "O=OUT/marked.sam", "M=OUT/adapters.txt"),
    case!("picard_mark_illumina_adapters_no_adapters", "MarkIlluminaAdapters", "I=MIA_SE", "O=OUT/marked.sam", "M=OUT/adapters.txt", "ADAPTERS=null"),
    case!("picard_mark_illumina_adapters_custom", "MarkIlluminaAdapters", "I=MIA_SE", "O=OUT/marked.sam", "M=OUT/adapters.txt", "ADAPTERS=null", "FIVE_PRIME_ADAPTER=AATGATACGGCGACCACCGAGATCTACAC", "THREE_PRIME_ADAPTER=agatcggaagagcacacg"),
    case!("picard_mark_illumina_adapters_prune", "MarkIlluminaAdapters", "I=MIA_PRUNE", "O=OUT/marked.sam", "M=OUT/adapters.txt", "APT=6"),
    case!("picard_mark_illumina_adapters_unsigned", "MarkIlluminaAdapters", "I=MIA_UNSIGNED", "O=OUT/marked.sam", "M=OUT/adapters.txt", "APT=6"),
    case!("verb_mark_illumina_adapters", "mark-illumina-adapters", "MIA_UBAM", "-o", "OUT/marked.bam", "--metrics", "OUT/adapters.txt", "--adapter-truncation-length", "12"),
    case!("verb_mark_illumina_adapters_metrics_only", "mark-illumina-adapters", "MIA_PE", "--metrics", "OUT/adapters.txt"),
    case!("verb_mark_illumina_adapters_json", "mark-illumina-adapters", "MIA_PE", "--metrics", "OUT/adapters.txt", "--format", "picard,json"),
    case!("chain_mark_illumina_adapters", "chain", "MIA_UBAM", "-o", "OUT/s", "+", "mark-illumina-adapters", "--metrics", "OUT/adapters.txt", "+", "quality-yield", "+", "write", "OUT/marked.bam"),
    case!("error_mark_illumina_adapters_coordinate", "MarkIlluminaAdapters", "I=MIA_COORD", "O=OUT/marked.bam", "M=OUT/adapters.txt"),
    case!("error_mark_illumina_adapters_lone_mate", "MarkIlluminaAdapters", "I=MIA_LONE", "O=OUT/marked.bam", "M=OUT/adapters.txt"),
    case!("error_mark_illumina_adapters_renamed_mate", "MarkIlluminaAdapters", "I=MIA_RENAMED", "O=OUT/marked.bam", "M=OUT/adapters.txt"),
    case!("error_mark_illumina_adapters_both_first", "MarkIlluminaAdapters", "I=MIA_FIRST", "O=OUT/marked.bam", "M=OUT/adapters.txt"),
    case!("error_mark_illumina_adapters_one_custom", "MarkIlluminaAdapters", "I=MIA_SE", "M=OUT/adapters.txt", "THREE_PRIME_ADAPTER=AGATCGGAAGAG"),
    case!("error_mark_illumina_adapters_keep_zero", "MarkIlluminaAdapters", "I=MIA_SE", "O=OUT/marked.bam", "M=OUT/adapters.txt", "NUM_ADAPTERS_TO_KEEP=0"),
    case!("error_mark_illumina_adapters_lower_case", "MarkIlluminaAdapters", "I=MIA_SE", "M=OUT/adapters.txt", "ADAPTERS=nextera_v1"),
    case!("error_chain_mark_illumina_adapters_no_metrics", "chain", "MIA_UBAM", "-o", "OUT/s", "+", "mark-illumina-adapters", "+", "write", "OUT/marked.bam"),
];

/// `MergeBamAlignment` (wave W23) on tests/data/merge_alignment: the Picard
/// face by default, in queryname order, without the adapter clip, with the
/// hard overlap clip, contaminants moved to `OA`, the two ends aligned
/// apart, the `@PG` options and SAM output; the verb; the chain refusal and
/// the errors Picard gives.
#[rustfmt::skip]
pub const MERGE_BAM_ALIGNMENT_CASES: &[Case] = &[
    case!("picard_merge_bam_alignment", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam"),
    case!("picard_merge_bam_alignment_queryname", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam", "SORT_ORDER=queryname"),
    case!("picard_merge_bam_alignment_no_clip", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam", "CLIP_ADAPTERS=false"),
    case!("picard_merge_bam_alignment_hard_clip", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_OVERLAP", "R=MBA_REF", "O=OUT/merged.bam", "HARD_CLIP_OVERLAPPING_READS=true"),
    case!("picard_merge_bam_alignment_contaminants", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_CONTAM", "R=MBA_REF", "O=OUT/merged.bam", "UNMAP_CONTAMINANT_READS=true", "UNMAPPED_READ_STRATEGY=MOVE_TO_TAG"),
    case!("picard_merge_bam_alignment_separate_ends", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "READ1_ALIGNED_BAM=MBA_R1", "READ2_ALIGNED_BAM=MBA_R2", "R=MBA_REF", "O=OUT/merged.bam"),
    case!("picard_merge_bam_alignment_program", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam", "PROGRAM_RECORD_ID=myal", "PROGRAM_GROUP_VERSION=1.0", "PROGRAM_GROUP_COMMAND_LINE=myal run", "PROGRAM_GROUP_NAME=nm"),
    case!("picard_merge_bam_alignment_sam", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_MULTI", "R=MBA_REF", "O=OUT/merged.sam"),
    case!("verb_merge_bam_alignment", "merge-bam-alignment", "--unmapped-bam", "MBA_UBAM", "--aligned-bam", "MBA_ALIGNED", "-R", "MBA_REF", "-o", "OUT/merged.bam", "--sort-order", "queryname"),
    case!("error_chain_merge_bam_alignment", "chain", "MBA_UBAM", "-o", "OUT/s", "+", "merge-bam-alignment", "--aligned-bam", "MBA_ALIGNED", "+", "write", "OUT/merged.bam"),
    case!("error_merge_bam_alignment_dictionary", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_DICT", "R=MBA_REF", "O=OUT/merged.bam"),
    case!("error_merge_bam_alignment_mapped_ubam", "MergeBamAlignment", "UNMAPPED_BAM=MBA_MAPPED", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam"),
    case!("error_merge_bam_alignment_xb", "MergeBamAlignment", "UNMAPPED_BAM=MBA_XB", "ALIGNED_BAM=MBA_OVERLAP", "R=MBA_REF", "O=OUT/merged.bam", "HARD_CLIP_OVERLAPPING_READS=true"),
    case!("error_merge_bam_alignment_matching_tags", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam", "MATCHING_DICTIONARY_TAGS=null", "MATCHING_DICTIONARY_TAGS=LN"),
    case!("error_merge_bam_alignment_program", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam", "PROGRAM_RECORD_ID=myal"),
    case!("error_merge_bam_alignment_min_unclipped", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_ALIGNED", "R=MBA_REF", "O=OUT/merged.bam", "MIN_UNCLIPPED_BASES=-1"),
    case!("error_merge_bam_alignment_earliest_fragment", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_MULTI", "R=MBA_REF", "O=OUT/merged.bam", "PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"),
    case!("error_merge_bam_alignment_trim", "MergeBamAlignment", "UNMAPPED_BAM=MBA_UBAM", "ALIGNED_BAM=MBA_TRIMMED", "R=MBA_REF", "O=OUT/merged.bam", "READ1_TRIM=50", "SORT_ORDER=queryname"),
    case!("error_merge_bam_alignment_no_aligned", "merge-bam-alignment", "--unmapped-bam", "MBA_UBAM", "-R", "MBA_REF", "-o", "OUT/merged.bam"),
];

/// `MarkDuplicatesWithMateCigar` (wave W24) on markdup.bam and the
/// fixtures of tests/data/make_mate_cigar_fixtures.py: the Picard face, the
/// verb, the options, a CRAM, SAM output, the chain transform beside
/// `mark-duplicates`, and the errors Picard gives.
#[rustfmt::skip]
pub const MATE_CIGAR_CASES: &[Case] = &[
    case!("picard_mark_duplicates_with_mate_cigar", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("verb_mark_duplicates_with_mate_cigar", "mark-duplicates-with-mate-cigar", "MD", "-o", "OUT/marked.bam", "--metrics-file", "OUT/dup.txt"),
    case!("verb_mark_duplicates_with_mate_cigar_json", "mark-duplicates-with-mate-cigar", "MD", "-o", "OUT/marked.bam", "--metrics-file", "OUT/dup.txt", "--format", "picard,json"),
    case!("picard_mdwmc_remove_duplicates", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "REMOVE_DUPLICATES=true"),
    case!("picard_mdwmc_pg_null", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "PROGRAM_RECORD_ID=null"),
    case!("picard_mdwmc_regex_null", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "READ_NAME_REGEX=null"),
    case!("picard_mdwmc_minimum_distance_300", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "MINIMUM_DISTANCE=300"),
    case!("picard_mdwmc_random", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "DUPLICATE_SCORING_STRATEGY=RANDOM"),
    case!("picard_mdwmc_cram", "MarkDuplicatesWithMateCigar", "I=IS_CRAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "R=REF"),
    case!("picard_mdwmc_no_mate_cigar", "MarkDuplicatesWithMateCigar", "I=DBT", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("picard_mdwmc_sam_output", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.sam", "M=OUT/dup.txt", "PG=MD2", "PG_VERSION=x", "PG_COMMAND=y", "PG_NAME=z"),
    case!("chain_mdwmc_insert_size", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "+", "insert-size", "+", "write", "OUT/marked.bam"),
    case!("chain_mdwmc_and_mark_duplicates", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "+", "mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "--as", "mc", "+", "quality-yield"),
    case!("error_mdwmc_skip_false", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "SKIP_PAIRS_WITH_NO_MATE_CIGAR=false"),
    case!("error_mdwmc_sum_of_base_qualities", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "DS=SUM_OF_BASE_QUALITIES"),
    case!("error_mdwmc_queryname", "MarkDuplicatesWithMateCigar", "I=MF_QN", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_mdwmc_clip", "MarkDuplicatesWithMateCigar", "I=MC_CLIP", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_mdwmc_skip_n", "MarkDuplicatesWithMateCigar", "I=MC_SKIP_N", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_mdwmc_tail_buffer", "MarkDuplicatesWithMateCigar", "I=MD", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_mdwmc_block_size", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "BLOCK_SIZE=-1"),
    case!("error_mdwmc_bad_mc", "MarkDuplicatesWithMateCigar", "I=MC_BAD", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_mdwmc_unknown_option", "MarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "TAGGING_POLICY=All"),
    case!("error_chain_mdwmc_after_queryname_sort", "chain", "MD", "-o", "OUT/s", "+", "sort-sam", "--sort-order", "queryname", "+", "mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "+", "write", "OUT/marked.bam"),
    case!("picard_simple_mark_duplicates_with_mate_cigar", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("verb_simple_mark_duplicates_with_mate_cigar", "simple-mark-duplicates-with-mate-cigar", "MD", "-o", "OUT/marked.bam", "--metrics-file", "OUT/dup.txt"),
    case!("picard_smdwmc_random", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "DS=RANDOM"),
    case!("picard_smdwmc_remove_duplicates", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "REMOVE_DUPLICATES=true"),
    case!("picard_smdwmc_pg_null", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "PROGRAM_RECORD_ID=null", "COMMENT=kept"),
    case!("picard_smdwmc_regex_null", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "READ_NAME_REGEX=null"),
    case!("picard_smdwmc_two_inputs", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "I=OXOG", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("picard_smdwmc_split", "SimpleMarkDuplicatesWithMateCigar", "I=MC_SPLIT", "O=OUT/marked.sam", "M=OUT/dup.txt"),
    case!("picard_smdwmc_ignored_options", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "TAGGING_POLICY=All", "TAG_DUPLICATE_SET_MEMBERS=true", "REMOVE_SEQUENCING_DUPLICATES=true", "BARCODE_TAG=RX", "DUPLEX_UMI=true", "FLOW_MODE=true"),
    case!("chain_smdwmc_insert_size", "chain", "MD", "-o", "OUT/s", "+", "simple-mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "+", "insert-size", "+", "write", "OUT/marked.bam"),
    case!("plan_chain_smdwmc", "chain", "MD", "--dry-run", "-o", "OUT/s", "+", "simple-mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "+", "insert-size"),
    // mate_filter.queryname.bam has no MC: AS=true passes the header check,
    // then the duplicate sort fails on its first pair, as Picard does.
    case!("error_smdwmc_assume_sorted", "SimpleMarkDuplicatesWithMateCigar", "I=MF_QN", "AS=true", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_smdwmc_tmrl_no_mc", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "DS=TOTAL_MAPPED_REFERENCE_LENGTH"),
    case!("error_smdwmc_no_mc", "SimpleMarkDuplicatesWithMateCigar", "I=MC_NOMC", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_smdwmc_queryname", "SimpleMarkDuplicatesWithMateCigar", "I=MF_QN", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_smdwmc_as_and_aso", "SimpleMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "AS=true", "ASO=coordinate"),
];

/// `UmiAwareMarkDuplicatesWithMateCigar` (wave W25) on umi_aware.bam and the
/// probe SAMs of tests/data/make_umi_aware_fixtures.py: the Picard face, the
/// verb, the UMI options, two read groups without a library or with `N`
/// UMIs only, the chain barrier, and the errors Picard gives (R13 for the
/// NullPointerException of a record without a read group).
#[rustfmt::skip]
pub const UMI_AWARE_CASES: &[Case] = &[
    case!("picard_umi_aware_mark_duplicates_with_mate_cigar", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("verb_umi_aware_mark_duplicates_with_mate_cigar", "umi-aware-mark-duplicates-with-mate-cigar", "UMI_BAM", "-o", "OUT/marked.bam", "--metrics-file", "OUT/dup.txt", "--umi-metrics-file", "OUT/umi.txt"),
    case!("verb_umi_aware_json", "umi-aware-mark-duplicates-with-mate-cigar", "UMI_BAM", "-o", "OUT/marked.bam", "--metrics-file", "OUT/dup.txt", "--umi-metrics-file", "OUT/umi.txt", "--format", "picard,json"),
    case!("picard_umi_aware_distance_0", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "MAX_EDIT_DISTANCE_TO_JOIN=0", "MOLECULAR_IDENTIFIER_TAG=MI"),
    case!("picard_umi_aware_distance_2", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "MAX_EDIT_DISTANCE_TO_JOIN=2", "MOLECULAR_IDENTIFIER_TAG=MI"),
    case!("picard_umi_aware_mi", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "MOLECULAR_IDENTIFIER_TAG=MI"),
    case!("picard_umi_aware_duplex", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_DUPLEX", "O=OUT/marked.sam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "DUPLEX_UMI=true", "MOLECULAR_IDENTIFIER_TAG=MI"),
    case!("picard_umi_aware_allow_missing", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_MISSING", "O=OUT/marked.sam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "ALLOW_MISSING_UMIS=true", "MOLECULAR_IDENTIFIER_TAG=MI"),
    case!("picard_umi_aware_remove_duplicates", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "REMOVE_DUPLICATES=true"),
    case!("picard_umi_aware_libraries", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_D2", "O=OUT/marked.sam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("chain_umi_aware_insert_size", "chain", "UMI_BAM", "-o", "OUT/s", "+", "umi-aware-mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "--umi-metrics-file", "OUT/umi.txt", "--molecular-identifier-tag", "MI", "+", "insert-size", "+", "write", "OUT/marked.bam"),
    case!("plan_chain_umi_aware", "chain", "UMI_BAM", "--dry-run", "-o", "OUT/s", "+", "umi-aware-mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "--umi-metrics-file", "OUT/umi.txt", "+", "insert-size"),
    case!("error_umi_aware_missing_umi", "UmiAwareMarkDuplicatesWithMateCigar", "I=MD", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("error_umi_aware_no_umi_metrics", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt"),
    case!("error_umi_aware_illegal_umi", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_F1", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("error_umi_aware_lengths", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_F3", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("error_umi_aware_two_libraries", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_D", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("error_umi_aware_duplex_form", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_G1", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "DUPLEX_UMI=true"),
    case!("error_umi_aware_no_read_group", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_E", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("error_umi_aware_minimum_distance", "UmiAwareMarkDuplicatesWithMateCigar", "I=UMI_BAM", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt", "MINIMUM_DISTANCE=10"),
    case!("error_umi_aware_queryname", "UmiAwareMarkDuplicatesWithMateCigar", "I=MF_QN", "O=OUT/marked.bam", "M=OUT/dup.txt", "UMI_METRICS=OUT/umi.txt"),
    case!("error_chain_umi_aware_no_umi_metrics_file", "chain", "UMI_BAM", "-o", "OUT/s", "+", "umi-aware-mark-duplicates-with-mate-cigar", "--metrics-file", "OUT/dup.txt", "+", "write", "OUT/marked.bam"),
];

/// `CollectIndependentReplicateMetrics` (wave W25) on tests/data/replicates
/// (tests/data/make_replicate_fixtures.py): the Picard face with the
/// confusion matrix, the verb, the fixtures whose duplicate order differs
/// from coordinate order, `STOP_AFTER` counting sets, `SAMPLE`, an empty
/// VCF, reads without UMIs, a CRAM, the chain tap, and the errors Picard
/// gives (R24 for the exceptions without a sentence of their own).
#[rustfmt::skip]
pub const REPLICATE_CASES: &[Case] = &[
    case!("picard_collect_independent_replicate_metrics", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_SETS_VCF", "O=OUT/irm.txt", "MO=OUT/matrix.txt"),
    case!("verb_independent_replicate", "independent-replicate", "IRM_SETS", "--vcf", "IRM_SETS_VCF", "-o", "OUT/irm.txt", "--matrix-output", "OUT/matrix.txt"),
    case!("verb_independent_replicate_json", "independent-replicate", "IRM_SETS", "--vcf", "IRM_SETS_VCF", "-o", "OUT/irm.txt", "--matrix-output", "OUT/matrix.txt", "--format", "picard,json"),
    case!("picard_irm_order", "CollectIndependentReplicateMetrics", "I=IRM_ORDER", "V=IRM_ORDER_VCF", "O=OUT/irm.txt", "MO=OUT/matrix.txt"),
    case!("picard_irm_stop_after_3", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_SETS_VCF", "O=OUT/irm.txt", "STOP_AFTER=3"),
    case!("picard_irm_sample", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_TWO_VCF", "O=OUT/irm.txt", "SAMPLE=T"),
    case!("picard_irm_empty_vcf", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_EMPTY_VCF", "O=OUT/irm.txt", "MO=OUT/matrix.txt"),
    case!("picard_irm_no_rx", "CollectIndependentReplicateMetrics", "I=IRM_NORX", "V=IRM_SETS_VCF", "O=OUT/irm.txt", "MO=OUT/matrix.txt"),
    case!("picard_irm_cram", "CollectIndependentReplicateMetrics", "I=IRM_SETS_CRAM", "R=IRM_REF", "V=IRM_SETS_VCF", "O=OUT/irm.txt"),
    case!("chain_irm_insert_size", "chain", "IRM_SETS", "-o", "OUT/s", "+", "independent-replicate", "--vcf", "IRM_SETS_VCF", "--matrix-output", "OUT/matrix.txt", "+", "insert-size"),
    case!("error_irm_no_index", "CollectIndependentReplicateMetrics", "I=IRM_NOINDEX", "V=IRM_SETS_VCF", "O=OUT/irm.txt"),
    case!("error_irm_dictionary", "CollectIndependentReplicateMetrics", "I=IRM_DICTLEN", "V=IRM_SETS_VCF", "O=OUT/irm.txt"),
    case!("error_irm_two_samples", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_TWO_VCF", "O=OUT/irm.txt"),
    case!("error_irm_sample_absent", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_TWO_VCF", "O=OUT/irm.txt", "SAMPLE=Q"),
    case!("error_irm_rx_lengths", "CollectIndependentReplicateMetrics", "I=IRM_RXLEN", "V=IRM_SETS_VCF", "O=OUT/irm.txt"),
    case!("error_irm_no_contig", "CollectIndependentReplicateMetrics", "I=IRM_SETS", "V=IRM_NOCONTIG_VCF", "O=OUT/irm.txt"),
    case!("error_irm_no_qual", "CollectIndependentReplicateMetrics", "I=IRM_NOQUAL", "V=IRM_SETS_VCF", "O=OUT/irm.txt"),
    case!("error_chain_irm_queryname", "chain", "IRM_SETS", "-o", "OUT/s", "+", "sort-sam", "--sort-order", "queryname", "+", "independent-replicate", "--vcf", "IRM_SETS_VCF"),
];

/// `ConvertHaplotypeDatabaseToVcf` (wave W26) on tests/data/fingerprint
/// (tests/data/make_fingerprint_fixtures.py): the text map to a plain VCF
/// (with the .idx from ref.fa's .dict) and to a .vcf.gz, the gzip map
/// through the verb, the VCF form, and the errors: no header, two SNPs at
/// one locus, a SNP whose alleles miss the reference, a .bcf name, an
/// indel in the VCF form, the refusal as a chain step.
#[rustfmt::skip]
pub const HAPLOTYPE_MAP_CASES: &[Case] = &[
    case!("picard_convert_haplotype_database_to_vcf", "ConvertHaplotypeDatabaseToVcf", "I=HM_MAP", "R=HM_REF", "O=OUT/map.vcf"),
    case!("picard_convert_haplotype_database_to_vcf_gz", "ConvertHaplotypeDatabaseToVcf", "I=HM_MAP", "R=REF", "O=OUT/map.vcf.gz"),
    case!("verb_convert_haplotype_database_to_vcf", "convert-haplotype-database-to-vcf", "HM_MAP_GZ", "-R", "HM_REF", "-o", "OUT/map.vcf"),
    case!("picard_convert_from_vcf_map", "ConvertHaplotypeDatabaseToVcf", "I=HM_VCF", "R=HM_REF", "O=OUT/map.vcf"),
    case!("error_convert_no_header", "ConvertHaplotypeDatabaseToVcf", "I=HM_NOHEADER", "R=HM_REF", "O=OUT/map.vcf"),
    case!("error_convert_duplicate_locus", "ConvertHaplotypeDatabaseToVcf", "I=HM_DUPLOCUS", "R=HM_REF", "O=OUT/map.vcf"),
    case!("error_convert_ref_mismatch", "ConvertHaplotypeDatabaseToVcf", "I=HM_REFMISMATCH", "R=HM_REF", "O=OUT/map.vcf"),
    case!("error_convert_bcf", "ConvertHaplotypeDatabaseToVcf", "I=HM_MAP", "R=HM_REF", "O=OUT/map.bcf"),
    case!("error_convert_vcf_map_indel", "ConvertHaplotypeDatabaseToVcf", "I=HM_VCF_INDEL", "R=HM_REF", "O=OUT/map.vcf"),
    case!("error_chain_convert_haplotype_database_to_vcf", "chain", "MD", "convert-haplotype-database-to-vcf", "-o", "OUT/r"),
    case!("picard_lift_over_haplotype_map", "LiftOverHaplotypeMap", "I=HM_MAP", "CHAIN=HM_LIFT_CHAIN", "SD=HM_LIFT_DICT", "O=OUT/lifted.txt"),
    case!("picard_lift_over_haplotype_map_all_lifted", "LiftOverHaplotypeMap", "I=HM_MAP", "CHAIN=HM_LIFT_ALL_CHAIN", "SD=HM_LIFT_DICT", "O=OUT/lifted.txt"),
    case!("verb_lift_over_haplotype_map", "lift-over-haplotype-map", "HM_VCF", "--chain", "HM_LIFT_CHAIN", "--sequence-dictionary", "HM_LIFT_DICT", "-o", "OUT/lifted.txt"),
    case!("picard_lift_over_haplotype_map_gz", "LiftOverHaplotypeMap", "I=HM_MAP_GZ", "CHAIN=HM_LIFT_CHAIN", "SD=HM_LIFT_DICT", "O=OUT/lifted.txt.gz"),
    case!("error_lift_split_block", "LiftOverHaplotypeMap", "I=HM_SPLITBLOCK", "CHAIN=HM_LIFT_CHAIN", "SD=HM_LIFT_DICT", "O=OUT/lifted.txt"),
    case!("error_lift_missing_target", "LiftOverHaplotypeMap", "I=HM_MAP", "CHAIN=HM_LIFT_CHAIN", "SD=tests/data/fingerprint/ref.dict", "O=OUT/lifted.txt"),
    case!("error_chain_lift_over_haplotype_map", "chain", "MD", "lift-over-haplotype-map", "-o", "OUT/r"),
];

/// `CheckFingerprint` (wave W26, tool 107) on tests/data/fingerprint
/// (tests/data/make_fingerprint_fixtures.py). Picard orders the read-group
/// rows by a hash of the input's absolute path, so a case whose rows depend
/// on that order (two read groups) would differ between checkouts: every
/// case with rows reads one read group (`p1.bam`), a VCF or
/// `IGNORE_READ_GROUPS=true`.
#[rustfmt::skip]
pub const FINGERPRINT_CASES: &[Case] = &[
    case!("picard_check_fingerprint", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p1"),
    case!("verb_check_fingerprint", "check-fingerprint", "FP_P1", "--genotypes", "FP_PEOPLE", "-H", "HM_MAP", "-o", "OUT/p1"),
    case!("verb_check_fingerprint_json", "check-fingerprint", "FP_P1", "-G", "FP_PEOPLE", "--haplotype-map", "HM_MAP", "--format", "picard,json", "-o", "OUT/p1"),
    case!("picard_check_fingerprint_summary_detail", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "S=OUT/s.txt", "D=OUT/d.txt"),
    case!("picard_check_fingerprint_pl", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE_PL", "H=HM_MAP", "O=OUT/p1"),
    case!("picard_check_fingerprint_ignore_rg", "CheckFingerprint", "I=FP_P0", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p0", "IGNORE_READ_GROUPS=true"),
    case!("picard_check_fingerprint_lod_20", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p1", "LOD=20"),
    case!("picard_check_fingerprint_vcf_input", "CheckFingerprint", "I=FP_PEOPLE", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/v", "OBSERVED_SAMPLE_ALIAS=P1"),
    case!("picard_check_fingerprint_swap", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p1", "EXPECTED_SAMPLE_ALIAS=P0"),
    case!("picard_check_fingerprint_vcf_map", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_VCF", "O=OUT/p1"),
    case!("picard_check_fingerprint_no_valid_checks", "CheckFingerprint", "I=FP_PEOPLE", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/v", "OBSERVED_SAMPLE_ALIAS=P1", "SAMPLE_ALIAS=P2", "EXIT_CODE_WHEN_NO_VALID_CHECKS=3"),
    case!("picard_check_fingerprint_not_found", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p1", "EXPECTED_SAMPLE_ALIAS=S9"),
    case!("picard_check_fingerprint_cram", "CheckFingerprint", "I=FP_P0_CRAM", "R=REF", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p0", "IGNORE_READ_GROUPS=true"),
    case!("chain_check_fingerprint_insert_size", "chain", "FP_P1", "-o", "OUT/c", "+", "check-fingerprint", "--genotypes", "FP_PEOPLE", "-H", "HM_MAP", "+", "insert-size"),
    case!("chain_check_fingerprint_status", "chain", "FP_P1", "-o", "OUT/c", "+", "check-fingerprint", "--genotypes", "FP_PEOPLE", "-H", "HM_MAP", "--expected-sample-alias", "P0", "+", "insert-size"),
    case!("plan_chain_check_fingerprint", "chain", "FP_P1", "--dry-run", "-o", "OUT/c", "+", "check-fingerprint", "--genotypes", "FP_PEOPLE", "-H", "HM_MAP", "+", "insert-size"),
    case!("error_check_fingerprint_no_read_group", "CheckFingerprint", "I=FP_NORG", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p"),
    case!("error_check_fingerprint_queryname", "CheckFingerprint", "I=FP_QUERYNAME", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p"),
    case!("error_check_fingerprint_output_and_summary", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p", "S=OUT/s.txt"),
    case!("error_check_fingerprint_no_output", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP"),
    case!("error_check_fingerprint_observed_with_bam", "CheckFingerprint", "I=FP_P1", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p", "OBSERVED_SAMPLE_ALIAS=P1"),
    case!("error_check_fingerprint_ignore_rg_with_vcf", "CheckFingerprint", "I=FP_PEOPLE", "G=FP_PEOPLE", "H=HM_MAP", "O=OUT/p", "IGNORE_READ_GROUPS=true"),
    case!("error_check_fingerprint_dictionary", "CheckFingerprint", "I=FP_PROBE_IN", "G=FP_PROBE_BADG", "H=FP_PROBE_MAP", "O=OUT/p"),
    case!("error_check_fingerprint_nocontig_vcf", "CheckFingerprint", "I=FP_PROBE_IN", "G=FP_PROBE_NOCONTIG", "H=FP_PROBE_MAP", "O=OUT/p"),
    case!("error_chain_check_fingerprint_vcf_stream", "chain", "FP_PEOPLE", "-o", "OUT/c", "+", "check-fingerprint", "--genotypes", "FP_PEOPLE", "-H", "HM_MAP"),
];

/// `CrosscheckFingerprints` (wave W27, tool 108) on tests/data/fingerprint.
/// Picard orders the rows by a hash of each input's file URI and prints the
/// URI, so every case with rows reads its inputs from [`FIXED_DIR`]
/// (`CC_*`).
#[rustfmt::skip]
pub const CROSSCHECK_CASES: &[Case] = &[
    case!("picard_crosscheck_fingerprints", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("picard_crosscheck_fingerprints_stdout", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "H=HM_MAP"),
    case!("verb_crosscheck_fingerprints", "crosscheck-fingerprints", "CC_P0", "CC_P1", "-H", "HM_MAP", "-o", "OUT/cc.txt"),
    case!("verb_crosscheck_fingerprints_json", "crosscheck-fingerprints", "CC_P0", "CC_P1", "--haplotype-map", "HM_MAP", "--format", "picard,json", "-o", "OUT/cc.txt"),
    case!("picard_crosscheck_by_library", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "H=HM_MAP", "CROSSCHECK_BY=LIBRARY", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_by_sample", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "H=HM_MAP", "CROSSCHECK_BY=SAMPLE", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_by_file", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "H=HM_MAP", "CROSSCHECK_BY=FILE", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_rg20", "CrosscheckFingerprints", "I=CC_RG20", "H=HM_MAP", "CROSSCHECK_BY=READGROUP", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_lanes", "CrosscheckFingerprints", "I=CC_LANES", "H=HM_MAP", "CROSSCHECK_BY=SAMPLE", "O=OUT/cc.txt"),
    case!("picard_crosscheck_nopu", "CrosscheckFingerprints", "I=CC_NOPU", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("picard_crosscheck_vcf", "CrosscheckFingerprints", "I=CC_PEOPLE", "H=HM_MAP", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_second_input", "CrosscheckFingerprints", "I=CC_P0", "SI=CC_PEOPLE", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("picard_crosscheck_all_others", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "SI=CC_PEOPLE_PL", "H=HM_MAP", "CROSSCHECK_MODE=CHECK_ALL_OTHERS", "CROSSCHECK_BY=SAMPLE", "O=OUT/cc.txt"),
    case!("picard_crosscheck_list_file", "CrosscheckFingerprints", "I=CC_LIST", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("picard_crosscheck_sample_map", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "H=HM_MAP", "CROSSCHECK_BY=SAMPLE", "INPUT_SAMPLE_MAP=FP_SAMPLE_MAP", "O=OUT/cc.txt"),
    case!("picard_crosscheck_individual_map", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "H=HM_MAP", "CROSSCHECK_BY=SAMPLE", "SAMPLE_INDIVIDUAL_MAP=FP_INDIVIDUAL_MAP", "O=OUT/cc.txt"),
    case!("picard_crosscheck_errors_only", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "H=HM_MAP", "OUTPUT_ERRORS_ONLY=true", "EXPECT_ALL_GROUPS_TO_MATCH=true", "EXIT_CODE_WHEN_MISMATCH=7", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_empty_rg", "CrosscheckFingerprints", "I=CC_EMPTY", "I=CC_P0", "H=HM_MAP", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_no_valid_checks", "CrosscheckFingerprints", "I=CC_EMPTY", "H=HM_MAP", "O=OUT/cc.txt", "MO=OUT/cc.matrix"),
    case!("picard_crosscheck_allow_duplicates", "CrosscheckFingerprints", "I=CC_DUPS", "I=CC_P1", "H=HM_MAP", "ALLOW_DUPLICATE_READS=true", "O=OUT/cc.txt"),
    case!("picard_crosscheck_threads_4", "CrosscheckFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "I=CC_RG20", "H=HM_MAP", "CROSSCHECK_BY=LIBRARY", "NUM_THREADS=4", "O=OUT/cc.txt"),
    case!("chain_crosscheck_fingerprints_insert_size", "chain", "CC_P0", "-o", "OUT/c", "+", "crosscheck-fingerprints", "-H", "HM_MAP", "--matrix-output", "OUT/c.matrix", "+", "insert-size"),
    case!("plan_chain_crosscheck_fingerprints", "chain", "CC_P0", "--dry-run", "-o", "OUT/c", "+", "crosscheck-fingerprints", "-H", "HM_MAP", "+", "insert-size"),
    case!("error_crosscheck_cram_no_reference", "CrosscheckFingerprints", "I=FP_P0_CRAM", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("error_crosscheck_mo_with_si", "CrosscheckFingerprints", "I=FP_P0", "SI=FP_PEOPLE", "H=HM_MAP", "MO=OUT/m.txt", "O=OUT/cc.txt"),
    case!("error_crosscheck_map_mutex", "CrosscheckFingerprints", "I=FP_P0", "H=HM_MAP", "INPUT_SAMPLE_MAP=FP_SAMPLE_MAP", "INPUT_SAMPLE_FILE_MAP=FP_SAMPLE_FILE_MAP", "O=OUT/cc.txt"),
    case!("error_crosscheck_bad_by", "CrosscheckFingerprints", "I=FP_P0", "H=HM_MAP", "CROSSCHECK_BY=PU", "O=OUT/cc.txt"),
    case!("error_crosscheck_threads_zero", "CrosscheckFingerprints", "I=FP_P0", "H=HM_MAP", "NUM_THREADS=0", "O=OUT/cc.txt"),
    case!("error_crosscheck_sample_map_short", "CrosscheckFingerprints", "I=FP_P0", "H=HM_MAP", "INPUT_SAMPLE_MAP=FP_SAMPLE_MAP_SHORT", "O=OUT/cc.txt"),
    case!("error_crosscheck_sample_map_dup", "CrosscheckFingerprints", "I=FP_P0", "H=HM_MAP", "INPUT_SAMPLE_MAP=FP_SAMPLE_MAP_DUP", "O=OUT/cc.txt"),
    case!("error_crosscheck_require_index", "CrosscheckFingerprints", "I=FP_P0_NOIDX", "H=HM_MAP", "REQUIRE_INDEX_FILES=true", "O=OUT/cc.txt"),
    case!("error_crosscheck_no_sm", "CrosscheckFingerprints", "I=FP_NOSM", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("error_verb_crosscheck_bad_mode", "crosscheck-fingerprints", "FP_P0", "-H", "HM_MAP", "--crosscheck-mode", "BOGUS", "-o", "OUT/cc.txt"),
    case!("error_chain_crosscheck_second_input", "chain", "FP_P0", "-o", "OUT/c", "+", "crosscheck-fingerprints", "-H", "HM_MAP", "--second-input", "FP_PEOPLE"),
    case!("error_chain_crosscheck_vcf_stream", "chain", "FP_PEOPLE", "-o", "OUT/c", "+", "crosscheck-fingerprints", "-H", "HM_MAP"),
];

/// `CrosscheckReadGroupFingerprints` (wave W27, tool 109), the deprecated
/// subclass: read groups by default, the sample or library matrix as
/// OUTPUT, and its own refusals.
#[rustfmt::skip]
pub const CROSSCHECK_RG_CASES: &[Case] = &[
    case!("picard_crosscheck_read_group_fingerprints", "CrosscheckReadGroupFingerprints", "I=CC_RG20", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("verb_crosscheck_read_group_fingerprints", "crosscheck-read-group-fingerprints", "CC_P0", "CC_P1", "-H", "HM_MAP", "-o", "OUT/cc.txt"),
    case!("picard_crosscheck_rg_samples", "CrosscheckReadGroupFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "H=HM_MAP", "CROSSCHECK_SAMPLES=true", "O=OUT/cc.txt"),
    case!("picard_crosscheck_rg_libraries", "CrosscheckReadGroupFingerprints", "I=CC_P0", "I=CC_P1", "I=CC_MIX", "H=HM_MAP", "CROSSCHECK_LIBRARIES=true", "CROSSCHECK_SAMPLES=true", "O=OUT/cc.txt"),
    case!("picard_crosscheck_rg_expect_all", "CrosscheckReadGroupFingerprints", "I=CC_P0", "I=CC_P1", "H=HM_MAP", "EXPECT_ALL_READ_GROUPS_TO_MATCH=true", "O=OUT/cc.txt"),
    case!("chain_crosscheck_read_group_fingerprints", "chain", "CC_P0", "-o", "OUT/c", "+", "crosscheck-read-group-fingerprints", "-H", "HM_MAP", "+", "insert-size"),
    case!("error_crosscheck_rg_by_sample", "CrosscheckReadGroupFingerprints", "I=FP_P0", "H=HM_MAP", "CROSSCHECK_BY=SAMPLE", "O=OUT/cc.txt"),
    case!("error_crosscheck_rg_matrix_output", "CrosscheckReadGroupFingerprints", "I=FP_P0", "H=HM_MAP", "MO=OUT/m.txt", "O=OUT/cc.txt"),
    case!("error_crosscheck_rg_second_input", "CrosscheckReadGroupFingerprints", "I=FP_P0", "SI=FP_P1", "H=HM_MAP", "O=OUT/cc.txt"),
    case!("error_crosscheck_rg_mutex", "CrosscheckReadGroupFingerprints", "I=FP_P0", "H=HM_MAP", "EXPECT_ALL_READ_GROUPS_TO_MATCH=true", "EXPECT_ALL_GROUPS_TO_MATCH=true", "O=OUT/cc.txt"),
];

/// `ExtractFingerprint` and `IdentifyContaminant` (wave W28, tools 111 and
/// 112) on tests/data/fingerprint. `##reference` and `##source` print the
/// absolute reference and `INPUT` as given, so every case with a VCF reads
/// its inputs from [`FIXED_DIR`] (`CC_*`, `EF_*`); `##fileDate` is
/// recorded as `<date>`.
#[rustfmt::skip]
pub const EXTRACT_FINGERPRINT_CASES: &[Case] = &[
    case!("picard_extract_fingerprint", "ExtractFingerprint", "I=CC_P0", "H=HM_MAP", "R=EF_REF", "O=OUT/fp.vcf"),
    case!("picard_extract_fingerprint_gz", "ExtractFingerprint", "I=CC_P0", "H=HM_MAP", "R=EF_REF", "O=OUT/fp.vcf.gz"),
    case!("verb_extract_fingerprint", "extract-fingerprint", "CC_P0", "-H", "HM_MAP", "-R", "EF_REF", "-o", "OUT/fp.vcf"),
    case!("picard_extract_fingerprint_contamination", "ExtractFingerprint", "I=EF_MIX_RATE", "H=HM_MAP", "R=EF_REF", "C=0.2", "O=OUT/fp.vcf"),
    case!("picard_extract_fingerprint_extract_contamination", "ExtractFingerprint", "I=EF_MIX_RATE", "H=HM_MAP", "R=EF_REF", "C=0.2", "EXTRACT_CONTAMINATION=true", "O=OUT/fp.vcf"),
    case!("picard_extract_fingerprint_non_representatives", "ExtractFingerprint", "I=CC_P0", "H=HM_MAP", "R=EF_REF", "EXTRACT_NON_REPRESENTATIVES_TOO=true", "O=OUT/fp.vcf"),
    case!("picard_extract_fingerprint_cap_5", "ExtractFingerprint", "I=EF_DEEP", "H=HM_MAP", "R=EF_REF", "LOCUS_MAX_READS=5", "O=OUT/fp.vcf"),
    case!("picard_extract_fingerprint_alias", "ExtractFingerprint", "I=CC_P0", "H=HM_MAP", "R=EF_REF", "SAMPLE_ALIAS=ZZ", "O=OUT/fp.vcf"),
    case!("picard_extract_fingerprint_3rg", "ExtractFingerprint", "I=EF_MIX_3RG", "H=HM_MAP", "R=EF_REF", "C=0.2", "O=OUT/fp.vcf"),
    case!("picard_identify_contaminant", "IdentifyContaminant", "I=EF_MIX_RATE", "H=HM_MAP", "R=EF_REF", "C=0.2", "O=OUT/ic.vcf"),
    case!("verb_identify_contaminant", "identify-contaminant", "EF_MIX_RATE", "-H", "HM_MAP", "-R", "EF_REF", "--contamination", "0.2", "-o", "OUT/ic.vcf"),
    case!("picard_identify_contaminant_extract_contaminated", "IdentifyContaminant", "I=EF_MIX_RATE", "H=HM_MAP", "R=EF_REF", "C=0.2", "EXTRACT_CONTAMINATED=true", "O=OUT/ic.vcf"),
    case!("chain_extract_fingerprint_insert_size", "chain", "CC_P0", "-R", "EF_REF", "-o", "OUT/c", "+", "extract-fingerprint", "-H", "HM_MAP", "+", "insert-size"),
    case!("plan_chain_extract_fingerprint", "chain", "CC_P0", "--dry-run", "-R", "EF_REF", "-o", "OUT/c", "+", "extract-fingerprint", "-H", "HM_MAP", "+", "insert-size"),
    case!("error_extract_two_samples", "ExtractFingerprint", "I=EF_TWO", "H=HM_MAP", "R=HM_REF", "O=OUT/fp.vcf"),
    case!("error_extract_negative_cap", "ExtractFingerprint", "I=FP_P0", "H=HM_MAP", "R=HM_REF", "LOCUS_MAX_READS=-5", "O=OUT/fp.vcf"),
    case!("error_extract_contamination_range", "ExtractFingerprint", "I=FP_P0", "H=HM_MAP", "R=HM_REF", "C=1.5", "O=OUT/fp.vcf"),
    case!("error_extract_missing_ref_allele", "ExtractFingerprint", "I=FP_P0", "H=EF_NOALLELE_MAP", "R=HM_REF", "O=OUT/fp.vcf"),
    case!("error_extract_dup_snp_name", "ExtractFingerprint", "I=FP_P0", "H=EF_DUP_MAP", "R=HM_REF", "O=OUT/fp.vcf"),
    case!("error_extract_no_dict", "ExtractFingerprint", "I=FP_P0", "H=HM_MAP", "R=REF", "O=OUT/fp.vcf"),
    case!("error_extract_bad_extension", "ExtractFingerprint", "I=FP_P0", "H=HM_MAP", "R=HM_REF", "O=OUT/fp.txt"),
    case!("error_extract_bcf", "ExtractFingerprint", "I=FP_P0", "H=HM_MAP", "R=HM_REF", "O=OUT/fp.bcf"),
    case!("error_identify_cram", "IdentifyContaminant", "I=FP_P0_CRAM", "H=HM_MAP", "R=HM_REF", "O=OUT/ic.vcf"),
    case!("error_identify_non_representatives", "IdentifyContaminant", "I=FP_P0", "H=HM_MAP", "R=HM_REF", "EXTRACT_NON_REPRESENTATIVES_TOO=true", "O=OUT/ic.vcf"),
    case!("error_chain_extract_no_reference", "chain", "FP_P0", "-o", "OUT/c", "+", "extract-fingerprint", "-H", "HM_MAP"),
    case!("error_chain_extract_vcf_stream", "chain", "FP_PEOPLE", "-o", "OUT/c", "+", "extract-fingerprint", "-H", "HM_MAP"),
    case!("error_extract_format_json", "extract-fingerprint", "FP_P0", "-H", "HM_MAP", "-R", "HM_REF", "--format", "picard,json", "-o", "OUT/fp.vcf"),
];

/// `CalculateFingerprintMetrics` (wave W28, tool 113) on
/// tests/data/fingerprint. `SOURCE` prints each input's file URI and the
/// rows follow a hash of it, so every case with rows reads its inputs from
/// [`FIXED_DIR`] (`CC_*`, `EF_*`).
#[rustfmt::skip]
pub const CALCULATE_FINGERPRINT_CASES: &[Case] = &[
    case!("picard_calculate_fingerprint_metrics", "CalculateFingerprintMetrics", "I=CC_P0", "H=HM_MAP", "O=OUT/m.txt"),
    case!("verb_calculate_fingerprint", "calculate-fingerprint", "CC_P0", "-H", "HM_MAP", "-o", "OUT/m.txt"),
    case!("verb_calculate_fingerprint_json", "calculate-fingerprint", "CC_P0", "--haplotype-map", "HM_MAP", "--format", "picard,json", "-o", "OUT/m.txt"),
    case!("picard_calculate_fingerprint_by_sample", "CalculateFingerprintMetrics", "I=EF_MIX_3RG", "H=HM_MAP", "CALCULATE_BY=SAMPLE", "O=OUT/m.txt"),
    case!("picard_calculate_fingerprint_by_file", "CalculateFingerprintMetrics", "I=EF_MIX_3RG", "H=HM_MAP", "CALCULATE_BY=FILE", "O=OUT/m.txt"),
    case!("picard_calculate_fingerprint_by_library", "CalculateFingerprintMetrics", "I=EF_MIX_3RG", "H=HM_MAP", "CALCULATE_BY=LIBRARY", "O=OUT/m.txt"),
    case!("picard_calculate_fingerprint_vcf", "CalculateFingerprintMetrics", "I=CC_PEOPLE", "H=HM_MAP", "O=OUT/m.txt"),
    case!("picard_calculate_fingerprint_two_files", "CalculateFingerprintMetrics", "I=CC_P0", "I=CC_P1", "H=HM_MAP", "CALCULATE_BY=SAMPLE", "O=OUT/m.txt"),
    case!("picard_calculate_fingerprint_number_of_sampling", "CalculateFingerprintMetrics", "I=CC_P0", "H=HM_MAP", "NUMBER_OF_SAMPLING=5", "O=OUT/m.txt"),
    case!("picard_calculate_fingerprint_maf0_block", "CalculateFingerprintMetrics", "I=CC_P0", "H=CF_MAF0", "O=OUT/m.txt"),
    case!("chain_calculate_fingerprint_insert_size", "chain", "CC_P0", "-o", "OUT/c", "+", "calculate-fingerprint", "-H", "HM_MAP", "+", "insert-size"),
    case!("error_calculate_fingerprint_no_input", "CalculateFingerprintMetrics", "H=HM_MAP", "O=OUT/m.txt"),
    case!("error_calculate_fingerprint_empty_sample", "CalculateFingerprintMetrics", "I=CF_EMPTY_PEOPLE", "H=HM_MAP", "O=OUT/m.txt"),
    case!("error_calculate_fingerprint_bad_by", "CalculateFingerprintMetrics", "I=FP_P0", "H=HM_MAP", "CALCULATE_BY=sample", "O=OUT/m.txt"),
    case!("error_calculate_fingerprint_bad_number", "CalculateFingerprintMetrics", "I=FP_P0", "H=HM_MAP", "NUMBER_OF_SAMPLING=abc", "O=OUT/m.txt"),
    case!("error_calculate_fingerprint_cram", "CalculateFingerprintMetrics", "I=FP_P0_CRAM", "H=HM_MAP", "R=HM_REF", "O=OUT/m.txt"),
    case!("error_calculate_fingerprint_mixed_kinds", "CalculateFingerprintMetrics", "I=CC_P0", "I=CC_PEOPLE", "H=HM_MAP", "CALCULATE_BY=SAMPLE", "O=OUT/m.txt"),
    case!("error_chain_calculate_fingerprint_further_input", "chain", "FP_P0", "-o", "OUT/c", "+", "calculate-fingerprint", "-H", "HM_MAP", "--input", "FP_P1"),
    case!("error_chain_calculate_fingerprint_vcf_stream", "chain", "FP_PEOPLE", "-o", "OUT/c", "+", "calculate-fingerprint", "-H", "HM_MAP"),
];

/// `ClusterCrosscheckMetrics` (wave W27, tool 110) on the cluster inputs of
/// tests/data/fingerprint (make_fingerprint_fixtures.py).
#[rustfmt::skip]
pub const CLUSTER_CROSSCHECK_CASES: &[Case] = &[
    case!("picard_cluster_crosscheck_metrics", "ClusterCrosscheckMetrics", "I=CL_CHAIN3", "O=OUT/cl.txt"),
    case!("verb_cluster_crosscheck", "cluster-crosscheck", "CL_CHAIN3", "-o", "OUT/cl.txt"),
    case!("verb_cluster_crosscheck_json", "cluster-crosscheck", "CL_TIES", "--format", "picard,json", "-o", "OUT/cl.txt"),
    case!("picard_cluster_crosscheck_lod_5", "ClusterCrosscheckMetrics", "I=CL_CHAIN3", "LOD=5", "O=OUT/cl.txt"),
    case!("picard_cluster_crosscheck_ties", "ClusterCrosscheckMetrics", "I=CL_TIES", "O=OUT/cl.txt"),
    case!("picard_cluster_crosscheck_names", "ClusterCrosscheckMetrics", "I=CL_NAMES", "O=OUT/cl.txt"),
    case!("picard_cluster_crosscheck_wrap5", "ClusterCrosscheckMetrics", "I=CL_WRAP5", "O=OUT/cl.txt"),
    case!("picard_cluster_crosscheck_clustered_in", "ClusterCrosscheckMetrics", "I=CL_CLUSTERED_IN", "O=OUT/cl.txt"),
    case!("picard_cluster_crosscheck_other_empty", "ClusterCrosscheckMetrics", "I=CL_OTHER_EMPTY", "O=OUT/cl.txt"),
    case!("error_cluster_no_output", "ClusterCrosscheckMetrics", "I=CL_TIES"),
    case!("error_cluster_null_lod", "ClusterCrosscheckMetrics", "I=CL_NULL_LOD", "O=OUT/cl.txt"),
    case!("error_cluster_other_class", "ClusterCrosscheckMetrics", "I=CL_OTHER", "O=OUT/cl.txt"),
    case!("error_cluster_unknown_column", "ClusterCrosscheckMetrics", "I=CL_UNKNOWN_COLUMN", "O=OUT/cl.txt"),
    case!("error_cluster_bad_lod", "ClusterCrosscheckMetrics", "I=CL_TIES", "LOD=abc", "O=OUT/cl.txt"),
    case!("error_chain_cluster_crosscheck", "chain", "FP_P0", "-o", "OUT/c", "+", "cluster-crosscheck"),
];

/// The FASTQ side of `chain` (wave W22, docs/chaining.md section 38): a
/// FASTQ source read by `fastq-to-sam`, `revert-sam` as a transform, the
/// `sam-to-fastq` sinks, and each refusal.
#[rustfmt::skip]
pub const FASTQ_CHAIN_CASES: &[Case] = &[
    case!("chain_fastq_read_level", "chain", "FQ_P1", "-o", "OUT/q", "fastq-to-sam", "--fastq2", "FQ_P2", "--sample-name", "s1", "+", "quality-yield", "+", "mean-quality-by-cycle", "+", "base-distribution-by-cycle", "+", "quality-score-distribution", "+", "write", "OUT/u.bam"),
    case!("chain_fastq_unsorted_short_form", "chain", "FQ_P1_GZ", "fastq-to-sam", "--fastq2", "FQ_P2", "--sample-name", "s1", "--sort-order", "unsorted", "quality-yield", "-o", "OUT/u.bam"),
    case!("chain_fastq_dry_run", "chain", "FQ_SINGLE", "--dry-run", "-o", "OUT/q", "+", "fastq-to-sam", "--sample-name", "s1", "+", "quality-yield"),
    case!("chain_revert_sam", "chain", "MD", "-o", "OUT/s", "+", "revert-sam", "+", "write", "OUT/u.bam"),
    case!("chain_revert_sam_to_fastq", "chain", "REVERT", "revert-sam", "+", "sam-to-fastq", "-o", "OUT/r1.fastq", "--second-end-fastq", "OUT/r2.fastq", "--unpaired-fastq", "OUT/u.fastq"),
    case!("chain_sam_to_fastq_with_tags", "chain", "UBAM", "+", "sam-to-fastq-with-tags", "-o", "OUT/r1.fastq", "--second-end-fastq", "OUT/r2.fastq", "--sequence-tag-group", "CR"),
    case!("chain_sam_to_fastq_per_rg", "chain", "UBAM", "+", "sam-to-fastq", "--output-per-rg", "--rg-tag", "ID", "--output-dir", "OUT"),
    case!("error_chain_fastq_first_step", "chain", "FQ_P1", "-o", "OUT/q", "+", "quality-yield"),
    case!("error_chain_fastq_twice", "chain", "FQ_SINGLE", "-o", "OUT/q", "+", "fastq-to-sam", "--sample-name", "s1", "+", "fastq-to-sam", "--sample-name", "s1"),
    case!("error_chain_fastq_qc", "chain", "FQ_SINGLE", "-o", "OUT/q", "+", "fastq-to-sam", "--sample-name", "s1", "+", "qc"),
    case!("error_chain_fastq_writer_option", "chain", "FQ_SINGLE", "-o", "OUT/q", "+", "fastq-to-sam", "--sample-name", "s1", "--compression-level", "1"),
    case!("error_chain_revert_sam_sanitize", "chain", "MD", "-o", "OUT/s", "+", "revert-sam", "--sanitize"),
    case!("error_chain_revert_sam_by_read_group", "chain", "MD", "-o", "OUT/s", "+", "revert-sam", "--output-by-readgroup"),
    case!("error_chain_bam_to_bfq", "chain", "MD", "-o", "OUT/s", "+", "bam-to-bfq"),
];

/// `MergeVcfs` (wave W18) on tests/data/vcf_gather: the Picard face and the
/// verb, shards given out of order, a list, `COMMENT`, the errors and the
/// chain refusal on both stream kinds.
#[rustfmt::skip]
pub const MERGE_VCFS_CASES: &[Case] = &[
    case!("picard_merge_vcfs", "MergeVcfs", "I=VG_C2", "I=VG_C3", "I=VG_C1", "O=OUT/all.vcf", "COMMENT=merged", "COMMENT=dropped"),
    case!("picard_merge_vcfs_no_index", "MergeVcfs", "I=VG_C1_GZ", "I=VG_C2_GZ", "O=OUT/all.vcf.gz", "CREATE_INDEX=false"),
    case!("verb_merge_vcfs_list", "merge-vcfs", "VG_LIST", "-o", "OUT/all.vcf.gz"),
    case!("verb_merge_vcfs_one", "merge-vcfs", "VG_C1", "-o", "OUT/one.vcf"),
    case!("error_merge_vcfs_missing", "MergeVcfs", "I=VG_C1", "I=tests/data/vcf_gather/absent.vcf", "O=OUT/all.vcf"),
    case!("error_merge_vcfs_contigs", "merge-vcfs", "VG_NOCONTIGS", "VG_C2", "-o", "OUT/all.vcf"),
    case!("error_merge_vcfs_output", "MergeVcfs", "I=VG_C1", "O=OUT/all.txt"),
    case!("error_chain_merge_vcfs", "chain", "VW_CALLS", "merge-vcfs", "-o", "OUT/r"),
    case!("error_chain_merge_vcfs_on_bam", "chain", "MD", "merge-vcfs", "-o", "OUT/r"),
];

/// `FindMendelianViolations` (wave W18, `tests/data/make_mendelian_fixtures.py`):
/// the Picard face, the verb, `VCF_DIR`, the tap of a VCF chain and the errors.
#[rustfmt::skip]
pub const MENDELIAN_CASES: &[Case] = &[
    case!("picard_find_mendelian_violations", "FindMendelianViolations", "I=MV_TRIO_GZ", "TRIOS=MV_FAMILIES", "O=OUT/mv.txt"),
    case!("picard_find_mendelian_violations_vcf_dir", "FindMendelianViolations", "I=MV_TRIO_GZ", "TRIOS=MV_PRESENT", "VCF_DIR=OUT", "MIN_GQ=20", "O=OUT/mv.txt"),
    case!("picard_find_mendelian_violations_founders", "FindMendelianViolations", "I=MV_TRIO", "PED=MV_FOUNDERS", "VCF_DIR=OUT", "O=OUT/mv.txt"),
    case!("verb_find_mendelian_violations", "find-mendelian-violations", "MV_TRIO", "--trios", "MV_PRESENT", "--skip-chroms", "null", "--min-het-fraction", "0.5", "-o", "OUT/mv.txt"),
    case!("error_find_mendelian_violations_sex_chroms", "FindMendelianViolations", "I=MV_TRIO_GZ", "TRIOS=MV_FAMILIES", "MALE_CHROMS=X", "O=OUT/mv.txt"),
    case!("error_find_mendelian_violations_no_pl", "find-mendelian-violations", "MV_NO_PL", "--trios", "MV_FAMILIES", "-o", "OUT/mv.txt"),
    case!("chain_find_mendelian_violations", "chain", "MV_TRIO_GZ", "filter-vcf", "--min-dp", "25", "find-mendelian-violations", "--trios", "MV_FAMILIES", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_find_mendelian_violations_vcf_dir", "chain", "MV_TRIO_GZ", "find-mendelian-violations", "--trios", "MV_FAMILIES", "--vcf-dir", "OUT", "-o", "OUT/r.vcf.gz"),
    case!("error_chain_find_mendelian_violations_on_bam", "chain", "MD", "find-mendelian-violations", "--trios", "MV_FAMILIES", "-o", "OUT/r"),
];

/// `CombineGenotypingArrayVcfs` (wave W18) on tests/data/vcf_combine
/// (tests/data/make_combine_arrays_fixtures.py): the Picard face and the
/// verb, a list file into a `.vcf.gz`, the errors and the chain refusal on
/// both stream kinds.
#[rustfmt::skip]
pub const COMBINE_ARRAYS_CASES: &[Case] = &[
    case!("picard_combine_genotyping_array_vcfs", "CombineGenotypingArrayVcfs", "I=VC_WELL0", "I=VC_WELL1_GZ", "O=OUT/all.vcf"),
    case!("picard_combine_genotyping_array_vcfs_one", "CombineGenotypingArrayVcfs", "I=VC_WELL1", "O=OUT/one.vcf", "CREATE_INDEX=false"),
    case!("verb_combine_genotyping_array_vcfs_list", "combine-genotyping-array-vcfs", "VC_LIST", "-o", "OUT/all.vcf.gz"),
    case!("error_combine_genotyping_array_vcfs_count", "CombineGenotypingArrayVcfs", "I=VC_WELL1", "I=VC_SHORT", "O=OUT/all.vcf"),
    case!("error_combine_genotyping_array_vcfs_sample", "combine-genotyping-array-vcfs", "VC_WELL0", "VC_SHORT", "-o", "OUT/all.vcf"),
    case!("error_combine_genotyping_array_vcfs_contigs", "CombineGenotypingArrayVcfs", "I=VC_NOCONTIGS", "O=OUT/all.vcf.gz"),
    case!("error_combine_genotyping_array_vcfs_output", "CombineGenotypingArrayVcfs", "I=VC_WELL0", "O=OUT/all.txt"),
    case!("error_chain_combine_genotyping_array_vcfs", "chain", "VW_CALLS", "combine-genotyping-array-vcfs", "-o", "OUT/r"),
    case!("error_chain_combine_genotyping_array_vcfs_on_bam", "chain", "MD", "combine-genotyping-array-vcfs", "-o", "OUT/r"),
];

/// `SamFormatConverter` (wave W15): the conversions by the name of `O`, the
/// verb, and the errors Picard gives or bammetrics adds.
#[rustfmt::skip]
pub const SAM_FORMAT_CONVERTER_CASES: &[Case] = &[
    case!("picard_sam_format_converter_bam_to_sam", "SamFormatConverter", "I=MD", "O=OUT/converted.sam", "CREATE_MD5_FILE=true"),
    case!("picard_sam_format_converter_sam_to_bam", "SamFormatConverter", "I=MD_SAM", "O=OUT/converted.bam", "CREATE_INDEX=true", "VALIDATION_STRINGENCY=SILENT"),
    case!("picard_sam_format_converter_cram_to_sam", "SamFormatConverter", "I=IS_CRAM", "R=REF", "O=OUT/converted.sam"),
    case!("verb_sam_format_converter_sam_to_cram", "sam-format-converter", "MD_SAM", "-R", "REF", "-o", "OUT/converted.cram", "--validation-stringency", "SILENT", "--create-md5-file"),
    // Any name but .sam and .cram is a BAM, as in htsjdk.
    case!("verb_sam_format_converter_other_name", "sam-format-converter", "MD", "-o", "OUT/converted.txt", "--max-records-in-ram", "1"),
    case!("error_sam_format_converter_index_queryname", "SamFormatConverter", "I=DM", "O=OUT/converted.bam", "CREATE_INDEX=true"),
    case!("error_sam_format_converter_cram_no_reference", "SamFormatConverter", "I=MD", "O=OUT/converted.cram"),
    case!("error_sam_format_converter_cram_index", "SamFormatConverter", "I=MD", "O=OUT/converted.cram", "R=REF", "CREATE_INDEX=true"),
    case!("error_sam_format_converter_output_is_input", "SamFormatConverter", "I=MD", "O=MD"),
    case!("error_verb_sam_format_converter_output_is_input", "sam-format-converter", "MD", "-o", "MD"),
    case!("error_sam_format_converter_assume_sorted", "SamFormatConverter", "I=MD", "O=OUT/converted.sam", "ASSUME_SORTED=true"),
    case!("error_chain_sam_format_converter", "chain", "MD", "+", "sam-format-converter"),
];

/// Wave W15: `CompareSAMs` on the three fixtures of
/// tests/data/make_compare_sams_fixtures.py, a CRAM against its BAM, SAM
/// text against its BAM and two sort orders; `CheckTerminatorBlock` on a
/// whole BAM, one without its end-of-file block, a cut one, a CRAM and two
/// bgzip files. The Picard faces, the verbs and the errors.
#[rustfmt::skip]
pub const COMPARE_TERMINATOR_CASES: &[Case] = &[
    case!("picard_compare_sams", "CompareSAMs", "CSL", "CSR", "O=OUT/compared.txt"),
    case!("picard_compare_sams_lenient", "CompareSAMs", "CSL", "CSR", "O=OUT/compared.txt", "LENIENT_HEADER=true", "LENIENT_DUP=true", "LENIENT_LOW_MQ_ALIGNMENT=true", "LENIENT_UNKNOWN_MQ_ALIGNMENT=true", "COMPARE_MQ=true"),
    case!("picard_compare_sams_stdout", "CompareSAMs", "CSL", "CSO"),
    case!("picard_compare_sams_new_syntax", "CompareSAMs", "-O", "OUT/compared.txt", "CSO", "--LOW_MQ_THRESHOLD", "2", "CSL", "--LENIENT_LOW_MQ_ALIGNMENT"),
    // A flag takes the next word only when it is true or false: here it is a file.
    case!("picard_compare_sams_flag_first", "CompareSAMs", "--LENIENT_DUP", "CSL", "CSR", "-O", "OUT/compared.txt", "--LENIENT_HEADER", "True"),
    case!("picard_compare_sams_cram", "CompareSAMs", "IS", "IS_CRAM", "R=REF", "O=OUT/compared.txt", "COMPARE_MQ=true"),
    case!("picard_compare_sams_queryname", "CompareSAMs", "DM", "DM", "O=OUT/compared.txt"),
    case!("picard_compare_sams_sort_orders", "CompareSAMs", "MD", "DM"),
    case!("verb_compare_s_a_ms", "compare-s-a-ms", "CSL", "CSR", "-o", "OUT/compared.txt"),
    case!("verb_compare_s_a_ms_json", "compare-s-a-ms", "CSL", "CSR", "--lenient-header", "--lenient-dup", "--lenient-low-mq-alignment", "--lenient-unknown-mq-alignment", "--compare-mq", "--format", "json"),
    case!("verb_compare_s_a_ms_sam_quiet", "compare-s-a-ms", "MD_SAM", "MD", "-q", "--lenient-dup", "--max-records-in-ram", "2"),
    case!("error_compare_sams_one_input", "CompareSAMs", "CSL", "O=OUT/compared.txt"),
    case!("error_compare_sams_input_by_name", "CompareSAMs", "I=CSL", "I=CSR"),
    case!("error_compare_sams_threshold", "CompareSAMs", "CSL", "CSR", "LOW_MQ_THRESHOLD=null"),
    case!("error_compare_sams_missing", "CompareSAMs", "CSL", "tests/data/nope.bam", "O=OUT/compared.txt"),
    case!("error_verb_compare_s_a_ms_output_is_input", "compare-s-a-ms", "CSL", "CSR", "-o", "CSL"),
    case!("picard_check_terminator_block", "CheckTerminatorBlock", "I=IS"),
    case!("picard_check_terminator_block_no_eof", "CheckTerminatorBlock", "I=NO_EOF"),
    case!("picard_check_terminator_block_cut", "CheckTerminatorBlock", "I=CUT", "VALIDATION_STRINGENCY=SILENT"),
    case!("picard_check_terminator_block_cram", "CheckTerminatorBlock", "I=IS_CRAM"),
    case!("verb_check_terminator_block", "check-terminator-block", "IS"),
    case!("verb_check_terminator_block_cut_json", "check-terminator-block", "CUT", "--format", "json"),
    case!("verb_check_terminator_block_output", "check-terminator-block", "NO_EOF", "-o", "OUT/end.txt"),
    case!("verb_check_terminator_block_bgzip_vcf", "check-terminator-block", "AVCF"),
    case!("verb_check_terminator_block_bgzip_bed", "check-terminator-block", "BED_BGZ", "--format", "tsv"),
    case!("error_check_terminator_block_missing", "CheckTerminatorBlock", "I=tests/data/nope.bam"),
    case!("error_check_terminator_block_output", "CheckTerminatorBlock", "I=IS", "O=OUT/end.txt"),
    case!("error_verb_check_terminator_block_directory", "check-terminator-block", "tests/data"),
    case!("error_verb_check_terminator_block_stdin", "check-terminator-block", "-"),
];

/// `ValidateSamFile` (wave W31, tool 114) on tests/data/validate_sam: the
/// Picard face in both modes and with `O=`, the index check of a BAM with a
/// `.bai` beside it (`insert_size.bam`), a CRAM against its reference, the
/// stop at `MAX_OUTPUT`, the options that must agree, an exception (exit 255,
/// no file), the verb and its refusals.
#[rustfmt::skip]
pub const VALIDATE_SAM_CASES: &[Case] = &[
    case!("picard_validate_sam_file", "ValidateSamFile", "I=MD"),
    case!("picard_validate_sam_file_summary", "ValidateSamFile", "I=tests/data/validate_sam/flag_all_unpaired_bits.bam", "MODE=SUMMARY"),
    case!("picard_validate_sam_file_output", "ValidateSamFile", "I=tests/data/validate_sam/flag_all_unpaired_bits.bam", "O=OUT/validate.txt"),
    case!("picard_validate_sam_file_max_output", "ValidateSamFile", "I=tests/data/validate_sam/flag_all_unpaired_bits.bam", "MAX_OUTPUT=2"),
    case!("picard_validate_sam_file_indexed", "ValidateSamFile", "I=IS"),
    case!("picard_validate_sam_file_index_off", "ValidateSamFile", "I=IS", "VALIDATE_INDEX=false", "INDEX_VALIDATION_STRINGENCY=NONE"),
    case!("picard_validate_sam_file_cram", "ValidateSamFile", "I=IS_CRAM", "R=REF"),
    case!("picard_validate_sam_file_ignore", "ValidateSamFile", "I=tests/data/validate_sam/flag_all_unpaired_bits.bam", "IGNORE=INVALID_FLAG_MATE_NEG_STRAND", "IGNORE=INVALID_FLAG_MATE_UNMAPPED", "IGNORE_WARNINGS=true", "MODE=SUMMARY"),
    case!("picard_validate_sam_file_crash", "ValidateSamFile", "I=tests/data/validate_sam/cigar_bad_op_code_with_seq.bam", "O=OUT/validate.txt"),
    case!("error_validate_sam_file_index_options", "ValidateSamFile", "I=IS", "VALIDATE_INDEX=false"),
    case!("error_validate_sam_file_index_options_none", "ValidateSamFile", "I=IS", "INDEX_VALIDATION_STRINGENCY=NONE"),
    case!("error_validate_sam_file_mode", "ValidateSamFile", "I=IS", "MODE=LOUD"),
    case!("verb_validate_sam_file", "validate-sam-file", "tests/data/validate_sam/flag_all_unpaired_bits.bam", "-o", "OUT/validate.txt"),
    case!("verb_validate_sam_file_summary", "validate-sam-file", "tests/data/validate_sam/flag_all_unpaired_bits.bam", "--mode", "SUMMARY"),
    case!("verb_validate_sam_file_cram", "validate-sam-file", "IS_CRAM", "-R", "REF"),
    case!("verb_validate_sam_file_crash", "validate-sam-file", "tests/data/validate_sam/cigar_bad_op_code_with_seq.bam", "-o", "OUT/validate.txt"),
    case!("error_verb_validate_sam_file_format_json", "validate-sam-file", "IS", "--format", "json"),
    case!("error_verb_validate_sam_file_index_options", "validate-sam-file", "IS", "--validate-index", "false"),
    case!("error_chain_validate_sam_file", "chain", "IS", "validate-sam-file"),
];

/// `CollectSamErrorMetrics` (waves W32 and W33, tool 115) on `oxog.bam`
/// against the W31 copy of the reference, which has its `.dict`: the 26
/// default files, a few W33 directives, `FILE_EXTENSION`, the verb with `-o`
/// and with `--format picard,json`, a chain step, and four errors (no `@RG`
/// for `ERROR:READ_GROUP`, a directive that repeats a default's file, a
/// reference without `.dict`, `/ by zero` from `LOCATION_BIN_SIZE=0`).
#[rustfmt::skip]
pub const SAM_ERROR_CASES: &[Case] = &[
    case!("picard_collect_sam_error_metrics", "CollectSamErrorMetrics", "I=OXOG", "R=tests/data/validate_sam/w31/ref_100k.fa", "O=OUT/x"),
    case!("picard_collect_sam_error_metrics_directives", "CollectSamErrorMetrics", "I=OXOG", "R=tests/data/validate_sam/w31/ref_100k.fa", "O=OUT/x", "ERROR_METRICS=null", "ERROR_METRICS=ERROR:GC_CONTENT", "ERROR_METRICS=INDEL_ERROR:INDEL_LENGTH", "ERROR_METRICS=ERROR:READ_GROUP:GC_CONTENT:BINNED_CYCLE"),
    case!("picard_collect_sam_error_metrics_extension", "CollectSamErrorMetrics", "I=OXOG", "R=tests/data/validate_sam/w31/ref_100k.fa", "O=OUT/x", "ERROR_METRICS=null", "ERROR_METRICS=ERROR", "ERROR_METRICS=ERROR:READ_DIRECTION", "FILE_EXTENSION=.txt"),
    case!("verb_sam_error", "sam-error", "OXOG", "-R", "tests/data/validate_sam/w31/ref_100k.fa", "-o", "OUT/x", "--error-metrics", "null", "--error-metrics", "ERROR:PAIR_ORIENTATION", "--error-metrics", "OVERLAPPING_ERROR:READ_ORDINALITY"),
    case!("verb_sam_error_format_json", "sam-error", "OXOG", "-R", "tests/data/validate_sam/w31/ref_100k.fa", "-o", "OUT/x", "--error-metrics", "null", "--error-metrics", "ERROR:MAPPING_QUALITY", "--format", "picard,json"),
    case!("chain_sam_error", "chain", "OXOG", "-R", "tests/data/validate_sam/w31/ref_100k.fa", "-o", "OUT/s", "+", "sam-error", "--error-metrics", "null", "--error-metrics", "ERROR:CYCLE", "--error-metrics", "INDEL_ERROR"),
    case!("error_collect_sam_error_metrics_no_read_group", "CollectSamErrorMetrics", "I=IS", "R=tests/data/validate_sam/w31/ref_100k.fa", "O=OUT/x"),
    case!("error_collect_sam_error_metrics_duplicate_file", "CollectSamErrorMetrics", "I=OXOG", "R=tests/data/validate_sam/w31/ref_100k.fa", "O=OUT/x", "ERROR_METRICS=ERROR"),
    case!("error_collect_sam_error_metrics_no_dict", "CollectSamErrorMetrics", "I=OXOG", "R=REF", "O=OUT/x"),
    case!("error_collect_sam_error_metrics_location_bin_size_zero", "CollectSamErrorMetrics", "I=OXOG", "R=tests/data/validate_sam/w31/ref_100k.fa", "O=OUT/x", "ERROR_METRICS=null", "ERROR_METRICS=ERROR:FLOWCELL_X", "LOCATION_BIN_SIZE=0"),
];

/// `BaitDesigner` (wave W34, tool 116) on tests/data/bait_designer
/// (tests/data/make_bait_designer_fixtures.py): the Picard face with a small
/// pool, Simple, a null primer without Agilent files, the verb, and six
/// errors (CenteredConstrained before the start of c2, as Picard fails on
/// the target at c2:50-60; bad primers, a strategy in the wrong case, targets
/// on an earlier contig, an empty list with the merge, a missing list). No
/// case uses the default directory, which is under the current directory.
#[rustfmt::skip]
pub const BAIT_DESIGNER_CASES: &[Case] = &[
    case!("picard_bait_designer", "BaitDesigner", "T=tests/data/bait_designer/targets.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d", "POOL_SIZE=7"),
    case!("error_bait_designer_centered_contig_start", "BaitDesigner", "T=tests/data/bait_designer/targets.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d", "DESIGN_STRATEGY=CenteredConstrained", "DESIGN_ON_TARGET_STRAND=true", "POOL_SIZE=0"),
    case!("picard_bait_designer_simple", "BaitDesigner", "T=tests/data/bait_designer/targets.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d", "DESIGN_STRATEGY=Simple", "PADDING=30", "MERGE_NEARBY_TARGETS=false", "POOL_SIZE=0"),
    case!("picard_bait_designer_null_primer", "BaitDesigner", "T=tests/data/bait_designer/targets.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d", "LEFT_PRIMER=null", "OUTPUT_AGILENT_FILES=false", "POOL_SIZE=7"),
    case!("verb_bait_designer", "bait-designer", "tests/data/bait_designer/targets.interval_list", "-R", "tests/data/bait_designer/ref.fa", "--design-name", "d", "-o", "OUT/d", "--pool-size", "0"),
    case!("error_bait_designer_primers", "BaitDesigner", "T=tests/data/bait_designer/targets.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d", "LEFT_PRIMER=ACGN", "RIGHT_PRIMER=xx"),
    case!("error_bait_designer_strategy", "BaitDesigner", "T=tests/data/bait_designer/targets.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d", "DESIGN_STRATEGY=fixedoffset"),
    case!("error_bait_designer_reversed", "BaitDesigner", "T=tests/data/bait_designer/reversed.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d"),
    case!("error_bait_designer_empty", "BaitDesigner", "T=tests/data/bait_designer/empty.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d"),
    case!("error_bait_designer_missing_targets", "BaitDesigner", "T=tests/data/bait_designer/nope.interval_list", "R=tests/data/bait_designer/ref.fa", "DESIGN_NAME=d", "O=OUT/d"),
];

/// Wave W34: `CollectQualityYieldMetricsFlow` on the flow fixtures of
/// tests/data/make_flow_fixtures.py: the Picard face with its options and the
/// legacy keys, the verb, a chain tap, and three errors (a record without
/// `RG`, a read group that is not a flow platform, `tp` as `B:C`).
#[rustfmt::skip]
pub const FLOW_CASES: &[Case] = &[
    case!("picard_quality_yield_flow", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/flow.bam", "O=OUT/flow.txt"),
    case!("picard_quality_yield_flow_histogram", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/flow.bam", "O=OUT/flow.txt", "INCLUDE_BQ_HISTOGRAM=true"),
    case!("picard_quality_yield_flow_legacy_keys", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/flow.bam", "O=OUT/flow.txt", "IGNORET0TAG=true", "FILLINGVALUE=0.001"),
    case!("picard_quality_yield_flow_stop_after", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/flow.bam", "O=OUT/flow.txt", "STOP_AFTER=3"),
    case!("verb_quality_yield_flow", "quality-yield-flow", "tests/data/flow/flow.bam", "-o", "OUT/f.txt", "--include-bq-histogram", "--format", "picard,json"),
    case!("chain_quality_yield_flow", "chain", "tests/data/flow/flow.bam", "-o", "OUT/c", "+", "quality-yield-flow"),
    case!("error_quality_yield_flow_no_read_group", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/norg.bam", "O=OUT/flow.txt"),
    case!("error_quality_yield_flow_not_flow", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/illumina.bam", "O=OUT/flow.txt"),
    case!("error_quality_yield_flow_tp_unsigned", "CollectQualityYieldMetricsFlow", "I=tests/data/flow/tpunsigned.bam", "O=OUT/flow.txt"),
];

/// Wave W35: `CollectIlluminaLaneMetrics` on the run folders of
/// tests/data/illumina (Picard's tile metrics of version 2, a synthetic
/// version 3 folder), the verb, and two errors.
#[rustfmt::skip]
pub const ILLUMINA_LANE_CASES: &[Case] = &[
    case!("picard_illumina_lane", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/130321_SL-MAK_0035_FC000000000-A306B", "OUTPUT_DIRECTORY=OUT", "O=x"),
    case!("picard_illumina_lane_tile_run", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/tileRuns/H7BATADXX", "OUTPUT_DIRECTORY=OUT", "O=x", "RS=76T8B76T"),
    case!("picard_illumina_lane_no_rows", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/tileRuns/A67HY", "OUTPUT_DIRECTORY=OUT", "O=x", "RS=8B8B"),
    case!("picard_illumina_lane_extension", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/tileRuns/H7BATADXX", "OUTPUT_DIRECTORY=OUT", "O=x", "RS=76T8B76T", "EXT=txt"),
    case!("picard_illumina_lane_v3", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/synthetic/lane_v3", "OUTPUT_DIRECTORY=OUT", "O=x"),
    case!("picard_illumina_lane_silent", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/missing_phasing", "OUTPUT_DIRECTORY=OUT", "O=x", "VALIDATION_STRINGENCY=SILENT"),
    case!("verb_illumina_lane", "illumina-lane", "tests/data/illumina/tileRuns/H7BATADXX", "-o", "OUT", "--output-prefix", "x"),
    case!("error_illumina_lane_missing_phasing", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/missing_phasing", "OUTPUT_DIRECTORY=OUT", "O=x"),
    case!("error_illumina_lane_no_run_info", "CollectIlluminaLaneMetrics", "RUN_DIRECTORY=tests/data/illumina/25T8B25T", "OUTPUT_DIRECTORY=OUT", "O=x"),
];

/// Wave W35: `CheckIlluminaDirectory` on the BaseCalls directories of
/// tests/data/illumina: BCL lanes, a CBCL lane, the verb, two failed checks
/// run in OUT (their ./errors.count is recorded), and three errors.
#[rustfmt::skip]
pub const CHECK_ILLUMINA_CASES: &[Case] = &[
    case!("picard_check_illumina", "CheckIlluminaDirectory", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "RS=25T8B25T", "L=1"),
    case!("picard_check_illumina_two_lanes", "CheckIlluminaDirectory", "B=tests/data/illumina/25T8B8B25T/Data/Intensities/BaseCalls", "RS=25T8B8B25T", "L=1", "L=2"),
    case!("picard_check_illumina_hiseqx", "CheckIlluminaDirectory", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "RS=25T8B8B25T", "L=1"),
    case!("picard_check_illumina_tiles", "CheckIlluminaDirectory", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "RS=25T8B8B25T", "L=1", "T=1101"),
    case!("picard_check_illumina_cbcl", "CheckIlluminaDirectory", "B=tests/data/illumina/synthetic/cbcl_ok/Data/Intensities/BaseCalls", "RS=12T2B10T", "L=1"),
    case!("verb_check_illumina_directory", "check-illumina-directory", "tests/data/illumina/25T8B8B25T/Data/Intensities/BaseCalls", "--read-structure", "25T8B8B25T", "--lanes", "1"),
    case_in_out!("picard_check_illumina_failed", "CheckIlluminaDirectory", "B=ILLUMINA_GAP", "RS=25T8B25T", "L=1"),
    case_in_out!("picard_check_illumina_failed_data_type", "CheckIlluminaDirectory", "B=ILLUMINA_25T8B25T", "RS=25T8B25T", "L=1", "DT=Barcodes"),
    case!("error_check_illumina_cbcl_size", "CheckIlluminaDirectory", "B=tests/data/illumina/synthetic/cbcl_bad_size/Data/Intensities/BaseCalls", "RS=12T2B10T", "L=1"),
    case!("error_check_illumina_lane_zero", "CheckIlluminaDirectory", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "RS=25T8B25T", "L=0"),
    case!("error_check_illumina_fake_files", "CheckIlluminaDirectory", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "RS=25T8B25T", "L=1", "FAKE_FILES=true"),
];

/// Wave W35: `CollectHiSeqXPfFailMetrics` on the BaseCalls directories of
/// tests/data/illumina: BCL (plain and gzip, run-level and per-tile
/// positions), two lanes, EAMSS, a CBCL lane (every cluster passed the
/// filter), the thread option, the verb with JSON, and the two validation
/// errors.
#[rustfmt::skip]
pub const HISEQX_PF_FAIL_CASES: &[Case] = &[
    case!("picard_hiseqx_pf_fail", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "L=1", "O=OUT/x"),
    case!("picard_hiseqx_pf_fail_detailed", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "P=1"),
    case!("picard_hiseqx_pf_fail_25t8b25t", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "P=1"),
    case!("picard_hiseqx_pf_fail_lane_2", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B8B25T/Data/Intensities/BaseCalls", "L=2", "O=OUT/x", "P=1"),
    case!("picard_hiseqx_pf_fail_cbcl", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/synthetic/cbcl_ok/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "P=1"),
    case!("picard_hiseqx_pf_fail_eamss", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/synthetic/bcl_eamss/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "P=1"),
    case!("picard_hiseqx_pf_fail_num_processors", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "P=1", "NP=2"),
    case!("verb_hi_seq_x_pf_fail", "hi-seq-x-pf-fail", "tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "-o", "OUT/x", "--lane", "1", "--prob-explicit-reads", "1", "--format", "picard,json"),
    case!("error_hiseqx_pf_fail_prob", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "P=2"),
    case!("error_hiseqx_pf_fail_n_cycles", "CollectHiSeqXPfFailMetrics", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "L=1", "O=OUT/x", "N_CYCLES=-1"),
];

/// Wave W36: `ExtractIlluminaBarcodes` on the BaseCalls directories of
/// tests/data/illumina, every tile file in `OUTPUT_DIR=OUT`: a barcode
/// list, `BARCODE` values, two lanes (lane 1 counted twice), gzip BCL, a
/// CBCL lane, gzip tile files, LENIENT_HAMMING with a base quality floor,
/// FREE, the verb with JSON, a tile failure (exit 4) and four errors.
#[rustfmt::skip]
pub const EXTRACT_BARCODES_CASES: &[Case] = &[
    case!("picard_extract_barcodes", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE_FILE=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_values", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", "BARCODE=ACAGGTAT", "BARCODE=TGTAATCA", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_two_lanes", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B8B25T/Data/Intensities/BaseCalls", "L=1", "L=2", "RS=25T8B8B25T", "BARCODE_FILE=tests/data/illumina/barcode_params/25T8B8B25T_dual.txt", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_hiseqx", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls", "L=1", "RS=25T8B8B25T", "BARCODE_FILE=tests/data/illumina/barcode_params/25T8B8B25T_dual.txt", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_cbcl", "ExtractIlluminaBarcodes", "B=tests/data/illumina/151T8B8B151T_cbcl/Data/Intensities/BaseCalls", "L=1", "RS=151T8B8B151T", "BARCODE_FILE=tests/data/illumina/151T8B8B151T_cbcl/Data/Intensities/BaseCalls/barcodeData.1", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_gzip", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE_FILE=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "COMPRESS_OUTPUTS=true", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_lenient", "ExtractIlluminaBarcodes", "B=tests/data/illumina/synthetic/barcode_calls/Data/Intensities/BaseCalls", "L=1", "RS=4T8B8B4T", "BARCODE=ACGTACGTTGCATGCA", "BARCODE=ACGTACCTTGCATGAA", "BARCODE=CATGCATGGTACGTAA", "BARCODE=TTAACCGGAATTCCGG", "MINIMUM_BASE_QUALITY=25", "DISTANCE_MODE=LENIENT_HAMMING", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("picard_extract_barcodes_free", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE_FILE=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "DISTANCE_MODE=FREE", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("verb_extract_illumina_barcodes", "extract-illumina-barcodes", "tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "-o", "OUT/m", "--lane", "1", "--read-structure", "25T8B25T", "--barcode-file", "tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "--output-dir", "OUT", "--format", "picard,json"),
    case!("error_extract_barcodes_tile", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=26T8B25T", "BARCODE_FILE=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("error_extract_barcodes_mutex", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE_FILE=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "BARCODE=CAACTCTC", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("error_extract_barcodes_no_metrics_file", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", "OUTPUT_DIR=OUT"),
    case!("error_extract_barcodes_short_barcode", "ExtractIlluminaBarcodes", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "BARCODE=ACGT", "OUTPUT_DIR=OUT", "M=OUT/m"),
    case!("error_extract_barcodes_low_quality", "ExtractIlluminaBarcodes", "B=tests/data/illumina/synthetic/bcl_low_quality/Data/Intensities/BaseCalls", "L=1", "RS=4T4B4T", "BARCODE=ACGT", "OUTPUT_DIR=OUT", "M=OUT/m"),
];

/// Wave W36: `CollectIlluminaBasecallingMetrics` on the BaseCalls
/// directories of tests/data/illumina, every file at `O=OUT/m`: Picard's
/// test folder with its barcode list (and `BARCODES_DIR`), without a list,
/// a lane with no barcode read, a CBCL lane, hand-written tile files, the
/// verb with JSON, and three errors.
#[rustfmt::skip]
pub const BASECALLING_CASES: &[Case] = &[
    case!("picard_basecalling", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "INPUT=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "O=OUT/m"),
    case!("picard_basecalling_barcodes_dir", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls", "BARCODES_DIR=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/barcodes_dir", "L=1", "RS=25T8B25T", "I=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "O=OUT/m"),
    case!("picard_basecalling_no_input", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "O=OUT/m"),
    case!("picard_basecalling_125T125T", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/125T125T/Data/Intensities/BaseCalls", "L=1", "RS=125T125T", "O=OUT/m"),
    case!("picard_basecalling_cbcl", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/151T8B8B151T_cbcl/Data/Intensities/BaseCalls", "L=1", "RS=151T8B8B151T", "INPUT=tests/data/illumina/151T8B8B151T_cbcl/Data/Intensities/BaseCalls/barcodeData.1", "O=OUT/m"),
    case!("picard_basecalling_barcode_txt", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/synthetic/barcode_txt/Data/Intensities/BaseCalls", "L=1", "RS=4T8B4T", "INPUT=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "O=OUT/m"),
    case!("verb_illumina_basecalling", "illumina-basecalling", "tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls", "-o", "OUT/m", "--lane", "1", "--read-structure", "25T8B25T", "--input", "tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "--format", "picard,json"),
    case!("error_basecalling_no_barcode_name", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/25T8B8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B8B25T", "INPUT=tests/data/illumina/barcode_params/25T8B8B25T.library.params", "O=OUT/m"),
    case!("error_basecalling_no_barcode_files", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/125T125T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "INPUT=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1", "O=OUT/m"),
    case!("error_verb_basecalling_no_output", "illumina-basecalling", "tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls", "--lane", "1", "--read-structure", "25T8B25T"),
    case!("error_basecalling_lane", "CollectIlluminaBasecallingMetrics", "B=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls", "L=3", "RS=25T8B25T", "O=OUT/m"),
];

/// `IlluminaBasecallsToFastq` (wave W37): Picard face, verb, CASAVA 1.8,
/// Illumina names, CBCL, and validation errors.
#[rustfmt::skip]
pub const BASECALLS_TO_FASTQ_CASES: &[Case] = &[
    case!("picard_basecalls_to_fastq_casava", "IlluminaBasecallsToFastq", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "O=OUT/s", "RUN_BARCODE=run15", "MACHINE_NAME=M1", "FLOWCELL_BARCODE=FC1"),
    case!("picard_basecalls_to_fastq_illumina", "IlluminaBasecallsToFastq", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "O=OUT/s", "RUN_BARCODE=run15", "READ_NAME_FORMAT=ILLUMINA", "TILE_LIMIT=1"),
    case!("picard_basecalls_to_fastq_cbcl", "IlluminaBasecallsToFastq", "B=tests/data/illumina/151T8B8B151T_cbcl/Data/Intensities/BaseCalls", "L=1", "RS=151T8B8B151T", "O=OUT/s", "RUN_BARCODE=run15", "READ_NAME_FORMAT=ILLUMINA"),
    case!("verb_illumina_basecalls_to_fastq", "illumina-basecalls-to-fastq", "tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "-o", "OUT/s", "--lane", "1", "--read-structure", "25T8B25T", "--run-barcode", "run15", "--read-name-format", "ILLUMINA", "--tile-limit", "1"),
    case!("error_basecalls_to_fastq_no_machine", "IlluminaBasecallsToFastq", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "O=OUT/s", "RUN_BARCODE=run15"),
    case!("error_basecalls_to_fastq_bad_tile", "IlluminaBasecallsToFastq", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "O=OUT/s", "RUN_BARCODE=run15", "READ_NAME_FORMAT=ILLUMINA", "FIRST_TILE=9999"),
];

/// `IlluminaBasecallsToSam` (wave W37): Picard face, verb, SAM/BAM, molecular
/// indexes, and validation errors.
#[rustfmt::skip]
pub const BASECALLS_TO_SAM_CASES: &[Case] = &[
    case!("picard_basecalls_to_sam", "IlluminaBasecallsToSam", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8S25T", "O=OUT/out.sam", "RUN_BARCODE=run15", "SAMPLE_ALIAS=S1", "SEQUENCING_CENTER=BI", "TILE_LIMIT=1"),
    case!("picard_basecalls_to_sam_mol", "IlluminaBasecallsToSam", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=20T5S4M4M25T", "O=OUT/out.sam", "RUN_BARCODE=run15", "SAMPLE_ALIAS=S1", "SEQUENCING_CENTER=BI", "TILE_LIMIT=1"),
    case!("picard_basecalls_to_sam_unsorted", "IlluminaBasecallsToSam", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8S25T", "O=OUT/out.sam", "RUN_BARCODE=run15", "SAMPLE_ALIAS=S1", "SEQUENCING_CENTER=BI", "SORT=false", "TILE_LIMIT=1"),
    case!("verb_illumina_basecalls_to_sam", "illumina-basecalls-to-sam", "tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "-o", "OUT/out.sam", "--lane", "1", "--read-structure", "25T8S25T", "--run-barcode", "run15", "--sample-alias", "S1", "--sequencing-center", "BI", "--tile-limit", "1"),
    case!("error_basecalls_to_sam_needs_params", "IlluminaBasecallsToSam", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8B25T", "O=OUT/out.sam", "RUN_BARCODE=run15", "SAMPLE_ALIAS=S1", "SEQUENCING_CENTER=BI"),
    case!("error_basecalls_to_sam_bad_tile", "IlluminaBasecallsToSam", "B=tests/data/illumina/25T8B25T/Data/Intensities/BaseCalls", "L=1", "RS=25T8S25T", "O=OUT/out.sam", "RUN_BARCODE=run15", "SAMPLE_ALIAS=S1", "SEQUENCING_CENTER=BI", "FIRST_TILE=9999"),
];

/// Wave W38 array readers: `BpmToNormalizationManifestCsv`, `CompareGtcFiles`,
/// and `CreateExtendedIlluminaManifest` (Picard face, verb face, and errors).
#[rustfmt::skip]
pub const ARRAY_READERS_CASES: &[Case] = &[
    case!("picard_bpm_to_norm_csv", "BpmToNormalizationManifestCsv", "I=tests/data/arrays/w38/chip.bpm", "CF=tests/data/arrays/w38/chip.egt", "O=OUT/chip.bpm.csv"),
    case!("verb_bpm_to_norm_csv", "bpm-to-normalization-manifest-csv", "tests/data/arrays/w38/chip.bpm", "--cluster-file", "tests/data/arrays/w38/chip.egt", "-o", "OUT/chip.bpm.csv"),
    case!("picard_compare_gtc_equal", "CompareGtcFiles", "I=tests/data/arrays/w38/sample_a.gtc", "I=tests/data/arrays/w38/sample_b.gtc", "BPM_FILE=tests/data/arrays/w38/chip.bpm"),
    case!("picard_compare_gtc_differ", "CompareGtcFiles", "I=tests/data/arrays/w38/sample_a.gtc", "I=tests/data/arrays/w38/sample_diff.gtc", "BPM_FILE=tests/data/arrays/w38/chip.bpm"),
    case!("verb_compare_gtc_files", "compare-gtc-files", "tests/data/arrays/w38/sample_a.gtc", "tests/data/arrays/w38/sample_diff.gtc", "--bpm-file", "tests/data/arrays/w38/chip.bpm"),
    case!("picard_create_extended_manifest", "CreateExtendedIlluminaManifest", "I=tests/data/arrays/w38/manifest.csv", "O=OUT/ext.csv", "RF=OUT/report.txt", "BAF=OUT/bad.csv", "CF=tests/data/arrays/w38/chip.egt", "R=tests/data/arrays/w38/b37.fa"),
    case!("verb_create_extended_manifest", "create-extended-illumina-manifest", "tests/data/arrays/w38/manifest.csv", "-o", "OUT/ext.csv", "--report-file", "OUT/report.txt", "--cluster-file", "tests/data/arrays/w38/chip.egt", "-R", "tests/data/arrays/w38/b37.fa"),
    case!("error_compare_gtc_one_input", "CompareGtcFiles", "I=tests/data/arrays/w38/sample_a.gtc", "BPM_FILE=tests/data/arrays/w38/chip.bpm"),
    case!("error_create_extended_manifest_no_egt", "CreateExtendedIlluminaManifest", "I=tests/data/arrays/w38/manifest.csv", "O=OUT/ext.csv", "RF=OUT/report.txt", "R=tests/data/arrays/w38/b37.fa"),
];

/// Wave W39 array VCF and ADPC: `GtcToVcf` and `VcfToAdpc` (Picard face, verb
/// face, and errors).
#[rustfmt::skip]
pub const ARRAY_VCF_ADPC_CASES: &[Case] = &[
    case!("picard_gtc_to_vcf", "GtcToVcf", "I=tests/data/arrays/w39/sample.gtc", "O=OUT/out.vcf", "MANIFEST=tests/data/arrays/w39/chip.extended.csv", "CF=tests/data/arrays/w39/chip.egt", "BPM_FILE=tests/data/arrays/w39/chip.bpm", "R=tests/data/arrays/w39/b37.fa", "SAMPLE_ALIAS=NA12878"),
    case!("verb_gtc_to_vcf", "gtc-to-vcf", "tests/data/arrays/w39/sample.gtc", "-o", "OUT/out.vcf", "--extended-illumina-manifest", "tests/data/arrays/w39/chip.extended.csv", "--cluster-file", "tests/data/arrays/w39/chip.egt", "--bpm-file", "tests/data/arrays/w39/chip.bpm", "-R", "tests/data/arrays/w39/b37.fa", "--sample-alias", "NA12878"),
    case!("picard_vcf_to_adpc", "VcfToAdpc", "VCF=tests/data/arrays/w39/sample.vcf", "O=OUT/out.adpc.bin", "SF=OUT/samples.txt", "NMF=OUT/markers.txt"),
    case!("verb_vcf_to_adpc", "vcf-to-adpc", "tests/data/arrays/w39/sample.vcf", "-o", "OUT/out.adpc.bin", "--samples-file", "OUT/samples.txt", "--num-markers-file", "OUT/markers.txt"),
    case!("error_gtc_to_vcf_bad_ref", "GtcToVcf", "I=tests/data/arrays/w39/sample.gtc", "O=OUT/out.vcf", "MANIFEST=tests/data/arrays/w39/chip.extended.csv", "CF=tests/data/arrays/w39/chip.egt", "BPM_FILE=tests/data/arrays/w39/chip.bpm", "R=tests/data/arrays/w38/b37.fa", "SAMPLE_ALIAS=NA12878"),
    case!("error_vcf_to_adpc_missing_file", "VcfToAdpc", "VCF=tests/data/arrays/w39/nope.vcf", "O=OUT/out.adpc.bin", "SF=OUT/samples.txt", "NMF=OUT/markers.txt"),
];

/// Wave W41: `CollectFastqMetrics` (verb `fastq`) and preset `fastq`.
#[rustfmt::skip]
pub const FASTQ_METRICS_CASES: &[Case] = &[
    case!("picard_fastq_metrics_single", "CollectFastqMetrics", "FASTQ=tests/data/fastq/w41/r1.fastq", "O=OUT/r1.fastq_metrics", "OVERREPRESENTED_PREFIX_LENGTH=40"),
    case!("picard_fastq_metrics_paired", "CollectFastqMetrics", "FASTQ=tests/data/fastq/w41/r1.fastq", "FASTQ2=tests/data/fastq/w41/r2.fastq", "O=OUT/paired.fastq_metrics", "OVERREPRESENTED_OUTPUT=OUT/overrep.txt", "TILE_QUALITY_OUTPUT=OUT/tiles.txt", "OVERREPRESENTED_PREFIX_LENGTH=40"),
    case!("verb_fastq_paired", "fastq", "tests/data/fastq/w41/r1.fastq", "tests/data/fastq/w41/r2.fastq", "-o", "OUT/paired.fastq_metrics", "--overrepresented-prefix-length", "40"),
    case!("error_fastq_missing_file", "CollectFastqMetrics", "FASTQ=tests/data/fastq/w41/nope.fastq", "O=OUT/out.fastq_metrics"),
];

/// Wave W42: `CollectVariantQcMetrics` (`variant-qc`) and
/// `CollectStratifiedConcordanceMetrics` (`stratified-concordance`).
#[rustfmt::skip]
pub const VCF_QC_BENCH_CASES: &[Case] = &[
    case!("picard_variant_qc", "CollectVariantQcMetrics", "I=tests/data/vcf/w42/truth.vcf", "O=OUT/truth.variant_qc"),
    case!("verb_variant_qc", "variant-qc", "tests/data/vcf/w42/truth.vcf", "-o", "OUT/truth.variant_qc"),
    case!("picard_stratified_concordance", "CollectStratifiedConcordanceMetrics", "TV=tests/data/vcf/w42/truth.vcf", "CV=tests/data/vcf/w42/calls.vcf", "R=tests/data/vcf/w42/ref.fa", "L=tests/data/vcf/w42/confident.bed", "O=OUT/conc.txt"),
    case!("verb_stratified_concordance", "stratified-concordance", "tests/data/vcf/w42/truth.vcf", "tests/data/vcf/w42/calls.vcf", "-R", "tests/data/vcf/w42/ref.fa", "-L", "tests/data/vcf/w42/confident.bed", "-o", "OUT/conc.txt"),
    case!("picard_stratified_concordance_haplotype", "CollectStratifiedConcordanceMetrics", "TV=tests/data/vcf/w42/truth.vcf", "CV=tests/data/vcf/w42/calls.vcf", "R=tests/data/vcf/w42/ref.fa", "MATCH_MODE=HAPLOTYPE", "O=OUT/conc_hap.txt"),
    case!("verb_stratified_concordance_haplotype", "stratified-concordance", "tests/data/vcf/w42/truth.vcf", "tests/data/vcf/w42/calls.vcf", "-R", "tests/data/vcf/w42/ref.fa", "--match-mode", "HAPLOTYPE", "-o", "OUT/conc_hap.txt"),
    case!("error_variant_qc_missing", "CollectVariantQcMetrics", "I=tests/data/vcf/w42/nope.vcf", "O=OUT/out.variant_qc"),
];

/// Wave W43: `CollectIdentityMetrics` (`identity`) and
/// `CollectContaminationMetrics` (`contamination`).
#[rustfmt::skip]
pub const IDENTITY_CONTAM_CASES: &[Case] = &[
    case!("picard_identity_metrics", "CollectIdentityMetrics", "I=tests/data/identity/w43/sample_a.bam", "SITES=tests/data/identity/w43/sites.tsv", "SKETCH_OUTPUT=OUT/sample_a.sketch", "O=OUT/sample_a.identity_metrics"),
    case!("verb_identity_metrics", "identity", "tests/data/identity/w43/sample_a.bam", "--sites", "tests/data/identity/w43/sites.tsv", "-o", "OUT/sample_a.identity_metrics"),
    case!("picard_contamination_incomplete", "CollectContaminationMetrics", "I=tests/data/identity/w43/sample_a.bam", "SITES=tests/data/identity/w43/sites.tsv", "O=OUT/sample_a.contamination_metrics"),
    case!("picard_contamination_ok", "CollectContaminationMetrics", "I=tests/data/identity/w43/sample_a.bam", "SITES=tests/data/identity/w43/sites.tsv", "MIN_SITES=10", "O=OUT/sample_a.contamination_metrics"),
    case!("verb_contamination_ok", "contamination", "tests/data/identity/w43/sample_a.bam", "--sites", "tests/data/identity/w43/sites.tsv", "--min-sites", "10", "-o", "OUT/sample_a.contamination_metrics"),
];

/// Wave W44: `CollectRelatednessMetrics` (`relatedness`) and
/// `CollectFragmentMetrics` (`fragment`).
#[rustfmt::skip]
pub const RELATEDNESS_FRAGMENT_CASES: &[Case] = &[
    case!("picard_relatedness_metrics", "CollectRelatednessMetrics", "I=tests/data/relatedness/w44/sample_a.sketch", "I=tests/data/relatedness/w44/sample_b.sketch", "O=OUT/rel.txt"),
    case!("verb_relatedness_metrics", "relatedness", "tests/data/relatedness/w44/sample_a.sketch", "tests/data/relatedness/w44/sample_b.sketch", "-o", "OUT/rel.txt"),
    case!("error_relatedness_dir_refused", "CollectRelatednessMetrics", "I=tests/data/relatedness/w44", "I=tests/data/relatedness/w44/sample_a.sketch", "O=OUT/rel.txt"),
    case!("picard_fragment_metrics", "CollectFragmentMetrics", "I=IS", "END_MOTIF_OUTPUT=OUT/motifs.txt", "O=OUT/frag.txt"),
    case!("verb_fragment_metrics", "fragment", "IS", "--end-motif-output", "OUT/motifs.txt", "-o", "OUT/frag.txt"),
];

/// Wave W45: stateless cohort HTML report (`report --cohort`).
#[rustfmt::skip]
pub const COHORT_REPORT_CASES: &[Case] = &[
    case!("report_cohort_html", "report", "PICARD", "-o", "OUT", "--cohort", "--date", "2026-01-02 03:04:05 UTC"),
];

/// The PDF report (docs/pdf.md) in a binary built with the feature `pdf`:
/// `report --pdf` and `--pdf-only` on the Picard 3.5.0 directory, `qc
/// --report`, both page sizes, and a `--pdf-font` that is no font or no
/// file. A PDF is listed with its page count; a `report` PDF also with its
/// size, since every path it prints is a fixture's (a `qc` PDF prints the
/// `OUT` paths of its metrics files, whose length changes per run).
#[rustfmt::skip]
pub const PDF_CASES: &[Case] = &[
    case!("report_pdf", "report", "PICARD", "-o", "OUT", "--pdf", "--date", "2026-01-02 03:04:05 UTC"),
    case!("report_cohort_pdf", "report", "PICARD", "-o", "OUT", "--cohort", "--pdf", "--date", "2026-01-02 03:04:05 UTC"),
    case!("report_pdf_only_letter", "report", "PICARD", "-o", "OUT", "--pdf-only", "--page-size", "letter", "--preset", "clinical-panel", "--all-plots", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_report_html_pdf", "qc", "IS", "-o", "OUT/sample", "--report", "html,pdf", "--date", "2026-01-02 03:04:05 UTC"),
    case!("qc_report_pdf_clinical_panel", "qc", "IS", "-o", "OUT/sample", "--report", "pdf", "--preset", "clinical-panel", "--panel", "IL", "-R", "REF", "--page-size", "letter", "--date", "2026-01-02 03:04:05 UTC"),
    case!("plan_report_pdf", "plan", "IS", "-o", "OUT/sample", "--report", "pdf"),
    case!("error_report_pdf_font_not_a_font", "report", "PICARD", "-o", "OUT", "--pdf", "--pdf-font", "IL"),
    case!("error_report_pdf_font_missing", "report", "PICARD", "-o", "OUT", "--pdf", "--pdf-font", "tests/data/nope.ttf"),
    case!("error_qc_pdf_font_directory", "qc", "IS", "-o", "OUT/sample", "--report", "pdf", "--pdf-font", "tests/data"),
];

/// The same requests in a binary built without the feature: a usage error
/// that names the feature and the build command, before anything is read.
#[rustfmt::skip]
pub const NO_PDF_CASES: &[Case] = &[
    case!("error_report_pdf_without_feature", "report", "PICARD", "-o", "OUT", "--pdf"),
    case!("error_report_pdf_only_without_feature", "report", "PICARD", "-o", "OUT", "--pdf-only"),
    case!("error_qc_report_pdf_without_feature", "qc", "IS", "-o", "OUT/sample", "--report", "html,pdf"),
];

/// Errors of the PDF options that read the same in either build: the PDF
/// options without a PDF, `--pdf` without a directory, the report options
/// on `chain`.
#[rustfmt::skip]
pub const PDF_OPTION_CASES: &[Case] = &[
    case!("error_report_pdf_no_directory", "report", "--pdf"),
    case!("error_report_pdf_font_without_pdf", "report", "PICARD", "-o", "OUT", "--pdf-font", "REF"),
    case!("error_qc_page_size_without_pdf", "qc", "IS", "-o", "OUT/sample", "--page-size", "letter"),
    case!("error_qc_report_form", "qc", "IS", "-o", "OUT/sample", "--report", "docx"),
    case!("error_chain_report_pdf", "chain", "IS", "--report", "pdf", "+", "insert-size"),
    case!("error_chain_pdf_font", "chain", "IS", "--pdf-font=x.ttf", "+", "insert-size"),
];

/// `doctor` (docs/doctor.md) on the planted defects of `tests/data/doctor`
/// (`tests/data/make_doctor_fixtures.py`), in its three forms, with the
/// reference and sample sheet checks and its usage errors. No fixture there
/// has an index, so no record depends on file times.
#[rustfmt::skip]
pub const DOCTOR_CASES: &[Case] = &[
    case!("doctor_good", "doctor", "tests/data/doctor/good.bam"),
    case!("doctor_good_json", "doctor", "tests/data/doctor/good.bam", "--format", "json"),
    case!("doctor_good_fail_on_warn", "doctor", "tests/data/doctor/good.bam", "--fail-on", "warn", "--records", "50"),
    case!("doctor_sam", "doctor", "tests/data/doctor/good.sam", "--expect-build", "hg38", "--expect-sex", "female"),
    case!("doctor_cut_jsonl", "doctor", "tests/data/doctor/cut.bam", "--format", "jsonl"),
    case!("doctor_no_eof", "doctor", "tests/data/doctor/no_eof.bam"),
    case!("doctor_unsorted", "doctor", "tests/data/doctor/unsorted.bam"),
    case!("doctor_rg_missing", "doctor", "tests/data/doctor/rg_missing.bam"),
    case!("doctor_rg_duplicate_json", "doctor", "tests/data/doctor/rg_duplicate.bam", "--format", "json"),
    case!("doctor_phred64", "doctor", "tests/data/doctor/phred64.bam"),
    case!("doctor_hg19", "doctor", "tests/data/doctor/hg19.bam"),
    case!("doctor_grch38_expect_hg38", "doctor", "tests/data/doctor/grch38.bam", "--expect-build", "hg38"),
    case!("doctor_t2t", "doctor", "tests/data/doctor/t2t.bam", "--expect-build", "T2T-CHM13"),
    case!("doctor_mixed", "doctor", "tests/data/doctor/mixed.bam"),
    case!("doctor_unaligned", "doctor", "tests/data/doctor/unaligned.bam"),
    case!("doctor_cram_no_reference", "doctor", "tests/data/doctor/ref.cram"),
    case!("doctor_cram_reference", "doctor", "tests/data/doctor/ref.cram", "-R", "REF", "--check-md5"),
    case!("doctor_cram_other_reference_json", "doctor", "tests/data/doctor/ref.cram", "-R", "tests/data/doctor/other.fa", "--format", "json"),
    case!("doctor_sheet_agrees", "doctor", "tests/data/doctor/good.bam", "--sample-sheet", "tests/data/doctor/sheet.csv", "--sample", "NA12878"),
    case!("doctor_sheet_disagrees", "doctor", "tests/data/doctor/good.bam", "--sample-sheet", "tests/data/doctor/sheet.tsv", "--sample", "NA12891"),
    case!("doctor_not_a_bam", "doctor", "REF"),
    case!("error_doctor_missing", "doctor", "tests/data/doctor/nope.bam"),
    case!("error_doctor_sample_without_sheet", "doctor", "tests/data/doctor/good.bam", "--sample", "NA12878"),
    case!("error_doctor_build_name", "doctor", "tests/data/doctor/good.bam", "--expect-build", "hg18"),
    case!("error_doctor_reference_missing", "doctor", "tests/data/doctor/good.bam", "-R", "tests/data/nope.fa"),
];

/// The same tools on corpus BAM t1, with its reference and interval lists.
#[rustfmt::skip]
pub const T1_CASES: &[Case] = &[
    case!("t1_picard_insert_size", "CollectInsertSizeMetrics", "I=T1", "O=OUT/insert_size.txt", "LEVEL=LIBRARY"),
    case!("t1_picard_alignment_summary", "CollectAlignmentSummaryMetrics", "I=T1", "O=OUT/alignment_summary.txt", "R=T1_REF"),
    case!("t1_picard_quality_yield", "CollectQualityYieldMetrics", "I=T1", "O=OUT/quality_yield.txt"),
    case!("t1_picard_quality_score_distribution", "QualityScoreDistribution", "I=T1", "O=OUT/qsd.txt"),
    case!("t1_picard_mean_quality_by_cycle", "MeanQualityByCycle", "I=T1", "O=OUT/mqbc.txt"),
    case!("t1_picard_base_distribution_by_cycle", "CollectBaseDistributionByCycle", "I=T1", "O=OUT/bdbc.txt"),
    case!("t1_picard_duplicate_metrics", "CollectDuplicateMetrics", "I=T1", "M=OUT/duplicate_metrics.txt"),
    case!("t1_picard_gc_bias", "CollectGcBiasMetrics", "I=T1", "O=OUT/gc_bias.txt", "S=OUT/gc_bias_summary.txt", "R=T1_REF", "LEVEL=LIBRARY"),
    case!("t1_picard_multiple_metrics", "CollectMultipleMetrics", "I=T1", "O=OUT/sample", "R=T1_REF"),
    case!("t1_picard_library_complexity", "EstimateLibraryComplexity", "I=T1", "O=OUT/library_complexity.txt"),
    case!("t1_picard_hs_metrics", "CollectHsMetrics", "I=T1", "O=OUT/hs_metrics.txt", "BAIT_INTERVALS=T1_BAITS", "TARGET_INTERVALS=T1_TARGETS", "R=T1_REF"),
    case!("t1_insert_size", "insert-size", "T1", "-O", "OUT/insert_size.txt"),
    case!("t1_alignment_summary", "alignment-summary", "T1", "-R", "T1_REF", "-O", "OUT/alignment_summary.txt"),
    case!("t1_quality_yield", "quality-yield", "T1", "-O", "OUT/quality_yield.txt"),
    case!("t1_hs_metrics", "hs-metrics", "T1", "-O", "OUT/hs_metrics.txt", "-R", "T1_REF", "--bait-intervals", "T1_BAITS", "--target-intervals", "T1_TARGETS"),
    case!("t1_collect", "collect", "T1", "-O", "OUT/sample", "-R", "T1_REF", "--hs", "T1_BAITS", "T1_TARGETS"),
    case!("t1_picard_mark_duplicates", "MarkDuplicates", "I=T1", "O=/dev/null", "M=OUT/markdup_metrics.txt"),
    case!("t1_picard_oxog_metrics", "CollectOxoGMetrics", "I=T1", "O=OUT/oxog_metrics.txt", "R=T1_REF", "INTERVALS=T1_BAITS"),
    case!("t1_oxo_g", "oxo-g", "T1", "-R", "T1_REF", "-o", "OUT/oxog_metrics.txt"),
    case!("t1_picard_jumping_library", "CollectJumpingLibraryMetrics", "I=T1", "O=OUT/jumping_library.txt"),
    case!("t1_chain_mark_duplicates", "chain", "T1", "-R", "T1_REF", "-o", "OUT/s", "+", "quality-yield", "+", "mark-duplicates", "+", "alignment-summary", "+", "insert-size", "+", "duplicate-metrics", "+", "write", "/dev/null"),
    case!("t1_chain_taps", "chain", "T1", "-o", "OUT/s", "+", "quality-yield", "+", "alignment-summary", "+", "insert-size", "+", "duplicate-metrics"),
    case!("t1_doctor", "doctor", "T1", "-R", "T1_REF"),
    case!("t1_mt_copy_number", "mt-copy-number", "T1", "-o", "OUT/mt_copy_number.txt"),
    case!("t1_adapter_content", "adapter-content", "T1", "-o", "OUT/adapter_content.txt"),
    case!("t1_duplicate_by_tile", "duplicate-by-tile", "T1", "-o", "OUT/duplicate_by_tile.txt"),
    case!("t1_telomere", "telomere", "T1", "-o", "OUT/telomere.txt"),
    case!("t1_umi_prevalence", "umi-prevalence", "T1", "-o", "OUT/umi_prevalence.txt", "--barcode-tag", "RG", "--filter-unpaired-reads", "false"),
    case!("t1_rrbs", "rrbs", "T1", "-R", "T1_REF", "-o", "OUT/rrbs", "--minimum-read-length", "1000", "--level", "READ_GROUP"),
];

pub fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

/// The binary the cases run: `BAMMETRICS_BIN`, else the one cargo built for
/// this test, else `target/release/bammetrics` (the embed tests).
pub fn binary() -> PathBuf {
    std::env::var_os("BAMMETRICS_BIN").map_or_else(
        || {
            option_env!("CARGO_BIN_EXE_bammetrics")
                .map_or_else(|| root().join("target/release/bammetrics"), PathBuf::from)
        },
        PathBuf::from,
    )
}

/// The directory the [`FIXED_FIXTURES`] are copied to: Picard orders
/// CrosscheckFingerprints' rows by a hash of each input's file URI, which
/// the rows also print, so those cases read their inputs at one absolute
/// path in every checkout.
pub const FIXED_DIR: &str = "/tmp/bammetrics-golden-crosscheck";

/// Fixtures read from [`FIXED_DIR`]: the name, the committed file copied
/// there (its file name kept), or `None` for the list file written there.
pub const FIXED_FIXTURES: &[(&str, Option<&str>)] = &[
    ("CC_P0", Some("tests/data/fingerprint/p0.bam")),
    ("CC_P1", Some("tests/data/fingerprint/p1.bam")),
    ("CC_MIX", Some("tests/data/fingerprint/mix.bam")),
    ("CC_RG20", Some("tests/data/fingerprint/rg20.bam")),
    ("CC_LANES", Some("tests/data/fingerprint/lanes.bam")),
    ("CC_NOPU", Some("tests/data/fingerprint/nopu.bam")),
    ("CC_EMPTY", Some("tests/data/fingerprint/empty_rg.bam")),
    ("CC_DUPS", Some("tests/data/fingerprint/dups.bam")),
    ("CC_PEOPLE", Some("tests/data/fingerprint/people.vcf")),
    (
        "CC_PEOPLE_PL",
        Some("tests/data/fingerprint/people_pl.vcf.gz"),
    ),
    // tests/data/fingerprint/inputs.list with the fixed paths.
    ("CC_LIST", None),
    // The reference of the fingerprint VCFs, its .fai and .dict copied beside it.
    ("EF_REF", Some("tests/data/fingerprint/ref.fa")),
    ("EF_MIX_RATE", Some("tests/data/fingerprint/mix_rate.bam")),
    ("EF_MIX_3RG", Some("tests/data/fingerprint/mix_3rg.bam")),
    ("EF_DEEP", Some("tests/data/fingerprint/deep.bam")),
];

/// Write `bytes` at `path` unless a file of the same bytes is there: under
/// a name of this process, renamed into place, so parallel runs never see
/// half a file.
fn place(path: &Path, bytes: &[u8]) {
    if fs::read(path).is_ok_and(|held| held == bytes) {
        return;
    }
    fs::create_dir_all(FIXED_DIR).expect("fixed fixture directory");
    let partial = path.with_extension(format!("part{}", std::process::id()));
    fs::write(&partial, bytes).expect("fixed fixture copy");
    fs::rename(&partial, path).expect("fixed fixture rename");
}

/// The path of fixed fixture `name`, copied or written there first.
fn fixed(name: &str) -> Option<String> {
    let (_, source) = FIXED_FIXTURES.iter().find(|(n, _)| *n == name)?;
    let target = |source: &str| {
        let file = Path::new(source).file_name().expect("file name");
        Path::new(FIXED_DIR).join(file)
    };
    let copy = |source: &str| {
        let path = target(source);
        place(&path, &fs::read(root().join(source)).expect("fixture"));
        path
    };
    let path = match source {
        Some(source) if name == "EF_REF" => {
            copy("tests/data/fingerprint/ref.fa.fai");
            copy("tests/data/fingerprint/ref.dict");
            copy(source)
        }
        Some(source) => copy(source),
        None => {
            let p0 = copy("tests/data/fingerprint/p0.bam");
            let p1 = copy("tests/data/fingerprint/p1.bam");
            let path = Path::new(FIXED_DIR).join("inputs.list");
            let text = format!("{}\n\n{}\n", p0.display(), p1.display());
            place(&path, text.as_bytes());
            path
        }
    };
    Some(path.display().to_string())
}

/// `arg` with each fixture name (whole, or after a `KEY=`) replaced by its
/// path under `base` (empty for the repository root as working directory),
/// and `OUT` by the case's output directory.
pub fn resolve(arg: &str, out: &str, base: &str) -> String {
    let (key, token) = match arg.split_once('=') {
        Some((k, t)) => (Some(k), t),
        None => (None, arg),
    };
    if let Some(path) = fixed(token) {
        return match key {
            Some(key) => format!("{key}={path}"),
            None => path,
        };
    }
    let path = FIXTURES
        .iter()
        .chain(T1_FIXTURES)
        .find(|(name, _)| *name == token)
        .map_or_else(
            || token.replace("OUT", out),
            |(_, path)| format!("{base}{path}"),
        );
    match key {
        Some(key) => format!("{key}={path}"),
        None => path,
    }
}

/// Run the commands `before` (unrecorded), then `case`, in one output
/// directory, and render the record of `case`.
pub fn record_after(case: &Case, before: &[&[&str]]) -> String {
    let out_dir = std::env::temp_dir().join(format!(
        "bammetrics-golden-{}-{}",
        std::process::id(),
        case.name
    ));
    let _ = fs::remove_dir_all(&out_dir);
    fs::create_dir_all(&out_dir).expect("output directory");
    let out = out_dir.to_str().expect("utf-8 temp dir");
    let (cwd, base) = if case.in_out {
        (out_dir.clone(), format!("{}/", root().display()))
    } else {
        (root(), String::new())
    };
    // The user config file is OUT/bammetrics/config.toml, absent unless the
    // case writes it, so no record depends on the machine's config.
    if let Some(text) = case.config {
        let dir = out_dir.join("bammetrics");
        fs::create_dir_all(dir.join("recipes")).expect("config directory");
        let text = text.replace("ROOT/", &format!("{}/", root().display()));
        fs::write(dir.join("config.toml"), text).expect("config file");
    }
    for earlier in before {
        let argv: Vec<String> = earlier.iter().map(|a| resolve(a, out, &base)).collect();
        let status = Command::new(binary())
            .stdin(Stdio::null())
            .args(&argv)
            .current_dir(&cwd)
            .env("XDG_CONFIG_HOME", &out_dir)
            .env_remove("BAMMETRICS_REFERENCE")
            .output()
            .expect("run bammetrics");
        assert!(status.status.code().is_some(), "{}: a signal", case.name);
    }
    let argv: Vec<String> = case.argv.iter().map(|a| resolve(a, out, &base)).collect();
    // Standard input is /dev/null and standard output a pipe, in any shell,
    // so a case that reads `-` or writes `-o -` records the same bytes everywhere.
    let mut command = Command::new(binary());
    command.stdin(Stdio::null());
    command
        .args(&argv)
        .current_dir(cwd)
        .env("XDG_CONFIG_HOME", &out_dir)
        .env_remove("BAMMETRICS_REFERENCE");
    if case.utc {
        command.env("TZ", "UTC");
    }
    let result = command.output().expect("run bammetrics");
    let mut text = String::from("## argv\n");
    for arg in &argv {
        text.push_str(arg);
        text.push('\n');
    }
    let exit = result
        .status
        .code()
        .map_or("signal".to_owned(), |c| c.to_string());
    text.push_str(&format!("## exit\n{exit}\n## stdout\n"));
    text.push_str(&String::from_utf8_lossy(&result.stdout));
    text.push_str("## stderr\n");
    text.push_str(&String::from_utf8_lossy(&result.stderr));
    text.push_str(&files_text(&out_dir, out, case.argv.first().copied()));
    let _ = fs::remove_dir_all(&out_dir);
    normalize(&text, out)
}

/// Every file under `out_dir` as a `## file NAME` section, sorted by name,
/// in the form the records hold it: a BAM or CRAM as its header and
/// records, a page, PDF or index as a marker. `first` is the first word of
/// the command that wrote them.
pub fn files_text(out_dir: &Path, out: &str, first: Option<&str>) -> String {
    let mut text = String::new();
    let mut files = Vec::new();
    collect_files(out_dir, out_dir, &mut files);
    files.sort();
    // The index of a committed BAM is fixed by that BAM's bytes.
    let wrote_bam = files.iter().any(|(name, _)| name.ends_with(".bam"));
    for (name, path) in files {
        text.push_str(&format!("## file {name}\n"));
        // A report page is about 50 KB of CSS and SVG; its bytes are pinned
        // by the crates/report snapshots and crates/cli/tests/qc.rs.
        if name.ends_with(".html") {
            text.push_str("<page not recorded>\n");
            continue;
        }
        // A PDF is about 250 KB of compressed streams; its bytes are pinned
        // by crates/pdf/tests/pdf.rs (two renders, one result).
        if name.ends_with(".pdf") {
            let bytes = fs::read(&path).expect("read the PDF");
            let pages = page_count(&bytes);
            if first == Some("report") {
                text.push_str(&format!(
                    "<pdf not recorded: {pages} pages, {} bytes>\n",
                    bytes.len()
                ));
            } else {
                text.push_str(&format!("<pdf not recorded: {pages} pages>\n"));
            }
            continue;
        }
        // A BAM is compressed; its header and records are recorded as text.
        // A BAI holds offsets into those compressed bytes.
        if name.ends_with(".bam") {
            text.push_str(&bam_text(&path, None));
            continue;
        }
        // A CRAM, told by its magic whatever its name, is recorded as the
        // BAM is, decoded against the fixtures' reference. A file named
        // `.cram` that holds BAM bytes (`SplitSamByNumberOfReads`, as
        // Picard) is recorded as before.
        if fs::read(&path).is_ok_and(|bytes| bytes.starts_with(b"CRAM")) {
            let reference = root().join("tests/data/ref_100k.fa");
            text.push_str(&bam_text(&path, Some(&reference)));
            continue;
        }
        // A BAM under another name (`SamFormatConverter` writes one for
        // any name but `.sam` and `.cram`, as htsjdk) is recorded as a
        // `.bam` is. The `.cram` names that hold BAM bytes stay as before.
        if !name.ends_with(".cram") && holds_bam(&path) {
            text.push_str(&bam_text(&path, None));
            continue;
        }
        // A BCF 2.1 is recorded as bammetrics' own decode of it: the header
        // text and each record line.
        if name.ends_with(".bcf") {
            text.push_str(&bcf_text(&path));
            continue;
        }
        // A bfq file is one gzip member whose bytes depend on the deflater;
        // it is recorded as its records, inflated and decoded
        // (tests/concordance/test_bam_to_bfq.py holds them to Picard's).
        if name.ends_with(".bfq") {
            text.push_str(&bfq_text(&path));
            continue;
        }
        // A block-compressed VCF is recorded as its text, its .tbi as a
        // line: the index holds offsets into the compressed bytes, and
        // tests/concordance/test_vcf_writer.py holds its queries to Picard's.
        if name.ends_with(".vcf.gz") || name.ends_with(".vcf.bgz") {
            text.push_str(&bgzf_text(&path));
            continue;
        }
        // A gzip FASTQ is recorded inflated: zlib-rs deflates other bytes
        // than Picard's Java zlib, and tests/concordance/test_sam_to_fastq.py
        // holds the inflated text to Picard's. So is a gzip haplotype map
        // (`.txt.gz`, tests/concordance/test_lift_over_haplotype_map.py).
        if [".fastq.gz", ".fq.gz", ".gzip", ".bfq", ".txt.gz"]
            .iter()
            .any(|suffix| name.ends_with(suffix))
        {
            text.push_str("<gzip, inflated>\n");
            text.push_str(&bgzf_text(&path));
            continue;
        }
        // A tribble .idx names the VCF's absolute URI and time;
        // tests/concordance/test_tribble_index.py and crates/cli/tests/
        // vcf_idx.rs hold its other bytes to Picard's.
        if name.ends_with(".tbi") || name.ends_with(".vcf.idx") || name.ends_with(".bcf.idx") {
            text.push_str("<index not recorded>\n");
            continue;
        }
        if name.ends_with(".bai") && wrote_bam {
            text.push_str("<index not recorded>\n");
            continue;
        }
        if name.ends_with(".bai") {
            text.push_str(&hex_lines(&fs::read(path).expect("read the index")));
            continue;
        }
        if name.ends_with(".adpc.bin") {
            text.push_str(&hex_lines(&fs::read(path).expect("read the adpc file")));
            continue;
        }
        // A Parquet file is snappy-compressed; it is recorded decoded. Its
        // size is fixed for `convert` of a committed file; elsewhere the
        // command line and start time it carries vary in length.
        if name.ends_with(".parquet") {
            text.push_str(&parquet_text(&path, first == Some("convert")));
            continue;
        }
        // An XLSX or DOCX carries the run's time and output paths; it is
        // recorded as its parts with those normalized.
        if name.ends_with(".xlsx") || name.ends_with(".docx") {
            text.push_str(&ooxml_text(&fs::read(path).expect("read the zip"), out));
            continue;
        }
        text.push_str(&String::from_utf8_lossy(
            &fs::read(path).expect("read output file"),
        ));
    }
    text
}

/// A BCF as bammetrics reads it: the header text, then each record as the
/// VCF line htsjdk prints for it.
pub fn bcf_text(path: &Path) -> String {
    let mut lines = bammetrics_core::vcf::VcfLines::open(path).expect("open the BCF");
    let mut text = String::new();
    lines
        .header()
        .each_line(&mut |piece| {
            text.push_str(piece);
            Ok(())
        })
        .expect("header text");
    let mut line = String::new();
    while lines.next_line(&mut line).expect("a BCF record") {
        text.push_str(&line);
        text.push('\n');
    }
    text
}

/// The records of a bfq file, inflated: one line per record with the name,
/// the base count and the bytes in hex; the deflated bytes, which are the
/// deflater's, are not recorded.
pub fn bfq_text(path: &Path) -> String {
    use std::io::Read;
    let file = fs::File::open(path).expect("open the bfq file");
    let mut data = Vec::new();
    bammetrics_core::gzip::GzipReader::new(std::io::BufReader::new(file))
        .read_to_end(&mut data)
        .expect("inflate the bfq file");
    let int = |at: usize| {
        usize::try_from(i32::from_le_bytes(data[at..at + 4].try_into().expect("4")))
            .expect("positive")
    };
    let (mut at, mut text) = (0, String::new());
    while at < data.len() {
        let name_length = int(at);
        let name = String::from_utf8_lossy(&data[at + 4..at + 3 + name_length]).into_owned();
        at += 4 + name_length;
        let count = int(at);
        let bytes: String = data[at + 4..at + 4 + count]
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        text.push_str(&format!("{name}\t{count}\t{bytes}\n"));
        at += 4 + count;
    }
    if text.is_empty() {
        text.push_str("<no record>\n");
    }
    text
}

/// The text of a BGZF file, inflated.
pub fn bgzf_text(path: &Path) -> String {
    use std::io::Read;
    let file = fs::File::open(path).expect("open the VCF");
    let mut text = Vec::new();
    bammetrics_core::gzip::GzipReader::new(std::io::BufReader::new(file))
        .read_to_end(&mut text)
        .expect("inflate the VCF");
    String::from_utf8_lossy(&text).into_owned()
}

/// True when the first gzip member of `path` inflates to the BAM magic.
pub fn holds_bam(path: &Path) -> bool {
    use std::io::Read;
    let Ok(file) = fs::File::open(path) else {
        return false;
    };
    let mut magic = Vec::new();
    let _ = bammetrics_core::gzip::GzipReader::new(std::io::BufReader::new(file))
        .take(4)
        .read_to_end(&mut magic);
    magic == b"BAM\x01"
}

/// The pages of a PDF: its `/Type/Page` objects (krilla writes no object
/// streams, so every page dictionary is plain text).
pub fn page_count(pdf: &[u8]) -> usize {
    let marker = b"/Type/Page";
    pdf.windows(marker.len() + 1)
        .filter(|w| w.starts_with(marker) && !w[marker.len()].is_ascii_alphabetic())
        .count()
}

/// A Parquet file as `bammetrics_formats::parquet::describe` prints it,
/// the size replaced by `<size>` unless `sized`.
pub fn parquet_text(path: &Path, sized: bool) -> String {
    let bytes = fs::read(path).expect("read the Parquet file");
    #[cfg(feature = "parquet")]
    let text = bammetrics_formats::parquet::describe(bytes).unwrap_or_else(|e| format!("<{e}>\n"));
    #[cfg(not(feature = "parquet"))]
    let text = format!("parquet {} bytes, not decoded\n", bytes.len());
    match text.split_once(" bytes,") {
        Some((_, rest)) if !sized => format!("parquet <size> bytes,{rest}"),
        _ => text,
    }
}

/// A stored zip (XLSX or DOCX) as text: its size with the output
/// directory and the `Started on` time written as in [`normalize`], then
/// each part, its name and size, and the text of a sheet or the document
/// body. A part that is not a stored entry is recorded as unreadable.
pub fn ooxml_text(bytes: &[u8], out: &str) -> String {
    let u16_at = |i: usize| {
        bytes
            .get(i..i + 2)
            .map(|b| usize::from(u16::from_le_bytes([b[0], b[1]])))
    };
    let u32_at = |i: usize| {
        bytes
            .get(i..i + 4)
            .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
    };
    let mut parts = Vec::new();
    let mut at = 0;
    while u32_at(at) == Some(0x0403_4b50) {
        let (Some(0), Some(size), Some(name_length), Some(extra)) = (
            u16_at(at + 8),
            u32_at(at + 18),
            u16_at(at + 26),
            u16_at(at + 28),
        ) else {
            return "<unreadable zip>\n".to_owned();
        };
        let name = String::from_utf8_lossy(&bytes[at + 30..at + 30 + name_length]).into_owned();
        let start = at + 30 + name_length + extra;
        let Some(data) = bytes.get(start..start + size) else {
            return "<unreadable zip>\n".to_owned();
        };
        parts.push((name, String::from_utf8_lossy(data).into_owned()));
        at = start + size;
    }
    let mut size = bytes.len();
    let mut text = String::new();
    for (name, data) in &parts {
        let normal = normalize_part(data, out);
        size = size + normal.len() - data.len();
        text.push_str(&format!("### part {name} ({} bytes)\n", normal.len()));
        if name.starts_with("xl/worksheets/") || name == "word/document.xml" {
            text.push_str(&normal);
        }
    }
    format!("<zip: {size} bytes, {} parts>\n{text}", parts.len())
}

/// A part's text with `out` as `OUT` and the `Started on` time as `<time>`.
pub fn normalize_part(text: &str, out: &str) -> String {
    let text = text.replace(out, "OUT");
    let mut normal = String::with_capacity(text.len());
    let mut rest = text.as_str();
    while let Some(i) = rest.find("Started on: ") {
        let start = i + "Started on: ".len();
        normal.push_str(&rest[..start]);
        normal.push_str("<time>");
        let end = rest[start..].find('<').map_or(rest.len(), |e| start + e);
        rest = &rest[end..];
    }
    normal.push_str(rest);
    normal
}

/// Bytes as hex, 32 to a line.
pub fn hex_lines(bytes: &[u8]) -> String {
    let mut text = String::new();
    for line in bytes.chunks(32) {
        for byte in line {
            text.push_str(&format!("{byte:02x}"));
        }
        text.push('\n');
    }
    text
}

/// A BAM, or a CRAM on `reference`, as text: its SAM header, then one line
/// per record with the name, flag, reference index, 1-based start and
/// every tag in file order. The bammetrics version in the `@PG` line reads
/// `<version>`.
pub fn bam_text(path: &Path, reference: Option<&Path>) -> String {
    use bammetrics_core::bam_raw::{RawRecord, TagIter, TagValue, header_text};
    let render = |value: &TagValue| match value {
        TagValue::Char(c) => format!("A:{}", char::from(*c)),
        TagValue::Int(v) => format!("i:{v}"),
        TagValue::Float(v) => format!("f:{v}"),
        TagValue::String(s) => format!("Z:{}", String::from_utf8_lossy(s)),
        TagValue::Hex(bytes) => format!("H:{bytes:02X?}"),
        TagValue::Array(subtype, count, _) => format!("B:{}x{count}", char::from(*subtype)),
    };
    let text =
        bammetrics_core::pass::with_record_stream(path, reference, 1, |header, reader, _| {
            let mut text = header_text(header).map_err(bammetrics_core::Error::Record)?;
            let mut record = RawRecord::default();
            while record
                .read_from(reader)
                .map_err(bammetrics_core::Error::Record)?
            {
                text.push_str(&format!(
                    "{}\t{}\t{}\t{}",
                    String::from_utf8_lossy(record.name()),
                    record.flags(),
                    record.reference_id(),
                    record.alignment_start()
                ));
                for field in TagIter::new(record.tag_bytes()) {
                    let (tag, value) = field.map_err(bammetrics_core::Error::Record)?;
                    text.push_str(&format!(
                        "\t{}:{}",
                        String::from_utf8_lossy(&tag),
                        render(&value)
                    ));
                }
                text.push('\n');
            }
            Ok(text)
        });
    text.unwrap_or_else(|e| format!("<unreadable BAM: {e}>\n"))
        .replace(env!("CARGO_PKG_VERSION"), "<version>")
}

pub fn collect_files(base: &Path, dir: &Path, files: &mut Vec<(String, PathBuf)>) {
    for entry in fs::read_dir(dir).expect("list output directory") {
        let path = entry.expect("directory entry").path();
        if path.is_dir() {
            collect_files(base, &path, files);
        } else {
            let name = path
                .strip_prefix(base)
                .expect("under base")
                .to_string_lossy()
                .into_owned();
            files.push((name, path));
        }
    }
}

/// The record with the output directory written as `OUT`, the repository
/// root as `ROOT` (in an `in_out` case), the binary's
/// file name (clap prints it in usage lines) as `bammetrics`, and the clock
/// header and two manifest fields replaced: the input mtime changes with
/// each checkout, and the argv hash covers the temporary `OUT` path.
pub fn normalize(text: &str, out: &str) -> String {
    let binary = binary();
    let name = binary
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("bammetrics");
    let root = format!("{}/", root().display());
    let text = text
        .replace(out, "OUT")
        .replace(&root, "ROOT/")
        .replace(name, "bammetrics");
    let mut normalized = String::with_capacity(text.len());
    // A chain manifest (schema 2) carries the clock, the run's time and
    // the fingerprints of files whose `INPUT=` and `OUTPUT=` lines name
    // `OUT`, so their size and hash follow the path's length.
    let mut chain_manifest = false;
    let mut output_print = false;
    // The `tools --format json` listing carries the build's version, git
    // commit and cargo features, which differ by commit and by build.
    let listing = text.contains("\"schema\": \"bammetrics.tools/1\"");
    let mut in_features = false;
    for line in text.lines() {
        if in_features {
            in_features = !line.trim_start().starts_with(']');
            continue;
        }
        if listing {
            let trimmed = line.trim_start();
            let indent = &line[..line.len() - trimmed.len()];
            if trimmed.starts_with("\"commit\": ") {
                normalized.push_str(&format!("{indent}\"commit\": \"<commit>\",\n"));
                continue;
            }
            if trimmed.starts_with("\"version\": ") && line.contains(env!("CARGO_PKG_VERSION")) {
                normalized.push_str(&format!("{indent}\"version\": \"<version>\",\n"));
                continue;
            }
            if trimmed == "\"features\": [" {
                normalized.push_str(&format!(
                    "{indent}\"features\": [\n{indent}  \"<features>\"\n{indent}],\n"
                ));
                in_features = true;
                continue;
            }
        }
        if line.starts_with("Generated on: ") {
            normalized.push_str("Generated on: <time>\n");
            continue;
        }
        if line.starts_with("##fileDate=") {
            normalized.push_str("##fileDate=<time>\n");
            continue;
        }
        if line.starts_with("##picardVersion=") {
            normalized.push_str("##picardVersion=<version>\n");
            continue;
        }
        if line.starts_with("## ") {
            chain_manifest = false;
        } else if line.contains("\"schema\": \"bammetrics.manifest/2\"") {
            chain_manifest = true;
        }
        let trimmed = line.trim_start();
        // The fingerprint of a file a qc run wrote (manifest 1): its size
        // and hash hold the output directory and the date.
        if trimmed == "\"print\": {" {
            output_print = true;
        } else if output_print && trimmed.starts_with('}') {
            output_print = false;
        }
        let volatile = [
            "directory",
            "started",
            "seconds",
            "size",
            "edges_hash",
            "options_hash",
        ]
        .into_iter()
        .find(|key| {
            (chain_manifest || (output_print && matches!(*key, "size" | "edges_hash")))
                && trimmed.starts_with(&format!("\"{key}\": "))
        });
        if let Some(key) = volatile {
            let indent = &line[..line.len() - trimmed.len()];
            let comma = if trimmed.ends_with(',') { "," } else { "" };
            normalized.push_str(&format!("{indent}\"{key}\": \"<{key}>\"{comma}\n"));
            continue;
        }
        if line.starts_with("# Started on: ") {
            normalized.push_str("# Started on: <time>");
        } else if line.starts_with("##fileDate=") {
            // The time a fingerprint VCF was written.
            normalized.push_str("##fileDate=<date>");
        } else if line.starts_with("header Started on: ") {
            // The same header in the decoded form of a Parquet file.
            normalized.push_str("header Started on: <time>");
        } else if let Some(indent) = line.strip_suffix(line.trim_start())
            && line.trim_start().starts_with("\"Started on: ")
        {
            // The same header in the `headers` array of the JSON form.
            normalized.push_str(&format!("{indent}\"Started on: <time>\""));
        } else if let Some(rest) = line.strip_prefix("INSERT INTO \"headers\" VALUES (")
            && let Some((position, _)) = rest.split_once(", 'Started on: ")
        {
            // The same header in the `headers` table of the SQL form.
            normalized.push_str(&format!(
                "INSERT INTO \"headers\" VALUES ({position}, 'Started on: <time>');"
            ));
        } else if let Some(indent) = line.strip_suffix(line.trim_start())
            && let Some(key) = ["mtime", "argv_hash"]
                .into_iter()
                .find(|key| line.trim_start().starts_with(&format!("\"{key}\": ")))
        {
            normalized.push_str(&format!("{indent}\"{key}\": \"<{key}>\","));
        } else {
            normalized.push_str(line);
        }
        normalized.push('\n');
    }
    normalized
}

/// The config file of the grammar cases: the fixture reference.
pub const REFERENCE_CONFIG: &str = "reference = \"ROOT/tests/data/ref_100k.fa\"\n";

/// The simpler chain grammar (docs/chaining.md sections 22 to 26): steps
/// without `+`, `-o` naming the result BAM, the config file, the
/// dictionary default, the recipes, and the error of each rule.
#[rustfmt::skip]
pub const CHAIN_GRAMMAR_CASES: &[Case] = &[
    // The owner's example, new form and old form: the same files.
    case_config!("chain_short_form", REFERENCE_CONFIG, "chain", "IS", "reorder-sam", "insert-size", "-o", "OUT/r.bam"),
    case!("chain_short_form_long", "chain", "IS", "-R", "REF", "-o", "OUT/r", "+", "reorder-sam", "--sequence-dictionary", "tests/data/ref_100k.fa.fai", "+", "insert-size", "+", "write", "OUT/r.bam", "--index"),
    case!("chain_bare_steps", "chain", "MD", "mark-duplicates", "--as", "insert-size", "quality-yield", "write", "OUT/m.bam", "--index", "-o", "OUT/s"),
    case!("chain_bare_and_plus", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "--as", "insert-size", "+", "quality-yield", "+", "write", "OUT/m.bam", "--index"),
    case!("chain_result_sam", "chain", "MD", "sort-sam", "--sort-order", "queryname", "insert-size", "-o", "OUT/q.sam"),
    case!("error_chain_bare_misspelled", "chain", "IS", "insert-size", "quality-yeld"),
    case!("error_chain_result_taps_only", "chain", "IS", "insert-size", "-o", "OUT/r.bam"),
    case!("error_chain_result_cram", "chain", "IS", "mark-duplicates", "-o", "OUT/r.cram"),
    // -o r.cram (wave W15): a CRAM against the config file's reference, no index.
    case_config!("chain_result_cram", REFERENCE_CONFIG, "chain", "tests/data/markdup.bam", "mark-duplicates", "insert-size", "-o", "OUT/r.cram"),
    case!("error_chain_result_cram_case", "chain", "IS", "mark-duplicates", "-o", "OUT/r.CRAM"),
    case!("error_chain_override_without_recipe", "chain", "IS", "insert-size", "insert-size.minimum-pct=0.1"),
    // The config file: printed, its errors, its reference on a tool verb.
    case_config!("config_print", "reference = \"ROOT/tests/data/ref_100k.fa\"\nthreads = 2\ntmp_dir = \"tmp\"\nsort_memory = \"4G\"\n", "config"),
    case_config!("config_print_no_config", REFERENCE_CONFIG, "config", "--no-config"),
    case!("config_print_none", "config"),
    case_config!("error_config_unknown_key", "refernce = \"x.fa\"\n", "config"),
    case_config!("error_config_missing_reference", "reference = \"/nowhere/ref.fa\"\n", "chain", "IS", "reorder-sam", "-o", "OUT/r.bam"),
    case_config!("verb_config_reference", REFERENCE_CONFIG, "alignment-summary", "IS", "-o", "OUT/a.txt"),
    case!("error_reorder_sam_no_reference", "chain", "IS", "reorder-sam", "-o", "OUT/r.bam"),
    // Recipes: the list, a plan, each recipe run, their errors.
    case!("recipes_list", "recipes"),
    case!("chain_recipe_plan", "chain", "OXOG", "--recipe", "prep", "-o", "OUT/p.bam", "--dry-run"),
    case!("recipe_prep", "prep", "OXOG", "-o", "OUT/p.bam"),
    case!("recipe_prep_long", "chain", "OXOG", "fix-mate-information", "mark-duplicates", "sort-sam", "--sort-order", "coordinate", "quality-yield", "alignment-summary", "insert-size", "duplicate-metrics", "-o", "OUT/p.bam"),
    case!("recipe_qc_only", "qc-only", "IS", "-o", "OUT/sample"),
    case!("recipe_downsample", "downsample", "OXOG", "-o", "OUT/d.bam", "downsample-sam.probability=0.5"),
    case!("error_recipe_unknown", "chain", "IS", "--recipe", "prp", "-o", "OUT/r.bam"),
    case!("error_recipe_requires", "downsample", "OXOG", "-o", "OUT/d.bam"),
    case!("error_recipe_needs_bam", "prep", "OXOG", "-o", "OUT/s"),
    case!("error_recipe_and_steps", "chain", "IS", "--recipe", "qc-only", "insert-size"),
    case!("error_recipe_bad_override", "qc-only", "IS", "insert-size.minimum-pt=0.1"),
    // The review of the grammar: write and split keep their -o in last
    // place, the errors of the bare form, a stale config reference.
    case!("chain_bare_write_output", "chain", "OXOG", "-o", "OUT/p", "mark-duplicates", "write", "-o", "OUT/x.bam"),
    case!("chain_bare_split_output", "chain", "OXOG", "split-sam-by-library", "-o", "OUT/split", "-v"),
    case!("error_chain_result_sam_upper", "chain", "MD", "mark-duplicates", "-o", "OUT/s.SAM"),
    case!("error_chain_bare_not_a_verb", "chain", "IS", "insert-size", "mark", "-o", "OUT/x"),
    case!("error_chain_bare_source_is_step", "chain", "insert-size", "IS"),
    case!("error_chain_bare_middle_option", "chain", "IS", "insert-size", "-q", "alignment-summary"),
    case!("error_chain_bare_write_option", "chain", "MD", "mark-duplicates", "-o", "OUT/y.bam", "--md5"),
    case!("error_chain_bare_output_twice", "chain", "-o", "OUT/a", "IS", "insert-size", "-o", "OUT/b"),
    case!("chain_transforms_only_note", "chain", "OXOG", "reorder-sam", "-R", "REF", "-o", "OUT/t"),
    case_config!("chain_stale_config_reference", "reference = \"/nowhere/ref.fa\"\n", "chain", "IS", "insert-size", "-o", "OUT/s"),
    case!("recipe_help", "prep", "--help"),
    case!("error_recipe_unknown_override_step", "prep", "OXOG", "-o", "OUT/x.bam", "mark-dups.remove-duplicates=true"),
    case!("error_recipe_override_without_value", "prep", "OXOG", "-o", "OUT/x.bam", "mark-duplicates.remove-duplicates"),
    case!("error_recipe_twice", "chain", "IS", "--recipe=prep", "-o", "OUT/p.bam", "--recipe=qc-only"),
];

/// Wave W14, the materialize fallback (docs/chaining.md, "Materialize"): a
/// tool with neither a stage nor a collector runs on a file of the stream
/// at its position. Metrics tools, the tools that read an index, a tool
/// that writes its own file, SAM text on standard output, a tool that
/// fails after its file, several inputs, the tools that write a BAM, the
/// plan with its disk cost, and the usage errors of a step that hands its
/// BAM on.
#[rustfmt::skip]
pub const MATERIALIZE_CASES: &[Case] = &[
    case!("chain_materialize_metrics", "chain", "MD", "-o", "OUT/s", "+", "add-comments-to-bam", "--comment", "c", "+", "wgs", "-R", "REF", "--coverage-cap", "10", "+", "raw-wgs", "-R", "REF", "--coverage-cap", "10", "+", "library-complexity", "+", "targeted-pcr", "--amplicon-intervals", "IL", "--target-intervals", "IL"),
    case!("chain_materialize_index", "chain", "IS", "-o", "OUT/s", "+", "add-comments-to-bam", "--comment", "c", "+", "bam-index-stats", "+", "index-depth"),
    case!("chain_multiple_metrics", "chain", "MD", "-o", "OUT/s", "+", "add-comments-to-bam", "--comment", "c", "+", "multiple-metrics", "--program", "CollectQualityYieldMetrics"),
    case!("chain_calculate_read_group_checksum", "chain", "ART", "-o", "OUT/s", "+", "add-comments-to-bam", "--comment", "c", "+", "calculate-read-group-checksum"),
    case!("chain_view_sam", "chain", "MD", "+", "sort-sam", "--sort-order", "queryname", "+", "view-sam", "-o", "-"),
    case!("chain_check_duplicate_marking", "chain", "DM", "-o", "OUT/s", "+", "check-duplicate-marking"),
    case!("chain_umi_prevalence", "chain", "UMI", "-o", "OUT/s", "+", "umi-prevalence", "--minimum-mq", "10"),
    case!("chain_jumping_library_inputs", "chain", "OR", "-o", "OUT/s", "+", "jumping-library", "IS", "--tail-limit", "100"),
    case!("chain_merge_sam_files", "chain", "MD", "-o", "OUT/s", "+", "merge-sam-files", "MD", "+", "insert-size"),
    case!("chain_gather_bam_files", "chain", "IS", "-o", "OUT/s", "+", "add-comments-to-bam", "--comment", "c", "+", "gather-bam-files", "NO_READS", "+", "write", "OUT/gathered.bam"),
    case!("chain_position_based_downsample_sam", "chain", "MD", "-o", "OUT/s", "+", "mark-duplicates", "+", "position-based-downsample-sam", "--fraction", "0.5", "+", "write", "OUT/pb.bam"),
    case!("plan_chain_materialize", "chain", "MD", "-o", "OUT/s", "--dry-run", "+", "raw-wgs", "-R", "REF", "+", "add-comments-to-bam", "--comment", "c", "+", "raw-wgs", "-R", "REF", "+", "merge-sam-files", "MD", "+", "insert-size"),
    case!("error_chain_materialize_write_option", "chain", "MD", "-o", "OUT/s", "+", "merge-sam-files", "--create-index"),
    case!("error_chain_materialize_output", "chain", "MD", "-o", "OUT/s", "+", "merge-sam-files", "-o", "OUT/m.bam"),
    case!("error_chain_materialize_input", "chain", "MD", "-o", "OUT/s", "+", "wgs", "-R", "REF", "MD"),
    case!("error_chain_materialize_value", "chain", "MD", "-o", "OUT/s", "+", "add-comments-to-bam", "--comment", "c", "+", "check-duplicate-marking", "--mode", "NOPE"),
    case!("error_chain_materialize_no_index", "chain", "MD", "-o", "OUT/s", "+", "bam-index-stats"),
    case!("error_chain_materialize_index_depth_cram", "chain", "IS_CRAM", "-R", "REF", "-o", "OUT/s", "+", "index-depth"),
    case!("error_chain_materialize_further_input", "chain", "MD", "-o", "OUT/s", "+", "merge-sam-files", "REF", "+", "insert-size"),
    case!("error_chain_materialize_index_is_input", "chain", "IS", "-o", "OUT/s", "+", "bam-index-stats", "+", "write", "IS_BAI"),
    case!("error_chain_multiple_metrics_clash", "chain", "MD", "-o", "OUT/s", "+", "multiple-metrics", "+", "insert-size"),
];

/// The pieces of 0.32.0 together (docs/chaining.md section 32): the short
/// form with `qc`, a recipe with a last qc step, a merge with its further
/// input in the short form, the plans that say how the qc step reads
/// `CollectWgsMetrics`, and the errors.
#[rustfmt::skip]
pub const CHAIN_COMBINED_CASES: &[Case] = &[
    case!("chain_short_form_qc", "chain", "MD", "mark-duplicates", "insert-size", "qc", "--date", "2026-01-01 00:00:00 UTC", "-o", "OUT/r.bam"),
    case!("recipe_prep_qc", "prep", "OXOG", "-o", "OUT/p.bam", "qc", "--date", "2026-01-01 00:00:00 UTC", "--fail-on", "fail"),
    case!("chain_short_form_merge", "chain", "MD", "merge-sam-files", "OXOG", "insert-size", "-o", "OUT/m.bam"),
    case!("chain_plan_qc_wgs_materialized", "chain", "MD", "-R", "REF", "mark-duplicates", "qc", "--preset", "wgs", "-o", "OUT/w", "--dry-run"),
    case!("chain_plan_qc_wgs_written_bam", "chain", "MD", "-R", "REF", "mark-duplicates", "qc", "--preset", "wgs", "-o", "OUT/w.bam", "--dry-run"),
    case!("error_chain_short_form_step_after_qc", "chain", "MD", "mark-duplicates", "qc", "insert-size", "-o", "OUT/r.bam"),
    case!("error_chain_short_form_qc_write_option", "chain", "MD", "mark-duplicates", "qc", "--index", "-o", "OUT/r.bam"),
    case!("error_chain_short_form_resume_stdin", "chain", "-", "mark-duplicates", "-o", "OUT/r.bam", "--resume"),
    case_config!("error_chain_writes_config", "threads = 2\n", "chain", "IS", "+", "insert-size", "-o", "OUT/bammetrics/config.toml"),
];

/// The owner's example with `--resume`, then with an option of
/// `insert-size` changed, and the prep recipe resumed after an option
/// change: the read starts at the BAM `-o` names.
pub const SHORT_RESUME_FIRST: &[&str] = &[
    "chain",
    "IS",
    "-R",
    "REF",
    "reorder-sam",
    "insert-size",
    "-o",
    "OUT/r.bam",
    "--resume",
];

#[rustfmt::skip]
pub const COMBINED_RESUME_CASES: &[Sequence] = &[
    Sequence { name: "chain_short_form_resume_skips", before: &[SHORT_RESUME_FIRST], argv: SHORT_RESUME_FIRST },
    Sequence { name: "chain_short_form_resume_option_change", before: &[SHORT_RESUME_FIRST], argv: &["chain", "IS", "-R", "REF", "reorder-sam", "insert-size", "--minimum-pct", "0.2", "-o", "OUT/r.bam", "--resume"] },
    Sequence { name: "chain_plan_short_form_resume_option_change", before: &[SHORT_RESUME_FIRST], argv: &["chain", "IS", "-R", "REF", "reorder-sam", "insert-size", "--minimum-pct", "0.2", "-o", "OUT/r.bam", "--resume", "--dry-run"] },
    Sequence { name: "recipe_prep_resume_option_change", before: &[&["prep", "OXOG", "-o", "OUT/p.bam", "--resume"]], argv: &["prep", "OXOG", "-o", "OUT/p.bam", "--resume", "insert-size.minimum-pct=0.2"] },
];
/// Every case of every table but the corpus t1 and the PDF tables, which
/// depend on a build or a data set.
pub fn all_cases() -> Vec<&'static Case> {
    [
        FIXTURE_CASES,
        FORMAT_CASES,
        PARQUET_CASES,
        CHAIN_CASES,
        CHAIN_GRAMMAR_CASES,
        PDF_OPTION_CASES,
        DOCTOR_CASES,
        RECORD_EDIT_CASES,
        CLEAN_SAM_CASES,
        SET_NM_CASES,
        READ_GROUP_CASES,
        REVERT_SAM_CASES,
        SPLIT_CASES,
        GATHER_CHECKSUM_CASES,
        SNVQ_UMI_CASES,
        RRBS_CASES,
        ARRAYS_CASES,
        INTERVAL_LIST_TOOLS_CASES,
        INTERVAL_CONVERT_CASES,
        N_RUNS_CASES,
        EXTRACT_CASES,
        NORMALIZE_FASTA_CASES,
        MERGE_REORDER_CASES,
        MATE_FILTER_CASES,
        DOWNSAMPLE_CASES,
        CHAIN_MANIFEST_CASES,
        MATERIALIZE_CASES,
        CHAIN_COMBINED_CASES,
        CRAM_WRITER_CASES,
        SAM_FORMAT_CONVERTER_CASES,
        COMPARE_TERMINATOR_CASES,
        VALIDATE_SAM_CASES,
        SAM_ERROR_CASES,
        BAIT_DESIGNER_CASES,
        FLOW_CASES,
        ILLUMINA_LANE_CASES,
        CHECK_ILLUMINA_CASES,
        HISEQX_PF_FAIL_CASES,
        EXTRACT_BARCODES_CASES,
        BASECALLING_CASES,
        BASECALLS_TO_FASTQ_CASES,
        BASECALLS_TO_SAM_CASES,
        ARRAY_READERS_CASES,
        ARRAY_VCF_ADPC_CASES,
        FASTQ_METRICS_CASES,
        VCF_QC_BENCH_CASES,
        IDENTITY_CONTAM_CASES,
        RELATEDNESS_FRAGMENT_CASES,
        COHORT_REPORT_CASES,
        VCF_WRITER_CASES,
        VCF_TOOLS_CASES,
        FILTER_VCF_CASES,
        FIX_VCF_HEADER_CASES,
        VCF_FORMAT_CONVERTER_CASES,
        VCF_GATHER_CASES,
        SORT_VCF_CASES,
        LIFTOVER_VCF_CASES,
        SORT_GFF_CASES,
        FASTQ_TO_SAM_CASES,
        SAM_TO_FASTQ_CASES,
        BAM_TO_BFQ_CASES,
        MARK_ILLUMINA_ADAPTERS_CASES,
        MERGE_BAM_ALIGNMENT_CASES,
        MATE_CIGAR_CASES,
        UMI_AWARE_CASES,
        REPLICATE_CASES,
        HAPLOTYPE_MAP_CASES,
        FINGERPRINT_CASES,
        CROSSCHECK_CASES,
        CROSSCHECK_RG_CASES,
        CLUSTER_CROSSCHECK_CASES,
        EXTRACT_FINGERPRINT_CASES,
        CALCULATE_FINGERPRINT_CASES,
        MERGE_VCFS_CASES,
        COMBINE_ARRAYS_CASES,
        MENDELIAN_CASES,
        ZCALL_CASES,
        LIFT_OVER_CASES,
    ]
    .into_iter()
    .flatten()
    .collect()
}

/// `MergePedIntoVcf` (wave W18) on tests/data/zcall
/// (tests/data/make_zcall_fixtures.py): the Picard face with both spellings of
/// its options, the verb, the chain transform and its plan, and the errors
/// (a swallowed Picard exception exits 1 here).
#[rustfmt::skip]
pub const ZCALL_CASES: &[Case] = &[
    case!("picard_merge_ped_into_vcf", "MergePedIntoVcf", "ORIGINAL_VCF=ZC_VCF", "PED_FILE=ZC_PED", "MAP_FILE=ZC_MAP", "ZCALL_THRESHOLDS_FILE=ZC_THR", "ZCALL_VERSION=1.0", "O=OUT/z.vcf"),
    case!("picard_merge_ped_into_vcf_gz", "MergePedIntoVcf", "VCF=ZC_VCF_GZ", "PED=ZC_PED", "MAP=ZC_MAP", "ZCALL_T_FILE=ZC_THR", "ZCALL_VERSION=2 beta", "O=OUT/z.vcf.gz"),
    case!("verb_merge_ped_into_vcf", "merge-ped-into-vcf", "ZC_VCF", "-o", "OUT/z.vcf.gz", "--ped-file", "ZC_PED", "--map-file", "ZC_MAP", "--zcall-thresholds-file", "ZC_THR", "--zcall-version", "1.0"),
    case!("error_merge_ped_into_vcf_two_samples", "MergePedIntoVcf", "ORIGINAL_VCF=ZC_TWO", "PED_FILE=ZC_PED", "MAP_FILE=ZC_MAP", "ZCALL_THRESHOLDS_FILE=ZC_THR", "ZCALL_VERSION=1.0", "O=OUT/z.vcf"),
    case!("error_merge_ped_into_vcf_illegal_allele", "merge-ped-into-vcf", "ZC_VCF", "-o", "OUT/z.vcf", "--ped-file", "ZC_BAD_PED", "--map-file", "ZC_MAP", "--zcall-thresholds-file", "ZC_THR", "--zcall-version", "1.0"),
    case!("error_merge_ped_into_vcf_missing_ped", "MergePedIntoVcf", "ORIGINAL_VCF=ZC_VCF", "PED_FILE=tests/data/zcall/none.ped", "MAP_FILE=ZC_MAP", "ZCALL_THRESHOLDS_FILE=ZC_THR", "ZCALL_VERSION=1.0", "O=OUT/z.vcf"),
    case!("error_merge_ped_into_vcf_output_is_input", "MergePedIntoVcf", "ORIGINAL_VCF=ZC_VCF", "PED_FILE=ZC_PED", "MAP_FILE=ZC_MAP", "ZCALL_THRESHOLDS_FILE=ZC_THR", "ZCALL_VERSION=1.0", "O=ZC_VCF"),
    case!("error_merge_ped_into_vcf_missing_option", "merge-ped-into-vcf", "ZC_VCF", "-o", "OUT/z.vcf", "--ped-file", "ZC_PED"),
    case!("chain_vcf_merge_ped", "chain", "ZC_VCF", "merge-ped-into-vcf", "--ped-file", "ZC_PED", "--map-file", "ZC_MAP", "--zcall-thresholds-file", "ZC_THR", "--zcall-version", "1.0", "-o", "OUT/r.vcf.gz"),
    case!("plan_chain_vcf_merge_ped", "chain", "ZC_VCF", "merge-ped-into-vcf", "--ped-file", "ZC_PED", "--map-file", "ZC_MAP", "--zcall-thresholds-file", "ZC_THR", "--zcall-version", "1.0", "variant-calling", "-o", "OUT/r", "--dry-run"),
    case!("error_chain_merge_ped_on_bam", "chain", "MD", "merge-ped-into-vcf", "--ped-file", "ZC_PED", "--map-file", "ZC_MAP", "--zcall-thresholds-file", "ZC_THR", "--zcall-version", "1.0", "-o", "OUT/r"),
];

/// `LiftOverIntervalList` (wave W19) on tests/data/liftover
/// (tests/data/make_liftover_fixtures.py): the Picard face with its log lines
/// and exit 1, the verb, the options, the errors, the refusal as a step.
#[rustfmt::skip]
pub const LIFT_OVER_CASES: &[Case] = &[
    case!("picard_lift_over_interval_list", "LiftOverIntervalList", "I=LO_IN", "O=OUT/lifted.interval_list", "SD=LO_DICT", "CHAIN=LO_CHAIN", "REJECT=OUT/rejected.interval_list"),
    case!("picard_lift_over_interval_list_pct", "LiftOverIntervalList", "I=LO_IN", "O=OUT/lifted.interval_list", "SEQUENCE_DICTIONARY=LO_DICT", "CHAIN=LO_CHAIN", "MIN_LIFTOVER_PCT=0.5", "VERBOSITY=WARNING"),
    case!("verb_lift_over_interval_list", "lift-over-interval-list", "LO_IN", "-o", "OUT/lifted.interval_list", "--sequence-dictionary", "LO_DICT", "--chain", "LO_CHAIN", "--reject", "OUT/rejected.interval_list"),
    case!("verb_lift_over_interval_list_quiet", "lift-over-interval-list", "LO_IN", "-q", "-o", "-", "--sd", "LO_DICT", "--chain", "LO_CHAIN", "--min-liftover-pct", "0"),
    case!("error_lift_over_interval_list_input_output", "LiftOverIntervalList", "I=LO_IN", "O=LO_IN", "SD=LO_DICT", "CHAIN=LO_CHAIN"),
    case!("error_lift_over_interval_list_missing_contig", "LiftOverIntervalList", "I=LO_IN", "O=OUT/lifted.interval_list", "SD=LO_DICT", "CHAIN=LO_CHAIN_MISSING", "REJECT=OUT/rejected.interval_list"),
    case!("error_lift_over_interval_list_zero_block", "LiftOverIntervalList", "I=LO_ZERO_BLOCK", "O=OUT/lifted.interval_list", "SD=LO_DICT", "CHAIN=LO_CHAIN"),
    case!("error_verb_lift_over_interval_list_no_chain", "lift-over-interval-list", "LO_IN", "-o", "OUT/lifted.interval_list", "--sd", "LO_DICT"),
    case!("error_chain_lift_over_interval_list", "chain", "MD", "-o", "OUT/s", "+", "lift-over-interval-list"),
];
