//! The options of a one-pass tool, parsed without its BAM.
//!
//! A tool's `collector` parses its options and then builds its accumulator
//! from the header of the stream. A chain builds a tap when the stream of
//! its position starts, which behind a transform is after the first read.
//! [`check`] runs the first half alone, so a value only the tool can judge
//! (`METRIC_ACCUMULATION_LEVEL=NOPE`, `STRAND_SPECIFICITY=UP`) is a usage
//! error before the first read. What a tool judges against the header or
//! against a file it reads (a contig the header lacks, an interval list
//! that does not parse) is still found when the tap is built.
//!
//! Each row calls the parser the tool's own `collector` calls, so the two
//! cannot disagree. No row opens a file. A row also runs what the tool
//! checks without a header after parsing: `FLOW_MODE=true`
//! (`quality_yield::checked_options`), and for
//! `CollectSequencingArtifactMetrics` the stand-alone validation and the
//! context count (`CONTEXT_SIZE=99`, `MINIMUM_INSERT_SIZE=-1`), which the
//! verb runs in `run_tool` and the collector alone does not. The WGS tools
//! and `CollectTargetedPcrMetrics` parse here without opening `R` or an
//! interval list.

use crate::error::Result;
use crate::registry::{Invocation, Tool};
use crate::{
    alignment_summary, base_distribution_by_cycle, coverage_gaps, duplicate_metrics, exon_coverage,
    gc_bias, hs_metrics, insert_size, mean_quality_by_cycle, mt_copy_number,
    quality_score_distribution, quality_yield, rna_seq_metrics, sequencing_artifact, sex_check,
    wgs_metrics,
};

type Check = fn(&Invocation) -> Result<()>;

/// The two flags of the by-cycle tools.
fn read_filters(inv: &Invocation) -> Result<()> {
    inv.flag("ALIGNED_READS_ONLY", false)?;
    inv.flag("PF_READS_ONLY", false)?;
    Ok(())
}

/// One row per registry tool with a `collector`: its name and its parser.
const CHECKS: &[(&str, Check)] = &[
    (alignment_summary::TOOL.name, |inv| {
        alignment_summary::Options::from_invocation(inv).map(drop)
    }),
    (base_distribution_by_cycle::TOOL.name, read_filters),
    (coverage_gaps::TOOL.name, |inv| {
        coverage_gaps::Options::from_invocation(inv).map(drop)
    }),
    (duplicate_metrics::TOOL.name, |_| Ok(())),
    (gc_bias::TOOL.name, |inv| {
        gc_bias::Options::from_invocation(inv).map(drop)
    }),
    (hs_metrics::TOOL.name, |inv| {
        hs_metrics::Options::from_invocation(inv, hs_metrics::Variant::Hs).map(drop)
    }),
    (insert_size::TOOL.name, |inv| {
        insert_size::Options::from_invocation(inv).map(drop)
    }),
    (mean_quality_by_cycle::TOOL.name, read_filters),
    (quality_score_distribution::TOOL.name, |inv| {
        quality_score_distribution::Options::from_invocation(inv).map(drop)
    }),
    (quality_yield::TOOL.name, |inv| {
        quality_yield::checked_options(inv).map(drop)
    }),
    (rna_seq_metrics::TOOL.name, |inv| {
        rna_seq_metrics::Options::from_invocation(inv).map(drop)
    }),
    (sequencing_artifact::TOOL.name, |inv| {
        sequencing_artifact::Options::from_invocation(inv)?.check()
    }),
    (sex_check::TOOL.name, |inv| {
        sex_check::Options::from_invocation(inv).map(drop)
    }),
    (mt_copy_number::TOOL.name, |inv| {
        mt_copy_number::Options::from_invocation(inv).map(drop)
    }),
    (exon_coverage::TOOL.name, |inv| {
        exon_coverage::Options::from_invocation(inv).map(drop)
    }),
    (crate::adapter_content::TOOL.name, |inv| {
        crate::adapter_content::Options::from_invocation(inv).map(drop)
    }),
    (crate::duplicate_by_tile::TOOL.name, |inv| {
        crate::duplicate_by_tile::Options::from_invocation(inv).map(drop)
    }),
    (crate::telomere::TOOL.name, |inv| {
        crate::telomere::Options::from_invocation(inv).map(drop)
    }),
    (crate::quality_yield_snvq::TOOL.name, |inv| {
        crate::quality_yield_snvq::Options::from_invocation(inv).map(drop)
    }),
    (crate::quality_yield_flow::TOOL.name, |inv| {
        crate::quality_yield_flow::Options::from_invocation(inv).map(drop)
    }),
    (crate::rrbs_metrics::TOOL.name, |inv| {
        crate::rrbs_metrics::Options::from_invocation(inv).map(drop)
    }),
    (crate::independent_replicate::TOOL.name, |inv| {
        crate::independent_replicate::Options::from_invocation(inv).map(drop)
    }),
    (crate::check_fingerprint::TOOL.name, |inv| {
        crate::check_fingerprint::Options::from_invocation_reading(inv, true).map(drop)
    }),
    (crate::crosscheck_fingerprints::TOOL.name, |inv| {
        let opts = crate::crosscheck_fingerprints::Options::from_invocation(inv)?;
        crate::crosscheck_fingerprints::check_tap(inv, "crosscheck-fingerprints")?;
        crate::crosscheck_fingerprints::check_threads(opts.threads).map(drop)
    }),
    (
        crate::crosscheck_read_group_fingerprints::TOOL.name,
        crate::crosscheck_read_group_fingerprints::check_step,
    ),
    (crate::extract_fingerprint::TOOL.name, |inv| {
        crate::extract_fingerprint::Options::from_invocation(inv, false).map(drop)
    }),
    (crate::extract_fingerprint::IDENTIFY.name, |inv| {
        crate::extract_fingerprint::Options::from_invocation(inv, true).map(drop)
    }),
    (crate::calculate_fingerprint_metrics::TOOL.name, |inv| {
        crate::calculate_fingerprint_metrics::Options::from_invocation(inv)?;
        crate::calculate_fingerprint_metrics::check_tap(inv)
    }),
    (hs_metrics::PCR_TOOL.name, |inv| {
        hs_metrics::Options::from_invocation(inv, hs_metrics::Variant::TargetedPcr).map(drop)
    }),
    (wgs_metrics::TOOL.name, |inv| {
        wgs_metrics::Options::from_invocation(inv, wgs_metrics::Variant::Wgs).map(drop)
    }),
    (wgs_metrics::RAW_TOOL.name, |inv| {
        wgs_metrics::Options::from_invocation(inv, wgs_metrics::Variant::Raw).map(drop)
    }),
    (wgs_metrics::NON_ZERO_TOOL.name, |inv| {
        wgs_metrics::Options::from_invocation(inv, wgs_metrics::Variant::NonZero).map(drop)
    }),
    (crate::identity_metrics::TOOL.name, |inv| {
        crate::identity_metrics::Options::from_invocation(inv).map(drop)
    }),
    (crate::contamination_metrics::TOOL.name, |inv| {
        crate::contamination_metrics::Options::from_invocation(inv).map(drop)
    }),
    (crate::fragment_metrics::TOOL.name, |inv| {
        crate::fragment_metrics::Options::from_invocation(inv).map(drop)
    }),
];

/// Parse the options of `tool` as its collector would, and build nothing.
/// A tool without a row passes: its collector parses when it is built.
pub fn check(tool: &Tool, inv: &Invocation) -> Result<()> {
    CHECKS
        .iter()
        .find(|(name, _)| *name == tool.name)
        .map_or(Ok(()), |(_, check)| check(inv))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::Error;
    use crate::registry::TOOLS;

    /// A new one-pass tool gets a row, or a chain finds its bad values
    /// only when the tap is built.
    #[test]
    fn every_one_pass_tool_has_a_row() {
        let mut one_pass: Vec<&str> = TOOLS
            .iter()
            .filter(|tool| tool.collector.is_some())
            .map(|tool| tool.name)
            .collect();
        one_pass.sort_unstable();
        let mut rows: Vec<&str> = CHECKS.iter().map(|(name, _)| *name).collect();
        rows.sort_unstable();
        assert_eq!(rows, one_pass);
    }

    fn parsed(tool: &Tool, args: &[&str]) -> Invocation {
        let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
        tool.parse(&args).expect("the registry takes the text")
    }

    #[test]
    fn a_value_only_the_tool_can_judge_is_a_usage_error_without_a_bam() {
        const ARTIFACT: [&str; 3] = ["I=no.bam", "O=no", "R=no.fa"];
        let artifact = |option: &'static str| [&ARTIFACT[..], &[option]].concat();
        let (too_many, negative) = (artifact("CONTEXT_SIZE=99"), artifact("CONTEXT_SIZE=-1"));
        let (insert, order) = (
            artifact("MINIMUM_INSERT_SIZE=-1"),
            artifact("MAXIMUM_INSERT_SIZE=10"),
        );
        let cases: [(&Tool, &[&str], &str); 18] = [
            (
                &sequencing_artifact::TOOL,
                &too_many,
                "CONTEXT_SIZE=99: too many contexts to count",
            ),
            (
                &sequencing_artifact::TOOL,
                &negative,
                "CONTEXT_SIZE cannot be negative",
            ),
            (
                &sequencing_artifact::TOOL,
                &insert,
                "MINIMUM_INSERT_SIZE cannot be negative",
            ),
            (
                &sequencing_artifact::TOOL,
                &order,
                "MAXIMUM_INSERT_SIZE cannot be less than MINIMUM_INSERT_SIZE",
            ),
            (
                &quality_yield::TOOL,
                &["I=no.bam", "FLOW_MODE=true"],
                "FLOW_MODE is obsolete",
            ),
            (
                &gc_bias::TOOL,
                &["I=no.bam", "R=no.fa", "S=no.txt", "SCAN_WINDOW_SIZE=0"],
                "SCAN_WINDOW_SIZE=0: a window holds at least 1 base",
            ),
            (
                &gc_bias::TOOL,
                &["I=no.bam", "R=no.fa", "S=no.txt", "WINDOW_SIZE=-5"],
                "SCAN_WINDOW_SIZE=-5: a window holds at least 1 base",
            ),
            (
                &insert_size::TOOL,
                &["I=no.bam", "METRIC_ACCUMULATION_LEVEL=NOPE"],
                "METRIC_ACCUMULATION_LEVEL \"NOPE\"",
            ),
            (
                &alignment_summary::TOOL,
                &["I=no.bam", "EXPECTED_PAIR_ORIENTATIONS=UP"],
                "UP",
            ),
            (
                &rna_seq_metrics::TOOL,
                &["I=no.bam", "REF_FLAT=no.txt", "STRAND_SPECIFICITY=UP"],
                "UP",
            ),
            (
                &sex_check::TOOL,
                &["I=no.bam", "EXPECTED_SEX=NOPE"],
                "EXPECTED_SEX=NOPE",
            ),
            (
                &wgs_metrics::TOOL,
                &["I=no.bam", "R=no.fa", "COVERAGE_CAP=0"],
                "Coverage cap must be positive",
            ),
            (
                &wgs_metrics::RAW_TOOL,
                &["I=no.bam", "R=no.fa", "COVERAGE_CAP=0"],
                "Coverage cap must be positive",
            ),
            (
                &wgs_metrics::NON_ZERO_TOOL,
                &["I=no.bam", "R=no.fa", "COVERAGE_CAP=0"],
                "Coverage cap must be positive",
            ),
            (
                &hs_metrics::PCR_TOOL,
                &[
                    "I=no.bam",
                    "AMPLICON_INTERVALS=a",
                    "TARGET_INTERVALS=t",
                    "METRIC_ACCUMULATION_LEVEL=NOPE",
                ],
                "NOPE",
            ),
            (
                &crate::identity_metrics::TOOL,
                &["I=no.bam", "MIN_DEPTH=0"],
                "MIN_DEPTH=0",
            ),
            (
                &crate::contamination_metrics::TOOL,
                &["I=no.bam", "MIN_SITES=0"],
                "MIN_SITES=0",
            ),
            (
                &crate::fragment_metrics::TOOL,
                &["I=no.bam", "SHORT_MIN=0"],
                "SHORT_MIN=0",
            ),
        ];
        for (tool, args, text) in cases {
            let error = check(tool, &parsed(tool, args)).expect_err(tool.name);
            assert!(matches!(error, Error::Usage(_)), "{}: {error}", tool.name);
            assert!(error.to_string().contains(text), "{}: {error}", tool.name);
        }
    }

    #[test]
    fn good_options_pass_and_no_file_is_opened() {
        let inv = parsed(
            &insert_size::TOOL,
            &["I=no.bam", "METRIC_ACCUMULATION_LEVEL=SAMPLE"],
        );
        check(&insert_size::TOOL, &inv).expect("parses");
        let inv = parsed(
            &rna_seq_metrics::TOOL,
            &[
                "I=no.bam",
                "REF_FLAT=no.txt",
                "STRAND_SPECIFICITY=NONE",
                "RIBOSOMAL_INTERVALS=no.interval_list",
            ],
        );
        check(&rna_seq_metrics::TOOL, &inv).expect("no file is opened");
        let inv = parsed(&duplicate_metrics::TOOL, &["I=no.bam"]);
        check(&duplicate_metrics::TOOL, &inv).expect("no option to parse");
        // The largest context size counted, and the smallest window.
        let inv = parsed(
            &sequencing_artifact::TOOL,
            &["I=no.bam", "O=no", "R=no.fa", "CONTEXT_SIZE=5"],
        );
        check(&sequencing_artifact::TOOL, &inv).expect("4^11 contexts are counted");
        let inv = parsed(
            &gc_bias::TOOL,
            &["I=no.bam", "R=no.fa", "S=no.txt", "SCAN_WINDOW_SIZE=1"],
        );
        check(&gc_bias::TOOL, &inv).expect("a window of 1 base");
    }
}
