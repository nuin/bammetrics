//! The tool verbs (docs/05 section 2.1): one kebab-case verb per registry
//! tool, parsed by [`grammar`] and run through the registry, so a verb and
//! the Picard class it names compute the same thing.
//!
//! A verb's flags are the tool's option table rows plus the shared options
//! of section 2.2. Output naming follows section 2.3: a single-file verb
//! writes `-o FILE` (standard output without it, or with `-o -`); a
//! multi-file verb writes under `-o PREFIX`, `./<input stem>` by default,
//! with the names of [`file_extensions`]. `-` as the input reads standard
//! input.
//!
//! The four tool verbs that were 0.12 subcommands (`insert-size`,
//! `alignment-summary`, `quality-yield`, `hs-metrics`) keep their flags and
//! the `StringHeader` line they wrote, which lists every option with its
//! value.

use std::ffi::OsString;
use std::fs;
use std::io::{self, IsTerminal as _, Write};
use std::path::{Path, PathBuf};

use bammetrics_core::cleanup::MadeDirs;
use bammetrics_core::fifo_buffer;
use bammetrics_core::multiple_metrics::file_extensions;
use bammetrics_core::registry::{self, Invocation, Kind, Tool, Ty, normalize};
use bammetrics_core::view_sam;
use bammetrics_core::{
    bam_index_stats, build_bam_index, check_duplicate_marking, check_illumina_directory,
    check_terminator_block, compare_metrics, compare_sams, cram, extract_illumina_barcodes,
    hiseqx_pf_fail_metrics, index_depth, lift_over_interval_list, pass, split_sam,
};

use crate::error::VerbError;
use crate::format::{self, Context, Format};
use crate::grammar::{self, Flag, Given, Key, Parsed};

/// How a verb names what it writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Files {
    /// `-o FILE`, or standard output.
    Single,
    /// `-o PREFIX`, default `./<input stem>`.
    Prefix,
    /// `-o BAM` (`-o -` for standard output) is the tool's `OUTPUT`; the
    /// metrics file has a flag of its own (`mark-duplicates --metrics`).
    Bam,
}

/// Builds the `StringHeader` command line of a 0.12 subcommand.
type Header = fn(&Invocation) -> bammetrics_core::Result<String>;

/// One tool verb.
pub struct Verb {
    pub name: &'static str,
    /// The Picard class it runs.
    pub class: &'static str,
    pub files: Files,
    /// What the input is, for `--help` and errors: `BAM`, `VCF`, ...
    pub input: &'static str,
    /// 0.12 subcommand spellings and the Picard name each stands for.
    pub aliases: &'static [(&'static str, &'static str)],
    /// The `StringHeader` line of a 0.12 subcommand.
    pub header: Option<Header>,
    /// The `--help` summary when it differs from [`Tool::summary`], which
    /// describes the rows Python returns.
    pub about: Option<&'static str>,
    /// What the main file is, for the `-o` and `--format` help.
    pub writes: &'static str,
    /// Options whose spellings name one source: two of them on one command
    /// line are a usage error (`--from-bam` and `--dict` both give
    /// `SEQUENCE_DICTIONARY`). One spelling given twice keeps the last.
    pub one_spelling: &'static [&'static str],
    /// Picard options beside `INPUT` that name a file the verb reads: a
    /// missing one is an input error from the spelling given, and `-o`
    /// may not name it (`SEQUENCE_DICTIONARY` of `bed-to-interval-list`).
    pub reads: &'static [&'static str],
    /// Picard options beside `OUTPUT` that name a file the verb writes: it
    /// may not be an input, nor the `-o` file (`OUTPUT_TABLE` of
    /// `compare-metrics`).
    pub also_writes: &'static [&'static str],
    /// Shared flags the verb accepts and ignores, with the reason `--help`
    /// prints.
    pub ignores: &'static [(Key, &'static str)],
    /// `-` reads standard input. False for a tool that reads each input
    /// twice (`jumping-library`): its `--help` says standard input is
    /// refused, and the tool exits 2 on `-`, `/dev/stdin` or a pipe.
    pub reads_stdin: bool,
    /// For a [`Files::Bam`] verb whose `-o` may be left out: the file it
    /// then writes, from the input path (`build-bam-index` puts the index
    /// beside the BAM, as Picard names it).
    pub default_output: Option<fn(&Path) -> PathBuf>,
    /// `-o` names a directory the tool writes its files into (the split
    /// tools): the verb makes it when missing, as it makes the directory
    /// above a file.
    pub directory: bool,
    /// A [`Files::Bam`] verb whose `-o` may be left out with nothing
    /// written in its place (`interval-list-tools` then prints a count).
    pub optional_output: bool,
    /// A [`Files::Single`] verb that refuses to run without `-o`
    /// (`illumina-basecalling`, ruling R26): `-o -` still prints.
    pub requires_output: bool,
    /// The Picard option `-o` fills for a [`Files::Bam`] verb whose output
    /// is not `OUTPUT` (`bam-to-bfq`: `ANALYSIS_DIR`).
    pub output_option: &'static str,
    /// The arguments of the two usage lines of `--help`, the verb's and
    /// the Picard face's, for a tool whose inputs are not one `I=`
    /// (`compare-s-a-ms`: two files, positional on the Picard face).
    pub usage: Option<(&'static str, &'static str)>,
    /// For a tool without `INPUT`, the options its positional arguments
    /// fill, in order, when they are not its required options
    /// (`fastq-to-sam FASTQ [FASTQ2]`).
    pub positional: &'static [&'static str],
}

const fn verb(name: &'static str, class: &'static str, files: Files) -> Verb {
    Verb {
        name,
        class,
        files,
        input: "BAM",
        aliases: &[],
        header: None,
        about: None,
        writes: "metrics file",
        one_spelling: &[],
        reads: &[],
        also_writes: &[],
        ignores: &[],
        reads_stdin: true,
        default_output: None,
        directory: false,
        optional_output: false,
        requires_output: false,
        output_option: "OUTPUT",
        usage: None,
        positional: &[],
    }
}

const fn with_input(mut verb: Verb, input: &'static str) -> Verb {
    verb.input = input;
    verb
}

/// The verb table. The names of docs/05 section 2.1 first, then one verb
/// per other registry tool, named by the rule: the Picard class without
/// `Collect` and `Metrics`, in kebab case.
pub const VERBS: &[Verb] = &[
    Verb {
        aliases: &[("MINIMUM_HISTOGRAM_WIDTH", "MIN_HISTOGRAM_WIDTH")],
        header: Some(bammetrics_core::insert_size::subcommand_header),
        ..verb("insert-size", "CollectInsertSizeMetrics", Files::Single)
    },
    Verb {
        aliases: &[("EXPECTED_PAIR_ORIENTATION", "EXPECTED_PAIR_ORIENTATIONS")],
        header: Some(bammetrics_core::alignment_summary::subcommand_header),
        ..verb(
            "alignment-summary",
            "CollectAlignmentSummaryMetrics",
            Files::Single,
        )
    },
    Verb {
        header: Some(bammetrics_core::quality_yield::subcommand_header),
        ..verb("quality-yield", "CollectQualityYieldMetrics", Files::Single)
    },
    Verb {
        aliases: &[("BAITS", "BAIT_INTERVALS"), ("TARGETS", "TARGET_INTERVALS")],
        header: Some(bammetrics_core::hs_metrics::subcommand_header),
        reads: &["BAIT_INTERVALS", "TARGET_INTERVALS"],
        ..verb("hs-metrics", "CollectHsMetrics", Files::Single)
    },
    verb("gc-bias", "CollectGcBiasMetrics", Files::Prefix),
    verb(
        "quality-score-distribution",
        "QualityScoreDistribution",
        Files::Single,
    ),
    verb("mean-quality-by-cycle", "MeanQualityByCycle", Files::Single),
    verb(
        "base-distribution-by-cycle",
        "CollectBaseDistributionByCycle",
        Files::Single,
    ),
    verb(
        "duplicate-metrics",
        "CollectDuplicateMetrics",
        Files::Single,
    ),
    verb(
        "library-complexity",
        "EstimateLibraryComplexity",
        Files::Single,
    ),
    verb("multiple-metrics", "CollectMultipleMetrics", Files::Prefix),
    with_input(
        verb(
            "accumulate-quality-yield",
            "AccumulateQualityYieldMetrics",
            Files::Single,
        ),
        "FILE",
    ),
    verb("wgs", "CollectWgsMetrics", Files::Single),
    verb("raw-wgs", "CollectRawWgsMetrics", Files::Single),
    verb(
        "wgs-with-non-zero-coverage",
        "CollectWgsMetricsWithNonZeroCoverage",
        Files::Single,
    ),
    verb("targeted-pcr", "CollectTargetedPcrMetrics", Files::Single),
    verb("rna-seq", "CollectRnaSeqMetrics", Files::Single),
    with_input(
        verb(
            "variant-calling",
            "CollectVariantCallingMetrics",
            Files::Prefix,
        ),
        "VCF",
    ),
    with_input(
        verb(
            "accumulate-variant-calling",
            "AccumulateVariantCallingMetrics",
            Files::Prefix,
        ),
        "PREFIX",
    ),
    with_input(
        verb("genotype-concordance", "GenotypeConcordance", Files::Prefix),
        "VCF",
    ),
    Verb {
        input: "BED",
        about: Some(
            "writes an interval list: the @SQ lines of the dictionary (--from-bam BAM, --dict \
             FILE or --sd FILE), then one line per BED interval, 1-based and closed.",
        ),
        writes: "interval list",
        aliases: &[
            ("FROM_BAM", "SEQUENCE_DICTIONARY"),
            ("DICT", "SEQUENCE_DICTIONARY"),
        ],
        one_spelling: &["SEQUENCE_DICTIONARY"],
        reads: &["SEQUENCE_DICTIONARY"],
        ignores: &[
            (
                Key::Threads,
                "no BAM record is read, a BAM gives only its header",
            ),
            (Key::Sample, "an interval list has no sample"),
        ],
        ..verb("bed-to-interval-list", "BedToIntervalList", Files::Single)
    },
    Verb {
        input: "FILE",
        about: Some(
            "compares two metrics files as Picard does: the comparison (both files, equal or NOT \
             equal, one line per difference) to -o or standard output, exit 1 when they differ.",
        ),
        writes: "comparison",
        also_writes: &["OUTPUT_TABLE"],
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "a comparison has no sample"),
        ],
        ..verb("compare-metrics", "CompareMetrics", Files::Single)
    },
    Verb {
        input: "FASTA",
        about: Some(
            "writes a sequence dictionary: @HD, then one @SQ line per FASTA sequence with SN, \
             LN, M5 and UR. In picard format -o FILE refuses an existing file, as Picard \
             does; the other formats replace it, as every verb does.",
        ),
        writes: "sequence dictionary",
        reads: &["REFERENCE", "ALT_NAMES"],
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "a sequence dictionary has no sample"),
        ],
        ..verb(
            "create-sequence-dictionary",
            "CreateSequenceDictionary",
            Files::Single,
        )
    },
    Verb {
        about: Some(
            "marks duplicate reads: -o gets every record with the duplicate flag (0x400) set \
             or cleared and a @PG line, --metrics-file the DuplicationMetrics rows per library \
             and the set_size histograms. Several inputs are merged; the input is read twice.",
        ),
        writes: "marked BAM",
        aliases: &[("METRICS", "METRICS_FILE")],
        ..verb("mark-duplicates", "MarkDuplicates", Files::Bam)
    },
    verb(
        "sequencing-artifact",
        "CollectSequencingArtifactMetrics",
        Files::Prefix,
    ),
    Verb {
        input: "PREFIX",
        reads: &["PRE_ADAPTER_IN", "BAIT_BIAS_IN"],
        also_writes: &["OXOG_OUT"],
        ignores: &[(Key::Threads, "no BAM is read")],
        ..verb(
            "convert-sequencing-artifact-to-oxo-g",
            "ConvertSequencingArtifactToOxoG",
            Files::Prefix,
        )
    },
    verb("oxo-g", "CollectOxoGMetrics", Files::Single),
    Verb {
        aliases: &[
            ("TARGETS", "TARGET_INTERVALS"),
            ("PANEL", "TARGET_INTERVALS"),
        ],
        reads: &["TARGET_INTERVALS"],
        also_writes: &["GAPS_FILE"],
        ..verb("coverage-gaps", "CollectCoverageGaps", Files::Single)
    },
    Verb {
        aliases: &[("TARGETS", "TARGET_INTERVALS"), ("SEX", "EXPECTED_SEX")],
        reads: &["TARGET_INTERVALS"],
        ..verb("sex-check", "CollectSexCheckMetrics", Files::Single)
    },
    Verb {
        about: Some(
            "prints Picard's index statistics: one line per reference of the BAM header with \
             its length and the Aligned= and Unaligned= counts of the .bai or .csi beside the \
             BAM, then NoCoordinateCount=. A CRAM, or a BAM on standard input, is read whole \
             and its records counted.",
        ),
        writes: "index statistics",
        ..verb("bam-index-stats", "BamIndexStats", Files::Single)
    },
    Verb {
        about: Some(
            "checks that every record of a queryname carries the same duplicate flag, as \
             Picard's CheckDuplicateMarking does: the bad querynames (one line per record that \
             disagrees) to -o or standard output, the summary on standard error (dropped by \
             --verbosity as Picard's log line is), exit 1 when any record disagrees. A BAM \
             that is not queryname sorted is sorted in memory.",
        ),
        writes: "bad querynames",
        ..verb(
            "check-duplicate-marking",
            "CheckDuplicateMarking",
            Files::Single,
        )
    },
    Verb {
        reads_stdin: false,
        ..verb(
            "jumping-library",
            "CollectJumpingLibraryMetrics",
            Files::Single,
        )
    },
    Verb {
        about: Some(
            "writes the .bai index of a coordinate-sorted BAM, byte for byte the file Picard's \
             BuildBamIndex writes for the same BAM: to -o, or beside the BAM (x.bai for x.bam, \
             else the input name plus .bai). A BAM whose header does not say SO:coordinate is \
             refused, as Picard refuses it. The Picard face without O= writes that file name \
             into the current directory, as Picard 3.5.0 does.",
        ),
        writes: "BAM index",
        default_output: Some(build_bam_index::default_output),
        ..verb("build-bam-index", "BuildBamIndex", Files::Bam)
    },
    // No input and no -o: standard input to standard output (`copy_stream`).
    Verb {
        input: "",
        about: Some(
            "copies standard input to standard output through a memory buffer of \
             --buffer-size bytes, as Picard's FifoBuffer does, so a producer and a consumer \
             that work in bursts do not wait for each other. Any bytes pass unchanged. One \
             line on standard error says that bammetrics chain needs no such pipe; -q drops \
             it.",
        ),
        writes: "copied bytes",
        ignores: &[(Key::Threads, "one thread reads and one writes")],
        ..verb("fifo-buffer", "FifoBuffer", Files::Single)
    },
    Verb {
        about: Some(
            "prints the header and each record of a SAM, BAM or CRAM as SAM text, as Picard's \
             ViewSam does, to -o or standard output, as the file is read. --format json, jsonl \
             or tsv gives one row per record instead and holds at most 256 MiB of SAM text.",
        ),
        writes: "SAM text",
        reads: &["INTERVAL_LIST"],
        ..verb("view-sam", "ViewSam", Files::Single)
    },
    Verb {
        about: Some(
            "sorts the records of a BAM, CRAM or SAM by --sort-order (queryname, coordinate or \
             duplicate) as Picard's SortSam does: -o gets a BAM, SAM text for a name ending in \
             .sam, or a CRAM (with -R) for one ending in .cram, under the input header with SO \
             set. Runs of --max-records-in-ram records spill to --tmp-dir.",
        ),
        writes: "sorted BAM",
        ..verb("sort-sam", "SortSam", Files::Bam)
    },
    Verb {
        aliases: &[
            ("TARGETS", "TARGET_INTERVALS"),
            ("EXCLUDE", "EXCLUDE_INTERVALS"),
        ],
        reads: &["TARGET_INTERVALS", "EXCLUDE_INTERVALS"],
        ..verb(
            "mt-copy-number",
            "CollectMtCopyNumberMetrics",
            Files::Single,
        )
    },
    Verb {
        reads: &["ANNOTATION", "GENE_LIST"],
        also_writes: &["SUMMARY_OUTPUT"],
        ..verb("exon-coverage", "CollectExonCoverageMetrics", Files::Single)
    },
    verb(
        "adapter-content",
        "CollectAdapterContentMetrics",
        Files::Single,
    ),
    verb(
        "duplicate-by-tile",
        "CollectDuplicateByTileMetrics",
        Files::Single,
    ),
    verb("telomere", "CollectTelomereMetrics", Files::Single),
    verb("index-depth", "CollectIndexDepthMetrics", Files::Single),
    Verb {
        about: Some(
            "adds each --comment to the header of a BAM as a @CO line after the header's own, \
             as Picard's AddCommentsToBam does: -o gets a BAM whose records are the input's, \
             byte for byte. The input must be a BAM.",
        ),
        writes: "BAM",
        ..verb("add-comments-to-bam", "AddCommentsToBam", Files::Bam)
    },
    Verb {
        about: Some(
            "replaces the header of a SAM, BAM or CRAM by the header of --header (SAM, BAM or \
             CRAM), as Picard's ReplaceSamHeader does: -o gets that header and every record. \
             An input named .bam keeps each record's reference index; any other input keeps \
             each record's reference name.",
        ),
        writes: "BAM",
        reads: &["HEADER"],
        ..verb("replace-sam-header", "ReplaceSamHeader", Files::Bam)
    },
    Verb {
        about: Some(
            "appends each record's alignment (RNAME,POS,STRAND,CIGAR,MAPQ,NM;) to its OA tag, \
             as Picard's AddOATag does: -o gets every record of a SAM, BAM or CRAM, tagged, or \
             with --interval-list only the records over an interval.",
        ),
        writes: "BAM",
        reads: &["INTERVAL_LIST"],
        ..verb("add-o-a-tag", "AddOATag", Files::Bam)
    },
    Verb {
        about: Some(
            "cleans a SAM, BAM or CRAM as Picard's CleanSam does: -o gets every record, a \
             mapped record past the end of its reference soft-clipped at its end, the MC tag of \
             a mate past the end clipped the same way, an unmapped record at MAPQ 0.",
        ),
        writes: "BAM",
        ..verb("clean-sam", "CleanSam", Files::Bam)
    },
    Verb {
        about: Some(
            "computes MD, NM and UQ of each mapped record of a coordinate-sorted SAM, BAM or \
             CRAM against -R, as Picard's SetNmMdAndUqTags does: -o gets every record, a BAM, \
             SAM text for a name ending in .sam, or a CRAM for one ending in .cram.",
        ),
        writes: "BAM",
        ..verb("set-nm-md-and-uq-tags", "SetNmMdAndUqTags", Files::Bam)
    },
    Verb {
        about: Some(
            "the deprecated name of set-nm-md-and-uq-tags, as Picard keeps SetNmAndUqTags: the \
             same options and output.",
        ),
        writes: "BAM",
        ..verb("set-nm-and-uq-tags", "SetNmAndUqTags", Files::Bam)
    },
    Verb {
        about: Some(
            "replaces every @RG line of a SAM, BAM or CRAM by the one read group --rgid, \
             --rglb, --rgpl, --rgpu and --rgsm give and sets each record's RG tag, as Picard's \
             AddOrReplaceReadGroups does: -o gets every record, sorted when --sort-order \
             differs from the input's.",
        ),
        writes: "BAM",
        ..verb(
            "add-or-replace-read-groups",
            "AddOrReplaceReadGroups",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "restores QUAL from OQ and sets MC, MQ and the mate fields from each mate, as \
             Picard's RevertOriginalBaseQualitiesAndAddMateCigar does: -o gets every record in \
             --sort-order, or nothing when the first records need no change.",
        ),
        writes: "BAM",
        ..verb(
            "revert-original-base-qualities-and-add-mate-cigar",
            "RevertOriginalBaseQualitiesAndAddMateCigar",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "unaligns a SAM, BAM or CRAM as Picard's RevertSam does: -o gets every primary \
             record with QUAL restored from OQ, no duplicate flag, no placement, CIGAR or mate, \
             reverse-strand reads reverse complemented and hard clips restored, in --sort-order \
             (default queryname). With --output-by-readgroup, -o is a directory that gets one \
             file per read group, or --output-map names each file and -o is left out.",
        ),
        writes: "BAM",
        reads: &["OUTPUT_MAP"],
        optional_output: true,
        ..verb("revert-sam", "RevertSam", Files::Bam)
    },
    Verb {
        about: Some(
            "marks adapter read-through as Picard's MarkIlluminaAdapters does: each read gets \
             XT:i, the 1-based position of the first adapter base in sequencing order; \
             --metrics gets the histogram of clipped bases. Pairs must be adjacent in a \
             queryname-sorted input. -o, when given, gets every record in input order.",
        ),
        writes: "BAM",
        optional_output: true,
        ..verb("mark-illumina-adapters", "MarkIlluminaAdapters", Files::Bam)
    },
    Verb {
        input: "unmapped BAM",
        about: Some(
            "merges an unmapped BAM with its alignments as Picard's MergeBamAlignment does: \
             each read of --unmapped-bam (query-name order) takes the hits of --aligned-bam \
             (or --read1-aligned-bam and --read2-aligned-bam) with its name, keeps its own \
             tags and read group, is clipped at its XT adapter position and where it overlaps \
             its mate, and gets its mate fields; -o is sorted by --sort-order (default \
             coordinate, where NM, MD and UQ are computed again from -R).",
        ),
        writes: "BAM",
        reads: &["ALIGNED_BAM", "READ1_ALIGNED_BAM", "READ2_ALIGNED_BAM"],
        usage: Some((
            "--unmapped-bam U.bam --aligned-bam A.bam -R REF.fa -o OUT.bam",
            "UNMAPPED_BAM=... ALIGNED_BAM=... R=... OUTPUT=... [KEY=VALUE ...]",
        )),
        ..verb("merge-bam-alignment", "MergeBamAlignment", Files::Bam)
    },
    Verb {
        about: Some(
            "marks duplicate reads in one pass as Picard's MarkDuplicatesWithMateCigar does: \
             each end is decided at its own 5' position with its mate's from MC; -o gets every \
             record in input order with the duplicate flag (0x400) set or cleared, \
             --metrics-file the DuplicationMetrics rows per library and the set_size \
             histograms. The input must be coordinate sorted; several inputs are merged.",
        ),
        writes: "marked BAM",
        aliases: &[("METRICS", "METRICS_FILE")],
        ..verb(
            "mark-duplicates-with-mate-cigar",
            "MarkDuplicatesWithMateCigar",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "marks duplicate reads as Picard's SimpleMarkDuplicatesWithMateCigar does: every \
             record sorted in duplicate order (scored by DUPLICATE_SCORING_STRATEGY, \
             SUM_OF_BASE_QUALITIES by default), cut into duplicate sets, each set flagged, then \
             sorted back; -o gets every record in coordinate order with the duplicate flag \
             (0x400) of its set, --metrics-file the DuplicationMetrics rows per library and the \
             set_size histograms. The input must be coordinate sorted; several inputs are \
             merged.",
        ),
        writes: "marked BAM",
        aliases: &[("METRICS", "METRICS_FILE")],
        ..verb(
            "simple-mark-duplicates-with-mate-cigar",
            "SimpleMarkDuplicatesWithMateCigar",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "marks duplicate reads as Picard's UmiAwareMarkDuplicatesWithMateCigar does: the \
             duplicate sets of simple-mark-duplicates-with-mate-cigar cut into UMI families \
             (the UMI tag, RX by default, joined at Hamming distance MAX_EDIT_DISTANCE_TO_JOIN), \
             each family flagged; -o gets every record in coordinate order with the duplicate \
             flag (0x400) of its family, --metrics-file the DuplicationMetrics rows per library \
             and the set_size histograms, --umi-metrics-file the UmiMetrics rows per library. \
             Every record needs the UMI tag unless --allow-missing-umis.",
        ),
        writes: "BAM",
        aliases: &[("METRICS", "METRICS_FILE")],
        also_writes: &["UMI_METRICS_FILE"],
        ..verb(
            "umi-aware-mark-duplicates-with-mate-cigar",
            "UmiAwareMarkDuplicatesWithMateCigar",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "estimates as Picard's CollectIndependentReplicateMetrics does how many reads that \
             look like duplicates are independent replicates: the reads over the heterozygous \
             SNP sites of --vcf (GQ, filters, the sample's genotype) sorted into duplicate \
             sets, sets of two and three classed by the alleles they carry; -o gets one \
             IndependentReplicateMetric row and three histograms, --matrix-output the UMI \
             confusion matrix. The input needs an index beside it (.bai, .csi, .crai), as \
             Picard queries it. Picard 3.5.0 marks this tool experimental.",
        ),
        reads: &["VCF"],
        also_writes: &["MATRIX_OUTPUT"],
        ..verb(
            "independent-replicate",
            "CollectIndependentReplicateMetrics",
            Files::Single,
        )
    },
    Verb {
        input: "MAP",
        about: Some(
            "writes a haplotype map (text, or the VCF form for a .vcf, .vcf.gz or .bcf name) as \
             the VCF form against -R, as Picard's ConvertHaplotypeDatabaseToVcf does: one \
             record per SNP, ALT the allele that matches the reference, blocks of two SNPs or \
             more phased with PS the block's first position; -o gets a .tbi beside a .vcf.gz \
             and an .idx beside a .vcf (which needs the .dict beside -R). A .bcf is refused.",
        ),
        writes: "VCF",
        reads_stdin: false,
        reads: &["REFERENCE_SEQUENCE"],
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "the VCF's one sample is HetGenotypeForPhasing"),
        ],
        ..verb(
            "convert-haplotype-database-to-vcf",
            "ConvertHaplotypeDatabaseToVcf",
            Files::Bam,
        )
    },
    Verb {
        input: "MAP",
        about: Some(
            "lifts a haplotype map (text, or the VCF form for a .vcf, .vcf.gz or .bcf name) \
             through a UCSC chain file onto the dictionary of --sequence-dictionary, as \
             Picard's LiftOverHaplotypeMap does: each SNP lifted as one base, alleles, MAF and \
             panels kept (a minus-strand chain complements nothing), each block's anchor its \
             lowest lifted SNP. -o gets the lifted map as text, block-compressed for a .gz \
             name. Exits 101 once -o is written when any SNP did not lift.",
        ),
        writes: "MAP",
        reads_stdin: false,
        reads: &["SEQUENCE_DICTIONARY", "CHAIN"],
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "a haplotype map has no sample"),
        ],
        ..verb(
            "lift-over-haplotype-map",
            "LiftOverHaplotypeMap",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "checks the identity of the input against the expected sample of --genotypes, as \
             Picard's CheckFingerprint does: the reads of each read group (or one sample of a \
             VCF input, a name not ending .bam, .sam or .cram) over the haplotype blocks of \
             --haplotype-map; PREFIX.fingerprinting_summary_metrics gets one row per read \
             group with the LOD of the expected sample, PREFIX.fingerprinting_detail_metrics \
             one row per block. Exits 1 with no file when the expected sample is not in \
             --genotypes, and 2 after both files when every LOD is 0.",
        ),
        reads: &["GENOTYPES", "HAPLOTYPE_MAP"],
        ..with_input(
            verb("check-fingerprint", "CheckFingerprint", Files::Prefix),
            "BAM or VCF",
        )
    },
    Verb {
        about: Some(
            "crosschecks the identity of read groups and samples as Picard's \
             CrosscheckFingerprints does: every read group of each SAM, BAM or CRAM input and \
             every sample of each VCF input is fingerprinted over the haplotype blocks of \
             --haplotype-map, grouped by --crosscheck-by (READGROUP, LIBRARY, SAMPLE or FILE), \
             and each group matched against every other, or against the groups of \
             --second-input; one CrosscheckMetric row per pair to -o or standard output, the \
             LODs as a matrix to --matrix-output. Exits 1 with no file when every LOD is 0, \
             and 1 after the files when some pair did not relate as expected.",
        ),
        reads: &[
            "HAPLOTYPE_MAP",
            "INPUT_INDEX_MAP",
            "INPUT_SAMPLE_MAP",
            "INPUT_SAMPLE_FILE_MAP",
            "SECOND_INPUT",
            "SECOND_INPUT_INDEX_MAP",
            "SECOND_INPUT_SAMPLE_MAP",
            "SAMPLE_INDIVIDUAL_MAP",
        ],
        also_writes: &["MATRIX_OUTPUT"],
        ..with_input(
            verb(
                "crosscheck-fingerprints",
                "CrosscheckFingerprints",
                Files::Single,
            ),
            "BAM or VCF",
        )
    },
    Verb {
        about: Some(
            "crosschecks read groups as Picard's CrosscheckReadGroupFingerprints does, the \
             deprecated form of crosscheck-fingerprints grouped by READGROUP: one \
             CrosscheckMetric row per pair of read groups to -o or standard output. With \
             --crosscheck-samples or --crosscheck-libraries the sample or library LOD matrix \
             is the -o file and no metrics file is written; without -o nothing is written. \
             Exits 1 with no file when every LOD is 0, and 1 after the files when some pair \
             did not relate as expected.",
        ),
        reads: &[
            "HAPLOTYPE_MAP",
            "INPUT_INDEX_MAP",
            "INPUT_SAMPLE_MAP",
            "INPUT_SAMPLE_FILE_MAP",
            "SECOND_INPUT",
            "SECOND_INPUT_INDEX_MAP",
            "SECOND_INPUT_SAMPLE_MAP",
            "SAMPLE_INDIVIDUAL_MAP",
        ],
        also_writes: &["MATRIX_OUTPUT"],
        ..with_input(
            verb(
                "crosscheck-read-group-fingerprints",
                "CrosscheckReadGroupFingerprints",
                Files::Single,
            ),
            "BAM or VCF",
        )
    },
    Verb {
        input: "FILE",
        about: Some(
            "clusters the groups of a CrosscheckFingerprints metrics file as Picard's \
             ClusterCrosscheckMetrics does: the pairs with LOD_SCORE above --lod-threshold link \
             their groups, and every input row whose two groups fall in one cluster is written \
             with CLUSTER and CLUSTER_SIZE to -o, which is required.",
        ),
        writes: "clustered crosscheck metrics",
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (
                Key::Sample,
                "a crosscheck metrics file names its own samples",
            ),
        ],
        ..verb(
            "cluster-crosscheck",
            "ClusterCrosscheckMetrics",
            Files::Single,
        )
    },
    Verb {
        about: Some(
            "writes the fingerprint of the one sample of a SAM, BAM or CRAM as a VCF, as \
             Picard's ExtractFingerprint does: one record per haplotype block of \
             --haplotype-map (every SNP with --extract-non-representatives-too) with AD, DP \
             and PL, the genotype likelihoods of the contaminated person at the contamination \
             --contamination (of the contaminant with --extract-contamination), REF from -R; \
             at most --locus-max-reads bases per locus, drawn at random with seed 42. -o gets \
             an .idx beside a .vcf and a .tbi beside a .vcf.gz; a .bcf is refused.",
        ),
        writes: "VCF",
        reads: &["REFERENCE_SEQUENCE", "HAPLOTYPE_MAP"],
        ignores: &[(Key::Sample, "--sample-alias names the VCF's sample")],
        ..verb("extract-fingerprint", "ExtractFingerprint", Files::Bam)
    },
    Verb {
        about: Some(
            "writes the fingerprint of the contaminant in a SAM or BAM as a VCF, as Picard's \
             IdentifyContaminant does: one record per haplotype block of --haplotype-map with \
             AD, DP and PL, the genotype likelihoods of the contaminant at the contamination \
             --contamination (of the contaminated person with --extract-contaminated), REF \
             from -R; at most --locus-max-reads bases per locus, drawn at random with seed 42. \
             -o gets an .idx beside a .vcf and a .tbi beside a .vcf.gz; a CRAM and a .bcf are \
             refused.",
        ),
        writes: "VCF",
        reads: &["REFERENCE_SEQUENCE", "HAPLOTYPE_MAP"],
        ignores: &[(Key::Sample, "--sample-alias names the VCF's sample")],
        ..verb("identify-contaminant", "IdentifyContaminant", Files::Bam)
    },
    Verb {
        about: Some(
            "calculates statistics of each fingerprint on its own, as Picard's \
             CalculateFingerprintMetrics does: the reads of each read group of every SAM or BAM \
             input and every sample of each VCF input over the haplotype blocks of \
             --haplotype-map, grouped by --calculate-by (READGROUP, LIBRARY, SAMPLE or FILE); \
             one FingerprintMetrics row per group with the genotype counts against the map's \
             expectation (chi-squared p-values and cross entropies), the LOD against itself and \
             the discriminatory power against 100 permutations of itself. A CRAM is refused.",
        ),
        reads: &["HAPLOTYPE_MAP"],
        ..with_input(
            verb(
                "calculate-fingerprint",
                "CalculateFingerprintMetrics",
                Files::Single,
            ),
            "BAM or VCF",
        )
    },
    Verb {
        about: Some(
            "writes one file per library of a SAM, BAM or CRAM header into the directory -o \
             (made when missing; the current directory without -o), as Picard's \
             SplitSamByLibrary does: LIBRARY.bam (SAM text for SAM input) with that library's \
             read groups, unknown.bam for the records without a library. Every file is renamed \
             into place after the last record; a run that fails leaves none.",
        ),
        writes: "BAM files",
        default_output: Some(split_sam::current_directory),
        directory: true,
        ..verb("split-sam-by-library", "SplitSamByLibrary", Files::Bam)
    },
    Verb {
        about: Some(
            "splits the records of a SAM, BAM or CRAM in file order over files of about the same \
             size in the directory -o (made when missing), as Picard's SplitSamByNumberOfReads \
             does: shard_0001.bam and on, a run of one record name never cut. Every file is \
             renamed into place after the last record; a run that fails leaves none.",
        ),
        writes: "BAM files",
        directory: true,
        ..verb(
            "split-sam-by-number-of-reads",
            "SplitSamByNumberOfReads",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "gathers the records of several BAMs, in the order given, under the header of the \
             first, as Picard's GatherBamFiles does: -o gets a BAM whose BGZF blocks are the \
             inputs' (one block per later input is deflated again). A SAM or CRAM input, or a \
             text file of paths one per line, is read as Picard reads it.",
        ),
        writes: "BAM",
        ..verb("gather-bam-files", "GatherBamFiles", Files::Bam)
    },
    Verb {
        about: Some(
            "writes the MD5 of the @RG lines of a SAM, BAM or CRAM header as Picard's \
             CalculateReadGroupChecksum computes it, 32 hex digits and no line end: to -o, or \
             beside the input as INPUT.read_group_md5.",
        ),
        writes: "read group checksum",
        default_output: Some(bammetrics_core::calculate_read_group_checksum::default_output),
        ..verb(
            "calculate-read-group-checksum",
            "CalculateReadGroupChecksum",
            Files::Bam,
        )
    },
    verb(
        "quality-yield-s-n-v-q",
        "CollectQualityYieldMetricsSNVQ",
        Files::Single,
    ),
    verb(
        "umi-prevalence",
        "CollectUmiPrevalenceMetrics",
        Files::Single,
    ),
    Verb {
        reads: &["REFERENCE"],
        ..verb("rrbs", "CollectRrbsMetrics", Files::Prefix)
    },
    Verb {
        input: "TEXT",
        ignores: &[(Key::Threads, "no BAM is read")],
        ..verb(
            "create-baf-regress-file",
            "CreateBafRegressMetricsFile",
            Files::Prefix,
        )
    },
    Verb {
        input: "TEXT",
        ignores: &[(Key::Threads, "no BAM is read")],
        ..verb(
            "create-verify-i-d-intensity-contamination-file",
            "CreateVerifyIDIntensityContaminationMetricsFile",
            Files::Prefix,
        )
    },
    Verb {
        input: "VCF",
        reads: &["DBSNP", "SEQUENCE_DICTIONARY"],
        ignores: &[(
            Key::Threads,
            "no BAM is read; NUM_PROCESSORS changes nothing",
        )],
        ..verb(
            "arrays-variant-calling",
            "CollectArraysVariantCallingMetrics",
            Files::Prefix,
        )
    },
    Verb {
        input: "LIST",
        about: Some(
            "combines interval lists as Picard's IntervalListTools does: pad, then --action \
             (CONCAT, UNION, INTERSECT, SUBTRACT, SYMDIFF, OVERLAPS against --second-input), \
             then sort, invert, merge and break at band multiples. -o gets the list, or with \
             --scatter-count above 1 a directory of temp_NNNN_of_N/scattered.interval_list \
             files, renamed into place as one set. --output-value BASES or INTERVALS prints the \
             count to standard output or --count-output; -o may then be left out.",
        ),
        writes: "interval list",
        reads: &["SECOND_INPUT"],
        also_writes: &["COUNT_OUTPUT"],
        ignores: &[
            (Key::Threads, "no record is read"),
            (Key::Sample, "an interval list has no sample"),
        ],
        optional_output: true,
        ..verb("interval-list-tools", "IntervalListTools", Files::Bam)
    },
    Verb {
        input: "LIST",
        about: Some(
            "writes a BED as Picard's IntervalListToBed does: one line per interval of the \
             interval list (contig, start less 1, end, name, --score, strand), sorted by \
             contig, start, end, strand and name unless --sort false.",
        ),
        writes: "BED",
        ignores: &[(Key::Threads, "no record is read")],
        ..verb("interval-list-to-bed", "IntervalListToBed", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes an interval list as Picard's VcfToIntervalList does: the VCF's ##contig \
             lines as @SQ lines, then one interval per record from POS to END, records that \
             overlap or abut the one before merged and named by their IDs.",
        ),
        writes: "interval list",
        ignores: &[(Key::Threads, "no record is read")],
        ..verb("vcf-to-interval-list", "VcfToIntervalList", Files::Bam)
    },
    Verb {
        input: "FASTA",
        about: Some(
            "writes the reference as an interval list, as Picard's ScatterIntervalsByNs does: \
             -o gets @HD, the .dict's @SQ lines and one interval per run of N bases (Nmer; N, \
             n and .) or of other bases (ACGTmer). An N run of at most --max-to-merge bases \
             stays inside the ACGTmer around it. The FASTA needs its .fai and .dict beside it.",
        ),
        writes: "interval list",
        ignores: &[(Key::Threads, "no record is read")],
        ..verb(
            "scatter-intervals-by-ns",
            "ScatterIntervalsByNs",
            Files::Bam,
        )
    },
    Verb {
        input: "FASTA",
        about: Some(
            "counts the bases of a FASTA that are not N or n, as Picard's NonNFastaSize does \
             (IUPAC codes and . count); --intervals counts only inside an interval list. -o or \
             standard output gets the number and a line end. The FASTA needs its .fai and \
             .dict beside it.",
        ),
        writes: "count",
        reads: &["INTERVALS"],
        ignores: &[
            (Key::Threads, "no record is read"),
            (Key::Sample, "a count has no sample"),
        ],
        ..verb("non-n-fasta-size", "NonNFastaSize", Files::Single)
    },
    Verb {
        input: "FASTA",
        about: Some(
            "rewrites a FASTA with every sequence in lines of --line-length bases (default \
             100), as Picard's NormalizeFasta does: case kept, -o gzip under .gz, .gzip or \
             .bfq. --truncate-sequence-names-at-whitespace cuts each name at its first \
             whitespace (with a .fai beside the FASTA, the .fai's names and sequences). A \
             .dict beside the FASTA sets each sequence's length as Picard reads it.",
        ),
        writes: "FASTA",
        ignores: &[(Key::Threads, "no record is read")],
        ..verb("normalize-fasta", "NormalizeFasta", Files::Bam)
    },
    Verb {
        about: Some(
            "merges the records of several SAM, BAM or CRAM files under one header, as \
             Picard's MergeSamFiles does: read group and program IDs that collide renamed, \
             -o gets every record in --sort-order (default coordinate), merged when the inputs \
             are in it, else sorted.",
        ),
        writes: "BAM",
        reads: &["INTERVALS"],
        ..verb("merge-sam-files", "MergeSamFiles", Files::Bam)
    },
    Verb {
        about: Some(
            "moves the records of a SAM, BAM or CRAM to the sequence dictionary of \
             --sequence-dictionary, contigs matched by name, as Picard's ReorderSam does: -o \
             gets every record sorted again in the input's order, a record on a contig the \
             dictionary lacks made unplaced.",
        ),
        writes: "BAM",
        reads: &["SEQUENCE_DICTIONARY"],
        ..verb("reorder-sam", "ReorderSam", Files::Bam)
    },
    Verb {
        about: Some(
            "sets the mate fields, MQ, MC and TLEN of each pair from its mate, as Picard's \
             FixMateInformation does: -o gets every record of every input (several are merged) \
             in --sort-order: a BAM, SAM text for a name ending in .sam, or a CRAM (with -R) \
             for one ending in .cram. Without -o the one input BAM is rewritten in place, \
             renamed over it when complete.",
        ),
        writes: "BAM",
        optional_output: true,
        ..verb("fix-mate-information", "FixMateInformation", Files::Bam)
    },
    Verb {
        about: Some(
            "keeps the records --filter picks, as Picard's FilterSamReads does: aligned or \
             unmapped reads (pairs of a queryname-sorted input together), names in a read \
             list, string values of a tag, or pairs with an end over an interval list. -o \
             gets a BAM, SAM text for a name ending in .sam, or a CRAM (with -R) for one \
             ending in .cram, in --sort-order.",
        ),
        writes: "BAM",
        reads: &["READ_LIST_FILE", "INTERVAL_LIST"],
        ..verb("filter-sam-reads", "FilterSamReads", Files::Bam)
    },
    Verb {
        about: Some(
            "keeps the records of a random part of the templates, as Picard's DownsampleSam \
             does: -o gets them in input order with a @PG line (rs: the seed), every record of \
             a read name kept or dropped together; --metrics-file the QualityYieldMetrics of \
             the records kept. --strategy ConstantMemory hashes each name, HighAccuracy keeps \
             exact counts per chunk, Chained does both.",
        ),
        writes: "BAM",
        aliases: &[("METRICS", "METRICS_FILE")],
        ..verb("downsample-sam", "DownsampleSam", Files::Bam)
    },
    Verb {
        about: Some(
            "keeps the records whose read name places them in a circle of area --fraction on \
             each tile of the flow cell, as Picard's PositionBasedDownsampleSam does: -o gets \
             them in input order with the duplicate flag cleared and a @PG line. The input is \
             read twice (the tile extents, then the records).",
        ),
        writes: "BAM",
        reads_stdin: false,
        ..verb(
            "position-based-downsample-sam",
            "PositionBasedDownsampleSam",
            Files::Bam,
        )
    },
    Verb {
        about: Some(
            "writes every record of the input unchanged in the format -o names, as Picard's \
             SamFormatConverter does: SAM text for a name ending in .sam, a CRAM (with -R) for \
             one ending in .cram, a BAM for any other name. The header is the input's, with no \
             @PG line added. Not bammetrics convert, which converts metrics files.",
        ),
        writes: "BAM",
        ..verb("sam-format-converter", "SamFormatConverter", Files::Bam)
    },
    Verb {
        input: "FILE",
        about: Some(
            "compares two SAM, BAM or CRAM files as Picard's CompareSAMs does: the \
             SamComparisonMetric row to -o or standard output, each header difference and the \
             verdict (SAM files match. or SAM files differ.) on standard error, which -q \
             drops, exit 1 when the files differ. The Picard face takes the two files as \
             positional arguments, as Picard does, and has no I= option.",
        ),
        ignores: &[(Key::Sample, "a comparison has no sample")],
        usage: Some(("LEFT RIGHT", "LEFT RIGHT [KEY=VALUE ...]")),
        ..verb("compare-s-a-ms", "CompareSAMs", Files::Single)
    },
    Verb {
        input: "FILE",
        about: Some(
            "says how a BGZF file (a BAM, a bgzip VCF) ends, as Picard's CheckTerminatorBlock \
             does: HAS_TERMINATOR_BLOCK, HAS_HEALTHY_LAST_BLOCK or DEFECTIVE to -o or standard \
             output, read from the last 64 KiB of the file, exit 100 on DEFECTIVE.",
        ),
        writes: "termination",
        reads_stdin: false,
        ignores: &[
            (Key::Threads, "the last bytes are read, no record"),
            (Key::Sample, "a file's end has no sample"),
        ],
        ..verb(
            "check-terminator-block",
            "CheckTerminatorBlock",
            Files::Single,
        )
    },
    Verb {
        input: "VCF",
        about: Some(
            "splits a VCF as Picard's SplitVcfs does: its SNP records to PREFIX.snp.vcf.gz \
             (or --snp-output), its indel records to PREFIX.indel.vcf.gz (or --indel-output), \
             both under the input header with a .tbi each. Any other record type fails the run \
             unless --strict false drops it.",
        ),
        writes: "VCF files",
        reads_stdin: true,
        reads: &["SEQUENCE_DICTIONARY"],
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("split-vcfs", "SplitVcfs", Files::Prefix)
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes a VCF as Picard's MakeSitesOnlyVcf does: every record without its \
             genotypes, or with those of the --sample names only, the site columns and INFO as \
             read; -o gets a .tbi beside a .vcf.gz.",
        ),
        writes: "VCF",
        reads_stdin: true,
        ignores: &[(Key::Sample, "--sample names the samples kept")],
        ..verb("make-sites-only-vcf", "MakeSitesOnlyVcf", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes a VCF as Picard's UpdateVcfSequenceDictionary does: every record as read \
             under a header whose ##contig lines are those of --sequence-dictionary (a .dict, \
             a FASTA with its .dict, a SAM, BAM or CRAM, a VCF or an interval list); -o gets a \
             .tbi beside a .vcf.gz with --create-index.",
        ),
        writes: "VCF",
        reads_stdin: true,
        reads: &["SEQUENCE_DICTIONARY"],
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb(
            "update-vcf-sequence-dictionary",
            "UpdateVcfSequenceDictionary",
            Files::Bam,
        )
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes a sample map as Picard's MakeVcfSampleNameMap does: one line per input VCF, \
             the input as given, a tab, and the one sample its header names, in Picard's \
             order.",
        ),
        writes: "sample map",
        reads_stdin: true,
        ignores: &[
            (Key::Threads, "only headers are read"),
            (Key::Sample, "the samples come from the headers"),
        ],
        ..verb(
            "make-vcf-sample-name-map",
            "MakeVcfSampleNameMap",
            Files::Bam,
        )
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes the one-sample VCF with its sample renamed as Picard's RenameSampleInVcf \
             does: the header's sample column changes, the records are as read.",
        ),
        writes: "VCF",
        reads_stdin: true,
        ignores: &[(Key::Sample, "--new-sample-name names the sample")],
        ..verb("rename-sample-in-vcf", "RenameSampleInVcf", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes a VCF as Picard's FilterVcf does: every record kept, its FILTER set from \
             the allele balance (--min-ab), strand bias (--max-fs) and QD (--min-qd) filters, \
             each genotype filtered LowGQ or LowDP (--min-gq, --min-dp) in FT, and \
             AllGtsFiltered when every variant genotype is; -o gets a .tbi beside a .vcf.gz, \
             an .idx beside a .vcf.",
        ),
        writes: "VCF",
        reads_stdin: true,
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("filter-vcf", "FilterVcf", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes a VCF as Picard's FixVcfHeader does: every record under the header of \
             --header, or under its own header with a line added for each FILTER, INFO and \
             FORMAT key it lacks; -o gets a .tbi beside a .vcf.gz and an .idx beside a .vcf.",
        ),
        writes: "VCF",
        reads_stdin: false,
        reads: &["HEADER"],
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("fix-vcf-header", "FixVcfHeader", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "gathers several VCFs, in the order given, under the header of the first, as \
             Picard's GatherVcfs does: their contigs, samples and first records checked, then \
             BGZF blocks copied when every name ends in .gz, else every record written again \
             with a .tbi or .idx. A text file of paths, one per line, is read as Picard reads \
             it.",
        ),
        writes: "VCF",
        reads_stdin: false,
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("gather-vcfs", "GatherVcfs", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "sorts one or more VCFs as Picard's SortVcf does: every record by contig, then \
             position, records of one place in Picard's order, under the merged header with \
             the samples in sorted order; the inputs share their ##contig lines or take \
             --sequence-dictionary; -o gets a .tbi beside a .vcf.gz and an .idx beside a .vcf.",
        ),
        writes: "VCF",
        reads_stdin: false,
        reads: &["SEQUENCE_DICTIONARY"],
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("sort-vcf", "SortVcf", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "lifts a VCF over a UCSC chain file onto the target --reference-sequence, as \
             Picard's LiftoverVcf does: each record moved (reverse-complemented and left-aligned \
             on a minus-strand chain), its REF checked against the target, the lifted records \
             sorted by the target dictionary into -o with a .tbi or .idx, the others into \
             --reject, each with its reason as a filter.",
        ),
        writes: "VCF",
        reads_stdin: false,
        reads: &["CHAIN", "REFERENCE_SEQUENCE"],
        also_writes: &["REJECT"],
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("liftover-vcf", "LiftoverVcf", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes a VCF, bgzip VCF or BCF as Picard's VcfFormatConverter does: every record \
             of the input in the format of -o (a name ending .bcf is a BCF 2.1, .vcf and \
             .vcf.gz are VCF text), with an .idx beside a .vcf or .bcf and a .tbi beside a \
             .vcf.gz. The input needs an index beside it unless --require-index is false.",
        ),
        writes: "VCF or BCF",
        reads_stdin: false,
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("vcf-format-converter", "VcfFormatConverter", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "merges several sorted VCFs by contig and start into one, as Picard's MergeVcfs \
             does: the headers merged (the first line of a key kept, a differing Number made \
             `.`), the sample columns sorted by name, each record written under the merged \
             header, with a .tbi beside a .vcf.gz and an .idx beside a .vcf. A text file of \
             paths, one per line, is read as Picard reads it.",
        ),
        writes: "VCF",
        reads_stdin: false,
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb("merge-vcfs", "MergeVcfs", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "counts, per trio of --trios (a PED file), the variant sites of a VCF where the \
             trio could be judged and the Mendelian violations by type, as Picard's \
             FindMendelianViolations does; --vcf-dir gets one VCF of violations per family. \
             The VCF needs no index.",
        ),
        reads: &["TRIOS"],
        ignores: &[(Key::Sample, "the trios come from --trios")],
        ..verb(
            "find-mendelian-violations",
            "FindMendelianViolations",
            Files::Single,
        )
    },
    Verb {
        input: "VCF",
        about: Some(
            "combines arrays VCFs of different samples and one site list, as Picard's \
             CombineGenotypingArrayVcfs does: the records read in lock step, the headers merged \
             less the sample-specific lines, the genotypes pooled and AC, AF and AN counted \
             anew, with a .tbi or .idx always. A text file of paths, one per line, is read as \
             Picard reads it.",
        ),
        writes: "VCF",
        reads_stdin: false,
        ignores: &[(Key::Sample, "a VCF keeps its own sample columns")],
        ..verb(
            "combine-genotyping-array-vcfs",
            "CombineGenotypingArrayVcfs",
            Files::Bam,
        )
    },
    Verb {
        input: "VCF",
        about: Some(
            "writes the single-sample VCF with each genotype replaced by the zCall alleles of \
             --ped-file (GT and GTZ), the original genotype kept as GTA, AN, AC and AF \
             recomputed and zthresh_X and zthresh_Y set from --zcall-thresholds-file, as \
             Picard's MergePedIntoVcf does; -o gets a .tbi beside a .vcf.gz, an .idx beside a \
             .vcf.",
        ),
        writes: "VCF",
        reads_stdin: false,
        reads: &["PED_FILE", "MAP_FILE", "ZCALL_THRESHOLDS_FILE"],
        ignores: &[(Key::Sample, "the VCF keeps its one sample column")],
        ..verb("merge-ped-into-vcf", "MergePedIntoVcf", Files::Bam)
    },
    Verb {
        input: "LIST",
        about: Some(
            "lifts the intervals of an interval list through a UCSC chain file, as Picard's \
             LiftOverIntervalList does: an interval is lifted when exactly one chain maps at \
             least --min-liftover-pct of its bases (default 0.95, a fraction), the span \
             covering the gaps inside it and the strand flipped on a minus chain. -o gets the \
             lifted list, sorted under the dictionary of --sequence-dictionary; --reject gets \
             the intervals no chain lifted, in input order. Exits 1 when any was rejected.",
        ),
        writes: "interval list",
        reads: &["CHAIN", "SEQUENCE_DICTIONARY"],
        also_writes: &["REJECT"],
        reads_stdin: false,
        ignores: &[
            (Key::Threads, "no record is read"),
            (Key::Sample, "an interval list has no sample"),
        ],
        ..verb(
            "lift-over-interval-list",
            "LiftOverIntervalList",
            Files::Bam,
        )
    },
    Verb {
        input: "LIST",
        about: Some(
            "writes the bases of each interval of --interval-list as a FASTA record, as \
             Picard's ExtractSequences does: the interval's name as the header, the bases of \
             -R wrapped every --line-length (default 80), a negative-strand interval \
             reverse-complemented (A, C, G and T only; case and other codes kept), in file \
             order. The FASTA needs its .fai; with a .dict beside it the list's dictionary \
             must equal it.",
        ),
        writes: "FASTA",
        reads_stdin: false,
        reads: &["INTERVAL_LIST"],
        ignores: &[
            (Key::Threads, "no record is read"),
            (Key::Sample, "a FASTA has no sample"),
        ],
        ..verb("extract-sequences", "ExtractSequences", Files::Bam)
    },
    Verb {
        input: "GFF",
        about: Some(
            "sorts the features of a GFF3 by contig and start as Picard's SortGff does: \
             contigs in --sequence-dictionary order, else by name, ties in Picard's order; \
             -o gets the comments, the sequence regions, then the features with ### where no \
             later feature links to an earlier one.",
        ),
        writes: "GFF3",
        reads_stdin: false,
        reads: &["SEQUENCE_DICTIONARY"],
        ignores: &[
            (Key::Threads, "no record is read"),
            (Key::Sample, "a GFF3 has no sample"),
        ],
        aliases: &[("N_RECORDS_IN_MEMORY", "nRecordsInMemory")],
        ..verb("sort-gff", "SortGff", Files::Bam)
    },
    Verb {
        input: "FASTQ",
        about: Some(
            "writes unaligned records from a FASTQ, or two of a pair, as Picard's FastqToSam \
             does: -o gets @HD, one @RG line (--sample-name, --read-group-name and the other \
             read group options) and the --comment lines, then one record per FASTQ record \
             (flags 77 and 141 for a pair) in --sort-order (default queryname). Qualities are \
             read as --quality-format, else as the format the first 10,000 records show.",
        ),
        writes: "BAM",
        reads: &["FASTQ2"],
        ignores: &[(Key::Sample, "--sample-name names the read group's sample")],
        positional: &["FASTQ", "FASTQ2"],
        usage: Some((
            "FASTQ [FASTQ2]",
            "FASTQ=... SAMPLE_NAME=... OUTPUT=... [KEY=VALUE ...]",
        )),
        ..verb("fastq-to-sam", "FastqToSam", Files::Bam)
    },
    Verb {
        about: Some(
            "writes the reads of a SAM, BAM or CRAM as FASTQ, as Picard's SamToFastq does: \
             single-end reads and first ends to -o, second ends to --second-end-fastq, as /1 \
             and /2, a pair when its second record comes; or with --output-per-rg a FASTQ per \
             read group in --output-dir. A name ending in .gz is gzip. The files are renamed \
             into place after the last record; a run that fails leaves none.",
        ),
        writes: "FASTQ",
        optional_output: true,
        also_writes: &["SECOND_END_FASTQ", "UNPAIRED_FASTQ"],
        ..verb("sam-to-fastq", "SamToFastq", Files::Bam)
    },
    Verb {
        about: Some(
            "writes the FASTQ files of sam-to-fastq, and one more FASTQ per \
             --sequence-tag-group whose bases are the values of those tags, as Picard's \
             SamToFastqWithTags does: CR_UR.fastq for --sequence-tag-group CR,UR beside -o, \
             qualities from --quality-tag-group or ~ per base.",
        ),
        writes: "FASTQ",
        optional_output: true,
        also_writes: &["SECOND_END_FASTQ", "UNPAIRED_FASTQ"],
        ..verb("sam-to-fastq-with-tags", "SamToFastqWithTags", Files::Bam)
    },
    Verb {
        about: Some(
            "writes the reads of a SAM, BAM or CRAM as binary fastq (bfq) files into the \
             directory -o (Picard: ANALYSIS_DIR; made when missing), as Picard's BamToBfq does: \
             PREFIX.CHUNK.END.bfq, each a gzip file of records (name, base count, one byte \
             per base). --flowcell-barcode (--lane) or --output-file-prefix names the files, \
             --paired-run true or false is required. Every file is renamed into place after \
             the last record; a run that fails leaves none.",
        ),
        writes: "bfq files",
        directory: true,
        optional_output: true,
        output_option: "ANALYSIS_DIR",
        ..verb("bam-to-bfq", "BamToBfq", Files::Bam)
    },
    Verb {
        input: "FILE",
        about: Some(
            "checks a SAM, BAM or CRAM as Picard's ValidateSamFile does: its header, read              groups, records, flags, CIGARs, mates, sort order, tags and, for a BAM, the index              beside it. --mode VERBOSE writes one line per error, SUMMARY a count per type;              the report goes to -o or standard output, with one row per type counted for              --format-free readers. Exit 0 clean, 1 warnings only, 2 errors and warnings, 3              errors only, 255 when Picard throws (no file is written). --reference names the              FASTA a CRAM is decoded against and the NM tags are checked against.",
        ),
        writes: "report",
        reads: &["REFERENCE_SEQUENCE"],
        ignores: &[
            (
                Key::Threads,
                "the file is read by one thread, as Picard reads it",
            ),
            (Key::Sample, "a validation has no sample"),
        ],
        ..verb("validate-sam-file", "ValidateSamFile", Files::Single)
    },
    Verb {
        about: Some(
            "error rates of the bases of a coordinate-sorted BAM against --reference (its \
             .fai and .dict beside it), as Picard's CollectSamErrorMetrics writes them: one \
             file per --error-metrics directive, PREFIX.<error>_by_<stratifiers> plus \
             --file-extension, rows in the order of their key. Without --error-metrics the 26 \
             default files; null clears them. --vcf skips the loci its variants cover, \
             --intervals keeps the loci inside every list.",
        ),
        reads: &["VCF", "INTERVALS"],
        ..verb("sam-error", "CollectSamErrorMetrics", Files::Prefix)
    },
    Verb {
        input: "LIST",
        about: Some(
            "designs hybrid-selection baits over the targets of an interval list as Picard's \
             BaitDesigner does: --design-name names every file, -R is read start to end (a \
             .dict beside it must equal the list's), --design-strategy FixedOffset (default), \
             CenteredConstrained or Simple. -o DIR gets NAME.targets.interval_list, \
             .baits.interval_list, .design_parameters.txt, .design.fasta and \
             .poolN.design.fasta and .txt per --pool-size baits (0 writes none); without -o the \
             directory is NAME in the current directory. Every file is renamed into place \
             after the last; a run that fails leaves none.",
        ),
        writes: "bait files",
        reads: &["TARGETS", "REFERENCE_SEQUENCE"],
        reads_stdin: false,
        directory: true,
        optional_output: true,
        output_option: "OUTPUT_DIRECTORY",
        positional: &["TARGETS"],
        ignores: &[(Key::Threads, "no record is read")],
        ..verb("bait-designer", "BaitDesigner", Files::Bam)
    },
    verb(
        "quality-yield-flow",
        "CollectQualityYieldMetricsFlow",
        Files::Single,
    ),
    Verb {
        input: "DIR",
        about: Some(
            "writes the lane and phasing metrics of an Illumina run folder as Picard's \
             CollectIlluminaLaneMetrics does: PREFIX.illumina_lane_metrics (the cluster \
             density per lane) and PREFIX.illumina_phasing_metrics (the median phasing and \
             prephasing of the first and second template read per lane) into the directory -o, \
             from InterOp/TileMetricsOut.bin (versions 2 and 3) and, for version 3, the \
             EmpiricalPhasingMetricsOut.bin files. --output-prefix is required; \
             --read-structure defaults to the Read elements of RunInfo.xml; \
             --file-extension is added to both names with no dot.",
        ),
        writes: "metrics files",
        reads_stdin: false,
        directory: true,
        output_option: "OUTPUT_DIRECTORY",
        positional: &["RUN_DIRECTORY"],
        ignores: &[
            (Key::Threads, "the InterOp files are read by one thread"),
            (Key::Sample, "a run folder has no sample"),
        ],
        ..verb("illumina-lane", "CollectIlluminaLaneMetrics", Files::Bam)
    },
    Verb {
        input: "DIR",
        about: Some(
            "checks the BaseCalls directory of an Illumina run folder as Picard's \
             CheckIlluminaDirectory does: for each --lanes, the BCL, filter and position files \
             of every expected tile and cycle (or the CBCL headers against their sizes), each \
             missing or odd file a log line on standard error. A failed check writes the count \
             to ./errors.count in the working directory and exits 1. --fake-files and \
             --link-locs true are refused: they write into the run folder.",
        ),
        writes: "rows",
        reads_stdin: false,
        positional: &["BASECALLS_DIR"],
        ignores: &[
            (
                Key::Threads,
                "the files are listed and their headers read by one thread",
            ),
            (Key::Sample, "a run folder has no sample"),
        ],
        ..verb(
            "check-illumina-directory",
            "CheckIlluminaDirectory",
            Files::Single,
        )
    },
    Verb {
        input: "DIR",
        about: Some(
            "classifies the clusters of one lane of an Illumina BaseCalls directory that failed \
             the filter, as Picard's CollectHiSeqXPfFailMetrics does: read 0 of 24T as EMPTY, \
             POLYCLONAL, MISALIGNED or UNKNOWN. -o is the basename of PREFIX.pffail_summary_metrics \
             and, with --prob-explicit-reads above 0, PREFIX.pffail_detailed_metrics. A tile that \
             fails while it is read exits 4 with no file.",
        ),
        reads_stdin: false,
        positional: &["BASECALLS_DIR"],
        ignores: &[
            (Key::Threads, "--num-processors sets the tiles read at once"),
            (Key::Sample, "a run folder has no sample"),
        ],
        ..verb(
            "hi-seq-x-pf-fail",
            "CollectHiSeqXPfFailMetrics",
            Files::Prefix,
        )
    },
    Verb {
        input: "DIR",
        about: Some(
            "matches the barcode reads of every cluster of the given lanes of an Illumina \
             BaseCalls directory against --barcode or --barcode-file, as Picard's \
             ExtractIlluminaBarcodes does: one s_<lane>_<tile>_barcode.txt per tile in \
             --output-dir (default the BaseCalls directory) and the BarcodeMetric rows in -o. A \
             tile that fails while it is read exits 4 with no file.",
        ),
        reads_stdin: false,
        positional: &["BASECALLS_DIR"],
        ignores: &[
            (Key::Threads, "--num-processors sets the tiles read at once"),
            (Key::Sample, "a run folder has no sample"),
        ],
        ..verb(
            "extract-illumina-barcodes",
            "ExtractIlluminaBarcodes",
            Files::Single,
        )
    },
    Verb {
        input: "DIR",
        about: Some(
            "counts the clusters and PF clusters of one lane of an Illumina BaseCalls \
             directory per barcode of its s_<lane>_<tile>_barcode.txt files, as Picard's \
             CollectIlluminaBasecallingMetrics does: one IlluminaBasecallingMetrics row per \
             barcode of --input (the barcode list) or of the tile files, then the lane row. \
             Without --input every cluster counts in one row.",
        ),
        reads_stdin: false,
        positional: &["BASECALLS_DIR"],
        ignores: &[
            (
                Key::Threads,
                "the tiles are read one after another, as in Picard",
            ),
            (Key::Sample, "a run folder has no sample"),
        ],
        requires_output: true,
        ..verb(
            "illumina-basecalling",
            "CollectIlluminaBasecallingMetrics",
            Files::Single,
        )
    },
    Verb {
        input: "DIR",
        about: Some(
            "converts one or more lanes of an Illumina BaseCalls directory (BCL or CBCL) into \
             FASTQ files per template ({prefix}.{n}.fastq[.gz]), sample barcode \
             ({prefix}.barcode_{n}.fastq[.gz]) and molecular index ({prefix}.index_{n}.fastq[.gz]) \
             read, as Picard's IlluminaBasecallsToFastq does. Give -o (OUTPUT_PREFIX) for a \
             non-demultiplexed run or --multiplex-params to demultiplex by barcode.",
        ),
        writes: "FASTQ",
        optional_output: true,
        output_option: "OUTPUT_PREFIX",
        reads_stdin: false,
        positional: &["BASECALLS_DIR"],
        ignores: &[
            (Key::Threads, "--num-processors sets the tile workers"),
            (Key::Sample, "a run folder has no sample"),
        ],
        aliases: &[("IGNORE_UNEXPECTED", "IGNORE_UNEXPECTED_BARCODES")],
        ..verb(
            "illumina-basecalls-to-fastq",
            "IlluminaBasecallsToFastq",
            Files::Bam,
        )
    },
    Verb {
        input: "DIR",
        about: Some(
            "converts one or more lanes of an Illumina BaseCalls directory (BCL or CBCL) into \
             unaligned SAM, BAM or CRAM files with Picard's @RG headers, XN/BC/QT/RX/QX tags and \
             XT adapter marks, as Picard's IlluminaBasecallsToSam does. Give -o (OUTPUT) with \
             --sample-alias for a non-barcoded run or --library-params to demultiplex by barcode.",
        ),
        writes: "BAM",
        optional_output: true,
        reads_stdin: false,
        positional: &["BASECALLS_DIR"],
        ignores: &[
            (Key::Threads, "--num-processors sets the tile workers"),
            (Key::Sample, "a run folder has no sample"),
        ],
        aliases: &[
            ("SM", "SAMPLE_ALIAS"),
            ("LB", "LIBRARY_NAME"),
            ("CN", "SEQUENCING_CENTER"),
        ],
        ..verb(
            "illumina-basecalls-to-sam",
            "IlluminaBasecallsToSam",
            Files::Bam,
        )
    },
    Verb {
        input: "BPM",
        about: Some(
            "converts an Illumina Bead Pool Manifest (.bpm) and cluster file (.egt) into an \
             Illumina normalization manifest (.bpm.csv), as Picard's \
             BpmToNormalizationManifestCsv does. Best effort (tier D).",
        ),
        writes: "CSV",
        reads_stdin: false,
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "a manifest has no sample"),
        ],
        ..verb(
            "bpm-to-normalization-manifest-csv",
            "BpmToNormalizationManifestCsv",
            Files::Bam,
        )
    },
    Verb {
        input: "GTC",
        about: Some(
            "compares two Illumina GTC files on the same BPM chip manifest, ignoring variable \
             dates and sample metadata and comparing float arrays to 3 decimal places, as \
             Picard's CompareGtcFiles does: exits 1 when they differ. Best effort (tier D).",
        ),
        writes: "differences",
        reads_stdin: false,
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "a comparison has no sample"),
        ],
        ..verb("compare-gtc-files", "CompareGtcFiles", Files::Single)
    },
    Verb {
        input: "CSV",
        about: Some(
            "creates an Extended Illumina Manifest (.extended.csv), report file and optional bad \
             assays file from a standard Illumina text manifest (.csv), as Picard's \
             CreateExtendedIlluminaManifest does. Best effort (tier D).",
        ),
        writes: "CSV",
        reads_stdin: false,
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "a manifest has no sample"),
        ],
        ..verb(
            "create-extended-illumina-manifest",
            "CreateExtendedIlluminaManifest",
            Files::Bam,
        )
    },
    Verb {
        input: "GTC",
        about: Some(
            "converts an Illumina GTC file into a sorted, indexed VCF/VCF.GZ/BCF using an \
             Extended Illumina Manifest (.extended.csv), cluster file (.egt), BPM manifest \
             (.bpm) and GRCh37 reference FASTA, as Picard's GtcToVcf does. Best effort (tier D).",
        ),
        writes: "VCF",
        reads_stdin: false,
        ignores: &[(Key::Sample, "sample alias is given with --sample-alias")],
        ..verb("gtc-to-vcf", "GtcToVcf", Files::Bam)
    },
    Verb {
        input: "VCF",
        about: Some(
            "converts one or more genotyping-array VCFs into an Illumina adpc.bin binary \
             intensity file, a samples file and a marker-count file, as Picard's VcfToAdpc does.",
        ),
        writes: "ADPC",
        reads_stdin: false,
        positional: &["VCF"],
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "sample names come from the input VCF headers"),
        ],
        ..verb("vcf-to-adpc", "VcfToAdpc", Files::Bam)
    },
    Verb {
        input: "FASTQ",
        reads_stdin: false,
        about: Some(
            "single-pass FASTQ quality control without alignment: yield, Q20/Q30, GC/N content, \
             per-cycle quality and base composition, FastQC cumulative adapter content by cycle, \
             bounded overrepresented sequences (100,000-prefix cap), and per-tile Illumina \
             quality drops (not a Picard tool).",
        ),
        reads: &["FASTQ2"],
        also_writes: &["OVERREPRESENTED_OUTPUT", "TILE_QUALITY_OUTPUT"],
        positional: &["FASTQ", "FASTQ2"],
        usage: Some((
            "FASTQ [FASTQ2]",
            "FASTQ=... [FASTQ2=...] [O=...] [KEY=VALUE ...]",
        )),
        ignores: &[
            (Key::Threads, "single-pass sequential FASTQ reader"),
            (Key::Sample, "FASTQ records carry no @RG sample"),
        ],
        ..verb("fastq", "CollectFastqMetrics", Files::Single)
    },
    Verb {
        input: "VCF",
        reads_stdin: false,
        about: Some(
            "single-pass VCF/BCF quality control whose site and per-sample counts match bcftools \
             stats (records, SNPs, MNPs, indels, multiallelics, transitions/transversions, \
             indel-length histogram, and per-sample het/hom/missing/DP/GQ; not a Picard tool).",
        ),
        reads: &["INTERVALS"],
        ignores: &[
            (Key::Threads, "single-pass sequential VCF reader"),
            (Key::Sample, "use --sample to select one VCF sample"),
        ],
        ..verb("variant-qc", "CollectVariantQcMetrics", Files::Single)
    },
    Verb {
        input: "VCF",
        reads_stdin: false,
        about: Some(
            "benchmarks a call VCF against a truth VCF stratified by variant type and indel size \
             bin after Tan et al. (2015) parsimonious left-alignment and trimming against -R \
             (not a Picard tool).",
        ),
        reads: &["CALL_VCF", "CONFIDENT_REGIONS"],
        positional: &["TRUTH_VCF", "CALL_VCF"],
        usage: Some((
            "TRUTH_VCF CALL_VCF",
            "TRUTH_VCF=... CALL_VCF=... [O=...] [KEY=VALUE ...]",
        )),
        ignores: &[
            (Key::Threads, "single-pass VCF benchmarking"),
            (
                Key::Sample,
                "use --truth-sample and --call-sample to pick VCF samples",
            ),
        ],
        ..verb(
            "stratified-concordance",
            "CollectStratifiedConcordanceMetrics",
            Files::Single,
        )
    },
    Verb {
        about: Some(
            "computes single-pass sample SNP identity counts over common autosomal sites, \
             writes a portable SiteCounts sketch (bammetrics.sketch/1), and optionally compares \
             against another sketch (not a Picard tool).",
        ),
        reads: &["SITES", "COMPARE_SKETCH"],
        also_writes: &["SKETCH_OUTPUT"],
        ..verb("identity", "CollectIdentityMetrics", Files::Single)
    },
    Verb {
        about: Some(
            "estimates DNA sample contamination (FREEMIX) via maximum likelihood over common \
             biallelic autosomal SNPs; reports INCOMPLETE under MIN_SITES (default 5,000; not a \
             Picard tool).",
        ),
        reads: &["SITES"],
        ..verb(
            "contamination",
            "CollectContaminationMetrics",
            Files::Single,
        )
    },
    Verb {
        input: "SKETCH",
        reads_stdin: false,
        about: Some(
            "computes pairwise KING-robust relatedness, IBS0/IBS1/IBS2, concordance, and \
             identity LOD across explicitly passed SiteCounts sketch files (bammetrics.sketch/1); \
             never discovers directories or stores state (not a Picard tool).",
        ),
        ignores: &[
            (Key::Threads, "no BAM is read"),
            (Key::Sample, "each row names a sample pair"),
        ],
        ..verb("relatedness", "CollectRelatednessMetrics", Files::Single)
    },
    Verb {
        about: Some(
            "computes cfDNA fragmentomics metrics: fragment-length distribution (reusing \
             CollectInsertSizeMetrics), short/mononucleosome/dinucleosome ratios, and 5-prime \
             4-mer end-motif diversity (not a Picard tool).",
        ),
        also_writes: &["END_MOTIF_OUTPUT"],
        ..verb("fragment", "CollectFragmentMetrics", Files::Single)
    },
];

/// What `fifo-buffer` says on standard error unless `-q` is given: the
/// pipe it buffers is one `bammetrics chain` does not have.
pub const CHAIN_NOTE: &str = "bammetrics chain runs its steps in one process and removes the \
                              pipe this buffer serves (-q drops this line)";

/// Verb spellings every verb's rows take, beside a verb's own
/// [`Verb::aliases`]: `--reference` is `REFERENCE_SEQUENCE` as in 0.12.
const SHARED_ALIASES: &[(&str, &str)] = &[("REFERENCE", "REFERENCE_SEQUENCE")];

/// The verb named `name`.
pub fn find(name: &str) -> Option<&'static Verb> {
    VERBS.iter().find(|v| v.name == name)
}

/// The verb that runs Picard class `class`.
pub fn for_class(class: &str) -> Option<&'static Verb> {
    VERBS.iter().find(|v| v.class == class)
}

/// The shared flags of section 2.2 every verb takes.
pub fn shared_flags() -> Vec<Flag> {
    vec![
        Flag::new(
            Key::Threads,
            "threads",
            &["@"],
            Ty::Int,
            &format!(
                "BGZF decompression threads, or CRAM container decoders (default: available \
                 cores, at most 8; {} here; 0 counts as 1).",
                pass::default_threads()
            ),
        )
        .names(&["THREADS"])
        .placeholder("N"),
        Flag::new(
            Key::Quiet,
            "quiet",
            &["q"],
            Ty::Bool,
            "No notes on standard error.",
        ),
        Flag::new(
            Key::Verbose,
            "verbose",
            &["v"],
            Ty::Bool,
            "Print the Picard command line and each file written on standard error.",
        ),
        Flag::new(Key::Help, "help", &["h"], Ty::Bool, "This help."),
    ]
}

impl Verb {
    pub fn tool(&self) -> &'static Tool {
        registry::find(self.class).expect("every verb names a registered tool")
    }

    /// The Picard option `-o` names for a [`Files::Bam`] verb: `OUTPUT`, or
    /// the file row of a tool that has no `OUTPUT` (`sam-to-fastq` writes
    /// `FASTQ`). A verb whose `-o` fills a value option (`bam-to-bfq`:
    /// `ANALYSIS_DIR`) names it in `output_option`.
    fn bam_output(&self) -> &'static str {
        let tool = self.tool();
        let rejects_output = tool
            .table_with_rejected()
            .iter()
            .any(|o| o.picard() == "OUTPUT" && o.kind == Kind::Rejected);
        if rejects_output {
            tool.output_name()
        } else {
            "OUTPUT"
        }
    }

    /// The help of `-o` for a verb whose one file is a BAM: what else the
    /// name of the file can ask for.
    fn bam_output_help(&self) -> &'static str {
        use bammetrics_core::{
            add_comments_to_bam, gather_bam_files, mark_duplicates, replace_sam_header,
        };
        if self.class == add_comments_to_bam::TOOL.name {
            // BGZF blocks are copied, whatever the input.
            "The BAM to write; - writes standard output. Required."
        } else if self.class == mark_duplicates::TOOL.name {
            "The BAM to write, or a CRAM (with -R) for a name ending in .cram; - writes \
             standard output. Required."
        } else if self.class == gather_bam_files::TOOL.name {
            "The BAM to write; with a SAM or CRAM input, SAM text for a name ending in .sam \
             or a CRAM (with -R) for one ending in .cram. - writes standard output. Required."
        } else if self.class == replace_sam_header::TOOL.name {
            "The BAM to write; when the input name does not end in .bam, SAM text for a name \
             ending in .sam or a CRAM (with -R) for one ending in .cram. - writes standard \
             output. Required."
        } else {
            "The BAM to write, SAM text for a name ending in .sam, or a CRAM (with -R) for \
             one ending in .cram; - writes standard output. Required."
        }
    }

    /// The verb's flags: input, output, `--format` and `--sample`, every
    /// row of the tool's option table, then the shared flags.
    pub fn flags(&self) -> Vec<Flag> {
        let mut flags = self.flags_with_files();
        if self.copies_stream() {
            // Bytes to standard output: no file, no format, no sample.
            flags.retain(|f| !names_a_file(f.key));
        }
        flags
    }

    /// [`Verb::flags`] with the `-o`, `--format` and `--sample` a stream
    /// verb drops: [`Verb::file_option_error`] parses against them.
    fn flags_with_files(&self) -> Vec<Flag> {
        let tool = self.tool();
        let table = tool.table();
        let mut flags = Vec::new();
        // A secondary `INPUT` (`illumina-basecalling`: the barcode list) is
        // an ordinary `--input` value flag below, not the positional input.
        if let Some(input) = table.iter().find(|o| o.picard() == "INPUT" && !o.secondary) {
            let stdin = if self.input == "FASTA" {
                ". Standard input and pipes are refused: the FASTA is read through its .fai."
            } else if self.reads_stdin {
                "; - reads standard input."
            } else if tool.name == check_terminator_block::TOOL.name {
                ". Standard input and pipes are refused: the last bytes of the file are read."
            } else {
                ". Standard input and pipes are refused: the tool reads each input twice."
            };
            let mut flag = Flag::new(
                Key::Input,
                "input",
                &["i"],
                Ty::Path,
                &format!("{} The positional argument{stdin}", input.help),
            )
            .names(input.names)
            .placeholder(self.input);
            flag.repeated = input.repeated;
            flags.push(flag);
        }
        let bam_output = self.bam_output();
        let output_names: Vec<&'static str> = table
            .iter()
            .filter(|o| {
                o.kind == Kind::Output && (self.files != Files::Bam || o.picard() == bam_output)
            })
            .flat_map(|o| o.names.iter().copied())
            .chain(["OUTPUT", "O"])
            .collect();
        let (placeholder, help) = match self.files {
            Files::Bam if self.directory => (
                "DIR",
                if self.output_option != "OUTPUT" {
                    format!(
                        "The directory the files go to, made when missing (Picard: {}; --{} \
                         spells it too).",
                        self.output_option,
                        self.output_option.to_lowercase().replace('_', "-")
                    )
                } else if self.default_output.is_some() {
                    "The directory the files go to, made when missing; the current directory \
                     without -o."
                        .to_owned()
                } else {
                    "The directory the files go to, made when missing. Required.".to_owned()
                },
            ),
            Files::Bam if self.default_output.is_some() => (
                "FILE",
                format!(
                    "The {} to write; - writes standard output. Without -o it goes beside the \
                     input, named as Picard names it.",
                    self.writes
                ),
            ),
            Files::Bam if self.class == bammetrics_core::fix_mate_information::TOOL.name => (
                "FILE",
                "The BAM to write, SAM text for a name ending in .sam, or a CRAM (with -R) for \
                 one ending in .cram; - writes standard output. Without -o the one input BAM \
                 is rewritten in place."
                    .to_owned(),
            ),
            Files::Bam if self.optional_output => (
                "FILE",
                format!(
                    "The {} to write; - writes standard output. Without -o none is written.",
                    self.writes
                ),
            ),
            Files::Bam if !self.writes.contains("BAM") => (
                "FILE",
                format!(
                    "The {} to write; - writes standard output. Required.",
                    self.writes
                ),
            ),
            Files::Bam => ("BAM", self.bam_output_help().to_owned()),
            Files::Single if self.requires_output => (
                "FILE",
                format!("The {}; - writes standard output. Required.", self.writes),
            ),
            Files::Single => (
                "FILE",
                format!(
                    "The {}; standard output without one, or with -.",
                    self.writes
                ),
            ),
            Files::Prefix => (
                "PREFIX",
                "Output prefix (default ./ plus the input name without its extension); a \
                 directory gets that name as the file part."
                    .to_owned(),
            ),
        };
        flags.push(
            Flag::new(Key::Output, "output", &["o", "O"], Ty::Path, &help)
                .names(&output_names)
                .placeholder(placeholder),
        );
        let format_help = match self.files {
            Files::Single => format!(
                "picard (the {}), json, tsv, jsonl, human, csv, markdown, parquet, xlsx, docx \
                 or sql. A list (picard,json) writes the first to -o and each further one beside \
                 it, as FILE.json.",
                self.writes
            ),
            Files::Prefix => "picard first: this verb writes several Picard files. A list \
                              (picard,json) adds each further format beside every metrics file, \
                              as FILE.json."
                .to_owned(),
            Files::Bam if self.directory => {
                format!("picard only: the {} have no other form.", self.writes)
            }
            Files::Bam if !self.writes_metrics() => {
                format!("picard only: the {} has no other form.", self.writes)
            }
            Files::Bam => "picard first: this verb writes a BAM and a Picard metrics file. A list \
                           (picard,json) adds each further format beside the metrics file, as \
                           FILE.json."
                .to_owned(),
        };
        flags.push(
            Flag::new(Key::Format, "format", &[], Ty::Text, &format_help).placeholder("FORMAT"),
        );
        // A tool with its own `SAMPLE` option (`independent-replicate`: the
        // VCF sample) keeps `--sample` for it; the json and jsonl forms then
        // name the sample from `@RG SM`, else the input name.
        let own_sample = tool.options.iter().any(|opt| opt.picard() == "SAMPLE");
        if self.files == Files::Single && !own_sample {
            flags.push(
                Flag::new(
                    Key::Sample,
                    "sample",
                    &[],
                    Ty::Text,
                    "Sample name for the json and jsonl forms (default the first @RG SM, else the input \
                     name); never written into a Picard file.",
                )
                .placeholder("NAME"),
            );
        }
        if self.name == "hs-metrics" {
            flags.push(
                Flag::new(
                    Key::Own("panel"),
                    "panel",
                    &[],
                    Ty::Path,
                    "Baits and targets in one file: --bait-intervals FILE --target-intervals FILE.",
                )
                .placeholder("FILE"),
            );
        }
        let shared = shared_flags();
        for opt in table {
            // `QUIET=true` reads as the shared `--quiet`.
            let is_shared = shared.iter().any(|f| f.long == opt.kebab());
            // A BAM verb's `-o` is its `OUTPUT`; its metrics file row stays a flag.
            let output_row = match self.files {
                Files::Bam => opt.picard() == bam_output,
                _ => opt.kind == Kind::Output,
            };
            if (opt.picard() == "INPUT" && !opt.secondary) || output_row || is_shared {
                continue;
            }
            let mut names: Vec<&'static str> = opt.names.to_vec();
            // The row `-o` fills (`bait-designer`: `OUTPUT_DIRECTORY`, short
            // `O`) leaves the names `-o` spells to it, and so does a row whose
            // Picard short is `O` though `-o` fills another (`illumina-lane`:
            // `OUTPUT_PREFIX`, which the verb spells `--output-prefix`).
            if self.output_option != "OUTPUT" {
                names.retain(|n| *n == opt.picard() || !output_names.contains(n));
            }
            names.extend(
                self.aliases
                    .iter()
                    .chain(SHARED_ALIASES)
                    .filter(|(_, target)| *target == opt.picard())
                    .map(|(alias, _)| *alias),
            );
            let help = match opt.kind {
                // A tool's own ignored row (`build-bam-index`) decodes nothing.
                Kind::Ignored(why)
                    if opt.picard() == "REFERENCE_SEQUENCE"
                        && opt.kind != registry::REFERENCE_NOT_DECODED.kind
                        && !tool.options.iter().any(|own| own.picard() == opt.picard()) =>
                {
                    format!("Decodes a CRAM input; for a BAM accepted and ignored: {why}.")
                }
                Kind::Ignored(registry::STRINGENCY_UNREAD) => {
                    "How SAM text input is checked: STRICT (default), LENIENT or SILENT. A BAM \
                     or CRAM is read the same at every value."
                        .to_owned()
                }
                // The value is checked as Picard parses the enum.
                Kind::Ignored(why) if opt.picard() == "VALIDATION_STRINGENCY" => {
                    format!("Checked, then ignored: {why}.")
                }
                Kind::Ignored(why) => format!("Accepted and ignored: {why}."),
                _ if opt.required => format!("{} Required.", opt.help),
                _ => opt.help.to_owned(),
            };
            let mut flag = Flag::new(Key::Picard(opt.picard()), &opt.kebab(), &[], opt.ty, &help)
                .names(&names)
                .placeholder(opt.ty.placeholder());
            flag.repeated = opt.repeated;
            flag.required = opt.required;
            flags.push(flag);
        }
        flags.extend(shared);
        for flag in &mut flags {
            if let Some((key, why)) = self.ignores.iter().find(|(key, _)| *key == flag.key) {
                // `threads` checks an ignored count as it checks any other.
                flag.help = if *key == Key::Threads {
                    format!("Checked, then ignored: {why}.")
                } else {
                    format!("Accepted and ignored: {why}.")
                };
            }
        }
        flags
    }

    /// The suffixes the verb appends to the `-o` prefix, one per file it
    /// writes, the dot included; empty for a verb with no prefix naming.
    /// `qc` and the Picard face take the same names from
    /// `multiple_metrics::file_extensions`; a tool that names its own
    /// files has its constants here. The listing and its test read this.
    pub fn extensions(&self) -> Vec<String> {
        use bammetrics_core::{
            arrays, artifact_to_oxog, genotype_concordance as gc, multiple_metrics, rrbs_metrics,
            sequencing_artifact as artifact, variant_calling_metrics as calling,
        };
        let dotted = |names: &[&str]| names.iter().map(|n| format!(".{n}")).collect();
        const ARTIFACT: [&str; 5] = [
            artifact::PRE_ADAPTER_DETAILS_EXT,
            artifact::PRE_ADAPTER_SUMMARY_EXT,
            artifact::BAIT_BIAS_DETAILS_EXT,
            artifact::BAIT_BIAS_SUMMARY_EXT,
            artifact::ERROR_SUMMARY_EXT,
        ];
        match self.class {
            // The artifact program names its own five files.
            "CollectMultipleMetrics" => multiple_metrics::program_extensions()
                .into_iter()
                .chain(ARTIFACT)
                .map(str::to_owned)
                .collect(),
            "CollectVariantCallingMetrics" | "AccumulateVariantCallingMetrics" => {
                dotted(&[calling::DETAIL_EXTENSION, calling::SUMMARY_EXTENSION])
            }
            "GenotypeConcordance" => dotted(&[
                gc::SUMMARY_EXTENSION,
                gc::DETAIL_EXTENSION,
                gc::CONTINGENCY_EXTENSION,
            ]),
            "CollectSequencingArtifactMetrics" => ARTIFACT.map(str::to_owned).to_vec(),
            // The 26 default directives; ERROR_METRICS changes the set.
            "CollectSamErrorMetrics" => {
                bammetrics_core::sam_error_metrics::directive::default_suffixes()
            }
            "ConvertSequencingArtifactToOxoG" => {
                vec![artifact_to_oxog::OXOG_METRICS_EXT.to_owned()]
            }
            "CollectRrbsMetrics" => dotted(&[
                rrbs_metrics::SUMMARY_EXTENSION,
                rrbs_metrics::DETAIL_EXTENSION,
            ]),
            "CollectHiSeqXPfFailMetrics" => vec![
                hiseqx_pf_fail_metrics::SUMMARY_EXTENSION.to_owned(),
                hiseqx_pf_fail_metrics::DETAIL_EXTENSION.to_owned(),
            ],
            "CreateBafRegressMetricsFile" => dotted(&[arrays::baf_regress::EXTENSION]),
            "CreateVerifyIDIntensityContaminationMetricsFile" => {
                dotted(&[arrays::verify_id_intensity::EXTENSION])
            }
            "CollectArraysVariantCallingMetrics" => dotted(&[
                arrays::variant_calling::DETAIL_EXTENSION,
                arrays::variant_calling::SUMMARY_EXTENSION,
                arrays::variant_calling::CONTROL_EXTENSION,
            ]),
            class => multiple_metrics::file_extensions(class)
                .unwrap_or(&[])
                .iter()
                .map(|(_, extension)| (*extension).to_owned())
                .collect(),
        }
    }

    fn ignored(&self, key: Key) -> bool {
        self.ignores.iter().any(|(k, _)| *k == key)
    }

    /// `bammetrics <verb> --help`.
    pub fn help(&self) -> String {
        let tool = self.tool();
        let (input, redirects) = match self.usage {
            Some((arguments, _)) => (format!("{arguments} "), ""),
            None if self.copies_stream() => (String::new(), " < IN > OUT"),
            None => (format!("[{}] ", self.input), ""),
        };
        let picard = match self.usage {
            Some((_, arguments)) => arguments,
            None if tool.takes_input() => "I=... [KEY=VALUE ...]",
            None => "KEY=... [KEY=VALUE ...]",
        };
        let mut text = format!(
            "bammetrics {}: {}, {}\n\nUsage: bammetrics {} {input}[OPTIONS]{redirects}\n       \
             bammetrics {} {picard}   (Picard syntax)\n\n",
            self.name,
            tool.name,
            self.about.unwrap_or(tool.summary),
            self.name,
            tool.name,
        );
        text.push_str(
            "Every option also reads as --PICARD_KEY VALUE and PICARD_KEY=VALUE. A boolean \
             takes --x, --no-x, --x=false or --x false.\n\nOptions:\n",
        );
        text.push_str(&option_lines(&self.flags()));
        text
    }

    /// `args` with the reference of the user config file or
    /// `BAMMETRICS_REFERENCE` ([`crate::config`]) added as the tool's
    /// reference option, when the tool reads a reference (or the input is a
    /// CRAM) and the command line names none. Arguments that do not parse
    /// come back as they are: the run reports them.
    fn with_config_reference(
        &self,
        mut args: Vec<String>,
        use_file: bool,
    ) -> Result<Vec<String>, VerbError> {
        let tool = self.tool();
        let flags = self.flags();
        let Ok(parsed) = grammar::parse(self.name, &flags, &args) else {
            return Ok(args);
        };
        let reads = |name| tool.option(name).is_some_and(|opt| opt.kind == Kind::Value);
        let option = if reads("REFERENCE") && !reads("REFERENCE_SEQUENCE") {
            "REFERENCE"
        } else {
            "REFERENCE_SEQUENCE"
        };
        let given = ["REFERENCE", "REFERENCE_SEQUENCE"]
            .iter()
            .any(|name| parsed.last(Key::Picard(name)).is_some());
        let Some(flag) = flags.iter().find(|f| f.key == Key::Picard(option)) else {
            return Ok(args);
        };
        let input = parsed
            .positional
            .first()
            .or_else(|| parsed.last(Key::Input).map(|g| &g.values[0]));
        let is_cram = input.is_some_and(|path| cram::is_cram(Path::new(path)));
        if given || parsed.flag(Key::Help) || !(reads(option) || is_cram) {
            return Ok(args);
        }
        if let Some(reference) = crate::config::reference_for(self.name, use_file)? {
            args.push(format!("--{}={reference}", flag.long));
        }
        Ok(args)
    }

    /// Parse `args` and run the tool. The exit code is 0; errors carry
    /// theirs (2 for usage, 1 for inputs and failed tools).
    pub fn run(&self, args: &[String]) -> Result<u8, VerbError> {
        let (args, no_config) = crate::config::strip_no_config(args);
        let args = &self.with_config_reference(args, !no_config)?;
        let flags = self.flags();
        let parsed = grammar::parse(self.name, &flags, args)
            .map_err(|e| self.file_option_error(args).unwrap_or(e))?;
        if parsed.flag(Key::Help) {
            print!("{}", self.help());
            return Ok(0);
        }
        if self.copies_stream() {
            return self.copy_stream(&parsed, &flags);
        }
        let tool = self.tool();
        let formats = match parsed.last(Key::Format) {
            None => vec![Format::Picard],
            Some(given) => format::parse_list(self.name, &given.values[0], &given.spelled)?,
        };
        let format = formats[0];
        if tool.name == bammetrics_core::validate_sam::TOOL.name
            && formats != [Format::Picard]
            && let Some(given) = parsed.last(Key::Format)
        {
            return Err(VerbError::usage(
                self.name,
                format!(
                    "--format {} is not a form of a validation report",
                    given.values[0]
                ),
            )
            .from(given.spelled.clone())
            .hint("the report is Picard's text: --format picard, or leave --format out"));
        }
        if self.files == Files::Bam
            && !self.writes_metrics()
            && formats != [Format::Picard]
            && let Some(given) = parsed.last(Key::Format)
        {
            return Err(VerbError::usage(
                self.name,
                format!("--format {} has nothing to write", given.values[0]),
            )
            .from(given.spelled.clone())
            .hint(format!(
                "this verb writes the {} and no metrics file",
                self.writes
            )));
        }
        if self.files != Files::Single
            && format != Format::Picard
            && let Some(given) = parsed.last(Key::Format)
        {
            let hint = match self.files {
                Files::Bam => "this verb writes a BAM to -o and its metrics to --metrics-file",
                _ => "this verb writes several Picard files under -o PREFIX",
            };
            return Err(VerbError::usage(
                self.name,
                format!("--format {} needs a single-file verb", given.values[0]),
            )
            .from(given.spelled.clone())
            .hint(hint)
            .hint(format!(
                "picard,{} writes the Picard files and each as FILE.{} beside it",
                format.name(),
                format.extension()
            )));
        }
        self.check_one_spelling(&parsed, &flags)?;
        let mut picard = self.picard_arguments(&parsed, &flags)?;
        let output = self.output_path(&parsed, &picard)?;
        let output_flag = || parsed.last(Key::Output).map(|g| g.spelled.clone());
        if let Some(path) = &output {
            self.name_outputs(path, &parsed, &mut picard, &formats);
        }
        self.check_required(&flags, &picard)?;
        self.check_inputs(&parsed, &picard)?;
        let core = |e: bammetrics_core::Error| self.core_error(&parsed, &e);
        let mut inv = tool.parse(&picard).map_err(core)?;
        refuse_reserved_exit_codes(self.name, &inv)?;
        let read = self.input_paths(&inv);
        // A single-file verb writes each further format beside `-o`, and
        // the companions of a Parquet file beside it.
        let siblings: Vec<PathBuf> = match (&output, self.files) {
            (Some(path), Files::Single) => format::all_files(path, &formats).split_off(1),
            (None, Files::Single) if !formats[0].companions().is_empty() => {
                let given = parsed.last(Key::Format).expect("a format was given");
                return Err(format::stdout_refusal(self.name, &formats, &given.spelled)
                    .expect("a format with companions"));
            }
            (None, Files::Single) if formats.len() > 1 => {
                let given = parsed.last(Key::Format).expect("a list was given");
                return Err(VerbError::usage(
                    self.name,
                    format!(
                        "--format {} writes {} files; standard output holds one",
                        given.values[0],
                        formats.len()
                    ),
                )
                .from(given.spelled.clone())
                .hint("give -o FILE: the further formats are written beside it"));
            }
            _ => Vec::new(),
        };
        if output.is_none() && formats[0].is_binary() && io::stdout().is_terminal() {
            let given = parsed.last(Key::Format).expect("a binary format was given");
            return Err(VerbError::usage(
                self.name,
                format!(
                    "--format {} is a binary file; standard output is a terminal",
                    formats[0].name()
                ),
            )
            .from(given.spelled.clone())
            .hint("give -o FILE, or send standard output to a file or a pipe"));
        }
        let mut writes = self.output_paths(&inv, output.as_deref());
        writes.extend(siblings.iter().cloned());
        for written in writes {
            let flag = || flag_for_path(&parsed, &written).or_else(output_flag);
            if let Some(what) = unresolved_output(&written) {
                let error = VerbError::usage(self.name, what).hint(UNRESOLVED_HINT);
                return Err(with_from(error, flag()));
            }
            refuse_overwriting_inputs(self.name, &read, std::slice::from_ref(&written))
                .map_err(|e| with_from(e, flag()))?;
        }
        self.refuse_one_file_twice(&inv, output.as_deref(), &siblings)?;
        // The last usage error, so none leaves a directory it made.
        inv.threads = self.threads(&parsed)?;
        // Dropped by an error below, `made` removes the directories the
        // run made that are still empty.
        let mut made = MadeDirs::default();
        if let Some(path) = &output {
            create_parent(self.name, &mut made, path).map_err(|e| with_from(e, output_flag()))?;
            if self.directory {
                // The parent of a name inside the directory is the directory.
                create_parent(self.name, &mut made, &path.join("file"))
                    .map_err(|e| with_from(e, output_flag()))?;
            }
        }
        // A further file's directory is made before the read, as `-o`'s is.
        for further in self.further_outputs(&inv) {
            let flag = flag_for_path(&parsed, &further);
            create_parent(self.name, &mut made, &further).map_err(|e| with_from(e, flag))?;
        }
        if let Some(header) = self.header {
            inv.command = header(&inv).map_err(core)?;
        }
        inv.read_dash_from_stdin();
        let quiet = parsed.flag(Key::Quiet);
        inv.quiet = quiet;
        let verbose = parsed.flag(Key::Verbose);
        if verbose {
            eprintln!("bammetrics {}: {}", self.name, inv.command);
        }
        let (result, status) = if tool.name == compare_metrics::TOOL.name {
            let picard = formats.contains(&Format::Picard);
            self.compare(&inv, output.as_deref(), picard, quiet)
                .map_err(core)?
        } else if tool.name == check_duplicate_marking::TOOL.name {
            let check = check_duplicate_marking::check(&inv).map_err(core)?;
            if let Some(summary) = check.summary_shown().filter(|_| !quiet) {
                eprintln!("bammetrics {}: {summary}", self.name);
            }
            let status = check.status();
            (check.output, status)
        } else if let Some(result) = self.with_picard_status(tool, &inv, quiet) {
            result.map_err(core)?
        } else if tool.name == view_sam::TOOL.name && formats == [Format::Picard] {
            // The SAM text goes out as it is read: no rows are held.
            let status = match &output {
                Some(path) => view_sam::write_file(&inv, path).map(|()| 0),
                None => view_sam::print(&inv),
            };
            (
                bammetrics_core::metric::ToolOutput::NONE,
                status.map_err(core)?,
            )
        } else {
            let output = (tool.run)(&inv).map_err(core)?;
            let status = output.status;
            (output, status)
        };
        if !quiet {
            for note in &inv.notes {
                eprintln!("bammetrics {}: {note}", self.name);
            }
        }
        let sample = match parsed.last(Key::Sample) {
            _ if self.ignored(Key::Sample) => None,
            Some(given) => Some(given.values[0].clone()),
            None if formats
                .iter()
                .any(|f| matches!(f, Format::Json | Format::Jsonl | Format::Parquet)) =>
            {
                self.default_sample(&inv)
            }
            None => None,
        };
        let context = Context {
            tool: tool.name,
            command: &inv.command,
            sample: sample.as_deref(),
        };
        let written = match self.files {
            Files::Single => write_single(&inv, &result, &formats, &context, output.as_deref()),
            Files::Prefix => render_siblings(&inv, &result, &formats, &context)
                .and_then(|siblings| {
                    registry::write_files(&inv, &result)?;
                    siblings.write()
                })
                .map(|siblings| {
                    let mut paths = written_paths(&inv, &result);
                    paths.extend(siblings);
                    paths
                }),
            Files::Bam => render_siblings(&inv, &result, &formats, &context)
                .and_then(|siblings| {
                    registry::write_files(&inv, &result)?;
                    siblings.write()
                })
                .map(|siblings| {
                    let mut paths: Vec<PathBuf> = output.iter().cloned().collect();
                    paths.extend(written_paths(&inv, &result));
                    paths.extend(siblings);
                    paths
                }),
        }
        .map_err(core)?;
        if verbose {
            for path in written {
                eprintln!("bammetrics {}: wrote {}", self.name, path.display());
            }
        }
        made.keep();
        Ok(status)
    }

    /// `compare-s-a-ms`, `check-terminator-block`, `lift-over-interval-list` and
    /// `validate-sam-file`:
    /// the tool's output and Picard's exit code (1 when the files differ, 100
    /// for `DEFECTIVE`, 1 when an interval was rejected).
    /// The lines Picard's CompareSAMs prints on standard output go to
    /// standard error here, where `-q` drops them. `None` for another tool.
    fn with_picard_status(
        &self,
        tool: &Tool,
        inv: &Invocation,
        quiet: bool,
    ) -> Option<bammetrics_core::Result<(bammetrics_core::metric::ToolOutput, u8)>> {
        if tool.name == compare_sams::TOOL.name {
            let mut say = |line: &str| {
                if !quiet {
                    eprintln!("bammetrics {}: {line}", self.name);
                }
            };
            Some(compare_sams::compare(inv, &mut say).map(|comparison| {
                say(comparison.verdict());
                let status = comparison.status();
                (comparison.output, status)
            }))
        } else if tool.name == lift_over_interval_list::TOOL.name {
            let mut say = |level: lift_over_interval_list::Level, _: &str, line: &str| {
                if !quiet {
                    match level {
                        lift_over_interval_list::Level::Info => {
                            eprintln!("bammetrics {}: {line}", self.name);
                        }
                        other => eprintln!("bammetrics {}: {}: {line}", self.name, other.name()),
                    }
                }
            };
            Some(lift_over_interval_list::lift(inv, &mut say).map(|lift| {
                let status = lift.status();
                (lift.output, status)
            }))
        } else if tool.name == bammetrics_core::validate_sam::TOOL.name {
            Some(bammetrics_core::validate_sam::check(inv).map(|checked| {
                if let Some(message) = &checked.outcome.crash {
                    eprintln!("bammetrics {}: {message}", self.name);
                }
                let status = checked.status();
                (checked.output, status)
            }))
        } else if tool.name == bammetrics_core::arrays::compare_gtc_files::TOOL.name {
            Some(
                bammetrics_core::arrays::compare_gtc_files::compare(inv).map(|cmp| {
                    if !quiet {
                        for w in &cmp.warnings {
                            eprintln!("bammetrics {}: WARNING: {w}", self.name);
                        }
                        for (_, err) in &cmp.errors {
                            eprintln!("bammetrics {}: ERROR: {err}", self.name);
                        }
                    }
                    let status = cmp.status_code();
                    (cmp.output, status)
                }),
            )
        } else if tool.name == check_terminator_block::TOOL.name {
            Some(check_terminator_block::check(inv).map(|check| {
                let status = check.status();
                (check.output, status)
            }))
        } else if tool.name == check_illumina_directory::TOOL.name {
            let mut say = |level: check_illumina_directory::Level, _: &str, line: &str| {
                if !quiet {
                    match level {
                        check_illumina_directory::Level::Info => {
                            eprintln!("bammetrics {}: {line}", self.name);
                        }
                        other => eprintln!("bammetrics {}: {}: {line}", self.name, other.name()),
                    }
                }
            };
            Some(check_illumina_directory::check(inv, &mut say).map(|check| {
                let status = check.status();
                (check.output, status)
            }))
        } else if tool.name == hiseqx_pf_fail_metrics::TOOL.name {
            Some(
                hiseqx_pf_fail_metrics::collect(inv).map(|outcome| match outcome {
                    hiseqx_pf_fail_metrics::Outcome::Done(output) => (output, 0),
                    hiseqx_pf_fail_metrics::Outcome::Failed(failed) => {
                        if !quiet {
                            for (picard_line, line) in
                                hiseqx_pf_fail_metrics::failure_lines(&failed)
                            {
                                let level = if picard_line { "ERROR: " } else { "" };
                                eprintln!("bammetrics {}: {level}{line}", self.name);
                            }
                        }
                        (bammetrics_core::metric::ToolOutput::NONE, 4)
                    }
                }),
            )
        } else if tool.name == extract_illumina_barcodes::TOOL.name {
            Some(
                extract_illumina_barcodes::collect(inv).map(|outcome| match outcome {
                    hiseqx_pf_fail_metrics::Outcome::Done(output) => (output, 0),
                    hiseqx_pf_fail_metrics::Outcome::Failed(failed) => {
                        if !quiet {
                            for (picard_line, line) in
                                extract_illumina_barcodes::failure_lines(&failed)
                            {
                                let level = if picard_line { "ERROR: " } else { "" };
                                eprintln!("bammetrics {}: {level}{line}", self.name);
                            }
                        }
                        (bammetrics_core::metric::ToolOutput::NONE, 4)
                    }
                }),
            )
        } else {
            None
        }
    }

    /// `compare-metrics`: the comparison as the main file (standard output
    /// gets it too, where the Picard face prints nothing, with a final
    /// newline the file lacks), the summary line on standard error when it
    /// goes to a file, and Picard's exit code.
    fn compare(
        &self,
        inv: &Invocation,
        output: Option<&Path>,
        picard: bool,
        quiet: bool,
    ) -> bammetrics_core::Result<(bammetrics_core::metric::ToolOutput, u8)> {
        let mut comparison = compare_metrics::compare(inv)?;
        if picard && let Some(main) = comparison.output.main.as_mut() {
            let mut text = comparison.report.clone();
            if output.is_none() && !text.ends_with('\n') {
                text.push('\n');
            }
            main.text = Some(text);
        }
        if output.is_some() && !quiet {
            eprintln!("bammetrics {}: {}", self.name, comparison.summary);
        }
        let status = comparison.status();
        Ok((comparison.output, status))
    }

    /// An option of [`Verb::one_spelling`] given under two of its
    /// spellings: a usage error from the second. A verb alias is its own
    /// spelling; the row's Picard names and their kebab forms are one.
    pub(crate) fn check_one_spelling(
        &self,
        parsed: &Parsed,
        flags: &[Flag],
    ) -> Result<(), VerbError> {
        for &name in self.one_spelling {
            let spelling = |given: &Given| {
                let word = normalize(given.spelled.trim_start_matches('-').trim_end_matches('='));
                self.aliases
                    .iter()
                    .find(|(alias, target)| *target == name && *alias == word)
                    .map_or(name, |(alias, _)| *alias)
            };
            let mut given = parsed.all(Key::Picard(name));
            let Some(first) = given.next() else { continue };
            let Some(second) = given.find(|g| spelling(g) != spelling(first)) else {
                continue;
            };
            let long = flags
                .iter()
                .find(|f| f.key == Key::Picard(name))
                .map_or_else(|| name.to_owned(), |f| f.long.clone());
            let spellings: Vec<String> = self
                .aliases
                .iter()
                .filter(|(_, target)| *target == name)
                .map(|(alias, _)| format!("--{}", alias.to_ascii_lowercase().replace('_', "-")))
                .chain([format!("--{long}")])
                .collect();
            return Err(VerbError::usage(
                self.name,
                format!("{} and {} both set {name}", first.spelled, second.spelled),
            )
            .from(second.spelled.clone())
            .hint(format!("give one of {}", spellings.join(", "))));
        }
        Ok(())
    }

    /// The Picard arguments of every option given, in order: `KEY=VALUE`
    /// with the row's long name. Positional arguments are the inputs
    /// (`INPUT`, or the tool's first required options when it has no
    /// `INPUT`, or its first value option when it has neither).
    pub(crate) fn picard_arguments(
        &self,
        parsed: &Parsed,
        flags: &[Flag],
    ) -> Result<Vec<String>, VerbError> {
        let tool = self.tool();
        let mut picard = Vec::new();
        let inputs: Vec<&String> = parsed
            .positional
            .iter()
            .chain(parsed.all(Key::Input).flat_map(|g| &g.values))
            .collect();
        if tool.takes_input() {
            let many = flags.iter().any(|f| f.key == Key::Input && f.repeated);
            if inputs.len() > 1 && !many {
                let mut error = VerbError::usage(
                    self.name,
                    format!("one {} expected, got {}", self.input, inputs.len()),
                )
                .from(inputs[1].clone());
                if let Some(hint) = (0..parsed.positional.len().min(2))
                    .rev()
                    .find_map(|i| parsed.bool_value_hint(i))
                {
                    error = error.hint(hint);
                }
                return Err(error);
            }
            if inputs.is_empty() {
                let mut error = VerbError::usage(self.name, format!("missing {}", self.input));
                if let Some(hint) = parsed.bool_word_hint() {
                    error = error.hint(hint);
                }
                return Err(
                    error.hint(format!("bammetrics {} {} [OPTIONS]", self.name, self.input))
                );
            }
            picard.extend(inputs.iter().map(|i| format!("INPUT={i}")));
        } else {
            let mut slots: Vec<&str> = if self.positional.is_empty() {
                flags
                    .iter()
                    .filter(|f| f.required)
                    .filter_map(Flag::picard)
                    .collect()
            } else {
                self.positional.to_vec()
            };
            if slots.is_empty() {
                // No required option (`INPUT_BASE` of the OxoG converter is
                // optional): the first value option takes the argument.
                slots.extend(tool.value_options().next());
            }
            if inputs.len() > slots.len() {
                return Err(VerbError::usage(
                    self.name,
                    format!(
                        "{} positional arguments, at most {}",
                        inputs.len(),
                        slots.len()
                    ),
                )
                .hint(format!("they are {}", slots.join(", "))));
            }
            picard.extend(
                slots
                    .iter()
                    .zip(&inputs)
                    .map(|(slot, i)| format!("{slot}={i}")),
            );
        }
        for given in &parsed.given {
            match given.key {
                // The verb keeps the last value of an option Picard takes once;
                // the Picard face refuses a second one.
                Key::Picard(name) if !tool.option(name).is_some_and(|o| o.repeated) => {
                    let prefix = format!("{name}=");
                    picard.retain(|a| !a.starts_with(&prefix));
                    picard.extend(given.values.last().map(|v| format!("{name}={v}")));
                }
                Key::Picard(name) => {
                    picard.extend(given.values.iter().map(|v| format!("{name}={v}")));
                }
                Key::Own("panel") => {
                    let file = &given.values[0];
                    picard.push(format!("BAIT_INTERVALS={file}"));
                    picard.push(format!("TARGET_INTERVALS={file}"));
                }
                _ => {}
            }
        }
        Ok(picard)
    }

    /// The `-o` path: `None` for standard output (single-file verbs
    /// without `-o`, or `-o -`). A prefix verb defaults to `./<stem>`, and
    /// a directory gets the stem as the file part.
    fn output_path(
        &self,
        parsed: &Parsed,
        picard: &[String],
    ) -> Result<Option<PathBuf>, VerbError> {
        let given = parsed.last(Key::Output);
        match self.files {
            Files::Single if self.requires_output && given.is_none() => Err(VerbError::usage(
                self.name,
                format!("missing -o FILE (Picard: OUTPUT), the {}", self.writes),
            )
            .hint(format!(
                "-o - writes the {} to standard output",
                self.writes
            ))),
            Files::Single => Ok(given
                .map(|g| PathBuf::from(&g.values[0]))
                .filter(|p| p != Path::new("-"))),
            Files::Bam if self.directory => match given {
                Some(g) if g.values[0] == "-" => Err(VerbError::usage(
                    self.name,
                    "standard output takes one file; this verb writes several into a directory",
                )
                .from(g.spelled.clone())
                .hint("give -o DIR")),
                Some(g) => Ok(Some(PathBuf::from(&g.values[0]))),
                // The directory does not depend on the input, so standard
                // input has one too.
                None => match self.default_output {
                    Some(default) => Ok(Some(default(Path::new("-")))),
                    None if self.optional_output => Ok(None),
                    None => Err(VerbError::usage(
                        self.name,
                        format!(
                            "missing -o DIR (Picard: {}), the directory the files go to",
                            self.output_option
                        ),
                    )),
                },
            },
            Files::Bam => match given {
                Some(g) if g.values[0] == "-" => Ok(Some(PathBuf::from("/dev/stdout"))),
                Some(g) => Ok(Some(PathBuf::from(&g.values[0]))),
                None => match self.default_output {
                    Some(beside) => self.output_beside_input(picard, beside).map(Some),
                    None if self.optional_output => Ok(None),
                    None if !self.writes.contains("BAM") => Err(VerbError::usage(
                        self.name,
                        format!("missing -o FILE (Picard: OUTPUT), the {}", self.writes),
                    )
                    .hint(format!(
                        "-o - writes the {} to standard output",
                        self.writes
                    ))),
                    None => Err(
                        VerbError::usage(self.name, "missing -o BAM (Picard: OUTPUT)")
                            .hint("-o - writes the BAM to standard output"),
                    ),
                },
            },
            Files::Prefix => {
                if let Some(g) = given.filter(|g| g.values[0] == "-") {
                    return Err(VerbError::usage(
                        self.name,
                        "standard output takes one file; this verb writes several",
                    )
                    .from(g.spelled.clone())
                    .hint("give -o PREFIX"));
                }
                let stem = picard
                    .iter()
                    .find_map(|a| {
                        a.strip_prefix("INPUT=")
                            .or_else(|| a.strip_prefix("CALL_VCF="))
                            .or_else(|| a.strip_prefix("INPUT_BASE="))
                    })
                    .map(stem);
                let path = match (given, stem) {
                    (Some(g), stem) => {
                        let path = PathBuf::from(&g.values[0]);
                        let directory = g.values[0].ends_with('/') || path.is_dir();
                        match stem {
                            Some(stem) if directory => path.join(stem),
                            _ => path,
                        }
                    }
                    (None, Some(stem)) => {
                        let path = Path::new(".").join(&stem);
                        // SplitVcfs and CheckFingerprint write no file of
                        // their own under the prefix: with both outputs
                        // named they use none.
                        let every_file_named = [
                            bammetrics_core::split_vcfs::TOOL.name,
                            bammetrics_core::check_fingerprint::TOOL.name,
                        ]
                        .contains(&self.class)
                            && file_extensions(self.class).unwrap_or_default().iter().all(
                                |(option, _)| {
                                    picard.iter().any(|a| {
                                        a.strip_prefix(option).is_some_and(|v| v.starts_with('='))
                                    })
                                },
                            );
                        if !parsed.flag(Key::Quiet) && !every_file_named {
                            eprintln!(
                                "bammetrics {}: no -o, files go to {}.*",
                                self.name,
                                path.display()
                            );
                        }
                        path
                    }
                    // `--oxog-out` names the one file: no prefix is needed.
                    (None, None)
                        if self.also_writes.iter().any(|name| {
                            picard
                                .iter()
                                .any(|a| a.strip_prefix(name).is_some_and(|v| v.starts_with('=')))
                        }) =>
                    {
                        return Ok(None);
                    }
                    (None, None) => {
                        return Err(VerbError::usage(self.name, "missing -o PREFIX"));
                    }
                };
                Ok(Some(path))
            }
        }
    }

    /// The file a verb with [`Verb::default_output`] writes without `-o`:
    /// `beside` the one input. Standard input has no name to derive it from.
    fn output_beside_input(
        &self,
        picard: &[String],
        beside: fn(&Path) -> PathBuf,
    ) -> Result<PathBuf, VerbError> {
        match picard.iter().find_map(|a| a.strip_prefix("INPUT=")) {
            Some(input) if input != "-" => Ok(beside(Path::new(input))),
            _ => Err(VerbError::usage(
                self.name,
                format!(
                    "missing -o FILE: standard input has no name to put the {} beside",
                    self.writes
                ),
            )
            .hint(format!(
                "-o - writes the {} to standard output",
                self.writes
            ))),
        }
    }

    /// True when the tool has a metrics file option of its own
    /// (`mark-duplicates --metrics-file`); false for a verb whose only
    /// file is the one `-o` names (`build-bam-index`).
    fn writes_metrics(&self) -> bool {
        let bam_output = self.bam_output();
        self.tool()
            .table()
            .iter()
            .any(|o| o.kind == Kind::Output && o.picard() != bam_output)
    }

    /// The tool's file options for output `path`: `OUTPUT` for a
    /// single-file verb that writes the Picard form, naming the Picard file
    /// (`path` when `picard` is the first format, its `.txt` sibling when
    /// it is a further one, so the sibling's `StringHeader` is the one
    /// `-o` of that file alone writes; a list without `picard` gets none,
    /// the verb writes those forms itself, and so does a tool without an
    /// output option, `BamIndexStats`), the prefix as `OUTPUT` for a tool
    /// whose Picard `OUTPUT` is a prefix, or one name per file of
    /// [`file_extensions`] (an option the user gave keeps its value).
    fn name_outputs(
        &self,
        path: &Path,
        parsed: &Parsed,
        picard: &mut Vec<String>,
        formats: &[Format],
    ) {
        let tool = self.tool();
        let output = tool.output_name();
        if self.files == Files::Bam {
            let option = if self.output_option == "OUTPUT" {
                self.bam_output()
            } else {
                self.output_option
            };
            picard.push(format!("{option}={}", path.display()));
            return;
        }
        if self.files == Files::Single {
            let has_output = tool.table().iter().any(|o| o.kind == Kind::Output);
            let picard_file = match formats.iter().position(|f| *f == Format::Picard) {
                Some(0) => Some(path.to_path_buf()),
                Some(_) => Some(format::sibling(path, Format::Picard.extension())),
                None => None,
            };
            if let Some(file) = picard_file.filter(|_| has_output) {
                picard.push(format!("{output}={}", file.display()));
            }
            return;
        }
        let Some(files) = file_extensions(tool.name) else {
            picard.push(format!("{output}={}", path.display()));
            return;
        };
        for (option, extension) in files {
            let given = parsed.given.iter().any(|g| g.key == Key::Picard(option));
            if *option == "OUTPUT" || !given {
                let mut name = OsString::from(path.as_os_str());
                name.push(extension);
                let option = if *option == "OUTPUT" { output } else { option };
                picard.push(format!("{option}={}", Path::new(&name).display()));
            }
        }
    }

    /// A required row with no value: an error that names its flag and its
    /// Picard name.
    pub(crate) fn check_required(
        &self,
        flags: &[Flag],
        picard: &[String],
    ) -> Result<(), VerbError> {
        for flag in flags.iter().filter(|f| f.required) {
            let Some(name) = flag.picard() else { continue };
            if picard.iter().any(|a| a.starts_with(&format!("{name}="))) {
                continue;
            }
            let mut error = VerbError::usage(
                self.name,
                format!("missing --{} (Picard: {name})", flag.long),
            );
            if self.name == "hs-metrics" && (name == "BAIT_INTERVALS" || name == "TARGET_INTERVALS")
            {
                error = error.hint("Use --panel FILE when baits and targets are the same file.");
            } else if name == "TARGET_INTERVALS" {
                error = error.hint("--targets FILE and --panel FILE spell it too.");
            }
            if name == "SEQUENCE_DICTIONARY" {
                error = error.hint(
                    "--from-bam BAM copies the @SQ lines of a BAM header; --dict FILE reads a .dict.",
                );
            }
            return Err(error.hint(format!("every option: bammetrics help {}", self.name)));
        }
        Ok(())
    }

    /// Every `INPUT` that names a file must exist (`-` is standard input).
    /// The error says where the name came from: `-i` as spelled, else the
    /// positional argument by its placeholder (`BAM`, as docs/05 example 12).
    pub(crate) fn check_inputs(&self, parsed: &Parsed, picard: &[String]) -> Result<(), VerbError> {
        let stdin_reads = picard.iter().filter(|a| *a == "INPUT=-").count();
        if stdin_reads > 1 {
            return Err(VerbError::usage(
                self.name,
                format!("- names standard input {stdin_reads} times; it can be read once"),
            ));
        }
        for input in picard.iter().filter_map(|a| a.strip_prefix("INPUT=")) {
            // MakeVcfSampleNameMap reads a file: URI itself, as Picard does.
            let uri = self.class == bammetrics_core::make_vcf_sample_name_map::TOOL.name
                && input.starts_with("file:");
            if input == "-" || self.input == "PREFIX" || uri || Path::new(input).exists() {
                continue;
            }
            let from = parsed
                .all(Key::Input)
                .find(|g| g.values.iter().any(|v| v == input))
                .map_or_else(|| self.input.to_owned(), |g| g.spelled.clone());
            return Err(VerbError::input(self.name, format!("{input} not found")).from(from));
        }
        for &name in self.reads {
            let prefix = format!("{name}=");
            // One option given twice keeps the last value.
            let last = picard
                .iter()
                .rev()
                .find_map(|a| a.strip_prefix(prefix.as_str()));
            if let Some(path) = last.filter(|p| !Path::new(p).exists()) {
                let from = parsed
                    .all(Key::Picard(name))
                    .filter(|g| g.values.iter().any(|v| v == path))
                    .last()
                    .map_or_else(|| name.to_owned(), |g| g.spelled.clone());
                return Err(VerbError::input(self.name, format!("{path} not found")).from(from));
            }
        }
        Ok(())
    }

    /// A core error with the option it names: `MINIMUM_PCT=abc: ...` comes
    /// from the flag that gave `MINIMUM_PCT`, a write error from `-o`.
    pub(crate) fn core_error(&self, parsed: &Parsed, e: &bammetrics_core::Error) -> VerbError {
        let from = match e {
            bammetrics_core::Error::Usage(message) => {
                message.split_once('=').and_then(|(name, _)| {
                    parsed
                        .given
                        .iter()
                        .rev()
                        .find(|g| matches!(g.key, Key::Picard(n) if n == name))
                        .map(|g| g.spelled.clone())
                })
            }
            bammetrics_core::Error::Output { path, .. } => flag_for_path(parsed, path)
                .or_else(|| parsed.last(Key::Output).map(|g| g.spelled.clone())),
            _ => None,
        };
        with_from(VerbError::core(self.name, e), from)
    }

    /// The files the run reads: every `INPUT`, the reference and its `.fai`,
    /// for a tool without `INPUT` its required options, and for
    /// `BamIndexStats` and `CollectIndexDepthMetrics` the `.bai` or `.csi`
    /// they read beside each BAM.
    fn input_paths(&self, inv: &Invocation) -> Vec<PathBuf> {
        let tool = self.tool();
        let mut names = vec!["INPUT", "REFERENCE_SEQUENCE"];
        names.extend(self.reads);
        if !tool.takes_input() {
            names.extend(
                tool.table()
                    .iter()
                    .filter(|o| {
                        o.required && o.kind == Kind::Value && !o.written && o.ty == Ty::Path
                    })
                    .map(|o| o.picard()),
            );
        }
        let indexes = inv
            .all("REFERENCE_SEQUENCE")
            .iter()
            .map(|fasta| format!("{fasta}.fai"));
        let mut paths: Vec<PathBuf> = names
            .iter()
            .flat_map(|name| inv.all(name).iter().cloned())
            .chain(indexes)
            .map(PathBuf::from)
            .collect();
        if [bam_index_stats::TOOL.name, index_depth::TOOL.name].contains(&tool.name) {
            paths.extend(
                inv.all("INPUT")
                    .iter()
                    .map(Path::new)
                    .filter(|bam| !cram::is_cram(bam))
                    .filter_map(bam_index_stats::find_index),
            );
        }
        paths
    }

    /// The files the run writes under names it knows before it runs: `-o`,
    /// the metrics file and each file option of [`file_extensions`].
    fn output_paths(&self, inv: &Invocation, output: Option<&Path>) -> Vec<PathBuf> {
        let mut paths: Vec<PathBuf> = output
            .map(Path::to_path_buf)
            .into_iter()
            .chain(inv.output.clone())
            .collect();
        for (option, _) in file_extensions(self.tool().name).unwrap_or_default() {
            paths.extend(inv.all(option).iter().map(PathBuf::from));
        }
        paths.extend(self.further_outputs(inv));
        paths.extend(bammetrics_core::create_sequence_dictionary::md5_output(inv));
        paths
    }

    /// The files of [`Verb::also_writes`].
    fn further_outputs(&self, inv: &Invocation) -> Vec<PathBuf> {
        self.also_writes
            .iter()
            .flat_map(|name| inv.all(name))
            .map(PathBuf::from)
            .collect()
    }

    /// A file of [`Verb::also_writes`] that is the main file, or a copy of
    /// it in a further `--format` (`siblings`): the second write would
    /// replace the first.
    fn refuse_one_file_twice(
        &self,
        inv: &Invocation,
        output: Option<&Path>,
        siblings: &[PathBuf],
    ) -> Result<(), VerbError> {
        let Some(main) = output.map(Path::to_path_buf).or_else(|| inv.output.clone()) else {
            return Ok(());
        };
        let main_path = same_file_key(&main);
        // A BAM verb's metrics file, beside a `-o` given; a verb whose `-o`
        // is the tool's own file row (`sam-to-fastq`) has none, and without
        // `-o` (`mark-illumina-adapters`) the metrics file is the main one.
        let metrics = inv
            .output
            .iter()
            .filter(|_| {
                output.is_some() && self.files == Files::Bam && self.bam_output() == "OUTPUT"
            })
            .cloned();
        let copies: Vec<PathBuf> = siblings.iter().map(|s| same_file_key(s)).collect();
        for further in self.further_outputs(inv).into_iter().chain(metrics) {
            let key = same_file_key(&further);
            let what = if key == main_path {
                "the main output"
            } else if copies.contains(&key) {
                "a --format copy of the main output"
            } else {
                continue;
            };
            return Err(VerbError::usage(
                self.name,
                format!(
                    "{} is {what} too; one file cannot hold both",
                    further.display()
                ),
            ));
        }
        Ok(())
    }

    /// `--sample` for json and jsonl when none is given (docs/05 section
    /// 2.2): the first `@RG` `SM` of a BAM, else the input name without its
    /// extension. Standard input has neither.
    fn default_sample(&self, inv: &Invocation) -> Option<String> {
        let input = inv.all("INPUT").first()?;
        if input == "/dev/stdin" {
            return None;
        }
        let from_header = (self.input == "BAM")
            .then(|| pass::read_header(Path::new(input)).ok())
            .flatten()
            .and_then(|header| {
                bammetrics_core::levels::read_groups(&header)
                    .into_iter()
                    .find_map(|rg| rg.sample)
            });
        Some(from_header.unwrap_or_else(|| stem(input)))
    }

    fn threads(&self, parsed: &Parsed) -> Result<usize, VerbError> {
        let Some(given) = parsed.last(Key::Threads) else {
            return Ok(pass::default_threads());
        };
        // Checked on every verb, a verb that ignores the count included.
        let threads = given.values[0].parse().map_err(|_| {
            VerbError::usage(self.name, format!("{:?} is not a number", given.values[0]))
                .from(given.spelled.clone())
        })?;
        let threads = pass::check_threads(threads).map_err(|e| {
            VerbError::usage(self.name, format!("{threads} is {e}")).from(given.spelled.clone())
        })?;
        Ok(if self.ignored(Key::Threads) {
            pass::default_threads()
        } else {
            threads
        })
    }
}

/// The flags of a file a verb writes, which a stream verb has not.
fn names_a_file(key: Key) -> bool {
    matches!(key, Key::Output | Key::Format | Key::Sample)
}

/// `fifo-buffer`: the one verb that moves bytes and writes no file.
impl Verb {
    /// True for the verb of `FifoBuffer`: standard input to standard
    /// output, so it has no input argument, no `-o` and no `--format`.
    pub(crate) fn copies_stream(&self) -> bool {
        self.class == fifo_buffer::TOOL.name
    }

    /// A usage error of a stream verb, with the usage line as its hint.
    fn stream_usage(&self, what: String) -> VerbError {
        VerbError::usage(self.name, what)
            .hint(format!("bammetrics {} [OPTIONS] < IN > OUT", self.name))
            .hint(format!("every option: bammetrics help {}", self.name))
    }

    /// The error for `-o`, `--format` or `--sample` on a stream verb, in
    /// any spelling: `args` parse once those flags are back and one of
    /// them was given. `None` for every other verb and every other error.
    fn file_option_error(&self, args: &[String]) -> Option<VerbError> {
        if !self.copies_stream() {
            return None;
        }
        let parsed = grammar::parse(self.name, &self.flags_with_files(), args).ok()?;
        let given = parsed.given.iter().find(|g| names_a_file(g.key))?;
        Some(self.stream_usage(format!(
            "{} is no option of this verb: the bytes go to standard output unchanged",
            given.spelled
        )))
    }

    /// Copy standard input to standard output through the buffer. On
    /// standard error: [`CHAIN_NOTE`] and the notes of ignored options
    /// (not with `-q`), the log lines of `--debug-frequency`, and with
    /// `-v` the Picard command line and the byte count. A closed standard
    /// output ends the copy with exit 0 and no message.
    fn copy_stream(&self, parsed: &Parsed, flags: &[Flag]) -> Result<u8, VerbError> {
        if let Some(word) = parsed.positional.first() {
            return Err(self.stream_usage(format!(
                "{word:?} is no option: the bytes come from standard input"
            )));
        }
        let core = |e: bammetrics_core::Error| self.core_error(parsed, &e);
        let picard = self.picard_arguments(parsed, flags)?;
        let inv = self.tool().parse(&picard).map_err(core)?;
        let options = fifo_buffer::Options::from_invocation(&inv).map_err(core)?;
        let verbose = parsed.flag(Key::Verbose);
        if verbose {
            eprintln!("bammetrics {}: {}", self.name, inv.command);
        }
        if !parsed.flag(Key::Quiet) {
            for note in &inv.notes {
                eprintln!("bammetrics {}: {note}", self.name);
            }
            eprintln!("bammetrics {}: {CHAIN_NOTE}", self.name);
        }
        let name = self.name;
        let log = move |line: &str| eprintln!("bammetrics {name}: {line}");
        let copied = fifo_buffer::copy_standard_streams(&options, log).map_err(core)?;
        if verbose {
            eprintln!(
                "bammetrics {}: copied {} of {} bytes read",
                self.name, copied.written, copied.read
            );
        }
        Ok(0)
    }
}

/// The `Options:` lines of `--help`: spellings, Picard names, help.
pub fn option_lines(flags: &[Flag]) -> String {
    let width = flags.iter().map(|f| f.spellings().len()).max().unwrap_or(0);
    let mut text = String::new();
    for flag in flags {
        let picard = if flag.names.is_empty() || !matches!(flag.key, Key::Picard(_)) {
            String::new()
        } else {
            format!("[{}] ", flag.names.join(", "))
        };
        let repeat = if flag.repeated { " Repeatable." } else { "" };
        text.push_str(&format!(
            "  {:<width$}  {picard}{}{repeat}\n",
            flag.spellings(),
            flag.help
        ));
    }
    text
}

/// The input name without its directory and extension: the default prefix.
pub fn stem(input: &str) -> String {
    if input == "-" {
        return "stdin".to_owned();
    }
    let name = Path::new(input)
        .file_name()
        .map_or_else(|| input.to_owned(), |n| n.to_string_lossy().into_owned());
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    for extension in [
        ".bam", ".sam", ".cram", ".vcf", ".bcf", ".bed", ".fastq", ".fq",
    ] {
        if let Some(stem) = name.strip_suffix(extension) {
            return stem.to_owned();
        }
    }
    name.to_owned()
}

/// `error` with `from` set when it has none.
/// The flag, as spelled, whose value is `path`, or else the last one whose
/// value is a directory above it (`--tmp-dir` for a file under it).
fn flag_for_path(parsed: &Parsed, path: &Path) -> Option<String> {
    let named = |test: &dyn Fn(&Path) -> bool| {
        parsed
            .given
            .iter()
            .rev()
            .find(|g| g.values.iter().any(|v| test(Path::new(v))))
            .map(|g| g.spelled.clone())
    };
    named(&|v| v == path).or_else(|| named(&|v| !v.as_os_str().is_empty() && path.starts_with(v)))
}

fn with_from(error: VerbError, from: Option<String>) -> VerbError {
    match from {
        Some(from) if error.from.is_none() => error.from(from),
        _ => error,
    }
}

/// The device and inode of an existing regular file; `None` for a device,
/// a pipe or a missing file, which writing does not destroy.
fn file_identity(path: &Path) -> Option<(u64, u64)> {
    let meta = fs::metadata(path).ok().filter(fs::Metadata::is_file)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Some((meta.dev(), meta.ino()))
    }
    #[cfg(not(unix))]
    {
        let _ = meta;
        None
    }
}

/// An output that is one of the inputs would overwrite it: a usage error.
/// Only existing files compare equal: after resolving links and `..`, or
/// by device and inode, so a hard link to an input counts too.
pub fn refuse_overwriting_inputs(
    verb: &str,
    inputs: &[PathBuf],
    outputs: &[PathBuf],
) -> Result<(), VerbError> {
    let identities: std::collections::HashSet<(u64, u64)> =
        inputs.iter().filter_map(|p| file_identity(p)).collect();
    let inputs: std::collections::HashSet<PathBuf> = inputs
        .iter()
        .filter_map(|p| p.canonicalize().ok())
        .collect();
    for output in outputs {
        let Ok(resolved) = output.canonicalize() else {
            continue;
        };
        let linked = file_identity(output).is_some_and(|id| identities.contains(&id));
        if linked || inputs.contains(&resolved) {
            return Err(VerbError::usage(
                verb,
                format!(
                    "{} is an input; writing it would destroy it",
                    output.display()
                ),
            ));
        }
    }
    Ok(())
}

/// The exit codes bammetrics gives itself: 2 a usage error, 10 and 11 a
/// verdict, above 128 a signal (129, 130, 143). A tool's own exit code
/// passes through a verb and a chain, so an `EXIT_CODE_*` option set to one
/// of these would read as that event. A value that does not parse is left
/// for the tool to report; the Picard face takes any value, as Picard does.
pub(crate) fn refuse_reserved_exit_codes(
    verb: &str,
    inv: &bammetrics_core::registry::Invocation,
) -> Result<(), VerbError> {
    for (name, text) in &inv.given {
        if !name.starts_with("EXIT_CODE_") {
            continue;
        }
        let Ok(value) = bammetrics_core::java::parse_integer(text, 32) else {
            continue;
        };
        // The process exits with the low byte, as the JVM's does.
        let code = value & 0xFF;
        if matches!(code, 2 | 10 | 11) || code > 128 {
            return Err(VerbError::usage(
                verb,
                format!(
                    "{name}={text}: exit code {code} is bammetrics' own (2 usage, 10 and 11 \
                     a verdict, above 128 a signal)"
                ),
            )
            .hint("give a code from 1 to 128 other than 2, 10 and 11"));
        }
    }
    Ok(())
}

/// What is wrong with an output spelled through a directory that does not
/// exist, with a `..` behind it. The run makes missing directories, and the
/// path then leads back out of the new one, to a file no check has seen:
/// an input, which [`refuse_overwriting_inputs`] passed because the path
/// did not resolve. `None` for every other path.
pub(crate) fn unresolved_output(path: &Path) -> Option<String> {
    let missing = bammetrics_core::cleanup::unresolved_parent(path)?;
    Some(format!(
        "{}: {} does not exist, so the .. behind it names no directory",
        path.display(),
        missing.display()
    ))
}

/// The hint of [`unresolved_output`].
pub(crate) const UNRESOLVED_HINT: &str =
    "name the output without the ..: a run makes the directories that are missing";

/// `path` with its directory resolved where it exists, so `a.txt` and
/// `./a.txt` compare equal before either file is written.
fn same_file_key(path: &Path) -> PathBuf {
    let absolute = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    match (absolute.parent(), absolute.file_name()) {
        (Some(dir), Some(name)) => dir
            .canonicalize()
            .map_or_else(|_| absolute.clone(), |d| d.join(name)),
        _ => absolute,
    }
}

/// Create the directories above `path` that do not exist (docs/05 section
/// 2.3: missing output directories are created). `made` records them, so a
/// run that fails removes those it left empty.
pub(crate) fn create_parent(verb: &str, made: &mut MadeDirs, path: &Path) -> Result<(), VerbError> {
    made.create_parent(path).map_err(|e| {
        let parent = path.parent().unwrap_or(path);
        VerbError::input(verb, format!("{}: {e}", parent.display()))
    })
}

/// The main file in the first of `formats` to `target` (standard output
/// for `None`) and in each further one beside it, and every further file
/// as Picard text.
fn write_single(
    inv: &Invocation,
    result: &bammetrics_core::metric::ToolOutput,
    formats: &[Format],
    context: &Context<'_>,
    target: Option<&Path>,
) -> bammetrics_core::Result<Vec<PathBuf>> {
    let mut written = Vec::new();
    if let Some(main) = &result.main {
        let path = target.unwrap_or(Path::new("-"));
        let mut rendered = format::render_all(formats, context, main)
            .map_err(|e| format::unrendered(path, &e))?
            .into_iter();
        let first = rendered.next().expect("files per format");
        match target {
            None => io::stdout()
                .lock()
                .write_all(&first[0].bytes)
                .map_err(|source| bammetrics_core::Error::Output {
                    path: PathBuf::from("-"),
                    source,
                })?,
            Some(path) => {
                // The main file, its companions and the further formats are
                // one set: a failed write leaves none of them.
                let mut set = format::FileSet::default();
                set.add(
                    path,
                    formats,
                    std::iter::once(first).chain(rendered).collect(),
                );
                written.extend(set.write()?);
            }
        }
    }
    for (path, file) in &result.extra {
        registry::write_to(Some(path), |out| {
            file.write(file.headers(&inv.command), out)
        })?;
        written.push(path.clone());
    }
    Ok(written)
}

/// Every metrics file `result` holds in each format after the first, as
/// `FILE.<extension>` beside the Picard file a multi-file verb writes, as
/// one set ([`format::FileSet`]: a failed write leaves none). A file that
/// is not a metrics file (a BED of gaps) gets none. Rendered before the
/// Picard files are written, so a format past its limits (an XLSX sheet
/// of over 1,048,576 rows) leaves no file.
fn render_siblings(
    inv: &Invocation,
    result: &bammetrics_core::metric::ToolOutput,
    formats: &[Format],
    context: &Context<'_>,
) -> bammetrics_core::Result<format::FileSet> {
    let mut set = format::FileSet::default();
    if formats.len() < 2 {
        return Ok(set);
    }
    let main = result.main.as_ref().zip(inv.output.as_ref());
    let files = main
        .into_iter()
        .chain(result.extra.iter().map(|(path, file)| (file, path)))
        .filter(|(file, _)| file.text.is_none());
    for (file, path) in files {
        let rendered = format::render_all(&formats[1..], context, file)
            .map_err(|e| format::unrendered(path, &e))?;
        for (format, files) in formats[1..].iter().zip(rendered) {
            set.add(
                &format::sibling(path, format.extension()),
                &[*format],
                vec![files],
            );
        }
    }
    Ok(set)
}

fn written_paths(inv: &Invocation, result: &bammetrics_core::metric::ToolOutput) -> Vec<PathBuf> {
    let main = result.main.as_ref().and(inv.output.clone());
    main.into_iter()
        .chain(result.extra.iter().map(|(p, _)| p.clone()))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `CollectInsertSizeMetrics` -> `insert-size`: the class without
    /// `Collect` and `Metrics`, in kebab case.
    fn rule_name(class: &str) -> String {
        let short = class
            .strip_prefix("Collect")
            .unwrap_or(class)
            .replace("Metrics", "");
        let mut name = String::new();
        for (i, c) in short.chars().enumerate() {
            if c.is_ascii_uppercase() && i > 0 {
                name.push('-');
            }
            name.push(c.to_ascii_lowercase());
        }
        name
    }

    /// docs/05 section 2.1: the first twelve names, then the rule.
    #[test]
    fn verb_names_follow_the_table_then_the_rule() {
        let table = [
            ("insert-size", "CollectInsertSizeMetrics"),
            ("alignment-summary", "CollectAlignmentSummaryMetrics"),
            ("quality-yield", "CollectQualityYieldMetrics"),
            ("hs-metrics", "CollectHsMetrics"),
            ("gc-bias", "CollectGcBiasMetrics"),
            ("quality-score-distribution", "QualityScoreDistribution"),
            ("mean-quality-by-cycle", "MeanQualityByCycle"),
            (
                "base-distribution-by-cycle",
                "CollectBaseDistributionByCycle",
            ),
            ("duplicate-metrics", "CollectDuplicateMetrics"),
            ("library-complexity", "EstimateLibraryComplexity"),
            ("multiple-metrics", "CollectMultipleMetrics"),
            ("accumulate-quality-yield", "AccumulateQualityYieldMetrics"),
            ("compare-metrics", "CompareMetrics"),
        ];
        for (name, class) in table {
            assert_eq!(find(name).map(|v| v.class), Some(class), "{name}");
        }
        for verb in VERBS
            .iter()
            .filter(|v| !table.iter().any(|(n, _)| *n == v.name))
        {
            assert_eq!(verb.name, rule_name(verb.class), "{}", verb.class);
        }
        for tool in registry::TOOLS {
            assert!(for_class(tool.name).is_some(), "{} has no verb", tool.name);
        }
        assert_eq!(
            rule_name("CollectWgsMetricsWithNonZeroCoverage"),
            "wgs-with-non-zero-coverage"
        );
    }

    #[test]
    fn every_verb_flag_has_one_long_spelling() {
        for verb in VERBS {
            let flags = verb.flags();
            for flag in &flags {
                let same = flags.iter().filter(|f| f.long == flag.long).count();
                assert_eq!(same, 1, "{}: --{}", verb.name, flag.long);
            }
        }
    }

    /// Ruling R26: `illumina-basecalling` refuses to run without `-o`;
    /// `-o -` names standard output.
    #[test]
    fn illumina_basecalling_requires_output() {
        let verb = find("illumina-basecalling").expect("registered");
        let flags = verb.flags();
        let parse = |extra: &[&str]| {
            let mut args: Vec<String> = ["dir", "--lane", "1", "--read-structure", "8B"]
                .iter()
                .map(|s| (*s).to_owned())
                .collect();
            args.extend(extra.iter().map(|s| (*s).to_owned()));
            grammar::parse(verb.name, &flags, &args).expect("parses")
        };
        let error = verb
            .output_path(&parse(&[]), &[])
            .expect_err("no -o is a usage error");
        let text = error.to_string();
        assert!(text.contains("missing -o FILE"), "{text}");
        assert_eq!(verb.output_path(&parse(&["-o", "-"]), &[]).ok(), Some(None));
        assert_eq!(
            verb.output_path(&parse(&["-o", "m"]), &[]).ok(),
            Some(Some(PathBuf::from("m")))
        );
        let extract = find("extract-illumina-barcodes").expect("registered");
        assert!(!extract.requires_output);
    }

    /// The barcode list of `illumina-basecalling` is `--input`, a value
    /// flag spelled `INPUT=` and `I=` too; the run folder is positional.
    #[test]
    fn secondary_input_is_a_value_flag() {
        let verb = find("illumina-basecalling").expect("registered");
        let flags = verb.flags();
        assert!(flags.iter().all(|f| f.key != Key::Input));
        let input = flags.iter().find(|f| f.long == "input").expect("--input");
        assert_eq!(input.key, Key::Picard("INPUT"));
        assert!(input.names.contains(&"I") && input.names.contains(&"INPUT"));
        let args: Vec<String> = [
            "dir",
            "--input",
            "list.txt",
            "--lane",
            "1",
            "--read-structure",
            "8B",
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
        let parsed = grammar::parse(verb.name, &flags, &args).expect("parses");
        let picard = verb.picard_arguments(&parsed, &flags).expect("arguments");
        assert!(
            picard.contains(&"BASECALLS_DIR=dir".to_owned()),
            "{picard:?}"
        );
        assert!(picard.contains(&"INPUT=list.txt".to_owned()), "{picard:?}");
        let insert_size = find("insert-size").expect("registered").flags();
        assert!(insert_size.iter().any(|f| f.key == Key::Input));
    }

    #[test]
    fn stems() {
        assert_eq!(stem("dir/NA12878.bam"), "NA12878");
        assert_eq!(stem("calls.vcf.gz"), "calls");
        assert_eq!(stem("-"), "stdin");
        assert_eq!(stem("out/shard.1"), "shard.1");
    }
}
