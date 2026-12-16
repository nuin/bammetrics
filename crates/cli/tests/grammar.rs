//! The verb grammar end to end (docs/05 section 7 row 8): for every tool
//! verb, the kebab, `--PICARD_KEY` and `PICARD_KEY=` spellings of one
//! option write the same files, and those files hold the metrics the
//! Picard face writes for the same arguments. The multi-file verbs and
//! `collect` name their files as `CollectMultipleMetrics` does. A BAM on
//! standard input gives the metrics of the file, the boolean forms agree,
//! and the Picard face prints the verb help for `--help`.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const IS: &str = "tests/data/insert_size.bam";
const REF: &str = "tests/data/ref_100k.fa";
const IL: &str = "tests/data/targets.interval_list";
const QY_A: &str = "tests/data/quality_yield_a.txt";
const QY_B: &str = "tests/data/quality_yield_b.txt";
const MD: &str = "tests/data/markdup.bam";
const UMI: &str = "tests/data/umi_aware.bam";
const ART: &str = "tests/data/artifact.bam";
const ART_PREFIX: &str = "tests/data/artifact/artifact";
const OXOG: &str = "tests/data/oxog.bam";
/// The W31 copy of the reference: its .dict sits beside it.
const SAM_ERROR_REF: &str = "tests/data/validate_sam/w31/ref_100k.fa";
const GFF: &str = "tests/data/sort_gff/h.gff3";
const HAPLOTYPE_MAP: &str = "tests/data/fingerprint/map.haplotype_map.txt";
const HAPLOTYPE_REF: &str = "tests/data/fingerprint/ref.fa";
const FQ1: &str = "tests/data/fastq/pair_1.fastq";
const FQ2: &str = "tests/data/fastq/pair_2.fastq";
const UBAM: &str = "tests/data/ubam_tags.bam";
const TRIO: &str = "tests/data/mendelian/trio.vcf.gz";
const PED: &str = "tests/data/mendelian/families.ped";
const MT: &str = "tests/data/mt_copy_number.bam";
const INDEX_DEPTH: &str = "tests/data/index_depth.bam";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn bammetrics(args: &[String]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(|s| (*s).to_owned()).collect()
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("bammetrics-grammar-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("temp dir");
    dir
}

fn run_ok(args: &[String]) -> Output {
    let run = bammetrics(args);
    assert!(
        run.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    run
}

/// Every file under `dir` by name, with the `StringHeader` text lines
/// (the command line and the clock) left out. A BAM is left out: its
/// `@PG` line holds the command line.
fn bodies(dir: &Path) -> BTreeMap<String, String> {
    let mut files = BTreeMap::new();
    for entry in fs::read_dir(dir).expect("list") {
        let path = entry.expect("entry").path();
        if path.extension().is_some_and(|e| e == "bam") {
            continue;
        }
        // The directory a split writes into: its files under `DIR/NAME`.
        if path.is_dir() {
            let dir = path.file_name().expect("name").to_string_lossy();
            for (name, body) in bodies(&path) {
                files.insert(format!("{dir}/{name}"), body);
            }
            continue;
        }
        // A BGZF VCF and its .tbi are bytes: compared as they are. A tribble
        // .idx names its VCF's path and time: those are cut out.
        let mut bytes = fs::read(&path).expect("read");
        if path.extension().is_some_and(|e| e == "idx") && bytes.starts_with(b"TIDX") {
            let uri_end = 12 + bytes[12..].iter().position(|&b| b == 0).expect("a URI");
            bytes.drain(12..uri_end + 17);
        }
        let text =
            String::from_utf8(bytes).unwrap_or_else(|binary| format!("{:?}", binary.into_bytes()));
        // A fingerprint VCF's `##fileDate` is the time it was written.
        // A BaitDesigner parameters file prints OUTPUT_DIRECTORY as given.
        let body: Vec<&str> = text
            .lines()
            .filter(|l| {
                !l.starts_with("# ")
                    && !l.starts_with("##fileDate=")
                    && !l.starts_with("OUTPUT_DIRECTORY=")
            })
            .collect();
        let name = path
            .file_name()
            .expect("name")
            .to_string_lossy()
            .into_owned();
        files.insert(name, body.join("\n"));
    }
    files
}

/// Files a test builds for the tools whose inputs are not committed: a
/// BED file, a refFlat annotation and a one-sample VCF.
struct Built {
    bed: String,
    ref_flat: String,
    vcf: String,
}

/// The input files, in a directory of `test`'s own: two tests building one
/// directory at once would remove each other's files.
fn build_inputs(test: &str) -> Built {
    let dir = fresh_dir(&format!("inputs-{test}"));
    let bed = dir.join("panel.bed");
    fs::write(&bed, "chr1\t1000\t1100\nchr1\t2000\t2050\n").expect("bed");
    let ref_flat = dir.join("genes.refflat");
    fs::write(
        &ref_flat,
        "G1\tT1\tchr1\t+\t900\t2100\t1000\t2000\t1\t900,\t2100,\n",
    )
    .expect("refflat");
    let vcf = dir.join("calls.vcf");
    fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t1050\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\n\
         chr1\t2010\t.\tC\tT\t50\tPASS\t.\tGT\t1/1\n",
    )
    .expect("vcf");
    let text = |p: PathBuf| p.to_string_lossy().into_owned();
    Built {
        bed: text(bed),
        ref_flat: text(ref_flat),
        vcf: text(vcf),
    }
}

/// One row of the matrix: the verb, its Picard class, the positional and
/// further arguments in verb form and in Picard form, the option tried in
/// three spellings, and the Picard face's file options for an output
/// named `out` (`None`: the verb's default naming is a single file).
struct Case {
    verb: &'static str,
    class: &'static str,
    verb_args: Vec<String>,
    picard_args: Vec<String>,
    option: Option<(&'static str, &'static str)>,
    picard_outputs: fn(&str) -> Vec<String>,
}

fn single(out: &str) -> Vec<String> {
    vec![format!("O={out}")]
}

fn prefix(out: &str) -> Vec<String> {
    vec![format!("O={out}")]
}

/// `OUTPUT_DIRECTORY`, made first: Picard writes into it and makes none.
fn output_directory(out: &str) -> Vec<String> {
    fs::create_dir_all(out).expect("the output directory");
    vec![format!("OUTPUT_DIRECTORY={out}")]
}

/// A tool without an `OUTPUT` option: the Picard face prints, and the
/// runner saves its standard output as the file.
fn no_output(_out: &str) -> Vec<String> {
    Vec::new()
}

fn cases(built: &Built) -> Vec<Case> {
    let bam = |extra: &[&str]| strings(&[&[IS], extra].concat());
    let picard_bam = |extra: &[&str]| strings(&[&[&format!("I={IS}")[..]], extra].concat());
    let r = format!("R={REF}");
    vec![
        Case {
            verb: "insert-size",
            class: "CollectInsertSizeMetrics",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("MINIMUM_PCT", "0.5")),
            picard_outputs: single,
        },
        Case {
            verb: "alignment-summary",
            class: "CollectAlignmentSummaryMetrics",
            verb_args: bam(&["-R", REF]),
            picard_args: picard_bam(&[&r]),
            option: Some(("MAX_INSERT_SIZE", "1000")),
            picard_outputs: single,
        },
        Case {
            verb: "quality-yield",
            class: "CollectQualityYieldMetrics",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("INCLUDE_SECONDARY_ALIGNMENTS", "true")),
            picard_outputs: single,
        },
        Case {
            verb: "hs-metrics",
            class: "CollectHsMetrics",
            verb_args: bam(&[
                "--bait-intervals",
                IL,
                "--target-intervals",
                IL,
                "--coverage-cap",
                "50",
            ]),
            picard_args: picard_bam(&[&format!("BI={IL}"), &format!("TI={IL}"), "COVERAGE_CAP=50"]),
            option: Some(("SAMPLE_SIZE", "1000")),
            picard_outputs: single,
        },
        Case {
            verb: "coverage-gaps",
            class: "CollectCoverageGaps",
            verb_args: bam(&["--target-intervals", IL]),
            picard_args: picard_bam(&[&format!("TI={IL}")]),
            option: Some(("MIN_DEPTH", "5")),
            picard_outputs: single,
        },
        Case {
            verb: "sex-check",
            class: "CollectSexCheckMetrics",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("MINIMUM_MAPPING_QUALITY", "0")),
            picard_outputs: single,
        },
        Case {
            verb: "gc-bias",
            class: "CollectGcBiasMetrics",
            verb_args: bam(&["-R", REF]),
            picard_args: picard_bam(&[&r]),
            option: Some(("SCAN_WINDOW_SIZE", "50")),
            picard_outputs: |out| {
                vec![
                    format!("O={out}.gc_bias.detail_metrics"),
                    format!("S={out}.gc_bias.summary_metrics"),
                ]
            },
        },
        Case {
            verb: "quality-score-distribution",
            class: "QualityScoreDistribution",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("ALIGNED_READS_ONLY", "true")),
            picard_outputs: single,
        },
        Case {
            verb: "mean-quality-by-cycle",
            class: "MeanQualityByCycle",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("PF_READS_ONLY", "true")),
            picard_outputs: single,
        },
        Case {
            verb: "base-distribution-by-cycle",
            class: "CollectBaseDistributionByCycle",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("ALIGNED_READS_ONLY", "true")),
            picard_outputs: single,
        },
        Case {
            verb: "duplicate-metrics",
            class: "CollectDuplicateMetrics",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("STOP_AFTER", "10")),
            picard_outputs: |out| vec![format!("M={out}")],
        },
        Case {
            verb: "library-complexity",
            class: "EstimateLibraryComplexity",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("MIN_GROUP_COUNT", "1")),
            picard_outputs: single,
        },
        Case {
            verb: "multiple-metrics",
            class: "CollectMultipleMetrics",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("PROGRAM", "CollectQualityYieldMetrics")),
            picard_outputs: prefix,
        },
        Case {
            verb: "accumulate-quality-yield",
            class: "AccumulateQualityYieldMetrics",
            verb_args: strings(&[QY_A, QY_B]),
            picard_args: strings(&[&format!("I={QY_A}"), &format!("I={QY_B}")]),
            option: None,
            picard_outputs: single,
        },
        Case {
            verb: "wgs",
            class: "CollectWgsMetrics",
            verb_args: bam(&["-R", REF, "--stop-after", "5000"]),
            picard_args: picard_bam(&[&r, "STOP_AFTER=5000"]),
            option: Some(("SAMPLE_SIZE", "100")),
            picard_outputs: single,
        },
        Case {
            verb: "raw-wgs",
            class: "CollectRawWgsMetrics",
            verb_args: bam(&["-R", REF, "--stop-after", "5000", "--sample-size", "100"]),
            picard_args: picard_bam(&[&r, "STOP_AFTER=5000", "SAMPLE_SIZE=100"]),
            option: Some(("MINIMUM_BASE_QUALITY", "10")),
            picard_outputs: single,
        },
        Case {
            verb: "wgs-with-non-zero-coverage",
            class: "CollectWgsMetricsWithNonZeroCoverage",
            verb_args: bam(&["-R", REF, "--stop-after", "5000", "--sample-size", "100"]),
            picard_args: picard_bam(&[&r, "STOP_AFTER=5000", "SAMPLE_SIZE=100"]),
            option: Some(("COVERAGE_CAP", "50")),
            picard_outputs: single,
        },
        Case {
            verb: "targeted-pcr",
            class: "CollectTargetedPcrMetrics",
            verb_args: bam(&[
                "--amplicon-intervals",
                IL,
                "--target-intervals",
                IL,
                "--sample-size",
                "100",
            ]),
            picard_args: picard_bam(&[&format!("AI={IL}"), &format!("TI={IL}"), "SAMPLE_SIZE=100"]),
            option: Some(("NEAR_DISTANCE", "100")),
            picard_outputs: single,
        },
        Case {
            verb: "rna-seq",
            class: "CollectRnaSeqMetrics",
            verb_args: bam(&[
                "--ref-flat",
                &built.ref_flat,
                "--strand-specificity",
                "NONE",
            ]),
            picard_args: picard_bam(&[
                &format!("REF_FLAT={}", built.ref_flat),
                "STRAND_SPECIFICITY=NONE",
            ]),
            option: Some(("MINIMUM_LENGTH", "100")),
            picard_outputs: single,
        },
        Case {
            verb: "variant-calling",
            class: "CollectVariantCallingMetrics",
            verb_args: strings(&[&built.vcf, "--dbsnp", &built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf), &format!("DBSNP={}", built.vcf)]),
            option: Some(("THREAD_COUNT", "2")),
            picard_outputs: prefix,
        },
        Case {
            verb: "genotype-concordance",
            class: "GenotypeConcordance",
            verb_args: strings(&[&built.vcf, &built.vcf]),
            picard_args: strings(&[
                &format!("TRUTH_VCF={}", built.vcf),
                &format!("CALL_VCF={}", built.vcf),
            ]),
            option: Some(("MIN_DP", "0")),
            picard_outputs: prefix,
        },
        Case {
            verb: "bed-to-interval-list",
            class: "BedToIntervalList",
            verb_args: strings(&[&built.bed, "--sequence-dictionary", IL]),
            picard_args: strings(&[&format!("I={}", built.bed), &format!("SD={IL}")]),
            option: Some(("UNIQUE", "true")),
            picard_outputs: single,
        },
        // Equal files, so both faces exit 0.
        Case {
            verb: "compare-metrics",
            class: "CompareMetrics",
            verb_args: strings(&[QY_A, QY_A]),
            picard_args: strings(&[&format!("I={QY_A}"), &format!("I={QY_A}")]),
            option: Some(("KEY", "TOTAL_READS")),
            picard_outputs: single,
        },
        Case {
            verb: "create-sequence-dictionary",
            class: "CreateSequenceDictionary",
            verb_args: strings(&[REF]),
            picard_args: strings(&[&r]),
            option: Some(("GENOME_ASSEMBLY", "GRCh38")),
            picard_outputs: single,
        },
        // -o is the BAM; the metrics file is compared.
        Case {
            verb: "mark-duplicates",
            class: "MarkDuplicates",
            verb_args: strings(&[MD]),
            picard_args: strings(&[&format!("I={MD}")]),
            option: Some(("TAGGING_POLICY", "All")),
            picard_outputs: marked,
        },
        // The BAM's @PG line holds the command line: the metrics compare.
        Case {
            verb: "downsample-sam",
            class: "DownsampleSam",
            verb_args: strings(&[MD]),
            picard_args: strings(&[&format!("I={MD}")]),
            option: Some(("PROBABILITY", "0.5")),
            picard_outputs: marked,
        },
        Case {
            verb: "mark-duplicates-with-mate-cigar",
            class: "MarkDuplicatesWithMateCigar",
            verb_args: strings(&[MD]),
            picard_args: strings(&[&format!("I={MD}")]),
            option: Some(("MINIMUM_DISTANCE", "300")),
            picard_outputs: marked,
        },
        Case {
            verb: "simple-mark-duplicates-with-mate-cigar",
            class: "SimpleMarkDuplicatesWithMateCigar",
            verb_args: strings(&[MD]),
            picard_args: strings(&[&format!("I={MD}")]),
            option: Some(("DUPLICATE_SCORING_STRATEGY", "RANDOM")),
            picard_outputs: marked,
        },
        Case {
            verb: "umi-aware-mark-duplicates-with-mate-cigar",
            class: "UmiAwareMarkDuplicatesWithMateCigar",
            verb_args: strings(&[UMI]),
            picard_args: strings(&[&format!("I={UMI}")]),
            option: Some(("MAX_EDIT_DISTANCE_TO_JOIN", "2")),
            picard_outputs: umi_marked,
        },
        Case {
            verb: "mark-illumina-adapters",
            class: "MarkIlluminaAdapters",
            verb_args: strings(&["tests/data/illumina_adapters/paired.sam"]),
            picard_args: strings(&["I=tests/data/illumina_adapters/paired.sam"]),
            option: Some(("ADAPTER_TRUNCATION_LENGTH", "12")),
            picard_outputs: marked,
        },
        Case {
            verb: "sequencing-artifact",
            class: "CollectSequencingArtifactMetrics",
            verb_args: strings(&[ART, "-R", REF]),
            picard_args: strings(&[&format!("I={ART}"), &r]),
            option: Some(("CONTEXT_SIZE", "0")),
            picard_outputs: prefix,
        },
        Case {
            verb: "convert-sequencing-artifact-to-oxo-g",
            class: "ConvertSequencingArtifactToOxoG",
            verb_args: strings(&[ART_PREFIX]),
            picard_args: strings(&[&format!("I={ART_PREFIX}")]),
            option: Some((
                "BAIT_BIAS_IN",
                "tests/data/artifact/artifact.bait_bias_detail_metrics",
            )),
            picard_outputs: prefix,
        },
        Case {
            verb: "oxo-g",
            class: "CollectOxoGMetrics",
            verb_args: strings(&[OXOG, "-R", REF]),
            picard_args: strings(&[&format!("I={OXOG}"), &r]),
            option: Some(("CONTEXT_SIZE", "0")),
            picard_outputs: single,
        },
        // The reference needs its .dict, which REF lacks.
        Case {
            verb: "sam-error",
            class: "CollectSamErrorMetrics",
            verb_args: strings(&[OXOG, "-R", SAM_ERROR_REF]),
            picard_args: strings(&[&format!("I={OXOG}"), &format!("R={SAM_ERROR_REF}")]),
            option: Some(("MIN_BASE_Q", "10")),
            picard_outputs: prefix,
        },
        // No OUTPUT option: the Picard face prints, so the Picard side goes to
        // the verb's own `-o` through `no_output`.
        Case {
            verb: "bam-index-stats",
            class: "BamIndexStats",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("VALIDATION_STRINGENCY", "SILENT")),
            picard_outputs: no_output,
        },
        // The fixture has no duplicate flag set, so both faces exit 0 and
        // write an empty file.
        Case {
            verb: "check-duplicate-marking",
            class: "CheckDuplicateMarking",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("MODE", "PRIMARY_ONLY")),
            picard_outputs: single,
        },
        Case {
            verb: "jumping-library",
            class: "CollectJumpingLibraryMetrics",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("TAIL_LIMIT", "100")),
            picard_outputs: single,
        },
        // No OUTPUT option: the Picard face prints the SAM text.
        Case {
            verb: "view-sam",
            class: "ViewSam",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("ALIGNMENT_STATUS", "Aligned")),
            picard_outputs: no_output,
        },
        // -o is the sorted file; SAM text, so the bodies compare.
        Case {
            verb: "sort-sam",
            class: "SortSam",
            verb_args: bam(&[]),
            picard_args: picard_bam(&[]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "mt-copy-number",
            class: "CollectMtCopyNumberMetrics",
            verb_args: strings(&[MT]),
            picard_args: strings(&[&format!("I={MT}")]),
            option: Some(("MINIMUM_BASE_QUALITY", "0")),
            picard_outputs: single,
        },
        Case {
            verb: "exon-coverage",
            class: "CollectExonCoverageMetrics",
            verb_args: bam(&["--annotation", "tests/data/exons.gtf"]),
            picard_args: picard_bam(&["ANNOTATION=tests/data/exons.gtf"]),
            option: Some(("MIN_DEPTH", "1")),
            picard_outputs: single,
        },
        Case {
            verb: "adapter-content",
            class: "CollectAdapterContentMetrics",
            verb_args: strings(&["tests/data/adapter_content.bam"]),
            picard_args: strings(&["I=tests/data/adapter_content.bam"]),
            option: Some(("ADAPTER_KMER", "10")),
            picard_outputs: single,
        },
        Case {
            verb: "duplicate-by-tile",
            class: "CollectDuplicateByTileMetrics",
            verb_args: strings(&[MD]),
            picard_args: strings(&[&format!("I={MD}")]),
            option: Some(("OUTLIER_SD", "2")),
            picard_outputs: single,
        },
        Case {
            verb: "telomere",
            class: "CollectTelomereMetrics",
            verb_args: strings(&["tests/data/telomere.bam"]),
            picard_args: strings(&["I=tests/data/telomere.bam"]),
            option: Some(("TELOMERE_REPEAT_THRESHOLD", "6")),
            picard_outputs: single,
        },
        Case {
            verb: "index-depth",
            class: "CollectIndexDepthMetrics",
            verb_args: strings(&[INDEX_DEPTH]),
            picard_args: strings(&[&format!("I={INDEX_DEPTH}")]),
            option: Some(("READ_LENGTH", "150")),
            picard_outputs: single,
        },
        // A BAM, so the .md5 of each BAM compares.
        Case {
            verb: "add-comments-to-bam",
            class: "AddCommentsToBam",
            verb_args: strings(&[MD, "--create-md5-file"]),
            picard_args: strings(&[&format!("I={MD}"), "CREATE_MD5_FILE=true"]),
            option: Some(("COMMENT", "note")),
            picard_outputs: commented_bam,
        },
        // SAM text in and out: the bodies compare.
        Case {
            verb: "replace-sam-header",
            class: "ReplaceSamHeader",
            verb_args: strings(&["tests/data/markdup.sam"]),
            picard_args: strings(&["I=tests/data/markdup.sam"]),
            option: Some(("HEADER", "tests/data/oxog.bam")),
            picard_outputs: sorted_sam,
        },
        // SAM text in and out: the bodies compare.
        Case {
            verb: "add-o-a-tag",
            class: "AddOATag",
            verb_args: strings(&["tests/data/markdup.sam"]),
            picard_args: strings(&["I=tests/data/markdup.sam"]),
            option: Some(("INTERVAL_LIST", "tests/data/targets.interval_list")),
            picard_outputs: sorted_sam,
        },
        // SAM text in and out: the bodies compare.
        Case {
            verb: "clean-sam",
            class: "CleanSam",
            verb_args: strings(&["tests/data/clean_sam.sam"]),
            picard_args: strings(&["I=tests/data/clean_sam.sam"]),
            option: Some(("COMPRESSION_LEVEL", "1")),
            picard_outputs: sorted_sam,
        },
        // SAM text out, so the bodies with MD, NM and UQ compare.
        Case {
            verb: "set-nm-md-and-uq-tags",
            class: "SetNmMdAndUqTags",
            verb_args: strings(&[MD, "--is-bisulfite-sequence"]),
            picard_args: strings(&[&format!("I={MD}"), "IS_BISULFITE_SEQUENCE=true"]),
            option: Some(("REFERENCE_SEQUENCE", REF)),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "set-nm-and-uq-tags",
            class: "SetNmAndUqTags",
            verb_args: strings(&["tests/data/markdup.sam", "--set-only-uq"]),
            picard_args: strings(&["I=tests/data/markdup.sam", "SET_ONLY_UQ=true"]),
            option: Some(("REFERENCE_SEQUENCE", REF)),
            picard_outputs: sorted_sam,
        },
        // SAM text out, so the bodies with the read group compare.
        Case {
            verb: "add-or-replace-read-groups",
            class: "AddOrReplaceReadGroups",
            verb_args: strings(&[
                "tests/data/revert.sam",
                "--rglb",
                "l",
                "--rgpl",
                "P",
                "--rgpu",
                "u",
                "--rgsm",
                "s",
            ]),
            picard_args: strings(&[
                "I=tests/data/revert.sam",
                "RGLB=l",
                "RGPL=P",
                "RGPU=u",
                "RGSM=s",
            ]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "revert-original-base-qualities-and-add-mate-cigar",
            class: "RevertOriginalBaseQualitiesAndAddMateCigar",
            verb_args: strings(&["tests/data/revert.sam", "--no-create-md5-file"]),
            picard_args: strings(&["I=tests/data/revert.sam", "CREATE_MD5_FILE=false"]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "revert-sam",
            class: "RevertSam",
            verb_args: strings(&["tests/data/revert.sam", "--sanitize"]),
            picard_args: strings(&["I=tests/data/revert.sam", "SANITIZE=true"]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: sorted_sam,
        },
        // SAM text in, so the files of the directory are SAM text.
        Case {
            verb: "split-sam-by-library",
            class: "SplitSamByLibrary",
            verb_args: strings(&["tests/data/markdup.sam"]),
            picard_args: strings(&["I=tests/data/markdup.sam"]),
            option: Some(("CREATE_MD5_FILE", "true")),
            picard_outputs: split_directory,
        },
        Case {
            verb: "split-sam-by-number-of-reads",
            class: "SplitSamByNumberOfReads",
            verb_args: strings(&["tests/data/markdup.sam"]),
            picard_args: strings(&["I=tests/data/markdup.sam"]),
            option: Some(("SPLIT_TO_N_FILES", "3")),
            picard_outputs: split_directory,
        },
        // A directory of gzip files, named by ANALYSIS_DIR on the Picard face.
        Case {
            verb: "bam-to-bfq",
            class: "BamToBfq",
            verb_args: strings(&["tests/data/markdup.sam", "-F", "x", "--no-paired-run"]),
            picard_args: strings(&["I=tests/data/markdup.sam", "F=x", "PE=false"]),
            option: Some(("COMPRESSION_LEVEL", "1")),
            picard_outputs: analysis_directory,
        },
        // Stored blocks at level 0, so the .md5 of each BAM compares.
        Case {
            verb: "gather-bam-files",
            class: "GatherBamFiles",
            verb_args: strings(&[MD, "--input", MD, "--create-md5-file"]),
            picard_args: strings(&[
                &format!("I={MD}"),
                &format!("I={MD}"),
                "CREATE_MD5_FILE=true",
            ]),
            option: Some(("COMPRESSION_LEVEL", "0")),
            picard_outputs: commented_bam,
        },
        Case {
            verb: "interval-list-to-bed",
            class: "IntervalListToBed",
            verb_args: strings(&[IL]),
            picard_args: strings(&[&format!("I={IL}")]),
            option: Some(("SCORE", "7")),
            picard_outputs: single,
        },
        Case {
            verb: "vcf-to-interval-list",
            class: "VcfToIntervalList",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("VARIANT_ID_METHOD", "USE_FIRST")),
            picard_outputs: single,
        },
        Case {
            verb: "calculate-read-group-checksum",
            class: "CalculateReadGroupChecksum",
            verb_args: strings(&["tests/data/oxog.bam"]),
            picard_args: strings(&["I=tests/data/oxog.bam"]),
            option: Some(("VALIDATION_STRINGENCY", "SILENT")),
            picard_outputs: single,
        },
        Case {
            verb: "quality-yield-s-n-v-q",
            class: "CollectQualityYieldMetricsSNVQ",
            verb_args: strings(&["tests/data/snvq.bam"]),
            picard_args: strings(&["I=tests/data/snvq.bam"]),
            option: Some(("ALTERNATE_QUALITY_ATTRIBUTE", "XQ")),
            picard_outputs: single,
        },
        // The legacy key IGNORET0TAG on the Picard face, the new-syntax
        // flag on the verb.
        Case {
            verb: "quality-yield-flow",
            class: "CollectQualityYieldMetricsFlow",
            verb_args: strings(&["tests/data/flow/flow.bam", "--flow-ignore-t0-tag", "true"]),
            picard_args: strings(&["I=tests/data/flow/flow.bam", "IGNORET0TAG=true"]),
            option: Some(("FLOW_FILL_EMPTY_BINS_VALUE", "0.001")),
            picard_outputs: single,
        },
        Case {
            verb: "umi-prevalence",
            class: "CollectUmiPrevalenceMetrics",
            verb_args: strings(&["tests/data/umi_prevalence.bam"]),
            picard_args: strings(&["I=tests/data/umi_prevalence.bam"]),
            option: Some(("MINIMUM_BARCODE_BQ", "40")),
            picard_outputs: single,
        },
        Case {
            verb: "independent-replicate",
            class: "CollectIndependentReplicateMetrics",
            verb_args: strings(&[
                "tests/data/replicates/sets.bam",
                "--vcf",
                "tests/data/replicates/sets.vcf",
            ]),
            picard_args: strings(&[
                "I=tests/data/replicates/sets.bam",
                "V=tests/data/replicates/sets.vcf",
            ]),
            option: Some(("MINIMUM_GQ", "99")),
            picard_outputs: single,
        },
        Case {
            verb: "crosscheck-fingerprints",
            class: "CrosscheckFingerprints",
            verb_args: strings(&[
                "tests/data/fingerprint/p0.bam",
                "--haplotype-map",
                "tests/data/fingerprint/map.haplotype_map.txt",
            ]),
            picard_args: strings(&[
                "I=tests/data/fingerprint/p0.bam",
                "H=tests/data/fingerprint/map.haplotype_map.txt",
            ]),
            option: Some(("LOSS_OF_HET_RATE", "0.25")),
            picard_outputs: single,
        },
        Case {
            verb: "crosscheck-read-group-fingerprints",
            class: "CrosscheckReadGroupFingerprints",
            verb_args: strings(&[
                "tests/data/fingerprint/rg_twin.bam",
                "--haplotype-map",
                "tests/data/fingerprint/map.haplotype_map.txt",
            ]),
            picard_args: strings(&[
                "I=tests/data/fingerprint/rg_twin.bam",
                "H=tests/data/fingerprint/map.haplotype_map.txt",
            ]),
            option: Some(("LOSS_OF_HET_RATE", "0.25")),
            picard_outputs: single,
        },
        Case {
            verb: "extract-fingerprint",
            class: "ExtractFingerprint",
            verb_args: strings(&[
                "tests/data/fingerprint/deep.bam",
                "--haplotype-map",
                HAPLOTYPE_MAP,
                "-R",
                HAPLOTYPE_REF,
            ]),
            picard_args: strings(&[
                "I=tests/data/fingerprint/deep.bam",
                &format!("H={HAPLOTYPE_MAP}"),
                &format!("R={HAPLOTYPE_REF}"),
            ]),
            option: Some(("LOCUS_MAX_READS", "5")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "identify-contaminant",
            class: "IdentifyContaminant",
            verb_args: strings(&[
                "tests/data/fingerprint/mix_rate.bam",
                "--haplotype-map",
                HAPLOTYPE_MAP,
                "-R",
                HAPLOTYPE_REF,
            ]),
            picard_args: strings(&[
                "I=tests/data/fingerprint/mix_rate.bam",
                &format!("H={HAPLOTYPE_MAP}"),
                &format!("R={HAPLOTYPE_REF}"),
            ]),
            option: Some(("CONTAMINATION", "0.2")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "calculate-fingerprint",
            class: "CalculateFingerprintMetrics",
            verb_args: strings(&[
                "tests/data/fingerprint/mix_3rg.bam",
                "--haplotype-map",
                HAPLOTYPE_MAP,
            ]),
            picard_args: strings(&[
                "I=tests/data/fingerprint/mix_3rg.bam",
                &format!("H={HAPLOTYPE_MAP}"),
            ]),
            option: Some(("CALCULATE_BY", "SAMPLE")),
            picard_outputs: single,
        },
        Case {
            verb: "cluster-crosscheck",
            class: "ClusterCrosscheckMetrics",
            verb_args: strings(&["tests/data/fingerprint/cluster_ties.txt"]),
            picard_args: strings(&["I=tests/data/fingerprint/cluster_ties.txt"]),
            option: Some(("LOD_THRESHOLD", "-1")),
            picard_outputs: single,
        },
        // METRICS_FILE_PREFIX is the prefix of the two files.
        Case {
            verb: "rrbs",
            class: "CollectRrbsMetrics",
            verb_args: strings(&["tests/data/rrbs.bam", "-R", REF]),
            picard_args: strings(&["I=tests/data/rrbs.bam", &r]),
            option: Some(("MAX_MISMATCH_RATE", "0.2")),
            picard_outputs: |out| vec![format!("M={out}")],
        },
        Case {
            verb: "create-baf-regress-file",
            class: "CreateBafRegressMetricsFile",
            verb_args: strings(&["tests/data/arrays/bafregress.txt"]),
            picard_args: strings(&["I=tests/data/arrays/bafregress.txt"]),
            option: None,
            picard_outputs: prefix,
        },
        Case {
            verb: "create-verify-i-d-intensity-contamination-file",
            class: "CreateVerifyIDIntensityContaminationMetricsFile",
            verb_args: strings(&["tests/data/arrays/verifyidintensity.txt"]),
            picard_args: strings(&["I=tests/data/arrays/verifyidintensity.txt"]),
            option: None,
            picard_outputs: prefix,
        },
        Case {
            verb: "arrays-variant-calling",
            class: "CollectArraysVariantCallingMetrics",
            verb_args: strings(&[
                "tests/data/arrays/arrays.vcf.gz",
                "--dbsnp",
                "tests/data/arrays/dbsnp.vcf",
            ]),
            picard_args: strings(&[
                "I=tests/data/arrays/arrays.vcf.gz",
                "DBSNP=tests/data/arrays/dbsnp.vcf",
            ]),
            option: Some(("CALL_RATE_PF_THRESHOLD", "0.5")),
            picard_outputs: prefix,
        },
        Case {
            verb: "scatter-intervals-by-ns",
            class: "ScatterIntervalsByNs",
            verb_args: strings(&["tests/data/n_runs.fa"]),
            picard_args: strings(&["R=tests/data/n_runs.fa"]),
            option: Some(("MAX_TO_MERGE", "2")),
            picard_outputs: single,
        },
        Case {
            verb: "non-n-fasta-size",
            class: "NonNFastaSize",
            verb_args: strings(&["tests/data/n_runs.fa"]),
            picard_args: strings(&["I=tests/data/n_runs.fa"]),
            option: Some(("INTERVALS", "tests/data/n_runs.interval_list")),
            picard_outputs: single,
        },
        Case {
            verb: "normalize-fasta",
            class: "NormalizeFasta",
            verb_args: strings(&["tests/data/n_runs.fa"]),
            picard_args: strings(&["I=tests/data/n_runs.fa"]),
            option: Some(("LINE_LENGTH", "30")),
            picard_outputs: single,
        },
        // A directory of text files, named by OUTPUT_DIRECTORY (O) on the
        // Picard face.
        Case {
            verb: "bait-designer",
            class: "BaitDesigner",
            verb_args: strings(&[
                "tests/data/bait_designer/targets.interval_list",
                "--design-name",
                "d",
                "-R",
                "tests/data/bait_designer/ref.fa",
                "--pool-size",
                "7",
            ]),
            picard_args: strings(&[
                "T=tests/data/bait_designer/targets.interval_list",
                "DESIGN_NAME=d",
                "R=tests/data/bait_designer/ref.fa",
                "POOL_SIZE=7",
            ]),
            option: Some(("BAIT_OFFSET", "60")),
            picard_outputs: single,
        },
        // Two metrics files in OUTPUT_DIRECTORY, named by OUTPUT_PREFIX (O)
        // on the Picard face.
        Case {
            verb: "illumina-lane",
            class: "CollectIlluminaLaneMetrics",
            verb_args: strings(&[
                "tests/data/illumina/tileRuns/H7BATADXX",
                "--output-prefix",
                "x",
                "--read-structure",
                "76T8B76T",
            ]),
            picard_args: strings(&[
                "RUN_DIRECTORY=tests/data/illumina/tileRuns/H7BATADXX",
                "O=x",
                "RS=76T8B76T",
            ]),
            option: Some(("FILE_EXTENSION", "txt")),
            picard_outputs: output_directory,
        },
        // The barcode list is INPUT, a value flag (--input): the run folder
        // is the positional argument.
        Case {
            verb: "illumina-basecalling",
            class: "CollectIlluminaBasecallingMetrics",
            verb_args: strings(&[
                "tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls",
                "--lane",
                "1",
                "--read-structure",
                "25T8B25T",
            ]),
            picard_args: strings(&[
                "B=tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls",
                "L=1",
                "RS=25T8B25T",
            ]),
            option: Some((
                "INPUT",
                "tests/data/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1",
            )),
            picard_outputs: single,
        },
        Case {
            verb: "extract-sequences",
            class: "ExtractSequences",
            verb_args: strings(&[
                "--interval-list",
                "tests/data/extract_sequences.interval_list",
                "-R",
                "tests/data/n_runs.fa",
            ]),
            picard_args: strings(&[
                "INTERVAL_LIST=tests/data/extract_sequences.interval_list",
                "R=tests/data/n_runs.fa",
            ]),
            option: Some(("LINE_LENGTH", "30")),
            picard_outputs: single,
        },
        Case {
            verb: "merge-sam-files",
            class: "MergeSamFiles",
            verb_args: strings(&[
                MD,
                "--input",
                "tests/data/artifact.bam",
                "--create-md5-file",
            ]),
            picard_args: strings(&[
                &format!("I={MD}"),
                "I=tests/data/artifact.bam",
                "CREATE_MD5_FILE=true",
            ]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: commented_bam,
        },
        Case {
            verb: "reorder-sam",
            class: "ReorderSam",
            verb_args: strings(&[
                MD,
                "--sequence-dictionary",
                "tests/data/reorder_extra.dict",
                "--create-md5-file",
            ]),
            picard_args: strings(&[
                &format!("I={MD}"),
                "SD=tests/data/reorder_extra.dict",
                "CREATE_MD5_FILE=true",
            ]),
            option: Some(("MAX_RECORDS_IN_RAM", "5")),
            picard_outputs: commented_bam,
        },
        Case {
            verb: "fix-mate-information",
            class: "FixMateInformation",
            verb_args: strings(&["tests/data/mate_filter.sam", "--no-add-mate-cigar"]),
            picard_args: strings(&["I=tests/data/mate_filter.sam", "ADD_MATE_CIGAR=false"]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "filter-sam-reads",
            class: "FilterSamReads",
            verb_args: strings(&[
                "tests/data/mate_filter.sam",
                "--filter",
                "includeReadList",
                "--read-list-file",
                "tests/data/mate_filter_names.txt",
            ]),
            picard_args: strings(&[
                "I=tests/data/mate_filter.sam",
                "FILTER=includeReadList",
                "READ_LIST_FILE=tests/data/mate_filter_names.txt",
            ]),
            option: Some(("SORT_ORDER", "queryname")),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "sam-format-converter",
            class: "SamFormatConverter",
            verb_args: strings(&[MD]),
            picard_args: strings(&[&format!("I={MD}")]),
            option: Some(("COMPRESSION_LEVEL", "1")),
            picard_outputs: sorted_sam,
        },
        // The Picard face takes the two files as positional arguments. A
        // file against itself, so both faces exit 0.
        Case {
            verb: "compare-s-a-ms",
            class: "CompareSAMs",
            verb_args: strings(&[IS, IS]),
            picard_args: strings(&[IS, IS]),
            option: Some(("COMPARE_MQ", "true")),
            picard_outputs: single,
        },
        Case {
            verb: "split-vcfs",
            class: "SplitVcfs",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("STRICT", "false")),
            picard_outputs: split_vcfs_outputs,
        },
        Case {
            verb: "make-sites-only-vcf",
            class: "MakeSitesOnlyVcf",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("SAMPLE", "S1")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "rename-sample-in-vcf",
            class: "RenameSampleInVcf",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("NEW_SAMPLE_NAME", "RENAMED")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "update-vcf-sequence-dictionary",
            class: "UpdateVcfSequenceDictionary",
            verb_args: strings(&[&built.vcf, "--sequence-dictionary", "tests/data/chr1.dict"]),
            picard_args: strings(&[&format!("I={}", built.vcf), "SD=tests/data/chr1.dict"]),
            option: Some(("CREATE_INDEX", "false")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "make-vcf-sample-name-map",
            class: "MakeVcfSampleNameMap",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: None,
            picard_outputs: single,
        },
        Case {
            verb: "filter-vcf",
            class: "FilterVcf",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("MIN_GQ", "10")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "vcf-format-converter",
            class: "VcfFormatConverter",
            verb_args: strings(&[&built.vcf, "--require-index", "false"]),
            picard_args: strings(&[&format!("I={}", built.vcf), "REQUIRE_INDEX=false"]),
            option: Some(("CREATE_INDEX", "false")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "fix-vcf-header",
            class: "FixVcfHeader",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("CHECK_FIRST_N_RECORDS", "0")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "gather-vcfs",
            class: "GatherVcfs",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("REORDER_INPUT_BY_FIRST_VARIANT", "true")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "sort-vcf",
            class: "SortVcf",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("MAX_RECORDS_IN_RAM", "2")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "merge-vcfs",
            class: "MergeVcfs",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            option: Some(("CREATE_INDEX", "false")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "find-mendelian-violations",
            class: "FindMendelianViolations",
            verb_args: strings(&[TRIO, "--trios", PED]),
            picard_args: strings(&[&format!("I={TRIO}"), &format!("TRIOS={PED}")]),
            option: Some(("MIN_GQ", "20")),
            picard_outputs: single,
        },
        Case {
            verb: "combine-genotyping-array-vcfs",
            class: "CombineGenotypingArrayVcfs",
            verb_args: strings(&[&built.vcf]),
            picard_args: strings(&[&format!("I={}", built.vcf)]),
            // The VCF declares no AC, AF or AN, which the tool writes.
            option: Some(("VALIDATION_STRINGENCY", "LENIENT")),
            picard_outputs: sites_vcf,
        },
        Case {
            verb: "sort-gff",
            class: "SortGff",
            verb_args: strings(&[GFF]),
            picard_args: strings(&[&format!("I={GFF}")]),
            option: Some(("nRecordsInMemory", "2")),
            picard_outputs: gff3,
        },
        Case {
            verb: "convert-haplotype-database-to-vcf",
            class: "ConvertHaplotypeDatabaseToVcf",
            verb_args: strings(&[HAPLOTYPE_MAP, "-R", HAPLOTYPE_REF]),
            picard_args: strings(&[&format!("I={HAPLOTYPE_MAP}"), &format!("R={HAPLOTYPE_REF}")]),
            option: Some(("COMPRESSION_LEVEL", "1")),
            picard_outputs: sites_vcf,
        },
        // -o is SAM text, so the bodies compare.
        Case {
            verb: "fastq-to-sam",
            class: "FastqToSam",
            verb_args: strings(&[FQ1, FQ2, "--sample-name", "s1"]),
            picard_args: strings(&[
                &format!("FASTQ={FQ1}"),
                &format!("FASTQ2={FQ2}"),
                "SAMPLE_NAME=s1",
            ]),
            option: Some(("READ_GROUP_NAME", "rg1")),
            picard_outputs: sorted_sam,
        },
        Case {
            verb: "sam-to-fastq",
            class: "SamToFastq",
            verb_args: strings(&[UBAM, "--interleave", "true"]),
            picard_args: strings(&[&format!("I={UBAM}"), "INTERLEAVE=true"]),
            option: Some(("READ2_TRIM", "3")),
            picard_outputs: fastq,
        },
        Case {
            verb: "sam-to-fastq-with-tags",
            class: "SamToFastqWithTags",
            verb_args: strings(&[
                UBAM,
                "--interleave",
                "true",
                "--sequence-tag-group",
                "CR,UR",
            ]),
            picard_args: strings(&[&format!("I={UBAM}"), "INTERLEAVE=true", "STG=CR,UR"]),
            option: Some(("TAG_GROUP_SEPERATOR", "-")),
            picard_outputs: fastq,
        },
    ]
}

/// `SamToFastq` writes `FASTQ`, which the verb's `-o` names.
fn fastq(out: &str) -> Vec<String> {
    vec![format!("F={out}.fastq")]
}

/// htsjdk's GFF3 writer takes only a GFF3 name.
fn gff3(out: &str) -> Vec<String> {
    vec![format!("O={out}.gff3")]
}

/// `SplitVcfs` has no `OUTPUT`: the verb's `-o PREFIX` names its two files.
fn split_vcfs_outputs(out: &str) -> Vec<String> {
    vec![
        format!("SNP_OUTPUT={out}.snp.vcf.gz"),
        format!("INDEL_OUTPUT={out}.indel.vcf.gz"),
    ]
}

/// The directory a split's Picard face writes into: it must exist, as
/// Picard's does. The verb makes its own.
fn split_directory(out: &str) -> Vec<String> {
    fs::create_dir_all(out).expect("split directory");
    vec![format!("O={out}")]
}

/// `BamToBfq` writes into `ANALYSIS_DIR`, which must exist on the Picard face.
fn analysis_directory(out: &str) -> Vec<String> {
    fs::create_dir_all(out).expect("analysis directory");
    vec![format!("ANALYSIS_DIR={out}")]
}

/// htsjdk types a VCF output by its name: `O=` takes a `.vcf`.
fn sites_vcf(out: &str) -> Vec<String> {
    vec![format!("O={out}.vcf")]
}

fn commented_bam(out: &str) -> Vec<String> {
    vec![format!("O={out}.bam")]
}

/// The `-o` extension of a verb whose `-o` names the file the Picard face
/// writes as `O=OUT.<extension>`.
fn named_output(verb: &str) -> Option<&'static str> {
    match verb {
        "sort-sam"
        | "replace-sam-header"
        | "add-o-a-tag"
        | "clean-sam"
        | "set-nm-md-and-uq-tags"
        | "set-nm-and-uq-tags"
        | "add-or-replace-read-groups"
        | "revert-original-base-qualities-and-add-mate-cigar"
        | "revert-sam"
        | "fix-mate-information"
        | "filter-sam-reads"
        | "sam-format-converter"
        | "fastq-to-sam" => Some("sam"),
        "add-comments-to-bam" | "gather-bam-files" | "merge-sam-files" | "reorder-sam" => {
            Some("bam")
        }
        "make-sites-only-vcf"
        | "rename-sample-in-vcf"
        | "update-vcf-sequence-dictionary"
        | "filter-vcf"
        | "fix-vcf-header"
        | "gather-vcfs"
        | "sort-vcf"
        | "merge-vcfs"
        | "combine-genotyping-array-vcfs"
        | "vcf-format-converter"
        | "convert-haplotype-database-to-vcf"
        | "extract-fingerprint"
        | "identify-contaminant" => Some("vcf"),
        "sort-gff" => Some("gff3"),
        "sam-to-fastq" | "sam-to-fastq-with-tags" => Some("fastq"),
        _ => None,
    }
}

fn marked(out: &str) -> Vec<String> {
    vec![format!("O={out}.bam"), format!("M={out}")]
}

fn umi_marked(out: &str) -> Vec<String> {
    vec![
        format!("O={out}.bam"),
        format!("M={out}"),
        format!("UMI_METRICS={out}.umi"),
    ]
}

fn sorted_sam(out: &str) -> Vec<String> {
    vec![format!("O={out}.sam")]
}

/// The three spellings of `name` with `value`.
fn spellings(name: &str, value: &str) -> [Vec<String>; 3] {
    let kebab = name.to_ascii_lowercase().replace('_', "-");
    [
        vec![format!("--{kebab}"), value.to_owned()],
        vec![format!("--{name}"), value.to_owned()],
        vec![format!("{name}={value}")],
    ]
}

#[test]
fn every_verb_reads_three_spellings_as_the_picard_face_does() {
    let built = build_inputs("spellings");
    let cases = cases(&built);
    for case in &cases {
        let picard_dir = fresh_dir(&format!("{}-picard", case.verb));
        let out = picard_dir.join("out").to_string_lossy().into_owned();
        let mut args = vec![case.class.to_owned()];
        args.extend(case.picard_args.iter().cloned());
        if let Some((name, value)) = case.option {
            args.push(format!("{name}={value}"));
        }
        let outputs = (case.picard_outputs)(&out);
        let printed = outputs.is_empty();
        args.extend(outputs);
        let run = run_ok(&args);
        if printed {
            fs::write(&out, &run.stdout).expect("standard output as the file");
        }
        let expected = bodies(&picard_dir);
        assert!(
            !expected.is_empty(),
            "{}: the Picard face wrote nothing",
            case.verb
        );
        let forms: Vec<Vec<String>> = match case.option {
            Some((name, value)) => spellings(name, value).to_vec(),
            None => vec![Vec::new()],
        };
        for (i, form) in forms.iter().enumerate() {
            let dir = fresh_dir(&format!("{}-{i}", case.verb));
            let out = dir.join("out").to_string_lossy().into_owned();
            let mut args = vec![case.verb.to_owned()];
            args.extend(case.verb_args.iter().cloned());
            args.extend(form.iter().cloned());
            if matches!(
                case.verb,
                "mark-duplicates"
                    | "downsample-sam"
                    | "mark-illumina-adapters"
                    | "mark-duplicates-with-mate-cigar"
                    | "simple-mark-duplicates-with-mate-cigar"
                    | "umi-aware-mark-duplicates-with-mate-cigar"
            ) {
                if case.verb == "umi-aware-mark-duplicates-with-mate-cigar" {
                    args.extend(["--umi-metrics-file".to_owned(), format!("{out}.umi")]);
                }
                args.extend([
                    "-o".to_owned(),
                    format!("{out}.bam"),
                    "--metrics".to_owned(),
                ]);
            } else if let Some(extension) = named_output(case.verb) {
                args.extend(["-o".to_owned(), format!("{out}.{extension}")]);
                run_ok(&args);
                assert_eq!(bodies(&dir), expected, "{} {form:?}", case.verb);
                let _ = fs::remove_dir_all(&dir);
                continue;
            } else {
                args.push("-o".to_owned());
            }
            args.push(out);
            run_ok(&args);
            assert_eq!(bodies(&dir), expected, "{} {form:?}", case.verb);
            let _ = fs::remove_dir_all(&dir);
        }
        let _ = fs::remove_dir_all(&picard_dir);
    }
}

#[test]
fn every_registry_tool_is_in_the_matrix() {
    let built = build_inputs("matrix");
    let listed = run_ok(&strings(&["tools"]));
    let text = String::from_utf8_lossy(&listed.stdout);
    let classes: Vec<&str> = text
        .lines()
        .skip(1)
        .take_while(|l| !l.is_empty())
        .filter_map(|l| l.split_whitespace().nth(1))
        .collect();
    let covered: Vec<&str> = cases(&built).iter().map(|c| c.class).collect();
    // FifoBuffer writes no file: tests/fifo_buffer.rs compares its spellings.
    // BuildBamIndex writes a binary index: tests/build_bam_index.rs compares its.
    // IntervalListTools writes its command line, output path included, into
    // the list: tests/interval_list_tools.rs compares its spellings.
    // PositionBasedDownsampleSam writes only a BAM whose @PG holds the
    // command line: tests/downsample.rs compares its spellings.
    // CheckTerminatorBlock prints on standard error on the Picard face and
    // on standard output on the verb: tests/compare_terminator.rs compares
    // the two.
    // MergePedIntoVcf needs a PED, a MAP and a thresholds file beside the VCF:
    // tests/merge_ped_into_vcf.rs compares its spellings.
    // LiftOverIntervalList needs a chain file and a dictionary beside the list:
    // tests/lift_over_interval_list.rs compares its spellings.
    // LiftoverVcf needs a chain, a target FASTA and a reject file:
    // tests/liftover_vcf.rs compares its spellings.
    // MergeBamAlignment writes only a BAM or SAM text and reads no INPUT:
    // tests/merge_bam_alignment.rs compares its spellings.
    // LiftOverHaplotypeMap needs a chain file and a dictionary beside the map
    // and exits 101 on the fixture: tests/haplotype_map.rs compares its
    // spellings.
    // CheckFingerprint needs a genotypes VCF and a haplotype map and writes
    // two files under a prefix: tests/check_fingerprint.rs compares its
    // spellings.
    // CheckIlluminaDirectory writes no file, logs on standard error and
    // exits 1 with ./errors.count on a failed check: the golden
    // CHECK_ILLUMINA_CASES and tests/concordance compare its faces.
    // CollectHiSeqXPfFailMetrics exits 4 when a tile fails while it is read:
    // the golden HISEQX_PF_FAIL_CASES and tests/concordance compare its faces.
    // ExtractIlluminaBarcodes exits 4 when a tile fails and writes its tile
    // files into BASECALLS_DIR by default: the golden EXTRACT_BARCODES_CASES
    // and tests/concordance compare its faces.
    // ValidateSamFile exits 0 to 3 or 255 on both faces and takes no --format
    // but picard: tests/validate_sam_file.rs compares its spellings.
    let elsewhere = [
        "AccumulateVariantCallingMetrics",
        "ValidateSamFile",
        "FifoBuffer",
        "BuildBamIndex",
        "IntervalListTools",
        "PositionBasedDownsampleSam",
        "CheckTerminatorBlock",
        "MergePedIntoVcf",
        "LiftOverIntervalList",
        "LiftoverVcf",
        "MergeBamAlignment",
        "LiftOverHaplotypeMap",
        "CheckFingerprint",
        "CheckIlluminaDirectory",
        "CollectHiSeqXPfFailMetrics",
        "ExtractIlluminaBarcodes",
        "IlluminaBasecallsToFastq",
        "IlluminaBasecallsToSam",
        "BpmToNormalizationManifestCsv",
        "CompareGtcFiles",
        "CreateExtendedIlluminaManifest",
        "GtcToVcf",
        "VcfToAdpc",
        "CollectFastqMetrics",
        "CollectVariantQcMetrics",
        "CollectStratifiedConcordanceMetrics",
        "CollectIdentityMetrics",
        "CollectContaminationMetrics",
        "CollectRelatednessMetrics",
        "CollectFragmentMetrics",
    ];
    let missing: Vec<&&str> = classes
        .iter()
        .filter(|c| !covered.contains(c) && !elsewhere.contains(c))
        .collect();
    assert!(missing.is_empty(), "no spelling case for {missing:?}");
    assert_eq!(classes.len(), 136);
}

/// `gc-bias`, `multiple-metrics` and `collect` write the names
/// `CollectMultipleMetrics O=PREFIX` writes for the same programs.
#[test]
fn prefix_verbs_name_files_as_collect_multiple_metrics_does() {
    let pairs: [(&[&str], &[&str]); 3] = [
        (
            &["gc-bias", IS, "-R", REF],
            &[
                "PROGRAM=null",
                "PROGRAM=CollectGcBiasMetrics",
                "R=tests/data/ref_100k.fa",
            ],
        ),
        (
            &["collect", IS],
            &[
                "PROGRAM=null",
                "PROGRAM=CollectQualityYieldMetrics",
                "PROGRAM=CollectAlignmentSummaryMetrics",
                "PROGRAM=CollectInsertSizeMetrics",
            ],
        ),
        (&["multiple-metrics", IS], &[]),
    ];
    for (verb, programs) in pairs {
        let verb_dir = fresh_dir(&format!("names-{}", verb[0]));
        let picard_dir = fresh_dir(&format!("names-{}-picard", verb[0]));
        let mut args = strings(verb);
        args.extend(["-o".to_owned(), format!("{}/", verb_dir.display())]);
        run_ok(&args);
        let mut args = strings(&["CollectMultipleMetrics", &format!("I={IS}")]);
        args.push(format!("O={}/insert_size", picard_dir.display()));
        args.extend(strings(programs));
        run_ok(&args);
        let names = |dir: &Path| bodies(dir).into_keys().collect::<Vec<_>>();
        assert_eq!(names(&verb_dir), names(&picard_dir), "{}", verb[0]);
        if verb[0] != "collect" {
            assert_eq!(bodies(&verb_dir), bodies(&picard_dir), "{}", verb[0]);
        }
    }
}

#[test]
fn a_bam_on_standard_input_gives_the_metrics_of_the_file() {
    for verb in ["insert-size", "quality-yield", "alignment-summary"] {
        let from_file = run_ok(&strings(&[verb, IS]));
        let piped = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
            .args([verb, "-"])
            .current_dir(root())
            .stdin(Stdio::from(fs::File::open(root().join(IS)).expect("bam")))
            .output()
            .expect("run bammetrics");
        assert!(
            piped.status.success(),
            "{}",
            String::from_utf8_lossy(&piped.stderr)
        );
        let text = |o: &Output| {
            String::from_utf8_lossy(&o.stdout)
                .lines()
                .filter(|l| !l.starts_with("# Started on"))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(text(&piped), text(&from_file).replace(IS, "-"), "{verb}");
    }
}

#[test]
fn a_cram_on_standard_input_gives_the_metrics_of_the_bam() {
    const CRAM: &str = "tests/data/insert_size.cram";
    let body = |o: &Output| {
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .filter(|l| !l.starts_with("# "))
            .collect::<Vec<_>>()
            .join("\n")
    };
    for verb in ["insert-size", "quality-yield", "alignment-summary"] {
        let from_bam = run_ok(&strings(&[verb, IS, "-R", REF]));
        let piped = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
            .args([verb, "-", "-R", REF])
            .current_dir(root())
            .stdin(Stdio::from(
                fs::File::open(root().join(CRAM)).expect("cram"),
            ))
            .output()
            .expect("run bammetrics");
        assert_eq!(body(&piped), body(&from_bam), "{verb}");
        assert!(
            !String::from_utf8_lossy(&piped.stderr).contains("ignoring REFERENCE_SEQUENCE"),
            "{verb}: the reference decodes the CRAM"
        );
        let unreferenced = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
            .args([verb, "-"])
            .current_dir(root())
            .stdin(Stdio::from(
                fs::File::open(root().join(CRAM)).expect("cram"),
            ))
            .output()
            .expect("run bammetrics");
        assert_eq!(unreferenced.status.code(), Some(1), "{verb}");
        assert!(
            String::from_utf8_lossy(&unreferenced.stderr).contains("REFERENCE_SEQUENCE (R)"),
            "{verb}"
        );
    }
}

/// `I=/dev/stdin` redirected from a file: no byte is read ahead of the pass,
/// which on macOS would move the shared offset.
#[test]
fn dev_stdin_from_a_file_is_read_whole() {
    let file = |o: &Output| {
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .filter(|l| !l.starts_with("# "))
            .collect::<Vec<_>>()
            .join("\n")
    };
    let expected = file(&run_ok(&strings(&[
        "CollectQualityYieldMetrics",
        &format!("I={IS}"),
    ])));
    for input in [IS, "tests/data/insert_size.cram"] {
        let run = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
            .args([
                "CollectQualityYieldMetrics",
                "I=/dev/stdin",
                &format!("R={REF}"),
            ])
            .current_dir(root())
            .stdin(Stdio::from(
                fs::File::open(root().join(input)).expect("input"),
            ))
            .output()
            .expect("run bammetrics");
        assert_eq!(file(&run), expected, "{input}");
    }
}

/// A BAM on a named pipe: the input is not opened before the pass.
#[cfg(unix)]
#[test]
fn a_bam_on_a_named_pipe_is_read() {
    let dir = fresh_dir("fifo");
    let fifo = dir.join("in.bam");
    let made = Command::new("mkfifo").arg(&fifo).status().expect("mkfifo");
    assert!(made.success());
    let source = root().join(IS);
    let target = fifo.clone();
    let writer = std::thread::spawn(move || {
        let mut out = fs::OpenOptions::new().write(true).open(target)?;
        std::io::copy(&mut fs::File::open(source)?, &mut out)
    });
    let mut child = Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(["quality-yield", fifo.to_str().expect("utf-8")])
        .current_dir(root())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run bammetrics");
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(20);
    while child.try_wait().expect("wait").is_none() {
        if std::time::Instant::now() > deadline {
            child.kill().expect("kill");
            // Unblock the writer, then fail.
            let _ = fs::File::open(&fifo);
            panic!("bammetrics did not finish reading the pipe");
        }
        std::thread::sleep(std::time::Duration::from_millis(50));
    }
    let run = child.wait_with_output().expect("output");
    writer.join().expect("writer").expect("written");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(String::from_utf8_lossy(&run.stdout).contains("TOTAL_READS"));
}

#[test]
fn boolean_forms_agree_and_never_take_a_path() {
    let forms: [&[&str]; 5] = [
        &["--use-original-qualities", "false"],
        &["--use-original-qualities", "FALSE"],
        &["--no-use-original-qualities"],
        &["--use-original-qualities=false"],
        &["USE_ORIGINAL_QUALITIES=false"],
    ];
    let first = run_ok(&strings(&[&["quality-yield", IS][..], forms[0]].concat()));
    let header = |o: &Output| {
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .nth(1)
            .unwrap_or_default()
            .to_owned()
    };
    assert!(header(&first).contains("USE_ORIGINAL_QUALITIES=false"));
    for form in &forms[1..] {
        let run = run_ok(&strings(&[&["quality-yield", IS][..], form].concat()));
        assert_eq!(header(&run), header(&first), "{form:?}");
    }
    let run = run_ok(&strings(&[
        "quality-yield",
        "--include-secondary-alignments",
        IS,
    ]));
    assert!(header(&run).contains("INCLUDE_SECONDARY_ALIGNMENTS=true"));
}

#[test]
fn the_picard_face_prints_the_verb_help() {
    let run = run_ok(&strings(&["CollectInsertSizeMetrics", "--help"]));
    let text = String::from_utf8_lossy(&run.stdout);
    assert!(text.starts_with("bammetrics insert-size: CollectInsertSizeMetrics, "));
    assert!(text.contains("--minimum-pct NUM"));
    assert!(text.contains("[MINIMUM_PCT, M]"));
    let help = run_ok(&strings(&["help", "insert-size"]));
    assert_eq!(help.stdout, run.stdout);
    let completions = run_ok(&strings(&["completions", "bash"]));
    assert!(String::from_utf8_lossy(&completions.stdout).contains("--minimum-pct"));
}

/// `-R` decodes a CRAM for a tool that reads one; a tool whose input is a
/// metrics file or a BED only accepts it.
#[test]
fn the_reference_help_says_whether_a_cram_is_decoded() {
    let decodes = "Decodes a CRAM input";
    let ignored = "Accepted and ignored: no BAM or CRAM is read.";
    let help = |verb: &str| {
        String::from_utf8_lossy(&run_ok(&strings(&["help", verb])).stdout).into_owned()
    };
    let reads = help("quality-yield");
    assert!(reads.contains(decodes), "{reads}");
    for verb in ["compare-metrics", "bed-to-interval-list"] {
        let text = help(verb);
        assert!(text.contains(ignored) && !text.contains(decodes), "{text}");
    }
}

/// clap 0.12 read a value attached to a one-letter flag: `-Oout.txt`,
/// `-M0.1`, `-Iin.bam`, `-Rref.fa`, `-@2`. They write what the spaced
/// forms write.
#[test]
fn attached_short_values_read_as_the_spaced_forms() {
    let dir = fresh_dir("attached");
    let spaced = dir.join("spaced.txt");
    let joined = dir.join("joined.txt");
    run_ok(&strings(&[
        "alignment-summary",
        "-I",
        IS,
        "-R",
        REF,
        "-@",
        "2",
        "-O",
        spaced.to_str().expect("utf-8"),
    ]));
    run_ok(&[
        "alignment-summary".to_owned(),
        format!("-I{IS}"),
        format!("-R{REF}"),
        "-@2".to_owned(),
        format!("-O{}", joined.display()),
    ]);
    let body = |p: &Path| {
        fs::read_to_string(p)
            .expect("written")
            .lines()
            .filter(|l| !l.starts_with("# "))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(body(&joined), body(&spaced));
    let pct = run_ok(&strings(&["insert-size", IS, "-M0.5"]));
    assert!(String::from_utf8_lossy(&pct.stdout).contains("MINIMUM_PCT=0.5"));
}

/// An output that names an input is refused before anything is written.
#[test]
fn an_output_that_is_the_input_is_refused() {
    let dir = fresh_dir("overwrite");
    let bam = dir.join("in.bam");
    fs::copy(root().join(IS), &bam).expect("copy");
    let before = fs::read(&bam).expect("bam");
    let path = bam.to_str().expect("utf-8");
    let collect_prefix = dir.join("in.bam.quality_yield_metrics");
    fs::copy(root().join(IS), &collect_prefix).expect("copy");
    let collect_input = collect_prefix.to_str().expect("utf-8");
    for args in [
        strings(&["quality-yield", path, "-o", path]),
        strings(&["collect", collect_input, "-o", path, "-m", "quality-yield"]),
    ] {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(2), "{args:?}");
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("is an input"),
            "{args:?}"
        );
    }
    assert_eq!(fs::read(&bam).expect("bam"), before);
    assert_eq!(fs::read(&collect_prefix).expect("bam"), before);
}

/// `compare-metrics` refuses an `--output-table` or `-o` naming an input,
/// the two naming one file, and standard input given twice, all before
/// anything is written.
#[test]
fn compare_metrics_outputs_are_checked() {
    let dir = fresh_dir("compare-overwrite");
    let a = dir.join("a.txt");
    let b = dir.join("b.txt");
    fs::copy(root().join(QY_A), &a).expect("copy");
    fs::copy(root().join(QY_B), &b).expect("copy");
    let before = fs::read(&a).expect("a");
    let (pa, pb) = (a.to_str().expect("utf-8"), b.to_str().expect("utf-8"));
    let out = dir.join("out.txt");
    let po = out.to_str().expect("utf-8");
    let same = format!("{}/./out.txt", dir.display());
    let cases = [
        (
            strings(&["compare-metrics", pa, pb, "--output-table", pa]),
            "is an input",
        ),
        (
            strings(&["compare-metrics", pa, pb, "-o", pa]),
            "is an input",
        ),
        (
            strings(&["compare-metrics", pa, pb, "-o", po, "--output-table", &same]),
            "is the main output too",
        ),
        (
            strings(&["compare-metrics", "-", "-"]),
            "standard input 2 times",
        ),
    ];
    for (args, message) in cases {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(2), "{args:?}");
        assert!(
            String::from_utf8_lossy(&run.stderr).contains(message),
            "{args:?}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
    }
    assert_eq!(fs::read(&a).expect("a"), before);
    assert!(!out.exists());
    let printed = bammetrics(&strings(&["compare-metrics", pa, pb]));
    assert_eq!(printed.status.code(), Some(1));
    assert!(printed.stdout.ends_with(b")\n"));
}

/// The `-R` FASTA and its `.fai` are inputs too.
#[test]
fn an_output_that_is_the_reference_index_is_refused() {
    let dir = fresh_dir("overwrite-fai");
    let fasta = dir.join("ref.fa");
    let index = dir.join("ref.fa.fai");
    fs::copy(root().join(REF), &fasta).expect("copy");
    fs::copy(root().join(format!("{REF}.fai")), &index).expect("copy");
    let before = fs::read(&index).expect("fai");
    let reference = fasta.to_str().expect("utf-8");
    for target in [&fasta, &index] {
        let run = bammetrics(&strings(&[
            "quality-yield",
            IS,
            "-R",
            reference,
            "-o",
            target.to_str().expect("utf-8"),
        ]));
        assert_eq!(run.status.code(), Some(2), "{}", target.display());
        assert!(String::from_utf8_lossy(&run.stderr).contains("is an input"));
    }
    assert_eq!(fs::read(&index).expect("fai"), before);
}

/// Picard's plumbing booleans (`CREATE_INDEX`) are flags too: a BAM after
/// one stays the input, and `--no-x` is known.
#[test]
fn ignored_booleans_never_take_a_path() {
    for flag in ["--create-index", "--no-create-index", "--use-jdk-deflater"] {
        let run = run_ok(&strings(&["insert-size", flag, IS]));
        assert!(String::from_utf8_lossy(&run.stderr).contains("ignoring"));
    }
}

/// Completions offer the short, alias and `--no-x` spellings.
#[test]
fn completions_list_every_spelling() {
    let run = run_ok(&strings(&["completions", "zsh"]));
    let text = String::from_utf8_lossy(&run.stdout);
    for spelling in ["'*-M+", "--level", "--no-include-duplicates", "--input"] {
        assert!(text.contains(spelling), "{spelling}");
    }
}

/// The target intervals of `coverage-gaps`, `sex-check` and `hs-metrics`
/// are inputs: neither `-o` nor `--gaps-file` may name them.
#[test]
fn an_output_that_is_the_targets_file_is_refused() {
    let dir = fresh_dir("overwrite-targets");
    let targets = dir.join("targets.interval_list");
    fs::copy(root().join(IL), &targets).expect("copy");
    let before = fs::read(&targets).expect("targets");
    let path = targets.to_str().expect("utf-8");
    let out = dir.join("out.txt");
    let out = out.to_str().expect("utf-8");
    for args in [
        strings(&["coverage-gaps", IS, "--targets", path, "-o", path]),
        strings(&[
            "coverage-gaps",
            IS,
            "--targets",
            path,
            "--gaps-file",
            path,
            "-o",
            out,
        ]),
        strings(&["sex-check", IS, "--targets", path, "-o", path]),
        strings(&["hs-metrics", IS, "--panel", path, "-o", path]),
    ] {
        let run = bammetrics(&args);
        assert_eq!(run.status.code(), Some(2), "{args:?}");
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("is an input"),
            "{args:?}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
    }
    assert_eq!(fs::read(&targets).expect("targets"), before);
    assert!(!Path::new(out).exists());
}
