//! Every tool in the registry is run on the committed fixtures (and small
//! VCF and refFlat files written here), and every metrics column and
//! histogram label it writes must have a glossary row. A tool added to
//! `TOOLS` without an entry in `args` fails the test, so a new tool cannot
//! skip the check. A tool no committed fixture can drive goes in `EXEMPT`
//! with the reason (`crates/cli/tests/registration.rs` reads both).

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use bammetrics_core::glossary::{self, Entry};
use bammetrics_core::metric::MetricsOutput;
use bammetrics_core::registry::{self, TOOLS};

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data");

const CONTIG: &str = "##contig=<ID=chr1,length=100000>";

const CALLS: &str = "##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">
CONTIG
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t1010\t.\tA\tG\t50\tPASS\t.\tGT:GQ:AD\t0/1:30:5,5
chr1\t1050\t.\tA\tAT\t50\tPASS\t.\tGT:GQ:AD\t1/1:0:0,9
";

const DBSNP: &str = "##fileformat=VCFv4.2
CONTIG
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t1010\trs1\tA\tG\t.\tPASS\t.
";

/// A trio with a de novo call on chr1.
const TRIO: &str = "##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">
CONTIG
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdad\tkid\tmom
chr1\t1010\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/0:40:20:10,0:0,30,300\t0/1:40:20:5,5:40,0,300\t0/0:40:20:10,0:0,30,300
";

/// One transcript with two exons over the fixture reads at 1001 to 1300.
const REF_FLAT: &str = "g1\tt1\tchr1\t+\t900\t1500\t950\t1400\t2\t900,1150,\t1100,1500,\n";

/// Registered tools this test does not run: the tool, then why.
const EXEMPT: &[(&str, &str)] = &[
    (
        "SamToFastq",
        "writes FASTQ files: no metrics file, no row, no column",
    ),
    (
        "IlluminaBasecallsToFastq",
        "writes FASTQ files; optional METRICS_FILE reuses ExtractIlluminaBarcodes BarcodeMetric",
    ),
    (
        "IlluminaBasecallsToSam",
        "writes SAM, BAM or CRAM files; optional METRICS_FILE reuses ExtractIlluminaBarcodes BarcodeMetric",
    ),
    (
        "BpmToNormalizationManifestCsv",
        "writes an Illumina normalization manifest (.bpm.csv): no metrics file, no row, no column",
    ),
    (
        "CompareGtcFiles",
        "compares two GTC files on stderr and exits 0/1; summary table holds FIELD and DIFFERENCE only",
    ),
    (
        "CreateExtendedIlluminaManifest",
        "writes an extended manifest (.extended.csv), report and optional bad assays CSV: no metrics file",
    ),
    (
        "GtcToVcf",
        "writes a genotyping-array VCF/VCF.GZ/BCF and index: no metrics file, no row, no column",
    ),
    (
        "VcfToAdpc",
        "writes an Illumina adpc.bin intensity file, samples file and marker count: no metrics file",
    ),
    (
        "SamToFastqWithTags",
        "writes FASTQ files: no metrics file, no row, no column",
    ),
    (
        "NormalizeFasta",
        "writes a FASTA: no metrics file, no row, no column",
    ),
    (
        "FifoBuffer",
        "copies standard input to standard output: no fixture, no metrics file, no column",
    ),
    (
        "SortSam",
        "writes a BAM, SAM text or a CRAM: no metrics file, no row, no column",
    ),
    (
        "AddCommentsToBam",
        "writes a BAM with @CO lines added: no metrics file, no row, no column",
    ),
    (
        "ReplaceSamHeader",
        "writes a BAM, SAM text or a CRAM under a new header: no metrics file, no row, no column",
    ),
    (
        "AddOATag",
        "writes a BAM, SAM text or a CRAM with OA tags added: no metrics file, no row, no column",
    ),
    (
        "CleanSam",
        "writes a BAM, SAM text or a CRAM with clipped and MAPQ-fixed records: no metrics file, no row, no column",
    ),
    (
        "SetNmMdAndUqTags",
        "writes a BAM, SAM text or a CRAM with MD, NM and UQ set: no metrics file, no row, no column",
    ),
    (
        "SetNmAndUqTags",
        "the deprecated name of SetNmMdAndUqTags: no metrics file, no row, no column",
    ),
    (
        "AddOrReplaceReadGroups",
        "writes a BAM, SAM text or a CRAM with one read group set: no metrics file, no row, no column",
    ),
    (
        "RevertOriginalBaseQualitiesAndAddMateCigar",
        "writes a BAM, SAM text or a CRAM with OQ restored and mate tags set: no metrics file, no row, no column",
    ),
    (
        "MergeBamAlignment",
        "writes a BAM, SAM text or a CRAM of merged reads: no metrics file, no row, no column",
    ),
    (
        "RevertSam",
        "writes an unaligned BAM, SAM text or a CRAM, or one file per read group: no metrics file, no row, no column",
    ),
    (
        "SplitSamByLibrary",
        "writes a BAM or SAM text per library into a directory: no metrics file, no row, no column",
    ),
    (
        "SplitSamByNumberOfReads",
        "writes BAMs or SAM text of about one size into a directory: no metrics file, no row, no column",
    ),
    (
        "GatherBamFiles",
        "writes a BAM gathered from several: no metrics file, no row, no column",
    ),
    (
        "GatherVcfs",
        "writes a VCF gathered from several: no metrics file, no row, no column",
    ),
    (
        "SortVcf",
        "writes a sorted VCF: no metrics file, no row, no column",
    ),
    (
        "LiftoverVcf",
        "writes a lifted VCF and a reject VCF: no metrics file, no row, no column",
    ),
    (
        "MergeVcfs",
        "writes a VCF merged from several: no metrics file, no row, no column",
    ),
    (
        "CombineGenotypingArrayVcfs",
        "writes a VCF combined from several arrays VCFs: no metrics file, no row, no column",
    ),
    (
        "MergePedIntoVcf",
        "writes a VCF with zCall genotypes: no metrics file, no row, no column",
    ),
    (
        "LiftOverIntervalList",
        "writes interval lists: no metrics file, no column of the glossary",
    ),
    (
        "ExtractSequences",
        "writes a FASTA: no metrics file, no row, no column beyond the count of sequences",
    ),
    (
        "FastqToSam",
        "writes unaligned records from FASTQ files: no metrics file, no row, no column",
    ),
    (
        "BamToBfq",
        "writes binary fastq files: no metrics file, no row, no column",
    ),
    (
        "ConvertHaplotypeDatabaseToVcf",
        "writes a VCF: the haplotype map as Picard's VCF form, no metrics file, no row",
    ),
    (
        "LiftOverHaplotypeMap",
        "writes a haplotype map: the lifted map as text, no metrics file, no row",
    ),
    ("ExtractFingerprint", "writes a VCF: no metrics file"),
    ("IdentifyContaminant", "writes a VCF: no metrics file"),
    (
        "SortGff",
        "writes a sorted GFF3: no metrics file; its one row (features) is no metrics class",
    ),
    (
        "MergeSamFiles",
        "writes a BAM merged from several: no metrics file, no row, no column",
    ),
    (
        "ReorderSam",
        "writes a BAM under another sequence dictionary: no metrics file, no row, no column",
    ),
    (
        "FixMateInformation",
        "writes a BAM, SAM text or a CRAM with mate fields set: no metrics file, no row, no column",
    ),
    (
        "FilterSamReads",
        "writes a BAM, SAM text or a CRAM of the records a filter keeps: no metrics file, no row, no column",
    ),
    (
        "PositionBasedDownsampleSam",
        "writes a BAM of the records kept: no metrics file, no row, no column",
    ),
    (
        "SamFormatConverter",
        "writes SAM text, a BAM or a CRAM of the input's records: no metrics file, no row, no column",
    ),
];

/// A directory of its own for this test's files.
fn work_dir() -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-glossary-{}", std::process::id()));
    fs::create_dir_all(&dir).expect("work dir");
    dir
}

fn write(dir: &Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    fs::write(&path, text.replace("CONTIG", CONTIG)).expect("write input");
    path.display().to_string()
}

/// The argument list each registered tool runs with, by tool name.
fn args(dir: &Path) -> BTreeMap<&'static str, Vec<String>> {
    let bam = format!("I={DATA}/insert_size.bam");
    let reference = format!("R={DATA}/ref_100k.fa");
    let targets = format!("{DATA}/targets.interval_list");
    let out = |name: &str| format!("O={}", dir.join(name).display());
    let calls = write(dir, "calls.vcf", CALLS);
    let dbsnp = write(dir, "dbsnp.vcf", DBSNP);
    let ref_flat = write(dir, "refflat.txt", REF_FLAT);
    let shard = dir.join("shard");
    let mut args: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    for (tool, extra) in [
        ("CollectInsertSizeMetrics", vec![]),
        ("CollectAlignmentSummaryMetrics", vec![reference.clone()]),
        ("CollectQualityYieldMetrics", vec![]),
        ("QualityScoreDistribution", vec![]),
        ("MeanQualityByCycle", vec![]),
        ("CollectBaseDistributionByCycle", vec![]),
        (
            "CollectGcBiasMetrics",
            vec![
                reference.clone(),
                format!("S={}", dir.join("gc_summary").display()),
                format!("CHART={}", dir.join("gc.pdf").display()),
            ],
        ),
        (
            "CollectMultipleMetrics",
            vec![
                reference.clone(),
                "PROGRAM=CollectAlignmentSummaryMetrics".to_owned(),
                "PROGRAM=CollectInsertSizeMetrics".to_owned(),
                "PROGRAM=QualityScoreDistribution".to_owned(),
                "PROGRAM=MeanQualityByCycle".to_owned(),
                "PROGRAM=CollectBaseDistributionByCycle".to_owned(),
                "PROGRAM=CollectGcBiasMetrics".to_owned(),
                "PROGRAM=CollectQualityYieldMetrics".to_owned(),
            ],
        ),
        ("EstimateLibraryComplexity", vec![]),
        ("CollectJumpingLibraryMetrics", vec![]),
        (
            "CollectWgsMetrics",
            vec![reference.clone(), "SAMPLE_SIZE=10".to_owned()],
        ),
        (
            "CollectRawWgsMetrics",
            vec![reference.clone(), "SAMPLE_SIZE=10".to_owned()],
        ),
        (
            "CollectWgsMetricsWithNonZeroCoverage",
            vec![reference.clone(), "SAMPLE_SIZE=10".to_owned()],
        ),
        (
            "CollectHsMetrics",
            vec![
                reference.clone(),
                format!("BI={targets}"),
                format!("TI={targets}"),
                "SAMPLE_SIZE=10".to_owned(),
                format!(
                    "THEORETICAL_SENSITIVITY_OUTPUT={}",
                    dir.join("sensitivity").display()
                ),
            ],
        ),
        (
            "CollectTargetedPcrMetrics",
            vec![
                reference.clone(),
                format!("AI={targets}"),
                format!("TI={targets}"),
                "SAMPLE_SIZE=10".to_owned(),
            ],
        ),
        (
            "CollectRnaSeqMetrics",
            vec![
                format!("REF_FLAT={ref_flat}"),
                "STRAND_SPECIFICITY=NONE".to_owned(),
            ],
        ),
        (
            "CollectCoverageGaps",
            vec![
                format!("TI={targets}"),
                format!("GAPS_FILE={}", dir.join("gaps.bed").display()),
            ],
        ),
        (
            "CollectSexCheckMetrics",
            vec!["EXPECTED_SEX=female".to_owned()],
        ),
        (
            "CollectExonCoverageMetrics",
            vec![
                format!("ANNOTATION={DATA}/exons.gtf"),
                format!("SUMMARY_OUTPUT={}", dir.join("genes.txt").display()),
            ],
        ),
    ] {
        let mut list = vec![bam.clone(), out(tool)];
        list.extend(extra);
        args.insert(tool, list);
    }
    args.insert(
        "CollectDuplicateMetrics",
        vec![
            bam.clone(),
            format!("M={}", dir.join("duplicates").display()),
        ],
    );
    args.insert(
        "AccumulateQualityYieldMetrics",
        vec![
            format!("I={DATA}/quality_yield_a.txt"),
            format!("I={DATA}/quality_yield_b.txt"),
            out("accumulated"),
        ],
    );
    args.insert(
        "BedToIntervalList",
        vec![
            format!("I={DATA}/targets.bed"),
            format!("SD={DATA}/chr1.dict"),
            out("targets"),
        ],
    );
    args.insert(
        "CollectVariantCallingMetrics",
        vec![
            format!("I={calls}"),
            format!("DBSNP={dbsnp}"),
            format!("O={}", shard.display()),
        ],
    );
    args.insert(
        "AccumulateVariantCallingMetrics",
        vec![format!("I={}", shard.display()), out("calling")],
    );
    args.insert(
        "CompareMetrics",
        vec![
            format!("I={DATA}/quality_yield_a.txt"),
            format!("I={DATA}/quality_yield_a.txt"),
            out("compared"),
        ],
    );
    args.insert(
        "CreateSequenceDictionary",
        vec![reference.clone(), out("ref.dict")],
    );
    let artifact = dir.join("artifact");
    args.insert(
        "CollectSequencingArtifactMetrics",
        vec![
            format!("I={DATA}/artifact.bam"),
            reference.clone(),
            format!("O={}", artifact.display()),
        ],
    );
    args.insert(
        "ConvertSequencingArtifactToOxoG",
        vec![format!("I={}", artifact.display())],
    );
    // No OUTPUT option; the text goes to standard output.
    args.insert("BamIndexStats", vec![bam.clone()]);
    args.insert("ViewSam", vec![bam.clone(), "HEADER_ONLY=true".to_owned()]);
    // The tool writes the index itself and returns rows without a class.
    args.insert("BuildBamIndex", vec![bam.clone(), out("fixture.bai")]);
    // The tool writes the checksum itself and returns one row without a class.
    args.insert(
        "CalculateReadGroupChecksum",
        vec![bam.clone(), out("fixture.read_group_md5")],
    );
    args.insert(
        "CheckDuplicateMarking",
        vec![bam.clone(), out("bad_querynames.txt")],
    );
    // The two interval converters write their file themselves and return
    // rows without a class.
    args.insert(
        "IntervalListToBed",
        vec![
            format!("I={DATA}/targets.interval_list"),
            out("targets.bed"),
        ],
    );
    args.insert(
        "VcfToIntervalList",
        vec![format!("I={calls}"), out("calls.interval_list")],
    );
    // The three VCF writers of wave W16 write their files themselves and
    // return rows without a class.
    args.insert(
        "SplitVcfs",
        vec![
            format!("I={calls}"),
            format!("SNP_OUTPUT={}", dir.join("snps.vcf.gz").display()),
            format!("INDEL_OUTPUT={}", dir.join("indels.vcf.gz").display()),
        ],
    );
    args.insert(
        "MakeSitesOnlyVcf",
        vec![format!("I={calls}"), out("sites.vcf.gz")],
    );
    args.insert(
        "RenameSampleInVcf",
        vec![
            format!("I={calls}"),
            "NEW_SAMPLE_NAME=RENAMED".to_owned(),
            out("renamed.vcf.gz"),
        ],
    );
    args.insert(
        "UpdateVcfSequenceDictionary",
        vec![
            format!("I={calls}"),
            out("updated.vcf.gz"),
            format!("SD={DATA}/chr1.dict"),
        ],
    );
    args.insert(
        "FilterVcf",
        vec![format!("I={calls}"), out("filtered.vcf.gz")],
    );
    args.insert(
        "FixVcfHeader",
        vec![format!("I={calls}"), out("fixed.vcf.gz")],
    );
    args.insert(
        "VcfFormatConverter",
        vec![
            format!("I={calls}"),
            "REQUIRE_INDEX=false".to_owned(),
            out("converted.bcf"),
        ],
    );
    args.insert(
        "MakeVcfSampleNameMap",
        vec![format!("I={calls}"), out("cohort.sample_map")],
    );
    args.insert(
        "FindMendelianViolations",
        vec![
            format!("I={}", write(dir, "trio.vcf", TRIO)),
            format!("TRIOS={}", write(dir, "trio.ped", "F1 kid dad mom 1 2\n")),
            out("mendelian"),
        ],
    );
    args.insert(
        "GenotypeConcordance",
        vec![
            format!("TRUTH_VCF={calls}"),
            format!("CALL_VCF={calls}"),
            out("concordance"),
        ],
    );
    args.insert(
        "MarkDuplicates",
        vec![
            format!("I={DATA}/markdup.bam"),
            out("marked.bam"),
            format!("M={}", dir.join("markdup_metrics").display()),
        ],
    );
    // The fixture BAMs above have no chrM, which CollectMtCopyNumberMetrics refuses.
    args.insert(
        "CollectMtCopyNumberMetrics",
        vec![
            format!("I={DATA}/mt_copy_number.bam"),
            out("mt_copy_number"),
            "LEVEL=READ_GROUP".to_owned(),
        ],
    );
    // The adapter fixture holds both read ends and two read groups.
    args.insert(
        "CollectAdapterContentMetrics",
        vec![
            format!("I={DATA}/adapter_content.bam"),
            out("adapter_content"),
            "LEVEL=READ_GROUP".to_owned(),
        ],
    );
    // Illumina read names give lanes and tiles.
    args.insert(
        "CollectDuplicateByTileMetrics",
        vec![format!("I={DATA}/markdup.bam"), out("duplicate_by_tile")],
    );
    // The telomere fixture has read groups and reads in the GC bin, so every
    // column and histogram label has a value.
    args.insert(
        "CollectTelomereMetrics",
        vec![
            format!("I={DATA}/telomere.bam"),
            out("telomere"),
            "LEVEL=READ_GROUP".to_owned(),
        ],
    );
    // The planted index fixture fills every group row and the calls.
    args.insert(
        "CollectIndexDepthMetrics",
        vec![format!("I={DATA}/index_depth.bam"), out("index_depth")],
    );
    // The SNVQ fixture carries qa, qc, qg and qt; the histogram adds its labels.
    args.insert(
        "CollectQualityYieldMetricsSNVQ",
        vec![
            format!("I={DATA}/snvq.bam"),
            out("snvq"),
            "INCLUDE_BQ_HISTOGRAM=true".to_owned(),
        ],
    );
    // The flow fixture: two flow read groups, every record kind; the
    // histogram adds its labels.
    args.insert(
        "CollectQualityYieldMetricsFlow",
        vec![
            format!("I={DATA}/flow/flow.bam"),
            out("quality_yield_flow"),
            "INCLUDE_BQ_HISTOGRAM=true".to_owned(),
        ],
    );
    // The UMI fixture carries RX, BQ and MC on its pairs.
    args.insert(
        "CollectUmiPrevalenceMetrics",
        vec![
            format!("I={DATA}/umi_prevalence.bam"),
            out("umi_prevalence"),
        ],
    );
    // The bisulfite fixture fills both files at the read group level.
    args.insert(
        "CollectRrbsMetrics",
        vec![
            format!("I={DATA}/rrbs.bam"),
            reference.clone(),
            format!("M={}", dir.join("rrbs").display()),
            "LEVEL=READ_GROUP".to_owned(),
        ],
    );
    // The fixture BAM has no @RG line, which CollectOxoGMetrics refuses.
    args.insert(
        "CollectOxoGMetrics",
        vec![format!("I={DATA}/oxog.bam"), reference.clone(), out("oxog")],
    );
    // Wave W11: the picard.arrays fixtures of tests/data/make_arrays_fixtures.py.
    args.insert(
        "CreateBafRegressMetricsFile",
        vec![format!("I={DATA}/arrays/bafregress.txt"), out("baf")],
    );
    args.insert(
        "CollectFastqMetrics",
        vec![
            format!("FASTQ={DATA}/fastq/w41/r1.fastq"),
            format!("FASTQ2={DATA}/fastq/w41/r2.fastq"),
            format!(
                "OVERREPRESENTED_OUTPUT={}",
                dir.join("overrep.txt").display()
            ),
            format!("TILE_QUALITY_OUTPUT={}", dir.join("tiles.txt").display()),
            out("fastq_metrics"),
        ],
    );
    args.insert(
        "CollectVariantQcMetrics",
        vec![format!("I={DATA}/vcf/w42/truth.vcf"), out("variant_qc")],
    );
    args.insert(
        "CollectStratifiedConcordanceMetrics",
        vec![
            format!("TV={DATA}/vcf/w42/truth.vcf"),
            format!("CV={DATA}/vcf/w42/calls.vcf"),
            format!("R={DATA}/vcf/w42/ref.fa"),
            format!("L={DATA}/vcf/w42/confident.bed"),
            out("strat_conc"),
        ],
    );
    args.insert(
        "CreateVerifyIDIntensityContaminationMetricsFile",
        vec![format!("I={DATA}/arrays/verifyidintensity.txt"), out("vid")],
    );
    args.insert(
        "CollectArraysVariantCallingMetrics",
        vec![
            format!("I={DATA}/arrays/arrays.vcf.gz"),
            format!("DBSNP={DATA}/arrays/dbsnp.vcf"),
            out("arrays"),
        ],
    );
    // An interval list and no metrics file: the rows have no class.
    args.insert(
        "IntervalListTools",
        vec![
            format!("I={DATA}/targets.interval_list"),
            "PADDING=50".to_owned(),
            out("padded.interval_list"),
        ],
    );
    // Wave W34: a directory of bait files and no metrics file: the one row
    // of statistics has no class.
    args.insert(
        "BaitDesigner",
        vec![
            format!("T={DATA}/bait_designer/targets.interval_list"),
            format!("R={DATA}/bait_designer/ref.fa"),
            "DESIGN_NAME=d".to_owned(),
            "POOL_SIZE=0".to_owned(),
            out("bait_designer"),
        ],
    );
    // Wave W12: tests/data/n_runs.fa of tests/concordance/n_run_refs.py. Both
    // write a file that is no metrics file and return rows without a class.
    args.insert(
        "ScatterIntervalsByNs",
        vec![format!("R={DATA}/n_runs.fa"), out("n_runs.interval_list")],
    );
    args.insert(
        "NonNFastaSize",
        vec![format!("I={DATA}/n_runs.fa"), out("n_runs.non_n")],
    );
    // Wave W13: the QualityYieldMetrics of the records kept.
    args.insert(
        "DownsampleSam",
        vec![
            format!("I={DATA}/markdup.bam"),
            out("downsampled.bam"),
            "P=0.5".to_owned(),
            format!("M={}", dir.join("downsample_metrics").display()),
        ],
    );
    args.insert(
        "MarkDuplicatesWithMateCigar",
        vec![
            format!("I={DATA}/markdup.bam"),
            out("mate_cigar.bam"),
            format!("M={}", dir.join("mate_cigar_metrics").display()),
        ],
    );
    args.insert(
        "SimpleMarkDuplicatesWithMateCigar",
        vec![
            format!("I={DATA}/markdup.bam"),
            out("simple_mate_cigar.bam"),
            format!("M={}", dir.join("simple_mate_cigar_metrics").display()),
        ],
    );
    args.insert(
        "UmiAwareMarkDuplicatesWithMateCigar",
        vec![
            format!("I={DATA}/umi_aware.bam"),
            out("umi_aware.bam"),
            format!("M={}", dir.join("umi_aware_metrics").display()),
            format!(
                "UMI_METRICS={}",
                dir.join("umi_aware_umi_metrics").display()
            ),
        ],
    );
    args.insert(
        "CollectIndependentReplicateMetrics",
        vec![
            format!("I={DATA}/replicates/sets.bam"),
            format!("V={DATA}/replicates/sets.vcf"),
            out("independent_replicate_metrics"),
            format!("MO={}", dir.join("independent_replicate_matrix").display()),
        ],
    );
    args.insert(
        "CheckFingerprint",
        vec![
            format!("I={DATA}/fingerprint/p0.bam"),
            format!("G={DATA}/fingerprint/people.vcf"),
            format!("H={DATA}/fingerprint/map.haplotype_map.txt"),
            out("check_fingerprint"),
        ],
    );
    args.insert(
        "CrosscheckFingerprints",
        vec![
            format!("I={DATA}/fingerprint/p0.bam"),
            format!("I={DATA}/fingerprint/p1.bam"),
            format!("H={DATA}/fingerprint/map.haplotype_map.txt"),
            out("crosscheck_fingerprints"),
        ],
    );
    args.insert(
        "CalculateFingerprintMetrics",
        vec![
            format!("I={DATA}/fingerprint/mix_3rg.bam"),
            format!("I={DATA}/fingerprint/people.vcf"),
            format!("H={DATA}/fingerprint/map.haplotype_map.txt"),
            out("calculate_fingerprint_metrics"),
        ],
    );
    args.insert(
        "CrosscheckReadGroupFingerprints",
        vec![
            format!("I={DATA}/fingerprint/rg_twin.bam"),
            format!("I={DATA}/fingerprint/p1.bam"),
            format!("H={DATA}/fingerprint/map.haplotype_map.txt"),
            out("crosscheck_read_group_fingerprints"),
        ],
    );
    args.insert(
        "ClusterCrosscheckMetrics",
        vec![
            format!("I={DATA}/fingerprint/cluster_ties.txt"),
            out("cluster_crosscheck_metrics"),
        ],
    );
    args.insert(
        "MarkIlluminaAdapters",
        vec![
            format!("I={DATA}/illumina_adapters/ubam.bam"),
            format!("M={}", dir.join("adapter_metrics").display()),
        ],
    );
    // Wave W15: the SamComparisonMetric row and the COMPARE_MQ histogram.
    args.insert(
        "CompareSAMs",
        vec![
            format!("I={DATA}/markdup.bam"),
            format!("I={DATA}/markdup.bam"),
            "COMPARE_MQ=true".to_owned(),
            out("compared_sams"),
        ],
    );
    // No OUTPUT option; the name goes to standard error.
    args.insert("CheckTerminatorBlock", vec![bam.clone()]);
    // Wave W35: two metrics files under a prefix in OUTPUT_DIRECTORY.
    args.insert(
        "CollectIlluminaLaneMetrics",
        vec![
            format!("RUN_DIRECTORY={DATA}/illumina/tileRuns/H7BATADXX"),
            format!("OUTPUT_DIRECTORY={}", dir.display()),
            "O=illumina".to_owned(),
            "RS=76T8B76T".to_owned(),
        ],
    );
    // No file and no class: one row per lane checked.
    args.insert(
        "CheckIlluminaDirectory",
        vec![
            format!("B={DATA}/illumina/25T8B25T/Data/Intensities/BaseCalls"),
            "RS=25T8B25T".to_owned(),
            "L=1".to_owned(),
        ],
    );
    // Two metrics files under a basename; P=1 writes the detailed rows.
    args.insert(
        "CollectHiSeqXPfFailMetrics",
        vec![
            format!("B={DATA}/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls"),
            format!("O={}", dir.join("hiseqx").display()),
            "L=1".to_owned(),
            "P=1".to_owned(),
        ],
    );
    // Wave W36: the tile files go to the temporary directory, never into
    // tests/data (OUTPUT_DIR defaults to BASECALLS_DIR).
    args.insert(
        "ExtractIlluminaBarcodes",
        vec![
            format!("B={DATA}/illumina/25T8B25T/Data/Intensities/BaseCalls"),
            "RS=25T8B25T".to_owned(),
            "L=1".to_owned(),
            format!(
                "BARCODE_FILE={DATA}/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1"
            ),
            format!("OUTPUT_DIR={}", dir.display()),
            format!("M={}", dir.join("barcode_metrics").display()),
        ],
    );
    // The barcode list is INPUT; the file goes to the test directory, not to
    // BASECALLS_DIR/LANE1_basecalling_metrics.
    args.insert(
        "CollectIlluminaBasecallingMetrics",
        vec![
            format!("B={DATA}/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls"),
            "RS=25T8B25T".to_owned(),
            "L=1".to_owned(),
            format!(
                "INPUT={DATA}/illumina/CollectIlluminaBasecallingMetrics/25T8B25T/Data/Intensities/BaseCalls/barcodeData.1"
            ),
            out("basecalling"),
        ],
    );
    // The report is the main file's text; its rows are the SUMMARY counts.
    args.insert("ValidateSamFile", vec![bam.clone()]);
    // Wave W33: the 26 default files, all three classes. The W31 copy of the
    // reference has the .dict the tool needs; tests/data/ref_100k.fa has none.
    args.insert(
        "CollectSamErrorMetrics",
        vec![
            format!("I={DATA}/oxog.bam"),
            format!("R={DATA}/validate_sam/w31/ref_100k.fa"),
            out("sam_error"),
        ],
    );
    args.insert(
        "CollectIdentityMetrics",
        vec![
            format!("I={DATA}/identity/w43/sample_a.bam"),
            format!("SITES={DATA}/identity/w43/sites.tsv"),
            out("identity"),
        ],
    );
    args.insert(
        "CollectContaminationMetrics",
        vec![
            format!("I={DATA}/identity/w43/sample_a.bam"),
            format!("SITES={DATA}/identity/w43/sites.tsv"),
            out("contamination"),
        ],
    );
    args.insert(
        "CollectRelatednessMetrics",
        vec![
            format!("I={DATA}/relatedness/w44/sample_a.sketch"),
            format!("I={DATA}/relatedness/w44/sample_b.sketch"),
            out("relatedness"),
        ],
    );
    args.insert(
        "CollectFragmentMetrics",
        vec![
            format!("I={DATA}/insert_size.bam"),
            format!("END_MOTIF_OUTPUT={}", dir.join("end_motifs.txt").display()),
            out("fragment"),
        ],
    );
    args
}

/// Every file a run wrote.
fn files(output: &bammetrics_core::metric::ToolOutput) -> Vec<&MetricsOutput> {
    output
        .main
        .iter()
        .chain(output.extra.iter().map(|(_, file)| file))
        .collect()
}

/// The runs in an order that writes the shard before it is accumulated.
fn order(names: &BTreeMap<&'static str, Vec<String>>) -> Vec<&'static str> {
    let mut order: Vec<&str> = names.keys().copied().collect();
    order.sort_by_key(|name| *name == "AccumulateVariantCallingMetrics");
    order
}

#[test]
fn every_column_every_tool_writes_has_a_definition() {
    let dir = work_dir();
    let args = args(&dir);
    let registered: BTreeSet<&str> = TOOLS.iter().map(|t| t.name).collect();
    let exempt = EXEMPT.iter().map(|(tool, _)| *tool);
    let covered: BTreeSet<&str> = args.keys().copied().chain(exempt).collect();
    assert_eq!(
        registered, covered,
        "every registered tool needs an argument list in this test, or a line in EXEMPT"
    );
    for (tool, reason) in EXEMPT {
        assert!(!args.contains_key(tool), "{tool} is run and exempt");
        assert!(reason.len() >= 20, "EXEMPT: {tool}: say why");
    }

    let mut missing = BTreeSet::new();
    let mut written: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    let mut classes = 0;
    for name in order(&args) {
        let tool = registry::find(name).expect("registered");
        let (inv, output) = tool
            .execute(&args[name])
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        registry::write_files(&inv, &output).expect("write files");
        for file in files(&output) {
            if !file.class.is_empty() {
                classes += 1;
                for column in file.columns {
                    written.entry(file.class).or_default().insert(column);
                    if glossary::lookup(file.class, column).is_none() {
                        missing.insert(format!("{}\t{column}", file.class));
                    }
                }
            }
            if let Some(hist) = &file.histogram {
                let labels = std::iter::once(hist.key_label.to_owned())
                    .chain(hist.series.iter().map(|s| s.label.clone()));
                for label in labels {
                    if glossary::histogram_lookup(name, hist.key_label, &label).is_none() {
                        missing.insert(format!("{name} histogram\t{label}"));
                    }
                }
            }
        }
    }
    assert!(classes >= 21, "only {classes} metrics files written");
    assert!(
        missing.is_empty(),
        "no glossary row for:\n{}",
        missing.into_iter().collect::<Vec<_>>().join("\n")
    );

    let stale: Vec<Entry> = glossary::entries()
        .filter(|e| {
            written.get(e.class).is_some_and(|c| {
                !c.contains(e.column) && !c.iter().any(|w| glossary::column_matches(e.column, w))
            })
        })
        .collect();
    assert!(
        stale.is_empty(),
        "rows for columns no tool writes: {stale:?}"
    );
    let _ = fs::remove_dir_all(&dir);
}
