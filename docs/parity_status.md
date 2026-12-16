# Picard parity status at 0.56.0

This page is the state of the Picard port at 0.56.0 for a maintainer. It is a snapshot of branch w39/array-vcf-adpc. Recount with the commands in section 6 before quoting a number.

## 1. Summary

- Registry rows: 129 (`TOOLS` in `crates/core/src/registry.rs`).
- Picard tools ported: 121 of 121. The other 8 rows are not Picard programs (section 2.2).
- Picard tools remaining: 0. GtcToVcf (best effort, tier D) and VcfToAdpc (tier A, byte-equal on all five Picard `TestAdpc*` binary fixtures) shipped in W39 (0.56.0) as tools 128 and 129. BpmToNormalizationManifestCsv, CompareGtcFiles, and CreateExtendedIlluminaManifest shipped in W38 (0.55.0) as tools 125 to 127 over the array binary and manifest readers (best effort, tier D; 11/11 concordance tests passing byte-for-byte against Picard 3.5.0). IlluminaBasecallsToFastq and IlluminaBasecallsToSam shipped in W37 (0.54.0) as tools 123 and 124 over the basecalls converter (tier A, 37/37 concordance tests passing byte-for-byte against Picard 3.5.0). ExtractIlluminaBarcodes and CollectIlluminaBasecallingMetrics shipped in W36 (0.53.0) as tools 121 and 122 over the barcode matcher: tier A on the fetched Picard 3.5.0 run folders and the nf-core NovaSeq and MiSeq runs and on synthetic folders (152 Picard runs, every tile file inflated and whole, every metrics file after the header lines); no tier D or best-effort label. CheckIlluminaDirectory, CollectIlluminaLaneMetrics and CollectHiSeqXPfFailMetrics shipped in W35 (0.52.0) as tools 118 to 120 over the Illumina run-folder readers: tier A on the fetched Picard 3.5.0 and nf-core run folders (CBCL included) and on synthetic folders (109 Picard runs, every file whole); best effort only for multi-tile (NextSeq) layouts, which are refused, and for `PROB_EXPLICIT_READS` strictly between 0 and 1. ValidateSamFile shipped in W29 to W31 (library and core example in 0.46.0 and 0.47.0, registry tool 114 in 0.48.0). CollectSamErrorMetrics shipped in W32 and W33: part 1 (0.49.0) as a library and a core example with 5 stratifiers, part 2 (0.50.0) with all 32 stratifiers, `FILE_EXTENSION` and the 26 defaults, registered as tool 115. BaitDesigner and CollectQualityYieldMetricsFlow shipped in W34 (0.51.0) as tools 116 and 117: BaitDesigner is tier A (35 Picard runs, 210 files equal whole), Flow is best effort (tier D: equal to Picard 3.5.0 on hand-built flow BAMs, no real Ultima run compared).
- Waves left to 1.0.0: 1 (W40 parity gate). W21 shipped early as 0.31.0.
- Waves beyond Picard: 7 (W41 to W47, 1.1.0 to 1.7.0).
- Registry after W40: 129 rows, 121 of them Picard.
- Release state: 0.53.0 (wave W36, 122 tools, ExtractIlluminaBarcodes is tool 121 and CollectIlluminaBasecallingMetrics tool 122, decisions D692 to D742) is on branch w36/barcode-matcher, stacked on 0.52.0 (wave W35, 120 tools, CollectIlluminaLaneMetrics is tool 118, CheckIlluminaDirectory tool 119 and CollectHiSeqXPfFailMetrics tool 120, decisions D654 to D691, branch w35/bcl-run-folder, pull request #97), stacked on 0.51.0 (wave W34, 117 tools, BaitDesigner is tool 116 and CollectQualityYieldMetricsFlow tool 117, decisions D615 to D653, branch w34/bait-designer-flow), based on 0.50.0 (wave W33, 115 tools, CollectSamErrorMetrics is tool 115, decisions D594 to D614, branch w33/sam-error-metrics-2, pull request #95), based on 0.49.0 (wave W32, 114 tools, no registry tool, decisions D566 to D593, branch w32/sam-error-metrics-1, pull request #94), based on 0.48.0 (wave W31, 114 tools, ValidateSamFile is tool 114, decisions D549 to D565, branch w31/validate-sam-3, pull request #93), based on 0.47.0 (wave W30, 113 tools, no registry tool, decisions D532 to D548, branch w30/validate-sam-2, pull request #92), based on 0.46.0 (wave W29, decisions D513 to D531, branch w29/validate-sam-1, based on 0.45.0 (wave W28, 113 tools, decisions D488 to D512, branch w28/seeded-fingerprint, no pull request). No pull request is open for 0.46.0; #92 holds 0.47.0 and 0.48.0 follows it. No PyPI or bioconda release exists.
- Chain coverage: 69 of 129 tools are steps on a BAM stream. 60 are refused there with a reason (`crates/cli/tests/chain_positions.rs`, `assert_eq!((CASES.len(), REFUSED.len()), (69, 60))`). `GtcToVcf` and `VcfToAdpc` read array files and no BAM, and are refused (D756). `BpmToNormalizationManifestCsv`, `CompareGtcFiles`, and `CreateExtendedIlluminaManifest` read array files and no BAM, and are refused (D749). `IlluminaBasecallsToFastq` and `IlluminaBasecallsToSam` read an Illumina run folder and no BAM, and are refused (D747). `ExtractIlluminaBarcodes` and `CollectIlluminaBasecallingMetrics` read an Illumina run folder and no BAM, and are refused (D712). `CollectIlluminaLaneMetrics`, `CheckIlluminaDirectory` and `CollectHiSeqXPfFailMetrics` read an Illumina run folder and no BAM, and are refused (D672). `CollectQualityYieldMetricsFlow` is a tap (28 taps); `BaitDesigner` reads an interval list and a FASTA, no BAM, and is refused (D625, D631). `CollectSamErrorMetrics` is a materialized step: it walks loci from a file of the stream, takes the chain's `-R` and plans one file per directive (D604). `ValidateSamFile` is refused: it checks a whole file, and `write` makes the BAM to validate (D562). `ExtractFingerprint`, `IdentifyContaminant` and `CalculateFingerprintMetrics` are taps on a BAM stream; the first two need the chain's `-R` and write a VCF with its index, `CalculateFingerprintMetrics` refuses a further `INPUT`, and all three are refused on a VCF stream (D488, D509). `CrosscheckFingerprints` and `CrosscheckReadGroupFingerprints` are taps on a BAM stream that is their one `INPUT`, with the exit code carried; a further input, a second side, a sample or index map file and `REQUIRE_INDEX_FILES` are refused before the first read, and both are refused on a VCF stream (D461). `ClusterCrosscheckMetrics` reads a metrics file and is refused. `CheckFingerprint` is a tap whose exit code is the chain's (D438, D441, D442), refused on a VCF stream; `ConvertHaplotypeDatabaseToVcf` and `LiftOverHaplotypeMap` read a haplotype map and are refused. `UmiAwareMarkDuplicatesWithMateCigar` is a barrier with stream `marked` (D403) and `CollectIndependentReplicateMetrics` a tap that needs no index and a coordinate-sorted stream (D409, D410). `MarkDuplicatesWithMateCigar` is a streaming transform and `SimpleMarkDuplicatesWithMateCigar` a barrier, both with stream `marked` (D387, D388). `MarkIlluminaAdapters` is a transform with stream `adapters` (D379); `MergeBamAlignment` is refused (D380). A source named `.fastq` starts with `fastq-to-sam` (D361). On a VCF stream 4 W17 tools and `SortVcf`, `MergePedIntoVcf` and `LiftoverVcf` are transforms and `FindMendelianViolations` is a tap; `GatherVcfs`, `MergeVcfs`, `CombineGenotypingArrayVcfs`, the four other W19 tools and `VcfFormatConverter` are refused on both kinds. A BCF 2.1 is a VCF source.

## 2. Shipped

### 2.1 Registry tools

Chain role is the role on a BAM stream. T is transform, tap is tap, M is materialized (runs on a file of the stream), S is split sink, R is refused. Oracle is whether Picard 3.5.0 produces the expected output.

| Picard name | Verb | Version | Chain role | Picard oracle |
|---|---|---|---|---|
| CollectInsertSizeMetrics | insert-size | 0.1.0 | tap | yes |
| CollectAlignmentSummaryMetrics | alignment-summary | 0.2.0 | tap | yes |
| CollectQualityYieldMetrics | quality-yield | 0.2.0 | tap | yes |
| CollectHsMetrics | hs-metrics | 0.2.0 | tap | yes |
| QualityScoreDistribution | quality-score-distribution | 0.6.0 | tap | yes |
| MeanQualityByCycle | mean-quality-by-cycle | 0.6.0 | tap | yes |
| CollectBaseDistributionByCycle | base-distribution-by-cycle | 0.6.0 | tap | yes |
| CollectDuplicateMetrics | duplicate-metrics | 0.6.0 | tap | yes |
| AccumulateQualityYieldMetrics | accumulate-quality-yield | 0.6.0 | R (no BAM) | yes |
| CollectGcBiasMetrics | gc-bias | 0.6.0 | tap | yes |
| CollectMultipleMetrics | multiple-metrics | 0.6.0 | M | yes |
| EstimateLibraryComplexity | library-complexity | 0.6.0 | M | yes |
| CollectWgsMetrics | wgs | 0.8.0 | M | yes |
| CollectRawWgsMetrics | raw-wgs | 0.8.0 | M | yes |
| CollectWgsMetricsWithNonZeroCoverage | wgs-with-non-zero-coverage | 0.8.0 | M | yes |
| BedToIntervalList | bed-to-interval-list | 0.8.0 | R (no BAM) | yes |
| CollectTargetedPcrMetrics | targeted-pcr | 0.9.0 | M | yes |
| CollectRnaSeqMetrics | rna-seq | 0.10.0 | tap | yes |
| CollectVariantCallingMetrics | variant-calling | 0.11.0 | R on BAM, tap on VCF stream | yes |
| AccumulateVariantCallingMetrics | accumulate-variant-calling | 0.11.0 | R (no BAM) | yes |
| GenotypeConcordance | genotype-concordance | 0.11.0 | R on BAM, tap on VCF stream | yes |
| CompareMetrics | compare-metrics | 0.17.0 | R (no BAM) | yes |
| CreateSequenceDictionary | create-sequence-dictionary | 0.17.0 | R (no BAM) | yes |
| MarkDuplicates | mark-duplicates | 0.18.0 | T (replays barrier) | yes |
| CollectSequencingArtifactMetrics | sequencing-artifact | 0.19.0 | tap | yes |
| ConvertSequencingArtifactToOxoG | convert-sequencing-artifact-to-oxo-g | 0.19.0 | R (no BAM) | yes |
| CollectOxoGMetrics | oxo-g | 0.19.0 | M | yes |
| BamIndexStats | bam-index-stats | 0.19.0 | M (indexed BAM) | yes |
| CheckDuplicateMarking | check-duplicate-marking | 0.19.0 | M | yes |
| CollectJumpingLibraryMetrics | jumping-library | 0.19.0 | M | yes |
| FifoBuffer | fifo-buffer | 0.22.0 | R (a chain has no pipe) | yes |
| ViewSam | view-sam | 0.23.0 | M | yes |
| SortSam | sort-sam | 0.23.0 | T (sort barrier) | yes |
| BuildBamIndex | build-bam-index | 0.23.0 | R (`write --index` writes the .bai) | yes |
| AddCommentsToBam | add-comments-to-bam | 0.27.0 | T (streams) | yes |
| ReplaceSamHeader | replace-sam-header | 0.27.0 | T (streams) | yes |
| AddOATag | add-o-a-tag | 0.27.0 | T (streams) | yes |
| CleanSam | clean-sam | 0.27.0 | T (streams) | yes |
| SetNmMdAndUqTags | set-nm-md-and-uq-tags | 0.27.0 | T (streams) | yes |
| SetNmAndUqTags | set-nm-and-uq-tags | 0.27.0 | T (streams) | yes |
| AddOrReplaceReadGroups | add-or-replace-read-groups | 0.28.0 | T (barrier when it sorts) | yes |
| RevertOriginalBaseQualitiesAndAddMateCigar | revert-original-base-qualities-and-add-mate-cigar | 0.28.0 | T (holds) | yes |
| SplitSamByLibrary | split-sam-by-library | 0.28.0 | S | yes |
| SplitSamByNumberOfReads | split-sam-by-number-of-reads | 0.28.0 | S | yes |
| GatherBamFiles | gather-bam-files | 0.28.0 | M (leaves `gathered`) | yes |
| CalculateReadGroupChecksum | calculate-read-group-checksum | 0.28.0 | M (header only) | yes |
| CollectQualityYieldMetricsSNVQ | quality-yield-s-n-v-q | 0.29.0 | tap | yes |
| CollectUmiPrevalenceMetrics | umi-prevalence | 0.29.0 | M | yes |
| CollectRrbsMetrics | rrbs | 0.29.0 | tap | yes |
| CreateBafRegressMetricsFile | create-baf-regress-file | 0.29.0 | R (no BAM) | yes |
| CreateVerifyIDIntensityContaminationMetricsFile | create-verify-i-d-intensity-contamination-file | 0.29.0 | R (no BAM) | yes |
| CollectArraysVariantCallingMetrics | arrays-variant-calling | 0.29.0 | R (no BAM) | yes |
| IntervalListTools | interval-list-tools | 0.30.0 | R (no BAM) | yes |
| IntervalListToBed | interval-list-to-bed | 0.30.0 | R (no BAM) | yes |
| VcfToIntervalList | vcf-to-interval-list | 0.30.0 | R (no BAM, not a VCF step) | yes |
| ScatterIntervalsByNs | scatter-intervals-by-ns | 0.30.0 | R (no BAM) | yes |
| NonNFastaSize | non-n-fasta-size | 0.30.0 | R (no BAM) | yes |
| MergeSamFiles | merge-sam-files | 0.31.0 | M (leaves `merged`) | yes |
| ReorderSam | reorder-sam | 0.31.0 | T (holds) | yes |
| FixMateInformation | fix-mate-information | 0.31.0 | T (holds) | yes |
| FilterSamReads | filter-sam-reads | 0.31.0 | T (barrier when it sorts) | yes |
| DownsampleSam | downsample-sam | 0.31.0 | T (streams) | yes |
| PositionBasedDownsampleSam | position-based-downsample-sam | 0.31.0 | M (leaves `downsampled`) | yes |
| SamFormatConverter | sam-format-converter | 0.33.0 | R (`write` converts by name) | yes |
| CompareSAMs | compare-s-a-ms | 0.33.0 | R (two files, D233) | yes |
| CheckTerminatorBlock | check-terminator-block | 0.33.0 | R (last bytes of a file, D233) | yes |
| SplitVcfs | split-vcfs | 0.34.0 | R on BAM, split sink on VCF stream | yes |
| MakeSitesOnlyVcf | make-sites-only-vcf | 0.34.0 | R on BAM, transform on VCF stream | yes |
| MakeVcfSampleNameMap | make-vcf-sample-name-map | 0.34.0 | R (no step on any stream) | yes |
| RenameSampleInVcf | rename-sample-in-vcf | 0.35.0 | R on BAM, transform on VCF stream | yes |
| UpdateVcfSequenceDictionary | update-vcf-sequence-dictionary | 0.35.0 | R on BAM, transform on VCF stream | yes |
| FilterVcf | filter-vcf | 0.35.0 | R on BAM, transform on VCF stream | yes |
| FixVcfHeader | fix-vcf-header | 0.35.0 | R on BAM, transform on VCF stream (with `HEADER` only) | yes |
| GatherVcfs | gather-vcfs | 0.35.0 | R (no step on any stream) | yes |
| SortVcf | sort-vcf | 0.36.0 | R on BAM, transform on VCF stream (one input) | yes |
| MergeVcfs | merge-vcfs | 0.36.0 | R (no step on any stream) | yes |
| FindMendelianViolations | find-mendelian-violations | 0.36.0 | R on BAM, tap on VCF stream (no `VCF_DIR`) | yes |
| CombineGenotypingArrayVcfs | combine-genotyping-array-vcfs | 0.36.0 | R (no step on any stream) | yes |
| MergePedIntoVcf | merge-ped-into-vcf | 0.36.0 | R on BAM, transform on VCF stream | yes |
| LiftOverIntervalList | lift-over-interval-list | 0.37.0 | R (no step on any stream) | yes |
| LiftoverVcf | liftover-vcf | 0.37.0 | R on BAM, transform on VCF stream | yes |
| ExtractSequences | extract-sequences | 0.37.0 | R (no step on any stream) | yes |
| NormalizeFasta | normalize-fasta | 0.37.0 | R (no step on any stream) | yes |
| SortGff | sort-gff | 0.37.0 | R (no step on any stream) | yes |
| VcfFormatConverter | vcf-format-converter | 0.38.0 | R (no step on any stream) | yes |
| FastqToSam | fastq-to-sam | 0.39.0 | transform on a FASTQ source, R on a BAM stream | yes |
| SamToFastq | sam-to-fastq | 0.39.0 | S (sink) | yes |
| RevertSam | revert-sam | 0.39.0 | T (stream `reverted`) | yes |
| SamToFastqWithTags | sam-to-fastq-with-tags | 0.39.0 | S (sink) | yes |
| BamToBfq | bam-to-bfq | 0.39.0 | R (no step on any stream) | yes |
| MarkIlluminaAdapters | mark-illumina-adapters | 0.40.0 | T (stream `adapters`, streams) | yes |
| MergeBamAlignment | merge-bam-alignment | 0.40.0 | R (no step on any stream) | yes |
| MarkDuplicatesWithMateCigar | mark-duplicates-with-mate-cigar | 0.41.0 | T (stream `marked`, streams) | yes |
| SimpleMarkDuplicatesWithMateCigar | simple-mark-duplicates-with-mate-cigar | 0.41.0 | T (stream `marked`, holds) | yes |
| UmiAwareMarkDuplicatesWithMateCigar | umi-aware-mark-duplicates-with-mate-cigar | 0.42.0 | T (stream `marked`, holds) | yes |
| CollectIndependentReplicateMetrics | independent-replicate | 0.42.0 | tap | yes |
| ConvertHaplotypeDatabaseToVcf | convert-haplotype-database-to-vcf | 0.43.0 | R (no step on any stream) | yes |
| LiftOverHaplotypeMap | lift-over-haplotype-map | 0.43.0 | R (no step on any stream) | yes |
| CheckFingerprint | check-fingerprint | 0.43.0 | tap (BAM stream; exit code carried) | yes |
| CrosscheckFingerprints | crosscheck-fingerprints | 0.44.0 | tap (BAM stream is the one input; exit code carried) | yes |
| CrosscheckReadGroupFingerprints | crosscheck-read-group-fingerprints | 0.44.0 | tap (BAM stream is the one input; exit code carried) | yes |
| ClusterCrosscheckMetrics | cluster-crosscheck | 0.44.0 | R (reads a metrics file, no BAM) | yes |
| ExtractFingerprint | extract-fingerprint | 0.45.0 | tap (BAM stream; needs the chain's `-R`; writes a VCF) | yes |
| IdentifyContaminant | identify-contaminant | 0.45.0 | tap (BAM stream; needs the chain's `-R`; writes a VCF) | yes |
| CalculateFingerprintMetrics | calculate-fingerprint | 0.45.0 | tap (BAM stream is the one input) | yes |
| BaitDesigner | bait-designer | 0.51.0 | R (reads a list, no BAM) | yes |
| CollectQualityYieldMetricsFlow | quality-yield-flow | 0.51.0 | tap | yes, best effort (tier D) |
| CollectIlluminaLaneMetrics | illumina-lane | 0.52.0 | R (reads a run folder, no BAM) | yes |
| CheckIlluminaDirectory | check-illumina-directory | 0.52.0 | R (reads a run folder, no BAM) | yes |
| CollectHiSeqXPfFailMetrics | hi-seq-x-pf-fail | 0.52.0 | R (reads a run folder, no BAM) | yes, best effort for `PROB_EXPLICIT_READS` between 0 and 1 |
| ExtractIlluminaBarcodes | extract-illumina-barcodes | 0.53.0 | R (reads a run folder, no BAM) | yes |
| CollectIlluminaBasecallingMetrics | illumina-basecalling | 0.53.0 | R (reads a run folder, no BAM) | yes |
| IlluminaBasecallsToFastq | illumina-basecalls-to-fastq | 0.54.0 | R (reads a run folder, no BAM) | yes |
| IlluminaBasecallsToSam | illumina-basecalls-to-sam | 0.54.0 | R (reads a run folder, no BAM) | yes |
| BpmToNormalizationManifestCsv | bpm-to-normalization-manifest-csv | 0.55.0 | R (reads BPM/EGT, no BAM) | yes, best effort (tier D) |
| CompareGtcFiles | compare-gtc-files | 0.55.0 | R (reads GTC/BPM, no BAM) | yes, best effort (tier D) |
| CreateExtendedIlluminaManifest | create-extended-illumina-manifest | 0.55.0 | R (reads CSV/EGT/FASTA, no BAM) | yes, best effort (tier D) |
| GtcToVcf | gtc-to-vcf | 0.56.0 | R (reads GTC/BPM/EGT/CSV, no BAM) | yes, best effort (tier D) |
| VcfToAdpc | vcf-to-adpc | 0.56.0 | R (reads array VCF, no BAM) | yes (tier A) |
| CollectCoverageGaps | coverage-gaps | 0.19.0 | tap | no |
| CollectSexCheckMetrics | sex-check | 0.19.0 | tap | no |
| CollectMtCopyNumberMetrics | mt-copy-number | 0.25.0 | tap | no |
| CollectExonCoverageMetrics | exon-coverage | 0.25.0 | tap | no |
| CollectAdapterContentMetrics | adapter-content | 0.26.0 | tap | no |
| CollectDuplicateByTileMetrics | duplicate-by-tile | 0.26.0 | tap | no |
| CollectTelomereMetrics | telomere | 0.26.0 | tap | no |
| CollectIndexDepthMetrics | index-depth | 0.26.0 | M (indexed BAM) | no |

Role counts on a BAM stream: 19 transforms, 28 taps, 4 splits, 18 materialized, 60 refused. The sum is 129. The last 8 rows are not Picard programs.

### 2.2 Checks with no Picard program

8 registry rows have no Picard counterpart. Their truth comes from planted BAMs and outside tools.

- CollectCoverageGaps (docs/06 section 1): runs of target bases under `MIN_DEPTH`, plus a `GAPS_FILE` BED. `PCT_REPORTABLE` equals Hs `PCT_TARGET_BASES_NX`.
- CollectSexCheckMetrics (docs/06 section 2): reads per base on X, Y and the autosomes against `EXPECTED_SEX`. Thresholds are starting values.
- CollectMtCopyNumberMetrics (docs/06 section 6): 2 x chrM depth over autosomal depth. Truth: planted BAMs and `samtools depth`.
- CollectExonCoverageMetrics (docs/exon_coverage.md): per exon and gene depth from GTF, GFF3, BED12. `MEAN_DEPTH` and `MINIMUM_DEPTH` equal Hs `PER_TARGET_COVERAGE` on 2,674 cells.
- CollectAdapterContentMetrics (docs/06 section 7): FastQC's Adapter Content on a BAM. Oracle: FastQC 0.13.0 on `samtools fastq`.
- CollectDuplicateByTileMetrics (docs/06 section 8): duplicates per lane and tile with `TILE_OUTLIER`. The `ALL` row equals MarkDuplicates and CollectDuplicateMetrics totals.
- CollectTelomereMetrics (docs/telomere.md): TelSeq formula. TelSeq itself did not run (D29).
- CollectIndexDepthMetrics (docs/06 section 10): depth from the `.bai` or `.csi` alone. Oracle: `samtools idxstats`. A CRAM is refused (D23, D32).

`bammetrics doctor` (0.25.0, docs/doctor.md) is a clap verb outside `TOOLS`. It runs 19 pre-flight checks on one BAM, CRAM or SAM.

### 2.3 Platform features

- Picard face (`KEY=VALUE` and `--KEY VALUE`) and one kebab verb per tool, with `--help`, completions and `tools`.
- Python API through PyO3 and maturin: one function per tool, typed stubs, `read_metrics`, `read_table`, `qc`, `check`, `report`, `collect`, `chain`, `step`, `recipe`, `doctor`.
- `qc` and `plan` (0.12.0): the collectors a preset needs on one read, manifest, `--resume`, `--also`, exit codes 10 and 11.
- Verdict presets (0.7.0): generic, clinical-panel, rna-seq, wgs. generic, wgs and rna-seq are marked `starting values`. clinical-panel is marked `reviewed defaults; gap and sex rules are starting values`. `verdict.json` schema is `bammetrics.verdict/1`.
- `check` and `report`: HTML page and run index (axe-core clean, 0.16.0). PDF/UA-1 report behind cargo feature `pdf` (0.24.0, docs/pdf.md).
- Output formats (0.20.0): Picard text, JSON, TSV, CSV, JSON Lines, Markdown, JUnit, MultiQC, `convert`. Parquet, XLSX, DOCX and SQL since 0.31.0 (W21).
- `chain` (0.22.0, W04): `+` grammar, TOML plan file, planner, free-space refusal. Stage layer since 0.21.0 (W03).
- Chain grammar 2 (0.32.0, W14): steps without `+`, `-o` naming the BAM, config file, recipes (`prep`, `qc-only`, `downsample`), manifest 2, `--resume`, `--keep`, `qc` as last step, materialize fallback for 17 tools.
- CRAM reader (0.17.0, CRAM 3.0 and 3.1, needs `R=`). CRAM writer (0.33.0, W15, CRAM 3.0, by `.cram` name).
- SAM text in and out (0.23.0, W05), read as htsjdk reads it.
- VCF writer and VCF stream of a chain (0.34.0, W16, docs/chaining.md sections 33 and 34). Four VCF transforms and `GatherVcfs`, the tribble `.idx` of a plain VCF (0.35.0, W17). The VCF sort and merge, the PED reader and five tools (0.36.0, W18). The chain reader, the FASTA reader and writer, the GFF3 codec and five tools (0.37.0, W19). BCF 2.1 read and written as htsjdk 5.0.0 does, BCF input for every VCF tool and `VcfFormatConverter` (0.38.0, W20, docs/chaining.md section 37). The FASTQ reader and writer, a FASTQ chain source and five tools (0.39.0, W22, docs/chaining.md section 38). Adapter clipping (`ClippingUtility`, `AdapterMarker`), `MarkIlluminaAdapters` as a chain transform and `MergeBamAlignment` (0.40.0, W23, docs/chaining.md section 39). The mate-CIGAR marking engine and two duplicate markers (0.41.0, W24, section 40). The UMI graph, the UMI-aware marker and the replicate metrics (0.42.0, W25, section 41). StrictMath `log10` and `pow`, Picard's probability math, the haplotype map reader and writer, the fingerprint model, `CheckFingerprint` as a tap with a status, and the two map tools (0.43.0, W26, section 42). The crosscheck engine (`fingerprint/crosscheck.rs`, the `ConcurrentHashMap` order, Java number formatting), `CrosscheckFingerprints` and its subclass as taps and `ClusterCrosscheckMetrics` (0.44.0, W27, section 43).
- Gates: golden suite (955 records at 0.34.0, 993 at 0.35.0, 1,047 record files in `tests/golden` at 0.36.0, 1,088 at 0.37.0, 1,098 at 0.38.0, 1,182 at 0.39.0, 1,221 at 0.40.0, 1,260 at 0.41.0, 1,300 at 0.42.0, 1,342 at 0.43.0, 1,402 at 0.44.0, 1,448 at 0.45.0), Picard concordance, fuzzer, `make memgate`, `make budgets`, VCF header inventory over 21 Picard VCF tools.

## 3. Gaps in shipped tools

### 3.1 Options not implemented

| Tool | Missing |
|---|---|
| GenotypeConcordance | `OUTPUT_VCF`. Unknown option, exit 1. |
| MarkDuplicates | Flow-based options (accepted at defaults only). `READ_NAME_REGEX` runs on the Rust regex crate, not Java. |
| CollectOxoGMetrics | `CONTEXT_SIZE` above 4 without `CONTEXTS`. Exit 1. |
| CollectSequencingArtifactMetrics | `CONTEXT_SIZE` above 5. |
| FilterSamReads | `FILTER=includeJavascript`, `JAVASCRIPT_FILE` (Q6, D16). FilterVcf refuses it the same way since 0.35.0. |
| CollectWgsMetrics family | `THEORETICAL_SENSITIVITY_OUTPUT`, `ALLELE_FRACTION`. Exit 1 naming the option. |
| CollectMultipleMetrics | `PROGRAM=RnaSeqMetrics` (`NOT_IMPLEMENTED` in `multiple_metrics.rs`). |
| EstimateLibraryComplexity | `ElcHashBasedDuplicatesFinder` for groups of 100 or more. No spill past `MAX_RECORDS_IN_RAM`. |
| All collectors | `FLOW_MODE=true` exits 1. `CHART` and `HISTOGRAM_FILE` draw no plot. |
| CRAM output | CRAM 3.1, `CREATE_INDEX`, `.crai`. Block copies refuse a `.cram` name. |
| VCF writer, SplitVcfs, MakeSitesOnlyVcf | CSI index, `.md5` from the two tools, BCF 2.2 and BGZF BCF (refused, D303). The tribble `.idx` of a plain `.vcf` is written since W17 (D238 as amended). |
| Picard face | `--arguments_file` is not read. |

Tools never built: the 31 of section 4.

### 3.2 Differences on purpose

`KNOWN_DIFFERENCES.md` is the list. It has 41 `##` sections. Counts by area:

- Output file, Options, Charts, Python, Inputs, Validation, Numbers: 7 sections.
- Picard behaviour reproduced (HashMap order, shared Hs histograms, WGS locus caps): 1 section, about 370 lines.
- Failures and Threads: 2 sections.
- Per tool or tool pair: 21 sections (MarkDuplicates, SortSam, SamFormatConverter, the W09 to W13 tools, CompareSAMs and CheckTerminatorBlock, ReorderSam).
- Formats and streams (Chains, SAM text, ViewSam, CRAM output, Interval lists, VCF writer and the variant stream, the W18 VCF sort, merge and PED tools, the W19 chain file, FASTA and GFF tools, BCF and VcfFormatConverter): 9 sections.
- Not in Picard, Not implemented, Fuzzing: 3 sections. The fuzz run of seeds 1 to 3 gave 0 failures in 30,000 commands.

## 4. Remaining

Each wave runs under the base gate: fmt, clippy, tests, golden, concordance, round trip, chained equals staged, python-test, wheel-check, budgets, memgate, version bump. The exit gate column is the extra gate. Truth tiers: A is Picard text equal, B is Picard BAM or VCF decoded equal, C is Picard model output equal on synthetic input, D is best effort, E is an outside tool.

### 4.1 Waves W30 to W40 (16 Picard tools; W29 to W31 shipped ValidateSamFile in three parts)

| Wave | Version | Tools | Depends on | Truth tier | Exit gate | Data needed |
|---|---|---|---|---|---|---|
| W30 | 0.47.0 (planned 0.48.0) | ValidateSamFile, part 2 | W29 | A | Each header, RG, PG, sort and tag message equal | Done: 146 broken files in `tests/data/validate_sam`, 270 cases equal Picard. |
| W31 | 0.48.0 (planned 0.49.0) | ValidateSamFile, part 3 | W30 | A | About 70 rules covered; rules 3.5.0 cannot trigger listed | Done: 82 broken CRAM, BAM-index and SAM-text inputs in `tests/data/validate_sam/w31`, 100 cases, all 370 equal Picard; 60 of 68 types fixtured, 8 listed as unreachable. Tool 114. |
| W32 | 0.49.0 (planned 0.50.0) | CollectSamErrorMetrics, part 1 | W17 | A | 5 stratifier files equal | Done: library and core example, no registry tool; 24 cases and 20 error cases against 44 Picard runs, 432 files equal. Registration is W33. |
| W33 | 0.50.0 (planned 0.51.0) | CollectSamErrorMetrics, part 2 | W32 | A | Every stratifier equal | Done: 32 stratifiers, `FILE_EXTENSION`, the 26 defaults, tool 115 with a materialized chain step; 37 cases and 34 error cases against 71 Picard runs, 2,722 files equal. |
| W34 | 0.51.0 (planned 0.52.0) | BaitDesigner, CollectQualityYieldMetricsFlow (2) | W12 | A for BaitDesigner, D for Flow | BaitDesigner equal; Flow labelled best effort | Done: BaitDesigner (tool 116) 21 cases and 14 error cases, 35 Picard runs, 210 files equal whole; Flow (tool 117, best effort, tier D) 49 success cases and 12 error cases on hand-built flow BAMs against about 60 Picard JVMs. No public Ultima BAM exists. |
| W35 | 0.52.0 (planned 0.53.0) | CheckIlluminaDirectory, CollectIlluminaLaneMetrics, CollectHiSeqXPfFailMetrics (3) | W11 | A on fetched fixtures, D otherwise | Tier A where fixtures exist; best effort for multi-tile layouts and `PROB_EXPLICIT_READS` between 0 and 1 | Done: the run-folder readers and tools 118 to 120; the lane tool 27 tests and 25 Picard runs, the check 43 tests and 44 Picard runs, HiSeqX 39 tests and 40 Picard runs (109 in all, every file whole, CBCL and the nf-core NovaSeq and MiSeq runs included); 743 committed fixture files (251,192 bytes) and synthetic folders from `tests/concordance/run_folder.py`. |
| W36 | 0.53.0 (planned 0.54.0) | CollectIlluminaBasecallingMetrics, ExtractIlluminaBarcodes (2) | W35 | as W35 | Equal on every available folder | Done: the matcher, the barcode parsers, the shared provider and tools 121 and 122, tier A; ExtractIlluminaBarcodes 90 tests and 92 Picard runs, CollectIlluminaBasecallingMetrics 45 tests and about 60 Picard runs (152 in all, every tile file inflated and whole, 5 departures accepted); 841 new fixture files (132,361 bytes) and synthetic folders from `tests/concordance/run_folder.py`. |
| W37 | 0.55.0 | IlluminaBasecallsToFastq, IlluminaBasecallsToSam (2) | W36, W22 | as W35 | 96-barcode run under 2 GiB RSS | As W35, plus a synthetic 96-barcode run. |
| W38 | 0.56.0 | BpmToNormalizationManifestCsv, CompareGtcFiles, CreateExtendedIlluminaManifest (3) | W19 | A on fixtures, D otherwise | Round trip passes; `tools` shows the best-effort label | Missing: any BPM, EGT, GTC file. `tests/data/arrays` holds text and VCF only. |
| W39 | 0.57.0 | GtcToVcf, VcfToAdpc (2) | W38 | A for adpc, B for VCF | adpc `cmp` equal | As W38. |
| W40 | 1.0.0 | none (gate) | W39 | all | 121 Picard tools registered; `fuzz N=500` on BAM writers; docs/04 and docs/05 edits (D1, D3); README table with wave, tier and covering tool; PyPI release | None new. Scale run. |

Tools by wave sum to 16: 1+1+2+3+2+2+3+2. W18 shipped at 0.36.0, W19 at 0.37.0, W20 at 0.38.0, W22 at 0.39.0, W23 at 0.40.0, W24 at 0.41.0, W25 at 0.42.0, W26 at 0.43.0, W27 at 0.44.0 and W28 at 0.45.0 (section 2.1). W29 shipped at 0.46.0 and W30 at 0.47.0 as parts 1 and 2 of ValidateSamFile (a library and a core example, no registry row) and W31 at 0.48.0 as part 3, which registered ValidateSamFile as tool 114. W32 shipped at 0.49.0 as part 1 of CollectSamErrorMetrics (a library and a core example, no registry row) and W33 at 0.50.0 as part 2, which registered it as tool 115. W34 shipped at 0.51.0 and registered BaitDesigner and CollectQualityYieldMetricsFlow as tools 116 and 117. W35 shipped at 0.52.0 and registered CollectIlluminaLaneMetrics, CheckIlluminaDirectory and CollectHiSeqXPfFailMetrics as tools 118 to 120. W36 shipped at 0.53.0 and registered ExtractIlluminaBarcodes and CollectIlluminaBasecallingMetrics as tools 121 and 122.

Agent budget in docs/07: W22 to W40 without W21 sum to 218 (W22 to W24 are spent and not subtracted here) (W17 to W19 used their 14 each, W20 its 6), W41 to W47 sum to 78. Total 330.

### 4.2 Waves W41 to W47 (beyond Picard)

| Wave | Version | Content | Depends on | Truth tier | Exit gate |
|---|---|---|---|---|---|
| W41 | 1.1.0 | FASTQ QC: FastqMetrics, overrepresented sequences (cap 100,000 prefixes), adapter content by cycle, per-tile quality, preset fastq | W22 | A through FastqToSam, E against FastQC and fastp (not installed) | 4 collectors byte equal; throughput published first |
| W42 | 1.2.0 | VCF QC: VariantQcMetrics, StratifiedConcordanceMetrics (size bins, left-align) | W20, Q9 | E: `bcftools stats` exact, hap.py or rtg vcfeval on HG002 chr20 (not installed) | Counts exact, F1 within 0.1 percent |
| W43 | 1.3.0 | Identity and contamination: site sets (identity 70 KB, contamination 400 KB, D10), IdentityMetrics, ContaminationMetrics | W28, Q8, item 12 | E: `samtools view -s` mixes at 0, 1, 2, 5, 10 percent; VerifyBamID2 (not installed) | Within 0.005 of planted at 30x; INCOMPLETE under 5,000 sites |
| W44 | 1.4.0 | Relatedness and cfDNA fragmentomics: RelatednessMetrics, FragmentMetrics, end-motif file | W43 | E: somalier within 0.02 (not installed) | Explicit paths only, nothing stored |
| W45 | 1.5.0 | Cohort report, HTML and PDF, from directories on one command line | W21 (shipped), Q7 | self checked, 100 synthetic samples | HTML under 1.5 MB; PDF bookmark per sample |
| W46 | 1.6.0 | Streaming sinks, Python frames, SQLite. Shipped early: VCF stream (W16), Parquet read (D152), `to_pandas`, `to_polars`. Left: `locus.rs` stream sink, Arrow IPC (+0.46 MB), native `.sqlite` (+1.55 MB), variant barrier from SortVcf | W21 (shipped), W18 | chained equals staged | wgs and hs mid-chain with no temp BAM; `to_polars` dtypes equal glossary |
| W47 | 1.7.0 | Haplotype-aware benchmarking: variant-path matching | W42 | E: vcfeval on HG002 chr20 | Within 0.1 percent of vcfeval |

Out of the open crates by the docs/07 section 7 boundary: stored cohorts, runs over time, baselines, audit trail, users, uploads, a cohort-trained cfDNA score. The somalier site list is not copied (Q8).

## 5. Blockers

### 5.1 Data that does not exist

The tree has no GTC, BPM or EGT file under `tests/data`. W35 added BCL, CBCL, filter, locs, clocs, RunInfo.xml and InterOp files (`tests/data/illumina`, 743 files); W36 added barcode lists, tile barcode files and a CBCL barcode lane (1,584 files, 383,553 bytes in all). W22 added FASTQ files and uBAMs (`tests/data/fastq`, `tests/data/ubam_tags.bam`). W18 added PED, MAP and zCall files (`tests/data/mendelian`, `tests/data/zcall`). W19 added chain files, a second reference and GFF3 files (`tests/data/liftover`, `tests/data/sort_gff`). W20 added Picard BCFs, bcftools BCFs and damaged BCFs (`tests/data/bcf`, `tests/data/make_bcf_fixtures.py`).

- W17: multi-shard VCF set.
- W28 (mixed samples at 0 to 0.5 contamination, a 28-SNP draw fixture, 50 seeded mixes) is built and generated by `tests/data/make_fingerprint_fixtures.py` (`seeded_fixtures`) and `tests/concordance/contamination_inputs.py`. W27 (crosscheck sets of 1, 2 and 3 libraries and of 13, 20 and 40 read groups, cluster graphs) is built and generated by `tests/data/make_fingerprint_fixtures.py` (`crosscheck_fixtures`) and `tests/concordance/crosscheck_inputs.py`. W26 (haplotype maps, synthetic people) is built and generated by `tests/data/make_fingerprint_fixtures.py` and `tests/concordance/fingerprint_inputs.py`. W25 (UMI families, replicate sets) is built and generated by `tests/data/make_umi_aware_fixtures.py` and `make_replicate_fixtures.py`.
- W29 to W31: about 70 one-record broken files; W29 and W30 hold 215 BAMs, 30 SAM texts and 3 gzip SAM texts, W31 82 inputs (BAM with a broken index, CRAM, SAM text).
- W34: an Ultima BAM. Flow ships best effort; Picard's `insert_size_metrics_test_flow.sam` is compared when present at `tests/corpus/out/flow/picard_test_flow.sam` and is never downloaded.
- W35: Picard 3.5.0 run folders and the nf-core NovaSeq and MiSeq runs are fetched into `~/.cache/bammetrics/` (never committed past the 251,192-byte subset); no NextSeq or iSeq multi-tile run exists, so those layouts are refused. W36: the barcode lists and tile files of Picard 3.5.0 `testdata` and the nf-core runs, no new download. W37 to W39: GTC, BPM, EGT files.
- W41 to W47: no oracle installed for fastp, mosdepth, somalier, VerifyBamID2, hap.py or vcfeval, veraPDF. FastQC 0.13.0 was used for W08.

Real-data check gaps: 6 scale memgate rows are skipped (`TIER=scale make memgate` passes 41, skips 6, inputs under `~/data/bammetrics-scale` were removed). No real VCF exists under `~/data`. The 2 W16 scale rows read synthetic data from `benches/vcf_scale.py` (1,000,000 records, 57.1 and 15.3 MiB peak RSS).

### 5.2 Open questions

| Id | Question | State |
|---|---|---|
| Q1 | Agent cap per workflow | Applied as 14 per workflow, 8 at once. The global guide says 40 total. Unconfirmed. |
| Q2 | Verb name `chain` | Answered: `chain` only. |
| Q3 | krilla for PDF | Answered: accepted behind feature `pdf`. Shipped 0.24.0. |
| Q4 | Push feat branches | Resolved in W01 (0.19.0). No written answer. |
| Q5 | Scale gate on a CRAM slice | Answered and done (W05). |
| Q6 | `JAVASCRIPT_FILE` refused | Answered: refused (D16). FilterSamReads and FilterVcf done. |
| Q7 | docs/05 4.9 stateless cohort page | Open. Blocks W45. |
| Q8 | Site sets from 1000 Genomes and gnomAD | Answered by the W24 spike (D386): gnomAD (CC0) is the source, 1000 Genomes the fallback with citation, somalier's lists are not copied. W43 builds the lists offline. |
| Q9 | Public downloads and oracle installs | Answered as one item. Installs partial: mosdepth absent, TelSeq did not run. W35 and W42 downloads not started. |
| Q10 | Run-folder and array tools ship best effort | Answered in W35 for run folders: tier A on the fetched folders, CBCL included; best effort only for multi-tile layouts and `PROB_EXPLICIT_READS` between 0 and 1. Open for the array tools (W38, W39). |
| Item 11 | PyPI and bioconda at phase ends only | Open. No release made. Phase ends: 0.46.0, 0.57.0, 1.0.0 are named in docs/07. |
| Item 12 | Reviewer of clinical thresholds (0.02 and 0.05 contamination, LOD plus or minus 5) | Open. Blocks W43. W28 reads no threshold (the `GENOTYPE_LOD_THRESHOLD` of `CalculateFingerprintMetrics` changes nothing, D495). W26 ships Picard's `GENOTYPE_LOD_THRESHOLD` default 5.0 unchanged. |

### 5.3 Open problems

- 0.53.0 is unmerged: branch w36/barcode-matcher (stacked on w35/bcl-run-folder, pull request to follow). The barcode matcher and tools 121 and 122, tier A: `test_extract_illumina_barcodes.py` 90 tests and 92 Picard runs (65 identical over 227 files, 24 failure runs, 2 departures), `test_collect_illumina_basecalling_metrics.py` 45 tests and about 60 Picard runs (36 metrics files identical, 12 failure runs, 3 departures). `illumina.rs` and `illumina/` are 5,225 lines apart from tests (2,727), `extract_illumina_barcodes.rs` 955 (507), `illumina_basecalling_metrics.rs` 476 (320), `hiseqx_pf_fail_metrics.rs` 576 (364). Memgate: 10.55 and 9.88 MiB on the fixtures, 105.52 and 105.39 MiB on the W35 CBCL copy. Open for the owner: question 1 (no barcode file on a failed run, D696), 2 (the earlier-lanes recount reproduced, D698), 3 (stale `_barcode.txt` files never opened, D697), 4 (the Picard face writes into the input tree by default, D695, D707), 5 (`.bz2` barcode files refused, D702), 6 (no streaming CBCL count, D693), 7 (both verbs excluded from the wrappers, D714); the W35 questions keep their defaults.
- 0.52.0 is unmerged: branch w35/bcl-run-folder (stacked on w34/bait-designer-flow, pull request to follow). The run-folder readers and tools 118 to 120, tier A: `test_collect_illumina_lane_metrics.py` 27 tests and 25 Picard runs (9 error runs), `test_check_illumina_directory.py` 43 tests and 44 Picard runs, `test_collect_hi_seq_x_pf_fail_metrics.py` 39 tests and 40 Picard runs (16 error runs); every file whole, the check's log lines and `errors.count` compared. `illumina.rs` and `illumina/` are 3,155 lines apart from tests (1,576), `illumina_lane_metrics.rs` 591 (370), `check_illumina_directory.rs` 550 (300), `hiseqx_pf_fail_metrics.rs` 843 (362). Memgate: 8.75, 9.61 and 10.53 MiB on the fixtures, 104.20 MiB (CBCL check) and 235.25 MiB (NovaSeq HiSeqX, 3,405,706 clusters). Open for the owner: question 1 (the three verbs are not wrapped, D668), 2 (`FAKE_FILES` and `LINK_LOCS` true refused, D659), 3 (`./errors.count` written on every face, D658), 4 (`PROB_EXPLICIT_READS` between 0 and 1 is a seeded sample, best effort, D665), 5 (multi-tile NextSeq layouts refused, D656), 6 (no log lines from the lane and HiSeqX tools, D663); questions 1 and 2 of W32 and W33 keep their defaults.
- 0.51.0 is unmerged: branch w34/bait-designer-flow (based on main after pull request #95, pull request to follow). BaitDesigner, tier A: 21 cases and 14 error cases against 35 Picard runs, 210 files equal whole with no normalization (Picard's two runs equal on 15 input pairs); `bait_designer.rs` and `bait_designer/` are 1,221 lines apart from tests (735). CollectQualityYieldMetricsFlow, tier D (best effort): 63 tests passed and 1 skipped in `test_collect_quality_yield_metrics_flow.py`, about 60 Picard JVMs, one per case; `quality_yield_flow.rs` and `flow/` are 1,149 lines apart from tests (737). Memgate: 8.4 MiB (BaitDesigner fixture) and 9.3 MiB (Flow fixture). Open for the owner: question 3 (no Picard test SAM committed), question 4 (the best effort label stays where every built input matches), question 5 (a failed BaitDesigner run removes the directory it made, D623); questions 1 and 2 of W32 and W33 keep their defaults.
- 0.50.0 is unmerged: branch w33/sam-error-metrics-2 (stacked on w32/sam-error-metrics-1, pull request to follow). CollectSamErrorMetrics part 2, tier A: all 32 stratifiers, `FILE_EXTENSION` and the 26 default directives; 37 success cases run 82 directives (80 where a read is unpaired, 68 on `fwd_lead_del.bam`) and 34 error cases match by exit, no file and Picard's text; 71 Picard runs, 2,722 files equal after the `StringHeader` lines, 72 tests in `test_collect_sam_error_metrics.py`. `sam_error_metrics/` is 2,676 lines apart from tests (2,229); `locus.rs` gains 123 lines and loses 8, WGS and OxoG output unchanged. Memgate: 9.8 MiB on the fixture, 13.5 MiB on the exome slice. Open for the owner: question 1, `PRIOR_Q` above 100 (D569), and question 2, the `FILE_EXTENSION` writability check names the written path where Picard checks it without the dot (D600).
- 0.49.0 is unmerged: branch w32/sam-error-metrics-1 (stacked on w31/validate-sam-3). CollectSamErrorMetrics part 1, tier A: the core example writes the 18 files of the W32 directive set (`ERROR`, `OVERLAPPING_ERROR` and `INDEL_ERROR` by `ALL`, `READ_ORDINALITY`, `CYCLE`, `BASE_QUALITY`, `REFERENCE_BASE` and `READ_ORDINALITY:CYCLE`) and on 24 cases (the foundation corpus, both VCF modes, CRAM, an `N` reference, t1 and the exome slice with VCF sites, planted overlap, indel and flag BAMs) every file equals Picard 3.5.0's after the `StringHeader` lines (432 files); 20 error cases match by exit, no file and Picard's text; 44 Picard runs, 48 tests in `test_collect_sam_error_metrics.py`. `sam_error_metrics/` is 2,118 lines apart from its tests (1,474); `locus.rs` gains 253 lines and loses 12, WGS and OxoG output unchanged. Open for the owner: question 1, `PRIOR_Q` above 100 is refused before the read where Picard fails after it (D569). The 27 other stratifiers go to W33 (D567).
- 0.48.0 is unmerged: branch w31/validate-sam-3 (stacked on w30/validate-sam-2, pull request to follow). ValidateSamFile part 3, tier A: on all 370 cases of `tests/data/validate_sam` (100 tagged `wave = 31`) the example and the Picard face of the release binary print Picard's `OUTPUT` bytes and exit with Picard's status, in VERBOSE and SUMMARY (959 tests in `test_validate_sam_file.py`, 98 Picard runs per mode over 80 inputs plus 2 cases added by the last task). The one new type `INVALID_INDEX_FILE_POINTER` has 10 message forms, all fixtured; CRAM 3.0 and 3.1 reach 14 fixtured rules; 13 sites are listed with a reason. 68 types: 60 fixtured, 8 no input reaches. Open for the owner: question 1, CRAM 2.1 exits 1 where Picard reads it (D555); question 2, a CRAM header that repeats an `@RG` ID exits 1 (D555). `validate_sam/` is 6,989 logic lines (W30: 5,531) against a 3,000-line budget for W29 to W31, no cut. `ValidateSamFile` is tool 114 (D562).
- 0.47.0 is unmerged: branch w30/validate-sam-2 (no pull request yet). ValidateSamFile part 2, tier A: on all 270 cases of `tests/data/validate_sam` (146 tagged `wave = 30`) the core example's standard output equals Picard's `OUTPUT` file byte for byte and its status Picard's return, in VERBOSE and SUMMARY (556 tests in `test_validate_sam_file.py`, 540 case runs in 2 JVM processes, 28 option runs). 32 W30 message sites of 29 types: 27 reached by a fixture, 5 listed with a reason (htsjdk 5.0.0 cannot raise them). Open: owner question 1, a FASTA with no `.fai` exits 1 where Picard reads it in order (D542); owner question 2, no `OUTPUT` file on an exit 255 at open where Picard leaves an empty one (D533). Both W29 owner questions were accepted on 2026-12-10 (D515, D525). `validate_sam/` is 5,531 logic lines (W29: 3,987) against a 3,000-line budget for W29 to W31.
- 0.46.0 is unmerged: branch w29/validate-sam-1 (no pull request yet). ValidateSamFile part 1, tier A: on the 124 `wave = 29` BAMs of `tests/data/validate_sam` the core example's standard output equals Picard's `OUTPUT` file byte for byte and its status Picard's return (-1 as 255), in VERBOSE and SUMMARY (260 tests in `test_validate_sam_file.py`, 287 Picard runs in 4 JVM processes). 61 message sites of 38 types: 49 reached by a fixture, 12 listed with a reason (5 need SAM text, W30; 7 htsjdk 5.0.0 never raises). Open: owner question 1, a tree bin in the pending-mate map exits 1 where Picard prints tree order (D525); owner question 2, no `OUTPUT` file on exit 255 where Picard leaves the partial one (D515). W29 alone is 3,987 logic lines against a 3,000-line budget for W29 to W31.
- 0.45.0 is unmerged: branch w28/seeded-fingerprint (based on main at 0.44.0, no pull request yet). Tier C (D501): 250 runs over 50 seeds (100 `ExtractFingerprint`, 100 `IdentifyContaminant`, 50 `CalculateFingerprintMetrics`) with exit codes equal in 250, every VCF equal apart from `##fileDate`, every metrics cell and row equal as printed; the draw fixture equal at 6 of 6 caps (28 records each); 41 of 50 seeds hold a locus over `ExtractFingerprint`'s cap (4,249 sampled loci) and 41 of 50 over `IdentifyContaminant`'s (4,053); planted truth recovered at 85.2 percent (contaminant runs, gate 75) and 96.9 percent (main-person runs, gate 95) over 12 mixes at rate 0.2 and 0.3. The `make fuzz SEED=1 N=200 JOBS=8` run gives 0 mismatches (2,414 s): `ExtractFingerprint` 149 agree and 51 fail in both, `IdentifyContaminant` 149 and 51, `CalculateFingerprintMetrics` 169 and 31. Open for the owner: Picard exits 0 after five writer failures it catches (a header-only VCF, a 0-byte file or none) and bammetrics exits 1 with no file, checked before the first record (D490); `LOG_10_MATH.getLogValue` is `Math.log10` in 3.5.0 (D507); a merged group of mixed evidence follows map order where Picard's is an identity-hashed set (D511).
- 0.44.0 (pull request #89) is merged to main. Tier C (D474): row order of `CrosscheckFingerprints` equal in 24 of 24 configurations (1, 2 and 3 libraries and 13, 20 and 40 read groups, each under the four `CROSSCHECK_BY`, files of 1 to 1,600 rows, `NUM_THREADS=1`); 60 configurations at `NUM_THREADS=1` with exit codes equal in 60 (0 in 51, 1 in 9), 68,311 of 68,311 cells equal as printed, 0 near, Doubles equal as printed in 60 of 60 (gate 58), and the same 60 at `NUM_THREADS=4` matched by key within 1e-5 relative: 68,311 exact, 0 near. `ClusterCrosscheckMetrics`: 145 runs (27 graphs, a 10,000-row input, Picard-written files) byte equal after the headers. The `make fuzz SEED=1 N=200 JOBS=8` run gives 0 mismatches (2,126 s, 3,534 templates): `CrosscheckFingerprints` 112 agree and 88 fail in both, `CrosscheckReadGroupFingerprints` 112 and 88, `ClusterCrosscheckMetrics` 151 and 73. Open for the owner: the matrix uses `Locale.US` where Picard uses the JVM's default (D467), a group of three or more files merges in map order where Picard's order is an identity-hashed set (D465), a `HashMap` tree bin is refused (D464), and the wrappers carry no `ok_codes` for the two exit codes (D477, as D457).
- 0.43.0 is unmerged: branch w26/fingerprint (base main at 0.42.0, pull request #86) has no pull request yet. Tier C, 100 seeded cases of `CheckFingerprint` through one JVM: exit codes equal in 100 (0 in 86, 2 in 14), every string, integer and Double cell equal as printed in 100 of 100 cases (147,378 cells, 0 near, 0 different); the gate was 98 (D444). The 18 map-tool cases equal (10 equal, 5 exit 101 with equal files, 3 fail in both with no file). The `make fuzz SEED=1 N=200 JOBS=8` run gives 0 mismatches: `CheckFingerprint` agrees on 109 and fails in both on 91 (17 two-sample headers, the rest a record without a read group or an `SM` other than `S`), the other programs give the counts of 0.42.0. Open for the owner: a tap's status becomes the chain's exit code (D438), `--resume` keeps it in manifest 2 (D452), the default `EXIT_CODE_WHEN_NO_VALID_CHECKS` 2 equals the usage-error code, and the wrapper has no CRAM reference input (D457). 0.42.0 (pull request #86) is merged to main. The scale rows of W22 and W23 in `benches/memgate.toml` are not run: W23 needs the exome through RevertSam, `MarkIlluminaAdapters` and bwa, which the machine lacks, and W22 needs about 60 GiB with `~/data` at 12 GiB free. gzip FASTQ and bfq equal Picard after inflation only (D324); a C zlib is an owner question. A fix PR comes before each release merge. No CI minutes exist, so local checks are the gate.
- Clinical-panel gap and sex rules, and every threshold of generic, wgs and rna-seq, are starting values. The rest of clinical-panel is marked reviewed defaults.
- D255 (no sink finishes until every sink took every batch) does not cover a sink that fails while closing its files.
- CRAM writer departures D206 to D223 stay. One input was written at scale (HG002 exome). Output is 16.6 percent larger and 3.7 times slower than samtools' CRAM. CRAM bytes are never compared with Picard's.
- BAM bytes are never compared: zlib-rs and miniz_oxide reproduce 0 of 585 Picard blocks. `.tbi` bytes differ from Picard's and are checked by `tabix` queries.
- The VCF header inventory skips GtcToVcf (no GTC, EGT or BPM file). BCF outputs are held to Picard's bytes in `test_vcf_format_converter.py` and `test_bcf_inputs.py` instead.
- VCF reader limits: header over 64 MiB and line over 16 MiB fail (D245). The noodles reader differs from htsjdk on some files (D92). BCF 2.2 and BGZF BCF are refused (D303). The BCF reader has no per-record cap like the 16 MiB line cap of text (security review of W20, to close before the pull request). Standard input is never a VCF source (D241).
- Java HashMap tree bins are not emulated in `java.rs` for MakeVcfSampleNameMap, CollectOxoGMetrics and EstimateLibraryComplexity. Inputs that form one exit 1.
- Stale lines in `KNOWN_DIFFERENCES.md`: Not implemented still lists CRAM output (shipped 0.33.0), and line 539 of Inputs still says SAM text input exits 1 in every tool (shipped 0.23.0).
- docs/07 drift: section 0 still places VCF streams at 1.6.0 and formats at 0.39.0 (both shipped). Slot 0.39.0 has no wave. docs/07 says 12 best-effort tools, but W34 to W39 hold 13 tools.

## 6. Sources and recounts

Drawn from:

- `docs/04_picard_parity_plan.md`, `docs/07_full_parity_program.md` (sections 0, 4 to 9, D1 to D322).
- `ROADMAP.md`, `README.md`, `CHANGELOG.md`, `KNOWN_DIFFERENCES.md`, project guide `CLAUDE.md`.
- `crates/core/src/registry.rs`, `crates/cli/src/verbs.rs`, `crates/cli/tests/chain_positions.rs`, `crates/core/src/stage/materialize.rs`.
- `docs/chaining.md`, `docs/concordance.md`, `docs/benchmarks.md`.

Recount commands:

```bash
git fetch -q origin
git grep -cE '^    &crate::' w27/crosscheck -- crates/core/src/registry.rs   # 110, the rows of TOOLS
cargo test -p bammetrics-cli --test registration                      # every tool has a verb, glossary row, concordance module, doc line
cargo test -p bammetrics-cli --test chain_positions                   # asserts (64, 46)
git grep -n 'REFUSED' crates/cli/tests/chain_positions.rs
git show origin/fix/0.34.0-review:docs/04_picard_parity_plan.md | awk 'NR>=28 && NR<=163' | grep -E '^\| [A-Z][A-Za-z]+ \|'   # section 1.2, the tool table: 124 lines, a header and 123 rows (docs/04 states 121 Picard tools; the 2 extra rows are not traced here)
```

To recount the remaining 19, list the docs/04 tool names, remove every `Tool.name` in `TOOLS` and the 8 non-Picard rows, and match the rest against the Items cells of docs/07 section 5.
