# Picard parity status at 1.8.0

This page is the state of BAMmetrics at 1.8.0 (all 48 waves W00 to W47 complete and merged to `master`, then the review fixes of PRs #116 to #121). Recount with the commands in section 6 before quoting a number.

## 1. Summary

- Registry rows: **136** (`TOOLS` in `crates/core/src/registry.rs`).
- Picard tools ported: **121 of 121** (`registration::all_121_picard_3_5_0_tools_are_registered` compares `TOOLS` with `tests/data/picard_3_5_0_programs.txt`, the 121 program names `picard -h` prints for Picard 3.5.0; `tests/concordance/picard_programs.py --write` made that file through the Picard queue on 2026-12-26, and `make concordance` reruns the script without `--write`, failing when the installed `picard` lists another set). The other **15** rows are beyond-Picard analyses (section 2.2), plus `doctor` as a top-level verb outside `TOOLS`.
- Picard tools remaining: **0**.
- W40 1.0.0 parity gate:
  - 121/121 Picard 3.5.0 registry check passed (0 missing).
  - Differential BAM-writer fuzz gate (`tests/concordance/fuzz_bam_writers.py --seed 1 --n 500 --jobs 8`): 500 seeded random BAMs, 9,130 templates, 5,000 BAM-writer commands across 10 BAM writers (`AddOrReplaceReadGroups`, `CleanSam`, `FixMateInformation`, `MarkDuplicates`, `MarkDuplicatesWithMateCigar`, `RevertSam`, `SetNmMdAndUqTags`, `SimpleMarkDuplicatesWithMateCigar`, `SortSam`, `UmiAwareMarkDuplicatesWithMateCigar`): **3,844 agree, 1,156 both-err, 0 mismatches** in 132.7 s at 1.0.0. Since 2026-12-26 the script records each side's error line and a reason from a fixed pattern list, and writes `target/fuzz_bam_writers/seed<S>_n<N>.summary.json` beside the run directory, so a passing run keeps it. The 5,000-command run was repeated on 2026-12-28 with that recording: **3,844 agree, 1,156 both-err, 0 mismatches** in 140.6 s, and all 1,156 both-err pairs fail for the same reason on both sides: 482 a record with no read group in the header, 302 `MINIMUM_DISTANCE` too small for a clipped or long record, 282 read length differs from quality length, 72 two first-of-pair records of one name, 18 UMIs of differing lengths. Both-err per tool: `FixMateInformation` 72, `MarkDuplicates` 331, `MarkDuplicatesWithMateCigar` 302, `RevertSam` 282, `UmiAwareMarkDuplicatesWithMateCigar` 169; the other five tools 0.
  - Oracle tier breakdown across 136 registry tools: 68 tier A, 42 tier B, 6 tier C, 5 tier D (`best effort`), 15 tier E (beyond-Picard). These are the counts of the README tool table, which also lists `doctor` as a sixteenth E row; `registration::readme_tier_counts_match_the_table` recounts the table and fails when README.md, KNOWN_DIFFERENCES.md or this line differs.
  - Documentation parity edits closed: `docs/04_picard_parity_plan.md` (D1), `README.md` full 121-tool wave/tier/covering table (D3), `KNOWN_DIFFERENCES.md` oracle tier summary table (D18).
- Waves left: **0** (all 48 waves W00–W47 shipped and merged to `master`, PRs #98–#109 for W36–W47).
- Release state: `1.8.0` on `master`. No public PyPI or bioconda upload yet; release snapshot built via `scripts/release.sh --snapshot`.
- Chain coverage: **72** of 136 tools are steps on a BAM stream; **64** are refused there with a reason (`crates/cli/tests/chain_positions.rs`, `assert_eq!((CASES.len(), REFUSED.len()), (72, 64))`). Across all stream kinds (`integrations/tools.json`), roles are: 38 taps, 28 transforms, 14 materialized, 5 splits, 51 none. In W46 (`1.6.0`), `CollectWgsMetrics`, `CollectRawWgsMetrics`, `CollectWgsMetricsWithNonZeroCoverage`, and `CollectTargetedPcrMetrics` gained streaming single-pass `collector` sinks (moving from materialized to tap so `qc --preset wgs` runs in a single BAM pass with zero temp BAM). In W43–W44, `CollectIdentityMetrics`, `CollectContaminationMetrics`, and `CollectFragmentMetrics` shipped as BAM stream taps; `CollectFastqMetrics`, `CollectVariantQcMetrics`, `CollectStratifiedConcordanceMetrics`, and `CollectRelatednessMetrics` are non-BAM tools and refused on a BAM stream.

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
| CollectWgsMetrics | wgs | 0.8.0 (tap 1.6.0) | tap | yes |
| CollectRawWgsMetrics | raw-wgs | 0.8.0 (tap 1.6.0) | tap | yes |
| CollectWgsMetricsWithNonZeroCoverage | wgs-with-non-zero-coverage | 0.8.0 (tap 1.6.0) | tap | yes |
| BedToIntervalList | bed-to-interval-list | 0.8.0 | R (no BAM) | yes |
| CollectTargetedPcrMetrics | targeted-pcr | 0.9.0 (tap 1.6.0) | tap | yes |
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
| CollectFastqMetrics | fastq | 1.1.0 | R (FASTQ input, no BAM) | no |
| CollectVariantQcMetrics | variant-qc | 1.2.0 | R (VCF input, no BAM) | no |
| CollectStratifiedConcordanceMetrics | stratified-concordance | 1.2.0 (haplotype 1.7.0) | R (two VCFs, no BAM) | no |
| CollectIdentityMetrics | identity | 1.3.0 | tap | no |
| CollectContaminationMetrics | contamination | 1.3.0 | tap | no |
| CollectRelatednessMetrics | relatedness | 1.4.0 | R (sketch files, no BAM) | no |
| CollectFragmentMetrics | fragment | 1.4.0 | tap | no |

Role counts across all stream kinds (`integrations/tools.json`): 38 taps, 28 transforms, 5 splits, 14 materialized, 51 none (sum 136). On a BAM stream (`chain_positions.rs`): 72 chainable steps and 64 refused (sum 136). The last 15 rows are beyond-Picard analyses.

### 2.2 Checks with no Picard program

15 registry rows have no Picard counterpart. Their truth comes from planted inputs and outside tools.

- CollectCoverageGaps (docs/06 section 1): runs of target bases under `MIN_DEPTH`, plus a `GAPS_FILE` BED. `PCT_REPORTABLE` equals Hs `PCT_TARGET_BASES_NX`.
- CollectSexCheckMetrics (docs/06 section 2): reads per base on X, Y and the autosomes against `EXPECTED_SEX`. Thresholds are starting values.
- CollectMtCopyNumberMetrics (docs/06 section 6): 2 x chrM depth over autosomal depth. Truth: planted BAMs and `samtools depth`.
- CollectExonCoverageMetrics (docs/exon_coverage.md): per exon and gene depth from GTF, GFF3, BED12. `MEAN_DEPTH` and `MINIMUM_DEPTH` equal Hs `PER_TARGET_COVERAGE` on 2,674 cells.
- CollectAdapterContentMetrics (docs/06 section 7): FastQC's Adapter Content on a BAM. Oracle: FastQC 0.13.0 on `samtools fastq`.
- CollectDuplicateByTileMetrics (docs/06 section 8): duplicates per lane and tile with `TILE_OUTLIER`. The `ALL` row equals MarkDuplicates and CollectDuplicateMetrics totals.
- CollectTelomereMetrics (docs/telomere.md): TelSeq formula. TelSeq itself did not run (D29).
- CollectIndexDepthMetrics (docs/06 section 10): depth from the `.bai` or `.csi` alone. Oracle: `samtools idxstats`. A CRAM is refused (D23, D32).
- CollectFastqMetrics (1.1.0, W41): raw FASTQ QC (per-base quality, GC, adapter content, overrepresented prefixes capped at 100,000, per-tile quality, `qc --preset fastq`).
- CollectVariantQcMetrics (1.2.0, W42): VCF Ti/Tv, het/hom, indel length distribution, and per-sample counts.
- CollectStratifiedConcordanceMetrics (1.2.0 W42, 1.7.0 W47): stratified truth-vs-call benchmarking with Tan 2015 left-alignment (`MATCH_MODE=EXACT`) and diploid haplotype variant-path matching (`MATCH_MODE=HAPLOTYPE`, `HAPLOTYPE_WINDOW`).
- CollectIdentityMetrics (1.3.0, W43): embedded 5,500-site GRCh37/GRCh38 genotype sketch emitter (`SKETCH_OUTPUT`) as a BAM chain tap.
- CollectContaminationMetrics (1.3.0, W43): Freemix-style DNA contamination estimator over embedded GRCh37/GRCh38 site sets (`STATUS=INCOMPLETE` below 5,000 covered sites), verified on `samtools view -s` BAM mixes at 0/1/2/5/10% within `<= 0.005` at 30x.
- CollectRelatednessMetrics (1.4.0, W44): pairwise KING-robust kinship and IBS0/IBS2 relatedness across explicit sketch paths (refuses directories, stores nothing).
- CollectFragmentMetrics (1.4.0, W44): cfDNA fragmentomics (short/long/mononucleosomal ratios, 5' 4-mer end-motif Shannon MDS entropy, 256-row `END_MOTIF_OUTPUT`) reusing `insert_size::InsertSize` as a BAM chain tap.

`bammetrics doctor` (0.25.0, docs/doctor.md) is a clap verb outside `TOOLS`. It runs 19 pre-flight checks on one BAM, CRAM or SAM.

### 2.3 Platform features

- Picard face (`KEY=VALUE` and `--KEY VALUE`) and one kebab verb per tool, with `--help`, completions and `tools`.
- Python API through PyO3 and maturin: one function per tool, typed stubs, `read_metrics`, `read_table`, `qc`, `check`, `report`, `collect`, `chain`, `step`, `recipe`, `doctor`.
- `qc` and `plan` (0.12.0): the collectors a preset needs on one read, manifest, `--resume`, `--also`, exit codes 10 and 11.
- Verdict presets (0.7.0): generic, clinical-panel, rna-seq, wgs. generic, wgs and rna-seq are marked `starting values`. clinical-panel is marked `reviewed defaults; gap and sex rules are starting values`. `verdict.json` schema is `bammetrics.verdict/1`.
- `check` and `report`: HTML page, run index (axe-core clean, 0.16.0), PDF/UA-1 report behind cargo feature `pdf` (0.24.0, docs/pdf.md), and stateless cohort HTML/PDF reports with MAD outlier detection (`bammetrics report DIR... --cohort [--pdf | --pdf-only]`, 1.5.0 W45).
- Output formats (0.20.0): Picard text, JSON, TSV, CSV, JSON Lines, Markdown, JUnit, MultiQC, `convert`. Parquet, XLSX, DOCX and SQL since 0.31.0 (W21). Zero-dependency Arrow IPC Stream V5 (`Table.to_arrow_ipc()`, consumed by `Table.to_polars()`) and optional Cargo feature `sqlite` (`--format sql` native SQLite writer) since 1.6.0 (W46).
- `chain` (0.22.0, W04): `+` grammar, TOML plan file, planner, free-space refusal. Stage layer since 0.21.0 (W03).
- Chain grammar 2 (0.32.0, W14): steps without `+`, `-o` naming the BAM, config file, recipes (`prep`, `qc-only`, `downsample`), manifest 2, `--resume`, `--keep`, `qc` as last step, materialize fallback for 17 tools.
- CRAM reader (0.17.0, CRAM 3.0 and 3.1, needs `R=`). CRAM writer (0.33.0, W15, CRAM 3.0, by `.cram` name).
- SAM text in and out (0.23.0, W05), read as htsjdk reads it.
- VCF writer and VCF stream of a chain (0.34.0, W16, docs/chaining.md sections 33 and 34). Four VCF transforms and `GatherVcfs`, the tribble `.idx` of a plain VCF (0.35.0, W17). The VCF sort and merge, the PED reader and five tools (0.36.0, W18). The chain reader, the FASTA reader and writer, the GFF3 codec and five tools (0.37.0, W19). BCF 2.1 read and written as htsjdk 5.0.0 does, BCF input for every VCF tool and `VcfFormatConverter` (0.38.0, W20, docs/chaining.md section 37). The FASTQ reader and writer, a FASTQ chain source and five tools (0.39.0, W22, docs/chaining.md section 38). Adapter clipping (`ClippingUtility`, `AdapterMarker`), `MarkIlluminaAdapters` as a chain transform and `MergeBamAlignment` (0.40.0, W23, docs/chaining.md section 39). The mate-CIGAR marking engine and two duplicate markers (0.41.0, W24, section 40). The UMI graph, the UMI-aware marker and the replicate metrics (0.42.0, W25, section 41). StrictMath `log10` and `pow`, Picard's probability math, the haplotype map reader and writer, the fingerprint model, `CheckFingerprint` as a tap with a status, and the two map tools (0.43.0, W26, section 42). The crosscheck engine (`fingerprint/crosscheck.rs`, the `ConcurrentHashMap` order, Java number formatting), `CrosscheckFingerprints` and its subclass as taps and `ClusterCrosscheckMetrics` (0.44.0, W27, section 43).
- Gates: golden suite (**1,601** record files in `tests/golden` at 1.7.0; 29 of them, the `t1_*` records of `T1_CASES`, need corpus t1 (`tests/corpus/out`) and `GOLDEN_CORPUS=1`, and without both `documented_commands_on_corpus_t1` prints a `SKIPPED ... 29 golden records (t1_*) unchecked` line and checks none of them; **1,082** embed parity cases in `tests/embed/parity_cases.txt` (`grep -cv '^#'`; `parity::the_list_is_the_rule` fails when its header states another count)), Picard concordance, fuzzer, `make memgate`, `make budgets`, VCF header inventory over 21 Picard VCF tools.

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
| EstimateLibraryComplexity | `ElcHashBasedDuplicatesFinder` for groups of 100 or more (every group compares bases). The pair sort spills sorted runs to `TMP_DIR` past 1 GiB or `--sort-memory` (PR #112); `MAX_RECORDS_IN_RAM` is accepted and ignored. |
| All collectors | `FLOW_MODE=true` exits 1. `CHART` and `HISTOGRAM_FILE` draw no plot. |
| CRAM output | CRAM 3.1, `CREATE_INDEX`, `.crai`. Block copies refuse a `.cram` name. |
| VCF writer, SplitVcfs, MakeSitesOnlyVcf | CSI index, `.md5` from the two tools, BCF 2.2 and BGZF BCF (refused, D303). The tribble `.idx` of a plain `.vcf` is written since W17 (D238 as amended). |
| Picard face | `--arguments_file` is not read. |

Tools never built: **0** (all 121 Picard 3.5.0 tools and all 15 beyond-Picard analyses have shipped).

### 3.2 Differences on purpose

`KNOWN_DIFFERENCES.md` is the list. It has **66** `##` sections covering deliberate departures, Picard behavior reproduced, per-tool notes, formats/streams, beyond-Picard analyses, and the oracle tier table.

## 4. Program completion (W30 to W47)

All 48 waves (`W00`–`W47`, `0.18.0` → `1.7.0`) are complete and merged to `master`.

### 4.1 Waves W30 to W40 (final 16 Picard tools + 1.0.0 gate)

| Wave | Version | Tools | Truth tier | Status |
|---|---|---|---|---|
| W30 | 0.47.0 | ValidateSamFile, part 2 | A | Shipped & merged (PR #92) |
| W31 | 0.48.0 | ValidateSamFile, part 3 (tool 114) | A | Shipped & merged (PR #93) |
| W32 | 0.49.0 | CollectSamErrorMetrics, part 1 | A | Shipped & merged (PR #94) |
| W33 | 0.50.0 | CollectSamErrorMetrics, part 2 (tool 115) | A | Shipped & merged (PR #95) |
| W34 | 0.51.0 | BaitDesigner (116), CollectQualityYieldMetricsFlow (117) | A / D | Shipped & merged (PR #96) |
| W35 | 0.52.0 | CheckIlluminaDirectory (118), CollectIlluminaLaneMetrics (119), CollectHiSeqXPfFailMetrics (120) | A / D | Shipped & merged (PR #97) |
| W36 | 0.53.0 | ExtractIlluminaBarcodes (121), CollectIlluminaBasecallingMetrics (122) | A | Shipped & merged (PR #98) |
| W37 | 0.54.0 | IlluminaBasecallsToFastq (123), IlluminaBasecallsToSam (124) | A | Shipped & merged (PR #99) |
| W38 | 0.55.0 | BpmToNormalizationManifestCsv (125), CompareGtcFiles (126), CreateExtendedIlluminaManifest (127) | D | Shipped & merged (PR #100) |
| W39 | 0.56.0 | GtcToVcf (128), VcfToAdpc (129) | D / A | Shipped & merged (PR #101) |
| W40 | 1.0.0 | Parity gate (121/121 Picard 3.5.0 tools + 5,000-cmd BAM-writer fuzz 0 mismatches) | all | Shipped & merged (PR #102) |

### 4.2 Waves W41 to W47 (beyond Picard)

| Wave | Version | Content | Truth tier | Status |
|---|---|---|---|---|
| W41 | 1.1.0 | `CollectFastqMetrics` (`fastq`), preset `fastq` | A / E | Shipped & merged (PR #103) |
| W42 | 1.2.0 | `CollectVariantQcMetrics` (`variant-qc`), `CollectStratifiedConcordanceMetrics` (`stratified-concordance`) | E | Shipped & merged (PR #104) |
| W43 | 1.3.0 | `CollectIdentityMetrics` (`identity`), `CollectContaminationMetrics` (`contamination`), GRCh37/GRCh38 5,500-site sets | E | Shipped & merged (PR #105) |
| W44 | 1.4.0 | `CollectRelatednessMetrics` (`relatedness`), `CollectFragmentMetrics` (`fragment`) | E | Shipped & merged (PR #106) |
| W45 | 1.5.0 | Stateless cohort HTML & PDF/UA-1 reports (`report DIR... --cohort`) | self-checked | Shipped & merged (PR #107) |
| W46 | 1.6.0 | Streaming single-pass WGS/TargetedPcr sinks, Arrow IPC Stream V5 (`to_arrow_ipc()`), optional `sqlite` feature | B / self-checked | Shipped & merged (PR #108) |
| W47 | 1.7.0 | Haplotype-aware concordance matching (`MATCH_MODE=HAPLOTYPE`, `HAPLOTYPE_WINDOW`) | E | Shipped & merged (PR #109) |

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

### 5.3 Remaining technical debt / known limits

- Clinical-panel gap and sex rules, and every threshold of generic, wgs and rna-seq, are starting values. The rest of clinical-panel is marked reviewed defaults.
- D255 (no sink finishes until every sink took every batch) does not cover a sink that fails while closing its files.
- CRAM writer departures D206 to D223 stay. One input was written at scale (HG002 exome). Output is 16.6 percent larger and 3.7 times slower than samtools' CRAM. CRAM bytes are never compared with Picard's.
- BAM bytes are never compared: zlib-rs and miniz_oxide reproduce 0 of 585 Picard blocks. `.tbi` bytes differ from Picard's and are checked by `tabix` queries.
- The VCF header inventory skips GtcToVcf (no GTC, EGT or BPM file). BCF outputs are held to Picard's bytes in `test_vcf_format_converter.py` and `test_bcf_inputs.py` instead.
- VCF reader limits: header over 64 MiB and line over 16 MiB fail (D245). The noodles reader differs from htsjdk on some files (D92). BCF 2.2 and BGZF BCF are refused (D303). Standard input is never a VCF source (D241).
- Java HashMap tree bins are not emulated in `java.rs` for MakeVcfSampleNameMap, CollectOxoGMetrics and EstimateLibraryComplexity. Inputs that form one exit 1.

## 6. Sources and recounts

Drawn from:

- `docs/04_picard_parity_plan.md`, `docs/07_full_parity_program.md`.
- `ROADMAP.md`, `README.md`, `CHANGELOG.md`, `KNOWN_DIFFERENCES.md`, `CLAUDE.md`.
- `crates/core/src/registry.rs`, `crates/cli/src/verbs.rs`, `crates/cli/tests/chain_positions.rs`, `crates/core/src/stage/materialize.rs`.
- `docs/chaining.md`, `docs/concordance.md`, `docs/benchmarks.md`, `integrations/tools.json`.

Recount commands:

```bash
git grep -cE '^    &crate::' master -- crates/core/src/registry.rs   # 136 rows of TOOLS
cargo test --release -p bammetrics-cli --test registration           # 121/121 Picard 3.5.0 + every tool registered everywhere
cargo test --release -p bammetrics-cli --test chain_positions        # asserts (72, 64)
ls tests/golden/*.txt | wc -l                                        # 1,601 golden files
grep -cv '^#' tests/embed/parity_cases.txt                           # 1,082 embed parity cases (the header line states the same count)
```
