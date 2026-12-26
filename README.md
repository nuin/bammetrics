# BAMmetrics

Picard QC metrics in Rust: the same numbers as Picard 3.5.0, 3x to 14x faster, no JVM.

BAMmetrics is a drop-in for the Picard jar. It takes Picard's `KEY=VALUE` arguments and
writes Picard's metrics files, byte-identical from `## METRICS CLASS` on. It is also a
Python module that returns the same numbers as typed objects, and a Rust library.

Every tool is checked against a pinned Picard 3.5.0 on a synthetic corpus and on
seeded random BAMs, every printed cell compared as a string. What still differs on purpose is in
[KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md).

## Install

```bash
cargo build --release                          # target/release/bammetrics (Rust 1.91+)

uv venv .venv && uv pip install --python .venv/bin/python maturin
.venv/bin/maturin develop --release            # the bammetrics Python module
```

### Release binaries

Each release holds three tarballs, a CycloneDX SBOM, `SHA256SUMS`, `BUILDINFO` and a Homebrew
formula (`bammetrics.rb`). All carry the `pdf` and `parquet` features.

| Tarball | Platform |
|---|---|
| `bammetrics-<ver>-x86_64-unknown-linux-musl.tar.gz` | Linux x86_64, static |
| `bammetrics-<ver>-aarch64-unknown-linux-musl.tar.gz` | Linux arm64, static |
| `bammetrics-<ver>-universal-apple-darwin.tar.gz` | macOS 11 or later, arm64 and x86_64 |

```bash
shasum -a 256 -c SHA256SUMS --ignore-missing   # checks the files you downloaded
tar -xzf bammetrics-<ver>-<target>.tar.gz
bammetrics-<ver>-<target>/bammetrics --version
```

`bammetrics.rb` is the formula for a Homebrew tap. How the files are built:
[docs/release.md](docs/release.md).

### Python wheels, sdist, conda recipe and image

Nothing is on PyPI, bioconda or a registry yet. A release directory holds these files:

| File | Use |
|---|---|
| `bammetrics-<ver>-cp311-abi3-macosx_11_0_arm64.macosx_11_0_universal2.macosx_11_0_x86_64.whl` | macOS 11 or later, arm64 and x86_64 |
| `bammetrics-<ver>-cp311-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl` | Linux x86_64, glibc 2.17 or later |
| `bammetrics-<ver>-cp311-abi3-manylinux2014_aarch64.manylinux_2_17_aarch64.whl` | Linux arm64, glibc 2.17 or later |
| `bammetrics-<ver>.tar.gz` | sdist: builds with rustc 1.92 or later |
| `bammetrics-<ver>-src.tar.gz`, `bioconda/` | source tarball and the bioconda recipe (`meta.yaml`, `build.sh`) |

One abi3 wheel per platform serves Python 3.11 to 3.14. Every wheel carries the `pdf` and
`parquet` features.

```bash
pip install bammetrics-<ver>-cp311-abi3-*.whl      # the wheel for your platform
pip install bammetrics-<ver>.tar.gz                # sdist: needs rustc 1.92 or later on PATH
```

The container image is built locally by `scripts/build-image.sh DIST_DIR` (`bammetrics:<ver>-arm64`
and `-amd64`, Alpine base, no entrypoint). Apptainer builds a SIF from it with
`apptainer build bammetrics.sif docker-daemon://bammetrics:<ver>-amd64`. Results of the checks
on each file: [docs/release.md](docs/release.md).

## Use

Put `bammetrics` where `picard` was and keep the arguments:

```bash
bammetrics CollectAlignmentSummaryMetrics I=sample.bam O=sample.alignment_summary_metrics R=ref.fa
bammetrics CollectHsMetrics I=sample.bam O=sample.hs_metrics R=ref.fa \
    BAIT_INTERVALS=baits.interval_list TARGET_INTERVALS=panel.interval_list
bammetrics CollectInsertSizeMetrics I=sample.bam O=sample.insert_size_metrics H=hist.pdf

# Reference dictionary: ref.dict beside ref.fa, for BedToIntervalList and Picard
bammetrics CreateSequenceDictionary R=ref.fa

# Coverage: whole genome, or the intervals of a BED converted first
bammetrics BedToIntervalList I=panel.bed SD=ref.dict O=panel.interval_list
bammetrics CollectWgsMetrics I=sample.bam O=sample.wgs_metrics R=ref.fa INTERVALS=panel.interval_list
bammetrics CollectRawWgsMetrics I=sample.bam O=sample.raw_wgs_metrics R=ref.fa INCLUDE_BQ_HISTOGRAM=true

# VCF tools: OUTPUT is a prefix, the files get Picard's extensions
bammetrics CollectVariantCallingMetrics I=calls.vcf.gz DBSNP=dbsnp.vcf.gz O=sample
bammetrics GenotypeConcordance TV=truth.vcf.gz TRUTH_SAMPLE=HG002 CV=calls.vcf.gz CS=sample O=sample

# Two metrics files compared as Picard compares them: exit 1 when they differ
bammetrics CompareMetrics I=picard.hs_metrics I=ours.hs_metrics O=diff.txt
```

Each Picard class is also a kebab-case verb (`insert-size`, `gc-bias`, ...; `bammetrics
tools` lists them) that takes the same options as `--minimum-pct`, `--MINIMUM_PCT` or
`MINIMUM_PCT=`, `-` for standard input and `--format json`. Picard text is the default;
`--format` also writes JSON, JSON Lines, TSV, CSV, Markdown, Parquet, XLSX, DOCX and an SQL dump, one or a list
(`--format picard,json -o out.txt` adds `out.txt.json`), and `convert` turns a metrics file
into any of them and back ([docs/formats.md](docs/formats.md)). `collect` computes several
metrics in one read of the BAM:

```bash
bammetrics collect sample.bam -o out/sample -R ref.fa --hs baits.interval_list panel.bed
```

```python
import bammetrics

hs = bammetrics.hs_metrics("sample.bam", "baits.interval_list", "panel.bed", reference="ref.fa")
print(hs.mean_target_coverage, hs.pct_target_bases_20x)

rows = bammetrics.collect_alignment_summary_metrics("sample.bam", R="ref.fa", METRIC_ACCUMULATION_LEVEL="SAMPLE")
```

Options that cannot change a number (`VALIDATION_STRINGENCY`, `TMP_DIR`, `QUIET`,
`CHART`, `H`) are accepted and ignored. An unknown option is named and exits 1 on the Picard
face, 2 on a verb. `R=` needs a `.fai` next to the FASTA. A BED file works wherever Picard
wants an interval list. Every option is listed in [docs/cli.md](docs/cli.md).

## Chain

Several steps on one BAM in one process. Records move from step to step in memory: no
shell pipe, no intermediate file.

```bash
bammetrics chain sample.bam mark-duplicates insert-size -o out/NA12878.bam
bammetrics prep sample.bam -o out/NA12878.bam      # a recipe: bammetrics recipes lists them
```

The first line marks duplicates, runs `insert-size` on the marked records and writes
`out/NA12878.bam` with its `.bai`, `out/NA12878.insert_size_metrics` and
`out/NA12878.marked.duplication_metrics`. A bare word that names a step verb starts a
step. `-o` ending in `.bam` names the BAM to write and the prefix of the metrics files.
The reference comes from `-R`, else `BAMMETRICS_REFERENCE`, else the user config file
(`~/.config/bammetrics/config.toml`, `reference = "ref.fa"`; `bammetrics config` prints
it). `prep` is a named chain: mates fixed, duplicates marked, sorted by coordinate, the
BAM indexed, and the four metrics files of qc's generic preset.

```bash
bammetrics prep sample.bam -o out/NA12878.bam qc --preset generic --fail-on fail --resume
bammetrics prep sample.bam -o out/NA12878.bam qc --fail-on fail --resume insert-size.minimum-pct=0.2
```

`qc` as the last step writes the verdict and the page `qc` writes for the same metrics
files and exits 10 when the verdict reaches `--fail-on`. `--resume` writes
`out/NA12878.manifest.json`. The second command reruns `insert-size` and the qc step
alone: the other seven steps are skipped, and `insert-size` reads the BAM the first run
wrote.

The long form puts a `+` in front of every step and names each file. Every chain of
0.31.0 runs as before:

```bash
bammetrics chain sample.bam -R ref.fa -o out/NA12878 \
    + mark-duplicates \
    + alignment-summary + insert-size + quality-yield + duplicate-metrics \
    + write --index
```

This marks duplicates, runs four collectors on the marked records and writes the marked
BAM: `out/NA12878.marked.duplication_metrics`, four metrics files named as `qc` names them,
`out/NA12878.marked.bam` and its `.bai`. The metrics equal what each tool writes when it
reads the marked BAM, and the BAM holds the records `MarkDuplicates` writes. On 573 MB of
exome the chain took 16.5 s against 22.2 s for `MarkDuplicates` followed by the four
collectors on its output.

A step is a transform (`mark-duplicates`, `sort-sam` and 13 record-editing
verbs), a tap (20 one-pass tool verbs), a split (`split-sam-by-library`,
`split-sam-by-number-of-reads`), a materialized tool (18 verbs such as `wgs`,
`targeted-pcr`, `library-complexity` and `merge-sam-files`, each run on a file of the
records of its position), `write [PATH]` (`-` is standard output) or `qc`, the last step.
Every tool that reads a BAM is a step at any position, 69 of the 129 (`revert-sam` a
transform, `sam-to-fastq` and `sam-to-fastq-with-tags` FASTQ sinks), but seven with a
reason of their own (`bam-to-bfq` writes chunk files from a file): `build-bam-index`, `sam-format-converter` (`write` does each),
`compare-s-a-ms`, `check-terminator-block` and `validate-sam-file`, which read whole files, and
`merge-bam-alignment`, which reads an unmapped BAM and aligned BAMs together. A chain whose source
is a VCF or a BCF carries its records to `write`, `variant-calling`, `genotype-concordance`,
`make-sites-only-vcf`, `rename-sample-in-vcf`, `update-vcf-sequence-dictionary`,
`filter-vcf`, `fix-vcf-header --header`, `sort-vcf`, `merge-ped-into-vcf`, `liftover-vcf`,
`find-mendelian-violations` and `split-vcfs` (docs/chaining.md sections 33 to 37); `write r.bcf` and `-o r.bcf` write a BCF. A chain whose source is a FASTQ starts with `fastq-to-sam` (`chain R1.fastq fastq-to-sam --fastq2 R2.fastq --sample-name S + quality-yield`, section 38). Transforms may follow
one another:
`+ sort-sam --sort-order queryname + mark-duplicates + sort-sam --sort-order coordinate +
write out.bam --index` sorts, marks and sorts back in one process, a sort holding at most
`--sort-memory` bytes (default 2G). Each step takes its verb's own options in every
spelling. A usage error in any step is found before the first read and names the step.
`--dry-run` prints the plan with each barrier's spill and memory, a chain short of disk
space refuses before the first read, and `--plan plan.toml` reads the chain from a file.
The reference is [docs/chaining.md](docs/chaining.md).

```bash
bammetrics chain sample.bam -o out/NA12878 --resume \
    + mark-duplicates --keep + sort-sam --sort-order queryname + insert-size \
    + qc --preset generic --fail-on fail
```

`--keep` writes the marked stream as `out/NA12878.marked.bam`. `--resume` writes
`out/NA12878.manifest.json`; run the command again with another option of `sort-sam` and
only `sort-sam`, `insert-size` and the qc step run, reading the kept BAM. The qc step
writes the verdict and the page `qc` writes for the same taps, adds the taps its preset
needs, and exits 10 when the verdict reaches `--fail-on`.

The same chain from Python ([docs/python.md](docs/python.md)):

```python
import bammetrics as bm

run = bm.chain("sample.bam", [
    bm.step("mark_duplicates"),
    "alignment_summary", "insert_size", "quality_yield", "duplicate_metrics",
    bm.step("write", index=True),
], reference="ref.fa", output="out/NA12878")
run.stages[0].records_out            # the records mark-duplicates handed on
run.metrics["insert-size"]           # the parsed metrics file
```

## Report

```bash
bammetrics qc sample.bam --preset clinical-panel --panel panel.bed -R ref.fa -o out/NA12878
bammetrics report runs/ --preset clinical-panel -o site/   # site/index.html, site/SAMPLE.report.html
bammetrics check runs/ --preset clinical-panel             # exit 10 on a failed verdict, 11 when incomplete
bammetrics report runs/ -o site/ --pdf                     # also site/SAMPLE.report.pdf (feature pdf)
```

`qc` reads the BAM once for every collector the preset needs and writes
`out/NA12878.*`: the metrics files, `.verdict.json`, `.report.html` and a manifest that
`--resume` uses to skip finished collectors; `bammetrics plan` with the same options shows
what would run. `--sex male|female` declares the sample's sex for the sex check, and a
panel adds the coverage gap check (`.coverage_gaps` and a BED of the gaps); both are
BAMmetrics checks with no Picard counterpart ([docs/06](docs/06_clinical_checks.md)).

`report` finds the metrics files by their `## METRICS CLASS` block in any directory of
Picard output, no BAMmetrics run needed, and judges each sample against a preset of
thresholds: the verdict (pass, warn, fail or incomplete) opens each page, with a plot
under the failing check it explains. The presets, the rule language and `verdict.json` are in
[docs/verdict.md](docs/verdict.md); the exit codes of `check` are in [docs/cli.md](docs/cli.md).

A workflow engine or wrapper generator reads `bammetrics tools --format json`, the exit codes and the frozen schemas ([docs/embedding.md](docs/embedding.md)).

Go, Java, Nim, R and Elixir call the library in process through the packages under `bindings/` ([docs/embedding.md](docs/embedding.md#language-bindings)).

## Workflow systems

`integrations/` holds generated wrappers for Nextflow (nf-core module style), Snakemake, Galaxy, WDL 1.1 and CWL v1.2, one per tool group, from `tools/gen_wrappers.py`. Each passes its system's linter and gives the CLI's bytes on a fixture. Nothing is submitted upstream yet. Regeneration, validators and results: [docs/integrations.md](docs/integrations.md).

The PDF report holds the same content as a tagged PDF/UA-1 file, with an appendix of every
metrics table: `report --pdf`, `report --pdf-only`, `qc --report pdf` or `--report
html,pdf`, and in Python `report(..., pdf=True)` and `qc(..., report="pdf")`. It needs the
cargo feature `pdf` (`cargo build --release -p bammetrics-cli --features pdf`, rustc 1.92),
which the wheel carries and the default `cargo build --release` leaves out. The wheel always
ships with it, so building the Python module from source (`maturin develop`, an sdist)
needs rustc 1.92. Sample names outside Latin take `--pdf-font FONT`, one TTF or OTF face of
at most 32 MiB (a `.ttc` collection is refused). [docs/pdf.md](docs/pdf.md) has the content, the tags,
the sizes and a Chrome recipe for a build without the feature.

## Tools

| Tool | Wave | Tier | Levels | Covered elsewhere by | Python |
|---|---|---|---|---|---|
| CollectAlignmentSummaryMetrics | base | A | all four | samtools stats, flagstat (partial) | `alignment_summary()` |
| CollectInsertSizeMetrics | base | A | all four | samtools stats IS (partial) | `insert_size()` |
| CollectHsMetrics (`PER_TARGET_COVERAGE`, `PER_BASE_COVERAGE`, `THEORETICAL_SENSITIVITY_OUTPUT`) | base | A | all four | mosdepth plus scripts (partial) | `collect_hs_metrics()`, `hs_metrics()` |
| CollectTargetedPcrMetrics (`AI=` amplicons) | base | A | all four | none | `collect_targeted_pcr_metrics()` |
| CollectQualityYieldMetrics | base | A |  | fastp, seqkit stats (partial) | `quality_yield()` |
| QualityScoreDistribution | base | A |  | none | `quality_score_distribution()` |
| MeanQualityByCycle | base | A |  | FastQC (partial) | `mean_quality_by_cycle()` |
| CollectBaseDistributionByCycle | base | A |  | FastQC (partial) | `collect_base_distribution_by_cycle()` |
| CollectDuplicateMetrics | base | A |  | samtools stats (partial) | `collect_duplicate_metrics()` |
| AccumulateQualityYieldMetrics | base | A |  | none | `accumulate_quality_yield_metrics()` |
| CollectGcBiasMetrics | base | A | all four | Picard only (deepTools computeGCBias, partial) | `collect_gc_bias_metrics()` |
| CollectMultipleMetrics | base | A | all four | none | `collect_multiple_metrics()` |
| EstimateLibraryComplexity | base | A |  | none | `estimate_library_complexity()` |
| CollectWgsMetrics | base | A |  | mosdepth, samtools coverage (partial) | `collect_wgs_metrics()` |
| CollectRawWgsMetrics | base | A |  | none | `collect_raw_wgs_metrics()` |
| CollectWgsMetricsWithNonZeroCoverage | base | A |  | none | `collect_wgs_metrics_with_non_zero_coverage()` |
| BedToIntervalList | base | A |  | none | `bed_to_interval_list()` |
| CollectRnaSeqMetrics (`REF_FLAT`, `RIBOSOMAL_INTERVALS`, all three `STRAND` values, the normalized coverage histogram) | base | A | all four | RSeQC, Qualimap (partial) | `collect_rna_seq_metrics()` |
| CollectVariantCallingMetrics (VCF in, `DBSNP`, `TARGET_INTERVALS`, `SEQUENCE_DICTIONARY`, `GVCF_INPUT`, `THREAD_COUNT`; summary and per-sample detail files) | base | A |  | bcftools stats (partial) | `collect_variant_calling_metrics()` |
| AccumulateVariantCallingMetrics (shard prefixes merged as Picard merges them) | base | A |  | none | `accumulate_variant_calling_metrics()` |
| GenotypeConcordance (`TRUTH_VCF`, `CALL_VCF`, samples, `INTERVALS`, `MIN_GQ`, `MIN_DP`, `MISSING_SITES_HOM_REF`, `IGNORE_FILTER_STATUS`, `OUTPUT_ALL_ROWS`; summary, detail and contingency files) | base | A |  | hap.py, vcfeval (different method) | `genotype_concordance()` |
| CompareMetrics (`KEY`, `METRICS_TO_IGNORE`, `METRICS_NOT_REQUIRED`, `METRIC_ALLOWABLE_RELATIVE_CHANGE`, `IGNORE_HISTOGRAM_DIFFERENCES`, `OUTPUT_TABLE`; Picard's exit code) | base | A |  | none | `compare_metrics()` |
| CreateSequenceDictionary (plain, gzip or bgzip FASTA; `AS`, `UR`, `SP`, `ALT_NAMES`, `NUM_SEQUENCES`, `CREATE_MD5_FILE`) | base | A |  | samtools dict | `create_sequence_dictionary()` |
| MarkDuplicates (writes the BAM with 0x400 set and a `@PG` line; `DT`, `DS`, `DI`, `MI` tags; UMIs, barcodes, optical duplicates, several inputs, query-name input; spills to `TMP_DIR`) | W00 | B |  | samtools markdup (different algorithm) | `mark_duplicates()` |
| CollectSequencingArtifactMetrics (`CONTEXT_SIZE`, `CONTEXTS_TO_PRINT`, `INTERVALS`, `DB_SNP`, `TANDEM_READS`, `USE_OQ`; pre-adapter, bait-bias and error summary files; also a `CollectMultipleMetrics` program) | W01 | A | per library | none | `collect_sequencing_artifact_metrics()` |
| ConvertSequencingArtifactToOxoG (the `CollectOxoGMetrics` rows from the two detail files) | W01 | A | per library | none | `convert_sequencing_artifact_to_oxo_g()` |
| CollectOxoGMetrics (`CONTEXT_SIZE`, `CONTEXTS`, `INTERVALS`, `DB_SNP`, `USE_OQ`, insert size and quality filters; one row per context and library) | W01 | A |  | none | `collect_oxo_g_metrics()` |
| CollectCoverageGaps (not a Picard tool, [docs/06](docs/06_clinical_checks.md): target bases under `MIN_DEPTH` as a metrics row and a BED of gap runs, with the CollectHsMetrics depth) | W01 | E |  | mosdepth plus scripts (partial) | `collect_coverage_gaps()` |
| CollectSexCheckMetrics (not a Picard tool, docs/06: reads per base on X, Y and the autosomes, the inferred sex against `EXPECTED_SEX`) | W01 | E |  | somalier, peddy (different method) | `collect_sex_check_metrics()` |
| CollectDuplicateByTileMetrics (not a Picard tool, docs/06 section 8: reads, pairs, duplicates and `DT:Z:SQ` optical duplicates per flowcell lane and tile of the read names, per lane and in all, equal to the CollectDuplicateMetrics totals; `TILE_OUTLIER` against the lane median and MAD) | W08 | E |  | none | `collect_duplicate_by_tile_metrics()` |
| CollectMtCopyNumberMetrics (not a Picard tool, docs/06 section 6: mitochondrial genomes per diploid nuclear genome, 2 x mean depth on chrM over mean autosomal depth; `TARGET_INTERVALS`, `EXCLUDE_INTERVALS`; also a `CollectMultipleMetrics` program) | W07 | E | all four | samtools depth (partial) | `collect_mt_copy_number_metrics()` |
| CollectAdapterContentMetrics (not a Picard tool, docs/06 section 7: FastQC's Adapter Content on a BAM, per adapter and read end, unmapped reads included; the cumulative by-cycle curve as the histogram; `PAIR_READ_THROUGH` from TLEN; `ADAPTER_SEQUENCE`, `ADAPTER_KMER`; also a `CollectMultipleMetrics` program) | W08 | E | all four | FastQC (partial) | `collect_adapter_content_metrics()` |
| BamIndexStats (Picard's text from the `.bai` or `.csi`; a CRAM counted with `R=`) | W01 | A |  | samtools idxstats | `bam_index_stats()` |
| CheckDuplicateMarking (`MODE`, `OUTPUT`, `VERBOSITY`; Picard's log lines and exit code; a BAM that is not queryname sorted is sorted first) | W01 | A |  | none | `check_duplicate_marking()` |
| CollectJumpingLibraryMetrics (several `INPUT`s read in turn; `MINIMUM_MAPPING_QUALITY`, `TAIL_LIMIT`, `CHIMERA_KB_MIN`) | W01 | A |  | none | `collect_jumping_library_metrics()` |
| FifoBuffer (standard input to standard output through a memory buffer; `BUFFER_SIZE`, `IO_SIZE`, `DEBUG_FREQUENCY`, `NAME`; Picard's log lines) | W04 | A |  | mbuffer, pv | command only: `fifo_buffer()` raises `UsageError` |
| ViewSam (the header and records of a SAM, BAM or CRAM as SAM text, as htsjdk writes it; `ALIGNMENT_STATUS`, `PF_STATUS`, `HEADER_ONLY`, `RECORDS_ONLY`, `INTERVAL_LIST`) | W05 | A |  | samtools view | `view_sam()` |
| SortSam (`queryname`, `coordinate`, `duplicate`; BAM, SAM text or CRAM out; `CREATE_INDEX`, `CREATE_MD5_FILE`, `MAX_RECORDS_IN_RAM` runs spilled to `TMP_DIR`; a chain step under `--sort-memory`) | W05 | B |  | samtools sort | `sort_sam()` |
| BuildBamIndex (the `.bai` of a coordinate-sorted BAM, byte for byte the file Picard writes for the same BAM; `OUTPUT` or the default name; the same index behind `MarkDuplicates CREATE_INDEX` and `chain ... + write --index`) | W05 | A |  | samtools index | `build_bam_index()` |
| doctor (not a Picard tool, [docs/doctor.md](docs/doctor.md): a pre-flight check of one BAM, CRAM or SAM file from its header, end-of-file marker and first 10,000 records; build, read groups, sort order, reference MD5s, a sample sheet row) | W07 | E |  | samtools quickcheck (partial) | `doctor()` |
| CollectExonCoverageMetrics (not a Picard tool, [docs/exon_coverage.md](docs/exon_coverage.md): per exon of a GTF, GFF3, BED12 or BED annotation the mean, median, minimum and maximum depth and the bases at each `MIN_DEPTH`, with the CollectHsMetrics depth; `GENE`, `GENE_LIST`, `TRANSCRIPT`, `CANONICAL`, `FEATURE`; `SUMMARY_OUTPUT` per gene and transcript) | W07 | E |  | mosdepth, samtools bedcov (partial) | `collect_exon_coverage_metrics()` |
| CollectTelomereMetrics (not a Picard tool, [docs/telomere.md](docs/telomere.md): reads with at least 7 copies of TTAGGG or CCCTAA, unmapped reads included, reads of 48 to 52 percent GC, TelSeq's telomere length estimate in kb and a histogram of reads by repeat count; `TELOMERE_REPEAT_THRESHOLD`, `REPEAT`, `COUNT_DUPLICATES`; also a `CollectMultipleMetrics` program) | W08 | E | all four | TelSeq | `collect_telomere_metrics()` |
| CollectIndexDepthMetrics (not a Picard tool, docs/06 section 10: depth from the `.bai` or `.csi` alone, `MAPPED x READ_LENGTH / LENGTH` per reference and per contig group, the X and Y ratios with a sex call, `MT_COPY_NUMBER`; no whole read, a CRAM refused; `READ_LENGTH`, `READ_LENGTH_SAMPLE`) | W08 | E |  | samtools idxstats | `collect_index_depth_metrics()` |
| AddCommentsToBam (one `@CO` line per `COMMENT` after the header's own, the records of the BAM copied byte for byte; `CREATE_INDEX` writes `OUTPUT.bai`; a chain transform) | W09 | B |  | samtools reheader | `add_comments_to_bam()` |
| ReplaceSamHeader (the header of `HEADER`, a SAM, BAM or CRAM, over every record; a `.bam` input keeps each record's reference index, any other its reference name; Picard's sort order checks; a chain transform) | W09 | B |  | samtools reheader | `replace_sam_header()` |
| AddOATag (each record's alignment, `RNAME,POS,STRAND,CIGAR,MAPQ,NM;`, appended to its `OA` tag; `INTERVAL_LIST` limits it to the records over an interval; BAM, SAM text or CRAM out; a chain transform) | W09 | B |  | none | `add_o_a_tag()` |
| CleanSam (an alignment past the end of its reference soft-clipped at its end, the mate's `MC` clipped the same way, MAPQ 0 on unmapped records; SAM, BAM or CRAM in, BAM, SAM text or CRAM out; a chain transform) | W09 | B |  | none | `clean_sam()` |
| SetNmMdAndUqTags (`MD`, `NM` and `UQ` of each mapped record of a coordinate-sorted input against `REFERENCE_SEQUENCE`, as htsjdk computes them; `IS_BISULFITE_SEQUENCE`, `SET_ONLY_UQ`; a chain transform) | W09 | B |  | samtools calmd | `set_nm_md_and_uq_tags()` |
| SetNmAndUqTags (Picard's deprecated name of SetNmMdAndUqTags: the same options and output) | W09 | B |  | samtools calmd | `set_nm_and_uq_tags()` |
| AddOrReplaceReadGroups (every `@RG` line replaced by the one read group `RGID`, `RGLB`, `RGPL`, `RGPU`, `RGSM` and the optional fields give, `RG` set on every record; `RGDT` written in UTC; `SORT_ORDER` sorts when it differs from the input's; a chain transform, a barrier when it sorts) | W10 | B |  | samtools addreplacerg | `add_or_replace_read_groups()` |
| RevertOriginalBaseQualitiesAndAddMateCigar (`QUAL` restored from `OQ`, `MC`, `MQ` and the mate fields set from each mate after a name sort, then `SORT_ORDER`; Picard's early exit for a file in shape; `CREATE_INDEX` and `CREATE_MD5_FILE` on by default; a chain barrier) | W10 | B |  | samtools fixmate (MC only) | `revert_original_base_qualities_and_add_mate_cigar()` |
| RevertSam (every primary record unaligned: `QUAL` from `OQ`, the duplicate flag cleared, reverse-strand reads reverse complemented with `E2`, `SQ`, `OQ`, `U2`, no placement, CIGAR or mate, hard clips from `XB` and `XQ`, the alignment tags cleared; `@HD`, `@RG` and, when alignments are kept, `@SQ` and `@PG`; `SORT_ORDER` default queryname; `SANITIZE` with `KEEP_FIRST_DUPLICATE` and `MAX_DISCARD_FRACTION`; `OUTPUT_BY_READGROUP` with `OUTPUT_MAP`, BAM or SAM text per read group; `SAMPLE_ALIAS`, `LIBRARY_NAME`) | W22 | B |  | none | `revert_sam()` |
| SplitSamByLibrary (one BAM, or SAM text for SAM input, per library into the `OUTPUT` directory, `unknown.bam` for the records without a library; the names htsjdk makes safe; every file renamed into place after the last record, at most 64 open at once; a chain split) | W10 | B |  | samtools split | `split_sam_by_library()` |
| SplitSamByNumberOfReads (the records in file order over files of about one size, `shard_0001.bam` on; `SPLIT_TO_N_FILES` or `SPLIT_TO_N_READS`, a run of one record name never cut; `TOTAL_READS_IN_INPUT`, `OUT_PREFIX`; a chain split) | W10 | B |  | samtools split | `split_sam_by_number_of_reads()` |
| GatherBamFiles (the records of every `INPUT` in order under the first header; BAM inputs block copied as Picard copies them, byte for byte at `COMPRESSION_LEVEL=0`; lists of paths; SAM or CRAM read record by record) | W10 | B |  | samtools cat | `gather_bam_files()` |
| CalculateReadGroupChecksum (the MD5 of the `@RG` records as htsjdk computes it, in `OUTPUT` or `INPUT.read_group_md5`; the header alone is read) | W10 | A |  | none | `calculate_read_group_checksum()` |
| CollectQualityYieldMetricsSNVQ (read, base and Q20/Q30/Q40 totals, and the same for the SNV qualities of the Ultima `qa`, `qc`, `qg` and `qt` tags, three per called base and four per `N`; `ALTERNATE_QUALITY_ATTRIBUTE`, `INCLUDE_BQ_HISTOGRAM`; a chain tap) | W11 | A |  | none | `collect_quality_yield_metrics_s_n_v_q()` |
| CollectQualityYieldMetricsFlow (best effort (tier D): read and flow totals of a flow-based BAM (`PL` `ULTIMA` or `LS454` with `FO`, a signed `tp` on every PF record), `PF_FLOWS`, flows at flow quality 20 and 30 and the yield, from Picard's flow matrix (`t0`, `mc`); `IGNORET0TAG`, `FILLINGVALUE`, `INCLUDE_BQ_HISTOGRAM` with the per-cycle quality statistics; held to Picard on hand-built flow BAMs only; a chain tap) | W34 | D |  | none | `collect_quality_yield_metrics_flow()` |
| CollectUmiPrevalenceMetrics (duplicate sets by their number of distinct `RX` UMIs; Picard's inverted `BQ` filter, `MINIMUM_MQ`, `FILTER_UNPAIRED_READS`; records sorted in duplicate order, spilled to `TMP_DIR`) | W11 | A |  | none | `collect_umi_prevalence_metrics()` |
| CollectRrbsMetrics (bisulfite conversion at CpG and non-CpG Cs against `REFERENCE`: a summary row per unit and a detail row per CpG site under `METRICS_FILE_PREFIX`; `C_QUALITY_THRESHOLD`, `NEXT_BASE_QUALITY_THRESHOLD`, `MINIMUM_READ_LENGTH`, `MAX_MISMATCH_RATE`, `SEQUENCE_NAMES`; a chain tap) | W11 | A | all four | Bismark reports (partial) | `collect_rrbs_metrics()` |
| CreateBafRegressMetricsFile (the text bafRegress prints, one `BafRegressMetrics` row per sample, in `OUTPUT.bafregress_metrics`) | W11 | A |  | none | `create_baf_regress_metrics_file()` |
| CreateVerifyIDIntensityContaminationMetricsFile (the text VerifyIDIntensity prints, one `VerifyIDIntensityContaminationMetrics` row per result, in `OUTPUT.verifyidintensity_metrics`) | W11 | A |  | none | `create_verify_i_d_intensity_contamination_metrics_file()` |
| CollectArraysVariantCallingMetrics (an arrays VCF as GtcToVcf writes it, with its `.tbi` or `.idx`; `DBSNP`, `CALL_RATE_PF_THRESHOLD`, `SEQUENCE_DICTIONARY`; the per-sample detail, summary and control-code files) | W11 | A |  | none | `collect_arrays_variant_calling_metrics()` |
| IntervalListTools (every `ACTION`, `PADDING`, `UNIQUE`, `SORT`, `INVERT`, `BREAK_BANDS_AT_MULTIPLES_OF`, `COMMENT`; the five `SUBDIVISION_MODE` scatters into `OUTPUT/temp_NNNN_of_N/scattered.interval_list`, renamed into place as one set; `OUTPUT_VALUE`, `COUNT_OUTPUT`; the `@PG` line holds Picard's command line) | W12 | A |  | bedtools | `interval_list_tools()` |
| IntervalListToBed (one BED line per interval: start less 1, name, `SCORE`, strand; `SORT`; read as Picard's feature reader reads the list) | W12 | A |  | bedtools (partial) | `interval_list_to_bed()` |
| VcfToIntervalList (the `##contig` lines as `@SQ`, one interval per record from `POS` to `END`, neighbours that overlap or abut merged; `INCLUDE_FILTERED`, `VARIANT_ID_METHOD`; plain or gzip VCF) | W12 | A |  | bcftools query plus BedToIntervalList | `vcf_to_interval_list()` |
| ScatterIntervalsByNs (the reference as an interval list of `ACGTmer` and `Nmer` runs, `N`, `n` and `.` as N; `MAX_TO_MERGE`, `OUTPUT_TYPE`; the FASTA read through its `.fai` and `.dict` 1 MiB at a time) | W12 | A |  | bedtools | `scatter_intervals_by_ns()` |
| NonNFastaSize (the bases of a FASTA that are not `N` or `n`, inside `INTERVALS` when given; the number and a line end) | W12 | A |  | seqkit stats | `non_n_fasta_size()` |
| ExtractSequences (the bases of each interval of `INTERVAL_LIST` from `REFERENCE_SEQUENCE` as a FASTA record named by the interval, in file order, a negative-strand interval reverse-complemented (ACGT only), wrapped every `LINE_LENGTH` bases; not a chain step) | W19 | A |  | samtools faidx | `extract_sequences()` |
| NormalizeFasta (a FASTA rewritten in lines of `LINE_LENGTH` bases, case kept; `TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE`, through the `.fai` when there is one; a `.dict` beside it sets each sequence's length as Picard reads it; gzip output by name) | W19 | A |  | seqkit seq -w | `normalize_fasta()` |
| MergeSamFiles (the records of every `INPUT` under one merged header, read group and program IDs that collide renamed; `SORT_ORDER` merged or sorted, `MERGE_SEQUENCE_DICTIONARIES`, `COMMENT`, `INTERVALS`) | W13 | B |  | samtools merge | `merge_sam_files()` |
| ReorderSam (the records under the dictionary of `SEQUENCE_DICTIONARY`, contigs matched by name, records on a contig it lacks made unplaced with `ALLOW_INCOMPLETE_DICT_CONCORDANCE`, sorted again; a chain barrier) | W13 | B |  | none | `reorder_sam()` |
| FixMateInformation (the mate fields, `MQ`, `MC` and `TLEN` of each pair set from its mate after a name sort, then `SORT_ORDER`; several `INPUT`s merged with ID collisions renamed; `ADD_MATE_CIGAR`, `IGNORE_MISSING_MATES`, `ASSUME_SORTED`; without `OUTPUT` the input BAM rewritten in place; a chain barrier) | W13 | B |  | samtools fixmate -m | `fix_mate_information()` |
| FilterSamReads (the records a `FILTER` keeps: aligned or unmapped, pairs of a queryname input together; names of `READ_LIST_FILE`; string values of `TAG`; pairs with an end over `INTERVAL_LIST`; `WRITE_READS_FILES`; `includeJavascript` and `JAVASCRIPT_FILE` refused; a chain transform, a barrier when it sorts) | W13 | B |  | samtools view | `filter_sam_reads()` |
| DownsampleSam (the records of a random part of the templates, a read name's records kept or dropped together; `STRATEGY` ConstantMemory, HighAccuracy or Chained, `PROBABILITY`, `RANDOM_SEED` changed as Picard changes it after an earlier run, `ACCURACY`; `METRICS_FILE` the QualityYieldMetrics of the records kept; a chain transform) | W13 | B |  | samtools view -s | `downsample_sam()` |
| PositionBasedDownsampleSam (the records whose read name places them in a circle of area `FRACTION` on each tile; two reads of the input; `REMOVE_DUPLICATE_INFORMATION`, `READ_NAME_REGEX`, `STOP_AFTER`, `ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS`) | W13 | B |  | none | `position_based_downsample_sam()` |
| SamFormatConverter (every record of a SAM, BAM or CRAM unchanged, as SAM text for an `OUTPUT` ending in `.sam`, a CRAM for `.cram` with `R=`, a BAM for any other name; the header as read, no `@PG` added; `CREATE_INDEX`, `CREATE_MD5_FILE`, `COMPRESSION_LEVEL`; not a chain step: `write` converts) | W15 | B |  | samtools view | `sam_format_converter()` |
| CompareSAMs (two SAM, BAM or CRAM files as Picard's two positional arguments; `LENIENT_HEADER`, `LENIENT_DUP`, `LENIENT_LOW_MQ_ALIGNMENT`, `LENIENT_UNKNOWN_MQ_ALIGNMENT`, `LOW_MQ_THRESHOLD`, `COMPARE_MQ`; Picard's standard output and exit code, the `SamComparisonMetric` file) | W15 | A |  | none | `compare_s_a_ms()` |
| CheckTerminatorBlock (`HAS_TERMINATOR_BLOCK`, `HAS_HEALTHY_LAST_BLOCK` or `DEFECTIVE` from the last 64 KiB of a BGZF file; exit 100 on `DEFECTIVE`) | W15 | A |  | noodles-bgzf, samtools quickcheck | `check_terminator_block()` |
| ValidateSamFile (a SAM, BAM or CRAM checked as Picard 3.5.0 checks it: header, read groups, records, flags, CIGARs, mates, sort order, tags, `REFERENCE_SEQUENCE` and the NM tags, and the `.bai` or `.csi` beside a BAM; `MODE` VERBOSE or SUMMARY, `MAX_OUTPUT`, `IGNORE`, `IGNORE_WARNINGS`, `SKIP_MATE_VALIDATION`, `VALIDATE_INDEX`, `INDEX_VALIDATION_STRINGENCY`, `IS_BISULFITE_SEQUENCED`; Picard's report and exit code 0 to 3, 255 when Picard throws; not a chain step) | W29-W31 | A |  | samtools quickcheck (partial) | `validate_sam_file()` |
| CollectSamErrorMetrics (base error rates against the reference, one file per `ERROR_METRICS` directive: `ERROR`, `OVERLAPPING_ERROR` or `INDEL_ERROR` under any of Picard's 32 stratifiers, the 26 defaults without one; `VCF`, `INTERVALS`, `MIN_MAPPING_Q`, `MIN_BASE_Q`, `PRIOR_Q`, `MAX_LOCI`, `LONG_HOMOPOLYMER`, `LOCATION_BIN_SIZE`, `PROBABILITY`, `FILE_EXTENSION`; rows in Java key order; a materialized chain step) | W32-W33 | A |  | none | `collect_sam_error_metrics()` |
| SplitVcfs (the SNP records of a VCF to `SNP_OUTPUT`, its indel records to `INDEL_OUTPUT`, both under the input header; `STRICT` fails on any other type, false drops it; `SEQUENCE_DICTIONARY`, `CREATE_INDEX` (a `.tbi` beside a `.vcf.gz`); a split step of a VCF chain) | W16 | B |  | bcftools view -v | `split_vcfs()` |
| MakeSitesOnlyVcf (every record of a VCF without its genotypes, or with those of `SAMPLE` only, the site columns and `INFO` as read; `CREATE_INDEX`; a transform of a VCF chain) | W16 | B |  | bcftools view -G | `make_sites_only_vcf()` |
| RenameSampleInVcf (a one-sample VCF written with a new sample column, the records as read; an input with no sample gets `GT ./.`; `OLD_SAMPLE_NAME`, `CREATE_INDEX` default false; a transform of a VCF chain) | W17 | B |  | bcftools reheader -s | `rename_sample_in_vcf()` |
| UpdateVcfSequenceDictionary (every record of a VCF under the `##contig` lines of `SEQUENCE_DICTIONARY`: a `.dict`, FASTA, SAM, BAM, CRAM, VCF or interval list; `CREATE_INDEX` default false; a transform of a VCF chain) | W17 | B |  | bcftools reheader | `update_vcf_sequence_dictionary()` |
| FilterVcf (every record of a VCF kept, its `FILTER` set from `MIN_AB`, `MAX_FS` and `MIN_QD`, each genotype filtered `LowGQ` or `LowDP` in `FT` by `MIN_GQ` and `MIN_DP`, `AllGtsFiltered`; `CREATE_INDEX`; `JAVASCRIPT_FILE` refused; a transform of a VCF chain) | W17 | B |  | bcftools filter | `filter_vcf()` |
| MakeVcfSampleNameMap (one line per input VCF: the input as given, a tab, its one sample, in Picard's order; not a chain step) | W16 | A |  | bcftools query -l | `make_vcf_sample_name_map()` |
| FixVcfHeader (every record of a VCF under the header of `HEADER`, or under its own header with a line added for each `FILTER`, `INFO` and `FORMAT` key it lacks (`CHECK_FIRST_N_RECORDS`); `ENFORCE_SAME_SAMPLES`; always a `.tbi` or `.idx`; a transform of a VCF chain with `HEADER`) | W17 | B |  | bcftools reheader | `fix_vcf_header()` |
| CombineGenotypingArrayVcfs (arrays VCFs of one site list and different samples, read in lock step: the headers merged less the sample-specific lines, the samples of each input sorted, the genotypes pooled with `AC`, `AF` and `AN` counted anew, `FORMAT` written anew; Picard's site and `INFO` checks; always a `.tbi` or `.idx`; a list file of paths; not a chain step) | W18 | B |  | bcftools merge | `combine_genotyping_array_vcfs()` |
| GatherVcfs (the records of several VCFs, in the order given or by first record with `REORDER_INPUT_BY_FIRST_VARIANT`, under the header of the first: contigs, samples and first records checked; BGZF blocks copied when every name is block-compressed, else every record written again with `COMMENT`, `CREATE_INDEX` (a `.tbi` or `.idx`); a list file of paths; not a chain step) | W17 | B |  | bcftools concat | `gather_vcfs()` |
| LiftoverVcf (the records of a VCF lifted over a UCSC chain onto `REFERENCE_SEQUENCE`: both strands, minus-strand alleles reverse-complemented and indels left-aligned, `REF` checked against the target, `RECOVER_SWAPPED_REF_ALT` with `TAGS_TO_REVERSE` and `TAGS_TO_DROP`, `WRITE_ORIGINAL_POSITION`, `WRITE_ORIGINAL_ALLELES`, `LIFTOVER_MIN_MATCH`; sorted by the target dictionary with a `.tbi` or `.idx`, or `DISABLE_SORT`; `REJECT` with each reason as a filter; a transform of a VCF chain) | W19 | B |  | CrossMap | `liftover_vcf()` |
| VcfFormatConverter (every record of a VCF, bgzip VCF or BCF 2.1 written in the format of `OUTPUT`'s name: `.bcf` a BCF as htsjdk writes it, `.vcf` and `.vcf.gz` VCF text, `x.bcf.gz` too; `REQUIRE_INDEX` by the index file's existence, `CREATE_INDEX` an `.idx` or `.tbi`; not a chain step: `write r.bcf` does it) | W20 | A |  | bcftools view | `vcf_format_converter()` |
| SortVcf (the records of one or more VCFs sorted by contig and position, records of one place in Picard's order, under the merged header with the samples sorted; `SEQUENCE_DICTIONARY` for an input without `##contig` lines, `MAX_RECORDS_IN_RAM`, `CREATE_INDEX` (a `.tbi` or `.idx`); a transform of a VCF chain on one input) | W18 | B |  | bcftools sort | `sort_vcf()` |
| MergeVcfs (the records of several sorted VCFs merged by contig and start under the merged header: `smartMergeHeaders`, sorted sample columns, a `SEQUENCE_DICTIONARY` for inputs without `##contig` lines, `COMMENT`, `CREATE_INDEX` (a `.tbi` or `.idx`); a list file of paths; not a chain step) | W18 | B |  | bcftools merge | `merge_vcfs()` |
| FindMendelianViolations (per trio of a PED file, the variant sites where it was judged and the Mendelian violations by type: diploid de novo, hom-var parents and het offspring, hom-ref and hom-var parents and hom offspring, hom and het parents and hom offspring, haploid de novo and other on X and Y, other; `MIN_GQ`, `MIN_DP`, `MIN_HET_FRACTION`, `SKIP_CHROMS`, `MALE_CHROMS`, `FEMALE_CHROMS`, `PSEUDO_AUTOSOMAL_REGIONS`, `TAB_MODE`; `VCF_DIR` one VCF of violations per family; no index needed; a tap of a VCF chain) | W18 | A |  | bcftools +mendelian2 (partial) | `find_mendelian_violations()` |
| MergePedIntoVcf (a single-sample arrays VCF with each genotype replaced by the zCall alleles of a one-line `PED_FILE` over its `MAP_FILE`: `GT` and `GTZ` the zCall alleles, `GTA` the original genotype, `AN`, `AC`, `AF` recomputed, `zthresh_X` and `zthresh_Y` from `ZCALL_THRESHOLDS_FILE`; `##zcallVersion`, `##zcallThresholds` and the four header lines added unless held; always a `.tbi` or `.idx`; a transform of a VCF chain) | W18 | B |  | bcftools | `merge_ped_into_vcf()` |
| LiftOverIntervalList (each interval of a list lifted through a UCSC chain file: one chain holding `MIN_LIFTOVER_PCT` of its bases, the span over the gaps, strand flipped on a minus chain; `OUTPUT` sorted under the dictionary of `SEQUENCE_DICTIONARY`, `REJECT` in input order; Picard's log lines; exit 1 when any interval was rejected) | W19 | A |  | UCSC liftOver, CrossMap | `lift_over_interval_list()` |
| SortGff (the features of a GFF3 sorted by contig (`SEQUENCE_DICTIONARY` order, else by name) and start, ties in Picard's order, after its comments and sequence regions, with `###` where no later feature links to an earlier one; `nRecordsInMemory` with Picard's write-and-read-back past it; not a chain step) | W19 | A |  | gff3sort | `sort_gff()` |
| FastqToSam (a FASTQ, or two of a pair, as unaligned records: `@HD`, one `@RG` from the read group options, `@CO` lines; names cut at the first space without `/1` and `/2`, flags 4 or 77 and 141; qualities as `QUALITY_FORMAT` or as htsjdk detects them; `USE_SEQUENTIAL_FASTQS`; sorted as `SORT_ORDER`; BAM, SAM text or CRAM out; gzip input by its first bytes) | W22 | B |  | samtools import, fgbio | `fastq_to_sam()` |
| SamToFastq (the reads of a SAM, BAM or CRAM as FASTQ: first ends and single reads to `FASTQ`, second ends to `SECOND_END_FASTQ` as `/1` and `/2`, a pair written when its second record comes, reads not flagged paired to `UNPAIRED_FASTQ`; or `OUTPUT_PER_RG` files per read group; clipping, trims, `QUALITY`, `RE_REVERSE`, `INTERLEAVE`; `.gz` names gzip; the files renamed into place together, none after a failure; not a chain step yet) | W22 | B |  | samtools fastq | `sam_to_fastq()` |
| SamToFastqWithTags (the files of SamToFastq and one FASTQ per `SEQUENCE_TAG_GROUP`: the values of its tags joined by `TAG_GROUP_SEPERATOR` as bases, those of `QUALITY_TAG_GROUP` or `~` as qualities; not a chain step yet) | W22 | B |  | samtools fastq -T | `sam_to_fastq_with_tags()` |
| BaitDesigner (baits for hybrid selection over the targets of an interval list against the reference, into `OUTPUT_DIRECTORY` (default `DESIGN_NAME`): `.targets.interval_list`, `.baits.interval_list`, `.design_parameters.txt`, `.design.fasta`, `.poolN.design.fasta` and `.txt`; `DESIGN_STRATEGY` `FixedOffset`, `CenteredConstrained` or `Simple`, `PADDING`, `MERGE_NEARBY_TARGETS`, `REPEAT_TOLERANCE`, `POOL_SIZE`, `FILL_POOLS`, the primers; every file renamed into place as one set; not a chain step) | W34 | A |  | none | `bait_designer()` |
| CollectIlluminaLaneMetrics (the cluster density per lane and the median phasing and prephasing of the first and second template read per lane, from an Illumina run folder's `InterOp/TileMetricsOut.bin` (version 2 or 3) and, for version 3, its `EmpiricalPhasingMetricsOut.bin` files: `PREFIX.illumina_lane_metrics` and `PREFIX.illumina_phasing_metrics` in `OUTPUT_DIRECTORY`; `READ_STRUCTURE` or `RunInfo.xml`; `FILE_EXTENSION` with no dot; not a chain step) | W35 | A |  | Illumina InterOp | `collect_illumina_lane_metrics()` |
| CheckIlluminaDirectory (the files of an Illumina `BaseCalls` directory for each of `LANES`: BCL, filter and position files of every expected tile and cycle, or the CBCL headers against their sizes; Picard's log lines; `./errors.count` and exit 1 on a failed check; `FAKE_FILES` and `LINK_LOCS` true refused; not a chain step) | W35 | A |  | none | `check_illumina_directory()` |
| CollectHiSeqXPfFailMetrics (the clusters of one lane of an Illumina `BaseCalls` directory that failed the filter, read 0 of `24T` classified as EMPTY, POLYCLONAL, MISALIGNED or UNKNOWN: `OUTPUT.pffail_summary_metrics` (the `All` row, then each tile) and, with `PROB_EXPLICIT_READS` above 0, `OUTPUT.pffail_detailed_metrics`; BCL with EAMSS, or CBCL; seeded sampling between 0 and 1 (best effort); exit 4 when a tile fails; not a chain step) | W35 | A |  | none | `collect_hi_seq_x_pf_fail_metrics()` |
| ExtractIlluminaBarcodes (the barcode reads of every cluster of the given lanes of an Illumina `BaseCalls` directory matched against `BARCODE` or `BARCODE_FILE` by Picard's matcher (HAMMING, LENIENT_HAMMING, FREE): one `s_<lane>_<tile>_barcode.txt[.gz]` per tile in `OUTPUT_DIR` and the `BarcodeMetric` rows in `METRICS_FILE`; BCL with EAMSS, or CBCL; earlier lanes counted again as in Picard; exit 4 when a tile fails, no file on a failure; not a chain step) | W36 | A |  | bcl-convert | `extract_illumina_barcodes()` |
| CollectIlluminaBasecallingMetrics (clusters, PF clusters, reads and bases of one lane of an Illumina `BaseCalls` directory per barcode of the `s_<lane>_<tile>_barcode.txt` files (with `INPUT`, the barcode list) and for the lane, with per-tile means and SDs; a BCL lane reads no BCL; `OUTPUT` defaults to `BASECALLS_DIR/LANE<lane>_basecalling_metrics` on the Picard face; not a chain step) | W36 | A |  | bcl-convert reports | `collect_illumina_basecalling_metrics()` |
| IlluminaBasecallsToFastq (converts one or more lanes of an Illumina `BaseCalls` directory (BCL or CBCL) into per-read FASTQ files (`{prefix}.{n}.fastq[.gz]`, `.barcode_{n}`, `.index_{n}`) with CASAVA 1.8 or Illumina read names, quality and adapter trimming, per-tile read-name sorting, `MULTIPLEX_PARAMS` demultiplexing, optional `MATCH_BARCODES_INLINE` with `METRICS_FILE` and `.md5`; bounded open files, atomic commit; not a chain step) | W37 | A |  | bcl-convert | `illumina_basecalls_to_fastq()` |
| IlluminaBasecallsToSam (converts one or more lanes of an Illumina `BaseCalls` directory (BCL or CBCL) into unaligned SAM, BAM or CRAM files for `OUTPUT` or demultiplexed via `LIBRARY_PARAMS`/`BARCODE_PARAMS`, with `@RG` headers, `XN:i:1` Solexa noise filter, `BC`/`QT`/`RX`/`QX`/per-index tags, `XT` adapter marks, `PROCESS_SINGLE_TILE`, and optional `MATCH_BARCODES_INLINE` with `METRICS_FILE`; bounded open files, atomic commit; not a chain step) | W37 | A |  | bcl-convert | `illumina_basecalls_to_sam()` |
| BpmToNormalizationManifestCsv (converts an Illumina Bead Pool Manifest (`.bpm`) and cluster file (`.egt`) into a normalization manifest (`.bpm.csv`) with GenTrain scores and normalization IDs; best effort, tier D; not a chain step) | W38 | D |  | none | `bpm_to_normalization_manifest_csv()` |
| CompareGtcFiles (compares two Illumina `.gtc` files on the same `.bpm` chip manifest, ignoring dates and sample metadata and comparing float arrays truncated to 3 decimal places; exits 1 when they differ; best effort, tier D; not a chain step) | W38 | D |  | none | `compare_gtc_files()` |
| CreateExtendedIlluminaManifest (creates a Build 37 extended Illumina manifest (`.extended.csv`), summary report, and optional bad-assays file from a standard Illumina text manifest (`.csv`), optional `.egt` for duplicate flagging, optional dbSNP VCF, and optional liftover chains; best effort, tier D; not a chain step) | W38 | D |  | none | `create_extended_illumina_manifest()` |
| GtcToVcf (converts an Illumina `.gtc` file into a coordinate-sorted, indexed `.vcf`, `.vcf.gz`, or `.bcf` using an extended manifest, `.egt`, `.bpm`, and GRCh37 reference FASTA, with polar-to-Euclidean cluster statistics, 23 control-probe headers, corrected `gtcCallRate`, and `DUPE`/`TRIALLELIC`/`ZEROED_OUT_ASSAY` filters; best effort, tier D; not a chain step) | W39 | D |  | bcftools +gtc2vcf | `gtc_to_vcf()` |
| VcfToAdpc (converts one or more genotyping-array VCFs into an Illumina `.adpc.bin` binary intensity file, `SAMPLES_FILE`, and `NUM_MARKERS_FILE` atomically; tier A byte-equal on Picard fixtures; not a chain step) | W39 | A |  | none | `vcf_to_adpc()` |
| CollectFastqMetrics (not a Picard tool: single-pass FASTQ QC without alignment — yield, Q20/Q30, GC/N content, per-cycle quality and base composition, FastQC cumulative adapter content by cycle, bounded overrepresented sequences capped at 100,000 prefixes, and per-tile Illumina quality drops; preset `fastq`) | W41 | E |  | FastQC, fastp | `collect_fastq_metrics()` |
| CollectVariantQcMetrics (not a Picard tool: single-pass VCF/BCF quality control whose site and per-sample counts match `bcftools stats` `SN`, `TSTV`, `IDD`, and `PSC` exactly, plus per-sample `MEAN_GQ` and `HET_HOMVAR_RATIO`) | W42 | E |  | bcftools stats | `collect_variant_qc_metrics()` |
| CollectStratifiedConcordanceMetrics (not a Picard tool: truth-vs-call VCF benchmarking stratified by SNP/indel and indel size bins after Tan et al. 2015 parsimonious left-alignment against `-R`, optional confident-region BED filtering, and diploid haplotype variant-path matching via `MATCH_MODE=HAPLOTYPE`) | W42, W47 | E |  | hap.py, rtg vcfeval | `collect_stratified_concordance_metrics()` |
| CollectIdentityMetrics (not a Picard tool: single-pass sample SNP identity over common autosomal sites, portable `SiteCounts` sketch writer, optional pairwise IBS0/IBS2/LOD comparison) | W43 | E |  | somalier | `collect_identity_metrics()` |
| CollectContaminationMetrics (not a Picard tool: VerifyBamID-model MLE DNA contamination `FREEMIX` with Fisher SE and `INCOMPLETE` below `MIN_SITES`, default 5,000) | W43 | E |  | VerifyBamID2 | `collect_contamination_metrics()` |
| CollectRelatednessMetrics (not a Picard tool: pairwise KING-robust relatedness, IBS0/IBS1/IBS2, concordance, and identity LOD across explicit `SiteCounts` sketch files only) | W44 | E |  | somalier | `collect_relatedness_metrics()` |
| CollectFragmentMetrics (not a Picard tool: cfDNA fragmentomics reusing `CollectInsertSizeMetrics` FR histogram, short/mononucleosome/dinucleosome ratios, and 5' 4-mer end-motif diversity) | W44 | E |  | FinaleMe, Picard InsertSize | `collect_fragment_metrics()` |
| BamToBfq (the reads of a SAM, BAM or CRAM as binary fastq into the `ANALYSIS_DIR` directory: `PREFIX.CHUNK.END.bfq`, each one gzip member of records (name with `/1` or `/2`, base count, one byte per base, `base << 6 \| quality`); `CLIP_ADAPTERS` from `XT`, `READS_TO_ALIGN`, `READ_CHUNK_SIZE`; every file renamed into place as one set; not a chain step) | W22 | B |  | none | `bam_to_bfq()` |
| MarkIlluminaAdapters (each read's `XT:i`, the 1-based position of the first adapter base in sequencing order, by Picard's `ClippingUtility` and `AdapterMarker`: the 9 `ADAPTERS` values and a custom 5'/3' pair, truncation, pruning to the most frequent pairs; pairs adjacent in a queryname input; `METRICS` the `clipped_bases` histogram; `OUTPUT` optional; a chain transform, stream `adapters`) | W23 | B |  | fastp, cutadapt | `mark_illumina_adapters()` |
| MergeBamAlignment (the reads of `UNMAPPED_BAM` with the alignments of `ALIGNED_BAM`, or of `READ1_ALIGNED_BAM` and `READ2_ALIGNED_BAM`, matched by name: the aligner's tags that are not reserved, the reverse complement on the reverse strand, the primary hit by `PRIMARY_ALIGNMENT_STRATEGY`, soft clips for trims, the `XT` adapter clip, the overlap clip (`HARD_CLIP_OVERLAPPING_READS` with `XB` and `XQ`), mate fields, proper pairs, contaminants by `UNMAPPED_READ_STRATEGY`; an aligned input out of query-name order sorted and walked again; coordinate output with `NM`, `MD` and `UQ` from `R`, which needs its `.dict` and `.fai`; not a chain step) | W23 | B |  | fgbio ZipperBams | `merge_bam_alignment()` |
| MarkDuplicatesWithMateCigar (one pass over a coordinate-sorted input: each end decided at its own unclipped 5' position with its mate's from `MC`, scored by `TOTAL_MAPPED_REFERENCE_LENGTH` with the mate's length or `RANDOM`; records without `MC` passed through; `MINIMUM_DISTANCE` window, held records spilled past `MAX_RECORDS_IN_RAM`; a `@PG` per leaf of the input's `@PG` chains; SAM, BAM or CRAM by the name of `OUTPUT`; a chain transform, stream `marked`) | W24 | B |  | none | `mark_duplicates_with_mate_cigar()` |
| SimpleMarkDuplicatesWithMateCigar (every record sorted in htsjdk's duplicate order, scored by `SUM_OF_BASE_QUALITIES` (default), `TOTAL_MAPPED_REFERENCE_LENGTH` or `RANDOM`, cut into duplicate sets and flagged set by set, then sorted back to coordinate order; unmapped and secondary records keep their input duplicate flag; optical duplicates per set; no `@PG` line, `PG` tags removed unless `PROGRAM_RECORD_ID=null`; SAM, BAM or CRAM by the name of `OUTPUT`; a chain barrier, stream `marked`) | W24 | B |  | none | `simple_mark_duplicates_with_mate_cigar()` |
| UmiAwareMarkDuplicatesWithMateCigar (SimpleMarkDuplicatesWithMateCigar with each duplicate set cut into UMI families: `RX` by default on every record, UMIs joined at Hamming distance `MAX_EDIT_DISTANCE_TO_JOIN` (default 1), each family flagged as its own set; `MOLECULAR_IDENTIFIER_TAG` gets `contig:position/UMI`, `/A` or `/B` under `DUPLEX_UMI`; `UMI_METRICS_FILE` the `UmiMetrics` rows per library; a chain barrier, stream `marked`) | W25 | B |  | fgbio, UMI-tools (partial) | `umi_aware_mark_duplicates_with_mate_cigar()` |
| CollectIndependentReplicateMetrics (the rate of independent replicates among reads that look like duplicates, from sets of two and three over the VCF's heterozygous SNP sites; UMI agreement, the allele-balance histogram, `MATRIX_OUTPUT` the UMI confusion matrix; an index beside the input, as Picard queries it; a chain tap; Picard marks it experimental) | W25 | A |  | none | `collect_independent_replicate_metrics()` |
| ConvertHaplotypeDatabaseToVcf (a haplotype map, text or VCF form, written as Picard's VCF form against `REFERENCE_SEQUENCE`: one record per SNP, ALT the allele that matches the reference, blocks of two SNPs or more phased with `PS`; an `.idx` beside a `.vcf` (from the reference's `.dict`), a `.tbi` beside a `.vcf.gz`; a `.bcf` refused; not a chain step) | W26 | A |  | none | `convert_haplotype_database_to_vcf()` |
| LiftOverHaplotypeMap (a haplotype map, text or VCF form, lifted SNP by SNP through a UCSC chain file onto the dictionary of `SEQUENCE_DICTIONARY` and written as the text form: alleles, MAF and panels kept, each block's anchor its lowest lifted SNP; a `.gz` name written block-compressed; exit 101 once `OUTPUT` is written when a SNP did not lift; not a chain step) | W26 | A |  | none | `lift_over_haplotype_map()` |
| CheckFingerprint (the identity check of a SAM, BAM or CRAM, read group by read group, or of one VCF sample, against the expected sample of `GENOTYPES` over the haplotype blocks of `HAPLOTYPE_MAP`: `FingerprintingSummaryMetrics` with the LOD of the expected sample and `FingerprintingDetailMetrics` per block, under the prefix `OUTPUT` or `SUMMARY_OUTPUT` and `DETAIL_OUTPUT`; exit 1 with no file when the expected sample is missing, 2 after both files when every LOD is 0; a chain tap whose exit code is the chain's) | W26 | C |  | none | `check_fingerprint()` |
| CrosscheckFingerprints (the identity crosscheck of every read group of SAM, BAM and CRAM files and every sample of VCFs over the haplotype blocks of `HAPLOTYPE_MAP`, grouped by `CROSSCHECK_BY` (`READGROUP`, `LIBRARY`, `SAMPLE`, `FILE`): one `CrosscheckMetric` row per pair with the LOD and the two tumor-aware LODs, against `SECOND_INPUT` by sample or all against all, the LODs as a matrix in `MATRIX_OUTPUT`; exit 1 with no file when every LOD is 0, 1 after the files when a pair did not relate as expected; a chain tap on one BAM stream) | W27 | C |  | NGSCheckMate, somalier (different method) | `crosscheck_fingerprints()` |
| CrosscheckReadGroupFingerprints (Picard's deprecated subclass of CrosscheckFingerprints: read groups crosschecked by default; with `CROSSCHECK_SAMPLES` or `CROSSCHECK_LIBRARIES` the sample or library LOD matrix is the `OUTPUT` file and no metrics file is written; `EXPECT_ALL_READ_GROUPS_TO_MATCH`; refuses `CROSSCHECK_BY`, `MATRIX_OUTPUT` and `SECOND_INPUT`; a chain tap on one BAM stream) | W27 | C |  | CrosscheckFingerprints | `crosscheck_read_group_fingerprints()` |
| ClusterCrosscheckMetrics (the groups of a CrosscheckFingerprints metrics file clustered by the pairs with `LOD_SCORE` above `LOD_THRESHOLD`: every input row whose two groups share a cluster, with `CLUSTER` and `CLUSTER_SIZE`, in Picard's order; `OUTPUT` required; not a chain step) | W27 | A |  | none | `cluster_crosscheck_metrics()` |
| ExtractFingerprint (the fingerprint of the one sample of a SAM, BAM or CRAM over the haplotype blocks of `HAPLOTYPE_MAP` as a VCF: one record per block (every SNP with `EXTRACT_NON_REPRESENTATIVES_TOO`) with `AD`, `DP` and `PL`, the contaminated person's genotype likelihoods at the contamination `CONTAMINATION` (the contaminant's with `EXTRACT_CONTAMINATION`); at most `LOCUS_MAX_READS` bases per locus drawn from `java.util.Random(42)` as Picard draws them; an `.idx` beside a `.vcf`, a `.tbi` beside a `.vcf.gz`; the writer failures Picard logs and exits 0 on refused before the read; a chain tap on a BAM stream that needs the chain's `-R`) | W28 | C |  | none | `extract_fingerprint()` |
| IdentifyContaminant (ExtractFingerprint for the contaminant: `EXTRACT_CONTAMINATED` in place of `EXTRACT_CONTAMINATION`, `LOCUS_MAX_READS` 200, sample `<SM>-contaminant`; a CRAM `INPUT` refused, where Picard fails without its reference; a chain tap on a BAM stream that needs the chain's `-R`) | W28 | C |  | VerifyBamID | `identify_contaminant()` |
| CalculateFingerprintMetrics (statistics of each fingerprint on its own over the haplotype blocks of `HAPLOTYPE_MAP`, grouped by `CALCULATE_BY` (`READGROUP`, `LIBRARY`, `SAMPLE`, `FILE`): one `FingerprintMetrics` row per group with the genotype counts against the map's expectation as chi-squared p-values and cross entropies, `LOD_SELF_CHECK` and `DISCRIMINATORY_POWER` from 100 permutations drawn from `MersenneTwister(42)` as Picard draws them; SAM, BAM and VCF inputs, a CRAM refused; a chain tap on one BAM stream) | W28 | C |  | none | `calculate_fingerprint_metrics()` |
| the first four in one pass | | |  | | `collect()` |
| CRAM input (3.0, 3.1) for every tool above that reads a BAM, with `R=` the reference | | |  | | `reference_sequence=` |
| CRAM output (3.0) for an `OUTPUT` ending in `.cram`, with `R=` the reference: SortSam, MarkDuplicates, the record-editing tools that rewrite their records, and the chain `write` step with `-R` | | |  | | `reference_sequence=` |
| SAM text input (plain, bgzip or gzip) for every tool above that reads a BAM, checked as htsjdk checks it at `VALIDATION_STRINGENCY` | | |  | | `validation_stringency=` |

Levels are `METRIC_ACCUMULATION_LEVEL`: `ALL_READS`, `SAMPLE`, `LIBRARY`, `READ_GROUP`.
A CRAM is told by its magic bytes, not its name, and gives the same files as the BAM of the
same data: `bammetrics CollectQualityYieldMetrics I=sample.cram O=out.txt R=ref.fa`.
A BCF 2.1 is told the same way: every VCF tool reads one, and every tool that writes a VCF
writes a BCF for an `OUTPUT` ending `.bcf`, byte for byte Picard's. `MakeVcfSampleNameMap`
fails on a BCF, and a BCF 2.2 or a BGZF BCF (bcftools output) fails, as in Picard.
The capture tools complete only when at most the last unit in file order has a counted
base, as Picard 3.5.0 does; see KNOWN_DIFFERENCES.md.
Every tool also has a Python function named after the Picard class in snake case, taking
Picard's options as keywords. All 121 Picard 3.5.0 tools are implemented and verified (since 1.0.0), plus 15 beyond-Picard registry tools and `doctor`: 136 registry tools. Tier counts of the table above: 68 A, 42 B, 6 C, 5 D, 16 E (15 registry tools and `doctor`); `registration::readme_tier_counts_match_the_table` recounts them. Oracle tiers: **A** byte-identical after header lines, **B** decoded record-by-record equal (BAM/CRAM/VCF/FASTQ.gz), **C** seeded synthetic within documented tolerance, **D** best effort without real instrument data, **E** beyond-Picard planted truth / named oracle. See [docs/04_picard_parity_plan.md](docs/04_picard_parity_plan.md) and [KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md).

## Speed

4,039,148 records, 2x150 pairs, Mac Studio, 20 cores. Picard 3.5.0 against BAMmetrics.

| run | Picard | BAMmetrics | speed-up |
|---|---:|---:|---:|
| CollectAlignmentSummaryMetrics with reference | 12.1 s | 4.1 s | 2.9x |
| CollectHsMetrics | 32.4 s | 2.7 s | 12.1x |
| CollectInsertSizeMetrics | 3.9 s | 0.4 s | 10.0x |
| five metrics in one `collect` pass | 83.5 s | 5.8 s | 14.4x |

Picard's peak memory is its JVM heap, 460 to 970 MB. BAMmetrics stays under 75 MB.
Method and all rows: [docs/benchmarks.md](docs/benchmarks.md).

## Verify

```bash
make corpus reference-metrics concordance   # needs samtools, bwa, picard 3.5.0, uv
make python-test
make fuzz SEED=1 N=200                      # random BAMs through both tools, failures shrunk
```

The corpus is synthetic and seeded; no patient data is in the repository. The generator,
the cases and the comparison rules are in [docs/concordance.md](docs/concordance.md).

## Layout

```
crates/core   bammetrics-core: the metrics library
crates/verdict, crates/report   presets and verdicts; the HTML pages and the index
crates/formats   one typed table per metrics class; JSON, CSV, Markdown, JUnit, MultiQC, Parquet, XLSX, DOCX, SQL
crates/cli    the bammetrics command
crates/py     the bammetrics Python module (PyO3)
crates/embed  libbammetrics, the C library (JSON in, JSON out; C and C++ headers)
tests/        concordance/ (Picard harness), harness/ (tests of that harness), corpus/ (generator), python/, data/
tools/        spec_agent.py: a Picard tool's --help option table as a starting spec
deny.toml     cargo-deny configuration (make deny)
docs/         cli.md, chaining.md, formats.md, verdict.md, python.md, concordance.md, benchmarks.md, 04_picard_parity_plan.md, parity_status.md
```

License: MIT OR Apache-2.0. Changes: [CHANGELOG.md](CHANGELOG.md).
