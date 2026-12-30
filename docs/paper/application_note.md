# BAMmetrics: Picard 3.5.0 metrics and BAM tools in Rust, with identical output

Draft application note, formatted for the Bioinformatics Application Note limit
(about 2,000 words, one figure or table). Venue not chosen. Items in square
brackets need the author's input before submission.

Authors: Paulo Nuin [affiliation, ORCID]

## Abstract

**Motivation.** Picard is the reference implementation for BAM quality-control
metrics in clinical and research pipelines. Its tools run on the JVM, read the
input once per tool and need gigabytes of heap on an exome. Replacing it is
risky: a pipeline's thresholds, reports and validation records assume Picard's
numbers, column for column.

**Results.** BAMmetrics reimplements all 121 tools of Picard 3.5.0 in Rust,
plus 15 analyses Picard lacks, and writes the same files: every metrics cell,
histogram bin and string equal, and every BAM record equal under
`samtools view`. On the GIAB HG002 exome, 22 tools gave files equal to
Picard's. BAMmetrics was faster on 19 of 21 timed tools, by 1.09 to 11.4
times, and used less peak memory on all 22. One command runs several tools on
one read of the BAM. The same code is a command-line tool, a Python module, a
C library and generated wrappers for Nextflow, Snakemake, Galaxy, WDL and CWL.

**Availability.** Source under MIT or Apache-2.0 at
https://github.com/nuin/bammetrics. [Archive DOI, PyPI and bioconda names when
published.]

## 1. Introduction

Picard [ref] computes the alignment, insert size, coverage, duplication and
capture metrics most sequencing pipelines report, and its BAM tools mark
duplicates, sort, fix mates and validate files. Laboratories validate a
pipeline against these exact numbers. A tool that computes "the same metric"
with another formula, rounding or read filter forces a revalidation.

Faster tools exist for parts of this work. samtools [ref] and mosdepth [ref]
compute coverage and read statistics, and Sambamba [ref] marks duplicates.
None writes Picard's files, so none drops into a pipeline that parses them.

BAMmetrics takes Picard's output as its specification. Each tool takes
Picard's arguments (`I=in.bam O=out.txt`) and writes Picard's file. The test
for a port is Picard 3.5.0 run on the same input.

## 2. Implementation

BAMmetrics is a Cargo workspace on noodles [ref] for BAM, CRAM, SAM and VCF
input. Each tool is one row of a registry: its Picard name, its option table
and its run function. The registry gives three faces with no further code:

- the Picard face, `bammetrics CollectInsertSizeMetrics I=in.bam O=out.txt`;
- a verb with kebab-case flags, `bammetrics insert-size in.bam -o out.txt`;
- a Python function, `bammetrics.collect_insert_size_metrics("in.bam")`.

Identical output depends on Java behavior that a direct port misses. The code
reproduces `HashMap` and `ConcurrentHashMap` iteration order where Picard
writes rows in that order, `java.util.Random` and Commons Math generators
where Picard samples, `StrictMath` logarithms where Picard prints a
likelihood, TimSort where a comparator is not a total order, and htsjdk's
number formatting (six fraction digits, `HALF_DOWN` on an exact tie, `?` for
NaN). A deliberate departure is listed in `KNOWN_DIFFERENCES.md`.

`bammetrics chain` runs several steps on one read of the BAM: transforms such
as `MarkDuplicates` or `SortSam`, metric taps, and a writer. Records pass
between steps in memory. A run records a manifest and resumes from the first
step whose inputs or options changed. `bammetrics qc` runs a preset of tools
in one pass and writes a pass, warn or fail verdict with an HTML or PDF
report.

Every metrics file can also be written as JSON, TSV, CSV, Parquet, XLSX,
DOCX or an SQL dump, from one typed table whose column types come from a
glossary of every column the tools write.

## 3. Validation

Concordance runs Picard 3.5.0 and BAMmetrics on the same input and compares
every file. Metrics files must match cell for cell after the header lines that
hold the command and date. BAM outputs must match header line for header line
and record for record. Inputs are seeded synthetic corpora built to reach
every code path (duplicate sets, chimeric pairs, unmapped mates, IUPAC
references, CRAM 3.0 and 3.1, SAM text), Picard's own test files and real
data.

At 1.8.0:

- 121 of 121 Picard 3.5.0 tools are registered. `picard -h` lists 121
  programs; that list is committed as a fixture
  (`tests/data/picard_3_5_0_programs.txt`), a Rust test requires every name in
  it to be a registered tool, and the concordance run fails when the installed
  `picard` lists another set.
- A differential fuzzer ran 5,000 commands of 10 BAM-writing tools on 500
  seeded random BAMs: 3,844 equal outputs, 1,156 where both tools failed, 0
  mismatches. The fuzzer now records each side's error and a reason. The
  5,000-command run repeated on 2026-12-28 with that recording gave the same
  3,844 equal outputs, 1,156 where both failed and 0 mismatches in 140.6 s, and
  all 1,156 failed for the same reason on both sides (482 a record whose read
  group is not in the header, 302 a `MINIMUM_DISTANCE` too small for a clipped
  or long record, 282 a read length that differs from its quality length, 72
  two first-of-pair records of one name, 18 UMIs of differing lengths). The
  both-failed pairs fall on five tools: FixMateInformation 72, MarkDuplicates
  331, MarkDuplicatesWithMateCigar 302, RevertSam 282 and
  UmiAwareMarkDuplicatesWithMateCigar 169.
- A golden suite holds 1,601 recorded command forms, byte for byte; 29 of
  them need a bwa-aligned corpus and run only when it is present.
- 1,082 golden command forms run through the C library give the same exit
  code, output and files as the command-line tool.
- Each tool has an oracle tier: 68 tools at tier A (equal files), 42 at B
  (equal records in a recompressed BAM or VCF), 6 at C (equal after seeded
  sampling), 5 at D (no public input to compare; best effort) and 15 at E
  (no Picard counterpart). A test recounts these from the README tool table.

## 4. Performance

Table 1 compares wall time and peak resident memory on the GIAB HG002 exome
[ref] against hs37d5, one run per tool, on a Mac Studio (Apple M1 Ultra, 20
cores, 64 GB), Picard with the JVM's default heap and BAMmetrics with its
default threads. Table 1 comes from one run of `benches/picard_sweep.py
--slow` on 2026-12-17 (docs/benchmarks.md, "Picard sweep (HG002 exome,
1.7.0)"). Earlier single runs on the same machine and BAM differ: the
MarkDuplicates section of docs/benchmarks.md has Picard at 1,364 s and
11,256 MiB and BAMmetrics at 303 s, where Table 1 has 1,181.6 s, 15,174 MiB
and 289.1 s. The earlier BAMmetrics figure is 0.18.0-era code, measured
while a concordance test ran on the same machine. The Picard figures are one
run each with the default 16 GiB heap: a JVM's peak resident memory follows
when its collector runs, up to the heap limit, and wall time follows the
machine's other load, which neither Picard run recorded. The speed-ups are of
one run each and carry that spread.

Table 1. Picard 3.5.0 and BAMmetrics 1.7.0 on the HG002 exome. All files
equal for all 22 tools.

| Tool | Picard (s) | BAMmetrics (s) | Speed-up | Picard RSS (MiB) | BAMmetrics RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| CollectHsMetrics | 1,064.0 | 93.0 | 11.44 | 7,277 | 1,565 |
| BuildBamIndex | 112.2 | 10.9 | 10.33 | 967 | 13 |
| CollectInsertSizeMetrics | 130.9 | 18.2 | 7.19 | 1,090 | 13 |
| CollectDuplicateMetrics | 108.7 | 21.7 | 5.01 | 621 | 11 |
| CollectQualityYieldMetrics | 156.5 | 31.6 | 4.95 | 625 | 11 |
| CollectBaseDistributionByCycle | 167.7 | 35.3 | 4.75 | 870 | 11 |
| CollectSequencingArtifactMetrics | 690.9 | 152.6 | 4.53 | 1,841 | 930 |
| MeanQualityByCycle | 126.8 | 29.9 | 4.23 | 699 | 11 |
| MarkDuplicates | 1,181.6 | 289.1 | 4.09 | 15,174 | 765 |
| CheckDuplicateMarking | 565.6 | 150.9 | 3.75 | 6,766 | 113 |
| SortSam | 1,487.8 | 419.8 | 3.54 | 6,496 | 382 |
| CollectMultipleMetrics | 505.0 | 151.7 | 3.33 | 1,040 | 312 |
| CollectRawWgsMetrics | 1,150.8 | 379.4 | 3.03 | 1,358 | 280 |
| CollectOxoGMetrics | 888.3 | 310.6 | 2.86 | 1,426 | 273 |
| CollectWgsMetrics | 1,062.2 | 382.6 | 2.78 | 1,300 | 305 |
| QualityScoreDistribution | 148.2 | 53.9 | 2.75 | 840 | 11 |
| CollectGcBiasMetrics | 201.1 | 74.1 | 2.71 | 3,791 | 1,474 |
| CollectAlignmentSummaryMetrics | 361.2 | 155.7 | 2.32 | 1,111 | 248 |
| CollectSamErrorMetrics | 55,602.8 | 50,889.1 | 1.09 | 955 | 257 |
| EstimateLibraryComplexity | 329.6 | 366.1 | 0.90 | 9,836 | 1,276 |
| ValidateSamFile | 252.1 | 491.8 | 0.51 | 1,165 | 46 |
| BamIndexStats | 0.99 | 0.01 | (trivial) | 143 | 7 |

BAMmetrics is faster on 19 of the 21 timed tools; BamIndexStats reads only the
index and is left out. Two tools are slower. EstimateLibraryComplexity sorts
read pairs through disk runs that keep peak memory at 1,276 MiB against
Picard's 9,836 MiB. ValidateSamFile reads records one at a time to reproduce
Picard's report order and stays at 46 MiB against 1,165 MiB. Single-pass
tools that Picard runs at 600 to 1,100 MiB run at 11 to 13 MiB.

One `chain` read replaces several Picard runs: [add a chain timing on the
exome, for example `mark-duplicates` + 7 taps + `write`, against the sum of
the Picard runs].

## 5. Integration

`bammetrics tools --format json` lists every tool with its options, files and
exit codes under a frozen schema. `tools/gen_wrappers.py` writes wrappers for
Nextflow (nf-core module layout), Snakemake, Galaxy, WDL 1.1 and CWL v1.2
from that listing; each passes its system's linter and gives the CLI's bytes
on a fixture. A C library (`bammetrics-embed`, JSON in and out) backs Go,
Java, Nim, R and Elixir bindings. Wheels, a bioconda recipe and a container
image are built by `scripts/release.sh`.

## 6. Conclusion

BAMmetrics gives a pipeline Picard's files from a native binary with a
fraction of Picard's memory, so a laboratory can switch without changing
thresholds, parsers or validation records. [Limitations paragraph: the
tier D tools, the two slower tools, CRAM index handling.]

## Funding

[None or grant.]

## Conflict of interest

None declared. [Confirm.]

## References

[Picard; htsjdk; noodles; samtools (Danecek et al. 2021); mosdepth (Pedersen
and Quinlan 2018); Sambamba (Tarasov et al. 2015); GIAB HG002 (Zook et al.
2016); hs37d5.]
