# Command line reference

Every verb, its options, the files it writes, its exit codes and the Picard-syntax
forms, grouped as docs/05 section 2.1 groups them: run, prepare, post and info. The short
version is in the [README](../README.md); presets and `verdict.json` are in
[docs/verdict.md](verdict.md), the Python module in [docs/python.md](python.md).

## Build and test

Needs Rust 1.91 or newer (edition 2024; noodles 0.119 declares 1.91). The PDF report
(cargo feature `pdf`, [docs/pdf.md](pdf.md)) needs Rust 1.92 (krilla 0.8.2).

```bash
cargo build --release            # target/release/bammetrics
cargo build --release -p bammetrics-cli --features pdf   # the same binary with report --pdf and qc --report pdf
cargo test --workspace
cargo clippy --workspace --all-targets -- -D warnings
make budgets                     # the size and speed budgets of docs/05 section 4.8
```

`.cargo/config.toml` lets the Python cdylib link under `cargo test` on macOS.

## Shape

```
bammetrics <verb> [INPUT] [options]       kebab-case verbs
bammetrics <PicardClass> KEY=VALUE ...    the Picard drop-in, unchanged
```

`run` in `crates/cli/src/lib.rs` dispatches in this order: a first argument that names a Picard class in the
registry runs the Picard face, untouched; then a grammar verb (a tool verb, `collect`,
`chain`, `tools`, `presets`, `help`, `completions`, and `plan` when its arguments describe
a chain); then the clap verbs `qc`, `plan`, `check`,
`report`, `convert` and `doctor`. Class names are CamelCase and verbs are kebab case, so the two cannot collide.

| Group | Verbs |
|---|---|
| Run | `qc` (the collectors a preset needs, one pass, files, verdict, page), `collect` (the same pass, no verdict), `chain` (several steps on one BAM in one process, records handed on in memory), one verb per registry tool |
| Prepare | `bed-to-interval-list`, `mark-duplicates`, `build-bam-index`, `fifo-buffer`, `doctor` |
| Post | `accumulate-quality-yield`, `accumulate-variant-calling`, `compare-metrics`, `check-duplicate-marking`, `report`, `check`, `convert` |
| Info | `tools`, `presets`, `plan`, `help`, `completions` |

```bash
bammetrics insert-size in.bam                               # Picard text on stdout
bammetrics insert-size in.bam -o in.insert_size_metrics --minimum-pct 0.1
bammetrics insert-size in.bam --MINIMUM_PCT 0.1 --format json | jq '.metrics[0].MEDIAN_INSERT_SIZE'
samtools view -b in.bam chr20 | bammetrics quality-yield - -o chr20.quality_yield_metrics
bammetrics gc-bias in.bam -R ref.fa -o out/NA12878          # out/NA12878.gc_bias.*_metrics
bammetrics hs-metrics in.bam --panel panel.bed -R ref.fa -o out/NA12878.hs_metrics
bammetrics qc in.bam --preset clinical-panel --panel panel.bed -R ref.fa -o out/NA12878
bammetrics chain in.bam -o out/NA12878 + mark-duplicates + insert-size + write --index
bammetrics report out/ --preset clinical-panel
bammetrics CollectInsertSizeMetrics I=in.bam O=out.txt M=0.5
```

## Shared options

Each option has one row in the registry option table: its Picard names, value type,
whether it repeats or is required, and its help text. The row gives the kebab flag, the
Picard key, the `--help` line, the Python keyword argument and the `bammetrics.pyi` stub.
`bammetrics help VERB` (or `bammetrics VERB --help`, or `bammetrics PicardClass --help`)
lists every row of a verb.

Spellings. `--minimum-pct 0.1`, `--minimum-pct=0.1`, `--MINIMUM_PCT 0.1`, `MINIMUM_PCT=0.1`,
`minimum_pct=0.1`, `-M 0.1`, `-M0.1` and `M=0.1` are one option. A name is upper-cased with
`-` read as `_`, then matched against the row's Picard names, and the registry parser gets
`MINIMUM_PCT=0.1`. A one-letter Picard name is a short flag (`-M`, `-W`, `-R`), and its value
may be attached as clap read it in 0.12 (`-Oout.txt`, `-Rref.fa`, `-@4`). A longer Picard
name is a `--kebab` alias (`--level` for `LEVEL`). A bare word holding `=` is an option only
when the part before `=` has no path character, so `dir/a=b.bam` stays an input.

Booleans take `--x` (true), `--no-x`, `--x=false`, `X=false` and the space form `--x false`
of the 0.12 subcommands. Only a literal `true` or `false` (any case) after a boolean is read
as its value: in `--include-duplicates in.bam`, `in.bam` is the input. Picard's plumbing
booleans (`--create-index`, `--create-md5-file`, ...) are flags too. An input file named
`true` or `false` right after a boolean is read as the value; write `./true`, and the
missing-input error says so. A word after a bare boolean that is neither (`--x maybe`) is
read as an input, and the error names the boolean.

On every tool verb:

| Option | Meaning | Picard spelling |
|---|---|---|
| INPUT or `-i` | input file; `-` reads standard input | `I`, `INPUT` |
| `-o` (`-O` kept) | file, prefix, or `-` for standard output; a verb refuses one that names an input, the `-R` FASTA or its `.fai` (exit 2), the Picard face writes it as Picard does | `O`, `OUTPUT` (`M` for duplicate-metrics) |
| `-@`, `--threads N` | BGZF decompression workers, or CRAM container decoders; default the available cores, at most 8 (`--help` prints the number); 0 counts as 1, as in 0.12 | none |
| `-R` | FASTA with a `.fai` | `R`, `REFERENCE_SEQUENCE` |
| `--level` | accumulation level, repeatable | `LEVEL`, `METRIC_ACCUMULATION_LEVEL` |
| `--stop-after N` | read limit | `STOP_AFTER` |
| `--format` | `picard`, `json`, `tsv`, `jsonl`, `human`, `csv`, `markdown`, `parquet`, `xlsx`, `docx`, `sql`, or a list (`picard,json`): the first to `-o`, each further one beside it as `FILE.json` | none |
| `--sample NAME` | sample name in the json and jsonl forms, default the first `@RG SM`, else the input name without its extension (none for standard input); never written into a Picard file | none |
| `-q`, `-v` | no notes on stderr; the Picard command line and each file written on stderr | `QUIET` |

`--level` and `--stop-after` exist on a verb whose tool has the option; elsewhere they are
unknown options, as the Picard face rejects them. `insert-size` has no `--stop-after`:
Picard's `CollectInsertSizeMetrics` takes `STOP_AFTER`, BAMmetrics does not implement it
yet, and `quality-yield` has no `--level`, as in Picard. `-R` on a tool that reads no
reference is accepted and noted, as `R=` is on the Picard face. Records are decoded and counted
on one thread in file order, so the metrics do not depend on `--threads`.

CRAM. Every verb and Picard-face tool that reads a BAM reads a CRAM, and so do `collect`,
`qc` and `plan`. A file that starts with the bytes `CRAM` is a CRAM whatever its name;
anything else is read as a BAM. `-R` (`R=`) names the FASTA the CRAM was written with,
with a `.fai` beside it, and is then used on every tool: no `ignoring R=` note is written for
a CRAM, nor for an input read from a pipe, whose format is known only once it is read. Without `-R` the run fails at the first slice that needs reference
bases, as Picard does (`the records on chr1 need reference bases: a CRAM input needs
REFERENCE_SEQUENCE (R)`, exit 1); `qc` and `plan` refuse the CRAM before they start. A FASTA
whose bases do not match a slice's MD5 fails there (`the MD5 of the reference bases does not
match the CRAM slice`), as one without the CRAM's contigs does (`no contig chr1 in the
reference`). `--threads` is then the number of container decoders. CRAM 3.0 and 3.1 are
read; another version fails (`CRAM 2.1 is not supported (3.0 and 3.1 are)`), and so does a
cut file (`truncated CRAM: the file ends inside a container`). The `.crai` is never opened.

SAM text. Every verb and Picard-face tool that reads a BAM reads SAM text, plain or in
gzip members (`bgzip` or `gzip`), from a file, a pipe or `-`. The first bytes tell: a
gzip member that inflates to `BAM\1` is a BAM, any other gzip file whose text starts with
`@` or with a line of 11 tab-separated fields is SAM, and so is plain text that starts
that way. Each line is read as htsjdk's `SAMLineParser` reads it into the record a BAM
would hold, so a tool writes the same file for the SAM as for the BAM Picard makes of
it. `--validation-stringency` (`VALIDATION_STRINGENCY`) applies to SAM text: `STRICT`
(the default) exits 1 at the first line htsjdk refuses, with htsjdk's message (`Error
parsing text SAM file. MRNM specified but flags indicate unpaired; File x.sam; Line 7`);
`LENIENT` prints `Ignoring SAM validation error` on standard error and reads on;
`SILENT` checks only what cannot be read at all. A BAM or a CRAM is read the same at
every value, and the note `ignoring VALIDATION_STRINGENCY=...` is printed for those. `-` reads a CRAM from standard input too:
`samtools view -C -T ref.fa in.bam | bammetrics quality-yield - -R ref.fa`.

Options Picard has that cannot change a metric (`VALIDATION_STRINGENCY`, `TMP_DIR`,
`VERBOSITY`, `H`, `CHART`, `R` on a tool that reads no reference, ...) are accepted,
dropped and noted on stderr. An option no row names is an error, because dropping an option
Picard applies would change the numbers silently.

`qc`, `plan`, `report` and `check` are clap verbs with their own options, listed under each
verb below and by `bammetrics help qc` (or `plan`, `check`, `report`). They share `-o`,
`-R`, `--preset NAME|FILE`, `--sample`, `--threads`, `--format` and `-q` with the meaning
above where a verb has them.

## Output naming

- A single-file verb writes `-o FILE`. Without `-o`, or with `-o -`, the file goes to
  standard output.
- A multi-file verb (`gc-bias`, `multiple-metrics`, `variant-calling`,
  `accumulate-variant-calling`, `genotype-concordance`, `sequencing-artifact`,
  `convert-sequencing-artifact-to-oxo-g`, `sam-error`, `collect`, `qc`) writes under `-o PREFIX`.
  Without `-o` the prefix is `./` plus the input name without its extension, and stderr
  (the summary for `qc`) says so. An `-o` that ends in `/` or names an existing directory
  gets that name as the file part (`-o out/` writes `out/NA12878.*`). `-o -` is an error.
- The names after the prefix come from one table, `multiple_metrics::file_extensions`, the
  `CollectMultipleMetrics` program extensions (`.alignment_summary_metrics`,
  `.insert_size_metrics`, `.quality_yield_metrics`, `.gc_bias.detail_metrics`, ...) plus
  `.hs_metrics`, `.duplicate_metrics`, `.wgs_metrics` and `.rna_metrics`. `collect`, `qc`
  and the verbs read it; a test pins it, and another checks the verbs against
  `CollectMultipleMetrics O=PREFIX`. The `CollectSequencingArtifactMetrics` entry is
  `("OUTPUT", "")`: the program takes the prefix itself and adds its five extensions.
- Several Hs runs write `PREFIX.<BAIT_SET>.hs_metrics`, `BAIT_SET` being the bait file name
  up to its first dot. Two bait files with one stem are an error.
- `chain` writes under `-o PREFIX` too, with the same table: a tap on the last stream
  writes the name `qc` writes, a tap in front of a transform `PREFIX.<stream>.<extension>`
  (`PREFIX.in.insert_size_metrics` on the source), `mark-duplicates`
  `PREFIX.marked.duplication_metrics`, `write` without a path `PREFIX.marked.bam`. A
  step's own `-o` replaces the name ([docs/chaining.md](chaining.md) section 2.3). A
  materialized step that `qc` does not name takes the extension of docs/chaining.md
  section 31.2 (`PREFIX.raw_wgs_metrics`, `PREFIX.library_complexity_metrics`). The
  files of every `multiple-metrics` program are named before the first read, so a tap
  that writes one of them (`+ multiple-metrics + insert-size` on one prefix) is a usage
  error (exit 2).
- In `chain`, the `.bai` or `.csi` that `bam-index-stats`, `index-depth` or
  `merge-sam-files` reads beside an input is an input: `+ write in.bam.bai` is a usage
  error, as `bam-index-stats -o in.bam.bai` is on the verb.
- Run files of `qc`: `PREFIX.manifest.json`, `PREFIX.verdict.json`, `PREFIX.report.html`,
  and `PREFIX.panel.interval_list` for a `--panel` BED. `report` writes
  `OUT/SAMPLE.verdict.json`, `OUT/SAMPLE.report.html` and `OUT/index.html`.
- Missing directories above an output are created. `qc` and `report` write each file to a
  temporary name and rename it into place.
- An output that resolves to an input file (`-o in.bam`) is a usage error, and nothing is
  written.
- `-` as the input reads the BAM or CRAM from standard input on the verbs only; the header line
  reads `INPUT=-`. The Picard face reads a file named `-` and writes `O=-` to a file named
  `-`, as listed in KNOWN_DIFFERENCES.md. `jumping-library` is the one exception: it reads
  each input twice, so `-`, `/dev/stdin` and a pipe are a usage error (exit 2).
- The sample name is never written into a Picard file, which stays byte-compatible. It goes
  into the json forms, the verdict, the page and the manifest.

## Formats

[docs/formats.md](formats.md) is the reference: the typed table every format is written
from, the JSON schema, the escapes of each text form and the round trip.

`--format picard` (the default) is the Picard metrics file. `json` is one object (schema
`bammetrics.metrics/1`): `tool`, `sample` (`--sample`, else its default), `headers`, `class`,
`columns`, `types` (`int`, `float` or `string` per column, from the glossary), `metrics` (one
object per row, keyed by column), `non_finite` and `histogram` (`key_class`, `columns`,
`types`, `rows`, `non_finite`, or `null`). `jsonl` is one object per row, a histogram row
with `"histogram": true` first. `tsv` is a header line and one line per row, with tab,
newline and backslash in a string cell written `\t`, `\n`, `\\`. `csv` is RFC 4180 with
full doubles. `markdown` is a GFM table per class. `human` is an aligned table (a row per
line up to 6 columns, else `COLUMN  value` lines per row). Numbers are JSON numbers, NaN and
infinity `null` and listed in `non_finite`; `tsv` and `human` print Picard's cell text. For
`QualityScoreDistribution` and `MeanQualityByCycle`, whose file has no metrics class, the
rows of `tsv`, `csv` and `human` are the histogram. `parquet` writes the class table to its
file, the histogram to `STEM.histogram.parquet` and every cell to `STEM.long.parquet`
(`STEM` is the file less a last `.parquet`), with the glossary's types, NaN and full
doubles; it needs `-o` (exit 2 without) and a build with the feature `parquet`, the
default ([docs/formats.md](formats.md) section Parquet). `xlsx` is a workbook with a
`Headers` sheet, a sheet per class and a `Histogram` sheet, numbers with every digit;
`docx` is the headers and every table as Picard text ([docs/formats.md](formats.md)). Both
are binary files: standard output takes them when it is a file or a pipe; on a terminal the
verb exits 2 and asks for `-o`.
`sql` is a dump `sqlite3 DB < FILE.sql` loads: a table per class, `histogram`, `headers`,
and `tables` and `columns` that describe them; NaN and infinity are `NULL`
([formats.md](formats.md), "SQL dump").

`--format` takes a list (`picard,json,csv`). The first format goes to `-o` or standard
output, each further one beside `-o` as `FILE.json`, `FILE.csv`; a list needs `-o`. A
multi-file verb and `mark-duplicates` take `picard` first and write each further format
beside every metrics file. Another first format there is a usage error that names the
problem.

`qc` and `plan` take `--format text|jsonl`, the event stream on standard output; `qc --also`
writes file formats. `check` takes `text`, `json`, `jsonl`, `junit`, `markdown` and
`multiqc`, as a list too. Each is described under its verb. `chain` takes `--format` with
`picard` first, on the chain and on a step, and `--also json|jsonl|tsv|csv|parquet|xlsx|docx|sql|markdown`.

## Exit codes

One table for every verb, `EXIT_CODES` in `check.rs`:

| Code | Meaning | Verbs |
|---|---|---|
| 0 | success: every verdict passes, or none reaches `--fail-on` (`qc` and `report` without `--fail-on`: any verdict) | all |
| 1 | an input could not be read (a missing BAM, FASTA, `.fai` or interval file), a tool failed, the preset does not parse, or a `qc` collector failed | all |
| 2 | usage error, nothing ran (bad arguments; `qc` over an earlier run without `--resume` or `--force`) | all |
| 3 | `ValidateSamFile` found errors and no warning (Picard's code) | `validate-sam-file`, `ValidateSamFile` |
| 4 | a tile failed (Picard's code) | `extract-illumina-barcodes`, `hi-seq-x-pf-fail` and their Picard faces |
| 10 | a verdict reached `--fail-on`: fail, or warn with `--fail-on warn` (`check` defaults to `--fail-on fail`); for `doctor`, a check | `check`, `qc --fail-on`, `doctor` |
| 11 | a verdict is incomplete (a rule's file, row or column is missing) and none reached `--fail-on` | `check`, `qc --fail-on` |
| 100 | `CheckTerminatorBlock` found a `DEFECTIVE` file end (Picard's code) | `check-terminator-block`, `CheckTerminatorBlock` |
| 101 | `LiftOverHaplotypeMap`: a SNP did not lift (Picard's code) | `lift-over-haplotype-map`, `LiftOverHaplotypeMap` |
| 129 | interrupted by SIGHUP; partial outputs removed (128 + 1) | all |
| 130 | interrupted by SIGINT; partial outputs removed (128 + 2) | all |
| 143 | interrupted by SIGTERM; partial outputs removed (128 + 15) | all |
| 255 | `ValidateSamFile` ended where Picard throws an exception (Picard's code) | `validate-sam-file`, `ValidateSamFile` |

A tool's own exit code passes through its verb and a chain: a chain whose steps all
finished exits with the largest of its gate code and each tap's code (`chain ... +
check-fingerprint` exits 2 when no check was valid, Picard's default of
`EXIT_CODE_WHEN_NO_VALID_CHECKS`). The `EXIT_CODE_*` options of `CheckFingerprint`,
`CrosscheckFingerprints` and `CrosscheckReadGroupFingerprints` set such a code. On a verb
and in a chain a value whose low byte is 2, 10, 11 or above 128 is a usage error (exit 2),
since it would read as a usage error, a verdict or a signal; the Picard face takes any
value, as Picard does.

The watcher removes the partial outputs and re-raises the signal, so a shell reports 128 plus
the signal number (129, 130, 143). A parent that reads the raw wait status, such as Python's
`subprocess`, sees the signal itself as a negative return code (-1, -2, -15).

`qc` exits 0 on any verdict unless `--fail-on warn|fail` is set, so a Nextflow task is not
killed by a bad sample, and its summary prints `use --fail-on fail or bammetrics check to
gate`. `report` exits 0 on any verdict. `check` always gates. A `qc` run with a failed
collector exits 1 after it writes the other files, the verdict and the page. The tool verbs
and `collect` exit 0, 1 or 2, or the tool's own code; the Picard face keeps 0 and 1 and the tool's codes. `chain` exits 0, 1 or 2: 2
for a usage error in any step, found before the first read, and 1 when a step failed, after
the other steps wrote their files; a chain that ends in `qc --fail-on` exits 10 or 11 as
`check` does when every step finished, and a tap's own code passes through (above).
`compare-metrics` and
`CompareMetrics` exit 1 when the two files are NOT equal, as Picard does;
`check-duplicate-marking` and `CheckDuplicateMarking` exit 1 when a record's duplicate flag
differs from the first record of its queryname.
`compare-s-a-ms` and `CompareSAMs` exit 1 when the two files differ, as Picard does.
`check-terminator-block` and `CheckTerminatorBlock` exit 100 when the file's end is
`DEFECTIVE`, Picard's code, and 0 for the other two outcomes; an error (a missing file)
exits 1, or 2 for a usage error on the verb.
`validate-sam-file` and `ValidateSamFile` exit 0 for a clean file, 1 for warnings only, 2 for
errors and warnings and 3 for errors only, as Picard does, and 255 when Picard throws; a
usage error exits 1 on the Picard face and 2 on the verb.

## Machine-readable listing

`bammetrics tools --format json` prints every verb, its options and the exit code table as one
JSON document, schema `bammetrics.tools/1` ([tools-1.json](schema/tools-1.json)). `tools
--format text` equals plain `tools`. `bammetrics help VERB --format json` prints one tool's
entry; a clap verb such as `qc` exits 2 and points to the `verbs` array of the listing.
`bammetrics --version --json` (or `--json --version`) prints the `bammetrics` member of the
listing: name, version, commit, features and schema names; `commit` is null unless the build
ran inside this repository's own git checkout. The listing's members are `schema`,
`bammetrics`, `exit_codes`, `tools`, `verbs` and `recipes` (the compiled-in recipes; user
recipes are not listed). Each tool entry has `options` (the option table) and `verb_options`
(the verb's flags with no table row); `extensions` holds the suffixes a prefix verb appends to
`-o`. Option defaults are not in the listing, only in the help
text. [docs/embedding.md](embedding.md) says how a workflow engine reads it.

## Errors

Errors on a verb read `bammetrics <verb>: <what> (from <option>)`, then at most two hint
lines, and exit 2 for a usage error (nothing ran) and 1 for an input that cannot be read or
a tool that fails:

```
$ bammetrics insert-size in.bam --minmum-pct 0.1
bammetrics insert-size: unknown option --minmum-pct
  did you mean --minimum-pct (Picard MINIMUM_PCT)?
  every option: bammetrics help insert-size
$ bammetrics hs-metrics in.bam --baits panel.bed
bammetrics hs-metrics: missing --target-intervals (Picard: TARGET_INTERVALS)
  Use --panel FILE when baits and targets are the same file.
  every option: bammetrics help hs-metrics
$ bammetrics quality-yield nope.bam
bammetrics quality-yield: nope.bam not found (from BAM)
$ bammetrics inser-size in.bam
bammetrics: unknown verb or Picard class "inser-size"
  did you mean insert-size?
  bammetrics tools lists them
```

A usage error that clap finds on `qc`, `plan`, `check` or `report` uses the same form, with
the usage line as a hint. An error that stops `qc` or `plan` prints `bammetrics qc: WHAT`
(or `bammetrics plan:`) on stderr and, with `--format jsonl`, an `error` event (`step`
null) and a `done` event with only `exit` on stdout.

## Run verbs

### Tool verbs

One verb per tool in the registry (`crates/core/src/registry.rs`). The name is the Picard
class without `Collect` and `Metrics`, in kebab case; the first twelve and
`compare-metrics` are the names of docs/05 section 2.1. `bammetrics tools` prints this
table.

| Verb | Picard class | Files |
|---|---|---|
| `insert-size` | CollectInsertSizeMetrics | one |
| `alignment-summary` | CollectAlignmentSummaryMetrics | one |
| `quality-yield` | CollectQualityYieldMetrics | one |
| `hs-metrics` | CollectHsMetrics | one (plus the per-base, per-target and sensitivity files asked for) |
| `gc-bias` | CollectGcBiasMetrics (needs `-R`) | `PREFIX.gc_bias.detail_metrics`, `PREFIX.gc_bias.summary_metrics` |
| `quality-score-distribution` | QualityScoreDistribution | one |
| `mean-quality-by-cycle` | MeanQualityByCycle | one |
| `base-distribution-by-cycle` | CollectBaseDistributionByCycle | one |
| `duplicate-metrics` | CollectDuplicateMetrics | one |
| `library-complexity` | EstimateLibraryComplexity | one |
| `multiple-metrics` | CollectMultipleMetrics | `PREFIX.<program extension>` per program |
| `accumulate-quality-yield` | AccumulateQualityYieldMetrics | one |
| `wgs` | CollectWgsMetrics (needs `-R`) | one |
| `raw-wgs` | CollectRawWgsMetrics (needs `-R`) | one |
| `wgs-with-non-zero-coverage` | CollectWgsMetricsWithNonZeroCoverage (needs `-R`) | one |
| `targeted-pcr` | CollectTargetedPcrMetrics | one |
| `rna-seq` | CollectRnaSeqMetrics | one |
| `variant-calling` | CollectVariantCallingMetrics (input is a VCF) | `PREFIX.variant_calling_{summary,detail}_metrics` |
| `accumulate-variant-calling` | AccumulateVariantCallingMetrics (inputs are prefixes) | as `variant-calling` |
| `genotype-concordance` | GenotypeConcordance (truth and call VCF as positionals) | `PREFIX.genotype_concordance_{summary,detail,contingency}_metrics` |
| `bed-to-interval-list` | BedToIntervalList | one interval list |
| `compare-metrics` | CompareMetrics (two metrics files as positionals) | the comparison text |
| `create-sequence-dictionary` | CreateSequenceDictionary (input is a FASTA) | one `.dict` |
| `sequencing-artifact` | CollectSequencingArtifactMetrics (needs `-R`) | `PREFIX.{pre_adapter,bait_bias}_{detail,summary}_metrics`, `PREFIX.error_summary_metrics` |
| `convert-sequencing-artifact-to-oxo-g` | ConvertSequencingArtifactToOxoG (input is a `sequencing-artifact` prefix) | `PREFIX.oxog_metrics` |
| `oxo-g` | CollectOxoGMetrics (needs `-R`) | one |
| `coverage-gaps` | CollectCoverageGaps (not a Picard tool, [docs/06](06_clinical_checks.md); `--targets` or `--panel`) | one (plus the `--gaps-file` BED) |
| `sex-check` | CollectSexCheckMetrics (not a Picard tool, docs/06; `--sex male|female`, `--targets` for a panel) | one |
| `mt-copy-number` | CollectMtCopyNumberMetrics (not a Picard tool, docs/06 section 6; `--targets` for an exome, `--exclude` for NUMTs, `--mt-contig`, `--autosomes`) | one |
| `adapter-content` | CollectAdapterContentMetrics (not a Picard tool, docs/06 section 7; FastQC's Adapter Content on a BAM; `--adapter-sequence NAME=SEQ`, `--adapter-kmer`) | one |
| `bam-index-stats` | BamIndexStats (reads the `.bai` or `.csi` beside the BAM) | Picard's text on standard output |
| `check-duplicate-marking` | CheckDuplicateMarking | the bad querynames, one line per record |
| `jumping-library` | CollectJumpingLibraryMetrics (one or more coordinate-sorted BAMs as positionals, read in turn; standard input refused) | one metrics file |
| `build-bam-index` | BuildBamIndex (a coordinate-sorted BAM; `-o` names the index, default beside the BAM) | one `.bai`, no metrics file |
| `fifo-buffer` | FifoBuffer (standard input to standard output; no input argument, no `-o`) | no file: the bytes it read, on standard output |
| `view-sam` | ViewSam (SAM, BAM or CRAM in) | SAM text on standard output, or in `-o` |
| `sort-sam` | SortSam (`--sort-order` queryname, coordinate or duplicate) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `exon-coverage` | CollectExonCoverageMetrics (not a Picard tool, [exon_coverage.md](exon_coverage.md); `--annotation` GTF, GFF3, BED12 or BED) | one (plus the `--summary-output` gene and transcript file) |
| `duplicate-by-tile` | CollectDuplicateByTileMetrics (not a Picard tool, docs/06 section 8; `--read-name-regex`, `--outlier-sd`) | one |
| `telomere` | CollectTelomereMetrics (not a Picard tool, [telomere.md](telomere.md); `-K` the repeat threshold, `--repeat`, `--count-duplicates`) | one |
| `index-depth` | CollectIndexDepthMetrics (not a Picard tool, [docs/06](06_clinical_checks.md) section 10; a BAM with its `.bai` or `.csi`, never read whole; a CRAM refused) | one |
| `add-comments-to-bam` | AddCommentsToBam (a BAM; `--comment` repeated) | `-o` BAM, no metrics file |
| `replace-sam-header` | ReplaceSamHeader (a SAM, BAM or CRAM; `--header` names the file whose header replaces the input's) | `-o` BAM; when the input name does not end in `.bam`, SAM text for a name ending in `.sam` or a CRAM for one ending in `.cram` (with `-R`) |
| `add-o-a-tag` | AddOATag (a SAM, BAM or CRAM; `-L` an interval list) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `clean-sam` | CleanSam (a SAM, BAM or CRAM; soft-clips alignments past the end of their reference, MAPQ 0 on unmapped records) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `set-nm-md-and-uq-tags` | SetNmMdAndUqTags (a coordinate-sorted SAM, BAM or CRAM; `-R` required; `--is-bisulfite-sequence`, `--set-only-uq`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `set-nm-and-uq-tags` | SetNmAndUqTags (Picard's deprecated name of SetNmMdAndUqTags: the same options and output) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `add-or-replace-read-groups` | AddOrReplaceReadGroups (a SAM, BAM or CRAM; `--rglb`, `--rgpl`, `--rgpu`, `--rgsm` required; `--sort-order`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `revert-original-base-qualities-and-add-mate-cigar` | RevertOriginalBaseQualitiesAndAddMateCigar (a SAM, BAM or CRAM; `--sort-order`, `--restore-original-qualities`, `--max-records-to-examine`) | `-o` BAM (with `.bai` and `.md5` by default), SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`, its `.md5` and no index); nothing for a file in shape |
| `revert-sam` | RevertSam (a SAM, BAM or CRAM; `--sort-order`, `--sanitize`, `--output-by-readgroup`, `--output-map`, `--attribute-to-clear`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`); with `--output-by-readgroup` `-o DIR` gets `<ID>.bam` or `<ID>.sam` per read group, or `--output-map` names each file |
| `split-sam-by-library` | SplitSamByLibrary (a SAM, BAM or CRAM; a CRAM exits 2) | `-o DIR`, default the current directory: one BAM, or SAM text, per library |
| `split-sam-by-number-of-reads` | SplitSamByNumberOfReads (a SAM, BAM or CRAM; `--n-files` or `--n-reads`) | `-o DIR`: `shard_0001.bam` and on |
| `gather-bam-files` | GatherBamFiles (BAMs as positionals or `-i`, in the order to gather; a text file of paths, one per line; SAM or CRAM read record by record) | `-o` BAM, no metrics file |
| `calculate-read-group-checksum` | CalculateReadGroupChecksum (a SAM, BAM or CRAM; only its header is read) | the 32 hex digits of the checksum in `-o`, default beside the input |
| `quality-yield-s-n-v-q` | CollectQualityYieldMetricsSNVQ (`qa`, `qc`, `qg` and `qt` on every counted record; `--alternate-quality-attribute`, `--include-bq-histogram`) | one |
| `quality-yield-flow` | CollectQualityYieldMetricsFlow (a flow-based BAM: `PL` `ULTIMA` or `LS454` with `FO`, a signed `tp` on every PF record; `--include-bq-histogram`, `--flow-ignore-t0-tag`, `--flow-fill-empty-bins-value`, `--include-secondary-alignments`, `--include-supplemental-alignments`) | one |
| `umi-prevalence` | CollectUmiPrevalenceMetrics (`--barcode-tag`, `--barcode-bq`, `--minimum-mq`, `--minimum-barcode-bq`, `--filter-unpaired-reads`) | one histogram, no metrics row |
| `rrbs` | CollectRrbsMetrics (a coordinate-sorted SAM, BAM or CRAM; `-R` required) | `PREFIX.rrbs_summary_metrics`, `PREFIX.rrbs_detail_metrics` |
| `create-baf-regress-file` | CreateBafRegressMetricsFile (the text bafRegress prints) | `PREFIX.bafregress_metrics` |
| `create-verify-i-d-intensity-contamination-file` | CreateVerifyIDIntensityContaminationMetricsFile (the text VerifyIDIntensity prints) | `PREFIX.verifyidintensity_metrics` |
| `arrays-variant-calling` | CollectArraysVariantCallingMetrics (an arrays VCF with its index; `--dbsnp` required) | `PREFIX.arrays_variant_calling_{detail,summary}_metrics`, `PREFIX.arrays_control_code_summary_metrics` |
| `interval-list-tools` | IntervalListTools (interval lists as positionals or `-i`; `--second-input` for SUBTRACT, SYMDIFF and OVERLAPS) | `-o` interval list, or with `--scatter-count` above 1 the directory `-o` of `temp_NNNN_of_N/scattered.interval_list`; the `--output-value` count on standard output or in `--count-output`; no file without `-o` |
| `scatter-intervals-by-ns` | ScatterIntervalsByNs (a FASTA with its `.fai` and `.dict`; `--max-to-merge`, `--output-type`) | `-o` interval list of `ACGTmer` and `Nmer` runs, `-o -` standard output |
| `non-n-fasta-size` | NonNFastaSize (a FASTA with its `.fai` and `.dict`; `--intervals`) | the count and a line end, in `-o` or on standard output |
| `extract-sequences` | ExtractSequences (`--interval-list`, `-R` a FASTA with its `.fai`; `--line-length`) | `-o` FASTA: one record per interval, in file order |
| `normalize-fasta` | NormalizeFasta (a FASTA; `--line-length`, `--truncate-sequence-names-at-whitespace`) | the FASTA in `-o`, gzip under `.gz`, `.gzip` or `.bfq` |
| `merge-sam-files` | MergeSamFiles (SAM, BAM or CRAM files as positionals or `-i`; `--sort-order`, `--merge-sequence-dictionaries`, `--comment`, `--intervals`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `reorder-sam` | ReorderSam (a SAM, BAM or CRAM; `--sequence-dictionary` required, `-S`, `-U`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `fix-mate-information` | FixMateInformation (SAM, BAM or CRAM, several merged; `--sort-order`, `--add-mate-cigar`, `--ignore-missing-mates`, `--assume-sorted`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`); without `-o` the one input BAM rewritten in place |
| `filter-sam-reads` | FilterSamReads (a SAM, BAM or CRAM; `--filter` required, `--read-list-file`, `--interval-list`, `--tag`, `--tag-value`, `--sort-order`, `--write-reads-files`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`); `.reads` files beside it with `--write-reads-files` |
| `downsample-sam` | DownsampleSam (a SAM, BAM or CRAM; `--probability`, `--strategy`, `--random-seed`, `--accuracy`) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`); `--metrics-file` the QualityYieldMetrics of the records kept |
| `position-based-downsample-sam` | PositionBasedDownsampleSam (a SAM, BAM or CRAM file, read twice; `--fraction` required) | `-o` BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in `.cram` (with `-R`) |
| `sam-format-converter` | SamFormatConverter (a SAM, BAM or CRAM; every record unchanged; not `convert`, which converts metrics files) | `-o` SAM text for a name ending in `.sam`, a CRAM for one ending in `.cram` (with `-R`), a BAM for any other name |
| `compare-s-a-ms` | CompareSAMs (two SAM, BAM or CRAM files as positionals, the left then the right; `--lenient-header`, `--lenient-dup`, `--lenient-low-mq-alignment`, `--lenient-unknown-mq-alignment`, `--low-mq-threshold`, `--compare-mq`) | one SamComparisonMetric file; the header differences and the verdict on standard error; exit 1 when the files differ |
| `check-terminator-block` | CheckTerminatorBlock (a BGZF file: a BAM, a bgzip VCF; its last 64 KiB are read) | `HAS_TERMINATOR_BLOCK`, `HAS_HEALTHY_LAST_BLOCK` or `DEFECTIVE` on standard output; exit 100 on `DEFECTIVE` |
| `validate-sam-file` | ValidateSamFile (a SAM, BAM or CRAM; `--mode`, `--max-output`, `--ignore`, `--ignore-warnings`, `--skip-mate-validation`, `--reference-sequence`, `--is-bisulfite-sequenced`, `--validate-index`, `--index-validation-stringency`) | Picard's report on standard output or to `-o` (`--format picard` only); exit 0 to 3, 255 when Picard throws |
| `sam-error` | CollectSamErrorMetrics (a coordinate-sorted SAM, BAM or CRAM; `-R` with its `.fai` and `.dict`; `--error-metrics` repeated, `--vcf`, `--intervals`, `--min-mapping-q`, `--min-base-q`, `--prior-q`, `--max-loci`, `--long-homopolymer`, `--location-bin-size`, `--probability`, `--interval-iterator`, `--file-extension`) | `PREFIX.<error>_by_<stratifiers>` plus `--file-extension`, one file per directive; the 26 defaults without `--error-metrics` |
| `bait-designer` | BaitDesigner (an interval list as the positional or `--targets`; `-R` a FASTA read start to end, a `.dict` beside it must equal the list's; `--design-name` required, `--design-strategy`, `--bait-size`, `--bait-offset`, `--minimum-baits-per-target`, `--padding`, `--repeat-tolerance`, `--pool-size`, `--fill-pools`, `--design-on-target-strand`, `--merge-nearby-targets`, `--output-agilent-files`, `--left-primer`, `--right-primer`) | `-o DIR` (default `NAME` in the current directory): `NAME.targets.interval_list`, `.baits.interval_list`, `.design_parameters.txt`, `.design.fasta`, `.poolN.design.fasta` and `.txt` |
| `illumina-lane` | CollectIlluminaLaneMetrics (an Illumina run folder as the positional or `--run-directory`: its `InterOp/TileMetricsOut.bin`, version 2 or 3, and for version 3 the `EmpiricalPhasingMetricsOut.bin` files; `--output-prefix` required, `--read-structure` (default the `Read` elements of `RunInfo.xml`), `--file-extension`, `--validation-stringency`) | `-o DIR`: `PREFIX.illumina_lane_metrics` and `PREFIX.illumina_phasing_metrics`, each with `--file-extension` added with no dot |
| `check-illumina-directory` | CheckIlluminaDirectory (a `BaseCalls` directory as the positional or `--basecalls-dir`; `--read-structure` and `--lanes` required, `--tile-numbers`, `--data-types`, `--verbosity`; `--fake-files` and `--link-locs` true refused) | Picard's log lines on standard error; on a failed check `./errors.count` in the working directory and exit 1 |
| `hi-seq-x-pf-fail` | CollectHiSeqXPfFailMetrics (a `BaseCalls` directory as the positional or `--basecalls-dir`; `--lane` required, `--prob-explicit-reads`, `--num-processors`, `--n-cycles`) | `PREFIX.pffail_summary_metrics`, and with `--prob-explicit-reads` above 0 `PREFIX.pffail_detailed_metrics`; exit 4 and no file when a tile fails while it is read |
| `extract-illumina-barcodes` | ExtractIlluminaBarcodes (a `BaseCalls` directory as the positional or `--basecalls-dir`; `--lane` (repeatable) and `--read-structure` required; `--barcode` (repeatable) or `--barcode-file`; `--output-dir`, `--max-mismatches`, `--min-mismatch-delta`, `--max-no-calls`, `--minimum-base-quality`, `--compress-outputs`, `--num-processors`, `--distance-mode`) | the `BarcodeMetric` file and one `s_<lane>_<tile>_barcode.txt[.gz]` per tile in `--output-dir`; exit 4 and no file when a tile fails while it is read |
| `illumina-basecalling` | CollectIlluminaBasecallingMetrics (a `BaseCalls` directory as the positional or `--basecalls-dir`; `--lane` and `--read-structure` required; `--input` (the barcode list), `--barcodes-dir`) | one `IlluminaBasecallingMetrics` row per barcode, then the lane row |
| `illumina-basecalls-to-fastq` | IlluminaBasecallsToFastq (a `BaseCalls` directory as the positional or `--basecalls-dir`; `--lane`, `--read-structure` and `--run-barcode` required; `-o` (`OUTPUT_PREFIX`) or `--multiplex-params`; `--machine-name`, `--flowcell-barcode`, `--read-name-format`, `--compress-outputs`, `--match-barcodes-inline`, `--trimming-quality`, `--adapters-to-check`) | `{prefix}.{n}.fastq[.gz]`, `.barcode_{n}` and `.index_{n}` per sample, plus optional `--metrics-file` |
| `illumina-basecalls-to-sam` | IlluminaBasecallsToSam (a `BaseCalls` directory as the positional or `--basecalls-dir`; `--lane`, `--read-structure` and `--run-barcode` required; `-o` (`OUTPUT`) with `--sample-alias` or `--library-params` / `--barcode-params`; `--sequencing-center`, `--match-barcodes-inline`, `--barcode-population-strategy`, `--include-barcode-quality`, `--process-single-tile`) | unaligned SAM, BAM or CRAM per sample, plus optional `--metrics-file` |
| `bpm-to-normalization-manifest-csv` | BpmToNormalizationManifestCsv (a `.bpm` file; `--cluster-file` `.egt` and `-o` required; best effort, tier D) | Illumina `.bpm.csv` normalization manifest |
| `compare-gtc-files` | CompareGtcFiles (two `.gtc` files; `--bpm-file` required; best effort, tier D) | differences table on stdout, warnings/errors on stderr; exit 1 when files differ |
| `create-extended-illumina-manifest` | CreateExtendedIlluminaManifest (an Illumina `.csv` manifest; `-R` reference FASTA, `-o` and `--report-file` required; `--cluster-file`, `--dbsnp-file`, `--bad-assays-file`, `--flag-duplicates`, `--supported-build`/`--supported-reference-file`/`--supported-chain-file`; best effort, tier D) | extended manifest CSV, report file, and optional bad-assays CSV |
| `gtc-to-vcf` | GtcToVcf (a `.gtc` file; `-o`, `--extended-illumina-manifest`, `--cluster-file`, `--bpm-file`, `-R` (GRCh37), and `--sample-alias` required; optional `--gender-gtc`, `--fp-vcf`, `--expected-gender`, `--pipeline-version`, `--analysis-version-number`, `--do-not-allow-calls-on-zeroed-out-assays`; best effort, tier D) | sorted, indexed VCF/VCF.GZ/BCF |
| `vcf-to-adpc` | VcfToAdpc (one or more array VCFs or `.list` files; `-o`, `--samples-file`, and `--num-markers-file` required) | `.adpc.bin` binary intensity file, samples file, and marker-count file |
| `fastq` | CollectFastqMetrics (not a Picard tool: single-pass FASTQ QC on plain/gzip/bgzip `FASTQ` and optional `FASTQ2`; `--overrepresented-output`, `--tile-quality-output`, `--adapter-sequence`, `--adapter-kmer`, `--quality-format`, `--overrepresented-prefix-length`, `--overrepresented-min-pct`, `--stop-after`; preset `fastq`) | `FastqMetrics` + per-cycle quality/base/adapter histogram |
| `variant-qc` | CollectVariantQcMetrics (not a Picard tool: single-pass VCF/BCF QC matching `bcftools stats` site and per-sample counts; `--pass-only`, `--sample`, `--intervals`) | `VariantQcMetrics` + signed indel-length histogram |
| `stratified-concordance` | CollectStratifiedConcordanceMetrics (not a Picard tool: truth-vs-call VCF benchmarking with parsimonious left-alignment against `-R`, indel size-bin stratification, and optional diploid haplotype variant-path matching `--match-mode HAPLOTYPE`; `--truth-sample`, `--call-sample`, `--confident-regions`, `--pass-only`, `--match-genotype`, `--haplotype-window`) | `StratifiedConcordanceMetrics` |
| `identity` | CollectIdentityMetrics (not a Picard tool: single-pass sample SNP identity over common autosomal sites, portable `SiteCounts` sketch via `--sketch-output`, optional `--compare-sketch` IBS0/IBS2/LOD) | `IdentityMetrics` |
| `contamination` | CollectContaminationMetrics (not a Picard tool: MLE DNA sample contamination `FREEMIX` over common autosomal SNPs with `STATUS=INCOMPLETE` below `--min-sites` default 5,000) | `ContaminationMetrics` |
| `relatedness` | CollectRelatednessMetrics (not a Picard tool: pairwise KING-robust relatedness and relationship inference over explicitly passed `SiteCounts` sketch files; refuses directories) | `RelatednessMetrics` |
| `fragment` | CollectFragmentMetrics (not a Picard tool: cfDNA fragment-length distribution reusing `CollectInsertSizeMetrics`, short/mononucleosome/dinucleosome ratios, and 5' 4-mer end-motif diversity / `--end-motif-output`) | `FragmentMetrics` |
| `split-vcfs` | SplitVcfs (a VCF, plain, gzip or BGZF; `--strict`, `--sequence-dictionary`, `--create-index`) | `PREFIX.snp.vcf.gz` and `PREFIX.indel.vcf.gz` with a `.tbi` each, or `--snp-output` and `--indel-output` |
| `rename-sample-in-vcf` | RenameSampleInVcf (a one-sample VCF; `--new-sample-name`, `--old-sample-name`) | `-o` VCF, block-compressed for a name ending in `.gz`; `.tbi` only with `--create-index` |
| `make-sites-only-vcf` | MakeSitesOnlyVcf (a VCF; `--sample` repeated) | `-o` VCF, block-compressed with a `.tbi` for a name ending in `.gz` |
| `update-vcf-sequence-dictionary` | UpdateVcfSequenceDictionary (a VCF; `--sequence-dictionary`) | `-o` VCF, block-compressed for a name ending in `.gz`; a `.tbi` or `.idx` only with `--create-index` |
| `filter-vcf` | FilterVcf (a VCF; `--min-ab`, `--min-dp`, `--min-gq`, `--max-fs`, `--min-qd`) | `-o` VCF, block-compressed with a `.tbi` for a name ending in `.gz`, else plain with an `.idx` |
| `make-vcf-sample-name-map` | MakeVcfSampleNameMap (VCFs of one sample each, as positionals or `-i`) | `-o` sample map: the input as given, a tab, the sample |
| `fix-vcf-header` | FixVcfHeader (a VCF; `--header`, `--enforce-same-samples`, `--check-first-n-records`) | `-o` VCF with a `.tbi` beside a `.vcf.gz`, an `.idx` beside a `.vcf` |
| `gather-vcfs` | GatherVcfs (VCFs or lists of them, as positionals or `-i`) | `-o` VCF: the records of every input under the first header |
| `liftover-vcf` | LiftoverVcf (a VCF, positional or `-i`; `--chain`, `--reference-sequence`, `--reject`) | `-o` VCF: the lifted records sorted by the target dictionary with a `.tbi` or `.idx`; `--reject` VCF: the others, each reason a filter |
| `vcf-format-converter` | VcfFormatConverter (a VCF, bgzip VCF or BCF; `--require-index`, `--create-index`) | `-o` BCF 2.1 for a name ending `.bcf`, else VCF; `.idx` beside a `.vcf` or `.bcf`, `.tbi` beside a `.vcf.gz` |
| `sort-vcf` | SortVcf (VCFs, as positionals or `-i`; `--sequence-dictionary`, `--max-records-in-ram`, `--tmp-dir`) | `-o` VCF: every record sorted by contig and position, a `.tbi` beside a `.vcf.gz`, an `.idx` beside a `.vcf` |
| `merge-vcfs` | MergeVcfs (VCFs or lists of them, as positionals or `-i`) | `-o` VCF: the records of every input merged by contig and start under the merged header |
| `find-mendelian-violations` | FindMendelianViolations (a VCF, no index needed; `--trios` a PED file; `--min-gq`, `--min-dp`, `--min-het-fraction`, `--skip-chroms`, `--male-chroms`, `--female-chroms`, `--pseudo-autosomal-regions`, `--tab-mode`) | `-o` the MendelianViolationMetrics file; `--vcf-dir` one VCF of violations per family |
| `combine-genotyping-array-vcfs` | CombineGenotypingArrayVcfs (arrays VCFs of one site list or lists of them, as positionals or `-i`) | `-o` VCF: one record per site with every sample, always a `.tbi` or `.idx` |
| `merge-ped-into-vcf` | MergePedIntoVcf (a one-sample VCF; `--ped-file`, `--map-file`, `--zcall-thresholds-file`, `--zcall-version`) | `-o` VCF with a `.tbi` beside a `.vcf.gz`, an `.idx` beside a `.vcf`: the zCall genotype of each record |
| `lift-over-interval-list` | LiftOverIntervalList (an interval list; `--chain`, `--sequence-dictionary`, `--min-liftover-pct`, `--reject`, `--verbosity`) | `-o` the lifted interval list, sorted under the target dictionary; `--reject` the intervals no chain lifted; exits 1 when any was rejected |
| `sort-gff` | SortGff (a GFF3 named `.gff3`, `.gff`, `.gff3.gz` or `.gff.gz`; `--sequence-dictionary`, `--n-records-in-memory`, `--tmp-dir`) | `-o` GFF3: comments, sequence regions, then the features sorted by contig and start with `###` flush lines |
| `fastq-to-sam` | FastqToSam (a FASTQ, or two of a pair, positional or `--fastq` and `--fastq2`; `--sample-name`, the read group options, `--sort-order`, `--quality-format`, `--use-sequential-fastqs`) | `-o` BAM, SAM text for `.sam`, CRAM for `.cram`: one unaligned record per FASTQ record under `@HD`, one `@RG` and the `@CO` lines |
| `bam-to-bfq` | BamToBfq (a SAM, BAM or CRAM; `--flowcell-barcode`, `--lane` or `--output-file-prefix`, `--paired-run` required, `--reads-to-align`, `--read-chunk-size`, `--read-name-prefix`, `--run-barcode`, `--include-non-pf-reads`, `--clip-adapters`, `--bases-to-write`, `--compression-level`) | `-o DIR` (Picard: `ANALYSIS_DIR`): `PREFIX.CHUNK.END.bfq` files, each one gzip member |

A verb runs its tool through the registry, so `bammetrics gc-bias BAM -R ref.fa -o P` and
`bammetrics CollectGcBiasMetrics I=BAM R=ref.fa O=P.gc_bias.detail_metrics
S=P.gc_bias.summary_metrics` write the same metrics (the `StringHeader` command line lists
the options in the order the verb passes them). `crates/cli/tests/grammar.rs` checks that
for every tool.

`oxo-g` follows the naming rule: `CollectOxoGMetrics` without `Collect` and `Metrics` is
`OxoG`, two words in kebab case. It writes one `CpcgMetrics` row per context and library.
`--context-size N` sets the bases on each side of the C (default 1, at most 4 without
`--contexts`), and each `--contexts ACA` adds one context to report:

```bash
bammetrics oxo-g sample.bam -R ref.fa -o sample.oxog_metrics
bammetrics oxo-g sample.bam -R ref.fa --contexts CCG --contexts TCG --db-snp dbsnp.vcf
```

`multiple-metrics --program X` adds to Picard's default five programs, as `PROGRAM=` does;
`--program null` first clears them. The accumulate verbs and `bed-to-interval-list` are
listed here because the registry runs them; they are described under post and prepare,
as is `create-sequence-dictionary`.

`coverage-gaps` and `sex-check` are the two clinical checks of
[docs/06](06_clinical_checks.md), with no Picard counterpart. `bammetrics coverage-gaps
BAM --panel panel.bed --gaps-file gaps.bed -o gaps.txt` writes one
`CoverageGapMetrics` row (`PCT_REPORTABLE`, `GAP_COUNT`, `LARGEST_GAP`,
`PCT_TARGETS_COMPLETE`, a histogram of gap lengths) and the BED of maximal runs of target
bases under `--min-depth` (default 20); its depth is the `CollectHsMetrics` per-base depth,
so `--min-depth 20` gives `PCT_TARGET_BASES_20X`. `bammetrics sex-check BAM --sex male`
writes one `SexCheckMetrics` row: reads per base on X, Y and the autosomes against the
`@SQ` lengths (or the target bases with `--targets`), the ratios, `INFERRED_SEX`
(`FEMALE`, `MALE`, `UNKNOWN`) and `SEX_MATCH` against the declaration.

`bammetrics mt-copy-number BAM -o mt.txt` writes one `MtCopyNumberMetrics` row per
accumulation unit: mean depth on the mitochondrial contig (`chrM`, `MT`, `M` or `chrMT`,
or `--mt-contig`) and on the autosomes from aligned bases at base and mapping quality 20,
and `MT_COPY_NUMBER`, 2 x their ratio ([docs/06](06_clinical_checks.md) section 6). With
`--targets` on an exome the value is a ratio between off-target and on-target depth, not
a copy number. A header without a mitochondrial contig is a usage error naming
`MT_CONTIG` (exit 2; the Picard face exits 1, as for every error there).

`bammetrics adapter-content BAM -o adapters.txt` writes one `AdapterContentMetrics` row
per accumulation unit, read end (`FIRST`, `SECOND`, `UNPAIRED`) and adapter: reads, reads
whose bases in sequencing order hold the adapter's first 12 bases exactly, their mean
start and `PAIR_READ_THROUGH`, the proper pairs with an insert shorter than the read
([docs/06](06_clinical_checks.md) section 7). The `## HISTOGRAM` section is FastQC's
cumulative Adapter Content curve, one column per unit, read end and adapter. The
default adapters are FastQC's six; each `--adapter-sequence NAME=SEQ` replaces them.
Unmapped records count, secondary and supplementary ones do not.

`bammetrics duplicate-by-tile marked.bam -o tiles.txt` writes one `DuplicateByTileMetrics`
row per flowcell lane and tile of the read names, one per lane, one `UNPARSED` row for
names without a tile and one `ALL` row ([docs/06](06_clinical_checks.md) section 8). The
counts are those of `CollectDuplicateMetrics`, from the duplicate flags in the file, so the
`ALL` row equals its totals. `OPTICAL_DUPLICATES` needs the `DT:Z:SQ` tags of
`mark-duplicates --tagging-policy All`; `chain in.bam + mark-duplicates --tagging-policy
All + duplicate-by-tile` marks and counts in one read. `TILE_OUTLIER` is `Y` for a tile
more than `--outlier-sd` (default 3) robust standard deviations, and at least 0.005, above
its lane's median.

`exon-coverage` reports the depth of every exon of an annotation, with no Picard
counterpart ([exon_coverage.md](exon_coverage.md)). `bammetrics exon-coverage BAM
--annotation genes.gtf.gz --gene BRCA1 --gene BRCA2 --canonical --summary-output genes.txt
-o exons.txt` writes one `ExonCoverageMetrics` row per exon and one `GeneCoverageMetrics`
row per gene and per transcript, with the `CollectHsMetrics` per-base depth, so an exon's
`MEAN_DEPTH` and `MINIMUM_DEPTH` are the `mean_coverage` and `min_coverage` of
`PER_TARGET_COVERAGE` for the same interval.

`telomere` measures telomeric read content as TelSeq does, with no Picard counterpart
([telomere.md](telomere.md)). `bammetrics telomere BAM --level READ_GROUP -o tel.txt`
writes one `TelomereMetrics` row per accumulation unit: primary reads that are not QC
failures, unmapped reads included, the reads with at least 7 copies of TTAGGG or CCCTAA
(`-K` sets the 7), the reads of 48 to 52 percent GC and `ESTIMATED_LENGTH_KB`, TelSeq's
telomere length in kb. The histogram counts reads by repeat count.

### The 0.12 subcommands

`insert-size`, `alignment-summary`, `quality-yield`, `hs-metrics` and `collect` were clap
subcommands up to 0.12. They are verbs now, with every flag and default kept, and every
command that worked writes the same bytes (the golden suite holds them). The four tool verbs
also write the `StringHeader` line the subcommand wrote, which lists every option with its
value.

- `insert-size`: `-M` (MINIMUM_PCT), `--deviations`, `-W` (HISTOGRAM_WIDTH),
  `--min-histogram-width` (MIN_HISTOGRAM_WIDTH, also `--minimum-histogram-width`) and `--include-duplicates`. Like Picard,
  it writes no file when no orientation is kept (single-end input, for example).
- `alignment-summary`: `-R` (a FASTA with a `.fai`, read one contig at a time),
  `--max-insert-size`, `--expected-pair-orientation`, `--adapter-sequence`,
  `--collect-alignment-information`, `--is-bisulfite-sequenced`, `--level` and
  `--stop-after`. The two list options add to Picard's default (`[FR]`, six Illumina
  adapters) and `null` clears it. Without `-R` every row is written and no base counts as a
  mismatch. With `-R` the BAM `@SQ` lines must match the `.fai` (names, lengths, order) and
  the records must be coordinate sorted, or it exits 1 as Picard does.
- `quality-yield`: `--use-original-qualities <bool>` (`OQ`; default true, so an `OQ` tag
  replaces `QUAL`), `--include-secondary-alignments`, `--include-supplemental-alignments`.
  It needs no index and no sort order.
- `hs-metrics`: `--bait-intervals` and `--target-intervals` (repeatable; `BI`, `TI`;
  `--baits` and `--targets` too), `--panel FILE` for both, `--bait-set-name` (`N`), `-R`
  (needed for `AT_DROPOUT` and `GC_DROPOUT`), `--minimum-mapping-quality` (`MQ`, 20),
  `--minimum-base-quality` (`Q`, 20), `--clip-overlapping-reads <bool>` (true),
  `--include-indels`, `--coverage-cap` (`covMax`, 200), `--near-distance` (250) and
  `--sample-size` (10000). An interval file is an interval list when its first line starts
  with `@` (the `@SQ` lines must equal the BAM's), otherwise BED (0-based, read against the
  BAM header). Picard 3.5.0 refuses BED files; BAMmetrics reads them as `BedToIntervalList`
  would convert them. The `HET_SNP_SENSITIVITY` simulation draws 10000 x 201 qualities from
  the same `java.util.Random(51)` stream as Picard, about 0.7 s. `--per-base-coverage FILE`
  writes Picard's per-base file: a `chrom pos target coverage` header, then one line per base
  of every merged target in interval order with the 1-based position, the target name (names
  of merged targets joined by `|`) and the high-quality depth; a name ending in `.gz` is
  BGZF-compressed.

### collect

Several metrics on one read of the BAM, one Picard file each under `-o PREFIX` (default
`./<bam stem>`; it was a usage error before 0.13.0): `PREFIX.quality_yield_metrics`,
`.alignment_summary_metrics`, `.insert_size_metrics` and `.hs_metrics`. `--hs BAITS
TARGETS` adds one `CollectHsMetrics` run and may be repeated; with more than one, each file
is `PREFIX.<BAIT_SET>.hs_metrics`. `--hs-per-base` also writes each run's per-base coverage,
named as its HS file with `.per_base_coverage` in place of `.hs_metrics`; without `--hs` it
is a usage error. `-R` goes to alignment summary and hs. `-o -` is an error, as on the
other multi-file verbs. `--metric` (or `-m`) picks a subset, comma separated, of
`quality-yield`, `alignment-summary`, `insert-size` and `hs` (default the first three, plus
hs with `--hs`); another name exits 2 with the list. Every other option is Picard's
default. A metric that fails (an unsorted BAM with `-R`, for example) writes no file and
exits 1 after the others are written. In `collect` each metric runs on a thread of its own,
fed the same record batches in file order. `collect` takes `I=` and `O=` as well. Timings
are in [docs/benchmarks.md](benchmarks.md).

```bash
bammetrics collect in.bam -o out/sample -R ref.fa \
    --hs panel.bed panel.bed --hs baits.interval_list panel.bed
```

For the by-cycle tools and gc bias on one read, use `multiple-metrics` (see the chaining
examples).

### bam-index-stats

```bash
bammetrics bam-index-stats sample.bam
bammetrics bam-index-stats sample.bam --format tsv       # the lines samtools idxstats prints
bammetrics bam-index-stats sample.cram -R ref.fa -o stats.txt
bammetrics BamIndexStats I=sample.bam
```

Picard's `BamIndexStats` reads the index beside the BAM and prints one line per `@SQ`
line of the header, `NAME length=<tab>LENGTH<tab>Aligned= N<tab>Unaligned= N`, then
`NoCoordinateCount= N`. The counts are the mapped and unmapped record counts `samtools
index` stores in the metadata bin of each reference and the trailing count of records
without a coordinate. Both faces print that text byte for byte; the verb writes it to `-o`.
Picard has no `OUTPUT` option, so `O=` on the Picard face exits 1 with `Unrecognized
option: O`, as in Picard.

- The index is found as htsjdk finds it: `x.bai`, `x.csi`, `x.bam.bai`, `x.bam.csi` beside
  `x.bam`, in that order, then the same names beside the file a symbolic link points to.
  A CSI index holds the same counts. Without one both tools exit 1 with `No index for bam
  file x.bam`.
- A reference the index has no metadata for prints `Aligned= 0` and `Unaligned= 0`. A header
  with more `@SQ` lines than the index has references exits 1 (Picard throws
  `ArrayIndexOutOfBoundsException` after printing the lines it could; BAMmetrics prints
  nothing and names both counts). An index with more references than the header prints the
  header's references, as Picard does.
- A CRAM has no `.bai`: with `-R` its records are counted (a record without a reference has
  no coordinate, one with a reference is unaligned when its unmapped flag is set, aligned
  otherwise), which gives the text Picard prints for the BAM of the same records. Picard
  3.5.0 opens the CRAM as a BAM and fails. A BAM on standard input (`-`) is counted the same
  way; `--threads` applies to those reads only.
- `--format json`, `jsonl`, `tsv` and `human` print one row per reference (`reference`,
  `length`, `aligned`, `unaligned`) and a last row `*` whose `unaligned` is the
  `NoCoordinateCount`, the row `samtools idxstats` prints; the tsv body is that command's
  output. The json forms carry `--sample` (default the first `@RG SM`).
- `ASSUME_SORTED` is rejected, as Picard rejects it. `VALIDATION_STRINGENCY`, `QUIET` and
  the other plumbing options are accepted and ignored.

### view-sam

```bash
bammetrics view-sam sample.bam | less -S
bammetrics view-sam sample.bam --header-only
bammetrics view-sam sample.cram -R ref.fa --alignment-status Unaligned --records-only
bammetrics view-sam sample.bam --interval-list targets.interval_list -o on_target.sam
bammetrics view-sam reads.sam.gz --validation-stringency LENIENT
bammetrics ViewSam I=sample.bam PF_STATUS=PF
```

Picard's `ViewSam`: the header and every record as SAM text, as htsjdk writes it. Both
faces print it on standard output as the file is read; the verb writes it to `-o`. The
text is byte for byte what Picard prints (`tests/concordance/test_view_sam.py`).

- The header is re-encoded: an `@HD` line first with `VN` in front (`@HD VN:1.6` when the
  input has none), then the `@SQ`, `@RG`, `@PG` and `@CO` lines, each with `SN` and `LN`
  or `ID` first. The version the file states is kept.
- A record's tags come in htsjdk's order (by the second character of the name, then the
  first), a repeated tag once with its last value, every integer as `i`, an `H` value as
  `B:c`, a float as Java prints it (`1.5`, `1.0E-10`).
- `--alignment-status Aligned|Unaligned|All` keeps records by the unmapped flag,
  `--pf-status PF|NonPF|All` by the QC-fail flag. The values are case-sensitive, as in
  Picard.
- `--header-only` prints the header and reads no record. `--records-only` prints no
  header. Both together exit 1 (`Cannot specify both HEADER_ONLY=true and
  RECORDS_ONLY=true.`).
- `--interval-list FILE` keeps the records that overlap an interval of the list. Picard
  has two paths and BAMmetrics follows the one Picard would take. With a `.bai`, `.csi`
  or `.crai` beside the input, Picard queries the index: an unmapped record placed with
  its mate matches by its start. Without one (SAM text, a pipe), Picard scans: reading
  stops after the last interval and an unmapped record never matches. BAMmetrics opens
  no index. It reads the whole file and applies the same test.
- Picard has no `OUTPUT` option: `O=` on the Picard face exits 1 (`Unrecognized option:
  O`). `ASSUME_SORTED` is rejected too.
- `--format json`, `jsonl`, `tsv` and `human` give one row per record (`QNAME`, `FLAG`,
  `RNAME`, `POS`, `MAPQ`, `CIGAR`, `RNEXT`, `PNEXT`, `TLEN`, `SEQ`, `QUAL`, `TAGS`) and
  no header line of the SAM. Rows are held in memory: at most 256 MiB of SAM text. The
  default form streams and has no limit.
- A closed standard output (`| head`) ends the run with exit 1 and no message, as
  Picard's `PrintStream.checkError` does.

### sort-sam

```bash
bammetrics sort-sam sample.bam -o sample.qname.bam --sort-order queryname
bammetrics sort-sam sample.qname.bam -o sample.sorted.bam --sort-order coordinate --create-index
bammetrics sort-sam reads.sam -o reads.sorted.sam --sort-order coordinate
bammetrics sort-sam big.bam -o big.sorted.bam -SO coordinate --max-records-in-ram 2000000 --tmp-dir /scratch
bammetrics SortSam I=sample.bam O=sample.sorted.bam SORT_ORDER=coordinate
```

Picard's `SortSam`: every record of a BAM, CRAM or SAM in `queryname`, `coordinate` or
`duplicate` order (the three Picard 3.5.0 takes; `unsorted` and `unknown` exit as Picard
exits). The output is a BAM, SAM text for a name ending in `.sam`, or a CRAM for a name
ending in `.cram` (with `-R`; KNOWN_DIFFERENCES.md, CRAM output), the records Picard
writes in Picard's order (`tests/concordance/test_sort_sam.py`: decoded records for BAM,
bytes for SAM text; `test_cram_writer.py` for the CRAM).

- The header is the input's with `SO` set and `@HD VN:1.6`. `GO`, `SS`, every other line
  and every field stay, and no `@PG` line is added, as in Picard.
- `queryname` is htsjdk's `SAMRecordQueryNameComparator` (name by bytes, first of pair
  before second, forward before reverse, primary before secondary and supplementary, `HI`),
  `coordinate` its coordinate comparator (unplaced records last), `duplicate` its duplicate
  comparator, which needs the `MC` tag on every mapped record of a pair with a mapped mate,
  and on an unmapped record with a mapped mate when another record ties with it.
  Records with equal keys keep their input order.
- `--max-records-in-ram N` (default 500,000) records are sorted in memory per run; more
  spill to `--tmp-dir` as sorted runs (BGZF level 3, mode 0600, removed at the end, on a
  failure and on a signal) and are merged with ties to the earlier run.
- `--create-index` writes `out.bai` beside a coordinate-sorted BAM and nothing beside SAM
  text, as Picard; `--create-md5-file` writes `out.bam.md5` (or `out.sam.md5`);
  `--compression-level` sets the BGZF level. A CRAM input needs `-R`, and its records get
  the `MD` and `NM` tags htsjdk rebuilds.
- `-o out.cram` writes a CRAM against `-R` (KNOWN_DIFFERENCES.md, CRAM output);
  `--create-index` with it exits 2. Each contig of the header is found in the FASTA by
  its name, so the FASTA may hold more contigs or hold them in another order; a record on
  a contig the FASTA lacks exits 1. This holds for every verb that writes a CRAM. An `-o`
  that is the input (a link or a hard link included) exits 2 and replaces nothing.

### add-comments-to-bam

```bash
bammetrics add-comments-to-bam sample.bam -o sample.noted.bam --comment "library prep v2"
bammetrics add-comments-to-bam sample.bam -o sample.noted.bam -C first -C second --create-index
bammetrics AddCommentsToBam I=sample.bam O=sample.noted.bam COMMENT="library prep v2"
```

Picard's `AddCommentsToBam`: the input header with one `@CO` line per `--comment` after the
header's own, then every record of the BAM, byte for byte (`tests/concordance/test_add_comments_to_bam.py`).

- The input must be a BAM, as Picard's block copy needs: a name ending in `.sam` exits 1
  with `SAM files are not supported`, and a CRAM or SAM text under another name exits 1.
- A comment that starts with `@CO` and a tab keeps one prefix; a newline exits 2. Other
  characters go out as htsjdk writes them (`é` as the byte 0xE9).
- No `@PG` line is added. A header without `@HD` gets `@HD VN:1.6`, as htsjdk writes it.
- `--create-index` writes `out.bam.bai` (Picard's block copy names it so) under a header
  that says `SO:coordinate`, `SO:unsorted` or has no `@HD`, and no index under another
  order, as htsjdk's indexer does; `--create-md5-file` writes `out.bam.md5`. An `-o` ending in `.sam`
  exits 2: Picard writes BAM bytes under that name.
- In a chain the step adds the comments to the stream at its position: `bammetrics chain
  in.bam + add-comments-to-bam -C note + write out.bam`.

### replace-sam-header

```bash
bammetrics replace-sam-header sample.bam --header new_header.sam -o sample.reheadered.bam
bammetrics replace-sam-header reads.sam --header other.bam -o reads.reheadered.sam
bammetrics ReplaceSamHeader I=sample.bam HEADER=new_header.sam O=sample.reheadered.bam
```

Picard's `ReplaceSamHeader`: the header of `--header` (SAM text, a BAM or a CRAM, read at
`--validation-stringency`; its records are not read), then every record of the input
(`tests/concordance/test_replace_sam_header.py`).

- An input named `.bam` is a block copy, as in Picard: each record keeps its reference
  index and takes the name the new dictionary gives it. The new `SO` must be `unsorted` or
  the input's. `--create-index` writes `out.bam.bai`.
- Any other input (SAM text, a CRAM with `-R`, a BAM under another name) is read at
  `SILENT`: each record keeps its reference name and takes that name's index in the new
  dictionary. A name the dictionary lacks exits 1 (`Reference index for 'chr1' not found
  in sequence dictionary.`). The two `SO` values must be equal. The output may be SAM text,
  and `--create-index` writes `out.bai`.
- No `@PG` line is added; `SO`, `VN` and every other line are the ones `--header` gives.
- Two cases where Picard writes a file no reader opens exit 1 here: a block-copied record
  whose reference index the new dictionary does not have, and a block copy into a `.sam`
  name (exit 2).
- In a chain the step replaces the header of the stream at its position and every record
  keeps its reference index, as in a block copy.

### add-o-a-tag

```bash
bammetrics add-o-a-tag sample.bam -o sample.oa.bam
bammetrics add-o-a-tag sample.cram -R ref.fa -L targets.interval_list -o sample.oa.sam
bammetrics AddOATag I=sample.bam O=sample.oa.bam INTERVAL_LIST=targets.interval_list
```

Picard's `AddOATag`: each record's alignment appended to its `OA` tag, then every record
(`tests/concordance/test_add_o_a_tag.py`).

- The entry is `RNAME,POS,STRAND,CIGAR,MAPQ,NM;`, for example `chr1,1001,+,50M,60,2;`. An
  unmapped record, placed or not, gets `*,0,+,*,255,;` (`-` with the reverse flag).
- `NM` prints as Java prints the tag's value: an integer in decimal, a float as
  `Float.toString`, a `Z` or `A` value as its text. Without `NM` the field is empty
  (`chr1,1001,+,50M,60,;`).
- The entry goes after the record's own `OA` value. `OA` becomes a `Z` tag at its place in
  htsjdk's tag order. Secondary and supplementary records are tagged as any other.
- `-L` (`INTERVAL_LIST`) takes an interval list with its own `@SQ` lines; contigs match by
  name. Only a record without the unmapped flag that shares a base with an interval gets
  the tag; its span runs from `POS` over the reference bases of its CIGAR, so a CIGAR
  without one never overlaps. A BED exits 1 with `Interval list file must contain
  header.`, as in Picard. A name ending in `.gz`, `.gzip` or `.bfq` is read through gzip,
  as htsjdk reads it. In a chain the list is read before the first read of the source.
- An `NM` or `OA` value that is an array or `H` exits 1: Picard prints it as a Java object
  reference (`[B@1a2b3c`), which changes from run to run.
- The writer checks the header's order, as Picard's presorted writer does. No `@PG` line
  is added. `--create-index` writes `out.bai` for `out.bam` and `out.dat.bai` for
  `out.dat`, as htsjdk names it. CRAM records get `MD` and `NM` as htsjdk decodes them, so
  their entries carry the `NM` htsjdk computes.
- SAM text is written for a name ending in `.sam`, lower case; `OUT.SAM` is a BAM, as in
  Picard. A name ending in `.cram` is a CRAM against `-R`, as in Picard
  (KNOWN_DIFFERENCES.md, CRAM output).
- An `@HD SO` value htsjdk does not name fails at `VALIDATION_STRINGENCY=STRICT` (`Found
  non-conforming header SO tag`), as in Picard. At `LENIENT` and `SILENT` it is written
  `SO:unknown`.
- In a chain the step tags the records of the stream at its position:
  `bammetrics chain in.bam + add-o-a-tag -L targets.interval_list + write out.bam`.

### clean-sam

```bash
bammetrics clean-sam sample.bam -o sample.clean.bam
bammetrics clean-sam reads.sam -o reads.clean.sam
bammetrics CleanSam I=sample.bam O=sample.clean.bam CREATE_INDEX=true
```

Picard's `CleanSam`: every record of the input with three fixes
(`tests/concordance/test_clean_sam.py`).

- A mapped record whose alignment ends past the end of its reference is soft-clipped at
  the end of its CIGAR, whatever its strand. Its start stays. The clip point is the read
  length less the overhang, so a deletion or insertion before it moves it, as in Picard:
  `10M5D10M` 5 bases past the end becomes `10M5D6M4S`. A trailing `H` stays after the new
  `S` (`20M5H` becomes `11M9S5H`).
- The `MC` tag of a paired record whose mate is mapped and ends past the end of its
  reference gets the mate's CIGAR clipped the same way.
- An unmapped record gets MAPQ 0.
- `NM` and `MD` are left as they were. No `@PG` line is added. A changed record has its
  tags in htsjdk's order; a record with a new MAPQ only keeps its tag bytes.
- `--validation-stringency STRICT`, the default, reads SAM text at `LENIENT`, as Picard
  does, so a line past the end of its reference is read and named on standard error.
- A read that starts past the end of its reference gets a CIGAR longer than its bases
  (`20M` at 100050 on a 100000-base contig becomes `69S`). Picard writes that record and
  samtools refuses the file; BAMmetrics exits 1 and writes nothing.
- `--create-index` writes `out.bai`; `-o` ending in `.cram` writes a CRAM against `-R`
  and takes no index.
- In a chain the step cleans the stream at its position: `bammetrics chain in.bam +
  clean-sam + mark-duplicates + write out.bam`. Its stream is `cleaned`.

### set-nm-md-and-uq-tags

```bash
bammetrics set-nm-md-and-uq-tags sample.bam -R ref.fa -o sample.tagged.bam
bammetrics set-nm-md-and-uq-tags sample.bam -R ref.fa -o sample.tagged.sam --set-only-uq
bammetrics SetNmMdAndUqTags I=sample.bam R=ref.fa O=sample.tagged.bam IS_BISULFITE_SEQUENCE=true
```

Picard's `SetNmMdAndUqTags`: each mapped record gets `MD`, `NM` and `UQ` computed against
`-R` as htsjdk's `SequenceUtil` computes them; every other record is written as read
(`tests/concordance/test_set_nm_md_and_uq_tags.py`). `set-nm-and-uq-tags`
(`SetNmAndUqTags`) is Picard's deprecated name for the same tool.

- The header must say `SO:coordinate`, else exit 1 with `Input must be coordinate-sorted
  for this program to run. Found: queryname`. The reference is read forward, one contig at
  a time; its `.fai` contigs must be the header's.
- A mismatch writes the reference base as the FASTA holds it (`MD:Z:3t4` on a lower-case
  base). Bases compare by IUPAC code, ignoring case: `N` equals `N`, `R` is no `A`.
- `UQ` is the sum of the qualities of the mismatched aligned bases. A record without
  qualities gets no `UQ`. An aligned base past the end of its contig exits 1, as Picard
  does; `MD` and `NM` stop at the contig end.
- `--is-bisulfite-sequence`: a read `T` on a reference `C` (forward strand) or `A` on `G`
  (reverse strand) is no mismatch for `NM` and `UQ`. `MD` is unchanged.
- `--set-only-uq` sets `UQ` alone. A record that gets a tag has its tags in htsjdk's order;
  any other keeps its bytes. No `@PG` line is added.
- In a chain the step reads the chain's `-R`: `bammetrics chain in.bam -R ref.fa +
  sort-sam -SO coordinate + set-nm-md-and-uq-tags + write out.bam`. Its stream is
  `tagged`.

### add-or-replace-read-groups

```bash
bammetrics add-or-replace-read-groups sample.bam -o sample.rg.bam --rglb lib1 --rgpl ILLUMINA --rgpu unit1 --rgsm NA12878
bammetrics add-or-replace-read-groups sample.bam -o sample.rg.bam --rgid 4 --rglb lib1 --rgpl ILLUMINA --rgpu unit1 --rgsm 20 --rgdt 2020-01-02 --sort-order queryname
bammetrics AddOrReplaceReadGroups I=sample.bam O=sample.rg.bam RGLB=lib1 RGPL=ILLUMINA RGPU=unit1 RGSM=20
```

Picard's `AddOrReplaceReadGroups`: every `@RG` line is replaced by one read group and
every record's `RG` tag is set to its ID
(`tests/concordance/test_add_or_replace_read_groups.py`).

- `RGLB`, `RGPL`, `RGPU` and `RGSM` are required; `RGID` defaults to `1`. The `@RG` line
  holds `ID`, `LB`, `PL`, `SM`, `PU`, then `CN`, `DS`, `DT`, `PI`, `PG`, `PM`, `KS`, `FO`
  when given, in that order.
- Every value must be printable ASCII or a space, one character or more (`^[ -~]+$`);
  each value that is not is named in one usage error, as in Picard.
- `RGDT` takes htsjdk's ISO 8601 forms (`2020-01-02`, `2020-01-02T03:04:05`,
  `2020-01-02T03:04:05.123+05:30`, `2020-13-45` carried into 2021-02-14) and is written in
  UTC: `DT:2020-01-02T00:00:00+0000`. Picard writes the same instant in the JVM's time
  zone. Dates before 15 October 1582 are Julian, as in Java (`1582-10-10` is written
  `1582-10-20T00:00:00+0000`); a year past 100,000,000 is refused.
- `RGID=null` writes `ID:null` and removes every record's `RG` tag, as Picard does.
- `--sort-order` sets `SO`. An order that differs from the input's is sorted as `sort-sam`
  sorts it (`--max-records-in-ram`, `--tmp-dir`); `unsorted` is written as read; `unknown`
  exits 1 on two records or more, where Picard throws a `ClassCastException`. Without a
  sort the records keep their order and a header that names a sort is checked.
- Every record is encoded again as htsjdk encodes a record whose tag changed: tags in
  htsjdk's order and widths. No `@PG` line is added.
- In a chain the step leaves `rg` and streams; with `--sort-order` queryname, coordinate or
  duplicate it is a barrier that sorts. `--sort-order unknown` is a usage error there.

### revert-original-base-qualities-and-add-mate-cigar

```bash
bammetrics revert-original-base-qualities-and-add-mate-cigar sample.bam -o sample.reverted.bam
bammetrics revert-original-base-qualities-and-add-mate-cigar sample.bam -o sample.reverted.bam --max-records-to-examine 0 --sort-order queryname
bammetrics RevertOriginalBaseQualitiesAndAddMateCigar I=sample.bam O=sample.reverted.bam CREATE_INDEX=false
```

Picard's `RevertOriginalBaseQualitiesAndAddMateCigar`
(`tests/concordance/test_revert_original_base_qualities_and_add_mate_cigar.py`).

- The first `--max-records-to-examine` records (10,000) decide whether the file needs
  work: a record with `OQ`, or a first paired record with a mapped mate and no `MC`, starts
  the run; that record with `MC`, or the end of the file, skips it. A skipped file exits 0,
  writes nothing (not even `-o`) and says `Can skip the SAM/BAM/CRAM file` on standard
  error. `0` runs any file with a record.
- Each record gets the soft clip of `clean-sam` where it ends past its reference, and
  with `--restore-original-qualities` (default true) `QUAL` from `OQ`, which is removed.
- The records are sorted by name; each pair gets the mate's reference, position, strand,
  unmapped flag, `MQ`, `MC` and `TLEN` as htsjdk's `SamPairUtil.setMateInfo` sets them; a
  paired supplementary record gets them from its mate. A name with two primary first
  records, or a primary first record without its second, exits 1.
- `--sort-order` (default the input's) is applied after the mate pass: `unsorted` writes
  the name order, `unknown` exits 1 on two records or more.
- `--create-index` and `--create-md5-file` default to true. Every record is encoded again
  with tags in htsjdk's order and widths. No `@PG` line is added.
- In a chain the step is a barrier that leaves `reverted`. It never skips its stream, so
  `--max-records-to-examine` is a usage error there.

### revert-sam

```bash
bammetrics revert-sam sample.bam -o sample.unaligned.bam
bammetrics revert-sam sample.bam -o by_group --output-by-readgroup --output-by-readgroup-file-format sam
bammetrics RevertSam I=sample.bam O=sample.unaligned.bam SANITIZE=true KEEP_FIRST_DUPLICATE=true MAX_DISCARD_FRACTION=0.05
```

Picard's `RevertSam` (`tests/concordance/test_revert_sam.py`).

- Secondary and supplementary records are dropped. Each other record gets, in order:
  `QUAL` from `OQ` and `OQ` removed (`--restore-original-qualities`, default true; an
  empty `OQ:Z:` is kept), the duplicate flag cleared (`--remove-duplicate-information`),
  and with `--remove-alignment-information` (default true): a reverse-strand read reverse
  complemented (only `A`, `C`, `G`, `T` are complemented), with the tags of
  `--attribute-to-reverse-complement` (`E2`, `SQ`) and `--attribute-to-reverse` (`OQ`,
  `U2`); no reference, start, CIGAR, mapping quality, mate or template length; flag 0x4
  set, 0x8 set on a paired read, 0x2, 0x10, 0x20 and 0x100 cleared; the bases of `XB` and
  the qualities of `XQ` appended (`--restore-hardclips`, default true); the tags of
  `--attribute-to-clear` removed (`NM`, `UQ`, `PG`, `MD`, `MQ`, `SA`, `MC`, `AS`). Each of
  the three lists adds to its defaults; `null` clears it. A reversed `B:C` array is
  written `B:c`, as htsjdk sets it back.
- The header is `@HD VN:1.6 SO:<order>`, the `@RG` lines (with `SM` from `--sample-alias`
  and `LB` from `--library-name`, each refused when the read groups disagree on it), and
  the `@SQ` and `@PG` lines only with `--remove-alignment-information false`, which needs
  `--restore-hardclips false`. `@CO` lines are dropped; no `@PG` line is added.
- `--sort-order` (default queryname): an input already in that order is written as read
  and its order checked, `unsorted` is written as read, and `queryname`, `coordinate` and
  `duplicate` are sorted as `sort-sam` sorts. `unknown` on an input of another order
  exits 2 before any file is made; Picard fails at close with a `ClassCastException`.
- `--sanitize` (needs `--sort-order queryname`): each read group's quality format is
  detected from its first 10,000 records; the records are sorted by name; a name is kept
  when it holds one first and one second read, or no paired read and at most one record;
  with `--keep-first-duplicate` the first pair or the first read of a name with more;
  a read whose bases and qualities differ in length is discarded with its name; an
  Illumina 1.3 read group's qualities are lowered by 31; a Solexa one exits 1. More than
  `--max-discard-fraction` (0.01) discarded exits 1 with Picard's sentence, and no file is
  left (Picard leaves its output).
- `--output-by-readgroup`: `-o` is an existing directory that gets `<ID>.bam`, `<ID>.sam`
  (`--output-by-readgroup-file-format`, default the input's format), each with its own
  `@RG` line, written as one set; or `--output-map FILE` (columns `READ_GROUP_ID` and
  `OUTPUT`) names each file and `-o` is left out. A read group the map lacks, a map row
  the header lacks, a record whose `RG` no `@RG` line names, and a CRAM per read group
  are refused.
- Records whose bases and qualities would differ in length (an `XQ` longer than `XB`, an
  `OQ` of another length) exit 1 without `--sanitize`: a BAM cannot hold them. A record
  with no bases (`SEQ *`) and both `XB` and `XQ` exits 1: Picard writes `*` then the
  clipped bases.
- A chain step, a transform with the stream `reverted` (docs/chaining.md section 38): it
  sorts unless the stream is in `--sort-order` or the order is `unsorted`.
  `--output-by-readgroup`, `--output-map`, `--sanitize`, `--max-discard-fraction` and
  `--keep-first-duplicate` exit 2 in a chain.

### split-sam-by-library

```bash
bammetrics split-sam-by-library sample.bam -o by_library/
bammetrics SplitSamByLibrary I=sample.bam O=by_library CREATE_INDEX=true
bammetrics chain sample.bam + mark-duplicates + split-sam-by-library -o by_library
```

Picard's `SplitSamByLibrary`: one file per library of the header's `@RG` lines
(`tests/concordance/test_split_sam_by_library.py`).

- A library's file is `LB.bam` (`LB.sam` for SAM text input) under the header with that
  library's read groups only. The name is the `LB` value made safe as htsjdk's
  `makeFileNameSafe` makes it: trimmed, then each space and each of
  ``!"#$%&'()*/:;<=>?@[]\^`{|}~`` becomes `_` (`Lib A` gives `Lib_A.bam`, `lib/x` gives
  `lib_x.bam`). A byte above 127 in a BAM header is one character, as htsjdk reads it, so
  `café` in UTF-8 gives `cafÃ©.bam`, Picard's name. SAM text is read as UTF-8, so
  `LB:中文` gives `中文.sam`; the header inside keeps the low byte of each UTF-16 unit, as
  htsjdk writes it.
- Every library gets its file before the first record; a library without records gets a
  header-only file.
- A record without an `RG` tag, with one the header lacks, or whose read group has no `LB`
  goes to `unknown.bam`, made with the first such record, under the header with the read
  groups that have no `LB`.
- A header with no `LB` on any read group exits 2, `No individual libraries are specified
  in the header of INPUT`, as Picard does, and writes nothing.
- Picard writes a CRAM per library for a CRAM input; BAMmetrics exits 2.
- Two libraries with one safe name (`a b` and `a_b`), a library `unknown` beside records
  without a library, and names that differ in case only on a file system that ignores case
  make Picard write one file over the other. BAMmetrics exits 1 and leaves no file.
- Every file is written under a temporary name and renamed into place after the last
  record, with its `.bai` (`--create-index`, a coordinate-sorted BAM) and `.md5`. A run that
  fails leaves none. At most 64 files are open at once; a file closed to make room is
  opened again for its next record. A split writes at most 100,000 files.
- `-o` names the directory (`-o -` exits 2); the verb makes it when missing, the Picard
  face needs it to exist. Without `-o` the files go to the current directory, as Picard's.
- In a chain the step is a split: it writes a BAM per library of the stream at its
  position into its own `-o DIR`. Its files are claimed when it makes them, so no other
  step may write one.

### split-sam-by-number-of-reads

```bash
bammetrics split-sam-by-number-of-reads sample.bam -o shards --n-files 8
bammetrics SplitSamByNumberOfReads I=unmapped.bam O=shards N_READS=48000000 TOTAL_READS=800000000
bammetrics chain sample.bam + split-sam-by-number-of-reads -o shards --n-files 8 --total-reads 12918
```

Picard's `SplitSamByNumberOfReads`: the records in file order over files of about one size
(`tests/concordance/test_split_sam_by_number_of_reads.py`).

- The total is `--total-reads`, else the records of a first read of the input. A pipe
  without `--total-reads` exits 1, as Picard does.
- The number of files is `--n-files`, else `ceil(total / --n-reads)`; each file takes
  `ceil(total / files)` records, then every further record with the name of the last one
  written. A query-grouped input keeps each template in one file; a coordinate-sorted one
  does not, and the run prints Picard's warning. Every record counts, secondary and
  supplementary ones too.
- Files are `OUT_PREFIX_N.EXT`: `N` from 1 with at least four digits, `EXT` the input's
  kind. SAM text input gives SAM text files; a CRAM input gives BAMs named
  `shard_0001.cram`, as Picard writes them. The first file is made before the first record,
  so an empty input gives one header-only file.
- `--n-files` and `--n-reads` together exit 2. One of them must be above 1.
- A `--total-reads` other than the count read changes the sizes and prints Picard's
  warning with the files written.
- Files are renamed into place after the last record and a run that fails leaves none, as
  for `split-sam-by-library`. A run that would make more than 100,000 files exits 1 and
  leaves none; a larger `--n-files` is taken when the records give fewer files.
- In a chain the step needs `--total-reads`: the stream is read once.

### gather-bam-files

```bash
bammetrics gather-bam-files part1.bam part2.bam part3.bam -o sample.bam
bammetrics gather-bam-files -i parts.list -o sample.bam --create-index --create-md5-file
bammetrics GatherBamFiles I=part1.bam I=part2.bam O=sample.bam COMPRESSION_LEVEL=0
```

Picard's `GatherBamFiles`: the records of every input, in the order given, under the
header of the first (`tests/concordance/test_gather_bam_files.py`).

- An input whose name does not end in `.bam`, `.sam` or `.cram` is a list: one path per
  line, each line trimmed, empty lines skipped, a relative path read from the current
  directory. A list may name lists. At most 100,000 inputs and 10,000 lists are read, each
  list at most 64 MiB and all lists of a run together at most 256 MiB.
- When every input name ends in `.bam`, the BGZF blocks are copied as bytes, as Picard
  copies them: the first file whole, each later file from the block of its first record,
  one end-of-file block at the end. Picard deflates that one block per later file again;
  BAMmetrics deflates it with zlib-rs, so at `--compression-level` 1 to 9 those blocks hold
  other bytes than Picard's and inflate to the same. At level 0, and with one input, the
  file is Picard's byte for byte.
- An input with records whose sequence dictionary (names and lengths) is not the first
  input's exits 1: its records would name other references. Picard writes that file.
- An input whose last bytes are no BGZF block exits 1 with `does not have a valid GZIP
  block at the end of the file`, as Picard does. A file cut at a block boundary is copied.
- With a SAM or CRAM input every record is read (a CRAM with `-R`) and written again into
  a BAM, or SAM text for an `-o` ending in `.sam`; each record takes its reference by name
  in the first header, and a coordinate-sorted header must stay in order, as Picard's
  writer checks.
- `--create-index` writes a `.bai` named as Picard names it: the output name less its
  extension plus `.bai` for a block copy (`out.bai` for `out.bam` and for `out.dat`),
  `out.bai` or `out.dat.bai` otherwise. `--create-md5-file` writes `out.bam.md5`. A block
  copy indexes the records under a first header that says `SO:coordinate`, `SO:unsorted`
  or has no `@HD`, as htsjdk's indexer does, and writes no index under another order. A
  record the indexer refuses (a reference that goes back) exits 1 with no output; Picard
  exits 0 with an empty `.bai`.
- No input, or lists that name none, exits 1. Picard writes a 28-byte file with no BAM
  header.
- An `-o` that is an input or a list exits 2. A block copy into an `-o` ending in `.sam`
  or `.cram` exits 2: Picard writes BAM bytes under that name. A failed run leaves no
  output. In a chain the step runs on a file of its stream, the first input, and the
  files after the verb; its BAM is the stream `gathered` ([docs/chaining.md](chaining.md)
  section 31).

### calculate-read-group-checksum

```bash
bammetrics calculate-read-group-checksum sample.bam
bammetrics calculate-read-group-checksum sample.cram -o sample.rg.md5
bammetrics CalculateReadGroupChecksum I=sample.bam
```

Picard's `CalculateReadGroupChecksum`: the MD5 of the header's `@RG` records as htsjdk
computes it, 32 hex digits with no line end, in `-o` or beside the input as
`sample.bam.read_group_md5` (`tests/concordance/test_calculate_read_group_checksum.py`).

- The records are sorted by `PU`, `LB`, `DT`, `SM`, `CN`, `PL` and `DS`, a missing field
  first, the header order kept for ties. Each record gives its fields in key order, key
  then value, `ID` left out. A header without `@RG` gives `d41d8cd98f00b204e9800998ecf8427e`.
- A BAM's header text counts one character per byte, so `é` stored as UTF-8 is two
  characters; SAM text and a CRAM header are read as UTF-8.
- A `DT` date is written back as htsjdk writes it, in the time zone of the process:
  `2020-01-02` becomes `2020-01-01T17:00:00-0700` in Edmonton. The checksum then depends on
  `TZ`, as Picard's depends on the JVM's zone.
- Every header line is checked at `--validation-stringency`: at `STRICT` (the default) an
  `@RG` without `SM`, two values of one key or a `DT` that is no date exits 1.
- Only the header is read. An `-o` that is the input exits 2. In a chain the step runs on
  a file that holds the header of its stream and writes `PREFIX.read_group_md5`
  ([docs/chaining.md](chaining.md) section 31).

### quality-yield-s-n-v-q

```bash
bammetrics quality-yield-s-n-v-q sample.bam -o sample.quality_yield_snvq_metrics
bammetrics quality-yield-s-n-v-q sample.bam --include-bq-histogram --alternate-quality-attribute XQ
bammetrics CollectQualityYieldMetricsSNVQ I=sample.bam O=out.txt INCLUDE_BQ_HISTOGRAM=true
```

Picard's `CollectQualityYieldMetricsSNVQ`: one row of read, base and Q20, Q30 and Q40
totals, and the same counts for the SNV qualities of the Ultima tags `qa`, `qc`, `qg` and
`qt` (`tests/concordance/test_quality_yield_s_n_v_q.py`).

- Each tag holds one Phred+33 character per base, in stored order. At each base the tags
  of the three other bases count, so an `A`, `C`, `G` or `T` gives 3 observations and an
  `N`, an IUPAC code or `=` gives 4. Lower-case bases are read upper case, as htsjdk reads
  them. A quality of 40 counts in Q20, Q30 and Q40.
- Every counted record needs all four tags; a record without one exits 1 naming the record
  and the tag (Picard throws a `NullPointerException`). A secondary or supplementary record
  is skipped before its tags are read unless its `--include-*` flag is set. A tag shorter
  than the read fails only where a base reads past its end; a character outside `!` to `~`
  fails where it is read.
- A tag given twice in a record is read as htsjdk 5.0.0 lists it: the last value counts.
  When the second copy replaces the field htsjdk last appended, the tags after it that sort
  later are lost, so a record `qa qa qc qg qt` has no `qc` and exits 1 in both tools.
  `umi-prevalence` reads `RX` and `BQ` the same way.
- `--alternate-quality-attribute TAG` reads the base qualities from a Phred+33 tag in place
  of `QUAL`; every counted record needs it, with one character per base.
- `--include-bq-histogram` adds one `KEY` histogram holding four series: `BQ_COUNT`,
  `SNVQ_COUNT`, and the mean base and SNV quality at each read index. The quality keys and
  the read indexes share the `KEY` column, as in Picard.
- A chain tap: `bammetrics chain in.bam -o s + quality-yield-s-n-v-q` writes
  `s.quality_yield_snvq_metrics`. Not a `CollectMultipleMetrics` program in Picard 3.5.0.

### quality-yield-flow

```bash
bammetrics quality-yield-flow sample.bam -o sample.quality_yield_flow_metrics
bammetrics quality-yield-flow sample.bam --include-bq-histogram --flow-ignore-t0-tag
bammetrics CollectQualityYieldMetricsFlow I=sample.bam O=out.txt IGNORET0TAG=true FILLINGVALUE=0.001
```

Picard's `CollectQualityYieldMetricsFlow` (experimental in Picard 3.5.0): one row of read
and flow totals of a flow-based BAM. Best effort (tier D): held to Picard on hand-built flow
BAMs (`tests/concordance/test_collect_quality_yield_metrics_flow.py`), not on a real Ultima
run.

- A record without bases is skipped, then a secondary or supplementary record unless its
  `--include-*` flag is set; the rest count in `TOTAL_READS`. A QC-failed record stops
  there. A PF record needs a read group with `PL` `ULTIMA` or `LS454` and `FO`, and a
  signed `tp` array (`B:c`); each fails with Picard's exception text otherwise.
- Each PF read's bases, as stored, give its key under `FO` (an `N` joins any run), and its
  qualities, `tp` and `t0` the flow matrix of Picard's `FlowBasedRead` (`mc` the largest
  run length, default 12). A flow's quality is `-10 log10` of its error, rounded, 0 to 100.
- `--flow-ignore-t0-tag` (`IGNORET0TAG=` on the Picard face) leaves `t0` out;
  `--flow-fill-empty-bins-value` (`FILLINGVALUE=`) sets the error of an empty cell, which
  by default comes from the read's highest base quality.
- `--include-bq-histogram` adds one `KEY` histogram: `QUAL_COUNT` by flow quality and the
  mean, median, 25th and 75th percentile, per cycle of 4 flows, of each read's mean quality
  in that cycle (a reverse-strand read counts its cycles from the last).
- A chain tap: `bammetrics chain in.bam -o s + quality-yield-flow` writes
  `s.quality_yield_flow_metrics`. Not a `CollectMultipleMetrics` program in Picard 3.5.0.

### umi-prevalence

```bash
bammetrics umi-prevalence sample.bam -o sample.umi_prevalence_metrics
bammetrics umi-prevalence sample.bam --filter-unpaired-reads false --minimum-mq 10
bammetrics CollectUmiPrevalenceMetrics I=sample.bam O=out.txt BARCODE_TAG=RX
```

Picard's `CollectUmiPrevalenceMetrics`: a histogram of duplicate sets by the number of
distinct UMIs in each, `numUmis` against `duplicateSets`, with no metrics row
(`tests/concordance/test_umi_prevalence.py`).

- Records count when mapped, at or above `--minimum-mq` (30), primary, with the
  `--barcode-tag` (RX) tag, past the barcode quality filter, and with
  `--filter-unpaired-reads` (on) paired with a mapped mate.
- The barcode quality filter is Picard's as written: a record with the `--barcode-bq` (BQ)
  tag is kept only when one quality (Phred+33, spaces ignored) is below
  `--minimum-barcode-bq` (30). A record whose barcode qualities are all good is dropped; one
  without the tag is kept (KNOWN_DIFFERENCES.md, "CollectUmiPrevalenceMetrics").
- The input need not be sorted or indexed: the records are sorted in htsjdk's duplicate
  order, `--max-records-in-ram` at a time spilled under `--tmp-dir`, and a set is the run of
  records equal to its first under `duplicateSetCompare` (library, reference, unclipped 5'
  end, orientation, mate). Each read of a pair is its own record. A fragment or a read with
  an unmapped mate joins the pairs on its strand when `--filter-unpaired-reads false` keeps
  it.
- A paired record with a mapped mate needs `MC`, as in Picard; a run that keeps one record
  never compares it and passes without one.
- A sorted run also spills at 256 MiB of keys and UMIs; Picard bounds it by records alone.
  The distinct UMIs of one set are held in memory, as in Picard, so peak memory grows with
  the largest set: 1,000,000 distinct 16-base UMIs at one position took 176 MiB.
- `--progress-step-interval 0` exits 1 once a set is found, as Picard's progress logger
  divides by it. In a chain the step runs on a file of its stream, since the tool reads
  the stream whole before its first set ([docs/chaining.md](chaining.md) section 31).

### rrbs

```bash
bammetrics rrbs sample.bam -R ref.fa -o out/sample --level READ_GROUP
bammetrics CollectRrbsMetrics I=sample.bam R=ref.fa M=out/sample DO_NOT_CREATE_PLOTS=true
bammetrics chain sample.bam -R ref.fa -o out/sample + rrbs + mark-duplicates + rrbs
```

Picard's `CollectRrbsMetrics`: bisulfite conversion at CpG and non-CpG Cs against the
reference, `PREFIX.rrbs_summary_metrics` with one row per accumulation unit and
`PREFIX.rrbs_detail_metrics` with one row per CpG site and unit
(`tests/concordance/test_rrbs.py`). `-o` (Picard `METRICS_FILE_PREFIX`, `M`) gets a `.`
unless it ends in one. No plot is drawn: `--do-not-create-plots` is accepted.

- Every record not flagged unmapped counts, secondary, supplementary, duplicate and
  QC-failed records included; `--sequence-names` limits the contigs. Reads under
  `--minimum-read-length` (5) and reads with more bisulfite mismatches than
  `Math.round(length x --max-mismatch-rate)` (0.1) are counted and set aside.
- A CpG counts when the read has a C or a T at the C, the G matched, the C at
  `--c-quality-threshold` (20) and the base after it at `--next-base-quality-threshold`
  (10). A reverse-strand read is read reverse complemented. `POSITION` is the 0-based C of
  the forward strand. Detail rows sort by contig name, then position.
- The non-CpG quality test reads the record's qualities in file order at the index within
  the alignment block, as Picard does.
- The reference contig of a record is taken by its index in the FASTA, with no dictionary
  check, as Picard's walker takes it. The `.fai` is required. A record on an earlier contig
  than the one before it exits 1.
- A header that is not `SO:coordinate` exits 1 unless `--assume-sorted`. A record without
  base qualities and a second alignment block exits 1, as Picard does. A chain step: the
  chain's `-R` is its reference.

### create-baf-regress-file, create-verify-i-d-intensity-contamination-file and arrays-variant-calling

```bash
bammetrics create-baf-regress-file bafregress.txt -o chip
bammetrics create-verify-i-d-intensity-contamination-file verifyidintensity.txt -o chip
bammetrics arrays-variant-calling chip.vcf.gz --dbsnp dbsnp.vcf.gz -o chip
bammetrics CollectArraysVariantCallingMetrics I=chip.vcf.gz DBSNP=dbsnp.vcf.gz O=chip
```

The three `picard.arrays` metrics tools of Picard 3.5.0, each writing under the prefix
`-o` (`tests/concordance/test_create_baf_regress_metrics_file.py`,
`test_create_verify_i_d_intensity_contamination_metrics_file.py`,
`test_arrays_variant_calling.py`).

- `CreateBafRegressMetricsFile` reads the text bafRegress prints: the first line must be
  `sample estimate stderr tval pval callrate Nhom` with tabs, and every later line must
  split at spaces and tabs into 7 fields, numbers as Java reads them (`NaN`, `1e-5`).
  `LOG10_PVAL` is `log10(pval)`. The file is `PREFIX.bafregress_metrics`.
- `CreateVerifyIDIntensityContaminationMetricsFile` reads the text VerifyIDIntensity
  prints: the `ID %Mix LLK LLK0` header, a rule of dashes, then one line of four numbers
  per result. The file is `PREFIX.verifyidintensity_metrics`.
- The two text inputs are read whole, at most 64 MiB, 1 MiB per line and 100,000 lines,
  decoded as UTF-8 (a malformed sequence becomes U+FFFD, as in Java). A header alone gives a file
  with no row; any other line Picard refuses exits 1 and writes nothing.
- `CollectArraysVariantCallingMetrics` reads an arrays VCF as GtcToVcf writes it. Picard
  opens it with its index, so a bgzip VCF needs its `.tbi` and a plain one its `.idx`;
  without one the run exits 1. The index is not read. It writes
  `PREFIX.arrays_variant_calling_detail_metrics` (one row per sample, in the order of a
  Java `HashMap` filled in reverse header order),
  `PREFIX.arrays_variant_calling_summary_metrics` (the sum) and
  `PREFIX.arrays_control_code_summary_metrics` (the 23 Illumina controls from their header
  lines). The header must hold `sampleAlias`, `arrayType`, `autocallGender`,
  `autocallVersion`, `autocallDate`, `imagingDate`, `extendedIlluminaManifestVersion`,
  `clusterFile`, `p95Green`, `p95Red`, `scannerName` and the control lines.
- `AUTOCALL_DATE` and `IMAGING_DATE` print in the time zone of the process, as Picard's
  print in the JVM's: set `TZ` to compare runs from two machines. `##imagingDate` is read
  in New York time with the `AM` and `PM` markers GtcToVcf writes; an `en_CA` JVM reads
  `a.m.` and `p.m.` and fails on them (`KNOWN_DIFFERENCES.md`).
- `--call-rate-pf-threshold` (default 0.98, over 0 and at most 1) sets `AUTOCALL_PF`.
  `--num-processors` is taken and changes nothing. `--sequence-dictionary` gives the
  contigs the dbSNP file is checked against. The VCF is read at most 8 MiB per line,
  100,000,000 lines and 50,000 samples. A record counts when it overlaps 1 to the length
  of its `##contig` line. A tab or line end in a header value exits 1 and writes nothing,
  as in Picard.
- None of the three reads a BAM: none is a chain step.

### downsample-sam and position-based-downsample-sam

```bash
bammetrics downsample-sam in.bam -o half.bam --probability 0.5
bammetrics downsample-sam in.bam -o small.bam -P 0.02 --strategy Chained --metrics-file small.qy.txt
bammetrics DownsampleSam I=in.bam O=out.bam P=0.1 STRATEGY=HighAccuracy RANDOM_SEED=7
bammetrics position-based-downsample-sam in.bam -o tiles.bam --fraction 0.3
```

Picard's `DownsampleSam` and `PositionBasedDownsampleSam` (wave W13,
`tests/concordance/test_downsample_sam.py`, `test_position_based_downsample_sam.py`).
Both write the records they keep in input order, as Picard's presorted writer writes
them, with a `@PG` line (`ID:DownsampleSam`, or `.1` and on when the input has one).

- `--strategy ConstantMemory` (the default) keeps a read name when htsjdk's Murmur3 of
  it, seeded with `--random-seed`, falls under `PROBABILITY`. Memory is constant.
- `HighAccuracy` reads chunks of `ceil(1 / ACCURACY)` new names (10,000 by default) and
  keeps `PROBABILITY` of each chunk exactly, the names drawn by `java.util.Random`. It
  holds every name decided so far and one chunk of records, as Picard does: about 140
  bytes per template (1,968 MiB for the 14.7 million templates of a chr20 and chr21
  slice). A chunk closes only after `ceil(1 / ACCURACY)` new names, so a small
  `--accuracy` or many records under few names hold those records at once
  (`--accuracy 1e-9` on 2 million names: 1,141 MiB). A spill would change which names
  Picard keeps, so the names stay in memory up to a cap of 50,000,000 (about 6.5 GiB);
  the next new name exits 1 and the error names `--strategy ConstantMemory`, which holds
  no name (decision D138).
- `Chained` runs ConstantMemory at `P + 3.3 sqrt(P / 50000)`, then HighAccuracy on what it
  kept. It holds the names the first stage keeps.
- The records of one read name are kept or dropped together: mates, secondary and
  supplementary records.
- `--random-seed` (default 1) is written as `rs:` on the `@PG` line. ConstantMemory and
  Chained change it as Picard does when the input went through DownsampleSam before: an
  earlier `rs` equal to the seed draws a new one, an earlier `@PG` without `rs` reseeds
  from its hash code. The new seed is printed on standard error. `--random-seed null`
  draws a seed from the clock and prints it.
- `--metrics-file` writes the QualityYieldMetrics of the records kept: original
  qualities, no secondary or supplementary record.
- A CRAM input needs `--reference-sequence` (no short name: `-R` is `--random-seed`, as
  in Picard). A `.cram` `-o` writes a CRAM against `--reference-sequence`.
- In a chain `downsample-sam` is a streaming transform (stream name `downsampled`);
  `--metrics-file` on the step writes its file.

`position-based-downsample-sam` reads the input twice, so `-` and pipes exit 2. The
first read finds each tile's x and y extent from the read names (`--read-name-regex`,
Picard's default of 5 or 7 fields split on `:`); the second keeps the records inside a
circle of area `--fraction` on the tile, or outside one of area `1 - FRACTION` above 0.5.

- A name without a location counts as tile -1 at (-1, -1), as in Picard: no error.
- A `--read-name-regex` with fewer than three groups exits 1 at the first name it matches
  whose groups before the missing one are numbers, as Picard fails with `No group N`.
  `mark-duplicates`, `library-complexity` and `duplicate-by-tile` do the same.
- `--remove-duplicate-information` (default true) clears the duplicate flag.
- `--stop-after N` reads N records in each read; 0 or less writes no record.
- An input whose header has a `PositionBasedDownsampleSam` `@PG` exits 1 unless
  `--allow-multiple-downsampling-despite-warnings`.
- In a chain the step runs on a file of its stream, since it reads its input twice; its
  BAM is the stream `downsampled` ([docs/chaining.md](chaining.md) section 31).

### sam-format-converter

```bash
bammetrics sam-format-converter in.bam -o out.sam
bammetrics sam-format-converter in.sam -o out.cram -R ref.fa --create-md5-file
bammetrics SamFormatConverter I=in.cram R=ref.fa O=out.bam CREATE_INDEX=true
```

Picard's `SamFormatConverter` (wave W15, `tests/concordance/test_sam_format_converter.py`).
It reads SAM text, a BAM or a CRAM and writes every record unchanged in the format the
name of `-o` gives. It converts reads. `bammetrics convert` converts metrics files.

- The name decides, lower case, as in htsjdk: `.sam` is SAM text, `.cram` a CRAM 3.0
  against `-R`, and any other name a BAM (`out.BAM`, `out.sam.gz`, `out.txt`). Picard
  writes a BAM for those names too.
- The header is the input's as htsjdk's writer writes it: `@HD VN:1.6`, `SO:unsorted`
  added to an `@HD` without one. No `@PG` line is added.
- Each record keeps its fields and tags in their order. A record read from a CRAM gets
  `MD` and `NM` as htsjdk decodes it. A BAM gets the `bin` htsjdk computes.
- The records are written in input order, and the writer checks the header's order: a
  record out of `SO:coordinate` or `SO:queryname` order exits 1, as in Picard.
- `--create-index` writes `out.bai` beside a BAM. An input whose `SO` is not
  `coordinate` exits 1 with Picard's `Can't CREATE_INDEX unless sort order is
  coordinate`, before any file is written (Picard leaves an empty file). SAM text gets
  no index. With a CRAM it exits 2 (1 on the Picard face) before the first read: no
  index is written beside a CRAM (Picard writes a `.cram.bai`).
- A CRAM input or output needs `-R`. Without it a placed record exits 1 with htsjdk's
  `A reference must be supplied` and no file is left (Picard leaves an empty one).
- `-o` naming the input exits 2 (1 on the Picard face) before the first read. Picard
  truncates the input: a BAM read in place fails and is left empty.
- `--compression-level` sets the BGZF level of a BAM and the gzip level of a CRAM's
  blocks (Picard ignores it for a CRAM). `--max-records-in-ram` changes nothing.
- Not a chain step: the chain's `write` step writes SAM text, a BAM or a CRAM by its
  name (`+ write out.sam`).

### qc

```bash
bammetrics qc BAM [-o PREFIX] [-R FASTA] [--preset NAME|FILE] [--hs BAITS TARGETS]... [--panel FILE]
              [--ref-flat FILE --strand STRAND [--ribosomal-intervals FILE]] [--sex male|female]
              [--sample NAME] [--fail-on warn|fail] [--resume | --force] [--threads N]
              [--format text|jsonl] [--also FORMAT[,FORMAT]] [-q] [--all-plots] [--date ISO]
              [--report html|pdf|html,pdf] [--pdf-font FONT] [--page-size a4|letter]
```

`qc` runs the collectors the preset's rules need (`generic` without `--preset`; it never
picks a clinical preset by itself), on one read of the BAM, then writes the verdict and
the page. `--hs` or `--panel` adds `CollectHsMetrics` and `--ref-flat` adds
`CollectRnaSeqMetrics` whether or not a rule reads them. `--sex` is the declared sex for
`CollectSexCheckMetrics` (`EXPECTED_SEX`), which only the `clinical-panel` preset runs
(`generic` and `wgs` have no `SexCheckMetrics` rule, so `--sex` under them exits 2); the
panel targets (`--panel`, else the first `--hs` pair's targets) reach it and
`CollectCoverageGaps`. A rule whose collector cannot run
is listed as not measured with the reason (`needs --hs BAITS TARGETS or --panel FILE`,
`needs -R FASTA`), and the verdict reads INCOMPLETE.

| Metrics class | Collector | Needs | File |
|---|---|---|---|
| QualityYieldMetrics | CollectQualityYieldMetrics | | `PREFIX.quality_yield_metrics` |
| AlignmentSummaryMetrics | CollectAlignmentSummaryMetrics | (`-R` used when given) | `PREFIX.alignment_summary_metrics` |
| InsertSizeMetrics | CollectInsertSizeMetrics | | `PREFIX.insert_size_metrics` |
| DuplicationMetrics | CollectDuplicateMetrics | | `PREFIX.duplicate_metrics` |
| HsMetrics | CollectHsMetrics, once per `--hs`/`--panel` | intervals | `PREFIX.hs_metrics`, `PREFIX.BAIT_SET.hs_metrics` with several |
| GcBiasSummaryMetrics, GcBiasDetailMetrics | CollectGcBiasMetrics | `-R` | `PREFIX.gc_bias.detail_metrics`, `PREFIX.gc_bias.summary_metrics` |
| RnaSeqMetrics | CollectRnaSeqMetrics | `--ref-flat`, `--strand` | `PREFIX.rna_metrics` |
| WgsMetrics | CollectWgsMetrics, on a read of its own | `-R` | `PREFIX.wgs_metrics` |
| SexCheckMetrics | CollectSexCheckMetrics | (`--sex`, the panel targets when given) | `PREFIX.sex_check_metrics` |
| CoverageGapMetrics | CollectCoverageGaps | the panel targets | `PREFIX.coverage_gaps`, `PREFIX.coverage_gaps.bed` (manifest kind `gaps`, not a verdict input) |

Each metrics file is byte for byte what `bammetrics <Collector> INPUT=BAM OUTPUT=FILE ...`
writes for the argv the manifest records, apart from the `Started on` line. The header
command line follows that argv: `qc` passes `REFERENCE_SEQUENCE` only to the collectors that
read `-R` (alignment summary, hs, gc bias, wgs), so the insert size and duplicate headers
lack the `REFERENCE_SEQUENCE=` that `bammetrics CollectInsertSizeMetrics ... R=ref.fa`
prints; the data lines are the same. A CRAM input needs `-R`, and then every collector gets
`REFERENCE_SEQUENCE`, since each one decodes the CRAM with it. The sample name (`--sample`,
else the first `@RG SM`, else the BAM name) goes only into the verdict, the page and the
manifest. No `-o` means `./<BAM name without .bam or .cram>`, and the summary says so; a directory `-o` gets the BAM name as
the file part, and the summary says so. Every file is written to a temporary name opened
with `create_new` and renamed into place. A file a collector plans and does not write this
time (it failed, or insert size dropped every orientation and Picard writes no file) is
removed, and so is a metrics file of an earlier run's collector that the new options drop
(`--panel` given before, not now), so the prefix holds what the manifest lists; the summary
counts both as stale removed. With several `--hs` runs the verdict reads the HsMetrics file
whose path sorts first (`PREFIX.<bait stem>.hs_metrics`); every file is written and listed
in the manifest. Two bait files with one stem are an error.

Stages, in order: prepare (the BAM header, the input fingerprint, the preset, every file an
option names; then, when `--panel` names a BED, the prepare step of `bed-to-interval-list`
below; no BAM record is read), pass (every one-pass collector on one read; a collector that
fails to build, fails on a record or panics fails alone, and a BAM read error fails the
pass), post (the verdict over the files), report (`PREFIX.verdict.json` and
`PREFIX.report.html`, the bytes `bammetrics report` writes for the same files and sample).
`CollectWgsMetrics` walks reference loci and reads the BAM on its own. The verdict and the
page add no BAM read: `make budgets` checks that `qc` reports one BAM read with the report
included and that `report` and `check` run on its output once the BAM is deleted.

`PREFIX.manifest.json` (schema `bammetrics.manifest/1`) holds per step its stage, tool,
Picard argv and the argv hash, the tool version, the preset hash, the input path, size,
mtime and a hash of its first and last 64 KiB, the same three for every further file the
argv names (`files`: the FASTA and its `.fai`, the bait and target intervals, the refFlat,
the ribosomal intervals), the outputs with tool, kind and the same three as written
(`print`), and the status (`ok` or `failed`, with the error). `--resume` skips a
collector when every one of those fields matches and its files are there as written: one
lost or hand-edited file reruns that collector alone, in a pass of its own, and an interval file edited in place reruns the collectors that read it. A BAM (or
FASTA) larger than 128 KiB edited in the middle with its size and mtime kept (`touch -r`,
`cp -p` over it) is not detected; use `--force`. A manifest that does not parse (a killed
run) is reported on stderr and every step runs. `--force` reruns every step. Without
either, `qc` refuses a prefix that holds an earlier run's manifest (exit 2: `out/s.manifest.json
holds an earlier run: --resume skips its finished steps, --force reruns them`), and names a
manifest it cannot read with the reason (`out/s.manifest.json is not a whole manifest:
--resume or --force runs every step`). The verdict and the page are always rewritten.
One run per prefix: `qc` holds the lock `PREFIX.manifest.json.lock` a chain takes
(docs/chaining.md section 27) from before the pass to its end, so a second `qc` or chain
on the prefix exits 2 (`another run is writing out/s.manifest.json`). `collect` takes
the same lock, so it exits 2 while a `qc` or chain holds the prefix, and they while it does.

The summary on stdout is at most 12 lines: the header (sample, band, preset, collectors,
BAM reads, records the pass read: `4 collectors, 1 BAM read (41.8M records)`), every error,
fail, warn and not-measured line (collapsed into `+N more, see PAGE`), the pass count, the
files written (kept by `--resume`, replaced, stale removed), and the gate hint or the exit
reason. It has no elapsed time, so the same inputs print the same stdout. Progress
(`reading 12.4M reads  1.9M/s  62%`) goes to stderr only on a terminal, at most 10 times a
second; `-q` turns it off. The output has no color. `--format jsonl` prints
`start`, `progress` (every million records), `file` (with `written` false for a file
`--resume` kept), `error`, `check` and `done` events on stdout instead. A closed stdout
(`| head -1`) drops the rest of the output; the run still writes its files and keeps its
exit code. `--all-plots` and `--date` act as on `report`.

`--report` picks the sample report: `html` (the default, `PREFIX.report.html`), `pdf`
(`PREFIX.report.pdf` alone) or `html,pdf`. The PDF needs a binary built with the cargo
feature `pdf`; without it `--report pdf` exits 2 before anything is read and names the build
command. The manifest lists the PDF under the step `report` with kind `pdf`, and a later run
without it removes it. `--pdf-font` and `--page-size` set the PDF and need `--report pdf`
([docs/pdf.md](pdf.md)).

`--also` writes further formats beside the Picard files, one or a list (`--also
json,markdown`). `json`, `jsonl`, `tsv`, `csv`, `xlsx`, `docx` and `sql` add `FILE.json`
(`.jsonl`, `.tsv`, `.csv`, `.xlsx`, `.docx`, `.sql`) beside every metrics file. `parquet` adds `FILE.parquet`,
`FILE.histogram.parquet` for a file with a histogram, and `FILE.long.parquet`. `markdown` adds `PREFIX.report.md` (the verdict, then every
metrics table, at most 65,536 characters), `junit` adds `PREFIX.junit.xml` (a testcase per
rule) and `multiqc` adds `PREFIX.verdict_mqc.json` (MultiQC custom content). The manifest
lists them under the step `also`. A later run without `--also` removes the ones the earlier
manifest lists ([docs/formats.md](formats.md)). `--also` does not change the exit code: a
BAM with no read exits 0 with it as without it, and a metrics file with headers only gets a
sibling with no row.

`qc` exits 0 on any verdict unless `--fail-on` is given; then 10 when the verdict reaches it
and 11 when the verdict is incomplete, as `check` does. A failed collector exits 1 after the
other files, the verdict and the page are written.

### chain

```bash
bammetrics chain BAM STEP [STEP OPTIONS] [STEP ...] [-o OUT] [OPTIONS]
bammetrics chain [OPTIONS] BAM + STEP [STEP OPTIONS] [+ STEP ...]
bammetrics chain --plan FILE [OPTIONS] [BAM]
bammetrics chain BAM --recipe NAME [OPTIONS] [STEP.option=value ...] [qc [QC OPTIONS]]

bammetrics chain fixed.bam reorder-sam insert-size -R ref.fa -o r.bam
bammetrics chain fixed.bam reorder-sam insert-size -o r.bam          # with reference = "ref.fa" in the config file
bammetrics chain in.bam mark-duplicates insert-size qc -o out/NA12878.bam --resume
bammetrics prep in.bam -o out.bam qc --fail-on fail                  # a recipe, then the verdict
bammetrics chain in.bam -R ref.fa -o out/NA12878 \
    + mark-duplicates \
    + alignment-summary + insert-size + quality-yield + duplicate-metrics \
    + write --index
bammetrics chain in.bam -o out/NA12878 --sort-memory 4G \
    + sort-sam --sort-order queryname + mark-duplicates \
    + sort-sam --sort-order coordinate + write out/NA12878.bam --index
samtools view -b in.bam chr20 | bammetrics chain - + mark-duplicates + write - | samtools flagstat -
bammetrics chain --plan plan.toml -o out/NA12878 --dry-run
bammetrics chain in.bam -o out/NA12878 --resume + mark-duplicates --keep \
    + insert-size + write out/NA12878.bam + qc --preset generic --fail-on fail
```

Several steps on one BAM in one process. Records move from step to step in memory: no
shell pipe and no intermediate file. [docs/chaining.md](chaining.md) is the reference; this
is the summary. A step starts at a bare word that names a step verb, or at a `+`; the two
forms run the same chain and write the same files, and every `+` form of 0.31.0 runs as
before. The rules of the form without `+` follow the list below.

- The chain's options and the source (a BAM, a CRAM with `-R`, `-` for standard input)
  come before the first `+`. Every `+` starts a step.
- A step is a tool verb, its Picard class, or `write`. A transform (`mark-duplicates`,
  `sort-sam`, the six record-editing verbs of wave W09: `add-comments-to-bam`,
  `replace-sam-header`, `add-o-a-tag`, `clean-sam`, `set-nm-md-and-uq-tags`,
  `set-nm-and-uq-tags`, the two of wave W10: `add-or-replace-read-groups`,
  `revert-original-base-qualities-and-add-mate-cigar`, and the four of wave W13:
  `reorder-sam`, `fix-mate-information`, `filter-sam-reads`, `downsample-sam`) changes the
  records later steps see; any number may follow one another. A tap (the 20 one-pass tool verbs) reads the
  records of its position and changes nothing. A split (`split-sam-by-library`,
  `split-sam-by-number-of-reads`) writes them over BAMs in a directory. A materialized
  tool (18 verbs with neither a stage nor a collector, such as `wgs`, `library-complexity`
  and `merge-sam-files`) runs on a file of the records of its position; three of them
  write a BAM that is the next stream. So every tool that reads a BAM is a step at any
  position, 69 of the 122 (docs/chaining.md sections 31, 38, 40, 41, 42, 43 and 44). `qc` is the last step. `write [PATH]` writes those records as a
  BAM, as SAM text for a name ending in `.sam`, or as a CRAM against the chain's `-R` for
  a name ending in `.cram` (`--output-format cram` for any name); `-` is standard output,
  and `write - --output-format sam` prints SAM text there. A chain that writes a CRAM
  without `-R`, or with `--index`, exits 2 before the first read. A `.fastq` name is
  refused naming the `sam-to-fastq` step, which writes FASTQ. A chain whose source is a
  FASTQ starts with `fastq-to-sam` (docs/chaining.md section 38).
- Each step takes its verb's own options in every spelling (`--minimum-pct 0.1`,
  `--MINIMUM_PCT 0.1`, `MINIMUM_PCT=0.1`), with did-you-mean per step. `bammetrics chain
  BAM + VERB --help` lists them.
- Files go under `-o PREFIX` with the names `qc` writes (Output naming, above). A step's
  own `-o` names its file. `--format picard,json` and `--also csv,markdown` add further
  formats beside every metrics file.
- The chain's options (`-o`, `--threads`, `--sample`, `--also`, `--plan`, `--dry-run`,
  `-q`, `-v`) given after the first `+` are a usage error that says so: `step 1
  (insert-size): --also belongs to the chain: give it before the first +`. An empty `-o`
  and an empty file name of a step are usage errors too.
- `--plan FILE` reads the source, the options and the steps from a TOML file. An option
  on the command line replaces the file's. An unknown key is an error with the line and
  the closest name. Paths in the file are read relative to the working directory. The
  plan file is an input: no step may write it. It is a regular file of at most 1 MiB,
  opened without blocking, so a FIFO exits 1 at once (`not a regular file`).
  docs/chaining.md section 3 lists the part of TOML the reader takes.
- `--dry-run` prints the plan: the segments, one line per barrier (`sort-sam` holds its
  records; `mark-duplicates` replays the source, a copy of the pipe, or a spool of its
  input behind another transform), the bytes each spills, the files of each step, the
  estimated temporary and output disk and the peak memory. `bammetrics plan` with a
  chain's arguments prints the same.
- `--sort-memory BYTES` (default 2G) bounds what a `sort-sam` step holds before it
  spills. A chain whose estimate exceeds the free space of a file system it writes to
  exits 1 before the first read; `--force-space` runs it. `--validation-stringency`
  sets how a SAM text source is checked.
- Standard error gets each transform's record counts, each failed step and one summary
  line. `-q` leaves only the errors.
- `--keep` on a transform also writes the stream it leaves as `PREFIX.<stream>.bam`, with
  its `.bai` when coordinate sorted (docs/chaining.md section 28).
- `--resume` reads `PREFIX.manifest.json` (schema `bammetrics.manifest/2`) and skips each
  step whose record matches (verb, options, the fingerprints of the files it reads and
  writes) and whose transforms in front are skipped too. The read starts at the last kept
  stream in front of the first step that runs, or at the BAM a skipped `write` step wrote
  of that stream (the BAM `-o out.bam` names), else at the source. `plan --resume` prints
  why each step runs or is skipped. A chain that resumes, keeps a stream or ends in `qc`
  writes the manifest (docs/chaining.md section 27). Paths are compared resolved, so
  `./in.bam` and `$PWD/in.bam` name one source. One run per prefix: a second exits 2.
  A resumed run names each file of the run before it removes, and leaves the BAM of a
  `write` step it no longer has.
- `qc` as the last step (`+ qc --preset P --report html,pdf --also junit --fail-on fail`)
  evaluates the preset over the taps of its stream and writes `PREFIX.verdict.json` and
  `PREFIX.report.html` as `qc` writes them for the same taps; it adds the taps the preset
  needs (docs/chaining.md section 29). `CollectWgsMetrics`, which has no collector, reads
  the source, a kept stream or the BAM a `write` step wrote; with no such file it runs on
  a copy of the stream, as the `wgs` step does (section 32.5).

Exit 0 when every step finished. Exit 2 for a usage error in any step: it is found before
the first read, names the step (`step 2 (insert-size): unknown option --minmum-pct`), and
nothing is written. Exit 1 when a step failed: a tap fails alone and every other step
writes its files; a failing transform or `write` stops its segment, and the summary says
which (`failed alone`, `failed and stopped its segment`, `stopped`, `not run`).

A chain without a transform is the pass of `qc`: the same metrics files, byte for byte
apart from the `Started on` line. Without a qc step it writes no verdict or page.

The form without `+` (docs/chaining.md sections 22 to 25 and 32) runs the same chains:

```bash
bammetrics chain fixed.bam reorder-sam insert-size -R ref.fa -o r.bam
bammetrics chain fixed.bam reorder-sam insert-size -o r.bam   # with reference = "ref.fa" in the config file
bammetrics chain in.bam mark-duplicates insert-size --level SAMPLE -o out/NA12878.bam
bammetrics chain in.bam --recipe prep -o out.bam              # or: bammetrics prep in.bam -o out.bam
bammetrics chain a.bam merge-sam-files b.bam insert-size -o merged.bam
bammetrics chain in.bam mark-duplicates qc --preset wgs -R ref.fa -o out.bam --resume
```

- A bare word that names a step verb starts a step; `+` still does, and both mix. An
  option takes its values with it, so a value that names a verb stays a value. The
  chain's options may follow the last step; `write` without a path and a split step keep
  their own `-o` there. A word that is no verb where a step or the source stands, a chain
  option in the middle, an option of `write` on the last step and `-o` twice each exit 2
  with the step's number.
- `qc` is a step word. In last place it keeps `--preset`, `--report`, `--fail-on` and
  its `--also`; `-o`, `-R`, `--threads` and `--resume` after it are the chain's. A file
  after `merge-sam-files`, `gather-bam-files` or `jumping-library` is a further input of
  that step.
- `-o r.bam` (or `r.sam` or `r.cram`, lower case) on a chain with a transform (or a
  materialized tool that writes a BAM) and no `write` adds `write r.bam --index` as the
  last step (`write r.sam`, `write r.cram`: no index), in front of a `qc` step, and names
  the metrics files, the manifest and the verdict `r.<extension>`. `r.cram` is written
  against the chain's reference (`-R`, `BAMMETRICS_REFERENCE` or the config file) and
  exits 2 without one. On a chain of taps alone it exits 2; `r.SAM` and `r.CRAM` exit 2,
  since the write step writes SAM text and a CRAM for a lower-case extension only.
- `-R`, `--threads`, `--tmp-dir` and `--sort-memory` come from the user config file when
  not given (`bammetrics config`); `-R` also from `BAMMETRICS_REFERENCE`. `--no-config`
  leaves the file unread.
- `reorder-sam --sequence-dictionary` defaults to the reference's `.dict`, else its
  `.fai`, in a chain; the step's note says which. The `reorder-sam` verb still needs it.
- `--recipe NAME` runs a named chain; `STEP.option=value` sets an option of one of its
  steps. One step may follow a recipe: `qc`. `--resume` works on a recipe as on its chain.
- `--resume` with `-o r.bam`: a second run with another option of a tap reruns that tap
  alone and reads `r.bam`; the transforms in front do not run again.
- A VCF source (a file whose text starts with `##fileformat`, plain, gzip or BGZF) gives
  a stream of VCF records (docs/chaining.md section 33): its steps are `write [PATH]` (a
  VCF as htsjdk writes it, BGZF for a `.gz` or `.bgz` name, `--index` for its `.tbi`,
  `--md5`) and the taps `variant-calling` and `genotype-concordance` (the stream is the
  call VCF). `-o r.vcf.gz` adds `write r.vcf.gz --index` (`write r.vcf` for a plain
  name), with or without other steps: `bammetrics chain calls.vcf.gz -o out.vcf.gz`
  copies a VCF as Picard `VcfFormatConverter` does. A BCF 2.1 is a VCF source too (wave
  W20). `write r.bcf` and `-o r.bcf` write a BCF as Picard writes it (`--index` its
  `r.bcf.idx`; `-o r.bcf` adds no index); `x.bcf.gz` is BGZF VCF text. A step of the other
  kind, `-o r.bam` on a VCF source and `-o r.vcf.gz` on a BAM exit 2.

### config

```bash
bammetrics config
bammetrics config --no-config
```

Prints the values `chain`, `qc`, `plan`, `collect` and the tool verbs take from the user
config file and `BAMMETRICS_REFERENCE`, one line each with where it came from (the file
and line, or the variable), then the recipes directory. The file is
`$XDG_CONFIG_HOME/bammetrics/config.toml`, else `$HOME/.config/bammetrics/config.toml`:
the keys `reference`, `threads`, `tmp_dir` and `sort_memory`, at most 64 KiB. An unknown
key, a value of the wrong type and a file over the cap exit 2 with the line.

| Verb | Takes from the config |
|---|---|
| `chain` and the recipes | `reference`, `threads`, `tmp_dir`, `sort_memory` |
| `qc`, `plan`, `collect` | `reference` |
| a tool verb | `reference`, when the tool reads one or the input is a CRAM |
| the Picard face | nothing |

`-R` on the command line replaces the variable and the file; the variable replaces the
file. `--no-config` (on `config`, `chain`, `qc`, `plan`, `collect` and the tool verbs)
leaves the file unread. A reference from the file or the variable that is not a file
exits 1 and names where it came from, on a chain only when a step reads it and on a tool
verb only when the tool reads it; `qc`, `plan` and `collect` leave it out with a note on
standard error. A `config.toml` that is a FIFO, a device or a directory exits 2 before a
byte is read.

### recipes

```bash
bammetrics recipes
bammetrics prep in.bam -o out.bam
bammetrics qc-only in.bam -o out/NA12878
bammetrics downsample in.bam -o d.bam downsample-sam.probability=0.1
```

Lists the named chains, one line each with its steps: `prep` (fix mates, mark
duplicates, sort by coordinate, the BAM indexed, the four metrics files of qc's generic
preset), `qc-only` (those four files), `downsample` (`downsample-sam` ConstantMemory,
`downsample-sam.probability` required, the BAM indexed), then the user's from
`~/.config/bammetrics/recipes/NAME.toml`. `bammetrics NAME BAM [OPTIONS]` is `bammetrics
chain BAM --recipe NAME [OPTIONS]`. A recipe that writes a BAM needs `-o` to name it.
`bammetrics prep in.bam -o out.bam qc --preset generic --fail-on fail` adds `qc` as the
last step: the verdict and the report over the recipe's four metrics files, exit 10 when
the verdict reaches `--fail-on`. No other step can be added. `--resume` skips the steps
`out.manifest.json` proves done (`bammetrics prep in.bam -o out.bam --resume
insert-size.minimum-pct=0.2` reruns `insert-size` alone, from `out.bam`). A user recipe
and the config file are inputs: a step that would write one exits 2.
`bammetrics NAME --help` prints the recipe's steps. A user recipe that cannot be read is
listed as `not usable` with the reason, the others still; one named like a verb is
marked, since the verb runs first (`chain BAM --recipe NAME` runs it).

## Prepare verbs

### bed-to-interval-list

```bash
bammetrics bed-to-interval-list panel.bed --from-bam sample.bam -o panel.interval_list
bammetrics bed-to-interval-list panel.bed --dict ref.dict -o -
bammetrics CollectHsMetrics I=sample.bam O=hs.txt R=ref.fa \
    BAIT_INTERVALS=panel.interval_list TARGET_INTERVALS=panel.interval_list
```

The verb writes the interval list `BedToIntervalList I=BED SD=FILE O=FILE` writes, byte for
byte: `@HD VN:1.6 SO:coordinate`, the dictionary's `@SQ` lines with their fields in its
order, then one line per BED interval (1-based, closed, `+` or `-`, the name or `.`).
Without `-o`, or with `-o -`, the same bytes go to standard output. `-` as the BED reads
standard input.

- `--from-bam FILE`, `--dict FILE` and `--sd FILE` (`--sequence-dictionary`,
  `SEQUENCE_DICTIONARY=`, `SD=`) are spellings of one option. The file type comes from its
  name, as the Picard face reads it: a `.bam` name is read as a BAM header, a FASTA name
  (`.fa`, `.fasta`, `.fna`, `.fa.gz`, `.fasta.gz`) finds the `.dict` beside it (its `.fai`
  without one), and any other name is read as text with `@SQ` lines (`.dict`, SAM, interval list).
  So `--from-bam x.dict` and `--dict x.bam` both work.
- Two of those spellings on one command line exit 2, from the second one:
  `bammetrics bed-to-interval-list: --from-bam and --dict both set SEQUENCE_DICTIONARY (from
  --dict)`. One spelling given twice keeps the last value, as every option does. A
  dictionary that does not exist exits 1 from the spelling given (`nothere.bam not found
  (from --from-bam)`), and `-o` naming the dictionary or the BED exits 2. A typo of
  `--from-bam` or `--dict` gets a `did you mean` line, as a typo of the long name does.
- A BED line the dictionary rejects (a contig it lacks, a start or end past the contig, a
  field that is not a number) exits 1 with Picard's message, on the verb and on the Picard
  face; exit 2 stays for command-line mistakes.
- `--sort` (default true), `--unique`, `--drop-missing-contigs` and
  `--keep-length-zero-intervals` are Picard's options.
- `--format json`, `jsonl`, `tsv` and `human` print the intervals as rows (`contig`,
  `start`, `end`, `strand`, `name`), with no `sample`. `--threads` is checked (at most
  256) and ignored: no BAM record is read. `--sample` is accepted and ignored: an interval
  list has no sample.

`hs-metrics`, `collect` and `qc` read a BED directly, so the verb is for Picard tools and
other programs that take only interval lists.

In `qc`, `--panel BED` runs the same conversion with the BAM as the dictionary and keeps
`PREFIX.panel.interval_list`, the bytes `bammetrics bed-to-interval-list BED --from-bam
BAM` writes. A panel whose first non-blank line starts with `@` is an interval list
already, and prepare writes nothing for it: the lists `IntervalListTools`,
`ScatterIntervalsByNs` and `VcfToIntervalList` write go to `qc` and `hs-metrics --panel` as
they are. A panel named `.gz`, `.gzip` or `.bfq` is inflated first, as htsjdk inflates it,
then told by its first line in the same way; a gzip BED goes to `BedToIntervalList`, which
inflates it as Picard does. A VCF (`##fileformat=VCF` on its first line, gzip or not)
exits 2 (`a VCF is no panel`): `VcfToIntervalList` converts it. Gzip data under another
name (`.bgz`) exits 2, as does a panel named `.interval_list` whose first line is no `@`
header line: the hs reader takes either name at its word. A `--panel` BED that is itself named
`PREFIX.panel.interval_list` exits 2 (`is an input; writing it would destroy it (from
--panel)`), as does any planned file that is an input. The hs collector reads the `--panel`
file itself, so its file, header line and `BAIT_SET` are the same with or without the
prepare step. The prepare step is a step of the manifest (stage `prepare`, output kind
`intervals`, the BED under `files`), so `--resume` keeps the interval list, a lost one is
written again, and a later run without the BED removes it as a stale file. It is not
counted as a collector; when it fails (a contig the BAM header lacks), the summary lists it
as an `ERROR` line and `qc` exits 1 (`exit 1: 1 collector(s) and 1 prepare step(s) failed`
when hs fails on the same BED).

### interval-list-to-bed

```bash
bammetrics interval-list-to-bed panel.interval_list -o panel.bed
bammetrics interval-list-to-bed panel.interval_list -o - --score 0 --sort false
bammetrics IntervalListToBed I=panel.interval_list O=panel.bed.gz
```

Picard's `IntervalListToBed`: one BED line per interval of the list, byte for byte the
lines Picard writes. Each line holds the contig, the start less 1, the end, the name (`.`
stays `.`), `--score` (`SCORE=`, default 500, any integer) and the strand. `--sort`
(default true) orders the lines by contig, start, end, strand and name; `--sort false`
keeps the file order.

- The list is read as Picard's feature reader reads it: a record on a contig the header
  lacks is skipped, and a file with no `@` line has no contig, so its BED is empty. A
  record Picard rejects (not five fields, a start below 1, an end below start - 1, a strand
  other than `+` or `-`, an end past a contig length other than 0) exits 1.
- `-o FILE` is required; `-o -` writes standard output. A name ending in `.gz` is
  compressed (BGZF, which inflates to Picard's text). `-o` naming the input exits 2, and a
  failed run leaves no file.
- A list of more than 500,000 intervals goes through Picard's sort spill, which keeps the
  low byte of each name character: a name past U+00FF prints as Picard prints it. A name
  with a character whose low byte is 0 exits 1.
- An empty first line, or an empty line right after the `@` lines, exits 1, as in Picard.
  A list of more than 20,000,000 intervals exits 1.
- `--threads` is checked (at most 256) and ignored. `--format` takes `picard` only.

`bed-to-interval-list --dict LIST` converts the BED back. The intervals come back in
sorted order under `@HD VN:1.6 SO:coordinate` when each has a length above 0 and a name
without a space or a double quote (`tests/concordance/test_interval_list_to_bed.py`
checks both tools). `qc --panel` reads the BED.

### vcf-to-interval-list

```bash
bammetrics vcf-to-interval-list calls.vcf.gz -o calls.interval_list
bammetrics vcf-to-interval-list calls.vcf -o - --include-filtered --variant-id-method USE_FIRST
bammetrics VcfToIntervalList I=calls.vcf O=calls.interval_list
```

Picard's `VcfToIntervalList`, byte for byte: `@HD VN:1.6`, one `@SQ` line per `##contig`
line (`LN:0` without a length, `AS` from `assembly`), then one interval per record from
`POS` to `END` (else the end of the reference allele) on `+`, named by its `ID` or
`interval-N` for the Nth record without one. A record that overlaps or abuts the interval
before it in file order joins it: with `--variant-id-method CONCAT_ALL` (the default) the
interval spans both and joins the distinct names with `|`; with `USE_FIRST` it keeps the
first start and name. An unsorted VCF merges only neighbours, as Picard does.

- `--include-filtered` (`INCLUDE_FILTERED=`, `IF=`) keeps records whose `FILTER` is neither
  `.` nor `PASS`.
- A record on a contig without a `##contig` line, or past its length, is written as it is.
  A VCF without `##contig` lines exits 1 (Picard fails with a `NullPointerException`).
- Each record is checked as htsjdk's codec checks its site: a missing column, a `POS`,
  `QUAL` or `END` that is not a number, an empty `ID` or `INFO`, a bad `FILTER` name, an
  allele that is not one, or a repeated allele exits 1 with htsjdk's message. A failed run
  leaves no file.
- The header is read as htsjdk's codec reads it: `VCFv4.0` to `VCFv4.3`, the last
  `##fileformat` line winning; a repeated `ID`, a `##INFO` line without `Description` and
  a `##` line without `=` are read. `VCFv3.3`, `VCFv4.4`, `VCFv5.0`, a `##INFO` line with
  a bad `Type` or `Number` and an unclosed quote exit 1. A header over 64 MiB exits 1.
- The input is plain text, gzip (BGZF or plain) or a BCF 2.1, told by its first bytes.
- Each interval is written as it is made, so memory does not grow with the VCF.
- `-o FILE` is required; `-o -` writes standard output; a name ending in `.gz` is compressed.
  `--threads` is checked (at most 256) and ignored. `--format` takes `picard` only.

`qc --panel` takes the interval list as it is.

### create-sequence-dictionary

```bash
bammetrics create-sequence-dictionary ref.fa -o ref.dict
bammetrics create-sequence-dictionary ref.fa.gz --genome-assembly GRCh38 --species "Homo sapiens"
bammetrics CreateSequenceDictionary R=ref.fa        # writes ref.dict, as Picard does
```

The verb writes the bytes `CreateSequenceDictionary R=FASTA O=FILE` writes: `@HD VN:1.6`,
then one `@SQ` line per FASTA sequence with `SN`, `LN`, `M5` (the MD5 of the bases in
upper case), `AS` when given, `UR` (default `file://` and the FASTA's absolute path,
encoded as Java encodes it) and `SP` when given, then `AN` for a sequence `--alt-names`
names. Without `-o`, or with `-o -`, the same bytes go to standard output. The Picard face
without `O=` writes the FASTA name with its extension replaced by `.dict`, beside it.

- The FASTA name ends in `.fasta`, `.fas`, `.fa`, `.fna` or `.txt`, each also with `.gz`;
  any other name exits 1 (`File is not a supported reference file type`). A `.gz` file is
  read as plain gzip or bgzip, member after member. The `.fai` is never read.
- `O=FILE`, and `-o FILE` in picard format, refuse a file that exists (exit 1, `already
  exists.  Delete this file and try again`). With `--format json`, `jsonl`, `tsv` or
  `human`, `-o FILE` replaces an existing file, as in every verb. The verb exits 2 when
  `-o` or `FILE.md5` names the FASTA or the `--alt-names` file.
- A line feed in `--genome-assembly`, `--uri` or `--species` exits 2 before any file is
  written; Picard fails there too (`Supplied String contains illegal character`).
- `--truncate-names-at-whitespace` (default true) names a sequence by the first word of
  its `>` line. `--num-sequences N` stops after N sequences, at least one.
  `--create-md5-file` also writes `FILE.md5` and needs `-o`.
- `--format json`, `jsonl`, `tsv` and `human` print one row per sequence (`name`,
  `length`, `md5`, `assembly`, `uri`, `species`, `alternate_names`), with no `sample`.
  `--threads` and `--sample` are accepted and ignored.

The tools that look for a `.dict` beside a FASTA (`bed-to-interval-list --dict ref.fa`,
`SD=ref.fa`) read the file this verb writes, and Picard's CollectWgsMetrics takes it as
the dictionary of `R=ref.fa`.

### extract-sequences

```bash
bammetrics extract-sequences --interval-list panel.interval_list -R ref.fa -o panel.fa
bammetrics ExtractSequences INTERVAL_LIST=panel.interval_list R=ref.fa O=panel.fa LINE_LENGTH=60
```

Picard 3.5.0's `ExtractSequences`: for each interval of the list, in file order (no sort,
no merge, duplicates repeat), `>NAME`, the interval's bases from `-R` wrapped every
`--line-length` bases (default 80) and a line end. The header is the whole interval name,
spaces kept. A negative-strand interval is reverse-complemented: A, C, G, T and their lower
case change, `N`, IUPAC codes and every other byte stay, and case is kept (the bases are
the file's, never upper-cased). A zero-length interval writes the name line and an empty
line. A sequence of exactly `--line-length` bases gets no empty line.

- `-R` needs its `.fai` (without it the run fails at the first interval; an empty list
  still gives an empty file). With a `.dict` beside it, the list's `@SQ` lines must equal
  it (`Sequence dictionary for (LIST) does not match sequence dictionary for (FASTA)`);
  without one each contig is found by name in the `.fai`. An interval past the contig end
  (a list whose `LN` is 0) fails with `Query asks for data past end of contig`.
- `--line-length` takes a Java `int`: a negative value wraps at its absolute value, and 0
  fails with `java.lang.ArithmeticException: / by zero` at the second base of a sequence.
- A byte of the FASTA from 0x80 is written as the three UTF-8 bytes of the character
  `0xFF00 | byte`, as Picard's writer does; an interval name is written as UTF-8.
- `-o` named `.gz`, `.gzip` or `.bfq` is written as BGZF (Picard: plain gzip; the same
  bytes inflated). A failed run leaves no file. `-o` may not be the list, the FASTA or its
  index files. `--format` takes `picard` only; `--threads` is checked and ignored.
  Python returns one row, `sequences`. Not a chain step: it reads no BAM and no VCF.

### scatter-intervals-by-ns and non-n-fasta-size

```bash
bammetrics scatter-intervals-by-ns ref.fa -o ref.acgt.interval_list --output-type ACGT --max-to-merge 50
bammetrics ScatterIntervalsByNs R=ref.fa O=ref.interval_list
bammetrics non-n-fasta-size ref.fa
bammetrics NonNFastaSize I=ref.fa INTERVALS=panel.interval_list O=panel.non_n
```

Both read the FASTA as htsjdk's indexed reader does: the name ends in a FASTA extension,
the `.fai` beside it gives each contig's offset and line geometry, and the `.dict` (the
FASTA name with its extension replaced by `.dict`, else the name plus `.dict`) must list
the `.fai`'s contigs in its order with its lengths. A bgzip FASTA named `.gz` is read
through its `.gzi`. The bases are read 1 MiB at a time, whatever the contig length; the
`.fai` and `.dict` are read whole, at most 64 MiB each
(`tests/concordance/test_scatter_intervals_by_ns.py`, `test_non_n_fasta_size.py`,
fixtures from `tests/concordance/n_run_refs.py`).

- `scatter-intervals-by-ns` writes `@HD VN:1.6 SO:coordinate`, the `.dict`'s `@SQ` lines,
  then one interval per run: `Nmer` for a run of `N`, `n` or `.`, `ACGTmer` for a run of any
  other byte (IUPAC codes, `-` and `*` included). An `Nmer` of at most `--max-to-merge`
  bases (default 1) between two `ACGTmer`s joins them, from the start of the list, so a
  joined interval may join the next. `--output-type` (`ACGT`, `N` or `BOTH`, the default;
  upper case only) picks the intervals written. Each interval is written as soon as it is
  decided: at most three are held. `-o` is required; `-o -` writes standard output, and a
  name ending in `.gz` is written as BGZF. `--format` takes `picard` only. Python returns
  one row per contig: its length and the `ACGTmer` and `Nmer` intervals and bases.
- `non-n-fasta-size` counts every base but `N` and `n` (IUPAC codes and `.` count) and
  writes the number and a line end. `--intervals FILE` (an interval list) counts only the
  bases inside it; its `@SQ` line `k` stands for the FASTA's contig `k`, whatever the name,
  as Picard's mask matches them. `--format json` and the other forms print one row,
  `non_n_bases`. `--threads` is checked (at most 256) and ignored; `--sample` is accepted
  and ignored.
- Both exit 1 without a `.fai`, without a `.dict` or with one of no `@SQ` line, with a
  `.dict` whose contigs or lengths differ from the `.fai`, and on a `.fai` line with 0
  bases per line, as Picard fails. `scatter-intervals-by-ns` also exits 1 on a contig of
  no base, which Picard cannot index. A FASTA that ends before the bases its `.fai` gives,
  and a gzip FASTA that is not bgzip, exit 1 where Picard reads bytes that are no bases
  (`KNOWN_DIFFERENCES.md`). A `.fai` line is read as htsjdk's `Scanner` reads it (the
  pattern `(.+)\t+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)` found in the line, a blank line before a
  later entry and a last entry with no line end refused). A FASTA or `.dict` that is no
  regular file exits 1 before it is opened. No output may be the FASTA, its `.fai`, `.gzi`
  or `.dict`, or the `--intervals` file; a failed run writes no file, and with `-o -` prints
  nothing: the list is copied to standard output once it is whole.
- Neither reads a BAM, so neither is a step of `chain` (exit 2).

### normalize-fasta

```bash
bammetrics normalize-fasta ref.fa -o ref.norm.fa --line-length 60
bammetrics NormalizeFasta I=ref.fa O=ref.norm.fa.gz TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE=true
```

Writes `>NAME`, then the bases in lines of `--line-length` (default 100), the last line
shorter, case kept (`tests/concordance/test_normalize_fasta.py`). A sequence of no base
writes its name line alone and logs `WARNING NormalizeFasta Sequence NAME contains 0
bases.` A negative length wraps at its absolute value; 0 fails at the second base of a
sequence (`java.lang.ArithmeticException: / by zero`). A byte above `0x7F` is written as
the JVM writes it: 2 UTF-8 bytes in a name, 3 in the bases. The FASTA is read one of two
ways, as Picard's `getReferenceSequenceFile` picks: with
`--truncate-sequence-names-at-whitespace` and a `.fai` beside it, through the `.fai` (its
names and sequences, in its order); otherwise from the text, names cut at whitespace under
the option. In the text reader a `.dict` beside the FASTA sets each sequence's length: a
shorter entry cuts the sequence, and a dictionary with fewer entries fails. The sequences
are streamed; a failed run leaves no `-o`, and a gzip name is written as BGZF. Not a
chain step. Python returns one row per sequence: its name and bases.

### merge-sam-files

```bash
bammetrics merge-sam-files rg1.bam rg2.bam rg3.bam -o sample.bam --create-index
bammetrics merge-sam-files a.bam -i b.cram -R ref.fa -o merged.bam --sort-order queryname
bammetrics MergeSamFiles I=a.bam I=b.bam O=merged.bam MERGE_SEQUENCE_DICTIONARIES=true COMMENT=lane1
```

Picard's `MergeSamFiles` (`tests/concordance/test_merge_sam_files.py`, inputs from
`tests/concordance/merge_bams.py`).

- The header is `@HD VN:1.6 GO:none SO:<order>`, the first input's `@SQ` lines, every
  input's `@RG` and `@PG` lines sorted by ID, every input's `@CO` lines, then each
  `--comment`. A read group or program ID that two inputs use for different lines is
  renamed `ID.1`, `ID.2` (htsjdk's base 36 counter), and so is each record's `RG` or `PG`.
  No `@PG` line is added.
- The dictionaries must be the same (names or `AN` names, lengths, `M5` when both have
  one), or exit 1. `--merge-sequence-dictionaries` merges them as htsjdk does: a contig the
  merge lacks goes before the next contig they share, or last; two shared contigs in two
  orders exit 1. Each record then names its contigs by the merged index.
- `--sort-order` (default `coordinate`): when every input says that order in its header,
  or with `--assume-sorted`, `--intervals` or `--sort-order unsorted`, the records are
  merged as they come and the order is checked; otherwise they are sorted as `sort-sam`
  sorts them (`--max-records-in-ram`, `--tmp-dir`). `unsorted` takes the inputs one after
  the other; Picard takes them in `System.identityHashCode` order, which changes from run
  to run. A sort of inputs in other orders gets the records in that order too, so records
  that tie in the sort (one read name in two inputs) may come in another order than
  Picard's. `unknown` exits 1 on two inputs with records. `duplicate` on inputs already in
  duplicate order exits 2: htsjdk merges them with a comparator that numbers libraries as
  it meets them.
- `--intervals` (an interval list) keeps the records that overlap an interval, as an
  index query returns them; every input needs an index beside it, or exit 1. BAMmetrics
  reads each input whole.
- `--create-index` needs `--sort-order coordinate`. A `--comment` with a line end exits 2.
  At most 1,000 inputs, all open at once.
- In a chain the stream is the first input and the files after the verb are the others:
  `bammetrics chain lane1.bam + merge-sam-files lane2.bam + mark-duplicates + write
  out.bam`. The step runs on a file of its stream and its BAM is the stream `merged`
  ([docs/chaining.md](chaining.md) section 31).

### reorder-sam

```bash
bammetrics reorder-sam in.bam --sequence-dictionary ref_hg38.dict -o out.bam
bammetrics reorder-sam in.cram -R old.fa --sequence-dictionary new.fa -S -o out.bam
bammetrics ReorderSam I=in.bam SD=new.dict O=out.bam ALLOW_CONTIG_LENGTH_DISCORDANCE=true
```

Picard's `ReorderSam` (`tests/concordance/test_reorder_sam.py`).

- `--sequence-dictionary` is a `.dict`, a FASTA with its `.dict` beside it (a FASTA
  without one exits 1, as in Picard), a SAM, BAM or CRAM, an interval list or a VCF with
  `##contig` lines. A file read whole holds at most 256 MiB.
- Each contig of the input needs a contig of the same name and length in the dictionary,
  or exit 1. `-S` (`--allow-incomplete-dict-concordance`) lets a contig go: its records
  become unplaced (start 0, unmapped flag, CIGAR `*`, MAPQ 0), and their mates get mate
  start 0, the mate unmapped flag and no `MC` tag. `-U`
  (`--allow-contig-length-discordance`) maps a contig of another length and prints
  Picard's warning on standard error.
- The output header is the input's with the new `@SQ` lines. The records are sorted
  again in the input's order (`coordinate` under the new dictionary, `queryname`,
  `duplicate`) as Picard's writer sorts them; `unsorted` is written as read; `unknown`
  exits 1 on two records.
- In a chain the step sorts the stream when its order names a sort, and leaves
  `reordered`.

### fix-mate-information

```bash
bammetrics fix-mate-information sample.bam -o sample.fixed.bam
bammetrics fix-mate-information a.bam b.bam -o merged.fixed.bam --sort-order queryname
bammetrics FixMateInformation I=sample.bam CREATE_INDEX=true
```

Picard's `FixMateInformation` (`tests/concordance/test_fix_mate_information.py`):

- Every `INPUT` is read; several are merged as htsjdk merges them: equal dictionaries, read
  group and program IDs renamed on a collision, queryname order when every input says
  `SO:queryname`, else one input after the other (Picard's order there depends on object
  hash codes and changes from run to run).
- The records are sorted by name unless every input says `SO:queryname` or
  `--assume-sorted` is given; then the records of each name, as they come, get the mate
  reference, start, strand and unmapped flag, `MQ`, `TLEN` and `MC` of their primary mate.
  A paired supplementary record takes them from the other end's primary. An unmapped read
  beside a mapped mate is placed at the mate's start. `--no-add-mate-cigar` removes `MC`;
  `--no-ignore-missing-mates` fails on a primary record without its mate (exit 1). A name
  with two primary first (or second) records fails, as in Picard.
- The output is written in `--sort-order`, default the first input's: `queryname` as it
  comes, with htsjdk's order check; `coordinate` and `duplicate` sorted again with
  `--max-records-in-ram` records per run spilled to `--tmp-dir`; `unknown` fails on a second
  record. `--create-index` with another order than `coordinate` exits 1.
- Without `-o` the one input is rewritten in place: the records go to a temporary file
  beside it, renamed over it when every file is complete, so a failed run leaves the input
  as it was. The file keeps its mode; a symbolic link keeps pointing at it. The index is
  `<input less .bam>.bai`, the MD5 `<input>.md5`. The input must be a regular BAM whose name
  does not end in `.sam` or `.cram` (Picard writes BAM bytes under that name), and this user
  must be able to write it; otherwise exit 2 (exit 1 for a file it cannot write).
- In a chain the step leaves `fixed` and holds its records: a name sort, the mate pass,
  then `--sort-order` (default the stream's). `--assume-sorted`, `--sort-order unknown` and
  a second input are usage errors there.

### filter-sam-reads

```bash
bammetrics filter-sam-reads sample.bam -o kept.bam --filter includeReadList --read-list-file names.txt
bammetrics filter-sam-reads qn.bam -o aligned.bam --filter includeAligned
bammetrics FilterSamReads I=sample.bam O=panel.bam FILTER=includePairedIntervals INTERVAL_LIST=panel.interval_list
bammetrics FilterSamReads I=sample.bam O=rg.sam FILTER=includeTagValues TAG=RG TAG_VALUE=rg1 TAG_VALUE=rg2
```

Picard's `FilterSamReads` (`tests/concordance/test_filter_sam_reads.py`):

- `includeReadList` and `excludeReadList` read `--read-list-file`: each line that is not
  blank names the text before its first whitespace character, so a line that starts with a
  space names nothing; `#` is no comment. Lines end at `\n`, `\r` or `\r\n`; the file is
  UTF-8, inflated first when its name ends in `.gz`, `.gzip` or `.bfq`; an empty file exits
  1; at most 1 GiB, lines of 16 MiB and 50,000,000 distinct names are read. The names go
  into one arena with a hash table of their offsets, at most about 1.5 GiB of memory.
- `includeTagValues` and `excludeTagValues` compare `--tag` with each `--tag-value`. Picard
  compares the tag's Java object with strings, so only a `Z` value can match: an integer,
  float, character or array tag matches no value, and `excludeTagValues` keeps it. Without a
  `--tag-value` nothing matches. A tag of other than two characters exits 1 at the first
  record.
- `includePairedIntervals` keeps a primary paired record whose alignment, or whose mate's
  (its start and `MC`), shares a base with an interval of `--interval-list`; both ends of a
  pair agree. Unpaired, secondary and supplementary records are dropped. A record whose own
  alignment misses and whose mapped mate has no `MC` exits 1. The output order must be
  `coordinate` (exit 1 otherwise).
- `includeAligned` and `excludeAligned` judge a first-of-pair record with the record after
  it, which must be its mate marked second of the pair (exit 1 otherwise): both are kept
  when both are aligned (`includeAligned`), or when either is unmapped (`excludeAligned`).
  The records must come in queryname order of their names (exit 1 otherwise): a
  coordinate-sorted input with pairs fails, as in Picard.
- `includeJavascript` and `--javascript-file` are refused (exit 2): BAMmetrics runs no
  JavaScript (docs/07 Q6). An option for another filter is a usage error, as Picard's
  checks give it: `--tag` with `includeAligned`, `--read-list-file` with `includeTagValues`.
- `--write-reads-files` writes the SAM line of each record read to `<INPUT basename>.reads`
  and of each record written to `<OUTPUT basename>.reads`, both beside `-o`, in UTF-8 as
  Picard writes them: a byte of a BAM name or tag from `0x80` up is the character of that
  value, written as two bytes. A `.reads` name that is an input or `-o` is a usage error.
- The output header is the input's with `SO` set to `--sort-order`; the writer is presorted
  for the input's order and sorts any other (`--max-records-in-ram`, `--tmp-dir`).
- In a chain the step leaves `filtered` and streams, or holds and sorts its records when
  `--sort-order` names another order than the stream's. `--write-reads-files` is a usage
  error there.

### mark-duplicates

```bash
bammetrics mark-duplicates in.bam -o marked.bam --metrics marked.markdup_metrics
bammetrics mark-duplicates a.bam b.bam -o - --metrics ab.markdup_metrics --tagging-policy All | samtools flagstat -
bammetrics MarkDuplicates I=in.bam O=marked.bam M=marked.markdup_metrics TMP_DIR=/scratch
```

The verb runs `MarkDuplicates`, Picard 3.5.0's duplicate marker (0.18.0). `-o BAM` is
`OUTPUT`, the BAM it writes; `-o -` writes it to standard output. `--metrics-file`
(`--metrics`, `-M`, `METRICS_FILE=`) is the `DuplicationMetrics` file. Both are required.
`--format` takes `picard` first; `--format picard,json` adds `METRICS_FILE.json` beside the
metrics file.

- `OUTPUT` holds every input record in input order. The duplicate flag (0x400) is set on
  each duplicate and cleared on every other record, so a flag from an earlier run does
  not survive. `--remove-duplicates` leaves duplicates out, and
  `--remove-sequencing-duplicates` leaves out optical duplicates.
- The header gains one `@PG` line per distinct `PG` value of the input records, chained
  with `PP` to that value, and each record's `PG` tag names its new line. The ID is
  `MarkDuplicates`, then `MarkDuplicates.1` and so on when the ID is taken, as Picard
  numbers them. `VN` is `bammetrics` and the version, `CL` the BAMmetrics command line;
  `--program-group-version` and `--program-group-command-line` replace them.
  `--program-record-id null` adds no line and changes no `PG` tag;
  `--no-add-pg-tag-to-reads` keeps the lines and leaves the tags.
- The metrics file has one row per library and the `set_size` histograms `all_sets`,
  `optical_sets` and `non_optical_sets`; with one library and a size estimate the
  `CoverageMult` column comes first and the key reads `BIN`.
- The input may be coordinate sorted or query-name sorted (by the header or by
  `--assume-sort-order`). In query-name order the secondary, supplementary and
  unmapped records of a duplicate template are flagged too. Any other order exits 1
  after the first read. Several `-i` inputs are merged as Picard merges them; their
  dictionaries must be equal.
- The input is read twice. Standard input and pipes are copied to `--tmp-dir` first.
  Read ends and index lists are sorted in runs of `--max-records-in-ram` entries (1 or
  more, default 4,000,000) spilled to `--tmp-dir` (default the system temporary
  directory). Mates waiting for a mate on a later reference are spilled there too, one
  file per reference; memory holds those waiting on the reference being read. The
  directory `bammetrics-mark-duplicates.<pid>.<16 hex digits>` is made at the first
  spill with mode 0700. Its last part is random, and a name already there is an error,
  never reused. It is removed at the end, on an error, and on SIGINT, SIGTERM or SIGHUP;
  a SIGKILL leaves it. `sort-sam` names its directory `bammetrics-sort-sam.`,
  `check-duplicate-marking` `bammetrics-check-duplicate-marking.` and `chain`
  `bammetrics-chain.`.
- `--tmp-dir` needs about 55 bytes per input record at its peak, during the first read:
  6.5 GiB for the 150.5M-record HG002 exome, 42.1 GiB for a 768.6M-record genome (about
  the size of the output BAM). Peak memory was 0.8 GB on the exome and 2.75 GB on the
  genome at the default `--max-records-in-ram`.
- `-o` and `--metrics-file` are written under temporary names in their directories and
  renamed at the end, so a failed or interrupted run leaves an earlier file whole. An
  output that is an input (by path, symbolic link or hard link), or two outputs that
  name one file, exit 2 before anything is read.
- A CRAM input needs `-R`. Its records come out with the `MD` and `NM` tags htsjdk
  rebuilds while decoding. The output is a BAM, or a CRAM against `-R` for an `-o` ending
  in `.cram`; an `-o` ending in `.sam` exits 2 (the Picard face exits 1); `bammetrics
  chain IN + mark-duplicates + write
  out.sam` writes SAM text. SAM text input is read, plain or in gzip members, at
  `--validation-stringency`.
- `--create-index` writes `marked.bai` beside a coordinate-sorted BAM, the index Picard
  `BuildBamIndex` writes for that BAM, byte for byte;
  `--create-md5-file` writes `marked.bam.md5`. `--compression-level` sets the BGZF level
  (default 5). `--threads` sets the BGZF decompression threads, or the CRAM container
  decoders, and the BGZF compression workers of the output.

KNOWN_DIFFERENCES.md lists what differs from Picard: the `@PG` `VN` and `CL`, the flow
options it refuses, the `READ_NAME_REGEX` syntax and the `MAX_RECORDS_IN_RAM` meaning.

### build-bam-index

```bash
bammetrics build-bam-index sample.bam                         # sample.bai beside the BAM
bammetrics build-bam-index sample.bam -o index/sample.bam.bai
bammetrics build-bam-index sample.bam -o - > sample.bai
samtools sort in.bam | tee sorted.bam | bammetrics build-bam-index - -o sorted.bai
bammetrics BuildBamIndex I=sample.bam O=sample.bai
```

The verb runs `BuildBamIndex`. It writes the `.bai` Picard 3.5.0 writes for the same BAM,
byte for byte: the bin htsjdk computes from each record's start and end, one chunk per
run of records in one BGZF block, the linear index, the metadata bin 37450 of each
reference and the count of records without a coordinate (`crates/core/src/bai.rs`).
samtools and htsjdk read the index as they read their own. `samtools index` writes
another file for the same BAM: 3,694,104 bytes against 7,186,968 on the HG002 exome.

- The header must say `SO:coordinate`. `queryname`, `unsorted`, `unknown` and a header
  without the tag exit 1 with Picard's `Input bam file must be sorted by coordinate`.
- Without `-o` the verb writes beside the BAM: `x.bai` for `x.bam`, the name plus `.bai`
  for any other name. `-o -` prints the index. Standard input (`-`) needs `-o`.
- The Picard face without `O=` writes that file name into the current directory
  (`BuildBamIndex I=dir/x.bam` writes `./x.bai`), as Picard 3.5.0 does. Picard's help says
  beside the BAM.
- The index is written under a temporary name and renamed. A refused or failed run
  leaves no file and keeps an earlier index. `-o` may not name the input.
- `--format` takes `picard` only: an index has one form. `build_bam_index()` in Python
  returns the rows `bam-index-stats` prints for the index written.
- A CRAM is refused: its index is a `.crai`. In a chain the index comes from `write
  --index`; `build-bam-index` as a step exits 2 and says so.
- `--threads` sets the BGZF decompression threads. The index is the same at any count.
  The HG002 exome BAM (10.3 GB, 150.5 M records) takes 11.8 s and 9 MiB at 8 threads;
  Picard takes 85.6 s and 487 MiB (docs/benchmarks.md).

KNOWN_DIFFERENCES.md lists what differs from Picard: records are not validated, an empty
BGZF block in the middle of a file does not end the read, and the verb's default
directory.

### fifo-buffer

```bash
bwa mem -t 8 ref.fa r1.fq r2.fq | bammetrics fifo-buffer | samtools sort -o sorted.bam -
producer | bammetrics fifo-buffer --buffer-size 1073741824 --debug-frequency 10 --name bwa | consumer
producer | bammetrics FifoBuffer BUFFER_SIZE=1073741824 DEBUG_FREQUENCY=10 NAME=bwa | consumer
```

The verb runs `FifoBuffer`, Picard 3.5.0's memory buffer between two commands of a pipe. It
copies standard input to standard output. Any bytes pass unchanged: text, BAM, an empty
input. The verb takes no input argument, no `-o`, no `--format` and no `--sample`; each
exits 2 with the usage line `bammetrics fifo-buffer [OPTIONS] < IN > OUT`.

- `--buffer-size` (`BUFFER_SIZE`) is the most bytes held, 1 to 2147483645, default
  536870912 (512 MiB). The producer waits only when that many bytes are held. The bytes
  are reserved, and written only as the buffer fills: the buffer's resident memory is at
  most twice the most bytes ever held and at most the buffer size. A 4 GiB copy to a
  reader that keeps up peaked at 7 to 11 MiB, a full default buffer at 515 MiB
  (docs/benchmarks.md).
- `--io-size` (`IO_SIZE`) is the most bytes one read or one write moves, default 65536.
  The reader and the writer each hold one chunk of that size, cut to the buffer size:
  128 KiB at the defaults. On an empty input `--io-size 1073741824 --buffer-size 10`
  peaked at 2.8 MiB and `--io-size 1073741824 --buffer-size 1073741824` at 1.76 GiB.
- `--debug-frequency N` (`DEBUG_FREQUENCY`) logs the bytes held on standard error: one line
  before the first read, then one every N seconds. 0 or less logs none. `--name`
  (`NAME`) puts a name in the line. `--verbosity WARNING` or `ERROR` drops the lines.
- The Picard face prints the line as Picard does, without the timestamp:
  `INFO<TAB>FifoBuffer<TAB>Fifo buffer bwa used 1,024 / 1,073,741,824 (0%).` The verb prints
  `bammetrics fifo-buffer: Fifo buffer bwa used 1,024 / 1,073,741,824 (0%).`
- The verb prints one more line on standard error when it starts:
  `bammetrics fifo-buffer: bammetrics chain runs its steps in one process and removes the
  pipe this buffer serves (-q drops this line)`. `-q` or `QUIET=true` drops it. The Picard
  face never prints it. `-v` adds the Picard command line and `copied N of M bytes read`.
- When the reader of standard output closes it, the copy stops and exits 0 with no
  message, and the writer of standard input sees its pipe close. Any other failed write
  exits 1 (`standard output: ...`). A failed read exits 1 after the bytes read before it
  are written.
- Exit codes: 0 after the copy. A bad value or an option Picard refuses (`INPUT`,
  `OUTPUT`, `ASSUME_SORTED`, `GA4GH_CLIENT_SECRETS`) exits 2 on the verb and 1 on the
  Picard face, before one byte is copied.

`fifo-buffer` is no step of `bammetrics chain`. A chain hands records from step to step
in memory and has no pipe to buffer, so `chain BAM + fifo-buffer` exits 2 and says so
([docs/chaining.md](chaining.md) section 1). The verb still serves a pipe into or out of
a chain: `bammetrics chain in.bam + mark-duplicates + write - | bammetrics fifo-buffer |
samtools flagstat -`.

`fifo_buffer()` in Python raises `UsageError`: a Python call has no pipe to buffer
([docs/python.md](python.md)). KNOWN_DIFFERENCES.md lists what differs from Picard: the
first log line, a size of 0, a closed or failed standard output.

### doctor

```bash
bammetrics doctor FILE [-R FASTA] [--records N] [--check-md5] [--expect-build BUILD]
    [--expect-sex male|female] [--sample-sheet FILE --sample NAME]
    [--format text|json|jsonl] [--fail-on warn|fail] [--threads N]
```

`doctor` checks one BAM, CRAM or SAM file before a long run: the kind and version, the
end-of-file marker, the header, `@SQ` count and length, the genome build (GRCh37, hg19,
GRCh38, hg38, T2T-CHM13 or unknown), the `@RG` lines, the sort order against the records,
then over the first 10,000 records the read groups, paired, mapped and duplicate fractions,
read length, quality range (Phred+64), MD and NM; with `-R` the reference's names, lengths
and MD5s against `@SQ`; an index beside the file; the sample sheet row of `--sample`. It
reads no more than that: 0.35 s on a 16 GB CRAM. Each check prints one line with `PASS`,
`WARN`, `FAIL` or `SKIP`, the value and the reason. It writes no file. Exit 10 when a check
fails (or warns, with `--fail-on warn`), 1 when the file, FASTA or sheet cannot be read.
Every check, threshold and form is in [docs/doctor.md](doctor.md).

```bash
bammetrics doctor sample.cram -R ref.fa --expect-build hg38
bammetrics doctor sample.bam --sample-sheet samples.csv --sample NA12878 --format json
```

### interval-list-tools

`IntervalListTools` of Picard 3.5.0 (wave W12, `crates/core/src/interval_list_tools.rs`).
Each input list is padded by `--padding`, the lists are combined by `--action`, then the
result is sorted, inverted (`--invert`), merged (`--unique`, `--dont-merge-abutting`) and
broken at `--break-bands-at-multiples-of`, in Picard's order. `-o` gets the list, or with
`--scatter-count` (or `--scatter-content`) above 1 a directory of
`temp_NNNN_of_N/scattered.interval_list` files, renamed into place as one set; a run that
fails leaves none. `--output-value BASES` or `INTERVALS` prints the count of what was
written to standard output, or to `--count-output`; without `-o` no list is written. The
`@PG` line holds Picard's command line for the same options, so the files equal
Picard's byte for byte. A file named exactly `.vcf`, `.vcf.gz` or `.vcf.bgz` is read as a
VCF (`--include-filtered` keeps its filtered records); every other name is an interval
list, as in Picard. A chain refuses the verb as a step: it reads no BAM.

Stated limits: a list or VCF holds at most 20,000,000 intervals, 1,000,000 header lines
and 8,000,000 header fields; an intersection (`INTERSECT`, `SUBTRACT`, `SYMDIFF`) makes
at most 10,000,000 overlapping pairs and 256 MiB of names; a scatter makes at most
100,000 lists and 32 GiB of text. A value with a line feed exits 2 before any file, as
Picard fails before it reads. A `--count-output` inside a list directory of the scatter
is refused.

```bash
bammetrics interval-list-tools panel_a.interval_list -i panel_b.interval_list --action UNION -o union.interval_list
bammetrics IntervalListTools I=targets.interval_list SI=blacklist.interval_list ACTION=SUBTRACT PADDING=50 O=kept.interval_list
bammetrics interval-list-tools genome.interval_list --scatter-count 24 -M BALANCING_WITHOUT_INTERVAL_SUBDIVISION -o shards
bammetrics interval-list-tools targets.interval_list --unique --output-value BASES
```

`qc --panel` takes the list it writes.

## Post verbs

### accumulate-quality-yield and accumulate-variant-calling

```bash
bammetrics accumulate-quality-yield out/a.qy out/b.qy -o out/sample.qy
bammetrics AccumulateQualityYieldMetrics I=out/a.qy I=out/b.qy O=out/sample.qy
```

Files in, file out; no BAM is read. The two forms write the same metrics.
`accumulate-variant-calling` takes the prefixes `variant-calling` wrote and writes the two
files under `-o PREFIX`, inverting the printed ratios into counts as Picard does.

### convert-sequencing-artifact-to-oxo-g

```bash
bammetrics sequencing-artifact sample.bam -R ref.fa -o out/sample
bammetrics convert-sequencing-artifact-to-oxo-g out/sample -o out/sample
bammetrics ConvertSequencingArtifactToOxoG I=out/sample
```

Reads `PREFIX.pre_adapter_detail_metrics` and `PREFIX.bait_bias_detail_metrics` and writes
`PREFIX.oxog_metrics`, the `CpcgMetrics` rows `CollectOxoGMetrics` writes: one per library
and C-centred context. The positional argument is `INPUT_BASE`; `--pre-adapter-in` and
`--bait-bias-in` name the two files when `FILE_EXTENSION` renamed them, `--oxog-out` the
output. With `--pre-adapter-in`, `--bait-bias-in` and `--oxog-out` the verb needs neither a
positional prefix nor `-o`. The Picard face defaults `OUTPUT_BASE` to `INPUT_BASE`; the verb,
like every prefix verb, defaults `-o` to `./` plus the prefix's file name. `--oxog-out` may
not name either detail file: the run fails and leaves both in place. A detail file cut by
`CONTEXTS_TO_PRINT` that lacks a context the conversion needs fails the run, as in Picard.
The name is the naming rule applied to the class (`oxo-g` from `OxoG`).

### compare-metrics

```bash
bammetrics compare-metrics picard.insert_size_metrics ours.insert_size_metrics
bammetrics compare-metrics a.hs_metrics b.hs_metrics -o diff.txt --marc MEAN_TARGET_COVERAGE:0.01
bammetrics CompareMetrics I=a.txt I=b.txt O=diff.txt OUTPUT_TABLE=diff.table KEY=CATEGORY
```

Two metrics files in, the comparison out; Picard 3.5.0's `CompareMetrics`, exit code
included: 0 equal, 1 NOT equal or an error. The verb writes the comparison (`Comparison of
<class> metrics between files A and B`, `Metrics are equal` or `NOT equal`, then one line
per difference) to `-o`, or to standard output. The Picard face writes it to `O=` only and
prints Picard's log lines on standard error without their timestamp: `INFO` for the
summary, `ERROR` for each difference. `OUTPUT_TABLE` (`--output-table`) gets the value
differences as a `CompareMetrics$MetricComparisonDifferences` metrics file.

- Values are compared typed, by the Java type of the class's field, from a table read out
  of `picard.jar` (`crates/core/picard_fields.tsv`, `make picard-fields`). `0.5` and `0.50`
  in a double column are one value; `5.0` in a long column is an error, as in Picard.
- Rows equal when every field prints the same 6-decimal text, so a change below the sixth
  decimal does not count unless another field of the files differs.
- Rows pair by position (`Key: 0`), or by the `--key` columns' values. A key value that is
  empty is an error in Picard and here.
- `--marc NAME:FRACTION` (`METRIC_ALLOWABLE_RELATIVE_CHANGE`) allows a relative change
  below FRACTION. A change from 0 is a relative change of `1.7976931348623157E308`; a NaN
  relative change is within any allowance.
- `--metrics-to-ignore` leaves a column out but both files must have it;
  `--metrics-not-required` lets either file lack it. `--ignore-histogram-differences`
  stops a histogram difference from failing the files.
- `--format json`, `jsonl`, `tsv` and `human` print one row per difference line: `KEY`,
  `METRIC`, `VALUE1`, `VALUE2` for a value, `DIFFERENCE` for every line. `--threads` and
  `--sample` are accepted and ignored.
- The text on standard output ends with a newline; the `-o` file is Picard's `OUTPUT`
  byte for byte, which has none.
- An `-o` or `--output-table` that names an input, the two naming one file, and `- -`
  (standard input read twice) are usage errors (exit 2). The Picard face writes over an
  input as Picard does.
- `-h` and `--help` print this help and exit 0; Picard prints its usage and exits 1.

### check-duplicate-marking

```bash
bammetrics check-duplicate-marking marked.qname.bam
bammetrics check-duplicate-marking marked.bam -o bad_querynames.txt --mode PRIMARY_MAPPED_ONLY
bammetrics CheckDuplicateMarking I=marked.qname.bam O=bad_querynames.txt MODE=PRIMARY_ONLY
```

A marked BAM or CRAM in, the querynames whose records disagree on the duplicate flag
(0x400) out; Picard 3.5.0's `CheckDuplicateMarking`, exit code included: 0 when every
queryname agrees, 1 when a record differs from the first record of its queryname or on an
error. Whether the marking is right is not checked. The verb writes one line per record
that disagrees (a name repeats when two of its records do) to `-o`, or to standard output,
and the summary (`All records' duplicate markings agree.` or `Found N records that do not
agree on their duplicate flag.`) on standard error. The Picard face writes `O=` only and
prints Picard's log lines on standard error without their timestamp: one `WARNING` per bad
record for the first 100 (`Reads with queryname NAME have different duplicate flags (at
CONTIG:START)`, `null` for an unmapped record), then `Further warnings will be
suppressed.`, then the summary at `ERROR` or `INFO`.

- `SO:queryname` is read in file order, and only adjacent records are one queryname: a
  name that comes back later starts a new group, as Picard's single current name does.
  Any other header (coordinate, unsorted, unknown, no `@HD`) logs `Input file isn't
  queryname sorted. Sorting into temp space.` and is sorted first, in Picard's
  `SAMRecordQueryNameComparator` order (name by bytes, first of pair before second,
  paired before unpaired, forward before reverse, primary before supplementary before
  secondary, `HI` ascending after records without one, file order between ties).
  BAMmetrics keeps the sort keys in memory and writes no temporary file.
- `--mode` (`MODE`) is `ALL` (default), `PRIMARY_ONLY` (secondary and supplementary records
  dropped), `PRIMARY_MAPPED_ONLY` (unmapped records dropped too) or
  `PRIMARY_PROPER_PAIR_ONLY` (proper pairs only; an unpaired record is an error, as
  Picard's `getProperPairFlag` throws). A dropped record does not change the current name.
- `--verbosity ERROR` drops the INFO and WARNING log lines, `WARNING` the INFO lines. The
  verb's summary on standard error follows the same rule: it is an INFO line when every
  name agrees and an ERROR line otherwise, so `--verbosity ERROR` prints it only on a bad
  marking.
- `--tmp-dir` and `--max-records-in-ram` are accepted and ignored: a file without
  `SO:queryname` is sorted in memory, so memory grows with the file.
- Read names print byte by byte, as htsjdk decodes them: a name holding UTF-8 bytes
  above 127 prints each byte as one character, as Picard prints it.
- An `-o` (or `O=`) that is the input file is refused before the read.
- `--format json`, `jsonl`, `tsv` and `human` print one row per bad record: `read_name`,
  `contig` (empty for an unmapped record) and `start` (0 without a position).
- `ASSUME_SORTED` and `STOP_AFTER` are not options of Picard's tool and exit 1 on the
  Picard face, 2 on the verb.
- Python `check_duplicate_marking(bam, mode=..., output=...)` returns the rows; an empty
  list means every queryname agrees. It raises nothing for a bad marking, only for an
  error (a bad `mode`, an unpaired record under `PRIMARY_PROPER_PAIR_ONLY`).

### compare-s-a-ms

```bash
bammetrics compare-s-a-ms old.bam new.bam -o compared.txt
bammetrics compare-s-a-ms old.bam new.cram -R ref.fa --lenient-header --lenient-dup --lenient-low-mq-alignment
bammetrics CompareSAMs old.bam new.bam O=compared.txt COMPARE_MQ=true
```

Two SAM, BAM or CRAM files in, one `SamComparisonMetric` row out; Picard 3.5.0's
`CompareSAMs`, exit code included: 0 when the files are equal, 1 when they differ or on an
error. The Picard face takes the two files as positional arguments anywhere among the
options, as Picard does (`I=` is an unrecognized option there), prints each header
difference on standard output as three lines (`X differs.`, `File 1: A`, `File 2: B`),
writes the metrics file to `O=` only, and ends with `SAM files match.` or `SAM files
differ.`. The verb writes the metrics file to `-o` or standard output and prints Picard's
lines on standard error, each after `bammetrics compare-s-a-ms: `; `-q` drops them.

- The header: the `@HD` version (`1.6` without `@HD`), `CR` and `SO`; per `@SQ` line the
  name, the length, `SP`, `AS`, `M5` and `UR`; per `@RG` line `ID`, `SM`, `LB`, `DS`, `PU`,
  `PI`, `CN`, `DT` and `PL`; per `@PG` line `ID`, `VN` and `CL`. Lines pair by position, and
  a count that differs is one difference. `GO`, `@CO` lines and every other field are not
  compared. `--lenient-header` leaves out `SP`, `AS`, `M5`, `UR` and the `@PG` lines. A `DT`
  prints as htsjdk holds it, in the time zone of the process.
- Records: secondary and supplementary records are skipped. Two records are one read when
  their names are equal and both are unpaired, both first or both second of their pair.
  A pair counts in `UNMAPPED_BOTH`, `UNMAPPED_LEFT` or `UNMAPPED_RIGHT` by its unmapped
  flags, else in `MAPPINGS_MATCH` when reference name and start are equal, else in
  `MAPPINGS_DIFFER`. A record without a partner counts in `MISSING_RIGHT` (a left record) or
  `MISSING_LEFT`. The strand is never compared (Picard compares the left strand with
  itself).
- Names and header values are compared as the strings htsjdk holds: one character per
  byte of a BAM, UTF-8 of a CRAM and of SAM text. `é` as the byte `E9` in a BAM equals `é`
  in SAM text; the UTF-8 bytes `C3 A9` in a BAM are the two characters `Ã©`. Two SAM text
  values that differ in a character above U+00FF (`A` and `Ł`) differ.
- Both headers must name one sort order, else Picard prints `Cannot compare alignments if
  sort orders differ.` and every count is 0. `coordinate` pairs records by place, then the
  rest by key; it is refused when the dictionaries differ. `queryname` merges the two files
  by key, the name in Java string order (not `samtools sort -n` order). `unsorted`, `duplicate`
  and a header without `SO` hold the left file by key. `SO:unknown` exits 1, as in Picard.
- `--lenient-low-mq-alignment` counts a pair as a match wherever it maps when both mapping
  qualities are at most `--low-mq-threshold` (default 3; Picard's help says below, its code
  tests at most). `--lenient-unknown-mq-alignment` does so when both are 255.
- A pair whose duplicate flags differ counts in `DUPLICATE_MARKINGS_DIFFER`.
  `--lenient-dup` forgives the pairs where the two files chose another representative of
  one duplicate set: those pairs are sorted as htsjdk's duplicate order sorts them
  (`--max-records-in-ram` keys per sort, runs in `--tmp-dir`) and need `MC` on a mapped
  record whose mate is mapped once two pairs differ. An unmapped record with a mapped mate
  needs `MC` only when another differing record is at its place, as in Picard.
- `--compare-mq` adds a histogram of pairs by `LEFT,RIGHT` mapping quality (`BIN`, `VALUE`),
  the keys in text order, as Picard writes it.
- `ARE_EQUAL` is `Y` when the headers are equal, the records were compared, and
  `MISSING_LEFT`, `MISSING_RIGHT`, `MAPPINGS_DIFFER`, `UNMAPPED_LEFT`, `UNMAPPED_RIGHT` and
  `DUPLICATE_MARKINGS_DIFFER` are 0.
- Three results that look wrong are Picard's (KNOWN_DIFFERENCES.md, CompareSAMs): a key a
  file gives twice at one place holds one record, so such a file differs from itself; a
  queryname-sorted pair whose right file ends first exits 1 with no result; a file sorted
  by `samtools sort -n` is not in the order the merge expects.
- Memory: the queryname merge holds two records. The other two walks hold the records that
  wait for a partner: none for two files in one order (45 MiB for the 10 GB HG002 exome
  against itself), every primary record of both files when they share no read, every
  primary record of the left file when unsorted. A waiting record costs 233 bytes at the
  peak, 418 under `--lenient-dup` (1,969 and 3,526 MiB for 8.4 million unsorted records;
  Picard holds 6,065 MiB there under `-Xmx8g`, docs/benchmarks.md).
- Memory under `--lenient-dup`: the sorts spill, the duplicate sets read back from them do
  not. One name per record of every left duplicate set of two or more records, the names
  matched so far and one set whole stay in memory, about 470 bytes for each pair whose
  duplicate flags differ (257 MB for 400,000 such pairs in one set, 69 MB without the
  option). The worst case is every pair differing. Picard holds the records of those sets.
- `LEFT_FILE` and `RIGHT_FILE` are absolute paths, the working directory in front of a
  relative one. `-o` may not name an input (exit 2; the Picard face exits 1). A failed run
  writes no file.
- `--format json`, `jsonl`, `tsv` and `human` print the row; `--sample` is accepted and
  ignored. Python `compare_s_a_ms([left, right], lenient_dup=True, ...)` returns the row;
  `ARE_EQUAL` is its verdict.

### check-terminator-block

```bash
bammetrics check-terminator-block sample.bam
bammetrics check-terminator-block calls.vcf.gz -o end.txt
bammetrics CheckTerminatorBlock I=sample.bam
```

How a BGZF file ends; Picard 3.5.0's `CheckTerminatorBlock`, exit code included.
`HAS_TERMINATOR_BLOCK`: the last 28 bytes are the BGZF end-of-file block.
`HAS_HEALTHY_LAST_BLOCK`: no end-of-file block, and the last block ends at the last byte
(a writer that stopped at a block boundary). `DEFECTIVE`, exit 100: anything else, such as
a file cut inside a block, bytes after the end-of-file block, fewer than 28 bytes, a plain
gzip file, a CRAM or SAM text. The Picard face prints the name on standard error, as Picard
does, and nothing on standard output. The verb prints it on standard output or to `-o`.

- The last 64 KiB of the file are read and nothing is inflated, so a 100 GB BAM takes as
  long as a small one. It is htsjdk's `checkTermination`, the test `GatherBamFiles` and a
  header-only record edit use before a block copy.
- The file must be a regular file. A named pipe, a socket or a device exits 2 on the verb
  and 1 on the Picard face without being opened; Picard opens it and reports a size of 0 as
  `DEFECTIVE`.
- A missing file, a directory and a file without read permission exit 1 with htsjdk's
  messages (`Cannot read non-existent file: file:///...`).
- `doctor`'s `eof` check reads the same bytes and says why: it passes on
  `HAS_TERMINATOR_BLOCK`, fails with `no end-of-file block` on `HAS_HEALTHY_LAST_BLOCK` and
  with `cut short` or `bytes after the end-of-file block` on `DEFECTIVE`.
- Picard has no `OUTPUT`: `O=` on the Picard face exits 1 with `Unrecognized option: O`.
  `--format json`, `jsonl`, `tsv` and `human` print one row: `file` and `termination`.
  `--threads` and `--sample` are accepted and ignored.
- Python `check_terminator_block(path)` returns the row and raises nothing for
  `DEFECTIVE`.

### split-vcfs

```bash
bammetrics split-vcfs calls.vcf.gz -o out/calls --strict false
bammetrics split-vcfs calls.vcf.gz --snp-output snps.vcf.gz --indel-output indels.vcf.gz
bammetrics SplitVcfs I=calls.vcf.gz SNP_OUTPUT=snps.vcf.gz INDEL_OUTPUT=indels.vcf.gz STRICT=false
```

Picard 3.5.0's `SplitVcfs`: each SNP record goes to the SNP file and each indel record to
the indel file, both under the input header, written as htsjdk's VCF writer writes them.
The type is htsjdk's `VariantContext.getType`; `INDEL` is asked first.

- Any other type (`MNP`, `MIXED`, `SYMBOLIC`, `NO_VARIATION`, a `*` allele alone) fails the
  run under `--strict` (the default, as in Picard) with `Found a record with type MNP`.
  `--strict false` drops the record. `VERBOSITY=DEBUG` prints Picard's line `Found N
  records that didn't match SNP or INDEL`.
- `-o PREFIX` names `PREFIX.snp.vcf.gz` and `PREFIX.indel.vcf.gz`; without it the prefix
  is `./` and the input's name less `.vcf.gz` (`./calls`). A name ending in `.gz` (`.bgz`,
  `.gzip`, `.bgzf`, any case) is block-compressed with a `.tbi`; a name ending in `.vcf`
  (lower case) is plain text; any other name exits 2 with htsjdk's `Output format type is
  not set` sentence, before any file is made.
- A `VCFv4.3` input exits 1 with Picard's `Writing VCF version VCF4_3 is not implemented`:
  the outputs take the input's header, which htsjdk 5.0.0 cannot write.
- Without `--sequence-dictionary`, a `##contig` ID outside the SAM name pattern exits 1
  with htsjdk's `Sequence name ... doesn't match regex`. `--sequence-dictionary` is read
  line by line, at most 128 MiB and 4,000,000 `@SQ` lines; one with no `@SQ` line is an
  empty dictionary, which fails only once the index needs a contig. A name given twice or
  an `LN` that is no Java `int` exits 1, as in Picard.
- `--create-index` (default true) needs a dictionary: the input's `##contig` lines or
  `--sequence-dictionary` (a `.dict`, a SAM, BAM or CRAM header, an interval list). Without
  one the run exits 1 before any record, as Picard does, even for plain outputs.
- A plain output gets tribble's `.idx` beside it, as Picard writes it (docs/07 decision
  D238 as amended in W17).
- `--create-md5-file` is accepted and ignored: Picard's VCF writers write no `.md5`.
- Both files and their `.tbi` are renamed into place together after the last record. A run
  that fails leaves none of them; Picard leaves the files it began. One file for both
  outputs exits 1.
- In a chain, `split-vcfs` is a split step of a VCF stream (docs/chaining.md section 34).
- Python `split_vcfs(vcf, snp_output=..., indel_output=..., strict=False)` returns one row:
  `snp_records`, `indel_records`, `other_records`.

### make-sites-only-vcf

```bash
bammetrics make-sites-only-vcf calls.vcf.gz -o sites.vcf.gz
bammetrics make-sites-only-vcf calls.vcf.gz -o two.vcf.gz --sample S2 --sample S1
bammetrics MakeSitesOnlyVcf I=calls.vcf.gz O=sites.vcf.gz
```

Picard 3.5.0's `MakeSitesOnlyVcf`: every record without its genotypes, the site columns
and `INFO` as read (`AN` and `AF` stay). The header keeps every line; its sample columns go.

- `--sample NAME` (repeated; `null` clears) keeps those samples' genotypes, in the header
  in sorted order (`String.compareTo`). Their genotypes are written anew as htsjdk writes
  decoded genotypes: `GT` first, the other keys sorted, trailing missing values dropped.
  A record with more genotype columns than the header names samples keeps the first ones,
  as htsjdk's codec does; fewer exits 1.
  A name the VCF lacks gets a no-call at the record's ploidy (`./.`, or `.` for haploid
  genotypes).
- With samples kept, every genotype of a record is decoded, so a bad genotype of any
  sample fails the run, as in Picard. Without, the genotypes stay unread unless the input
  names its samples out of sorted order.
- `--create-index` (default true) needs the input's `##contig` lines; a `.vcf.gz` gets its
  `.tbi`, a plain `.vcf` its `.idx` (decision D238, as for `split-vcfs`).
  `--create-md5-file` is accepted and ignored. `-o` takes the names `split-vcfs` takes.
- `--validation-stringency LENIENT` or `SILENT` writes an `INFO`, `FILTER` or `FORMAT` key
  the header lacks as read, as Picard does (its default options of a VCF writer allow
  missing header fields below `STRICT`); `STRICT`, the default, exits 1 on one.
- A `##contig` ID outside the SAM name pattern exits 1, as for `split-vcfs`, whatever
  `--create-index`. A `--sample` name with a line end exits 2.
- In a chain it is a transform of a VCF stream that leaves the stream `sites`:
  `bammetrics chain calls.vcf.gz make-sites-only-vcf -o sites.vcf.gz`.
- Python `make_sites_only_vcf(vcf, output=..., sample=[...])` returns one row: `records`.

### rename-sample-in-vcf

```bash
bammetrics rename-sample-in-vcf u.vcf.gz -o renamed.vcf.gz --new-sample-name RENAMED
bammetrics rename-sample-in-vcf u.vcf -o renamed.vcf --old-sample-name U --new-sample-name RENAMED
bammetrics RenameSampleInVcf I=u.vcf O=renamed.vcf NEW_SAMPLE_NAME=RENAMED
```

Picard 3.5.0's `RenameSampleInVcf`: the header's one sample column becomes `NEW_SAMPLE_NAME`,
and the records stay as read (a genotype is not decoded, so `0/7` passes). The header is
written as every W16 VCF tool writes it: `##fileformat=VCFv4.2` for a 4.3 input, the lines
sorted, the `FT` line repaired.

- Two or more samples exit 1 (`Input VCF must be single-sample.`). `--old-sample-name`
  must equal the sample (`Input VCF did not contain expected sample. Contained: X`); with no
  sample it exits 1 as Picard's `get(0)` does.
- An input with no sample gets `FORMAT` and the new name, and `GT ./.` in every record;
  without a `##FORMAT=<ID=GT>` line that fails under `STRICT`, as in Picard.
- `--create-index` defaults to **false**. A `.vcf.gz` gets a `.tbi` (the record contigs in
  file order at length 0 when the header has no `##contig` line), a plain `.vcf` an `.idx`
  (which needs the lines). `--create-md5-file` is accepted and ignored.
- `--new-sample-name` with a line feed exits 2; a tab or carriage return passes on the
  Picard face and the verb, and a chain step refuses them (the next step would read several
  columns).
- `-o` that is the input exits 2 before any byte is written (Picard truncates the input); a
  failed run leaves no file and keeps an earlier `-o`.
- In a chain it is a transform of a VCF stream that leaves the stream `renamed`.
- Python `rename_sample_in_vcf(vcf, output=..., new_sample_name=...)` returns one row: `records`.

### update-vcf-sequence-dictionary

```bash
bammetrics update-vcf-sequence-dictionary calls.vcf.gz -o updated.vcf.gz --sequence-dictionary ref.dict
bammetrics update-vcf-sequence-dictionary calls.vcf -o updated.vcf --sequence-dictionary ref.fa --create-index
bammetrics UpdateVcfSequenceDictionary I=calls.vcf.gz O=updated.vcf.gz SD=ref.dict
```

Picard 3.5.0's `UpdateVcfSequenceDictionary`: every record as read, under a header whose
`##contig` lines are those of `--sequence-dictionary`, in the dictionary's order. A contig
line keeps its `ID`, its `length` (0 when the source has none) and its `assembly` (`AS` of
an `@SQ` line, `assembly=` of a VCF); `M5`, `SP`, `UR`, `AN` and the input's own contig
lines are dropped.

- The dictionary's type comes from its name, as htsjdk tells it: a FASTA (`.fa`, `.fasta`,
  `.fna`, `.fas`, `.txt`, each also `.gz`; its `.dict` is read), `.dict`, `.cram`, `.sam`,
  `.bam`, a VCF (`.vcf`, `.vcf.gz`, `.vcf.bgz`) or BCF (`.bcf`) or `.interval_list`
  (also `.gz`). Another name exits 1 with htsjdk's list of types.
- A text dictionary is read as `SAMTextHeaderCodec` reads it at `SILENT`: an `@SQ` line
  without `SN` or `LN` is dropped, `LN` is a Java `int`, the name stops at the first
  whitespace, a name outside the SAM pattern or given twice exits 1. An empty dictionary
  writes no `##contig` line. A VCF with no `##contig` line exits 1 (Picard's
  `NullPointerException`). `--validation-stringency` reaches only a `.sam` dictionary.
- `--create-index` defaults to false. With it a `.vcf.gz` gets its `.tbi` and a plain
  `.vcf` its `.idx`; a record on a contig the new dictionary lacks, or past its length,
  exits 1 with no file. Without it no record is checked against the dictionary.
- The input's contig names are not checked. `--validation-stringency` does not let a key
  the header lacks through, at any level. `--create-md5-file` is accepted and ignored.
- A failed run leaves no file and keeps an earlier `-o`; Picard leaves a partial one.
- In a chain it is a transform of a VCF stream that leaves the stream `dictionary`:
  `bammetrics chain calls.vcf.gz update-vcf-sequence-dictionary --sequence-dictionary ref.dict -o r.vcf.gz`.
  The step takes no `-o`, `--create-index` or `--compression-level`; `write` does.
- Python `update_vcf_sequence_dictionary(vcf, output=..., sequence_dictionary=...)` returns
  one row: `records`.

### filter-vcf

```bash
bammetrics filter-vcf calls.vcf.gz -o filtered.vcf.gz
bammetrics filter-vcf calls.vcf.gz -o filtered.vcf --min-gq 10 --min-dp 5 --min-ab 0.2
bammetrics FilterVcf I=calls.vcf.gz O=filtered.vcf.gz MAX_FS=60 MIN_QD=2
```

Picard 3.5.0's `FilterVcf`: every record kept, its `FILTER` replaced and its genotypes
written anew with their filters in `FT`.

- Site filters: `AlleleBalance` when the het genotypes with `AD` of one allele list (`0/1`
  and `1/0` are two lists) have a smaller summed depth over the total under `--min-ab`
  (default 0); `StrandBias` when `FS` is over `--max-fs` (default the largest double);
  `LowQD` when `QD` is at least 0 and under `--min-qd` (default 0). The input `FILTER`
  is dropped: a record with none of these is `PASS`.
- Genotype filters: `LowGQ` when `GQ` is under `--min-gq`, `LowDP` when `DP` is under
  `--min-dp`. A missing `GQ` or `DP` counts as -1, so a genotype without one is filtered
  at the defaults of 0, as in Picard. Two filters print `LowDP;LowGQ`.
- `AllGtsFiltered` when every genotype that is called and not hom-ref is filtered.
- The genotypes of every record are written anew as htsjdk writes decoded genotypes:
  `GT` first, the other keys sorted, `FT` only in a record with a filtered genotype, `GQ`
  over 99 as 99, `GL` as `PL`.
- The header gains `##FILTER` lines `AllGtsFiltered`, `AlleleBalance`, `StrandBias`,
  `LowQD` and `##FORMAT` `FT`, each only when the input has no line of that `ID`.
- `FS` or `QD` that is a list, a flag or no number exits 1, and so does an `AD` shorter
  than a het genotype's allele index, whatever the thresholds, as in Picard.
- A plain `.vcf` `-o` needs the input's `##contig` lines (exit 1 without, whatever
  `--create-index`) and gets an `.idx`; a `.vcf.gz` needs none and gets a `.tbi` of the
  contigs with records, as Picard writes it. A VCF 4.3 input exits 1.
- `--validation-stringency LENIENT` or `SILENT` writes a key the header lacks as read.
- `JAVASCRIPT_FILE` (`JS`) is an unknown option (exit 2): no JavaScript filter is run
  (docs/07 decision D16).
- In a chain it is a transform of a VCF stream that leaves the stream `vcf-filtered`:
  `bammetrics chain calls.vcf.gz filter-vcf --min-gq 10 -o filtered.vcf.gz`. The `.tbi`
  of a chain's `write` step takes the header's `##contig` lines.
- Python `filter_vcf(vcf, output=..., min_gq=10)` returns one row: `records`.

### fix-vcf-header

```bash
bammetrics fix-vcf-header calls.vcf.gz -o fixed.vcf.gz
bammetrics fix-vcf-header calls.vcf.gz -o fixed.vcf --header new_header.vcf
bammetrics FixVcfHeader I=calls.vcf.gz O=fixed.vcf.gz CHECK_FIRST_N_RECORDS=1000
```

Picard 3.5.0's `FixVcfHeader`: every record written under another header. Each record is
read under the input's header and written under the new one, so a key alone that the input
does not declare stays a flag.

- `--header FILE` (replace mode): the header of that VCF. `--enforce-same-samples` (default
  true) keeps it whole after checking that its sample names, sorted, equal the input's,
  sorted (`The input VCF had a different # of samples ...`, `Mismatch in the 1th sample:
  ...`, exit 1); false takes its lines with the input's sample names in sorted order. A
  `VCFv4.3` header kept whole exits 1 (`Writing VCF version VCF4_3 is not implemented`).
- Without `--header` (rebuild mode) the input is read twice: the first read adds a line for
  each `FILTER` name, `INFO` key and extended `FORMAT` key the header lacks (`Number=.`,
  `Type=String`, a description saying Picard's FixVCFHeader added it), plus the standard
  `FT`, `GT`, `GQ`, `DP`, `AD` and `PL` lines beside any line of the same `ID` and other
  text, as Picard does. `--check-first-n-records N` above 0 reads only `N` records then; a
  key of a later record exits 1. Given with `--header`, `N` of 0 or more exits 2. The
  sample columns are sorted. Standard input is refused.
- Genotypes the codec decodes (the input names its samples out of sorted order) are written
  under the new header's names; otherwise the text goes through as read, so a `--header`
  with the same names in another order puts each genotype under another name, as in
  Picard.
- The index is always written, whatever `--create-index`: a `.tbi` beside a `.vcf.gz` (the
  record contigs at length 0 without `##contig` lines), an `.idx` beside a `.vcf` (exit 1
  without `##contig` lines). `--create-md5-file` is accepted and ignored.
- In a chain it is a transform with `--header` that leaves the stream `header-fixed`:
  `bammetrics chain calls.vcf.gz fix-vcf-header --header h.vcf -o fixed.vcf.gz`. The steps
  after it read what a reader of its file reads, so a bare key the new header declares
  with a value reads back as `KEY=.`. Rebuild mode exits 2 in a chain.
- Python `fix_vcf_header(vcf, output=..., header=...)` returns one row: `records`.

### make-vcf-sample-name-map

```bash
bammetrics make-vcf-sample-name-map a.vcf.gz b.vcf.gz -o cohort.sample_map
bammetrics MakeVcfSampleNameMap I=a.vcf.gz I=b.vcf.gz O=cohort.sample_map
```

Picard 3.5.0's `MakeVcfSampleNameMap`: one line per input VCF, the input as given (a
relative path stays relative), a tab, then the one sample its header names, `\n` after
each line. Picard 3.5.0 writes the input first and the sample second, whatever its
summary says; this file is byte for byte Picard's.

- The lines come in the order of Picard's `HashMap` of the input texts, sized by the
  number of inputs. An input given twice is one line.
- A header with no sample or with several exits 1 with Picard's `Input: X was expected to
  contain a single sample but actually contained N samples.`
- A sample in two inputs keeps both lines and prints Picard's warning `Duplicate sample:
  S. Sample was found in both A and in B` on standard error.
- An input must parse as a `java.net.URI`, as Picard's `IOUtil.getPath` asks: a space or
  `|` in the name exits 1. A `file:///` URI names its absolute path, on the verb as on the
  Picard face; another scheme exits 1. Only headers are read, one at a time, at most 100,000 inputs.
- Not a chain step: it reads the headers of several files and the stream holds one.
- Python `make_vcf_sample_name_map(["a.vcf.gz", "b.vcf.gz"], output=...)` returns one row
  per line: `input`, `sample`.

### gather-vcfs

```bash
bammetrics gather-vcfs c1.vcf.gz c2.vcf.gz -o all.vcf.gz
bammetrics gather-vcfs shards.list --reorder-input-by-first-variant true -o all.vcf
bammetrics GatherVcfs I=c1.vcf I=c2.vcf O=all.vcf COMMENT="joined"
```

Picard 3.5.0's `GatherVcfs`: the records of every input VCF, in the order given, in one VCF
under the header of the first.

- An input whose name does not end in `.vcf`, `.vcf.gz`, `.vcf.bgz` or `.bcf` is a list of
  paths, one per line, blank lines skipped; a list may name lists. A `file:` URI names its
  path. A BCF is read by its magic.
- Before any file is written, each input's `##contig` lines must equal the first input's
  (a missing or 0 length matches any), its samples the first's in order, and its first record
  must come after the first record of the input before (contig by the first input's
  `##contig` order, then position). An input without `##contig` lines exits 1.
- `--reorder-input-by-first-variant true` gathers the inputs in the order of their first
  records, the inputs with none last.
- When every input and `-o` end in `.gz`, `.bgz`, `.gzip` or `.bgzf`, the BGZF blocks are
  copied as Picard copies them: the first input whole, each later one from its first record,
  one end-of-file block. The header is the first input's as written; `--comment` and
  `--create-index` do nothing and a note says so; overlap between files is not checked. The
  block deflated again per later input holds other bytes than Picard's (zlib-rs) and the
  same data.
- Otherwise every record is read under its input's header and written under the first's, as
  htsjdk writes it. The first `--comment` becomes `##GatherVcfs.comment`, unless the first
  header has one. The first record of each input must come after the last record of the input
  before, or the run exits 1. `--create-index` (default true) writes the `.tbi` of a `.vcf.gz`
  and the `.idx` of a plain `.vcf`. A key the first header lacks exits 1.
- A failed run leaves no new file and keeps an earlier `-o`; Picard deletes it on most
  failures. An `-o` that is an input exits 2.
- Not a chain step: it reads several VCF files.
- Python `gather_vcfs(["a.vcf.gz", "b.vcf.gz"], output=...)` returns no rows.

### sort-vcf

```bash
bammetrics sort-vcf shuffled.vcf.gz -o sorted.vcf.gz
bammetrics sort-vcf c2.vcf c1.vcf --sequence-dictionary ref.dict -o all.vcf
bammetrics SortVcf I=c2.vcf I=c1.vcf O=all.vcf.gz MAX_RECORDS_IN_RAM=100000
```

Picard 3.5.0's `SortVcf`: the records of one or more VCFs sorted by contig, then position,
in one VCF under the merged header.

- Every input is a VCF (plain, gzip or BGZF) or a BCF; no list of paths is read. Every header is read before the first record.
- An input with `##contig` lines keeps them. They must be the same dictionary as
  `--sequence-dictionary` or the first input's: the names in order (or one in the other's `AN`
  alternate names), lengths equal unless either is 0; else the run exits 1 with htsjdk's
  `SAM dictionaries are not the same` sentence. An input without them takes the dictionary of
  `--sequence-dictionary` (a `.dict`, a SAM, BAM or CRAM header, or an interval list), else
  the first input's; with neither the run exits 1. A contig line written from the dictionary
  keeps `ID`, `length` and `AS` as `assembly`.
- Every input must name the same samples as the first input that names any, in any column
  order. The output's sample columns are the names in sorted order (`String.compareTo`),
  each genotype written under its name. A record of an input with no samples gets `GT` and
  `./.` per sample.
- The header is htsjdk's `smartMergeHeaders` of the inputs: the first line of a key kept,
  an `INFO` or `FORMAT` line of the same type and another `Number` turned to `Number=.`,
  `Integer` against `Float` keeping the first, any other type pair exiting 1. It is written
  as `VCFv4.2`.
- Records sort by the header's `##contig` order, then `POS`. Records of one place come in
  Picard's order: the inputs in the order given, each in file order, cut in runs of
  `--max-records-in-ram`; each run sorted by Java's `Arrays.parallelSort`, then the runs
  merged, ties to the earlier run. `parallelSort` keeps the input order of a run of at most
  8,192 records; past that, on a machine of more than two processors, it moves some
  records of one place, by a rule that depends on the processor count. bammetrics takes
  the same order for the processors of the machine it runs on.
- With two or more records, a record on a contig the header lacks exits 1 (Picard's
  `NullPointerException`); one record alone is written, except into a `.vcf.gz` with its
  `.tbi`.
- `--max-records-in-ram N` (default 500000, 1 or more) is Picard's: past N records each
  record is written under the output header and read back before it is written, as Picard's
  sort does. The sort itself holds at most 500000 records and 256 MiB, BGZF level 1 runs
  under the first `--tmp-dir`.
- A key the merged header lacks exits 1 at every `--validation-stringency`: Picard's writer
  drops the option that would allow it.
- `--create-index` (default true) writes the `.tbi` of a `.vcf.gz` and the `.idx` of a plain
  `.vcf`. `--create-md5-file` is accepted and ignored.
- A failed run leaves no new file and keeps an earlier `-o`; Picard leaves a header-only
  file when its sort fails. An `-o` that is an input exits 2; Picard overwrites it.
- In a chain it is a transform of a VCF stream that leaves the stream `sorted`, on the
  chain's one VCF: `bammetrics chain calls.vcf.gz sort-vcf -o sorted.vcf.gz`. The lines are
  held (spilled past the limits above) until the stream ends. A second input exits 2.
- Python `sort_vcf(["c2.vcf", "c1.vcf"], output=...)` returns no rows.

### liftover-vcf

```bash
bammetrics liftover-vcf calls.vcf.gz --chain hg19ToHg38.over.chain.gz -R hg38.fa \
  --reject rejected.vcf -o lifted.vcf.gz
bammetrics LiftoverVcf I=calls.vcf O=lifted.vcf CHAIN=a_to_b.chain REJECT=rejected.vcf \
  R=b.fa RECOVER_SWAPPED_REF_ALT=true
bammetrics chain calls.vcf.gz -o lifted.vcf.gz + liftover-vcf --chain a_to_b.chain \
  --reference-sequence b.fa --reject rejected.vcf
```

Picard 3.5.0's `LiftoverVcf`: each record of a VCF lifted over a UCSC chain file onto the
target reference, the lifted records sorted into `-o`, the others into `--reject`.

- The record's span (`POS` to `END`, else to the end of `REF`) is lifted at
  `--liftover-min-match` (default 1.0). No chain, or two, rejects it `NoTarget`; a lifted span
  of another length than `REF` `IndelStraddlesMultipleIntervals`. A lift onto a contig the
  target's `.dict` lacks rejects the record `NoTarget` and exits 1 unless
  `--warn-on-missing-contig`.
- On a minus-strand chain every allele that is not symbolic or `*` is reverse-complemented
  (only `A`, `C`, `G`, `T`); an indel whose reverse complement is not the target's bases is
  rejected `CannotLiftOver`, else it is left-aligned on the target. Its genotypes are written
  anew: `FORMAT` keys in sorted order, `GQ` over 99 as 99, `FT` `PASS` for none.
- The target's `REF` must equal the record's in any case, else `MismatchedRefAllele` with
  `AttemptedLocus` and `AttemptedAlleles`. A biallelic SNP whose `ALT` is the target's base
  is lifted with `REF` and `ALT` swapped under `--recover-swapped-ref-alt` (`SwappedAlleles`,
  `GT` 0 and 1 exchanged, `AD` and `PL` reversed, each `--tags-to-reverse` key as `1 - x`,
  each `--tags-to-drop` key removed); the two lists add to their defaults `AF` and `MAX_AF`,
  `null` clears.
- The header is the input's less `##reference`, with the target's `##contig` lines,
  `SwappedAlleles`, `ReverseComplementedAlleles`, the `Original*` lines with
  `--write-original-position`, and `##reference=file:` and the target's absolute path. The
  sample columns are in sorted order. The reject file has the input's header with the four
  filters and the two `Attempted` keys, and its records in input order.
- The lifted records are sorted by the target dictionary, then `POS`, records of one place
  in Picard's order (`--max-records-in-ram`, as `sort-vcf`), with a `.tbi` beside a
  `.vcf.gz` and an `.idx` beside a `.vcf`. `--disable-sort` writes them as lifted, with no
  index; `--create-index` with it exits 1 as in Picard.
- The target needs its `.dict`. With a `.fai` one contig is read at a time, two held at
  most; without one the FASTA is read whole, as Picard reads it.
- Picard's summary lines go to standard error as `LEVEL<tab>LiftoverVcf<tab>text`, below
  `--verbosity`.
- `-o`, its index and `--reject` are renamed into place together after the last record: a
  failed run leaves no new file (Picard leaves a header-only `OUTPUT` and a partial
  `REJECT`). An output that is an input, or `-o` and `--reject` on one file, exits 2.
- In a chain it is a transform of a VCF stream that leaves the stream `lifted`: the lines
  are held until the stream ends (streamed with `--disable-sort`), and `--reject` is a file
  of the step. The target is the step's own `--reference-sequence`, given after
  `+ liftover-vcf`: the chain's `-R` is never used for it.
- Python `liftover_vcf("calls.vcf", output=..., chain=..., reject=..., reference_sequence=...)`
  returns no rows.

### vcf-format-converter

```bash
bammetrics vcf-format-converter calls.vcf.gz -o calls.bcf
bammetrics vcf-format-converter calls.bcf -o calls.vcf.gz --create-index false
bammetrics VcfFormatConverter I=calls.vcf O=calls.bcf REQUIRE_INDEX=false
```

Picard 3.5.0's `VcfFormatConverter`: every record of a VCF or BCF written in the format of
`-o`'s name.

- The input is told by its first bytes: a BCF 2.1 (raw, not BGZF), else VCF text plain,
  gzip or BGZF. A BCF 2.2 or a BGZF BCF (bcftools output) exits 1 with Picard's sentence.
- The output is told by its name as htsjdk tells it: a name ending `.bcf` (lower case) is a
  BCF 2.1, byte for byte the file Picard writes; `.vcf` is text; `.gz`, `.bgz` and `.bgzf`
  are BGZF text, so `x.bcf.gz` is a VCF. Any other name exits 1.
- `--require-index` (default true) fails with Picard's `An index is required, but none found
  with file ending .idx` unless `X.idx` exists beside the input, or `X.tbi` beside a
  block-compressed name. The index is not read and the input is read whole. Give
  `--require-index false` for a file with no index.
- `--create-index` (default true) writes `-o`'s `.idx` beside a `.vcf` or `.bcf` and a `.tbi`
  beside a block-compressed name, and exits 1 before any file is made when the header has no
  `##contig` line. `--create-md5-file` is accepted and ignored.
- `-o` and its index are renamed into place after the last record: a failed run leaves no
  file (Picard leaves a partial one).
- Not a chain step: `bammetrics chain calls.vcf.gz -o r.bcf` and `write r.bcf` write a BCF.
- Python `vcf_format_converter("calls.vcf", output="calls.bcf", require_index=False)` returns
  one row: `records`.

### merge-vcfs

```bash
bammetrics merge-vcfs c1.vcf.gz c2.vcf.gz -o merged.vcf.gz
bammetrics merge-vcfs shards.list -D ref.dict -o merged.vcf
bammetrics MergeVcfs I=a.vcf I=b.vcf O=merged.vcf COMMENT="merged"
```

Picard 3.5.0's `MergeVcfs`: the records of several sorted VCFs merged by contig and start
into one VCF.

- An input whose name does not end in `.vcf`, `.vcf.gz`, `.vcf.bgz` or `.bcf` is a list of
  paths, one per line; a `file:` URI names its path; a BCF is read by its magic. At most 1,000
  inputs are open at once.
- Each input in turn must have `##contig` lines, or take `--sequence-dictionary` (a `.dict`,
  SAM, BAM, CRAM or interval list), else the first input's dictionary; none exits 1. Its
  contigs must be a subset of the first input's, each at the same index (lengths are not
  compared). Its sorted sample names must equal the first input's that has samples; an
  input without samples may come first, and not after one.
- The header is htsjdk's `smartMergeHeaders`: the first line of each key is kept, a later
  `INFO` or `FORMAT` line of another `Number` and one `Type` makes it `Number=.`, an
  `Integer` and a `Float` keep the first, other types exit 1 with htsjdk's sentence. A
  repeated plain key (`##source`) keeps one line, even inside one input. The version line is
  `VCFv4.2`; a 4.3 header merges with any other version, as in Picard 3.5.0. The sample
  columns are sorted by name and each genotype follows its name. The first `--comment` becomes `##MergeVcfs.comment`.
- The records come out in the order of a `java.util.PriorityQueue` of the inputs, by contig
  and start alone: records at one place come out in the queue's order, not the input's. An
  input out of order exits 1 when its record is handed out; the records before it are
  already written, and no file is left.
- `--create-index` (default true) writes the `.tbi` of a `.vcf.gz` and the `.idx` of a plain
  `.vcf`, with the dictionary of `--sequence-dictionary` or of the first input.
- A failed run leaves no new file and keeps an earlier `-o`; Picard leaves a partial one. An
  `-o` that is an input or a list exits 2.
- Not a chain step on either stream kind: it reads several VCF files.
- Python `merge_vcfs(["a.vcf.gz", "b.vcf.gz"], output=...)` returns no rows.

### find-mendelian-violations

```bash
bammetrics find-mendelian-violations calls.vcf.gz --trios family.ped -o mv.txt
bammetrics find-mendelian-violations calls.vcf.gz --trios family.ped --vcf-dir violations -o mv.txt
bammetrics FindMendelianViolations I=calls.vcf.gz TRIOS=family.ped O=mv.txt MIN_GQ=20
bammetrics chain calls.vcf.gz filter-vcf find-mendelian-violations --trios family.ped -o out.vcf.gz
```

Picard 3.5.0's `FindMendelianViolations`: per trio of the PED file, the variant sites where
the trio could be judged (`NUM_VARIANT_SITES`) and the violations of Mendelian inheritance by
type, one `MendelianViolationMetrics` row per trio.

- The PED is read as Picard reads it: six fields split at whitespace (each tab with
  `--tab-mode`), a line with another count skipped with Picard's `ERROR` line, a later line of
  an individual replacing the earlier, rows in `String.compareTo` order of the individual. A
  trio whose mother, father or offspring is not a sample of the VCF is dropped with Picard's
  `WARNING` line; a founder row (`0 0`) is one. A sex that is not an integer exits 1.
- A trio is judged at a record that is not filtered, has an alternate and is not on
  `--skip-chroms` (`MT`, `chrM`), when its three genotypes hold no no-call, only one-base
  alleles, at most two alleles in all and a variant; a het offspring needs an allele balance
  of `--min-het-fraction` (0.3); the parents a `GQ` of `--min-gq` (30), a de novo offspring
  `PL[0]` of it and any other offspring its `GQ`; all three a `DP` of `--min-dp` (0; a
  missing `DP` is -1). A male offspring is haploid on `--female-chroms` (`X`, `chrX`) outside
  `--pseudo-autosomal-regions` (GRCh37 and GRCh38 regions of X) and on `--male-chroms` (`Y`,
  `chrY`), where an offspring of another sex is skipped. A de novo candidate without `PL`
  (or `GL`), a one-allele call of a diploid offspring and an `AD` shorter than the
  offspring's allele exit 1, as Picard's run fails.
- The VCF is read whole and needs no index (Picard needs one). Only records on a `##contig`
  line with a length, at a position from 1 to that length, are judged, as Picard's queries
  find them; a VCF without `##contig` lines exits 1. `--thread-count` must be at least 1 and
  changes nothing.
- Rows come in the order of the `HashMap` Picard groups them in, keyed
  `FAMILY|FATHER|MOTHER|OFFSPRING`.
- `--vcf-dir DIR` (an existing directory) gets `FAMILY.vcf` (the name made safe as htsjdk
  makes it) per family: the violations of its trios in contig and position order, the first
  of two at one place kept, `MV`, `AC_Orig`, `AF_Orig`, `AN_Orig` added, under the input's
  header lines and four `##INFO` lines, the samples mother, father and offspring of the last
  trio of the family. A file is written only for a trio whose three samples are in the VCF and
  differ; Picard 3.5.0 also writes one for every other row and fails on a founder row after
  the metrics file. A key the header lacks exits 1 under `--validation-stringency STRICT`.
  Every byte is computed before the first file is written; the family files are renamed into
  place as one set, then the metrics file is written.
- A failed run keeps an earlier `-o`. An `-o` that is an input exits 1.
- A tap of a VCF chain: `PREFIX.mendelian_violation_metrics`; `--vcf-dir` exits 2 there.
- Python `find_mendelian_violations("calls.vcf.gz", trios="family.ped", output=...)` returns
  the rows.

### combine-genotyping-array-vcfs

```bash
bammetrics combine-genotyping-array-vcfs a.vcf.gz b.vcf.gz -o all.vcf.gz
bammetrics combine-genotyping-array-vcfs wells.list -o all.vcf
bammetrics CombineGenotypingArrayVcfs I=a.vcf I=b.vcf O=all.vcf
```

Picard 3.5.0's `CombineGenotypingArrayVcfs`: arrays VCFs of different samples, each holding
the same sites in the same order (as `GtcToVcf` writes them), combined into one VCF.

- An input whose name does not end in `.vcf`, `.vcf.gz`, `.vcf.bgz` or `.bcf` (case counts)
  is a list of paths, one per line, blank lines skipped; a list may name lists. A `file:`
  URI names its path on a line of a list; given as an input it is a relative path, as Picard
  reads it. A BCF is read by its magic.
- The samples are each input's names in sorted order, input after input. A sample in two
  inputs exits 1.
- The header is the input headers merged as htsjdk merges them, first input first, less the
  37 lines that describe one chip well (`sampleAlias`, `autocallDate`, `p95Red`, `fileDate`,
  the 23 control lines, ...). Picard merges them in an order that changes with the JVM's
  object hashes; where two inputs hold one key with different lines, bammetrics keeps the
  first input's and Picard the line of an input it picks.
- The records are read one per input per round. Each site must agree with the first
  input's (contig, position, `ID`, `REF`, each `ALT`), and every `INFO` key of a later input
  but `AC`, `AF`, `AN`, `devX_AB`, `devY_AB`, `SOURCE` and `refSNP` must be in the first
  with the same value, else the run exits 1 with Picard's sentence. Inputs of different
  record counts exit 1 (`Mismatch in number of variants among input VCFs`). An `INFO` `DP`
  above 0 exits 1, as Picard fails on it.
- Each record is the first input's site with the first `QUAL` that is not missing, the
  filters of every input, the genotypes of every input and `AC`, `AF` and `AN` counted over
  them (a genotype with a filter counts nowhere). `FORMAT` is written anew for every record:
  `GT`, then every key a genotype holds, sorted.
- The index is written whatever `--create-index` says, as Picard writes it: a `.tbi` beside
  a `.vcf.gz`, an `.idx` beside a `.vcf`, by the first input's `##contig` lines. Without them
  `--create-index true` (the default) exits 1, and so does a plain `-o`.
- A key the merged header lacks exits 1 unless `--validation-stringency` is `LENIENT` or
  `SILENT`.
- A failed run leaves no new file and keeps an earlier `-o`; Picard leaves a partial file.
  An `-o` or index that is an input or a list exits 2.
- Not a chain step: it reads several VCF files.
- Python `combine_genotyping_array_vcfs(["a.vcf.gz", "b.vcf.gz"], output=...)` returns no
  rows.

### merge-ped-into-vcf

```bash
bammetrics merge-ped-into-vcf sample.vcf.gz --ped-file z.ped --map-file z.map \
    --zcall-thresholds-file z.thresholds --zcall-version 1.0 -o zcalled.vcf.gz
bammetrics MergePedIntoVcf VCF=sample.vcf PED=z.ped MAP=z.map ZCALL_T_FILE=z.thresholds \
    ZCALL_VERSION=1.0 O=zcalled.vcf
```

Picard 3.5.0's `MergePedIntoVcf`: the one genotype of each record replaced by the zCall
alleles of its marker. All six options are required.

- The PED has one line: six ignored fields, then two characters per `MAP` line, `A`, `B` or
  `0` (no-call), in MAP order. The MAP's second field names the marker; the VCF record's ID
  must be one of them (`No zCall alleles found for snp ID` exits 1). `A` and `B` are the
  record's `ALLELE_A` and `ALLELE_B` INFO values; a `*` marks the reference allele
  (`C*` against `REF=C`), and an allele that is no allele of the record exits 1
  (`Allele in genotype C not in the variant context [C*, A]`).
- `GT` and `GTZ` hold the zCall alleles as indexes of the record's alleles; `GTA` holds the
  original genotype's first two alleles the same way. `GQ`, `DP`, `AD`, `PL`, `FT`, phase and
  a third allele are lost; the other FORMAT fields (`IGC`) stay. A genotype with no such
  field exits 1 (`java.lang.UnsupportedOperationException`), as does a haploid or missing
  `GT`.
- `AN` counts the called zCall alleles; with an ALT allele `AC` and `AF` follow, `AF` as
  htsjdk prints it (`1.00`, `0.500`, `5.000e-03`); with none they are removed. `zthresh_X`
  and `zthresh_Y` come from the thresholds file (tab separated: marker, X, Y; `NA` in both
  is `.`; the text is kept as read). `AC`, `AF` and `AN` must be declared in the input
  header.
- The header gains `##zcallVersion`, `##zcallThresholds` (the thresholds file's name), the
  INFO lines `zthresh_X` and `zthresh_Y` and the FORMAT lines `GTA` and `GTZ`; a line of
  the same key or ID already there stays.
- Records are written in input order. The index is always written, whatever
  `--create-index`: a `.tbi` beside a `.vcf.gz`, an `.idx` beside a `.vcf` (exit 1 without
  `##contig` lines). No `.md5`. A BCF is read by its magic; a `.bcf` `OUTPUT` fails at
  the first record with a threshold row, as Picard's BCF writer does.
- Picard catches every failure after its file checks, prints the stack trace, exits 0 and
  leaves the records written so far. Here a failure exits 1 with the exception's class and
  message, writes no file and keeps an earlier `-o`. An `-o` that is an input exits 2.
- In a chain it is a transform that leaves the stream `zcalled`: `bammetrics chain
  sample.vcf.gz merge-ped-into-vcf --ped-file z.ped --map-file z.map
  --zcall-thresholds-file z.thr --zcall-version 1.0 -o zcalled.vcf.gz`. Its three files are
  inputs no step may write.
- Python `merge_ped_into_vcf(vcf, ped_file, map_file, zcall_thresholds_file, zcall_version,
  output=...)` returns one row: `records`.

### lift-over-interval-list

```bash
bammetrics lift-over-interval-list in.interval_list --chain hg19ToHg38.over.chain.gz \
    --sequence-dictionary hg38.dict -o lifted.interval_list --reject rejected.interval_list
bammetrics LiftOverIntervalList I=in.interval_list O=lifted.interval_list SD=hg38.dict \
    CHAIN=hg19ToHg38.over.chain.gz REJECT=rejected.interval_list
```

Picard 3.5.0's `LiftOverIntervalList`: each interval lifted through a UCSC chain file, `OUTPUT`
and `REJECT` equal to Picard's byte for byte (a `.gz` name equal after inflation).

- An interval lifts when exactly one chain maps at least `MIN_LIFTOVER_PCT` (a fraction, default
  0.95) of its bases; two chains that pass reject it, two equal chains count as one. The lifted
  span covers the gaps inside the interval, and a minus chain flips the interval and its strand.
  Nothing is merged or uniqued: two inputs that lift to one place are two lines.
- `OUTPUT` is sorted and carries the header of `SEQUENCE_DICTIONARY` (a `.dict`, a FASTA with
  its `.dict`, SAM, BAM, CRAM, VCF or interval list; a `.fai` is refused), every `@SQ` field
  kept, `SO:coordinate`. `REJECT` keeps the input's header and the input's order.
- Every chain's target must be in the dictionary, or the run fails before an interval is lifted.
- The log lines are Picard's (`LEVEL`, class, message; `VERBOSITY` drops `INFO` and `WARNING`).
  The command line and the verb exit 1 after writing both files when any interval was
  rejected; Python returns the rows and does not raise.
- Not a chain step: it reads no BAM and no VCF.
- An `OUTPUT` or `REJECT` that is an input or the other output exits 2 before any file is made;
  both files are renamed into place as one set, so a failed run leaves none and keeps an earlier
  file.

### sort-gff

```bash
bammetrics sort-gff genes.gff3 -o sorted.gff3
bammetrics sort-gff genes.gff3.gz --sequence-dictionary ref.dict -o sorted.gff3.gz
bammetrics SortGff I=genes.gff3 O=sorted.gff3 SD=ref.dict nRecordsInMemory=100000
```

Picard 3.5.0's `SortGff`: the features of a GFF3 sorted by contig, then start, with `###`
where no later feature links to an earlier one.

- The input is read as htsjdk's SHALLOW `Gff3Codec` reads it. Its name must end in `.gff3`,
  `.gff`, `.gff3.gz` or `.gff.gz` (case-sensitive), its first line must be
  `##gff-version 3...`, and its first feature line must have 9 tab-separated fields with
  integer start and end; else the run exits 1 with Picard's `cannot be read by Gff3Codec`.
  A `.gz` name is read through gzip (plain or BGZF).
- Every later line is decoded in turn: `#` comments kept, `##sequence-region` lines kept
  (a contig twice exits 1), `###` and unknown `##` lines dropped (an unknown one noted on
  standard error), nothing read after `##FASTA` or a line starting `>`. Contig, source,
  type and attribute values are URL-decoded (`+` is a space); a trailing `;`, an attribute
  without `=`, a second `ID` or `Name` value, a bad `%` escape or a number Java cannot parse
  exits 1 with htsjdk's sentence and the input's absolute path. A repeated attribute key
  keeps its first place and its last value.
- Features sort by contig name in UTF-16 order, or with `--sequence-dictionary` (a `.dict`,
  a FASTA with its `.dict`, a SAM, BAM or CRAM header, a VCF or an interval list) by its
  order, a contig it lacks ahead of every known one; then by start. Features of one place
  come in Picard's order: runs of `--n-records-in-memory` (default 50000) features, each
  sorted by Java's `Arrays.parallelSort` (input order up to 8,192 features; past that an
  order that depends on the processor count), merged ties to the earlier run.
- Past `--n-records-in-memory` features, every feature is written and read back before it is
  written, as Picard's run files do: a key that decoded to `=` or `%` exits 1, a key that
  decoded to `%41` comes back as `A`, and a value with a space at its edge comes back
  trimmed, its `ID` then unknown (exit 1, Picard's `NullPointerException`). 0 or less exits
  1. The sort holds at most 500000 features and 256 MiB, runs under the first `--tmp-dir`.
- The output is `##gff-version 3.1.25`, every comment, every `##sequence-region` (without
  its circular flag), then the features: contig, source, type and values URL-encoded with
  a space kept, keys as decoded, a score below 0 as `.`, else as Java prints a double.
  `###` goes before a feature on a new contig, or one whose start is past the latest start
  the features written on its contig reach through `ID` and `Parent`.
- `-o` must end in `.gff3`, `.gff`, `.gff3.gz` or `.gff.gz`, checked after the read; a
  `.gz` name is written BGZF. A failed run leaves no new file and keeps an earlier `-o`;
  Picard leaves what it wrote. An `-o` that is the input or the dictionary exits 2; Picard
  sorts in place. Picard prints `hi` on standard output for some features; bammetrics
  does not.
- Not a chain step: it reads a GFF file and no BAM.
- Python `sort_gff("genes.gff3", output="sorted.gff3")` returns one row: `features`, the
  count written.

### fastq-to-sam

```bash
bammetrics fastq-to-sam R1.fastq.gz R2.fastq.gz -o unaligned.bam --sample-name NA12878
bammetrics fastq-to-sam reads.fq -o u.sam --sample-name s1 --sort-order unsorted --quality-format Standard
bammetrics FastqToSam F1=R1.fastq F2=R2.fastq O=u.bam SM=s1 RG=rg1 LB=lib PL=ILLUMINA
```

Picard 3.5.0's `FastqToSam`: every FASTQ record as an unaligned SAM record.

- The header is `@HD VN:1.6 SO:<--sort-order>`, one `@RG` line, then one `@CO` line per
  `--comment`. The `@RG` fields come in Picard's order, `ID SM LB PL PU CN PI DS DT PM PG`,
  each only when given; `--read-group-name` is the `ID` (default `A`). `--run-date` is read
  as ISO 8601 and written in UTC, so it equals Picard's under `TZ=UTC`. No `@PG` line.
- A record's name is its FASTQ header cut at the first space, every trailing `/1` and `/2`
  removed. Its one tag is `RG:Z:<ID>`. A single file gives flag 4, a pair flags 77 and 141,
  first then second; both names of a pair must be equal (Picard's sentence otherwise), and
  the two files must hold as many records. Bases are upper-cased and `.` read as `N`.
- Qualities are read as `--quality-format` (`Solexa`, `Illumina` for Phred+64, `Standard`
  for Phred+33), or as the format the first 10,000 records show (5,000 per file of a pair),
  as htsjdk's `QualityEncodingDetector` guesses it: Phred+33 qualities that are all 64 or
  above read as Illumina, as in Picard. Standard input needs `--quality-format`. Every
  quality must lie in `--min-q` to `--max-q` (0 to 93).
- The reader is htsjdk's `FastqReader`: four lines per record, line ends `\n`, `\r\n` or `\r`,
  each failure with htsjdk's sentence and the record's first line. Blank lines fail unless
  `--allow-and-ignore-empty-lines`; an empty first FASTQ fails unless `--allow-empty-fastq`.
  A gzip or bgzip FASTQ is read by its first bytes whatever its name; Picard goes by the
  name (`.gz`, `.gzip`, `.bfq`).
- `--use-sequential-fastqs` reads `x_001.fastq`, then `x_002.fastq`, ... up to the first
  missing number (also `.fastq.gz`, `.fq`, `.fq.gz`, `.bfq`); a pair needs as many second
  files. It is refused on standard input.
- The records are written in `--sort-order`: `queryname` (default), `coordinate`,
  `duplicate`, sorted as `SortSam` sorts them (runs of `--max-records-in-ram` spilled to
  `--tmp-dir`), or `unsorted` in file order. `unknown` exits before any read; Picard fails
  on the first record. `--create-index` writes `out.bai` for `coordinate`,
  `--create-md5-file` writes `out.bam.md5`.
- A failed run leaves no file; Picard leaves the header it wrote. A read name with a tab, a
  base outside `=ACGTNMRSVWYHKDB`, a `*` sequence and a name over 254 bytes fail for every
  output; Picard writes the first three into SAM text and fails on them in a BAM.
- Step 1 of a chain whose source is a FASTQ (`chain R1.fastq fastq-to-sam --fastq2 R2.fastq
  --sample-name S + ...`, docs/chaining.md section 38); refused on a stream of alignments.

### sam-to-fastq

```bash
bammetrics sam-to-fastq reads.bam -o r1.fastq --second-end-fastq r2.fastq --unpaired-fastq u.fastq
bammetrics sam-to-fastq reads.bam -o r.fastq.gz --interleave true
bammetrics sam-to-fastq reads.bam --output-per-rg true --output-dir fastq/
bammetrics SamToFastq I=reads.bam F=r1.fastq F2=r2.fastq CLIPPING_ATTRIBUTE=XT CLIPPING_ACTION=X
```

Picard 3.5.0's `SamToFastq`: the reads of a SAM, BAM or CRAM as FASTQ, `@NAME/1` and
`@NAME/2` for the ends of a pair, `@NAME` for a read not flagged paired, `+` alone, phred+33
qualities (`*` for a read without bases or qualities).

- One read of the input, no sort. A record flagged paired waits, keyed by its name, until a
  record of the same name comes: the pair is then written, first of pair to `-o` (`FASTQ`)
  and second of pair to `--second-end-fastq`, or both to `-o` with `--interleave true`. So
  the files of a coordinate-sorted input hold the pairs in the order their second records
  come. A read not flagged paired goes to `--unpaired-fastq`, else to `-o`. A pair with
  neither `--second-end-fastq` nor `--interleave` exits 1 with Picard's `Input contains
  paired reads but no SECOND_END_FASTQ specified.`
- Secondary and supplementary records are skipped unless
  `--include-non-primary-alignments true`, QC-failed ones unless
  `--include-non-pf-reads true`. Two records of one name that are not one first and one
  second of pair exit 1 with Picard's `Illegal mate state: NAME`.
- Records still waiting at the end are never written: `--validation-stringency STRICT` (the
  default) exits 1 with `SAM validation error: ERROR::MATE_NOT_FOUND:Found N unpaired
  mates`, `LENIENT` prints `Ignoring SAM validation error: ...` and exits 0, `SILENT` says
  nothing. The records waiting hold at most 4 GiB; past that the run exits 1 and names
  `sort-sam --sort-order queryname`, which puts each pair together. Picard holds them
  without a bound.
- Each read, in Picard's order: `--clipping-attribute TAG` with `--clipping-action` (`X`
  removes the bases and qualities from the tag's 1-based position on, `N` turns those bases
  to `N`, an integer sets those qualities to it as Java's `(byte)` keeps it), counted in the
  stored orientation, with `--clipping-min-length` moving a point under it to it (which keeps
  one base less, as Picard does); then a record on the reverse strand reverse complemented
  unless `--re-reverse false`; then `--read1-trim` or `--read2-trim` bases off the start;
  then `--quality Q` end trimming (bwa's algorithm, one base kept at least); then
  `--read1-max-bases-to-write` or `--read2-max-bases-to-write`. A cut outside the read, an
  integer action over 93 and a clip tag that is no integer exit 1 with a sentence naming
  the record and Java's exception.
- `--output-per-rg true --output-dir DIR` writes `PU_1.fastq` per `@RG` line (or by ID with
  `--rg-tag ID`), made before the first record, and `PU_2.fastq` at the first pair of the
  read group, the name made safe as htsjdk's `makeFileNameSafe` makes it;
  `--compress-outputs-per-rg true` names them `.fastq.gz`. A read group without `PU` exits 1
  with Picard's `The selected RG_TAG: PU is not present in the header.`, a header without
  `@RG` with Picard's sentence, a record without a read group of the header with a sentence
  of bammetrics (Picard: `NullPointerException`). Two read groups whose names come out the
  same fail before the read; Picard writes one file over the other.
- A name ending `.gz`, `.gzip` or `.bfq` is one gzip member at `--compression-level`
  (default 5), deflated by zlib-rs: the text inflates to Picard's bytes, the deflated bytes
  differ. `--create-md5-file true` writes `FILE.md5`, the MD5 of the FASTQ text, as Picard's
  for a gzip file too.
- Picard's parser and validation errors, with its sentences: `FASTQ` against
  `--output-per-rg`, `--compress-outputs-per-rg` and `--output-dir`, the clipping pair,
  `--unpaired-fastq` without `--second-end-fastq`, `--interleave` with it, `--rg-tag`.
- Every file is written under a temporary name and renamed with the others after the last
  record: a run that fails leaves none, where Picard leaves the files it opened. Two
  options naming one file fail before the read.
- A chain step: a sink whose `-o` is `FASTQ` (docs/chaining.md section 38).
- Python `sam_to_fastq("reads.bam", output="r1.fastq", second_end_fastq="r2.fastq")`
  returns no row.

### sam-to-fastq-with-tags

```bash
bammetrics sam-to-fastq-with-tags reads.bam -o r1.fastq --second-end-fastq r2.fastq \
  --sequence-tag-group CR,UR --quality-tag-group CY,UY --tag-group-seperator -
bammetrics SamToFastqWithTags I=reads.bam F=r1.fastq F2=r2.fastq STG=CR STG=CB,UR
```

Picard 3.5.0's `SamToFastqWithTags`: the files of `sam-to-fastq`, and one FASTQ per
`--sequence-tag-group` (required, repeatable).

- Group `i` is a comma list of tags (trimmed, split as Java splits it: `CR,UR,` is `CR` and
  `UR`). Each read written by the main files gets a record there under the same header: the
  `Z` values of its tags joined by `--tag-group-seperator` `i` (Picard's spelling; default
  none) as bases, and as qualities the values of `--quality-tag-group` `i` joined by one `~`
  per separator character, or without that option one `~` per base. The tags are written
  as stored: no clip, trim, cut or reverse applies.
- The file is the group with each comma made `_`, made safe, `.fastq` (`.fastq.gz` with
  `--compress-outputs-per-tag-group true`), beside `-o`; with `--output-per-rg`, one per read
  group in `--output-dir`, named `PU_GROUP.fastq`.
- A tag the read lacks exits 1 with Picard's `Record: NAME does have a value for tag: TAG`,
  a tag name that is not two characters with htsjdk's `String tag does not have length() ==
  2`, a tag that is not text with a sentence of bammetrics. `--quality-tag-group` and
  `--tag-group-seperator` are given once per group or not at all, Picard's sentences
  otherwise.
- A chain step: a sink whose `-o` is `FASTQ` (docs/chaining.md section 38).
- Python `sam_to_fastq_with_tags("reads.bam", output="r1.fastq", second_end_fastq="r2.fastq",
  sequence_tag_group=["CR"])` returns no row.

### bam-to-bfq

```bash
bammetrics bam-to-bfq by_name.bam -o bfq --flowcell-barcode FC --lane 1 --paired-run
bammetrics bam-to-bfq reads.bam -o bfq --output-file-prefix s1 --no-paired-run --read-chunk-size 1000000
bammetrics BamToBfq I=reads.bam ANALYSIS_DIR=bfq F=FC L=1 PE=true NUM=500000
```

Picard 3.5.0's `BamToBfq`: the reads of a SAM, BAM or CRAM as the binary fastq files an old
Maq or bfast pipeline reads.

- Files are `ANALYSIS_DIR/PREFIX.CHUNK.END.bfq`, CHUNK from 0, END `1` (and `2` when
  `--paired-run`). `PREFIX` is `--output-file-prefix`, else `FLOWCELL.LANE` with the text
  `null` for a missing lane. `--paired-run` has no default. The Picard face needs
  `ANALYSIS_DIR` to exist; the verb makes `-o`.
- Each file is one gzip member (Java's header `1f8b 0800 0000 0000 00ff`) at
  `--compression-level` (default 5), so a `.bfq` inflates to the bytes Picard writes while
  the deflated bytes differ (zlib-rs against Java's zlib).
- A record is the name length (an int32, the name plus its NUL), the name with `/1` or `/2`
  and `--read-name-prefix` cut from its start (`RUN_BARCODE:` for `--run-barcode`, else the
  text `null:`), the base count (`--bases-to-write`, else the read length, never the clipped
  length), then one byte per base, `base << 6 | quality`: `A C G T` as 0 to 3, quality at
  most 63. A no-call is base 0 with quality 1 for the first two inside the first 28 bases,
  0 for the later ones there, and 1 from base 28 on. Bases past the retained length, or
  past the read when `--bases-to-write` is longer, are `0x01`. Nothing is complemented.
- `--clip-adapters` (default true) keeps `max(28, XT - 1)` bases when the read has an `XT`
  integer. A read with `XN:i:1` or `XT:i:1` is dropped, and so is a read that fails the
  vendor check unless `--include-non-pf-reads`; no other flag filters. An `XT` that is not
  an integer fails.
- A paired run takes two records at a time: an odd count, two names that differ and two
  first-of-pair flags that agree each fail with Picard's sentence. The record with the
  first-of-pair flag goes to the `.1` file. A pair is dropped when both have `XN:i:1`,
  either fails the vendor check or either has `XT:i:1`.
- `--reads-to-align N` reads the input twice and needs `SO:queryname`: it writes every
  `floor(count / N)`-th read or pair (stride 1 when that is 0). The count has its own
  filters (no `XT` filter; a pair is not counted when both have an `XN`; a read that fails the
  vendor check is never counted, whatever `--include-non-pf-reads` says).
- After every `--read-chunk-size` reads or pairs written (default 2,000,000; 0 or less one
  chunk) the next chunk opens, so an exact multiple leaves one empty chunk.
- Every file is written under a temporary name and renamed into place after the last record
  as one set. A failed run leaves none; Picard leaves the files it had opened. A CRAM is
  read with `-R`; Picard fails without a reference at the write pass.
- Not a chain step: a paired run needs adjacent mates. Python `bam_to_bfq("by_name.bam",
  analysis_dir="bfq", flowcell_barcode="FC", paired_run=True)` returns no row.

### mark-illumina-adapters

```bash
bammetrics mark-illumina-adapters unaligned.bam --metrics adapters.txt -o marked.bam
bammetrics mark-illumina-adapters unaligned.bam --metrics adapters.txt --adapters null --adapters NEXTERA_V2
bammetrics MarkIlluminaAdapters I=unaligned.bam O=marked.bam M=adapters.txt APT=1000
bammetrics chain unaligned.bam mark-illumina-adapters --metrics adapters.txt -o marked.bam
```

Picard 3.5.0's `MarkIlluminaAdapters`: each read gets `XT:i`, the 1-based position of the
first adapter base in sequencing order (a reverse-strand read is matched on its reverse
complement), from Picard's `ClippingUtility` and `AdapterMarker`.

- `--adapters` takes the `IlluminaAdapterPair` names (`PAIRED_END`, `INDEXED`, `SINGLE_END`,
  `NEXTERA_V1`, `NEXTERA_V2`, `DUAL_INDEXED`, `FLUIDIGM`, `TRUSEQ_SMALLRNA`,
  `ALTERNATIVE_SINGLE_END`, case-sensitive); each adds to the default `INDEXED`,
  `DUAL_INDEXED`, `PAIRED_END`, and `null` clears. `--five-prime-adapter` and
  `--three-prime-adapter` add a custom pair after them; one without the other is a usage
  error.
- Each adapter is cut to `--adapter-truncation-length` bases (default 30) and trailing `N`s;
  pairs equal after the cut are one. A single read is matched against the 3' adapter
  (`--min-match-bases-se` 12, `--max-error-rate-se` 0.1), read 1 of a pair against the 3'
  adapter and read 2 against the 5' adapter in read order (`--min-match-bases-pe` 6,
  `--max-error-rate-pe` 0.1); one end alone needs twice the pair minimum.
- After `--prune-adapter-list-after-this-many-adapters-seen` reads with an adapter (`APT`,
  default 100; below 1 never) only the `--num-adapters-to-keep` most frequent pairs (default
  1, at least 1) are matched. Two pairs with one count keep one, as Picard's `TreeMap` does.
  The read or pair of the call that reaches the count loses its `XT` when its pair is
  dropped; Picard strips the same from the records it still holds, which a SAM or BAM
  writer has written already. A CRAM `-o` differs there: htsjdk's CRAM writer still holds
  the records of its open container and Picard strips those too.
- Paired records need `SO:queryname` and their mate as the next record (Picard's errors:
  `Input file must be sorted by queryname`, `Missing mate pair for paired read`,
  `Adjacent reads expected to be mate-pairs have different names`, `Two reads with same
  name but not correctly marked as 1st/2nd of pair`). Single reads take any order. No
  record is filtered; an `XT` already there is removed first.
- `--metrics` (Picard `METRICS`, required) gets the histogram `clipped_bases` (read length
  less `XT` plus one) by `read_count`, mates counted apart; with no `XT` the file has its
  header lines only. `-o` is optional: every record in input order under the input header
  with `@HD VN:1.6`, no `@PG`; SAM text for a `.sam` name, a CRAM with `-R` for `.cram`.
  Every file is renamed into place when complete; a failed run leaves none.
- A chain transform (stream `adapters`); `--metrics` is required on the step and the BAM
  options belong to `write`. Python `mark_illumina_adapters("u.bam", metrics="m.txt",
  output="marked.bam")` returns the histogram rows.

### merge-bam-alignment

```bash
bammetrics merge-bam-alignment --unmapped-bam unaligned.bam --aligned-bam aligned.bam -R ref.fa -o merged.bam
bammetrics merge-bam-alignment --unmapped-bam u.bam --read1-aligned-bam r1.bam --read2-aligned-bam r2.bam -R ref.fa -o merged.bam --sort-order queryname
bammetrics MergeBamAlignment UNMAPPED_BAM=u.bam ALIGNED_BAM=a.bam R=ref.fa O=merged.bam HARD_CLIP_OVERLAPPING_READS=true
```

Picard 3.5.0's `MergeBamAlignment`: each read of the unmapped BAM (query-name order) takes
the hits of the aligned files that carry its name; a read without one is written as it is,
unless `--aligned-reads-only`.

- Aligned input: `--aligned-bam` (repeated: merged in query-name order, the dictionaries
  equal), or `--read1-aligned-bam` and `--read2-aligned-bam` together, whose names lose
  `/1` and `/2`. An aligned input out of query-name order (bwa's output) is sorted by
  `SAMRecordQueryNameComparator` in runs of 500,000 records under `--tmp-dir` and walked
  again; an unmapped BAM that is not a regular file then fails with Picard's sentence.
- `-R` needs its `.dict` (merged with the aligned dictionary by
  `--matching-dictionary-tags`, which must hold `M5` and `LN`) and its `.fai`. The header
  is new: `@HD VN:1.6 SO:<order>`, the merged `@SQ`, the unmapped BAM's `@RG`, and one
  `@PG` (the `--program-record-id` options, else the aligned file's single `@PG`); each
  read gets `PG:Z` unless `--add-pg-tag-to-reads false`.
- Several hits of a read: `--primary-alignment-strategy` `BestMapq` (default; ties drawn
  from `java.util.Random(1)`), `EarliestFragment` (unpaired reads only), `BestEndMapq`,
  `MostDistant`. `--max-insertions-or-deletions` (default 1, -1 none) drops alignments
  with more `I` and `D` elements; `--include-secondary-alignments false` drops secondary
  records.
- Per record: the aligner's tags except reserved ones (lower case first, `X`, `Y`, `Z`;
  `--attributes-to-retain` keeps some, `--attributes-to-remove` drops some and wins); on
  the reverse strand the bases reverse complemented, `--attributes-to-reverse-complement`
  (default `E2`, `SQ`) then `--attributes-to-reverse` (default `OQ`, `U2`) in sorted
  order; an alignment past its contig end soft-clipped there; `--read1-trim` and
  `--read2-trim` and unwritten bases as soft clips; `XT` clipped with `--clip-adapters`
  (default true); a record left with no aligned base or starting past its contig made
  unmapped.
- Pairs: `--clip-overlapping-reads` (default true) soft-clips each end past its mate's 5'
  end, `--hard-clip-overlapping-reads` then hard-clips past the unclipped ends with the
  bases in `XB` and `XQ`; mate fields, `MQ`, `MC` (`--add-mate-cigar`), `TLEN`; the
  proper-pair flag by `--expected-orientations` (default FR; `--jump-size` makes it RF)
  unless `--aligner-proper-pair-flags`. Supplementary records take the mate's primary.
- `--unmap-contaminant-reads`: a template whose earliest primary hit has fewer than
  `--min-unclipped-bases` (default 32) aligned bases between two soft clips is unmapped
  as `--unmapped-read-strategy` says (`DO_NOT_CHANGE`, `COPY_TO_TAG` and `MOVE_TO_TAG`
  with `OA`, `DO_NOT_CHANGE_INVALID`), with `CO:Z:Cross-species contamination`.
- `--sort-order` coordinate (default) sorts after the walk and computes `NM`, `MD` and `UQ`
  from `-R` (`--is-bisulfite-sequence` counts `NM` as for bisulfite reads); queryname,
  unsorted, unknown and duplicate write as walked and keep the aligner's `NM` and `MD`.
  `--read1-trim` or `--read2-trim` past the read fails on any order (Picard writes the
  record on the presorted ones).
- `-o` is a BAM, SAM text for `.sam`, a CRAM for `.cram`; renamed into place when
  complete, so a failed run leaves no file. Picard's log lines are not printed. Not a
  chain step: it reads an unmapped BAM and aligned BAMs together. Python
  `merge_bam_alignment("u.bam", aligned_bam=["a.bam"], reference_sequence="ref.fa",
  output="merged.bam")` returns no row.

### mark-duplicates-with-mate-cigar

```bash
bammetrics mark-duplicates-with-mate-cigar sorted.bam -o marked.bam --metrics-file dup.txt
bammetrics MarkDuplicatesWithMateCigar I=sorted.bam O=marked.bam M=dup.txt MINIMUM_DISTANCE=300
bammetrics chain sorted.bam mark-duplicates-with-mate-cigar --metrics-file dup.txt insert-size -o out/s
```

Picard 3.5.0's `MarkDuplicatesWithMateCigar`: one pass over a coordinate-sorted input. Each
mapped primary record is one end keyed by its own unclipped 5' position and, when its mate
is mapped, the mate's unclipped 5' position from `MC`; the best end per key stays, a worse
one is marked at once. Each end of a pair is decided at its own key.

- The input header must say `SO:coordinate` (after `--assume-sort-order`); else `This
  program requires inputs in coordinate SortOrder`. Several inputs are merged as
  `mark-duplicates` merges them.
- `--duplicate-scoring-strategy` `TOTAL_MAPPED_REFERENCE_LENGTH` (default; the read's and
  its mate's reference length) or `RANDOM`; `SUM_OF_BASE_QUALITIES` is refused. Ties go to
  the lower `RG:name`, then to the first of pair.
- `--minimum-distance` (default -1: twice the first mapped read's length, at least 100, as
  Picard's code does) is the window an end waits in. A record whose 5' clip or `N` reaches
  past it fails with Picard's sentence and the distance it needs.
- A record with a mapped mate and no `MC` is passed through unmarked
  (`--skip-pairs-with-no-mate-cigar`, default true); false fails on it.
- Input duplicate flags are cleared. `DT` tags pass through. `--remove-duplicates` drops
  duplicates; unmapped reads at the end of the file are never dropped.
- Held records spill to `--tmp-dir` past `--max-records-in-ram` (default 500000) in files of
  `--block-size` records (default 100000); the output does not depend on either.
- `@PG`: `--comment` lines, then one record per leaf of the input's `@PG` chains (`PN`
  `MarkDuplicatesWithMateCigar`, `PP` the leaf); a header with no `@PG` gets none. A record
  whose `PG` names a leaf gets the new ID (`--add-pg-tag-to-reads`, default true); others
  keep theirs.
- `-o` is a BAM, SAM text for `.sam`, a CRAM with `-R` for `.cram`; `--metrics-file` gets
  the `DuplicationMetrics` rows and the `set_size` histograms. Every file is renamed into
  place when complete; a failed run leaves none. Picard's log lines are not printed.
- A chain transform that streams (stream `marked`): `--metrics-file` is required on the
  step, the BAM options belong to `write`, held records spill past `--sort-memory`. Beside
  `mark-duplicates` in one chain, one step needs `--as`. Python
  `mark_duplicates_with_mate_cigar("in.bam", output="marked.bam", metrics_file="dup.txt")`
  returns the metrics rows.

### simple-mark-duplicates-with-mate-cigar

```bash
bammetrics simple-mark-duplicates-with-mate-cigar sorted.bam -o marked.bam --metrics-file dup.txt
bammetrics SimpleMarkDuplicatesWithMateCigar I=sorted.bam O=marked.bam M=dup.txt DS=RANDOM
bammetrics chain sorted.bam simple-mark-duplicates-with-mate-cigar --metrics-file dup.txt insert-size -o out/s
```

Picard 3.5.0's `SimpleMarkDuplicatesWithMateCigar`: every record is sorted in htsjdk's
duplicate order, cut into duplicate sets (records with the same library, reference, unclipped
5' position, orientation and, for a pair with both ends mapped, the mate's unclipped 5'
position from `MC`), each set flagged, then sorted back to coordinate order.

- The input header must say `SO:coordinate` (after `--assume-sort-order`); else `This
  program requires inputs in coordinate SortOrder`. The records are not checked for order.
  Several inputs are merged as `mark-duplicates` merges them.
- `--duplicate-scoring-strategy` `SUM_OF_BASE_QUALITIES` (default; each record alone, so
  the two ends of a pair may keep different templates), `TOTAL_MAPPED_REFERENCE_LENGTH` or
  `RANDOM` (by read name, so both ends agree). A record of a pair with both ends mapped and
  no `MC` fails (`Mate CIGAR (Tag MC) not found: NAME`); under
  `TOTAL_MAPPED_REFERENCE_LENGTH` so does an unmapped record with a mapped mate and no `MC`
  that Picard scores.
- In each set the best record keeps 0x400 cleared and every other mapped primary record of
  another name gets it. An unmapped, secondary or supplementary record keeps the duplicate
  flag it was read with, and an unmapped one is counted by it.
- Optical duplicates are searched per set whose best record is the first end of a pair with
  both ends mapped, one entry per read name; sets of one record are not counted in the
  `set_size` histograms. `--read-name-regex null` turns the search off.
- No `@PG` line is added. Every record's `PG` tag is removed unless `--program-record-id
  null`; `--comment` adds `@CO` lines. `DT` tags pass through. `--remove-duplicates` drops
  every record flagged after the sets, unmapped and secondary ones included.
- The MarkDuplicates options Picard accepts and this tool does not read (`TAGGING_POLICY`,
  `BARCODE_TAG`, `FLOW_MODE`, ...) are accepted and change nothing.
- Both sorts hold `--max-records-in-ram` records (default 500000) and spill to `--tmp-dir`;
  the output does not depend on either.
- `-o` is a BAM, SAM text for `.sam`, a CRAM with `-R` for `.cram`; `--metrics-file` gets
  the `DuplicationMetrics` rows and the `set_size` histograms. Every file is renamed into
  place when complete; a failed run leaves none. Picard's log lines are not printed.
- A chain barrier that holds the stream in both sorts (stream `marked`), each with half of
  `--sort-memory`; `--metrics-file` is required on the step, the BAM options belong to
  `write`. Python `simple_mark_duplicates_with_mate_cigar("in.bam", output="marked.bam",
  metrics_file="dup.txt")` returns the metrics rows.

### umi-aware-mark-duplicates-with-mate-cigar

```bash
bammetrics umi-aware-mark-duplicates-with-mate-cigar sorted.bam -o marked.bam --metrics-file dup.txt --umi-metrics-file umi.txt
bammetrics UmiAwareMarkDuplicatesWithMateCigar I=sorted.bam O=marked.bam M=dup.txt UMI_METRICS=umi.txt MOLECULAR_IDENTIFIER_TAG=MI
bammetrics chain sorted.bam umi-aware-mark-duplicates-with-mate-cigar --metrics-file dup.txt --umi-metrics-file umi.txt insert-size -o out/s
```

Picard 3.5.0's `UmiAwareMarkDuplicatesWithMateCigar`: `simple-mark-duplicates-with-mate-cigar`
with each duplicate set cut into UMI families before it is flagged and counted.

- Every record needs the UMI tag (`--umi-tag-name`, default `RX`), unmapped and secondary
  records included: else `Read NAME does not contain a UMI with the RX attribute.`. With
  `--allow-missing-umis` a missing UMI reads as empty and an empty UMI tag is removed from
  its record.
- A UMI holds only `ATCGNatcgn-`. Two UMIs of one set join a family when their Hamming
  distance is at most `--max-edit-distance-to-join` (default 1; below 0 only equal UMIs
  join); families chain (`A` near `B`, `B` near `C`). UMIs of one set must have one length.
- Each family is a set of its own: its best record keeps 0x400 cleared, every other mapped
  primary record of another name gets it.
- `--molecular-identifier-tag MI` writes `contig:position/UMI` on each record: the record's
  start when reverse, else its mate's; `null` as the contig of an unmapped record; the UMI the
  most frequent one of the family without `N` (a tie to the best record).
- `--duplex-umi`: UMIs are `X-Y`; a bottom-strand read's UMI reads as `Y-X`, and the
  molecular identifier ends `/A` (top) or `/B` (bottom). A mapped unpaired record fails
  (`Inappropriate call if not paired read`).
- `--umi-metrics-file` (required) gets one `UmiMetrics` row per library, in the order of
  Picard's `HashMap`, after `--metrics-file`. Only the first library with an `N`-free UMI
  can have UMIs: any other library with one fails `UMIs of differing lengths were found.`, as
  Picard does.
- `MINIMUM_DISTANCE`, `BLOCK_SIZE`, `SKIP_PAIRS_WITH_NO_MATE_CIGAR` and `ASSIGNED_UMI_TAG`
  are unknown options, as in Picard. Every other option is the Simple tool's.
- A chain barrier that holds the stream in both sorts (stream `marked`); `--metrics-file`
  and `--umi-metrics-file` are required on the step, the BAM options belong to `write`.
  Python `umi_aware_mark_duplicates_with_mate_cigar("in.bam", output="marked.bam",
  metrics_file="dup.txt", umi_metrics_file="umi.txt")` returns the duplication rows.

### independent-replicate

```bash
bammetrics independent-replicate sorted.bam --vcf calls.vcf -o replicates.txt --matrix-output matrix.txt
bammetrics CollectIndependentReplicateMetrics I=sorted.bam V=calls.vcf O=replicates.txt MO=matrix.txt
bammetrics chain sorted.bam + independent-replicate --vcf calls.vcf + insert-size -o out/s
```

Picard 3.5.0's `CollectIndependentReplicateMetrics`, which Picard marks experimental: how
many reads that look like duplicates are independent replicates of the molecule.

- The sites are the VCF's heterozygous SNPs for the sample (`--sample`, or the VCF's only
  sample): not filtered, `GQ` at least `--minimum-gq` (default 90; a missing `GQ` is -1). The
  sample's genotype order decides which allele counts as the first: `1|0` makes the alternate
  the "reference" column.
- The reads over a site that are mapped, primary, at least `--minimum-mq` (default 40) and,
  with `--filter-unpaired-reads` (default true), paired with the mate mapped, are sorted into
  duplicate sets as `MarkDuplicates` orders them (library, contig, unclipped 5' end, ...).
  The sets are walked in that order, so a set of a later library or a reverse read clipped
  at its 3' end reaches the walk after the site it covers has passed, as in Picard.
- A set of two or three is classed by the bases at the site: both alleles, one allele, or a
  third base, which drops the site. A read whose base quality at the site is at most
  `--minimum-bq` (default 17) skips its set. Sets of two compare their UMIs
  (`--barcode-tag`, default `RX`) when every quality of `--barcode-bq` (default `QX`) is at
  least `--minimum-barcode-bq` (default 30).
- `-o` gets one `IndependentReplicateMetric` row and the `alleleBalance`, `editDistance`
  histograms; `--matrix-output` the UMI pairs of the one-allele sets of two with their
  counts and Hamming distance. The rates are Picard's formulas as written.
- `--stop-after N` stops after N duplicate sets, counted after the sort.
- The input needs an index beside it (`.bai`, `.csi`, `.crai`): Picard queries it, and
  fails `INPUT file must have an index.` without one, also for SAM text and standard input.
  bammetrics reads the file once and never opens the index.
- In a chain it is a tap that needs no index: the stream must be in coordinate order
  (`SO:coordinate`), and `--matrix-output` is a file of the step. Python
  `collect_independent_replicate_metrics("in.bam", vcf="calls.vcf",
  matrix_output="matrix.txt")` returns the row.

### convert-haplotype-database-to-vcf

```bash
bammetrics convert-haplotype-database-to-vcf map.haplotype_map.txt -R ref.fa -o map.vcf
bammetrics convert-haplotype-database-to-vcf map.haplotype_map.txt.gz -R ref.fa -o map.vcf.gz
bammetrics ConvertHaplotypeDatabaseToVcf I=map.haplotype_map.txt R=ref.fa O=map.vcf
```

Picard 3.5.0's `ConvertHaplotypeDatabaseToVcf`: a haplotype map, the SNPs a fingerprint is
read at grouped into blocks in linkage, written as Picard's VCF form of the map.

- The input is the VCF form when its name ends `.vcf`, `.vcf.gz` or `.bcf`, else the text
  form: SAM header lines, then one row per SNP (contig, position, name, major and minor
  allele, MAF, anchor SNP, panels; gunzipped for a `.gz` name). Each error is Picard's
  sentence: no header, a row of fewer than 6 or more than 8 fields, a bad number, an allele
  pair outside `ACGT`, an anchor with no block, two SNPs at one locus, a contig the header
  lacks. An empty allele field, which Picard reports as a Java exception, exits 1 with
  `Haplotype map record has an empty allele field`. A VCF-form error that Picard ends with
  the record's text ends here with its `CONTIG:POS`.
- `-R` is required and needs its `.fai`. One record per SNP, sorted by the map's contig
  order and position: where the map's major allele is the reference base, REF is the minor
  allele, ALT the major and `AF` 1 - MAF, as Picard writes them. A block of two SNPs or more
  is phased (`GT:PS`, `PS` the block's first position), a single SNP `0/1`. The header names
  the map's contigs (with `assembly` from `-R`'s file name) and `-R` as `file://` and its
  absolute path, unresolved.
- A `.vcf` gets an `.idx` from the `.dict` beside `-R`, and exits 1 without one (htsjdk's
  `A reference dictionary is required` sentence); a `.vcf.gz` gets a `.tbi`. The index is
  written whatever `--create-index` says, and no `.md5`, as in Picard. A `.bcf` is refused
  before any file is made: Picard fails on the first phased record with a
  `ClassCastException`.
- A SNP whose alleles both miss the reference base, or past its contig's end, exits 1 with
  Picard's sentence. Every SNP is checked before the VCF is opened, so a failed run leaves
  no file (Picard leaves a header-only VCF and its `.idx`).
- Not a chain step: it reads a haplotype map, no BAM. Python
  `convert_haplotype_database_to_vcf("map.txt", output="map.vcf", reference_sequence="ref.fa")`
  returns nothing.

### lift-over-haplotype-map

```bash
bammetrics lift-over-haplotype-map map.haplotype_map.txt --chain hg19ToHg38.over.chain \
    --sequence-dictionary hg38.dict -o map.hg38.txt
bammetrics LiftOverHaplotypeMap I=map.haplotype_map.txt CHAIN=a.chain SD=hg38.dict O=map.hg38.txt
```

Picard 3.5.0's `LiftOverHaplotypeMap`: a haplotype map lifted onto another assembly SNP by
SNP and written as the text form.

- The input is the VCF form when its name ends `.vcf`, `.vcf.gz` or `.bcf`, else the text
  form; it is read as `convert-haplotype-database-to-vcf` reads it, with the same errors.
  The chain file is read first, with htsjdk's sentences (`Last block from end != chain from
  end for chain 1`).
- `--sequence-dictionary` is a `.dict`, a FASTA with its `.dict`, a VCF's `##contig` lines,
  SAM, BAM, CRAM or an interval list. A chain target it lacks exits 1 with `Sequence X from
  chain file is not found in sequence dictionary.`; a VCF without `##contig` lines exits 1
  (Picard fails with a `NullPointerException`). The output header is `@HD VN:1.6` and the
  dictionary's `@SQ` lines with every field.
- Each block keeps its MAF; each SNP is lifted as one base where exactly one chain maps it
  (Picard's `minMatch` 0.95) and keeps its name, alleles, MAF and panels. A minus-strand
  chain does not complement the alleles, as in Picard. Each block's anchor is its lowest
  lifted SNP. Lifted SNPs of one block on two contigs exit 1 with `Snp chromosome X does not
  agree with chromosome of existing snp(s): Y`, two SNPs on one locus with `Same snp name
  cannot be used twice`; a failed run leaves no file.
- A SNP no chain lifts (a gap, no chain, two chains) is left out, and the command exits 101
  once `-o` is written, as Picard does. Picard's `WARN Liftover failed for` lines are not
  printed. A `-o` name ending `.gz` is written block-compressed, which gzip readers read.
- Not a chain step: it reads a haplotype map, no BAM. Python
  `lift_over_haplotype_map("map.txt", output="out.txt", sequence_dictionary="t.dict",
  chain="a.chain")` returns nothing and raises nothing for exit 101.

### check-fingerprint

```bash
bammetrics check-fingerprint sample.bam --genotypes expected.vcf -H map.haplotype_map.txt -o sample
bammetrics CheckFingerprint I=sample.bam G=expected.vcf H=map.haplotype_map.txt O=sample
bammetrics chain sample.bam -o out/s + check-fingerprint -G expected.vcf -H map.txt + insert-size
```

Picard 3.5.0's `CheckFingerprint`: is the input the person the genotypes say it is?

- The input is reads when its name ends `.bam`, `.sam` or `.cram` (a CRAM with `-R`), else a
  VCF; a VCF with several samples needs `--observed-sample-alias`. Standard input (`-`) is
  read as a VCF, as Picard reads `I=/dev/stdin` (copied once to a file under `TMP_DIR`, removed at exit); a piped BAM goes through `chain - + check-fingerprint`. `--haplotype-map` is the
  text form, or the VCF form for a `.vcf` or `.vcf.gz` name.
- `-o PREFIX` writes `PREFIX.fingerprinting_summary_metrics` (one row per read group, `PU` in
  `READ_GROUP`; one row under `--ignore-read-groups` or for a VCF) and
  `PREFIX.fingerprinting_detail_metrics` (one row per haplotype block). `--summary-output` and
  `--detail-output` name the two files in place of `-o`; Picard's `OUTPUT` cannot be given with
  them.
- The expected sample is `--expected-sample-alias`, else the `SM` of the input's read groups.
  When `--genotypes` lacks it, the command exits 1 (`--exit-code-when-expected-sample-not-found`)
  and writes no file. When every row's `LOD_EXPECTED_SAMPLE` is 0, both files are written and
  the command exits 2 (`--exit-code-when-no-valid-checks`). Picard's log lines are not printed.
- The reads are taken in one coordinate pass; no index is needed or opened. A header sorted by
  name exits 1 with htsjdk's `SamLocusIterator cannot operate on a SAM file that is not
  coordinate sorted.`; a record out of order fails. A read with no `RG` at a SNP exits 1
  (`Found read with no readgroup: NAME in file: INPUT`). The dictionaries of the input,
  `--genotypes` and the map are checked as Picard checks them, the cause on the same line.
- Picard orders the read-group rows by a hash that includes the input's absolute path, so one
  BAM at two paths can print its rows in two orders; the rows are the same.
- A chain tap on a BAM stream (the order hashes the chain's source); refused on a VCF stream.
  The chain exits with the tap's code (2 or 1) when no step failed, and says
  `step N (check-fingerprint): exit S`. Python
  `check_fingerprint("s.bam", genotypes="g.vcf", haplotype_map="map.txt", output="s")`
  returns one row per file and raises nothing for the exit codes; a chain `Run.exit_code`
  holds them.

### crosscheck-fingerprints

```bash
bammetrics crosscheck-fingerprints a.bam b.bam -H map.haplotype_map.txt -o cc.txt
bammetrics CrosscheckFingerprints I=a.bam I=b.bam H=map.haplotype_map.txt CROSSCHECK_BY=LIBRARY O=cc.txt
bammetrics crosscheck-fingerprints a.bam --second-input calls.vcf -H map.txt -o cc.txt
bammetrics chain sample.bam -o out/s + crosscheck-fingerprints -H map.txt + insert-size
```

Picard 3.5.0's `CrosscheckFingerprints`: do the read groups, libraries, samples or files come
from the individuals their sample names say?

- Each input is reads when its name ends `.bam`, `.sam` or `.cram` (a CRAM with `-R`), a VCF
  when it ends `.vcf`, `.vcf.gz`, `.vcf.bgz` or `.bcf`, and otherwise a list of such paths, one
  per line. Every read group of a SAM, BAM or CRAM and every sample of a VCF is fingerprinted
  over the haplotype blocks of `--haplotype-map`; `--num-threads` files at once, with the same
  output for any count.
- `--crosscheck-by` groups the fingerprints by `READGROUP` (the `PU`, the default), `LIBRARY`
  (`SAMPLE::LIBRARY`), `SAMPLE` or `FILE`, and each group is matched against every group: one
  `CrosscheckMetric` row per pair, in Picard's order, to `-o` or standard output. A pair whose
  samples (or individuals, `--sample-individual-map`) agree is expected to match;
  `--lod-threshold` sets the line. `--matrix-output` writes the LODs as a tab-separated matrix
  (`NumberFormat` of `en_US`, at most 4 fraction digits).
- `--second-input` matches `INPUT` against a second set: by sample (`CHECK_SAME_SAMPLE`, the
  default, which groups by `SAMPLE`) or every group against every group
  (`--crosscheck-mode CHECK_ALL_OTHERS`). `--input-sample-map`, `--input-sample-file-map` and
  `--second-input-sample-map` rename samples first.
- When every LOD is 0 no file is written and the command exits 1
  (`--exit-code-when-no-valid-checks`); when some pair did not relate as expected the files are
  written and the command exits 1 (`--exit-code-when-mismatch`). Picard's log lines are not
  printed.
- Under `--validation-stringency LENIENT` or `SILENT`, reads without `RG` feed one more
  read group, `<UNKNOWN>`; `STRICT` fails on them. `--allow-duplicate-reads` counts duplicate and
  supplementary reads.
- A chain tap on a BAM stream when the stream is its one input: a further input,
  `--second-input`, the index maps, `--input-sample-file-map` and `--require-index-files` are
  refused before the first read. Refused on a VCF stream. The chain exits with the tap's code.

### crosscheck-read-group-fingerprints

```bash
bammetrics crosscheck-read-group-fingerprints a.bam b.bam -H map.haplotype_map.txt -o cc.txt
bammetrics CrosscheckReadGroupFingerprints I=a.bam H=map.txt CROSSCHECK_SAMPLES=true O=samples.txt
bammetrics chain sample.bam -o out/s + crosscheck-read-group-fingerprints -H map.txt
```

Picard 3.5.0's `CrosscheckReadGroupFingerprints`, the deprecated subclass of
`CrosscheckFingerprints`, with its options and three more.

- By default the read groups are crosschecked, as `crosscheck-fingerprints --crosscheck-by
  READGROUP` does: one `CrosscheckMetric` row per pair to `-o` or standard output.
- `--crosscheck-samples` or `--crosscheck-libraries` (which wins) groups by sample or by library
  and writes the LOD matrix as the `-o` file; no metrics file is written. Picard writes its
  metrics to `/dev/null` there; bammetrics writes none. Without `-o` nothing is written.
- `--expect-all-read-groups-to-match` expects every pair to match; it cannot be given with
  `--expect-all-groups-to-match`.
- `--crosscheck-by` other than `READGROUP`, `--matrix-output` and `--second-input` are refused
  with Picard's sentences, all of them at once.
- The exit codes are those of `crosscheck-fingerprints`. A chain tap on a BAM stream with the
  same refusals.

### cluster-crosscheck

```bash
bammetrics cluster-crosscheck cc.txt -o clusters.txt
bammetrics ClusterCrosscheckMetrics I=cc.txt LOD=5 O=clusters.txt
```

Picard 3.5.0's `ClusterCrosscheckMetrics`: which groups of a crosscheck belong together?

- Reads a `CrosscheckMetric` (or `ClusteredCrosscheckMetric`) file as htsjdk does, its
  failures with htsjdk's messages. Each pair with `LOD_SCORE` above `--lod-threshold` (default
  0) links its two groups; the clusters are the connected groups.
- Every input row whose two groups fall in one cluster is written, its LOD above the threshold
  or not, with `CLUSTER` (the id of the cluster's root group, in the order the groups were first
  seen) and `CLUSTER_SIZE`; clusters and rows in Picard's order, rows that print alike once.
- `-o` is required: Picard fails without `OUTPUT` after clustering, bammetrics before the read.
  A row with no `LOD_SCORE` and rows of another metrics class are refused with a sentence;
  another class with no row writes the empty file.
- Not a chain step: it reads no BAM.

### extract-fingerprint

```bash
bammetrics extract-fingerprint in.bam -H map.haplotype_map.txt -R ref.fa -o in.fingerprint.vcf
bammetrics extract-fingerprint mix.bam -H map.haplotype_map.txt -R ref.fa --contamination 0.2 -o fp.vcf.gz
bammetrics ExtractFingerprint I=in.bam H=map.haplotype_map.txt R=ref.fa O=fp.vcf LOCUS_MAX_READS=0
```

Picard 3.5.0's `ExtractFingerprint`: the genotype likelihoods of one sample at the haplotype
blocks of a map, as a VCF another fingerprint tool reads.

- The reads of every read group are taken at the map's SNPs as CheckFingerprint takes them
  (mapping quality 10, base quality 20, one base per read name, duplicates and secondary
  reads left out), the read groups merged by sample; one sample must remain (`Expected
  exactly 1 fingerprint in Input file, found N`).
- The reads are a mix of two people at `--contamination` (default 0): each block holds the
  likelihood of the bases under every pair of genotypes, and the VCF holds those of the
  contaminated person, or of the contaminant with `--extract-contamination` (sample
  `<SM>-contaminant`). `--sample-alias` names the sample, and the reads without a read group
  under `LENIENT` or `SILENT`.
- `--locus-max-reads` (default 50, 0 for every base): a locus with more bases keeps that many,
  drawn from `java.util.Random(42)` as Picard draws them, one stream for the run.
- One record per block (`--extract-non-representatives-too`: per SNP), `ID`, `QUAL`, `FILTER`
  and `INFO` `.`, `REF` the base of `-R` (the alleles, `AD` and `PL` reversed when it is the
  map's minor allele), `AD:DP:PL` with no `GT`; `PL` is not capped at 255. The header holds
  the `.dict` contigs, `##fileDate` (`Date.toString` in UTC), `##reference` (the absolute path
  of `-R`) and `##source` (the input as given and the contamination of the model).
- `-R` is required and needs its `.fai` and `.dict`. `-o` gets an `.idx` beside a `.vcf` and a
  `.tbi` beside a `.vcf.gz` or `.vcf.bgz`, whatever `CREATE_INDEX` says; no `.md5`. A `.bcf`
  and an `-o` that is no regular file path are refused.
- Picard logs and exits 0, leaving a header-only VCF, an empty file or none, when a written SNP
  matches neither reference allele, a SNP name is written twice, the reference has no `.fai`
  or no `.dict`, or `-o` has no VCF extension. bammetrics finds each before the first read and
  exits 1 with Picard's message and `: Picard 3.5.0 logs this and exits 0`, leaving no file.
  A negative `--locus-max-reads` exits 1 before the read (Picard fails at the first locus).
- A chain tap on a BAM stream (`+ extract-fingerprint -H MAP`, file `PREFIX.fingerprint.vcf`
  and its `.idx`); it needs the chain's `-R`; `--format` takes `picard` only.

### identify-contaminant

```bash
bammetrics identify-contaminant mix.bam -H map.haplotype_map.txt -R ref.fa --contamination 0.2 -o mix.contaminant.vcf
bammetrics IdentifyContaminant I=mix.bam H=map.haplotype_map.txt R=ref.fa C=0.2 O=c.vcf
```

Picard 3.5.0's `IdentifyContaminant`: ExtractFingerprint for the contaminant.

- The same reading, model and VCF as `extract-fingerprint`, with the contaminant's genotype
  likelihoods by default (sample `<SM>-contaminant`, `##source` the contamination as given)
  and the contaminated person's with `--extract-contaminated`.
- `--locus-max-reads` defaults to 200. There is no `--extract-non-representatives-too`.
- A CRAM input is refused before the read: Picard never gives its reader the reference and
  fails at the first block. As a chain tap it reads the records the chain decoded, a CRAM
  source included.

### calculate-fingerprint

```bash
bammetrics calculate-fingerprint sample.bam -H map.haplotype_map.txt -o sample.fingerprint_metrics
bammetrics CalculateFingerprintMetrics I=a.bam I=calls.vcf H=map.haplotype_map.txt CALCULATE_BY=SAMPLE O=m.txt
bammetrics chain sample.bam -o out/s + calculate-fingerprint -H map.txt + insert-size
```

Picard 3.5.0's `CalculateFingerprintMetrics`: does each fingerprint look like one diploid
person under the map's allele frequencies?

- Each input is reads when its name ends `.bam`, `.sam` or `.cram`, else a VCF; no list file
  is unrolled. Every read group of a SAM or BAM and every sample of a VCF is fingerprinted over
  the haplotype blocks of `--haplotype-map`, then merged by `--calculate-by`: `READGROUP` (the
  default), `LIBRARY`, `SAMPLE` or `FILE`. One `FingerprintMetrics` row per group, in Picard's
  order.
- Each row: the posterior genotype counts against the map's expected counts as three
  chi-squared p-values (all three genotypes, homozygotes against heterozygotes, the two
  homozygotes) with their `log10` and cross entropies; the LOD of the fingerprint against
  itself; and `DISCRIMINATORY_POWER`, that LOD less the mean LOD against 100 permutations of
  its genotype likelihoods drawn from a `MersenneTwister` seeded 42 for each row. `NUM_HOM_ANY`
  prints the het count, as Picard 3.5.0 does.
- `--number-of-sampling` and `--genotype-lod-threshold` are parsed and change nothing: Picard
  uses 100 and 3.0 whatever is given. A value that is no number is refused with Picard's
  sentence.
- Refused with a sentence and no file: a CRAM input (Picard never gives its reader the
  reference), a fingerprint with an expected count of 0 in a chi-squared test (a VCF sample
  with no record over the map, a map whose blocks all have MAF 0), and a group that merges read
  evidence with a VCF sample's genotypes (Picard's `Can only merge` sentence). Under
  `--validation-stringency LENIENT` or `SILENT` a read group without `SM` gets a row with an
  empty sample.
- A chain tap on a BAM stream when the stream is its one input: a further input is refused
  before the first read; `SOURCE` names the chain source as typed. Refused on a VCF stream.

### validate-sam-file

```bash
bammetrics validate-sam-file sample.bam
bammetrics validate-sam-file sample.bam --mode SUMMARY -o report.txt
bammetrics validate-sam-file sample.cram -R ref.fa
bammetrics ValidateSamFile I=sample.bam MODE=VERBOSE MAX_OUTPUT=20
```

Picard 3.5.0's `ValidateSamFile` over htsjdk 5.0.0: the report and the exit code, byte for
byte. `MODE=VERBOSE` (default) writes one line per error, warnings included, and stops after
`MAX_OUTPUT` (default 100) with `Maximum output of [N] errors reached.`; `MODE=SUMMARY`
writes the count of each type; a file with nothing to report prints `No errors found`.
Exit 0 clean, 1 warnings only, 2 errors and warnings, 3 errors only, 255 when Picard throws
(its message on standard error; no `-o` file is written).

- The input is a BAM, a CRAM 3.0 or 3.1 (`-R` is the reference it is decoded against) or SAM
  text (plain, gzip or bgzip). A BAM with an index beside it (`x.bai`, `x.csi`,
  `x.bam.bai`, `x.bam.csi`) has its index checked after the records
  (`INVALID_INDEX_FILE_POINTER`); `--validate-index false` needs
  `--index-validation-stringency NONE` and the other way round, else Picard's
  sentence and exit 1 on the Picard face, exit 2 on the verb. CRAM and SAM text never check an index.
- `--ignore TYPE` (repeated) drops a type uncounted; `--ignore-warnings` drops every warning.
- `--format` takes `picard` only: the report is Picard's text. Python
  `validate_sam_file("sample.bam", mode="SUMMARY")` returns one row per type counted (`type`,
  `severity`, `count`) with Picard's exit code as `.exit_code`, whatever the mode, and raises
  `BammetricsError` where Picard throws; `output="report.txt"` writes the report.
- Not a chain step: it checks a whole file. Write the stream, then validate it:
  `bammetrics chain BAM + ... + write out.bam; bammetrics validate-sam-file out.bam`.

### sam-error

```bash
bammetrics sam-error sample.bam -R ref.fa -o out/sample
bammetrics sam-error sample.bam -R ref.fa --error-metrics null --error-metrics ERROR:GC_CONTENT
bammetrics sam-error sample.bam -R ref.fa --vcf known.vcf.gz --file-extension .txt
bammetrics CollectSamErrorMetrics I=sample.bam R=ref.fa O=out/sample ERROR_METRICS=INDEL_ERROR:INDEL_LENGTH
```

Picard 3.5.0's `CollectSamErrorMetrics`: the base error rates of a coordinate-sorted file
against the reference, one file per `ERROR_METRICS` directive, each equal to Picard's after
the `StringHeader` lines.

- A directive is an error type (`ERROR`, `OVERLAPPING_ERROR`, `INDEL_ERROR`), then `:` and
  stratifiers, any number (`ERROR:READ_ORDINALITY:CYCLE`). Every one of Picard's 32
  stratifiers is taken, upper case, as Picard names them. Each directive writes
  `PREFIX.<error>_by_<stratifiers>` (`PREFIX.error_by_read_ordinality_and_cycle`) plus
  `--file-extension` as given: `.txt` gives `PREFIX.error_by_all.txt`, `txt` gives
  `PREFIX.error_by_alltxt`. Two directives that name one file are an error.
- Without `--error-metrics` the 26 defaults run (`PREFIX.error_by_all` to
  `PREFIX.indel_error_by_all`); a directive adds to them, `null` first clears them.
- Rows come in the Java order of their key: numbers by value, text by UTF-16 unit, Picard's
  enums by ordinal. An `error_by_*` file drops a row with no counted base.
- `-R` needs its `.fai` and `.dict` beside it. The input must say `SO:coordinate`.
  `ERROR:READ_GROUP` (a default) fails on a record without an `@RG` the header holds, with
  Picard's `NullPointerException` text; `PAIR_PROPERNESS` fails on an unpaired read Picard does not call chimeric. A run
  that fails writes no file.
- `--vcf` (indexed) skips the loci its variants cover; `--intervals` (repeated) keeps the
  loci inside every list; `--max-loci` stops after that many; `--probability` keeps a locus
  with Picard's `Random(42)` draws.
- Python `collect_sam_error_metrics("sample.bam", output="out/sample",
  reference_sequence="ref.fa")` returns one row per file: its path and its rows.
- A materialized chain step: `bammetrics chain sample.bam -R ref.fa + sam-error`, the files
  under the chain's prefix.

### bait-designer

```bash
bammetrics bait-designer targets.interval_list -R ref.fa --design-name panel -o out/panel
bammetrics bait-designer targets.interval_list -R ref.fa --design-name panel --pool-size 0
bammetrics BaitDesigner T=targets.interval_list R=ref.fa DESIGN_NAME=panel O=out/panel DESIGN_STRATEGY=Simple
```

Picard 3.5.0's `BaitDesigner`: baits for hybrid selection over the targets of an interval
list, every file equal to Picard's byte for byte.

- The targets are padded by `--padding`, kept in file order (no sort, duplicates designed
  twice) and, with `--merge-nearby-targets` (default true), joined to the target before
  them on the same contig when one design over both needs no more baits; the joined target
  keeps the first one's name and strand.
- `--design-strategy` `FixedOffset` (default: at least `--minimum-baits-per-target` baits
  `--bait-offset` apart, a bait with too many masked bases moved up to 3/4 of the offset),
  `CenteredConstrained` (baits spread inside the target; one past either contig end fails
  with Picard's `ArrayIndexOutOfBoundsException` text) or `Simple` (from the target start
  while a bait fits). A bait with more than `--repeat-tolerance` bases that are not upper
  case `ACGT` is dropped.
- `-R` is read start to end and needs no `.fai`; targets on an earlier contig than the one
  before fail as Picard does. A `.dict` beside it must equal the list's dictionary.
- Files: `NAME.targets.interval_list` (the list as read), `NAME.baits.interval_list`,
  `NAME.design_parameters.txt` (Picard's 25 `NAME=value` lines), `NAME.design.fasta`
  (`--left-primer`, the bases, `--right-primer`; `null` drops a primer), and per
  `--pool-size` baits (default 55000, 0 for none) `NAME.poolN.design.fasta` and, with
  `--output-agilent-files`, `NAME.poolN.design.txt`; `--fill-pools` repeats every bait,
  alternate copies reverse complemented, to fill the first pool. Bait numbers are grouped
  as en_US groups them (`#1,000`).
- Without `-o` the directory is `NAME` in the current directory, and the parameters file
  says so. Every file is renamed into place after the last; a run that fails leaves no
  file and removes the directory it made (Picard leaves it).
- Python `bait_designer("targets.interval_list", "panel", "ref.fa",
  output_directory="out/panel")` returns one row: `TARGET_TERRITORY`, `TARGET_COUNT`,
  `BAIT_TERRITORY`, `BAIT_COUNT`, `BAIT_TARGET_TERRITORY_INTERSECTION`, `ZERO_BAIT_TARGETS`,
  `DESIGN_EFFICIENCY`.
- Not a chain step: it reads no BAM.


### illumina-lane

```bash
bammetrics illumina-lane run_folder -o out --output-prefix run
bammetrics illumina-lane run_folder -o out --output-prefix run --read-structure 76T8B76T --file-extension .txt
bammetrics CollectIlluminaLaneMetrics RUN_DIRECTORY=run_folder OUTPUT_DIRECTORY=out O=run
```

Picard 3.5.0's `CollectIlluminaLaneMetrics`: the cluster density and the phasing of each
lane of an Illumina run, from the InterOp files, every cell equal to Picard's.

- The tile metrics are `InterOp/TileMetricsOut.bin`, then `InterOp/C<c>.1/TileMetricsOut.bin`
  from the last cycle down, those that exist; every file must have the first one's version
  (2 or 3). The last record of a lane, tile and metric code wins.
- Version 2: each tile's density (code 100), cluster count (code 102), and per template read
  the phasing and prephasing codes `200 + 2i` and `201 + 2i` (`i` the descriptor's index,
  barcode and skip descriptors counted). A tile without either code fails under `STRICT`
  (the default); `LENIENT` and `SILENT` take 0 for both. Picard reads two template reads,
  `FIRST` and `SECOND`; a third fails.
- Version 3: each tile's cluster record (type `t`), the header's density, and per template
  read the slope of a float line fit through the `EmpiricalPhasingMetricsOut.bin` values of
  its cycles; a tile missing from one of those files fails, as in Picard.
- `PREFIX.illumina_lane_metrics`: one row per lane above 0, `CLUSTER_DENSITY` (the clusters
  over the summed tile areas) and `LANE`. `PREFIX.illumina_phasing_metrics`: per lane the
  median `PHASING_APPLIED` and `PREPHASING_APPLIED` of each template read, times 100 for a
  version 2 file. Lanes in the order of Picard's `HashMap`; a run with no template read
  writes the phasing file with no row.
- `--file-extension txt` names `PREFIX.illumina_lane_metricstxt`: Picard adds no dot.
- No log lines. Both files are made before either is written, so a failure leaves neither.
- Python `collect_illumina_lane_metrics("run_folder", "out", "run")` returns one row per file:
  its path and its rows.
- Not a chain step: it reads no BAM.

### check-illumina-directory

```bash
bammetrics check-illumina-directory run/Data/Intensities/BaseCalls --read-structure 25T8B25T --lanes 1
bammetrics check-illumina-directory run/Data/Intensities/BaseCalls --read-structure 25T8B25T --lanes 1 --lanes 2 --tile-numbers 1101
bammetrics CheckIlluminaDirectory B=run/Data/Intensities/BaseCalls RS=25T8B25T L=1
```

Picard 3.5.0's `CheckIlluminaDirectory`: that the files a basecalls conversion would read are
present and non-empty, with Picard's log lines and exit code.

- A lane with CBCL files is checked by their headers: for each tile with a `.filter` file,
  `Processing tile N`, a `WARNING` pair naming the tiles of a cycle with no data, and the
  data bytes of each cycle's files against the block sizes the headers give; a difference
  fails the run (`File [...] is not the expected size of N instead it is M`, exit 1).
  `--tile-numbers` does not apply to such a lane, and its row says 0 errors.
- Any other lane: the expected tiles of `InterOp/TileMetricsOut.bin` beside `Data` (cut to
  `--tile-numbers`), the formats chosen for `--data-types` (default `Position`, `BaseCalls`,
  `QualityScores`, `PF`), and one `INFO` line per missing or odd file. The lane ends with
  `Lane N SUCCEEDED ` or `Lane N FAILED  Total Errors: K`.
- A failed check writes the error count, no line end, to `./errors.count` in the working
  directory (on every face), logs `FAILED! There were K in the following lanes: ...` and
  exits 1.
- The Picard face prints `LEVEL<TAB>Class<TAB>message` on standard error without Picard's
  timestamp; the verb prints `bammetrics check-illumina-directory: message` (`-q` drops
  them). `--verbosity` filters them.
- `--fake-files true` and `--link-locs true` write into the run folder in Picard and are
  refused (exit 2).
- Python `check_illumina_directory("run/Data/Intensities/BaseCalls", "25T8B25T", [1])`
  returns one row per lane checked: `LANE`, `ERRORS`.
- Not a chain step: it reads no BAM.

### hi-seq-x-pf-fail

```bash
bammetrics hi-seq-x-pf-fail run/Data/Intensities/BaseCalls -o out/run --lane 1
bammetrics hi-seq-x-pf-fail run/Data/Intensities/BaseCalls -o out/run --lane 1 --prob-explicit-reads 1
bammetrics CollectHiSeqXPfFailMetrics B=run/Data/Intensities/BaseCalls O=out/run L=1 P=1
```

Picard 3.5.0's `CollectHiSeqXPfFailMetrics`: why the clusters of one lane failed the filter.

- The clusters are read as Picard reads them for the read structure `24T`, whatever
  `--n-cycles` says (Picard builds the read structure before it parses its options, so
  `N_CYCLES` is only checked to be 0 or more): BCL or gzip BCL with the `.filter` file and
  the positions (`.locs`, a run-level `s.locs`, `.clocs` or `_pos.txt`), or CBCL. A CBCL
  folder holds only clusters that passed the filter, so its `PF_FAIL_*` columns are 0.
- Read 0 of each PF-failing cluster: `NUM_Q_GT_TWO` counts the qualities above 2 after the
  BCL quality floor and EAMSS (BCL only). At most 1 N and at most 8 such qualities is
  `EMPTY`, at least 12 `POLYCLONAL`, else `UNKNOWN`. `NUM_N` counts `.` calls and the
  decoders write `N`, so `MISALIGNED` is never counted, as in Picard.
- `PREFIX.pffail_summary_metrics`: the `All` row, then one row per tile in Picard's tile
  order; each `PCT_` column is the count over `READS`.
- `--prob-explicit-reads P` above 0 writes `PREFIX.pffail_detailed_metrics`: one row per
  PF-failing cluster kept by a draw below P, its tile, qseq `X` and `Y`, `NUM_N`,
  `NUM_Q_GT_TWO` and `CLASSIFICATION`. Each tile draws from a `java.util.Random` seeded with
  the tile number (Picard's is unseeded): P 0 and 1 give Picard's files, a value between
  gives the same rows on every run, a subset of the rows of 1.
- `--num-processors` sets the tiles read at once; the files do not depend on it.
- A failure while the tiles' files are opened (a missing or short BCL cycle, no `s.locs`
  for CBCL) exits 1. A tile that fails while it is read prints Picard's ERROR lines,
  `Error processing tile N` with the cause and `Abandoning metrics calculation ...`, writes
  no file and exits 4. Multi-tile (NextSeq) folders are refused.
- No other log lines.
- Python `collect_hi_seq_x_pf_fail_metrics("run/Data/Intensities/BaseCalls", 1, output="out/run")`
  returns one row per file: its path and its rows; a tile that fails raises.
- Not a chain step: it reads no BAM.

### extract-illumina-barcodes

```bash
bammetrics extract-illumina-barcodes run/Data/Intensities/BaseCalls -o out/m --lane 1 --read-structure 25T8B25T --barcode-file barcodes.txt --output-dir out
bammetrics extract-illumina-barcodes run/Data/Intensities/BaseCalls -o out/m --lane 1 --read-structure 25T8B25T --barcode CAACTCTC --barcode ACAGGTAT --output-dir out
bammetrics ExtractIlluminaBarcodes B=run/Data/Intensities/BaseCalls L=1 RS=25T8B25T BARCODE_FILE=barcodes.txt OUTPUT_DIR=out M=out/m
```

Picard 3.5.0's `ExtractIlluminaBarcodes`: which barcode each cluster's barcode reads match.

- Every T, B and M cycle of `--read-structure` is read (BCL or gzip BCL with the `.filter`
  files, or CBCL with `s.locs`), as Picard reads them; the B reads are matched. No existing
  `_barcode.txt` file is opened.
- `--barcode-file` is Picard's tab-separated list with a header (`barcode_sequence_1` or
  `barcode`, `barcode_sequence_2`, `barcode_name`, `library_name`); `--barcode` gives the B
  reads' bases one after another. Exactly one of the two.
- The matcher is Picard's: HAMMING, LENIENT_HAMMING or FREE (`--distance-mode`), the barcodes
  compared in the order of Picard's `HashSet`, its early exits, so the printed distances are
  Picard's.
- One `s_<lane>_<tile>_barcode.txt` per tile in `--output-dir` (default the BaseCalls
  directory; `.txt.gz` with `--compress-outputs`): per cluster the B bases, `Y` or `N`, the
  barcode (lower case for a near miss), the mismatches and the mismatches to the second best.
- `-o` (`METRICS_FILE`, required) holds one `BarcodeMetric` row per barcode in the order given,
  then the no-match row (`N` per B base). A lane given before another is counted once more for
  each later lane, as in Picard; its tile files are written once.
- Exit 1 for a BCL quality of 0 or 1 (Picard's threshold is always 2), a `--barcode` longer
  than its B cycles or a `-` inside a barcode cell (Picard fails on both after writing the
  files); exit 4 when a tile fails while it is read, with Picard's ERROR lines. On 1 and 4 no
  file is written: the tile files are renamed into place as one set after every tile and the
  quality check pass. Picard's validation errors exit 2.
- `--num-processors` sets the tiles read at once; the files do not depend on it. No other log
  lines.
- Python `extract_illumina_barcodes("run/Data/Intensities/BaseCalls", [1], "25T8B25T",
  barcode_file="barcodes.txt", output="out/m", output_dir="out")` returns the rows.
- Not a chain step: it reads no BAM.

### illumina-basecalling

```bash
bammetrics illumina-basecalling run/Data/Intensities/BaseCalls -o out/m --lane 1 --read-structure 25T8B25T --input run/Data/Intensities/BaseCalls/barcodeData.1
bammetrics illumina-basecalling run/Data/Intensities/BaseCalls -o out/m --lane 1 --read-structure 125T125T
bammetrics CollectIlluminaBasecallingMetrics B=run/Data/Intensities/BaseCalls L=1 RS=25T8B25T INPUT=barcodes.txt O=out/m
```

Picard 3.5.0's `CollectIlluminaBasecallingMetrics`: clusters, PF clusters, reads and bases per
barcode and for the lane.

- A BCL lane reads no BCL file: the `.filter` files, the positions and, with `--input`, the
  `s_<lane>_<tile>_barcode.txt[.gz]` files of `--barcodes-dir` (default the BaseCalls
  directory). A CBCL lane decodes every cycle of `--read-structure` and counts only clusters
  that passed the filter; its barcode files are read with or without `--input`, as in Picard.
- `--input` (`INPUT`, `I`) is the barcode list (`barcodeData.<lane>`): tab-separated with a
  header, `barcode_name` and `barcode_sequence_1` (`barcode_sequence_2` ... per B read). Each
  row is a barcode, its cells joined; an empty cell reads as the text `null`. The run folder is
  the positional argument.
- One `IlluminaBasecallingMetrics` row per barcode in Java's `TreeMap` order (upper case before
  lower case): the list's barcodes, barcodes found only in the tile files (no name), and `N`
  repeated to the length of the first `barcode_sequence_1` for unmatched clusters; then the
  lane row. Without `--input` every cluster counts in one row with an empty barcode and there
  is no lane row.
- Reads and bases count the T reads of `--read-structure` only. The per-tile means and SDs of
  clusters are rounded half up; the PF percentages per tile are rounded half even to 2
  decimals, as `DecimalFormat("#.##")`.
- The Picard face without `O=` writes `BASECALLS_DIR/LANE<lane>_basecalling_metrics`, as
  Picard does; the verb requires `-o` (ruling R26), and `-o -` prints the file on standard
  output.
- Barcode text outside ASCII, more than 100,000 barcodes and a barcode over 4,096 bytes are
  refused. Exit 0 or 1.
- Python `collect_illumina_basecalling_metrics("run/Data/Intensities/BaseCalls", 1,
  "25T8B25T", input="barcodeData.1", output="out/m")` returns the rows.
- Not a chain step: it reads no BAM.

### illumina-basecalls-to-fastq

```bash
bammetrics illumina-basecalls-to-fastq run/Data/Intensities/BaseCalls -o out/s --lane 1 --read-structure 25T8B25T --run-barcode run15 --machine-name M1 --flowcell-barcode FC1
bammetrics IlluminaBasecallsToFastq B=run/Data/Intensities/BaseCalls L=1 RS=25T8B25T MULTIPLEX_PARAMS=mp.txt RUN_BARCODE=run15 READ_NAME_FORMAT=ILLUMINA MATCH_BARCODES_INLINE=true
```

Picard 3.5.0's `IlluminaBasecallsToFastq`: converts one or more lanes of an Illumina BaseCalls
directory (BCL or CBCL) into FASTQ files per template, sample barcode and molecular index read.

- Every file is planned before reading and staged through bounded-open-file writers, then committed
  together; a failed run leaves no files.
- Not a chain step: it reads no BAM.

### illumina-basecalls-to-sam

```bash
bammetrics illumina-basecalls-to-sam run/Data/Intensities/BaseCalls -o out.bam --lane 1 --read-structure 25T8S25T --run-barcode run15 --sample-alias S1 --sequencing-center BI
bammetrics IlluminaBasecallsToSam B=run/Data/Intensities/BaseCalls L=1 RS=25T8B25T LIBRARY_PARAMS=lp.txt RUN_BARCODE=run15 SEQUENCING_CENTER=BI MATCH_BARCODES_INLINE=true
```

Picard 3.5.0's `IlluminaBasecallsToSam`: converts one or more lanes of an Illumina BaseCalls
directory (BCL or CBCL) into unaligned SAM, BAM or CRAM files with `@RG` headers, `XN`/`BC`/`QT`/
`RX`/`QX` tags and `XT` adapter marks.

- BAM and SAM outputs stream through bounded-open-file writers and commit atomically.
- Not a chain step: it reads no BAM.

### bpm-to-normalization-manifest-csv

```bash
bammetrics bpm-to-normalization-manifest-csv chip.bpm --cluster-file chip.egt -o chip.bpm.csv
bammetrics BpmToNormalizationManifestCsv I=chip.bpm CF=chip.egt O=chip.bpm.csv
```

Picard 3.5.0's `BpmToNormalizationManifestCsv` (best effort, tier D): converts an Illumina `.bpm`
manifest and `.egt` cluster file into a `.bpm.csv` normalization manifest with 4-decimal GenTrain
scores and computed normalization IDs. Not a chain step.

### compare-gtc-files

```bash
bammetrics compare-gtc-files a.gtc b.gtc --bpm-file chip.bpm
bammetrics CompareGtcFiles I=a.gtc I=b.gtc BPM_FILE=chip.bpm
```

Picard 3.5.0's `CompareGtcFiles` (best effort, tier D): compares two `.gtc` files on the same
`.bpm` chip manifest, ignoring dates and sample metadata and comparing float arrays truncated to
3 decimal places. Exits 0 when identical and 1 when differences are found. Not a chain step.

### create-extended-illumina-manifest

```bash
bammetrics create-extended-illumina-manifest chip.csv -o chip.extended.csv --report-file chip.report.txt --cluster-file chip.egt -R b37.fa
bammetrics CreateExtendedIlluminaManifest I=chip.csv O=chip.extended.csv RF=chip.report.txt CF=chip.egt R=b37.fa
```

Picard 3.5.0's `CreateExtendedIlluminaManifest` (best effort, tier D): produces a Build 37
extended manifest (`.extended.csv`), summary report (`--report-file`), and optional bad-assays
CSV (`--bad-assays-file`), with duplicate flagging from `--cluster-file`, rsID annotation from
`--dbsnp-file`, and optional liftover via `--supported-build`/`--supported-reference-file`/
`--supported-chain-file`. Not a chain step.

### gtc-to-vcf

```bash
bammetrics gtc-to-vcf sample.gtc -o sample.vcf.gz --extended-illumina-manifest chip.extended.csv --cluster-file chip.egt --bpm-file chip.bpm -R b37.fa --sample-alias NA12878
bammetrics GtcToVcf I=sample.gtc O=sample.vcf MANIFEST=chip.extended.csv CF=chip.egt BPM_FILE=chip.bpm R=b37.fa SAMPLE_ALIAS=NA12878
```

Picard 3.5.0's `GtcToVcf` (best effort, tier D): converts an Illumina `.gtc` file into a sorted,
indexed VCF/VCF.GZ/BCF against a GRCh37 reference (`AS:GRCh37` in `.dict`). Not a chain step.

### vcf-to-adpc

```bash
bammetrics vcf-to-adpc sample.vcf -o sample.adpc.bin --samples-file sample.samples.txt --num-markers-file sample.num_markers.txt
bammetrics VcfToAdpc VCF=sample.vcf O=sample.adpc.bin SF=sample.samples.txt NMF=sample.num_markers.txt
```

Picard 3.5.0's `VcfToAdpc`: converts one or more genotyping-array VCFs into an Illumina `.adpc.bin`
intensity file (16-byte header plus 18 bytes per sample-locus), sample-names file, and marker-count
file atomically. Not a chain step.

### fastq

```bash
bammetrics fastq R1.fastq.gz R2.fastq.gz -o sample.fastq_metrics --overrepresented-output sample.overrep.txt --tile-quality-output sample.tiles.txt
bammetrics CollectFastqMetrics FASTQ=R1.fastq.gz FASTQ2=R2.fastq.gz O=sample.fastq_metrics
```

Not a Picard tool (wave W41): single-pass FASTQ QC without alignment (`bammetrics.qc.FastqMetrics`).
Computes yield, Q20/Q30, GC/N content, per-cycle mean quality and base composition, FastQC cumulative
adapter content by cycle, bounded overrepresented sequence prefixes (capped at 100,000 unique
prefixes per read end), FastQC-style duplication estimate, and per-tile Illumina quality drops.
Pair with `bammetrics check --preset fastq` for automated pass/warn/fail grading. Not a chain step.

### variant-qc

```bash
bammetrics variant-qc calls.vcf.gz -o sample.variant_qc
bammetrics CollectVariantQcMetrics I=calls.vcf.gz O=sample.variant_qc
```

Not a Picard tool (wave W42): single-pass VCF/BCF quality control (`bammetrics.qc.VariantQcMetrics`)
matching `bcftools stats` (`SN`, `TSTV`, `IDD`, `PSC`) counts exactly across site-level (`ALL_SITES`)
and per-sample rows plus signed indel-length histogram. Not a chain step.

### stratified-concordance

```bash
bammetrics stratified-concordance truth.vcf.gz calls.vcf.gz -R ref.fa -L confident.bed -o sample.conc
bammetrics CollectStratifiedConcordanceMetrics TV=truth.vcf.gz CV=calls.vcf.gz R=ref.fa L=confident.bed O=sample.conc
```

Not a Picard tool (waves W42 & W47): truth-vs-call VCF benchmarking (`bammetrics.qc.StratifiedConcordanceMetrics`)
stratified by variant type (`SNP`, `INDEL`, `ALL`) and indel size bin (`INS_1_5`, `INS_6_15`,
`INS_16_50`, `INS_51_PLUS`, `DEL_1_5`, `DEL_6_15`, `DEL_16_50`, `DEL_51_PLUS`) after Tan et al. (2015)
parsimonious left-alignment and trimming against `-R`. Pass `--match-mode HAPLOTYPE` (with `-R`) for
diploid haplotype variant-path matching across complex/split/merged representations. Not a chain step.

### identity

```bash
bammetrics identity sample.bam --sketch-output sample.sketch -o sample.identity_metrics
bammetrics CollectIdentityMetrics I=sample.bam SKETCH_OUTPUT=sample.sketch O=sample.identity_metrics
```

Not a Picard tool (wave W43): single-pass sample SNP identity (`bammetrics.qc.IdentityMetrics`) over
embedded GRCh37/GRCh38 common biallelic autosomal SNP site sets (or `--sites TSV`). Writes a
portable `bammetrics.sketch/1` `SiteCounts` sketch for downstream relatedness checks and optionally
compares against `--compare-sketch` (IBS0/IBS2/concordance/identity LOD). Runs as a chain tap.

### contamination

```bash
bammetrics contamination sample.bam -o sample.contamination_metrics
bammetrics CollectContaminationMetrics I=sample.bam O=sample.contamination_metrics
```

Not a Picard tool (wave W43): single-pass VerifyBamID-model maximum-likelihood DNA contamination
estimator (`bammetrics.qc.ContaminationMetrics`, `FREEMIX` in `[0, 0.5]` + Fisher SE) over common
biallelic autosomal SNPs. Emits `STATUS=INCOMPLETE` when fewer than `--min-sites` (default 5,000)
sites meet `--min-depth`. Runs as a chain tap.

### relatedness

```bash
bammetrics relatedness sample_a.sketch sample_b.sketch -o cohort.relatedness_metrics
bammetrics CollectRelatednessMetrics I=sample_a.sketch I=sample_b.sketch O=cohort.relatedness_metrics
```

Not a Picard tool (wave W44): pairwise KING-robust relatedness (`bammetrics.qc.RelatednessMetrics`),
IBS0/IBS1/IBS2, concordance, identity LOD, and relationship classification (`SELF_OR_MZ`,
`PARENT_OFFSPRING`, `FULL_SIB`, `SECOND_DEGREE`, `UNRELATED`, `INSUFFICIENT_SITES`) over explicitly
passed `bammetrics.sketch/1` files only. Refuses directories and stores no state. Not a chain step.

### fragment

```bash
bammetrics fragment sample.bam --end-motif-output sample.end_motifs.txt -o sample.fragment_metrics
bammetrics CollectFragmentMetrics I=sample.bam END_MOTIF_OUTPUT=sample.end_motifs.txt O=sample.fragment_metrics
```

Not a Picard tool (wave W44): single-pass cfDNA fragmentomics (`bammetrics.qc.FragmentMetrics`)
combining the `FR` insert-size histogram reused directly from `CollectInsertSizeMetrics`, short
(90–150 bp), mononucleosome (151–220 bp), and dinucleosome (300–400 bp) counts/fractions/ratios,
and 5' 4-mer end-motif normalized Shannon entropy (`END_MOTIF_ENTROPY` / MDS) plus optional 256-row
`FragmentEndMotifMetrics` sidecar table. Runs as a chain tap.

### report

```bash
bammetrics report DIR... [--preset NAME|FILE] [-o OUT] [--all-plots] [--date ISO]
                  [--cohort] [--pdf | --pdf-only] [--pdf-font FONT] [--page-size a4|letter]
```

With `--cohort` (wave W45), `report` writes a single stateless cohort report (`OUT/cohort.html`,
and `OUT/cohort.pdf` with `--pdf` or `--pdf-only`) built solely from the directories passed in —
no stored state or history. The HTML includes inline SVG strip plots per key metric, MAD outlier
detection (> 3 robust SD), a worst-first sample-by-rule heat table, and inline detail fragments
for non-passing samples only (< 1.5 MB for 100 samples). The PDF puts the sorted index on page 1,
distribution plots and MAD outliers on page 2, dedicated sections per non-passing sample, and PDF
outline bookmarks per sample.

`report` works on any directory of Picard output and never reads a BAM. A metrics file is
any file whose text holds a `## METRICS CLASS` block (or a `## HISTOGRAM` section under a
Picard header), whatever its name, at any depth under `DIR`. Files that look like metrics
and do not parse are listed on stderr and left out. Samples: the files in one directory are
grouped by the file name up to the first dot, so `NA12878.insert_size_metrics` and
`NA12878.hs_metrics` form the sample `NA12878` (the prefix `CollectMultipleMetrics`
writes). When no metrics class repeats across the groups of a directory, the directory
holds one sample, named by the prefix when two or more files share it, else by the
directory: `runs/NA12878/insert_size.txt` and `runs/NA12878/hs.txt` form the sample
`NA12878`. Two samples with one name is an error.

`report` evaluates the preset (`generic` without `--preset`; a shipped name or a TOML
file, a regular file of at most 1 MiB opened without blocking) and writes `OUT/SAMPLE.verdict.json`, `OUT/SAMPLE.report.html` and `OUT/index.html`,
`OUT` being `DIR` when one directory is given. Each file is written whole and renamed into
place. An `-o` through a missing directory with a `..` behind it (`-o missing/../DIR`)
exits 2 before any file is written. The summary on stdout is one screen: a header line, one line per sample with its
band and counts, the fail and warn reasons (three per sample, then `+N more`), and the
files written. The index lists the samples worst first (fail, incomplete, warn, pass, then
by fail count, then name) with one cell per rule. `--all-plots` draws every plot family the
files have data for; `--date` fixes the date printed on the pages, so the same inputs give
the same bytes. `report` exits 0 on any verdict: a Nextflow task is not killed by a bad
sample.

`--pdf` adds `OUT/SAMPLE.report.pdf`, the page's content as a tagged PDF/UA-1 file with an
appendix of every metrics table. `--pdf-only` writes `OUT/SAMPLE.verdict.json` and
`OUT/SAMPLE.report.pdf` per sample and no page or index. `--page-size` is `a4` (default) or
`letter`; `--pdf-font FONT` sets the text from one TTF or OTF file for sample names outside
Latin. Both need a binary built with the cargo feature `pdf`; a binary without it exits 2
and names `cargo build --release -p bammetrics-cli --features pdf`
([docs/pdf.md](pdf.md)).

The page and the index are self-contained HTML with no script and no network request: a
`<meta>` CSP of `default-src 'none'; style-src 'unsafe-inline'`, the CSS inlined, plots as
inline SVG with a text alternative. They follow the light or dark system theme, print on a
light palette, and pass axe-core 4.10.2 with no violation at 320, 360 and 1280 px in light,
dark and print (`make a11y`, recorded in [docs/benchmarks.md](benchmarks.md)). Every text color pair meets WCAG AA (4.5:1) in light, dark and print, checked
by a unit test over the tokens of `report.css`. Size and render time are budgets of docs/05
section 4.8, measured by `make budgets` ([docs/benchmarks.md](benchmarks.md)).

### check

```bash
bammetrics check DIR|VERDICT.json... [--preset NAME|FILE] [--fail-on warn|fail]
                 [--format FORMAT[,FORMAT]] [-o FILE]
```

`check` is the gate. A directory is discovered and evaluated as `report` does; a
`verdict.json` file is read back as is. `--format text` prints a band line per sample and
every check under it; `json` prints a JSON array of verdicts, each as `verdict.json`;
`jsonl` prints one object per line, a `check` event per check and a `verdict` event per
sample. `junit` prints JUnit XML, a testsuite per sample and a testcase per rule: a fail is
a `<failure>`, a rule not measured a `<skipped>`, a warn a `<failure>` only under `--fail-on
warn`. `markdown` (`md`) prints the checks as GFM tables, at most 65,536 characters.
`multiqc` prints MultiQC custom content, a table with a row per sample; save it under a name
that ends in `_mqc.json`.

Without `-o` the output goes to standard output and no file is written. `-o FILE` writes
the first format to `FILE`. `--format` takes a list (`text,junit`): each further format is
written beside `-o` as `FILE.txt`, `FILE.json`, `FILE.jsonl`, `FILE.junit.xml`, `FILE.md`
or `FILE.verdict_mqc.json`, and a list needs `-o`. `check` refuses an `-o` or a sibling that
is a file it reads (exit 2): a metrics file under an input directory, or a `verdict.json`
given or found there, and an `-o` through a missing directory with a `..` behind it
(exit 2), as the tool verbs do. A new file in an input directory is written. Exit codes: the table
above, with `--fail-on fail` by default, whatever the format.

### convert

```bash
bammetrics convert FILE [--format FORMAT[,FORMAT]] [-o FILE] [--table NAME] [--sample NAME]
```

`convert` reads one metrics file and writes it in another format. It does not convert reads: `sam-format-converter` writes SAM, BAM or CRAM. A path input is a regular file (a FIFO exits 1 at once); text is read up to 1 GiB. The input is Picard text,
the JSON of `--format json` (schema `bammetrics.metrics/1`) or the main file of `--format
parquet`, told apart by its first bytes (`PAR1` is Parquet; `{` or `[` is JSON, a byte
order mark before it dropped); `-` reads standard input. A Parquet file reads its histogram
companion from beside it, so one with a histogram is read from a path. `--format` takes
`picard`, `json`, `jsonl`, `tsv`, `csv`, `markdown`, `human`, `parquet`, `xlsx`, `docx` or
`sql`, one or a list; without it the output is `json` for Picard text and `picard` for JSON and
Parquet. XLSX and DOCX are written only: an input whose first 4 bytes are a zip's exits 1
with that reason. Neither goes to standard output when it is a terminal (exit 2). An SQL dump does not read
back: `convert` refuses one (exit 1) and names `sqlite3`. Picard
text to JSON or Parquet to Picard text is byte for byte the first file, for a file Picard
or BAMmetrics wrote.

```bash
bammetrics convert S1.hs_metrics --format csv > S1.hs_metrics.csv
bammetrics convert S1.insert_size_metrics --format csv --table histogram
bammetrics convert S1.insert_size_metrics | bammetrics convert - | cmp - S1.insert_size_metrics
```

- `-o FILE` writes the first format there; each further format of a list goes beside it.
  `parquet` needs it. `convert` refuses to write its input or the histogram companion of a
  Parquet input (exit 2), and an `-o` through a missing directory with a `..` behind it
  (exit 2), as the tool verbs do.
- A long Parquet file (`FILE.long.parquet`) is not read back (exit 1).
- `--table metrics|histogram|CLASS` picks the table `tsv`, `csv` and `human` print.
- `--sample NAME` sets the sample of the `json` and `jsonl` forms.
- A file that is neither form exits 1 with the reason. [docs/formats.md](formats.md) lists
  what a round trip does not keep.
- `--format picard` exits 1 and writes nothing for a JSON cell with a tab or a line end, a
  row that would be a blank line and a first cell that starts with `## `: Picard text has no
  escape for them. The error names the row and the column.

## Info verbs

- `bammetrics tools`: every verb and the Picard class it runs, then the other verbs.
- `bammetrics presets`: the built-in verdict presets with version, the first 6 characters
  of the content hash, rule count and note (`clinical-panel   v3  6f0d59  18 rules  reviewed
  defaults; gap and sex rules are starting values`). Every rule is listed in
  [docs/verdict.md](verdict.md).
- `bammetrics help VERB|PicardClass`: the verb's options in every spelling; `help qc` (or
  `plan`, `check`, `report`, `convert`, `doctor`) prints clap's help. `help chain` lists the chain's
  options, the step kinds and the options of `write`; `bammetrics chain BAM + VERB --help`
  lists the options of one step.
- `bammetrics completions bash|zsh|fish|elvish|powershell`: a completion script on stdout
  (`bammetrics completions zsh > ~/.zfunc/_bammetrics`). `chain` completes its own
  options; the words after a `+` are not completed.

### plan

```bash
bammetrics plan BAM [the qc options] [--format text|jsonl]
bammetrics plan BAM [the chain options] + STEP [STEP OPTIONS] [+ STEP ...]
bammetrics plan --plan FILE [the chain options]
```

With a chain's arguments (a `+` step, `--plan FILE`, or the word `chain` first) `plan`
prints the plan `chain --dry-run` prints: the segments, replay or spool, the files of each
step and the estimated temporary disk ([docs/chaining.md](chaining.md) section 4). It reads
the header of a file source and no record. With `qc` arguments it is what follows.

`plan` is the dry run of `qc`. It prints the stages, the BAM reads (`2 BAM reads: 1 for the
pass, 1 own read`), each collector with its files and rule count, which collectors share
the read and why one does not, the classes no collector can write, and which steps
`--resume` would skip. It reads the BAM header and the first and last 64 KiB of the BAM and
of every further input file, and writes nothing; a file that is not a BAM exits 1 there.
`--format jsonl` gives one `plan` event, a `step` event per collector (with `argv`,
`outputs`, `rules`, `read`, `action`, `resumable`) and an `unmet` event per class. The
prepare step of a `--panel` BED is listed under `prepare` in the text plan and as a `step`
event with `read` `header`, before the collectors.

## The Picard face

```bash
bammetrics CollectInsertSizeMetrics I=in.bam O=out.txt H=hist.pdf M=0.5
bammetrics CollectInsertSizeMetrics --INPUT in.bam --OUTPUT out.txt \
    --METRIC_ACCUMULATION_LEVEL SAMPLE --METRIC_ACCUMULATION_LEVEL READ_GROUP
bammetrics CollectAlignmentSummaryMetrics I=in.bam O=out.txt R=ref.fa
bammetrics CollectHsMetrics I=in.bam O=out.txt R=ref.fa \
    BAIT_INTERVALS=panel.interval_list TARGET_INTERVALS=panel.interval_list
bammetrics CollectJumpingLibraryMetrics I=lane1.bam I=lane2.bam O=out.txt MQ=20 T=100
```

The Picard face takes `KEY=VALUE`, `--KEY VALUE`, `--KEY=VALUE` and `-K VALUE` with long
or short names, writes `O=` (standard output without it) and exits 0 or 1. It is
byte-identical to 0.12, apart from `--help` alone, which now prints the verb help, and an
option given twice. An option Picard takes once, given twice (`SP=a SP=b`, `O=a O=b`), exits
1 with Picard's `Option 'SPECIES' cannot be specified more than once.`; 0.12 kept the last
value. A list option (`METRIC_ACCUMULATION_LEVEL`, `BAIT_INTERVALS`, `PROGRAM`) adds each
value. The verbs keep the last value of an option given twice. `ASSUME_SORTED=false` exits
1 on a BAM whose header is not coordinate sorted, as Picard does.
`METRIC_ACCUMULATION_LEVEL` (`ALL_READS`, `SAMPLE`, `LIBRARY`, `READ_GROUP`; `null`
clears the default) works where Picard has it. Where the output differs from Picard on
purpose is listed in KNOWN_DIFFERENCES.md.

## Chaining examples

The worked examples of docs/05 section 2.5 that work today, written against the committed
fixtures so each runs from the repository root as shown (`tests/data/insert_size.bam` has
no `@RG SM`, so the sample is the BAM name). Output is what 0.34.0 prints; long lines are
cut.

**1 and 2. One tool, as Picard text or machine-readable.**

```
$ bammetrics insert-size tests/data/insert_size.bam --format json | jq '.metrics[0].MEDIAN_INSERT_SIZE'
310
$ bammetrics insert-size tests/data/insert_size.bam --MINIMUM_PCT 0.1 --format tsv | cut -f1-4
MEDIAN_INSERT_SIZE	MODE_INSERT_SIZE	MEDIAN_ABSOLUTE_DEVIATION	MIN_INSERT_SIZE
310	310	10	300
```

**3. Quick look, no preset.**

```
$ bammetrics qc tests/data/insert_size.bam -R tests/data/ref_100k.fa -o out/quick/S1
insert_size  PASS  preset generic v1 (6dd89e)  4 collectors, 1 BAM read (10 records)
PASS          6 checks
wrote 7 files to out/quick/S1.*, report out/quick/S1.report.html
```

**4. Clinical panel, one sample.**

```
$ bammetrics qc tests/data/insert_size.bam --preset clinical-panel --panel tests/data/targets.bed \
      -R tests/data/ref_100k.fa -o out/NA12878
insert_size  FAIL  preset clinical-panel v3 (6f0d59)  6 collectors, 1 BAM read (10 records)
FAIL          hs.mean-target-coverage   Mean target coverage is 0.377778, below the fail limit of 100
FAIL          hs.target-20x             Target bases at 20x is 0, below the fail limit of 0.95
FAIL          hs.target-100x            Target bases at 100x is 0, below the fail limit of 0.6
FAIL          hs.zero-coverage-targets  Targets with zero coverage is 0.2, above the fail limit of 0.03
FAIL          hs.gc-dropout             GC dropout is 20.588235, above the fail limit of 10
FAIL          gaps.reportable-range     Target bases at MIN_DEPTH is 0, below the fail limit of 0.95
FAIL          gaps.targets-complete     Targets without a gap is 0, below the fail limit of 0.9
+2 more, see out/NA12878.report.html
PASS          9 checks
wrote 11 files to out/NA12878.*, report out/NA12878.report.html
use --fail-on fail or bammetrics check to gate
```

The two lines past the 12-line budget are `WARN sex.inferred` and `NOT MEASURED
hs.evenness`. The 11 files add `NA12878.coverage_gaps`, `NA12878.coverage_gaps.bed` and
`NA12878.sex_check_metrics` to the run of 0.17.0.

**5. Vendor baits as a second Hs run.** Two bait files with one stem are an error, so the
second run's baits get their own name.

```
$ cp tests/data/targets.interval_list out/vendor.interval_list
$ bammetrics qc tests/data/insert_size.bam --preset clinical-panel --panel tests/data/targets.bed \
      --hs out/vendor.interval_list tests/data/targets.bed -R tests/data/ref_100k.fa -o out/two/NA12878 \
      > /dev/null
$ ls out/two | grep hs_metrics
NA12878.targets.hs_metrics
NA12878.vendor.hs_metrics
```

The verdict reads the file whose path sorts first (`targets`).

**6. Cohort: one `qc` per sample, then one `report`.**

```
$ mkdir -p bams && cp tests/data/insert_size.bam bams/NA1.bam && cp tests/data/insert_size.bam bams/NA2.bam
$ for bam in bams/*.bam; do
    bammetrics qc "$bam" --preset clinical-panel --panel tests/data/targets.bed -R tests/data/ref_100k.fa \
        -o runs/2026-11-02/$(basename "$bam" .bam) -q > /dev/null
  done
$ bammetrics report runs/2026-11-02/ --preset clinical-panel
2 samples, preset clinical-panel v3 (6f0d59), bammetrics 0.34.0
FAIL        NA1  7 fail, 1 warn, 9 pass, 1 not measured
  FAIL  Mean target coverage is 0.377778, below the fail limit of 100
  ...
wrote 5 files to runs/2026-11-02/, index runs/2026-11-02/index.html
the verdict does not change the exit code; bammetrics check gates on it
```

There is no sample sheet runner (decision 6 of docs/05 section 8): cohorts loop in the
shell, make, Snakemake or Nextflow.

**7. Chain: BedToIntervalList to CollectHsMetrics.**

```bash
bammetrics bed-to-interval-list tests/data/targets.bed --from-bam tests/data/insert_size.bam \
    -o out/panel.interval_list
bammetrics hs-metrics tests/data/insert_size.bam -R tests/data/ref_100k.fa \
    --baits out/panel.interval_list --targets out/panel.interval_list -o out/hs.txt
# the same step through process substitution: with no -o, the first verb writes to stdout
bammetrics hs-metrics tests/data/insert_size.bam -R tests/data/ref_100k.fa \
    --baits <(bammetrics bed-to-interval-list tests/data/targets.bed --from-bam tests/data/insert_size.bam) \
    --targets tests/data/targets.bed -o out/hs2.txt
```

**8. Chain: scattered quality yield to Accumulate.**

```bash
mkdir -p shards && cp tests/data/insert_size.bam shards/a.bam && cp tests/data/insert_size.bam shards/b.bam
for bam in shards/*.bam; do
    bammetrics quality-yield "$bam" -o "out/$(basename "$bam" .bam).qy" &
done; wait
bammetrics accumulate-quality-yield out/*.qy -o out/sample.qy
```

`AccumulateQualityYieldMetrics I=out/a.qy I=out/b.qy O=...` writes the same metrics. GNU
`parallel` works in place of the loop.

**9. MarkDuplicates to CollectDuplicateMetrics.**

```
$ bammetrics chain tests/data/markdup.bam -o out/s + mark-duplicates + duplicate-metrics + write
bammetrics chain: step 1 (mark-duplicates): 36 records in, 36 out, 16 changed
bammetrics chain: 3 steps finished, 3 files written
$ ls out
s.duplicate_metrics
s.marked.bam
s.marked.duplication_metrics
```

One process, no pipe and no second read of the marked BAM: `duplicate-metrics` gets the
marked records in memory. The same with two processes and a pipe, as docs/05 first wrote
it:

```bash
bammetrics mark-duplicates tests/data/markdup.bam --metrics out/s.markdup_metrics -o - \
  | tee out/s.marked.bam | bammetrics duplicate-metrics - -o out/s.dup
```

The marker reads its input twice, so the input must be a file (standard input is copied
to `--tmp-dir` first). `duplicate-metrics` reads the flags it set: its pair and duplicate
counts equal the marker's, and its `READ_PAIR_OPTICAL_DUPLICATES` is 0, as in Picard.

**10. One read of standard input, several collectors.**

```
$ samtools view -b tests/data/insert_size.bam | bammetrics multiple-metrics - -R tests/data/ref_100k.fa \
      -o out/mm --program CollectAlignmentSummaryMetrics --program CollectInsertSizeMetrics \
      --program QualityScoreDistribution
$ ls out | grep '^mm'
mm.alignment_summary_metrics
mm.base_distribution_by_cycle_metrics
mm.insert_size_metrics
mm.quality_by_cycle_metrics
mm.quality_distribution_metrics
$ samtools view -b tests/data/insert_size.bam | bammetrics collect - -R tests/data/ref_100k.fa \
      -o out/stdin -m quality-yield,alignment-summary,insert-size
```

`--program` adds to the default five, so five files come out. docs/05 writes this example
with `collect -m ...,gc-bias,mean-quality-by-cycle,...`; `collect -m` knows only
`quality-yield`, `alignment-summary`, `insert-size` and `hs` and exits 2 on another name.

**11. Report and index into another directory.**

```
$ bammetrics report runs/*/ --preset clinical-panel -o site/ > /dev/null; ls site
index.html
NA1.report.html
NA1.verdict.json
NA2.report.html
NA2.verdict.json
```

**12. Errors and the CI gate.**

```
$ bammetrics hs-metrics tests/data/insert_size.bam --baits tests/data/targets.bed -R tests/data/ref_100k.fa
bammetrics hs-metrics: missing --target-intervals (Picard: TARGET_INTERVALS)
  Use --panel FILE when baits and targets are the same file.
  every option: bammetrics help hs-metrics
$ echo $?
2
$ bammetrics qc nope.bam
bammetrics qc: nope.bam not found (from BAM)
$ echo $?
1
$ bammetrics check out/quick --preset clinical-panel --format jsonl > checks.jsonl; echo $?
11
$ bammetrics check runs/2026-11-02 --preset clinical-panel > /dev/null; echo $?
10
```

`out/quick` holds the `generic` run of example 3, so `clinical-panel` finds no HsMetrics
file there and the verdict is incomplete (11). The cohort fails its hs rules (10). The
error names `--target-intervals`, the option's long name; docs/05 writes `--targets`, an
alias.

## Python

```python
import bammetrics as bm

rows = bm.collect_insert_size_metrics("s.bam", minimum_pct=0.1, metric_accumulation_level=["SAMPLE"])
gc_rows = bm.collect_gc_bias_metrics("s.bam", reference_sequence="ref.fa",
                                     output="out/s.gc", summary_output="out/s.gc_summary")
run = bm.qc("s.bam", preset="clinical-panel", panel="panel.bed", reference="ref.fa", output="out/s")
```

One function per registry tool, named after the Picard class in snake case. A keyword is a
row's Picard name in lower case (`minimum_pct`; a short name such as `m` works too), a list
is a repeated option, `None` leaves the option out, `output=` writes the files (into a
directory that must exist) and the function returns the rows either way. The
generated block of `bammetrics.pyi` holds one typed signature per tool from the option table;
`UPDATE_PYI=1 cargo test -p bammetrics-core python_stubs` rewrites it and the test fails
while the stub and the table disagree. The older typed functions stay:
`insert_size(path, minimum_pct=0.05, ...)`, `alignment_summary(path, reference=None, ...)`,
`quality_yield(path, ...)` (one `QualityYieldMetrics`), `hs_metrics(path, bait_intervals,
target_intervals, reference=None, ..., per_base_coverage=None)` (one `HsMetrics`; every
column an attribute in lower case, `to_dict()` gives all of them, `high_quality_coverage`
and `unfiltered_base_quality` are the two histograms) and `collect(path, metrics=None,
reference=None, hs=None, output_prefix=None, threads=None, hs_per_base=False)` (`{name:
result}`, writing the files when `output_prefix` is given).

`bammetrics.read_metrics(path)` reads a metrics file written by Picard or BAMmetrics:
`{"headers": [...], "classes": [{"class", "columns", "rows"}], "histogram": {"key_class",
"columns", "rows"} or None}`, every row a dict keyed by column. Cells are typed from
their text: int, float, str, or None for an empty field; `?` is `nan`, and `0,5` from a
comma-decimal locale is `0.5`. The same reader is `metrics_file::MetricsDoc` in Rust,
and `crates/core/glossary.tsv` defines every column the tools write.

`bammetrics.evaluate(preset, paths, sample=None)` evaluates a verdict preset (a shipped
name from `bammetrics.presets()`, or the path of a preset file) over one sample's
metrics files and returns `verdict.json` as dicts: band `status`, `counts`, and one
check per rule with its value, bounds, status and reason. `qc`, `check`, `report`,
`tools` and `presets` run the command's code (0.15.0). `chain(source, steps, ...)` runs
the `chain` verb, with `step(verb, **options)` for a step that has options. Every function
and type is in [docs/python.md](python.md).
