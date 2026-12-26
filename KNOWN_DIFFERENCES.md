# Known differences from Picard 3.5.0

BAMmetrics matches Picard 3.5.0 byte for byte after the `StringHeader` lines, for
every case in the concordance harness (the harness compares the whole file body, so files
without a `## METRICS CLASS` block are covered too), and writes `PER_BASE_COVERAGE` and
`PER_TARGET_COVERAGE` files identical to Picard's, whole file. This file lists where it differs on purpose,
where it cannot match, and what is not implemented. Each item says which side
behaves how.

## Oracle tier summary (1.7.0)

All **121 / 121 Picard 3.5.0 tools** (since 1.0.0) and **15 beyond-Picard analyses** (136 registry tools, plus `doctor` outside the registry) are implemented. The counts are those of the README tool table; `registration::readme_tier_counts_match_the_table` recounts the table and fails when this table differs.

| Tier | Count | Definition |
|---|---:|---|
| A | 68 | Picard 3.5.0 output byte-identical after `StringHeader` lines (or whole-file byte-identical for binary/text tools) |
| B | 42 | Picard 3.5.0 output equal decoded record-by-record (BAM/CRAM/FASTQ.gz/VCF with inventoried header rule, `@PG` normalized) |
| C | 6 | Picard 3.5.0 on seeded synthetic inputs within documented tolerance |
| D | 5 | Best effort: Picard 3.5.0 oracle on synthetic/round-trip inputs only (no real instrument data compared) |
| E | 15 | Beyond-Picard analyses: planted synthetic truth and/or named reference tool within stated tolerance |
| **Total** | **136** | 121 Picard 3.5.0 tools (tiers A to D) + 15 beyond-Picard registry tools (tier E); the README table also lists `doctor` as a sixteenth E row |

Tier D (`best effort`) tools (5): `CollectQualityYieldMetricsFlow` (W34), `BpmToNormalizationManifestCsv` (W38), `CompareGtcFiles` (W38), `CreateExtendedIlluminaManifest` (W38), and `GtcToVcf` (W39). Note that `CollectHiSeqXPfFailMetrics` (W35) is tier A on fetched BCL/CBCL fixtures and best effort only for `PROB_EXPLICIT_READS` strictly between 0 and 1 and refused multi-tile layouts.

## Output file

- `# Started on:` prints UTC with the literal `UTC`. Picard prints the JVM time zone
  (for example `MDT`). The harness skips the header and checks only the `# Started on: `
  prefix (`compare.body` fails a file whose last StringHeader line lacks it).
- The command line in the first header line mimics Picard's (`# CollectInsertSizeMetrics INPUT=...`)
  so MultiQC-style parsers read it. It lists the options BAMmetrics implements with their values, not every
  Picard option.
- An output path that names a file the run reads (`INPUT`, `REFERENCE_SEQUENCE`, any input
  path option, or a detail file `ConvertSequencingArtifactToOxoG` reads) fails with
  `is an input; writing it would destroy it`, and no file is written. Picard replaces the
  input and exits 0 (`CollectInsertSizeMetrics O=` the input BAM,
  `ConvertSequencingArtifactToOxoG OXOG_OUT=` its pre-adapter file).
- Every output path is checked before the first file is written: a directory, a file
  without write permission or a missing parent directory fails the run with no file
  written, as Picard's `assertFileIsWritable` does.
- Without `O=` in Picard syntax the file goes to stdout. Picard requires `O`.
  `CreateSequenceDictionary` is the exception: without `O=` it writes the FASTA name with
  `.dict`, as Picard does. Its verb without `-o` prints the `.dict`, and
  `create_sequence_dictionary()` without `output=` returns the rows and writes nothing.
- `PER_BASE_COVERAGE` with a name ending in `.gz`, `.gzip` or `.bfq` is compressed as
  BGZF (noodles). Picard writes one `java.util.zip` gzip member. The compressed bytes
  differ; `gunzip` gives the same text from both, which the `t1_pb_q0_gz` case checks.
- A BED target without a name gets `.` in the per-base `target` column, the name a
  `BedToIntervalList` round trip gives it. Picard reads interval lists only.

## Options

- Picard syntax takes `KEY=VALUE`. Every tool in the registry also takes `--INPUT x`,
  `--INPUT=x` and `-I x`.
- An unknown option exits 1 naming it. Dropping it could change a number silently.
- A boolean option takes `true` or `false` in any case. Any other value (`T`, `1`, `yes`,
  `Y`, `N`, empty) exits 1 with `expected true or false` in every tool. Picard 3.5.0 reads
  any other text as false: `USE_OQ=yes` writes the `USE_OQ=false` file there.
- Options that cannot change a metric are accepted, dropped and noted on stderr:
  `VALIDATION_STRINGENCY`, `TMP_DIR`, `QUIET`, `VERBOSITY`, `H` and `CHART` (no PDF
  is drawn), `R` for tools that do not read a reference. Their values are not checked:
  `VALIDATION_STRINGENCY=BOGUS`, `VERBOSITY=BOGUS`, `COMPRESSION_LEVEL=99` or `=abc` and
  `MAX_RECORDS_IN_RAM=abc` on a tool that drops the option are noted and dropped, where
  Picard exits 1 and writes nothing.
- `ASSUME_SORTED=false` (`AS`) on a BAM whose header sort order is not `coordinate` (or
  has no `@HD` sort order) exits 1 and writes no file in every registry tool, as Picard
  does.
- `AccumulateQualityYieldMetrics`, `EstimateLibraryComplexity`, `CollectHsMetrics` and
  `CollectTargetedPcrMetrics` reject `ASSUME_SORTED` as Picard does (`Unrecognized
  option`); the two capture tools reject `STOP_AFTER` the same way (neither is a
  `SinglePassSamProgram`). The other `CommandLineProgram` plumbing options (`R`,
  `TMP_DIR`, ...) are accepted and dropped where Picard rejects them.
- `CollectSequencingArtifactMetrics` takes every option of Picard's (see
  `tests/concordance/test_sequencing_artifact.py`). `CONTEXT_SIZE` above 5 is refused: the
  counts take 4^(2k+1) contexts per library (512 MB at 5), and Picard's detail files would
  hold millions of rows. Inside `CollectMultipleMetrics` the program never stops at the first
  record without a reference, as the stand-alone tool does (`usesNoRefReads` is false);
  Picard stops a shared read there only when no other program reads such records. Counts
  differ only for a file whose mapped records follow an unplaced one, which a
  coordinate-sorted BAM never has. `ConvertSequencingArtifactToOxoG` needs the columns of the
  detail files it reads; Picard leaves a missing column at its default.
- `METRIC_ACCUMULATION_LEVEL` is implemented for `CollectInsertSizeMetrics`,
  `CollectAlignmentSummaryMetrics`, `CollectGcBiasMetrics`, `CollectMultipleMetrics`,
  `CollectHsMetrics`, `CollectTargetedPcrMetrics` and `CollectRnaSeqMetrics` (all four
  levels). `CollectQualityYieldMetrics` has no such option.
- `CollectRnaSeqMetrics` takes every option of Picard's that changes a number
  (`REF_FLAT`, `RIBOSOMAL_INTERVALS`, `STRAND_SPECIFICITY`, `MINIMUM_LENGTH`,
  `END_BIAS_BASES`, `RRNA_FRAGMENT_PERCENTAGE`, `IGNORE_SEQUENCE`,
  `METRIC_ACCUMULATION_LEVEL`, `STOP_AFTER`, `ASSUME_SORTED`), each with a non-default case
  in `tests/concordance/test_rna_seq_metrics.py`; `CHART_OUTPUT` is accepted and dropped
  (the harness gives Picard the no-op `Rscript`, and neither tool writes a PDF). A
  missing `REF_FLAT` or `STRAND_SPECIFICITY` exits 1 with Picard's message (`Option
  'REF_FLAT' is required.`), a bad strand value with `'X' is not a valid value for
  StrandSpecificity.`, `RRNA_FRAGMENT_PERCENTAGE=0` without `RIBOSOMAL_INTERVALS` with
  `Must use a RIBOSOMAL_INTERVALS file if RRNA_FRAGMENT_PERCENTAGE = 0.0`, and an
  `IGNORE_SEQUENCE` name the header lacks with `Unrecognized sequence X passed as
  argument to IGNORE_SEQUENCE`. A negative `RRNA_FRAGMENT_PERCENTAGE` without
  `RIBOSOMAL_INTERVALS` makes every fragment ribosomal and Picard adds to a null
  `RIBOSOMAL_BASES` (`NullPointerException`, no file); BAMmetrics exits 1 and writes none
  (`test_negative_percentage_without_intervals_fails_in_both`).
- `CollectVariantCallingMetrics` takes `DBSNP`, `TARGET_INTERVALS` (`TI`),
  `SEQUENCE_DICTIONARY` (`SD`), `GVCF_INPUT` and `THREAD_COUNT`, each with a non-default
  case in `tests/concordance/test_variant_tools.py`. `THREAD_COUNT` changes no number in
  either tool (Picard merges its per-thread accumulators by adding; the cases run Picard at
  2, 3 and 8 threads against BAMmetrics' one pass) and a value under 1 exits 1 in both with
  `Multithreading value must exceed 0.`. `OUTPUT` is the prefix of the two files, as in
  Picard; a missing `OUTPUT` or `DBSNP` exits 1 with Picard's `Option 'X' is required.`.
- `GenotypeConcordance` takes `TRUTH_VCF`, `CALL_VCF`, `TRUTH_SAMPLE`, `CALL_SAMPLE`,
  `INTERVALS` (repeatable), `INTERSECT_INTERVALS`, `MIN_GQ`, `MIN_DP`, `OUTPUT_ALL_ROWS`,
  `USE_VCF_INDEX`, `MISSING_SITES_HOM_REF` (`MISSING_HOM`) and `IGNORE_FILTER_STATUS`, each
  with a non-default case. `INPUT` is rejected as Picard rejects it (`Unrecognized option:
  I`). `OUTPUT_VCF` is not implemented: the annotated VCF is a fourth output file and no
  metric depends on it, so the option is unknown and exits 1 (Picard would write
  `<OUTPUT>.genotype_concordance.vcf.gz`). The validation errors are Picard's:
  `MISSING_SITES_HOM_REF` without `INTERVALS`, `USE_VCF_INDEX=true` or `INTERVALS` on a VCF
  without a `.tbi` or `.idx` next to it, a missing `TRUTH_SAMPLE` or `CALL_SAMPLE` on a
  file with two samples, a sample the file lacks, an interval list of another dictionary.
- `AccumulateVariantCallingMetrics` takes `INPUT` (repeatable prefixes) and `OUTPUT` (a
  prefix). It reads the shard files back as text and merges them as Picard does, which is
  lossy: the hidden transition, transversion, insertion, deletion, het and hom-var counts
  are recovered from the printed ratios (`invertFromRatio`: `round(sum / (ratio + 1))`, 0
  for a `?`), so a ratio that printed `0` (no transversion) comes back as all
  transversions, and the merged `DBSNP_TITV`, `NOVEL_TITV`, `*_INS_DEL_RATIO`,
  `HET_HOMVAR_RATIO` and `SNP_REFERENCE_BIAS` can differ from a single run over the whole
  file. The cases merge the same shard twice and three times, which doubles the counts in
  both tools alike.
- `CollectHsMetrics` and `CollectTargetedPcrMetrics` at any level but a single unit:
  Picard 3.5.0 keeps the four histograms of `TargetMetricsCollector` (high-quality
  depth, unfiltered depth, capped and uncapped base quality) on the collector, so every
  unit's `finish` adds to the same four, in file order (`ALL_READS`, then the `SAMPLE`,
  `LIBRARY` and `READ_GROUP` units). A unit's `MEDIAN_TARGET_COVERAGE`,
  `FOLD_80_BASE_PENALTY`, `HET_SNP_SENSITIVITY` and `HET_SNP_Q` read the histograms as
  the units before it left them, the file prints the final histograms once per unit
  (the two columns repeat), and `calculateTheoreticalHetSensitivity` throws
  `numbers of bases in the base quality histogram and the coverage histogram are not
  equal` in every unit that finishes after a unit with a base counted under the cap,
  so no file is written. BAMmetrics reproduces all of it (`hs_metrics.rs`, `Shared`):
  `LEVEL=SAMPLE` on a BAM with one on-target sample exits 1 in both tools
  (`ALL_READS` finishes first), `LEVEL=null LEVEL=SAMPLE` completes with one sample
  and fails with two, and a unit with no counted base before the covered one
  completes and shifts the covered unit's median and sensitivity
  (`tests/concordance/hs_bams.py`, `test_levels_that_complete`,
  `test_a_unit_after_a_covered_unit_fails_in_both`). `PER_BASE_COVERAGE` and
  `PER_TARGET_COVERAGE` are written by the `ALL_READS` unit only, so `LEVEL=null`
  writes neither; `PER_TARGET_COVERAGE` with any other level, or without
  `REFERENCE_SEQUENCE`, exits 1 before reading, as Picard's validation does.
- `NEAR_DISTANCE` may be negative in both tools (the bait intervals shrink);
  `COVERAGE_CAP` under 0 keys the unfiltered depth histogram below 0, so the base-count
  check above fails at the first unit with a counted base, in both tools.
- `IS_BISULFITE_SEQUENCED` is implemented for `CollectAlignmentSummaryMetrics` and
  `CollectGcBiasMetrics`. `STOP_AFTER` is implemented for `CollectAlignmentSummaryMetrics`,
  `CollectQualityYieldMetrics`, `QualityScoreDistribution`, `MeanQualityByCycle`,
  `CollectBaseDistributionByCycle`, `CollectDuplicateMetrics`, `CollectGcBiasMetrics` and
  `CollectMultipleMetrics`; it counts every record,
  secondary and unmapped ones included, as Picard does. `STOP_AFTER` for
  `CollectInsertSizeMetrics` exits 1. `FLOW_MODE=true` exits 1 in both tools.
- `CollectHsMetrics` and `CollectTargetedPcrMetrics` take every option of Picard's
  `CollectTargetedMetrics` that changes a number or a file (`MINIMUM_MAPPING_QUALITY`,
  `MINIMUM_BASE_QUALITY`, `CLIP_OVERLAPPING_READS`, `INCLUDE_INDELS`, `COVERAGE_CAP`,
  `NEAR_DISTANCE`, `SAMPLE_SIZE`, `METRIC_ACCUMULATION_LEVEL`, `PER_TARGET_COVERAGE`,
  `PER_BASE_COVERAGE`, `THEORETICAL_SENSITIVITY_OUTPUT`, `ALLELE_FRACTION`,
  `BAIT_SET_NAME` or `CUSTOM_AMPLICON_SET_NAME`), each with a non-default case in
  `tests/concordance/test_hs_metrics.py`. `THEORETICAL_SENSITIVITY_OUTPUT` draws its
  binomial alt depths from a port of commons-math 3.6.1 `Well19937c` and
  `BinomialDistribution` (`commons_math.rs`: the inverse CDF through
  `Beta.regularizedBeta`) and its large alt quality sums from `java.util.Random(51)`
  `nextGaussian`, so the file matches cell for cell at the default `SAMPLE_SIZE`
  (`test_hs_theoretical_sensitivity_output`). The port uses Rust `ln`, `exp` and
  `log10` where commons-math uses `FastMath`; a last-ulp difference could move one
  bisection step of one sample when a uniform draw lands within 1e-15 of a CDF value.
  None showed up on the corpus. An `ALLELE_FRACTION` outside 0 to 1 exits 1 in both
  tools after `OUTPUT` is written and before the sensitivity file, with the same metrics
  file (`test_allele_fraction_outside_0_1_fails_with_the_sensitivity_file`). A missing
  `BAIT_INTERVALS`, `TARGET_INTERVALS` or `AMPLICON_INTERVALS` exits 1 with Picard's
  argument parser message (`Option 'TARGET_INTERVALS' must be specified at least 1
  times.`, `Option 'AMPLICON_INTERVALS' is required.`).
- The three WGS tools take every option of Picard's `CollectWgsMetrics` that changes a
  number (`MINIMUM_MAPPING_QUALITY`, `MINIMUM_BASE_QUALITY`, `COVERAGE_CAP`,
  `LOCUS_ACCUMULATION_CAP`, `COUNT_UNPAIRED`, `INCLUDE_BQ_HISTOGRAM`, `SAMPLE_SIZE`,
  `INTERVALS`, `STOP_AFTER`, `USE_FAST_ALGORITHM`, `READ_LENGTH`), each with a non-default
  case in `tests/concordance/test_wgs_metrics.py`, except `THEORETICAL_SENSITIVITY_OUTPUT`
  and `ALLELE_FRACTION`, which exit 1 naming the option: Picard writes a second file from
  `TheoreticalSensitivity.calculateSensitivities`
  (`test_theoretical_sensitivity_output_is_not_implemented` checks Picard writes both
  files and BAMmetrics exits 1). The model is ported for the capture tools
  (`sensitivity::calculate_sensitivities`); the three WGS tools do not call it yet.
  `ASSUME_SORTED` is rejected in both tools.
  `CollectWgsMetricsWithNonZeroCoverage` accepts `CHART_OUTPUT` and draws nothing.
- `CollectOxoGMetrics` takes every option of Picard's that changes a number
  (`REFERENCE_SEQUENCE`, `INTERVALS`, `DB_SNP`, `MINIMUM_QUALITY_SCORE`,
  `MINIMUM_MAPPING_QUALITY`, `MINIMUM_INSERT_SIZE`, `MAXIMUM_INSERT_SIZE`,
  `INCLUDE_NON_PF_READS`, `USE_OQ`, `CONTEXT_SIZE`, `CONTEXTS`, `STOP_AFTER`), each with a
  non-default case in `tests/concordance/test_oxog_metrics.py`. Picard's tool has no
  `METRIC_ACCUMULATION_LEVEL` and no `ASSUME_SORTED`; both exit 1 in both tools.
  `CONTEXT_SIZE` above 4 without `CONTEXTS` exits 1 naming the option, and so does a
  `CONTEXTS` list whose `HashMap` would turn a bin into a tree: Picard 3.5.0 writes
  1,048,576 contexts per library at `CONTEXT_SIZE=5` (a 306 MB file in about a minute) in
  an order its tree bins decide, which BAMmetrics does not reproduce
  (`test_context_size_5_is_refused`; a short `CONTEXTS` list at that size runs).
- `CollectGcBiasMetrics` accepts `MINIMUM_GENOME_FRACTION` (`MGF`) and changes nothing
  with it: Picard 3.5.0 declares the option and never reads it (`CollectGcBiasMetrics.java`,
  the field is not passed to `GcBiasMetricsCollector`). `test_gc_bias.py` runs `MGF=0.5` and
  `MINIMUM_GENOME_FRACTION=0` and both files stay identical to Picard's.
- `CollectMultipleMetrics`:
  - `EXTRA_ARGUMENT=<PROGRAM>::<KEY=VALUE>` is the only form. Picard 3.5.0 hands the text to
    the program's legacy parser, which rejects `--KEY VALUE` (`ERROR: Invalid argument
    '--HISTOGRAM_WIDTH'` on the foundation corpus); BAMmetrics exits 1 on it too.
  - `INPUT`, `REFERENCE_SEQUENCE`, `ASSUME_SORTED` and `STOP_AFTER` in an `EXTRA_ARGUMENT`
    are dropped without a word, as Picard's `makeItSo` uses the run's own values. `OUTPUT`
    in one moves that program's file, as it does in Picard (`test_extra_output_override`).
  - `METRIC_ACCUMULATION_LEVEL` in an `EXTRA_ARGUMENT` applies to that program only. In
    Picard every program shares one `Set` with the run (`program.METRIC_ACCUMULATION_LEVEL
    = metricAccumulationLevel`), so `CollectAlignmentSummaryMetrics::LEVEL=SAMPLE` also adds
    `SAMPLE` rows to the insert size file: on the foundation corpus Picard's
    `.insert_size_metrics` then has 369 rows with `S1` and `S2` rows, BAMmetrics' has the
    `ALL_READS` rows only. The harness runs the option on a single program, where the two
    agree (`extra_level_one_program`).
  - `PROGRAM=RnaSeqMetrics` exits 1 (not implemented). `REF_FLAT` and `IGNORE_SEQUENCE`
    serve only that program and are accepted and dropped. `INTERVALS`, `DB_SNP` and
    `INCLUDE_UNPAIRED` reach `PROGRAM=CollectSequencingArtifactMetrics`, which writes the
    same five files as Picard.
  - `DO_NOT_CREATE_PLOTS` is accepted and dropped; no plot is drawn either way. Picard
    needs `Rscript` on `PATH` unless it is true; the harness uses the no-op shim.
  - One failing program (a read past its contig, a missing reference) fails the run and
    no file is written, as one exception ends Picard's run before `finish`.
- `EstimateLibraryComplexity`:
  - `STOP_AFTER` and `ASSUME_SORTED` exit 1 (`Unrecognized option`) in both tools.
  - Picard compares the pairs of a group of 100 or more through 32-bit hashes of
    interleaved bases (`ElcHashBasedDuplicatesFinder`) and compares bases only where the
    hashes differ, so a hash collision could hide a difference; BAMmetrics compares the
    bases of every group. The `illumina` BAM has a 130-pair group and matches.
  - Picard sorts the pairs in a `SortingCollection` that spills to disk past
    `MAX_RECORDS_IN_RAM` (about 18 million pairs with the default heap). BAMmetrics spills
    sorted runs to `TMP_DIR` past 1 GiB of pairs (`--sort-memory` in a chain) and merges
    them with ties going to the earlier run, so pairs equal on their first
    `MIN_IDENTICAL_BASES` bases keep file order at any size. Picard's spilled merge may
    interleave them differently, which can change which pair of a set is the keeper and so
    the optical count. On the HG002 exome (75 million pairs) the two files are equal.
  - Rows and histogram columns follow Java `HashMap` iteration order of the library names
    (`java.rs`: bucket index of the spread `String.hashCode`, ties in insertion order,
    table doubling past three quarters). A bucket with 8 or more names in a 64-slot table
    turns into a tree in Java, which `java.rs` does not emulate; no input here has it.
- Picard list options (`EXPECTED_PAIR_ORIENTATIONS`, `ADAPTER_SEQUENCE`,
  `METRIC_ACCUMULATION_LEVEL`) append to the default and `null` clears it. The native CLI
  and the registry functions (`collect_alignment_summary_metrics(...,
  adapter_sequence=[...])`) copy this. The older keyword arguments of
  `alignment_summary()` replace the default list instead, and `None` keeps it; that
  function returns `ALL_READS` rows only.
- `CreateSequenceDictionary SPECIES=` (an empty value, likewise `URI=` and
  `GENOME_ASSEMBLY=`) writes the field empty (`SP:`), as Picard's `--SPECIES ""` does.
  Picard's `KEY=VALUE` parser takes the next argument as the value of an empty `KEY=`.
- An option Picard takes once, given twice on the Picard face (`SP=a SP=b`), exits 1 in
  both tools. Picard's message names the spelling given (`Option 'SP' cannot be specified
  more than once.`), BAMmetrics the long name (`Option 'SPECIES' ...`). The verbs keep the
  last value.

- `CompareMetrics` prints Picard's log lines on standard error without the date and time
  field (`INFO\tCompareMetrics\t<summary>`, `ERROR\tCompareMetrics\t<difference>`), so
  the rest of each line matches. Picard's start-up lines, its command-line echo and its
  `To get help, see ...` line are not printed. Where Picard throws, BAMmetrics prints
  `bammetrics: <the exception's message>` with no stack trace; where Picard's parser
  refuses the arguments, the error lines without the usage text. The exit codes match.
- The `compare-metrics` verb writes the comparison to standard output without `-o`; the
  Picard face, as Picard, writes it only to `O=`. Both exit 1 when the files are NOT
  equal, where other tool verbs keep 1 for an input error.
- `BamIndexStats` prints Picard's text on standard output and takes no `OUTPUT` (`O=`
  exits 1 with `Unrecognized option: O`, as in Picard); the `bam-index-stats` verb writes
  `-o`. A CRAM, which Picard opens as a BAM and fails on (`Unexpected compressed block
  length`), is read whole with `R=` and its records counted by reference and unmapped
  flag, the numbers `samtools index` stores; a BAM on standard input is counted the same
  way. A header with more `@SQ` lines than the index has references exits 1 in both:
  Picard prints the lines up to the missing reference and throws
  `ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1`, BAMmetrics prints
  nothing and says `the index holds 1 reference sequences, the header 2 (Picard: Index 1
  out of bounds for length 1)`. The index file as `INPUT` is Picard's warning `INPUT
  should be the BAM file name, not its index file` followed by a read error; BAMmetrics
  exits 1 with that line as the error. A truncated index exits 1 in both with each
  reader's own message. Both ignore an `x.bam.crai` beside a BAM where htsjdk would pick
  it before `x.bam.bai` and fail.
- `CheckDuplicateMarking` prints Picard's log lines the same way (`WARNING` per bad
  record, `ERROR` or `INFO` summary, the `INFO` sorting line), the Picard face writes
  `O=` only, the verb prints the bad querynames to standard output without `-o` and the
  summary on standard error. Both exit 1 when a record disagrees. A file whose header is
  not `SO:queryname` is sorted through `spill::Sorter` on a key of name, flags,
  position and `HI` per record, spilling to `TMP_DIR` past `MAX_RECORDS_IN_RAM` keys;
  Picard sorts whole records through `SortingCollection` the same way. The order is the same, since both sorts are stable. A read name is compared by its
  bytes, as Picard compares it: htsjdk decodes a BAM read name byte by byte (Latin-1), so
  `String.compareTo` over those characters is byte order. The same decoding prints the
  name: the UTF-8 bytes `C3 A9` of an e-acute print as `Ã©` in the log, in `OUTPUT` and
  in the Python `read_name`, and a byte that is not UTF-8 prints as one character.
  Picard's `ProgressLogger` lines (`Checked.` every 1,000,000 checked records,
  `Read into sorter` every 1,000,000 records sorted, at `INFO`, timings included) are not
  printed, so the log lines match below 1,000,000 records and the concordance test drops
  them above. An `OUTPUT` that is the `INPUT` file is refused as a usage error on every
  face; Picard truncates the file under its own reader. An empty file is an error here
  (`not a BAM or CRAM file`), Picard reads it as SAM text without a record and reports
  that it agrees; a BAM cut inside its records exits 1 here (`truncated BAM`), Picard
  reports that every record agrees.
- `CollectJumpingLibraryMetrics` is no `SinglePassSamProgram`: `ASSUME_SORTED` and
  `STOP_AFTER` are rejected as Picard rejects them (`Unrecognized option`, exit 1), and a
  header whose sort order is not `coordinate` exits 1 with `the header says the sort order
  is <order>` where Picard throws `must be sorted in coordintate order`. An unpaired record
  exits 1 with `not paired; CollectJumpingLibraryMetrics reads paired records only`
  (Picard: `Inappropriate call if not paired read`); an `MQ` tag that is not a number
  (`MQ:Z:sixty`) exits 1 with `MQ tag is not a number` (Picard: `Value for tag MQ is not
  Number`), one beyond the 32-bit range (`MQ:i:4000000000`) with `MQ tag is outside the
  32-bit integer range` (Picard: `not in Integer range`); a float `MQ` (`MQ:f:10.5`) is
  truncated toward zero in both, as `Number.intValue` does. A value that does not parse
  (`TAIL_LIMIT=ten`) or does not fit a Java `int` (`CHIMERA_KB_MIN=2147483648`) exits 2 on
  the verb and 1 on the Picard face, as every usage error does; Picard exits 1. Picard's
  `--help` says the chimera size is `2 times the mode`; its code takes the greater of
  `CHIMERA_KB_MIN` and the mode itself, and so does BAMmetrics. The tool reads each input
  twice (the mode pass, then the counts), so `jumping-library -`, `jumping-library
  <(cat in.bam)` and `I=/dev/stdin` are refused with a usage error (exit 2 on the verb, 1
  on the Picard face) where every other verb reads standard input; the verb's `--help`
  says so. A BAM cut inside a BGZF block exits 1 with `truncated BAM: the file ends
  inside a record or a block` and writes no file. Picard 3.5.0 exits 0 and writes an all-zero row when the cut falls
  inside the first block after the header block (`tests/data/insert_size.bam` cut at 120
  or 250 bytes, `jumping_bams.py` `main` cut at 1000), and throws `FileTruncatedException`
  (exit 1) when it falls in a later block (`main` cut at 60000 or at half its length).
- `FifoBuffer` copies standard input to standard output as Picard does and takes no
  `INPUT`, `OUTPUT`, `ASSUME_SORTED` or `GA4GH_CLIENT_SECRETS` (`Unrecognized option`, exit
  1, as in Picard); the `fifo-buffer` verb has no input argument, no `-o` and no
  `--format`. Where it differs:
  - `BUFFER_SIZE=0` and `IO_SIZE=0` exit 1 (2 on the verb) with `a size from 1 to
    2147483645 bytes is needed`. Picard 3.5.0 never ends on either once a byte arrives
    (`CircularByteBuffer.write` returns 0 for ever, `InputStream.read` of an empty array
    too); on an empty input `BUFFER_SIZE=0` exits 0 after an `ArithmeticException` on its
    output thread.
  - A negative size, `null`, and a `BUFFER_SIZE` above 2147483645 exit 1 in both: Picard
    with `NegativeArraySizeException`, `Can not set int field ... to null value` and
    `Requested array size exceeds VM limit`, BAMmetrics with its own line. A value that is
    no Java `int` carries Picard's `Problem constructing Integer from the string 'abc'.`
  - The first log line of `DEBUG_FREQUENCY` is printed before the first read and always
    reads `used 0`. Picard starts its log thread beside the copy, so its first line holds
    what the reader thread put by then (`used 81,920` in one run, `used 6` in another).
    Every later line is the bytes held at that second in both. The lines carry no
    timestamp (`INFO<TAB>FifoBuffer<TAB>Fifo buffer used 0 / 536,870,912 (0%).`), as the
    `CheckDuplicateMarking` lines. The counts and the percent are printed as the JDK
    prints them in an English locale; Picard follows the JVM's locale.
  - A reader that closes standard output ends the copy: exit 0, no message, and the
    writer of standard input sees its pipe close. Picard exits 0 too, after it reads the
    rest of its input and drops it (`PrintStream` hides the failed write).
  - Any other failed write (a full disk under `> file`) exits 1 with `standard output:
    <error>`. Picard writes through the same `PrintStream`, which reports no failed
    write, so by its source it exits 0 with a short output (not run on a full disk).
  - `BUFFER_SIZE` bytes are reserved and written only as the buffer fills: the ring uses
    a window of them, 64 KiB at first, doubled when the bytes held fill it, and an empty
    ring starts again at its first byte. The ring's resident memory is at most twice
    the most bytes ever held and at most `BUFFER_SIZE`. One read chunk and one write
    chunk add `IO_SIZE` bytes each, cut to `BUFFER_SIZE` (128 KiB by default;
    `IO_SIZE=1073741824 BUFFER_SIZE=10` peaks at 2.8 MiB, `IO_SIZE=1073741824
    BUFFER_SIZE=1073741824` at 1.76 GiB on an empty input). The total was 7 to 11 MiB
    for a 4 GiB copy to a reader that keeps up, 515 MiB with the default buffer full.
    Picard allocates `BUFFER_SIZE`
    bytes of heap at its start (630 to 646 MiB resident for the same copy), so it needs
    `-Xmx` above the buffer size.
  - `QUIET=false` prints no start and end lines (Picard's default for this tool is
    `QUIET=true`). The `fifo-buffer` verb prints one line Picard has not: `bammetrics
    chain runs its steps in one process and removes the pipe this buffer serves`; `-q`
    or `QUIET=true` drops it, and the Picard face never prints it.
  - `fifo-buffer` is no step of `bammetrics chain`: a chain has no pipe between its
    steps. `chain BAM + fifo-buffer` exits 2 before the first read
    (`FifoBuffer buffers the pipe between two commands and a chain has no pipe: it cannot
    be a step`). On a pipe into or out of a chain the verb works as on any pipe.
- `BuildBamIndex` writes the `.bai` Picard writes for the same BAM and takes Picard's
  options: `INPUT` and `OUTPUT` (`ASSUME_SORTED` and `GA4GH_CLIENT_SECRETS` exit 1 with
  `Unrecognized option`, as in Picard). What differs:
  - Without `OUTPUT` Picard 3.5.0 writes into the current directory under the file name
    of `INPUT` (`I=dir/x.bam` writes `./x.bai`, `I=dir/plain` writes `./plain.bai`). Its
    help says beside the BAM. The Picard face does what Picard does. The
    `build-bam-index` verb and `build_bam_index()` write beside the BAM (`dir/x.bai`),
    where htsjdk and samtools look for an index. The verb on standard input and the
    function on a pipe need an output name.
  - Records are not validated: `VALIDATION_STRINGENCY` is accepted and ignored, as in
    every tool. Picard at its default `STRICT` refuses a BAM with a record that has a
    reference and no position, a mapped record without a CIGAR, a record placed on a
    reference of length 0, or a supplementary flag on an unmapped read (the foundation
    corpus). BAMmetrics writes the index Picard
    writes under `VALIDATION_STRINGENCY=SILENT`. Both fail where the indexer fails: a
    reference out of order (`Unexpected reference 0 when constructing index for 1`), an
    alignment that ends past position 2^29 (`Read position too high for BAI bin
    indexing.`), a record that starts in a 16384-base window past the end of its
    reference (Picard: `ArrayIndexOutOfBoundsException`), a reference the header lacks,
    a position without a reference, a truncated file.
  - A failed run writes nothing and keeps an earlier `OUTPUT`: the index is written
    under a temporary name and renamed. Picard leaves an empty `OUTPUT`.
  - htsjdk reads an empty BGZF block in the middle of a file as its end. Picard indexes
    the records before it and exits 0 (101 of 300 in `index_bams.py`). BAMmetrics
    indexes every record, and samtools reads all 300 through that index. The offset
    before the first record after the empty block is the block that holds the record.
  - `OUTPUT` naming `INPUT`, by name or by a hard link, is refused. Picard has no such
    check.
  - A CRAM is refused by name (`a .bai indexes a BAM and this is a CRAM, whose index is
    a .crai`). Picard says `Input file must be bam file, not sam file.` for a SAM and a
    CRAM alike. A SAM exits 1 with `not a BAM or CRAM file`.
  - The verb takes `--format picard` only: an index has one form. `build-bam-index` is
    no step of `bammetrics chain`: `write --index` writes the index of the BAM a chain
    writes, and the step exits 2 naming it.
  - `CREATE_MD5_FILE=true` writes no digest of the index, in either tool.
  - A reference of length 0 (`@SQ LN:0`) is indexed, as in Picard. `BuildBamIndex` and
    `CollectIndexDepthMetrics` are the tools that read such a header. Every other tool
    reads the header through noodles, which holds no length 0, and exits 1 (`not a BAM or
    CRAM file (the header could not be read: invalid record)`); `ViewSam` on
    `tests/data/index_depth.bam` is the concordance case (`test_view_sam.py`).
  - A record whose `block_size` claims more bytes than the file holds is a `truncated
    BAM` (exit 1). Picard says `Invalid record length` for a size htsjdk reads as
    negative.

## Charts

`QualityScoreDistribution`, `MeanQualityByCycle` and `CollectBaseDistributionByCycle`
take `CHART` (`CHART_OUTPUT`) and write no PDF. Picard runs `Rscript` to draw it and needs
R installed; the harness gives Picard a no-op `Rscript` (`tests/concordance/run_picard.py`),
so neither tool writes a PDF there and the text files are identical.

## Python

`quality_score_distribution()` and `mean_quality_by_cycle()` return the histogram table,
one dict per key with the key column and each value column, because Picard's file has no
metrics class. A value column only printed when non-empty (`COUNT_OF_OQ`,
`MEAN_ORIGINAL_QUALITY`) is absent from the dicts in the same cases. The other registry
functions return the metrics rows. `output=` writes the file Picard writes to `OUTPUT`, or
to `METRICS_FILE` for `collect_duplicate_metrics()`. `collect_gc_bias_metrics()` returns
the detail rows and writes the summary only with `summary_output=`.
`collect_multiple_metrics()` needs `output=` (the prefix) and returns one dict per file
written, with `file` and `rows`; so do `collect_variant_calling_metrics()`,
`accumulate_variant_calling_metrics()` (a list of prefixes) and `genotype_concordance()`.
`genotype_concordance(truth_vcf, call_vcf, ...)` takes its two VCFs by position (a tool
without `INPUT` fills its own value options in declaration order from the positional
arguments) or as `truth_vcf=` and `call_vcf=`. A double Picard prints as `?` (NaN,
`HET_SPECIFICITY`, a ratio over zero) is `float("nan")` in the dicts.
`create_sequence_dictionary(reference, ...)` returns one dict per `@SQ` line (`name`,
`length`, `md5`, `assembly`, `uri`, `species`, `alternate_names`) and writes the `.dict`
only with `output=`. `bam_index_stats(bam)` returns one dict per reference of the header
(`reference`, `length`, `aligned`, `unaligned`, all but the name `int`; the stub types it
as the `TypedDict` `_BamIndexRow`, so a checker knows each key's type) and a last dict
`reference="*"` whose `unaligned` is the `NoCoordinateCount`; it takes no `output=`
(`ValueError`, as Picard has no `OUTPUT`) and reads a CRAM with `reference_sequence=`.
`build_bam_index(bam, output=None)` writes the `.bai` (beside the BAM without `output=`)
and returns those rows for the index it wrote, with the counts as they are (no cast to a
Java `int`).

`check_duplicate_marking(bam, mode=..., output=...)` returns one dict per record whose
duplicate flag differs from the first record of its queryname (`read_name`, `contig`,
`start`; `contig` is `None` for an unmapped record; `read_name` decoded byte by byte, as
Picard prints it), in the order Picard logs them. An
empty list means every queryname agrees; the exit code 1 of the command line is not an
exception, as `compare_metrics` returns differences without raising. `output=` writes the
names file.

`compare_metrics([a, b], ...)` returns one dict per line Picard logs as a difference:
`KEY`, `METRIC`, `VALUE1` and `VALUE2` (typed as the metric's field) for a value
difference, `None` there for a row-count, column, missing-key or histogram line, and
`DIFFERENCE` with the whole line for every one. An empty list means equal, except with
`ignore_histogram_differences=True`, where the one line `Metrics Histograms differ, but
the 'IGNORE_HISTOGRAM_DIFFERENCES' flag is set.` comes with files that are equal.
`output=` writes Picard's `OUTPUT` text and `output_table=` its table.

`fifo_buffer()` raises `UsageError` after it checks its keywords. `FifoBuffer` copies the
standard input of a command to its standard output; a Python call has no pipe to buffer
and no row to return, and copying file descriptor 0 to 1 under the interpreter would pass
by `sys.stdin` and `sys.stdout`. The message names the command: `bammetrics fifo-buffer`.
Every registry function that reads a BAM takes a CRAM with `reference_sequence=`, which the
stub lists for every such tool and for no other (a BED, VCF or metrics-file input has no
CRAM to decode). The older functions `alignment_summary()`, `hs_metrics()`, `collect()`,
`insert_size()` and `quality_yield()` decode a CRAM with their `reference`.

## Inputs

- A non-ASCII `@RG` field (`LB:Ünï35257`) is read as UTF-8 and written back unchanged.
  htsjdk reads the BAM header text byte by byte as Latin-1, so Picard prints
  `ÃnÃ¯35257` and orders libraries by the hash of that string. Every tool with library or
  sample rows differs on such a header (`CollectSequencingArtifactMetrics`,
  `CollectAlignmentSummaryMetrics LEVEL=LIBRARY`); ASCII names match.
- CRAM (3.0 and 3.1) is read by every tool that reads a BAM, with `R=` the FASTA it was
  written with. A file is a CRAM when its first four bytes are `CRAM`, whatever its name.
  CRAM 2.1 fails with `CRAM 2.1 is not supported (3.0 and 3.1 are)`; Picard reads it. Any
  other version fails in both tools (Picard: `CRAM version 4.1 is not supported`).
  The records reach the tools in file order exactly as the BAM of the same data gives them;
  `test_cram.py` checks every tool against Picard on the CRAMs of t1, the foundation corpus
  and the exome slice, and against BAMmetrics on the BAMs. The reference bases are upper
  cased, as htsjdk's `ReferenceSource` gives them. On a tool whose metrics read no
  reference, `R=` decodes the CRAM and no `ignoring R=` note is written; nor for an input
  on a pipe or `/dev/stdin`, whose format is known only once the pass reads it.
- The template length of a mate pair stored attached (no TLEN in the file) is rebuilt as
  htsjdk's `computeInsertSize` rebuilds it: 0 across references or with an unmapped mate,
  otherwise the span of both reads, positive on the read that starts first and, at equal
  starts, on the first of pair. noodles-cram 0.102 gives the plus sign to the read that
  comes first in the file; `vendor/noodles-cram` carries the change (`vendor/README.md`). An
  unmapped CRAM record has mapping quality 0, as htsjdk gives it (noodles leaves 255).
- An input whose records return to an earlier contig (queryname-sorted, or unsorted) with
  `R=` fails in Picard (`SAMException: Requesting earlier reference sequence: 0 < 1`: Picard
  walks the reference in file order) and runs in BAMmetrics, which reads no reference for
  these tools on a BAM and decodes a CRAM container by container. A BAM given `R=` shows the
  same difference; a CRAM needs `R=`, so it always does. `CollectAlignmentSummaryMetrics`
  and `CollectWgsMetrics` fail on such input in both tools.
- BAMmetrics never opens a `.crai`; the whole file is read in order. Picard 3.5.0 (htsjdk
  4) opens the `.crai` beside the CRAM and fails on some: on NA12878.final.cram (1000
  Genomes high coverage, GRCh38) it throws `Attempt to create a bai entry for an unmapped
  slice with unexpected alignment start (0) or span (150) values` before the first record.
  Without the `.crai` beside it, Picard and BAMmetrics agree on that file
  (`CollectQualityYieldMetrics STOP_AFTER=5000000`, every cell).
- The reference for a CRAM is checked where htsjdk checks it: per slice, by the slice's
  MD5, when the slice needs bases. A FASTA whose `@SQ` lengths differ from the CRAM header
  still decodes the slices it matches, as in Picard.
- `R=` needs a `.fai` next to the FASTA. Picard needs a `.dict`. BAMmetrics checks the
  BAM `@SQ` lines against the `.fai` (names, lengths, order); Picard checks them against
  the dictionary.
- BED interval files are read for `CollectHsMetrics` and `CollectTargetedPcrMetrics`, converted the way
  `BedToIntervalList` would, with the BAM header as dictionary. Picard 3.5.0 rejects a
  BED file with `Interval list file must contain header`. The harness gives Picard the
  matching interval lists for this case (`t1_bed_ref`,
  `test_bed_intervals_are_read_by_bammetrics_only`); the outputs are identical.
- The VCF tools (`CollectVariantCallingMetrics`, `GenotypeConcordance`) read a plain or
  BGZF-compressed VCF (detected by the gzip magic bytes, whatever the extension) from start
  to end and never open an index. Picard's `CollectVariantCallingMetrics` queries `INPUT`
  through its index for every contig of the header dictionary, so a `.vcf` without a
  `.idx`, or a `.vcf.gz` without a `.tbi`, fails there with `An index is required`; the
  dbSNP file needs an index there only with `TARGET_INTERVALS`. BAMmetrics writes the files
  the indexed run writes (`test_variant_calling_metrics_reads_an_unindexed_input`,
  `test_target_intervals_need_an_indexed_dbsnp`). The records visited are the same: a
  record on a contig the header lacks is skipped on both sides, and with
  `TARGET_INTERVALS` only records overlapping a `uniqued` interval count. `GenotypeConcordance`
  checks the index files exist when Picard does (`USE_VCF_INDEX`, `INTERVALS`) and then
  reads the files whole, so a sorted file gives Picard's order. Both VCF headers need
  `##contig` lines: Picard builds its contig order from them and fails with a
  `NullPointerException` without; BAMmetrics exits 1 naming the file.
- `CollectInsertSizeMetrics` has no reference argument, so it reads none.
- `CollectWgsMetrics`, `CollectRawWgsMetrics` and `CollectWgsMetricsWithNonZeroCoverage`
  read `R=` through its `.fai`; Picard also needs the `.dict` next to it. `INTERVALS` takes
  an interval list, or a BED file converted as `BedToIntervalList` would with the BAM header
  as dictionary; Picard 3.5.0 rejects the BED (`test_bed_intervals_are_read_by_bammetrics_only`
  gives Picard the converted list and the outputs are identical).
- `CollectOxoGMetrics` reads `R=` through its `.fai` and takes a BED as `INTERVALS` in the
  same way; Picard 3.5.0 rejects the BED (`test_bed_intervals_are_read_by_bammetrics_only`
  in `test_oxog_metrics.py`).
- `CollectOxoGMetrics` exits 1 when the `.fai` of `R=` differs from the BAM `@SQ` lines.
  Picard 3.5.0 checks no dictionary there: a FASTA whose `chr1` has 10 bases against a
  100000-base `chr1` in the header, or one holding only a contig `other`, exits 0 in
  Picard with every row zero. The foundation corpus FASTA against `oxog_bams.py` input
  exits 1 in both (`test_reference_contigs_must_match_the_header`).
- An interval list (a file named `*.interval_list`, or starting with `@`) without `@SQ`
  lines exits 1 in every tool that takes intervals, as in Picard. Any other headerless
  file is read as BED.
- `CollectOxoGMetrics` `DB_SNP` is read by the VCF reader of the VCF tools, which differs
  from htsjdk on three inputs. A record at `POS` 0 exits 1 (`missing position`); Picard
  completes. An `ALT` equal to `REF` is read; Picard exits 1 (`Duplicate allele added to
  VariantContext`). A plain gzip file (from `gzip`, not `bgzip`) exits 1 (`failed to fill
  whole buffer`); Picard reads it.
- An `@RG` line with an empty `SM:` or `LB:` value exits 1 in every tool (`invalid
  record`): the noodles header reader rejects an empty field. Picard reads the field as
  missing (`CollectOxoGMetrics` writes `UnknownSample` or `UnknownLibrary`). A value of
  one space reads the same in both.
- SAM text input exits 1 in every tool (`failed to fill whole buffer`). Picard reads it.
  BAM and CRAM are read.
- `BedToIntervalList` `SD=` takes a `.dict`, a BAM or SAM header, an interval list, or a
  FASTA with a `.dict` next to it, as Picard does; without the `.dict` it falls back to the
  `.fai` and writes `SN` and `LN` only, where Picard fails. A VCF is not read.
- `CollectGcBiasMetrics` scans every contig of the FASTA for its window table, as Picard
  does; with `@SQ` lines in the BAM the FASTA must list the same contigs.
- `CollectRnaSeqMetrics` `REF_FLAT` is read against the BAM header's `@SQ` lines, as
  Picard reads it against the dictionary: a line on a contig the header lacks is dropped.
  A line whose tab-separated field count is not 11 exits 1 naming the line; Picard takes
  the first line's count, pads a later shorter line with nulls and fails on the null exon
  list (`NullPointerException`), or fails every later longer line (`Unexpected number of
  elements`); both tools write no file. `RIBOSOMAL_INTERVALS` takes an interval list, or a
  BED converted as `BedToIntervalList` would with the BAM header as dictionary, which
  Picard rejects (`test_rna_bed_ribosomal_intervals_are_read_by_bammetrics_only` gives
  Picard the interval list and the outputs are identical). An interval list of another
  dictionary exits 1 in both tools.
- `CreateSequenceDictionary` reads the FASTA from start to end and opens neither its
  `.fai` nor a `.dict` beside it. Picard 3.5.0 reads through the index when there is a
  `.fai` (and a `.gzi` for bgzip) and `TRUNCATE_NAMES_AT_WHITESPACE=true`, so a stale
  `.fai` changes its names and lengths. It also stops each sequence at the length a
  `.dict` beside the FASTA gives: with `O=` naming another file and a stale `LN:5` in
  that `.dict`, Picard writes `LN:5` for a 12-base sequence and the MD5 of 5 bases.
  With a current `.fai` and no `.dict` both read the same bases (`test_options` on
  `indexed` and `bgzip_indexed`). Further sidecar cases, each exit 0 in Picard:
  - An empty `.fai` gives Picard a dictionary of `@HD` alone; BAMmetrics writes every
    sequence.
  - A `.fai` that lists fewer sequences than the FASTA drops the others in Picard.
  - The `.dict` beside the FASTA cuts each sequence to its `LN` whatever names it holds: a
    `.dict` of `SN:z LN:2` cuts sequence `a` to `LN:2`.
  - A corrupt `.fai` fails Picard after it has written `@HD`.
  - `samtools faidx` leaves a byte `0xA0` inside a sequence line out of the length, so
    with that `.fai` Picard writes `LN:4` for `AC\xA0GT`. BAMmetrics counts it as a base
    (`LN:5`), as Picard does without a `.fai`.
- `CreateSequenceDictionary` `R=` takes a file name. Picard 3.5.0 also takes a `file://`
  URI there (`PicardHtsPath`) and writes the same `UR` as for the plain path; BAMmetrics
  exits 1 (`No such file or directory`). `ALT_NAMES=file://...` fails in both tools.
- `--arguments_file FILE` (Picard's options read from a file) is not read: every tool
  exits 1 with `option arguments_file is not implemented`.

- `CompareMetrics` reads a class only from `crates/core/picard_fields.tsv`: the 65
  `MetricBase` classes and 2 `Header` classes in `picard.jar` 3.5.0. A metrics class from
  another jar (GATK, a user class) is `Could not locate class` here; Picard reads it when
  it is on its class path. A class that loads in Java but is not a metrics class
  (`java.lang.String`, the program class `picard.analysis.CollectInsertSizeMetrics`) is
  `Could not locate class` here and `Could not get field with name ...` in Picard; both
  exit 1. The two `Iso8601Date` fields (`AUTOCALL_DATE` and `IMAGING_DATE` of
  `ArraysVariantCallingDetailMetrics`) are compared as their text.
- `CompareMetrics` options parse as every BAMmetrics tool's do. A single-valued option
  given twice (`O`, `OUTPUT_TABLE`, `IHD`, `VERBOSITY`, `R`) keeps the last value; Picard
  refuses it. A boolean takes `true` or `false` in any case, and anything else exits 1
  naming the option; Picard's parser reads any other text as false, so `IHD=yes` compares
  histograms there. A mix of `-I a` and `I=b` is read; Picard refuses the mix. The common options
  BAMmetrics ignores are not checked: `COMPRESSION_LEVEL=99`, `MAX_RECORDS_IN_RAM=abc` and
  `VALIDATION_STRINGENCY=LOUD` exit 0 here and 1 in Picard. `GA4GH_CLIENT_SECRETS` is
  `Unrecognized option` here, as in Picard 3.5.0, for every tool. `-h` and `--help` print the
  BAMmetrics help and exit 0, where Picard prints its usage and exits 1; `--version` and
  `--arguments_file` are not read.
- `CompareMetrics` on the Picard face and `compare_metrics()` in Python write `OUTPUT` and
  `OUTPUT_TABLE` even when one names an `INPUT`, as Picard does, so the input is replaced.
  The `compare-metrics` verb refuses both (exit 2), and refuses `-o` and `--output-table`
  naming one file.

## Validation

- BAMmetrics does not validate the records of a BAM or a CRAM. Where Picard's STRICT
  validation aborts, for example on a read that runs off the end of a contig, BAMmetrics
  writes metrics. `AddOATag` writes its `OUTPUT` the same way: Picard at `STRICT` refuses
  an unmapped placed read with MAPQ 37, or a CIGAR whose length differs from `SEQ`. The
  `t0_asm` and `t0_hs` cases run Picard with `VALIDATION_STRINGENCY=SILENT` for this
  reason. SAM text is validated as htsjdk
  validates it (section SAM text).
- A non-string `OQ` tag returns a malformed-record error in every tool that reads `OQ`.
  htsjdk throws `ClassCastException`.
- `QualityScoreDistribution` on a read whose `OQ` is shorter than its `QUAL`, or with a
  quality above 127, exits 1 and writes no file. Picard throws an index error
  (`t0_qy` has such a read; the `oq_short` case checks both tools fail). The other tools
  read `OQ` at its own length and match Picard on that input.

## Numbers

- `format_double` follows htsjdk `FormatUtil` exactly, including its rounding of the
  shortest round-trip digits and ties by exact binary value. 200000 random doubles match
  the jar. Rust's `{:.6}` would differ in about 1% of values. A double exactly on a
  7th-decimal tie rounds down (`RoundingMode.HALF_DOWN`): Picard prints 123/128 as
  `0.960937`. Up to 0.3.0 BAMmetrics rounded that case half-even (`0.960938`); random
  doubles never hit it, the `mix` alignment-summary cases did (`PCT_PF_READS`).
- `HS_LIBRARY_SIZE`, `ESTIMATED_LIBRARY_SIZE` and the `CollectDuplicateMetrics` ROI
  histogram use Rust `f64::exp`. Java uses `Math.exp`. A last-ulp difference could
  move a truncated library size by 1 in rare cases. None showed up on the corpus.
- `HET_SNP_SENSITIVITY` draws from a port of `java.util.Random(51)`, the stream Picard uses.
  It costs a fixed 0.7 s per `CollectHsMetrics` run.
- A one-pair orientation prints SD `?` in both tools. The Python attribute is NaN.
- `t2` carries 2% adapter read-through but PCT_ADAPTER is 0 in Picard and BAMmetrics.
  `AdapterUtility` matches read starts only. The `mix` BAM of
  `tests/concordance/asm_bams.py` has adapter dimers (unmapped, and MAPQ 0 forward and
  reverse reads that start with adapter); there PCT_ADAPTER is non-zero in both tools and
  matches.

## Picard behaviour reproduced

`CollectAlignmentSummaryMetrics` output that looks wrong but is Picard 3.5.0's, copied on
purpose and checked by the concordance cases in `tests/concordance/test_alignment_summary.py`:

- With `IS_BISULFITE_SEQUENCED=true` the conversion test reads the reference at the read
  offset counted from the contig start (`refBases[readBaseIndex]` in
  `AlignmentSummaryMetricsCollector.collectQualityData`), not the aligned reference base.
  A read T counts as converted when the contig base at that offset is C (A on G for a
  reverse read). Using the aligned base changes `PF_MISMATCH_RATE` and `PF_HQ_ERROR_RATE`
  in every bisulfite case (0.040651 against 0.043826 on the `mix` `ALL_READS`
  FIRST_OF_PAIR row).
- At `SAMPLE`, `LIBRARY` and `READ_GROUP` level the first `@RG` line without `SM`, `LB` or
  `PU` makes a unit that no record reaches, printed as an all-zero `UNPAIRED` row with that
  line's labels. The records of such groups go to the `unknown` unit after it. t1 to t3 at
  `READ_GROUP` level show it (`UNPAIRED 0 ... SYN1 libA`, then `unknown unknown unknown`).

`MeanQualityByCycle`, `CollectBaseDistributionByCycle`, `QualityScoreDistribution`,
`CollectDuplicateMetrics` and `AccumulateQualityYieldMetrics` output reproduced from Picard
3.5.0, each checked by a case in `tests/concordance/test_read_level.py`:

- The `MeanQualityByCycle` and `QualityScoreDistribution` files have no `## METRICS CLASS`
  block: the header lines, two blank lines, the histogram, a blank line. A file with no
  bin at all (an empty BAM) is the header lines and three blank lines. A
  `CollectBaseDistributionByCycle` file without rows has the same shape.
- `MeanQualityByCycle` prints second-of-pair cycles after the last first-of-pair cycle
  whose quality sum is positive. A first-of-pair cycle where every quality is 0 is left
  out and every second-of-pair cycle moves down by one (`q0_cycle`). The `OQ` column is
  laid out on its own, so the two columns can shift by different amounts and a cycle
  missing from one column prints 0 there.
- Unpaired reads, including one with the second-of-pair flag but not the paired flag,
  count as first of pair. Reverse-strand reads count from their last base.
- `CollectDuplicateMetrics` writes a row for every `@RG` library, all zeros when no
  record reaches it, and `Unknown Library` for groups without `LB`, records without `RG`
  and records naming a group missing from the header. Rows are in name order. With
  exactly one library and a library size it adds the ROI histogram (`java.lang.Double`
  keys `1.0` to `100.0`); when every pair is a duplicate the size is 0 and every ROI value
  prints `?`.
- `AccumulateQualityYieldMetrics` adds the yields as printed (already divided by 20) and
  writes no header lines: the file starts with a blank line.

`CollectGcBiasMetrics` and `EstimateLibraryComplexity` output reproduced from Picard 3.5.0,
each checked by a case in `tests/concordance/test_gc_bias.py` or
`test_library_complexity.py`:

- The GC window table skips the first and the last window of every contig (the scan runs
  from offset 1 up to, not including, `length - SCAN_WINDOW_SIZE`), and a read whose window
  starts past the scanned range, or on a contig shorter than the window, lands in GC bin
  0 because the per-contig table is a zeroed array there (`window_7000`, `window_70000`).
  A window with 5 or more `N` has no bin. The base entering a window tests `N` by exact
  byte and the base leaving it by IUPAC mask, as the two branches of
  `GcBiasUtils.calculateGc` do.
- `ACCUMULATION_LEVEL` prints `All Reads`, `Sample`, `Library` or `Read Group`, and only
  that level's column is filled (`LIBRARY` rows have an empty `SAMPLE`). A unit with no
  aligned read has no row. Secondary, supplementary, duplicate and QC-fail records count;
  `UNIQUE` rows leave out duplicate-flagged ones. `TOTAL_CLUSTERS` counts unpaired and
  first-of-pair records, mapped or not.
- `EstimateLibraryComplexity` sets a pair's read group, and so its library, only when the
  read name yields a tile and coordinates: a plain read name, a 6-field name, or
  `READ_NAME_REGEX=null` sends every pair to `Unknown` (`plain_names`, `regex_null`). A name
  seen a third time starts a new pair, and the pair taken out of the pending map is lost
  unless that record completes it (`illumina` has both orders). `MAX_GROUP_RATIO` compares
  the group size with the ratio times `max(1, pairs / 4^(2 * MIN_IDENTICAL_BASES))`, so on
  a small input any group larger than the ratio is skipped (`group_ratio_1`).
  `MAX_OPTICAL_DUPLICATE_SET_SIZE=-1` turns optical detection off rather than the limit,
  because Picard's constructor stores the value as given (`set_size_minus_1`).

`CollectWgsMetrics`, `CollectRawWgsMetrics` and `CollectWgsMetricsWithNonZeroCoverage`
output reproduced from Picard 3.5.0, each checked by a case in
`tests/concordance/test_wgs_metrics.py`:

- The coverage histogram has a bin for every depth from 0 to `COVERAGE_CAP`, zero counts
  included (100,001 lines for `CollectRawWgsMetrics`), and the base-quality histogram one
  for every quality 0 to 126; the key column is `coverage` for both.
- `LOCUS_ACCUMULATION_CAP` below `COVERAGE_CAP` is raised to it. At the cap, a record is
  dropped when the first pending locus already holds that many bases (`locus_cap_2`,
  `locus_cap_5`); the dropped record counts nowhere. The fast algorithm has no such cap.
- `STOP_AFTER` counts loci whose reference base is not `N`, and the `PCT_EXC_*` columns of
  a stopped run reflect the records htsjdk had read by then: one passing record beyond the
  one that forced the locus out (`stop_after_1765`, `fast_stop_after_1765`).
- `COUNT_UNPAIRED=false` (the default) excludes unpaired records and records whose mate is
  unmapped, their aligned bases under `PCT_EXC_UNPAIRED`. The filter order is adapter,
  MAPQ, duplicate, pair: a base is charged to the first filter that rejects its record.
- A BAM without a base above quality 2 prints `HET_SNP_SENSITIVITY` 0 and `HET_SNP_Q` 0:
  the normalised quality histogram is NaN, Java's `MathUtil.max` keeps the NaN, and every
  draw of the sampler is rejected 600 times and returns 0 (`t0_asm_empty`, `rl_empty`).
- With `USE_FAST_ALGORITHM=true` a read overlaps its mate at a base when any open block of
  the same name reaches that base with quality at or above `MINIMUM_BASE_QUALITY`, whatever
  that base is; the default algorithm excludes the later record's base when the earlier
  one passed every base check. `READ_LENGTH` sizes the fast collector's counter window
  (`READ_LENGTH * 2000` loci), which slides forward only when fewer than `READ_LENGTH`
  loci are left in it, so a read longer than `READ_LENGTH` that starts near the end of the
  window is an index error in both tools (`test_fast_algorithm_window_too_small_fails`,
  `READ_LENGTH` 0, 1 and 2 against 150-base reads). A counted read running past its
  contig is one too (`test_fast_algorithm_on_a_read_past_the_contig_end`, `COUNT_UNPAIRED=true`
  on `t0_asm`), where the default algorithm drops the loci past the contig.
- `CollectWgsMetricsWithNonZeroCoverage` computes its `NON_ZERO_REGIONS` row after
  clearing the zero-depth bin of the high-quality and unfiltered depth histograms, so the
  `PCT_EXC_*` columns repeat and `HET_SNP_*` differ; `count_NON_ZERO_REGIONS` starts at
  depth 1.
- `CollectWgsMetricsWithNonZeroCoverage` with `USE_FAST_ALGORITHM=true` fails in Picard
  3.5.0 at the first non-N locus that holds an alignment event: the tool keeps its own
  `WgsMetricsCollector` whatever the flag says, `doWork` still reads with the
  `EdgeReadIterator`, and the collector's `addInfo` casts each `EdgingRecordAndOffset` to
  `SamLocusIterator.RecordAndOffset` (`ClassCastException`, no file). BAMmetrics exits 1
  and writes no file at the same locus (`test_non_zero_fast_algorithm_fails_in_both`, 6
  cases). A BAM in which no record reaches a locus completes in both tools with every depth
  0 (`test_non_zero_fast_algorithm_on_an_empty_bam`, `rl_empty` and `asm_empty`).

`CollectOxoGMetrics` output reproduced from Picard 3.5.0, each checked by a case in
`tests/concordance/test_oxog_metrics.py`:

- Rows come out in the `HashMap` order of the context strings, each context's libraries
  in `HashSet` order. `SAMPLE_ALIAS` is every `@RG` sample joined with commas in
  `HashSet` order (`S3,UnknownSample,S1,S2` on `ox_damage`), the same on every row. A
  read group without `LB` or `SM` is `UnknownLibrary` or `UnknownSample`. A `CONTEXTS`
  value given twice makes one row.
- The insert size filter exists unless `MINIMUM_INSERT_SIZE` and `MAXIMUM_INSERT_SIZE`
  are both 0, and while it exists it drops every unpaired record. Supplementary records
  are counted; secondary and duplicate records are not. Non-PF records count at the
  default `INCLUDE_NON_PF_READS=true`.
- A context is the upper-cased reference around the site, reverse-complemented at a G,
  so a context holding N or an IUPAC code matches a `CONTEXTS` value that names it
  (`NCA`, `RCG`); a lower-case value never matches and prints a row of zeros. Sites
  within `CONTEXT_SIZE` bases of a contig end are skipped.
- `STOP_AFTER` counts every C or G locus whose context is reported, with or without a
  counted base, and stops at the first when it is 0 or less (`stop_after_0`,
  `stop_after_negative`).
- `DB_SNP` skips every position from the start to the end of every record, whatever its
  type or filter. Its `##contig` lines must match the BAM's; a VCF without them is not
  compared, and a record on a contig the BAM lacks fails in both tools.
- A row without counted bases prints `OXIDATION_ERROR_RATE` `?` (1 / 0) and
  `OXIDATION_Q` `-?`, and the four `*_REF_OXO_*` columns `?` (0 / 0, which Java's
  `Math.max` keeps). A reference-bias rate at its 1e-10 floor prints `0`, its Q `100`.
- A base that passes `MINIMUM_QUALITY_SCORE` on a record without a header read group
  fails the run in both tools (Picard: `NullPointerException`); a base under the
  threshold is skipped before the read group is looked up, so such a record at quality
  2 passes at the default and fails at `Q=2` (`ox_rg_free_low_quality`). A header without
  `@RG` fails in both (`This analysis requires a read group entry in the alignment file
  header`), so does a header sort order other than none, `unsorted` or `coordinate`.
- With `USE_OQ=true` an `OQ` tag shorter than the read fails only when a base past its
  end is reached at a counted site, as Picard's index error does.

`CollectRnaSeqMetrics` output reproduced from Picard 3.5.0, each checked by a case in
`tests/concordance/test_rna_seq_metrics.py`:

- `PF_BASES` adds the base count of every record that is not QC-failed or secondary,
  unmapped and supplementary ones included; every aligned base of every mapped primary
  record is classified, duplicate-flagged and MAPQ 0 records included. `IGNORED_READS`
  counts mapped primary records on an `IGNORE_SEQUENCE` contig, supplementary ones too.
- The rRNA test measures the fragment: `|TLEN|` bases from the lower of the two starts for
  a pair mapped on one contig, the alignment for an unpaired read, nothing for a pair with
  an unmapped or cross-contig mate. The longest single interval overlap over the fragment
  length at or above `RRNA_FRAGMENT_PERCENTAGE` makes every aligned base ribosomal and the
  record counts nowhere else (`pct_0.5`, `pct_0.3`, `pct_0`, `pct_1`); a `TLEN` of 0 gives
  a 0-length fragment and NaN, never ribosomal (`tlen0` pairs). Without
  `RIBOSOMAL_INTERVALS`, `RIBOSOMAL_BASES` and `PCT_RIBOSOMAL_BASES` print empty.
- A base takes the strongest function over every transcript of every overlapping gene
  (coding over UTR over intronic over intergenic); a non-coding transcript is all UTR.
  Strand and template columns count a non-supplementary record with a coding or UTR base
  over exactly one gene (`two` pairs over GB and GC count in no strand column); the
  template of a first-of-pair or unpaired record is R1, R2 or unexplained by FR
  orientation and enclosure in the gene, with the mate end from `MC` or, without it,
  the read length (`drop_mate_cigar` pairs).
- Transcript coverage counts every exonic base of every alignment block except the
  block's last: `addCoverageCounts(start, end, coverage)` runs to `end` exclusive and
  the collector passes the block's last base as `end`. A one-base block adds nothing.
- The coverage columns use, per gene with any coverage, the transcript of the highest
  mean among those at least `max(MINIMUM_LENGTH, END_BIAS_BASES)` long with a mean of at
  least 1, ties to the first in `HashMap` order of transcript names, then those whose
  mean reaches the 1001st-highest value. The CV is `sqrt(mean of squares - mean^2) /
  mean` (NaN, printed `?`, when rounding makes the difference negative), the end biases
  divide the first and last `END_BIAS_BASES` means by the mean, their ratio is 0 when the
  3' mean is within 1e-6 of 0, and the medians are over `Histogram<Double>` bins with NaN
  last. Each histogram bin sums `(mean of the bases within 0.5% of the position) / mean /
  transcript count` over the picked transcripts in the iteration order of Picard's
  `HashMap<Transcript, int[]>` (`Transcript.hashCode`, through
  `java::hash_map_order_by_hash`); a different summation order could move the last
  digit of a bin. A unit with no picked transcript adds an empty histogram, which the
  file leaves out, and prints the four medians as 0.
- The refFlat reader groups lines by gene name and drops a whole gene whose lines
  disagree on strand or chromosome, repeat a transcript name, list an exon count that is
  not the number of starts or ends, hold an exon of zero or negative extent or two exons
  that overlap (`GH`, `GI` in `rna_bams.py`). A second gene with the span and strand of
  an earlier one is dropped (the detector's tree merges equal spans and `Gene.equals` is
  the span plus the strand); genes are added in `HashMap` order of their names.
- Rows and histogram columns follow the accumulation levels of `levels.rs`; the column
  prefix is the platform unit, else the library, else the sample, else `All_Reads`.

`CollectVariantCallingMetrics` output reproduced from Picard 3.5.0, each checked by a case
in `tests/concordance/test_variant_tools.py`:

- The detail rows come out in Java `HashMap` order of the sample names (`java.rs`): Picard
  keeps them in a `DefaultingMap` and regroups them with `Collectors.groupingBy` when it
  merges its thread results, even at `THREAD_COUNT=1`.
- `PCT_DBSNP` and `PCT_DBSNP_INDELS` divide in `float` (`6/11` prints `0.545455` from both
  precisions, but a count pair whose quotient sits near a sixth-decimal tie can print one
  unit apart from a double division); the other ratios divide in `double`. `DBSNP_TITV`,
  `NOVEL_TITV`, `DBSNP_INS_DEL_RATIO` and `NOVEL_INS_DEL_RATIO` stay `0` over a zero
  denominator; `PCT_DBSNP`, `SNP_REFERENCE_BIAS`, `HET_HOMVAR_RATIO` and
  `PCT_GQ0_VARIANTS` print `?` there. `TOTAL_MULTIALLELIC_SNPS`, `NUM_IN_DB_SNP_MULTIALLELIC`,
  `TOTAL_COMPLEX_INDELS` and `NUM_IN_DB_SNP_COMPLEX_INDELS` are doubles in Picard and
  print as integers.
- A record counts when its allele list holds an alternate and some genotype is not
  hom-ref, so a sites-only VCF and an all-no-call site differ: the first counts nothing
  (no genotype at all passes `allMatch`), the second counts for the summary. A filtered
  record adds only to `FILTERED_SNPS` (any SNP, multiallelic included) or
  `FILTERED_INDELS` (any indel, complex included). An MNP, symbolic or mixed record falls
  in no bucket but still counts in `NUM_SINGLETONS` when exactly one sample is het and no
  other sample carries a variant allele. dbSNP membership is by contig and start in two
  bit sets (SNP records set the SNP bits, indel records the indel bits, each from the
  record's start to its end), so a call inside the span of a dbSNP deletion is in dbSNP
  and a dbSNP SNP at an indel's position is not; a filtered dbSNP record sets its bits
  too. The reference bias adds `AD[0]` and `AD[1]` of every het genotype at a biallelic
  unfiltered SNP (an `AD` with a non-integer is null and skipped). A sample's detail row
  sees a record only when its genotype is not hom-ref, skips its no-calls for every
  column but `TOTAL_GQ0_VARIANTS`, which counts a `GQ` of 0 on a no-call too; `GQ` is read
  as a double and rounded (`20.5` is 21). `GVCF_INPUT` cuts each record to its one
  sample's called alleles first, so a `<NON_REF>` record with a hom-ref genotype is not a
  variant and `A>G,<NON_REF>` with `0/1` is a biallelic SNP; without the flag the same
  record is `MIXED` and counts only as a singleton.

`GenotypeConcordance` output reproduced from Picard 3.5.0, each checked by a case in
`tests/concordance/test_variant_tools.py` (`genotype_concordance.rs` documents the
scheme, the states and the allele normalization):

- Each record is cut to the chosen sample before anything else, re-deriving its alleles
  from that genotype: a `0/0`, `./.` or `0/.` genotype makes a `NO_VARIATION` record and a
  `./1` a SNP. The pair's types then pick the counter: a SNP truth with a SNP, mixed or
  non-variant call goes to the SNP rows, likewise for indels, a mixed or non-variant truth
  follows the call's type, and every other pair (two non-variants, SNP against indel, an
  MNP or symbolic record on either side, two mixed records) is counted nowhere. So a
  truth `0/0` reaches a cell only against a variant call, and a hom-ref truth against a
  missing call, two hom-refs, or a mixed record against a hom-ref are cells no site can
  fill; neither can `HET_VAR3_VAR4` against a missing or hom-ref truth (the call's
  alleles take positions 1 and 2) nor `HOM_VAR2` against a `HET_VAR1_VAR2` truth (a call
  allele already at position 2 makes Picard re-add the truth alleles swapped, so the call
  reads `HOM_VAR1`). `variant_vcfs.py` lists these 11 cells; every other cell outside the
  scheme's `NA` entries is counted by some site of the corpus
  (`test_every_reachable_scheme_cell_is_hit`), the `MISSING`/`MISSING` cell under
  `MISSING_SITES_HOM_REF` only, where it holds the interval bases minus the records counted.
- A filtered truth record is `VC_FILTERED` whatever `IGNORE_FILTER_STATUS` says; the flag
  only turns a filtered call into its genotype's state. `LOW_GQ` is tested before
  `LOW_DP`, a `GQ` or `DP` that is absent or `.` (-1) never fires, `FT` other than `.` or
  `PASS` is `GT_FILTERED`, and a genotype with one allele reaching the allele comparison
  (a haploid `1`) is Picard's `IllegalStateException`, exit 1 in both tools; so is a pair
  whose reference alleles are neither equal nor one a prefix of the other. When one
  reference is longer, the shorter side's alleles get the suffix spliced in at the
  shorter reference's length (a truth `A>AT` against a call `AC>ATC` gives `ACT` against
  `ATC`, two different alleles, `HOM_VAR1` against `HOM_VAR2`).
- Two records at one position in one file pair with the other file's records in order
  (the first with the first, the second with nothing); records on different contigs
  order by the truth header's `##contig` lines. `INTERVALS` lists are intersected (or
  united with `INTERSECT_INTERVALS=false`) and `uniqued`; the first list's dictionary
  must equal the truth VCF's. `HET_SPECIFICITY` and `HOMVAR_SPECIFICITY` are NaN by
  definition (`?`), and every rate over no cells prints `?`.

`BedToIntervalList` output reproduced from Picard 3.5.0
(`tests/concordance/test_bed_to_interval_list.py`): fields split on a tab or a run of
spaces; a line with one field is skipped and one with two fields is a one-base interval;
double quotes are stripped from the name; a fifth field that is not a float ends the line
before the strand; `.` is the positive strand; zero-length intervals are dropped unless
`KEEP_LENGTH_ZERO_INTERVALS=true`; `UNIQUE=true` merges overlapping and abutting intervals
with the first one's strand and the distinct names joined by `|`; the header is
`@HD VN:1.6 SO:coordinate` whatever `SORT` says; a BED or `SD` `.dict` byte that is not
UTF-8 is written as U+FFFD, one per malformed sequence as the JDK decodes it (an encoded
surrogate `ED A0 80` is one).

`CompareMetrics` behaviour reproduced from Picard 3.5.0
(`tests/concordance/test_compare_metrics.py`, 74 cases): files equal when every field
prints the same `FormatUtil` text, so `0.5` and `0.50` agree, a change below the sixth
decimal is no difference, and a dropped column whose values all equal the class default
(`0`) leaves the files equal; a row-count difference ends the comparison before the class
check, and two classes with one row count are an error; the columns either file lacks are
named in `HashSet` order (`MEAN_READ_LENGTH,TOTAL_READS,PF_READS`); `METRICS_TO_IGNORE`
and allowance names must be columns of the first file, `METRICS_NOT_REQUIRED` names need
not be; rows pair by position (`Key: 0`) or by the `KEY` values, a repeated key keeps its
first place and takes the later row, a null key value throws; numbers compare as doubles,
both NaN is no change, a change from 0 has relative change `1.7976931348623157E308`, a NaN
relative change is within any allowance, and the allowance test is strict; values print
with `Double.toString` (`1.0E-7`, `0.01200000000000001`); a histogram with a value or a
bin added differs, a zero bin counts, `10` and `10.0` agree, keys of two classes differ
unless both histograms are empty; `Metrics Histograms differ` when only histograms
differ, `Metric Histograms differ` after a row difference, nothing with
`IGNORE_HISTOGRAM_DIFFERENCES` once rows differ; `\r\n` and `\r` end lines; a short row,
a `5.0` in a long column, an empty cell in a primitive column, an unknown enum constant,
column, class or header class, and a stray header line fail with htsjdk's messages; a
`net.sf.picard` class name resolves through htsjdk's 17 packages.

`CreateSequenceDictionary` output reproduced from Picard 3.5.0
(`tests/concordance/test_create_sequence_dictionary.py`): `@HD VN:1.6`, then `SN`, `LN`,
`M5`, `AS`, `UR`, `SP`, `AN` in that order; a name trimmed of characters up to U+0020
and cut at the first space, tab, line feed, vertical tab, form feed or carriage return;
`\n`, `\r\n` and `\r` as line ends; trailing Java whitespace dropped from each
sequence line and kept inside it; `M5` over the bases with `a` to `z` upper-cased;
`UR` as `Path.toUri` writes it (`..` kept, a space as `%20`, each UTF-8 byte above
0x7F as `%XX`); duplicate names and `LN:0` sequences written; `NUM_SEQUENCES` writing
at least one sequence and reading one more; `ALT_NAMES` in `HashSet` order; gzip by
the name only (a gzip file named `.fa` fails at `chr(31)`); `CREATE_MD5_FILE` writing
the 32 hex digits without a line end.

`BamIndexStats` output reproduced from Picard 3.5.0
(`tests/concordance/test_bam_index_stats.py`): `NAME length=<tab>LENGTH<tab>Aligned=
N<tab>Unaligned= N` per header reference, then `NoCoordinateCount= N`; the counts from the
metadata bin of a `.bai` or `.csi`, cast to a Java `int`; `0` and `0` for a reference
without metadata; an index with no reference read as one empty reference; the index
found as `x.bai`, `x.csi`, `x.bam.bai`, `x.bam.csi`, then beside the target of a symbolic
link; an index with more references than the header printing the header's references
only; `No index for bam file INPUT` without one.

`CheckDuplicateMarking` behaviour reproduced from Picard 3.5.0
(`tests/concordance/test_check_duplicate_marking.py`): the first checked record of a
queryname sets the flag, each later record of that name with the other flag is one bad
record (so a name with three records, two marked and the first not, counts two); a
dropped record (`MODE`) leaves the current name unchanged; the warning's contig is `null`
for any unmapped record, placed or not, and its start is the alignment start, 0 without
one; the 100th bad record is followed by `Further warnings will be suppressed.`;
`Found 1 records ...` keeps Picard's grammar; `OUTPUT` holds one name per bad record and
is an empty file when every name agrees; `VERBOSITY=ERROR` leaves the `ERROR` line only
and `QUIET=true` leaves every log line; a header without `SO:queryname` is sorted in
`SAMRecordQueryNameComparator` order (name bytes, paired before unpaired, first before
second of pair, forward before reverse, primary before supplementary before secondary,
`HI` ascending after records without `HI`, stable), and `SO:queryname` is trusted, so a
name that comes back after another starts a new group. The sort reads `HI` as
`getIntegerAttribute` does: a float is truncated, a string, character or array value
fails the run with `Value for tag HI is not Number: class java.lang.String` (the Java
class of the value), and a `SO:queryname` file never reads the tag.

`CollectJumpingLibraryMetrics` behaviour reproduced from Picard 3.5.0
(`tests/concordance/test_jumping_library_metrics.py`): only first-of-pair records count,
secondary, supplementary, QC-failed and duplicate ones included; a first read unmapped
with an unmapped mate and no reference index ends the read of that file, so nothing after
the unaligned tail counts, while a placed unmapped pair is skipped; `FRAGMENTS` counts a
pair with exactly one mate mapped before the mapping quality test; a missing `MQ` tag
passes the mate; the chimera tests run in the order supersized (`|TLEN|` strictly above
the greater of `CHIMERA_KB_MIN` and the mode), same strand, other contig, so a same-strand
or two-contig pair far apart is supersized; the mode comes from the first
`50000 / inputs` outward-facing pairs of each file in file order (on `big.bam` 2000 alone
and 1800 as the first of two inputs, where every pair gives 2600); the mode of
`|TLEN|` is the lowest key on a tie, so a corpus with a few `TLEN` 0 records and spread
inserts (the foundation corpus) gets a mode of 0 and a mean and SD of 0 after the
`TAIL_LIMIT` cut; `TAIL_LIMIT` keeps every bin up to the mode and then the consecutive
bins with at least mode count / `TAIL_LIMIT` pairs (`0` keeps none past the mode, a
negative value every consecutive bin); an empty histogram prints `?` for the mean and
`-0` for the SD, one pair `?` for the SD; the library size is 0 without duplicates and
0 when every pair is a duplicate; dovetailed pairs orient by `MC` when present and by
`TLEN` without it.

`BuildBamIndex` output reproduced from Picard 3.5.0
(`tests/concordance/test_build_bam_index.py`): the `.bai` byte for byte. The bin of a
record computed from its start and end, never read from the record's bin field; an
unmapped placed record, and a mapped record without a reference base at position 1,
counted as one base; a chunk extended only while the next record of the bin starts in the
BGZF block the chunk ends in, and no bin moved into its parent; the linear index with the
smallest start offset per 16384-base window, a window without a record taking the offset
before it, an unmapped placed record counted in the window of the base before its start;
the metadata bin 37450 (first and last offset, aligned and unaligned counts) only for a
reference with a bin; a reference without records as 8 zero bytes; a record whose start
is 0 counted as without a coordinate, whatever its reference; reads up to position 2^29
of a longer reference in bin 37448 and window 32767; a file without its EOF block read to
its end; `Input bam file must be sorted by coordinate` for `queryname`, `unsorted`,
`unknown`, a header without `SO` and one without `@HD`; the default file name in the
current directory.

`FifoBuffer` behaviour reproduced from Picard 3.5.0 (`tests/concordance/test_fifo_buffer.py`):
the bytes written equal the bytes read for an empty input, one byte, text, every byte
value, an input larger than `BUFFER_SIZE` and a BAM; `IO_SIZE` above `BUFFER_SIZE` works;
`DEBUG_FREQUENCY` of 0 or less logs nothing; the log message is `Fifo buffer used N / M
(P%).` with `NAME` and a space after `buffer` when given, `NAME=null` as no name, the
counts with thousands separators and the percent rounded to a whole number, a tie to
the even one (`1 / 8` is `12%`, `3 / 8` is `38%`); `VERBOSITY=WARNING` and `ERROR` drop
the lines, `DEBUG` keeps them; the exit code is 0 after the copy, and 0 when the reader
of standard output closes it.

## Failures

`CollectSequencingArtifactMetrics` fails where Picard fails, each with Picard's message:
no `REFERENCE_SEQUENCE`; a negative `CONTEXT_SIZE`, `MINIMUM_INSERT_SIZE` or
`MAXIMUM_INSERT_SIZE`; a maximum under the minimum; a `CONTEXTS_TO_PRINT` entry of the wrong
length (every message, in `HashSet` order); a counted record whose library the header lacks
(`Record contains library that is missing from header: UnknownLibrary`, a BAM without `@RG`
lines); a BED as `INTERVALS` (`Interval list file must contain header`); `DB_SNP` with
`INTERVALS` and no index beside the VCF; a dbSNP or reference dictionary that differs from
the BAM's. A read whose qualities or bases are shorter than its CIGAR fails both (Picard:
`ArrayIndexOutOfBoundsException`); no concordance case reaches it. `ConvertSequencingArtifactToOxoG` fails with no input, a
missing file, a pre-adapter file without rows (Picard: `IndexOutOfBoundsException`), the
two files swapped (Picard: `ClassCastException`), a library in the bait-bias file only, or a
context whose reverse complement or bait-bias row is missing, which a `CONTEXTS_TO_PRINT`
run leaves out (Picard: `NullPointerException`). The concordance module checks each.

A unit whose reads all fail QC (`no PF_READS`) makes Picard throw and write no file, at any
accumulation level. BAMmetrics exits 1 and writes no file; three concordance cases check
both tools fail (`test_no_pf_reads_fails_like_picard`).

`CollectHsMetrics` with an empty quality distribution, zero target bases, or a base
quality of 127 returns an error in BAMmetrics, where Picard fails; unit tests cover these.

`CollectAlignmentSummaryMetrics` with `IS_BISULFITE_SEQUENCED=true` and a reference, on a
read longer than its contig, returns a malformed-record error. Picard throws
`ArrayIndexOutOfBoundsException` there. No test reaches it: every contig in the corpus is
longer than every read.

`CollectGcBiasMetrics` on a read aligned past the end of its contig (`t0_asm`'s
`u_past_end`) exits 1 with a malformed-record error; Picard throws
`ArrayIndexOutOfBoundsException` counting its mismatches
(`test_read_past_the_contig_end_fails`). A record with no sequence (`*`) is dropped while
its accumulation unit has seen fewer than 100 of them and counted from the 101st on, as
Picard's `logCounter < 100` test does; a mapped one with alignment blocks is then an error
in both tools.

A CRAM without `R=` fails in both tools at the first slice that needs reference bases:
Picard with `Failure getting reference bases for sequence chr1`, BAMmetrics with `the records
on chr1 need reference bases: a CRAM input needs REFERENCE_SEQUENCE (R)`. A FASTA whose bases
fail a slice's MD5 fails both (Picard: `The MD5 for the reference failed to validate`;
BAMmetrics: `the MD5 of the reference bases does not match the CRAM slice`), and so does a
FASTA without the CRAM's contig (`no contig chr1 in the reference`). Both exit 1 and write
no file (`test_cram.py`). `qc` and `plan` refuse a CRAM without `-R` before the pass.
A CRAM cut at a container boundary, so that it ends without its EOF container, fails in
both tools (Picard: `RuntimeEOFException`; BAMmetrics: `truncated CRAM: the file ends
without its EOF container`); one cut inside a container fails in both (`truncated CRAM: the
file ends inside a container`). A cut inside the EOF container itself is read to the end by
both, since neither reads the EOF container's block.

`EstimateLibraryComplexity` on a record with fewer qualities than bases (a `*` `QUAL` on a
read of at least `MIN_IDENTICAL_BASES` bases) exits 1; Picard throws an index error summing
the qualities. A barcode tag that is not a string (`BARCODE_TAG=XN` on an `XN:i` read) exits
1 in both tools (`test_barcode_tag_that_is_not_a_string_fails`).

`CreateSequenceDictionary` writes no file when it fails (a name outside the SAM pattern,
a `>` without a name, bases before the first header, a bad `ALT_NAMES` line). Picard has
written the `@HD` line and every `@SQ` line before the failing sequence by then and
leaves that file; it deletes it only after an I/O or argument error. Both exit non-zero
with the same message (`test_bad_fasta_fails_in_both`, `test_alt_name_errors`).
With `CREATE_MD5_FILE=true` and a directory at `OUTPUT.md5`, Picard writes `OUTPUT` and
then exits 1 (`Can't write to or close output file`); BAMmetrics exits 1 with that message
before it writes anything (`test_md5_path_is_a_directory`).

`CheckDuplicateMarking MODE=PRIMARY_PROPER_PAIR_ONLY` on an unpaired record exits 1 in both
tools with `Inappropriate call if not paired read` (htsjdk's `getProperPairFlag`). Picard
has opened `OUTPUT` before the first record and leaves the names written up to that
record, after the warnings it logged; BAMmetrics writes no file and prints no log line.
A bad `MODE` exits 1 in both with `'X' is not a valid value for Mode.`; Picard follows it
with its usage text. An `OUTPUT` whose directory does not exist exits 1 in both before the
read with `Neither file nor parent directory exist.`; a missing `INPUT` exits 1 in both
(Picard: `Cannot read non-existent file`; BAMmetrics: the path and `No such file or
directory`).

## Threads

`--threads N` sets the BGZF decompression workers. Results do not depend on it; the
harness runs every native case at 1 and 8.

## MarkDuplicates

`tests/concordance/test_mark_duplicates.py` compares the metrics file cell by cell and
byte for byte after the `StringHeader` lines, the BAM header lines other than `@PG` (an
`@RG` `DT` field aside, see below), the `@PG` IDs and `PP` links, and every record as
`samtools view` prints it (flag, every field, every tag in order). Every case agrees;
the differences below are on purpose or cannot be avoided.

- `@PG`: the lines added carry the IDs and `PP` links Picard gives them, and the records'
  `PG` tags name them, so the records match. `VN` is `bammetrics` and its version (Picard
  writes `3.5.0`) and `CL` is the BAMmetrics command line (`MarkDuplicates INPUT=in.bam
  OUTPUT=...`), not Picard's line with every default.
  `PROGRAM_GROUP_VERSION` and `PROGRAM_GROUP_COMMAND_LINE` set them as in Picard.
  Text from the command line (`COMMENT`, `PROGRAM_RECORD_ID`, `PROGRAM_GROUP_NAME`,
  `PROGRAM_GROUP_VERSION`, `PROGRAM_GROUP_COMMAND_LINE`) is written one byte per UTF-16
  unit, the low byte, as htsjdk writes a Java string: `COMMENT=café` becomes `caf` and
  the byte 0xE9 in both tools. An empty value (`PROGRAM_RECORD_ID=`) is the empty
  string in BAMmetrics; Picard's parser takes the next argument as the value.
- Header values are copied byte for byte, UTF-8 letters and tabs in `@CO` included,
  as htsjdk copies them.
- The `@HD` line gets `VN:1.6` whatever the input said, as htsjdk's BAM writer gives
  it. An `@RG` `DT` value is written as the input wrote it. htsjdk parses it and writes
  it back in the JVM's time zone (`2015-10-02T02:00:00+0200` became
  `2015-10-01T18:00:00-0600` on a machine in America/Edmonton), so Picard's header
  depends on the machine that ran it. The harness drops the `DT` field before it
  compares `@RG` lines; on the HG002 exome this is the one header difference.
- The BAM bytes differ: noodles compresses the blocks, and the `bin` field of each
  record is copied from the input (htsjdk computes it again; they differ on unplaced
  unmapped records, 4680 from samtools against htsjdk's 0, which readers ignore). Each record's fields and
  tags are the ones Picard writes, tag order and integer type included: a record whose
  tags were set or removed (always, under the default `CLEAR_DT=true`) is written with
  its tags in htsjdk's list order and integers in the smallest BAM type; any other
  record keeps its bytes, as htsjdk keeps them.
- `CREATE_MD5_FILE` writes the MD5 of BAMmetrics' bytes. The index of `CREATE_INDEX` is
  the `.bai` Picard `BuildBamIndex` writes for those bytes, byte for byte
  (`crates/core/src/bai.rs`). Both are named as Picard names them (`OUT.bam.md5`,
  `OUT.bai`). Picard's own `CREATE_INDEX` file differs from its `BuildBamIndex` of the
  same BAM in one offset: the end of the last record of the file, when that record has a
  position. Picard's writer reports the offset inside the last block (`8374551:1514` on
  corpus t2), its reader the EOF block after it (`8375239:0`). BAMmetrics writes the
  reader's value, so the `.bai` beside a BAM is always `BuildBamIndex` of that BAM.
- `OUTPUT` is always BAM. A name ending in `.sam` or `.cram` exits 1 on the Picard face and 2 on the verb before anything is
  read (`bammetrics writes BAM only`); Picard writes SAM or CRAM by the extension.
- `MAX_RECORDS_IN_RAM` is the number of read ends each sorted list holds in memory before
  it spills a run to `TMP_DIR` (1 or more, default 4,000,000; 0 exits 1); Picard sets
  its own from the JVM heap and ignores the option. It also caps the entries buffered
  before the waiting mates are appended to their reference's file (at most 1,048,576).
  `MAX_FILE_HANDLES_FOR_READ_ENDS_MAP`, `MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP` and
  `SORTING_COLLECTION_SIZE_RATIO` are checked as numbers and then ignored. Mates waiting
  for a mate on a later reference are spilled per reference as htsjdk's
  `CoordinateSortedPairInfoMap` spills them, so memory holds only those waiting on the
  reference being read. Entries for a reference already passed are dropped; htsjdk
  writes them to a file it never reads. Only the first `TMP_DIR` is used, and it is
  created at the first spill, so a run that spills nothing never needs it. A pipe or
  standard input is copied there first, so it can be read twice; Picard cannot read one.
- Spill files and the temporary `OUTPUT` are removed on SIGINT, SIGTERM and SIGHUP, as
  Picard's `deleteOnExit` removes its own. BAMmetrics does not remove directories that
  other runs left after a SIGKILL: a `TMP_DIR` shared between hosts holds directories
  of processes this host cannot see.
- The flow-based options (`FLOW_MODE` and the other `FLOW_*`) are accepted at their
  default values only. Any other value exits 1 (`flow-based duplicate marking is not
  implemented`); Picard runs it.
- `READ_NAME_REGEX` is compiled by the Rust `regex` crate; Picard compiles a Java regex.
  The common syntax means the same and the harness compares named groups, `(?i)`,
  `\b`, `\p{Alpha}`, alternation and lazy quantifiers. Look-ahead, look-behind and
  `\Q...\E` exit 1 (`regex parse error`), where Picard runs.
- Booleans take `true` or `false` in any case. Picard reads any other word
  (`REMOVE_DUPLICATES=yes`) as false; BAMmetrics exits 1, so a misspelt `true` never
  turns an option off.
- SAM text input is read (section SAM text) and `VALIDATION_STRINGENCY` applies to it.
  `OUTPUT` is a BAM: a name ending in `.sam` or `.cram` exits 1, where Picard writes
  that kind.
- CRAM input: htsjdk rebuilds `MD` and `NM` on each mapped record that lacks them while
  it decodes, and gives every record its tags in list order. BAMmetrics computes both
  from the reference given with `R=`, so the records match Picard's (`test_cram`).
  The last two contigs are held in memory, so a query-name sorted CRAM reloads contigs
  often.
- CRAM input with adjacent deletions. A BAM CIGAR `2S50D36D60M` stored in a CRAM holds
  two deletion features; both decoders give the CIGAR `2S86D60M`. htsjdk builds `MD` from
  the features (`0^<50 bases>0^<36 bases>60`, as samtools does); BAMmetrics builds it
  from the decoded CIGAR (`0^<86 bases>60`). `NM` agrees. `ViewSam`, `CleanSam` and every
  other tool that writes a CRAM's records differ in that tag (26 of 1942 records of one
  probe file).
- `VALIDATION_STRINGENCY` is not applied to a BAM or a CRAM (their records are not
  validated), as for every tool; Picard's default `STRICT` stops on records it finds
  invalid. The harness runs Picard with `SILENT`.
- Errors are raised where Picard raises them, with Picard's message where one exists: a
  paired record without a read group (Picard's `NullPointerException`), a pair key put
  twice for the reference being read (`Putting value into PairInfoMap that already
  existed`) or found twice when a later reference's waiting mates are read back (`Value
  was put into PairInfoMap more than once`), records
  out of the header's order at write time (`Alignments added out of order`), an input
  neither coordinate nor query-name sorted, `ASSUME_SORTED` with `ASSUME_SORT_ORDER`,
  inputs in different orders, a duplex UMI on an unpaired read, a UMI with other letters
  than `ACGTN-`, a barcode tag that is not a string, a missing `REFERENCE_SEQUENCE`. The
  metrics file is never written then. An error at write time leaves no `OUTPUT` (an
  earlier file of that name stays whole); Picard leaves the BAM written so far.
- An `OUTPUT`, `METRICS_FILE`, index or MD5 that is an input, or two of them that name
  one file, exits 1 before anything is read; Picard writes over the input and destroys
  it. The verb exits 2 for the same.
- A record with more than 65,535 CIGAR operations keeps its real CIGAR in the `CG`
  tag; htsjdk reads that one, BAMmetrics reads the placeholder in the record, so such a
  read's unclipped 5' end can differ. SAM text holds the CIGAR of the tag, as Picard's
  does (`ViewSam`, `SamFormatConverter`). One such read, of 70,000 operators, is in
  `tests/concordance/cram_bams.py`; none is in the `MarkDuplicates` harness.
- Picard 3.5.0 accepts every combination of `REMOVE_DUPLICATES`,
  `REMOVE_SEQUENCING_DUPLICATES` and `TAGGING_POLICY`; so does BAMmetrics, and the
  harness compares each.

## Chains

`bammetrics chain` ([docs/chaining.md](docs/chaining.md)) runs `mark-duplicates`, one-pass
tools and `write` in one process. Picard has no chain, so the reference is the staged
sequence of the same BAMmetrics tools: `MarkDuplicates` to a file, then each tool on that
file. `crates/cli/tests/chain.rs` compares the two on the fixture, corpus t1 and the
foundation corpus: every metrics file after its `StringHeader` lines and every BAM record
are equal byte for byte. A chain without a transform writes the metrics files `qc` writes,
byte for byte apart from the `Started on` line. A chain differs from the staged sequence on
purpose here:

- The `StringHeader` command line of a tap names the chain's source as `INPUT`. Behind a
  transform it ends in ` CHAIN=` and the Picard classes of the transforms in front of the
  tap, joined by `+`
  (`# CollectInsertSizeMetrics INPUT=in.bam OUTPUT=x.txt CHAIN=MarkDuplicates`). The
  staged file names the marked BAM. A tap on the source writes the line the tool writes.
- The `CL` of the `@PG` line `MarkDuplicates` adds is the step's command line, which has
  no `OUTPUT`. With `PROGRAM_GROUP_COMMAND_LINE` given, the chained BAM, its `.bai` and
  its `.md5` equal the tool's files byte for byte.
- `mark-duplicates` as a step writes no BAM: `-o`, `COMPRESSION_LEVEL`, `CREATE_INDEX`
  and `CREATE_MD5_FILE` on the step are usage errors, and the `write` step takes them.
  Its metrics file is `PREFIX.marked.duplication_metrics` unless `--metrics-file` names
  another. A step takes no input of its own: a chain has one source.
- `write` writes a BAM, or SAM text for a name ending in `.sam` or with `--output-format
  sam`. A `.cram`, `.fastq` or `.fq` name is a usage error that names the wave of docs/07
  which adds that kind. A path that is a file the chain reads is refused. The SAM file is
  the one Picard `SamFormatConverter` writes, byte for byte: its header is htsjdk's
  `SAMFileWriter` header, with `@HD VN:1.6` whatever the source says. The BAM keeps the
  header of the stream, version included, where htsjdk writes `VN:1.6` there too. `--index`
  with SAM text is a usage error; `--md5` writes the MD5 of the text.
- A chain reads a SAM text source at `--validation-stringency` (default `STRICT`).
- `sort-sam` as a step writes no BAM, as `mark-duplicates` writes none, and its buffer
  holds at most `--sort-memory` bytes (default 2 GiB) where the tool counts
  `MAX_RECORDS_IN_RAM` records only. Records with equal keys come out in input order
  either way, so the records equal the tool's. Records flagged both first and second of a
  pair, whose queryname order is not total, sort as Java sorts each run; where runs are
  cut at other records the order can differ from the tool's, as two Picard runs with two
  `MAX_RECORDS_IN_RAM` values differ.
- A transform behind another transform reads its input twice from a spool in
  `--tmp-dir` (BGZF level 3), where the staged sequence reads the file the tool before
  wrote. A second `mark-duplicates` runs; its stream is `marked-2` unless `--as` names it.
- `STOP_AFTER` on a tap limits that tap. The steps after it get every record. The staged
  tool reading the marked BAM sees the same records.
- When a transform fails on a record, every step of its segment writes nothing, a tap on
  the source included: it saw part of the stream. In the staged sequence that tap would
  have finished before `MarkDuplicates` started. Steps of an earlier segment keep their
  files.
- Every usage error of a chain exits 2 before the first read and names its step: an
  unknown step or option, a value of an int or float option that is no number, a bad
  option of `mark-duplicates` (`--read-name-regex "("`), a name `write` cannot write, an
  `--as` name an earlier transform took. The `MarkDuplicates` tool alone exits 1 for its
  bad options.
- A chain whose estimated temporary and output bytes exceed the free space of a file
  system it writes to exits 1 before the first read; `--force-space` runs it. The staged
  tools run until the disk is full.
  A text value only a tap's tool can judge (`--level NOPE`) fails that tap when it is
  built (exit 1); the verb of the same tool exits 2.
- Two steps that name one output file are a usage error (exit 2, nothing read or
  written). The staged sequence runs and the later tool replaces the earlier file.
- `write --index` on a stream that is not coordinate sorted writes no `.bai` and prints a
  note. The `MarkDuplicates` tool writes no `.bai` either and prints nothing. The `.bai`
  `write --index` does write is Picard's `BuildBamIndex` of the written BAM.
- Missing directories above an output are created, as the verbs create them. An output
  that still cannot be written exits 1 before the first read, under the step's label.
- The further formats of `--format picard,json` and `--also json` are written from the
  values in memory, so a double keeps its full precision. `qc --also json` reads the
  Picard file back and writes its 6 fraction digits.

## SAM text

Every tool that reads a BAM reads SAM text, plain or in gzip members (`bgzip`, `gzip`),
as htsjdk's `SAMTextReader` reads it (`crates/core/src/sam_text.rs`). Each line becomes
the record htsjdk's `BAMRecordCodec` writes for it, so a tool sees a SAM file as it sees
the BAM Picard makes of it. `tests/concordance/test_view_sam.py` compares 15 valid and
40 bad lines, each at `STRICT`, `LENIENT` and `SILENT`, and 8 lines of the second item
below. BAMmetrics differs here:

- What a file is. htsjdk reads any file that is no BAM, no CRAM and no gzip file as SAM
  text, an empty file included (an empty SAM: `ViewSam` prints `@HD VN:1.6`). BAMmetrics
  reads it as SAM text when it starts with `@` or with a line of at least 11
  tab-separated fields. Any other file exits 1 (`not a BAM or CRAM file (and not SAM
  text: ...)`), where Picard fails later with `Not enough fields`. An empty file exits 1.
- A record a BAM cannot hold. Under `LENIENT` or `SILENT` htsjdk keeps a bad field as
  text and `ViewSam` prints it back. BAMmetrics holds BAM records, as Picard does once it
  writes a BAM. A reference name the header lacks is read as no reference (`*`). A base
  outside `=ACMGRSVTWYHKDBN.` is read as `N`. A `MAPQ` outside 0 to 255 keeps its low byte, a
  flag above 65535 its low 16 bits. A tool that writes these records (`SortSam`,
  `DownsampleSam`) writes the altered record, where Picard 3.5.0 fails when it writes the
  BAM: `Value (70000) too large to be written as ushort`, `Value (300) to large to be
  written as ubyte`, `Bad base passed to charToCompressedBaseHigh`, `Reference index for
  nope not found in sequence dictionary` (for `RNAME` and `RNEXT`). A negative `MAPQ` passes
  `STRICT` in htsjdk (it checks only `MAPQ < 256`), so `ViewSam` and a SAM `SortSam` print
  `-1` at every stringency where BAMmetrics prints `255`. These are errors at every stringency: a `QUAL` whose
  length differs from `SEQ`, a `QUAL` without `SEQ`, a CIGAR that does not parse (htsjdk
  reads one under `SILENT`). Those fail at `STRICT` in htsjdk too. Two more are errors
  here at every stringency and read by htsjdk at every stringency, `STRICT` included
  (Picard 3.5.0 `ViewSam` prints them): a read name over 254 bytes, one CIGAR operator of
  2^28 bases or more (`268435456M`). A BAM record holds neither. More than 65,535 CIGAR
  operators are read as htsjdk's codec stores them in a BAM: the placeholder `<read
  length>S<reference length>N` and the operators in a `CG:B:i` tag, which SAM text and a
  CRAM write back as the CIGAR (docs/07 D228).
- Messages. A line htsjdk refuses fails with htsjdk's text after `bad record: ` (`Error
  parsing text SAM file. MRNM specified but flags indicate unpaired; File x.sam; Line
  7`), without the Java stack trace. A header line fails as `x.sam: Error parsing SAM
  header. @RG line missing SM tag. Line: ...`. Under `LENIENT` the warnings start with
  `Ignoring SAM validation error`, as htsjdk's do; a header warning lacks the
  `ERROR::TYPE:` prefix htsjdk prints. htsjdk reports one `ADJACENT_INDEL_IN_CIGAR`
  warning per pair of `I` or `D` operators with no `M` or `N` between them; BAMmetrics
  reports the first 100 of a record. A line over 1 GiB is an error.
- The header. BAMmetrics hands the lines htsjdk keeps to the noodles parser, as it does
  for a BAM header, so a header noodles refuses fails here where htsjdk reads it: an
  `@HD VN` that is not `major.minor`, two `@HD` lines, an `@CO` line without a tab. An
  `@RG DT` value is not parsed as a date: an unparseable one passes at `STRICT`. Five
  `@SQ` and `@RG` shapes differ at every stringency (Picard 3.5.0 `ViewSam`, probed once):
  two `@RG` lines with one `ID` (htsjdk keeps both, BAMmetrics exits 1); an `@SQ LN:0`
  (htsjdk reads the header and fails a record on it at `STRICT` with
  `CIGAR_MAPS_OFF_REFERENCE`, BAMmetrics exits 1 at the header); an `@SQ LN` above
  2147483647, an `@SQ SN` outside the SAM name pattern (`*x`), and an `@SQ AN` alias
  another line already holds (htsjdk exits 1 with `NumberFormatException`,
  `SAMException` and `IllegalArgumentException`; BAMmetrics reads all three).
- `@RG DT` on output. htsjdk parses the date and writes it back in the JVM's time zone
  (`2020-01-02T03:04:05+0000` becomes `2020-01-01T20:04:05-0700` in Mountain time).
  BAMmetrics writes the value it read. `ViewSam` and `write x.sam` differ from Picard in
  that field only.
- Characters outside ASCII. htsjdk decodes SAM text as UTF-8 and writes the low byte of
  each UTF-16 code unit, so `é` (bytes `C3 A9`) comes out as the byte `E9`. BAMmetrics
  does the same. htsjdk orders such names by code unit while they are in memory;
  BAMmetrics orders the bytes it holds, which differs for characters above U+00FF.
  `CompareSAMs` alone compares names and header values as the file spells them.
- A header line is split into its fields after it is decoded, as htsjdk splits it, so a
  character whose low byte is a tab or a colon (U+0109, U+013A) stays inside its value.
  Where that low byte is a tab, a line end or a NUL (U+0109, U+010A, U+010D, U+0100 and
  the like), BAMmetrics holds `?` for it. htsjdk writes the byte itself into a BAM header
  or `ViewSam` text, which then has a field or a line more than the SAM text had. The
  header text of a CRAM, which htsjdk also decodes as UTF-8, is held the same way
  (`test_cram_header_text.py`).
- `VALIDATION_STRINGENCY` is carried by every tool on the Picard face, every verb, every
  Python function (`validation_stringency=`), `chain --validation-stringency` for its
  source and `qc --validation-stringency`. A step of a chain refuses it: the chain reads
  the source.
- The note `ignoring VALIDATION_STRINGENCY=X: a BAM or CRAM is not validated; SAM text is
  checked at the level given` is printed for a BAM file and a CRAM file. For a SAM text
  file and a pipe, which may hold SAM text, it is not.
- `BamIndexStats` on SAM text exits 1 (`No index for bam file x.sam`). Picard exits 1
  too (`Premature end of file`): SAM text has no index.

## ViewSam

`ViewSam` prints Picard's bytes on the fixture BAMs, the foundation corpus, the corpus
tiers, the exome slice, CRAM 3.0 and SAM text (`tests/concordance/test_view_sam.py`). It
differs here:

- Picard validates every BAM record at the default `STRICT` and stops at the first one
  it refuses (the foundation corpus holds a supplementary unmapped record). BAMmetrics
  validates SAM text only (section Validation), so it prints every record of a BAM. The
  harness runs Picard with `SILENT` on BAM and CRAM input.
- `INTERVAL_LIST`. Picard queries the index when one sits beside the input and scans
  otherwise. The two paths keep different records (an unmapped record placed with its
  mate matches the query and never the scan; the scan stops after the last interval).
  BAMmetrics opens no index: it looks for the index as htsjdk does, then reads the whole
  file with the test of the path Picard would take. On a coordinate-sorted file the
  records are Picard's. On a file whose index does not describe it they are not.
- `INTERVAL_LIST` must be an interval list. Its intervals must come in the order of the
  input's `@SQ` lines after `IntervalList.uniqued()`, or the run exits 1 (`Intervals not
  in order`), as both Picard paths do. An interval on a contig the input lacks matches
  nothing; Picard's scan stops at the first record then, and its index query fails.
- A CRAM record gets the `MD` and `NM` tags htsjdk rebuilds, from the reference given
  with `R=`, as in `MarkDuplicates`.
- The verb `view-sam` takes `-o FILE` and `--format json|jsonl|tsv|human`. The formats
  give one row per record and hold at most 256 MiB of SAM text; `view_sam()` in Python
  returns the same rows under the same limit. Picard prints text only.
- A closed standard output ends the run with exit 1 and no message. Picard exits 1 too.
- `OUTPUT` and `ASSUME_SORTED` are rejected with `Unrecognized option`, exit 1, as Picard
  rejects them. Picard prints its usage text first.

## CRAM output

An `OUTPUT` whose name ends in `.cram`, lower case, is a CRAM 3.0 against
`REFERENCE_SEQUENCE` (`crates/core/src/cram_writer.rs`): for `SortSam`, `MarkDuplicates`,
the record-editing tools that rewrite their records, and the chain `write` step. samtools
1.25, Picard 3.5.0 and BAMmetrics read it to the header and the records of the BAM the
same command writes (`tests/concordance/test_cram_writer.py`: `SortSam`, `MergeSamFiles`,
`MarkDuplicates`, `AddOrReplaceReadGroups`, `CleanSam`, `DownsampleSam` and the chain
`write` step; `AddOATag` in its own module). The nine other record-editing tools are read
by samtools alone, each on one fixture of 9 to 36 records. CRAM bytes are never compared. At scale one input
was written, the HG002 exome BAM in coordinate order: samtools reads its 150,538,907
records equal to the BAM's, the file is 16.6% larger than samtools' CRAM 3.0 of that BAM
and takes 3.7 times as long to write (docs/benchmarks.md). Picard did not read that file,
and no unsorted stream was written at scale.

It differs from the CRAM Picard writes:

- Version. Picard writes CRAM 3.1, BAMmetrics CRAM 3.0.
- `CREATE_INDEX` is a usage error. Picard writes `<CRAM>.bai`, a BAI over the slices, and
  for another order than coordinate fails after it made both files. `samtools index`
  writes a `.crai` of either file.
- Tags. BAMmetrics stores every tag where the BAM has it. Picard's CRAM leaves `MD` and
  `NM` out, so a reader rebuilds them, gives the tags back in another order, and drops an
  `RG` that names no `@RG` line of the header.
- Mates. BAMmetrics stores each record's own mate fields. Picard's CRAM of a file in which
  read names repeat (the foundation corpus merged with itself) reads with the
  mate-unmapped flag set on 314 of 25,836 records whose record in Picard's BAM lacks it.
- A `B:C`, `B:S` or `B:I` array. BAMmetrics stores the unsigned subtype; samtools reads
  `B:c`, `B:s`, `B:i` from Picard's CRAM.
- A read past the end of its contig. BAMmetrics stores each base past the end. From
  Picard's CRAM samtools warns `Ref pos outside of ref sequence boundary`, and for one
  such read rebuilds another `MD` than from its own CRAM of the record; Picard rebuilds an
  empty `MD` from it.
- `COMPRESSION_LEVEL` sets the gzip level of BAMmetrics' blocks. Picard's CRAM is the same
  size at levels 0 and 9.
- No reference. Both fail at the first record with a reference sequence (`A reference
  must be supplied that includes the reference sequence for <name>.`, exit 1) and both
  write unplaced records alone without one. BAMmetrics leaves no file where Picard leaves
  an empty one. A chain that writes a CRAM without `-R` exits 2 before the first read.
- A block copy (`AddCommentsToBam`, `ReplaceSamHeader` of a BAM, `GatherBamFiles` of BAMs)
  refuses a `.cram` name: Picard writes BAM bytes under it. `out.CRAM` is a BAM in both.
- The reference. Both find each contig of the header in the FASTA by its name: the FASTA
  may hold more contigs, in another order, a contig longer than its `@SQ` line, and may
  lack a contig no record lies on. Both fail on a record whose contig the FASTA lacks, with
  one sentence (`A reference must be supplied (reference sequence SAMSequenceRecord(name=...)
  not found).`). Picard also takes `chr1` of the FASTA for `1` of the header. BAMmetrics
  fails there with that sentence: samtools reads no record of the CRAM Picard wrote that
  way (`Reference file given, but ref '1' not present`).
- Two records Picard's CRAM writer fails on, and BAMmetrics writes as samtools does. A read
  that starts past the end of its contig (`Requested start 100000 is beyond the sequence
  length chr1`): every base is stored. An unmapped record with a CIGAR (`9 > 0`): the CRAM
  holds neither its CIGAR nor its mapping quality.
- A mate reference index the header lacks fails in both (BAMmetrics: `record <name>: mate
  reference index 7 is not in the header`). No reader opens a CRAM that holds one.
- A mapped record without bases (SEQ `*`) whose CIGAR covers more than 16 Mi read bases
  fails BAMmetrics' CRAM writer, naming it (docs/07 D223): the CRAM holds an `N` and a
  missing quality for each. Picard writes it.
- CIGAR operators of length 0. BAMmetrics' CRAM leaves each out, so `5M0D5M` reads back
  `10M`. Picard's leaves out `0I` and `0H` alone: samtools reads its `5M0D5M` as `5M5M`
  and fails on the slice of its `10M0S`.
- Tag texts. BAMmetrics stores a `Z` or `H` value as the bytes of the BAM. Picard's CRAM
  holds an `H` as a `B:c` array (`X5:H:1AE301` reads `X5:B:c,26,-29,1`) and each byte of a
  `Z` over 127 as `?` (`café` in UTF-8 reads `caf??`).
- Header text that is not ASCII. Both store the header as UTF-8 of the characters htsjdk
  holds: one per byte of a BAM header, so a BAM's `DS:café über` in UTF-8 reads under
  samtools as `DS:cafÃ© Ã¼ber` from either CRAM, and one per character of SAM text. A
  character above U+00FF in SAM text differs: BAMmetrics holds its low byte (`✓`, U+2713,
  as 0x13) and stores that, where Picard stores the character's UTF-8 (docs/07 D218).
  Both readers read a CRAM header as UTF-8, one byte per character after.
- Slices. Both end a slice at 10,000 records, or at 1,000 at a change of reference.
  BAMmetrics also ends one at 8 MiB of BAM records, so a container of long reads is no
  larger than one of short reads: Picard's holds 10,000 reads of any length.

A reader does not give these back from a CRAM, BAMmetrics' or samtools' own:

- `=` and `X` operators and neighbouring `M` operators are read as one `M`. An unmapped
  record keeps neither its CIGAR nor its mapping quality.
- The mate reference and mate start of a record without the paired flag: samtools reads
  the reference as `*`, Picard and BAMmetrics both as `*` and 0. The template length
  stays.
- Picard, and BAMmetrics' reader after it, read an unsigned `B` array as signed.
- `NM` of a record whose insertion follows the last reference base its slice spans:
  htsjdk rebuilds `NM` against that span and leaves the insertion out, BAMmetrics counts
  it. The `1M1I` x 35,000 read of `cram_bams.py` gets 34,999 from Picard and 35,000 from
  BAMmetrics, from samtools' CRAM and BAMmetrics' alike; `MD` is equal.
- A deletion that runs past the end of its contig: `samtools view` fails on the slice
  unless it is given `--input-fmt-option decode_md=0`. Picard reads it.

## SortSam

`SortSam` writes the records Picard writes, in Picard's order, on the fixture BAMs, the
foundation corpus, the corpus tiers, the exome slice, shuffled inputs, inputs with equal
keys in every tie class, a CRAM and SAM text (`tests/concordance/test_sort_sam.py`,
decoded records and the header rule of `compare_bam`; SAM output byte for byte). It
differs here:

- An `OUTPUT` ending in `.cram` is a CRAM, which differs from the one Picard writes (section CRAM output).
- Records with equal keys keep their input order through every merge, as htsjdk's
  `SortingCollection` keeps them. BAMmetrics merges at most 64 run files at once and
  merges consecutive runs first when there are more; htsjdk opens every run file at once.
  For a total order the records are the same.
- Records flagged both first and second of a pair make the queryname order not total.
  A run in memory sorts as Java's `TimSort` sorts it, Java's `Comparison method violates
  its general contract!` included, which then fails the run as it fails Picard. Spilled
  runs merge through a port of Java's `TreeSet`, keyed by the head record and then the
  run index as htsjdk's `SortingCollection` keys it, so with 64 runs or fewer the order is
  Picard's (300 records in runs of 7, 43 runs, byte for byte; 3000 records with 18 flag
  shapes at 30, 60 and 64 runs). With more than 64 runs BAMmetrics merges groups of 64
  first, where htsjdk merges every run at once, and the two merges take different records
  first; both write the same records (300 records in runs of 3, `test_sort_sam.py`).
  `CheckDuplicateMarking` sorts the same way and gives Picard's lines on 20 such records
  in runs of 3. A run of more than 8192 records sorts in Java through `Arrays.parallelSort`,
  whose fork-join merge differs from `TimSort` for such records on a machine with more
  than one core; BAMmetrics sorts every run with the `TimSort` port. Those orders were
  not compared.
- Sorted runs spill to `TMP_DIR` as BGZF level 3, not as htsjdk's temporary files. Picard's
  log lines (`Finished reading inputs`, the progress lines) are not printed.

## SamFormatConverter

`SamFormatConverter` writes the file Picard writes for each of the six conversions of
SAM text, BAM and CRAM (`tests/concordance/test_sam_format_converter.py`): SAM text byte
for byte, a BAM's header and records as samtools prints them and its records as bytes,
a CRAM decoded to the records of Picard's BAM of the same source. It differs here:

- A CRAM `OUTPUT` is BAMmetrics' CRAM (section CRAM output): version 3.0, every tag
  stored, `CREATE_INDEX` refused.
- `OUTPUT` naming the input exits before the first read (2 on the verb, 1 on the Picard
  face). Picard opens the output over its input: a BAM read in place fails and is left
  empty, and SAM text it has read whole before the output opens is written back.
- `CREATE_INDEX` on a header whose `SO` is not `coordinate` exits 1 with Picard's
  sentence, before any file is made. Picard throws after it made `OUTPUT`, and leaves an
  empty BAM or a SAM header behind.
- A CRAM out or in without `REFERENCE_SEQUENCE` fails in both; BAMmetrics leaves no file
  where Picard leaves an empty one.
- Not a chain step: the `write` step converts (`+ write out.sam`).
- A BAM cut inside its records exits 1 (`truncated BAM`) and writes nothing. Picard exits
  0 with the records read before the cut: `markdup.bam` cut to 400 or 1,000 bytes gives
  its 5 header lines and no record. Bytes after the end-of-file block (zeros, `0xFF`, a
  gzip member, a cut block header, random bytes) are read by neither tool, as htsjdk
  stops at an empty block (docs/07 D229). An empty block followed by a whole block is
  read on by BAMmetrics (section BuildBamIndex).
- A header with two `@RG` lines of one `ID` exits 1 (`duplicate read group ID`) and
  writes nothing, from SAM text, a BAM or a CRAM. Picard writes both lines (docs/07
  D230). Every BAMmetrics tool refuses such a header.
- A mapped record without bases (SEQ `*`, CIGAR `100M`) in a CRAM: Picard reads its own
  CRAM of it as `0M`; Picard and samtools read BAMmetrics' as `100M`, and samtools reads
  Picard's as `100M` (docs/07 D231).
- A CRAM read with a FASTA whose contig is shorter than its `@SQ` length exits 1 naming
  both lengths (docs/07 D52), also when every read lies inside the FASTA's contig.
  Picard converts it.
- `MD` and `NM` of a CRAM input come from `REFERENCE_SEQUENCE` alone (docs/07 D232).
  samtools' CRAM with `embed_ref=1` read without `R=`: Picard rebuilds both from the
  embedded reference, BAMmetrics writes neither (33 of the 36 records of `markdup.bam`).
  With `no_ref=1` and `R=`: Picard writes neither, BAMmetrics both. The records are
  equal.

## AddCommentsToBam and ReplaceSamHeader

Both write the header lines and records Picard writes, the records byte for byte after
inflation, on the fixture BAMs, the corpus tiers, the exome slice, SAM text and a CRAM
(`tests/concordance/test_add_comments_to_bam.py`, `test_replace_sam_header.py`). They
differ here (docs/07 decisions D34 to D39):

- A block copy into an `OUTPUT` ending in `.sam` exits 2. Picard writes BAM bytes under
  that name.
- A `ReplaceSamHeader` block copy (an input named `.bam`) whose record names a reference
  index the new dictionary lacks exits 1 and writes nothing. Picard writes a BAM that
  samtools cannot read.
- A block copy of a BAM with no record ends with the BGZF end-of-file block. Picard's
  file has none; samtools warns that it may be cut.
- `CREATE_INDEX` on a BAM htsjdk's indexer refuses (a record placed without a reference,
  references out of order, a reference index the header lacks, a start past its
  reference, a position past 512 Mbp: nine of the `refused()` BAMs of
  `tests/concordance/index_bams.py`) exits 1 and writes nothing. Picard prints the
  `BamIndexingThread` exception, exits 0 and leaves a 0-byte `.bai`.
- A block copy of a regular file copies the BGZF blocks as bytes, as Picard does, and
  decodes no record (docs/07 D68). The block of the first record is deflated again with
  zlib-rs, so its bytes differ from Picard's at levels 1 to 9. The copied blocks are
  walked header by header: a byte that starts no BGZF block exits 1, where Picard copies
  it. A `ReplaceSamHeader` whose new dictionary is shorter than the input's, and a BAM
  read from a pipe, decode each record: a record that does not parse exits 1 there.
- `AddCommentsToBam` reads a BAM from a pipe or standard input. Picard's block copy needs
  a file.
- In a chain, `replace-sam-header` keeps each record's reference index, as the block copy
  of a `.bam` does. Picard's tool on SAM text or a CRAM keeps the reference name.
- A partial file is never left: Picard leaves a header-only `OUTPUT` when a record's
  reference name is not in the new dictionary.

## GatherBamFiles

The output is Picard's byte for byte at `COMPRESSION_LEVEL=0` and with one input, and
every block but one per later input at levels 1 to 9
(`tests/concordance/test_gather_bam_files.py`). It differs here (docs/07 D63 to D65, D69, D70):

- At levels 1 to 9 the block of each later input's first record holds zlib-rs bytes;
  Picard's holds the JDK zlib's. Both inflate to the same bytes.
- An input with records whose sequence dictionary is not the first input's exits 1.
  Picard writes the file, whose later records name other references.
- A first input that is no BAM exits 1. Picard copies its bytes.
- A block copy into an `OUTPUT` named `.sam` or `.cram` exits with a usage error; an
  `OUTPUT` that is an input or a list is refused; a failed run leaves no output.
- A byte between two copied blocks that starts no BGZF block exits 1. Picard copies it.
- `CREATE_INDEX` on records htsjdk's indexer refuses (a reference that goes back under
  `SO:unsorted` or `SO:coordinate`) exits 1 with no output. Picard's indexing thread
  fails, the run exits 0 and leaves a 0-byte `.bai`, as for `AddCommentsToBam`.
- No `INPUT`, or lists that name no input, exits 1. Picard exits 0 and writes a 28-byte
  file holding the end-of-file block alone, which has no BAM header.

## CalculateReadGroupChecksum

The checksum is Picard's on 60 generated headers as SAM text and as BAM, and on the
fixtures, a CRAM and gzip SAM (`tests/concordance/test_calculate_read_group_checksum.py`).
It differs here (docs/07 D67):

- A `DT` in the JVM locale's medium date format (`Dec 31, 1969, 5:00:00 p.m.`), which
  htsjdk reads with `DateFormat` before `Date.parse`, is no date: an error at `STRICT`,
  kept as written below it.
- The zone of a `DT` date is the process's (`TZ`, else `/etc/localtime`); Picard's is
  the JVM's. They agree when both read the same zone.
- An `OUTPUT` that is the input is refused, and a failed run writes nothing.

## CollectRrbsMetrics

Both files are Picard's cell for cell and byte for byte after the header lines on the
bisulfite corpus of `tests/concordance/rrbs_bams.py`, the fixtures, the foundation corpus,
t1 and the exome slice, at every option and level (`tests/concordance/test_rrbs.py`). It
differs here:

- `REFERENCE` needs a `.fai`. Picard reads a FASTA without one front to back. Both take a
  record's contig by its index in the FASTA, with no dictionary check.
- No plot is drawn and no `R` is needed. Picard without `DO_NOT_CREATE_PLOTS=true` fails
  when `Rscript` is missing and writes `PREFIX.rrbs_qc.pdf` when it is present.
- An `RG` the header lacks goes to the `unknown` unit; Picard at `STRICT` refuses the
  record (section Validation).

## AddOATag

`AddOATag` writes the header lines and records Picard writes, the records byte for byte
after inflation, on the fixture BAMs, the corpus tiers, the foundation corpus, the exome
slice, each with `NM` stripped and with earlier `OA` values, reads off contig ends, SAM
text and CRAM (`tests/concordance/test_add_o_a_tag.py`). It differs here (docs/07
decisions D40 to D43):

- An `NM` or `OA` value that is an array or `H` exits 1 and writes nothing. Picard writes
  the Java object reference of the decoded array (`[B@1a2b3c`), which changes from run to
  run.
- A reference name with a comma exits 1 at the first record the tool tags on it
  (`Reference name for record r2 contains a comma character.`). htsjdk refuses the
  header line first (`Sequence name 'c,1' doesn't match regex`).
- `INTERVAL_LIST` takes an interval list only, as Picard: a BED exits 1 with Picard's
  message. `CollectHsMetrics` converts a BED; this tool does not.
- A failed run leaves no `OUTPUT`. Picard leaves the records it wrote before the failure,
  for example after `Alignments added out of order`.
- A `.cram` `OUTPUT` is a CRAM, which differs from the one Picard writes (section CRAM output).
- A header with an `@SQ LN:0` line exits 1 at the header (`not a BAM or CRAM file (the
  header could not be read: invalid record)`), as every tool but `BuildBamIndex` and
  `CollectIndexDepthMetrics` (the `BuildBamIndex` entry under "Options"). Picard tags the
  records.
- A BAM cut in half exits 1 and writes nothing. Picard exits 0. `CleanSam` and
  `SetNmMdAndUqTags` differ the same way.

## CleanSam

`CleanSam` writes the header lines and records Picard writes, the records byte for byte
after inflation, on reads off contig ends with every CIGAR operator at the clip point, the
fixture BAMs, the corpus tiers, the exome slice, SAM text and a CRAM
(`tests/concordance/test_clean_sam.py`). It differs here (docs/07 decisions D45 to D48):

- A read that starts past the end of its reference exits 1 and writes nothing. Picard's
  clip gives it a CIGAR longer than its bases (`69S` over 20 bases), Picard writes that
  record, and samtools refuses the file.
- A mapped record whose CIGAR of more than 65535 operators is held in a `CG` tag exits 1
  and writes nothing (D48). Picard clips the CIGAR of the tag.
- `-o` ending in `.cram` is a CRAM, which differs from the one Picard writes (section CRAM output).
- A header with an `@SQ LN:0` line exits 1 and writes nothing, on SAM text (`invalid
  length (LN): invalid value: 0`) and on a BAM (`the header could not be read`). Picard
  cleans the file. The noodles header parser refuses the line for every tool that reads
  records (section SAM text); `SortSam` and `ViewSam` exit 1 the same way.
- A BAM cut in half exits 1 and writes nothing. Picard exits 0 (as `AddOATag`).
- An input file of 0 bytes exits 1 and writes nothing. Picard reads it as SAM text with
  no line and writes a BAM with no record. Every tool exits 1 on such a file (section SAM
  text).
- A partial file is never left: Picard leaves the records before a failing one.

## SetNmMdAndUqTags and SetNmAndUqTags

Both write the header lines and records Picard writes, the records byte for byte after
inflation, on the fixture BAMs, the corpus tiers and the exome slice as written, with the
three tags stripped and with wrong ones planted, on edge records, reads past a contig end,
a bisulfite set, SAM text and CRAM (`tests/concordance/test_set_nm_md_and_uq_tags.py`,
`test_set_nm_and_uq_tags.py`). They differ here (docs/07 decisions D49 to D52):

- `REFERENCE_SEQUENCE` needs its `.fai`, and its contigs must be the input header's.
  Picard reads a FASTA without one and takes the FASTA's contig N for reference index N
  whatever its name.
- A BAM record is not validated (section Validation). A read past the end of its contig
  without qualities gets the tags the walk gives at every `VALIDATION_STRINGENCY`; Picard
  refuses it at `STRICT` and writes the same tags at `SILENT`. With qualities both fail.
- A `.cram` `OUTPUT` is a CRAM, which differs from the one Picard writes (section CRAM output).
- A failed run leaves no `OUTPUT`. Picard leaves a partial one (59 bytes of SAM header
  after a read past its contig).
- `SetNmMdAndUqTags` on a BAM cut in half exits 1 and writes nothing. Picard exits 0 (as
  `AddOATag`).
- An `@RG DT` value is written as read. htsjdk parses it and writes it in the JVM's time
  zone (`2015-10-02T02:00:00+0200` as `2015-10-01T18:00:00-0600` on the HG002 exome).

## AddOrReplaceReadGroups and RevertOriginalBaseQualitiesAndAddMateCigar

Both write the header lines and records Picard writes, the records byte for byte after
inflation, on the fixture BAMs, the corpus tiers, the foundation corpus, the exome slice,
generated pairs, SAM text and CRAM (`tests/concordance/test_add_or_replace_read_groups.py`,
`test_revert_original_base_qualities_and_add_mate_cigar.py`). They differ here (docs/07
decisions D53 to D57):

- `RGDT` is written in UTC (`+0000`). Picard writes the same instant in the JVM's time
  zone (`2020-01-01T17:00:00-0700` in Edmonton for `RGDT=2020-01-02`). A year past
  100,000,000 exits 2; Picard's milliseconds overflow there.
- `RGCN=` (an empty value) exits with the regular expression error. Picard's parser takes
  the next argument as the value.
- `SORT_ORDER=unknown` over two records or more exits 1 and writes nothing. Picard throws a
  `ClassCastException` at close and leaves an `OUTPUT` of 0 bytes.
- `RevertOriginalBaseQualitiesAndAddMateCigar` decides its early exit from the records of
  its one read. Picard opens `INPUT` a second time, so it fails on a pipe; BAMmetrics reads
  one. A skipped run says Picard's line on standard error and writes nothing, as Picard.
- A queryname sort of more than 64 runs (`MAX_RECORDS_IN_RAM` times 64 records) of paired
  records flagged neither first nor second can order them differently, as in `SortSam`
  (section SortSam): BAMmetrics merges 64 runs into one as they spill, htsjdk merges every
  run at once.
- A `.cram` `OUTPUT` is a CRAM, which differs from the one Picard writes (section CRAM output).
  `RevertOriginalBaseQualitiesAndAddMateCigar`, whose `CREATE_INDEX` defaults to true,
  writes the CRAM and its MD5 without an index; Picard writes `<CRAM>.bai` too. A failed
  run leaves no `OUTPUT`.
- `RevertOriginalBaseQualitiesAndAddMateCigar` holds the records of one read name together
  to set their mate fields. A name with more than 1,000,000 records exits 1. Picard holds
  them all while the JVM heap lasts.

## SplitSamByLibrary and SplitSamByNumberOfReads

Both write the files Picard writes, with the same names, header lines and records, the
records byte for byte after inflation, on 300 libraries, odd library names, the fixture
BAMs, the corpus tiers, the exome slice, SAM text, gzip SAM and CRAM
(`tests/concordance/test_split_sam_by_library.py`,
`test_split_sam_by_number_of_reads.py`). BGZF block boundaries differ: at most 64 files
are open at once, and a file closed to make room ends its block early. They differ here
(docs/07 decisions D58 to D62):

- `SplitSamByLibrary` on a CRAM exits 2 (1 on the Picard face) and writes nothing. Picard
  writes a CRAM per library.
- Two libraries whose safe names are one file (`a b` and `a_b`), a library named
  `unknown` beside records without a library, or library names that differ in case only
  on a file system that ignores case: Picard writes one file over the other and exits 0;
  BAMmetrics exits 1 and leaves none of the split's files.
- A record whose `RG` names no header read group: Picard fails at `STRICT` after some
  files are written; BAMmetrics validates no BAM record and writes it to `unknown.bam`,
  as Picard does at `SILENT`.
- A run that fails leaves none of its files. Picard leaves the files it opened.
- A split writes at most 100,000 files: the run that would make the 100,001st exits 1 and leaves none. A count above 100,000 is taken when the records give fewer files.

## CollectQualityYieldMetricsSNVQ and CollectUmiPrevalenceMetrics

Both write the file Picard writes, cell for cell and byte for byte after the header lines,
on the `tests/concordance/snvq_umi_bams.py` inputs, the MarkDuplicates corpus, the tier and
foundation corpora, SAM text and CRAM (`tests/concordance/test_quality_yield_s_n_v_q.py`,
`test_umi_prevalence.py`). Picard's behavior kept on purpose, and where they differ
(docs/07 decisions D73 to D78):

- CollectUmiPrevalenceMetrics keeps Picard's barcode quality filter as written: a record
  with the `BARCODE_BQ` tag counts only when one of its qualities is below
  `MINIMUM_BARCODE_BQ`, so barcodes whose every base is good are left out and poor ones
  kept. A record without the tag counts. The test is inverted in Picard's source; the
  counts follow Picard.
- A missing `qa`, `qc`, `qg`, `qt` or alternate quality tag exits 1 naming the record and
  the tag. Picard throws a `NullPointerException`. Neither writes a file.
- `MINIMUM_MQ=null` exits 2 before the read; Picard exits 1 with a
  `NullPointerException`.
- A duplicate set of 32 records or more whose records htsjdk's comparator cannot order (a
  record flagged both first and second of a pair) may make Picard's `Collections.sort`
  throw; BAMmetrics counts the set. Picard's check that the sorted set starts with its
  representative is not repeated: it holds for every order htsjdk can sort.
- An SNVQ tag of SAM text with a character above U+00FF is held as the low byte of each
  UTF-16 unit (section SAM text), so the positions after it are not the ones Picard reads.

## CreateBafRegressMetricsFile, CreateVerifyIDIntensityContaminationMetricsFile and CollectArraysVariantCallingMetrics

The three tools write Picard's files cell for cell and byte for byte after the header
lines on 13 bafRegress runs, 9 VerifyIDIntensity runs and 39 arrays VCF runs; 22, 25 and
40 runs fail in both with no file left
(`tests/concordance/test_create_baf_regress_metrics_file.py`,
`test_create_verify_i_d_intensity_contamination_metrics_file.py`,
`test_arrays_variant_calling.py`). They differ here (docs/07 decisions D84 to D88):

- `##imagingDate` is read with the `AM` and `PM` markers GtcToVcf writes. Picard reads the
  markers of the JVM's locale: an `en_CA` JVM takes `a.m.` and `p.m.` and fails on `AM`
  with `Unrecognized date`; BAMmetrics reads `AM` and refuses `a.m.`. The concordance
  module runs Picard with `-Duser.language=en -Duser.country=US`.
- `##imagingDate` is New York time from the US daylight-saving rules of 1967 on; a date
  before 1967 exits 1. Picard takes any date from the JVM's time zone data.
- A date field with a sign or with more than 2,147,483,647 is refused; Java's number
  parser reads a sign and wraps a larger number.
- A required header value written as a `<...>` map (`##sampleAlias=<ID=x>`) exits 1.
- `INPUT` must have the index htsjdk opens (`.tbi` beside a `.gz`, `.gzip`, `.bgz` or
  `.bgzf` name, else `.idx`), but the index is not read: a stale or broken index that
  Picard fails on gives the files of the VCF.
- The arrays VCF is read at most 8 MiB per line, 100,000,000 lines and 50,000 samples;
  the `DBSNP` and `SEQUENCE_DICTIONARY` VCFs at most 16 MiB per line and 4,000,000,000
  lines; the two text inputs at most 64 MiB, 1 MiB per line and 100,000 lines. The dbSNP
  sites may set at most 2,097,152 pages of 4,096 positions (1 GiB of bit set). Each cap
  exits 1 naming it.
- A tab or line end in a header value exits 1 in both. Picard leaves an empty
  `.arrays_variant_calling_detail_metrics` behind; BAMmetrics checks every cell before the
  first file and leaves none.
- A date more than 292,000,000 years from 1970 exits 1. Java's `long` millisecond count
  wraps there, and Picard prints the wrapped date.
- Picard writes the detail rows in the order of a `HashMap` filled in reverse header order.
  When more than 8 sample names fall in one bin of a table of 64 bins or more (11 names
  of one hash code, such as `AaAa`, `AaBB`, `BBAa`), Java turns the bin into a tree whose
  order is not modelled: BAMmetrics exits 1, Picard writes the files.
- The VCF reader (noodles) refuses files htsjdk reads: an `##` line without `=`, an
  `##INFO` line without `Description`, a repeated `##FORMAT`, `##FILTER` or `##contig` ID,
  a malformed `##PEDIGREE` or `##META` line, a genotype of `''`, `0/` or `/0`, a record
  with a trailing tab or more genotype columns than samples, a repeated sample name, and a
  byte that is not UTF-8 in a header value or a record ID. Each exits 1 with no file.
  GtcToVcf writes none of them.
- BAMmetrics reads files Picard refuses: a `#CHROM` line with `FORMAT` and no sample, a
  `##fileformat` of `VCFv3.3` or `VCFv9.9`, a `FILTER` value of `0`,
  with a space or with an empty name (`DUPE;;ZEROED_OUT_ASSAY`), and a record whose
  alleles repeat (`A>A`, `A>T,T`) in `INPUT` or `DBSNP`. Each gives the files where Picard
  exits 1.

## Interval lists (the interval layer of wave W12)

- An interval list written under a name ending in `.gz`, `.gzip` or `.bfq` is BGZF:
  it inflates to the text Picard writes, and Picard's single gzip member has other bytes.
- Two dictionaries whose `@SQ` names differ only through an `AN` alternative name are
  refused as different dictionaries; htsjdk's `isSameSequence` accepts them.
- A scatter that makes more than 100,000 lists, or more than 32 GiB of text (each
  list carries the whole header), and a `BREAK_BANDS_AT_MULTIPLES_OF` that makes more
  than 20,000,000 intervals fail with a usage error before the first file. Picard
  writes the files, or runs out of memory. A `SCATTER_COUNT` above 100,000 that makes
  fewer lists runs as in Picard.
- An interval list or VCF with more than 20,000,000 intervals, 1,000,000 header lines
  or 8,000,000 header fields is refused while it is read. An intersection (`INTERSECT`
  of several lists, `SUBTRACT`, `SYMDIFF`) that makes more than 10,000,000 overlapping
  pairs, or an intersection or band break that makes more than 256 MiB of names, is
  refused: htsjdk makes one interval per overlapping pair before it merges them, so two
  lists of 4,000 nested intervals peak at 4.3 GB. Picard has none of these bounds.
- An error message that quotes a malformed line is cut to 300 bytes; Picard prints the
  whole line.
- `IntervalListTools` reads a file named exactly `.vcf`, `.vcf.gz`, `.vcf.bgz` or `.bcf` as a
  VCF or BCF, as Picard does; every other name is an interval list in both (D100 as
  amended in W20).
- `IntervalListTools` checks `OUTPUT` and `COUNT_OUTPUT` before it writes either: a
  `COUNT_OUTPUT` in a missing directory, naming `OUTPUT`, or inside a list directory of
  the scatter under `OUTPUT`, fails with no file written. Picard writes `OUTPUT` first
  and then fails, or writes the count over the list.
- `IntervalListToBed` and `VcfToIntervalList` write a `.gz` `OUTPUT` as BGZF; it inflates
  to Picard's text.
- `IntervalListToBed` on more than 500,000 intervals refuses a name with a character whose
  low byte is 0 (U+0000, U+0100, ...). Picard's sort spill cuts the name there and misreads
  the records after it.
- `VcfToIntervalList` reads a gzip VCF or a BCF by its first bytes whatever its name,
  where Picard goes by the `.gz` or `.bcf` name (D110 as amended in W20).
- A boolean option of `IntervalListTools`, `IntervalListToBed` or `VcfToIntervalList`
  given another word than `true` or `false` (`UNIQUE=T`, `SORT=maybe`,
  `INCLUDE_FILTERED=yes`) is a usage error, as on every BAMmetrics tool; Picard's legacy
  parser reads it as false. `true` and `false` are read in any case.
- A VCF header of more than 64 MiB is refused with exit 1. Picard reads it while its
  memory lasts.
- `VcfToIntervalList` from Python returns no rows when `OUTPUT` is a device or a pipe: the
  rows are read back from the file written.

## ScatterIntervalsByNs and NonNFastaSize

- A FASTA that ends before the bases its `.fai` gives a contig exits 1. htsjdk's
  `getSubsequenceAt` leaves the missing bases as zero bytes, which both Picard tools
  count as `ACGT` bases.
- A gzip FASTA that is not bgzip, and a bgzip FASTA whose name does not end in `.gz`,
  exit 1. htsjdk opens the first through its `.fai` and reads the compressed bytes as
  bases; the second it reads as plain text.
- A FASTA or `.dict` that is not a regular file (a named pipe, a socket, a device) exits 1
  before it is opened. The `.fai` reader seeks, and opening a named pipe with no writer
  would block.
- A run that fails writes no `OUTPUT`, and an `OUTPUT` that is the FASTA, its `.fai`,
  `.gzi` or `.dict`, or the `INTERVALS` file exits 1 before anything is read. With
  `O=/dev/stdout` or `-o -` the list is made in the system temporary directory and copied
  to standard output once the walk has finished, so a failed run prints nothing.
- The Picard face of `NonNFastaSize` without `OUTPUT` prints the count on standard
  output, as every BAMmetrics tool does; Picard requires `OUTPUT`.
- `ScatterIntervalsByNs` writes an `OUTPUT` named `.gz` as BGZF, as the interval layer
  writes every interval list (above).
- Same as Picard: a `.dict` line with bytes that are not UTF-8 is decoded as the JDK
  decodes it, so an encoded surrogate (`ED A0 80`) in an `@SQ` field is one U+FFFD in
  the `OUTPUT` of `ScatterIntervalsByNs`.

## MergeSamFiles and ReorderSam

- `MergeSamFiles SORT_ORDER=unsorted` writes the records of the first input, then of the
  second, and so on. Picard merges them by `System.identityHashCode`, an order that
  changes from run to run (docs/07 D121).
- `MergeSamFiles` over inputs that are not all in `SORT_ORDER` sorts them; records that tie
  in the sort (one read name in two read groups, under `queryname`) come in input order.
  Picard hands its sort the records in hash order, so the tie can come the other way
  (D122).
- `MergeSamFiles SORT_ORDER=duplicate` on two or more inputs that are all in duplicate
  order exits 2 (D123).
- `MergeSamFiles COMMENT` with a line end exits 2; Picard writes it (D125).
- `MergeSamFiles INTERVALS` reads each input whole and keeps what the index query returns
  (D126). The index must exist, but its bytes are never read: a stale, empty or garbage
  index gives the records the query of a right index returns, where Picard fails or keeps
  none. It opens at most 1,000 inputs.
- `ReorderSam` reads its input in file order. Picard reads an indexed input contig by
  contig in its dictionary's order: the same for a coordinate-sorted input (D127).
- A `SEQUENCE_DICTIONARY` file read whole (a `.dict`, an interval list, SAM text) holds
  at most 256 MiB, a BAM or CRAM header text at most 64 MiB.
- `ReorderSam` refuses a dictionary length below 1 or over 2^31 - 1 (`LN:0`, a VCF
  `##contig` without a length); Picard with `ALLOW_INCOMPLETE_DICT_CONCORDANCE` and
  `ALLOW_CONTIG_LENGTH_DISCORDANCE` writes a BAM whose header samtools cannot read (D130).

## FixMateInformation and FilterSamReads

- `FixMateInformation` without `OUTPUT` writes the fixed records under a temporary name
  beside the input and renames them over it, keeping its mode and any symbolic link to
  it. Picard moves the input to `<input>.old` first (and fails when that name exists),
  writes a new file of the default mode, and leaves the index and MD5 under its temporary
  name (`x.bam.being_fixed.<n>bam.md5`) with a warning; BAMmetrics writes `x.bai` and
  `x.bam.md5`. An input that is SAM text, a CRAM, a BAM named `.sam` or `.cram`, or not a
  regular file is a usage error without `OUTPUT` (exit 2 on the verb, 1 on the Picard
  face): Picard writes BAM bytes under that name.
- `FixMateInformation` with several inputs that are not all `SO:queryname` takes them one
  after the other. htsjdk's merge compares the identity hash codes of two records there,
  an order that changes from run to run; the name sort that follows gives one order but
  for records whose names, flags and `HI` are equal across inputs.
- In a chain, `fix-mate-information` sorts by name even when the stream says
  `SO:queryname`. The tool on its own takes such records as they come; the two agree on a
  stream in htsjdk's queryname order (`sort-sam`), and on another order where Picard's
  presorted queryname writer would fail, the step sorts.
- `FilterSamReads WRITE_READS_FILES=true` writes both `.reads` files from its one read of
  `INPUT`; Picard reads `INPUT` once more and `OUTPUT` back. A run that fails leaves no
  `.reads` file (Picard leaves the input's). A `.reads` name that is an input or `OUTPUT`
  is a usage error (exit 2 on the verb, 1 on the Picard face).
- `FilterSamReads` compares a read list name with a record name byte for byte, a name of
  the list decoded as UTF-8 and each character at most U+00FF taken as one byte. A SAM text
  record whose name holds a character above U+00FF keeps its low byte (as every BAMmetrics
  tool reads SAM text), so no list name matches it; Picard compares the Java strings.
- `FILTER=includeJavascript` and `JAVASCRIPT_FILE` are a usage error (exit 2 on the verb, 1 on
  the Picard face; docs/07 Q6).

## DownsampleSam and PositionBasedDownsampleSam

- The `@PG` line holds the BAMmetrics command line (`CL`) and version (`VN:bammetrics
  <version>`); its `ID`, `PN`, `rs` and the absence of `PP` are Picard's. The harness
  compares the `@PG` IDs and PP.
- `DownsampleSam RANDOM_SEED=null` draws its seed from the clock and the process id, where
  Picard calls `new Random().nextInt()`. Neither run can be repeated; both print the seed
  and write it as `rs`.
- `DownsampleSam STRATEGY=HighAccuracy` and `Chained` hold at most 50,000,000 read names
  (decided or in the current chunk; about 6.5 GiB). The next new name exits 1 with an error
  that names `STRATEGY=ConstantMemory`, which holds none. Picard holds every name until
  the JVM runs out of memory (docs/07 D138).
- A read name from SAM text with a character above U+00FF is hashed (ConstantMemory) and
  ordered (HighAccuracy) by the low byte of each UTF-16 unit, as BAMmetrics holds SAM
  text; Picard uses the whole unit. The SAM specification allows printable ASCII in a
  name, where the two agree.
- A `.cram` `OUTPUT` is a CRAM, which differs from the one Picard writes (section CRAM output).
- A BAM header line that repeats a tag (`@PG ... rs:1 rs:2`) or has a tag with no value
  (`rs:`) exits 1 in every tool (`the header could not be read: invalid record`): noodles
  refuses it. Picard fails too at the default `VALIDATION_STRINGENCY=STRICT` (`Error
  parsing SAM header`) and reads it under `LENIENT` or `SILENT`. Such a line in SAM text
  is read as htsjdk reads it at each stringency. The SAM specification allows neither.
- `PositionBasedDownsampleSam` refuses standard input and pipes with exit 2: it reads its
  input twice. Picard opens `INPUT` three times and its later reads of a pipe find no
  record.

## CompareSAMs and CheckTerminatorBlock

Picard behavior kept, each checked against Picard 3.5.0
(`tests/concordance/test_compare_s_a_ms.py`):

- The strand is never compared (docs/04 Q-018). `SamComparison.alignmentsMatch` tests
  `left.getReadNegativeStrandFlag() == left.getReadNegativeStrandFlag()`, so two records
  at one reference name and start match on either strand.
- `LENIENT_LOW_MQ_ALIGNMENT` matches a pair whose mapping qualities are both at most
  `LOW_MQ_THRESHOLD`. Picard's help says below; its code tests `<=`.
- A key (read name and read end) a file gives twice at one place holds its last record:
  the maps of the coordinate and unsorted walks replace the earlier one. The second
  record of the other file then counts in `MISSING_LEFT`, so a file with such a key
  differs from itself (the foundation corpus does, by its 32 QC-failed copies).
- A queryname-sorted pair whose right file ends before the left exits 1 with no result.
  Picard counts the left records that remain and then reads the current record of the
  ended left file, which throws (`Cannot call next() on exhausted iterator`). BAMmetrics
  exits 1 there with an error that says so.
- The queryname walk merges by name in byte order, then unpaired, first, second. A file
  in `samtools sort -n` order (its natural order) is not in that order where the two
  differ, and the counts are what the merge gives, in both tools.
- `SO:unknown`, and an `SO` value htsjdk does not know, exit 1 (`Unrecognized sort order
  (unknown) found.`).
- An `SO` value htsjdk does not know (`bogus`, `Coordinate`) prints as `unknown` on the
  `Sort order differs.` lines, in a BAM, a CRAM and SAM text: htsjdk's `setAttribute`
  stores it that way.
- A record whose reference index or mate reference index is outside the dictionary,
  a secondary or supplementary record too, exits 1 at any stringency (`Reference name
  for '77' not found in sequence dictionary.`): htsjdk resolves both names of every
  record it decodes.
- A `@RG DT` prints as htsjdk holds it: read as a date and written back in the time zone
  of the process. Two `DT` values that name one instant in two zones are equal.
- The `COMPARE_MQ` histogram keys (`LEFT,RIGHT`) are in text order: `10,3` before `2,2`.
- `LENIENT_DUP` reads `MC` on a pair whose mate is mapped only when two or more pairs
  differ in their duplicate flag; one pair alone counts 1. An unmapped record with a
  mapped mate and no `MC` fails only when another differing record ties with it in
  htsjdk's file order (library, reference, unclipped 5' end, orientation): htsjdk reads
  the mate CIGAR of such a record for its score alone, and scores on a tie. `SortSam
  SORT_ORDER=duplicate` and `CollectUmiPrevalenceMetrics` follow the same rule.
- Read names and header values are htsjdk's strings: a BAM's bytes one character each, a
  CRAM's and SAM text's decoded as UTF-8. A BAM that holds `é` as UTF-8 (`C3 A9`) and SAM
  text that spells `é` name two reads; a BAM that holds the byte `E9` and that SAM text
  name one. The queryname walk orders names as `String.compareTo` does, by UTF-16 unit.

Where BAMmetrics differs:

- A BAM or a CRAM is not validated, as for every tool: Picard's default `STRICT` stops
  at a record it finds invalid, so the harness runs Picard with
  `VALIDATION_STRINGENCY=SILENT`. SAM text is checked at the stringency given.
- The header of a BAM or a CRAM is read by noodles and is not checked at the stringency
  given. Picard's default `STRICT` refuses a BAM header with an `SO` value htsjdk does not
  know; BAMmetrics prints the difference with `unknown`, as Picard does at `SILENT`.
- Three header shapes htsjdk reads and noodles refuses exit 1 (`not a BAM or CRAM file`
  for a BAM, `cannot be read` for SAM text): an `@HD VN` that is not `MAJOR.MINOR`
  (`1.6.1`; Picard prints `File format version differs.` at every stringency), and, in a
  BAM at `SILENT` or `LENIENT`, an empty `SO:` (Picard prints `File 2: null`) and a tag
  given twice in one line (Picard keeps one value). At Picard's default `STRICT` the last
  two fail in both tools.
- A file that is neither SAM, BAM nor CRAM exits 1 before the comparison. htsjdk opens any
  text as SAM text with an empty header and reads its lines only when records are
  compared, so against a file of another sort order Picard prints the header differences
  and `SAM files differ.`. Both exit 1.
- An `OUTPUT` that is one of the two inputs, by name or by device and inode, is refused
  before the read; Picard writes over it. A failed run writes no file.
- `LENIENT_DUP` finds each swapped representative through an index of the left file's
  duplicate sets where Picard walks the set for every unflagged record; the count is the
  same and the work is linear in the set (`compare_sams/duplicates.rs`).
- `LENIENT_DUP` holds in memory what it reads back from its two sorts: one name per
  record of every left duplicate set of two or more records, the names matched so far and
  one set whole, about 470 bytes for each pair whose duplicate flags differ (257 MB for
  400,000 such pairs in one set). The sorts spill; this index does not. Picard holds the
  `SAMRecord`s of the same sets.
- A CRAM whose read names hold a byte outside printable ASCII is refused by the CRAM
  reader (`invalid name`), for every tool; Picard reads it and decodes the name as UTF-8.
- A record waiting for its partner holds its name and 48 bytes (233 bytes a record at
  the peak of 8.4 million; under `LENIENT_DUP` also its fixed fields, CIGAR, `RG` and
  `MC`, 418 bytes), where Picard holds the `SAMRecord`. The worst case is the same:
  every primary record of both files in a coordinate walk of two files that share no
  read, every primary record of the left file in an unsorted walk.
- Error texts are BAMmetrics' own where Picard prints a Java exception; `Unrecognized sort
  order (unknown) found.` and `Mate CIGAR (Tag MC) not found` are Picard's.
- The verb prints Picard's standard output lines on standard error, so standard output
  holds the metrics file alone; `-q` drops them. The Picard face prints them on standard
  output and writes no metrics file without `O=`, as Picard does.
- `CheckTerminatorBlock` refuses a path that is not a regular file (a named pipe, a
  socket, a device) without opening it. Picard opens it, reads a size of 0 and prints
  `DEFECTIVE`; opening a pipe with no writer never returns.
- The `check-terminator-block` verb prints the name on standard output (or `-o`); the
  Picard face prints it on standard error, where Picard prints it.

## VCF writer and the variant stream

The writer (`crates/core/src/vcf_writer.rs`, docs/chaining.md section 33) is held to
Picard `VcfFormatConverter` line for line (`tests/concordance/test_vcf_writer.py`).
Where it differs:

- A plain `.vcf` gets tribble's `.idx` beside it, as Picard's does (`write out.vcf
  --index`, `CREATE_INDEX`). It differs from Picard's only in the file URI, size and time
  it names, which are each side's own; `-o r.vcf` writes no index (docs/07 D238 as
  amended in W17). When the two index kinds score the same, htsjdk picks one by a
  `HashMap` order that changes between runs; BAMmetrics picks the interval tree.
- The `.tbi` of a `.vcf.gz` differs from Picard's in its bytes: its offsets are those
  of this writer's BGZF blocks. Every whole-contig and 200-base `tabix` query returns
  the same records (D240).
- A header over 64 MiB or a line over 16 MiB fails the read with exit 1 and no file;
  htsjdk reads any length (D245).
- A BCF 2.1 source is read and `write r.bcf` writes one since W20; see the BCF section
  below.
- Standard input is never a VCF source: a chain reads alignments from `-` (D241).
- A record that starts or ends past 536,903,680 fails the `.tbi` in both tools; Picard
  with an `ArrayIndexOutOfBoundsException`, BAMmetrics naming the record. Neither writes
  a CSI index.
- `SplitVcfs` and `MakeSitesOnlyVcf` write the `.idx` beside a plain output as Picard
  does (docs/07 D246 as amended in W17). The VCFs are Picard's byte for byte.
- A failed `SplitVcfs` or `MakeSitesOnlyVcf` leaves no file; Picard leaves the VCFs it
  began (D249). `SNP_OUTPUT` and `INDEL_OUTPUT` naming one file exits 1.
- `RenameSampleInVcf` refuses an `OUTPUT` that is the `INPUT` (Picard truncates it) and a
  failed run leaves no file (D257). A chain step refuses a `NEW_SAMPLE_NAME` with a tab or
  a carriage return, which the Picard face and the verb write verbatim as Picard does.
- `MakeVcfSampleNameMap` exits 1 when more than 8 inputs fall into one bin of Picard's
  `HashMap` of 64 slots or more, whose order BAMmetrics does not model (D250); no real
  set of paths is known to do so.
- `SplitVcfs SEQUENCE_DICTIONARY` holds at most 128 MiB of text and 4,000,000 `@SQ`
  lines (D253); a larger one exits 1. Picard reads any size.
- In a chain, `make-sites-only-vcf` under `--validation-stringency` `LENIENT` or `SILENT`
  exits 2 (D254). The tool alone writes keys the header lacks there, as Picard does.
- The verb `make-sites-only-vcf` exits 2 for an output name htsjdk cannot type (`o.txt`,
  `o.VCF`); the Picard face exits 1, as Picard does.
- `UpdateVcfSequenceDictionary`, `FilterVcf`, `FixVcfHeader` and `GatherVcfs` refuse an
  `OUTPUT` that is an input by device and inode before any byte (Picard truncates or
  empties it), and a failed run leaves no file and keeps an earlier `OUTPUT` (Picard
  leaves a partial VCF, a partial `.idx` or 0 bytes; `GatherVcfs` deletes the earlier
  file) (D262, D265, D266, D268). `FixVcfHeader` also refuses `HEADER` as `OUTPUT`.
- `UpdateVcfSequenceDictionary SEQUENCE_DICTIONARY` holds at most 256 MiB of text and
  4,000,000 `@SQ` lines (D263); a BCF dictionary is read by its `##contig` lines since W20.
- `FilterVcf` rejects `JAVASCRIPT_FILE` (`JS`) as an unknown option (D16).
- After `filter-vcf` in a chain, `write r.vcf.gz --index` writes a `.tbi` that lists the
  header's contigs; the tool alone lists only the contigs with records, as Picard (D264).
  The VCF text is the same.
- After `fix-vcf-header` in a chain, a bare INFO flag reads back as `FLG=.` in the next
  step (D260). `fix-vcf-header` without `--header` is not a chain step (D258), and the
  verb refuses standard input.
- `FixVcfHeader` on a `.vcf.gz` with a record on a contig the new dictionary lacks exits
  1 with its own message; Picard throws a `NullPointerException` (D266). Its log lines
  are not printed.
- `GatherVcfs` in block-copy mode deflates again the one block of each later input that
  holds both header and records; its bytes are zlib-rs bytes, Picard's are the JDK's.
  Every other block is copied as Picard copies it, and the file inflates to the same
  text (D268). A non-numeric `##contig` `length` matches any length; Picard throws.
  `gather-vcfs` is not a chain step (D259).

## VCF sort, merge and PED tools (wave W18)

- `SortVcf`, `MergeVcfs`, `FindMendelianViolations`, `CombineGenotypingArrayVcfs` and
  `MergePedIntoVcf` refuse an `OUTPUT` (or its index) that names an input, a list file
  or a side file (`TRIOS`, `PED_FILE`, `MAP_FILE`, `ZCALL_THRESHOLDS_FILE`) by device and
  inode before any byte; Picard truncates it. A failed run leaves no new file and keeps
  an earlier `OUTPUT`; Picard leaves a header-only, partial or empty file (D276). A BCF
  input is read and a `.bcf` output written since W20 (D277 as amended).
- `SortVcf` puts records of one place in the order of JDK `Arrays.parallelSort` for the
  processor count of the host, as Picard on the same machine; Picard on a machine of
  another size orders them differently (D275). The sort spills at 500,000 records or
  256 MiB whatever `MAX_RECORDS_IN_RAM` says; that option sets only Picard's write regime
  and run boundaries (D274). At common-pool parallelism over 1 a run of over 8,192 records
  waits in a plain temporary file (109 bytes a record) until its order is known; at
  parallelism 1, or runs of 8,192 or fewer, none waits (D275). A missing input names the
  system's error (D278).
- `MergeVcfs` and `CombineGenotypingArrayVcfs` take at most 1,000 inputs and read each
  by its first bytes, so plain text named `.vcf.gz` reads (Picard fails). Repeated
  `##contig` lines are not detected (D279). A `VCFv4.3` header merges with any other
  version, as in Picard 3.5.0 (D280).
- `CombineGenotypingArrayVcfs` keeps the first input's line where two inputs differ on
  one header key; Picard's choice follows identity-hash order and varies between runs
  (D272).
- `FindMendelianViolations` reads its input whole and needs no index; Picard fails on a
  plain VCF without `.idx` (D273). `THREAD_COUNT` runs one pass. Genotypes are decoded on
  every record, so a malformed genotype on a filtered or non-variant record fails here
  alone. `VCF_DIR` writes a family VCF only for PED rows whose three samples are in the
  VCF and differ; Picard 3.5.0 fails on a founder row after the metrics file and leaves
  an empty family file, and writes header-only files for absent trios (D270). In a
  chain `--vcf-dir` exits 2.
- `MergePedIntoVcf` exits 1 with the exception's class and message on one line and no
  file; Picard prints the stack trace, exits 0 and leaves a partial VCF (D271).
- A header read from a file with `GL` and no `PL` is written without the `PL` line
  htsjdk adds; a merged header gains it (D281).

## Chain files, FASTA and GFF tools (wave W19)

- `LiftOverIntervalList`, `LiftoverVcf`, `ExtractSequences`, `NormalizeFasta` and
  `SortGff` refuse an `OUTPUT` or `REJECT` that names an input (`INPUT`, `CHAIN`,
  `SEQUENCE_DICTIONARY`, `INTERVAL_LIST`, the reference and its index files) or the other
  output, by device and inode, before any file is opened; Picard overwrites it, and
  `SortGff` sorts in place. A failed run leaves no new file and keeps an earlier
  `OUTPUT`; Picard leaves an empty, header-only or partial file (D288). A `.gz`, `.gzip`
  or `.bfq` output is BGZF where Picard writes plain gzip; the inflated bytes are equal
  (D289).
- `LiftOverIntervalList` exits 1 after writing both files when any interval was rejected,
  as Picard does; Python returns the lifted rows and does not raise (D283). A VCF
  `SEQUENCE_DICTIONARY` with no `##contig` line fails with `NullPointerException`, a text
  inferred from the source (D293).
- `LiftoverVcf` without `WARN_ON_MISSING_CONTIG` exits 1 with no file on a lift to a
  contig the target lacks; Picard leaves `OUTPUT` and `REJECT` at 0 bytes (D284). The
  target is read one contig at a time through its `.fai`, two held at most (D285). The
  warning of a reversed value outside 0 to 1 names the variant as `<contig>:<start>`
  (D294). A key the header lacks past `MAX_RECORDS_IN_RAM` is named at the final write,
  the first in sorted order (D295). In a chain the target is the step's own
  `--reference-sequence`; the chain's `-R` exits 2 (D282).
- `NormalizeFasta` and `ExtractSequences` write the JVM's UTF-8 bytes for a byte over
  0x7F (2 for a name byte, 3 for a base byte). `LINE_LENGTH=0` exits 1 with Picard's
  `ArithmeticException` text and no file (D287). Both stream: no sequence or interval is
  held whole, so a sequence of 2^30 bases or more is written where Picard fails (D296).
  `NormalizeFasta` refuses a plain-gzip FASTA read through its `.fai` (D297).
- `ExtractSequences` compares contig names of the list and the `.dict` even when both
  hold equal `M5` values (D299).
- `SortGff` never prints htsjdk's debug `hi` on standard output (D286). Inside a spilled
  run a column-count error names line 2, a parent miss prints the bare
  `NullPointerException`, and the first error is the first in sorted order (D298).
- The chain reader and the GFF3 codec stop at a line over 64 MiB (D291). A chain
  `HashSet` bin of 9 or more colliding chains keeps list order (D292).
- `CreateSequenceDictionary` ignores a `.dict` beside the FASTA; Picard cuts each
  sequence at that dictionary's length (D290).

## BCF and VcfFormatConverter (wave W20)

- A file whose first bytes are `BCF` is read as a BCF whatever its name, and a `.bcf` that
  holds VCF text is read as text. Picard goes by the `.bcf` name (case-sensitive): it reads
  a BCF named `.vcf` as text and fails (D302).
- A BCF 2.2 or a BGZF BCF (what bcftools writes) fails with Picard's sentences, as Picard
  fails; a BCF inside gzip fails with the magic sentence (D303).
- A value count longer than the bytes left in its block fails with BAMmetrics' own
  sentence before anything is allocated; htsjdk allocates first and runs out of memory or
  throws `Illegal Capacity` (D307). A record is decoded whole before the next is read, so a
  file with a genotype error in one record and a site error in the next names the first,
  where Picard names the second (D306).
- A failed run that writes a `.bcf` leaves no file and keeps an earlier `OUTPUT`; Picard
  leaves a partial `.bcf`. A header with no `##contig` line, or a `Flag` line whose
  `Number` is not 0, fails before any file is made (D311).
- `MergePedIntoVcf` with a `.bcf` `OUTPUT` exits 1 at the first record with a threshold
  row, with the `ClassCastException` Picard prints; Picard prints the trace, exits 0 and
  leaves a header-only file. `CombineGenotypingArrayVcfs` with a `.bcf` `OUTPUT` fails with
  `GTWriter`'s `Couldn't find allele offset` sentence, as Picard, and leaves no file (D316).
- The INFO map order of a line a tool changed is computed through htsjdk's `HashMap`
  copies; a bucket that Java turns into a tree (9 keys in one bucket of a table of 64
  slots or more) keeps the order before the tree, where Picard's could differ (D312).
- `VcfFormatConverter REQUIRE_INDEX` checks that the index file exists and reads the input
  whole; Picard opens the index (D318). The `.bcf.idx` and `.vcf.idx` equal Picard's with
  the URI, size and time masked.
- A ploidy-0 sample beside called samples is copied into a `.bcf` and fails a VCF output
  with htsjdk's `GTs cannot be missing` sentence, as in Picard. A tool that reads
  genotypes from the printed line sees that sample as a no-call `.`; htsjdk sees no
  alleles (D305).
- `VcfFormatConverter` is not a chain step; `write r.bcf` and `-o r.bcf` write the same
  file (D319).
- `BedToIntervalList SD` as a VCF or a BCF is still read as SAM text with no `@SQ` (D322).

## FASTQ and uBAM tools (wave W22)

Decision numbers are the rows of docs/07 (D324 to D368).

- A FASTQ input is gzip when its first byte is 0x1f, whatever its name; Picard goes by the
  name (`.gz`, `.gzip`, `.bfq`) and fails on a gzip file under another name (D325).
- `.fastq.gz`, `.gzip` and `.bfq` outputs are one gzip member with Java's header deflated by
  zlib-rs. The inflated bytes equal Picard's; the compressed bytes and the `.md5` of a gzip
  file do not (D324). Plain FASTQ equals Picard's byte for byte.
- Java exceptions (`NullPointerException`, `ClassCastException`,
  `StringIndexOutOfBoundsException`, `ArrayIndexOutOfBoundsException`) become sentences that
  name the record or the line; both tools fail on the same inputs (D327, D330, D341, D350,
  D356). Picard's INFO log lines are not printed (D335).
- A failed run leaves no file and the files of a run commit as one set; Picard leaves the
  headers and FASTQ files it had opened (D333, D339, D354).
- `FastqToSam` refuses before any file is made: `SORT_ORDER=unknown` (D331), a read name
  with a tab (D328), `USE_SEQUENTIAL_FASTQS` on a pipe (D332). A base outside the BAM table,
  a `*` sequence and a name over 254 bytes fail for SAM text output too (D329). A FASTQ line
  over 16 MiB fails (D326). `RUN_DATE` is written in UTC (D334).
- `SamToFastq` holds records waiting for their mate in memory, at most 4 GiB, then fails
  naming `sort-sam --sort-order queryname` (D340). Two outputs on one file are refused
  (D338). SAM text names beyond Latin-1 are written as their low byte (D342).
- `RevertSam` refuses `SORT_ORDER=unknown` on an input of another order, an `OUTPUT_MAP`
  read group the header lacks, a `SEQ *` record with `XB` and `XQ`, a CRAM per read group and
  an `@RG` ID that leaves `OUTPUT` (D344 to D349, D353). Lengths that differ after the `OQ`
  restore fail for SAM text too (D347). `SANITIZE` over `MAX_DISCARD_FRACTION` leaves no file
  (D348). Quality detection reads the input once, so a pipe works (D351).
- `BamToBfq` reads a CRAM with `REFERENCE_SEQUENCE`; Picard fails without a reference
  (D355).
- In `chain`, a `.fastq` source needs `fastq-to-sam` as step 1; `qc` is refused on it
  (D361, D362). `revert-sam` refuses `OUTPUT_BY_READGROUP`, `OUTPUT_MAP`, `SANITIZE`,
  `MAX_DISCARD_FRACTION` and `KEEP_FIRST_DUPLICATE` (D363). `write r.fastq` and
  `bam-to-bfq` are refused (D365). `SortSam`, the record-editing tools, `GatherBamFiles`
  and `FixMateInformation` refuse `OUTPUT=x.fastq`, where Picard writes BAM bytes (D366).

## Adapter clipping and MergeBamAlignment (wave W23)

Decision numbers are the rows of docs/07 (D370 to D384).

- `MarkIlluminaAdapters` to a CRAM `OUTPUT` strips `XT` only from the record or pair of the
  threshold call, as on the BAM path. Picard's CRAM writer still holds the records of its
  open container and strips those too. SAM and BAM output equal Picard's (D370).
- The marker holds no record. Picard keeps every tagged record before the threshold, for ever
  with `PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN` under 1; the output is equal (D371).
- At the threshold the stripped record has its tags set again as htsjdk does: `B:C`, `B:S` and
  `B:I` become `B:c`, `B:s` and `B:i` over the same bytes. Equal to Picard (D372).
- A failed run of either tool leaves no file. Picard leaves a partial `MarkIlluminaAdapters`
  `OUTPUT` and a 0-byte `MergeBamAlignment` `OUTPUT`. `NUM_ADAPTERS_TO_KEEP <= 0` and a
  negative `ADAPTER_TRUNCATION_LENGTH` fail before the input opens (D373).
- Picard's INFO and WARN lines (`Processing SAM file(s)`, `Wrote N alignment records ...`,
  the retry warning, the dictionary-tag warning) are not printed (D374).
- Java exceptions without a Picard sentence are bammetrics sentences that name the record:
  `Inappropriate call if not paired read`, a uBAM that ends after the first of a pair,
  `ALIGNED_BAM` dictionaries that differ, a hit with no fragment alignment, a hard clip on a
  record without qualities, an `MC` whose mate reference is not in the dictionary (D375).
- `MergeBamAlignment` sorts an aligned input that is out of query-name order and walks it
  again with the same `Random(1)`, as Picard does; the input is read twice. A uBAM that is not
  a regular file fails with Picard's sentence and the first error (D376).
- `R` needs its `.fai` as well as its `.dict`; Picard reads an unindexed FASTA (D377).
- `READ1_TRIM` or `READ2_TRIM` past the read fails on every `SORT_ORDER`; Picard fails only on
  coordinate output and writes an invalid record on the others (D378).
- The output header is built before the first aligned group is read, and a negative
  `MIN_UNCLIPPED_BASES` fails before the files are checked: a run with two errors can report
  the other one first (D382).
- `mark-illumina-adapters` is a chain transform (stream `adapters`, `--metrics` required);
  `merge-bam-alignment` is refused as a step (D379, D380).

## Mate-CIGAR duplicate marking (wave W24)

Decision numbers are the rows of docs/07 (D386 to D402).

- A failed `MarkDuplicatesWithMateCigar` or `SimpleMarkDuplicatesWithMateCigar` leaves no
  file: `OUTPUT`, its `.bai` and `.md5` and `METRICS_FILE` are written through `AtomicFile`.
  Picard leaves a partial `OUTPUT` (D392).
- Picard's INFO and WARN lines (`Processed N records`, `Found N records with no mate cigar
  optional tag.`, `Marking N records as duplicates.`, `Found N optical duplicate clusters.`,
  the `PG` warnings, `Skipped optical duplicate cluster discovery`) are not printed. The
  window error carries the held record as SAM text; Picard prints both records on standard
  error (D394).
- A malformed `MC` fails `Read NAME has a mate cigar ("MC") tag that is not a CIGAR: TEXT`,
  a non-string `MC` `Read NAME has a mate cigar ("MC") tag that is not a string`, where
  Picard throws `IllegalArgumentException` and `SAMException`. `SimpleMarkDuplicatesWithMateCigar`
  keeps Picard's words (D390).
- An end that never gets a result and has no unmapped tail fails `Read NAME was never
  resolved as a duplicate or not: its other end never reached the mark queue`. Picard 3.5.0
  dies with a `StackOverflowError` (D391).
- Under `DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH`, an unmapped record with
  a mapped mate and no `MC` that a tie scores fails `Read NAME has a mapped mate but no mate
  cigar ("MC") tag, which DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH needs`;
  Picard throws a `NullPointerException` (D396).
- `BLOCK_SIZE` below 0 fails `maxRecordsInRamQueue must be >= 0` before the input opens;
  Picard fails at the first buffered record, so a run whose records all lie in the unmapped
  tail succeeds there. `MAX_RECORDS_IN_RAM` below 0 (`MarkDuplicatesWithMateCigar`) and
  below 1 (`SimpleMarkDuplicatesWithMateCigar`) are refused the same way (D395, D401).
- `MINIMUM_DISTANCE=-1` is `max(2 * read length, 100)`, as Picard's code has it; its help
  text says "smaller" (D389).
- `SimpleMarkDuplicatesWithMateCigar` writes no `@PG` line and removes every record's `PG`
  tag unless `PROGRAM_RECORD_ID=null`, as Picard does. It accepts and ignores the options
  `MarkDuplicates` has and it never reads (D393, D397).
- Every record is written with its tags in htsjdk's order, as Picard writes them. A CRAM
  `OUTPUT` holds Picard's records with the tags in bammetrics' CRAM writer order (D399).
- As chain steps, `mark-duplicates-with-mate-cigar` streams, spills held records outside
  the plan's disk estimate and refuses `MAX_RECORDS_IN_RAM`, since it holds `--sort-memory`
  bytes (D387); `simple-mark-duplicates-with-mate-cigar` holds the stream
  in two sorts (D388). A stream that is not coordinate sorted fails when the step's segment
  starts, not at plan time (D400).
- `SimpleMarkDuplicatesWithMateCigar` fails in both tools on the foundation and exome
  corpora with `Mate CIGAR (Tag MC) not found`: they hold secondary records with a mapped
  mate and no `MC` that `samtools fixmate -m` skips (D396). `MarkDuplicatesWithMateCigar`
  equals Picard on the exome corpus and fails in both tools on the foundation corpus with
  `Records out of order: -1 < 3`: an unmapped record at the end of the file with a mapped
  mate and no `MC` is buffered as Picard buffers it, and its reference -1 is out of order.

## UMI-aware marking and replicate metrics (wave W25)

Decision numbers are the rows of docs/07 (D403 to D426).

- A failed `UmiAwareMarkDuplicatesWithMateCigar` leaves no file: `OUTPUT`, its `.bai` and
  `.md5`, `METRICS_FILE` and `UMI_METRICS_FILE` are written through `AtomicFile`. Picard
  leaves a partial `OUTPUT` (D406). `UMI_METRICS_FILE` is required, as in Picard.
- A record with no read group, or an `RG` the header lacks, fails `Read NAME has no read
  group in the header, so its library is unknown`, NAME the first record of its duplicate
  set. `UMI_TAG_NAME=null` fails `UMI_TAG_NAME is null, so read NAME has no UMI to read`.
  Picard throws a `NullPointerException` at the same record; an empty input passes in both
  (D404, D405).
- htsjdk's and Picard's own messages are kept: `UMIs of differing lengths were found.`,
  `Inappropriate call if not paired read`, the edit-distance and tag-length sentences
  (D419). A second library with `N`-free UMIs fails as it does in Picard, so a
  multi-library BAM passes only when every UMI of the later libraries is `N` only.
- `MINIMUM_DISTANCE`, `BLOCK_SIZE`, `SKIP_PAIRS_WITH_NO_MATE_CIGAR` and `ASSIGNED_UMI_TAG`
  are unknown options. The sentence is the registry's, not Picard's `Unrecognized option`
  (D422).
- The rows of `UMI_METRICS_FILE` come out in the order of Picard's `HashMap`. A bin that
  would turn into a tree (8 libraries in one bin of a table of 64 or more slots) falls back
  to insertion order; no input in the tests forms one (D418).
- Picard's INFO and WARN lines are not printed (D394).
- As a chain step the tool holds the stream in two sorts (D403) and requires
  `--umi-metrics-file`; a stream that is not coordinate sorted fails when the step's segment
  starts (D400).
- `CollectIndependentReplicateMetrics` reads the BAM once and keeps the records that overlap
  a het site, where Picard queries an index. The stand-alone tool still fails `INPUT file
  must have an index.` for an input with no `.bai`, `.csi` or CRAM `.crai` beside it (SAM
  text and standard input included), and never opens the index (D408).
- As a chain tap it needs no index (D409) and refuses a stream whose header lacks
  `SO:coordinate` (D410); a record that starts before the previous one fails naming both.
  `--stop-after` counts duplicate sets after the sort, not records (D411).
- Where Picard throws an exception with no sentence, the tool fails at Picard's point with a
  sentence: a kept site on a contig the VCF header lacks (`VCF record at CONTIG:POS names a
  contig with no ##contig line`), a read with QUAL `*` over a site (`Read NAME has no base
  qualities (QUAL *) at a het site`), `PROGRESS_STEP_INTERVAL=0` (at the first duplicate
  set), and an Integer option given `null` (`OPTION=null: Picard fails here with a
  NullPointerException`) (D412 to D415). A VCF without `##contig` lines passes the dictionary
  check, as Picard's does (D423).
- Picard's progress lines of the replicate tool are not printed. The tool is experimental in
  Picard, but two Picard runs on one input gave equal files, so no output of ours is held
  to a looser tier (D416).
- `--sample` of the verb is the VCF sample (`SAMPLE=` on the Picard face), not the label of
  the `json` forms (D424).

## Haplotype maps and CheckFingerprint (wave W26)

Decision numbers are the rows of docs/07 (D427 to D459).

- Java exceptions with no Picard sentence print a bammetrics sentence at Picard's point:
  an empty allele field of a map line (`Haplotype map record has an empty allele field:
  LINE`, D429), a base quality above 100 at a SNP (`Read NAME has base quality Q at
  CHROM:POS; Picard's error table stops at 100`, D431), a read with no base qualities, a
  VCF sample with neither `GT` nor `PL` at a SNP and a multi-allelic `PL` shorter than its
  alleles need (D450), `GENOTYPES` or a VCF `INPUT` without `##contig` lines (`PATH has no
  ##contig lines, so its dictionary cannot be checked against the haplotype map`, D430) and a
  VCF `SEQUENCE_DICTIONARY` without them for `LiftOverHaplotypeMap` (D449). A `.bcf` `OUTPUT`
  of `ConvertHaplotypeDatabaseToVcf` is refused (Picard fails with a `ClassCastException`,
  D434). Messages Picard or htsjdk throw on purpose print as they are, including
  `For input string: "x"` (D446).
- Messages that quote `vc.toString()` in the VCF form of the map end in `CONTIG:POS` after
  Picard's text up to its colon; the two without a colon end `(PS) at CONTIG:POS` and `HET at
  CONTIG:POS` (D432). A VCF-form record with no `GT` allele and an `AF` flag with no value
  have sentences of their own (D447). A position below 1 reads a byte that matches no allele
  (D448).
- `ConvertHaplotypeDatabaseToVcf` leaves no file on a failure: the map is read and every SNP
  checked against `R` before the VCF opens. Picard leaves a header-only VCF and its `.idx`
  after a reference mismatch (D433). A plain `.vcf` `OUTPUT` with no `.dict` beside `R` is
  refused before any file with htsjdk's `A reference dictionary is required for creating
  Tribble indices on the fly` (D435). `CREATE_INDEX` and `CREATE_MD5_FILE` are accepted and
  ignored.
- `LiftOverHaplotypeMap` exits 101 after `OUTPUT` is written when a SNP does not lift, as
  Picard does. Picard's `WARN Liftover failed for` lines are not printed, and a `.gz`
  `OUTPUT` is BGZF (a gzip reader reads it), where Picard writes plain gzip (D436).
- Block, SNP, read-group and VCF-sample orders come from Java `HashMap` orders ported in
  `java.rs`. A bin that Java would turn into a tree is refused with a sentence that names
  the count (a map with 11 anchor names in one bin of 64 slots; D437, D445).
- `CheckFingerprint` reads the BAM in one coordinate pass and never opens an index. A record
  out of order fails `record NAME is out of order: the input must be coordinate sorted`;
  Picard reads an unsorted header and loses reads (D439). A VCF `INPUT` or `GENOTYPES`
  never opens its `.tbi` or `.idx`; the presence of one makes the records come in
  `TreeSet<Snp>` order as Picard's query gives them (D440).
- A read with no `RG`, or an unknown `RG`, at a SNP fails `Found read with no readgroup:
  NAME in file: INPUT`, whatever `VALIDATION_STRINGENCY` says.
- A dictionary mismatch prints `Dictionary in INPUT does not match dictionary in OTHER:` and
  htsjdk's cause on the same line (D443). On a VCF the check compares names and lengths; a
  `##contig` `md5` and `assembly` are neither compared nor printed (D451).
- `TEST_EXPECTED_SAMPLE_ALIAS` is an unknown option, as in Picard 3.5.0. The two
  `EXIT_CODE_WHEN_*` options act as `System.exit(int)`: the low 8 bits (300 exits 44). Barclay's
  usage sentences print as they are and exit 2 on the verb and 1 on the Picard face, as
  every usage error on that face does (D453, D458). The default exit 2 for no valid checks
  equals bammetrics' usage-error code.
- Picard's ERROR line for no valid checks and its INFO and WARN lines are not printed
  (D374).
- The order of the read-group rows hashes the input's file URI. In a chain the URI is the
  source as typed, and standard input is `/dev/stdin`, so a staged run from another path can
  print the same rows in another order (D441). The tap is refused on a VCF stream (D442).
- A chain exits with the largest status of its taps when no step failed, and `--resume`
  keeps it in manifest 2 (D438, D452). No other chain behaves so.
- `StrictMath.log10` and `pow` are ported from fdlibm and held bit for bit to a JVM table
  (D427); Picard's evaluation order of the probabilities is kept (D428). The 100 seeded
  tier C cases give every cell equal as printed (D444).
- The wrapper of `check-fingerprint` has no input for a CRAM reference, and Python
  `check_fingerprint` without `genotypes` or `haplotype_map` raises `InputError`, as the
  Picard face does for a missing file (D457, D459).

## Crosscheck family (wave W27)

Decision numbers are the rows of docs/07 (D461 to D487).

- `NUM_THREADS` below 1 exits 1 before any file is read, with the cause Picard 3.5.0 throws
  (`maximumPoolSize must be positive` at 0, `corePoolSize must be non-negative` below 0).
  Files are fingerprinted on `min(N, files, 256)` threads and put into the first map in file
  order, so every `NUM_THREADS` gives the same rows (D462). At 4 threads Picard's own order
  can vary; the tier C gate compares by key within 1e-5 relative (D474).
- The row order follows Picard's chain of Java maps: a `ConcurrentHashMap` of the first map
  ported for one inserting thread and held to a JVM table (D463), then the capped map, the
  `groupingBy` map and the by-sample maps. A bin Java would turn into a tree is refused
  with a sentence that names the count (D464).
- A group of three or more files merges in map order, the first member deep-copied and
  capped again; Picard merges into an identity-hashed set whose order cannot be matched. The
  last printed digit may differ for such a group; none did in the 60 configurations (D465).
  Picard's operation order of the capped sums is kept and its `-0` residues print as Picard
  prints them (D466).
- `MATRIX_OUTPUT` is written in the `en_US` locale: grouping, up to 4 fraction digits,
  `HALF_EVEN`. Picard uses the JVM's default locale (D467).
- An `@RG` without `SM` fails at `STRICT` with htsjdk's sentence. Under `LENIENT` and
  `SILENT` Picard fails with a `NullPointerException` when it compares the group; bammetrics
  exits 1 before the read with `Read group ID in FILE has no SM tag` (D468).
  `TEST_INPUT_READABILITY=false` with a missing input fails with htsjdk's `Cannot read
  non-existent file: URI`, where Picard prints the JDK's `FileNotFoundException` (D469).
  `REQUIRE_INDEX_FILES=true` on a VCF without an index prints tribble's sentence, the one
  Picard reaches (D481).
- A line of a sample, index or individual map with an empty column is refused: Picard reads
  it as null and fails with a `NullPointerException`; a line shorter than the first is
  refused where Picard pads it with null. Comment lines and empty lines are skipped, as in
  Picard (D478). Two groups that merge to equal details are refused (D480).
- `CrosscheckReadGroupFingerprints` with `CROSSCHECK_SAMPLES` or `CROSSCHECK_LIBRARIES`
  writes the matrix as `OUTPUT` and no metrics file; Picard writes its metrics to
  `/dev/null`, which bammetrics never opens. With `--format json` the verb writes an empty
  document beside the matrix (D470, D485).
- `ClusterCrosscheckMetrics` has three sentences for Java exceptions: a row with no
  `LOD_SCORE` (`NullPointerException`, D471), rows of another metrics class
  (`ClassCastException`, D472) and no `OUTPUT` (Picard clusters, then throws; bammetrics
  refuses before the read, D473). The reader's messages are htsjdk's. The header prints
  `LOD_THRESHOLD=5` where Picard prints `5.0` (D486).
- As chain taps the two crosscheck tools read the stream as their one `INPUT`. A further
  `INPUT`, `SECOND_INPUT`, a sample or index map of files, `INPUT_INDEX_MAP` and
  `REQUIRE_INDEX_FILES=true` exit 2 before the first read; both are refused on a VCF stream;
  `LEFT_FILE` is the chain source as typed, so the row order of a chain can differ from a
  staged run from another path (D461). `ClusterCrosscheckMetrics` reads a metrics file and is
  not a step.
- Picard's INFO, WARN and ERROR lines are not printed (D374). The exit codes are kept: the
  low 8 bits of `EXIT_CODE_WHEN_MISMATCH` after the files are written, of
  `EXIT_CODE_WHEN_NO_VALID_CHECKS` with no file (both default 1).
- The wrappers carry no `ok_codes` for the two exit codes (D477). `picard_fields.tsv` is
  unchanged: it already held both classes.

## Seeded fingerprint tools (wave W28)

Decision numbers are the rows of docs/07 (D488 to D512). `ExtractFingerprint`,
`IdentifyContaminant` and `CalculateFingerprintMetrics` equal Picard 3.5.0 in every
record and cell on the 250 runs of tier C (D501); the differences below are failures,
refusals and header lines.

- Picard catches every exception of its VCF writer, logs it and exits 0, leaving a
  header-only VCF, a 0-byte file or nothing. BAMmetrics exits 1 with no file, before the
  first record, with Picard's message and `: Picard 3.5.0 logs this and exits 0`. Six causes:
  a written SNP whose alleles both differ from the reference base, a SNP name twice, a
  reference without `.fai`, a reference without `.dict`, an `OUTPUT` with no VCF extension
  and a SNP on a contig the FASTA lacks or past its end (D490). Owner question.
- Three Java crashes are refused with a sentence and exit 1: `LOCUS_MAX_READS` below 0
  (`Illegal Capacity`, D491), a chi-squared test with an expected count of 0
  (`NotStrictlyPositiveException`, D492) and a CRAM `INPUT` of `IdentifyContaminant` or
  `CalculateFingerprintMetrics`, which Picard never passes `REFERENCE_SEQUENCE` for
  (D493). A chain tap on a CRAM source runs on the decoded records.
- `##fileDate` prints the date in UTC where Picard prints the JVM's zone (D496).
  `##reference` is the absolute path of `R` as given, `##source` holds `INPUT` as typed
  and the flipped `CONTAMINATION` through `Double.toString` (D494). Tier C drops `fileDate`
  alone.
- Picard's sublist draw uses a static `Random(42)` that runs on across runs of one JVM.
  BAMmetrics draws from a fresh `Random(42)` per run, which equals Picard in a fresh JVM
  (D498).
- `NUM_HOM_ANY` prints the het count, as Picard 3.5.0 does (D497). `NUMBER_OF_SAMPLING` and
  `GENOTYPE_LOD_THRESHOLD` are parsed with Java's grammar and change nothing (D495).
  `INPUT` of `CalculateFingerprintMetrics` is required: Picard writes the header and three
  empty lines, BAMmetrics exits 1 on the Picard face and 2 on the verb.
- `.bcf` and a non-regular `OUTPUT` (`/dev/stdout`) are refused where Picard writes them
  (D500). No `.md5` is written, as in Picard.
- A merged group of mixed evidence (reads with VCF genotypes, `GT` with `PL` blocks) fails
  with Picard's `Can only merge` sentence for the pair in map order; Picard's outcome
  follows an identity-hashed set (D511). Three or more read groups of one sample merge in
  `fingerprintSamFile`'s `HashMap` order, the first member deep-copied; a last-bit PL flip
  is possible and did not occur in 50 seeds (D499).
- `CALCULATE_BY=null` fails after the files are fingerprinted with a sentence for Picard's
  `NullPointerException` (D495).
- `nextGaussian` of `MersenneTwister` is not ported: no tool draws it (D489).

## ValidateSamFile part 1 (wave W29)

Decision numbers are the rows of docs/07 (D513 to D531). The core example `validate_sam`
equals Picard 3.5.0 byte for byte in the report and in the exit status on the 124 BAMs of
`tests/data/validate_sam` tagged `wave = 29`, in `MODE=VERBOSE` and `MODE=SUMMARY` (D528).
ValidateSamFile is not a registry tool before W31; what the example does not read or check
yet is listed here.

- An exception out of Picard's `doWork` exits 255 with the lines printed so far; the
  example does the same, but writes `OUTPUT` through an `AtomicFile`, so a run that exits
  255 leaves no file and an earlier file at that path whole, where Picard leaves the partial
  file (D515). Owner question. `OUTPUT` naming `INPUT` exits 1 before anything is written;
  Picard truncates the input and fails reading it.
- BAM only. SAM text and CRAM exit 1 naming W30 and W31. The five message sites a BAM cannot
  hold (`INVALID_REFERENCE_INDEX` twice, `INVALID_MAPPING_QUALITY` at 256 and up,
  `MISMATCH_READ_LENGTH_AND_QUALS_LENGTH`, `MISMATCH_SEQ_QUAL_LENGTH`) are ported and unit
  tested; their concordance waits for W30 (D517). No header, read-group, program-record,
  sort-order, tag or index rule runs yet, so the example prints `No errors found` for a file
  that only those rules reject.
- `REFERENCE_SEQUENCE` (`R`) and `IS_BISULFITE_SEQUENCED` exit 1 naming W30,
  `VALIDATE_INDEX` and `INDEX_VALIDATION_STRINGENCY` exit 1 naming W31, where Picard takes
  them. `MAX_OPEN_TEMP_FILES` and `VALIDATION_STRINGENCY` are accepted and change nothing.
  `MAX_OUTPUT=null` exits 1; Picard exits 255 in VERBOSE with nothing printed (D518).
- Pending mates that fill a `HashMap` bin past 8 names (a table of 64 slots or more, which
  Picard iterates as a tree) leave the order BAMmetrics models. The counts do not depend on
  that order: `MODE=SUMMARY` and a run whose pairs all match give Picard's report (the HG002
  exome: `No errors found` in both). A `VERBOSE` run that would print an unmatched or
  mismatched pair after a tree bin exits 1 with a sentence, since Picard prints those lines
  in tree order. The `--many` fixtures of 200,000 records make no tree bin (D525).
- The mate-spill file of `SO:coordinate` input is BAMmetrics' own format in `TMP_DIR`
  (`validate-sam`); at most 64 files are open at once where Picard opens up to
  `MAX_OPEN_TEMP_FILES`. Output does not depend on it (D524).
- Picard's INFO and WARN log lines and the stack trace of a crash are not printed; standard
  error carries `validate_sam: <message>` (D514).
- `ADJACENT_INDEL_IN_CIGAR` of a CIGAR with a quadratic number of pairs is added one step
  per element in SUMMARY and one line per pair in VERBOSE until `MAX_OUTPUT`; the counts and
  lines equal Picard's (D530).
- The SAM text parser of the other tools no longer reports `Padding operator not valid at
  start of CIGAR`, which htsjdk 5.0.0 removed (D526).

## ValidateSamFile part 2 (wave W30)

Decision numbers are the rows of docs/07 (D532 to D548). The core example `validate_sam`
now equals Picard 3.5.0 byte for byte in the report and in the exit status on all 270
cases of `tests/data/validate_sam` (146 tagged `wave = 30`), in `MODE=VERBOSE` and
`MODE=SUMMARY` (D545), with the header, read-group, program-record, sort-order and tag
rules, SAM text, `R=` and `IS_BISULFITE_SEQUENCED`. The three bullets about input kinds and
options in the W29 section above are superseded by this section: SAM text, `R` and
`IS_BISULFITE_SEQUENCED` are read (D543); CRAM, `VALIDATE_INDEX` and
`INDEX_VALIDATION_STRINGENCY` exit 1 naming W31. Still not registered: W31 makes it tool 114.

- An array tag value prints `[I@0` (or `[B@0`, `[S@0`, `[F@0`) where Picard prints the
  identity hash of the Java array (`CG:B:I` raises `CG_TAG_FOUND_IN_ATTRIBUTES` with such a
  value). The expected files hold `[I@<hash>` and the gates rewrite both sides to it
  (D539).
- `REFERENCE_SEQUENCE` needs the `.fai` beside the FASTA (and the `.gzi` of a BGZF FASTA),
  as every reference-reading tool here does. A FASTA with no index exits 1 with a sentence;
  Picard reads it in order and checks NM (D542). Owner question 1.
- An exit 255 at open (a duplicate `@PG` ID, a non-numeric `@SQ` `LN`, a text dictionary
  that differs from the binary one) leaves no `OUTPUT` file, as an exit 255 in the loop does
  (D515, D533); Picard leaves an empty file at that path. Owner question 2.
- The `File <path>, ` slot is written for BAM header codec errors only, as Picard writes it;
  the corpus holds `<path>` for the path of the probe machine (D534).
- Picard's stderr text for the walker's `SAMException`s, a cut gzip member and the other
  crashes is not printed, as in W29; the lines printed before the exception and the exit
  status are equal (D514, D547).
- The header decoder caps a header at 8,000,000 lines and fields and keeps at most
  1,000,000 codec errors; the next one exits 255. Picard has no cap (D532).
- `DUPLICATE_SAM_TAG`, `DUPLICATE_PROGRAM_GROUP_ID`, `MISSING_VERSION_NUMBER`, the `SO`
  site of `HEADER_TAG_NON_CONFORMING_VALUE` and `READ_GROUP_NOT_FOUND` at
  `SamFileValidator` 393 cannot be raised by htsjdk 5.0.0 and are listed with their reason
  in `UNREACHABLE30` (D544).
- A mapped first-of-pair record with a mapped mate and no `MC` under `SO:duplicate` exits
  255 at its first comparison, as Picard does; a `CG` sentinel record under `SO:duplicate`
  compares the stored CIGAR where htsjdk compares the `CG` one (no fixture).

## ValidateSamFile part 3 (wave W31)

- A gzip CRAI beside a CRAM (`x.crai`, `x.cram.crai`) is inflated to at most 1 GiB
  (`bai::MAX_INDEX_BYTES`, the cap of a BAM index). Past it the open exits 255 with nothing
  printed; Picard inflates on until its heap runs out.
- CRAM 2.1 exits 1 with `ValidateSamFile reads CRAM 3.0 and 3.1: <path> is CRAM 2.1`; Picard
  reads it (`c_21`, `departures.tsv`, D555). Accepted by the owner on 2026-12-10. Another CRAM version exits 255
  at open, as Picard does.
- A CRAM header that repeats an `@RG` ID exits 1 (`ValidateSamFile cannot decode a CRAM whose
  header repeats @RG ID <id>`): the decoder's header cannot hold it (D555). Accepted by the owner on 2026-12-10.
- A BAM index over 1 GiB exits 255 with nothing printed (`bai::MAX_INDEX_BYTES`); Picard reads
  it a reference at a time (D553).
- An index chunk that points at a record claiming `block_size` bytes the file does not hold
  prints `Premature EOF. Expected <n> but only received <m>` with the bytes the stream gives;
  Picard allocates `block_size - 32` bytes first and a small heap ends in
  `OutOfMemoryError`. The record's variable part is read and dropped 1 MiB at a time
  (D554).
- The `.bai` or `.csi` is read whole before the walk. A failure past the magic (a cut file, a
  negative count, two metadata bins, a metadata bin without 2 chunks) prints `null` before any
  chunk is checked; htsjdk reads one reference at a time and checks the earlier references
  first. samtools writes none of those shapes (D553).
- A CSI index is walked for the bins below `getMaxBins()` only; the `ArrayIndexOutOfBounds`
  of a `.bai` bin past the array is ported, the CSI form is not.
- CRAM bases: htsjdk's `CRAMReferenceRegion` outlives a slice, so a `no_ref` slice after a
  slice that held bases would restore NM and MD from the stale region. Here a `no_ref` slice
  has no bases (D556). No fixture reaches it.
- A CRAM header `@SQ` with `LN` of 0 or below is given length 1 for the decoder
  (noodles needs `NonZero`); htsjdk validates it as written (D556).
- `LESS_EXHAUSTIVE` runs the exhaustive check, as Picard 3.5.0 does (ValidateSamFile passes
  EXHAUSTIVE whenever `VALIDATE_INDEX` is true); the two messages of
  `lessExhaustivelyTestIndex` cannot print (`UNREACHABLE31`).
- Measured in the last task of W31, equal to Picard and so no difference: a small CRAM with
  every EOF container cut (`c_no_eof_small`: `insert_size.cram` ends in two, both removed)
  ends with exit 255 after its last record, as `c_no_eof` does, and prints no
  `TRUNCATED_FILE`; a samtools `.crai` for a CRAM whose last
  slice holds unmapped reads (`c_crai_unmapped`) is never read and the report is
  `No errors found` (D564). The infra probe `cram_cut` cut one of the two containers and
  printed a clean report.
- The verb `validate-sam-file`, Python `validate_sam_file` and the embed API hold the report as
  text (at most `MAX_OUTPUT` lines); the Picard face streams it. A crash (exit 255) is an
  error with no `OUTPUT` file on the verb, an exception in Python, `Status` code 255 in the
  embed API; embed treats a code of 2 as the report of errors and warnings for this tool only
  (D565).

## CollectSamErrorMetrics part 1 (wave W32)

These hold for the tool, registered as tool 115 in 0.50.0 (wave W33).

- `PRIOR_Q` above 100 exits 1 before the read with `PRIOR_Q must be 100 or less. found value:
  N`. Picard reads the whole file, fails at the end with an `ArrayIndexOutOfBoundsException`
  and writes no file; both exit 1 with no file (D569, D593). Owner question 1.
- A CIGAR with two `D` operators and no `M` or `N` between them (`10M1D2I3D20M`) is counted.
  Picard fails it at the default `VALIDATION_STRINGENCY=STRICT` with `ADJACENT_INDEL_IN_CIGAR`;
  the tool runs no htsjdk CIGAR validation. The two concordance cases for the shape run at
  `SILENT` (D590).
- When two candidate mates match one read in the overlap set, the first in pileup order is
  taken. This is a departure from Picard's order; no fixture holds two candidates
  (D573).
- `assertSameDictionary` compares names, lengths and `AN` of the reference dictionary, the BAM
  and each interval list. htsjdk
  compares `M5` in place of the names when both records carry one. No W32 input has a name
  and `M5` that disagree (D584).
- The reference needs its `.fai`; Picard's walker reads a FASTA without one. A missing `.dict`
  fails with the JVM's helpful `NullPointerException` text for `this.sequenceDictionary`
  (D584).
- `INTERVAL_ITERATOR=true` merges the intervals of the unfiltered VCF records as it reads them
  and holds at most 50,000,000 runs; more than 25,000,000 disjoint runs exit 1 naming
  `INTERVAL_ITERATOR=false`. Picard holds every interval in a list (D583).
- `ERROR_VALUE` and `STRATIFIER_VALUE` take any text other than `null`; Picard's parser
  refuses a value outside its enum with its own usage text. `PROGRESS_STEP_INTERVAL` is parsed
  and unused (D586).
- Writability of the real output names is checked before the read. Picard checks
  `OUTPUT + suffix` without the dot, so it checks a name no file has. Same outcome on an
  unwritable directory: exit 1, no file (D575).
- A `.vcf.gz` with no `.tbi` gets the `.idx` index text (htsjdk's `isTabix` needs the `.tbi`
  to exist), and under `INTERVAL_ITERATOR=true` with no index Picard prints a
  `NullPointerException` from `VCFFileReader.close()`, which the example prints too (D578,
  D592).

## Not in Picard

`CollectCoverageGaps` and `CollectSexCheckMetrics` ([docs/06](docs/06_clinical_checks.md))
have no Picard counterpart, so the concordance harness and the fuzzer never run them. Their
metrics classes are `bammetrics.qc.CoverageGapMetrics` and `bammetrics.qc.SexCheckMetrics`.
The gap depth is the `CollectHsMetrics` per-base depth, and `crates/core/tests/coverage_gaps.rs`
and `tests/python/test_clinical_checks.py` check that `PCT_REPORTABLE` at `MIN_DEPTH=20`
equals `PCT_TARGET_BASES_20X`.

`CollectMtCopyNumberMetrics` (docs/06 section 6, class `bammetrics.qc.MtCopyNumberMetrics`)
has no Picard counterpart either. `tests/python/test_mt_copy_number.py` checks planted copy
numbers exactly and the depths against `samtools depth`. `CollectMultipleMetrics` takes
`PROGRAM=CollectMtCopyNumberMetrics` and writes `PREFIX.mt_copy_number_metrics`; Picard
3.5.0 does not know that program name and refuses it. The default program list is
Picard's.

`CollectAdapterContentMetrics` (docs/06 section 7, class `bammetrics.qc.AdapterContentMetrics`)
has no Picard counterpart either. Oracle tier E: planted truth, then FastQC 0.13.0's Adapter
Content module within 0.1 percentage points per cycle (docs/07 decision D23).
`tests/python/test_adapter_content.py` checks planted percentages exactly and the by-cycle
curve against FastQC on `samtools fastq` of the same BAM. One difference from FastQC is on
purpose: reads are split by read end in one file, where FastQC sees one FASTQ at a time.
The table runs to the longest read of the run, so a read end of shorter reads gets more
cycles than FastQC prints for it; those cycles repeat its last value. On mixed read
lengths the curves are equal (docs/06 section 7.5).
`CollectMultipleMetrics` takes `PROGRAM=CollectAdapterContentMetrics` and writes
`PREFIX.adapter_content_metrics`; Picard 3.5.0 refuses that program name.

`CollectDuplicateByTileMetrics` (docs/06 section 8, class
`bammetrics.qc.DuplicateByTileMetrics`) has no Picard counterpart either.
`tests/python/test_duplicate_by_tile.py` checks the planted counts of
`tests/data/make_tile_bams.py` exactly, and that the `ALL` row equals the `MarkDuplicates`
and `CollectDuplicateMetrics` totals; `tests/concordance/test_duplicate_by_tile.py` does
the same after Picard 3.5.0 `MarkDuplicates TAGGING_POLICY=All`. A pair counts once, on
its first-of-pair record, where `CollectDuplicateMetrics` counts both reads and halves the
sum: the two agree whenever both records of each pair are in the file.

`CollectExonCoverageMetrics` ([docs/exon_coverage.md](docs/exon_coverage.md)) has no Picard
counterpart either; its classes are `bammetrics.qc.ExonCoverageMetrics` and
`bammetrics.qc.GeneCoverageMetrics`. Oracle tier A: each exon's `MEAN_DEPTH` and
`MINIMUM_DEPTH` print as the `mean_coverage` and `min_coverage` of Picard 3.5.0
`CollectHsMetrics PER_TARGET_COVERAGE` for the same interval
(`tests/concordance/test_exon_coverage.py`, 2,674 cells on ten inputs). The other columns
rest on planted truth (`crates/core/tests/exon_coverage.rs`). `samtools bedcov` gives a mean
up to 15.2% higher at the default filters (base quality and mate overlap) and at most 0.55%
higher without them.

`CollectTelomereMetrics` ([docs/telomere.md](docs/telomere.md), class
`bammetrics.qc.TelomereMetrics`) has no Picard counterpart. Oracle tier E: planted truth
(`tests/data/make_telomere_bams.py`, `tests/python/test_telomere.py`, every count exact and
the length estimate equal to TelSeq's formula in Python). The named tool, TelSeq, did not
run (docs/07 decision D29). Against TelSeq, by design: secondary, supplementary and
QC-failed records are not counted and duplicates count only with `COUNT_DUPLICATES=true`
(TelSeq counts all four); a read whose repeat count is above `READ_LENGTH / 6` is kept
(TelSeq drops it); the estimate is computed in double precision (TelSeq: single) and is
empty when more than 5 percent of reads are over 10 percent off the most common length.
`CollectMultipleMetrics` takes `PROGRAM=CollectTelomereMetrics` and writes
`PREFIX.telomere_metrics`; Picard 3.5.0 refuses that program name.

`CollectIndexDepthMetrics` (docs/06 section 10, class `bammetrics.qc.IndexDepthMetrics`) has
no Picard counterpart. Oracle tier E for the depth, which is an estimate: `MAPPED`,
`UNMAPPED_PLACED` and `NO_COORDINATE` equal `samtools idxstats`
(`tests/concordance/test_index_depth.py`), `ESTIMATED_MEAN_DEPTH` stays within 0.5 percent
of `samtools coverage` on corpus t1 and 10 percent on the HG002 exome, and the planted
BAMs of `tests/data/make_index_depth_bams.py` give their values exactly. A CRAM is
refused (docs/07 decision D32).

## Not implemented

`FindMendelianViolations`, `GenotypeConcordance OUTPUT_VCF` (see Options), the
flow-based options of `MarkDuplicates`, CRAM output, SAM output of `MarkDuplicates`
(`chain ... + mark-duplicates + write out.sam` writes it).
`CollectMultipleMetrics` still rejects `PROGRAM=RnaSeqMetrics`: the wrapper does not yet
pass its `REF_FLAT`,
`INTERVALS` and `IGNORE_SEQUENCE` to the RNA collector (Picard runs that program at
`SECOND_READ_TRANSCRIPTION_STRAND` with the run's `INTERVALS` as the ribosomal list).
`CollectDuplicateMetrics` counts no optical duplicates, as Picard's
does (`READ_PAIR_OPTICAL_DUPLICATES` is always 0). `CollectDuplicateMetrics` sorts library
names by UTF-8 bytes; Java sorts by UTF-16 units. The orders differ only for names that
mix characters above U+FFFF with characters from U+E000 to U+FFFF. See [ROADMAP.md](ROADMAP.md).

## Fuzzing

`tests/concordance/fuzz.py` counts a command that fails in both tools apart (`both-err`),
never as agreement. On seeds 1, 2 and 3 (10,000 examples, 177,955 templates, 30,000
commands) there were 0 failures and 522 both-fail commands (1.7%). Every both-fail command
in a 600-example sample of seed 1 (27 of 1,800 commands) was a `CollectMultipleMetrics` run
whose `CollectAlignmentSummaryMetrics` had a category with reads and no PF read, the
`Input file contains no PF_READS` throw listed under Failures above, which BAMmetrics
reproduces as exit 1.

## ReorderSam takes a FASTA index as SEQUENCE_DICTIONARY

`ReorderSam SEQUENCE_DICTIONARY=ref.fa.fai` reads the `.fai` as a dictionary of names and
lengths. Picard 3.5.0 exits with `Cannot figure out type of file ... from extension`. A
chain step `reorder-sam` gets the reference's `.fai` as its dictionary when no `.dict`
is beside the reference (docs/chaining.md section 24). Every other file type is read as
Picard reads it.

## CollectSamErrorMetrics part 2 (wave W33)

The tool is registry tool 115 in 0.50.0. All 32 stratifiers, `FILE_EXTENSION` and the 26
default directives run; the W32 refusals of the 27 stratifiers and of `FILE_EXTENSION` are
gone (D594 to D614). These hold on top of the part 1 section.

- `FILE_EXTENSION` is appended as given (`.txt`, `txt` and `.` probed). Writability of each
  written path is checked before the read. Picard checks `OUTPUT + suffix + FILE_EXTENSION`
  without the dot, so with a `/` in the extension (`EXT=/x`) the message names `<O>.error_by_all/x`
  where Picard names `<O>error_by_all/x`. Both exit 1 and write no file (D600). Owner
  question 2.
- `FILE_EXTENSION=null` was not probed; the registry's reading of `null` is used.
- A run that fails while writing leaves no file. Picard leaves the files it wrote before the
  failure. No test reaches it (D608).
- `READ_GROUP` prints the `@RG` ID with one Java char per byte for every input kind. Only a BAM
  header is probed. In SAM text an ID character above U+00FF keeps its low byte, and a
  non-ASCII `RG` value in a CRAM may not match the one-byte-per-char header ID (D602).
- A non-string `RG` tag gives the text of a missing read group. Picard's `(String)` cast would
  throw `ClassCastException`; this was read in the source and not probed (D610).
- `MISMATCHES_IN_READ` and `HOMOPOLYMER_LENGTH` compare raw bytes. SAM text with lower-case
  bases was not probed (D601).
- `fwd_lead_del.bam` (`0 3D20M`) runs 68 directives: Picard throws `Index -1 out of bounds for
  length 20` under every `BASE_QUALITY` stratifier and under `OVERLAPPING_ERROR`, and so does
  the tool (D614).
- The Picard run with `EXT=/x` is compared by exit code and absent files only.
- A repeated `NM`, `aD`, `bD`, `cD` or `SA` tag in one record: the tool takes the first. htsjdk
  5.0.0 may keep another occurrence, so a record with a repeated tag can count differently. No
  input of the corpus repeats one (D636).

## BaitDesigner and CollectQualityYieldMetricsFlow (wave W34)

`BaitDesigner` is registry tool 116 and `CollectQualityYieldMetricsFlow` tool 117 in 0.51.0
(D615 to D653). These hold on top of the line above.

### BaitDesigner (tier A)

- A failed run writes no file and removes the directory it made: the files are one set renamed
  into place at the end. Picard makes the directory before it reads the targets and leaves it,
  with the files it wrote before the failure (D623, D637). Owner question 5.
- No log lines. Picard prints `Starting with N targets.`, `After uniquing`, `Designed and kept`
  and a `WARN` for a bait with non-synthesizable bases; none is part of a file (D638).
- Bait numbers in names are grouped as en_US (`#1,000`), and the harness runs Picard under
  `-Duser.language=en -Duser.country=US`. Picard under another JVM locale groups by that locale
  (D621, D639).
- A path that cannot be opened for the first file gives htsjdk's `Error opening file for
  writing: <uri>`. A later file gives bammetrics' output error where Picard wraps it in its own
  text. Once the first file opened, the later ones are not reached in practice (D640).
- `BAIT_OFFSET` below 1 is refused before the read. Picard lays baits at one place forever
  under `Simple`, `FixedOffset` and `CenteredConstrained` (0), and under `CenteredConstrained`
  (negative), until the JVM runs out of memory. A negative offset under `FixedOffset` or
  `Simple`, which Picard may complete, is refused too (D642).
- No bait kept, or `POOL_SIZE=0`: no pool file and no loop. Picard with zero baits spins 2^31
  empty iterations before it ends, and writes no pool file either (D622).
- The verb's `-O` is `-o`: the `O` short belongs to the output flag. `OUTPUT_DIRECTORY` keeps
  `--output-directory` and `OUTPUT_DIRECTORY=`; the Picard face keeps `O=` (D641).
- `BaitDesigner` is refused in a chain (it reads an interval list and a FASTA, no BAM, D625).

### CollectQualityYieldMetricsFlow (tier D, best effort)

- Picard marks the tool experimental and no public Ultima BAM exists. The tool is held to
  Picard 3.5.0 on hand-built flow BAMs (13 in `tests/concordance/flow_bams.py`, the fixture
  `tests/data/flow/flow.bam`), not to a real instrument run. README and
  `docs/parity_status.md` say "best effort (tier D)" (D632, D643). Owner question 4.
- A CRAM flow input reaches the tool with `tp` signed, as htsjdk decodes it. No CRAM flow
  input was probed (D628).
- Picard's own `insert_size_metrics_test_flow.sam` is compared only when it is present at
  `tests/corpus/out/flow/picard_test_flow.sam`; the harness never downloads it, and none is
  committed (D632). Owner question 3.
- `FLOW_IGNORE_T0_TAG=` and `FLOW_FILL_EMPTY_BINS_VALUE=` are accepted on the Picard face, with
  the undashed `flow-ignore-t0-tag=` and `flow-fill-empty-bins-value=`; Picard takes the field
  names `IGNORET0TAG=` and `FILLINGVALUE=` and its kebab flags. The `StringHeader` line prints
  the first spelling where Picard prints its field name (D627, D644). Header lines are not
  compared.
- `mc` below 0 is refused with a bammetrics sentence at the first PF read of that group, and a
  flow matrix over 2^27 cells (`(mc + 1) x flows`) is refused naming the record and while the
  key is built. Picard fails deep in the matrix with a `NegativeArraySizeException` or an index
  error, or allocates until its heap runs out (D645).
- Flow read groups are decided once per run from the header. Picard keeps them in a static map,
  so in one JVM a later file reuses the `FO` of an earlier file's read group of the same ID
  (D646).
- A non-string `RG` tag gives `java.lang.ClassCastException: the RG tag is not a String`;
  Picard prints the JVM's longer cast text (D647).
- `ASSUME_SORTED=false` on an unsorted header: both fail, and the sentences differ (the generic
  one-pass refusal). The concordance checks the exit code only.
- No `WARN` lines (D629).

## Illumina run-folder tools (wave W35)

`CollectIlluminaLaneMetrics` is registry tool 118, `CheckIlluminaDirectory` tool 119 and
`CollectHiSeqXPfFailMetrics` tool 120 in 0.52.0 (D654 to D691). These hold on top of the lines
above. The tools are tier A on the fetched Picard 3.5.0 and nf-core run folders and on synthetic
folders, except where a line says best effort.

### Best effort

- Multi-tile (NextSeq, iSeq `.bcl.bgzf`, `.bci`) layouts are detected as Picard detects them and
  verified with Picard's texts, and a lane whose chosen format is multi-tile fails with
  `bammetrics: multi-tile (NextSeq) run folders are not supported: <lane dir>`. No fixture
  exists and no record is decoded (D656, D677). Owner question 5.
- `PROB_EXPLICIT_READS` strictly between 0 and 1 draws from a `java.util.Random` seeded with the
  tile number, one draw per PF-fail read. Picard's generator is unseeded, so the detailed file
  holds a different subset of the same rows. The summary file, and the detailed file at 0 and 1,
  equal Picard's (D665). Owner question 4.

### All three tools

- Directory listings are sorted by file name bytes before use; Picard takes the order the file
  system gives. The unmatched-types set and the parser map that names a failing parser take enum
  order; Picard's follow identity hashes. A message that lists two or more missing data types, or
  names the failing parser of a folder with two faults, can differ in order (D667).
- Where Picard throws a `NullPointerException`, `BufferUnderflowException`,
  `NegativeArraySizeException`, `ArrayIndexOutOfBoundsException` or `NoSuchElementException` on a
  hostile or odd input (a TileMetricsOut version other than 2 or 3, a short CBCL header, a filter
  or position file shorter than the BCL clusters, a v3 tile with no phasing entry), bammetrics
  fails with a `bammetrics: ` sentence and the same exit code. The JDK's own texts are kept only
  for the RunInfo attribute and `B=BaseCalls`, which a probe read (D664, D679).
- `RunInfo.xml` is read by a hand reader under 16 MiB and 1,000 `Read` elements. A `<!DOCTYPE`
  is refused, where Picard's parser would load an external DTD, and malformed XML gets one
  sentence with its line number (D662).
- Every count in a header is checked against the file or a constant before it allocates: 22
  caps (D671), each a `bammetrics: ` error. A forged header that Picard would try to allocate for
  fails here at once.
- `.bz2` position files are refused. `_pos.txt` is a whitespace split with blank lines skipped;
  htsjdk's comment handling and the file name in its messages were not read from source (D678).
- The CBCL readers keep the order of Picard's faults except where two meet: the headers, then
  the filter and `s.locs`, then each cycle. A gzip BCL that inflates past its header count fails;
  Picard reads that first cycle whole (D680).

### CollectIlluminaLaneMetrics

- Both files are computed before either is written; a failure while the phasing file is made
  leaves no lane file. Picard writes the lane file first and leaves it (D660).
- No log lines: not `Writing N lane metrics to ...`, not the LENIENT warning, not the
  version-mismatch error (D663). Owner question 6.
- A bad `READ_STRUCTURE` prints the `ReadStructure` message; Picard's argument parser prints
  `Problem constructing ReadStructure from the string`. Both exit 1 (D684).
- Three template reads, a v3 tile in no phasing file and a TileMetricsOut version 4 are
  bammetrics sentences where Picard throws (`Expected a single element in [TilePhasingValue@...]`
  with identity hashes, two null-pointer exceptions); exit 1 in both (D664).
- The verb spells `OUTPUT_PREFIX` as `--output-prefix`; its `-O` is the output directory. The
  Picard face keeps `O=` as the prefix (D682).

### CheckIlluminaDirectory

- `FAKE_FILES=true` and `LINK_LOCS=true` write into the run folder and are refused before any
  read. `L=0` and an unknown `DT` are usage errors. The exit code is 1 on the Picard face, as in
  Picard, and 2 on the verb (D659, D683). Owner question 2.
- `./errors.count` is written in the working directory by the verb and Python faces too, through
  a temporary file and a rename. A write failure logs Picard's ERROR line and keeps exit 1
  (D658). Owner question 3.
- A CBCL lane's headers are read once and reused for every tile; Picard reads them per tile. The
  log lines repeat per tile as Picard prints them (D685).
- The verb prints `bammetrics check-illumina-directory: <message>` lines; the Picard face prints
  Picard's lines without the timestamp.
- Picard's size check of a CBCL lane uses the size of the last header it read for every file, so a
  valid folder whose surfaces hold unequal tile counts fails with `is not the expected size`.
  The check copies this (D675).

### CollectHiSeqXPfFailMetrics

- No `Processing with`, `Extracting` or `Processed` lines. When a tile fails, the output is
  Picard's `Error processing tile N` line, one `bammetrics: tile N: <cause>` line in place of
  the stack trace, and Picard's `Abandoning metrics calculation` line, then exit 4 and no file.
  Python raises with the causes (D688).
- Exit 2 (a pool failure) is unreachable here.
- A gzip BCL cycle shorter than the first fails the tile with `<file> holds N clusters, the first
  cycle holds M`. Picard reuses the stale bytes and exits 0 (D666).
- `N_CYCLES` is validated (`< 0` fails) and otherwise ignored: the read structure is always
  `24T`, as in Picard. `NUM_PROCESSORS` runs at most one thread per tile, and a pool of 0 or less
  is a named error where Picard throws with no message. The verb's `--threads` is ignored with a
  note (D689).
- A CBCL lane's `s.locs` is read once for the lane; Picard reads it per tile (D687).
- `MISALIGNED` is unreachable, as in Picard: the decoder writes `N` and the tool counts `.`.

## Illumina barcode tools (wave W36)

`ExtractIlluminaBarcodes` is registry tool 121 and `CollectIlluminaBasecallingMetrics` tool 122 in
0.53.0 (D692 to D742). These hold on top of the lines above and on top of the W35 section. Both
tools are tier A on the fetched Picard 3.5.0 and nf-core run folders and on synthetic folders;
nothing here is best effort.

### Both tools

- No `Processing with`, `Extracting barcodes for tile`, `Processed N tiles.` or `Observed low
  quality of Q N times.` lines. An exit 4 prints Picard's `Error processing tile N` line, one
  `bammetrics: tile N: <cause>` line in place of the stack trace, and the `Abandoning metrics
  calculation` line (D704). Owner question 6 of W35 keeps its default.
- Where Picard throws a JDK exception on odd input (`StringIndexOutOfBoundsException`,
  `ArrayIndexOutOfBoundsException`, `IndexOutOfBoundsException`, `NullPointerException`,
  `NoSuchElementException`, `IllegalArgumentException`), bammetrics fails with a `bammetrics: `
  sentence that keeps Picard's text after the class name and the same exit code (D705).
- Barcode text outside ASCII is refused at parse, exit 1, in a barcode list cell and in a tile
  barcode file. Picard runs it: the barcode never matches, and a six-character value compares its
  six-byte prefix (D705, D732).
- A barcode longer than its B read is refused in every distance mode, exit 1. Picard fails on it
  at startup under `HAMMING` only (D724).
- `BARCODE_FILE` and `INPUT` are read line by line under 1 MiB lines, 1,000 columns and 100,000
  barcodes; a tile barcode file is read up to the tile's clusters plus one line; at most 100,000
  basecalling keys of at most 4,096 bytes. A forged file that Picard would read whole fails here
  at the cap (D711, D725).
- A dense CBCL tile above the 1 GiB inflated-tile cap (about 6.7 million clusters at 322 cycles)
  fails with W35's named error; there is no streaming count. Each CBCL `(surface, cycle)` header
  is read once per lane where W35 and Picard read it per tile (D693, D721). Owner question 6.
- A `.bz2` barcode file is refused with `bzip2 barcode files are not supported: <path>`. Picard's
  reader opens the bytes as text and fails with a `NullPointerException` on a BCL folder (D702,
  D719). Owner question 5.
- The pool: `NUM_PROCESSORS` 0 is every core and a negative value cores plus the value; a negative
  pool fails with `IllegalArgumentException: corePoolSize must be non-negative` and a pool of 0
  with `maximumPoolSize must be positive`, exit 1 as Picard. A pool above 256 runs 256 threads;
  rows and files do not depend on the pool (D706, D733).
- The unordered sets of Picard that print in a message (`Could not find a format ... data types:`
  lists `Position, PF` or `PF, Position` by JVM run) are compared as sets; ours takes enum order
  (D667 of W35).

### ExtractIlluminaBarcodes

- No file is written on a failed run. Every tile file is staged and renamed as one set after all
  tiles and the quality check pass, then `METRICS_FILE`. Picard keeps the tile files of finished
  tiles on exit 4, the files of the low-quality error (exit 1) and every tile file before a
  `NullPointerException` of a long `BARCODE`, an `RS` without a B read or a `-` in a barcode cell
  (D696, D729). Owner question 1.
- An existing read-only `s_<lane>_<tile>_barcode.txt` in `OUTPUT_DIR` is found before the first
  read: exit 1, no file, the old file whole. Picard fails that tile (exit 4,
  `AccessDeniedException`) and writes the others (D729).
- Existing `_barcode.txt` files are never opened. Picard's CBCL provider opens them, and a file
  shorter than the tile fails the tile; here the run goes on (D697). Owner question 3.
- Lane `i` of `n` given lanes counts `n - i + 1` times in the metrics and the low-quality tally,
  as Picard's shared extractor list does, and each tile file is written once. A lane given twice
  is read once with the summed multiplier and ERROR lines name each failed tile once. With
  `NUM_PROCESSORS` above 1 Picard's two writers race on one file (D698, D734). Owner question 2.
- gzip tile files (`COMPRESS_OUTPUTS=true`) equal Picard's after inflation; the deflated bytes
  differ (level 5 here, Picard's deflater there; D701).
- A `BARCODE` longer than its B cycles and a `-` in a barcode cell are refused before any read,
  exit 1. Picard writes every tile file and then throws a `NullPointerException` in the final
  merge (`metric is null`). A `BARCODE` shorter than its B cycles gives Picard's
  `StringIndexOutOfBoundsException` text (D705, D730).
- A missing `BARCODE_FILE` prints htsjdk's `Error opening file: <path as given>`; a file barcode
  longer than its B read prints `ArrayIndexOutOfBoundsException: Index 8 out of bounds for length
  8: barcode CAACTCTCA is longer than its 8 barcode cycles` before `Matcher::new`, in every mode
  (D735).
- The Barclay mutex and validation messages keep Picard's texts, subclass list first, one error.
  The exit code is 1 on the Picard face, as Picard, and 2 on the verb (D695, D731).
- `MINIMUM_QUALITY` and `INPUT_PARAMS_FILE` are accepted and ignored (the BCL threshold is always
  2, as in Picard 3.5.0). A missing `METRICS_FILE` exits 1 with `Cannot check readability of null
  file.` `OUTPUT_DIR` defaults to `BASECALLS_DIR` on every face, which writes into the input tree
  (D695). Owner question 4.
- The BCL low-quality tally counts raw bytes 1 to 3 as quality 0 and 4 to 7 as quality 1 across
  every tile, with a threshold of 2 whatever `MINIMUM_QUALITY`; the exit-1 sentence lists the keys
  seen, 0 then 1 (D703).
- `NUM_PROCESSORS` runs at most one thread per tile; the verb's `--threads` is ignored with a note.
  Exit 2 is unreachable.

### CollectIlluminaBasecallingMetrics

- A tile without a barcode file is refused with Picard's `Formats do not have the same number
  of tiles!` text when `INPUT` is given, on BCL and CBCL; a CBCL lane without `INPUT` still reads the barcode files
  of `BASECALLS_DIR` and counts a tile without a file unmatched, as Picard (D742).
- A BCL barcode file 5 lines short fails with `tile N: <abs> holds 15 lines, ...` where Picard
  throws `NoSuchElementException`; one 5 lines long fails with `... holds more lines than the
  tile's 20 clusters` where Picard prints `Unequal length Illumina files ... Failing parser:
  picard.illumina.parser.BarcodeParser` (a parser named in identity-hash order). Both exit 1
  (D741).
- More than 100,000 barcode keys, or a key over 4,096 bytes, is refused, exit 1 (D711, D738).
- The verb needs `-o`; `-o -` prints. The Picard face without `OUTPUT` writes
  `BASECALLS_DIR/LANE<lane>_basecalling_metrics`, as Picard does, and prints nothing; Python
  without `output` returns rows (D707, D740). Owner question 4.
- The `INPUT` option is the barcode list, not the main input: the verb spells it `--input` and
  `-I`, Python `input=`, and the directory is positional (D736).
- The error list `Could not find a format ... data types:` names `Position, PF` in either order
  by JVM run; the concordance compares the sets (D742).

### Wrappers

- Both verbs are excluded from the generated wrappers (no `directory` input role); 116 of the 122
  tools are wrapped (D714). Owner question 7.

## Illumina basecalls converters (wave W37)

- **Atomic outputs**: Every output FASTQ, SAM, BAM and CRAM file is staged under a temporary name
  and committed as one set after the last tile; a failed run leaves no partial files, where Picard
  leaves every file it opened (D747).
- **Bounded open files**: At most 64 output files are held open at once (`sam_to_fastq::writers::Files`
  and `split_sam::Fanout`); compressed FASTQ files reopened after suspension hold multiple gzip
  members, byte-identical to Picard after decompression (D747).
- **`CREATE_MD5_FILE` on `IlluminaBasecallsToFastq`**: Picard's `ClusterToFastqWriter` inspects
  `Defaults.CREATE_MD5` rather than `CREATE_MD5_FILE`; bammetrics honors `CREATE_MD5_FILE` directly
  and writes valid `.md5` digests alongside every output FASTQ (D746).
- **Inline `METRICS_FILE` no-match row**: Picard 3.5.0's `BarcodeExtractor` constructor discards
  the caller's `noMatchMetric` reference, leaving the no-match row at 0 counts in `METRICS_FILE`;
  bammetrics reproduces this for byte-equal output (D745).
- **No INFO/WARN progress log lines**: `bammetrics` omits Picard's per-tile executor progress logs.
- **Wrappers**: Both verbs are excluded from the generated wrappers (no `directory` input role);
  116 of the 124 tools are wrapped (D747).

## Genotyping array readers (wave W38)

- **Best effort (tier D)**: No public binary `.bpm`, `.egt`, or `.gtc` fixture ships with Picard
  3.5.0's `testdata/picard/arrays/illumina`. All three tools (`BpmToNormalizationManifestCsv`,
  `CompareGtcFiles`, `CreateExtendedIlluminaManifest`) are verified byte-for-byte against Picard
  3.5.0 on round-trip synthetic binary fixtures built from the public Infinium binary format specs
  and on text manifest / dbSNP fixtures, and are labelled best effort (tier D) in `bammetrics tools`
  (D749).
- **Hostile-input caps**: Binary array counts (`numLoci`, `numCodes`, GTC arrays) are capped at
  50,000,000 elements, GTC TOC entries at 4,096, binary files at 1 GiB, .NET 7-bit strings at
  64 MiB, and manifest CSV lines at 4 MiB before allocation (D750).
- **Atomic outputs**: `BpmToNormalizationManifestCsv` and `CreateExtendedIlluminaManifest` stage
  `OUTPUT`, `REPORT_FILE`, and `BAD_ASSAYS_FILE` via `AtomicFile` and commit as one set; a failed
  run leaves no partial files (D751).
- **Unindexed `DBSNP_FILE` accepted**: `CreateExtendedIlluminaManifest` streams `DBSNP_FILE`
  through `VcfLines` (plain, gzip/BGZF, or BCF) without requiring a `.tbi`/`.idx` index, while
  producing identical SNP and indel rsID maps to Picard's `ByIntervalListVariantContextIterator`
  (D752).
- **`REPORT_FILE` timestamp**: `CreateExtendedIlluminaManifest` formats `Generated on:` in UTC
  (`Thu Jan 01 00:00:00 UTC 1970`); all other report lines match Picard 3.5.0 verbatim.
- **Wrappers**: All three W38 verbs are wrapped (119 of 127 tools wrapped; 8 excluded).

## Genotyping array VCF and ADPC (wave W39)

- **`GtcToVcf` (best effort, tier D)**: Verified against Picard 3.5.0 on synthetic `.gtc`/`.bpm`/
  `.egt`/`.extended.csv` fixtures (all headers except `fileDate`/`picardVersion`, all variant lines,
  `.vcf.gz` + `.tbi`, error parity, and `GtcToVcf` -> `VcfToAdpc` round-trip). Labelled best effort
  (tier D) in `bammetrics tools` because no public binary `.gtc`/`.bpm`/`.egt` ships in Picard
  testdata (D754).
- **`VcfToAdpc` (tier A)**: Verified byte-for-byte against Picard 3.5.0 and Picard's five committed
  `.adpc.bin`/`.samples.txt` binary fixtures (`TestVcfToAdpc`, `TestAdpc1`, `TestAdpc23`,
  `TestAdpc1_23`, `TestAdpc23_1`), plus clamping and error parity (D755).
- **Atomic outputs**: `GtcToVcf` commits VCF + index + optional MD5 atomically via `VcfWriter`;
  `VcfToAdpc` stages and commits `OUTPUT`, `SAMPLES_FILE`, and `NUM_MARKERS_FILE` via `AtomicFile`
  so failed runs leave no partial files (D756).
- **`GtcToVcf` `##picardVersion` / `##fileDate`**: `##picardVersion` carries the `bammetrics`
  version and `##fileDate` is formatted in UTC.
- **Wrappers**: Both W39 verbs are wrapped (121 of 129 tools wrapped; 8 excluded).

## Sample identity and contamination (wave W43)

- **Tier E (beyond Picard)**: `CollectIdentityMetrics` (verb `identity`) and
  `CollectContaminationMetrics` (verb `contamination`) are beyond-Picard analyses verified against
  planted truth and real `samtools view -s` BAM mixtures at 0%, 1%, 2%, 5%, and 10% contamination
  (`tests/concordance/test_identity_contamination.py`, within `<= 0.005` of planted alpha at 30x
  depth across 5,000 sites).
- **Shipped site sets**: `crates/core/data/sites_grch37.tsv` and `sites_grch38.tsv` (5,500 common
  biallelic autosomal sites each) contain only `(CHROM, POS, REF, ALT, AF)` with no genotypes or
  sample data; provenance and CC0 1.0 attribution are recorded in `docs/data_sources.md`, and
  `tools/make_site_sets.py` rebuilds them from local gnomAD VCFs.
- **Incomplete guard**: `CollectContaminationMetrics` emits `STATUS = INCOMPLETE` whenever
  `SITES_COVERED < MIN_SITES` (default 5,000) so low-coverage or targeted BAMs are never silently
  reported as clean.
- **Chain taps**: Both tools implement single-pass `SketchAcc` collectors and run mid-chain with
  identical output to staged runs.

## Relatedness and cfDNA fragmentomics (wave W44)

- **Tier E (beyond Picard)**: `CollectRelatednessMetrics` (verb `relatedness`) and
  `CollectFragmentMetrics` (verb `fragment`) are beyond-Picard analyses verified against planted
  truth (`tests/concordance/test_relatedness_fragment.py`).
- **Explicit paths only**: `CollectRelatednessMetrics` accepts only explicitly passed
  `bammetrics.sketch/1` file paths, refuses directory arguments, discovers nothing on disk, and
  stores no persistent state.
- **Insert-size histogram reuse (tier A)**: `CollectFragmentMetrics` delegates fragment-length
  accumulation directly to `insert_size::InsertSize`, so its `FRAGMENT_LENGTH` / `FR_COUNT`
  histogram matches `CollectInsertSizeMetrics` bin-for-bin.
- **5' 4-mer end motifs**: Extracted from both mates of counted paired reads in sequenced 5'-to-3'
  orientation (reverse-complementing the last 4 bases of reverse-strand BAM records) without
  requiring a reference FASTA. Normalized Shannon entropy (`END_MOTIF_ENTROPY`) is `H / log2(256)`
  in `[0, 1]`. `CollectFragmentMetrics` runs as a single-pass chain tap.

## Stateless cohort report (wave W45)

- **Stateless boundary (docs/05 section 4.9 / Q7)**: `bammetrics report DIR... --cohort` renders
  `OUT/cohort.html` (and `OUT/cohort.pdf` with `--pdf` / `--pdf-only`) strictly from the explicit
  directories passed on the command line — no database, no run history, no external scripts.
- **Size and layout budgets**: Cohort HTML includes inline detail fragments only for non-passing
  samples so 100-sample reports stay well under 1.5 MB; cohort PDF places the sorted index on page
  1, vector strip plots and MAD outliers on page 2, one section per non-passing sample, and PDF
  outline bookmarks per sample.

## Streaming WGS/HS sinks, Arrow IPC, and SQLite feature (wave W46)

- **Streaming WGS and Targeted-PCR taps**: `CollectWgsMetrics`, `CollectRawWgsMetrics`,
  `CollectWgsMetricsWithNonZeroCoverage`, and `CollectTargetedPcrMetrics` implement single-pass
  `pass::Collector` sinks backed by `locus::Engine` and `hs_metrics::CaptureMetrics`, running
  mid-chain with zero temporary BAM materialization and inside `qc --preset wgs` in one shared
  BAM read.
- **Arrow IPC stream & Python frames**: `crates/formats/src/arrow_ipc.rs` emits V5 FlatBuffers
  Arrow IPC streams matching exact glossary dtypes (`Int64`, `Float64`, `Utf8`), exposed via
  `Table.to_arrow_ipc()`, `Table.to_polars()`, and `Table.to_pandas()`.
- **SQLite feature**: Building with `--features sqlite` enables `bammetrics_formats::sqlite::write_file`,
  which executes the `crates/formats/src/sql.rs` DDL/INSERT script inside a single transaction
  through system `libsqlite3` and commits atomically via `AtomicFile`.

## Haplotype-aware variant-path benchmarking (wave W47)

- **Diploid variant-path matching (`MATCH_MODE=HAPLOTYPE`)**: `CollectStratifiedConcordanceMetrics`
  (`crates/core/src/haplotype_match.rs`) clusters remaining unmatched normalized variants within
  `HAPLOTYPE_WINDOW` (default 50 bp, capped at 10 variants per side per cluster), replays
  non-overlapping diploid haplotype subsets against `-R`, and matches subsets producing
  sequence-identical canonical diploid haplotypes (`(h_lo, h_hi)`), recovering MNP-vs-SNP and
  complex indel split/merge equivalences while preserving `MATCH_GENOTYPE` enforcement.
- **Default compatibility**: `MATCH_MODE` defaults to `EXACT` so wave W42 behavior is unchanged
  unless `--match-mode HAPLOTYPE` (with `-R`) is requested.

## Core I/O limits (review of 1.7.0)

- **`TMP_DIR` that does not exist**: both tools make it, with every missing parent. Picard
  leaves the directories it made; bammetrics removes them again when the run ends and they
  are empty (`spill::TempDir`, `cleanup::MadeDirs`).
- **A SAM text line over 256 MiB** fails with `SAM text line N is over 268435456 bytes`.
  htsjdk reads a line into a Java `String` of up to 2^31 characters, so Picard reads a
  longer one when its heap holds it.
