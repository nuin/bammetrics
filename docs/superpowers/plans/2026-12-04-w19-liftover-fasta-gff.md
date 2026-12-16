# W19 Chain Files, FASTA and GFF Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Wave W19 (0.37.0): five Picard 3.5.0 tools, `LiftOverIntervalList`, `LiftoverVcf`, `ExtractSequences`, `NormalizeFasta` and `SortGff`, each equal to Picard byte for byte (VCF apart from the header lines `tests/concordance/vcf_headers.json` marks volatile), on the three shared pieces docs/07 names for the wave: chain-reader, fasta-writer and gff-io.

**Architecture:** Shared pieces first: Picard's `SortingCollection` run order lifted out of `sort_vcf.rs` into `sorting_collection.rs`, htsjdk's FASTA reader moved out of `create_sequence_dictionary.rs` into `fasta_reader.rs`, Picard's FASTA write loop (`fasta_writer.rs`), then the UCSC chain reader and lifter (`liftover/`) and the SHALLOW GFF3 codec, writer and URL coding (`gff3/`). Then each tool is one core module with its verb, its chain row or refusal, its concordance module and golden forms, built on its own branch.

**Tech Stack:** Rust 1.100 (edition 2024), Picard 3.5.0 through the queue shim, pytest concordance, the golden suite.

**Spec:** `docs/07_full_parity_program.md` row W19 (tiers A and B; synthetic chain with strand flips on two references; synthetic GFF3; exit "liftover equal including the reject file"). Specs written from the Picard 3.5.0 and htsjdk 5.0.0 source on 2026-12-04: `.superpowers/sdd/w19-liftover-fasta-gff/spec-<Tool>.md` (options, `doWork` steps, messages verbatim, traps, test inputs, open probes) and `infra.md` (the layer at 0.36.0, the registration path, the design of the shared pieces, gaps). An implementer reads the spec file of its task first; this plan states only the decisions.

## Global Constraints

- Version 0.37.0 everywhere 0.36.0 is a version. Base: `main` at b51aa0d (W18 merged).
- Output equal to Picard byte for byte: interval lists, BED-free text, FASTA and GFF whole files (a `.gz` compared after inflation), VCF through `compare_vcf` apart from the volatile header lines, `.idx` with the fields `compare_idx` masks.
- BCF input or output is refused until W20 (`split_vcfs::refuse_bcf`).
- An output that names an input, a chain, a dictionary or another output, by device and inode, is refused before any file is opened, exit 2. Picard compares absolute names or none; each is a departure row.
- A failed run leaves no new file and keeps an earlier `OUTPUT` (`AtomicFile`, `split_sam::commit_all` for sets). Picard leaves partial files; each is a departure row, never a parity test.
- A gzip output name (`.gz`, `.gzip`, `.bfq`) is written as BGZF where Picard writes plain gzip (the W12 precedent); compared after inflation.
- Picard runs only through the queue (`run_picard.picard_env()`); one JVM at a time.
- Decisions start at D282 in docs/07 section 7.
- No GitHub Actions as a test loop, no CI job. Commit messages carry no AI reference. Scripts use `/usr/bin/sed`, `/bin/cp`, `/bin/ps`.

## Rulings this plan makes

- R1 Chain shape. `LiftoverVcf` is a variant transform, stream `lifted`: a barrier holding lines until the stream ends, streaming with `DISABLE_SORT=true`; its `REFERENCE_SEQUENCE` (the target) is a step option, the chain's `-R` is never used for it; `REJECT` is a file of the step (`chain/claims.rs`, manifest kind `reject`); `INPUT`, `OUTPUT`, `CREATE_INDEX`, `COMPRESSION_LEVEL` exit 2 in a chain as for `sort-vcf`. `LiftOverIntervalList`, `ExtractSequences`, `NormalizeFasta` and `SortGff` read no BAM and no VCF and are refused on both stream kinds. On a BAM stream all five are refused: `chain_positions.rs` goes from (53, 34) to (53, 39), the registry from 87 to 92 tools, Python `_StepVerb` from 66 to 67.
- R2 `LiftOverIntervalList` exit status. The Picard face and the verb exit 1 after writing `OUTPUT` and `REJECT` whole when any interval was rejected (`run_cli`, `Verb::with_picard_status`, the `CompareMetrics` pattern). Python returns the rows and does not raise.
- R3 `LiftoverVcf` missing target contig without `WARN_ON_MISSING_CONTIG`: exit 1 with Picard's ERROR line, no `OUTPUT` and no `REJECT` left. Picard leaves a header-only `OUTPUT` and a partial `REJECT`. One D row.
- R4 `LiftoverVcf` reads target bases through `Reference` and holds at most two target contigs at once. Picard loads the whole target genome. Output is unchanged.
- R5 `SortGff` never prints `hi` on standard output for a feature at start 113982 (an htsjdk debug print in the spill encoder). One D row.
- R6 The SHALLOW codec of htsjdk only: no DEEP decoding (parents, children, co-features) is ported. `gene_model.rs` stays as it is.
- R7 New verb input kind `GFF`: `chain/args.rs` `not_a_step` names it, `tools/wrappers/common.py` maps it to `text`, the `info` listing prints it.
- R8 `NormalizeFasta` and `ExtractSequences` write bytes as the JVM writes them under UTF-8: a name byte 0x80 to 0xFF as 2 UTF-8 bytes, a base byte 0x80 to 0xFF as 3 (`fasta_writer::java_char_bytes`). `LINE_LENGTH=0` fails at the second base with `java.lang.ArithmeticException: / by zero` and leaves no file (one D row); a negative `LINE_LENGTH` wraps at its absolute value.
- R9 Open probes. Each task runs the probes its spec file lists ("Open items", "Gaps") once on the queue before coding the behaviour they decide, and records each answer in its report. A probe that contradicts the spec wins over the spec.
- R10 Verbs: `lift-over-interval-list`, `liftover-vcf`, `extract-sequences`, `normalize-fasta`, `sort-gff`.

## Review Focus

1. A negative-strand chain block. Expected: interval ends flipped as `(toSize - toEnd, toSize - toStart)` with the strand inverted; a VCF indel reverse-complemented and left-aligned on the target; genotype FORMAT re-encoded in htsjdk's order (`GT:GQ:DP:AD` prints `GT:AD:DP:GQ`, `GQ` over 99 prints 99). Tests in Tasks 2, 3, 4.
2. A query overlapping two chains, and two equal chains. Expected: two passing chains give no lift (reject, `NoTarget` in a VCF); two equal chains collapse to one hit and lift. Tests in Tasks 2, 3, 4.
3. GFF fields with `%XX` escapes, `+`, `%zz`, a trailing `;`, a repeated attribute key and a key holding `=` after decoding. Expected: htsjdk's decode, re-encode and failure sentences; the spill round trip with `nRecordsInMemory=2` fails or changes where Picard's does. Tests in Tasks 2, 7.
4. A sequence whose length is an exact multiple of `LINE_LENGTH`, a zero-length sequence, `LINE_LENGTH` 0 and -7, a base byte above 0x7F. Expected: Picard's bytes, or its failure with no file. Tests in Tasks 1, 5, 6.
5. More than 8,192 records of one key in one run (`LiftoverVcf` `MAX_RECORDS_IN_RAM`, `SortGff` `nRecordsInMemory`). Expected: Picard's tie order on the queue host, compared with runs of 8,000 and 20,000 as `test_sort_vcf.py` does. Tests in Tasks 1, 4, 7.

---

### Task 1: Version 0.37.0, sorting collection, FASTA reader and writer

**Files:**
- Modify: version files as in every release (infra.md section 2 step 12 lists them; `CHANGELOG.md` heading `## 0.37.0` with a placeholder Task 8 fills), `crates/core/src/sort_vcf.rs`, `crates/core/src/create_sequence_dictionary.rs`, `crates/core/src/update_vcf_sequence_dictionary.rs` (`extract_dictionary` widened), `crates/core/src/lib.rs`.
- Create: `crates/core/src/sorting_collection.rs`, `crates/core/src/fasta_reader.rs`, `crates/core/src/fasta_writer.rs`, tests beside each.

**Interfaces (produces, for Tasks 3 to 7):**
- `sorting_collection::RunOrder<K>`: `new(run_size: usize, parallelism: usize)`, `push(key: K, payload: P) -> Option<Vec<(u64, P)>>` when a run closes, `finish() -> Vec<(u64, P)>`; the `u64` is the tie key (run start + place in `java_parallel_sort::order`). Stable and holding nothing when `parallelism == 1` or `run_size <= 8_192` (`HELD_RUN`). `sort_vcf.rs` uses it; its golden records and tests stay byte for byte.
- `fasta_reader::FastaReader` (moved from `create_sequence_dictionary.rs`, `pub(crate)`): `open(path, truncate: bool)`, `next_sequence_with(&mut self, known_length: Option<u64>, sink: impl FnMut(&[u8])) -> Result<Option<String>>` with htsjdk's messages; `CreateSequenceDictionary` keeps its output byte for byte over it.
- `fasta_writer::{Empty, FastaRecordWriter, java_char_bytes}` as infra.md section 4.2: `Empty::NameOnly` (NormalizeFasta: no base line and a WARN for zero bases) and `Empty::BlankLine` (ExtractSequences: `>name\n\n`); `begin(name: &[u8])`, `bases(chunk: &[u8])`, `end() -> Result<bool>`; `line_length: i32` wraps at its absolute value, 0 fails `java.lang.ArithmeticException: / by zero` at the second base.
- `update_vcf_sequence_dictionary::extract_dictionary` returns every `@SQ` field (`Vec<bed_to_interval_list::Sequence>`), `accept_fai: bool` parameter; UpdateVcfSequenceDictionary golden records unchanged.

- [ ] **Step 1:** Version bump to 0.37.0 with `make golden-update`, `UPDATE_REPORT=1 cargo test -p bammetrics-report`, `python3 tools/gen_wrappers.py`; the diff of `tests/golden tests/report integrations` shows only version lines, PDF sizes and headers. Commit `chore: version 0.37.0`.
- [ ] **Step 2: Failing tests:** `run_order_equals_sort_vcf_pushing` (the tie keys `sort_vcf` gave before the move, 20,000 equal keys in runs of 8,000 and 20,000 at parallelism 4), `run_order_stable_at_parallelism_one`, `fasta_writer_exact_multiple_of_line_length`, `fasta_writer_zero_length_name_only`, `fasta_writer_zero_length_blank_line`, `fasta_writer_line_length_zero_fails_at_second_base`, `fasta_writer_negative_line_length_wraps`, `java_char_bytes_high_base`, `fasta_reader_known_length_cuts_sequence`, `extract_dictionary_keeps_every_field`.
- [ ] **Step 3:** Implement. `sort_vcf.rs`, `create_sequence_dictionary.rs` and `update_vcf_sequence_dictionary.rs` behaviour and golden records stay byte for byte.
- [ ] **Step 4:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`.
- [ ] **Step 5:** Commit `feat: sorting collection run order, FASTA reader and writer`.

### Task 2: chain-reader and gff-io

**Files:**
- Create: `crates/core/src/liftover.rs`, `liftover/chain.rs`, `liftover/lift.rs`, `liftover/order.rs`, `liftover/tests.rs`; `crates/core/src/gff3.rs`, `gff3/codec.rs`, `gff3/writer.rs`, `gff3/url.rs`, `gff3/tests.rs`; `tests/concordance/liftover_inputs.py` (the two references, the chain with strand flips, interval lists, the GFF3 files of the spec test-input sections), `tests/data/make_liftover_fixtures.py` and its fixtures under `tests/data/liftover/`.
- Modify: `crates/core/src/text_input.rs` only if `split_java_space` keeps trailing empty fields (it must drop them as `String.split`), `crates/core/src/lib.rs`.

**Interfaces (produces):**
- `liftover::{Block, Chain, ChainSet, Query, Lifted, Lifter}` with the signatures of infra.md section 3.2: `ChainSet::read(path)`, `parse(reader, source)`, `validate_to_sequences(has)`, `contig_map()`, `overlaps(contig, start, end)`; `Lifter::lift(&Query, min_match) -> Result<Option<Lifted>>`, `diagnostic(&Query) -> Result<Vec<String>>`, `failed_below_threshold()`; log lines through the caller's closure; `log_failed` as `setShouldLogFailedIntervalsBelowThreshold`. Messages: infra.md 3.1 and spec-LiftOverIntervalList.md sections 3 to 5, verbatim.
- `gff3::{Strand, Feature, SequenceRegion, Codec, Gff3Writer, check_extension, round_trip}` and `gff3::url::{url_decode, url_encode}` with the signatures of infra.md section 5.2. Rules and messages: infra.md 5.1 and spec-SortGff.md sections 3, 4, 6, 8, verbatim.

- [ ] **Step 1: Failing tests:** `chain_worked_example_negative_strand` (`chain 1000 A 100 + 10 60 B 200 - 20 70 1`, block `50`, `A 11 20 +` lifts to `B 171 180 -`), one test per chain parse and validate message with its line number, `chain_blank_line_between_chains`, `chain_crlf`, `chain_gzip`, `two_passing_chains_give_none`, `equal_chains_collapse`, `zero_size_block_inside_query_fails`, `negative_block_size_linear_path`, `below_threshold_logged_once_per_interval`; `url_decode_plus_and_escapes`, `url_decode_bad_hex_fails`, `url_decode_trailing_percent_fails`, `url_encode_keeps_space`, `gff_attribute_trailing_semicolon_fails`, `gff_repeated_key_keeps_first_place_last_value`, `gff_blank_line_column_count_error`, `gff_sequence_region_twice_fails`, `gff_feature_outside_region_fails`, `gff_unknown_directive_warns`, `gff_fasta_section_ends_parsing`, `gff_writer_score_double_to_string`, `round_trip_key_with_equals_fails`.
- [ ] **Step 2:** Probes (R9): the `URLDecoder` texts and U+FFFD for `%zz`, a trailing `%` and a lone `%C3`; the `LineNumberReader` count of an unterminated last line; `getAll()` order with two missing to-names. Pin each answer in a test.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Gates as Task 1.
- [ ] **Step 5:** Commit `feat: chain reader and GFF3 codec`.

### Tasks 3 to 7: one tool each

These run on branches `w19/<verb>` in worktrees `../bammetrics-w19-<verb>` made from `w19/liftover-fasta-gff` after Task 2. Each touches its own core module and tests, its verb row, its variant-stream row or refusal, its concordance module, its golden case array, its glossary entry (`EXEMPT`: none writes a metrics class) and its `docs/cli.md` and README row. Count assertions (tools 87, chain refusals 34, step names 66), the generated stubs, wrappers and embed parity list are left for Task 8, which merges the five; a task may bump them locally to run its gates and Task 8 resolves the conflicts. Each task runs its own concordance module through the queue.

Every tool task:
- Reads `.superpowers/sdd/w19-liftover-fasta-gff/spec-<Tool>.md` first and implements every option, message and trap it lists, or records in its report why one is left out. Each departure from Picard the task makes is written in its report as a proposed docs/07 row for Task 8.
- Tests: a Rust `tests.rs` beside the module; `tests/concordance/test_<snake_class>.py` (default options, every option, error parity for each message in the spec, the distinct-value gate where the tool computes values, log lines without the timestamp where the spec lists them); bammetrics-only cases (input equal to output, failed run keeps an earlier output); `crates/cli/tests/<verb>.rs` with chained equals staged for `liftover-vcf` (first, middle and last position before `write`, `.vcf` and `.vcf.gz`), or the refusal for a non-step; golden forms (Picard face, verb, two errors, a chain form or refusal).
- Commit `feat: <Tool>` and `test: <Tool> against Picard`.

### Task 3: LiftOverIntervalList

Spec: `spec-LiftOverIntervalList.md`. `IntervalList::read`, `ChainSet`, `Lifter`, `MIN_LIFTOVER_PCT`, `SEQUENCE_DICTIONARY` through `extract_dictionary` (every `@SQ` field), `OUTPUT` sorted and `REJECT` in input order as one set, the log lines and summary of spec section 7, the exit status of R2. Refused as a step per R1. Concordance on `liftover_inputs.py`: the strand-flip chain, every `MIN_LIFTOVER_PCT` value of spec section 11, 200 seeded random chains and intervals, each chain parse and validate failure.

### Task 4: LiftoverVcf

Spec: `spec-LiftoverVcf.md`. Every option of section 1 (`TAGS_TO_REVERSE` and `TAGS_TO_DROP` replace their defaults, `null` empties), the header changes of 3.1, `vcf/lift.rs` (`liftVariant`, reverse complement, left alignment of negative-strand indels, swapped REF and ALT with `AF`, `AD`, `PL` remapped, the eager genotype re-encode), the four reject filters, the sort through `VcfSorter` with `RunOrder` tie keys and the SortVcf `Direct`/`RoundTrip` regimes, `DISABLE_SORT`, `OUTPUT` with its index and `REJECT` as one set, the summary log lines of section 5, R3, R4. Transform `lifted` per R1. Concordance on the inputs of spec section 11, every run listed there, the 20,000-record tie block.

### Task 5: ExtractSequences

Spec: `spec-ExtractSequences.md`. `INTERVAL_LIST` (no `INPUT`: `Opt::rejected(&["INPUT", "I"])`), `REFERENCE_SEQUENCE` through `indexed_fasta` (the `subsequence` and `find` additions of the spec), `LINE_LENGTH` default 80, `Empty::BlankLine`, negative-strand reverse complement, names from the interval. Refused as a step per R1. Concordance on the `liftover_inputs.py` references and interval lists with names, unnamed intervals, negative strand, zero-length and contig-end intervals, `LINE_LENGTH` 1, 60, 0, -7.

### Task 6: NormalizeFasta

Spec: `spec-NormalizeFasta.md`. `LINE_LENGTH` default 100, `TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE` with and without a `.fai` (reader choice of spec "doWork"), the `.dict` `knownLength` cut, `Empty::NameOnly` with the WARN line, the same-file message by absolute name before the device-and-inode refusal. Refused as a step per R1. Concordance on hand-written FASTAs: lower case, IUPAC, CRLF and CR, names with descriptions, wrapping at four widths, empty sequences, bytes above 0x7F, gzip input and output, a `.dict` shorter, longer and missing an entry.

### Task 7: SortGff

Spec: `spec-SortGff.md`. `canDecode`, the SHALLOW decode of every line, `SEQUENCE_DICTIONARY`, `nRecordsInMemory` with the round-trip regime above it, `RunOrder` tie keys, the comments, sequence regions and `###` placement from `latestStartMap` (spec section 7), R5, input kind `GFF` per R7. Refused as a step per R1. Concordance on the 15 Picard files and the synthetic GFF3s of spec section 12, `nRecordsInMemory` 2, 8,000 and 20,000 on a 20,000-feature tie block.

### Task 8: Integration

**Files:** merge `w19/lift-over-interval-list`, `w19/liftover-vcf`, `w19/extract-sequences`, `w19/normalize-fasta`, `w19/sort-gff`; counts 87 to 92 (infra.md section 2 step 9), `chain_positions.rs` (53 steps, 39 refusals), `_StepVerb` 66 to 67, `bammetrics.pyi` (`UPDATE_PYI=1` for core and cli), `bindings/r` (`NAMESPACE`, `R/tools.R`), `tools/wrappers/verbs.toml`, `tools/wrappers/common.py` (`GFF`) and `integrations/` regenerated, `tests/embed/parity_cases.txt`, golden tool-list records; docs: `CHANGELOG.md` 0.37.0, `CLAUDE.md` (a paragraph per tool after the W18 paragraphs, the shared-building-block rows for `sorting_collection.rs`, `fasta_reader.rs`, `fasta_writer.rs`, `liftover/`, `gff3/`, counts), `README.md` rows, `ROADMAP.md`, `docs/cli.md`, `docs/chaining.md` (the `liftover-vcf` step, counts), `KNOWN_DIFFERENCES.md`, `docs/parity_status.md`, `docs/python.md`, `docs/integrations.md`, docs/07 (rows from D282 for R2 to R5, R8 and each departure the tool reports list, the W19 row marked done), docs/04 rows of the five tools.

- [ ] **Step 1:** Merge, resolve counts, regenerate stubs, wrappers and golden tool lists.
- [ ] **Step 2:** Docs.
- [ ] **Step 3:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`, `make harness-test`, `make python-test`, `make wheel-check`, `python3 tools/gen_wrappers.py --check`, `make embed-check`, `cargo test -p bammetrics-embed --release`, then once on the queue `pytest tests/concordance -k "lift_over or liftover or extract_sequences or normalize_fasta or sort_gff or sort_vcf or create_sequence_dictionary"`.
- [ ] **Step 4:** Commit `docs: W19 chain files, FASTA and GFF, 0.37.0`.
