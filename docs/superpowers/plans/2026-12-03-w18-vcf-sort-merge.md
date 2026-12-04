# W18 VCF Sort, Merge and PED Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Wave W18 (0.36.0): five Picard 3.5.0 tools, `SortVcf`, `MergeVcfs`, `FindMendelianViolations`, `CombineGenotypingArrayVcfs` and `MergePedIntoVcf`, each equal to Picard apart from the header lines `tests/concordance/vcf_headers.json` inventories, on the two shared pieces docs/07 names for the wave: vcf-sort-merge and ped-reader.

**Architecture:** The VCF layer of W16 and W17 gains the shared pieces first: the VCF record order moved to `vcf/order.rs`, htsjdk's `smartMergeHeaders` (`vcf/merge_header.rs`), a Java `PriorityQueue` (`java_priority_queue.rs`) under a merging reader (`vcf/merging.rs`), a spilling VCF sorter over `spill::Sorter` (`vcf/sort.rs`), and the PED, MAP and zCall readers (`pedigree.rs`, `text_input.rs`). Then each tool is one core module with its verb, its variant-stream row or chain refusal, its concordance module and golden forms, built on its own branch.

**Tech Stack:** Rust 1.100 (edition 2024), Picard 3.5.0 through the queue shim, pytest concordance, the golden suite, `benches/memgate.py`.

**Spec:** `docs/07_full_parity_program.md` row W18 (tier B; synthetic trio and PED; hand-written PED, MAP, zCall; exit "SortVcf on 10 M records under 1 GiB; the 3.5.0 `VCF_DIR` bug reproduced or rejected as docs/04 says") and docs/04 line 349 (FindMendelianViolations). Specs written from the Picard 3.5.0 and htsjdk 5.0.0 source on 2026-12-03: `.superpowers/sdd/w18-vcf-sort-merge/spec-<Tool>.md` (options, `doWork` steps, messages verbatim, traps, test inputs) and `infra.md` (the layer after W17, the registration path, the design of both shared pieces, open gaps). An implementer reads the spec file of its task first; this plan states only the decisions.

## Global Constraints

- Version 0.36.0 everywhere 0.35.0 is a version. Base: `main` at 4b0c5d3 (W17 merged).
- Output equal to Picard byte for byte apart from the lines `vcf_headers.json` marks volatile for the tool and the `.idx` fields `compare_idx` masks.
- BCF input or output is refused until W20 (`split_vcfs::refuse_bcf`).
- An output that names an input or a list file, by device and inode, is refused before any file is opened (`registry::check_writable`), exit 2. Picard truncates such files; each is a departure row.
- A failed run leaves no new file and keeps an earlier `OUTPUT` (`AtomicFile`). Picard leaves partial files; each is a departure row, never a parity test.
- Picard runs only through the queue (`run_picard.picard_env()`); one JVM at a time.
- Decisions start at D269 in docs/07 section 7.
- No GitHub Actions as a test loop, no CI job. Commit messages carry no AI reference. Scripts use `/usr/bin/sed`, `/bin/cp`, `/bin/ps`.

## Rulings this plan makes

- R1 Chain shape. `SortVcf` with one `INPUT` is a variant transform, stream `sorted`: it holds lines in `VcfSorter` and hands them on at `finish`; several `INPUT`s exit 2 in a chain. `FindMendelianViolations` is a variant tap (`mendelian_violation_metrics`); `VCF_DIR` in a chain exits 2 (its files depend on the PED, unclaimable before the read). `MergePedIntoVcf` is a variant transform, stream `zcalled`; its PED, MAP and thresholds files are chain inputs (`claims::Read`). `MergeVcfs` and `CombineGenotypingArrayVcfs` read several files and are refused on both stream kinds (as D259). On a BAM stream all five are refused: `chain_positions.rs` goes from (53, 29) to (53, 34), the registry from 82 to 87 tools, Python `_StepVerb` from 63 to 66.
- R2 `VCF_DIR` bug rejected. Picard 3.5.0 builds a header `[0, 0, id]` for a founder PED row and fails `BUG: VCF header has duplicate sample names` after the metrics file, leaving an empty family VCF. bammetrics writes a family VCF only for PED rows whose three samples are in the VCF, writes the metrics file and every family file as one set, and records the departure (one D row). The concordance compares `VCF_DIR` only on PEDs without founder rows, where Picard completes, and pins Picard's failure on a founder PED as a recorded difference.
- R3 `MergePedIntoVcf` failures exit 1 with the exception's class and message on one line, no file written, earlier `OUTPUT` kept. Picard prints the stack trace and exits 0, leaving a partial VCF on a mid-write failure. One D row; error parity compares the message text only.
- R4 `CombineGenotypingArrayVcfs` merges headers in input order. Picard iterates a `HashSet<VCFHeader>` in identity-hash order, which changes per JVM run. Concordance uses inputs whose shared keys are equal; one D row.
- R5 `FindMendelianViolations` reads its `INPUT` whole and needs no index (as `CollectVariantCallingMetrics`); Picard fails on an unindexed input. One D row; `THREAD_COUNT` is accepted and the rows equal those of one thread.
- R6 `SortVcf` keeps Picard's regime by count: at most `MAX_RECORDS_IN_RAM` (default 500,000) records are written through the input's encoder (`Direct`); above it each line is encoded under the output header, then again as 4.2 (`RoundTrip`), as the `SortingCollection` codec does. bammetrics spills on its own limits (500,000 records or 256 MiB, BGZF level 1 runs under `TMP_DIR`). Both regimes write with missing header keys refused at every stringency (SortVcf's `setOptions`).
- R7 Verbs: `sort-vcf`, `merge-vcfs`, `find-mendelian-violations`, `combine-genotyping-array-vcfs`, `merge-ped-into-vcf`.

## Review Focus

1. Records at one (contig, start) from several inputs. Expected: `SortVcf` keeps input order (stable sort, runs merged ties-earlier); `MergeVcfs` takes Picard's `PriorityQueue` heap order with three inputs. Tests in Tasks 1, 3, 4.
2. Headers with one INFO key of two `Number` values or two types. Expected: `Number=.` printed on the kept line; Float kept over Integer and Integer kept over Float as htsjdk; other pairs fail with htsjdk's sentence. Tests in Tasks 1, 3, 4.
3. A PED with CRLF, blank lines, a 7-field line, leading whitespace and a duplicate id. Expected: skipped lines logged as Picard's ERROR line, the later duplicate replacing the earlier in place, rows in `String.compareTo` order. Tests in Tasks 2, 5.
4. `SortVcf` on more than `MAX_RECORDS_IN_RAM` records with `MAX_RECORDS_IN_RAM=2`, and on 10 M records. Expected: Picard's bytes; peak RSS under 1 GiB. Tests in Tasks 2, 3.
5. Input equal to output, and a failed run over an existing output. Expected: refused before any byte, earlier output kept. Tests in Tasks 3 to 7.

---

### Task 1: Version 0.36.0, VCF order, header merge, merging reader

**Files:**
- Modify: version files as in every release (`Cargo.toml` and its path versions, `Cargo.lock`, `CHANGELOG.md` heading `## 0.36.0` with a placeholder Task 8 fills, `tests/golden`, `tests/report`, `integrations/`, `bindings/` manifests, the wrapper and embed version lines), `crates/core/src/vcf/full_header.rs`, `gather_vcfs.rs`, `vcf_writer.rs`, `crates/core/src/vcf.rs`.
- Create: `crates/core/src/vcf/order.rs`, `vcf/merge_header.rs`, `vcf/merging.rs`, `crates/core/src/java_priority_queue.rs`, tests beside each.

**Interfaces (produces, for Tasks 3 to 7):**
- `vcf::order::{Place, Comparator}` moved from `gather_vcfs.rs` (re-exported there); `Comparator::of_header(&VcfHeader)`, `Comparator::is_compatible(&VcfHeader) -> bool` on `VcfHeader::contig_ranks() -> Vec<(String, u32)>` (rank among every `##contig` line, first of an ID kept). Start compared as Java `int` subtraction.
- `vcf::same_dictionary(a, b, wrap: Wrap) -> Result<()>` and `sequence_record` lifted from `gather_vcfs.rs`, `Wrap` choosing htsjdk's sentence or SortVcf's `java.lang.AssertionError: ` form.
- `vcf::merge_header::smart_merge(headers: &[&VcfHeader]) -> Result<MergedLines>`, `MergedLines::remove_keys(&mut self, keys: &[&str])`, `MergedLines::into_header(self, samples: Vec<String>) -> VcfHeader`; `VcfHeader::sorted_lines()` and `VcfHeader::from_lines(..)` in `full_header.rs`. Rules: infra.md section 3.1, `smartMergeHeaders` bullet, verbatim.
- `java_priority_queue::PriorityQueue<T>` with `offer(item, cmp)` and `poll(cmp)` as `java.util.PriorityQueue` (siftUp, siftDown), lifted from `header_merge.rs` lines 624 to 670; `header_merge.rs` unchanged.
- `vcf::merging::MergingLines::new(inputs: Vec<VcfLines>, cmp: Comparator)`, `next() -> Option<Result<(usize, String)>>` with htsjdk's not-sorted sentence.
- `VcfWriter::read_inputs(&mut self, headers: &[&VcfHeader])` and `write_line_from(&mut self, input: usize, line: &str)`: one encoder per input, set once.

- [ ] **Step 1:** Version bump to 0.36.0 with `make golden-update`, `UPDATE_REPORT=1 cargo test -p bammetrics-report`, `python3 tools/gen_wrappers.py`; the diff of `tests/golden tests/report integrations` shows only version lines, PDF sizes and headers. Commit `chore: version 0.36.0`.
- [ ] **Step 2: Failing tests:** `smart_merge_unbounded_number` (two INFO lines of one ID, Number 1 and 2, prints `Number=.`), `smart_merge_float_kept_over_integer`, `smart_merge_incompatible_types_fails` (htsjdk's sentence), `smart_merge_repeated_plain_key_keeps_sorted_first`, `contig_ranks_keep_first_of_an_id`, `priority_queue_equals_java_heap_order` (the sequence Java gives for 10 seeded offers and polls, pinned), `merging_lines_unsorted_input_fails`, `write_line_from_interleaves_two_headers`.
- [ ] **Step 3:** Implement. `gather_vcfs.rs` behaviour and golden records stay byte for byte.
- [ ] **Step 4:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`.
- [ ] **Step 5:** Commit `feat(vcf): record order, smartMergeHeaders, merging reader`.

### Task 2: VCF sorter and the PED, MAP and zCall readers

**Files:**
- Create: `crates/core/src/vcf/sort.rs`, `crates/core/src/pedigree.rs`, `pedigree/tests.rs`, `crates/core/src/text_input.rs`, `tests/concordance/sort_inputs.py`.
- Modify: `arrays.rs` (its text helpers move to `text_input.rs` with caps as parameters, re-exported), `interval_ops/read.rs` (`java_split_tab` moves to `text_input.rs`), `benches/memgate.toml`.

**Interfaces (produces):**
- `vcf::sort::SortItem { contig: u32, start: i32, input: u16, line: Box<str> }` with `Spill` (`memory()` = 24 + line length) and `Ord` on (contig, start); `VcfSorter::new(tmp: &[PathBuf], records: usize, threads: usize)`, `push(item)`, `finish() -> Result<impl Iterator<Item = Result<SortItem>>>`, `count()`. Limits: `records` (`MAX_RECORDS_IN_RAM`), `SORT_BYTES` 256 MiB, runs BGZF level 1.
- `pedigree::{Sex, Phenotype, PedTrio, PedFile}`: `PedFile::read(path, tab_mode) -> Result<(PedFile, Vec<String>)>` (the skipped lines for Picard's ERROR line), `values()` in `String.compareTo` order of the individual id, a later line of an id replacing the earlier in place; `Sex::name()` prints `Male`, `Female`, `Unknown`. `ZCallPed::read(ped, map) -> Result<ZCallPed>`, `alleles(snp) -> Option<[char; 2]>`; `read_thresholds(path) -> Result<HashMap<String, (String, String)>>`. Rules and messages: infra.md section 4.1 verbatim.
- `text_input::{read_text, read_lines, java_utf8, is_java_space, split_java_spaces, split_java_space, split_java_tab}` with caps given by the caller (PED 64 MiB, a zCall PED line 64 MiB, MAP 4,000,000 lines).
- `sort_inputs.py OUT [--records N] [--seed S]`: a shuffled VCF of N records on the `vcf_shards.py` contigs, and the trio, founder and multi-family PEDs of Task 5.

- [ ] **Step 1: Failing tests:** `sorter_is_stable_across_spills` (records of one place from runs in input order, 7 records per run), `sorter_spills_under_byte_limit`, `ped_reads_crlf_blank_and_seven_field_lines`, `ped_duplicate_id_replaces_in_place`, `ped_order_is_string_compare_to`, `ped_sex_text_fails_as_parse_int`, `zcall_two_lines_fail`, `zcall_allele_of_two_characters_fails`, `thresholds_na_in_one_column_fails`.
- [ ] **Step 2:** Implement; `arrays.rs` tests and golden records unchanged.
- [ ] **Step 3:** `benches/memgate.toml` gains a scale row `sort-vcf-10m` (`needs` the 10 M-record VCF from `sort_inputs.py --records 10000000`, `max_rss_mib = 1024`, `spill_dir`); its argv runs the verb Task 3 adds, so the row is skipped until Task 8 runs it.
- [ ] **Step 4:** Gates as Task 1.
- [ ] **Step 5:** Commit `feat: VCF sorter and the PED, MAP and zCall readers`.

### Tasks 3 to 7: one tool each

These run on branches `w18/<verb>` in worktrees `../bammetrics-w18-<verb>` made from `w18/vcf-sort-merge` after Task 2. Each touches its own core module and tests, its verb row, its variant-stream row or refusal, its concordance module and inputs script, its golden case array, its glossary entry and its `docs/cli.md` and README row. Count assertions (tools 82, chain refusals 29, step names 63), the generated stubs, wrappers and embed parity list are left for Task 8, which merges the five; a task may bump them locally to run its gates and Task 8 resolves the conflicts. Each task runs its own concordance module through the queue.

Every tool task:
- Reads `.superpowers/sdd/w18-vcf-sort-merge/spec-<Tool>.md` first and implements every option, message and trap it lists, or records in its report why one is left out. Each departure from Picard the task makes is written in its report as a proposed docs/07 row for Task 8.
- Tests: a Rust `tests.rs` beside the module; `tests/concordance/test_<snake_class>.py` (default options, every option, error parity for each message in the spec, the inventory case of `vcf_headers.json` where it has one, the distinct-value gate where the tool computes values); bammetrics-only cases (input equal to output, failed run keeps an earlier output, BCF refused); `crates/cli/tests/<verb>.rs` with chained equals staged for a variant step (first, middle and last position before `write`, `.vcf` and `.vcf.gz`), or the refusal for a non-step; golden forms (Picard face, verb, two errors, a chain form or refusal).
- Commit `feat: <Tool>` and `test: <Tool> against Picard`.

### Task 3: SortVcf

Spec: `spec-SortVcf.md`. Several `INPUT`s (no list unrolling), `SEQUENCE_DICTIONARY` for a header without `##contig` lines, `same_dictionary` with the `AssertionError` wrap, samples equal to the first input's, `smart_merge` header, `VcfSorter`, the R6 regimes, `CREATE_INDEX` default true. Transform `sorted` per R1. The gap tests of infra.md section 5 for SortVcf run against Picard: `MAX_RECORDS_IN_RAM=2` against the default on every `vcf_writer` and `vcf_tools` fixture, a missing INFO key under `LENIENT`. Concordance on `sort_inputs.py` shuffles of 1,000 and 600,000 records and on the `vcf_shards.py` shards given in reverse.

### Task 4: MergeVcfs

Spec: `spec-MergeVcfs.md`. `INPUT` unrolled (`gather_bam_files::unroll_with`, `VCF_LIST`), `SEQUENCE_DICTIONARY` through the SAM header readers, `Comparator::of_header(first)` with `is_compatible`, sample check, `COMMENT` as `##MergeVcfs.comment`, `smart_merge`, `MergingLines`, the index dictionary from the SD file else the first header. Refused as a step per R1. Concordance on the `vcf_shards.py` shards, three inputs with records at one place, and incompatible contig and sample lists.

### Task 5: FindMendelianViolations

Spec: `spec-FindMendelianViolations.md`. `PedFile` from Task 2, every `MendelianViolationDetector` rule, `PL` added to `vcf::Genotype` (missing `PL` on a de novo candidate fails as Picard), `SKIP_CHROMS`, `FEMALE_CHROMS`, `MALE_CHROMS`, `PSEUDO_AUTOSOMAL_REGIONS` with Picard's default list, rows in `hash_map_order_checked` order of `FAMILY|FATHER|MOTHER|OFFSPRING`, the missing-sample WARN line, `VCF_DIR` per R2 through `SampleSubset` and the four INFO lines. Tap per R1, R5. Inputs: a synthetic trio VCF with GT, GQ, DP, AD, PL on autosomes, X, Y and the PAR, two families, and the PEDs of `sort_inputs.py`.

### Task 6: CombineGenotypingArrayVcfs

Spec: `spec-CombineGenotypingArrayVcfs.md`. `INPUT` unrolled; `smart_merge` in input order (R4) less the 38 sample-specific keys; a lock-step read of every input with Picard's site checks; genotypes concatenated, `AC`, `AF`, `AN` recalculated through `encode_genotypes`; the sample order Picard writes. Refused as a step per R1. Inputs: arrays VCFs from `tests/concordance/array_vcfs.py`, two and three samples.

### Task 7: MergePedIntoVcf

Spec: `spec-MergePedIntoVcf.md`. `ORIGINAL_VCF`, `PED_FILE`, `MAP_FILE`, `ZCALL_THRESHOLDS_FILE`, `ZCALL_VERSION`; `ZCallPed` and `read_thresholds` from Task 2; `GT`, `GTA`, `GTZ` rewritten as the spec lists, the header lines it adds; failures per R3. Transform `zcalled` per R1. Inputs: hand-written PED, MAP and thresholds files over an arrays VCF from `array_vcfs.py`.

### Task 8: Integration

**Files:** merge `w18/sort-vcf`, `w18/merge-vcfs`, `w18/find-mendelian-violations`, `w18/combine-genotyping-array-vcfs`, `w18/merge-ped-into-vcf`; counts 82 to 87 (`crates/cli/tests/schemas.rs`, `crates/cli/src/info/listing.rs`, `crates/embed/tests/api.rs` `tools_lists_82` renamed, `tests/harness/test_gen_wrappers.py`, `crates/cli/tests/grammar.rs` with one spelling `Case` per tool), `chain_positions.rs` (53 steps, 34 refusals), `_StepVerb` 63 to 66, `bammetrics.pyi` (`UPDATE_PYI=1` for core and cli), `bindings/r` (`NAMESPACE`, `R/tools.R`), `tools/wrappers/verbs.toml` and `integrations/` regenerated, `tests/embed/parity_cases.txt`, golden tool-list records, `tests/python/test_vcf_tools.py`; docs: `CHANGELOG.md` 0.36.0, `CLAUDE.md` (a paragraph per tool after the W17 paragraphs, counts), `README.md` rows, `docs/cli.md`, `docs/chaining.md` (the three variant steps, counts), `KNOWN_DIFFERENCES.md`, `docs/parity_status.md`, docs/07 (rows from D269 for R2 to R6 and each departure the tool reports list, the W18 row marked done), docs/04 rows of the five tools.

- [ ] **Step 1:** Merge, resolve counts, regenerate stubs, wrappers and golden tool lists.
- [ ] **Step 2:** Docs.
- [ ] **Step 3:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`, `make harness-test`, `make python-test`, `make wheel-check`, `python3 tools/gen_wrappers.py --check`, `make embed-check`, `cargo test -p bammetrics-embed --release`, then once on the queue `pytest tests/concordance -k "sort_vcf or merge_vcfs or mendelian or combine_genotyping or merge_ped or vcf_writer"` and `make memgate TIER=scale` for the `sort-vcf-10m` row (peak RSS under 1024 MiB).
- [ ] **Step 4:** Commit `docs: W18 VCF sort, merge and PED, 0.36.0`.
