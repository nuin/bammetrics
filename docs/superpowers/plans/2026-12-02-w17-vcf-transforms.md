# W17 VCF Transforms Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Wave W17 (0.35.0): five Picard 3.5.0 VCF tools, `RenameSampleInVcf`, `UpdateVcfSequenceDictionary`, `FixVcfHeader`, `FilterVcf` and `GatherVcfs`, each equal to Picard apart from the header lines `tests/concordance/vcf_headers.json` inventories, plus the tribble `.idx` of a plain VCF that decision D238 scheduled for this wave.

**Architecture:** The W16 VCF layer (`vcf_writer.rs`, `vcf/full_header.rs`, `vcf/encode.rs`, `stage/variant.rs`) gains the shared pieces first: header edits, an encoder with separate read and write headers, a writer option table with a per-tool `CREATE_INDEX` default, a tabix index without a dictionary, and the `.idx` writer. Then each tool is one core module with its verb, stage row or chain refusal, concordance module and golden forms, built on its own branch. Four tools are transforms of the variant stream; `GatherVcfs` reads several files and is refused as a step.

**Tech Stack:** Rust 1.100 (edition 2024), noodles 0.119 where the layer already uses it, Picard 3.5.0 through the queue shim, pytest concordance, the golden suite.

**Spec:** `docs/07_full_parity_program.md` row W17 (tier B, `calls3.vcf` split by contig, exit "5 tools equal apart from inventoried lines"), decisions D16 and D238. Per-tool specs written from the Picard 3.5.0 and htsjdk source on 2026-12-02: `.superpowers/sdd/w17-vcf-transforms/spec-<Tool>.md` (options, `doWork` steps, messages verbatim, traps, test inputs) and `infra.md` (the W16 layer and every registration surface). The implementer of a tool task reads its spec file first; this plan states only the decisions.

## Global Constraints

- Version 0.35.0 everywhere 0.34.7 is a version. Base: `e7/bindings` after the E7 pull request is open; this branch is rebased onto its final head before Task 1.
- Output equal to Picard byte for byte apart from the lines `vcf_headers.json` marks volatile for the tool (dates, command lines) and the `.idx` fields masked in Task 2.
- `JAVASCRIPT_FILE` (`JS`) on `FilterVcf` is `Opt::rejected` (D16, Q6).
- BCF input or output is refused until W20 (`split_vcfs::refuse_bcf`).
- An output that names an input, by device and inode, is refused before any file is opened (`registry::check_writable`). Picard truncates or deletes such files; each is a departure row.
- A failed run leaves no new file and keeps an earlier `OUTPUT` (`AtomicFile`). Picard leaves partial files; each is a departure row, never a parity test.
- Picard runs only through the queue (`run_picard.picard_env()`); one JVM at a time.
- Decisions start at D257 in docs/07 section 7.
- No GitHub Actions as a test loop, no CI job. Commit messages carry no AI reference. Scripts use `/usr/bin/sed`, `/bin/cp`, `/bin/ps`.

## Rulings this plan makes

- R1 `.idx` ported (Task 2). D238 says "port when a tool's Picard face writes a plain VCF (W17)", and `FilterVcf`, `FixVcfHeader` and `GatherVcfs` write one by default. The file holds the output's absolute URI, size and modification time, so the concordance compares it with those three fields masked. D238 and D246 are amended; the note "no `.idx` was written" goes away for every VCF tool, `write out.vcf --index` in a chain writes one.
- R2 `FixVcfHeader` without `HEADER` (rebuild mode) reads the input twice, so it is refused as a chain step with that reason. With `HEADER` it is a transform.
- R3 `GatherVcfs` is refused as a step on both stream kinds: it reads several files and its block copy needs them as files. A variant materialize step is left to a later wave.
- R4 A bare flag key (`FLG`) after a `FixVcfHeader` step is re-encoded as `FLG=.` by the chain (`AsWritten`, D252). Chained equals staged holds; the departure from Picard's stand-alone bytes gets a decision row.
- R5 Stream labels: `renamed` (RenameSampleInVcf), `dictionary` (UpdateVcfSequenceDictionary), `vcf-filtered` (FilterVcf), `header-fixed` (FixVcfHeader). Verbs: `rename-sample-in-vcf`, `update-vcf-sequence-dictionary`, `fix-vcf-header`, `filter-vcf`, `gather-vcfs`.

## Review Focus

1. A 4.3 input. Expected: `FilterVcf` and `FixVcfHeader` fail as Picard does (`Writing VCF version VCF4_3 is not implemented`), `RenameSampleInVcf` writes 4.2 as Picard does. Tests in Tasks 3, 5, 6.
2. A `.vcf.gz` output with `CREATE_INDEX` and no `##contig` line. Expected: a `.tbi` listing the record contigs in file order with length 0, as `TabixIndexCreator` without a dictionary. Tests in Tasks 1, 3, 5.
3. Records out of order with an index asked for. Expected: both fail (`Features added out of order`), no file left by bammetrics. Tests in Tasks 2, 3, 7.
4. Input equal to output, and a failed run over an existing output. Expected: refused before any byte, earlier output kept. Tests in Tasks 3 to 7.
5. A chained transform followed by `write r.vcf --index` and `-o r.vcf.gz`. Expected: chained equals staged, both index kinds. Tests in Tasks 3 to 6.

---

### Task 1: Version 0.35.0 and the shared VCF pieces

**Files:**
- Modify: version files as in every release (`Cargo.toml` and its 7 path versions, `Cargo.lock`, `CHANGELOG.md` heading `## 0.35.0` with a placeholder Task 8 fills, `tests/golden`, `tests/report`, `integrations/`, `tests/harness/test_gen_wrappers.py` version lines), `crates/core/src/vcf/full_header.rs`, `vcf/encode.rs`, `vcf/encode_genotypes.rs`, `vcf_writer.rs`, `vcf_writer/tabix.rs`, `split_vcfs.rs`, `crates/cli/src/chain/prepare/variant.rs`.
- Create: `tests/concordance/vcf_shards.py`.
- Test: `crates/core/src/vcf_writer/tests.rs`, `vcf/full_header` tests, `crates/cli/tests/vcf_chain.rs`.

**Interfaces (produces, for Tasks 2 to 7):**
- `VcfHeader::set_sequence_dictionary(&mut self, contigs: &[SequenceRecord])`: drops every `##contig` line, appends the new ones in order with `IDX` rank, quoting as `toStringEncoding`; updates `dictionary()` and the site contigs. `SequenceRecord { name: String, length: i32, assembly: Option<String> }` lives in `vcf.rs`.
- `VcfHeader::add_if_absent(&mut self, line: StructuredLine) -> bool` (first wins, FilterVcf) and `VcfHeader::with_added(&self, lines: &[StructuredLine]) -> VcfHeader` (replace by ID, FixVcfHeader); `StructuredLine::{Filter { id, description }, Info { .. }, Format { id, number, ty, description }}`; `add_other_if_absent(&mut self, key: &str, value: &str) -> bool` (GatherVcfs comment lines).
- `Encoder::new_for(input: &VcfHeader, output: &VcfHeader)`: decode-time lookups on the input header (flag drop, key-alone rule, percent decoding, eager genotypes), write-time lookups on the output header (missing key check, `Number=0`, FORMAT keys). `Encoder::new(h)` stays and equals `new_for(h, h)`. A shared site-column writer and `parse_info` that FilterVcf reuses.
- `split_vcfs::WriterOptions::from_invocation_with(inv, index_default: bool)`; `INDEX_OPTION` gains a twin `INDEX_OPTION_FALSE` whose help says default false.
- `VcfWriter::create_indexed_by(..)` accepts `None` for a `.vcf.gz`: `TabixBuilder::new(None)` lists record contigs in file order with length 0.
- `transform_step` takes the stringency refusal from the stage row: `VariantTransformRow { tool, build, label, strict_only: bool }`.
- `vcf_shards.py OUT`: writes `calls3.vcf` cut by contig into `c1.vcf` (113 records), `c2.vcf` (51), `c3.vcf` (header only), each also as bgzip `.vcf.gz` with `.tbi`; the one-sample cuts `calls3_S1.c1.vcf`, `.c2`, `.c3`; a 200,000-record pair on c1 and c2 for multi-block BGZF.

- [ ] **Step 1:** Version bump to 0.35.0 with `make golden-update`, `UPDATE_REPORT=1 cargo test -p bammetrics-report`, `python3 tools/gen_wrappers.py`; `git diff -U0 tests/golden tests/report integrations | grep '^[-+]' | grep -v 0.3[45]` shows only PDF sizes and headers. Commit `chore: version 0.35.0`.
- [ ] **Step 2: Failing tests:** `set_sequence_dictionary_rewrites_contig_lines` (text equal to the inventory's UpdateVcfSequenceDictionary output header), `add_if_absent_keeps_the_first`, `with_added_replaces_by_id`, `encoder_new_for_equals_new_on_one_header` (every line of `calls3.vcf`), `tbi_without_dictionary_lists_record_contigs`, `rename_row_allows_lenient_stringency` (a stage row with `strict_only: false`).
- [ ] **Step 3:** Implement. `MakeSitesOnlyVcf` keeps `strict_only: true`; its chain messages stay byte for byte (golden unchanged).
- [ ] **Step 4:** Write `vcf_shards.py`; `pytest tests/concordance/test_vcf_writer.py -k shards` round-trips each shard through `bammetrics` `write` against Picard `VcfFormatConverter`.
- [ ] **Step 5:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`.
- [ ] **Step 6:** Commit `feat(vcf): header edits, two-header encoder, tabix without a dictionary, shards`.

### Task 2: The tribble `.idx` of a plain VCF

**Files:**
- Create: `crates/core/src/vcf_writer/tribble.rs`, `crates/core/src/vcf_writer/tribble/tests.rs`, `tests/concordance/test_tribble_index.py`.
- Modify: `vcf_writer.rs` (`VcfOptions::index` writes `PATH.idx` beside a plain output; `plain_index_refusal` removed), `split_vcfs.rs` (the D246 note removed), `crates/cli/src/chain/stage/sinks.rs` or wherever `write --index` refuses a plain VCF, golden records that held the note or the refusal.

**Interfaces:** `tribble::IndexBuilder::new(path: &Path, dictionary: Option<&Dictionary>)`, `add(contig: &str, start: i32, end: i32, file_offset: u64) -> Result<()>` (fails `Features added out of order` as htsjdk), `finish(file_size: u64, mtime_ms: i64) -> Vec<u8>`. htsjdk's `DynamicIndexCreator`: a `LinearIndexCreator` (bin width 8000, then optimized to `MAX_FEATURES_PER_BIN` 100 as `optimize` does) and an `IntervalIndexCreator` (feature count 600 per interval) fed together, the choice by `IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME` density score. Header: magic `TIDX`, type, version 3, the URI `file://` plus the absolute path, size, mtime, empty MD5, flags, then the sequence dictionary properties htsjdk writes. Read the htsjdk 4.x/5.0 source Picard 3.5.0 ships for every byte.

- [ ] **Step 1: Failing tests:** `linear_index_of_calls3_equals_picard_masked` (unit test against `tests/data/vcf_tools/idx/` files Picard wrote, URI, size and mtime masked), `interval_tree_chosen_for_dense_contig` (the 200,000-record shard), `out_of_order_fails`, `empty_vcf_index`.
- [ ] **Step 2:** `tests/data/make_vcf_tools_fixtures.py` gains the Picard `.idx` files: `VcfFormatConverter` of `calls3.vcf`, `c3.vcf` (no record) and the 200,000-record shard, `CREATE_INDEX=true`.
- [ ] **Step 3:** Implement. `test_tribble_index.py` runs `SplitVcfs`, `MakeSitesOnlyVcf` and a chain `write r.vcf --index` against Picard and compares each `.idx` masked (helper `compare_idx(a, b)` in `compare.py`: parse the header, replace URI, size and mtime, compare the rest byte for byte).
- [ ] **Step 4:** Gates as Task 1, plus `pytest tests/concordance/test_tribble_index.py test_split_vcfs.py test_make_sites_only_vcf.py test_vcf_writer.py`, `make golden-update` for the changed note records and a review of that diff.
- [ ] **Step 5:** Commit `feat(vcf): the tribble .idx beside a plain VCF (D238)`.

### Tasks 3 to 7: one tool each

These run on branches `w17/<verb>` in worktrees `../bammetrics-w17-<verb>` made from `w17/vcf-transforms` after Task 2. Each touches its own core module and tests, its verb row, its stage row or refusal, its concordance module and inputs script, its golden case array, its glossary entry and its `docs/cli.md` and README row. Count assertions (tools 77, chain refusals 24, step names 59) and the generated stubs are left for Task 8, which merges the five; a task may bump them locally to run its gates and Task 8 resolves the conflicts. Each task runs its own concordance module through the queue.

Every tool task:
- Reads `.superpowers/sdd/w17-vcf-transforms/spec-<Tool>.md` first and implements every option, message and trap it lists, or records in its report why one is left out.
- Tests: a Rust `tests.rs` beside the module; `tests/concordance/test_<snake_class>.py` (default options, every option, error parity for each message in the spec, the inventory case of `vcf_headers.json`, `calls3` shards from `vcf_shards.py`, the distinct-value gate where the tool computes values); bammetrics-only cases (input equal to output, failed run keeps an earlier output, BCF refused); `crates/cli/tests/<verb>.rs` with chained equals staged for a transform (first, middle and last position before `write`, `.vcf` and `.vcf.gz`), or the refusal for a non-step; golden forms (Picard face, verb, two errors, a chain form or refusal).
- Commit `feat: <Tool>` and `test: <Tool> against Picard`.

### Task 3: RenameSampleInVcf

Spec: `spec-RenameSampleInVcf.md` (about 330 lines). `CREATE_INDEX` default false (`from_invocation_with(inv, false)`). One-sample input renamed through `set_samples`; a zero-sample input goes through `SampleSubset` and writes `GT ./.` as Picard. `NEW_SAMPLE_NAME` with a line feed fails; tab and CR pass on the Picard face; a chain step refuses tab and CR (the read-back would see several columns). Transform `renamed`, `strict_only: false`.

### Task 4: UpdateVcfSequenceDictionary

Spec: `spec-UpdateVcfSequenceDictionary.md` (about 520 lines). `SEQUENCE_DICTIONARY` from any source the spec lists (`.dict`, FASTA with its `.dict`, SAM, BAM, CRAM header, interval list, VCF `##contig` lines), the lenient `.dict` reader of the spec; `set_sequence_dictionary` from Task 1. Header-only transform `dictionary`; a later `write --index` fails on a record whose contig the new dictionary lacks, as Picard.

### Task 5: FilterVcf

Spec: `spec-FilterVcf.md` (about 800 lines). `crates/core/src/filter_vcf.rs` and `vcf/filter_record.rs` (the AB, FS and QD site filters, the genotype filters, `AllGtsFiltered`), the five header lines through `add_if_absent`. `JAVASCRIPT_FILE`, `JS` rejected naming D16. Transform `vcf-filtered`, keeps every record.

### Task 6: FixVcfHeader

Spec: `spec-FixVcfHeader.md` (about 1,170 lines). Replace mode through `with_added` and `Encoder::new_for`; rebuild mode scans the input once for keys, then writes (`CHECK_FIRST_N_RECORDS`). `.tbi` always on a `.vcf.gz`, `.idx` always on a `.vcf` (Task 2). Transform `header-fixed` in replace mode; rebuild mode refused as a step (R2); the `FLG=.` decision row (R4).

### Task 7: GatherVcfs

Spec: `spec-GatherVcfs.md` (about 1,000 lines). `IOUtil.unrollPaths` through `gather_bam_files::unroll_with(given, extensions)`; the conventional route (each file read, encoded under the first header, order checked at file boundaries) and the block copy when every name is block-compressed (`bgzf_copy::copy_vcf`: header end scanned over inflated blocks, the rest of that block deflated again, later blocks copied raw, one EOF block). `REORDER_INPUT_BY_FIRST_VARIANT`, `COMMENT` through `add_other_if_absent`. Not a step on either kind (R3): `chain/args.rs` `not_a_step` reason "reads several VCFs".

### Task 8: Integration

**Files:** merge `w17/rename-sample-in-vcf`, `w17/update-vcf-sequence-dictionary`, `w17/filter-vcf`, `w17/fix-vcf-header`, `w17/gather-vcfs`; count assertions 77 to 82 (`crates/cli/tests/schemas.rs`, `crates/cli/src/info/listing.rs`, `crates/embed/tests/api.rs` `tools_lists_77` renamed, `tests/harness/test_gen_wrappers.py`, `crates/cli/tests/grammar.rs` with one spelling `Case` per tool), `chain_positions.rs` (53 steps, 29 refusals), `_StepVerb` 59 to 63, `bammetrics.pyi` (`UPDATE_PYI=1` for core and cli), `tools/wrappers/verbs.toml` and `integrations/` regenerated, `tests/embed/parity_cases.txt`, the R tool functions (`UPDATE_R=1 cargo test -p bammetrics-core r_functions` when E7's Task 8 is on the base), golden tool-list records, `tests/python/test_vcf_tools.py`; docs: `CHANGELOG.md` 0.35.0, `CLAUDE.md` (a paragraph per tool after the W16 paragraphs, counts), `README.md` rows, `docs/cli.md`, `docs/chaining.md` (the four steps, counts), `KNOWN_DIFFERENCES.md`, `docs/parity_status.md`, docs/07 (rows from D257 for R1 to R5 and each departure the tool reports list, D238 and D246 amended, the W17 row marked done), `docs/04` rows of the five tools.

- [ ] **Step 1:** Merge, resolve counts, regenerate stubs, wrappers and golden tool lists.
- [ ] **Step 2:** Docs.
- [ ] **Step 3:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`, `make harness-test`, `make python-test`, `make wheel-check`, `python3 tools/gen_wrappers.py --check`, `make embed-check`, `cargo test -p bammetrics-embed --release`, then once on the queue `pytest tests/concordance -k "vcf or tribble or rename or dictionary or filter_vcf or fix_vcf or gather"` and `make memgate` for a GatherVcfs row on the 200,000-record shards (peak RSS under 500 MiB, the VCF writer target of docs/07 section 6).
- [ ] **Step 4:** Commit `docs: W17 VCF transforms, 0.35.0`.
