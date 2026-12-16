# W30 ValidateSamFile 2 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** bammetrics 0.47.0 adds the header, read-group, program-record, sort-order and tag rules of ValidateSamFile to `crates/core/src/validate_sam/`, plus SAM text input, `REFERENCE_SEQUENCE` with the NM check and `IS_BISULFITE_SEQUENCED`. No registry tool until W31 (R1): the count stays 113. Exit criterion of docs/07 row W30, oracle tier A: for every case of `tests/data/validate_sam/` tagged `wave = 30`, one Picard 3.5.0 run per case and mode, the core example `crates/core/examples/validate_sam.rs` prints the same standard output bytes as Picard's `OUTPUT` file in `MODE=VERBOSE` and `MODE=SUMMARY` (two masks only: `File <path>` and the `CG:B` identity hash, R20) and exits with Picard's `doWork` status (255 for -1). Every W30 message site has a fixture or a line in `UNREACHABLE30` with its reason; the 5 SAM-text-only sites of W29 get their fixtures.

**Architecture:** Five changes to W29's module. (1) `validate_sam/header.rs`: htsjdk's `SAMTextHeaderCodec.decode` at SILENT with its errors collected, over a collecting form of `sam_text::read::HeaderLine::clean` and `interval_ops::Header::decode_validating` (duplicate `@RG` IDs kept), then `SamFileValidator.validateHeader`. It replaces noodles in `Reader::open` and serves SAM text too. (2) Record steps 3, 4, 6 to 9 of spec-rules section 2.2 in `Steps::record`: sort order over `sam_order` keys, read group, NM, E2 and U2, tags, the once-per-file empty-dictionary line. (3) `validate_sam/sam_input.rs`: SAM text (plain, gzip, BGZF) routed by `cram::sniff` before `Reader::open`, records parsed by a new `sam_text::LineParser::parse_fields` into an owned `TextRecord` that keeps MAPQ above 255, unknown reference names and a QUAL of another length; no read-ahead. A `ValidatorRecord` trait keeps one copy of the steps for both inputs. (4) `validate_sam/reference.rs`: htsjdk's `ReferenceSequenceFileWalker` over `indexed_fasta`, with `set_nm_md_and_uq_tags::sam_nm` (`calculateSamNmTag`, bisulfite rule) and `isSameDictionary`. (5) The corpus generator writes the 113 probe inputs, 4 references and 6 new cases; `cases.tsv` gains `input` and `args` columns. Tasks run one after the other in one worktree (R6).

**Tech Stack:** Rust 1.99, edition 2024; Picard 3.5.0 (htsjdk 5.0.0) through the queue; Python struct and zlib through `tests/concordance/raw_bam.py`; pytest concordance; Python 3.12 venv in the worktree.

**Spec:** docs/07_full_parity_program.md rows W30 and W31, plus `.superpowers/sdd/w30-validate-sam-2/`: `rulings.md` (R1 to R8, binding), `spec-rules.md` (29 W30 types, 24 reachable; every message with its probe; the order inside `validateHeader`, one header line and one record; sort, RG, NM, E2, U2, tag rules; SAM text; unreachable sites; port map), `infra.md` (the three pieces of plumbing, extension points of W29, version-bump files, memgate and docs places, traps), `w29-common.md`, `w29-spec-rules.md`, `w29-spec-driver.md`. Probe inputs and outputs: `.superpowers/sdd/w30-validate-sam-2/probes/` (`make_cases.py`, `make_cases2.py`, `make_cases3.py` write 113 inputs; `run.py` to `run4.py` ran 135 runs per mode; `out*/<run>.<MODE>.txt` hold Picard's bytes, `out*/codes.txt` the 270 `doWork` returns; `out4/dot.txt`, `dotdot.txt`, `slash.txt` the three path forms).

## Global Constraints

- Version 0.47.0. docs/07 row W30 and docs/parity_status.md row W30 read "0.47.0 (planned 0.48.0)" (R1). Decision rows from D532.
- No registry tool (R1). `registry::TOOLS` stays 113; no verb, golden case, Python function, wrapper, README row, `docs/cli.md` entry or `registration.rs` change.
- Messages byte equal to Picard 3.5.0 (R3). Java collection orders that reach output through `java.rs`, a tree bin refused (R4, D445).
- One worktree `/Users/nuin/Projects/bammetrics-w30`, its own `target` (R6). Every cargo command: `nice -n 15 env CARGO_BUILD_JOBS=6 cargo ...`, in the foreground, after the 1-minute load is at or below 40 (R8). One compiling agent at a time.
- Python from `/Users/nuin/Projects/bammetrics-w30/.venv` (python3.12). Nothing written under `/Users/nuin/Projects/bammetrics` or through `tests/corpus/out`.
- Picard only through the queue (`run_picard.picard_env()`, `run_picard.picard_batch`); scratch under `target/` or the session scratchpad.
- Picard's INFO, WARN and ERROR log lines are not printed or compared (W29 R9). Report lines and exit status are the output.
- Every output through `AtomicFile`; exit 255 leaves no `OUTPUT` file (W29 R13, accepted by the owner, R5).
- No new dependency. `RawRecord`, `checked_tags_start`, `pass.rs` and `BlockEnds` keep their refusals. The SAM text reading of every other tool prints the same bytes: `make golden` both builds and `tests/concordance/test_view_sam.py` unchanged.
- No gold-plating (R7): 5 tasks, Minor review findings parked in the PR.
- Commit messages carry no AI reference. No commit to `main`; everything on `w30/validate-sam-2`.

## Rulings

R1 to R8 are the controller's (`rulings.md`). R12 on decide the open questions of `spec-rules.md` section 7 and `infra.md` section 7. Each gives what, why, cost if wrong.

Owner questions (in the PR, not blocking): (1) R23 refuses a `REFERENCE_SEQUENCE` without a `.fai` (exit 1 naming the `.fai`), where Picard walks the FASTA in order. (2) R29: on a Picard exception at open (exit -1) Picard leaves an empty `OUTPUT` file, and inside the loop it leaves the lines written so far; bammetrics leaves no file in both (W29 R13). The owner accepted R13 on 2026-12-10 for the in-loop case; the open-time case is new.

- R12 One htsjdk header decoder. `sam_text::read` gains `decode_collecting(text, &mut Vec<CodecError>)`: the checks of `HeaderLine::clean` (spec-rules 2.1) with the reason texts it already holds, each error kept as `(Type, reason, line)` at SILENT, plus the `@RG DT` check through `java_date::decode_date` (`INVALID_DATE_STRING`, warning). `clean` and `clean_header_line` keep their behaviour: DT is checked in collecting mode only. `interval_ops::Header::decode_validating` is `decode` with duplicate `@RG` IDs kept in header order (`setReadGroups` keeps both); it still crashes where htsjdk crashes at open: duplicate `@PG` ID (`Program record with group id p already exists in SAMFileHeader!`), `LN` through `parse_integer` (`For input string: "abc"`), a duplicate `@SQ` name. `validate_sam` drops every noodles `sam::Header`: `Opened.header` becomes the `interval_ops::Header` model, `ReadGroups::from_ids` takes its read group IDs, the sort order is `Header::sort_order()` (a bad `SO` already `unknown`). The binary-dictionary checks of `reader.rs` stay, against the decoded `@SQ` list (`For sequence 0, text and binary have different names in file <path>`). Why: noodles refuses `@XY`, `@hd`, a bad key and a missing tag, which Picard reads; infra traps 1 and 2. Cost if wrong: header error order on about 40 fixtures.
- R13 File-level order. Open (header decode and its crashes), then the termination line (W29 R14), then `validateHeader` (spec-rules section 2, steps 1 to 6), then the records, then the pair sweep. An open failure exits 255 with empty standard output and no termination line (probes `h_dup_pg`, `h_sq_ln_text`, `h_text_binary_name_differs`, `s_dup_pg`). The termination status may be computed first; its line is written after open succeeds. Why: Picard opens at line 236 and checks termination at 259; probe `h_no_eof_and_header` prints the termination line first. Cost if wrong: one line on two fixtures.
- R14 The `File <source>, ` slot. `ValidationError` gains `source: Option<String>`, printed before `Record` as `SAMValidationError.toString` does. Only header codec errors of a BAM carry it. The text is `java.io.File.getAbsolutePath()`: the working directory, `/` and `INPUT` as given when relative; `//` collapsed to `/`, `.` and `..` kept, no symlink resolved. A new `java::absolute_path(input: &Path) -> String` holds it; its unit test takes `out4/dot.txt`, `dotdot.txt` and `slash.txt` as truth. Corpus files write it as `<path>`; both gates put the absolute input path back. Why: spec-rules 1.2 and 1.3. Cost if wrong: one path form.
- R15 Codec lines. A codec error prints `Error parsing SAM header. <reason>. Line:\n<line>` with no `Record <n>, ` (`processValidationErrors` sets -1). The two lines count as one error for `MAX_OUTPUT`. BAM header text is decoded one char per byte (Latin-1) and written as UTF-8 (`java::latin1_utf8`); SAM text is UTF-8. The `GO` reason ends `bogus.`, so the line reads `bogus.. Line:`. Why: spec-rules 1.1, 1.6, 3.1. Cost if wrong: none; the fixtures hold the bytes.
- R16 `MAX_OUTPUT` inside `validateHeader` is a caught stop: the `Maximum output of [N] errors reached.` line, no record walk, no pair sweep; VERBOSE exits by the errors counted so far, SUMMARY counts every header error. Fixture `h_many@mo2` (VERBOSE exit 3, SUMMARY exit 2). Why: infra open question 1, settled by the probe. Cost if wrong: none.
- R17 Header rule details. `PL` is checked as `PlatformValue.valueOf(pl.toUpperCase())` over the 14 values (spec-rules 3.2), upper-cased with `str::to_uppercase` (Java's root-locale result for ASCII and for `ı` and `ß`). `REF_SEQ_TOO_LONG_FOR_BAI` fires for `LN > 536870912` and lists `SAMSequenceRecord(name=..,length=..,dict_index=..,assembly=..,alternate_names=[..])` joined by `, `. Task 2 reads `SAMSequenceRecord.getAlternativeSequenceNames` in the htsjdk 5.0.0 source (GitHub tag `5.0.0`; offline, `javap -p -v` on the class from the Picard jar): a `HashSet` goes through `java::StringHashSet` order (R4), a `LinkedHashSet` or list keeps file order; new fixture `h_long_ref_alt_order` (`AN:zz,a,mm,a`) settles it in Task 5. `DUPLICATE_READ_GROUP_ID` is `HashSet` membership in header order: no output order. Why: R4 is the only Java order W30 can meet. Cost if wrong: one line order.
- R18 Record steps (spec-rules 2.2). `Steps::record` runs: `isValid`, mate fields, `validateSortOrder` (returns `has_valid_sort_order`), `validateReadGroup`, `validateCigar` (returns `cigar_is_valid`; an unmapped record is valid; the CIGAR adder sets a found flag, infra trap 9), NM when `cigar_is_valid`, E2 then U2, tags, the validator's `ERROR::MISSING_SEQUENCE_DICTIONARY:Sequence dictionary is empty` once per file at the first mapped record of an empty dictionary, `QUALITY_NOT_STORED`. Read group: `getReadGroup()` is null for an ID the header lacks, so `RECORD_MISSING_READ_GROUP` (no record number) fires and site 393 is unreachable; an `RG` of a non-String type exits 255 (`class java.lang.Integer cannot be cast to class java.lang.String ...`, probe `r_rg_int`). Why: probe `r_all_steps`. Cost if wrong: line order on the mixed fixtures.
- R19 Sort order. `SAMSortOrderChecker` ported: `coordinate` through `sam_order::CoordinateKey`, `queryname` through `QuerynameKey`, `duplicate` through `DuplicateKey`, each in its `fileOrderCompare` form, `prev <= rec` in order; `unsorted` and `unknown` check nothing. The previous record is the one just read, in order or not. Message `The record is out of [<order>] order, prior read name [<name>], prior coodinates [<ref index>:<1-based start>]` (htsjdk's spelling). An unmapped previous record prints `[-1:0]`. Under `SO:duplicate` a record `DuplicateKey::unscored` marks exits 255 with `sam_order::Scoring`'s htsjdk text; new fixture `r_order_duplicate_unscored` settles it in Task 5. Why: spec-rules 3.4; open question 4. Cost if wrong: one crash fixture.
- R20 Tags. The tag list is htsjdk's after `BinaryTagCodec.readTags` (`bam_raw::HtsjdkTags` order: sorted by the 16-bit tag value, a repeated tag keeping its last value), or `setAttribute` order for SAM text (last value kept). Per tag: `TAG_VALUE_TOO_LARGE` (`Numeric value too large for tag XI`) for a value held as `Long` (BAM `I` above 2147483647; SAM `i` in 2147483648 to 4294967295), then the duplicate check, which never fires; then `CG_TAG_FOUND_IN_ATTRIBUTES` once when a `CG` is an attribute. A `CG:Z` value prints as its text. A `CG:B:I` value prints `[I@` plus Java's identity hash, which changes per JVM run: bammetrics prints `[I@0`; `import_expected` rewrites Picard's `[I@<hex>` to `[I@<hash>` and both gates rewrite the example's output the same way before comparing VERBOSE; SUMMARY is compared whole; KNOWN_DIFFERENCES holds it (`r_cg_b`, `s_cg_b`). `DUPLICATE_SAM_TAG` is unreachable. Why: spec-rules 3.8, 5.1, 5.3. Cost if wrong: one masked line.
- R21 E2 and U2 (`validateSecondaryBaseCalls`). E2 length differs: `MISMATCH_READ_LENGTH_AND_E2_LENGTH`; then over `min(len)` bases the first base equal to the read's (`basesEqual`, case ignored; `N`, `n`, `.` on either side skipped) gives one `E2_BASE_EQUALS_PRIMARY_BASE` (`Secondary base call  (<e2>) == primary base call (<read>)`, two spaces, the E2 byte as stored). U2 length differs: `MISMATCH_READ_LENGTH_AND_U2_LENGTH`. A non-String E2 or U2 exits 255 (`ClassCastException`), unit test only. Why: spec-rules 3.7. Cost if wrong: none.
- R22 NM. Mapped records whose CIGAR step found nothing. `NM` is read as `getIntegerAttribute`: absent gives `MISSING_TAG_NM` (with or without `R=`); a float is truncated (`Number.longValue`); a String (`Value for tag NM is not Number: class java.lang.String`) or a value outside `int` (`Value for tag NM is not in Integer range: 3000000000`) exits 255 always, never swallowed (probe `r_nm_type_z_out_of_order`). With `R=`, reality is `sam_nm` (R23) and a difference gives `INVALID_TAG_NM` (`NM tag (nucleotide differences) in file [<tag>] does not match reality [<n>]`). `Crash` gains `swallowable: bool`: the walker's backward request (`Requesting earlier reference sequence: <i> < <j>`), a missing contig (`Reference sequence (<i>) not found in <file>`) and a counting failure (`Exception counting mismatches for read <read>`) are `SAMException`s, swallowed when the record failed the sort check, else exit 255 with the lines so far and no `SAMFormatException on record` line (probes `r_nm_walker_back@ref`, `r_nm_walker_back_coord@ref`). Why: infra traps 4 and 5. Cost if wrong: exit status on 3 fixtures.
- R23 Reference. `REFERENCE_SEQUENCE`/`R` opens through `indexed_fasta::open` (FASTA extensions, `.fai`, `.gzi`, `.dict`); its files join the output-is-input refusal. `validate_sam/reference.rs` `Walker` holds one contig: with a `.dict` the contig is `dict[index].name` found in the `.fai`; without a `.dict` the `.fai` entry at `index` (probe `r_nm_wrong@ref_nodict` runs the NM check). A request below the held index is the backward `SAMException`. `get(-1)` follows the htsjdk 5.0.0 source, read by Task 4; new fixture `r_nm_mapped_star@ref` settles it in Task 5. A FASTA without `.fai` exits 1 with `validate_sam: REFERENCE_SEQUENCE needs an index: <path>.fai not found` (owner question 1, KNOWN_DIFFERENCES). `set_nm_md_and_uq_tags::sam_nm(cigar, read, reference, start, negative, bisulfite) -> Result<i64, &'static str>` is `calculateSamNmTag` (`countMismatches` with `matchAmbiguousRef=false`, IUPAC `basesEqual` or `bisulfiteBasesEqual`, I and D lengths added; an `Err` where Java's array access throws); `bisulfite_nm` becomes a call to it; `md_and_nm` is untouched and unused. `IS_BISULFITE_SEQUENCED` (default false) feeds it. `MISMATCH_FILE_SEQ_DICT` (`Mismatch between file and sequence dictionary`) is `isSameDictionary`: index, length (0 matches any), then `M5` compared as `BigInteger(hex, 16)` when both have one (case and leading zeros ignored; a non-hex `M5` exits 255 with `NumberFormatException`'s text), else name or an alternate name; then a reference with more sequences fails. Only with a `.dict`. Unit tests, no `M5` fixture. `options.rs` `LATER` keeps `VALIDATE_INDEX` and `INDEX_VALIDATION_STRINGENCY` only. Why: infra section 3; R7 rules out porting the unindexed `FastaSequenceFile` walk. Cost if wrong: the owner question; one fixture's exit.
- R24 SAM text input. `validate` routes on `cram::sniff` before `Reader::open`: `Bam` keeps the W29 reader; `Sam` and `GzipSam` (gzip and BGZF) take `sam_input.rs` (decompression as `pass.rs` `sam_reader` does it); `Cram` exits 1 with `validate_sam reads BAM and SAM text in 0.47.0: CRAM arrives in W31`. The text path reads at SILENT: parser errors are dropped (`reportErrorParsingLine`), `isValid` runs only in the validator. `LineParser::parse_fields(line, n) -> io::Result<TextRecord>` skips `encode`; `TextRecord` owns the fields, MAPQ as `i32`, `RefIndex::Unknown(name)` for a name the dictionary lacks, the QUAL length free; `LineParser::from_dictionary(names, lengths, read_group_ids, stringency)` builds it from R12's model. No read-ahead: a fatal parse error on record N (`Not enough fields`, a non-numeric field) prints `SAMFormatException on record <N-1>1` (record 1: `01`) and exits 255; a non-`SAMFormatException` throw (`Invalid fastq character`) exits 255 with no line. Header codec errors carry no `File` slot. The termination check runs on every regular file: plain and gzip SAM are healthy, a BGZF SAM gets the BGZF rules. A `ValidatorRecord` trait (`view()`, `name()`, `flag()`, `ref_index()`, `mate_ref_index()`, `bases()`, `qualities()`, `tags()`, `mate_cigar_text()`, `cigar()`) is implemented by `LenientRecord` and `TextRecord`; `Steps::record` and `walk` take it, so the steps exist once. Three new fixtures: `s_gz_header_errors` (gzip) and `s_bgzf_header_errors` (BGZF) with the `s_header_errors` text, and `s_gz_truncated` (a gzip member cut inside the records), each settled by Task 5's Picard run. Why: spec-rules section 4; infra 2.2; W29 R15. Cost if wrong: crash-line counts on 4 fixtures.
- R25 Unreachable (`UNREACHABLE30`): `MISSING_VERSION_NUMBER` (`new SAMFileHeader()` sets VN 1.6; an empty VN is POORLY_FORMATTED and dropped), `DUPLICATE_PROGRAM_GROUP_ID` (`addProgramRecord` throws at open, exit 255: `h_dup_pg`, `s_dup_pg`), `DUPLICATE_SAM_TAG` (the tag list keeps one value per tag), `HEADER_TAG_NON_CONFORMING_VALUE` site codec 236 (SO rewritten to `unknown` first), `READ_GROUP_NOT_FOUND` site SamFileValidator 393 (`getReadGroup` null). Each names its probe. Why: R3. Cost if wrong: none.
- R26 Corpus. `cases.tsv` columns become `case, wave, input, args, rules, note`. `input` is a file name in the corpus directory (default `<case>.bam`); `args` is a space-separated list of extra Picard arguments whose file values are corpus file names (`R=ref.fa`, `IS_BISULFITE_SEQUENCED=true`, `MAX_OUTPUT=2`), made absolute by both runners. Rows keep the probe run names, `@variant` included (`r_nm_wrong@ref_nodict` reads `r_nm_wrong.bam` with `R=ref_nodict.fa`). The generator ports `probes/make_cases.py`, `make_cases2.py`, `make_cases3.py`: the 113 inputs (83 BAM, 30 SAM text), `ref.fa`, `ref_long.fa`, `ref_nodict.fa`, `ref2.fa` with their `.fai` and `.dict` (seed 7), and the 6 new cases of R17, R19, R23, R24. `import_expected` copies the 135 probe runs per mode from `probes/out`, `out2`, `out3`, `out4` (the path probes excluded) and rewrites `File <any path>, ` to `File <path>, ` by regex, the URI to `<uri>`. Two probe inputs share the name `s_order_coord`: `make_cases.py` line 129 (its `replace("r1", "r2")` also turns `chr1` into `chr2`, so Picard prints `INVALID_REFERENCE_INDEX` on record 2, `out/`) and `make_cases3.py` line 14 (the order case, `out3/`); the first becomes `s_unknown_rname_second`, the second keeps the name. The 5 W29 rows tagged `wave = 30` stay. Rows: 129 + 141 = 270; `wave = 30`: 146. Why: infra section 1 (missing columns). Cost if wrong: fixture regeneration.
- R27 Gates. Rust `crates/core/tests/validate_sam.rs`: `WAVE_30` and `wave_30_cases_are_skipped` go; `every_wave_30_case` runs every `wave = 30` row with an `expected/` file through `run_cli` with its input and args, `<path>` and `<uri>` put back, the example's `[I@<hex>` rewritten to `[I@<hash>`; a row without an `expected/` file (the 6 new cases until Task 5) is listed as skipped; tasks 2 to 4 hold the not-yet-ported cases in an `IGNORED_UNTIL` list keyed by task, empty at the end of Task 4. Python `test_validate_sam_file.py`: `test_fixture` over `CASES_29 + CASES_30`; `SITES30` (one row per W30 site: type, site, fixture) and `UNREACHABLE30`; `test_rules_are_covered` asserts both tables cover the 29 types; the W29 `SAM_TEXT` sites move from `UNREACHABLE` into `SITES` with their `s_*` fixtures (W29 counts: 61 sites, 54 with a fixture, 7 unreachable); `test_only_w29_types` stays on wave 29; `test_refused_keys` and `test_sam_text_and_cram_are_refused` shrink to the W31 keys and CRAM. Why: R3. Cost if wrong: none.
- R28 Memgate. One fixture row, `validate-sam example many sam text fixture`: `make_validate_sam_fixtures.py --many N OUT` also writes `many_unsorted.sam` (the unsorted BAM's records as SAM text), run with `MODE=SUMMARY`, limit 8 times the largest of three measured peaks and at least 64 MiB, name in `tests/harness/test_memgate.py`. The NM walker holds one contig: no row. Why: the SAM reader is new; the mate maps are W29's. Cost if wrong: one limit.
- R29 Departures. KNOWN_DIFFERENCES section `## ValidateSamFile part 2 (wave W30)`: the `CG:B` hash (R20), the unindexed reference refusal (R23), no `OUTPUT` file on 255 at open where Picard leaves an empty one (R13 of W29, owner question 2), each fixture outcome Task 5 finds that differs and is accepted. docs/07 decision rows D515 and D525 get "accepted by the owner on 2026-12-10" (R5). Why: R5. Cost if wrong: none.
- R30 Line budget. Task 5 measures `wc -l` of `validate_sam/` and the W30 share of `sam_text/`, `interval_ops/header.rs`, `set_nm_md_and_uq_tags.rs`, `java.rs`, and writes it into docs/07 line 209 beside W29's 3,987. No cut: the budget was passed by W29. Cost if wrong: none.

## Review Focus

- Header: codec errors in line order and in field order inside a line; `File <path>` on BAM only; no `Record` slot; two-line messages counted once by `MAX_OUTPUT`; `bogus.. Line:`; duplicate `@RG` kept; crashes at open with empty standard output and no termination line; `clean` and `clean_header_line` unchanged for every other tool (golden, `test_view_sam.py`).
- `validateHeader` order: codec errors, VN, `MISMATCH_FILE_SEQ_DICT`, `REF_SEQ_TOO_LONG_FOR_BAI`, `MISSING_READ_GROUP`, then per `@RG`: duplicate, missing PL, invalid PL; trailing spaces of the two PL messages; `Read name <RG ID>` slot.
- Record step order of `r_all_steps`; `cigar_is_valid` gating NM; the swallow rule tied to `has_valid_sort_order`; `RuntimeException`s never swallowed; `RECORD_MISSING_READ_GROUP` with no record number; the empty-dictionary line once per file.
- Sort: `prior coodinates` spelling, 1-based start, `[-1:0]` for unmapped, the previous record always the last read.
- Tags in htsjdk order with the last value kept; `Long` ranges per input form; `CG` once; `[I@0`.
- SAM text: no read-ahead, `<N-1>1`, `01` for record 1, parser errors silent, BGZF SAM termination, one copy of the steps.
- NM: `sam_nm` not `md_and_nm`; float truncation; `.fai` position without `.dict`; one contig held.

---

### Task 1: version 0.47.0 and the W30 corpus

Model: sonnet. Review: sonnet.

**Files:**
- Modify: version files of infra section 4 (`Cargo.toml`, `Cargo.lock`, `bindings/elixir/{README.md,mix.exs,test/bammetrics_test.exs,native/bammetrics_nif/Cargo.toml,native/bammetrics_nif/Cargo.lock}`, `bindings/java/pom.xml`, `bindings/nim/bammetrics.nimble`, `bindings/r/{DESCRIPTION,src/rust/Cargo.toml,src/rust/Cargo.lock}`, `scripts/embed-java.sh`, `docs/embedding.md`, `docs/integrations.md`, `docs/parity_status.md` header version, `CHANGELOG.md` `## 0.47.0` stub, `CLAUDE.md` embed row, `tests/harness/test_gen_wrappers.py`), the version strings `validate_sam/mod.rs` `NO_ROWS`, `reader.rs` `KIND_REFUSAL`, `reader/tests.rs`; golden records (`make golden-update`), `tests/report/*.html` (`UPDATE_REPORT=1`), PDF golden sizes, wrappers (`integrations/tools.json`, `tools/gen_wrappers.py`)
- Modify: `tests/data/make_validate_sam_fixtures.py` (W30 cases, references, `input` and `args` columns, `--many` SAM file), `tests/data/validate_sam/cases.tsv`, `tests/harness/test_validate_sam_fixtures.py`, `crates/core/tests/validate_sam.rs` (reads the new columns; `every_wave_30_case` with `IGNORED_UNTIL` holding every W30 row), `tests/concordance/test_validate_sam_file.py` (`cases()` reads the new columns; nothing else)
- Create: `tests/data/validate_sam/*.bam`, `*.sam`, `ref*.fa` with `.fai` and `.dict`, `expected/<run>.<MODE>.txt` for the 135 probe runs, `expected/codes.tsv` rows

**Interfaces (produces):**
```python
# make_validate_sam_fixtures.py
Case(build, wave, rules, note, input=None, args=())   # input None: f"{name}.bam"
def add(name, build, rules, note="", wave=29, input=None, args=()) -> None
def sam_case(name, text, rules, note="", wave=30) -> None     # writes <name>.sam
def references(out: Path) -> None                            # ref, ref_long, ref_nodict, ref2 (seed 7)
def import_expected(probe_dirs: list[Path], out: Path) -> None   # File <path>, <uri>
def write_many(out: Path, n: int) -> tuple[Path, Path, Path]  # + many_unsorted.sam
```
```rust
// crates/core/tests/validate_sam.rs
struct Case { name: String, wave: u8, input: String, args: Vec<String> }
const IGNORED_UNTIL: &[(&str, u8)];   // (case, task that enables it)
fn check(case: &Case, codes: &HashMap<String, i32>) -> Option<Vec<String>>;   // <path>, <uri>, `[I@<hash>`; None: no expected file
```

- [ ] Step 1: make `.venv`. `chore: version 0.47.0` (infra section 4 file list; `grep -rln '0\.46\.0' --exclude-dir=target --exclude-dir=.git --exclude-dir=.superpowers .` leaves history only); `chore: PDF golden sizes` after `cargo build --release -p bammetrics-cli --features pdf`; `chore: wrappers regenerated` (`target/release/bammetrics tools --format json > integrations/tools.json`, `python3 tools/gen_wrappers.py`, `make wrappers-check`). Gate: `cargo test --workspace` ok; `make golden` both runs ok; the golden diff is version lines only.
- [ ] Step 2: failing tests in `tests/harness/test_validate_sam_fixtures.py`: `probe_runs_all_present` (every run of `probes/out*/codes.txt` but the path probes is a row), `inputs_exist` (every row's `input` and every file named in `args`), `expected_path_placeholder` (no expected file holds `/private/` or `/Users/`; every BAM header codec line holds `File <path>, `), `w30_rows_count` (146 `wave = 30` rows, 270 in all), `new_cases_present` (`h_long_ref_alt_order`, `r_order_duplicate_unscored`, `r_nm_mapped_star@ref`, `s_gz_header_errors`, `s_bgzf_header_errors`, `s_gz_truncated`, no expected file yet), `references_indexed` (`.fai` for all four, `.dict` for all but `ref_nodict`), `many_sam_same_records` (`many_unsorted.sam` read by pysam equals `many_unsorted.bam`). The existing tests (`committed_equal_regenerated` and others) cover the new files.
- [ ] Step 3: port the three probe scripts into the generator, rows under the probe run names (R26). Gate: `make harness-test` 0 failed; `cargo test -p bammetrics-core --test validate_sam` ok (W30 rows listed as ignored); `.venv/bin/pytest tests/concordance/test_validate_sam_file.py -q --collect-only` ok. Commit `test: ValidateSamFile W30 corpus and references`.

### Task 2: header, read-group and program-record rules

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/header.rs`, `validate_sam/header/tests.rs`
- Modify: `crates/core/src/sam_text/read.rs` (`decode_collecting`, `CodecError`), `crates/core/src/interval_ops/header.rs` (`decode_validating`), `crates/core/src/java.rs` (`absolute_path`), `validate_sam/{mod.rs,reader.rs,types.rs,rules.rs}` (noodles out, `source`, `Opened`, `ReadGroups`, file-level order, step 4), `crates/core/tests/validate_sam.rs` (enable `h_*`, `r_rg_*`, `r_dup_rg_tag`, `no_hd_no_rg`, `empty_dictionary_mapped`, `x_many_in_one_record`)

**Interfaces:**
- Consumes: W29 `Reader`, `Report`, `ValidationError`, `Steps`; `sam_text::read::HeaderLine`; `interval_ops::Header`; `java_date::decode_date`; `java::{latin1_utf8, StringHashSet}`.
- Produces:
```rust
// sam_text/read.rs
pub(crate) struct CodecError { pub kind: CodecKind, pub reason: String, pub line: String }
pub(crate) enum CodecKind { UnrecognizedType, PoorlyFormatted, MultiplyDefined, InvalidKey, MissingRequiredTag, NonConformingValue, InvalidMedianInsertSize, InvalidDate }
pub(crate) fn decode_collecting(text: &str, errors: &mut Vec<CodecError>) -> String;   // cleaned text, SILENT
// interval_ops/header.rs
impl Header { pub(crate) fn decode_validating(text: &str) -> Result<Header>; }   // duplicate @RG kept
// validate_sam/header.rs
pub struct Decoded { pub header: interval_ops::Header, pub codec: Vec<CodecError> }
pub fn decode(text: &str) -> Result<Decoded, Crash>;
pub fn validate_header(d: &Decoded, source: Option<&str>, reference: Option<&interval_ops::Header>, report: &mut Report) -> Result<Option<Stop>>;
// types.rs
pub struct ValidationError { pub kind: Type, pub message: String, pub read_name: Option<Vec<u8>>, pub record: Option<u64>, pub source: Option<String> }
// java.rs
pub fn absolute_path(input: &Path) -> String;
```

- [ ] Step 1: read `SAMSequenceRecord.getAlternativeSequenceNames` and `toString` in htsjdk 5.0.0 and record the set type in the module doc (R17). Failing tests in `header/tests.rs`, inputs and bytes from `probes/out*`: each row of spec-rules 3.1 and 3.2, `line_three_errors_field_order`, `hd_vn_empty_two_lines`, `rg_pl_empty_two_errors`, `clean_cases` (`h_trailing_tab`, `h_same_value_twice`, `h_colon_in_value`, `h_no_hd`, `h_so_bad`, `h_dt_good`, `h_rg_pl_lower`, `h_long_ref_edge`, `h_sq_ln_negative`), `dup_pg_two_rgs_order`, `h_many_order`, `h_many_max_output_two`, `open_crashes_print_nothing` (`h_dup_pg`, `h_sq_ln_text`, `h_text_binary_name_differs`), `termination_then_header` (`h_no_eof_and_header`), `header_then_record` (`h_then_record`), `latin1_line_quoted`, `absolute_path_forms` (the three `out4` files), `interval_ops_decode_unchanged` (`decode` still refuses a duplicate `@RG`), `clean_unchanged_for_view_sam` (no DT error outside collecting mode).
- [ ] Step 2: implement R12 to R17 and the read-group part of R18 (step 4, `RECORD_MISSING_READ_GROUP`, `r_rg_int` crash) and the once-per-file `MISSING_SEQUENCE_DICTIONARY`. Gate: `cargo test -p bammetrics-core validate_sam sam_text interval_ops java` ok; the Task 2 rows of `every_wave_30_case` ok, every wave-29 row still ok; `cargo test --workspace` ok; release build; `make golden` both runs unchanged; `.venv/bin/pytest tests/concordance/test_view_sam.py -q` 0 failed; fmt, clippy. Commit `feat: ValidateSamFile header and read-group rules`.

### Task 3: sort-order and tag rules

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/rules/sort.rs`, `rules/tags.rs`, `rules/secondary.rs`, `rules/nm.rs` (the tag read and `MISSING_TAG_NM`; reality comes in Task 4)
- Modify: `validate_sam/{mod.rs,reader.rs}` (`Crash::swallowable`, steps 3 and 6 to 8, `cigar_is_valid`), `validate_sam/rules/cigar.rs` (found flag), `validate_sam/rules/tests.rs`, `crates/core/tests/validate_sam.rs` (enable `r_order_*`, `r_tag_*`, `r_cg_*`, `r_dup_tag*`, `r_e2_*`, `r_u2_len`, `r_nm_*` without `@ref`, `r_all_steps`, `y_no_nm`, `y_no_nm_bad_cigar`)

**Interfaces:**
- Consumes: T2 `Decoded`; `sam_order::{CoordinateKey, QuerynameKey, DuplicateKey, Libraries, Scoring}`; `bam_raw::HtsjdkTags` order; `sequence::bases_equal`.
- Produces:
```rust
// rules/sort.rs
pub struct SortChecker { /* order, previous record's key, name, ref index, start */ }
impl SortChecker { pub fn new(order: SortOrder, header: &interval_ops::Header) -> Self;
    pub fn check(&mut self, r: &impl RecordView) -> Result<Option<(Type, String)>, Crash>; }   // None: in order
// rules/tags.rs
pub fn validate_tags(tags: &[HtsjdkTag]) -> Vec<(Type, String)>;   // too large per tag, then CG once
// rules/secondary.rs
pub fn validate_secondary_base_calls(bases: &[u8], e2: Option<TagValue>, u2: Option<TagValue>) -> Result<Vec<(Type, String)>, Crash>;
// rules/nm.rs
pub enum NmTag { Missing, Value(i64) }
pub fn read_nm(tags: &[HtsjdkTag]) -> Result<NmTag, Crash>;   // getIntegerAttribute; RuntimeException crashes are not swallowable
// reader.rs
pub struct Crash { pub message: String, pub in_loop: bool, pub swallowable: bool }
```

- [ ] Step 1: failing tests in `rules/tests.rs` from `probes/out*`: every row of spec-rules 3.4 (coordinate, unmapped first, three records, queryname, duplicate, unknown, bogus), `duplicate_unscored_crash`, `previous_is_last_read`, 3.5 rows, 3.7 rows plus `e2_no_call_clean`, `e2_short_equal`, `e2_not_string_crash`, 3.8 rows plus `max_int_clean`, `dup_tag_last_value`, `cg_b_prints_hash_zero`, `nm_missing`, `nm_float_truncated`, `nm_string_crash_not_swallowed` (`r_nm_type_z_out_of_order`: the order line, then 255), `nm_too_large_crash`, `nm_unmapped_none`, `all_steps_order` (`r_all_steps` without `R=`), `cigar_invalid_skips_nm` (`y_no_nm_bad_cigar`).
- [ ] Step 2: implement R18 (steps 3, 5 flag, 6 without reference, 7, 8), R19, R20, R21 and the tag half of R22. Gate: `cargo test -p bammetrics-core validate_sam sam_order` ok; the Task 3 rows of `every_wave_30_case` ok, wave 29 ok; `cargo test --workspace` ok; release build; fmt, clippy. Commit `feat: ValidateSamFile sort-order and tag rules`.

### Task 4: SAM text input and the reference checks

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/sam_input.rs`, `sam_input/tests.rs`, `validate_sam/reference.rs`, `reference/tests.rs`
- Modify: `crates/core/src/sam_text/parse.rs` (`parse_fields`, `TextRecord`, `LineParser::from_dictionary`), `crates/core/src/set_nm_md_and_uq_tags.rs` (`sam_nm`, `bisulfite_nm` over it), `validate_sam/{mod.rs,options.rs,reader.rs,rules.rs,rules/nm.rs}` (routing, `ValidatorRecord`, `R`, `IS_BISULFITE_SEQUENCED`, `LATER`, help text, `KIND_REFUSAL` CRAM only), `validate_sam/tests.rs` and `reader/tests.rs` (refusal sentences), `crates/core/tests/validate_sam.rs` (enable every remaining row; `IGNORED_UNTIL` empty)

**Interfaces:**
- Consumes: T2 `header::decode`; T3 steps; `cram::{sniff, Kind}`; `pass.rs` `sam_reader` shape; `gzip::GzipReader`; `indexed_fasta::{open, Opened, IndexedFasta}`; `sequence::{bases_equal, bisulfite_bases_equal}`.
- Produces:
```rust
// sam_text/parse.rs
pub(crate) struct TextRecord { /* owned name, flag, rname, pos, mapq: i32, cigar text, rnext, pnext, tlen, seq, qual, tags */ }
impl LineParser { pub(crate) fn from_dictionary(names: &[String], lengths: &[i64], read_groups: &[Vec<u8>], s: Stringency) -> Self;
    pub(crate) fn parse_fields(&mut self, line: &[u8], n: u64) -> io::Result<TextRecord>; }
// validate_sam/rules.rs
pub trait ValidatorRecord: RecordView { fn name(&self) -> Result<&[u8], Crash>; fn bases(&self) -> Result<&[u8], Crash>;
    fn tags(&self) -> Result<Vec<HtsjdkTag>, Crash>; fn mate_cigar_text(&self) -> Result<Option<Vec<u8>>, Crash>; }
// validate_sam/sam_input.rs
pub struct TextReader { /* line reader over plain, gzip or BGZF, record count, no read-ahead */ }
impl TextReader { pub fn open(path: &Path) -> Result<(TextReader, header::Decoded), Crash>; pub fn next(&mut self) -> TextEvent; pub fn count(&self) -> u64; }
pub enum TextEvent { Record(TextRecord), End, Fatal(Crash) }
// validate_sam/reference.rs
pub struct Walker { /* fasta, dictionary, held index, bases */ }
impl Walker { pub fn open(path: &Path) -> Result<Walker>; pub fn get(&mut self, index: i32) -> Result<&[u8], Crash>;   // swallowable SAMException
    pub fn dictionary(&self) -> Option<&interval_ops::Header>; }
pub fn is_same_dictionary(file: &interval_ops::Header, reference: &interval_ops::Header) -> Result<bool, Crash>;
// set_nm_md_and_uq_tags.rs
pub fn sam_nm(cigar: &[Op], read: &[u8], reference: &[u8], start: usize, negative: bool, bisulfite: bool) -> Result<i64, &'static str>;
```

- [ ] Step 1: read `ReferenceSequenceFileWalker.get` and `SamFileValidator` lines 301 to 360 in htsjdk 5.0.0; record `get(-1)` and the swallow condition in the module doc (R22, R23). Failing tests: `sam_input/tests.rs` from `probes/out*`: the four rows of spec-rules 3.10, the four rows of section 4, `s_clean`, `s_crlf`, `s_header_only`, `s_dup_tag`, `s_bad_tag`, `s_header_errors` (no `File` slot), `s_header_line_numbers`, `s_header_after_co_errors`, `s_dup_pg` (255 at open), `s_order_*`, `s_e2_u2`, `s_cg_*`, `s_tag_too_large`, `s_tag_too_small`, `s_empty_dict_mapped`, `s_rg_not_found`, `s_no_nm`, `gzip_and_bgzf_same_lines`, `bgzf_sam_missing_eof`, `cram_refused_names_w31`. `reference/tests.rs`: `nm_rows` (spec-rules 3.6 with `@ref`), `bisulfite_forward_and_reverse`, `bisulfite_keeps_c_to_a`, `nodict_by_fai_position`, `walker_back_unsorted_crash`, `walker_back_coordinate_swallowed`, `missing_contig_text`, `unindexed_refused`, `same_dictionary_md5_case_and_zeros`, `md5_not_hex_crash`, `reference_longer_mismatch` (`h_clean@ref_long`), `r_all_steps_with_ref`, `sam_nm_equals_bisulfite_nm` (the `set_nm_md_and_uq_tags` tests pass unchanged).
- [ ] Step 2: implement R22 (reality), R23, R24. Gate: `cargo test -p bammetrics-core validate_sam sam_text set_nm_md_and_uq_tags` ok; every row of `every_wave_30_case` with an expected file ok, wave 29 ok; `cargo test --workspace` ok; release build; `make golden` both runs unchanged; `.venv/bin/pytest tests/concordance/test_view_sam.py tests/concordance/test_set_nm_md_and_uq_tags.py -q` 0 failed; fmt, clippy. Commit `feat: ValidateSamFile SAM text input and NM against the reference`.

### Task 5: concordance, memgate, docs, release

Model: sonnet. Review: sonnet.

**Files:**
- Modify: `tests/concordance/test_validate_sam_file.py` (R27), `tests/data/validate_sam/expected/` (the 6 new cases), `crates/core/tests/validate_sam.rs` (the 6 cases), `benches/memgate.toml`, `tests/harness/test_memgate.py`, `docs/benchmarks.md`, `CHANGELOG.md`, `CLAUDE.md` (line 1 "Implemented" paragraph, the ValidateSamFile paragraph, the `validate_sam/` row of the core table), `KNOWN_DIFFERENCES.md` (R29), `ROADMAP.md`, `docs/04_picard_parity_plan.md`, `docs/07_full_parity_program.md` (row W30 "0.47.0 (planned 0.48.0)", line 209, D515 and D525 owner note, decision rows from D532, summary paragraph), `docs/parity_status.md` (W30 out of the open list, release state 0.47.0)

**Interfaces (produces):**
```python
SITES30: list[Site]            # (type, site, fixture)
UNREACHABLE30: dict[str, str]  # site -> reason
def picard_runs(cases, mode, tmp_path) -> dict[str, tuple[int, bytes]]   # input and args per case
def example(case, mode, *extra) -> tuple[int, bytes]
def normalized(text: bytes, case) -> bytes   # <path>, <uri>, `[I@<hex>` to `[I@<hash>`
```

- [ ] Step 1: write the module changes of R27. Build the example (`nice -n 15 env CARGO_BUILD_JOBS=6 cargo build --release -p bammetrics-core --example validate_sam`), then `nice -n 15 .venv/bin/pytest tests/concordance/test_validate_sam_file.py -q`. A failing case: stop, report case, mode, first differing line of both sides; the controller sends an Opus fixer. Copy Picard's bytes of the 6 new cases into `expected/`, add them to the Rust gate; record each outcome (R17 set order, R19 unscored, R23 `get(-1)`, R24 gzip, BGZF and cut gzip). Record case, run and line counts. Commit `test: ValidateSamFile W30 rules against Picard`.
- [ ] Step 2: memgate row of R28; three runs, limit set; name in `test_memgate.py`; `make memgate` fixture tier passes; `docs/benchmarks.md` "Wave W30 rows". Commit `chore: memgate row for SAM text in the ValidateSamFile example`.
- [ ] Step 3: docs from the task reports; every number from the tree (`ls tests/data/validate_sam | wc -l`, `cases.tsv` rows by wave, `SITES30` and `UNREACHABLE30` counts, `wc -l` of `validate_sam/`). Decision rows: D532 R12 the header decoder and noodles out; D533 R13 file-level order and open crashes; D534 R14 and R15 the `File` slot, `getAbsolutePath`, codec lines; D535 R16 `MAX_OUTPUT` in the header; D536 R17 PL, `REF_SEQ_TOO_LONG_FOR_BAI`, the alternate-name order found; D537 R18 record step order and read groups; D538 R19 sort order and the unscored outcome; D539 R20 tags and the `CG:B` hash; D540 R21 E2 and U2; D541 R22 NM and the swallow rule; D542 R23 the reference, the walker, the unindexed refusal, `isSameDictionary`; D543 R24 SAM text and the `ValidatorRecord` trait; D544 R25 unreachable sites; D545 R26 and R27 corpus and gates; D546 R28 memgate; then each departure Task 5 finds. Add "accepted by the owner on 2026-12-10" to D515 and D525 (R5). Line 209 per R30.
- [ ] Step 4: `grep -rln '0\.46\.0'` outside history returns nothing new. Full gates: fmt, clippy, `cargo test --workspace`, `make golden` (both builds), `make harness-test`, pytest `test_validate_sam_file.py`, `test_view_sam.py`, `test_set_nm_md_and_uq_tags.py`, `test_sam_order.py`. Commit `docs: W30 ValidateSamFile 2, 0.47.0`. The PR body states the fixture count, the Picard runs per mode, the sites covered and unreachable, the memgate peak, the parked Minor findings and the two owner questions.
