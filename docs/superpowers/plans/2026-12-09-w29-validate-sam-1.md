# W29 ValidateSamFile 1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** bammetrics 0.46.0 ships the first third of ValidateSamFile as a library, `crates/core/src/validate_sam/`, driven by the core example `crates/core/examples/validate_sam.rs` (R2: no registry tool until W31, the count stays 113). Exit criterion of docs/07 row W29, oracle tier A: for every broken BAM of the W29 corpus, one Picard 3.5.0 run per file and mode, the example prints the same standard output bytes as Picard's `OUTPUT` file in `MODE=VERBOSE` and `MODE=SUMMARY`, and exits with Picard's `doWork` status (255 for Picard's -1). Every message site of the record, flag, CIGAR, mate and quality rules has a fixture, or a line in `UNREACHABLE` with its reason.

**Architecture:** Four pieces in `crates/core/src/validate_sam/`. `reader.rs` is the lenient BAM reader: its own BGZF block reader (CRC checked from block 1 on, ISIZE, inflate errors, cut blocks), the BAM header through the steps of `bai/header.rs`, then one record ahead as htsjdk's `BAMFileIterator` reads, each record handed on as a `LenientRecord` (body bytes, the 32 fixed bytes decoded, variable fields decoded on demand with htsjdk's failure text), and a terminal `Event` (`End`, `Truncated`, `FormatError`, `Fatal`). `types.rs` and `report.rs` are the rule framework: the 68 `SAMValidationError.Type` values in Java order with severity, the VERBOSE line, the SUMMARY histogram, `MAX_OUTPUT`, `IGNORE`, `IGNORE_WARNINGS`, the exit status. `rules/` holds `SAMRecord.isValid` whole, `Cigar.isValid`, `SAMUtils.validateCigar` and `validateMateCigar`, `QUALITY_NOT_STORED` and the quality detector's phred check, over a `RecordView` trait that the BAM record and, in W30, a SAM text record implement. `mates.rs` holds `PairEndInfo`, the in-memory map and htsjdk's `CoordinateSortedPairInfoMap` with per-reference spill files in a `spill::TempDir`, and the end-of-walk sweep in Java `HashMap` order through a new `java::StringHashMapOrder`. `mod.rs` holds `Options`, the module-local `TOOL` (outside `registry::TOOLS`), `validate` and `run_cli`. `testing.rs` is the Rust raw-bytes BAM writer for unit tests. The Python raw writer `tests/concordance/raw_bam.py` and the generator `tests/data/make_validate_sam_fixtures.py` write the committed corpus `tests/data/validate_sam/`. Tasks run one after the other in one worktree (R6).

**Tech Stack:** Rust 1.99, edition 2024; Picard 3.5.0 (htsjdk 5.0.0) through the queue as oracle; Python struct and zlib for the broken BAMs; pytest concordance; Python 3.12 venv in the worktree (R7).

**Spec:** docs/07_full_parity_program.md rows W29 to W31, plus `.superpowers/sdd/w29-validate-sam-1/`: `rulings.md` (R1 to R11), `spec-rules.md` (the 68 types, every raise site with condition and message, the per-record order, the minimal broken record of each W29 rule with Picard's whole output, rule interactions, where Picard stops), `spec-driver.md` (options, exit codes, output layout, order of checks, the reading path and its failures, mate memory and order, the core example shape), `infra.md` (the lenient reader's layers, the raw writer pieces, the corpus layout, the example pattern, the version bump steps, the memgate row, the venv). Probe inputs and outputs: `.superpowers/sdd/w29-validate-sam-1/probes/` (`make_cases.py`, `make_cases2.py`, `make_cases3.py` write the 126 cases; `run_batch.py` and `run_direct.py` run them; `out/<case>.<MODE>.txt` hold Picard's bytes and `out/codes.txt` the 252 `doWork` returns).

## Global Constraints

- Version 0.46.0. docs/07 row W29 and docs/parity_status.md row W29 read "0.46.0 (planned 0.47.0)" (R1). Decision rows from D513.
- No registry tool (R1, R2). `registry::TOOLS` stays 113; no verb, no golden case, no Python function, no wrapper, no README row, no `docs/cli.md` entry, no `registration.rs` change. `validate_sam::TOOL` exists outside `TOOLS` so W31 registers it unchanged.
- Messages byte equal to Picard 3.5.0 (R4). Every `HashMap`, `HashSet` and `TreeMap` order that reaches output through `java.rs`, a tree bin refused (R5, D445).
- One worktree `/Users/nuin/Projects/bammetrics-w29`, its own `target` (R6). Every cargo command under `nice -n 15` with `CARGO_BUILD_JOBS=6` in the foreground, after the 1-minute load is at or below 40 (R11). One compiling agent at a time.
- Python from `/Users/nuin/Projects/bammetrics-w29/.venv` (python3.12, `pip install maturin pytest pysam mypy`) (R7). Nothing written under `/Users/nuin/Projects/bammetrics` or through `tests/corpus/out`.
- Picard calls through the queue (`run_picard.picard_env()` or `run_picard.picard_batch`). Picard scratch output under `target/` or the session scratchpad.
- Picard's INFO, WARN and ERROR log lines are not printed or compared (R9, D374). ValidateSamFile's report lines and its exit status are the output.
- A failed run leaves no file (R8). Every output through `AtomicFile`.
- No new dependency. `RawRecord`, `checked_tags_start`, `pass.rs` and `BlockEnds` keep their refusals: every other tool reads as before.
- Commit messages carry no AI reference. No commit to `main`; everything on `w29/validate-sam-1`.

## Rulings

R1 to R11 are the controller's (`rulings.md`). R12 on decide the open questions of the research notes. Each gives what, why, cost if wrong.

Owner questions (in the PR, not blocking): (1) R25 refuses a run whose pending-mate map would turn a `HashMap` bin into a tree (R5): on a large unsorted BAM with many unmatched mates the example, and from W31 the tool, exits 1 where Picard prints the `MATE_NOT_FOUND` lines in tree order. (2) R13 leaves no `OUTPUT` file on a run Picard ends with an exception (exit 255), where Picard leaves the lines it wrote so far.

- R12 Picard's exceptions are mirrored. Where Picard 3.5.0 ends `doWork` with an exception (spec-driver section 5, spec-rules section 5), the example writes the standard output bytes Picard writes (the lines already printed, then `SAMFormatException on record <count>1` where Picard prints it) and exits 255. Standard error carries `validate_sam: <htsjdk's message>`, not compared (R9). A usage error exits 1 with Picard's sentence. Why: W31 registers the tool with `Verb::with_picard_status`, as `CompareSAMs` and `CheckTerminatorBlock` mirror Picard's codes; spec-driver open question 4 of infra. Cost if wrong: an exit code on about 20 crash fixtures.
- R13 `OUTPUT` on exit 255. The report goes through an `AtomicFile`: exits 0 to 3 commit it (bytes equal to the standard output form); exit 255 drops it, so no file remains, and any earlier file at that path stays whole. Why: R8. Cost if wrong: the owner question; one decision row.
- R14 `TRUNCATED_FILE` and `BAM_FILE_MISSING_TERMINATOR_BLOCK` land in W29. The termination check runs first through `bgzf_copy::termination` on a regular file, the URI through `create_sequence_dictionary::file_uri` in the read-name slot; the reader's cut block raises `ERROR::TRUNCATED_FILE:File is truncated`, then the pair sweep runs and the quality detector is skipped. `MAX_OUTPUT` at or below the termination lines (at most 1) prints that line and exits 255 with no `Maximum output` line (probe `noeof_mo1`). Why: the lenient reader meets both first; the fixtures need the EOF block anyway. Cost if wrong: none; the types move a wave earlier.
- R15 SAM text waits for W30. The W29 example reads BAM only. SAM text and CRAM input exit 1 with `validate_sam reads a BAM in 0.46.0: SAM text arrives in W30, CRAM in W31`. The five SAM-text-only sites of four types (`INVALID_REFERENCE_INDEX` both forms, `INVALID_MAPPING_QUALITY` at 256 and up, `MISMATCH_READ_LENGTH_AND_QUALS_LENGTH`, `MISMATCH_SEQ_QUAL_LENGTH`) are ported in `rules/record.rs` over `RecordView` with unit tests from `probes/out/sam_*`; their fixtures `sam_*.sam` and their concordance land in W30 with the SAM text reading path. `UNREACHABLE` lists them as `sam text only: W30`. Why: a BAM cannot hold them (MAPQ is one byte, `l_seq` quality bytes, a reference id outside the dictionary throws in `BAMRecord`); htsjdk's SAM text header codec, which W30 ports, reads the same files. Cost if wrong: four sites a wave later.
- R16 Options of the example. Through `validate_sam::TOOL`'s option table and `Invocation` (R17): `INPUT`/`I` (required), `OUTPUT`/`O`, `MODE`/`M` (`VERBOSE`, `SUMMARY`; another value `'TERSE' is not a valid value for Mode.`), `MAX_OUTPUT`/`MO` (100), `IGNORE` (repeated `Type`; a bad name `'NOPE' is not a valid value for Type.`), `IGNORE_WARNINGS` (false), `SKIP_MATE_VALIDATION`/`SMV` (false; `validateMateCigar` still runs), `TMP_DIR` (the coordinate mate spill), `MAX_OPEN_TEMP_FILES` (8000, accepted, changes no output), `VALIDATION_STRINGENCY` (accepted, the reader is SILENT whatever it says). `REFERENCE_SEQUENCE`/`R` and `IS_BISULFITE_SEQUENCED` exit 1 with `<KEY> takes effect in W30 (NM checks)`; `VALIDATE_INDEX` and `INDEX_VALIDATION_STRINGENCY` exit 1 with `<KEY> takes effect in W31 (index checks)`. The example never opens an index. `IGNORE` accepts every one of the 68 names, so `IGNORE=MISSING_TAG_NM` is a no-op until W30. Why: `MAX_OUTPUT` 100 is the default and shapes VERBOSE output, `IGNORE` and `IGNORE_WARNINGS` are three lines in `add`; refusing the W30 and W31 keys stops a run that looks checked. Cost if wrong: a usage error turns into a no-op later.
- R17 A `Tool` outside `TOOLS`. `validate_sam::TOOL: Tool` (name `ValidateSamFile`, options of R16, `run` returning `NO_ROWS`, `collector: None`) is parsed by `Invocation` as the registry parses a tool; `validate_sam::run_cli(args: &[String], out: &mut dyn Write) -> i32` is the Picard face W31 calls from `crates/cli/src/lib.rs`. The example is `std::process::exit(run_cli(&args, &mut stdout))`, about 15 lines, like `interval_ops.rs`. Why: infra section 3; W31 adds one `TOOLS` row and a verb. Cost if wrong: a parser rewritten in W31.
- R18 The reader owns its BGZF. `reader.rs` reads blocks by hand (`BlockEnds`' header rules), inflates with the inflater `gzip.rs` uses, checks ISIZE, and checks CRC-32 on every block but block 0 (Picard accepts a bad CRC there: probes `badcrc`, `badcrc_hdr`). Failures map to spec-driver section 5: a cut last block is `Truncated` (`FileTruncatedException`, caught by Picard); a bad CRC, ISIZE mismatch or bad deflate data in a later block is `Fatal` at the record it hits, with `SAMFormatException on record <count>1` where the probe shows it (`x_bad_crc`); a header cut is `Fatal` with no output. `block_size` below 32 is `FormatError` (`Invalid record length: N`); a `block_size` past the data is `Fatal` (`Premature EOF. Expected N but only received M; BinaryCodec in readmode; file: PATH`), read through `bam_raw::read_append` so no buffer is sized from it. The header text and binary list are read as `bai/header.rs` reads them; a header noodles refuses exits 1 with `validate_sam reads this header from W30 on: <noodles error>`. Why: noodles-bgzf checks CRC on block 0 and raises other errors than htsjdk; `pass.rs` refuses records the rules must see. Cost if wrong: crash-path bytes on about 8 fixtures.
- R19 Read-ahead and the record-1 rule. The reader decodes record N+1 before record N is validated (`BAMFileIterator`). A decode-time event on N+1 (`block_size`, a reference or mate reference id outside the dictionary, `Reference name for '5' not found in sequence dictionary.`, premature EOF) ends the run before N's rules; on record 1 it ends with no `SAMFormatException on record` line (the iterator is built outside the validator's try). Why: probes `ref_id_out_of_range_second`, `x_block_size_after_one`, `x_block_size_after_three`, `flagbad_then_short`. Cost if wrong: lines of the record before a crash.
- R20 Lazy decode is ported as touch points. Every per-record step of spec-rules section 2 that decodes a field in htsjdk decodes it in the same step here, even where its rule waits for W30: `validateReadGroup` (W30) still decodes every tag at step 4 (`getAttribute("RG")`), so an unknown tag type fails there with `SAMFormatException on record <count>1` (probe `good_good_tagq`: `21`). `SAMRecord.isValid` collects its errors in a list that the validator adds after `isValid` returns; a throw inside `isValid` (`Unrecognized CigarOperator: 9` from `getCigar()` with `l_seq` above 0, a name or field past `block_size`) therefore loses that record's earlier `isValid` errors, while a throw in a later step keeps them. T4 reads `SAMRecord.isValid` and `SamFileValidator` lines 301 to 380 to confirm and pins it with the fixture `crash_flag_then_bad_op` (flag 0x2, one op of code 9, 10 bases). Why: the crash lands where Picard's lands, whatever wave the rule is in. Cost if wrong: one record's lines before a crash.
- R21 `SAMRecord.isValid` is ported whole in W29, its `MISSING_SEQUENCE_DICTIONARY` (2128) and `READ_GROUP_NOT_FOUND` (2157) sites included. Fixtures whose Picard output also needs a W30 validator site (`empty_dictionary_mapped`, an `RG` the header lacks, `no_hd_no_rg`, `y_no_nm`, `y_no_nm_bad_cigar`) carry `wave = 30` in the generator's table and are skipped by W29 concordance with that reason. Why: `isValid` is one function with one error list; splitting it moves its order. Cost if wrong: none; two sites are compared a wave later.
- R22 Quality. `QUALITY_NOT_STORED` counts records (`qualityNotStoredErrorCount++ < 100`), so only records 1 to 100 warn. The quality detector runs as `SamFileValidator` runs it: a quality byte of 94 to 255 (or 0xFF after a first byte that is not 0xFF) exits 255 with `Cannot encode phred score: <n>` and nothing written for that record; T4 reads the source for where `qualityDetector.add` sits and pins it with `crash_quality_94_second` (record 1 flag 0x2, record 2 phred 94). `INVALID_QUALITY_FORMAT` goes in `UNREACHABLE` (`expectedQuality` is Standard, phred 0 to 93 maps into 33 to 126). Why: spec-rules section 3.5. Cost if wrong: one crash fixture's bytes.
- R23 `l_read_name` 0. The record decode ports `BAMRecordCodec` and `BAMRecord.getReadName` arithmetic as written. The generator writes two fixed-byte fixtures, `name_length_zero_tag_after` and `name_length_zero_cigar_after`, and both go through the Picard run. A difference goes in KNOWN_DIFFERENCES with the bytes. Why: the outcome depends on the bytes behind the length; fixed bytes make it a pinned case. Cost if wrong: one KNOWN_DIFFERENCES row.
- R24 Mate maps (spec-driver section 6). `mates.rs` ports both maps. Any header order but `SO:coordinate`: one in-memory map by name, a put replacing. `SO:coordinate`: htsjdk's `CoordinateSortedPairInfoMap`: RAM holds the current reference's entries; a put for another reference appends to that reference's file in a `spill::TempDir` (purpose `validate-sam`, under `TMP_DIR`); a change of reference spills the RAM map in its `HashMap` order and reloads the new reference's file in file order. The two htsjdk exceptions (`Putting value into PairInfoMap that already existed. ...`, `Value was put into PairInfoMap more than once. ...`) exit 255; the generator writes `crash_cspi_put_twice` and the Picard run confirms the text. At the end the leftovers move into a fresh map in CSPI order (reference indices in Java `HashSet<Integer>` order of the on-disk set, then the RAM index added; each index's map after a reload), a pair that meets there is validated then. `PairEndInfo` packs the 10 fields, the `MC` bytes and the record number, the name in one arena: about 48 bytes plus the name. `mark_duplicates/mates.rs` is the shape, not the code: it drops passed references, which the validator's sweep needs. Why: the order of `MATE_NOT_FOUND` and coordinate `MISMATCH_*` lines depends on it (probes `mnf_refs`, `mismatch_mate_ref_index_coord`); docs/07 asks for bounded memory. Cost if wrong: line order under `SO:coordinate`.
- R25 `java::StringHashMapOrder`. A new type in `java.rs`: `put(key_hash, seq)`, `remove`, `order()`; it keeps the peak table size (`resize` on the load threshold, and on a bin reaching 8 entries in a table under 64 slots, as `hash_map_order_checked`), never shrinks, iterates survivors by bucket at the final capacity then insertion number, and returns `Err(TreeBin)` when a bin would become a tree (R5). O(1) per operation (a `HashMap` from name to slot, per-bucket counts rebuilt on resize). Keys are BAM names decoded one char per byte (`java_hash_set::bytes_hash_code`). The validator exits 1 on `TreeBin` with `validate_sam: the pending mates fill a HashMap bin past 8 names; Picard 3.5.0 iterates it as a tree, whose order bammetrics does not model`. A JVM table test (`tests/data/JavaHashMapOrder.java`, run once under `picard_lock.held`) holds 6 put and remove sequences, the `mate_not_found_order` and `mnf_refs` names among them. Why: `StringHashSet::contains` is a linear scan (quadratic at 200,000 names); `hash_map_order_checked` takes no removals. Cost if wrong: the owner question.
- R26 Shared rule code. `rules/record.rs` and `rules/cigar.rs` hold one copy of `SAMRecord.isValid` and `Cigar.isValid` over `RecordView`. `sam_text/parse.rs` `validate` and `validate_cigar` call them and keep their own reporting by stringency. Gate: `make golden` unchanged and `tests/concordance/test_view_sam.py` 0 failed. Why: infra section 1; two copies of one htsjdk function drift. Cost if wrong: a revert of the parser edit, the rules untouched.
- R27 The type table. `Type` holds the 68 `SAMValidationError.Type` values in Java ordinal order, each with its severity and its histogram string `SEVERITY:TYPE`; `tests/data/validate_sam/types.tsv` (copied from htsjdk 5.0.0's `SAMValidationError.java` by T3) is checked against it. SUMMARY rows sort by histogram string as `TreeMap<String>` (ASCII, byte order); counts print as integers. The histogram block is written by `report.rs`, not by `metrics_file` (no `String` key class until W31). Why: spec-rules section 1.2; spec-driver section 3. Cost if wrong: none.
- R28 Raw writers. Python: `tests/concordance/raw_bam.py` (`record(**fields)` with every fixed field, `l_read_name`, `n_cigar_op` and `l_seq` free of the bytes behind them, raw CIGAR words, raw tag bytes, a `block_size` delta; `header`; `bgzf(data, cut=, crc=, isize=, deflate_ok=)`; `bam(header, records, eof=True, blocks=...)`; from `probes/make_cases.py` and `index_bams.block`, `EOF`, `reg2bin`, which stays unedited). Rust: `validate_sam::testing` (`pub mod`, `RawRecord`-free `Fields` with the same freedoms, `RawBam::new(header_text, refs).record(..).breaker(..).bytes()` over `bgzf_copy::write_blocks` and `EOF_BLOCK`, plus a stored-block cutter for CRC, ISIZE and cut cases). A T1 test writes three cases through both and compares the inflated bytes. Why: R3; the reader's unit tests need broken files without Python. Cost if wrong: none.
- R29 The corpus. `tests/data/make_validate_sam_fixtures.py OUT` writes `tests/data/validate_sam/<case>.bam` for each BAM case of `probes/out` under the probe's name (121), plus `crash_flag_then_bad_op`, `crash_quality_94_second`, `crash_cspi_put_twice`, `crash_tag_type` (the `good_good_tagq` shape), `flag_bad_then_short` (`flagbad_then_short`), `mate_not_found_unmatched3` (`unmatched3`), `name_length_zero_tag_after`, `name_length_zero_cigar_after`, and `--many N OUT` for memgate (two files, R33). Each case carries `wave` (29 or 30) and `rules` (the types it targets). `tests/data/validate_sam/expected/<case>.<MODE>.txt` and `expected/codes.tsv` are copied from `probes/out` for the cases the probes ran, with the termination URI written as `<uri>`; the new cases get theirs from the T6 Picard run. A harness test regenerates into a scratch directory and compares every committed file; that proves the generator stable, and T6's Picard run proves it reproduces the probed records. Why: infra section 2; a JVM-free gate for T2 to T5. Cost if wrong: fixture regeneration.
- R30 The coverage table. `tests/concordance/test_validate_sam_file.py` holds `SITES`: one row per message site (61 sites of 38 types, common.md), each with its fixture or a reason in `UNREACHABLE` (`MISSING_HEADER`, `MATE_FIELD_MISMATCH`, `INVALID_INDEXING_BIN`, `EMPTY_READ`, `INVALID_QUALITY_FORMAT`, `MATE_CIGAR_STRING_INVALID_PRESENCE` site 994, the five SAM-text-only sites of R15). `test_rules_are_covered` fails while a W29 site has neither. Why: R4. Cost if wrong: none.
- R31 Tier A run (R4). One `picard_batch` JVM per mode over every `wave = 29` fixture, `O=` a file per case, the `doWork` return per case; -1 compares to the example's 255. The example runs without `O=` and its standard output is compared byte for byte with Picard's file, the URI of both termination types equal because both tools get the same absolute path. One direct `picard_env()` run on `ref_id_out_of_range` proves the process exit 255. Gates: `test_fixture` (every case, both modes), `test_only_w29_types` (Picard prints no W30 or W31 type on a `wave = 29` case), `test_rules_are_covered`, `test_output_file` (three cases with `O=` equal to standard output; one 255 case leaves no file), `test_options` (`MAX_OUTPUT` 0, 1, 2, 150 on `max_output_reached` and the mixed case, `IGNORE`, `IGNORE_WARNINGS`, `SKIP_MATE_VALIDATION`, bad `MODE`, bad `IGNORE`, the refused keys of R16; Picard's usage text goes to standard error, so these compare exit 1 and an empty standard output), `test_direct_exit_255`. Why: docs/07 row W29. Cost if wrong: none; the gates are the exit criterion.
- R32 JVM-free gate. `crates/core/tests/validate_sam.rs` reads `cases.tsv` and runs `validate_sam::run_cli` on every `wave = 29` fixture with an `expected/` file, comparing bytes and status, the URI normalized; a `wave = 30` case with an `expected/` file is listed as skipped with that reason. Why: T2 to T5 prove their rules without the queue. Cost if wrong: none.
- R33 Memgate (R10). Two fixture rows: `validate-sam example many unsorted fixture` (`--many 200000`, `SO:unsorted`, flag, CIGAR and mate errors, 100,000 names never matched) and `validate-sam example many coordinate fixture` (`SO:coordinate`, mates across three references, so the spill path runs), both `MODE=SUMMARY`, limits at 8 times the largest of three measured peaks and at least 64 MiB, names in `tests/harness/test_memgate.py`. T1's harness test checks the `--many` names make no tree bin (R25), and the generator's name scheme changes until they do not. No scale row. Why: the unsorted row measures Picard's in-memory shape, the coordinate row the spill. Cost if wrong: one limit.
- R34 Line budget. docs/07 line 209 budgets 3,000 lines for "sam-validator, lenient-bam-reader, raw-bytes BAM writer" over W29 to W31. T6 measures `wc -l crates/core/src/validate_sam/**/*.rs` and writes the W29 share into that row. Cost if wrong: none.

## Review Focus

- Reader: CRC skipped on block 0 only; read-ahead of one record; no `SAMFormatException on record` line for record 1; `<count>1` string concatenation; `block_size` through `read_append`; `RawRecord` and `pass.rs` untouched.
- Touch points: the tag decode at `validateReadGroup` though its rule is W30; `isValid` errors lost on a throw inside `isValid`, kept on a throw after it.
- Rule order inside one record (spec-rules section 2) and inside `isValid` (section 3.1); `Mate ` prefixes; trailing spaces of `MISMATCH_CIGAR_SEQ_LENGTH`, `MISMATCH_SEQ_QUAL_LENGTH` and `QUALITY_NOT_STORED`; `INVALID_UNALIGNED_MATE_START` printing the record's own start.
- `ADJACENT_INDEL_IN_CIGAR` counting every pair; soft clip index rules; `CIGAR_MAPS_OFF_REFERENCE` once; unmapped records skipping `validateCigar`.
- Pairs: end1 then end2 checks then same end, the first-stored record number, `second` when the first end lacks 0x40, `MC:Z:*` as an empty CIGAR, an unparsable `MC` exiting 255.
- Mate order: `StringHashMapOrder` peak capacity and removals; CSPI spill, reload in file order, the `HashSet<Integer>` order with `-1` after `0`; the tree-bin refusal.
- Output: `MAX_OUTPUT` counting warnings, `Maximum output of [N] errors reached.`, no sweep after it; SUMMARY ignoring `MAX_OUTPUT`; `No errors found`; exit 0, 1, 2, 3, 255; no file on 255.
- The SAM text parser after R26 prints the same bytes (golden and `test_view_sam.py`).

---

### Task 1: version 0.46.0, the raw writers, the corpus

Model: sonnet. Review: sonnet.

**Files:**
- Create: `tests/concordance/raw_bam.py`, `tests/data/make_validate_sam_fixtures.py`, `tests/data/validate_sam/*.bam`, `tests/data/validate_sam/cases.tsv` (case, wave, rules, mode notes), `tests/data/validate_sam/expected/` (R29), `tests/harness/test_validate_sam_fixtures.py`, `crates/core/src/validate_sam/mod.rs` (module doc and `pub mod testing;` only), `crates/core/src/validate_sam/testing.rs`
- Modify: `crates/core/src/lib.rs` (`pub mod validate_sam;`); version files of infra section 4 step 1 (`Cargo.toml`, `Cargo.lock`, `bindings/elixir/*`, `bindings/java/pom.xml`, `bindings/nim/bammetrics.nimble`, `bindings/r/*`, `scripts/embed-java.sh`, `docs/{embedding,integrations,parity_status}.md`, docs/07 row W29, `CHANGELOG.md` 0.46.0 heading, `CLAUDE.md` version mentions, `tests/harness/test_gen_wrappers.py` pin), golden records through `make golden-update`, `tests/report/*.html` through `UPDATE_REPORT=1`, PDF golden sizes, wrappers

**Interfaces (produces):**
```python
# raw_bam.py
def record(name=b"r1", ref=0, pos=100, mapq=60, flag=0, cigar="10M", seq=None, qual=None, mref=-1, mpos=0, tlen=0,
           tags=b"", rg=True, nm=True, raw_ops=None, bin_=None, l_read_name=None, n_cigar_op=None, l_seq=None,
           block_size_delta=0) -> bytes
def header(text: str, refs: list[tuple[str, int]]) -> bytes
def bgzf(data: bytes, *, cut=0, bad_crc=False, bad_isize=False, bad_deflate=False) -> bytes
def bam(header_bytes: bytes, records: list[bytes], *, eof=True, block_size=0xFF00, breakers=()) -> bytes
# make_validate_sam_fixtures.py
CASES: dict[str, Case]   # Case(build, wave, rules)
def write_all(out: Path) -> None
def write_many(out: Path, n: int) -> tuple[Path, Path]   # many_unsorted.bam, many_coordinate.bam
```
```rust
// validate_sam/testing.rs
pub struct Fields { pub name: Vec<u8>, pub ref_id: i32, pub pos: i32, pub mapq: u8, pub bin: u16, pub flag: u16,
    pub cigar: Vec<u32>, pub seq: Vec<u8>, pub qual: Vec<u8>, pub mate_ref_id: i32, pub mate_pos: i32, pub tlen: i32,
    pub tags: Vec<u8>, pub l_read_name: Option<u8>, pub n_cigar_op: Option<u16>, pub l_seq: Option<i32>, pub block_size_delta: i32 }
impl Fields { pub fn mapped(name: &str) -> Self; pub fn unmapped(name: &str) -> Self; pub fn bytes(&self) -> Vec<u8>; }
pub enum Breaker { CutLastBlock(usize), BadCrc(usize), BadIsize(usize), BadDeflate(usize), NoEof }
pub struct RawBam { /* header text, refs, records, breakers */ }
impl RawBam { pub fn new(text: &str, refs: &[(&str, u32)]) -> Self; pub fn record(self, f: Fields) -> Self;
    pub fn raw(self, body: Vec<u8>) -> Self; pub fn breaker(self, b: Breaker) -> Self; pub fn bytes(&self) -> Vec<u8>;
    pub fn write(&self, path: &Path) -> io::Result<()>; }
```

- [ ] Step 1: make `.venv` (R7). `chore: version 0.46.0` (infra section 4 step 1); `chore: PDF golden sizes` after `cargo build --release -p bammetrics-cli --features pdf`; `chore: wrappers regenerated` (`python3 tools/gen_wrappers.py`, `make wrappers-check`). Gate: `cargo test --workspace` ok, `make golden` both runs ok.
- [ ] Step 2: failing tests in `tests/harness/test_validate_sam_fixtures.py`: `same_bytes_twice`, `committed_equal_regenerated` (every file of `tests/data/validate_sam/` against a scratch regeneration), `probe_cases_all_present` (every BAM case name of `probes/out` in `CASES`), `each_case_has_wave_and_rules`, `expected_copied` (one `expected/` pair per probed case, the URI as `<uri>`), `many_no_tree_bin` (the `--many 200000` names through a Python model of `HashMap` bins: no bin reaches 8 in a table of 64 slots or more at any point of the walk), `many_coordinate_crosses_references` (at least 3 references, at least 10,000 entries filed under another reference). Rust `validate_sam/testing.rs` tests: `python_and_rust_agree` (three cases: `clean_pair`, `cigar_bad_op_code_empty_seq`, `x_bad_crc`; inflated bytes equal, through `subprocess` only when `.venv` exists, else the committed fixture).
- [ ] Step 3: implement `raw_bam.py` from `probes/make_cases.py`, the generator from `make_cases.py`, `make_cases2.py`, `make_cases3.py` plus the eight new cases of R29, and `testing.rs`. Gate: `make harness-test` 0 failed; `cargo test -p bammetrics-core validate_sam` ok; fmt, clippy. Commit `test: raw-bytes BAM writers and the ValidateSamFile corpus`.

### Task 2: the lenient reader

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/reader.rs`, `crates/core/src/validate_sam/reader/bgzf.rs`, `crates/core/src/validate_sam/reader/tests.rs`
- Modify: `crates/core/src/validate_sam/mod.rs` (`pub mod reader;`)

**Interfaces:**
- Consumes: `bam_raw::read_append`, `pass/block_ends.rs` header rules, the inflater of `gzip.rs`, `bai/header.rs` header steps, `bgzf_copy::termination`, `create_sequence_dictionary::file_uri`, T1 `testing::RawBam`.
- Produces:
```rust
pub struct Dictionary { pub names: Vec<String>, pub lengths: Vec<u32> }
pub struct Opened { pub header: sam::Header, pub dictionary: Dictionary, pub sort_order: Option<String> }
pub enum Termination { Healthy, MissingTerminator { uri: String }, Defective { uri: String } }
pub fn termination(path: &Path) -> Result<Termination>;
pub struct LenientRecord { body: Vec<u8> }   // fixed fields decoded on access
impl LenientRecord {
    pub fn ref_id(&self) -> i32; pub fn pos(&self) -> i32; pub fn l_read_name(&self) -> u8; pub fn mapq(&self) -> u8;
    pub fn bin(&self) -> u16; pub fn n_cigar_op(&self) -> u16; pub fn flag(&self) -> u16; pub fn l_seq(&self) -> i32;
    pub fn mate_ref_id(&self) -> i32; pub fn mate_pos(&self) -> i32; pub fn tlen(&self) -> i32;
    pub fn name(&self) -> Result<&[u8], Crash>; pub fn cigar(&self) -> Result<Vec<CigarElement>, Crash>;
    pub fn bases_len(&self) -> usize; pub fn qualities(&self) -> Result<Option<&[u8]>, Crash>;   // None: `*`
    pub fn tags(&self) -> Result<Vec<Tag<'_>>, Crash>; }
pub struct CigarElement { pub len: u32, pub op: CigarOp }   // op decode fails with `Unrecognized CigarOperator: N`
pub struct Crash { pub message: String, pub in_loop: bool }  // in_loop: Picard prints `SAMFormatException on record <count>1`
pub enum Event { Record(LenientRecord), End, Truncated, FormatError(Crash), Fatal(Crash) }
pub struct Reader { /* own BGZF, one record ahead */ }
impl Reader { pub fn open(path: &Path) -> Result<(Reader, Opened), Crash>; pub fn next(&mut self) -> Event; pub fn count(&self) -> u64; }
```

- [ ] Step 1: failing tests in `reader/tests.rs`, inputs from `testing::RawBam`: `clean_records_in_order`, `crc_bad_block_zero_accepted`, `crc_bad_later_block_fatal`, `isize_mismatch_fatal`, `bad_deflate_fatal`, `cut_last_block_truncated`, `cut_block_then_eof_truncated`, `header_cut_fatal`, `block_size_small_format_error` (`Invalid record length: 20`), `block_size_negative_format_error`, `block_size_past_data_premature_eof` (message text and no allocation above 1 MiB for `0x7FFFFF00`), `ref_id_outside_dictionary` (`Reference name for '5' not found in sequence dictionary.`, mate too), `read_ahead_loses_previous` (record 2 broken: record 1 not handed on), `record_one_crash_not_in_loop`, `cigar_op_nine_lazy`, `unknown_tag_type_lazy` (`SAMFormatException` text), `name_past_body_lazy` (the `arraycopy` text), `qualities_star_first_ff`, `qualities_star_lseq_zero`, `name_length_zero_matches_probe` (R23 arithmetic), `no_eof_terminator`, `defective_terminator`, `uri_percent_encoded` (a space and a non-ASCII byte), `sam_and_cram_refused` (R15 sentence), `header_refused_names_w30`.
- [ ] Step 2: implement R18, R19, R23 and spec-driver section 5. No change to `bam_raw.rs`, `pass.rs` or `block_ends.rs`. Gate: `cargo test -p bammetrics-core validate_sam` ok; fmt, clippy; `cargo test --workspace` ok. Commit `feat: lenient BAM reader for ValidateSamFile`.

### Task 3: the rule framework, the example, the output forms

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/types.rs`, `report.rs`, `options.rs`, `crates/core/src/validate_sam/tests.rs`, `crates/core/examples/validate_sam.rs`, `crates/core/tests/validate_sam.rs`, `tests/data/validate_sam/types.tsv`
- Modify: `crates/core/src/validate_sam/mod.rs` (`TOOL`, `validate`, `run_cli`)

**Interfaces:**
- Consumes: T2 `reader::{Reader, Event, Termination, termination}`, `registry::{Tool, Opt, Invocation}`, `cleanup::AtomicFile`.
- Produces:
```rust
// types.rs
pub enum Severity { Error, Warning }
pub enum Type { /* 68, Java ordinal order */ }
impl Type { pub const ALL: [Type; 68]; pub fn name(self) -> &'static str; pub fn severity(self) -> Severity;
    pub fn histogram_string(self) -> String; pub fn parse(text: &str) -> Option<Type>; }
pub struct ValidationError { pub kind: Type, pub message: String, pub read_name: Option<Vec<u8>>, pub record: Option<u64> }
impl ValidationError { pub fn write_line(&self, out: &mut dyn Write) -> io::Result<()>; }   // SAMValidationError.toString
// report.rs
pub enum Mode { Verbose { max_output: i32 }, Summary }
pub enum Stop { MaxOutput }
pub struct Report<'w> { /* counts by histogram string, ignore set, ignore_warnings, mode, out */ }
impl Report<'_> { pub fn add(&mut self, e: ValidationError) -> Result<Option<Stop>>; pub fn finish(self, stopped: Option<Stop>) -> Result<i32>;
    pub fn write_crash_line(&mut self, count: u64) -> Result<()>; }   // "SAMFormatException on record " + count + 1
// options.rs
pub struct Options { pub input: PathBuf, pub output: Option<PathBuf>, pub mode: Mode, pub ignore: Vec<Type>, pub ignore_warnings: bool,
    pub skip_mate_validation: bool, pub tmp_dirs: Vec<PathBuf> }
impl Options { pub fn from_invocation(inv: &Invocation) -> Result<Self>; }   // R16
// mod.rs
pub const TOOL: Tool;
pub struct Outcome { pub status: i32, pub crash: Option<String> }
pub fn validate(opts: &Options, out: &mut dyn Write) -> Result<Outcome>;
pub fn run_cli(args: &[String], stdout: &mut dyn Write, stderr: &mut dyn Write) -> i32;
```

- [ ] Step 1: failing tests in `validate_sam/tests.rs`: `types_match_htsjdk` (`types.tsv`: 68 names, 10 warnings), `line_forms` (record and name, name only, neither, empty name `Read name , `, `*` name, URI in the name slot), `summary_bytes` (`flag_proper_pair_unpaired` and `mix_s` bytes of spec-driver section 3), `summary_order_error_first`, `summary_ignores_max_output`, `max_output_counts_warnings` (100 then the sentence; 0 stops at the first), `ignore_and_ignore_warnings_uncounted`, `exit_codes` (0, 1, 2, 3), `crash_line_concatenation` (0 gives `01`, 2 gives `21`, 8 gives `81`), `termination_line_then_max_output_255` (R14), `no_errors_found`, `options_refused` (R16 four keys, bad `MODE`, bad `IGNORE`), `output_file_equals_stdout`, `output_dropped_on_255` (R13). `crates/core/tests/validate_sam.rs` (R32) on the probed cases whose rules are in the framework now: `clean_*`, `no_eof_block`, `x_truncated_last_block`, `truncated_record`, `truncated_block`, `block_size_too_small`, `x_block_size_after_*`, `x_bad_crc`, `ref_id_out_of_range*`, `mate_ref_id_out_of_range`; the rest stay `#[ignore]` until their task.
- [ ] Step 2: copy `types.tsv` from htsjdk 5.0.0 `SAMValidationError.java` (name, severity, ordinal). Implement R12 to R14, R16, R17, R27 and the order of spec-driver section 4 with empty rule hooks for steps 3.1 to 3.5. The example: about 15 lines over `run_cli`. Gate: `cargo test -p bammetrics-core validate_sam` ok, the R32 cases above ok; fmt, clippy; `cargo build --release -p bammetrics-core --example validate_sam`. Commit `feat: ValidateSamFile rule framework and the core example`.

### Task 4: record and flag rules

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/rules.rs`, `rules/record.rs`, `rules/quality.rs`, `rules/tests.rs`
- Modify: `crates/core/src/validate_sam/mod.rs` (steps 1, 4 touch, 10 and the detector), `crates/core/src/sam_text/parse.rs` (`validate` calls `rules::record`; R26), `crates/core/tests/validate_sam.rs` (un-ignore)

**Interfaces:**
- Consumes: T2 `LenientRecord`, `Dictionary`; T3 `Type`, `ValidationError`, `Report`.
- Produces:
```rust
// rules.rs
pub trait RecordView {
    fn flag(&self) -> u16; fn ref_index(&self) -> RefIndex; fn pos(&self) -> i32; fn mapq(&self) -> i32;
    fn mate_ref_index(&self) -> RefIndex; fn mate_pos(&self) -> i32; fn tlen(&self) -> i64;
    fn cigar(&self) -> Result<Vec<CigarElement>, Crash>; fn read_len(&self) -> usize; fn quals_len(&self) -> Option<usize>;
    fn rg(&self) -> Result<Option<Vec<u8>>, Crash>; }
pub enum RefIndex { Star, Known(i32), Unknown(Vec<u8>) }   // Unknown: SAM text name not in the dictionary (W30)
// rules/record.rs
pub fn is_valid(r: &impl RecordView, dict: &Dictionary, rgs: &ReadGroups) -> Result<Vec<(Type, String)>, Crash>;   // SAMRecord.isValid whole, R21
// rules/quality.rs
pub struct QualityChecks { not_stored_seen: u32 }
impl QualityChecks { pub fn not_stored(&mut self, quals: Option<&[u8]>) -> Option<(Type, String)>;
    pub fn detector(&mut self, quals: Option<&[u8]>) -> Result<(), Crash>; }   // `Cannot encode phred score: N`
```

- [ ] Step 1: failing tests in `rules/tests.rs`, one per site of spec-rules section 3.1 and 3.5 with the probe's message: the seven unpaired sites, the six paired sites, the eleven sites of both (2068 to 2244), `tlen_max_int_passes`, `mapq_255_passes`, `negative_pos_mapped_passes`, `negative_pos_unmapped_star`, `unaligned_mate_start_prints_own_pos`, `mate_ref_index_pair_fires_both`, `sam_text_only_sites` (R15, five, from `probes/out/sam_*`), `quality_not_stored_counts_records` (99 clean then `*` warns at 100; 100 clean then `*` silent; 105 `*` warn 100 times), `detector_phred_94_crash`, `detector_ff_second_crash`, `detector_93_passes`. Un-ignore the R32 cases of `flag_*`, `unmapped_*`, `mapped_*`, `insert_size_min_int`, `x_insert_size_max_int`, `mapq_255`, `x_quality_*`, `y_qual_*`, `y_qns_*`, `quality_not_stored_cap`, `qual_*`, `empty_read_*`, `record_numbers`, `x_empty_name`, `x_star_name`, `x_many_in_one_unmapped`, `y_negative_*`, `unaligned_mate_start_unpaired`, `x_wrong_bin`.
- [ ] Step 2: read `SAMRecord.isValid` and `SamFileValidator` lines 301 to 380; record in the module doc whether `isValid` returns a list (R20) and where `qualityDetector.add` sits (R22). Implement R20 to R22 and R26: `isValid` whole; the step 4 tag touch; `QUALITY_NOT_STORED`; the detector. Gate: `cargo test -p bammetrics-core validate_sam sam_text` ok; `cargo test --workspace` ok; release build; `make golden` both runs unchanged; `.venv/bin/pytest tests/concordance/test_view_sam.py -q` 0 failed. Commit `feat: ValidateSamFile record, flag and quality rules`.

### Task 5: CIGAR and mate rules

Model: opus. Review: opus.

**Files:**
- Create: `crates/core/src/validate_sam/rules/cigar.rs`, `rules/mate_cigar.rs`, `crates/core/src/validate_sam/mates.rs`, `mates/tests.rs`, `tests/data/JavaHashMapOrder.java`, `crates/core/src/java/hash_map_order.tsv`
- Modify: `crates/core/src/java.rs` (`StringHashMapOrder`, R25), `crates/core/src/validate_sam/mod.rs` (steps 2 and 5, the sweep), `crates/core/src/sam_text/parse.rs` (`validate_cigar` calls `rules::cigar`; R26), `crates/core/tests/validate_sam.rs` (un-ignore)

**Interfaces:**
- Consumes: T4 `RecordView`, `RefIndex`; T3 `Report`; `spill::TempDir`; `java_hash_set::bytes_hash_code`; `sam_text::parse_cigar` (`TextCigarCodec.decode`, `Malformed CIGAR string: abc`).
- Produces:
```rust
// rules/cigar.rs
pub fn cigar_is_valid(cigar: &[CigarElement]) -> Vec<(Type, String)>;   // Cigar.isValid, element order
pub fn validate_cigar(r: &impl RecordView, dict: &Dictionary, prefix: &str) -> Result<Vec<(Type, String)>, Crash>;   // "Read CIGAR" or "Mate CIGAR"
// rules/mate_cigar.rs
pub fn validate_mate_cigar(r: &impl RecordView, mc: Option<&[u8]>, dict: &Dictionary) -> Result<Vec<(Type, String)>, Crash>;
// mates.rs
pub struct PairEndInfo { /* 10 fields, MC bytes, record number */ }
pub enum PairMap<'d> { InMemory(..), Coordinate(..) }
impl PairMap<'_> { pub fn new(coordinate: bool, dir: &TempDir) -> Self;
    pub fn remove(&mut self, ref_index: i32, name: &[u8]) -> Result<Option<PairEndInfo>, Crash>;
    pub fn put(&mut self, mate_ref_index: i32, name: &[u8], info: PairEndInfo) -> Result<(), Crash>;
    pub fn sweep(self, report: &mut Report) -> Result<Option<Stop>>; }   // CSPI replay, pairs met, MATE_NOT_FOUND in HashMap order
pub fn validate_mates(stored: &PairEndInfo, current: &PairEndInfo) -> Vec<ValidationError>;
// java.rs
pub struct StringHashMapOrder { /* peak capacity, bucket counts, slots */ }
pub struct TreeBin;
impl StringHashMapOrder { pub fn new() -> Self; pub fn with_capacity(initial: usize) -> Self;
    pub fn put(&mut self, key: &[u8]) -> Result<(), TreeBin>; pub fn remove(&mut self, key: &[u8]) -> bool;
    pub fn order(&self) -> Vec<&[u8]>; }
pub fn integer_hash_set_order(values: &[i32], initial: usize) -> Vec<i32>;   // new HashSet<Integer>(keySet()) then add
```

- [ ] Step 1: `JavaHashMapOrder.java`: six put and remove sequences (the names of `mate_not_found_order`, `x_max_output_with_mates`, `mnf_refs`, 200 names with removals, a resize after removals, a bin of 8 under 64 slots) and the `HashSet<Integer>` orders of `{0, -1, 1}`, `{2, -1}`, `{0..20}`; run once under `picard_lock.held`, commit `hash_map_order.tsv`. Failing tests: `java::tests::string_hash_map_order_table`, `peak_capacity_kept`, `tree_bin_refused`, `integer_set_order`. `rules/tests.rs`: every `Cigar.isValid` site of spec-rules section 3.2 (zero length once per element, hard clip, the three soft-clip sites, `2H3S7M` and `3M3S2H` pass, pad last, pad between, no real op, adjacent indel 1, 3 and none for `5M1I1D4M`), `maps_off_reference_once`, `star_ref_no_maps_off`, `unmapped_skips_cigar`, `op_code_nine_l_seq_zero` (error then `QUALITY_NOT_STORED`, exit 2). `mates/tests.rs`: `mate_cigar_sites` (section 3.3), `mc_star_empty`, `mc_unparsable_crash`, the five end1-end2 checks then end2-end1 then same end, `same_end_second_when_neither`, `third_record_stored_again`, `secondary_skipped`, `skip_mate_validation_keeps_mate_cigar`, `mnf_order_unsorted` (`pq pA pAa pBB pb palpha pread:1:2 pzz9`), `mnf_refs_unsorted` and `mnf_refs_coordinate` (spec-driver section 6), `coordinate_pair_met_in_sweep`, `cspi_put_twice_crash`, `spill_files_removed`. Un-ignore the R32 cases of `cigar_*`, `mate_*`, `mates_*`, `mismatch_*`, `paired_not_first_or_second`, `x_mate_*`, `x_max_output_with_mates`, `x_paired_unmapped_both_unplaced`, `y_unmapped_bad_cigar_seq_len` (`x_many_in_one_record` holds a W30 line: `wave = 30`).
- [ ] Step 2: implement R24, R25 and R26 for the CIGAR half. Gate: `cargo test -p bammetrics-core validate_sam java sam_text` ok; every R32 case ok; `cargo test --workspace` ok; release build; `make golden` both runs unchanged; `test_view_sam.py` 0 failed. Commit `feat: ValidateSamFile CIGAR and mate rules`.

### Task 6: concordance, memgate, docs, release

Model: sonnet. Review: sonnet.

**Files:**
- Create: `tests/concordance/test_validate_sam_file.py`, `tests/data/validate_sam/expected/` files for the new cases of R29
- Modify: `benches/memgate.toml`, `tests/harness/test_memgate.py`, `docs/benchmarks.md`, `CHANGELOG.md`, `CLAUDE.md` (a `ValidateSamFile` paragraph after the W16 paragraphs: the library, the example, what it checks at 0.46.0 and what waits for W30 and W31; core table rows for `validate_sam/` and `StringHashMapOrder` on `java.rs`; the tool count stays 113), `KNOWN_DIFFERENCES.md`, `ROADMAP.md`, `docs/04_picard_parity_plan.md`, `docs/07_full_parity_program.md` (row W29 "0.46.0 (planned 0.47.0)", line 209 with the measured W29 lines, decision rows), `docs/parity_status.md` (ValidateSamFile partial, W29 out of the open list, release state 0.46.0)

**Interfaces (produces):**
```python
# test_validate_sam_file.py
SITES: list[Site]          # (type, site, fixture or None)
UNREACHABLE: dict[str, str]  # site -> reason
def picard_runs(cases, mode, tmp_path) -> dict[str, tuple[int, bytes]]   # one picard_batch per mode, O= per case
def example(case, mode, *extra) -> tuple[int, bytes]
```

- [ ] Step 1: write the module (R30, R31). Build the example first (`nice -n 15 env CARGO_BUILD_JOBS=6 cargo build --release -p bammetrics-core --example validate_sam`), then `nice -n 15 .venv/bin/pytest tests/concordance/test_validate_sam_file.py -q`. A failing case: stop, report case, mode, first differing line of both sides; the controller sends an Opus fixer. Copy Picard's bytes of the eight new R29 cases into `expected/` and un-ignore them in `crates/core/tests/validate_sam.rs`. Record the case, run and line counts. Commit `test: ValidateSamFile record, flag, CIGAR and mate rules against Picard`.
- [ ] Step 2: memgate rows of R33; three runs each, limits set; names in `tests/harness/test_memgate.py`; `make memgate` fixture tier passes; `docs/benchmarks.md` rows. Commit `chore: memgate rows for the ValidateSamFile example`.
- [ ] Step 3: docs from the task reports; every number from the tree (`ls tests/data/validate_sam/*.bam | wc -l`, the `SITES` and `UNREACHABLE` counts, `wc -l` of `validate_sam/`). Decision rows: D513 R2 and R17 the library, the example and the `Tool` outside `TOOLS`; D514 R12 Picard's exceptions mirrored with 255; D515 R13 no file on 255; D516 R14 the termination types in W29; D517 R15 SAM text and CRAM refused, the five SAM-text-only sites; D518 R16 the option set and the refused keys; D519 R18 the reader's BGZF and CRC from block 1; D520 R19 and R20 read-ahead and touch points; D521 R21 `isValid` whole and the W30-tagged fixtures; D522 R22 the quality detector crash and the unreachable `INVALID_QUALITY_FORMAT`; D523 R23 `l_read_name` 0; D524 R24 the two mate maps and the spill; D525 R25 `StringHashMapOrder` and the tree-bin refusal; D526 R26 shared rules with the SAM text parser; D527 R29 and R30 corpus and coverage; D528 R31 tier A; D529 R33 memgate; then every departure the task reports propose. KNOWN_DIFFERENCES rows: R13, R15, R16 refused keys, R25 tree bins, R23 if it differs.
- [ ] Step 4: `grep -rn "0\.45\.0"` outside CHANGELOG history and docs/07 rows returns nothing new. Full gates: fmt, clippy, `cargo test --workspace`, `make golden` (both builds), `make harness-test`, pytest `test_validate_sam_file.py`, `test_view_sam.py`, `test_sam_order.py`. Commit `docs: W29 ValidateSamFile 1, 0.46.0`. The PR body states the fixture count, the Picard runs per mode, the sites covered and unreachable, the memgate peaks and the two owner questions.
