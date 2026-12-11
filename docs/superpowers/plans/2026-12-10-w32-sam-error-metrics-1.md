# W32 CollectSamErrorMetrics 1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** bammetrics 0.49.0 ships the first half of `CollectSamErrorMetrics` as a library and a core example: the pileup sink over `locus.rs` with insertion and deletion entries, the three calculators (`ERROR`, `OVERLAPPING_ERROR`, `INDEL_ERROR`), five stratifiers (`ALL`, `READ_ORDINALITY`, `CYCLE`, `BASE_QUALITY`, `REFERENCE_BASE`) and the left fold that makes `READ_ORDINALITY:CYCLE`. Exit criterion of docs/07 row W32, oracle tier A: on every input of the concordance module (foundation corpus, t1, the exome slice, the planted BAMs, the sites VCFs), one Picard 3.5.0 run per case, the example writes the 18 files of the W32 directive set equal to Picard's: class, columns, every cell, then the body after the `StringHeader` lines byte for byte. Tool count stays 114; registration is W33 (R3).

**Architecture:** Three pieces. (1) `locus.rs` gains `Setup::SamError`: htsjdk's `SamLocusIterator` with `setIncludeIndels(true)`, the base-quality cutoff inside the piler, a locus at position 0 with reference `-`, and a `ReadDetail` (CIGAR, mate start, mate reference, raw record bytes) on each `Read` of that setup only. (2) `crates/core/src/sam_error_metrics/`: the sink (`walk.rs`: `Random(42)`, the VCF walk, the deletion map, `MAX_LOCI`), the calculators (`calculators.rs`), the stratifiers and the fold (`stratify.rs`), the directive parser (`directive.rs`), the options (`options.rs`), the files (`mod.rs`: a `Tool` const outside `TOOLS`, `main: None`, every file in `extra`). (3) `crates/core/examples/sam_error_metrics.rs` runs `TOOL.run_cli`; `tests/concordance/test_collect_sam_error_metrics.py` runs Picard and the example into one directory and calls `compare.compare_written`. Tasks run one after the other in one worktree (R6).

**Tech Stack:** Rust 1.99, edition 2024; Picard 3.5.0 (htsjdk 5.0.0) through the queue; pysam and samtools for the planted inputs; pytest concordance; Python 3.12 venv in the worktree.

**Spec:** docs/07_full_parity_program.md row W32, plus `.superpowers/sdd/w32-sam-error-metrics-1/`: `rulings.md` (R1 to R9a, binding), `spec-rules.md` (options, the walk, calculators, 32 stratifiers, Java-order hazards H1 to H3, text traps; 9 Picard probes), `infra.md` (locus.rs diff, `Read` gaps, VCF walk, file writing, harness, version files, traps), `w31-common.md`, `w31-infra.md`, `w31-progress.md` (the W31 bump and release steps). Picard sources: session scratchpad `picard_src/`, `htsjdk_src/`, `w32src/`. Probe outputs: scratchpad `w32probe/out/<run>/x.*` (`w32`, `w32_vcf`, `w32_prob`, `empty`, `refn`, `dup_suffix`, `bad_strat`, `prior_101`, `default`).

## Global Constraints

- Version 0.49.0. docs/07 row W32 and docs/parity_status.md row W32 read "0.49.0 (planned 0.50.0)" (R1). Decision rows from D566 (W31 ends at D565).
- `registry::TOOLS` stays 114. No verb, Python function, golden case, README row or `docs/cli.md` row for the tool (R3).
- Output equal to Picard 3.5.0 after the `StringHeader` lines. Row order is Java's `TreeSet` natural order of the stratum key (R18).
- One worktree `/Users/nuin/Projects/bammetrics-w32`, one `CARGO_TARGET_DIR` there. Every cargo command: `nice -n 15 env CARGO_BUILD_JOBS=6 cargo ...`, foreground, after the 1-minute load is at or below 40 (R8). One compiling agent at a time.
- Python from `/Users/nuin/Projects/bammetrics-w32/.venv` (python3.12). `tests/corpus/out` in this worktree is real and may be written (R6). Nothing written under `/Users/nuin/Projects/bammetrics`.
- Picard only through the queue (`run_picard.picard_env()`); scratch under `target/` or the session scratchpad. Picard's log lines are not printed or compared.
- `locus.rs` changes are additive: `CollectWgsMetrics`, `CollectWgsMetricsWithNonZeroCoverage`, `CollectRawWgsMetrics`, `CollectOxoGMetrics` and the fingerprint tools print the same bytes (`make golden` both builds, `test_wgs_metrics.py`, `test_oxog_metrics.py`).
- Every output through `AtomicFile` (`registry::write_files`). A failed run leaves no file. No new dependency.
- No gold-plating (R7): 5 tasks; Minor review findings parked in the PR. W31 owner answers stand (R9a).
- Commit messages carry no AI reference. No commit to `main`; everything on `w32/sam-error-metrics-1`.

## Rulings

R1 to R9a are the controller's (`rulings.md`). R10 on decide the open questions of `spec-rules.md` and `infra.md` section 7. Each gives what, why, cost if wrong.

Owner question (in the PR, not blocking): (1) R13 refuses `PRIOR_Q` above 100 before the read (exit 1, no file); Picard walks the whole input, then throws `ArrayIndexOutOfBoundsException` and writes no file.

- R10 Version and release order. Task 1 writes 0.49.0 everywhere W31's bump wrote 0.48.0 (infra section 5 list), tool count 114, golden diff version lines only. Task 5 writes the docs. No tool edit anywhere. Why: R1, R3; the version commit stays a pure diff of version lines. Cost if wrong: one golden rewrite.
- R11 Scope. W32 stratifiers: `ALL` (`all`), `READ_ORDINALITY` (`read_ordinality`), `CYCLE` (`cycle`), `BASE_QUALITY` (`base_quality`), `REFERENCE_BASE` (`ref_base`), and `CollectionStratifier`'s left fold (`a_and_b`, key `a,b`). The W32 directive set is 18 directives: each of the 5 under each calculator (15) plus `READ_ORDINALITY:CYCLE` under each (3). It covers 10 of Picard's 26 default files. `READ_BASE` was probed and goes to W33 with the other 26: GC_CONTENT, READ_BASE, READ_DIRECTION, PAIR_ORIENTATION, PAIR_PROPERNESS, PRE_DINUC, POST_DINUC, HOMOPOLYMER_LENGTH, HOMOPOLYMER, BINNED_HOMOPOLYMER, FLOWCELL_TILE, FLOWCELL_Y, FLOWCELL_X, READ_GROUP, BINNED_CYCLE, SOFT_CLIPS, INSERT_LENGTH, MAPPING_QUALITY, MISMATCHES_IN_READ, ONE_BASE_PADDED_CONTEXT, TWO_BASE_PADDED_CONTEXT, CONSENSUS, NS_IN_READ, INSERTIONS_IN_READ, DELETIONS_IN_READ, INDELS_IN_READ, INDEL_LENGTH. Why: R2; the five reach every key type but Double and nested Pair (String, enum, Integer, signed Byte, Character, Pair) and every null path the core needs (unpaired read, reference no-call, position 0, deletion offsets, zero-total rows). Cost if wrong: W33 grows by one stratifier.
- R12 Directives. `ERROR_METRICS` through `Invocation::list` with Picard's 26 defaults: values append, `null` first clears. Parse as `parseDirective`: split on `:`, each term trimmed, first term `ErrorType.valueOf`, the rest `Stratifier.valueOf`, case-sensitive; Picard's texts for an unknown name (`No enum constant picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.FOO`, the `ErrorType` form for the head), for a duplicated suffix (`Duplicated suffix (<suffix>) found in aggregator class picard.sam.SamErrorMetric.<Class>.`) and for more than 33 terms (`ParsingUtils.split` into `String[34]`; Task 3 reads the source for the text). A directive that names a W33 stratifier exits 1 before the read with `CollectSamErrorMetrics: stratifier <NAME> arrives in wave W33`. So the example needs `ERROR_METRICS=null` first; the 26 defaults stay declared so `ERROR_METRICS=ERROR` alone fails with Picard's duplicated suffix. Why: spec 2 and 5; probes `dup_suffix`, `bad_strat`. Cost if wrong: none; example only.
- R13 Options. Rows: `INPUT`, `OUTPUT` (prefix, `Opt::output`), `REFERENCE_SEQUENCE`/`R` required, `ERROR_METRICS`, `ERROR_VALUE`, `STRATIFIER_VALUE`, `VCF`/`V`, `INTERVALS`/`L` (repeated), `MIN_MAPPING_Q`/`MQ` 20, `MIN_BASE_Q`/`BQ` 20, `PRIOR_Q`/`PE` 30, `MAX_LOCI`/`MAX` 0, `LONG_HOMOPOLYMER`/`LH` 6, `LOCATION_BIN_SIZE`/`LBS` 2500, `PROBABILITY`/`P` 1, `PROGRESS_STEP_INTERVAL` 100000 (ignored), `INTERVAL_ITERATOR` false, `FILE_EXTENSION`/`EXT` "". `customCommandLineValidation` messages of spec 2, collected and printed together, exit 1. `LONG_HOMOPOLYMER` and `LOCATION_BIN_SIZE` are parsed and checked, used from W33. A non-empty `FILE_EXTENSION` exits 1 with `FILE_EXTENSION arrives in wave W33` (docs/07 row W33). `PRIOR_Q` above 100 exits 1 before the read with `PRIOR_Q must be 100 or less. found value: N` (owner question 1). Header `SO` other than exactly `coordinate`: `Input BAM must be sorted by coordinate`. The reference needs its `.dict`; the dictionary must equal the BAM header's (`assertSameDictionary` text) and each interval list's. Why: spec 2 and 3; infra 1 points 7 and 8. Cost if wrong: an error message on an input nobody writes.
- R14 Pileup. `locus.rs` gains `Setup::SamError { min_base_quality: u8 }`: the `Fingerprint { allow_duplicates: false }` filters (secondary, supplementary, duplicate dropped, uncounted; non-PF kept; MAPQ below `MIN_MAPPING_Q` skipped), no uncovered loci, cap `None`. `BaseEntry` gains `kind: EntryKind { Match, Deletion, Insertion }`; one entry vector per locus; the sink reads it in Picard's order (matches, deletions, insertions). Under `SamError` only, `Classic` applies the base-quality cutoff while piling (a match enters when the read has no qualities or `qual[offset] >= min` as a signed Java byte, so 128 and up fail; an insertion when its first inserted base passes; a deletion always), adds insertion entries at the locus before the `I` (offset of the first inserted base) and deletion entries at each deleted locus (offset of the base before, `-1` for a leading `D`), and prepends a locus at `start - 1` for a CIGAR that starts with `I` (`prepareAccumulatorForRecord`). `Engine::emit` hands the sink reference base `-` and `reference_n = false` at position 0. `Read` gains `detail: Option<Box<ReadDetail>>` (CIGAR ops and lengths, mate start, mate reference index, read length, the raw record bytes), filled under `SamError` only; the two literals at `wgs_metrics.rs:1054` and `fingerprint/tests.rs:787` get `detail: None`. Why: infra 1, spec 9; a sink-side quality filter would leave a dropped mate base in the overlap set. Cost if wrong: counts on reads with low-quality bases; caught by the concordance.
- R15 Walk. The sink (`walk.rs`) per emitted locus: `JavaRandom::new(42).next_double() > PROBABILITY` skips; `nTotalLoci++`; the VCF check (R16); `nProcessedLoci++`, then the entries; stop through `Sink::done` once `nProcessedLoci >= MAX_LOCI` when `MAX_LOCI != 0`. Per entry: a deletion entry already counted for the same record at the previous processed locus is dropped (`processDeletionLocus`: a map from record to last locus, evicted when last seen more than 1 base before the new locus, consulted only on a deletion entry, after the skips, so a skipped locus inside a 3-base deletion counts it twice, H3). The map key is the raw record bytes (`SAMRecord.equals` compares content, so two byte-identical records share an entry, H2). Then per aggregator: MAPQ `>= MIN_MAPPING_Q`, for a non-deletion entry `qual[offset] >= MIN_BASE_Q`, then the stratifier; a null key drops the entry from that file only. A match or insertion entry of a record with `*` qualities fails the run (Picard's `ArrayIndexOutOfBoundsException`). The "Examined, Processed, Skipped" log line is not printed. Why: spec 3, H2, H3; probes `w32_vcf` (+1 deletion, +3 bases), `w32_prob`. Cost if wrong: deletion counts on VCF runs.
- R16 VCF. Default mode: one forward walk over `vcf::SiteReader` (no genotype decode): drop records while the peeked one is filtered (any filter but `PASS` and `.`) or wholly before the locus (contig compared by reference dictionary index, a contig the dictionary lacks is index -1 and always before); skip the locus when `start <= pos <= end` of the peeked record (`end` from `INFO/END` or the REF length). `INTERVAL_ITERATOR=true`: every unfiltered record loaded into sorted per-contig intervals, the locus skipped on any overlap (the index query's answer). Both modes need an index beside the file (`vcf::index_exists`; `.idx` for plain text, `.tbi` for gzip); without one exit 1 with htsjdk's `An index is required, but none found with file ending .idx, for input source: file://<path>` (`.tbi` text for gzip, read from the source in Task 2). `DbSnpBitSet` is not used: it counts filtered records and fails on unknown contigs. Why: spec 3 point 3, infra 2; probes `w32_vcf`, `v/vcfgz`, `v/itergz`, `v/noindex`. Cost if wrong: skips on a VCF out of dictionary order, which the concordance covers in both modes.
- R17 Calculators. As spec 4. `TOTAL_BASES`: a match entry whose read base is not `N`, `n` or `.` adds 1, an insertion adds its `I` length, a deletion 0. `ERROR`: `ERROR_BASES` over match entries with `!basesEqual` (IUPAC masks, case-blind; an `N` reference makes every called base an error). `INDEL_ERROR`: insertions, inserted bases, deletions, deleted bases, `ERROR_BASES` = inserted + deleted, `INSERTIONS_Q` and `DELETIONS_Q` over `TOTAL_BASES`, `Q_SCORE` always 0. `OVERLAPPING_ERROR`: the mate among the locus's match entries by `areReadsMates`; one overlap set per locus position number shared by every overlapping aggregator, rebuilt only when the position number changes, the contig ignored, initial position 0 (H1); with two candidates the first in pileup order (Picard's `findFirst` over an identity-hash `HashSet` is not reproducible; no fixture; KNOWN_DIFFERENCES line). Q: `PRIOR = 1 / 10f64.powf(PRIOR_Q / 10)`, `floor(-10 * log10((errors + PRIOR) / (total + 1)) + 0.5)` as `i32`. Rows with `TOTAL_BASES == 0` dropped only when the suffix starts with `error`. Why: spec 4 and 8; infra 0. Cost if wrong: none; each column is pinned by a probe.
- R18 Key order. One `Key` enum (`Str`, `Ordinality`, `Int`, `Byte`, `Char`, `Pair(Box<Key>, Box<Key>)`) whose `Ord` is Java's natural order: Integer numeric, Byte signed, Character by UTF-16 unit, String by UTF-16 units, enum by ordinal (`FIRST` before `SECOND`), Pair left then right. `Display` is `toString` (`all`, `FIRST`, `12`, `-1`, `A`, `-`, `FIRST,12`). Rows come out of a `BTreeMap<Key, _>`, never hash order. No W32 file has a hash order, so R5's `hash_map_order_checked` has no row here; the JVM-order test is a unit test that pins orders Picard printed in the probe (`cycle` 1 to 100 numeric, `FIRST,1` to `SECOND,100`, `A C G N T`, base qualities 2 to 41) plus the concordance's whole-file equality. W33 applies R5 where a hash order appears. Why: spec 7. Cost if wrong: row order on one key type, caught by the concordance.
- R19 Files. `sam_error_metrics::TOOL` is a `Tool` const outside `TOOLS`, `main: None`, one `extra` file per directive at `variant_calling_metrics::output_path(prefix, "<suffix>")` (`OUTPUT + "." + suffix`). Three row types with `COLUMNS` from `picard_fields.tsv` lines 1030 to 1058, every cell an integer except `COVARIATE` (`Value::Str`). A file with no row is the four header lines and three empty lines, no `## METRICS CLASS` (probe `empty`). Every file is written after the read; a failure writes none. Why: infra 3; spec 1. Cost if wrong: none.
- R20 Example. `crates/core/examples/sam_error_metrics.rs` calls `sam_error_metrics::TOOL.run_cli(&args)` and exits 1 on an error, as `interval_ops.rs`. Why: R3. Cost if wrong: none.
- R21 Test inputs. `tests/concordance/sam_error_inputs.py OUT` (pysam, samtools, the helpers `header`, `record`, `write_vcf` of `variant_vcfs.py`) writes into `tests/corpus/out/sam_error/`: `sites_foundation.vcf.gz` (the probe's 7 sites plus an `INFO/END` record over covered loci and a record on a contig the reference lacks), `sites_t1.vcf.gz`, `sites_exome.vcf.gz` (SNPs, a deletion, a filtered site at covered loci), `sites_out_of_order.vcf.gz` (chr2 records before chr1), `sites_plain.vcf` (no `.idx`); `l1.interval_list` and `l2.interval_list` on the foundation dictionary (intersected); `ref_n.fa` (the foundation reference with `N` at chr1:1003-1004 and lower case at chr1:1100-1102, `.fai`, `.dict`); `corpus.cram` (foundation as CRAM 3.0); and planted BAMs on a 2-contig 5 kb reference `planted.fa`: `overlap.bam` (pairs whose overlapping bases agree, disagree with the reference only, read with mate against the reference, three ways; `N` read bases; a mate base under `MIN_BASE_Q`; unpaired reads), `indels.bam` (a read starting with `I` at position 1 so position 0 is a locus, `I` then `D`, `D I D`, a 3-base deletion over a VCF site, an insertion whose first base is under Q20, two byte-identical records with a `D`, deletions on both contigs at the same position number, reads at qualities 0 to 93), `flags.bam` (duplicate, secondary, supplementary, QC-fail, MAPQ 19 and 20, unmapped placed reads), `planted_sites.vcf.gz`; error inputs `lead_del.bam` (`5S` then `D` under `BASE_QUALITY`), `noqual.bam` (`*` qualities), `unsorted.bam` (`SO:unsorted`), `planted_nodict.fa` (no `.dict`). `variant_vcfs.py`'s `call.vcf.gz` is used as is (contigs `c1` to `c3`, so it skips nothing). Why: docs/07 row W32 ("corpus plus `variant_vcfs.py` sites"), whose contigs match no corpus reference (infra trap 9); the foundation corpus never has both mates disagree (`NUM_DISAGREES_WITH_REFERENCE_ONLY` is 0 in probe `w32`), t1 has 2 indel records. Cost if wrong: a planted case short; Task 4 adds it.
- R22 Gates. Rust: `sam_error_metrics/tests.rs` (synthetic records, hand counts), `crates/core/tests/sam_error_metrics.rs` (skipped without `tests/corpus/out`: the foundation totals of probe `w32`: `ERROR` 8279 of 825568 at Q 20; `INDEL_ERROR` 829 insertions, 1673 inserted bases, 841 deletions, 1692 deleted bases; `OVERLAPPING_ERROR` 10311 overlapping, 116 with ref and mate, Q 70, 19, 70; with the probe VCF 825491 bases, 842 deletions, 1695 deleted bases, 10307 overlapping; `PROBABILITY=0.5 MAX_LOCI=3000` 222 of 23401). Python: `tests/concordance/test_collect_sam_error_metrics.py`, one Picard run per case with `ERROR_METRICS=null` and the 18 directives, the example with `O=tmp/bammetrics`, `compare_written`; `COVARIATE` joins `compare.KEY_COLUMNS`. Error parity: both exit non-zero, bammetrics writes no file, its standard error holds Picard's message text where Picard prints one. The module is a `CONCORDANCE` entry by its own file name; `registration.rs` bites in W33. Why: R4. Cost if wrong: none.
- R23 Memgate. No row in W32. The state is the locus accumulator (depth times read length), the strata maps (at most about 200 rows per file in the probes), the deletion map (evicted within 1 base) and one VCF record (the `INTERVAL_ITERATOR` intervals are the VCF's unfiltered records). W33 adds one row for the registered tool on the exome slice. Why: R7; the shape is the WGS collectors', which memgate already holds. Cost if wrong: a memory regression unseen for one wave.
- R24 Departures. KNOWN_DIFFERENCES section `## CollectSamErrorMetrics part 1 (wave W32)`: the two-candidate overlap mate (R17), `PRIOR_Q` above 100 refused before the read (R13), each case Task 4 finds and accepts. Plus the R9a lines for W31. Why: R7. Cost if wrong: none.

## Review Focus

- Pileup: other setups unchanged (golden, WGS and OxoG concordance); the quality cutoff inside the piler under `SamError` only; insertion at the locus before, deletion offset `readBase - 1`; position 0 locus with `-`; emission order match, deletion, insertion.
- Walk: one `nextDouble` per emitted locus before every other test; VCF filtered records never skip, unknown contigs are before, `end` inclusive; deletion map after the skips, keyed by record bytes, evicted at distance above 1.
- Calculators: `TOTAL_BASES` with insertion lengths; `basesEqual` on IUPAC masks; `INDEL_ERROR` `Q_SCORE` 0; overlap set per position number, matches only, contig ignored; Q rounding `floor(x + 0.5)` with negatives; zero-total drop for `error` suffixes only.
- Keys: Byte signed, Character `-` at position 0, Pair text `a,b`, `BTreeMap` order.
- Files: 18 names `OUTPUT.<suffix>`; the empty-file shape; no file after a failure.

---

### Task 1: version 0.49.0 and the W32 test inputs

Model: sonnet. Review: sonnet.

**Files:**
- Modify: the version files of infra section 5 (`Cargo.toml`, `Cargo.lock`, `bindings/elixir/{README.md,mix.exs,test/bammetrics_test.exs,native/bammetrics_nif/Cargo.toml,native/bammetrics_nif/Cargo.lock}`, `bindings/java/pom.xml`, `bindings/nim/bammetrics.nimble`, `bindings/r/{DESCRIPTION,src/rust/Cargo.toml,src/rust/Cargo.lock}`, `scripts/embed-java.sh`, `docs/embedding.md`, `docs/integrations.md`, `docs/parity_status.md` header version, `CHANGELOG.md` `## 0.49.0` stub, `CLAUDE.md` embed row and version mention, `tests/harness/test_gen_wrappers.py` version lines); golden records (`make golden-update`, both builds), `tests/report/*.html` (`UPDATE_REPORT=1`), PDF golden sizes, wrappers (`tools/gen_wrappers.py`)
- Create: `tests/concordance/sam_error_inputs.py` (R21), `tests/harness/test_sam_error_inputs.py`

**Interfaces (produces):**
```python
# tests/concordance/sam_error_inputs.py
def write_all(out: Path, corpus: Path, t1: Path, exome: Path) -> dict[str, Path]   # name -> file, R21
def planted_reference(out: Path) -> Path                                            # planted.fa + .fai + .dict
def planted_bams(out: Path, ref: Path) -> dict[str, Path]                           # overlap, indels, flags, lead_del, noqual, unsorted
def sites(out: Path, name: str, contigs: list[tuple[str, int]], records: list[tuple]) -> Path   # bgzip + tabix via variant_vcfs.write_vcf
```

- [ ] Step 1: make `.venv` (python3.12; `pip install maturin pytest pysam mypy`). `chore: version 0.49.0` (`git grep -l '0\.48\.0'` minus history: `docs/superpowers/plans/*`, `vendor/noodles-cram/CHANGELOG.md`, the history rows of docs/07 and parity_status); `chore: PDF golden sizes` after `cargo build --release -p bammetrics-cli --features pdf`; `chore: wrappers regenerated`. Gate: `cargo test --workspace` ok; `make golden` both builds ok; the golden diff is version lines only; `make harness-test` ok.
- [ ] Step 2: failing tests in `tests/harness/test_sam_error_inputs.py` (no JVM): every file of R21 exists after `write_all` into `tmp_path`; each planted BAM is coordinate sorted with `.bai` except `unsorted.bam`; `indels.bam` holds a read with a leading `I` at position 1, a `D I D` CIGAR, two byte-identical records with a `D`, a 3-base `D` over a site of `planted_sites.vcf.gz`; `overlap.bam` holds the three disagreement kinds at named loci; each `.vcf.gz` has a `.tbi`, `sites_plain.vcf` has no `.idx`; `ref_n.fa` has `N` at chr1:1003-1004 and lower case at chr1:1100-1102; `planted_nodict.fa` has no `.dict`.
- [ ] Step 3: write the generator; run it into `tests/corpus/out/sam_error/`. Gate: `make harness-test` 0 failed. Commit `test: CollectSamErrorMetrics W32 inputs`.

### Task 2: the pileup sink and the error core

Model: opus. Review: opus.

**Files:**
- Modify: `crates/core/src/locus.rs` (R14), `crates/core/src/wgs_metrics.rs` (test literal), `crates/core/src/fingerprint/tests.rs` (literal), `crates/core/src/lib.rs` (`pub mod sam_error_metrics;`)
- Create: `crates/core/src/sam_error_metrics.rs` (`Settings`, the `run` shell over `inv.read_whole`), `sam_error_metrics/walk.rs` (R15, R16), `sam_error_metrics/calculators.rs` (R17), `sam_error_metrics/tests.rs`, `crates/core/tests/sam_error_metrics.rs` (the foundation totals of R22, ALL only)

**Interfaces:**
- Consumes: `locus::{Engine, Classic, Sink, Setup, Settings, Mask, check_sort_order}`, `java_random::JavaRandom`, `vcf::{SiteReader, Site, index_exists}`, `interval_ops`, `Reference`.
- Produces:
```rust
// locus.rs
pub enum EntryKind { Match, Deletion, Insertion }
pub struct BaseEntry { pub read: Arc<Read>, pub offset: i32, pub kind: EntryKind }   // offset -1 for a leading D
pub struct ReadDetail { pub cigar: Vec<(Kind, u32)>, pub mate_start: i32, pub mate_reference: i32, pub raw: Arc<[u8]> }
pub enum Setup { /* ... */ SamError { min_base_quality: u8 } }
// sam_error_metrics/calculators.rs
pub enum Calculator { Error(SimpleError), Overlapping(Overlapping), Indel(IndelError) }
pub struct Locus<'a> { pub contig: usize, pub position: i32, pub reference_base: u8, pub entries: &'a [BaseEntry] }
impl Calculator { pub fn add(&mut self, entry: &BaseEntry, locus: &Locus, mates: &MateSet); }
pub fn q_score(errors: u64, total: u64, prior_q: u32) -> i32;
// sam_error_metrics/walk.rs
pub enum VcfSkip { None, Walk(SiteWalk), Query(SiteIntervals) }
pub struct ErrorSink { /* random, vcf, deletion map, aggregators, counters */ }
impl Sink<BaseEntry> for ErrorSink { /* locus, done */ }
```

- [ ] Step 1: read htsjdk 5.0.0 `SamLocusIterator.accumulateSamRecord`, `accumulateIndels`, `AbstractLocusIterator.prepareAccumulatorForRecord`, `SamLocusAndReferenceIterator.next`, Picard `CollectSamErrorMetrics.processData`, `addLocusBases`, `processDeletionLocus`, `advanceIteratorAndCheckLocus`, the three calculators, `ErrorMetric.computeQScore`, `SequenceUtil.basesEqual`, `TribbleIndexedFeatureReader` index message. Failing tests in `sam_error_metrics/tests.rs` on synthetic records: `insertion_entry_at_previous_locus`, `leading_insertion_adds_position_zero` (reference `-`), `deletion_offset_is_base_before`, `quality_cutoff_in_piler` (match, insertion first base, signed 128), `emission_order`, `deletion_counted_once`, `deletion_counted_twice_across_skip` (H3), `identical_records_share_deletion` (H2), `overlap_set_ignores_contig` (H1), `overlap_three_kinds`, `n_reference_is_error`, `iupac_bases_equal`, `q_score_negative_halves` (3 over 0 is -5, 2 over 0 is -3, 0 over 0 is 30, 0 over 7968 is 69), `random_42_one_draw_per_emitted_locus`, `vcf_filtered_never_skips`, `vcf_unknown_contig_is_before`, `vcf_end_inclusive`, `vcf_query_mode_out_of_order`, `vcf_without_index_refused`, `no_qualities_fails`, `max_loci_stops`. `crates/core/tests/sam_error_metrics.rs`: the probe totals of R22.
- [ ] Step 2: implement R14 to R17. Gate: `cargo test -p bammetrics-core locus sam_error_metrics` ok; `cargo test --workspace` ok; release build; `make golden` both builds unchanged; `.venv/bin/pytest tests/concordance/test_wgs_metrics.py tests/concordance/test_oxog_metrics.py -q -x` 0 failed; fmt, clippy. Commit `feat: CollectSamErrorMetrics pileup sink and error core`.

### Task 3: five stratifiers, directives, options and files

Model: opus. Review: opus.

**Files:**
- Create: `sam_error_metrics/stratify.rs` (R11, R18), `sam_error_metrics/directive.rs` (R12), `sam_error_metrics/options.rs` (R13), `crates/core/examples/sam_error_metrics.rs` (R20)
- Modify: `crates/core/src/sam_error_metrics.rs` (`TOOL`, row types, `run_tool`, the files of R19), `sam_error_metrics/tests.rs`, `crates/core/tests/sam_error_metrics.rs` (the 18 files on the foundation corpus against the committed-in-test numbers of R22)

**Interfaces (produces):**
```rust
// stratify.rs
pub enum Stratifier { All, ReadOrdinality, Cycle, BaseQuality, ReferenceBase }
pub enum Key { Str(&'static str), Ordinality(u8), Int(i32), Byte(i8), Char(u16), Pair(Box<Key>, Box<Key>) }  // Ord = Java natural order
impl Stratifier { pub fn suffix(&self) -> &'static str; pub fn key(&self, entry: &BaseEntry, locus: &Locus) -> Option<Key>; }
pub struct Fold(Vec<Stratifier>);   // left fold; suffix a_and_b; key Pair
// directive.rs
pub struct Directive { pub error: ErrorType, pub fold: Fold }
pub fn parse(text: &str) -> Result<Directive>;            // Picard's texts; W33 names refused
pub const DEFAULTS: [&str; 26];
// options.rs
pub struct Options { /* R13 */ }
impl Options { pub fn from_invocation(inv: &Invocation) -> Result<Self>; }   // messages collected
// sam_error_metrics.rs
pub const TOOL: Tool;   // outside TOOLS
```

- [ ] Step 1: read Picard `ReadBaseStratification` (ALL, READ_ORDINALITY, CYCLE, BASE_QUALITY, REFERENCE_BASE, `CollectionStratifier`, `PairStratifier`), `sam/util/Pair`, `BaseErrorAggregation.getMetrics`, `CollectSamErrorMetrics.parseDirective` and `customCommandLineValidation`, `ParsingUtils.split`. Failing tests: `cycle_reverse_strand`, `cycle_of_deletion_offset` (0 and `readLength + 1`), `base_quality_of_deletion_is_base_before`, `base_quality_leading_deletion_fails`, `reference_base_upper_cased_and_complemented`, `reference_base_null_on_no_call`, `reference_base_dash_at_zero`, `read_ordinality_null_unpaired`, `fold_key_text_and_order`, `key_order_pins_probe` (R18), `directive_errors` (dup suffix, unknown stratifier, unknown head, 34 terms, W33 name), `validation_messages` (each of spec 2, collected), `prior_q_over_100`, `file_extension_refused`, `empty_file_shape`, `zero_total_dropped_for_error_only`, `no_file_after_failure`, `eighteen_file_names`.
- [ ] Step 2: implement R11 to R13, R18 to R20. Gate: `cargo test -p bammetrics-core sam_error_metrics` ok; the example on the foundation corpus with the 18 directives equals the probe `w32` files after the `StringHeader` lines (a one-off diff against the scratchpad, reported in the task note); `cargo test --workspace` ok; `make golden` both builds unchanged; fmt, clippy. Commit `feat: CollectSamErrorMetrics stratifiers, directives and files`.

### Task 4: concordance against Picard

Model: sonnet. Review: opus.

**Files:**
- Create: `tests/concordance/test_collect_sam_error_metrics.py`
- Modify: `tests/concordance/compare.py` (`COVARIATE` in `KEY_COLUMNS`), `KNOWN_DIFFERENCES.md` only when a case is accepted as a departure (R24)

**Interfaces (produces):**
```python
DIRECTIVES: list[str]                      # 18, after "null"
CASES: list[Case]                          # (name, bam, reference, args)
ERROR_CASES: list[Case]                    # (name, bam, reference, args, picard_text)
def run_pair(case, tmp) -> None            # Picard O=tmp/picard, example O=tmp/bammetrics, compare_written
```

- [ ] Step 1: cases (each with the 18 directives): foundation; + `VCF=sites_foundation.vcf.gz`; + the same with `INTERVAL_ITERATOR=true`; + `sites_out_of_order.vcf.gz` both modes; + `variant_vcfs.py` `call.vcf.gz`; + `PROBABILITY=0.5 MAX_LOCI=3000`; + `MIN_BASE_Q=0 MIN_MAPPING_Q=0`; + `PRIOR_Q=0`, `PRIOR_Q=100`; + `INTERVALS=l1 INTERVALS=l2`; + `MIN_MAPPING_Q=1000` (empty files); `R=ref_n.fa`; `corpus.cram`; t1 with `sites_t1`; exome with `sites_exome`; `overlap.bam`, `indels.bam` (with and without `planted_sites.vcf.gz`), `flags.bam`. Error cases: `ERROR_METRICS=ERROR` (no `null`), `ERROR:FOO`, `FOO`, each validation message of spec 2, `ERROR_VALUE=ERROR`, `PRIOR_Q=101` (bammetrics refuses before the read, R13), `unsorted.bam`, `planted_nodict.fa`, `sites_plain.vcf`, `lead_del.bam` with `ERROR:BASE_QUALITY`, `noqual.bam`. Bammetrics-only: a W33 stratifier and `FILE_EXTENSION=txt` refused with no file.
- [ ] Step 2: build the release example, run `nice -n 15 .venv/bin/pytest tests/concordance/test_collect_sam_error_metrics.py -q`. A failing case: stop, report case, file, first differing row of both sides; the controller sends an Opus fixer. Record case, Picard run and file counts. Gate: 0 failed; `test_wgs_metrics.py` and `test_oxog_metrics.py` still 0 failed after any fixer change to `locus.rs`. Commit `test: CollectSamErrorMetrics W32 against Picard`.

### Task 5: docs and release

Model: sonnet. Review: sonnet.

**Files:**
- Modify: `CHANGELOG.md`, `CLAUDE.md` (a paragraph for `CollectSamErrorMetrics` part 1: library, example, concordance module; the `locus.rs` row with `Setup::SamError` and indel entries; a `sam_error_metrics/` row of the core table; 0.49.0 where the version appears), `KNOWN_DIFFERENCES.md` (R24, and R9a: "accepted by the owner on 2026-12-10" on the CRAM 2.1 and repeated `@RG` lines), `ROADMAP.md`, `docs/07_full_parity_program.md` (row W32 "0.49.0 (planned 0.50.0)", D555 "accepted by the owner on 2026-12-10", decision rows from D566, a W32 summary paragraph with the measured lines of `sam_error_metrics/` and the W32 share of `locus.rs`), `docs/parity_status.md` (row W32 "0.49.0 (planned 0.50.0)", the remaining list: CollectSamErrorMetrics part 1 shipped as a library and example, tools 114), `docs/04_picard_parity_plan.md` (the CollectSamErrorMetrics line)

- [ ] Step 1: docs from the task reports; every number from the tree (case count, Picard runs, files compared, `wc -l` of `sam_error_metrics/` and the `locus.rs` diff). Decision rows: D566 R10 version; D567 R11 scope and the W33 list; D568 R12 directives; D569 R13 options and the `PRIOR_Q` refusal (owner question); D570 R14 pileup; D571 R15 walk and the deletion map; D572 R16 VCF modes; D573 R17 calculators and Q; D574 R18 key order; D575 R19, R20 files and example; D576 R21, R22 inputs and gates; D577 R23, R24 memgate and departures; then each finding of Tasks 2 to 4 from D578.
- [ ] Step 2: `git grep -n '0\.48\.0'` outside history returns nothing new; `git grep -n '\b115\b'` adds nothing. Full gates: fmt, clippy, `cargo test --workspace`, `make golden` (both builds), `make harness-test`, pytest `test_collect_sam_error_metrics.py`, `test_wgs_metrics.py`, `test_oxog_metrics.py`. Commit `docs: W32 CollectSamErrorMetrics 1, 0.49.0`. The PR body states the case count, the Picard runs, the files compared, the line counts, the parked Minor findings and owner question 1.
