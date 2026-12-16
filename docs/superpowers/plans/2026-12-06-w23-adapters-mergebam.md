# W23 adapter clipping and MergeBamAlignment Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** bammetrics 0.40.0 adds Picard 3.5.0's adapter clipping (`ClippingUtility`, `AdapterMarker`, the 9 `IlluminaAdapterPair` values) and two tools: MarkIlluminaAdapters (99) and MergeBamAlignment (100). MarkIlluminaAdapters is also a streaming chain transform (stream `adapters`). Exit criterion of docs/07 row W23: every option equal on 3 aligned inputs; XT tags equal.

**Architecture:** One shared module `crates/core/src/adapter_clip.rs` (+ `adapter_clip/tests.rs`) holds the matcher, the pair table and the marker. `mark_illumina_adapters.rs` is its own `Transform` (the `downsample_sam.rs` shape) and writes through `record_edit`'s `Mode::Rewrite` pieces on its own. `merge_bam_alignment.rs` + `merge_bam_alignment/` reads the uBAM and the aligned BAMs together (`header_merge` for several aligned files), walks them by name, picks primaries with `JavaRandom(1)`, transfers each alignment, and sorts through `sam_sort::RecordSorter`. Two new shared ports: `cigar_util.rs` (htsjdk `CigarUtil`) and `sam_pair.rs` (htsjdk `SamPairUtil`), lifted from `clean_sam.rs` and `revert_original_base_qualities_and_add_mate_cigar.rs`. Tasks run one after the other in one worktree (R5).

**Tech Stack:** Rust 1.99, edition 2024; Picard 3.5.0 through the queue as oracle; bwa 0.7.19 for the aligned inputs; pytest concordance.

**Spec:** docs/07_full_parity_program.md row W23, plus the research in `.superpowers/sdd/w23-adapters-mergebam/`: `spec-MarkIlluminaAdapters.md` (options, doWork, METRICS bytes, XT, ClippingUtility, AdapterMarker, probes), `spec-MergeBamAlignment-walk.md` (options, errors, inputs, header, walk, strategies, sink), `spec-MergeBamAlignment-transfer.md` (per-record transfer, clips, mate info, contaminants, NM/MD/UQ), `infra.md` (registration places, chain counts, fixtures, disk). Probe scripts beside them: `mia_probe_make.py`, `mia_probe_run.py`, `mia_adapter_hash.py`.

## Global Constraints

- Version 0.40.0. docs/07 row W23 and docs/parity_status.md row W23 read "0.40.0 (planned 0.41.0)" (R4).
- Registry 98 to 100: MarkIlluminaAdapters 99 (T2), MergeBamAlignment 100 (T4).
- `chain_positions` (56, 42) to (57, 43): mark-illumina-adapters a step (T2), merge-bam-alignment refused (T4). `stage::STAGES` 15 to 16. Python `_StepVerb` 71 to 72; docs/python.md "30 other tools".
- Decision rows start at D370 in docs/07 (R3 is D370).
- Golden records: 1,182 at 0.39.0, plus `MARK_ILLUMINA_ADAPTERS_CASES` and `MERGE_BAM_ALIGNMENT_CASES`. `tests/embed/parity_cases.txt` 724 plus their Picard-face cases.
- No new dependency. Every output through `AtomicFile`; a failed run leaves no file (R11).
- Every command runs with `CARGO_TARGET_DIR=/Users/nuin/Projects/bammetrics-w23/target CARGO_PROFILE_DEV_DEBUG=line-tables-only CARGO_PROFILE_TEST_DEBUG=line-tables-only`. `cargo build --release -p bammetrics-cli` right before any golden or concordance run. `tests/corpus/out` is a link to `/Users/nuin/Projects/bammetrics/tests/corpus/out` (R5).
- Picard harness calls go through the queue (`run_picard.picard_env()`).
- Commit messages carry no AI reference. No commit to `main`; everything on `w23/adapters-mergebam`.

## Rulings

- R1 MarkIlluminaAdapters is a streaming chain transform, its own `Transform` (`downsample_sam.rs` shape), stream label `adapters`, `--metrics` required on the step. Verb `mark-illumina-adapters`: `-o` optional (`Verb::optional_output`), `--metrics` required.
- R2 MergeBamAlignment is refused as a chain step; reason in `chain/args.rs`: "reads an unmapped BAM and aligned BAMs together". `chain_positions` 57 steps and 43 refusals; `_StepVerb` 72.
- R3 CRAM `OUTPUT` of MarkIlluminaAdapters: XT is stripped only from the record or pair of the threshold call, as on the BAM path. Picard also strips records still held in an unflushed CRAM container. Decision row D370; a test shows BAM output equal to Picard on the same case.
- R4 Ships 0.40.0; docs/07 and docs/parity_status.md rows read "0.40.0 (planned 0.41.0)".
- R5 Serial execution in one worktree, `/Users/nuin/Projects/bammetrics-w23`, no task worktrees (disk). Environment of Global Constraints; release build before golden or concordance; corpus link.
- R6 Oracle inputs: t1, t2, t3 each through Picard RevertSam, `tests/concordance/adapter_reads.py`, Picard MarkIlluminaAdapters, Picard SamToFastq, `bwa mem -M -t 4 -K 10000000 -p`; plus hand-built pysam fixtures for the option paths of infra.md section 4. Exit: every option equal on the 3 aligned inputs; XT tags equal.
- R7 Registration travels with each tool: T2 registers MarkIlluminaAdapters, T4 MergeBamAlignment. `cargo test --workspace` checks the counts, `bammetrics.pyi`, `bindings/r`, `tests/embed/parity_cases.txt`, `chain_positions` and `registration.rs`, so a task that adds a `TOOLS` row and leaves those for later fails its own gate. T5 keeps the wrappers, `integrations/`, the harness counts and the Python tests. Cost if wrong: none; the work moves, its size stays.
- R8 MergeBamAlignment is split at the `Transfer` trait. T3 builds options, inputs, header, walk, strategies and sink, tested with a recording `Transfer`; the module is `pub` and not in `TOOLS`. T4 implements `PicardTransfer`, registers the tool and runs concordance. Cost if wrong: T4 reshapes a trait T3 tested.
- R9 `AdapterMarker` returns the final XT of the current call. At the threshold call, a record whose pair is not kept loses its XT before it leaves the marker and is not counted in the histogram. No record is held across calls; with APT < 1 nothing is kept (Picard's `preAdapterPrunedRecords` grows and changes no output). Cost if wrong: one probe case, APT 6, catches it.
- R10 The threshold call re-sets the stripped record's other tags as htsjdk's `setAttribute` does: a `B:C`, `B:S` or `B:I` array becomes `B:c`, `B:s` or `B:i`. T2 adds one pysam fixture with an unsigned array at the threshold read and compares with Picard; Picard's output decides. Cost: one fixture.
- R11 Checks before any file: `NUM_ADAPTERS_TO_KEEP <= 0` fails with `numAdaptersToKeep should be positive: 0`, exit 1, before the input opens (Picard fails after `OUTPUT` is open). A failed run of either tool leaves no file; Picard leaves a partial MarkIlluminaAdapters `OUTPUT` and a 0-byte MergeBamAlignment `OUTPUT`. One D row.
- R12 Log lines are not printed: `Processing SAM file(s)`, `Wrote N alignment records and M unmapped reads.`, the retry `WARNING`, the dictionary-tag `WARN`, `Overriding retaining the T tag`, `Record contains no unclipped bases`. Error sentences equal Picard's. One D row.
- R13 Java exceptions without a Picard sentence become bammetrics sentences naming the record: `NoSuchElementException` (a last paired uBAM record without its mate), `IllegalStateException: Inappropriate call if not paired read` (kept as text), `AssertionError` of `assertSameDictionary`, `UnsupportedOperationException` (EarliestFragment on a pair keeps `getFragment called for paired read: <SAM>`; a tag type that cannot be reversed keeps `Don't know how to reverse complement: <value>`). Both tools fail where Picard fails. One D row.
- R14 The MergeBamAlignment retry is ported: the walk runs on the aligned records as read; an order failure (`is not queryname sorted`, `is behind the unmapped reads`, `Reads remaining`) sorts the aligned records by `sam_order::QuerynameKey` through `spill::Sorter` at 500,000 records in `TMP_DIR`, and runs the walk again with the same `JavaRandom`. A uBAM that is not a regular file fails with `Input is not regular file, cannot sort and restart. Please queryname sort the input prior to piping it in.` plus the first error. Sorting up front would reorder hits within a name (HI, supplementals in file order) and change primaries. Cost: unsorted aligned input is read twice.
- R15 MergeBamAlignment wants the `.dict` beside `R` (Picard's sentence without it) and the `.fai` (the NM/MD/UQ walker reads contigs through `reference.rs`; Picard's walker reads an unindexed FASTA). D row for the `.fai`.
- R16 `READ1_TRIM` or `READ2_TRIM` past the read: coordinate output fails at the NM/MD step as Picard does, the sentence naming the record; on queryname, unsorted, unknown and duplicate output the record whose CIGAR length differs from its sequence is refused, naming it (Picard writes an invalid record). D row.
- R17 Shared ports. `crates/core/src/cigar_util.rs`: `soft_clip_end_of_read` moved from `clean_sam.rs`, `clip_end_of_read` (soft and hard), `add_soft_clipped_bases_to_ends`, `clip_3prime_end_of_read`, `soft_clip_3prime_end_of_read`, `replace_hard_with_soft_clips`, `cigar_maps_no_bases_to_ref`. `crates/core/src/sam_pair.rs`: `set_mate_info` and `compute_insert_size` moved from `revert_original_base_qualities_and_add_mate_cigar.rs`, `set_proper_pair_flags`, `set_mate_info_on_supplemental`, `pair_orientation` (returns `record::Orientation`). Old callers call the moved functions; `CLEAN_SAM_CASES` and `READ_GROUP_CASES` stay byte equal. Cost if wrong: a regression their golden and concordance catch.
- R18 Golden fixtures: `tests/data/illumina_adapters/` (MarkIlluminaAdapters) and `tests/data/merge_alignment/` with its own 20 kb `ref.fa`, `.fai`, `.dict` (`ref_100k.fa` keeps no `.dict`: `chr1.dict` is named so no tool finds it). `make_adapter_bams.py` already exists for adapter content, so the generator is `tests/data/make_illumina_adapter_fixtures.py`. t3 is single end: SamToFastq without `INTERLEAVE`, bwa without `-p`.
- R19 `adapter.rs` (AdapterUtility) stays as it is; a test pins its `DEFAULT_ADAPTERS` to the enum's 3' strings.
- R20 MarkIlluminaAdapters options: `METRICS` is the registry output row (`Opt::output(&["METRICS", "M"])`), `OUTPUT` a path value row the tool writes (MarkDuplicates shape). Python `mark_illumina_adapters(input, metrics=..., output=None, ...)`.
- R21 MergeBamAlignment has no `INPUT` (`Opt::rejected(&["INPUT", "I"])`, `genotype_concordance.rs` shape); `UNMAPPED_BAM` is the first value row, so Python takes it as the first positional argument. Verb: `merge-bam-alignment --unmapped-bam U --aligned-bam A -R ref.fa -o out.bam`, no positional file. `ALIGNED_BAM`, `READ1_ALIGNED_BAM`, `READ2_ALIGNED_BAM` `.repeated()`.
- R22 Memgate: rows for both tools in `benches/memgate.toml`, fixture rows run, scale rows not run. PR note.

## Review Focus

- AdapterMarker at the threshold call: the tie goes to the later pair in `HashMap` order (INDEXED|DUAL_INDEXED over PAIRED_END at APT 6), only the current record or pair loses XT, and the histogram counts after the strip (`30\t6`).
- MergeBamAlignment on bwa's unsorted output: the retry fires on the same records as Picard's, and `JavaRandom(1)` continues from the failed attempt, so BestMapq ties pick the same hits.
- A reverse-strand transfer: bases reverse-complemented once, `ATTRIBUTES_TO_REVERSE_COMPLEMENT` then `ATTRIBUTES_TO_REVERSE` in `TreeSet` order, `makeReadUnmapped` with htsjdk's default sets, and `clip_3prime_end_of_read` moving `alignmentStart` on 0x10.
- Overlap clipping: the soft step on both records with ends taken before either clip, then the hard step on the soft-clipped records, `XB` and `XQ` in sequencing order, `MC` carrying the `H` CIGARs.
- NM, MD and UQ recomputed only on coordinate output; queryname output keeps the aligner's `NM`/`MD`, adds no `UQ`, and drops all three after a clip; `@SQ` tags merged in `HashSet` order (`SN LN AS M5 SP UR`).

---

### Task 1: version 0.40.0, adapter_clip, fixtures

**Files:**
- Create: `crates/core/src/adapter_clip.rs`, `crates/core/src/adapter_clip/tests.rs`
- Create: `tests/concordance/adapter_reads.py`, `tests/concordance/merge_alignment_bams.py`, `tests/data/make_illumina_adapter_fixtures.py`, `tests/data/illumina_adapters/`, `tests/data/make_merge_alignment_fixtures.py`, `tests/data/merge_alignment/`
- Modify: `crates/core/src/lib.rs`; version files as commit `96b0573f` did (infra.md section 3, release step 3), the PDF sizes, the wrappers

**Interfaces (produces):**
```rust
pub const MIN_MATCH_BASES: i32 = 12;
pub const MIN_MATCH_PE_BASES: i32 = 6;
pub const MAX_ERROR_RATE: f64 = 0.1;
pub const MAX_PE_ERROR_RATE: f64 = 0.1;
pub const DEFAULT_ADAPTER_LENGTH: i32 = 30;
pub const DEFAULT_PRUNE_AFTER: i32 = 100;
pub const DEFAULT_NUM_ADAPTERS_TO_KEEP: i32 = 1;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum IlluminaAdapterPair { PairedEnd, Indexed, SingleEnd, NexteraV1, NexteraV2, DualIndexed, Fluidigm, TruseqSmallrna, AlternativeSingleEnd }
impl IlluminaAdapterPair {
    pub const ALL: [Self; 9];                               // enum order of spec section 6
    pub fn name(self) -> &'static str;                      // "PAIRED_END"
    pub fn parse(text: &str) -> Option<Self>;               // case-sensitive
    pub fn five_prime(self) -> &'static str;
    pub fn three_prime(self) -> &'static str;
    pub fn pair(self) -> AdapterPair;
}
#[derive(Clone, Debug)]
pub struct AdapterPair { pub name: String, pub five_prime: Vec<u8>, pub five_prime_read_order: Vec<u8>, pub three_prime: Vec<u8> }
impl AdapterPair {
    pub fn new(name: &str, five_prime: &[u8], three_prime: &[u8]) -> Self;   // read order = reverse complement
    pub fn custom(five_prime: &[u8], three_prime: &[u8]) -> Self;            // "Custom adapter pair"
}
pub fn find_index_of_clip_sequence(read: &[u8], adapter: &[u8], min_match: i32, max_error_rate: f64) -> Option<usize>;
pub fn read_order_bases(record: &RawRecord) -> Vec<u8>;    // reverse complement on 0x10
pub fn trim_single(bases: &[u8], min_match: i32, rate: f64, adapters: &[AdapterPair]) -> Option<(usize, i32)>;   // (pair index, XT)
pub struct PairClip { pub matched: Option<usize>, pub xt1: Option<i32>, pub xt2: Option<i32> }
pub fn trim_pair(read1: &[u8], read2: &[u8], min_match: i32, rate: f64, adapters: &[AdapterPair]) -> PairClip;
pub struct MarkerOptions { pub adapter_length: i32, pub min_match_se: i32, pub min_match_pe: i32, pub max_error_se: f64, pub max_error_pe: f64, pub prune_after: i32, pub keep: i32 }
pub struct AdapterMarker { /* truncated pairs, counts, threshold state */ }
impl AdapterMarker {
    pub fn new(pairs: &[AdapterPair], opts: &MarkerOptions) -> Result<Self>;   // keep <= 0: R11 sentence
    pub fn adapters(&self) -> &[AdapterPair];                                  // truncated and merged, current list
    pub fn mark_single(&mut self, bases: &[u8]) -> Option<i32>;               // final XT (R9)
    pub fn mark_pair(&mut self, read1: &[u8], read2: &[u8]) -> (Option<i32>, Option<i32>);
}
```

Truncation (spec section 7): `trunc(s, L)` takes `min(L, len)` bases, then drops trailing `N`, `n`, `.`. Each pair becomes 3' `trunc(three_prime)`, 5' read order `trunc(five_prime_read_order)`, `five_prime` its reverse complement. A pair equal on (`five_prime`, `three_prime`) to an earlier one merges into it, list order kept.

Pruning, per call whose trim returned pair `p` while `!threshold_reached`:
```
if prune_after < 1: return the XT found
seen[p] += 1          # insertion order recorded at first sight
num_seen += 1
if num_seen >= prune_after:
    h(q) = 31 * string_hash_code(q.five_prime) + string_hash_code(q.three_prime)   # i32 wrapping
    order = java::hash_map_order_by_hash([h(q) for q in seen, insertion order])   # capacity 16, at most 10 pairs
    tree = BTreeMap<Reverse<count>, pair>; for i in order: tree.insert(Reverse(count_i), pair_i)   # equal counts: later overwrites
    kept = first `keep` values of tree
    adapters = kept; threshold_reached = true
    if p not in kept: the XT of this call becomes None (both mates)
```

- [ ] Step 1: link `tests/corpus/out`; `chore: version 0.40.0`, then `chore: PDF golden sizes` (`--features pdf`), then `chore: wrappers regenerated` (`python3 tools/gen_wrappers.py`).
- [ ] Step 2: `adapter_reads.py` (seeded, pysam): 30% of templates get an insert shorter than the read: read 1 (or a single read) ends in its pair's 3' adapter, read 2 in the 5' read-order adapter; every `IlluminaAdapterPair`; offsets 0 to read length; 0 to 2 mismatches; 5% partial adapters under 12 bases; `N` bases; pairs where one end matches.
- [ ] Step 3: `merge_alignment_bams.py` builds per tier under `tests/corpus/out/merge_alignment/<tier>/`, cached by SHA-256 of the tier BAM, the script text, `bwa` version and `picard --version`: `ubam.bam` (Picard RevertSam `SORT_ORDER=queryname`), `adapters.bam` (adapter_reads), `marked.bam` (Picard MarkIlluminaAdapters), `reads.fastq` (Picard SamToFastq `CLIPPING_ATTRIBUTE=XT CLIPPING_ACTION=2 INTERLEAVE=true`), `aligned.bam` (`bwa mem -M -t 4 -K 10000000 -p`, unsorted), `r1.aligned.bam` and `r2.aligned.bam` (each end alone, for R1/R2 cases); t3 without `-p` (R18).
- [ ] Step 4: `make_illumina_adapter_fixtures.py` writes `tests/data/illumina_adapters/`: `single.sam`, `paired.sam` (the probe set of `mia_probe_make.py`), `prune.sam` (12 single reads I P I P I P P P P P P P, 20-base insert), `unsigned.sam` (R10), `ubam.bam` (40 pairs on `ref_100k.fa`, queryname). `make_merge_alignment_fixtures.py` writes `tests/data/merge_alignment/`: `ref.fa` (20 kb) with `.fai` and `.dict`, `ubam.bam` (16 pairs, 4 fragments, XT on 6), `aligned.bam` (bwa, committed), `r1.aligned.bam`, `r2.aligned.bam`, and the hand-built SAMs of infra.md section 4 (HI multi-hits, both and neither primary, EarliestFragment fragments, a MostDistant chimera, 2-indel reads, contaminants, overlapping pairs, `XB`-carrying record, reverse-strand `OQ U2 E2 SQ`, trimmed reads, a dictionary mismatch, a mapped uBAM record). Commit `test: adapter and merge-alignment fixtures`.
- [ ] Step 5: failing tests in `adapter_clip/tests.rs`:
  - `truncated_defaults_merge_indexed_and_dual_indexed`: default list at 30 is 2 pairs; 3' `AGATCGGAAGAGCACACGTCTGAACTCCAG`, 5' read order `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG`; PAIRED_END 3' `AGATCGGAAGAGCGGTTCAGCAGGAATGCC`.
  - `truncation_drops_trailing_no_calls`: FLUIDIGM 3' at 30 is `AGACCAAGTCTCTGCTACCGTA`.
  - `truncation_at_12_merges_pairs`: INDEXED, DUAL_INDEXED, PAIRED_END, SINGLE_END one pair; NEXTERA_V1 and V2 one pair.
  - `single_end_offsets`: 50-base reads, INDEXED 3' at off 0, 10, 20, 30, 37, 38 give XT 1, 11, 21, 31, 38, 39; 39, 40, 45 none; 10-base all-adapter read none, 12-base read 1.
  - `error_rate_truncates_toward_zero`: 3 mismatches in 30 match, 4 do not.
  - `adapter_n_skipped_read_n_mismatches`; `lower_case_bases_match`; `min_match_zero_matches_past_read_end` (XT = length + 1).
  - `pair_offsets`: both at 10, 30, 44 give 11, 31, 45; one-sided 20 gives 21 on both; one-sided 38 gives 39; 39 and 40 none; `pe_diff` gives 31 on both; read 2 of 15 bases: read 1 21, read 2 none.
  - `negative_strand_matched_in_read_order` (flag 157, off 25: 26 on both).
  - `prune_order` on `prune.sam` bases: APT 3, 5, 6, -1 give XT counts 5, 6, 6, 12 and the per-read sets of spec section 7.
  - `prune_tie_goes_to_later_hash_order`: PAIRED_END bucket 8, INDEXED|DUAL_INDEXED bucket 13.
  - `keep_zero_fails`: `numAdaptersToKeep should be positive: 0`.
  - `names_parse_case_sensitively`: `nextera_v1` is None.
  - `adapter_utility_strings_match_enum` (R19).
- [ ] Step 6: implement; `cargo test -p bammetrics-core adapter_clip` all pass; fmt, clippy, `cargo test --workspace`; commit `feat: adapter clipping (ClippingUtility, AdapterMarker)`.

### Task 2: MarkIlluminaAdapters (tool 99), registration, chain step

**Files:**
- Create: `crates/core/src/mark_illumina_adapters.rs`, `crates/cli/tests/mark_illumina_adapters.rs`, `tests/concordance/test_mark_illumina_adapters.py`
- Modify: `crates/core/src/lib.rs`, `registry.rs` (`TOOLS`), `stage.rs` (`STAGES` row), `crates/cli/src/verbs.rs` (`mark-illumina-adapters`, `Files::Bam`, `optional_output`), `crates/cli/src/info/listing.rs` (99), count asserts 98 to 99 in `crates/cli/tests/grammar.rs`, `schemas.rs`, `crates/embed/tests/api.rs`, `crates/cli/tests/chain_positions.rs` (CASES 57, (57, 42)), `crates/core/glossary.tsv` (`clipped_bases`, `read_count` under `MarkIlluminaAdapters`), `crates/core/tests/glossary.rs` (`args()`), `bammetrics.pyi` (both `UPDATE_PYI=1` runs), `bindings/r` (`UPDATE_R=1 cargo test -p bammetrics-core r_functions`), `crates/cli/tests/common/golden_cases.rs` and `golden.rs` (`MARK_ILLUMINA_ADAPTERS_CASES`), `tests/golden/`, `tests/embed/parity_cases.txt`, README row and verb row, `docs/cli.md` `### mark-illumina-adapters`.

**Interfaces:**
- Consumes: T1 `AdapterMarker`, `AdapterPair`, `IlluminaAdapterPair`, `read_order_bases`.
- Produces:
```rust
pub struct Options { pub input: PathBuf, pub output: Option<PathBuf>, pub metrics: PathBuf, pub adapters: Vec<AdapterPair>, pub marker: MarkerOptions }
impl Options { pub fn from_invocation(inv: &Invocation) -> Result<Self>; }   // FIVE/THREE both or neither; keep > 0 (R11)
pub struct Marking { /* AdapterMarker, held first record, histogram, header SO */ }
impl Marking {
    pub fn new(opts: &Options, header: &sam::Header) -> Result<Self>;
    pub fn push(&mut self, rec: RawRecord, out: &mut Vec<RawRecord>) -> Result<()>;   // removes XT, pairs adjacent records, sets XT
    pub fn finish(&mut self, out: &mut Vec<RawRecord>) -> Result<()>;                  // a held paired record: Missing mate pair
    pub fn histogram(&self) -> &BTreeMap<i64, f64>;                                    // key read_length - XT + 1
}
pub fn metrics_output(histogram: &BTreeMap<i64, f64>) -> MetricsOutput;   // histogram_only, Integer; empty: no ## HISTOGRAM
pub fn stage<'t>(inv: &Invocation, frame: &Frame, _temp: &'t TempDir) -> Result<Stage<'t>>;   // Transform, label "adapters"
pub const TOOL: Tool;
```
- Errors (exit 1, Picard's text): `Input file must be sorted by queryname`, `Missing mate pair for paired read: NAME`, `Adjacent reads expected to be mate-pairs have different names: A, B`, `Two reads with same name but not correctly marked as 1st/2nd of pair: NAME`, `THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set.`, `ERROR: 'nextera_v1' is not a valid value for IlluminaAdapterPair.`

- [ ] Step 1: failing tests. Core unit tests in `mark_illumina_adapters.rs`: `xt_removed_then_set`, `pairs_need_queryname_at_first_pair`, `single_end_any_order`, `histogram_counts_each_mate`, `empty_histogram_writes_header_lines_only` (ends `\n\n\n\n` after the time line). `crates/cli/tests/mark_illumina_adapters.rs`: `chained_equals_staged_first_middle_last`, `step_without_metrics_is_refused`, `step_refuses_output_options`, `verb_without_output_writes_metrics_only`, `failed_run_leaves_no_file`. Concordance `test_mark_illumina_adapters.py` (inputs: `tests/data/illumina_adapters/*`, `merge_alignment_bams.py` `adapters.bam` of t1, t2, t3): `test_single_end_probes`, `test_paired_probes`, `test_options` (every `ADAPTERS` value, `ADAPTERS=null`, custom 5'/3' in lower case, `ADAPTER_TRUNCATION_LENGTH` 10, 12 and 1000, `MIN_MATCH_BASES_SE=20 MAX_ERROR_RATE_SE=0`, `MIN_MATCH_BASES_PE=10 MAX_ERROR_RATE_PE=0`, `NUM_ADAPTERS_TO_KEEP` 1 to 3, `PE=true`), `test_pruning` (APT -1, 1, 3, 5, 6, 100), `test_unsigned_array_at_threshold` (R10), `test_metrics_only`, `test_empty_histogram`, `test_errors` (each error above, `NUM_ADAPTERS_TO_KEEP=0`, `METRICS` in a missing directory), `test_xt_tags_equal_on_tiers` (exit criterion: per record XT set equal on t1, t2, t3), `test_tag_order_bytes` (`record_bytes=True`), `test_sam_and_cram_output` (SAM equal; CRAM equal outside the R3 records; BAM of the R3 case equal), `test_chain_step_equals_picard`, `test_values_are_distinct` (3 distinct histogram keys per input).
- [ ] Step 2: implement. Stand-alone run: `record_edit::check_output`, `Out` in `Mode::Rewrite` (presorted writer, `@HD VN:1.6`, no `@PG`), METRICS through the registry writer; with no `OUTPUT` no BAM is opened. Stage row: `kind: StageKind::Streams`, check refuses `OUTPUT`, `COMPRESSION_LEVEL`, `CREATE_INDEX`, `CREATE_MD5_FILE` and wants `--metrics`; the metrics file is a `Products` file claimed by the chain.
- [ ] Step 3: registration (Files list above), golden cases (Picard face default, metrics only, `ADAPTERS=null`, custom pair, APT 6, SAM output, verb with and without `-o`, verb `--format json`, a chain with `--metrics`, 7 errors), `make golden-update`, review the diff.
- [ ] Step 4: gates: fmt, clippy, `cargo test --workspace` all `ok`, `cargo build --release -p bammetrics-cli`, `make golden` both runs `ok`, pytest `test_mark_illumina_adapters.py` 0 failed. Commits `feat: MarkIlluminaAdapters`, `test: MarkIlluminaAdapters against Picard`.

### Task 3: MergeBamAlignment inputs, header, walk, strategies, sink

**Files:**
- Create: `crates/core/src/merge_bam_alignment.rs`, `crates/core/src/merge_bam_alignment/{options.rs,inputs.rs,header.rs,hits.rs,strategy.rs,walk.rs,sink.rs,tests.rs}`
- Modify: `crates/core/src/lib.rs` (`pub mod merge_bam_alignment;`). No `TOOLS` row (R8).

**Interfaces (produces):**
```rust
pub struct Options { /* 33 own options + OUTPUT, spec-walk section 1 */ }
impl Options { pub fn from_invocation(inv: &Invocation) -> Result<Self>; }   // spec-walk section 2 order
pub enum Strategy { BestMapq, EarliestFragment, BestEndMapq, MostDistant }
pub struct HitsForInsert { pub first: Vec<Option<RawRecord>>, pub second: Vec<Option<RawRecord>>, pub supplemental_first: Vec<RawRecord>, pub supplemental_second: Vec<RawRecord> }
impl HitsForInsert { pub fn num_hits(&self) -> usize; pub fn index_of_earliest_primary(&self) -> Option<usize>; pub fn set_primary(&mut self, i: usize); }
pub fn pick_primary(strategy: Strategy, hits: &mut HitsForInsert, random: &mut JavaRandom) -> Result<()>;
pub fn merged_header(ubam: &sam::Header, aligned: &[sam::Header], reference_dict: &sam::Header, opts: &Options) -> Result<(sam::Header, Option<String>)>;   // (header, PG id)
pub trait Transfer {
    fn is_contaminant(&self, hits: &HitsForInsert) -> bool;
    fn fragment(&mut self, unaligned: &mut RawRecord, aligned: &RawRecord, contaminant: bool) -> Result<()>;
    fn pair(&mut self, first: &mut RawRecord, second: &mut RawRecord, first_aligned: Option<&RawRecord>, second_aligned: Option<&RawRecord>, contaminant: bool) -> Result<()>;
    fn supplemental(&mut self, out: &mut RawRecord, aligned: &RawRecord, mate_primary: Option<&RawRecord>, contaminant: bool) -> Result<()>;
}
pub fn walk(ubam: &mut dyn RecordSource, aligned: &mut dyn RecordSource, opts: &Options, random: &mut JavaRandom, transfer: &mut dyn Transfer, sink: &mut dyn FnMut(RawRecord) -> Result<()>) -> Result<Counts>;
pub fn run_with(opts: &Options, transfer: &mut dyn Transfer) -> Result<()>;   // inputs, retry (R14), sink
pub enum Sink { Sorted(RecordSorter), Presorted(Out) }   // coordinate sorts; others write as walked
```

Primary-strategy selection (`pick_primary`, called when `num_hits > 1`; with one hit `HI` is removed and 0x100 cleared, no draw):
```
BestMapq:
    if both ends have no primary, or either end has more than one primary:
        coordinate_by_hit_index(hits)    # stable sort each end by HI, None last; insert None to line up HI;
                                         # matched pairs renumbered HI:i:<index>, unmatched HI removed
    score(i) = combine(mapq(first[i]), mapq(second[i]))   # 255 -> 1, else x100; missing end 0
    best = indices with the highest score
    i = best[random.next_int_bound(best.len())] if best.len() > 1 else best[0]
    hits.set_primary(i)                  # 0x100 cleared on i, set on every other hit
EarliestFragment:
    a paired hit fails: getFragment called for paired read: <SAM>
    earliest first aligned base from the 5' end; ties by higher MAPQ
    i = ties[random.next_int_bound(n)] when n != 1; set_primary(i)
BestEndMapq:
    sort each end by MAPQ descending (compareMapqs: 0 < 255 < 1..254), stable
    for each end: i = random.next_int_bound(len of the tied prefix)   # drawn even when the prefix is 1
    the drawn hit moves to index 0, primary; HI kept as given
    when both ends have more than one hit: shift second by (#first - 1) None entries
MostDistant:
    pairs on one reference ranked by span (max end - min start + 1), ties by combine(mapq)
    i = ties[random.next_int_bound(ties.len())]   # drawn also for 1
    no pair: best MAPQ per end
    chosen moved to the head, primary; then the same None shift as BestEndMapq
```
One `JavaRandom::new(1)` per run, kept across the R14 retry.

- [ ] Step 1: failing tests in `merge_bam_alignment/tests.rs` (synthetic records and headers; `Recording` transfer that logs each call): `validation_order` (the 3 sentences of spec-walk section 2), `aligned_and_read1_are_exclusive`, `jump_size_sets_rf_and_excludes_orientations`, `min_unclipped_negative_fails`, `matching_tags_need_m5_and_ln`, `dictionary_tags_in_hash_set_order` (`SN LN AS M5 SP UR`), `dictionary_names_differ_fails`, `dictionary_length_differs_fails`, `dictionary_value_differs_fails`, `missing_dict_fails`, `program_record_from_options` (`ID VN CL PN`), `program_record_from_single_aligned_pg`, `no_program_record_with_two_aligned_pg`, `program_id_in_ubam_fails`, `max_gaps_counts_elements` (`40M3D27M4D33M` dropped at 1, kept at -1), `hard_clips_softened_with_n_and_q2`, `mixed_paired_group_fails`, `pair_flag_without_end_fails`, `best_mapq_ties_draw_from_random_1` (two tied pairs: picks 1 then 0, HI 0 and 1), `best_mapq_staggered_group` (R1 two hits, R2 one: 3 hits), `earliest_fragment_on_pair_fails`, `best_end_mapq_draws_at_one`, `most_distant_picks_longest_span`, `emission_order` (hit 0 R1, hit 0 R2, hit 1, then supplementals R1, R2), `unmapped_end_written_for_primary_only`, `ubam_pair_errors` (4 sentences), `aligned_behind_retries_sorted`, `retry_continues_random`, `one_trailing_group_dropped`, `two_trailing_groups_fail`, `ubam_pipe_cannot_retry`, `aligned_reads_only_drops_unaligned`, `secondary_dropped_at_sink`, `pg_tag_on_every_ubam_record`, `r1_r2_strip_names_and_interleave`, `coordinate_sink_is_stable`, `duplicate_order_fails_presorted_check`.
- [ ] Step 2: implement per spec-walk sections 1 to 8. Several `ALIGNED_BAM`: `header_merge::HeaderMerger::merge_with` (queryname, `assumeSorted`), `Merger::from_sources`. R1/R2: names lose `/1`, `/2`, merged by `String.compareTo` (UTF-16 units), R1 first on a tie.
- [ ] Step 3: `cargo test -p bammetrics-core merge_bam_alignment` all pass; fmt, clippy, `cargo test --workspace`. Commit `feat: MergeBamAlignment inputs, header and record walk`.

### Task 4: MergeBamAlignment transfer (tool 100), registration, concordance

**Files:**
- Create: `crates/core/src/merge_bam_alignment/{transfer.rs,overlap.rs,contaminant.rs}`, `crates/core/src/cigar_util.rs`, `crates/core/src/sam_pair.rs`, `crates/cli/tests/merge_bam_alignment.rs`, `tests/concordance/test_merge_bam_alignment.py`
- Modify: `clean_sam.rs`, `revert_original_base_qualities_and_add_mate_cigar.rs` (call the moved functions, R17); the registration files of Task 2 for tool 100 (counts 99 to 100); `crates/cli/src/chain/args.rs` (R2 refusal); `chain_positions.rs` REFUSED 43, (57, 43); `crates/core/tests/glossary.rs` (`EXEMPT`); golden `MERGE_BAM_ALIGNMENT_CASES`; README rows; `docs/cli.md` `### merge-bam-alignment`.

**Interfaces:**
- Consumes: T3 `Transfer`, `HitsForInsert`, `run_with`; `set_nm_md_and_uq_tags::{md_and_nm, sum_qualities_of_mismatches, bisulfite_nm}`; `sequence::complement`; `reference::Reference`.
- Produces:
```rust
// cigar_util.rs (htsjdk CigarUtil)
pub fn clip_end_of_read(clip_from: i32, cigar: &[(u32, u8)], op: u8) -> Result<Vec<(u32, u8)>, String>;   // b'S' or b'H'
pub fn soft_clip_end_of_read(clip_from: i32, cigar: &[(u32, u8)]) -> Result<Vec<(u32, u8)>, String>;       // moved
pub fn add_soft_clipped_bases_to_ends(cigar: &[(u32, u8)], negative: bool, three_prime: i32, five_prime: i32) -> Vec<(u32, u8)>;
pub fn clip_3prime_end_of_read(rec: &mut RawRecord, clip_from: i32, hard: bool) -> Result<()>;   // start shift on 0x10, NM/MD/UQ removed, unmapped when nothing aligns
pub fn replace_hard_with_soft_clips(rec: &mut RawRecord) -> Result<()>;
pub fn cigar_maps_no_bases_to_ref(cigar: &[(u32, u8)]) -> bool;
// sam_pair.rs (htsjdk SamPairUtil)
pub fn set_mate_info(rec1: &mut RawRecord, rec2: &mut RawRecord, mate_cigar: bool) -> Result<()>;   // moved
pub fn compute_insert_size(rec1: &RawRecord, rec2: &RawRecord) -> i32;                            // moved
pub fn set_proper_pair_flags(rec1: &mut RawRecord, rec2: &mut RawRecord, orientations: &[record::Orientation]) -> Result<()>;
pub fn set_mate_info_on_supplemental(supp: &mut RawRecord, mate_primary: &RawRecord, mate_cigar: bool) -> Result<()>;
// merge_bam_alignment
pub struct PicardTransfer<'r> { /* options, merged header, aligned contig lengths */ }
impl Transfer for PicardTransfer<'_> { ... }
pub fn make_read_unmapped(rec: &mut RawRecord) -> Result<()>;   // htsjdk default sets: E2 SQ reverse complemented, OQ U2 reversed
pub fn fix_nm_md_uq(rec: &mut RawRecord, contig: &[u8], bisulfite: bool) -> Result<()>;
pub const TOOL: Tool;
```
- Order inside `fragment` and `pair`: spec-transfer sections 3 and 4 (set values, attributes, reverse complement, trims, overhang, `CLIP_ADAPTERS` from uBAM `XT`, no-base unmap, past-end unmap, contaminant block; then overlap clip, `set_mate_info(second, first)`, proper pair unless `ALIGNER_PROPER_PAIR_FLAGS`).

- [ ] Step 1: failing tests. Unit tests in `transfer.rs`, `overlap.rs`, `contaminant.rs`, `cigar_util.rs`, `sam_pair.rs`: `reserved_tags_dropped_unless_retained` (`XS:i:0` kept, `AS` gone under `RETAIN=XS REMOVE=AS`), `remove_overrides_retain`, `aligner_tag_replaces_ubam_tag`, `mapped_ubam_record_fails` (two spaces after the period), `reverse_complement_then_reverse_in_tree_order`, `unknown_tag_type_cannot_reverse`, `trims_add_soft_clips`, `overhang_soft_clipped_at_reference_end`, `clip_adapters_from_xt` (`XT:i:71` turns `29S71M` at 5000, 0x10, into `30S70M` at 5001; `XT:i:41` `59S41M` at 7000 into `60S40M` at 7001; `XT:i:51` on forward `60M` gives `50M10S`, mate `MC:Z:50M10S`), `clip_adapters_false_keeps_xt`, `clip_leaving_no_aligned_base_unmaps`, `overlap_soft_clip_both_ends`, `overlap_hard_clip_moves_bases_to_xb_xq` (`70M30H`, `XB:Z:AGATCGGAAGAGCACACGTCTGAACTCCAG`; reverse mate `30H70M`), `existing_xb_fails`, `one_end_mapped_mate_info` (flags 73 and 133 at `chr1:9001`, `MC:Z:100M`, `MQ:i:60`), `insert_size_signs` (equal 5' gives +1 and -1; p05 +2 and -2), `rf_pair_not_proper_under_fr` (flags 97 and 145), `supplemental_takes_mate_primary` (flag 2145, `60S40M`, `MC:Z:100M`, `MQ:i:60`, TLEN -2), `contaminant_each_strategy` (`OA:Z:chr1,11001,30S40M30S,60,0;`, flag 20 with `MOVE_TO_TAG`, flag 4 with MAPQ 60 and `30S40M30S` under `DO_NOT_CHANGE_INVALID`, `CO:Z:Cross-species contamination`), `one_sided_clip_is_not_contaminant` (`40M60S` at 50), `contaminant_pair_cleared_by_mate_info`, `make_unmapped_uses_default_sets`, `nm_md_uq_on_coordinate_only`, `bisulfite_nm`, `trim_past_read_refused` (R16). `crates/cli/tests/merge_bam_alignment.rs`: `verb_equals_picard_face`, `refused_as_chain_step`, `failed_run_leaves_no_file`, `cram_output_reads_back`. Concordance `test_merge_bam_alignment.py` through `compare_bam("MergeBamAlignment", aligned, ["UNMAPPED_BAM=" + ubam, "R=" + ref], input_key="ALIGNED_BAM", reference=ref)`: `test_default_on_tiers[t1,t2,t3]`; `test_options_on_tiers` (each of `CLIP_ADAPTERS=false`, `IS_BISULFITE_SEQUENCE=true`, `ALIGNED_READS_ONLY=true`, `MAX_INSERTIONS_OR_DELETIONS` -1, 0, 2, `ATTRIBUTES_TO_RETAIN=XS`, `ATTRIBUTES_TO_REMOVE=AS`, `RV`/`RC` lists, `EXPECTED_ORIENTATIONS` FR, RF, TANDEM, `JUMP_SIZE=3000`, `ALIGNER_PROPER_PAIR_FLAGS=true`, `PRIMARY_ALIGNMENT_STRATEGY` BestMapq, BestEndMapq, MostDistant (EarliestFragment on t3, parity failure on t1), `CLIP_OVERLAPPING_READS=false`, `HARD_CLIP_OVERLAPPING_READS=true`, `INCLUDE_SECONDARY_ALIGNMENTS=false`, `ADD_MATE_CIGAR=false`, `UNMAP_CONTAMINANT_READS=true` with `MIN_UNCLIPPED_BASES` 32 and 60 under each `UNMAPPED_READ_STRATEGY`, `MATCHING_DICTIONARY_TAGS=M5,LN,UR`, `ADD_PG_TAG_TO_READS=false`, the three `PG` options with `PG_NAME`, `R1_ALIGNED`/`R2_ALIGNED` split, `PE=false`; each in `SORT_ORDER` coordinate and queryname, plus unsorted, unknown, duplicate once); `test_hand_built` (every fixture of T1 step 4, `READ1_TRIM=5 READ2_TRIM=3` on trimmed reads); `test_retry_on_unsorted_aligned`; `test_errors` (spec-walk section 2 and 5 sentences, the four uBAM pair errors, mapped uBAM, two trailing groups, missing `.dict`); `test_xt_clip_on_tiers`; `test_values_are_distinct` (3 distinct values of flag, CIGAR, MAPQ, TLEN, NM).
- [ ] Step 2: implement per spec-transfer; move the R17 functions; coordinate sink fixes NM, MD, UQ from a forward `Reference` walk by output dictionary index.
- [ ] Step 3: registration, golden cases (Picard face default, queryname, `CLIP_ADAPTERS=false`, `HARD_CLIP_OVERLAPPING_READS=true`, contaminant `MOVE_TO_TAG`, R1/R2 split, PG options, verb, CRAM output, 8 errors), `make golden-update`, review the diff (`CLEAN_SAM_CASES` and `READ_GROUP_CASES` unchanged).
- [ ] Step 4: gates: fmt, clippy, `cargo test --workspace` all `ok`, release build, `make golden` both runs `ok`, pytest `test_merge_bam_alignment.py`, `test_clean_sam.py`, `test_revert_original_base_qualities_and_add_mate_cigar.py` 0 failed. Commits `feat: MergeBamAlignment`, `test: MergeBamAlignment against Picard`.

### Task 5: wrappers, integrations, Python tests

**Files:** `tools/wrappers/verbs.toml` (`[verb.mark-illumina-adapters]` and `[verb.merge-bam-alignment]`, `group = "sort-and-edit"`, `out = ".bam"`, `input_roles` for `METRICS`, `UNMAPPED_BAM`, `ALIGNED_BAM`, `READ1_ALIGNED_BAM`, `READ2_ALIGNED_BAM`, `REFERENCE_SEQUENCE`), regenerated `integrations/` (2 new `.cwl`, galaxy, nextflow, snakemake, wdl, `tools.json`), `tests/harness/test_gen_wrappers.py` (counts), `tests/python/test_mark_illumina_adapters.py`, `tests/python/test_merge_bam_alignment.py`, `tests/python/test_chain.py` (a `step("mark_illumina_adapters", metrics=...)` case).

- [ ] Step 1: failing tests: `test_gen_wrappers.py` counts for 100 tools; Python `test_function_equals_verb` for both tools, `test_metrics_keyword_required`, `test_merge_bam_alignment_takes_unmapped_first` (R21), `test_step_mark_illumina_adapters_equals_staged`, `test_merge_bam_alignment_is_not_a_step` (`UsageError`).
- [ ] Step 2: edit `verbs.toml`, `python3 tools/gen_wrappers.py`, `make wrappers-check` clean.
- [ ] Step 3: gates: `make harness-test`, `make python-test`, `make wheel-check` 0 failed; `cargo test --workspace` `ok`. Commit `chore: wrappers and Python tests for the W23 tools`.

### Task 6: docs, decision rows, release

**Files:** `CLAUDE.md` (a paragraph per tool after the W22 paragraphs; rows for `adapter_clip.rs`, `mark_illumina_adapters.rs`, `merge_bam_alignment.rs` + `merge_bam_alignment/`, `cigar_util.rs`, `sam_pair.rs` in the core table; "100 tools at 0.40.0"; golden record count; chain counts 57/43; `_StepVerb` 72), `README.md`, `docs/cli.md` ("56 of the 98" becomes "57 of the 100"), `docs/chaining.md` (the `adapters` stream), `docs/python.md` (72 names, 30 other tools), `docs/07_full_parity_program.md` (row W23 "0.40.0 (planned 0.41.0)"; D370 R3, then R11, R12, R13, R14, R15, R16, R1 and R2 as chain rows, and every departure the task reports propose), `docs/parity_status.md` (two rows in 2.1 after BamToBfq; W23 out of 4.1; "Waves W24 to W40 (29 Picard tools)"), `docs/04_picard_parity_plan.md` (both tools done), `CHANGELOG.md` 0.40.0, `KNOWN_DIFFERENCES.md`, `ROADMAP.md`, `docs/integrations.md`, `benches/memgate.toml` (R22).

- [ ] Step 1: write the docs from the task reports; every number from the tree (`grep -c` on golden records, `TOOLS.len()`, chain counts).
- [ ] Step 2: `make memgate` fixture tier for the new rows; scale rows not run (R22).
- [ ] Step 3: `grep -rn "0\.39\.0"` outside CHANGELOG history and docs/07 rows returns nothing new; full gates: fmt, clippy, `cargo test --workspace`, `make golden` (both builds), `make harness-test`, `make python-test`, pytest on `test_mark_illumina_adapters.py`, `test_merge_bam_alignment.py`, `test_revert_sam.py`, `test_sam_to_fastq.py`. Commit `docs: W23 adapter clipping and MergeBamAlignment, 0.40.0`.
