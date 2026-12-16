# W26 Haplotype map and fingerprint model Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** bammetrics 0.43.0 adds ConvertHaplotypeDatabaseToVcf (tool 105), LiftOverHaplotypeMap (tool 106) and CheckFingerprint (tool 107, a BAM chain tap with Picard's exit codes). Exit criterion of docs/07 row W26, oracle tier C: a synthetic haplotype map on the foundation corpus reference, synthetic people sampled to VCF and BAM, 100 seeded cases through one JVM, LOD columns equal at 6 digits, the log10 summation order ported.

**Architecture:** `java_math.rs` ports fdlibm `log10` and `pow` (StrictMath, which HotSpot on aarch64 falls back to), held bit for bit to a JVM table. `picard_math.rs` holds Picard's `MathUtil` and `QualityUtil` pieces in Picard's evaluation order. `haplotype_map.rs` + `haplotype_map/{text.rs,vcf_form.rs,write.rs,tests.rs}` reads the text and VCF maps and writes the text map and the VCF; the two map tools are thin files over it. `fingerprint.rs` + `fingerprint/{probabilities.rs,vcf_load.rs,reads.rs,matching.rs,tests.rs}` holds `HaplotypeProbabilities*`, `Fingerprint` (a `TreeMap<HaplotypeBlock, _>` port), the VCF loader, the read sink over `locus.rs` (a third `Setup`) and `calculateMatchResults`. `check_fingerprint.rs` is the tool: options, the two files, the exit codes, the collector. `ToolOutput` gains `status`, so a tap carries Picard's exit code into a chain. Tasks run one after the other in one worktree (R2).

**Tech Stack:** Rust 1.99, edition 2024; Picard 3.5.0 through the queue as oracle; samtools for `sort`, `index`, `view`; pysam for fixtures; pytest concordance; Python 3.12 venv in the worktree (R9).

**Spec:** docs/07_full_parity_program.md row W26, plus `.superpowers/sdd/w26-fingerprint/`: `rulings.md` (R1 to R9), `spec-HaplotypeMap.md` (text map, VCF map, text writer, Convert, LiftOver, the Rust interface, the generator, D427 to D432 proposals), `spec-CheckFingerprint.md` (options, doWork order, VCF loading, read fingerprinting, the match, the files, row order, probes), `infra.md` (reusable code, chain roles, registration places, fixtures, tier C harness, memgate, venv). Probe inputs and Picard outputs are copied to `.superpowers/sdd/w26-fingerprint/probes/map/` (from `/private/tmp/claude-501/w26probe`: `err/`, `verr/`, `good.*`, `lifted.txt`, chains, `ref.fa`) and `probes/fp/` (`scripts/{make.py,run.py,order.py}`, `probe/` with `c1` to `v3`, the BAMs, VCFs and maps). Correction to infra.md section 1: `crates/core/picard_fields.tsv` already holds `picard.analysis.FingerprintingDetailMetrics` (lines 198 to 209) and `FingerprintingSummaryMetrics` (lines 210 to 221); no regeneration (R30).

## Global Constraints

- Version 0.43.0. docs/07 row W26 and docs/parity_status.md row W26 read "0.43.0 (planned 0.44.0)" (R1).
- Registry 104 to 107: ConvertHaplotypeDatabaseToVcf 105 (T2), LiftOverHaplotypeMap 106 (T3), CheckFingerprint 107 (T5) (R12).
- `chain_positions` (61, 43) to (61, 44) in T2, (61, 45) in T3, (62, 45) in T5. `stage::STAGES` stays 20. Python `_StepVerb` 76 to 77 (T5). docs/python.md: 19 transforms, 22 taps.
- Decision rows start at D427 in docs/07.
- Golden records: 1,300 files at 0.42.0, plus `HAPLOTYPE_MAP_CASES` (T2, T3) and `FINGERPRINT_CASES` (T5). `tests/embed/parity_cases.txt` header count 830 plus the new cases whose argv starts with a Picard name or `chain`.
- No new dependency. Every output through `AtomicFile`; a failed run leaves no file (R4, R15).
- Every command runs with `CARGO_TARGET_DIR=/Users/nuin/Projects/bammetrics-w26/target CARGO_PROFILE_DEV_DEBUG=line-tables-only CARGO_PROFILE_TEST_DEBUG=line-tables-only`. `cargo build --release -p bammetrics-cli` right before any golden or concordance run. `tests/corpus/out` is a link to `/Users/nuin/Projects/bammetrics/tests/corpus/out` (made in T1 step 1 when absent).
- Python from `/Users/nuin/Projects/bammetrics-w26/.venv`, made with `python3.12 -m venv .venv && .venv/bin/pip install maturin pytest pysam` (R9). Never the main checkout's `.venv`. `make wheel-check PYTHON=python3.12`.
- Picard harness calls go through the queue (`run_picard.picard_env()` or `picard_lock.held()` around `PicardBatch.java`). Picard scratch output under the session scratchpad or `target/`.
- Commit messages carry no AI reference. No commit to `main`; everything on `w26/fingerprint`.

## Rulings

R1 to R9 are the controller's (`rulings.md`). R10 on decide the open questions of the research notes. Each gives what, why, cost if wrong.

Owner questions (in the PR, not blocking): (1) the tier C gate of R24 lets 2 of 100 cases differ by one unit in a Double's last printed digit; (2) R20 makes a chain exit with a CheckFingerprint tap's Picard status, a new chain behaviour; (3) CheckFingerprint's default `EXIT_CODE_WHEN_NO_VALID_CHECKS` 2 equals the bammetrics usage-error code 2, kept for Picard parity.

- R10 Java math. `java_math.rs` ports JDK 27 `FdLibm.java` `Log10.compute` and `Pow.compute` (StrictMath), fast paths included. `tests/data/JavaMath.java` prints, for 20,000 seeded inputs (the 101 `qual / 10d` exponents, `ll + bump` in [-400, 300], sums in [1, 3], 1 - 1e-16 and the subnormal edge), the bits of `Math.log10` and `Math.pow(10, x)`, once interpreted and once after 200,000 warm-up calls; the table is committed as `crates/core/src/java_math/jvm.tsv` (hex bits). `java_math::tests::jvm_table` requires every value equal bit for bit, both columns. Why: Picard sums these values; a last-ulp difference moves a 6th digit. HotSpot on aarch64 has no `dlog10` or `dpow` stub and calls fdlibm. Cost if wrong: a mismatch in the table stops T1, and the controller sends an Opus fixer; the tier C gate (R24) still tolerates a last-digit flip.
- R11 Picard math order. `picard_math.rs` ports, in Picard's evaluation order: the `QualityUtil` error table `1d / pow(10d, q / 10d)` for q 0 to 100; `setLogLikelihoods` (first max, `x[i] = ll[i] - m`, `s` summed from 0.0 left to right of `pow(10, x[i])`, `ll[i] = x[i] + (-log10(s))`), named `log10_sum_log10` for the `log10(s)` part; `pNormalizeLogProbability` (`bump = 300 - max`, `pow(10, ll[i] + bump)`, divide by the left-to-right total, clamp to `[(1 - MAX_PROB_BELOW_ONE) / 2, MAX_PROB_BELOW_ONE]`); `pNormalizeVector` (sum, divide, same clamp); `multiply`; the evidence sums `log10(sum_i a[i] * (b[i] * prior[i]))` from 0.0; `llSwap + (a + b)`. Every `log10` and `pow` through `java_math`. Rust `f64::log10` and `powf` are banned in `fingerprint/` and `picard_math.rs` (a unit test greps the sources). Why: R6. Cost if wrong: LOD cells off in the 6th digit, which T6 reports.
- R12 Registry order follows the tasks: ConvertHaplotypeDatabaseToVcf 105, LiftOverHaplotypeMap 106, CheckFingerprint 107. Each tool's registration (verb, README row, docs/cli.md entry, glossary entry or `EXEMPT`, concordance module, counts, `chain_positions` row, stubs, R functions, golden cases) lands in the task that adds it. Why: `registration.rs` fails while a tool lacks any of them. Cost if wrong: none; rulings.md lists the three as a set.
- R13 Exceptions. A message Picard or htsjdk throws on purpose prints verbatim (PicardException, IllegalArgumentException, IllegalStateException, SAMException, TribbleException, `NumberFormatException` from `parseInt`/`parseDouble` as `For input string: "x"`, `Duplicate allele added to VariantContext: A`, `Query asks for data past end of contig...`). A JVM crash gets a bammetrics sentence at Picard's point, one decision row each: empty allele field (StringIndexOutOfBoundsException) `Haplotype map record has an empty allele field: <line>`; GENOTYPES or a VCF INPUT without `##contig` (NullPointerException in `checkDictionaryGoodForFingerprinting`) `<path> has no ##contig lines, so its dictionary cannot be checked against the haplotype map`; a base quality above 100 at a SNP locus (ArrayIndexOutOfBoundsException in `QualityUtil`) `Read <name> has base quality <q> at <chrom>:<pos>; Picard's error table stops at 100`; the `.bcf` OUTPUT of Convert (ClassCastException) per R15. Why: R4; a stack trace is no sentence. Cost if wrong: one golden record each.
- R14 VCF-map messages that quote `vc.toString()`: Picard's text up to and including the colon, then the record's `CONTIG:POS` in place of `vc.toString()`; the two without a colon (`(PS)<vc>`, `HET<vc>`) end `... (PS) at CONTIG:POS` and `... HET at CONTIG:POS`. One decision row. Why: the probes show four shapes of `toString` (attribute maps, genotype maps, `*` on the reference allele), not a full grammar. Cost if wrong: six golden error records.
- R15 ConvertHaplotypeDatabaseToVcf. `.bcf` OUTPUT refused before any file: `ConvertHaplotypeDatabaseToVcf writes VCF text: the PS values are Integers under a String header, which BCF cannot hold (Picard fails with a ClassCastException)`. A plain `.vcf` OUTPUT without a `.dict` beside R refused before any file with htsjdk's sentence `A reference dictionary is required for creating Tribble indices on the fly`. A failed run leaves no file (Picard leaves a header-only VCF and its `.idx` after a reference mismatch); the map is read and every SNP checked against R before the writer opens. `CREATE_INDEX` and `CREATE_MD5_FILE` are `Opt::ignored_bool` rows (Picard writes the index always and no `.md5`). `REFERENCE_SEQUENCE` required. `##reference=file://` + `std::path::absolute(R)` (no normalization, no percent encoding; T2 probes one R path with a space and follows Picard if it differs). `assembly=` from R's file name (`b37`/`v37`, `b36`, `hg18`, `hg19`, `hg38`, in that order). The ALT-is-the-reference-base behaviour of `asVcf` is ported (REF = allele2 when allele1 matches). Header contig lines from the map's dictionary, the index dictionary from R's `.dict` (`VcfWriter::create_indexed_by`). Why: R4, controller defaults. Cost if wrong: two golden records.
- R16 LiftOverHaplotypeMap. Exit 101 after OUTPUT is written when a SNP fails to lift; the `WARN Liftover failed for ...` lines are not printed and no note replaces them (D374). OUTPUT ending `.gz` is written as BGZF, which `GZIPInputStream` reads (precedent `interval_ops::write_list`). `SEQUENCE_DICTIONARY` through `update_vcf_sequence_dictionary::extract_dictionary`. Minus-strand lifts keep the alleles. Block and SNP orders per R18. The status travels in `ToolOutput::status` (R20). Why: R4. Cost if wrong: one note line.
- R17 Allele bytes: `(byte) f.charAt(0)`, the low byte of the first UTF-16 unit, signed; then ASCII upper-casing and the byte-sum table of `DiploidGenotype.fromBases`. Since `fromBases(a, a)` must hit the table, every accepted allele byte is one of `A B C D E G T` (upper-cased), so the writer's `(char) byte` sign extension is unreachable and the writer prints the byte as ASCII. Unit test `low_byte_of_wide_char` (`Ł` U+0141 reads as `A`). Why: R4. Cost if wrong: none reachable.
- R18 Java orders (R5). Block list: `anchorToHaplotype.values()`, a `HashMap<String, HaplotypeBlock>` of anchor names through `java::hash_map_order` (later put of a name replaces in place). SNPs of a block: `HashMap<String, Snp>` of names. VCF-map blocks: `HashMap` of `Synthetic_<contig>_<start>` and `PhaseSet_<contig>_<PS>`. Read-group fingerprints: `HashMap<FingerprintIdDetails, Fingerprint>` through `java::hash_map_order_by_hash` with the spec section 8 hash and table growth past 12 (equal keys keep the first key's place and take the later value). VCF samples: `HashMap<String, Fingerprint>` (the chosen sample put first, then `computeIfAbsent` per header sample) through `java::compute_if_absent_order`. `Fingerprint` blocks in `HaplotypeBlock.compareTo` order (chrom `String.compareTo` by UTF-16 unit, start, end, Java int subtraction). JVM checks: probe `splitblock` (map) and `probes/fp` `a.bam`, `b.bam`, `sub/../a.bam` (row order); T5 adds one 20-read-group BAM whose row order is recorded once from Picard. Cost if wrong: row order on many read groups.
- R19 CheckFingerprint options: spec section 1 exactly; `TEST_EXPECTED_SAMPLE_ALIAS` absent (an unknown option, as in Picard 3.5.0). `OUTPUT` is a prefix (`Opt::output`-style value row writing `OUTPUT.fingerprinting_summary_metrics` and `.fingerprinting_detail_metrics`); `SUMMARY_OUTPUT` and `DETAIL_OUTPUT` the alternative pair. Barclay's three sentences print verbatim and exit 2, as every bammetrics usage error; `customCommandLineValidation`'s three sentences print verbatim (exit 2). Fixed values (MAPQ 10, base quality 20, error rate 0.01, pLoH 0) are constants. Common options that change nothing need no row (R3); `REFERENCE_SEQUENCE` reads a CRAM. Cost if wrong: one golden record per sentence.
- R20 Exit codes. `ToolOutput` gains `pub status: u8` (0 in `NONE`, `From<MetricsOutput>` and every literal; 28 literals get `status: 0`). The Picard face, the verb and `registry::run` exit with `status` after the files are written. CheckFingerprint: expected sample not among GENOTYPES samples gives `ToolOutput::NONE` with `status = EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND` (no file, no line); every row with `LOD_EXPECTED_SAMPLE == 0` (zero rows included) writes both files and sets `status = EXIT_CODE_WHEN_NO_VALID_CHECKS`; Picard's ERROR line is not printed. In a chain the tap's `Products` carry the status; the chain's exit code is the largest tap status when no step failed, and the summary says `step N (check-fingerprint): exit S`. Python functions return the rows (none for the not-found case) and raise nothing for a status; `Run.exit_code` carries it. Existing `with_picard_status` tools stay as they are. Why: R7 asks for a tap, and a clinical chain must not hide a no-valid-checks run. Cost if wrong: a chain exit code (owner question 2).
- R21 Reads input. No index is needed or opened: one coordinate pass gives what the index query gives (probe `b.bam` with and without `.bai`). Header `SO:queryname` or `SO:duplicate`: `SamLocusIterator cannot operate on a SAM file that is not coordinate sorted.` (htsjdk's sentence, through `locus::check_sort_order` called with that text). A record out of order under any header (Picard loses reads under `SO` absent or `unsorted`, probe `us.bam`) fails with `locus.rs`'s `record NAME is out of order: the input must be coordinate sorted`; one decision row. A read with no `RG` or an unknown `RG` reaching a SNP locus: `Found read with no readgroup: <name> in file: <INPUT as given>` (STRICT whatever `VALIDATION_STRINGENCY` says). No read at any locus and header not coordinate: Picard's `Couldn't even find one locus ...` sentence. One base per read name per file (`usedReadNames`, never cleared). Why: porting the loss would change `locus.rs`, which the WGS and OxoG tools share. Cost if wrong: an unsorted file in coordinate order still passes; only a truly out-of-order input fails where Picard prints wrong numbers.
- R22 VCF loading (GENOTYPES and a VCF INPUT). Picard opens an index when one exists. bammetrics never opens it: when `.tbi` (beside `.vcf.gz`, `.vcf.bgz`) or `.idx` (beside `.vcf`) exists, records are taken in `TreeSet<Snp>` order, the first record at each SNP's locus whose `subsetVCToMatchSnp` is not null; else every record in file order. One decision row. GL becomes PL through `vcf.rs`'s `gls_to_pls`; a record that throws `IllegalArgumentException` inside `getFingerprintFromVc` is skipped from that point with earlier samples kept. Why: probes `dup.vcf` and `dupi.vcf.gz` differ only by the index. Cost if wrong: a stale index Picard would reject.
- R23 Chain roles. CheckFingerprint is a tap on a BAM stream (one pass suffices); the map and GENOTYPES load at collector build, the dictionary checks and the observed-sample rules run there, the match and both files at finish. The row-order file URI is the chain source as typed (`Path.toUri` of it; standard input as `/dev/stdin`); one decision row. On a variant stream CheckFingerprint is refused (`reads a BAM stream; on a VCF it queries an index`). The map tools take input word `MAP`, added to `chain/args.rs` `not_a_step`'s list; refusals `("ConvertHaplotypeDatabaseToVcf", "convert-haplotype-database-to-vcf", "reads a MAP file")` and `("LiftOverHaplotypeMap", "lift-over-haplotype-map", "reads a MAP file")`. Not a `CollectMultipleMetrics` program, no qc source; `multiple_metrics::OTHER_FILES` gains CheckFingerprint's two extensions for chain names. Cost if wrong: a materialized row replaces the tap.
- R24 Tier C. 100 seeded cases (`CASE_SEEDS = range(1, 101)`) run through one JVM by `PicardBatch.java`, which now takes a fully qualified class when the first field holds a dot (`picard.fingerprint.CheckFingerprint`) and keeps `picard.sam.` the default; `picard_batch(lines, tmp_path)` moves from `test_downsample_sam.py` to `run_picard.py` and both tests import it. Gate: every string and integer cell equal in all 100 cases; every Double cell equal as printed in at least 98 cases; a Double that differs differs by one unit in the last printed digit and the report lists the case, row and column. Exit codes equal in all 100. Why: docs/07 row W26 "LOD columns equal at 6 digits". Cost if wrong: owner question 1.
- R25 Fuzz applies. `fuzz.py` gains `fingerprint_map(spec, fasta)` (one block per 1,500 bases of each spec contig, SNP positions from the SHA-256 of `(contig, block)`, maf from it, allele1 the reference base half the time) and `fingerprint_vcf(spec, fasta)` (sample `S`, genotypes from the same hash); CheckFingerprint is appended to `random_commands` drawing `LOD` 0, 3, 5 and `IGNORE_READ_GROUPS=true`. No draw from the shared rng, so old cache keys stay. A fuzz BAM record without `RG` at a SNP gives both-err, which counts as both-err. A mismatch stops T6 and the controller sends an Opus fixer. Cost if wrong: harness time only.
- R26 Memgate rows: `check-fingerprint fixture`, `check-fingerprint vcf fixture`, `chain check-fingerprint insert-size fixture`, `convert-haplotype-database-to-vcf fixture`, `lift-over-haplotype-map fixture`, plus `check-fingerprint map 100k fixture` (a 100,000-SNP map from `make_fingerprint_fixtures.py --map-only 100000 {out}`). Limits at 8 times the measured peak, at least 64 MiB. No scale row (R8: maps of 10^4 to 10^5 SNPs fit the fixture tier). Cost if wrong: one row's limit.
- R27 Python. `check_fingerprint(input, *, genotypes, haplotype_map, output=None, summary_output=None, detail_output=None, expected_sample_alias=None, observed_sample_alias=None, genotype_lod_threshold=None, ignore_read_groups=None, exit_code_when_expected_sample_not_found=None, exit_code_when_no_valid_checks=None, reference_sequence=None)`; `convert_haplotype_database_to_vcf(input, *, output, reference_sequence)`; `lift_over_haplotype_map(input, *, output, sequence_dictionary, chain)`. All from the registry. The chain step keyword set adds `haplotype_map`, `genotypes`. Cost if wrong: a stub regenerated.
- R28 Verbs. `check-fingerprint` (`Files::Prefix`, flags `--genotypes`/`-G`, `--haplotype-map`/`-H`, `--summary-output`, `--detail-output`, `--expected-sample-alias`, `--observed-sample-alias`, `--genotype-lod-threshold`, `--ignore-read-groups`, the two exit-code flags; `with_input(..., "BAM or VCF")`); `convert-haplotype-database-to-vcf` (`Files::Single`, `writes: "VCF"`, input word `MAP`, `-R` required); `lift-over-haplotype-map` (`Files::Single`, `writes: "MAP"`, input word `MAP`, `--sequence-dictionary`, `--chain`). A clap clash between a tool row and a shared option resolves as D424 did (the tool's row wins). Cost if wrong: one spelling.
- R29 Fixtures. `tests/data/make_fingerprint_fixtures.py` (seeded 2626) writes `tests/data/fingerprint/` on `tests/data/ref_100k.fa` (chr1 100,000; `chr1.dict` as the map dictionary): `map.haplotype_map.txt` (12 blocks, 25 SNPs, anchors empty and named, panels unsorted, one CRLF line, one comment line, trailing tabs), `map.haplotype_map.txt.gz`, `map.vcf` (the VCF form, PS blocks and singletons), `people.vcf` (P0, P1, P2, GT), `people_pl.vcf.gz` + `.tbi` (PL and one GL-only record), `p0.bam` + `.bai` (P0, read groups `rg0` and `rg1` with `PU` `FC1.1.ACGT` and `FC1.2`), `p1.bam` + `.bai` (P1, one read group), `mix.bam` (P0 and P1 at 50/50), `norg.bam` (one read without `RG` over a SNP), `queryname.bam`, `p0.cram` + `.crai`, `rg20.bam` (20 read groups, P0), `lift.chain` and `lift_target.dict` (identity with a 10-base gap, a minus-strand chain to `chrB`), `err/` (the 25 text error maps of `probes/map/err` regenerated on chr1) and `verr/` (the 9 of `probes/map/verr`). Every BAM under 64 KiB. `tests/concordance/fingerprint_inputs.py` writes the tier C corpus of spec-HaplotypeMap section 7 under `tests/corpus/out/fingerprint/` (maps 2601 to 2603, people 2610, cases 1 to 100, lift map 2620 on `liftover_inputs.py`'s `src.fa`), cached by the SHA-256 of the script. Picard's test data is not copied. Once in T1, the generator's probe mode writes the inputs of `probes/fp/scripts/make.py` and `probes/map` and `cmp`s each equal. Cost if wrong: fixture regeneration.
- R30 `picard_fields.tsv` already holds both Fingerprinting classes: no `make picard-fields` run. `glossary.tsv` gains 11 summary and 11 detail rows (T5). The map tools write no metrics file: `EXEMPT` in `crates/core/tests/glossary.rs` with the reason `writes a VCF` and `writes a haplotype map`.
- R31 Dictionary checks. `assertSequenceDictionariesEqual(prefixOnly=true)` between INPUT and GENOTYPES, then INPUT and HAPLOTYPE_MAP, prints Picard's `Dictionary in <INPUT> does not match dictionary in <OTHER>` (paths as given), then `: ` and the cause's message (`Sequences at index 0 don't match: 0/1000/chr2 0/999/chr2`), on one line; one decision row. A null side skips the check. `checkDictionaryGoodForFingerprinting` sentences verbatim. Cost if wrong: two golden records.
- R32 Duplicate `FingerprintIdDetails` (two `@RG` lines equal in PU, LB, SM and file) share one row, the later header line's fingerprint receiving both groups' reads, as `HashMap.put` with an equal key does. T5 probes it once (`rg_twin.bam`, two read groups with equal PU, LB and SM) and pins Picard's rows in a unit test. Cost if wrong: one row on a malformed header.

## Review Focus

- `java_math` bit equality to the JVM table, both columns; no `f64::log10` or `powf` in `fingerprint/` or `picard_math.rs`.
- Map reading: Java `split` drops trailing empties; `trim` only for blank lines and anchors; the byte-sum table (`B`,`B` reads); attachments after the whole file; `Same snp name cannot be used twice<chrom>:<pos>` with no space; block maf from the anchor line.
- Convert: REF/ALT swap when allele1 matches the reference; PS an Integer printed as text; `formatVCFDouble` (`1.000` against `1.00`); records sorted by header contig index; no file on failure.
- LiftOver: anchors recomputed after the lift; split blocks fail with the HashMap-ordered pair; exit 101 after the file.
- Fingerprint: one base per read name per file; `setLogLikelihoods` after every base, "other" bases included; the clamp saturating with depth (`c1` prints equal LL for both read groups); `TreeSet<MatchResults>` picks an empty other-sample fingerprint at LOD 0 (`c2`, `v3`); GT first-wins against PL last-wins; the index-order emulation (R22).
- Exit codes through `ToolOutput::status` on the Picard face, the verb and a chain (R20); expected sample not found writes nothing.
- Tap and stand-alone give equal files; the row order uses the INPUT path as typed.

---

### Task 1: version 0.43.0, Java math, Picard math, the synthetic generator and fixtures

Model: opus.

**Files:**
- Create: `crates/core/src/java_math.rs`, `crates/core/src/java_math/{tests.rs,jvm.tsv}`, `tests/data/JavaMath.java`, `crates/core/src/picard_math.rs`, `tests/data/make_fingerprint_fixtures.py`, `tests/data/fingerprint/` (R29), `tests/concordance/fingerprint_inputs.py`
- Modify: `crates/core/src/lib.rs` (`pub mod java_math; pub mod picard_math;`), `tests/concordance/PicardBatch.java` (R24), `tests/concordance/run_picard.py` (`picard_batch`), `tests/concordance/test_downsample_sam.py` (imports it); version files as commit `67dc6e6c` did (infra.md section 3 release list), PDF golden sizes as `991120ce`, wrappers as `3e92968b`, `tests/golden/qc_report_pdf_clinical_panel.txt` as `2766212f`

**Interfaces (produces):**
```rust
// java_math.rs: StrictMath through JDK 27 FdLibm.java
pub fn log10(x: f64) -> f64;            // Log10.compute
pub fn pow(x: f64, y: f64) -> f64;      // Pow.compute, fast paths included
// picard_math.rs
pub const MAX_PROB_BELOW_ONE: f64 = 0.9999999999999999;
pub fn error_probability(qual: u8) -> Option<f64>;               // QualityUtil table: 1d / pow(10d, q / 10d); None above 100
pub fn log10_sum_log10(x: &[f64; 3]) -> f64;                     // log10(pow(10,x0) + pow(10,x1) + pow(10,x2)), summed from 0.0
pub fn set_log_likelihoods(ll: &mut [f64; 3]);                   // first max m, x = ll - m, ll = x + (-log10_sum_log10(x))
pub fn p_normalize_log_probability(ll: &[f64; 3]) -> [f64; 3];   // bump = 300 - max, clamp
pub fn p_normalize_vector(v: &[f64; 3]) -> [f64; 3];             // sum, divide, clamp
pub fn multiply(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3];
pub fn log10_dot(a: &[f64; 3], b: &[f64; 3]) -> f64;             // log10(sum_i a[i] * b[i]) from 0.0
```
```python
# run_picard.py
def picard_batch(lines, tmp_path):  # tab lines "Class\tARG..." (Class may be fully qualified); returns exit codes, one per line
```

- [ ] Step 1: link `tests/corpus/out` when absent; make `.venv` (R9). `chore: version 0.43.0` (the files of `67dc6e6c`; `tests/harness/test_gen_wrappers.py` pin `=0.43`; `CHANGELOG.md` 0.43.0 heading; docs/07 row W26 "0.43.0 (planned 0.44.0)"); then `chore: PDF golden sizes` (`report_pdf.txt`, `report_pdf_only_letter.txt`, `qc_report_pdf_clinical_panel.txt` after `cargo build --release -p bammetrics-cli --features pdf`); then `chore: wrappers regenerated`. Gate: `cargo test --workspace` ok, `make golden` both runs ok.
- [ ] Step 2: `tests/data/JavaMath.java` (seed and count as arguments, the input classes of R10, two passes); run it once with the JVM the `picard` wrapper uses (`/opt/homebrew/opt/openjdk/bin/java tests/data/JavaMath.java 2626 20000 > crates/core/src/java_math/jvm.tsv`). Failing tests in `java_math/tests.rs`: `jvm_table` (every row, `log10` and `pow` columns, interpreted and warm, bit equal), `log10_special_values` (`log10(0)` `-inf`, `log10(-1)` NaN, `log10(1)` `+0`, `log10(10)` exactly 1), `pow_special_values` (`pow(10, 0)` 1, `pow(10, -0.0)` 1, `pow(0, -1)` `+inf`, `pow(NaN, 0)` 1, `pow(10, 2)` 100), `quality_table` (`error_probability(30)` bits equal the table's `1/pow(10, 3)`, `error_probability(101)` None). Failing tests in `picard_math.rs` `tests`: `set_log_likelihoods_keeps_first_max`, `normalize_clamps` (`p_normalize_log_probability(&[0.0, -400.0, -400.0])` gives `[MAX_PROB_BELOW_ONE, (1 - MAX)/2, (1 - MAX)/2]`), `vector_sums_left_to_right`, `no_rust_log10_in_fingerprint` (scans `picard_math.rs` and `fingerprint/` for `.log10(` and `.powf(`).
- [ ] Step 3: implement both modules. Gate: `cargo test -p bammetrics-core java_math picard_math` all pass. A table mismatch: stop, report the count and first rows (R10). Commit `feat: StrictMath log10 and pow, Picard's probability math`.
- [ ] Step 4: `PicardBatch.java` takes `fields[0]` as a class name when it holds a dot, else `"picard.sam." + fields[0]`. `picard_batch` moves to `run_picard.py` (the lock, `JAVA`, `PICARD_JAR` defaults as in `test_downsample_sam.py:38`); `test_downsample_sam.py` imports it. `make harness-test` ok; `pytest tests/concordance/test_downsample_sam.py -k batch` (one seed) 0 failed.
- [ ] Step 5: `make_fingerprint_fixtures.py` (R29). Probe mode `--probes DIR` writes the inputs of `probes/fp/scripts/make.py` (`in.sam`, `norg.sam`, `qn.sam`, `us.sam`, `map.txt`, `genotypes.vcf`, `swap.vcf`, `dup.vcf`, `nocontig.vcf`, `badmap.txt`, `badg.vcf`) and of `probes/map` (`good.txt`, the `err/` and `verr/` files, `split.chain`, `both.chain`, `idA.chain`); `cmp` each against the probe copy once (all equal; a difference is fixed in the generator). Normal mode writes `tests/data/fingerprint/`; `--map-only N OUT` writes an N-SNP map on `ref_100k.fa` (R26). `fingerprint_inputs.py` implements spec-HaplotypeMap section 7 (`MAP_SEEDS = (2601, 2602, 2603)`, `PEOPLE_SEED = 2610`, `CASE_SEEDS = range(1, 101)`, lift map 2620) with functions `maps(out)`, `people(out, map_name)`, `case(out, seed) -> Case` (fields `map`, `bam`, `genotypes`, `args`, `expected_person`, `sequenced`), `map_tool_cases(out)`, `error_maps(out)`. `tests/harness/test_fingerprint_inputs.py`: `same_seed_same_bytes` (two runs of `case(out, 7)` equal), `people_follow_blocks` (inside a block every SNP's genotype follows the two haplotype draws), `twins_equal` (P10 equals P00 at every site), `case_mix` (over seeds 1 to 100: 50 same, 10 twin, 30 other, 10 mix; maps 20/60/20).
- [ ] Step 6: gates: `make harness-test` 0 failed; `cargo test --workspace` ok. Commits `test: PicardBatch takes fully qualified classes`, `test: fingerprint fixtures and the tier C generator`.

### Task 2: the haplotype map and ConvertHaplotypeDatabaseToVcf (tool 105)

Model: opus.

**Files:**
- Create: `crates/core/src/haplotype_map.rs`, `crates/core/src/haplotype_map/{text.rs,vcf_form.rs,write.rs,tests.rs}`, `crates/core/src/convert_haplotype_database_to_vcf.rs`, `crates/cli/tests/haplotype_map.rs`, `tests/concordance/test_convert_haplotype_database_to_vcf.py`
- Modify: `crates/core/src/lib.rs`, `registry.rs` (`TOOLS` row 105), `crates/cli/src/verbs.rs`, `crates/cli/src/chain/args.rs` (`MAP` input word, R23), `crates/cli/src/info/listing.rs` (105), `crates/cli/tests/grammar.rs` (a `Case`, `classes.len()` 105), `crates/cli/tests/schemas.rs` (105), `crates/embed/tests/api.rs` (`tools_lists_105`), `crates/cli/tests/chain_positions.rs` (REFUSED row, (61, 44)), `crates/core/tests/glossary.rs` (`EXEMPT`, R30), `bammetrics.pyi` (`UPDATE_PYI=1` core), `bindings/r` (`UPDATE_R=1 cargo test -p bammetrics-core r_functions`), `crates/cli/tests/common/golden_cases.rs` (`HAPLOTYPE_MAP_CASES` in `all()`), `crates/cli/tests/golden.rs` (`documented_haplotype_map_commands_on_the_fixtures`), `tests/golden/`, `tests/embed/parity_cases.txt`, README row, `docs/cli.md` `### convert-haplotype-database-to-vcf`

**Interfaces:**
- Consumes: T1 `java::parse_integer`, `java::parse_double`, `java::trim`, `java::string_hash_code`, `java::hash_map_order`; `sam_text::clean_header_line` at `Silent` (as `interval_ops::IntervalList::parse`); `gzip::GzipReader`; `vcf::VcfReader`; `vcf_writer::{VcfHeader, VcfWriter, VcfOptions}` with `create_indexed_by`; `vcf::encode::format_vcf_double`; `reference::Reference`; `metrics_file::format_double`; `sam_text::header_text(header, false)`; `cleanup::AtomicFile`; `bgzf` writer of `interval_ops::write_list`.
- Produces:
```rust
// haplotype_map.rs
pub enum DiploidGenotype { AA, AC, AG, AT, CC, CG, CT, GG, GT, TT }
impl DiploidGenotype { pub fn from_bases(a: u8, b: u8, raw: &str) -> Result<Self>;   // byte-sum table; "Unknown genotype string [<raw>], any pair of ACTG case insensitive is acceptable"
    pub fn name(self) -> &'static str; pub fn is_het(self) -> bool; }
pub struct Snp { pub name: String, pub chrom: String, pub pos: i32, pub allele1: u8, pub allele2: u8, pub maf: f64,
    pub panels: Vec<String>, pub genotypes: [DiploidGenotype; 3] }
impl Snp { pub fn new(name: String, chrom: String, pos: i32, a1: u8, a2: u8, maf: f64, panels: Vec<String>) -> Result<Self>;
    pub fn compare(&self, other: &Snp) -> Ordering;            // chrom String.compareTo (UTF-16), pos
    pub fn alleles_text(&self) -> String; }                    // allele1 + lower(allele2), "Ga"
pub struct HaplotypeBlock { pub maf: f64, pub freqs: [f64; 3], pub chrom: String, pub start: i32, pub end: i32,
    pub first_snp: usize, snps: Vec<Snp> /* insertion order */, by_name: HashMap<String, usize> }
impl HaplotypeBlock { pub fn new(maf: f64) -> Self;            // freqs [(1-m)*(1-m), (1-m)*m*2, m*m] in that order
    pub fn add_snp(&mut self, snp: Snp) -> Result<()>;          // chromosome check; a repeated name replaces
    pub fn snps_in_name_order(&self) -> Vec<&Snp>;              // Java HashMap<String, Snp> order
    pub fn snps_sorted(&self) -> Vec<&Snp>;                     // TreeSet<Snp>
    pub fn compare(&self, other: &HaplotypeBlock) -> Ordering; } // chrom String order, start, end (int subtraction)
pub struct HaplotypeMap { pub header: sam::Header, pub blocks: Vec<HaplotypeBlock> /* Java HashMap order */ }
impl HaplotypeMap {
    pub fn read(path: &Path) -> Result<Self>;                   // .vcf, .vcf.gz, .bcf (case-sensitive) to vcf_form, else text
    pub fn new(header: sam::Header) -> Self;
    pub fn add_haplotype(&mut self, block: HaplotypeBlock) -> Result<()>;   // "Same snp name cannot be used twice<chrom>:<pos>", contig-not-in-header sentence
    pub fn haplotype_at(&self, chrom: &str, pos: i32) -> Option<usize>;
    pub fn snp_at(&self, chrom: &str, pos: i32) -> Option<(usize, usize)>;
    pub fn all_snps_sorted(&self) -> Vec<(usize, usize)>;      // TreeSet<Snp>
    pub fn intervals(&self) -> Vec<(usize, i32)>;               // @SQ index, pos; sorted, uniqued
    pub fn active_dictionary(&self) -> &[sam::header::Sequence]; // prefix up to the highest @SQ index with a SNP
    pub fn write_text(&self, path: &Path) -> Result<()>;       // write.rs, spec section 3; .gz as BGZF (R16)
    pub fn write_vcf(&self, path: &Path, reference: &Path, opts: VcfOptions) -> Result<()>; }  // spec section 4
// convert_haplotype_database_to_vcf.rs
pub const TOOL: Tool;   // collector: None; ToolOutput::NONE (the VCF is written by the tool, as build_bam_index.rs)
```

- [ ] Step 1: failing tests in `haplotype_map/tests.rs`, each against the probe's Picard output in `probes/map` (copied as literals):
  - `good_map_reads` (`good.txt`: blocks, SNPs, anchors, panels, maf); `gz_map_reads`; `crlf_and_comment_mid`; `trailing_tabs_six_fields`; `header_only_empty_map`.
  - `blocks_in_java_order` (`splitblock.txt` order); `anchor_later_in_file`; `dupname_replaces`; `dupname_block_replaces`; `bb_reads_as_ac_sum`; `long_allele_first_char`; `low_byte_of_wide_char` (R17).
  - Errors, one test per `err/` file with Picard's sentence: `noheader` (`Haplotype map file must contain header: <abs>`), `badheader` (`For input string: "abc"`), `five`, `nine` (`Invalid haplotype map record contains 5 fields: ...`), `badpos`, `postab` (`For input string: " 10"`), `emptyallele` (R13 sentence), `badmaf`, `nn` (`Unknown genotype string [NN], ...`), `noanchor`, `crosschrom`, `duplocus` (`Same snp name cannot be used twicechrA:10`), `nocontig`, `spaces`.
  - VCF form: `vcf_sites_only_singletons`, `vcf_ps_blocks` (`psblocks.vcf`: one block of two), `vcf_swapped_genotype` (major = ALT, maf = 1 - AF), `vcf_errors` (`verr/`: `nocontig`, `twosamples`, `multi`, `indel`, `noaf`, `phasednops`, `phasedhom` with R14 sentences; `vcf.bgz` falls to the text reader and fails `must contain header`).
  - Writer: `write_text_equals_lifted_header_form` (a map built from `good.txt` written under `new.dict`, compared with the shape of `lifted.txt`: `@HD\tVN:1.6`, `@SQ` attributes kept, the fixed column line, anchors empty on the first SNP, panels sorted, maf `0.123457`, `0.000012`, `0`, `-0.5`, `?` from `qmaf.txt`).
  - Convert: `vcf_equals_good` (`good.txt` against `good.vcf`: header lines and records byte equal), `vcf_gz_equals_good_gz` (records; `.tbi` read back), `ref_allele_goes_to_alt` (`chrA 10 rs1 T A AF=0.700`), `af_formats` (`0.700`, `0.995`, `1.000`, `1.00`, `0.00`, `NaN`, `Infinity`), `roundtrip_af_one` (`roundtrip.vcf`), `assembly_from_name` (`ref_hg19.fa` link gives `assembly=hg19`), `reference_line_unnormalized` (`err/../ref.fa`), `refmismatch_fails_without_file`, `past_contig_end_fails_without_file`, `aa_duplicate_allele_fails`, `bcf_refused_before_any_file` (R15), `no_dict_plain_vcf_refused` (`nd/o.vcf`), `no_fai_problem_writing` (`Problem writing haplotype map to <O>`).
  `crates/cli/tests/haplotype_map.rs`: `convert_verb_equals_picard_face`, `convert_failed_run_leaves_no_file`, `convert_refused_as_chain_step` (`reads a MAP file`).
  Concordance `test_convert_haplotype_database_to_vcf.py` (`compare_vcf("ConvertHaplotypeDatabaseToVcf", ...)` with `R=`, header lines compared too apart from `##reference`, which both sides must print as `file://` + the absolute path given): `test_fixture_map`, `test_generated_maps` (2601 to 2603, `.txt`, `.txt.gz`, VCF form; outputs `.vcf` and `.vcf.gz`), `test_soft_masked` (`ref_masked.fa`), `test_assembly_names`, `test_relative_reference`, `test_reference_with_space` (R15 probe), `test_errors` (every `err/` and `verr/` map: both fail, sentence equal or the R13/R14 sentence, bammetrics leaves no file), `test_index_files` (`.idx` and `.tbi` exist on both sides).
- [ ] Step 2: implement spec-HaplotypeMap sections 1 to 4 and R13 to R15, R17, R18.
- [ ] Step 3: registration (R12, R23, R28, R30); golden `HAPLOTYPE_MAP_CASES` (Convert part): `picard_convert_haplotype_database_to_vcf` (`map.haplotype_map.txt`, `R=ref_100k.fa`, `O=OUT/map.vcf`), `picard_convert_haplotype_database_to_vcf_gz`, `verb_convert_haplotype_database_to_vcf`, `picard_convert_from_vcf_map` (`map.vcf`), errors `error_convert_no_header`, `error_convert_duplicate_locus`, `error_convert_ref_mismatch`, `error_convert_bcf`, `error_convert_vcf_map_indel`, `error_chain_convert_haplotype_database_to_vcf`. `make golden-update`; review the diff (`verb_tools*.txt` change with the listing).
- [ ] Step 4: gates: fmt, clippy, `cargo test --workspace` ok, release build, `make golden` both runs ok, pytest `test_convert_haplotype_database_to_vcf.py` 0 failed. Commits `feat: the haplotype map and ConvertHaplotypeDatabaseToVcf`, `test: ConvertHaplotypeDatabaseToVcf against Picard`.

### Task 3: LiftOverHaplotypeMap (tool 106)

Model: opus.

**Files:**
- Create: `crates/core/src/lift_over_haplotype_map.rs`, `tests/concordance/test_lift_over_haplotype_map.py`
- Modify: `crates/core/src/lib.rs`, `metric.rs` (`ToolOutput::status`, R20; the 28 literals), `crates/cli/src/lib.rs` and `verbs.rs` (exit with `status`), `crates/core/src/registry.rs` (`TOOLS` 106; `registry::run` returns `status`), the registration files of Task 2 for tool 106 (counts 105 to 106, `tools_lists_106`, REFUSED row, (61, 45), `EXEMPT`), `HAPLOTYPE_MAP_CASES` (LiftOver part), `crates/cli/tests/haplotype_map.rs`, README row, `docs/cli.md` `### lift-over-haplotype-map`

**Interfaces:**
- Consumes: T2 `HaplotypeMap`, `HaplotypeBlock`, `Snp`, `write_text`; `liftover::{ChainSet, Query}`, `liftover::lift::Lifter` (`lift(&q, 0.95)`); `update_vcf_sequence_dictionary::extract_dictionary`; `ChainSet::validate_to_sequences`.
- Produces:
```rust
// metric.rs
pub struct ToolOutput { pub main: Option<MetricsOutput>, pub extra: Vec<(PathBuf, MetricsOutput)>, pub status: u8 }
// lift_over_haplotype_map.rs
pub struct Lifted { pub map: HaplotypeMap, pub failed: usize }
pub fn lift(map: &HaplotypeMap, chains: &ChainSet, dictionary: Vec<sam::header::Sequence>) -> Result<Lifted>;
    // per block in map order, SNPs in name order; failures counted; add_haplotype per block
pub const TOOL: Tool;   // ToolOutput { status: 101 when failed > 0, .. }; OUTPUT written first
```

- [ ] Step 1: failing tests (in `lift_over_haplotype_map.rs` `tests` and `crates/cli/tests/haplotype_map.rs`): `lifted_equals_probe` (`good.txt` + `split.chain`-form chain and `new.dict` give `lifted.txt` byte for byte and status 101), `minus_strand_keeps_alleles` (rs7 `A G` at `chrC:81`), `anchor_recomputed` (rs7 anchors rs6), `split_block_fails_in_name_order` (`Snp chromosome chrB does not agree with chromosome of existing snp(s): chrC`), `two_lifts_one_locus_fails`, `chain_target_missing` (`Sequence x1 from chain file is not found in sequence dictionary.`), `bad_chain_message` (`Last block from end != chain from end for chain 1`), `sd_as_fasta_and_vcf`, `vcf_map_input` (`fromvcf.txt`), `gz_output_reads_back` (BGZF, R16), `all_lifted_exits_0`, `lift_verb_equals_picard_face` (exit 101 on both), `lift_failed_run_leaves_no_file`, `lift_refused_as_chain_step`, `status_reaches_exit_code` (a verb run with a failure exits 101 and writes OUTPUT). Concordance `test_lift_over_haplotype_map.py` (whole-file comparison of OUTPUT, decompressed for `.gz`, and the exit code): `test_probe_chains`, `test_lift_map` (2620 on `liftover_inputs.py`: identity, gap, minus strand, two-chain overlap at s2:501-600, chain to t9 missing), `test_sd_forms` (`.dict`, FASTA, VCF), `test_gz_output`, `test_errors` (split block, duplicate locus, missing target, bad chain: both fail, bammetrics leaves no file).
- [ ] Step 2: add `ToolOutput::status` (R20) with every literal; implement spec-HaplotypeMap section 5 and R16.
- [ ] Step 3: registration; golden `HAPLOTYPE_MAP_CASES` (LiftOver part): `picard_lift_over_haplotype_map` (fixture map, `lift.chain`, `SD=lift_target.dict`, exit 101), `picard_lift_over_haplotype_map_all_lifted` (exit 0), `verb_lift_over_haplotype_map`, `picard_lift_over_haplotype_map_gz`, errors `error_lift_split_block`, `error_lift_missing_target`, `error_chain_lift_over_haplotype_map`. `make golden-update`; every earlier record unchanged apart from the listing.
- [ ] Step 4: gates: fmt, clippy, `cargo test --workspace` ok, release build, `make golden` both runs ok, pytest `test_lift_over_haplotype_map.py`, `test_convert_haplotype_database_to_vcf.py`, `test_compare_metrics.py` 0 failed. Commits `feat: LiftOverHaplotypeMap and the exit status of a tool`, `test: LiftOverHaplotypeMap against Picard`.

### Task 4: the fingerprint model

Model: opus.

**Files:**
- Create: `crates/core/src/fingerprint.rs`, `crates/core/src/fingerprint/{probabilities.rs,vcf_load.rs,reads.rs,matching.rs,tests.rs}`
- Modify: `crates/core/src/lib.rs`, `crates/core/src/locus.rs` (`Setup::Fingerprint`; `check_sort_order` takes the refusal text). No `TOOLS` row.

**Interfaces:**
- Consumes: T1 `java_math`, `picard_math`; T2 `HaplotypeMap`, `HaplotypeBlock`, `Snp`, `DiploidGenotype`; `locus::{Engine, Classic, Mask, Sink}`; `vcf::{VcfReader, Genotype, Dictionary}`; `levels::read_groups`; `create_sequence_dictionary::file_uri`; `java::{string_hash_code, hash_map_order_by_hash, compute_if_absent_order}`.
- Produces:
```rust
// fingerprint/probabilities.rs
pub enum Probs {
    FromSequence { ll: [f64; 3], obs1: u32, obs2: u32, other: u32 },     // UsingLogLikelihoods
    FromGenotypeLikelihoods { ll: [f64; 3], snp: usize },                  // representative: block.first_snp
    FromGenotype { p: [f64; 3], snp: usize },                              // representative: its record's SNP
}
impl Probs {
    pub fn add_base(&mut self, snp: &Snp, base: u8, qual: u8) -> Result<()>;   // spec section 4 formula, then set_log_likelihoods
    pub fn add_pl(&mut self, snp: &Snp, alleles: [u8; 2], pl: &[i32]) -> Result<()>;   // PL / -10.0, swapped order [v2, v1, v0]
    pub fn likelihoods(&self) -> [f64; 3];
    pub fn posterior(&self, prior: &[f64; 3]) -> [f64; 3];
    pub fn most_likely(&self, snp: &Snp, prior: &[f64; 3]) -> DiploidGenotype;   // ties to the higher index
    pub fn lod_most_probable(&self, prior: &[f64; 3]) -> f64;
    pub fn has_evidence(&self) -> bool;
    pub fn shifted(&self, prior: &[f64; 3]) -> f64;                               // log10(sum L[i] * prior[i])
    pub fn shifted_given_other(&self, other: &Probs, prior: &[f64; 3]) -> f64;
    pub fn merge(&mut self, other: &Probs);                                       // ll sum then set_log_likelihoods; obs add
}
// fingerprint.rs
pub struct Fingerprint { pub sample: Option<String>, pub blocks: BTreeMap<BlockKey, Probs> }   // BlockKey orders as HaplotypeBlock.compare
pub struct IdDetails { pub platform_unit: Option<String>, pub run_barcode: String, pub run_lane: i32, pub molecular_barcode: String,
    pub library: Option<String>, pub file: String, pub sample: Option<String> }
impl IdDetails { pub fn from_read_group(rg: &ReadGroupInfo, file_uri: &str) -> Self; pub fn java_hash(&self) -> i32; }
// fingerprint/vcf_load.rs
pub fn load_vcf(path: &Path, map: &HaplotypeMap, sample: Option<&str>) -> Result<Vec<(String, Fingerprint)>>;   // R22, Java HashMap order
pub fn check_dictionary(dict: Option<&vcf::Dictionary>, map: &HaplotypeMap, path: &Path) -> Result<()>;      // R13, R31
// fingerprint/reads.rs
pub struct ReadSink { /* map, per-RG fingerprints in insertion order, used names, input text */ }
impl locus::Sink for ReadSink { /* spec section 4 per RecordAndOffset */ }
pub fn fingerprint_reads(header: &sam::Header, map: &HaplotypeMap, input_text: &str) -> Result<Engine<Classic, ReadSink>>;
impl ReadSink { pub fn finish(self) -> Result<Vec<(IdDetails, Fingerprint)>>; }   // Java HashMap order of IdDetails (R18, R32)
// fingerprint/matching.rs
pub struct LocusResult { pub snp: usize, pub expected: DiploidGenotype, pub observed: DiploidGenotype, pub lod: f64, pub obs_a: u32, pub obs_b: u32 }
pub struct MatchResults { pub sample: String, pub ll_expected: f64, pub ll_random: f64, pub lod: f64, pub loci: Vec<LocusResult> }
pub fn calculate_match(observed: &Fingerprint, expected: &Fingerprint, map: &HaplotypeMap) -> MatchResults;
pub fn best_match(observed: &Fingerprint, expected: &[(String, Fingerprint)], map: &HaplotypeMap) -> MatchResults;   // TreeSet first(): LOD desc, then sample
```

- [ ] Step 1: failing tests in `fingerprint/tests.rs`, values from `probes/fp/probe/` as literals:
  - `c1_rows` (`in.bam`, `map.txt`, `genotypes.vcf`: summary `FC1.2 S1 -0.873601 -1.743682 0.870081 2 2 2 0 0 0` then `FC1.1.ACGT ...`, detail `rs3 Ac chr10 200 AC AC 6.494937 2 2`, `rs1 Ga chr2 100 AG AG 13.524987 4 4`, `12.994239 5 4`, `30.648841 10 10`, in that order); `c2_empty_other_sample_wins` (two zero rows); `c3_negative_lod` (`-2.995832`, `-2.990073`, HOM_AS_HET 2); `c4_ignore_read_groups` (one row, LOD 0.870081, rs1 OBS 14/14 LOD 44.240775); `v1_vcf_input` (two rows, second all zero, detail LOD `2.69897`, `2.933053`); `v3_vcf_mismatch`; `dup_last_pl_wins` (`dup.vcf` and the no-index `dupn.vcf.gz`) and `dupi_first_record_with_index` (R22); `gl_to_pl` (`-3.04,-0.01,-2.56` gives `30,0,26`); `ca`, `cb`, `cb2`, `cad`, `q2`, `q7` rows equal their probe files.
  - `one_base_per_read_name` (read `shared` counts at rs1 only), `other_base_renormalizes`, `clamp_saturates_with_depth`, `gt_first_wins_pl_replaces`, `mixed_genotype_is_het`, `filtered_and_multiallelic_subset`, `non_ref_swapped`, `ploidy_three_skips_record`.
  - Orders: `row_order_follows_file_uri` (`a.bam`, `b.bam`, `sub/../a.bam` as `order.py` predicts and the probes show), `block_order_tree_map` (chr10 before chr2), `id_details_hash` (spec section 8 formula against `order.py` values).
  - Errors: `queryname_refused` (`SamLocusIterator cannot operate on a SAM file that is not coordinate sorted.`), `unsorted_out_of_order_refused` (`us.bam`, R21), `no_read_group` (`Found read with no readgroup: r4 in file: norg.bam`), `nocontig_vcf_sentence` (R13), `dictionary_smaller`, `dictionary_prefix_differs`, `quality_above_100` (R13).
- [ ] Step 2: implement spec-CheckFingerprint sections 3 to 6 and R11, R13, R18, R21, R22. `Setup::Fingerprint`: secondary, supplementary and duplicate records skipped, unmapped skipped, MAPQ below 10 skipped, non-PF kept, stop at the first record with no reference, uncovered loci emitted, a base kept when the record has no qualities or quality at least 20, `M`/`=`/`X` blocks only, `RG` decoded for the sink.
- [ ] Step 3: `cargo test -p bammetrics-core fingerprint` all pass; fmt, clippy, `cargo test --workspace` ok (WGS and OxoG golden unchanged). Commit `feat: the fingerprint model`.

### Task 5: CheckFingerprint (tool 107), registration, chain tap, exit codes

Model: opus.

**Files:**
- Create: `crates/core/src/check_fingerprint.rs`, `crates/cli/tests/check_fingerprint.rs`, `tests/concordance/test_check_fingerprint.py`, `tests/data/fingerprint/rg_twin.bam` (R32, through the generator)
- Modify: `crates/core/src/lib.rs`, `registry.rs` (`TOOLS` 107), `tap_options.rs` (a row), `multiple_metrics.rs` (`OTHER_FILES`, R23), `crates/core/src/stage.rs` and `crates/cli/src/chain/run.rs` (tap status, R20), `crates/cli/src/chain/prepare.rs` (`file_kind`: `SUMMARY_OUTPUT`, `DETAIL_OUTPUT` as metrics; the step claims `--haplotype-map` and `--genotypes` as inputs), `crates/cli/src/chain/prepare/variant.rs` (refusal on a VCF stream), the registration files for tool 107 (counts 106 to 107, `tools_lists_107`, `chain_positions` `case("CheckFingerprint", "check-fingerprint", "tests/data/fingerprint/p0.bam", &["--genotypes", "tests/data/fingerprint/people.vcf", "--haplotype-map", "tests/data/fingerprint/map.haplotype_map.txt"], Out::Prefix)`, (62, 45)), `crates/core/glossary.tsv` (22 rows), `crates/core/tests/glossary.rs` (`args()`), `bammetrics.pyi` (both `UPDATE_PYI=1` runs; `_StepVerb` 77), `bindings/r`, `FINGERPRINT_CASES`, README row, `docs/cli.md` `### check-fingerprint`

**Interfaces:**
- Consumes: T4 everything; T3 `ToolOutput::status`; `pass::boxed`; `vcf::VcfReader::samples`; `metric::MetricsOutput::from_rows`.
- Produces:
```rust
pub struct Options { pub input: String, pub summary: PathBuf, pub detail: PathBuf, pub genotypes: PathBuf, pub map: PathBuf,
    pub expected: Option<String>, pub observed: Option<String>, pub lod_threshold: f64, pub ignore_read_groups: bool,
    pub exit_not_found: u8, pub exit_no_valid: u8, pub reference: Option<PathBuf> }
impl Options { pub fn from_invocation(inv: &Invocation) -> Result<Self>; }   // barclay and customCommandLineValidation sentences (R19)
pub struct SummaryRow { /* 11 columns */ }   // picard.analysis.FingerprintingSummaryMetrics
pub struct DetailRow { /* 11 columns */ }    // picard.analysis.FingerprintingDetailMetrics
pub fn rows(results: &[(Option<String>, MatchResults)], expected: &str, map: &HaplotypeMap, threshold: f64) -> (Vec<SummaryRow>, Vec<DetailRow>);
pub fn output(summary: Vec<SummaryRow>, detail: Vec<DetailRow>, opts: &Options) -> ToolOutput;   // status 0 or exit_no_valid; empty files as Picard (three empty lines, no class line)
pub fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn Collector>>;      // map, GENOTYPES header, dictionary checks, observed sample; NotFound gives NONE + exit_not_found at finish
pub const TOOL: Tool;   // collector: Some(collector); run: VCF INPUT by name (not .bam/.sam/.cram), else read_whole
```

- [ ] Step 1: failing tests. `crates/cli/tests/check_fingerprint.rs`: `verb_equals_picard_face`, `summary_and_detail_outputs` (`S=` and `D=` equal the prefix files), `tap_equals_stand_alone` (`chain p0.bam + check-fingerprint ...`), `tap_with_insert_size`, `tap_refuses_queryname_stream` (after `sort-sam --sort-order queryname`), `refused_on_vcf_stream` (R23), `not_found_exit_1_no_file`, `not_found_custom_code` (`EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND=7` exits 7), `no_valid_checks_exit_2_with_files`, `chain_exit_carries_status` (R20), `barclay_sentences` (three), `validation_sentences` (three), `test_expected_sample_alias_unknown`, `cram_needs_reference`, `cram_equals_bam` (`p0.cram R=ref_100k.fa`), `failed_run_leaves_no_file`, `rg20_row_order` (Picard's order recorded once in step 2), `rg_twin_rows` (R32). Concordance `test_check_fingerprint.py` (`compare_outputs` with `O=` as a prefix and the exit code; Picard via the queue): `test_fixtures` (each BAM and VCF INPUT of `tests/data/fingerprint` against `people.vcf` and `people_pl.vcf.gz`), `test_probe_cases` (every case of `probes/fp/scripts/run.py` regenerated by the T1 probe mode), `test_options` (`LOD` 0, 3, 5, 20; `IGNORE_READ_GROUPS`; `EXPECTED_SAMPLE_ALIAS` P0, P1, absent; `OBSERVED_SAMPLE_ALIAS` on a VCF INPUT; the two exit codes), `test_vcf_map` (`map.vcf` as `H`), `test_gz_map`, `test_relative_input_path` (`sub/../p0.bam`), `test_cram`, `test_errors` (spec section 10 error rows and R13, R21, R31: both fail, sentences equal or the R sentence, bammetrics leaves no file), `test_chain_tap_equals_picard`, `test_values_are_distinct` (3 distinct values per summary and detail column over the inputs).
- [ ] Step 2: one Picard run each on `rg20.bam` and `rg_twin.bam` (queue); record the rows as literals. Implement spec-CheckFingerprint sections 1, 2, 5, 7, 8 and R19, R20, R23, R31, R32. The tap's status reaches `Products`, the chain's exit and the summary line.
- [ ] Step 3: registration; golden `FINGERPRINT_CASES`: `picard_check_fingerprint` (`p0.bam`, `G=people.vcf`, `H=map.haplotype_map.txt`, `O=OUT/p0`), `verb_check_fingerprint`, `verb_check_fingerprint_json` (`--format picard,json`), `picard_check_fingerprint_summary_detail`, `picard_check_fingerprint_pl` (`people_pl.vcf.gz`), `picard_check_fingerprint_ignore_rg`, `picard_check_fingerprint_lod_20`, `picard_check_fingerprint_vcf_input` (`OBSERVED_SAMPLE_ALIAS=P1`), `picard_check_fingerprint_swap` (`p1.bam` against `EXPECTED_SAMPLE_ALIAS=P0`), `picard_check_fingerprint_vcf_map`, `picard_check_fingerprint_no_valid_checks` (exit 2, files), `picard_check_fingerprint_not_found` (exit 1, no file), `picard_check_fingerprint_cram`, `chain_check_fingerprint_insert_size`, `plan_chain_check_fingerprint` (`--dry-run`), errors `error_check_fingerprint_no_read_group`, `error_check_fingerprint_queryname`, `error_check_fingerprint_output_and_summary`, `error_check_fingerprint_no_output`, `error_check_fingerprint_observed_with_bam`, `error_check_fingerprint_ignore_rg_with_vcf`, `error_check_fingerprint_dictionary`, `error_check_fingerprint_nocontig_vcf`, `error_chain_check_fingerprint_vcf_stream`. `make golden-update`; review the diff.
- [ ] Step 4: gates: fmt, clippy, `cargo test --workspace` ok, release build, `make golden` both runs ok, pytest `test_check_fingerprint.py`, `test_lift_over_haplotype_map.py`, `test_convert_haplotype_database_to_vcf.py`, `test_compare_metrics.py` 0 failed. Commits `feat: CheckFingerprint`, `test: CheckFingerprint against Picard`.

### Task 6: tier C harness, fuzz, memgate, wrappers, Python tests

Model: sonnet.

**Files:** `tests/concordance/test_check_fingerprint_tier_c.py`, `tests/concordance/compare.py` (`compare_metrics_tier_c`), `tests/concordance/fuzz.py`, `tests/harness/test_fuzz_spec.py`, `tests/concordance/test_regressions.py`, `benches/memgate.toml`, `tests/harness/test_memgate.py` (names list), `docs/benchmarks.md`, `tools/wrappers/verbs.toml`, regenerated `integrations/` (`tools.json`, cwl, nextflow, snakemake, wdl, galaxy), `tests/harness/test_gen_wrappers.py` (107 tools), `tests/python/test_check_fingerprint.py`, `tests/python/test_haplotype_map_tools.py`, `tests/python/test_chain.py`.

**Interfaces:**
```python
# compare.py
def compare_metrics_tier_c(picard_path, ours_path, key_columns):
    # strings and integers equal; Doubles equal as printed or one unit apart in the last printed digit
    # returns TierC(exact_cells, near_cells: list[(row, column, picard, ours)])
# test_check_fingerprint_tier_c.py
CASE_SEEDS = range(1, 101)
def run_cases(out, tmp_path):  # every case through picard_batch (picard.fingerprint.CheckFingerprint) and target/release/bammetrics
```

- [ ] Step 1: failing tests: `test_check_fingerprint_tier_c.py::test_hundred_cases` (R24 gate: exit codes equal in 100, strings and integers equal in 100, Doubles exact in at least 98, near cells listed), `test_map_tool_cases` (Convert and LiftOver on `map_tool_cases(out)`, whole files, one JVM batch), `test_case_coverage` (every option value of the case table appears; at least 10 cases exit 2 and at least 40 match with LOD above 5). `test_fuzz_spec.py`: `fingerprint_map_draws_nothing` (rng state equal before and after), `fingerprint_map_contigs_in_dictionary`, `fingerprint_vcf_one_record_per_snp`.
- [ ] Step 2: run the tier C module. A case beyond the gate: stop, report seed, row, column and both values; the controller sends an Opus fixer.
- [ ] Step 3: fuzz (R25): `make fuzz SEED=1 N=200 JOBS=8`. Record agree, both-err and mismatch counts per tool. Gate: 0 mismatches; `pytest tests/concordance/test_regressions.py` 0 failed. Commit `test: tier C CheckFingerprint and the fuzz join`.
- [ ] Step 4: memgate rows of R26; run each three times, set limits; names in `tests/harness/test_memgate.py`; `make memgate` fixture tier passes; `docs/benchmarks.md` "Memory gate" rows. Commit `chore: memgate rows for the W26 tools`.
- [ ] Step 5: failing tests: `test_gen_wrappers.py` counts for 107 tools; Python `test_function_equals_verb` for the three tools, `test_check_fingerprint_rows_and_files`, `test_not_found_returns_no_rows` (R20), `test_lift_over_status_101_writes_file`, `test_step_check_fingerprint_equals_staged`, `test_map_tools_refused_as_steps`. Then `verbs.toml` (`[verb.check-fingerprint]` group `metrics`, prefix outputs `.fingerprinting_summary_metrics`, `.fingerprinting_detail_metrics`; `[verb.convert-haplotype-database-to-vcf]` `out = ".vcf"`, `with_reference`; `[verb.lift-over-haplotype-map]` `out = ".haplotype_map.txt"`), `python3 tools/gen_wrappers.py`, `integrations/tools.json` from `target/release/bammetrics tools --format json`, `python3 tools/gen_wrappers.py --check-listing target/release/bammetrics`.
- [ ] Step 6: gates: `make harness-test`, `make python-test`, `make wheel-check PYTHON=python3.12` 0 failed; `cargo test --workspace` ok. Commit `chore: wrappers and Python tests for the W26 tools`.

### Task 7: docs, decision rows, release

Model: sonnet.

**Files:** `CLAUDE.md` (a paragraph per tool after the W25 paragraphs; core table rows for `java_math.rs`, `picard_math.rs`, `haplotype_map.rs` + `haplotype_map/`, `fingerprint.rs` + `fingerprint/`, `check_fingerprint.rs`, `convert_haplotype_database_to_vcf.rs`, `lift_over_haplotype_map.rs`; `ToolOutput::status` on the `metric.rs` row; `Setup::Fingerprint` on the `locus.rs` row; "107 tools at 0.43.0"; golden record count; chain counts 62/45; `_StepVerb` 77), `README.md` (62 of 107 steps, three rows), `docs/cli.md` ("61 of the 104" becomes "62 of the 107"), `docs/chaining.md` (section 42: the CheckFingerprint tap, its status in the chain exit, the URI of the source, the two refusals), `docs/python.md` (77 names, 19 transforms, 22 taps, "The 30 other tools" becomes "The 32 other tools" with "21 read no BAM"), `docs/07_full_parity_program.md` (row W26 "0.43.0 (planned 0.44.0)"; decision rows below), `docs/parity_status.md` (three rows in 2.1, W26 out of 4.1, release state 0.43.0, golden count), `docs/04_picard_parity_plan.md`, `CHANGELOG.md` 0.43.0, `KNOWN_DIFFERENCES.md` (R13, R14, R15 no file, R16 no WARN lines, R19 exit 2 usage, R21 out-of-order refusal, R22 index emulation, R23 source URI, R31 cause appended), `ROADMAP.md`, `docs/integrations.md` (106 of 107 wrapped; CWL file count as generated), `docs/benchmarks.md` (from T6). `picard_fields.tsv`: no change (R30); state so in the PR.

Decision rows: D427 R10 StrictMath port held to a JVM table; D428 R11 Picard's probability order and the clamp; D429 R13 empty allele sentence; D430 R13 VCF without `##contig` sentence; D431 R13 base quality above 100 sentence; D432 R14 `vc.toString()` replaced by `CONTIG:POS`; D433 R15 Convert leaves no file; D434 R15 `.bcf` OUTPUT refused; D435 R15 `.vcf` without `.dict` refused before any file; D436 R16 LiftOver exit 101, no WARN lines, `.gz` as BGZF; D437 R18 block, SNP, read-group and sample orders through `java.rs`; D438 R20 `ToolOutput::status` and the chain exit; D439 R21 out-of-order records refused under any header; D440 R22 index presence decides the record order, no index opened; D441 R23 the chain source as the row-order URI; D442 R23 CheckFingerprint refused on a VCF stream; D443 R31 the dictionary cause on the same line; D444 R24 tier C gate (98 of 100 exact as printed); then every departure the task reports propose.

- [ ] Step 1: write the docs from the task reports; every number from the tree (`ls tests/golden | wc -l`, `TOOLS.len()`, chain counts, `grep -c . tests/embed/parity_cases.txt`).
- [ ] Step 2: `grep -rn "0\.42\.0"` outside CHANGELOG history and docs/07 rows returns nothing new; regenerate PDF golden sizes and wrappers if step 1 moved them.
- [ ] Step 3: full gates: fmt, clippy, `cargo test --workspace`, `make golden` (both builds), `make harness-test`, `make python-test`, pytest on `test_check_fingerprint.py`, `test_check_fingerprint_tier_c.py`, `test_convert_haplotype_database_to_vcf.py`, `test_lift_over_haplotype_map.py`, `test_regressions.py`. Commit `docs: W26 haplotype map and fingerprint model, 0.43.0`. The PR body states the tier C counts (exact and near cells), the `make fuzz SEED=1 N=200` counts and the owner questions.
