//! The planner of docs/07 section 2.4: what each barrier of a chain holds
//! in memory and writes to the temporary directory, estimated before the
//! first read, and the free-space refusal.
//!
//! Each barrier reads its input once and then hands the stream on:
//! * `sort-sam` holds its records ([`Next::Records`]). It keeps at most
//!   `--sort-memory` bytes and spills the rest as sorted runs. So do
//!   `reorder-sam` (one sort), `fix-mate-information`, the reverting
//!   step, `simple-mark-duplicates-with-mate-cigar` and
//!   `umi-aware-mark-duplicates-with-mate-cigar` (two sorts each).
//! * `mark-duplicates` reads its input twice. It replays the source when it
//!   reads the source itself. Behind another transform it writes a spool of
//!   its input and replays that. A pipe source in front of it is copied to
//!   the temporary directory first.
//!
//! The record count comes from the source's size. Every constant below was
//! measured (docs/chaining.md section 11); none is a guess.
//!
//! [`Next::Records`]: bammetrics_core::stage::Next::Records

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use bammetrics_core::mark_duplicates::{self, SortOrder};
use bammetrics_core::sam_sort::ITEM_BYTES;
use bammetrics_core::sam_text::Stringency;
use bammetrics_core::stage::{self, WriteFormat};
use bammetrics_core::vcf::sort::SORT_BYTES;
use bammetrics_core::{cram, java_parallel_sort, pass, sort_vcf};

use super::prepare::{Chain, Planned, Role};
use super::{Spec, VERB, usage};
use crate::error::VerbError;

/// Compressed bytes per record, for the record count of a file that is
/// not read: 10,339,495,604 bytes over 150,538,907 records (the HG002
/// exome BAM) and 15,797,182,294 bytes over 768.6 million records (the
/// NA12878 genome CRAM), both in docs/benchmarks.md.
const BAM_BYTES_PER_RECORD: u64 = 69;
const CRAM_BYTES_PER_RECORD: u64 = 21;
/// Bytes of SAM text per record: 2,289,237,081 bytes over 5,270,660
/// records (chromosomes 20 and 21 of that exome, as `view-sam` prints
/// them). Also what `write x.sam` writes per record.
const SAM_BYTES_PER_RECORD: u64 = 434;
/// Bytes of FASTQ text per record (a read of about 150 bases: name, bases,
/// `+`, qualities, four line ends), and of a gzip FASTQ. Starting values,
/// not measured: they size a `fastq-to-sam` sort.
const FASTQ_BYTES_PER_RECORD: u64 = 350;
const FASTQ_GZIP_BYTES_PER_RECORD: u64 = 90;
/// Bytes of one record in memory: 2,951,869,900 inflated bytes over
/// 8,445,233 records of chromosomes 20 to 22 of that exome (349.5).
const RECORD_BYTES: u64 = 350;
/// Resident memory per byte a sort counts against `--sort-memory`, in
/// quarters: 4,390 MB resident for the 3,526 MB a sort of those 8,445,233
/// records held in memory (1.25).
const RESIDENT_QUARTERS: u64 = 5;
/// Resident memory of a chain beside its barriers: 425 MB resident at
/// `--sort-memory 256M`, less 1.25 times the 268 MB the sort held.
pub(super) const BASE_MEMORY: u64 = 100 << 20;
/// Bytes per record a sorted run or a spool takes at BGZF level 3, by the
/// order of the records in it, over those 8,445,233 records: queryname
/// runs 871,834,880 and 877,285,505, a queryname spool 879,914,157 (104.2);
/// coordinate runs 616,683,279 from coordinate input and 639,427,369 from
/// queryname input (75.7). The larger of each.
const SPILL_BYTES_QUERYNAME: u64 = 105;
const SPILL_BYTES_COORDINATE: u64 = 76;
/// BAM bytes per record `write` makes at level 5: 856,813,333 (queryname)
/// and 584,011,111 (coordinate) over those records.
const BAM_OUT_QUERYNAME: u64 = 102;
const BAM_OUT_COORDINATE: u64 = 70;
/// CRAM bytes per record `write x.cram` makes. Coordinate order: 5,464,644,737
/// bytes over the 150,538,907 records of the whole exome (36.3), and 69% of
/// the BAM on the foundation corpus and on the exome slice, which is 48.3 of
/// `BAM_OUT_COORDINATE`'s 70. The larger, so the estimate errs high. Any
/// other order was not measured at scale and takes the BAM's, which errs
/// high (a queryname CRAM was 32% to 67% of its BAM on three corpus files).
const CRAM_OUT_QUERYNAME: u64 = BAM_OUT_QUERYNAME;
const CRAM_OUT_COORDINATE: u64 = 49;
/// Peak bytes in `TMP_DIR` per record of a `MarkDuplicates` run that
/// spills: 46 on that BAM (6.5 GiB), 59 on that CRAM (42.1 GiB). The
/// larger one, so the estimate errs high.
const MARKDUP_SPILL_PER_RECORD: u64 = 59;
/// Resident bytes of `MarkDuplicates` per record it holds (at most
/// `MAX_RECORDS_IN_RAM`) beside the base: 646 MiB with 4,000,000 held on
/// the 8,445,233 records, 800 MiB on the 150,538,907 of the exome.
const MARKDUP_MEMORY_PER_RECORD: u64 = 200;
/// Runs one merge reads at once (`spill.rs`): more cost a further level.
const MERGE_FAN_IN: u64 = 64;

/// Bytes of VCF text per record: 690,332,199 bytes over the 10,000,000
/// records of the `sort-vcf-10m` memgate input (three samples, 69.0).
const VCF_TEXT_PER_RECORD: u64 = 69;
/// Text bytes per byte of a gzip VCF: that input is 186,604,702 bytes
/// through `bgzip` (3.70), rounded up so the estimate errs high.
const VCF_TEXT_PER_COMPRESSED: u64 = 4;
/// Bytes of sorted runs per 100 bytes of VCF text: the runs of `sort-vcf`
/// on that input peaked at 357,048,320 bytes (51.7 per 100, sampled every
/// 0.5 s), rounded up.
const VCF_SPILL_PER_100_TEXT: u64 = 55;

/// `--sort-memory` when none is given: 2 GiB (docs/07 section 2.1).
pub const DEFAULT_SORT_MEMORY: u64 = 2 << 30;

/// Bytes of `--sort-memory` a sort step leaves for what is resident beside
/// its records: the merge of up to 64 runs (a 256 KiB reader and two BGZF
/// blocks each, 24 MiB), a spool writer and the batches in flight.
const SORT_FIXED_RESERVE: u64 = 64 << 20;

/// The bytes the sort step at `index` of `chain` holds before it spills:
/// `--sort-memory` less [`SORT_FIXED_RESERVE`] and less the read ends of the
/// largest `mark-duplicates` step after it. The allocator keeps the pages of
/// the sort's records resident after the sort seals, so that step's lists
/// come on top of them: on chromosomes 1 to 5 of the HG002 exome at
/// `--sort-memory 2G` the chain peaked at 2,826 MiB while the sort held its
/// full 2 GiB (docs/benchmarks.md). At least a quarter of `--sort-memory`.
pub fn sort_budget(chain: &Chain, index: usize) -> u64 {
    let after = chain
        .steps
        .iter()
        .skip(index + 1)
        .filter(|step| {
            step.role == Role::Transform
                && step.tool.map(|tool| tool.name) == Some(mark_duplicates::TOOL.name)
        })
        .map(|step| {
            let records_in_ram = picard_value(step, "MAX_RECORDS_IN_RAM")
                .and_then(|n| n.parse::<usize>().ok())
                .unwrap_or(mark_duplicates::DEFAULT_RECORDS_IN_RAM);
            mark_duplicates::held_bytes(records_in_ram) as u64
        })
        .max()
        .unwrap_or(0);
    chain
        .sort_memory
        .saturating_sub(SORT_FIXED_RESERVE.saturating_add(after))
        .max(chain.sort_memory / 4)
}

/// Why a text is no byte count.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BytesError {
    /// Zero, or text that is no count.
    Invalid,
    /// A count past `u64::MAX` bytes.
    TooLarge,
}

/// A byte count as `--sort-memory` takes it: digits, then an optional K, M,
/// G or T (1024 based) with an optional `B` or `iB`, any case. Zero and
/// other text are [`BytesError::Invalid`], a count past `u64::MAX`
/// [`BytesError::TooLarge`].
pub fn bytes_or_why(text: &str) -> Result<u64, BytesError> {
    let text = text.trim();
    let digits = text
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(text.len());
    let (number, unit) = text.split_at(digits);
    let unit = unit.trim().to_ascii_uppercase();
    let unit = unit
        .strip_suffix("IB")
        .or_else(|| unit.strip_suffix('B'))
        .unwrap_or(&unit);
    let shift = match unit {
        "" => 0,
        "K" => 10,
        "M" => 20,
        "G" => 30,
        "T" => 40,
        _ => return Err(BytesError::Invalid),
    };
    if number.is_empty() {
        return Err(BytesError::Invalid);
    }
    // Digits that overflow u64 overflow the byte count too.
    let number: u64 = number.parse().map_err(|_| BytesError::TooLarge)?;
    match number.checked_mul(1 << shift) {
        None => Err(BytesError::TooLarge),
        Some(0) => Err(BytesError::Invalid),
        Some(bytes) => Ok(bytes),
    }
}

/// `--sort-memory`, parsed. Exit 2 for text that is no byte count, and for
/// a count past `u64::MAX` bytes, the maximum.
pub(super) fn sort_memory(spec: &Spec) -> Result<u64, VerbError> {
    let Some(text) = &spec.sort_memory else {
        return Ok(DEFAULT_SORT_MEMORY);
    };
    bytes_or_why(text).map_err(|why| {
        let error = match why {
            BytesError::Invalid => usage(format!("--sort-memory {text:?}: expected bytes above 0")),
            BytesError::TooLarge => usage(format!(
                "--sort-memory {text:?}: more than the maximum of {} bytes (16 EiB)",
                u64::MAX
            )),
        };
        error
            .from("--sort-memory")
            .hint("a number of bytes, or one with K, M, G or T: 512M, 2G, 2GiB")
    })
}

/// `--validation-stringency`, parsed.
pub(super) fn stringency(spec: &Spec) -> Result<Stringency, VerbError> {
    let Some(text) = &spec.stringency else {
        return Ok(Stringency::Strict);
    };
    Stringency::parse(text).ok_or_else(|| {
        usage(format!(
            "--validation-stringency {text}: expected STRICT, LENIENT or SILENT"
        ))
        .from("--validation-stringency")
    })
}

/// What the plan knows about the source without reading a record.
pub struct Source {
    /// `BAM`, `CRAM` or `SAM`.
    pub kind: &'static str,
    /// The size of a regular file.
    pub bytes: Option<u64>,
    /// The header's sort order, for a regular file.
    pub order: Option<SortOrder>,
    /// True for a VCF in gzip members (plain gzip or BGZF), told by its
    /// first two bytes.
    pub compressed: bool,
}

impl Source {
    /// The source of `chain`: its header is read, no record. A pipe is
    /// not opened.
    pub fn of(chain: &Chain) -> Result<Self, VerbError> {
        if chain.stream == bammetrics_core::stage::Kind::Variants {
            // A VCF is told by its text; only `sort-vcf` and
            // `liftover-vcf` hold its records, and their estimate needs the
            // size and the compression.
            return Ok(Self {
                kind: "VCF",
                bytes: std::fs::metadata(&chain.source_path).ok().map(|m| m.len()),
                order: None,
                compressed: is_gzip(&chain.source_path),
            });
        }
        if chain.fastq {
            // `FASTQ` and `FASTQ2` of step 1, by their sizes.
            let bytes = std::iter::once(chain.source_path.as_path())
                .chain(
                    chain.steps[0]
                        .argv
                        .iter()
                        .filter_map(|arg| arg.strip_prefix("FASTQ2="))
                        .map(Path::new),
                )
                .map(|path| std::fs::metadata(path).ok().map(|m| m.len()))
                .sum::<Option<u64>>();
            return Ok(Self {
                kind: "FASTQ",
                bytes,
                order: None,
                compressed: is_gzip(&chain.source_path),
            });
        }
        if !chain.replayable() {
            return Ok(Self {
                kind: "BAM, CRAM or SAM",
                bytes: None,
                order: None,
                compressed: false,
            });
        }
        let header = pass::read_header_at(&chain.source_path, chain.stringency)
            .map_err(|e| VerbError::input(VERB, e.to_string()).from("BAM"))?;
        Ok(Self {
            kind: if cram::is_cram(&chain.source_path) {
                "CRAM"
            } else if cram::is_sam(&chain.source_path) {
                "SAM"
            } else {
                "BAM"
            },
            bytes: std::fs::metadata(&chain.source_path).ok().map(|m| m.len()),
            order: Some(SortOrder::of(&header)),
            compressed: false,
        })
    }

    /// Bytes of VCF text the source holds: its size, or for gzip members
    /// its size times [`VCF_TEXT_PER_COMPRESSED`].
    fn vcf_text(&self) -> Option<u64> {
        let factor = if self.compressed {
            VCF_TEXT_PER_COMPRESSED
        } else {
            1
        };
        self.bytes.map(|bytes| bytes.saturating_mul(factor))
    }

    /// The records of the source, estimated from its size. A BAM whose
    /// header says `queryname` takes the bytes per record of a queryname
    /// BAM: the same records compress to 102 bytes each in that order and
    /// to 69 to 70 in coordinate order. With 69 the 2,870,148,655-byte
    /// queryname slice of docs/benchmarks.md ("Sort barrier") counted 41.6
    /// million records for its 29.3 million, and the sort spill estimate was
    /// 51 percent over the bytes spilled.
    pub fn records(&self) -> Option<u64> {
        if self.kind == "VCF" {
            return self.vcf_text().map(|text| text / VCF_TEXT_PER_RECORD);
        }
        let per_record = match (self.kind, self.order) {
            ("FASTQ", _) if self.compressed => FASTQ_GZIP_BYTES_PER_RECORD,
            ("FASTQ", _) => FASTQ_BYTES_PER_RECORD,
            ("CRAM", _) => CRAM_BYTES_PER_RECORD,
            ("SAM", _) => SAM_BYTES_PER_RECORD,
            (_, Some(SortOrder::Queryname)) => BAM_OUT_QUERYNAME,
            _ => BAM_BYTES_PER_RECORD,
        };
        self.bytes.map(|bytes| bytes / per_record)
    }
}

/// How a barrier hands its stream on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum How {
    /// It holds the records, in memory or in sorted runs (`sort-sam`).
    Holds,
    /// It reads the source file a second time.
    Replays,
    /// It reads a copy of a piped source, made before the first read.
    SpoolsSource,
    /// It writes its input to a spool and reads that a second time.
    Spools,
    /// A materialized tool that writes a BAM: its input goes to a file
    /// (unless it is the source file), the tool writes its BAM to another,
    /// and that BAM is the next segment's stream.
    Materializes,
}

/// One barrier, estimated.
pub struct Barrier {
    /// The step's number.
    pub number: usize,
    pub verb: &'static str,
    pub how: How,
    /// The order its records take (a sort), or the order of its input.
    pub order: Option<SortOrder>,
    /// Records it holds before it spills: `MAX_RECORDS_IN_RAM`, or `None`
    /// for a sort bounded by `--sort-memory` alone.
    pub records_in_ram: Option<u64>,
    /// Bytes of sorted runs or spilled read ends in the temporary
    /// directory; `None` when the record count is unknown.
    pub spill: Option<u64>,
    /// Bytes of its spool (or of the copy of a piped source).
    pub spool: Option<u64>,
    /// Resident memory while it reads its input, the base included.
    pub memory: Option<u64>,
}

/// A materialized tool that writes no BAM: the file of its stream.
pub struct Materialized {
    /// The step's number.
    pub number: usize,
    pub verb: &'static str,
    /// True when it reads the source file itself: nothing is copied.
    pub direct: bool,
    /// Bytes of its copy in the temporary directory; `None` when the
    /// record count is unknown.
    pub copy: Option<u64>,
}

/// The estimate of a chain, before the first read.
pub struct Estimate {
    pub source: Source,
    pub records: Option<u64>,
    pub barriers: Vec<Barrier>,
    /// The materialized steps that write no BAM.
    pub materialized: Vec<Materialized>,
    /// Every file written by `write`, with its estimated bytes.
    pub outputs: Vec<(PathBuf, u64)>,
}

impl Estimate {
    /// Bytes in the temporary directory at most: every spill and spool,
    /// as if they were all held at once. `None` when one is unknown.
    pub fn temp(&self) -> Option<u64> {
        let copies: Option<u64> = self.materialized.iter().map(|m| m.copy).sum();
        let barriers: Option<u64> = self
            .barriers
            .iter()
            .map(|b| Some(b.spill?.saturating_add(b.spool?)))
            .sum();
        Some(barriers?.saturating_add(copies?))
    }

    /// The largest resident memory over the barriers; the base without
    /// one. `None` when the record count is unknown.
    pub fn memory(&self) -> Option<u64> {
        self.barriers
            .iter()
            .map(|b| b.memory)
            .try_fold(BASE_MEMORY, |most, m| m.map(|m| most.max(m)))
    }
}

/// `RevertOriginalBaseQualitiesAndAddMateCigar`: a step that holds its
/// records and sorts them twice.
const REVERT: &str = "RevertOriginalBaseQualitiesAndAddMateCigar";

/// `FixMateInformation`: holds and sorts twice, as the reverting step.
const FIX_MATE: &str = "FixMateInformation";

/// `SimpleMarkDuplicatesWithMateCigar`: holds and sorts twice, in
/// duplicate order then in the stream's coordinate order.
const SIMPLE_MARK: &str = "SimpleMarkDuplicatesWithMateCigar";

/// `UmiAwareMarkDuplicatesWithMateCigar`: the Simple tool with each
/// duplicate set cut by UMI, so it holds and sorts twice as that one does.
const UMI_AWARE: &str = "UmiAwareMarkDuplicatesWithMateCigar";

/// True for a step that holds its records in two sorts, the second in its
/// order (default the stream's): by name, then the mates set, for the
/// reverting step and `fix-mate-information`; by duplicate key, then the
/// sets flagged, for `simple-mark-duplicates-with-mate-cigar` and
/// `umi-aware-mark-duplicates-with-mate-cigar`.
fn sorts_twice(name: &str) -> bool {
    name == REVERT || name == FIX_MATE || name == SIMPLE_MARK || name == UMI_AWARE
}

/// `ReorderSam`: holds its records and sorts them once, in the stream's
/// order over the new dictionary (`record_edit::reorder::sorting_stage`).
const REORDER: &str = "ReorderSam";

/// True for a step whose sort keeps the stream's order when no
/// `SORT_ORDER` is given.
fn keeps_order(name: &str) -> bool {
    sorts_twice(name) || name == REORDER
}

/// `RevertSam` and `FastqToSam`: a sort in `SORT_ORDER`, queryname by
/// default, unless `SORT_ORDER=unsorted`.
fn sorts_by_default(name: &str) -> bool {
    name == "RevertSam" || name == "FastqToSam"
}

/// True for a transform that may hold its records in a sort: `sort-sam`,
/// the reverting step, `reorder-sam`, and a streaming tool whose arguments may make it
/// sort (`add-or-replace-read-groups` with a `SORT_ORDER` that names a
/// sort; a stream already in that order goes through unsorted, which the
/// plan, made before the header is read, counts as a sort).
fn holds(step: &Planned, name: &str) -> bool {
    name == "SortSam"
        || keeps_order(name)
        || (sorts_by_default(name) && !step.streams())
        || (!step.streams() && step.tool.is_some_and(stage::streams))
}

/// `NAME=VALUE` of a step's Picard arguments, the last one given.
fn picard_value<'a>(step: &'a Planned, name: &str) -> Option<&'a str> {
    step.argv.iter().rev().find_map(|arg| {
        arg.strip_prefix(name)
            .and_then(|rest| rest.strip_prefix('='))
    })
}

fn spill_bytes(order: Option<SortOrder>) -> u64 {
    match order {
        Some(SortOrder::Coordinate) => SPILL_BYTES_COORDINATE,
        _ => SPILL_BYTES_QUERYNAME,
    }
}

/// Resident bytes for `held` bytes a sort counts.
fn resident(held: u64) -> u64 {
    held.saturating_mul(RESIDENT_QUARTERS) / 4
}

/// The estimate of `chain`: the header of a file source is read, no
/// record.
pub fn estimate(chain: &Chain) -> Result<Estimate, VerbError> {
    let source = Source::of(chain)?;
    let records = source.records();
    let mut order = source.order;
    let mut first_stage = true;
    // The memory of the barrier before, beside the base. A barrier's peak
    // adds it: a sort that did not spill still holds its records while the
    // next barrier reads them, and the allocator keeps what the barrier
    // before freed. Measured: `sort-sam` (1 GiB) + `mark-duplicates` +
    // `sort-sam` peaked at 1,771,077,632 bytes on 8,445,233 records, more
    // than any one barrier alone.
    let mut held_before: Option<u64> = Some(0);
    let mut barriers = Vec::new();
    let mut materialized = Vec::new();
    let mut outputs = Vec::new();
    for (index, step) in chain.steps.iter().enumerate() {
        match (step.role, step.tool.map(|tool| tool.name)) {
            (Role::Materialize, _) => {
                let direct = first_stage && chain.replayable();
                let copy = materialize_copy(step, direct, records, order);
                if step.leaves.is_none() {
                    materialized.push(Materialized {
                        number: step.number,
                        verb: step.verb,
                        direct,
                        copy,
                    });
                    continue;
                }
                // The BAM it writes: its input's records and every further
                // input file.
                let further: u64 = step
                    .argv
                    .iter()
                    .skip(1)
                    .filter_map(|arg| arg.strip_prefix("INPUT="))
                    .filter_map(|path| std::fs::metadata(path).ok())
                    .map(|meta| meta.len())
                    .sum();
                let written =
                    records.map(|n| n.saturating_mul(spill_bytes(order)).saturating_add(further));
                barriers.push(Barrier {
                    number: step.number,
                    verb: step.verb,
                    how: How::Materializes,
                    order,
                    records_in_ram: None,
                    spill: written,
                    spool: copy,
                    memory: held_before.map(|before| BASE_MEMORY + before),
                });
                first_stage = false;
            }
            (Role::Transform, Some(name)) if holds(step, name) => {
                // A reverting step sorts twice: by name, then in its order.
                let passes = if sorts_twice(name) { 2 } else { 1 };
                let given = picard_value(step, "SORT_ORDER").and_then(SortOrder::parse);
                let sorted = if keeps_order(name) {
                    given.or(order)
                } else if sorts_by_default(name) {
                    given.or(Some(SortOrder::Queryname))
                } else {
                    given
                };
                let records_in_ram =
                    picard_value(step, "MAX_RECORDS_IN_RAM").and_then(|n| n.parse::<u64>().ok());
                let per_record = RECORD_BYTES + ITEM_BYTES as u64;
                let budget = records.map(|n| n.saturating_mul(per_record));
                let bytes = sort_budget(chain, index);
                let cap = records_in_ram
                    .map_or(bytes, |n| n.saturating_mul(per_record))
                    .min(bytes);
                let held = budget.map(|b| b.min(cap));
                let spills = budget.map(|b| b > cap);
                let spill = records.zip(spills).map(|(n, spills)| {
                    if !spills {
                        return 0;
                    }
                    let runs = budget.unwrap_or(0).div_ceil(cap.max(1));
                    // One write per level of merges before the last.
                    let mut levels = 1;
                    let mut left = runs;
                    while left > MERGE_FAN_IN {
                        left = left.div_ceil(MERGE_FAN_IN);
                        levels += 1;
                    }
                    n.saturating_mul(spill_bytes(sorted))
                        .saturating_mul(levels)
                        .saturating_mul(passes)
                });
                let memory = held.zip(held_before).map(|(held, before)| {
                    BASE_MEMORY + resident(held).saturating_mul(passes) + before
                });
                held_before = held.map(resident);
                barriers.push(Barrier {
                    number: step.number,
                    verb: step.verb,
                    how: How::Holds,
                    order: sorted,
                    records_in_ram,
                    spill,
                    spool: Some(0),
                    memory,
                });
                order = sorted;
                first_stage = false;
            }
            // `liftover-vcf` holds its lifted lines as `sort-vcf` holds its
            // records, unless DISABLE_SORT streams them.
            (Role::Transform, Some(name))
                if name == sort_vcf::TOOL.name
                    || (name == bammetrics_core::liftover_vcf::TOOL.name
                        && !picard_value(step, "DISABLE_SORT")
                            .is_some_and(|v| v.eq_ignore_ascii_case("true"))) =>
            {
                let sort = vcf_sort(step, &source);
                let memory = held_before.map(|before| BASE_MEMORY + resident(sort.held) + before);
                held_before = Some(resident(sort.held));
                barriers.push(Barrier {
                    number: step.number,
                    verb: step.verb,
                    how: How::Holds,
                    order: None,
                    records_in_ram: Some(sort.records_in_ram),
                    spill: sort.spill,
                    spool: Some(0),
                    memory,
                });
                first_stage = false;
            }
            (Role::Transform, _) if step.streams() => first_stage = false,
            (Role::Transform, _) => {
                let how = match (first_stage, chain.replayable()) {
                    (true, true) => How::Replays,
                    (true, false) => How::SpoolsSource,
                    (false, _) => How::Spools,
                };
                let spool = match how {
                    How::Replays | How::Holds | How::Materializes => Some(0),
                    How::SpoolsSource => source.bytes,
                    How::Spools => records.map(|n| n.saturating_mul(spill_bytes(order))),
                };
                let records_in_ram = picard_value(step, "MAX_RECORDS_IN_RAM")
                    .and_then(|n| n.parse::<u64>().ok())
                    .unwrap_or(mark_duplicates::DEFAULT_RECORDS_IN_RAM as u64);
                let spill = records.map(|n| {
                    if n > records_in_ram {
                        n.saturating_mul(MARKDUP_SPILL_PER_RECORD)
                    } else {
                        0
                    }
                });
                let own = records.map(|n| n.min(records_in_ram) * MARKDUP_MEMORY_PER_RECORD);
                let memory = own
                    .zip(held_before)
                    .map(|(own, before)| BASE_MEMORY + own + before);
                held_before = own;
                barriers.push(Barrier {
                    number: step.number,
                    verb: step.verb,
                    how,
                    order,
                    records_in_ram: Some(records_in_ram),
                    spill,
                    spool,
                    memory,
                });
                first_stage = false;
            }
            (Role::Write, _) if !step.stdout => {
                let Some(options) = step.write.as_ref().filter(|o| !is_device(&o.path)) else {
                    continue;
                };
                let per_record = match (options.format, order) {
                    (WriteFormat::Sam, _) => SAM_BYTES_PER_RECORD,
                    (WriteFormat::Bam, Some(SortOrder::Coordinate)) => BAM_OUT_COORDINATE,
                    (WriteFormat::Bam, _) => BAM_OUT_QUERYNAME,
                    (WriteFormat::Cram, Some(SortOrder::Coordinate)) => CRAM_OUT_COORDINATE,
                    (WriteFormat::Cram, _) => CRAM_OUT_QUERYNAME,
                };
                if let Some(n) = records {
                    outputs.push((options.path.clone(), n.saturating_mul(per_record)));
                }
            }
            // A split writes every record once, as BAMs in its directory.
            (Role::Split, _) => {
                let per_record = match order {
                    Some(SortOrder::Coordinate) => BAM_OUT_COORDINATE,
                    _ => BAM_OUT_QUERYNAME,
                };
                if let (Some(n), Some(file)) = (records, step.files.first()) {
                    outputs.push((file.path.clone(), n.saturating_mul(per_record)));
                }
            }
            _ => {}
        }
        // A kept stream is a BAM of every record at its position.
        if let (Some(kept), Some(n)) = (chain.kept.iter().find(|k| k.index == index), records) {
            let per_record = match order {
                Some(SortOrder::Coordinate) => BAM_OUT_COORDINATE,
                _ => BAM_OUT_QUERYNAME,
            };
            outputs.push((kept.path().to_path_buf(), n.saturating_mul(per_record)));
        }
    }
    Ok(Estimate {
        source,
        records,
        barriers,
        materialized,
        outputs,
    })
}

/// The estimate of a `sort-vcf` step.
struct VcfSort {
    /// The records it holds before it spills:
    /// min(`MAX_RECORDS_IN_RAM`, [`sort_vcf::SORT_RECORDS`]).
    records_in_ram: u64,
    /// Bytes of text it holds at most ([`SORT_BYTES`] at most).
    held: u64,
    /// Bytes of its sorted runs; `None` when the source has no size.
    spill: Option<u64>,
}

/// `sort-vcf` on a variant stream: it holds min(`MAX_RECORDS_IN_RAM`,
/// 500,000) records or [`SORT_BYTES`] of lines, and past either writes
/// every record to BGZF level 1 runs in the temporary directory, one merge
/// level (64 runs of 500,000 records before a second). The source's text
/// counts for the stream, so a transform in front that drops records makes
/// the estimate err high.
fn vcf_sort(step: &Planned, source: &Source) -> VcfSort {
    let run = picard_value(step, "MAX_RECORDS_IN_RAM")
        .and_then(|n| n.parse::<u64>().ok())
        .unwrap_or(sort_vcf::DEFAULT_RECORDS_IN_RAM as u64);
    let records_in_ram = run.min(sort_vcf::SORT_RECORDS as u64);
    let text = source.vcf_text();
    let records = source.records();
    let cap = records_in_ram
        .saturating_mul(VCF_TEXT_PER_RECORD)
        .min(SORT_BYTES as u64);
    let held = text.unwrap_or(cap).min(cap);
    VcfSort {
        records_in_ram,
        held,
        spill: vcf_spill(
            text,
            records,
            records_in_ram,
            run,
            java_parallel_sort::common_parallelism(),
        ),
    }
}

/// Bytes of the runs of a VCF sort of `text` bytes and `records` records
/// that holds `records_in_ram`: none when both fit, else every record once.
/// Beside them, a Picard run of `run` (`MAX_RECORDS_IN_RAM`) records over
/// [`sort_vcf::HELD_RUN`] waits in a plain file at `parallelism` above 1:
/// min(`run`, `records`) records of [`sort_vcf::WAIT_FIELD_BYTES`] plus
/// [`VCF_TEXT_PER_RECORD`] bytes each (109). At parallelism 1, or a run of
/// at most 8,192 records, no file waits.
fn vcf_spill(
    text: Option<u64>,
    records: Option<u64>,
    records_in_ram: u64,
    run: u64,
    parallelism: usize,
) -> Option<u64> {
    text.zip(records).map(|(text, records)| {
        let runs = if records > records_in_ram || text > SORT_BYTES as u64 {
            text.saturating_mul(VCF_SPILL_PER_100_TEXT) / 100
        } else {
            0
        };
        let wait = if sort_vcf::run_waits_in_file(run, parallelism)
            && records > sort_vcf::HELD_RUN as u64
        {
            run.min(records)
                .saturating_mul(sort_vcf::WAIT_FIELD_BYTES + VCF_TEXT_PER_RECORD)
        } else {
            0
        };
        runs.saturating_add(wait)
    })
}

/// True for a file that starts with the gzip magic.
fn is_gzip(path: &Path) -> bool {
    use std::io::Read as _;
    let mut magic = [0u8; 2];
    std::fs::File::open(path)
        .and_then(|mut file| file.read_exact(&mut magic))
        .is_ok_and(|()| magic == [0x1f, 0x8b])
}

/// Bytes of the file a materialized step writes of its input: none when
/// it reads the source file itself or the header alone, else a BGZF level
/// 3 BAM of every record, as a spool takes.
fn materialize_copy(
    step: &Planned,
    direct: bool,
    records: Option<u64>,
    order: Option<SortOrder>,
) -> Option<u64> {
    let header_only = step
        .tool
        .and_then(stage::materialize::row_of)
        .is_some_and(|row| row.header_only);
    if direct || header_only {
        return Some(0);
    }
    records.map(|n| n.saturating_mul(spill_bytes(order)))
}

/// True for a path no disk holds: one under `/dev` (`/dev/null`), or an
/// existing file that is no regular file (a pipe, a device).
fn is_device(path: &Path) -> bool {
    path.starts_with("/dev") || std::fs::metadata(path).is_ok_and(|m| !m.is_file())
}

/// The free bytes of the file system that holds `dir`, for this user.
#[cfg(unix)]
fn free_bytes(dir: &Path) -> Option<u64> {
    use std::os::unix::ffi::OsStrExt;
    let path = std::ffi::CString::new(dir.as_os_str().as_bytes()).ok()?;
    // SAFETY: `path` is a NUL-terminated string that outlives the call, and
    // `stat` is a plain C struct the call fills.
    let mut stat: libc::statvfs = unsafe { std::mem::zeroed() };
    let status = unsafe { libc::statvfs(path.as_ptr(), &mut stat) };
    // `f_bavail` is a u64 on Linux and a u32 on macOS: the conversion is
    // needed on macOS and the same type on Linux.
    #[allow(clippy::useless_conversion)]
    let blocks = u64::from(stat.f_bavail);
    (status == 0).then(|| blocks.saturating_mul(stat.f_frsize))
}

#[cfg(not(unix))]
fn free_bytes(_dir: &Path) -> Option<u64> {
    None
}

/// The nearest directory at or above `path` that exists.
fn existing_dir(path: &Path) -> PathBuf {
    let mut dir = if path.as_os_str().is_empty() {
        PathBuf::from(".")
    } else {
        path.to_path_buf()
    };
    while !dir.is_dir() {
        match dir.parent() {
            Some(parent) if !parent.as_os_str().is_empty() => dir = parent.to_path_buf(),
            _ => return PathBuf::from("."),
        }
    }
    dir
}

/// What the temporary directory holds, in a [`Need`].
const SPILLS: &str = "spills and spools";

/// A file system the chain writes to: a directory on it, the bytes the
/// chain needs there, and what they are for.
pub struct Need {
    pub dir: PathBuf,
    pub bytes: u64,
    pub what: Vec<String>,
    pub free: Option<u64>,
}

/// Where the chain writes, by file system (device), with the bytes it
/// needs on each. The temporary directory takes every spill and spool,
/// each output directory its `write` files.
pub fn needs(chain: &Chain, estimate: &Estimate) -> Vec<Need> {
    let temp = chain.tmp_dir.clone().unwrap_or_else(std::env::temp_dir);
    let mut wanted: Vec<(PathBuf, u64, String)> = Vec::new();
    if let Some(bytes) = estimate.temp().filter(|bytes| *bytes > 0) {
        wanted.push((existing_dir(&temp), bytes, SPILLS.to_owned()));
    }
    for (path, bytes) in &estimate.outputs {
        let dir = existing_dir(path.parent().unwrap_or(Path::new(".")));
        wanted.push((dir, *bytes, path.display().to_string()));
    }
    let mut by_device: HashMap<u64, usize> = HashMap::new();
    let mut needs: Vec<Need> = Vec::new();
    for (dir, bytes, what) in wanted {
        let device = device_of(&dir);
        match by_device.get(&device) {
            Some(&index) => {
                needs[index].bytes = needs[index].bytes.saturating_add(bytes);
                needs[index].what.push(what);
            }
            None => {
                by_device.insert(device, needs.len());
                let free = chain.free_space.or_else(|| free_bytes(&dir));
                needs.push(Need {
                    dir,
                    bytes,
                    what: vec![what],
                    free,
                });
            }
        }
    }
    needs
}

#[cfg(unix)]
fn device_of(dir: &Path) -> u64 {
    use std::os::unix::fs::MetadataExt;
    std::fs::metadata(dir).map_or(0, |m| m.dev())
}

#[cfg(not(unix))]
fn device_of(_dir: &Path) -> u64 {
    0
}

/// The needs that exceed their free space.
pub fn short(needs: &[Need]) -> impl Iterator<Item = &Need> {
    needs
        .iter()
        .filter(|need| need.free.is_some_and(|free| need.bytes > free))
}

/// Refuse the chain, before the first read, when a file system it writes
/// to has less free space than the estimate needs there; `--force-space`
/// runs it anyway. Exit 1.
pub fn check_space(chain: &Chain) -> Result<(), VerbError> {
    if chain.force_space {
        return Ok(());
    }
    let estimate = estimate(chain)?;
    let needs = needs(chain, &estimate);
    let Some(need) = short(&needs).next() else {
        return Ok(());
    };
    let temp = need.what.iter().any(|what| what == SPILLS);
    let error = VerbError::input(
        VERB,
        format!(
            "not enough free space in {}: the chain needs about {} there ({}) and {} are \
             free",
            need.dir.display(),
            super::describe::human(need.bytes),
            need.what.join(", "),
            super::describe::human(need.free.unwrap_or(0))
        ),
    );
    let error = if temp {
        error.hint("--tmp-dir DIR puts spills and spools on another file system")
    } else {
        error
    };
    Err(error.hint("--force-space runs the chain anyway"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The `MarkDuplicates` spill estimate for the two inputs it was
    /// measured on: within a third of the 6.5 GiB and 42.1 GiB peaks of
    /// docs/benchmarks.md.
    #[test]
    fn the_markdup_spill_estimate_is_near_the_measured_peaks() {
        let estimate = |bytes: u64, per_record: u64| bytes / per_record * MARKDUP_SPILL_PER_RECORD;
        let exome = estimate(10_339_495_604, BAM_BYTES_PER_RECORD) as f64;
        let genome = estimate(15_797_182_294, CRAM_BYTES_PER_RECORD) as f64;
        let gib = 1024.0 * 1024.0 * 1024.0;
        assert!((exome / gib - 6.5).abs() / 6.5 < 0.34, "{}", exome / gib);
        assert!(
            (genome / gib - 42.1).abs() / 42.1 < 0.34,
            "{}",
            genome / gib
        );
    }

    /// The `sort-vcf` estimate against the input it was measured on:
    /// 10,000,000 records in 690,332,199 bytes of text (186,604,702
    /// through `bgzip`), runs peaking at 357,048,320 bytes. Plain and gzip,
    /// it counts the records within 10 percent and spills at least the
    /// measured peak and at most 1.5 times it.
    #[test]
    fn the_vcf_sort_estimate_is_near_the_measured_runs() {
        let step_argv: Vec<String> = Vec::new();
        for (bytes, compressed) in [(690_332_199, false), (186_604_702, true)] {
            let source = Source {
                kind: "VCF",
                bytes: Some(bytes),
                order: None,
                compressed,
            };
            let records = source.records().expect("a size");
            assert!(records.abs_diff(10_000_000) < 1_000_000, "{records}");
            let spill = spill_of(&source, &step_argv).expect("a size");
            assert!(
                (357_048_320..357_048_320 * 3 / 2).contains(&spill),
                "{spill}"
            );
        }
        // Under 500,000 records and 256 MiB nothing spills; one record in
        // memory spills every one.
        let small = Source {
            kind: "VCF",
            bytes: Some(20_305),
            order: None,
            compressed: false,
        };
        assert_eq!(spill_of(&small, &step_argv), Some(0));
        let one = vec!["MAX_RECORDS_IN_RAM=1".to_owned()];
        assert_eq!(spill_of(&small, &one), Some(20_305 * 55 / 100));
    }

    /// A run over 8,192 records at more than one thread waits in a plain
    /// file of 109 bytes a record; at one thread, or runs of 8,192 records
    /// or fewer, none waits.
    #[test]
    fn the_vcf_sort_counts_the_wait_file() {
        let text = 690_332_199;
        let records = 10_000_000;
        let runs = text * 55 / 100;
        let at = |run, parallelism| vcf_spill(Some(text), Some(records), 500_000, run, parallelism);
        assert_eq!(at(500_000, 8), Some(runs + 500_000 * 109));
        assert_eq!(at(20_000_000, 8), Some(runs + records * 109));
        assert_eq!(at(20_000_000, 1), Some(runs));
        assert_eq!(at(8_192, 8), Some(runs));
        assert_eq!(at(8_193, 8), Some(runs + 8_193 * 109));
        // A source of at most 8,192 records holds its one run in memory.
        assert_eq!(
            vcf_spill(Some(20_305), Some(294), 500_000, 500_000, 8),
            Some(0)
        );
    }

    /// The runs `vcf_sort` counts for `argv` on `source`.
    fn spill_of(source: &Source, argv: &[String]) -> Option<u64> {
        let text = source.vcf_text();
        let records_in_ram = argv
            .iter()
            .find_map(|a| a.strip_prefix("MAX_RECORDS_IN_RAM="))
            .map_or(sort_vcf::SORT_RECORDS as u64, |n| n.parse().expect("n"));
        vcf_spill(
            text,
            source.records(),
            records_in_ram,
            records_in_ram,
            java_parallel_sort::common_parallelism(),
        )
    }

    /// The sort estimates against the runs they came from: 8,445,233
    /// records, 573,136,551 bytes of BAM.
    #[test]
    fn the_sort_estimates_are_the_measured_runs() {
        let records = 573_136_551 / BAM_BYTES_PER_RECORD;
        assert!((8_300_000..8_500_000).contains(&records));
        let queryname = records * SPILL_BYTES_QUERYNAME;
        assert!(queryname >= 871_834_880 * 98 / 100, "{queryname}");
        // At 256 MiB the resident peak was 425 MB.
        let resident = BASE_MEMORY + resident(256 << 20);
        assert!(
            resident.abs_diff(425_099_264) < 425_099_264 / 10,
            "{resident}"
        );
    }

    /// The scale gate of docs/07 section 6 on the queryname slice of
    /// docs/benchmarks.md ("Sort barrier"): 2,870,148,655 bytes, 29,330,868
    /// records, 2,094,107,672 bytes spilled by `sort-sam --sort-order
    /// coordinate`. The estimate stays within 25 percent of each.
    #[test]
    fn a_queryname_source_counts_its_records_at_queryname_bytes() {
        let source = Source {
            kind: "BAM",
            bytes: Some(2_870_148_655),
            order: Some(SortOrder::Queryname),
            compressed: false,
        };
        let records = source.records().expect("a size");
        assert!(records.abs_diff(29_330_868) < 29_330_868 / 4, "{records}");
        let spill = records * SPILL_BYTES_COORDINATE;
        assert!(spill.abs_diff(2_094_107_672) < 2_094_107_672 / 4, "{spill}");
        let coordinate = Source {
            order: Some(SortOrder::Coordinate),
            ..source
        };
        assert_eq!(
            coordinate.records(),
            Some(2_870_148_655 / BAM_BYTES_PER_RECORD)
        );
    }

    #[test]
    fn a_device_takes_no_disk() {
        assert!(is_device(Path::new("/dev/null")));
        assert!(is_device(Path::new("/dev/stdout")));
        assert!(!is_device(
            &std::env::temp_dir().join("bammetrics-none.bam")
        ));
    }

    #[test]
    fn the_nearest_existing_directory_takes_a_missing_one() {
        let here = std::env::temp_dir();
        assert_eq!(existing_dir(&here.join("no/such/dir")), here);
        assert_eq!(existing_dir(Path::new("")), PathBuf::from("."));
        assert!(free_bytes(&here).is_some_and(|free| free > 0));
    }

    #[test]
    fn sizes_take_a_binary_suffix() {
        assert_eq!(bytes_or_why("1000").ok(), Some(1000));
        assert_eq!(bytes_or_why("2G").ok(), Some(2 << 30));
        assert_eq!(bytes_or_why("2GiB").ok(), Some(2 << 30));
        assert_eq!(bytes_or_why("512m").ok(), Some(512 << 20));
        assert_eq!(bytes_or_why("64KB").ok(), Some(64 << 10));
        assert_eq!(bytes_or_why("1T").ok(), Some(1 << 40));
        for bad in ["", "0", "G", "2X", "-1", "1.5G", "99999999999T"] {
            assert_eq!(bytes_or_why(bad).ok(), None, "{bad}");
        }
        for (text, why) in [
            ("0", BytesError::Invalid),
            ("2X", BytesError::Invalid),
            ("T", BytesError::Invalid),
            ("99999999999T", BytesError::TooLarge),
            ("16777216T", BytesError::TooLarge),
            ("99999999999999999999", BytesError::TooLarge),
        ] {
            assert_eq!(bytes_or_why(text), Err(why), "{text}");
        }
        assert_eq!(bytes_or_why("16777215T"), Ok(16_777_215 << 40));
        assert_eq!(bytes_or_why("18446744073709551615"), Ok(u64::MAX));
    }
}
