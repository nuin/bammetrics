//! `SimpleMarkDuplicatesWithMateCigar`, mirroring Picard 3.5.0: every record
//! sorted in htsjdk's duplicate order (`SAMRecordDuplicateComparator` with
//! `DUPLICATE_SCORING_STRATEGY`), cut into htsjdk `DuplicateSet`s, flagged
//! set by set, then sorted back to coordinate order by the writer.
//!
//! Rules copied from Picard 3.5.0 and htsjdk 5.0.0:
//! * The inputs are opened as `MarkDuplicates` opens them (several merged,
//!   `ASSUME_SORT_ORDER` written into the first header); the header must
//!   then say `SO:coordinate`. The records are never checked for order: the
//!   duplicate sort takes them all.
//! * `COMMENT` lines are added; no `@PG` line is (Simple never fills the
//!   `PG` IDs `getChainedPgIds` maps). Unless `PROGRAM_RECORD_ID=null`,
//!   every written record loses its `PG` tag (the map gives null).
//! * A set is sorted by `compare` (`DuplicateSet.sort`); each mapped
//!   primary record named unlike the first gets 0x400, and the first loses
//!   it. Every other flag stays as read: an unmapped or secondary record
//!   keeps its input duplicate flag and is counted by it.
//! * Optical duplicates are searched per set when its representative is
//!   the first end of a pair with both ends mapped: one entry per read name,
//!   the first entry the keeper. Singletons are not counted.
//! * Input `DT` tags pass through; tags are written in htsjdk's order, as
//!   Picard decodes every record.
//! * `OUTPUT` is SAM, BAM or CRAM by its name; `METRICS_FILE` is written
//!   after it is closed.
//!
//! As a chain step the tool is a barrier that holds the stream in both
//! sorts, each with half of `--sort-memory`.

#[cfg(test)]
mod tests;

use std::collections::HashSet;
use std::path::PathBuf;

use noodles::sam;

use crate::bam_raw::{RawRecord, TagValue};
use crate::duplicate_sets::{DuplicateSets, SetMember};
use crate::error::{Error, Result};
use crate::mark_duplicates::Scoring;
use crate::mark_duplicates::build::{ReadGroups, latin1};
use crate::mark_duplicates::inputs::{self, HeaderTag, SortOrder};
use crate::mark_duplicates::optical_sets::track_optical_duplicates;
use crate::mark_duplicates::read_ends::{ReadEnds, orientation_byte};
use crate::mark_duplicates_with_mate_cigar::{
    assume_order, check_coordinate, check_metrics, files, with_comments,
};
use crate::mate_cigar::Counts;
use crate::metric::{MetricsOutput, ToolOutput};
use crate::optical::{
    DEFAULT_MAX_DUPLICATE_SET_SIZE, DEFAULT_OPTICAL_DUPLICATE_DISTANCE, Location,
    OpticalDuplicateFinder, ReadNameParser,
};
use crate::record_edit::{self, Mode, Out, Restore};
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_order::{DuplicateKey, Order};
use crate::sam_sort::{Limits, RecordSorter, SortedRecords};
use crate::spill::{SortStats, TempDir};
use crate::stage::{Barrier, Counters, Frame, Next, Products, Sealed, Stage};

const NAME: &str = "SimpleMarkDuplicatesWithMateCigar";
const VERB: &str = "simple-mark-duplicates-with-mate-cigar";

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;
const FIRST: u16 = 0x40;
const SECONDARY_OR_SUPPLEMENTARY: u16 = 0x900;
const DUPLICATE: u16 = 0x400;

/// Every option, parsed.
#[derive(Clone, Debug)]
pub struct Options {
    /// The Picard class name, for messages.
    pub name: &'static str,
    /// The verb, the purpose of the temporary directory.
    pub verb: &'static str,
    pub inputs: Vec<PathBuf>,
    /// `OUTPUT`; empty in a chain.
    pub output: PathBuf,
    /// `METRICS_FILE`.
    pub metrics: PathBuf,
    /// `DUPLICATE_SCORING_STRATEGY` (default `SUM_OF_BASE_QUALITIES`).
    pub strategy: Scoring,
    pub remove_duplicates: bool,
    /// `ASSUME_SORT_ORDER`, or `coordinate` for `ASSUME_SORTED=true`.
    pub assume_sort_order: Option<SortOrder>,
    /// `PROGRAM_RECORD_ID` is not null: every `PG` tag is removed.
    pub strip_pg: bool,
    pub comments: Vec<String>,
    /// `None` for `READ_NAME_REGEX=null`: no optical search.
    pub finder: Option<OpticalDuplicateFinder>,
    /// `MAX_RECORDS_IN_RAM` of each sort (bytes in a chain) and the threads
    /// that compress a spilled run.
    pub limits: Limits,
    pub tmp_dir: Option<PathBuf>,
    /// The file options of `OUTPUT`; `None` in a chain.
    pub write: Option<record_edit::Options>,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, false, NAME, VERB)
    }

    /// The options of a chain step: no `OUTPUT` and no option of that
    /// file, one `INPUT` (the stream), and `METRICS_FILE` required.
    pub fn for_stage(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, true, NAME, VERB)
    }

    /// The options of another tool built on this one (`name` and `verb` as
    /// `NAME` and `VERB` are here): `staged` is a chain step.
    pub fn parse(
        inv: &Invocation,
        staged: bool,
        name: &'static str,
        verb: &'static str,
    ) -> Result<Self> {
        let assume_sort_order = assume_order(inv)?;
        let strategy = strategy(inv)?;
        let inputs: Vec<PathBuf> = inv.all("INPUT").iter().map(PathBuf::from).collect();
        let (output, metrics, write) = files(inv, staged, &inputs, name, verb)?;
        let (limits, tmp_dir) = if staged {
            (record_edit::stage_limits(inv, 2)?, None)
        } else {
            record_edit::sort_limits(inv)?
        };
        if limits.records == 0 {
            return Err(Error::Metric(
                "MAX_RECORDS_IN_RAM: maxRecordsInRam must be > 0".to_owned(),
            ));
        }
        let parser = ReadNameParser::new(inv.get("READ_NAME_REGEX"))?;
        let finder = match parser {
            ReadNameParser::None => None,
            parser => Some(OpticalDuplicateFinder {
                parser,
                pixel_distance: inv.parse(
                    "OPTICAL_DUPLICATE_PIXEL_DISTANCE",
                    DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
                )?,
                max_set_size: inv.parse(
                    "MAX_OPTICAL_DUPLICATE_SET_SIZE",
                    DEFAULT_MAX_DUPLICATE_SET_SIZE,
                )?,
            }),
        };
        Ok(Self {
            name,
            verb,
            inputs,
            output,
            metrics,
            strategy,
            remove_duplicates: inv.flag("REMOVE_DUPLICATES", false)?,
            assume_sort_order,
            strip_pg: inv.get("PROGRAM_RECORD_ID") != Some("null"),
            comments: crate::registry::picard_list(Vec::new(), inv.all("COMMENT"), |c| {
                Ok(c.to_owned())
            })?,
            finder,
            limits,
            tmp_dir,
            write,
        })
    }
}

/// `DUPLICATE_SCORING_STRATEGY`, `SUM_OF_BASE_QUALITIES` by default (the
/// `MarkDuplicates` constructor's).
fn strategy(inv: &Invocation) -> Result<Scoring> {
    match inv.get("DUPLICATE_SCORING_STRATEGY") {
        None | Some("SUM_OF_BASE_QUALITIES") => Ok(Scoring::SumOfBaseQualities),
        Some("TOTAL_MAPPED_REFERENCE_LENGTH") => Ok(Scoring::TotalMappedReferenceLength),
        Some("RANDOM") => Ok(Scoring::Random),
        Some(value) => Err(Error::Usage(format!(
            "DUPLICATE_SCORING_STRATEGY={value}: expected SUM_OF_BASE_QUALITIES, \
             TOTAL_MAPPED_REFERENCE_LENGTH or RANDOM"
        ))),
    }
}

/// One record of the duplicate sort with its key.
#[derive(Debug)]
pub struct Member {
    pub record: RawRecord,
    pub key: DuplicateKey<'static>,
}

impl SetMember for Member {
    fn key(&self) -> &DuplicateKey<'_> {
        &self.key
    }

    fn is_unmapped(&self) -> bool {
        self.record.flags() & UNMAPPED != 0
    }

    fn is_secondary_or_supplementary(&self) -> bool {
        self.record.flags() & SECONDARY_OR_SUPPLEMENTARY != 0
    }

    fn sam_text(&self) -> String {
        String::from_utf8_lossy(self.record.name()).into_owned()
    }
}

/// The members of a duplicate sort, in order.
fn members<'s, 'd>(sorted: &'s mut SortedRecords<'d>) -> impl Iterator<Item = Result<Member>> + 's {
    std::iter::from_fn(move || sorted.next_keyed().transpose()).map(|keyed| {
        let (record, key) = keyed?.into_duplicate().ok_or_else(|| {
            Error::Metric("a duplicate sort without a key: an internal error".to_owned())
        })?;
        Ok(Member { record, key })
    })
}

/// `DuplicateSet.sort`: the set in `compare` order (Java's stable sort),
/// 0x400 on each mapped primary record named unlike the first, then
/// cleared on the first. Every other record keeps its input flag.
pub fn flag_set(set: &mut [Member]) -> Result<()> {
    crate::timsort::sort_by(set, |a, b| a.key.compare(&b.key))
        .map_err(|violation| Error::Metric(violation.to_string()))?;
    let Some(first) = set.first() else {
        return Ok(());
    };
    let representative = first.record.name().to_vec();
    for member in set.iter_mut() {
        let flags = member.record.flags();
        if flags & (UNMAPPED | SECONDARY_OR_SUPPLEMENTARY) == 0
            && member.record.name() != representative.as_slice()
        {
            member.record.set_flags(flags | DUPLICATE);
        }
    }
    if let Some(first) = set.first_mut() {
        let flags = first.record.flags();
        first.record.set_flags(flags & !DUPLICATE);
    }
    Ok(())
}

/// What a tool built on this one does with a flagged duplicate set before
/// it is walked: the set arrives after [`flag_set`], and each subset handed
/// back is flagged again and walked in order. `UmiAwareMarkDuplicatesWithMateCigar`
/// cuts a set into UMI families.
pub trait Split {
    /// Called once with the header of the input (several inputs merged)
    /// before the first set.
    fn start(&mut self, _header: &sam::Header) -> Result<()> {
        Ok(())
    }

    /// The subsets of `set`, in walk order; every member goes to one subset.
    fn split(&mut self, set: Vec<Member>) -> Result<Vec<Vec<Member>>>;

    /// Whether each subset is flagged again before the walk.
    fn reflag(&self) -> bool {
        true
    }
}

/// The tool itself: a set is its own subset, flagged once.
pub struct NoSplit;

impl Split for NoSplit {
    fn split(&mut self, set: Vec<Member>) -> Result<Vec<Vec<Member>>> {
        Ok(vec![set])
    }

    fn reflag(&self) -> bool {
        false
    }
}

/// The per-set walk of `doWork`: counts, optical duplicates, `PG` removal
/// and `REMOVE_DUPLICATES`.
pub struct SetWalk {
    groups: ReadGroups,
    counts: Counts,
    finder: Option<OpticalDuplicateFinder>,
    strip_pg: bool,
    remove_duplicates: bool,
}

/// `isPairedAndBothMapped`.
fn both_mapped(flags: u16) -> bool {
    flags & PAIRED != 0 && flags & (UNMAPPED | MATE_UNMAPPED) == 0
}

impl SetWalk {
    /// The walk for an input with `header`: every `@RG` library gets a
    /// row (the `LibraryIdGenerator` constructor).
    pub fn new(header: &sam::Header, opts: &Options) -> Self {
        let groups = ReadGroups::new(header);
        let mut counts = Counts::default();
        for (id, _) in header.read_groups() {
            let library = groups.library(Some(id.as_ref())).to_owned();
            counts.row(&library);
        }
        Self {
            groups,
            counts,
            finder: opts.finder.clone(),
            strip_pg: opts.strip_pg,
            remove_duplicates: opts.remove_duplicates,
        }
    }

    /// One flagged set, its records in set order: each counted, then
    /// handed to `out` unless it is a duplicate under `REMOVE_DUPLICATES`.
    pub fn set(
        &mut self,
        set: Vec<Member>,
        out: &mut dyn FnMut(RawRecord) -> Result<()>,
    ) -> Result<()> {
        let optical = self.finder.is_some()
            && set.first().is_some_and(|first| {
                let flags = first.record.flags();
                both_mapped(flags) && flags & FIRST != 0
            });
        let mut seen: HashSet<Vec<u8>> = HashSet::new();
        let mut entries: Vec<ReadEnds> = Vec::new();
        for Member { mut record, .. } in set {
            let flags = record.flags();
            let read_group = read_group(&record)?;
            let library = self.groups.library(read_group.as_deref()).to_owned();
            let duplicate = flags & DUPLICATE != 0;
            let row = self.counts.row(&library);
            if flags & SECONDARY_OR_SUPPLEMENTARY != 0 {
                row.secondary_or_supplementary_rds += 1;
            } else {
                let unpaired = flags & PAIRED == 0 || flags & MATE_UNMAPPED != 0;
                if flags & UNMAPPED != 0 {
                    row.unmapped_reads += 1;
                } else if unpaired {
                    row.unpaired_reads_examined += 1;
                } else {
                    row.read_pairs_examined += 1;
                }
                if duplicate {
                    if unpaired {
                        row.unpaired_read_duplicates += 1;
                    } else {
                        row.read_pair_duplicates += 1;
                    }
                    self.counts.duplicates += 1;
                }
                if optical && both_mapped(flags) && seen.insert(record.name().to_vec()) {
                    let end = self.optical_end(&record, read_group.as_deref(), &library)?;
                    entries.push(end);
                }
            }
            if self.remove_duplicates && duplicate {
                continue;
            }
            self.retag(&mut record)?;
            out(record)?;
        }
        if let Some(finder) = &self.finder
            && entries.len() > 1
        {
            track_optical_duplicates(
                &entries,
                Some(0),
                finder,
                &mut self.counts.optical_by_library,
                &mut self.counts.sets,
            )?;
        }
        Ok(())
    }

    /// The `ReadEndsForSimpleMarkDuplicatesWithMateCigar` of a record: the
    /// orientation of the first end then the second, the location from the
    /// name, and the library ID only when the name parses and the record's
    /// read group is in the header.
    fn optical_end(
        &mut self,
        record: &RawRecord,
        read_group: Option<&[u8]>,
        library: &str,
    ) -> Result<ReadEnds> {
        let flags = record.flags();
        let (read, mate) = (flags & REVERSE != 0, flags & MATE_REVERSE != 0);
        let mut end = ReadEnds {
            orientation_for_optical: if flags & FIRST != 0 {
                orientation_byte(read, mate)
            } else {
                orientation_byte(mate, read)
            },
            ..ReadEnds::default()
        };
        let mut location = Location::default();
        let parser = self
            .finder
            .as_ref()
            .map_or(&ReadNameParser::None, |finder| &finder.parser);
        let parsed = parser.read_location(&latin1(record.name()), &mut location)?;
        (end.tile, end.x, end.y) = (location.tile, location.x, location.y);
        if parsed && read_group.is_some_and(|id| self.groups.contains(id)) {
            end.library_id = self.counts.library_id(library);
        }
        Ok(end)
    }

    /// The tags in htsjdk's order, `PG` removed unless
    /// `PROGRAM_RECORD_ID=null`.
    fn retag(&self, record: &mut RawRecord) -> Result<()> {
        let mut tags = record.tags().map_err(Error::Record)?;
        if self.strip_pg {
            match tags.get(*b"PG") {
                None | Some(TagValue::String(_)) => tags.remove(*b"PG"),
                Some(_) => {
                    return Err(Error::Metric("Value for tag PG is not a String".to_owned()));
                }
            }
        }
        record.set_tags(&tags).map_err(Error::Record)
    }

    /// The duplication metrics (`finalizeAndWriteMetrics`).
    pub fn metrics(self) -> MetricsOutput {
        crate::mark_duplicates::write::finalize_metrics(
            self.counts.rows,
            &self.counts.library_ids,
            &self.counts.optical_by_library,
            &self.counts.sets,
        )
    }
}

/// The `RG` tag: `None` when absent, an error for another type.
fn read_group(record: &RawRecord) -> Result<Option<Vec<u8>>> {
    match record.tag(*b"RG").map_err(Error::Record)? {
        None => Ok(None),
        Some(TagValue::String(text)) => Ok(Some(text)),
        Some(_) => Err(Error::Metric("Value for tag RG is not a String".to_owned())),
    }
}

/// The duplicate-sorted records through the set walk, each kept record
/// pushed to `out`.
fn mark<S: Split>(
    sorter: RecordSorter<'_>,
    walk: &mut SetWalk,
    split: &mut S,
    out: &mut dyn FnMut(RawRecord) -> Result<()>,
) -> Result<SortStats> {
    let (mut sorted, stats) = sorter.finish()?;
    let mut sets = DuplicateSets::new(members(&mut sorted));
    while let Some(mut set) = sets.next_set()? {
        flag_set(&mut set)?;
        for mut subset in split.split(set)? {
            if split.reflag() {
                flag_set(&mut subset)?;
            }
            walk.set(subset, out)?;
        }
    }
    Ok(stats)
}

pub const TOOL: Tool = Tool {
    name: NAME,
    summary: "one row per library (DuplicationMetrics) plus the set_size histograms; OUTPUT \
              gets every record in coordinate order with the duplicate flag of its duplicate \
              set (htsjdk's DuplicateSetIterator over a duplicate-order sort); METRICS_FILE \
              the metrics.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "A coordinate-sorted SAM, BAM or CRAM to read; repeat to merge several.",
        )
        .repeated()
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The BAM to write, SAM text for a name ending in .sam, or a CRAM (with \
             REFERENCE_SEQUENCE) for one ending in .cram: every record, duplicates flagged \
             (0x400).",
        )
        .written()
        .required(),
        Opt::output(&["METRICS_FILE", "M"])
            .with_help("The duplication metrics file.")
            .required(),
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Records each of the two sorts holds in memory before it spills to TMP_DIR \
             (default 500000).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the spilled sort runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::bool(
            &["REMOVE_DUPLICATES"],
            "Leave records flagged as duplicates out of OUTPUT (default false).",
        ),
        Opt::bool(
            &["ASSUME_SORTED", "AS"],
            "true reads the input as coordinate sorted whatever its header says (default false).",
        ),
        Opt::text(
            &["ASSUME_SORT_ORDER", "ASO"],
            "Read the input in this order whatever its header says; only coordinate runs.",
        ),
        Opt::text(
            &["DUPLICATE_SCORING_STRATEGY", "DS"],
            "SUM_OF_BASE_QUALITIES (default), TOTAL_MAPPED_REFERENCE_LENGTH or RANDOM.",
        ),
        Opt::text(
            &["PROGRAM_RECORD_ID", "PG"],
            "Any value but null (default MarkDuplicates) removes every record's PG tag; no @PG \
             line is added either way.",
        ),
        Opt::ignored(
            &["PROGRAM_GROUP_VERSION", "PG_VERSION"],
            "no @PG line is added",
        ),
        Opt::ignored(
            &["PROGRAM_GROUP_COMMAND_LINE", "PG_COMMAND"],
            "no @PG line is added",
        ),
        Opt::ignored(&["PROGRAM_GROUP_NAME", "PG_NAME"], "no @PG line is added"),
        Opt::ignored_bool(&["ADD_PG_TAG_TO_READS"], "only MarkDuplicates reads it"),
        Opt::text(&["COMMENT", "CO"], "A @CO line for the OUTPUT header.").repeated(),
        Opt::text(
            &["READ_NAME_REGEX"],
            "Regex with tile, x and y groups; null for no optical duplicates (default: \
             5- and 7-field Illumina names). Rust regex syntax: no look-around, no \\Q...\\E.",
        ),
        Opt::int(
            &["OPTICAL_DUPLICATE_PIXEL_DISTANCE"],
            "Largest pixel distance of optical duplicates (default 100).",
        ),
        Opt::int(
            &["MAX_OPTICAL_DUPLICATE_SET_SIZE"],
            "Larger duplicate sets are not checked for optical duplicates (default 300000).",
        ),
        Opt::ignored(&["TAGGING_POLICY"], "only MarkDuplicates reads it"),
        Opt::ignored_bool(&["CLEAR_DT"], "only MarkDuplicates reads it"),
        Opt::ignored_bool(
            &["TAG_DUPLICATE_SET_MEMBERS"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(
            &["REMOVE_SEQUENCING_DUPLICATES"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored(&["BARCODE_TAG"], "only MarkDuplicates reads it"),
        Opt::ignored(&["READ_ONE_BARCODE_TAG"], "only MarkDuplicates reads it"),
        Opt::ignored(&["READ_TWO_BARCODE_TAG"], "only MarkDuplicates reads it"),
        Opt::ignored_bool(&["DUPLEX_UMI"], "only MarkDuplicates reads it"),
        Opt::ignored(
            &["MOLECULAR_IDENTIFIER_TAG"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_int(
            &["MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP", "MAX_SEQS"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_int(
            &["MAX_FILE_HANDLES_FOR_READ_ENDS_MAP", "MAX_FILE_HANDLES"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_float(
            &["SORTING_COLLECTION_SIZE_RATIO"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(&["FLOW_MODE"], "only MarkDuplicates reads it"),
        Opt::ignored(&["FLOW_DUP_STRATEGY"], "only MarkDuplicates reads it"),
        Opt::ignored_int(
            &["FLOW_EFFECTIVE_QUALITY_THRESHOLD"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(&["FLOW_Q_IS_KNOWN_END"], "only MarkDuplicates reads it"),
        Opt::ignored_int(&["FLOW_SKIP_FIRST_N_FLOWS"], "only MarkDuplicates reads it"),
        Opt::ignored_int(
            &["FLOW_UNPAIRED_END_UNCERTAINTY"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_int(
            &["FLOW_UNPAIRED_START_UNCERTAINTY"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(
            &["FLOW_USE_END_IN_UNPAIRED_READS"],
            "only MarkDuplicates reads it",
        ),
        Opt::ignored_bool(
            &["FLOW_USE_UNPAIRED_CLIPPED_END"],
            "only MarkDuplicates reads it",
        ),
        record_edit::COMPRESSION_OPTION,
        record_edit::INDEX_OPTION,
        record_edit::MD5_OPTION,
        crate::registry::REFERENCE_OPTION,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    run(&opts, inv).map(ToolOutput::from)
}

/// The tool on its own: write `OUTPUT` (and its index and MD5 when asked)
/// and return the metrics file for `METRICS_FILE`. Every file is written
/// under a temporary name and renamed at the end, so a failed run leaves
/// none.
pub fn run(opts: &Options, inv: &Invocation) -> Result<MetricsOutput> {
    run_with(opts, inv, &mut NoSplit)
}

/// [`run`] with a hook on each flagged set.
pub fn run_with<S: Split>(
    opts: &Options,
    inv: &Invocation,
    split: &mut S,
) -> Result<MetricsOutput> {
    let write = opts
        .write
        .as_ref()
        .ok_or_else(|| Error::Usage(format!("{}: OUTPUT is required", opts.name)))?;
    record_edit::check_output(write)?;
    check_metrics(&opts.inputs, &opts.metrics, write)?;
    let temp = TempDir::new(opts.tmp_dir.as_deref(), opts.verb);
    let reference = write.reference.as_deref();
    inputs::open(
        &opts.inputs,
        reference,
        inv.threads,
        write.stringency,
        opts.assume_sort_order,
        |mut stream| {
            check_coordinate(&stream.header)?;
            split.start(&stream.header)?;
            let header =
                record_edit::with_version(with_comments(&stream.header, &opts.comments), true);
            let mut out = Out::create(write, &header)?;
            let mut restore = Restore::new(stream.cram, Mode::Rewrite, reference, &stream.header)?;
            let mut sorter =
                RecordSorter::scored(&stream.header, &temp, opts.limits, opts.strategy);
            let mut record = RawRecord::default();
            while stream.next(&mut record)? {
                restore.apply(&mut record)?;
                sorter.push(std::mem::take(&mut record))?;
            }
            let mut walk = SetWalk::new(&stream.header, opts);
            let mut coordinate = RecordSorter::new(Order::Coordinate, &header, &temp, opts.limits);
            mark(sorter, &mut walk, split, &mut |record| {
                coordinate.push(record)
            })?;
            let references = header.reference_sequences().len();
            let (mut sorted, _) = coordinate.finish()?;
            while let Some(mut record) = sorted.next_record()? {
                record_edit::check_reference_ids(&record, references)?;
                out.write(&mut record, Mode::Rewrite)?;
            }
            out.finish(&header, write)?;
            Ok(walk.metrics())
        },
    )
}

/// A usage error for the options a chain step cannot take: the file
/// options of the BAM belong to `write`, `--metrics-file` is required, and
/// the marking options are checked as the tool checks them.
pub fn check_stage(inv: &Invocation) -> Result<()> {
    Options::for_stage(inv).map(|_| ())
}

/// `SimpleMarkDuplicatesWithMateCigar` as a step of a chain: a barrier that
/// holds the stream at its position, which must be coordinate sorted, in
/// both sorts and hands it on in coordinate order. `METRICS_FILE` gets the
/// metrics.
pub fn stage<'t>(inv: &Invocation, frame: &Frame, temp: &'t TempDir) -> Result<Stage<'t>> {
    let opts = Options::for_stage(inv)?;
    stage_with(inv, frame, temp, opts, NoSplit, |_, metrics| metrics.into())
}

/// [`stage`] for a tool built on this one: its options, its set hook, and
/// `finish`, which turns the hook (taken back at the end) and the metrics
/// into the step's output.
pub fn stage_with<'t, S: Split + Send + 't>(
    inv: &Invocation,
    frame: &Frame,
    temp: &'t TempDir,
    opts: Options,
    mut split: S,
    finish: fn(S, MetricsOutput) -> ToolOutput,
) -> Result<Stage<'t>> {
    let mut input = frame.header.clone();
    if let Some(order) = opts.assume_sort_order {
        inputs::set_header_tag(&mut input, HeaderTag::SortOrder, order.name());
    }
    check_coordinate(&input)?;
    split.start(&input)?;
    let header = record_edit::with_version(with_comments(&input, &opts.comments), true);
    Ok(Stage::Barrier(Box::new(Marking {
        split,
        finish,
        sorter: RecordSorter::scored(&input, temp, opts.limits, opts.strategy),
        restore: Restore::new(frame.cram, Mode::Chain, inv.reference(), &frame.header)?,
        walk: SetWalk::new(&input, &opts),
        header,
        temp,
        limits: opts.limits,
        records_in: 0,
    })))
}

/// The barrier of [`stage`].
struct Marking<'t, S> {
    split: S,
    finish: fn(S, MetricsOutput) -> ToolOutput,
    sorter: RecordSorter<'t>,
    restore: Restore,
    walk: SetWalk,
    header: sam::Header,
    temp: &'t TempDir,
    limits: Limits,
    records_in: u64,
}

impl<'t, S: Split + Send + 't> Barrier<'t> for Marking<'t, S> {
    fn push(&mut self, batch: &[RawRecord]) -> Result<()> {
        for record in batch {
            let mut record = record.clone();
            self.records_in += 1;
            self.restore.apply(&mut record)?;
            self.sorter.push(record)?;
        }
        Ok(())
    }

    fn seal(self: Box<Self>) -> Result<Sealed<'t>> {
        let Marking {
            mut split,
            finish,
            sorter,
            mut walk,
            header,
            temp,
            limits,
            records_in,
            ..
        } = *self;
        let mut coordinate = RecordSorter::new(Order::Coordinate, &header, temp, limits);
        let references = header.reference_sequences().len();
        let (mut records_out, mut changed) = (0, 0);
        let first = mark(sorter, &mut walk, &mut split, &mut |mut record| {
            record_edit::check_reference_ids(&record, references)?;
            record.set_codec_bin();
            records_out += 1;
            if record.flags() & DUPLICATE != 0 {
                changed += 1;
            }
            coordinate.push(record)
        })?;
        let (sorted, second) = coordinate.finish()?;
        let spilled = first.spilled_bytes + second.spilled_bytes;
        let levels = first.merge_levels.max(second.merge_levels);
        let mut notes = Vec::new();
        if spilled > 0 {
            notes.push(format!(
                "spilled {spilled} bytes in sorted runs, {levels} merge level{}",
                if levels == 1 { "" } else { "s" }
            ));
        }
        let counters = Counters {
            records_in,
            records_out,
            changed,
        };
        Ok(Sealed {
            header,
            next: Next::Records(Box::new(sorted)),
            products: Products {
                output: finish(split, walk.metrics()),
                counters: Some(counters),
                notes,
                ..Products::default()
            },
        })
    }
}
