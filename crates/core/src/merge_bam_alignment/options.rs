//! The options of `MergeBamAlignment` (Picard 3.5.0): the option table
//! and [`Options::from_invocation`], which checks them in Picard's order:
//! the parser's two exclusions, then `customCommandLineValidation`, then
//! the `MIN_UNCLIPPED_BASES` check of the merger's constructor.

use std::collections::BTreeSet;
use std::path::PathBuf;

use crate::error::{Error, Result};
use crate::header_merge::SortOrder;
use crate::record::Orientation;
use crate::record_edit;
use crate::registry::{Invocation, Opt};
use crate::sam_text::Stringency;

/// The option table: the tool's 33 options, `OUTPUT`, and the common
/// options it acts on.
pub const OPTIONS: &[Opt] = &[
    Opt::rejected(&["INPUT", "I"]),
    Opt::path(
        &["UNMAPPED_BAM", "UNMAPPED"],
        "The unmapped BAM, SAM or CRAM, in query-name order, whose records get the alignments.",
    )
    .required(),
    Opt::path(
        &["ALIGNED_BAM", "ALIGNED"],
        "An aligned SAM, BAM or CRAM, in query-name order; not with READ1_ALIGNED_BAM.",
    )
    .repeated(),
    Opt::path(
        &["READ1_ALIGNED_BAM", "R1_ALIGNED"],
        "An aligned file of the first reads of the pairs; needs READ2_ALIGNED_BAM.",
    )
    .repeated(),
    Opt::path(
        &["READ2_ALIGNED_BAM", "R2_ALIGNED"],
        "An aligned file of the second reads of the pairs; needs READ1_ALIGNED_BAM.",
    )
    .repeated(),
    Opt::path(
        &["OUTPUT", "O"],
        "The merged BAM, SAM text for a name ending in .sam, or a CRAM for one ending in .cram.",
    )
    .written()
    .required(),
    Opt::text(
        &["PROGRAM_RECORD_ID", "PG"],
        "The @PG ID of the aligner, when the aligned file has none; needs PG_VERSION and \
         PG_COMMAND.",
    ),
    Opt::text(
        &["PROGRAM_GROUP_VERSION", "PG_VERSION"],
        "The @PG VN of the aligner.",
    ),
    Opt::text(
        &["PROGRAM_GROUP_COMMAND_LINE", "PG_COMMAND"],
        "The @PG CL of the aligner.",
    ),
    Opt::text(
        &["PROGRAM_GROUP_NAME", "PG_NAME"],
        "The @PG PN of the aligner.",
    ),
    Opt::ignored_bool(
        &["PAIRED_RUN", "PE"],
        "deprecated in Picard, which reads and ignores it",
    ),
    Opt::int(
        &["JUMP_SIZE", "JUMP"],
        "Deprecated: any value makes EXPECTED_ORIENTATIONS RF; not with EXPECTED_ORIENTATIONS.",
    ),
    Opt::bool(
        &["CLIP_ADAPTERS"],
        "Soft clip a read from the adapter position of its XT tag (default true).",
    ),
    Opt::bool(
        &["IS_BISULFITE_SEQUENCE"],
        "Count NM as for bisulfite reads (default false).",
    ),
    Opt::bool(
        &["ALIGNED_READS_ONLY"],
        "Write only reads that have an alignment (default false).",
    ),
    Opt::int(
        &["MAX_INSERTIONS_OR_DELETIONS", "MAX_GAPS"],
        "Alignments with more I and D CIGAR elements are ignored; -1 for no limit (default 1).",
    ),
    Opt::text(
        &["ATTRIBUTES_TO_RETAIN"],
        "A reserved aligner tag (X*, Y*, Z*, lower case) copied all the same.",
    )
    .repeated(),
    Opt::text(
        &["ATTRIBUTES_TO_REMOVE"],
        "An aligner tag not copied; overrides ATTRIBUTES_TO_RETAIN.",
    )
    .repeated(),
    Opt::text(
        &["ATTRIBUTES_TO_REVERSE", "RV"],
        "A tag reversed on a negative-strand read; adds to the default OQ, U2, null clears.",
    )
    .repeated(),
    Opt::text(
        &["ATTRIBUTES_TO_REVERSE_COMPLEMENT", "RC"],
        "A tag reverse complemented on a negative-strand read; adds to the default E2, SQ, null \
         clears.",
    )
    .repeated(),
    Opt::int(
        &["READ1_TRIM", "R1_TRIM"],
        "Bases trimmed from the start of read 1 before alignment (default 0).",
    ),
    Opt::int(
        &["READ2_TRIM", "R2_TRIM"],
        "Bases trimmed from the start of read 2 before alignment (default 0).",
    ),
    Opt::text(
        &["EXPECTED_ORIENTATIONS", "ORIENTATIONS"],
        "FR, RF or TANDEM: an orientation of a proper pair (default FR); not with JUMP_SIZE.",
    )
    .repeated(),
    Opt::bool(
        &["ALIGNER_PROPER_PAIR_FLAGS"],
        "Keep the aligner's proper-pair flag (default false).",
    ),
    Opt::text(
        &["SORT_ORDER", "SO"],
        "coordinate, queryname, unsorted, duplicate or unknown (default coordinate).",
    ),
    Opt::text(
        &["PRIMARY_ALIGNMENT_STRATEGY"],
        "BestMapq, EarliestFragment, BestEndMapq or MostDistant (default BestMapq).",
    ),
    Opt::bool(
        &["CLIP_OVERLAPPING_READS"],
        "Soft clip each read of a pair so it ends at its mate's 5' end (default true).",
    ),
    Opt::bool(
        &["HARD_CLIP_OVERLAPPING_READS"],
        "Then hard clip the unclipped ends, the bases kept in XB and XQ (default false).",
    ),
    Opt::bool(
        &["INCLUDE_SECONDARY_ALIGNMENTS"],
        "Write secondary alignments (default true).",
    ),
    Opt::bool(&["ADD_MATE_CIGAR", "MC"], "Set the MC tag (default true)."),
    Opt::bool(
        &["UNMAP_CONTAMINANT_READS", "UNMAP_CONTAM"],
        "Unmap reads clipped on both sides below MIN_UNCLIPPED_BASES (default false).",
    ),
    Opt::int(
        &["MIN_UNCLIPPED_BASES"],
        "Aligned bases a read clipped on both sides needs to stay mapped, 0 or more (default 32).",
    ),
    Opt::text(
        &["MATCHING_DICTIONARY_TAGS"],
        "An @SQ tag that must agree between the aligned file and the reference .dict; adds to \
         the default M5, LN, null clears; M5 and LN must stay.",
    )
    .repeated(),
    Opt::text(
        &["UNMAPPED_READ_STRATEGY"],
        "COPY_TO_TAG, DO_NOT_CHANGE, DO_NOT_CHANGE_INVALID or MOVE_TO_TAG: what an unmapped \
         contaminant keeps (default DO_NOT_CHANGE).",
    ),
    Opt::bool(
        &["ADD_PG_TAG_TO_READS"],
        "Set PG on every read when there is a program record (default true).",
    ),
    record_edit::COMPRESSION_OPTION,
    record_edit::INDEX_OPTION,
    record_edit::MD5_OPTION,
    Opt::int(
        &["MAX_RECORDS_IN_RAM"],
        "Records held before a coordinate sort spills to TMP_DIR, 1 or more (default 500000).",
    ),
    Opt::path(
        &["TMP_DIR"],
        "Directory for spilled runs (default: the system temporary directory).",
    )
    .repeated(),
    Opt::rejected(&["ASSUME_SORTED", "AS"]),
    Opt::path(
        &["REFERENCE_SEQUENCE", "R"],
        "Reference FASTA with its .fai and .dict.",
    )
    .required(),
];

/// Picard's `MAX_RECORDS_IN_RAM` default, also the fixed bound of the
/// retry's query-name sort (`AbstractAlignmentMerger.MAX_RECORDS_IN_RAM`).
pub const DEFAULT_RECORDS_IN_RAM: usize = 500_000;

/// `PRIMARY_ALIGNMENT_STRATEGY`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    BestMapq,
    EarliestFragment,
    BestEndMapq,
    MostDistant,
}

impl Strategy {
    pub fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "BestMapq" => Self::BestMapq,
            "EarliestFragment" => Self::EarliestFragment,
            "BestEndMapq" => Self::BestEndMapq,
            "MostDistant" => Self::MostDistant,
            _ => return None,
        })
    }
}

/// `AbstractAlignmentMerger.UnmappingReadStrategy`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UnmappingStrategy {
    CopyToTag,
    DoNotChange,
    DoNotChangeInvalid,
    MoveToTag,
}

impl UnmappingStrategy {
    pub fn parse(text: &str) -> Option<Self> {
        Some(match text {
            "COPY_TO_TAG" => Self::CopyToTag,
            "DO_NOT_CHANGE" => Self::DoNotChange,
            "DO_NOT_CHANGE_INVALID" => Self::DoNotChangeInvalid,
            "MOVE_TO_TAG" => Self::MoveToTag,
            _ => return None,
        })
    }
}

/// The options of one run.
#[derive(Clone, Debug)]
pub struct Options {
    pub unmapped_bam: PathBuf,
    pub aligned: Vec<PathBuf>,
    pub read1_aligned: Vec<PathBuf>,
    pub read2_aligned: Vec<PathBuf>,
    pub output: PathBuf,
    pub reference: PathBuf,
    pub program_record_id: Option<String>,
    pub program_group_version: Option<String>,
    pub program_group_command_line: Option<String>,
    pub program_group_name: Option<String>,
    pub clip_adapters: bool,
    pub bisulfite: bool,
    pub aligned_reads_only: bool,
    /// `MAX_INSERTIONS_OR_DELETIONS`, -1 for no limit.
    pub max_gaps: i32,
    /// `ATTRIBUTES_TO_RETAIN` less the tags of `ATTRIBUTES_TO_REMOVE`.
    pub attributes_to_retain: Vec<String>,
    pub attributes_to_remove: Vec<String>,
    /// `TreeSet`s: iterated in `String.compareTo` order.
    pub attributes_to_reverse: BTreeSet<String>,
    pub attributes_to_reverse_complement: BTreeSet<String>,
    pub read1_trim: i32,
    pub read2_trim: i32,
    /// `EXPECTED_ORIENTATIONS`: `[RF]` with `JUMP_SIZE`, `[FR]` when empty.
    pub orientations: Vec<Orientation>,
    pub aligner_proper_pair_flags: bool,
    pub sort_order: SortOrder,
    pub strategy: Strategy,
    pub clip_overlapping_reads: bool,
    pub hard_clip_overlapping_reads: bool,
    pub include_secondary: bool,
    pub add_mate_cigar: bool,
    pub unmap_contaminant_reads: bool,
    pub min_unclipped_bases: i32,
    pub matching_dictionary_tags: Vec<String>,
    pub unmapped_read_strategy: UnmappingStrategy,
    pub add_pg_tag_to_reads: bool,
    pub compression_level: u8,
    pub create_index: bool,
    pub create_md5: bool,
    pub max_records_in_ram: usize,
    pub tmp_dir: Option<PathBuf>,
    pub threads: usize,
    pub stringency: Stringency,
}

/// Barclay's message for an enum value it does not know.
fn not_valid(value: &str, enumeration: &str) -> Error {
    Error::Usage(format!(
        "ERROR: '{value}' is not a valid value for {enumeration}."
    ))
}

/// A Picard `String` option: `null` is none.
fn text_or_null(inv: &Invocation, name: &str) -> Option<String> {
    inv.get(name)
        .filter(|text| *text != "null")
        .map(str::to_owned)
}

/// A Picard `int` option.
fn int(inv: &Invocation, name: &str, default: i32) -> Result<i32> {
    match inv.get(name) {
        None => Ok(default),
        Some(text) => crate::java::parse_integer(text, 32)
            .map(|v| v as i32)
            .map_err(|e| Error::Usage(format!("{name}={text}: {e}"))),
    }
}

/// A Picard collection of texts: each value adds to `default`, `null`
/// empties it.
fn texts(inv: &Invocation, name: &str, default: &[&str]) -> Result<Vec<String>> {
    inv.list(
        name,
        default.iter().map(|s| (*s).to_owned()).collect(),
        |text| Ok(text.to_owned()),
    )
}

/// The paths of a repeated path option, `null` emptying the list.
fn paths(inv: &Invocation, name: &str) -> Result<Vec<PathBuf>> {
    inv.list(name, Vec::new(), |text| Ok(PathBuf::from(text)))
}

impl Options {
    /// The options of `inv`, checked in Picard's order.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let aligned = paths(inv, "ALIGNED_BAM")?;
        let read1_aligned = paths(inv, "READ1_ALIGNED_BAM")?;
        let read2_aligned = paths(inv, "READ2_ALIGNED_BAM")?;
        if !inv.all("ALIGNED_BAM").is_empty()
            && !(inv.all("READ1_ALIGNED_BAM").is_empty() && inv.all("READ2_ALIGNED_BAM").is_empty())
        {
            return Err(Error::Usage(
                "ERROR: Option 'ALIGNED_BAM' cannot be used in conjunction with option(s) \
                 READ1_ALIGNED_BAM READ2_ALIGNED_BAM"
                    .to_owned(),
            ));
        }
        if inv.get("JUMP_SIZE").is_some() && !inv.all("EXPECTED_ORIENTATIONS").is_empty() {
            return Err(Error::Usage(
                "ERROR: Option 'JUMP_SIZE' cannot be used in conjunction with option(s) \
                 EXPECTED_ORIENTATIONS"
                    .to_owned(),
            ));
        }
        let unmapped_bam = inv
            .get("UNMAPPED_BAM")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("UNMAPPED_BAM is required".to_owned()))?;
        let output = inv
            .get("OUTPUT")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
        let reference = inv
            .reference()
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("REFERENCE_SEQUENCE is required".to_owned()))?;
        let program_record_id = text_or_null(inv, "PROGRAM_RECORD_ID");
        let program_group_version = text_or_null(inv, "PROGRAM_GROUP_VERSION");
        let program_group_command_line = text_or_null(inv, "PROGRAM_GROUP_COMMAND_LINE");
        let program_group_name = text_or_null(inv, "PROGRAM_GROUP_NAME");
        let jump_size = match inv.get("JUMP_SIZE").filter(|t| *t != "null") {
            None => None,
            Some(_) => Some(int(inv, "JUMP_SIZE", 0)?),
        };
        let orientations = inv.list("EXPECTED_ORIENTATIONS", Vec::new(), |text| {
            text.parse::<Orientation>()
                .map_err(|_| not_valid(text, "PairOrientation"))
        })?;
        let sort_order = match inv.get("SORT_ORDER") {
            None => SortOrder::Coordinate,
            Some(text) => SortOrder::parse(text).ok_or_else(|| not_valid(text, "SortOrder"))?,
        };
        let strategy = match inv.get("PRIMARY_ALIGNMENT_STRATEGY") {
            None => Strategy::BestMapq,
            Some(text) => {
                Strategy::parse(text).ok_or_else(|| not_valid(text, "PrimaryAlignmentStrategy"))?
            }
        };
        let unmapped_read_strategy = match inv.get("UNMAPPED_READ_STRATEGY") {
            None => UnmappingStrategy::DoNotChange,
            Some(text) => UnmappingStrategy::parse(text)
                .ok_or_else(|| not_valid(text, "UnmappingReadStrategy"))?,
        };
        let max_gaps = int(inv, "MAX_INSERTIONS_OR_DELETIONS", 1)?;
        let read1_trim = int(inv, "READ1_TRIM", 0)?;
        let read2_trim = int(inv, "READ2_TRIM", 0)?;
        let min_unclipped_bases = int(inv, "MIN_UNCLIPPED_BASES", 32)?;
        let mut attributes_to_retain = texts(inv, "ATTRIBUTES_TO_RETAIN", &[])?;
        let attributes_to_remove = texts(inv, "ATTRIBUTES_TO_REMOVE", &[])?;
        for tag in &attributes_to_remove {
            if let Some(at) = attributes_to_retain.iter().position(|t| t == tag) {
                attributes_to_retain.remove(at);
            }
        }
        let attributes_to_reverse = texts(inv, "ATTRIBUTES_TO_REVERSE", &["OQ", "U2"])?
            .into_iter()
            .collect();
        let attributes_to_reverse_complement =
            texts(inv, "ATTRIBUTES_TO_REVERSE_COMPLEMENT", &["E2", "SQ"])?
                .into_iter()
                .collect();
        let matching_dictionary_tags = texts(inv, "MATCHING_DICTIONARY_TAGS", &["M5", "LN"])?;
        let level: i64 = inv.parse("COMPRESSION_LEVEL", 5)?;
        let compression_level = u8::try_from(level)
            .ok()
            .filter(|l| *l <= 9)
            .ok_or_else(|| Error::Usage(format!("COMPRESSION_LEVEL={level}: expected 0 to 9")))?;
        let records: i64 = inv.parse("MAX_RECORDS_IN_RAM", DEFAULT_RECORDS_IN_RAM as i64)?;
        let max_records_in_ram = usize::try_from(records)
            .ok()
            .filter(|n| *n >= 1)
            .ok_or_else(|| {
                Error::Usage(format!("MAX_RECORDS_IN_RAM={records}: expected 1 or more"))
            })?;

        // customCommandLineValidation.
        let programs = [
            &program_record_id,
            &program_group_version,
            &program_group_command_line,
        ];
        if programs.iter().any(|p| p.is_some()) && programs.iter().any(|p| p.is_none()) {
            return Err(Error::Usage(
                "PROGRAM_RECORD_ID, PROGRAM_GROUP_VERSION, and PROGRAM_GROUP_COMMAND_LINE must all \
                 be supplied or none should be included."
                    .to_owned(),
            ));
        }
        let (r1, r2) = (!read1_aligned.is_empty(), !read2_aligned.is_empty());
        if r1 != r2 {
            return Err(Error::Usage(
                "READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must both be supplied or neither should \
                 be included.  For single-end read use ALIGNED_BAM."
                    .to_owned(),
            ));
        }
        if aligned.is_empty() && !(r1 && r2) {
            return Err(Error::Usage(
                "Either ALIGNED_BAM or the combination of READ1_ALIGNED_BAM and READ2_ALIGNED_BAM \
                 must be supplied."
                    .to_owned(),
            ));
        }
        if min_unclipped_bases < 0 {
            return Err(Error::Metric(
                "unclippedBasesThreshold must be non-negative".to_owned(),
            ));
        }
        let orientations = if jump_size.is_some() {
            vec![Orientation::Rf]
        } else if orientations.is_empty() {
            vec![Orientation::Fr]
        } else {
            orientations
        };
        Ok(Self {
            unmapped_bam,
            aligned,
            read1_aligned,
            read2_aligned,
            output,
            reference,
            program_record_id,
            program_group_version,
            program_group_command_line,
            program_group_name,
            clip_adapters: inv.flag("CLIP_ADAPTERS", true)?,
            bisulfite: inv.flag("IS_BISULFITE_SEQUENCE", false)?,
            aligned_reads_only: inv.flag("ALIGNED_READS_ONLY", false)?,
            max_gaps,
            attributes_to_retain,
            attributes_to_remove,
            attributes_to_reverse,
            attributes_to_reverse_complement,
            read1_trim,
            read2_trim,
            orientations,
            aligner_proper_pair_flags: inv.flag("ALIGNER_PROPER_PAIR_FLAGS", false)?,
            sort_order,
            strategy,
            clip_overlapping_reads: inv.flag("CLIP_OVERLAPPING_READS", true)?,
            hard_clip_overlapping_reads: inv.flag("HARD_CLIP_OVERLAPPING_READS", false)?,
            include_secondary: inv.flag("INCLUDE_SECONDARY_ALIGNMENTS", true)?,
            add_mate_cigar: inv.flag("ADD_MATE_CIGAR", true)?,
            unmap_contaminant_reads: inv.flag("UNMAP_CONTAMINANT_READS", false)?,
            min_unclipped_bases,
            matching_dictionary_tags,
            unmapped_read_strategy,
            add_pg_tag_to_reads: inv.flag("ADD_PG_TAG_TO_READS", true)?,
            compression_level,
            create_index: inv.flag("CREATE_INDEX", false)?,
            create_md5: inv.flag("CREATE_MD5_FILE", false)?,
            max_records_in_ram,
            tmp_dir: inv.all("TMP_DIR").first().map(PathBuf::from),
            threads: inv.threads,
            stringency: inv.stringency()?,
        })
    }

    /// True when the aligned records come in two files per end
    /// (`READ1_ALIGNED_BAM`, `READ2_ALIGNED_BAM`).
    pub fn separate_ends(&self) -> bool {
        self.aligned.is_empty()
    }

    /// Every aligned file, `ALIGNED_BAM` or read 1 then read 2.
    pub fn aligned_files(&self) -> Vec<PathBuf> {
        if self.separate_ends() {
            self.read1_aligned
                .iter()
                .chain(&self.read2_aligned)
                .cloned()
                .collect()
        } else {
            self.aligned.clone()
        }
    }
}
