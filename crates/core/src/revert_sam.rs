//! `RevertSam`, mirroring Picard 3.5.0 (`picard.sam.RevertSam`): an
//! unaligned BAM from an aligned one.
//!
//! Each primary record (secondary and supplementary records are dropped)
//! gets, in order ([`edit::Revert`]): `QUAL` from `OQ` and `OQ` removed
//! (`RESTORE_ORIGINAL_QUALITIES`, default true; an empty `OQ` is no `OQ`),
//! the duplicate flag cleared (`REMOVE_DUPLICATE_INFORMATION`), and with
//! `REMOVE_ALIGNMENT_INFORMATION` (default true): a reverse-strand read
//! reverse complemented (bases, qualities, the tags of
//! `ATTRIBUTE_TO_REVERSE_COMPLEMENT`, default `E2` and `SQ`, and of
//! `ATTRIBUTE_TO_REVERSE`, default `OQ` and `U2`), no reference, start,
//! CIGAR, mapping quality, mate or template length, flags 0x4 set, 0x2,
//! 0x10, 0x20 and 0x100 cleared, 0x8 set on a paired read; the hard clips
//! of `XB` and `XQ` appended (`RESTORE_HARDCLIPS`, default true); the tags
//! of `ATTRIBUTE_TO_CLEAR` removed (default `NM`, `UQ`, `PG`, `MD`, `MQ`,
//! `SA`, `MC`, `AS`). Every record is encoded again as htsjdk encodes it:
//! tags in [`crate::bam_raw::Tags`] order and widths, `bin` 0 when
//! unplaced.
//!
//! The header ([`edit::out_header`]): `@HD VN:1.6 SO:<SORT_ORDER>`
//! (default queryname), `@SQ` and `@PG` only when alignments are kept, the
//! `@RG` lines with `SM` from `SAMPLE_ALIAS` and `LB` from `LIBRARY_NAME`,
//! no `@CO`. The writer is presorted when the input's `SO` is
//! `SORT_ORDER` (or with `SANITIZE`): records go out as read and the order
//! is checked; otherwise `queryname`, `coordinate` and `duplicate` are
//! sorted ([`crate::sam_sort`], `MAX_RECORDS_IN_RAM`, `TMP_DIR`) and
//! `unsorted` is written as read. `SORT_ORDER=unknown` on an input of
//! another order is refused before any file is made (Picard fails at close
//! with a `ClassCastException`).
//!
//! `SANITIZE` ([`sanitize`]): the quality format of each read group is
//! detected from its first 10,000 records; the records are sorted by name
//! and each name's records kept when they make one pair or one unpaired
//! read (or, with `KEEP_FIRST_DUPLICATE`, its first pair or first read),
//! else discarded; a read with bases and qualities of two lengths is
//! discarded; an `Illumina` read group's qualities are lowered by 31. More
//! than `MAX_DISCARD_FRACTION` discarded fails, and the run writes no
//! file (Picard leaves its complete output).
//!
//! `OUTPUT_BY_READGROUP`: one file per `@RG`, named `OUTPUT/<ID>.<ext>`
//! (`OUTPUT_BY_READGROUP_FILE_FORMAT`) or by `OUTPUT_MAP`, each with its
//! own `@RG` line, written through [`crate::split_sam::Fanout`] and renamed
//! into place as one set. A CRAM per read group is refused.
//!
//! In a chain ([`stage`]) the step is a transform that leaves `reverted`: a
//! barrier that sorts when `SORT_ORDER` is not the stream's order,
//! streaming otherwise. `SANITIZE` and `OUTPUT_BY_READGROUP` are refused
//! there.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use noodles::sam;

use crate::bam_raw::RawRecord;
use crate::cram::Kind;
use crate::error::{Error, Result};
use crate::header_merge::SortOrder;
use crate::metric::ToolOutput;
use crate::record_edit::{self, Mode, Out, Reorder, Restore, WriterOrder};
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_order::Order;
use crate::sam_sort::{Limits, RecordSorter};
use crate::spill::TempDir;
use crate::split_sam::{Fanout, Format, WriterOptions};
use crate::stage::{Frame, Stage, WriteFormat};

pub mod edit;
pub mod sanitize;

use edit::{EditOptions, HeaderOptions, Revert};
use sanitize::{Detection, Tally};

pub const TOOL: Tool = Tool {
    name: "RevertSam",
    summary: "no rows; OUTPUT gets every primary record unaligned: QUAL restored from OQ, the \
              duplicate flag cleared, reverse-strand reads reverse complemented, no placement, \
              CIGAR or mate, hard clips restored from XB and XQ, the alignment tags cleared, \
              in SORT_ORDER (default queryname): a BAM, SAM text for a name ending in .sam, or \
              a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram. With \
              OUTPUT_BY_READGROUP, one file per read group.",
    options: &[
        Opt::path(
            &["OUTPUT", "O"],
            "The file to write; with OUTPUT_BY_READGROUP an existing directory that gets one \
             file per read group. Give OUTPUT or OUTPUT_MAP.",
        )
        .written(),
        Opt::path(
            &["OUTPUT_MAP", "OM"],
            "With OUTPUT_BY_READGROUP: a tab-separated file with the columns READ_GROUP_ID and \
             OUTPUT naming the file of each read group.",
        ),
        Opt::bool(
            &["OUTPUT_BY_READGROUP", "OBR"],
            "Write one file per read group (default false).",
        ),
        Opt::text(
            &["OUTPUT_BY_READGROUP_FILE_FORMAT", "OBRFF"],
            "The format of the files named from OUTPUT: sam, bam, cram or dynamic, the \
             input's (default dynamic).",
        ),
        Opt::text(
            &["SORT_ORDER", "SO"],
            "The order of the output: unsorted, queryname, coordinate, duplicate or unknown \
             (default queryname).",
        ),
        Opt::bool(
            &["RESTORE_ORIGINAL_QUALITIES", "OQ"],
            "Replace QUAL by the OQ tag where a record has one, and remove OQ (default true).",
        ),
        Opt::bool(
            &["REMOVE_DUPLICATE_INFORMATION"],
            "Clear the duplicate flag (default true).",
        ),
        Opt::bool(
            &["REMOVE_ALIGNMENT_INFORMATION"],
            "Remove the placement, CIGAR, mapping quality and mate of each record and reverse \
             complement reverse-strand reads (default true).",
        ),
        Opt::text(
            &["ATTRIBUTE_TO_CLEAR"],
            "A tag to remove from each record; each adds to NM, UQ, PG, MD, MQ, SA, MC and AS, \
             null clears the list.",
        )
        .repeated(),
        Opt::text(
            &["ATTRIBUTE_TO_REVERSE", "RV"],
            "A tag reversed on a reverse-strand read; each adds to OQ and U2, null clears the \
             list.",
        )
        .repeated(),
        Opt::text(
            &["ATTRIBUTE_TO_REVERSE_COMPLEMENT", "RC"],
            "A tag reverse complemented on a reverse-strand read; each adds to E2 and SQ, null \
             clears the list.",
        )
        .repeated(),
        Opt::bool(
            &["RESTORE_HARDCLIPS", "RHC"],
            "Append the hard-clipped bases and qualities of the XB and XQ tags (default true).",
        ),
        Opt::bool(
            &["SANITIZE"],
            "Keep only the read names that make one pair or one unpaired read, and lower \
             Illumina 1.3 qualities to Phred+33; needs SORT_ORDER=queryname (default false).",
        ),
        Opt::float(
            &["MAX_DISCARD_FRACTION"],
            "With SANITIZE: fail when more than this fraction of the reads is discarded \
             (default 0.01).",
        ),
        Opt::bool(
            &["KEEP_FIRST_DUPLICATE"],
            "With SANITIZE: keep the first pair or read of a name that has several (default \
             false).",
        ),
        Opt::text(
            &["SAMPLE_ALIAS", "ALIAS"],
            "Set SM of every read group; the read groups must share one sample.",
        ),
        Opt::text(
            &["LIBRARY_NAME", "LIB"],
            "Set LB of every read group; the read groups must share one library.",
        ),
        record_edit::COMPRESSION_OPTION,
        record_edit::INDEX_OPTION,
        record_edit::MD5_OPTION,
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Records held in memory before a sorted run spills to TMP_DIR, 1 or more (default \
             500000).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the spilled runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        crate::registry::REFERENCE_OPTION,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The default `ATTRIBUTE_TO_CLEAR`.
pub const DEFAULT_CLEAR: [&str; 8] = ["NM", "UQ", "PG", "MD", "MQ", "SA", "MC", "AS"];
/// The default `ATTRIBUTE_TO_REVERSE`.
pub const DEFAULT_REVERSE: [&str; 2] = ["OQ", "U2"];
/// The default `ATTRIBUTE_TO_REVERSE_COMPLEMENT`.
pub const DEFAULT_REVERSE_COMPLEMENT: [&str; 2] = ["E2", "SQ"];
/// The largest `OUTPUT_MAP` read whole.
const MAX_MAP_BYTES: u64 = 64 << 20;

/// A Picard collection option: the defaults, each value added, `null`
/// clearing what is there; a set keeps the first of a repeated value.
fn collection(inv: &Invocation, key: &str, defaults: &[&str], set: bool) -> Vec<String> {
    let mut values: Vec<String> = defaults.iter().map(|s| (*s).to_owned()).collect();
    for value in inv.all(key) {
        if value == "null" {
            values.clear();
        } else if !(set && values.iter().any(|v| v == value)) {
            values.push(value.to_owned());
        }
    }
    values
}

/// `OUTPUT_BY_READGROUP_FILE_FORMAT`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FileType {
    Sam,
    Bam,
    Cram,
    Dynamic,
}

impl FileType {
    fn parse(text: &str) -> Result<Self> {
        Ok(match text {
            "sam" => Self::Sam,
            "bam" => Self::Bam,
            "cram" => Self::Cram,
            "dynamic" => Self::Dynamic,
            other => {
                return Err(Error::Usage(format!(
                    "OUTPUT_BY_READGROUP_FILE_FORMAT={other}: expected sam, bam, cram or dynamic"
                )));
            }
        })
    }

    /// The extension of a file named from `OUTPUT` (`getDefaultExtension`
    /// for `dynamic`).
    fn extension(self, input: &Path) -> &'static str {
        match self {
            Self::Sam => ".sam",
            Self::Bam => ".bam",
            Self::Cram => ".cram",
            Self::Dynamic => {
                let name = input.to_string_lossy();
                if name.ends_with(".sam") {
                    ".sam"
                } else if name.ends_with(".cram") {
                    ".cram"
                } else {
                    ".bam"
                }
            }
        }
    }
}

/// Every option of RevertSam.
#[derive(Clone, Debug)]
pub struct Options {
    pub input: PathBuf,
    pub output: Option<PathBuf>,
    pub output_map: Option<PathBuf>,
    pub by_read_group: bool,
    file_type: FileType,
    pub order: SortOrder,
    pub edit: EditOptions,
    pub max_discard: f64,
    pub keep_first: bool,
    pub sample_alias: Option<String>,
    pub library_name: Option<String>,
}

impl Options {
    /// The options of `inv`, with the parser's checks of `OUTPUT` and
    /// `OUTPUT_MAP`; `customCommandLineValidation` is [`Options::validate`].
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let order = match inv.get("SORT_ORDER") {
            None => SortOrder::Queryname,
            Some(value) => SortOrder::parse(value).ok_or_else(|| {
                Error::Usage(format!("'{value}' is not a valid value for SortOrder."))
            })?,
        };
        let text = |key| inv.get(key).filter(|v| *v != "null").map(str::to_owned);
        let sanitize = inv.flag("SANITIZE", false)?;
        Ok(Self {
            input: inv.input.clone(),
            output: inv.get("OUTPUT").map(PathBuf::from),
            output_map: inv.get("OUTPUT_MAP").map(PathBuf::from),
            by_read_group: inv.flag("OUTPUT_BY_READGROUP", false)?,
            file_type: FileType::parse(
                inv.get("OUTPUT_BY_READGROUP_FILE_FORMAT")
                    .unwrap_or("dynamic"),
            )?,
            order,
            edit: EditOptions {
                restore_qualities: inv.flag("RESTORE_ORIGINAL_QUALITIES", true)?,
                remove_duplicates: inv.flag("REMOVE_DUPLICATE_INFORMATION", true)?,
                remove_alignment: inv.flag("REMOVE_ALIGNMENT_INFORMATION", true)?,
                restore_hardclips: inv.flag("RESTORE_HARDCLIPS", true)?,
                clear: collection(inv, "ATTRIBUTE_TO_CLEAR", &DEFAULT_CLEAR, false),
                reverse: collection(inv, "ATTRIBUTE_TO_REVERSE", &DEFAULT_REVERSE, true),
                reverse_complement: collection(
                    inv,
                    "ATTRIBUTE_TO_REVERSE_COMPLEMENT",
                    &DEFAULT_REVERSE_COMPLEMENT,
                    true,
                ),
                sanitize,
            },
            max_discard: inv.parse("MAX_DISCARD_FRACTION", 0.01)?,
            keep_first: inv.flag("KEEP_FIRST_DUPLICATE", false)?,
            sample_alias: text("SAMPLE_ALIAS"),
            library_name: text("LIBRARY_NAME"),
        })
    }

    /// The parser's rule (exactly one of `OUTPUT` and `OUTPUT_MAP`), then
    /// `customCommandLineValidation`: every error, one per line.
    pub fn validate(&self) -> Result<()> {
        match (&self.output, &self.output_map) {
            (None, None) => {
                return Err(Error::Usage(
                    "Option 'OUTPUT' is required unless any of [OUTPUT_MAP] are specified."
                        .to_owned(),
                ));
            }
            (Some(_), Some(_)) => {
                return Err(Error::Usage(
                    "Option 'OUTPUT' cannot be used in conjunction with option(s) OUTPUT_MAP"
                        .to_owned(),
                ));
            }
            _ => {}
        }
        let mut errors = Vec::new();
        if self.edit.sanitize && self.order != SortOrder::Queryname {
            errors.push(
                "SORT_ORDER must be queryname when sanitization is enabled with SANITIZE=true."
                    .to_owned(),
            );
        }
        if self.by_read_group {
            if let Some(output) = &self.output
                && !output.is_dir()
            {
                errors.push(format!(
                    "When OUTPUT_BY_READGROUP=true and OUTPUT is provided, it must be a \
                     directory: {}",
                    output.display()
                ));
            }
            if let Some(map) = &self.output_map {
                match std::fs::File::open(map) {
                    Err(_) => errors.push(format!("Cannot read OUTPUT_MAP {}", map.display())),
                    Ok(_) => {
                        if let Err(e) = read_output_map(map) {
                            errors.push(e);
                        }
                    }
                }
            }
        } else {
            if self.output_map.is_some() {
                errors.push(
                    "Cannot provide OUTPUT_MAP when OUTPUT_BY_READGROUP=false. Provide OUTPUT \
                     instead."
                        .to_owned(),
                );
                if self.output.is_none() {
                    errors.push("OUTPUT is required when OUTPUT_BY_READGROUP=false".to_owned());
                }
            }
            if let Some(output) = &self.output
                && output.is_dir()
            {
                errors.push(format!(
                    "OUTPUT {} should not be a directory when OUTPUT_BY_READGROUP=false",
                    output.display()
                ));
            }
        }
        if self.keep_first && !self.edit.sanitize {
            errors.push("KEEP_FIRST_DUPLICATE cannot be used without SANITIZE".to_owned());
        }
        if errors.is_empty() {
            Ok(())
        } else {
            Err(Error::Usage(errors.join("\n")))
        }
    }

    fn header_options(&self) -> HeaderOptions {
        HeaderOptions {
            order: self.order,
            remove_alignment: self.edit.remove_alignment,
            sample_alias: self.sample_alias.clone(),
            library_name: self.library_name.clone(),
        }
    }
}

/// `readOutputMap`: a tab-separated file whose header holds the columns
/// `READ_GROUP_ID` then `OUTPUT`; each row maps a read group id to its
/// file, a later row of an id replacing an earlier one. The error is
/// Picard's sentence.
fn read_output_map(path: &Path) -> std::result::Result<Vec<(String, PathBuf)>, String> {
    let invalid = || {
        format!(
            "Invalid header: {}. Must be a tab-separated file with READ_GROUP_ID as first \
             column and OUTPUT as second column.",
            path.display()
        )
    };
    let size = std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    if size > MAX_MAP_BYTES {
        return Err(format!(
            "OUTPUT_MAP {}: {size} bytes, over the {MAX_MAP_BYTES} bammetrics reads",
            path.display()
        ));
    }
    let text = std::fs::read(path)
        .map_err(|e| format!("Cannot read OUTPUT_MAP {}: {e}", path.display()))?;
    let text = String::from_utf8_lossy(&text);
    let mut lines = text.lines().filter(|line| !line.trim().is_empty());
    let header: Vec<&str> = lines.next().ok_or_else(invalid)?.split('\t').collect();
    if header.len() < 2 || header[0] != "READ_GROUP_ID" || header[1] != "OUTPUT" {
        return Err(invalid());
    }
    let mut rows: Vec<(String, PathBuf)> = Vec::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 2 {
            return Err(format!(
                "OUTPUT_MAP {}: the line '{line}' has fewer than two columns",
                path.display()
            ));
        }
        let output = PathBuf::from(fields[1]);
        match rows.iter_mut().find(|(id, _)| id == fields[0]) {
            Some(row) => row.1 = output,
            None => rows.push((fields[0].to_owned(), output)),
        }
    }
    Ok(rows)
}

/// Java's `HashMap.toString` of the read group files:
/// `{id=/absolute/path, ...}`.
fn map_text(rows: &[(String, PathBuf)]) -> String {
    let keys: Vec<&str> = rows.iter().map(|(id, _)| id.as_str()).collect();
    let items: Vec<String> = crate::java::hash_map_order(&keys)
        .into_iter()
        .map(|at| {
            let path = std::path::absolute(&rows[at].1).unwrap_or_else(|_| rows[at].1.clone());
            format!("{}={}", rows[at].0, path.display())
        })
        .collect();
    format!("{{{}}}", items.join(", "))
}

/// An `@RG` `ID` becomes a file name under `OUTPUT`: one that holds `/` or
/// NUL, or is `.` or `..`, would write outside the directory (D-row: Picard
/// joins the name unchecked).
fn refuse_escaping_id(id: &str) -> Result<()> {
    if id.contains(['/', '\0']) || id == "." || id == ".." {
        return Err(Error::Usage(format!(
            "OUTPUT_BY_READGROUP: the read group ID {id:?} cannot name a file under OUTPUT; \
             give OUTPUT_MAP a file for it"
        )));
    }
    Ok(())
}

/// The file of each read group of `header`, in header order.
fn group_files(options: &Options, header: &sam::Header) -> Result<Vec<(Vec<u8>, PathBuf)>> {
    let ids: Vec<Vec<u8>> = header.read_groups().keys().map(|id| id.to_vec()).collect();
    if ids.is_empty() {
        return Err(Error::Metric(format!(
            "{} does not contain Read Groups",
            options.input.display()
        )));
    }
    let rows = match (&options.output_map, &options.output) {
        (Some(map), _) => read_output_map(map).map_err(Error::Usage)?,
        (None, Some(dir)) => {
            let ext = options.file_type.extension(&options.input);
            let mut rows = Vec::with_capacity(ids.len());
            for id in &ids {
                let id = String::from_utf8_lossy(id).into_owned();
                refuse_escaping_id(&id)?;
                let file = dir.join(format!("{id}{ext}"));
                rows.push((id, file));
            }
            rows
        }
        (None, None) => unreachable!("validated"),
    };
    let mut files = Vec::with_capacity(ids.len());
    for id in &ids {
        let text = String::from_utf8_lossy(id);
        match rows.iter().find(|(row, _)| *row == text) {
            Some((_, path)) => files.push((id.clone(), path.clone())),
            None => {
                return Err(Error::Usage(format!(
                    "Read group id {text} not found in OUTPUT_MAP {}",
                    map_text(&rows)
                )));
            }
        }
    }
    if let Some((id, _)) = rows
        .iter()
        .find(|(row, _)| !ids.iter().any(|id| id.as_slice() == row.as_bytes()))
    {
        return Err(Error::Usage(format!(
            "OUTPUT_MAP names the read group {id}, which the header of {} lacks (Picard: \
             NullPointerException after it made the files before it)",
            options.input.display()
        )));
    }
    for (_, path) in &files {
        if WriteFormat::of(path) == WriteFormat::Cram {
            return Err(Error::Usage(format!(
                "{}: bammetrics writes no CRAM per read group; write BAM files and convert \
                 each with sam-format-converter",
                path.display()
            )));
        }
    }
    Ok(files)
}

/// Where the reverted records go.
enum Sink<'o> {
    One(Out, &'o record_edit::Options),
    Groups {
        fanout: Fanout,
        index: HashMap<Vec<u8>, usize>,
    },
}

impl Sink<'_> {
    fn write(&mut self, record: &mut RawRecord) -> Result<()> {
        match self {
            Self::One(out, _) => out.write(record, Mode::Rewrite),
            Self::Groups { fanout, index } => {
                let at = sanitize::read_group(record)?
                    .and_then(|id| index.get(&id).copied())
                    .ok_or_else(|| {
                        edit::failure(
                            record,
                            "OUTPUT_BY_READGROUP: its RG names no read group of the header \
                             (Picard: NullPointerException)",
                        )
                    })?;
                record.set_codec_bin();
                fanout.write(at, record)
            }
        }
    }

    fn finish(self, header: &sam::Header) -> Result<()> {
        match self {
            Self::One(out, opts) => out.finish(header, opts),
            Self::Groups { fanout, .. } => fanout.finish().map(|_| ()),
        }
    }
}

/// The sort between the edit and the file: none for a presorted writer
/// or `unsorted`; `unknown` on an input of another order is refused.
fn writer_sort(options: &Options, input: SortOrder) -> Result<Option<Order>> {
    if options.edit.sanitize {
        return Ok(Some(Order::Queryname));
    }
    if input == options.order {
        return Ok(None);
    }
    let writer = WriterOrder::Header {
        order: Some(options.order),
        presorted_if_same: true,
    };
    match writer.against(input) {
        WriterOrder::Sort(order) => Ok(Some(order)),
        WriterOrder::Unknown => Err(Error::Usage(format!(
            "SORT_ORDER=unknown on an input whose order is {}: htsjdk sorts unknown with no \
             comparator and Picard fails at close with a ClassCastException; give another \
             SORT_ORDER",
            input.name()
        ))),
        WriterOrder::Presorted | WriterOrder::Header { .. } => Ok(None),
    }
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let options = Options::from_invocation(inv)?;
    options.validate()?;
    run(inv, &options)?;
    Ok(ToolOutput::NONE)
}

/// The tool on its own.
pub fn run(inv: &Invocation, options: &Options) -> Result<Tally> {
    let output = match (&options.output, options.by_read_group) {
        (Some(path), false) => path.clone(),
        // Under OUTPUT_BY_READGROUP the files are checked one by one; the
        // single-file checks run on a name in the directory no file takes.
        _ => options
            .output
            .clone()
            .unwrap_or_default()
            .join(".bammetrics-revert-sam"),
    };
    let mut opts = record_edit::Options::with_output(inv, output)?;
    opts.reads.extend(options.output_map.clone());
    record_edit::check_output(&opts)?;
    let (limits, tmp_dir) = record_edit::sort_limits(inv)?;
    let temp = TempDir::new(tmp_dir.as_deref(), "revert-sam");
    crate::pass::with_record_stream_kind(
        &options.input,
        opts.reference.as_deref(),
        opts.threads,
        opts.stringency,
        |header, reader, kind| {
            record_edit::check_sort_order(header, opts.stringency, &options.input)?;
            let header_options = options.header_options();
            edit::check_overrides(header, &header_options)?;
            let input_order = SortOrder::of(header);
            let out_header =
                record_edit::with_version(edit::out_header(header, &header_options), true);
            let files = options
                .by_read_group
                .then(|| group_files(options, header))
                .transpose()?;
            if options.edit.restore_hardclips && !options.edit.remove_alignment {
                return Err(Error::Usage(
                    "Cannot revert sam file when RESTORE_HARDCLIPS is true and \
                     REMOVE_ALIGNMENT_INFORMATION is false."
                        .to_owned(),
                ));
            }
            let sort = writer_sort(options, input_order)?;
            if sort.is_some() && limits.records == 0 {
                return Err(Error::Usage(
                    "MAX_RECORDS_IN_RAM: maxRecordsInRam must be > 0 for this run's sort"
                        .to_owned(),
                ));
            }
            let mut sink = match files {
                None => Sink::One(Out::create(&opts, &out_header)?, &opts),
                Some(files) => {
                    let mut reads = vec![options.input.clone()];
                    reads.extend(
                        opts.reference
                            .iter()
                            .flat_map(|r| crate::reference::files_read(r)),
                    );
                    reads.extend(options.output_map.clone());
                    let mut fanout = Fanout::new(
                        WriterOptions::from_invocation(inv)?,
                        &out_header,
                        reads,
                        None,
                    )?;
                    let mut index = HashMap::new();
                    for (id, path) in files {
                        let format = match WriteFormat::of(&path) {
                            WriteFormat::Sam => Format::Sam,
                            _ => Format::Bam,
                        };
                        let what = format!("read group {}", String::from_utf8_lossy(&id));
                        let header = edit::group_header(&out_header, &id);
                        let at = fanout.create(&path, &what, &header, format)?;
                        index.insert(id, at);
                    }
                    Sink::Groups { fanout, index }
                }
            };
            let mut detection = options
                .edit
                .sanitize
                .then(|| Detection::new(header, options.edit.restore_qualities));
            let mut restore = Restore::new(
                kind == Kind::Cram,
                Mode::Rewrite,
                opts.reference.as_deref(),
                header,
            )?;
            let references = out_header.reference_sequences().len();
            let mut edit = Revert::new(options.edit.clone(), out_header.clone());
            let mut sorter = sort.map(|order| {
                RecordSorter::new(
                    order,
                    &out_header,
                    &temp,
                    Limits {
                        records: limits.records.max(1),
                        ..limits
                    },
                )
            });
            let mut record = RawRecord::default();
            let cram = kind == Kind::Cram;
            while record
                .read_from(reader)
                .map_err(|e| crate::pass::read_error(&options.input, cram, e))?
            {
                if let Some(detection) = detection.as_mut() {
                    detection.see(&record)?;
                }
                restore.apply(&mut record)?;
                if record_edit::RecordEdit::record(&mut edit, &mut record)?
                    == record_edit::Outcome::Dropped
                {
                    continue;
                }
                record_edit::check_reference_ids(&record, references)?;
                match sorter.as_mut() {
                    Some(sorter) => sorter.push(std::mem::take(&mut record))?,
                    None => sink.write(&mut record)?,
                }
            }
            let formats = detection.map(Detection::formats).transpose()?;
            let mut tally = Tally::default();
            if let Some(sorter) = sorter {
                let (mut sorted, _) = sorter.finish()?;
                match &formats {
                    None => {
                        while let Some(mut record) = sorted.next_record()? {
                            sink.write(&mut record)?;
                        }
                    }
                    Some(formats) => {
                        let by_group = options.by_read_group;
                        let mut next = sorted.next_record()?;
                        while let Some(first) = next.take() {
                            let mut run = vec![first];
                            loop {
                                match sorted.next_record()? {
                                    Some(r) if r.name() == run[0].name() => run.push(r),
                                    other => {
                                        next = other;
                                        break;
                                    }
                                }
                            }
                            for group in split_by_group(run, by_group)? {
                                for mut kept in
                                    sanitize::sanitize_group(group, options.keep_first, &mut tally)
                                {
                                    let id = sanitize::read_group(&kept)?;
                                    if id.and_then(|id| formats.get(&id).copied())
                                        == Some(
                                            crate::fastq::quality_format::QualityFormat::Illumina,
                                        )
                                    {
                                        sanitize::shift_illumina(&mut kept);
                                    }
                                    sink.write(&mut kept)?;
                                }
                            }
                        }
                    }
                }
            }
            if options.edit.sanitize {
                sanitize::check_discards(tally, options.max_discard)?;
            }
            sink.finish(&out_header)?;
            Ok(tally)
        },
    )
}

/// The records of one read name, one group per read group in the order
/// each first appears when `by_group` (Picard sorts and sanitizes each read
/// group apart), else all of them.
fn split_by_group(run: Vec<RawRecord>, by_group: bool) -> Result<Vec<Vec<RawRecord>>> {
    if !by_group {
        return Ok(vec![run]);
    }
    let mut groups: Vec<(Option<Vec<u8>>, Vec<RawRecord>)> = Vec::new();
    for record in run {
        let id = sanitize::read_group(&record)?;
        match groups.iter_mut().find(|(g, _)| *g == id) {
            Some((_, records)) => records.push(record),
            None => groups.push((id, vec![record])),
        }
    }
    Ok(groups.into_iter().map(|(_, records)| records).collect())
}

/// The usage errors of the step, asked before the first read of a chain:
/// an option of the written file, `OUTPUT_BY_READGROUP`, `OUTPUT_MAP`,
/// `SANITIZE` and its options.
pub fn check_stage(inv: &Invocation) -> Result<()> {
    record_edit::check_stage(inv)?;
    for (key, why) in [
        (
            "OUTPUT_BY_READGROUP",
            "a file per read group is the tool's own output; run revert-sam on its own, or \
             split-sam-by-library after the chain",
        ),
        (
            "OUTPUT_MAP",
            "a file per read group is the tool's own output",
        ),
        (
            "SANITIZE",
            "it sorts each read group by name and reads every record before it writes one; \
             run revert-sam on its own",
        ),
        ("MAX_DISCARD_FRACTION", "it belongs to SANITIZE"),
        ("KEEP_FIRST_DUPLICATE", "it belongs to SANITIZE"),
    ] {
        if let Some(value) = inv.get(key)
            && (key != "OUTPUT_BY_READGROUP" && key != "SANITIZE" || value != "false")
        {
            return Err(Error::Usage(format!(
                "{key} in a chain: RevertSam as a step hands its records to the next step, \
                 and {why}"
            )));
        }
    }
    let options = Options::from_invocation(inv)?;
    if options.edit.restore_hardclips && !options.edit.remove_alignment {
        return Err(Error::Usage(
            "Cannot revert sam file when RESTORE_HARDCLIPS is true and \
             REMOVE_ALIGNMENT_INFORMATION is false."
                .to_owned(),
        ));
    }
    record_edit::stage_limits(inv, 1).map(|_| ())
}

/// `RevertSam` as a step of a chain: the edit on each batch; a barrier
/// that sorts in `SORT_ORDER` when it is not the stream's order, streaming
/// with the order check otherwise.
pub fn stage<'t>(inv: &Invocation, frame: &Frame, temp: &'t TempDir) -> Result<Stage<'t>> {
    check_stage(inv)?;
    let options = Options::from_invocation(inv)?;
    let header_options = options.header_options();
    edit::check_overrides(&frame.header, &header_options)?;
    let input = SortOrder::of(&frame.header);
    let sort = writer_sort(&options, input)?;
    let edit_options = options.edit.clone();
    let build = move |setup: &record_edit::Setup| -> Result<Box<dyn record_edit::RecordEdit>> {
        let header = edit::out_header(setup.header, &header_options);
        Ok(Box::new(Revert::new(edit_options, header)))
    };
    let Stage::Transform(transform) = record_edit::stage(inv, frame, build)? else {
        return Err(Error::Metric(format!(
            "{}: the edit of a step is a transform",
            TOOL.name
        )));
    };
    match sort {
        None => record_edit::presorted_stage(frame, transform, "revert-sam"),
        Some(order) => {
            let reorder = Reorder {
                regroup: None,
                writer: WriterOrder::Sort(order),
                limits: record_edit::stage_limits(inv, 1)?,
                tmp_dir: None,
            };
            record_edit::sorting_stage(inv, frame, temp, &reorder, transform)
        }
    }
}

#[cfg(test)]
mod tests;
