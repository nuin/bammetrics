//! `SamToFastq` and `SamToFastqWithTags`, mirroring Picard 3.5.0
//! (`picard.sam.SamToFastq`, `SamToFastqWithTags`) on htsjdk 5.0.0's FASTQ
//! writer ([`crate::fastq::Writer`]).
//!
//! One read of a SAM, BAM or CRAM, no sort. A record flagged paired waits,
//! keyed by its name, until a record of the same name comes; the pair is
//! then written, the first of pair (`/1`) to `FASTQ` and the second (`/2`)
//! to `SECOND_END_FASTQ` (or `FASTQ` again with `INTERLEAVE`), through the
//! files of the read group of the record that completed it. A record not
//! flagged paired is written at once, without a suffix, to
//! `UNPAIRED_FASTQ` (or `FASTQ`). Secondary and supplementary records are
//! skipped unless `INCLUDE_NON_PRIMARY_ALIGNMENTS`, QC-failed ones unless
//! `INCLUDE_NON_PF_READS`. Records left waiting at the end are Picard's
//! `MATE_NOT_FOUND`: under `VALIDATION_STRINGENCY=STRICT` the run fails,
//! `LENIENT` prints the line, `SILENT` nothing; they are never written.
//!
//! Each read goes through `writeRecord`: the bases (`*` for none) and the
//! phred+33 qualities (`*` for none, a score over 93 an error), the clip
//! of `CLIPPING_ATTRIBUTE` and `CLIPPING_ACTION` ([`clip::clip`], in
//! stored orientation, with Picard's `CLIPPING_MIN_LENGTH` arithmetic),
//! then `RE_REVERSE` on a reverse-strand record, the `READ1_TRIM` or
//! `READ2_TRIM` of the start, `QUALITY` end trimming
//! ([`clip::quality_trim_point`], at least one base kept) and the
//! `READ1_MAX_BASES_TO_WRITE` or `READ2_MAX_BASES_TO_WRITE` cut. A cut Java
//! refuses (`StringIndexOutOfBoundsException`) fails the run with a
//! sentence that names the record and Java's range.
//!
//! `OUTPUT_PER_RG` writes `<PU>_1.fastq` (or `<ID>_1` by `RG_TAG`) for
//! every `@RG` line, made before the first record, and `<PU>_2.fastq` at
//! the first pair of the group, under `OUTPUT_DIR`, the names made safe as
//! htsjdk's `IOUtil.makeFileNameSafe` makes them. `SamToFastqWithTags`
//! ([`tags`]) adds one file per `SEQUENCE_TAG_GROUP`, the tags of each
//! record written there.
//!
//! Where bammetrics departs (docs/07): every file is written under a
//! temporary name and renamed with the others after the last record, so a
//! run that fails leaves none (Picard leaves every file it opened); two
//! outputs on one file (two read groups whose safe names agree, `FASTQ`
//! given as `UNPAIRED_FASTQ`) are refused before the read, where Picard
//! writes one over the other; records waiting for a mate hold at most
//! [`MAX_PENDING_BYTES`], where Picard holds every one; the Java exceptions
//! (`StringIndexOutOfBoundsException`, `ClassCastException`,
//! `NullPointerException`) are sentences of bammetrics.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use noodles::sam;
use noodles::sam::header::record::value::map::read_group::tag::PLATFORM_UNIT;

use crate::bam_raw::{RawRecord, TagValue};
use crate::cram::Kind;
use crate::error::{Error, Result};
use crate::fastq::FastqRecord;
use crate::metric::ToolOutput;
use crate::pass;
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_text::Stringency;

mod clip;
pub mod tags;
#[cfg(test)]
mod tests;
pub(crate) mod writers;

pub use tags::{WITH_TAGS_TOOL, WithTagsOptions, tag_paths};
use writers::Files;

/// The bytes of the records waiting for their mate: past this the run
/// fails naming a queryname sort (docs/07). Picard holds them without a
/// bound; a coordinate-sorted input holds every pair whose mates lie far
/// apart.
pub const MAX_PENDING_BYTES: usize = 4 << 30;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_FIRST: u16 = 0x40;
const FLAG_SECOND: u16 = 0x80;
const FLAG_SECONDARY: u16 = 0x100;
const FLAG_QC_FAIL: u16 = 0x200;
const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// The option rows both tools share, in Picard's order.
macro_rules! shared_options {
    ($($extra:expr),* $(,)?) => {
        &[
            Opt::output(&["FASTQ", "F"]).with_help(
                "The FASTQ of single-end reads, or of the first ends of pairs; a name ending in \
                 .gz, .gzip or .bfq is gzip. Not with OUTPUT_PER_RG.",
            ),
            Opt::path(
                &["SECOND_END_FASTQ", "F2"],
                "The FASTQ of the second ends of pairs.",
            )
            .written(),
            Opt::path(
                &["UNPAIRED_FASTQ", "FU"],
                "The FASTQ of reads not flagged paired (default FASTQ); needs SECOND_END_FASTQ.",
            )
            .written(),
            Opt::bool(
                &["OUTPUT_PER_RG", "OPRG"],
                "One FASTQ per read group (two for a paired group) in OUTPUT_DIR (default false).",
            ),
            Opt::bool(
                &["COMPRESS_OUTPUTS_PER_RG", "GZOPRG"],
                "Name the per-read-group files .fastq.gz, so they are gzip (default false).",
            ),
            Opt::text(
                &["RG_TAG", "RGT"],
                "The @RG field that names a read group's files: PU or ID (default PU).",
            ),
            Opt::path(
                &["OUTPUT_DIR", "ODIR"],
                "The directory of the per-read-group files; only with OUTPUT_PER_RG.",
            )
            .written(),
            Opt::bool(
                &["RE_REVERSE", "RC"],
                "Reverse-complement the bases, and reverse the qualities, of a record on the \
                 reverse strand (default true).",
            ),
            Opt::bool(
                &["INTERLEAVE", "INTER"],
                "Write both ends of a pair to FASTQ, as /1 then /2 (default false).",
            ),
            Opt::bool(
                &["INCLUDE_NON_PF_READS", "NON_PF"],
                "Write QC-failed records too (default false).",
            ),
            Opt::text(
                &["CLIPPING_ATTRIBUTE", "CLIP_ATTR"],
                "The integer tag holding the 1-based position from which a read is clipped.",
            ),
            Opt::text(
                &["CLIPPING_ACTION", "CLIP_ACT"],
                "X removes the clipped bases and qualities, N turns the bases to N, an integer \
                 sets the qualities to it.",
            ),
            Opt::int(
                &["CLIPPING_MIN_LENGTH", "CLIP_MIN"],
                "A clip point under it moves to it, or to the read length when shorter \
                 (default 0).",
            ),
            Opt::int(
                &["READ1_TRIM", "R1_TRIM"],
                "Bases trimmed from the start of read 1 and of unpaired reads (default 0).",
            ),
            Opt::int(
                &["READ1_MAX_BASES_TO_WRITE", "R1_MAX_BASES"],
                "At most this many bases of read 1 after trimming (default all).",
            ),
            Opt::int(
                &["READ2_TRIM", "R2_TRIM"],
                "Bases trimmed from the start of read 2 (default 0).",
            ),
            Opt::int(
                &["READ2_MAX_BASES_TO_WRITE", "R2_MAX_BASES"],
                "At most this many bases of read 2 after trimming (default all).",
            ),
            Opt::int(
                &["QUALITY", "Q"],
                "End-trim each read by the phred/bwa algorithm at this quality, one base kept \
                 at least.",
            ),
            Opt::bool(
                &["INCLUDE_NON_PRIMARY_ALIGNMENTS"],
                "Write secondary and supplementary records too (default false).",
            ),
            $($extra,)*
            Opt::int(
                &["COMPRESSION_LEVEL"],
                "The gzip level of a .gz, .gzip or .bfq output (default 5).",
            ),
            Opt::bool(
                &["CREATE_MD5_FILE"],
                "Write FILE.md5 beside each FASTQ: the MD5 of its text, also for a gzip file \
                 (default false).",
            ),
            Opt::text(
                &["VALIDATION_STRINGENCY"],
                "Records left without their mate fail the run under STRICT, are noted under \
                 LENIENT, pass under SILENT; SAM text is checked at it (default STRICT).",
            ),
            Opt::rejected(&["OUTPUT", "O"]),
            Opt::rejected(&["ASSUME_SORTED", "AS"]),
        ]
    };
}
pub(crate) use shared_options;

pub const TOOL: Tool = Tool {
    name: "SamToFastq",
    summary: "no rows; FASTQ (and SECOND_END_FASTQ, UNPAIRED_FASTQ), or a FASTQ per read group \
              in OUTPUT_DIR, gets the reads of a SAM, BAM or CRAM, pairs as /1 and /2.",
    options: shared_options!(),
    run: run_tool,
    collector: None,
    status: None,
};

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv, None)?;
    run(inv, &opts)?;
    Ok(ToolOutput::NONE)
}

/// `RG_TAG`, which names a read group's files.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RgTag {
    Pu,
    Id,
}

/// `CLIPPING_ACTION`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClipAction {
    /// `X`: bases and qualities removed.
    Trim,
    /// `N`: the bases become `N`.
    ToN,
    /// An integer: the qualities become it, as `(byte)` keeps it.
    Quality(i32),
}

/// The options of both tools.
#[derive(Clone, Debug)]
pub struct Options {
    /// `INPUT` as given, for Picard's messages.
    pub input: PathBuf,
    pub fastq: Option<PathBuf>,
    pub second: Option<PathBuf>,
    pub unpaired: Option<PathBuf>,
    pub per_rg: bool,
    pub compress_per_rg: bool,
    /// `RG_TAG` as given, for Picard's message, and what it names.
    pub rg_tag_text: String,
    pub rg_tag: RgTag,
    pub output_dir: Option<PathBuf>,
    pub re_reverse: bool,
    pub interleave: bool,
    pub include_non_pf: bool,
    pub include_non_primary: bool,
    pub clip: Option<(String, ClipAction)>,
    pub clip_min: i32,
    pub read1_trim: i32,
    pub read1_max: Option<i32>,
    pub read2_trim: i32,
    pub read2_max: Option<i32>,
    pub quality: Option<i32>,
    pub compression_level: u32,
    pub md5: bool,
    pub stringency: Stringency,
    /// The files read, which no output may replace.
    pub inputs: Vec<PathBuf>,
    /// [`MAX_PENDING_BYTES`]; a test sets a small one.
    pub max_pending_bytes: usize,
    /// `SamToFastqWithTags`.
    pub tags: Option<WithTagsOptions>,
}

/// Picard's parse of an `Integer` option.
fn integer(inv: &Invocation, name: &str) -> Result<Option<i32>> {
    match inv.get(name) {
        None | Some("null") => Ok(None),
        Some(text) => crate::java::parse_integer(text, 32)
            .map(|v| Some(v as i32))
            .map_err(|_| {
                Error::Usage(format!(
                    "Problem constructing Integer from the string '{text}'."
                ))
            }),
    }
}

/// The given ones of `names` in the order a Java `HashSet` of them
/// iterates, as Barclay lists them in its messages.
fn hash_set_order(names: &[&'static str]) -> Vec<&'static str> {
    crate::java::hash_map_order(names)
        .into_iter()
        .map(|at| names[at])
        .collect()
}

impl Options {
    /// Parse the options as Picard's parser and `customCommandLineValidation`
    /// check them, the parser's errors first. `tags` holds the
    /// `SamToFastqWithTags` options, whose own checks come first and
    /// replace the others when they fail.
    pub fn from_invocation(inv: &Invocation, tags: Option<WithTagsOptions>) -> Result<Options> {
        let given = |name: &str| match name {
            "FASTQ" => inv.output.is_some(),
            _ => inv.get(name).is_some(),
        };
        let clip_min = integer(inv, "CLIPPING_MIN_LENGTH")?.unwrap_or(0);
        let read1_trim = integer(inv, "READ1_TRIM")?.unwrap_or(0);
        let read1_max = integer(inv, "READ1_MAX_BASES_TO_WRITE")?;
        let read2_trim = integer(inv, "READ2_TRIM")?.unwrap_or(0);
        let read2_max = integer(inv, "READ2_MAX_BASES_TO_WRITE")?;
        let quality = integer(inv, "QUALITY")?;
        let level = integer(inv, "COMPRESSION_LEVEL")?.unwrap_or(5);
        let per_rg = inv.flag("OUTPUT_PER_RG", false)?;
        let compress_per_rg = inv.flag("COMPRESS_OUTPUTS_PER_RG", false)?;
        let interleave = inv.flag("INTERLEAVE", false)?;
        // Barclay's mutex rows: a given option against each given one of its
        // list, whatever its value.
        const MUTEX: &[(&str, &[&str])] = &[
            (
                "FASTQ",
                &["OUTPUT_PER_RG", "COMPRESS_OUTPUTS_PER_RG", "OUTPUT_DIR"],
            ),
            (
                "SECOND_END_FASTQ",
                &["OUTPUT_PER_RG", "COMPRESS_OUTPUTS_PER_RG"],
            ),
            (
                "UNPAIRED_FASTQ",
                &["OUTPUT_PER_RG", "COMPRESS_OUTPUTS_PER_RG"],
            ),
            (
                "OUTPUT_PER_RG",
                &["FASTQ", "SECOND_END_FASTQ", "UNPAIRED_FASTQ"],
            ),
            (
                "COMPRESS_OUTPUTS_PER_RG",
                &["FASTQ", "SECOND_END_FASTQ", "UNPAIRED_FASTQ"],
            ),
        ];
        for (option, others) in MUTEX {
            if !given(option) {
                continue;
            }
            let clashing: Vec<&str> = hash_set_order(others)
                .into_iter()
                .filter(|o| given(o))
                .collect();
            if !clashing.is_empty() {
                return Err(Error::Usage(format!(
                    "Option '{option}' cannot be used in conjunction with option(s) {}",
                    clashing.join(" ")
                )));
            }
        }
        if !given("FASTQ") && !MUTEX[0].1.iter().any(|o| given(o)) {
            return Err(Error::Usage(format!(
                "Option 'FASTQ' is required unless any of [{}] are specified.",
                hash_set_order(MUTEX[0].1).join(", ")
            )));
        }
        if let Some(tags) = &tags {
            tags.check()?;
        }
        let output_dir = inv.get("OUTPUT_DIR").map(PathBuf::from);
        let second = inv.get("SECOND_END_FASTQ").map(PathBuf::from);
        let unpaired = inv.get("UNPAIRED_FASTQ").map(PathBuf::from);
        let attribute = inv.get("CLIPPING_ATTRIBUTE").filter(|v| *v != "null");
        let action = inv.get("CLIPPING_ACTION").filter(|v| *v != "null");
        let rg_tag_text = inv.get("RG_TAG").unwrap_or("PU");
        let mut errors = Vec::new();
        if interleave && second.is_some() {
            errors.push("Cannot set INTERLEAVE to true and pass in a SECOND_END_FASTQ".to_owned());
        }
        if unpaired.is_some() && second.is_none() {
            errors.push(
                "UNPAIRED_FASTQ may only be set when also emitting read1 and read2 fastqs (so \
                 SECOND_END_FASTQ must also be set)."
                    .to_owned(),
            );
        }
        if attribute.is_some() != action.is_some() {
            errors.push(
                "Both or neither of CLIPPING_ATTRIBUTE and CLIPPING_ACTION should be set."
                    .to_owned(),
            );
        }
        let clip_action = match action {
            None => None,
            Some("X") => Some(ClipAction::Trim),
            Some("N") => Some(ClipAction::ToN),
            Some(text) => match crate::java::parse_integer(text, 32) {
                Ok(value) => Some(ClipAction::Quality(value as i32)),
                Err(_) => {
                    errors.push("CLIPPING ACTION must be one of: N, X, or an integer".to_owned());
                    None
                }
            },
        };
        if per_rg != output_dir.is_some() {
            // Picard's sentence ends there.
            errors.push("If OUTPUT_PER_RG is true, then OUTPUT_DIR should be set. If ".to_owned());
        }
        let rg_tag = if rg_tag_text.eq_ignore_ascii_case("ID") {
            RgTag::Id
        } else {
            RgTag::Pu
        };
        if per_rg {
            if rg_tag_text == "null" {
                errors.push("If OUTPUT_PER_RG is true, then RG_TAG should be set.".to_owned());
            } else if !(rg_tag_text.eq_ignore_ascii_case("PU")
                || rg_tag_text.eq_ignore_ascii_case("ID"))
            {
                errors.push("RG_TAG must be: PU or ID".to_owned());
            }
        }
        if !errors.is_empty() {
            return Err(Error::Usage(errors.join("\n")));
        }
        let level = u32::try_from(level)
            .ok()
            .filter(|l| *l <= 9)
            .ok_or_else(|| {
                Error::Usage(format!(
                    "COMPRESSION_LEVEL={level}: the gzip level is 0 to 9"
                ))
            })?;
        Ok(Options {
            input: inv.input.clone(),
            fastq: inv.output.clone(),
            second,
            unpaired,
            per_rg,
            compress_per_rg,
            rg_tag_text: rg_tag_text.to_owned(),
            rg_tag,
            output_dir,
            re_reverse: inv.flag("RE_REVERSE", true)?,
            interleave,
            include_non_pf: inv.flag("INCLUDE_NON_PF_READS", false)?,
            include_non_primary: inv.flag("INCLUDE_NON_PRIMARY_ALIGNMENTS", false)?,
            clip: attribute.zip(clip_action).map(|(a, c)| (a.to_owned(), c)),
            clip_min,
            read1_trim,
            read1_max,
            read2_trim,
            read2_max,
            quality,
            compression_level: level,
            md5: inv.flag("CREATE_MD5_FILE", false)?,
            stringency: inv.stringency()?,
            inputs: inv.inputs.clone(),
            max_pending_bytes: MAX_PENDING_BYTES,
            tags,
        })
    }
}

/// Read `INPUT` once and write its FASTQ files. Returns their paths.
pub fn run(inv: &Invocation, opts: &Options) -> Result<Vec<PathBuf>> {
    let input = &inv.input;
    pass::with_record_stream_kind(
        input,
        inv.reference(),
        inv.threads,
        opts.stringency,
        |header, reader, kind| {
            let mut sink = Sink::new(opts, header)?;
            sink.names = match kind {
                Kind::Cram => Names::Utf8,
                Kind::Bam | Kind::Sam | Kind::GzipSam => Names::Bytes,
            };
            let mut record = RawRecord::default();
            while record
                .read_from(reader)
                .map_err(|e| pass::read_error(input, kind == Kind::Cram, e))?
            {
                sink.accept(&record)?;
            }
            sink.finish()
        },
    )
}

/// True for the two tools whose chain step writes the FASTQ files of the
/// records at its position.
pub fn is_chain_sink(tool: &Tool) -> bool {
    tool.name == TOOL.name || tool.name == WITH_TAGS_TOOL.name
}

/// The options of `tool` (`SamToFastq` or `SamToFastqWithTags`) from `inv`.
pub fn options_of(tool: &Tool, inv: &Invocation) -> Result<Options> {
    let tags = (tool.name == WITH_TAGS_TOOL.name)
        .then(|| WithTagsOptions::from_invocation(inv))
        .transpose()?;
    Options::from_invocation(inv, tags)
}

/// The step `label` of a chain: the FASTQ files of the records at its
/// position, as the tool writes them from a file of that stream. `reads`
/// are the files the chain reads, which no FASTQ may replace; `claims`
/// holds every file the chain's steps write, and the step claims each file
/// it plans (one per read group under `OUTPUT_PER_RG`) before it makes one.
pub fn chain_step(
    label: &str,
    mut opts: Options,
    reads: Vec<PathBuf>,
    claims: crate::split_sam::Claims,
) -> crate::stage::Step {
    let owner = label.to_owned();
    let build: crate::stage::BuildSink = Box::new(move |frame: &crate::stage::Frame| {
        opts.inputs.extend(reads);
        opts.inputs.extend(frame.reads.iter().cloned());
        let mut sink = Sink::plan(&opts, &frame.header)?;
        sink.names = if frame.cram {
            Names::Utf8
        } else {
            Names::Bytes
        };
        {
            let mut claimed = claims
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            for path in sink.paths() {
                match claimed.owner(&path) {
                    Some(other) if other != owner => {
                        return Err(Error::Usage(format!(
                            "{other} and {owner} both write {}: every output of a chain needs \
                             its own file",
                            path.display()
                        )));
                    }
                    Some(_) => {}
                    None => claimed.claim(&owner, &path)?,
                }
            }
        }
        sink.open()?;
        Ok(Box::new(ChainSink {
            sink: Some(sink),
            staged: Vec::new(),
        }) as Box<dyn crate::stage::Sink>)
    });
    crate::stage::Step::sink(label, build)
}

/// A [`Sink`] on the thread of its chain step.
struct ChainSink {
    /// `None` once prepared.
    sink: Option<Sink>,
    staged: Vec<crate::cleanup::AtomicFile>,
}

impl crate::stage::Sink for ChainSink {
    fn accept_batch(&mut self, batch: &[RawRecord]) -> Result<()> {
        let sink = self.sink.as_mut().ok_or_else(crate::split_sam::prepared)?;
        batch.iter().try_for_each(|record| sink.accept(record))
    }

    fn prepare(&mut self) -> Result<()> {
        if let Some(sink) = self.sink.take() {
            self.staged = sink.stage()?;
        }
        Ok(())
    }

    fn finish(mut self: Box<Self>) -> Result<crate::stage::Products> {
        self.prepare()?;
        Ok(crate::stage::Products {
            files: crate::split_sam::commit_all(std::mem::take(&mut self.staged))?,
            ..crate::stage::Products::default()
        })
    }
}

/// How htsjdk makes the text of a read name or a `Z` tag into a Java
/// string, which its writer encodes as UTF-8.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Names {
    /// BAM and SAM text: one character per byte (SAM text reaches the
    /// record as the low byte of each character).
    Bytes,
    /// CRAM: UTF-8, a malformed sequence as U+FFFD.
    Utf8,
}

impl Names {
    /// The UTF-8 bytes the FASTQ gets for `bytes`.
    pub fn text(self, bytes: &[u8]) -> Vec<u8> {
        match self {
            Names::Bytes => crate::java::latin1_utf8(bytes).into_owned(),
            Names::Utf8 => String::from_utf8_lossy(bytes).into_owned().into_bytes(),
        }
    }
}

/// The files of one read group, or of every record in single-file mode.
struct Group {
    first: usize,
    /// `None`: no `SECOND_END_FASTQ`, so a pair fails the run.
    second: Option<usize>,
    unpaired: usize,
    /// One file per `SEQUENCE_TAG_GROUP` (`SamToFastqWithTags`).
    tags: Vec<usize>,
}

/// The FASTQ writing of both tools over a record stream: [`Sink::accept`]
/// per record in file order, then [`Sink::finish`]. A chain step drives
/// the same sink.
pub struct Sink {
    opts: Options,
    files: Files,
    /// The files made before the first record, until [`Sink::open`].
    eager: Vec<usize>,
    groups: Vec<Group>,
    /// The group of each read group ID; in single-file mode every record,
    /// with or without one, has group 0.
    by_read_group: HashMap<Vec<u8>, usize>,
    pending: HashMap<Vec<u8>, RawRecord>,
    pending_bytes: usize,
    /// How names and tag texts become text.
    pub names: Names,
}

/// The file name of a read group's FASTQ: `PU` or `ID`, made safe, the
/// suffix (`_1`, `_2`), the extension.
fn read_group_file(opts: &Options, value: &[u8], suffix: &str) -> PathBuf {
    let mut name = crate::split_sam::file_name_safe(value);
    name.push_str(suffix);
    name.push_str(if opts.compress_per_rg {
        ".fastq.gz"
    } else {
        ".fastq"
    });
    opts.output_dir
        .as_deref()
        .unwrap_or(Path::new("."))
        .join(name)
}

impl Sink {
    /// Plan every file from the options and the header, check each can be
    /// written and is no input, and make those Picard makes before the
    /// first record.
    pub fn new(opts: &Options, header: &sam::Header) -> Result<Sink> {
        let mut sink = Self::plan(opts, header)?;
        sink.open()?;
        Ok(sink)
    }

    /// [`Sink::new`] without making a file: every file planned and checked.
    /// A chain claims [`Sink::paths`] first, then calls [`Sink::open`].
    pub fn plan(opts: &Options, header: &sam::Header) -> Result<Sink> {
        let mut files = Files::new(opts.compression_level, opts.md5);
        let mut groups = Vec::new();
        let mut by_read_group = HashMap::new();
        let mut eager = Vec::new();
        if opts.per_rg {
            let read_groups = header.read_groups();
            if read_groups.is_empty() {
                return Err(Error::Metric(format!(
                    "{} does not contain Read Groups, consider not using the OUTPUT_PER_RG option",
                    opts.input.display()
                )));
            }
            for (id, map) in read_groups {
                let value: &[u8] = match opts.rg_tag {
                    RgTag::Id => id.as_ref(),
                    RgTag::Pu => match map.other_fields().get(&PLATFORM_UNIT) {
                        Some(pu) => pu.as_ref(),
                        None => {
                            return Err(Error::Metric(format!(
                                "The selected RG_TAG: {} is not present in the header.",
                                opts.rg_tag_text
                            )));
                        }
                    },
                };
                let shown = String::from_utf8_lossy(id);
                let first = files.plan(
                    read_group_file(opts, value, "_1"),
                    format!("the first-end FASTQ of read group {shown}"),
                )?;
                eager.push(first);
                let second = if opts.interleave {
                    first
                } else {
                    files.plan(
                        read_group_file(opts, value, "_2"),
                        format!("the second-end FASTQ of read group {shown}"),
                    )?
                };
                let base = crate::java::latin1_utf8(value);
                let tags = tags::plan(opts, &mut files, Some(&base), &shown)?;
                eager.extend(&tags);
                by_read_group.insert(id.to_vec(), groups.len());
                groups.push(Group {
                    first,
                    second: Some(second),
                    unpaired: first,
                    tags,
                });
            }
        } else {
            let fastq = opts.fastq.clone().expect("FASTQ checked with the options");
            let first = files.plan(fastq, "FASTQ".to_owned())?;
            eager.push(first);
            let second = match (&opts.second, opts.interleave) {
                (_, true) => Some(first),
                (Some(path), false) => {
                    let at = files.plan(path.clone(), "SECOND_END_FASTQ".to_owned())?;
                    eager.push(at);
                    Some(at)
                }
                (None, false) => None,
            };
            let unpaired = match &opts.unpaired {
                Some(path) => {
                    let at = files.plan(path.clone(), "UNPAIRED_FASTQ".to_owned())?;
                    eager.push(at);
                    at
                }
                None => first,
            };
            let tags = tags::plan(opts, &mut files, None, "")?;
            eager.extend(&tags);
            groups.push(Group {
                first,
                second,
                unpaired,
                tags,
            });
        }
        crate::registry::check_writable(files.paths(), &opts.inputs)?;
        Ok(Sink {
            opts: opts.clone(),
            files,
            eager,
            groups,
            by_read_group,
            pending: HashMap::new(),
            pending_bytes: 0,
            names: Names::Bytes,
        })
    }

    /// Make the files Picard makes before the first record.
    pub fn open(&mut self) -> Result<()> {
        for slot in std::mem::take(&mut self.eager) {
            self.files.open(slot)?;
        }
        Ok(())
    }

    /// Every file planned, in plan order.
    pub fn paths(&self) -> Vec<PathBuf> {
        self.files.paths().map(Path::to_path_buf).collect()
    }

    /// The name of `record` as the FASTQ spells it.
    fn name(&self, record: &RawRecord) -> String {
        String::from_utf8_lossy(&self.names.text(record.name())).into_owned()
    }

    /// `writers.get(record.getReadGroup())`: the group of the record's
    /// `RG`, `None` in per-read-group mode for a record without one the
    /// header has.
    fn group_of(&self, record: &RawRecord) -> Result<Option<usize>> {
        let id = match record.tag(*b"RG")? {
            None => None,
            Some(TagValue::String(id)) => Some(id),
            Some(other) => {
                return Err(Error::Metric(format!(
                    "record {}: its RG tag is not text ({}), so it names no read group \
                     (Picard: ClassCastException)",
                    self.name(record),
                    tags::java_class(&other)
                )));
            }
        };
        if !self.opts.per_rg {
            return Ok(Some(0));
        }
        Ok(id.and_then(|id| self.by_read_group.get(&id).copied()))
    }

    /// The error of a per-read-group run on a record without a read group
    /// of the header (Picard: `NullPointerException`).
    fn no_group(&self, record: &RawRecord) -> Error {
        Error::Metric(format!(
            "record {}: OUTPUT_PER_RG writes the files of each @RG line, and the record's RG \
             tag names none (Picard: NullPointerException)",
            self.name(record)
        ))
    }

    /// Handle one record in file order (`handleRecord`).
    pub fn accept(&mut self, record: &RawRecord) -> Result<()> {
        let flags = record.flags();
        if flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) != 0 && !self.opts.include_non_primary {
            return Ok(());
        }
        if flags & FLAG_QC_FAIL != 0 && !self.opts.include_non_pf {
            return Ok(());
        }
        let group = self.group_of(record)?;
        if flags & FLAG_PAIRED == 0 {
            let group = group.ok_or_else(|| self.no_group(record))?;
            let slot = self.groups[group].unpaired;
            let fastq =
                self.fastq_record(record, None, self.opts.read1_trim, self.opts.read1_max)?;
            self.files.write(slot, &fastq)?;
            return self.write_tags(group, &[(record, None)]);
        }
        let Some(mate) = self.pending.remove(record.name()) else {
            self.pending_bytes += record.as_bytes().len();
            if self.pending_bytes > self.opts.max_pending_bytes {
                return Err(Error::Metric(format!(
                    "{} records wait for their mates, {} bytes, over the {} bytes this run \
                     holds: sort the input by name first (bammetrics sort-sam --sort-order \
                     queryname), so each pair comes together",
                    self.pending.len() + 1,
                    self.pending_bytes,
                    self.opts.max_pending_bytes
                )));
            }
            self.pending.insert(record.name().to_vec(), record.clone());
            return Ok(());
        };
        self.pending_bytes -= mate.as_bytes().len();
        let mate_flags = mate.flags();
        let legal = (mate_flags & FLAG_FIRST != 0 && flags & FLAG_SECOND != 0)
            || (flags & FLAG_FIRST != 0 && mate_flags & FLAG_SECOND != 0);
        if !legal {
            return Err(Error::Metric(format!(
                "Illegal mate state: {}",
                self.name(&mate)
            )));
        }
        let (read1, read2) = if flags & FLAG_FIRST != 0 {
            (record, &mate)
        } else {
            (&mate, record)
        };
        let group = group.ok_or_else(|| self.no_group(record))?;
        let first = self.fastq_record(read1, Some(1), self.opts.read1_trim, self.opts.read1_max)?;
        let Some(second_slot) = self.groups[group].second else {
            return Err(Error::Metric(
                "Input contains paired reads but no SECOND_END_FASTQ specified.".to_owned(),
            ));
        };
        let second =
            self.fastq_record(read2, Some(2), self.opts.read2_trim, self.opts.read2_max)?;
        self.files.write(self.groups[group].first, &first)?;
        self.files.write(second_slot, &second)?;
        self.write_tags(group, &[(read1, Some(1)), (read2, Some(2))])
    }

    /// `handleAdditionalRecords`: each record's tag reads to the tag files
    /// of `group`.
    fn write_tags(&mut self, group: usize, reads: &[(&RawRecord, Option<u8>)]) -> Result<()> {
        let Some(tags) = &self.opts.tags else {
            return Ok(());
        };
        for (read, mate) in reads {
            let header = self.header(read, *mate);
            for (at, tag_group) in tags.groups.iter().enumerate() {
                let fastq = tag_group.record(read, self.names, &header)?;
                self.files.write(self.groups[group].tags[at], &fastq)?;
            }
        }
        Ok(())
    }

    /// The header line of a read: its name, and `/1` or `/2` for a pair.
    fn header(&self, record: &RawRecord, mate: Option<u8>) -> Vec<u8> {
        let mut name = self.names.text(record.name());
        if let Some(mate) = mate {
            name.extend_from_slice(format!("/{mate}").as_bytes());
        }
        name
    }

    /// `writeRecord` up to the record it writes.
    fn fastq_record(
        &self,
        record: &RawRecord,
        mate: Option<u8>,
        trim: i32,
        max: Option<i32>,
    ) -> Result<FastqRecord> {
        let name = self.header(record, mate);
        let cut = |step: &str, what: &str, range: clip::Range| {
            Error::Metric(format!(
                "record {}: {step} cuts the {what} outside the read (Picard: \
                 StringIndexOutOfBoundsException: {range})",
                self.name(record)
            ))
        };
        let mut bases = if record.sequence_length() == 0 {
            b"*".to_vec()
        } else {
            record.bases()
        };
        let stored = record.qualities();
        let mut quals = if stored.is_empty() || stored[0] == 0xFF {
            b"*".to_vec()
        } else {
            let mut text = Vec::with_capacity(stored.len());
            for &q in stored {
                if q > 93 {
                    return Err(Error::Metric(format!(
                        "record {}: base quality {q} has no FASTQ character, which holds 0 to \
                         93 (Picard: Cannot encode phred score: {q})",
                        self.name(record)
                    )));
                }
                text.push(q + 33);
            }
            text
        };
        let forward = record.flags() & FLAG_REVERSE == 0;
        if let Some((attribute, action)) = &self.opts.clip
            && let Some(point) = self.clip_point(record, attribute)?
        {
            let point = if point < i64::from(self.opts.clip_min) {
                (bases.len() as i64).min(i64::from(self.opts.clip_min))
            } else {
                point
            };
            let step = format!("{attribute}={point}");
            match action {
                ClipAction::Trim => {
                    bases = clip::clip(&bases, point, None, forward)
                        .map_err(|r| cut(&step, "bases", r))?;
                    quals = clip::clip(&quals, point, None, forward)
                        .map_err(|r| cut(&step, "qualities", r))?;
                }
                ClipAction::ToN => {
                    bases = clip::clip(&bases, point, Some(b'N'), forward)
                        .map_err(|r| cut(&step, "bases", r))?;
                }
                ClipAction::Quality(value) => {
                    // `(byte)` then `& 0xFF`: 300 is 44, -1 is 255.
                    let score = (*value as u8) as i32;
                    if score > 93 {
                        return Err(Error::Metric(format!(
                            "CLIPPING_ACTION={value} sets the quality {score}, which FASTQ \
                             cannot hold (0 to 93; Picard: Cannot encode phred score: {score})"
                        )));
                    }
                    quals = clip::clip(&quals, point, Some(score as u8 + 33), forward)
                        .map_err(|r| cut(&step, "qualities", r))?;
                }
            }
        }
        if self.opts.re_reverse && !forward {
            bases = clip::reverse_complement(&bases);
            quals.reverse();
        }
        if trim > 0 {
            let step = format!("a trim of {trim}");
            bases = clip::substring_from(&bases, i64::from(trim))
                .map_err(|r| cut(&step, "bases", r))?
                .to_vec();
            quals = clip::substring_from(&quals, i64::from(trim))
                .map_err(|r| cut(&step, "qualities", r))?
                .to_vec();
        }
        if let Some(quality) = self.opts.quality {
            let phred: Vec<u8> = quals.iter().map(|q| q - 33).collect();
            let at = clip::quality_trim_point(&phred, quality).max(1);
            if at < phred.len() {
                let step = format!("QUALITY={quality}");
                bases = clip::substring(&bases, 0, at as i64)
                    .map_err(|r| cut(&step, "bases", r))?
                    .to_vec();
                quals.truncate(at);
            }
        }
        if let Some(max) = max
            && i64::from(max) < bases.len() as i64
        {
            let step = format!("a maximum of {max} bases");
            bases = clip::substring(&bases, 0, i64::from(max))
                .map_err(|r| cut(&step, "bases", r))?
                .to_vec();
            quals = clip::substring(&quals, 0, i64::from(max))
                .map_err(|r| cut(&step, "qualities", r))?
                .to_vec();
        }
        Ok(FastqRecord {
            name,
            bases,
            quality_header: Vec::new(),
            qualities: quals,
        })
    }

    /// `(Integer) getAttribute(CLIPPING_ATTRIBUTE)`: `None` when absent, an
    /// error for a tag name that is not two characters or a value that is
    /// no `Integer`.
    fn clip_point(&self, record: &RawRecord, attribute: &str) -> Result<Option<i64>> {
        let tag = tags::tag_name(attribute)?;
        match tag.map(|t| record.tag(t)).transpose()?.flatten() {
            None => Ok(None),
            Some(TagValue::Int(value)) if i32::try_from(value).is_ok() => Ok(Some(value)),
            Some(other) => Err(Error::Metric(format!(
                "record {}: CLIPPING_ATTRIBUTE {attribute} holds a {}, not an integer \
                 (Picard: ClassCastException)",
                self.name(record),
                tags::java_class(&other)
            ))),
        }
    }

    /// The end of the read: Picard's `MATE_NOT_FOUND` for the records still
    /// waiting, then every file renamed into place. Returns their paths.
    pub fn finish(self) -> Result<Vec<PathBuf>> {
        crate::split_sam::commit_all(self.stage()?)
    }

    /// [`Self::finish`] up to the renames: every file under its temporary
    /// name.
    pub fn stage(self) -> Result<Vec<crate::cleanup::AtomicFile>> {
        if !self.pending.is_empty() {
            let error = format!(
                "ERROR::MATE_NOT_FOUND:Found {} unpaired mates",
                self.pending.len()
            );
            match self.opts.stringency {
                Stringency::Strict => {
                    return Err(Error::Metric(format!("SAM validation error: {error}")));
                }
                Stringency::Lenient => crate::note!("Ignoring SAM validation error: {error}"),
                Stringency::Silent => {}
            }
        }
        self.files.stage()
    }
}
