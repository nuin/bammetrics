//! `FastqToSam`, mirroring Picard 3.5.0 (`picard.sam.FastqToSam`): one
//! FASTQ, or two of a pair, as unaligned SAM records under a header of
//! `@HD VN:1.6 SO:<SORT_ORDER>`, one `@RG` line and the `@CO` lines of
//! `COMMENT`.
//!
//! The `@RG` fields come in the order Picard sets them: `ID SM LB PL PU CN
//! PI DS DT PM PG`, each only when given. `RUN_DATE` is read by htsjdk's
//! `DateParser` and written in UTC (docs/07 D53); Picard writes it in the
//! JVM's zone, so the two agree under `TZ=UTC`. No `@PG` line is written.
//!
//! Each record is unmapped (flag 4), with `RG:Z:<READ_GROUP_NAME>` its one
//! tag. Its name is the FASTQ header cut at the first space, every trailing
//! `/1` and `/2` removed (`SequenceUtil.getSamReadNameFromFastqHeader`). A
//! pair has flags 77 and 141 and must hold the same name in both files.
//! Bases are upper-cased, `.` read as `N`; qualities are converted from
//! `QUALITY_FORMAT`, or from the format htsjdk's `QualityEncodingDetector`
//! guesses from the first 10,000 records of a regular file
//! ([`quality_format::detect`]), then held to `MIN_Q` and `MAX_Q`.
//!
//! `USE_SEQUENTIAL_FASTQS` reads `x_001.fastq`, `x_002.fastq`, ... up to the
//! first missing number ([`sequential_files`]). The records are written in
//! `SORT_ORDER` through [`crate::sam_sort`] (`unsorted` in file order) to a
//! BAM, SAM text for a name ending in `.sam`, or a CRAM for one ending in
//! `.cram`, under a temporary name renamed when complete: a failed run
//! leaves no file, where Picard leaves the header it wrote.
//!
//! [`Converter`] hands out the records in file order (each pair first, then
//! second) and [`RecordStream`] as BAM record bytes, the source of a FASTQ
//! chain.
//!
//! Departures, each with Picard's sentence where Picard has one
//! (docs/07): `SORT_ORDER=unknown` is refused before anything is read
//! (Picard fails casting a record to `Comparable`); a read name with a tab,
//! a base outside `=ACGTNMRSVWYHKDB`, a `*` sequence and a name over 254
//! bytes fail for every output format (Picard writes the first three into
//! SAM text and fails on them in a BAM); `USE_SEQUENTIAL_FASTQS` on
//! standard input is refused; a header of `@` alone and an empty name in a
//! pair fail with a sentence of bammetrics, where Picard throws a
//! `NullPointerException`.

use std::fs;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles::sam;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::ReadGroup;
use noodles::sam::header::record::value::map::read_group::tag as rg;
use noodles::sam::header::record::value::map::tag::Other;

use crate::add_or_replace_read_groups::date;
use crate::bam_raw::{Fields, RawRecord, TagValue, Tags};
use crate::error::{Error, Result};
use crate::fastq::quality_format::{self, QualityFormat};
use crate::fastq::{FastqRecord, Reader, java_low_bytes};
use crate::header_merge::{HeaderTag, SortOrder, set_header_tag};
use crate::metric::ToolOutput;
use crate::record_edit::{self, Mode, Out};
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_order::Order;
use crate::sam_sort::{Limits, RecordSorter};
use crate::spill::TempDir;
use crate::stage::{
    BATCH_RECORDS, Barrier, Counters, Frame, Next, Products, Records, Sealed, Source, Stage,
    Transform,
};

/// Picard's `MAX_RECORDS_IN_RAM` default.
pub const DEFAULT_RECORDS_IN_RAM: usize = 500_000;

/// The longest read name a BAM record holds: its length byte counts the
/// closing NUL.
const MAX_NAME_BYTES: usize = 254;

pub const TOOL: Tool = Tool {
    name: "FastqToSam",
    summary: "no rows; OUTPUT gets one unaligned record per FASTQ record (two per pair with \
              FASTQ2) under @HD, one @RG line and the COMMENT lines, in SORT_ORDER: a BAM, SAM \
              text for a name ending in .sam, or a CRAM for one ending in .cram.",
    options: &[
        Opt::path(
            &["FASTQ", "F1"],
            "The FASTQ, or the first-of-pair FASTQ; gzip or bgzip is read by its first bytes.",
        )
        .required(),
        Opt::path(&["FASTQ2", "F2"], "The second-of-pair FASTQ."),
        Opt::path(
            &["OUTPUT", "O"],
            "The unaligned BAM, SAM text for a name ending in .sam, or a CRAM for one ending \
             in .cram.",
        )
        .written()
        .required(),
        Opt::text(&["SAMPLE_NAME", "SM"], "The @RG SM field.").required(),
        Opt::bool(
            &["USE_SEQUENTIAL_FASTQS"],
            "Read FASTQ and FASTQ2 named <base>_001.fastq (or .fastq.gz, .fq, .fq.gz, .bfq), \
             then _002, ... up to the first missing number (default false).",
        ),
        Opt::text(
            &["QUALITY_FORMAT", "V"],
            "Solexa, Illumina or Standard (Phred+33); without it the format is guessed from \
             the first 10,000 records (needed for standard input).",
        ),
        Opt::text(
            &["READ_GROUP_NAME", "RG"],
            "The @RG ID and every record's RG tag (default A).",
        ),
        Opt::text(&["LIBRARY_NAME", "LB"], "The @RG LB field."),
        Opt::text(&["PLATFORM_UNIT", "PU"], "The @RG PU field."),
        Opt::text(&["PLATFORM", "PL"], "The @RG PL field."),
        Opt::text(&["SEQUENCING_CENTER", "CN"], "The @RG CN field."),
        Opt::int(&["PREDICTED_INSERT_SIZE", "PI"], "The @RG PI field."),
        Opt::text(&["PROGRAM_GROUP", "PG"], "The @RG PG field."),
        Opt::text(&["PLATFORM_MODEL", "PM"], "The @RG PM field."),
        Opt::text(&["COMMENT", "CO"], "One @CO line each.").repeated(),
        Opt::text(&["DESCRIPTION", "DS"], "The @RG DS field."),
        Opt::text(
            &["RUN_DATE", "DT"],
            "The @RG DT field, ISO 8601 (2020-01-02, 2020-01-02T03:04:05+05:30), written in UTC.",
        ),
        Opt::text(
            &["SORT_ORDER", "SO"],
            "unsorted, queryname, coordinate or duplicate (default queryname).",
        ),
        Opt::int(
            &["MIN_Q"],
            "The lowest base quality allowed, 0 or more (default 0).",
        ),
        Opt::int(
            &["MAX_Q"],
            "The highest base quality allowed, 93 or less (default 93).",
        ),
        Opt::ignored_bool(
            &["STRIP_UNPAIRED_MATE_NUMBER"],
            "deprecated in Picard, which never reads it: /1 and /2 are always removed",
        ),
        Opt::bool(
            &["ALLOW_AND_IGNORE_EMPTY_LINES"],
            "Skip blank lines of the FASTQ (default false).",
        ),
        Opt::bool(
            &["ALLOW_EMPTY_FASTQ"],
            "Write a file with no record for an empty FASTQ (default false).",
        ),
        record_edit::COMPRESSION_OPTION,
        Opt::bool(
            &["CREATE_INDEX"],
            "Write a .bai beside a BAM OUTPUT with SORT_ORDER=coordinate (default false).",
        ),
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
        Opt::rejected(&["INPUT", "I"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        crate::registry::STRINGENCY_NO_RECORDS,
        crate::registry::REFERENCE_OPTION,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The `@RG` fields after `ID`, in the order Picard sets them, each with
/// its option.
const FIELDS: [(&str, Other<rg::Standard>); 10] = [
    ("SAMPLE_NAME", rg::SAMPLE),
    ("LIBRARY_NAME", rg::LIBRARY),
    ("PLATFORM", rg::PLATFORM),
    ("PLATFORM_UNIT", rg::PLATFORM_UNIT),
    ("SEQUENCING_CENTER", rg::SEQUENCING_CENTER),
    ("PREDICTED_INSERT_SIZE", rg::PREDICTED_MEDIAN_INSERT_SIZE),
    ("DESCRIPTION", rg::DESCRIPTION),
    ("RUN_DATE", rg::PRODUCED_AT),
    ("PLATFORM_MODEL", rg::PLATFORM_MODEL),
    ("PROGRAM_GROUP", rg::PROGRAM),
];

/// The options of one run.
#[derive(Clone, Debug)]
pub struct Options {
    pub fastq: PathBuf,
    pub fastq2: Option<PathBuf>,
    pub sequential: bool,
    /// `QUALITY_FORMAT`; `None` asks for detection.
    pub quality_format: Option<QualityFormat>,
    pub read_group: String,
    /// `(tag, value)` after `ID`, in Picard's order.
    pub fields: Vec<(Other<rg::Standard>, String)>,
    pub comments: Vec<String>,
    /// `SORT_ORDER`; never `unknown`.
    pub sort_order: SortOrder,
    pub min_q: i64,
    pub max_q: i64,
    pub allow_empty_lines: bool,
    pub allow_empty_fastq: bool,
    pub records_in_ram: usize,
    pub tmp_dir: Option<PathBuf>,
    /// The writer's options: `OUTPUT`, `COMPRESSION_LEVEL`, `CREATE_INDEX`,
    /// `CREATE_MD5_FILE`, `REFERENCE_SEQUENCE`, threads.
    pub writer: record_edit::Options,
}

/// A text option: `None` when absent or `null`.
fn text(inv: &Invocation, name: &str) -> Option<String> {
    inv.get(name)
        .filter(|value| *value != "null")
        .map(str::to_owned)
}

/// A Picard `Boolean`: `null` is the default.
fn flag(inv: &Invocation, name: &str) -> Result<bool> {
    if inv.get(name) == Some("null") {
        return Ok(false);
    }
    inv.flag(name, false)
}

/// A Picard `int`.
fn int(inv: &Invocation, name: &str, default: i64) -> Result<i64> {
    match inv.get(name) {
        None => Ok(default),
        Some(value) => crate::java::parse_integer(value, 32).map_err(|_| {
            Error::Usage(format!(
                "{name}={value}: Problem constructing int from the string '{value}'."
            ))
        }),
    }
}

/// True for an input htsjdk's `IOUtil.isRegularPath` rejects: standard
/// input, a pipe, a device. A missing file is an input error.
fn is_other(path: &Path) -> Result<bool> {
    if path == Path::new("-") {
        return Ok(true);
    }
    let meta = fs::metadata(path).map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(!meta.is_file() && !meta.is_dir())
}

impl Options {
    /// The options of `inv`, checked in the order Picard checks them:
    /// required options, values, `MIN_Q`, `MAX_Q`, then the quality format
    /// of an input that is no regular file.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Self::parse(inv, true)
    }

    /// The options of the `fastq-to-sam` step of a FASTQ chain: `FASTQ` is
    /// the chain's source, and the writer's options (`OUTPUT`,
    /// `COMPRESSION_LEVEL`, `CREATE_INDEX`, `CREATE_MD5_FILE`) belong to
    /// the `write` step, so they are refused.
    pub fn for_stage(inv: &Invocation) -> Result<Self> {
        record_edit::check_stage(inv)?;
        Self::parse(inv, false)
    }

    fn parse(inv: &Invocation, writes: bool) -> Result<Self> {
        let required: &[&str] = if writes {
            &["FASTQ", "OUTPUT", "SAMPLE_NAME"]
        } else {
            &["FASTQ", "SAMPLE_NAME"]
        };
        for name in required {
            if text(inv, name).is_none() {
                return Err(Error::Usage(format!("Option '{name}' is required.")));
            }
        }
        let quality_format = text(inv, "QUALITY_FORMAT")
            .map(|value| {
                QualityFormat::parse(&value).ok_or_else(|| {
                    Error::Usage(format!(
                        "'{value}' is not a valid value for FastqQualityFormat."
                    ))
                })
            })
            .transpose()?;
        let sort_order = match text(inv, "SORT_ORDER") {
            None => SortOrder::Queryname,
            Some(value) => SortOrder::parse(&value).ok_or_else(|| {
                Error::Usage(format!(
                    "'{value}' is not a valid value for SortOrder. Possible values: unsorted, \
                     queryname, coordinate, duplicate"
                ))
            })?,
        };
        if sort_order == SortOrder::Unknown {
            return Err(Error::Usage(
                "SORT_ORDER=unknown: Picard sorts unknown with no comparator and fails on the \
                 first record (SAMRecord cannot be cast to Comparable); choose unsorted, \
                 queryname, coordinate or duplicate"
                    .to_owned(),
            ));
        }
        let read_group = match inv.get("READ_GROUP_NAME") {
            None => "A".to_owned(),
            Some("null") => {
                return Err(Error::Usage(
                    "READ_GROUP_NAME=null: the read group needs an ID".to_owned(),
                ));
            }
            Some(name) => name.to_owned(),
        };
        let mut fields = Vec::new();
        for (name, tag) in FIELDS {
            let Some(value) = text(inv, name) else {
                continue;
            };
            let value = match name {
                "RUN_DATE" => date::parse(&value).map(date::format_utc).map_err(|_| {
                    Error::Usage(format!(
                        "Problem constructing Iso8601Date from the string '{value}'."
                    ))
                })?,
                "PREDICTED_INSERT_SIZE" => crate::java::parse_integer(&value, 32)
                    .map(|n| n.to_string())
                    .map_err(|_| {
                        Error::Usage(format!(
                            "Problem constructing Integer from the string '{value}'."
                        ))
                    })?,
                _ => value,
            };
            fields.push((tag, value));
        }
        let min_q = int(inv, "MIN_Q", 0)?;
        let max_q = int(inv, "MAX_Q", 93)?;
        if min_q < 0 {
            return Err(Error::Usage("MIN_Q must be >= 0".to_owned()));
        }
        if max_q > 93 {
            return Err(Error::Usage("MAX_Q must be <= 93".to_owned()));
        }
        let fastq = PathBuf::from(inv.get("FASTQ").unwrap_or_default());
        let fastq2 = text(inv, "FASTQ2").map(PathBuf::from);
        let regular =
            !is_other(&fastq)? && fastq2.as_deref().map(is_other).transpose()? != Some(true);
        if quality_format.is_none() && !regular {
            return Err(Error::Usage(
                "QUALITY_FORMAT must be specified when either of FASTQ or FASTQ2 is not a \
                 regular file"
                    .to_owned(),
            ));
        }
        let sequential = flag(inv, "USE_SEQUENTIAL_FASTQS")?;
        if sequential && !regular {
            return Err(Error::Usage(
                "USE_SEQUENTIAL_FASTQS reads FASTQ files by their names: standard input or a \
                 pipe has none"
                    .to_owned(),
            ));
        }
        let records_in_ram = match inv.parse_opt::<i64>("MAX_RECORDS_IN_RAM")? {
            None => DEFAULT_RECORDS_IN_RAM,
            Some(n) => usize::try_from(n).ok().filter(|n| *n >= 1).ok_or_else(|| {
                Error::Usage(format!("MAX_RECORDS_IN_RAM={n}: expected 1 or more"))
            })?,
        };
        let mut writer = if writes {
            record_edit::Options::from_invocation(inv)?
        } else {
            record_edit::Options::with_output(inv, PathBuf::new())?
        };
        writer.input = if fastq == Path::new("-") {
            PathBuf::from("/dev/stdin")
        } else {
            fastq.clone()
        };
        writer.reads = fastq2.iter().cloned().collect();
        writer.mode = Mode::Rewrite;
        Ok(Self {
            fastq,
            fastq2,
            sequential,
            quality_format,
            read_group,
            fields,
            comments: inv.all("COMMENT").to_vec(),
            sort_order,
            min_q,
            max_q,
            allow_empty_lines: flag(inv, "ALLOW_AND_IGNORE_EMPTY_LINES")?,
            allow_empty_fastq: flag(inv, "ALLOW_EMPTY_FASTQ")?,
            records_in_ram,
            tmp_dir: inv.all("TMP_DIR").first().map(PathBuf::from),
            writer,
        })
    }

    /// The order of the records written, `None` for file order.
    pub fn order(&self) -> Option<Order> {
        match self.sort_order {
            SortOrder::Queryname => Some(Order::Queryname),
            SortOrder::Coordinate => Some(Order::Coordinate),
            SortOrder::Duplicate => Some(Order::Duplicate),
            SortOrder::Unsorted | SortOrder::Unknown => None,
        }
    }

    /// `createSamFileHeader`: `@HD VN:1.6 SO`, the one `@RG`, the `@CO`
    /// lines.
    pub fn header(&self) -> sam::Header {
        let mut header = sam::Header::default();
        set_header_tag(&mut header, HeaderTag::SortOrder, self.sort_order.name());
        let mut map = Map::<ReadGroup>::default();
        for (tag, value) in &self.fields {
            map.other_fields_mut().insert(*tag, value.as_str().into());
        }
        header
            .read_groups_mut()
            .insert(self.read_group.as_str().into(), map);
        for comment in &self.comments {
            header.add_comment(comment.as_str());
        }
        header
    }
}

/// htsjdk `SequenceUtil.getSamReadNameFromFastqHeader`: the header cut at
/// its first space, then every trailing `/1` or `/2` removed.
pub fn sam_read_name(header: &[u8]) -> &[u8] {
    let mut name = header
        .iter()
        .position(|&b| b == b' ')
        .map_or(header, |at| &header[..at]);
    while name.ends_with(b"/1") || name.ends_with(b"/2") {
        name = &name[..name.len() - 2];
    }
    name
}

/// The extensions `getSequentialFileList` tries, in `FastqExtensions`
/// order.
const SEQUENTIAL_EXTENSIONS: [&str; 5] = [".fastq", ".fastq.gz", ".fq", ".fq.gz", ".bfq"];

/// `getSequentialFileList`: `base` (which must end `_001` and a FASTQ
/// extension) and the files numbered after it, up to the first that is no
/// readable regular file.
pub fn sequential_files(base: &Path) -> Result<Vec<PathBuf>> {
    let absolute = std::path::absolute(base).map_err(|source| Error::Input {
        path: base.to_path_buf(),
        source,
    })?;
    let text = absolute.to_string_lossy().into_owned();
    let Some(ext) = SEQUENTIAL_EXTENSIONS
        .iter()
        .find(|ext| text.ends_with(&format!("_001{ext}")))
    else {
        return Err(Error::Metric(format!(
            "Could not parse the FASTQ extension (expected '_001' + '[FASTQ, FASTQ_GZ, FQ, \
             FQ_GZ, BFQ]'): {text}"
        )));
    };
    let stem = &text[..text.len() - "_001".len() - ext.len()];
    let mut files = vec![absolute.clone()];
    for index in 2.. {
        let next = PathBuf::from(format!("{stem}_{index:03}{ext}"));
        let readable =
            fs::metadata(&next).is_ok_and(|m| m.is_file()) && fs::File::open(&next).is_ok();
        if !readable {
            break;
        }
        files.push(next);
    }
    Ok(files)
}

/// The record builder: the read group tag, the quality format and range.
pub(crate) struct Build {
    tags: Tags,
    format: Option<QualityFormat>,
    min_q: i64,
    max_q: i64,
    bases: Vec<u8>,
    qualities: Vec<u8>,
}

impl Build {
    fn new(opts: &Options, format: Option<QualityFormat>) -> Self {
        let mut tags = Tags::default();
        tags.set(
            *b"RG",
            TagValue::String(java_low_bytes(opts.read_group.as_bytes()).into_owned()),
        );
        Self {
            tags,
            format,
            min_q: opts.min_q,
            max_q: opts.max_q,
            bases: Vec::new(),
            qualities: Vec::new(),
        }
    }

    #[cfg(test)]
    pub(crate) fn for_tests() -> Self {
        let mut tags = Tags::default();
        tags.set(*b"RG", TagValue::String(b"A".to_vec()));
        Self {
            tags,
            format: Some(QualityFormat::Standard),
            min_q: 0,
            max_q: 93,
            bases: Vec::new(),
            qualities: Vec::new(),
        }
    }

    /// `createSamRecord` of `rec` under `name` with `flags`: unmapped,
    /// the bases normalized, the qualities converted and checked.
    pub(crate) fn record(
        &mut self,
        rec: &FastqRecord,
        name: &[u8],
        flags: u16,
    ) -> Result<RawRecord> {
        let name = java_low_bytes(name);
        let shown = String::from_utf8_lossy(&name).into_owned();
        if name.contains(&b'\t') {
            return Err(Error::Metric(format!(
                "read name {shown:?} holds a tab, which ends a SAM field: Picard writes it as \
                 it is and the SAM line breaks"
            )));
        }
        if name.len() > MAX_NAME_BYTES {
            return Err(Error::Metric(format!(
                "read {shown}: its name is {} bytes, more than the {MAX_NAME_BYTES} a BAM \
                 record holds",
                name.len()
            )));
        }
        self.bases.clear();
        if rec.bases != b"*" {
            self.bases
                .extend(java_low_bytes(&rec.bases).iter().map(|&b| match b {
                    b'.' => b'N',
                    other => other.to_ascii_uppercase(),
                }));
        }
        let Some(format) = self.format else {
            return Err(Error::Metric(
                "the first FASTQ is empty, so no quality format was detected for the records \
                 that follow; give QUALITY_FORMAT"
                    .to_owned(),
            ));
        };
        self.qualities.clear();
        for &b in java_low_bytes(&rec.qualities).iter() {
            let q = quality_format::to_phred(format, b).map_err(Error::Metric)?;
            self.qualities.push(q);
        }
        for &q in &self.qualities {
            if i64::from(q) < self.min_q || i64::from(q) > self.max_q {
                return Err(Error::Metric(format!(
                    "Base quality {q} is not in the range {}..{} for read {}",
                    self.min_q,
                    self.max_q,
                    String::from_utf8_lossy(&rec.name)
                )));
            }
        }
        if self.bases.len() != self.qualities.len() {
            return Err(Error::Metric(format!(
                "Mismatch between read length and quals length writing read {shown}; read \
                 length: {}; quals length: {}",
                self.bases.len(),
                self.qualities.len()
            )));
        }
        check_bases(&self.bases, &shown)?;
        RawRecord::from_fields(&Fields {
            name: &name,
            flags,
            reference_id: -1,
            alignment_start: 0,
            mapping_quality: 0,
            cigar: &[],
            mate_reference_id: -1,
            mate_alignment_start: 0,
            template_length: 0,
            bases: &self.bases,
            qualities: Some(&self.qualities),
            tags: &self.tags,
        })
        .map_err(Error::Record)
    }
}

/// htsjdk `SAMUtils.bytesToCompressedBases`: a base a BAM cannot hold fails
/// with its sentence, `High` for the first base of a byte, `Low` for the
/// second.
fn check_bases(bases: &[u8], read: &str) -> Result<()> {
    const ALLOWED: &[u8] = b"=ACGTNMRSVWYHKDB";
    match bases.iter().position(|b| !ALLOWED.contains(b)) {
        None => Ok(()),
        Some(at) => {
            let half = if at % 2 == 0 { "High" } else { "Low" };
            let base = bases[at];
            Err(Error::Metric(format!(
                "Bad base passed to charToCompressedBase{half}: {}({}) in read: {read}",
                char::from(base),
                base as i8
            )))
        }
    }
}

/// One FASTQ, or a pair, being read.
struct Files {
    first: Reader,
    second: Option<Reader>,
    /// Records taken from `first`, for the line of an error.
    taken: u64,
}

/// The records of the FASTQ files in file order: each pair first, then
/// second.
pub struct Converter {
    header: sam::Header,
    build: Build,
    /// The file pairs not opened yet.
    pending: std::vec::IntoIter<(PathBuf, Option<PathBuf>)>,
    current: Option<Files>,
    /// The reader of a FASTQ that is no regular file, read once.
    stream: Option<Reader>,
    allow_empty_lines: bool,
    second: Option<RawRecord>,
    rec1: FastqRecord,
    rec2: FastqRecord,
}

impl Converter {
    /// Open the FASTQ files as `doWork` does: the first record of `FASTQ`
    /// read (an empty file fails unless `ALLOW_EMPTY_FASTQ`), the quality
    /// format detected, the file list of `USE_SEQUENTIAL_FASTQS` built.
    pub fn new(opts: &Options) -> Result<Self> {
        if let Some(second) = &opts.fastq2
            && !second.exists()
            && second != Path::new("-")
        {
            return Err(Error::Input {
                path: second.clone(),
                source: io::ErrorKind::NotFound.into(),
            });
        }
        let first = Reader::open(&opts.fastq, opts.allow_empty_lines)?;
        let regular = !is_other(&opts.fastq)?
            && opts.fastq2.as_deref().map(is_other).transpose()? != Some(true);
        let mut format = opts.quality_format;
        if first.has_next() {
            if regular {
                let mut readers = vec![Reader::open(&opts.fastq, opts.allow_empty_lines)?];
                if let Some(second) = &opts.fastq2 {
                    readers.push(Reader::open(second, opts.allow_empty_lines)?);
                }
                format = Some(quality_format::detect(
                    &mut readers,
                    quality_format::MAX_RECORDS,
                    opts.quality_format,
                )?);
            }
        } else if !opts.allow_empty_fastq {
            return Err(Error::Metric(
                "Input fastq is empty. Set ALLOW_EMPTY_FASTQ if you still want to write out a \
                 file with no reads."
                    .to_owned(),
            ));
        }
        let pairs: Vec<(PathBuf, Option<PathBuf>)> = if opts.sequential {
            let firsts = sequential_files(&opts.fastq)?;
            let seconds = opts.fastq2.as_deref().map(sequential_files).transpose()?;
            match seconds {
                None => firsts.into_iter().map(|f| (f, None)).collect(),
                Some(seconds) if seconds.len() != firsts.len() => {
                    return Err(Error::Metric(format!(
                        "Found {} files for FASTQ and {} files for FASTQ2.",
                        firsts.len(),
                        seconds.len()
                    )));
                }
                Some(seconds) => firsts
                    .into_iter()
                    .zip(seconds)
                    .map(|(f, s)| (f, Some(s)))
                    .collect(),
            }
        } else {
            vec![(opts.fastq.clone(), opts.fastq2.clone())]
        };
        Ok(Self {
            header: opts.header(),
            build: Build::new(opts, format),
            pending: pairs.into_iter(),
            current: None,
            stream: (!regular).then_some(first),
            allow_empty_lines: opts.allow_empty_lines,
            second: None,
            rec1: FastqRecord::default(),
            rec2: FastqRecord::default(),
        })
    }

    /// The header of the records.
    pub fn header(&self) -> sam::Header {
        self.header.clone()
    }

    /// The next record into `out`; false after the last.
    pub fn next(&mut self, out: &mut RawRecord) -> Result<bool> {
        if let Some(second) = self.second.take() {
            *out = second;
            return Ok(true);
        }
        loop {
            if self.current.is_none() {
                let Some((first, second)) = self.pending.next() else {
                    return Ok(false);
                };
                let first = match self.stream.take() {
                    Some(stream) => stream,
                    None => Reader::open(&first, self.allow_empty_lines)?,
                };
                let second = second
                    .map(|path| Reader::open(&path, self.allow_empty_lines))
                    .transpose()?;
                self.current = Some(Files {
                    first,
                    second,
                    taken: 0,
                });
            }
            let files = self.current.as_mut().expect("opened above");
            match files.second.as_mut() {
                None => {
                    if !files.first.next(&mut self.rec1)? {
                        self.current = None;
                        continue;
                    }
                    files.taken += 1;
                    let name = named(&self.rec1, files.taken)?;
                    *out = self.build.record(&self.rec1, name, 0x4)?;
                    return Ok(true);
                }
                Some(second) => {
                    if !(files.first.has_next() && second.has_next()) {
                        if files.first.has_next() || second.has_next() {
                            return Err(Error::Metric(
                                "Input paired fastq files must be the same length".to_owned(),
                            ));
                        }
                        self.current = None;
                        continue;
                    }
                    files.first.next(&mut self.rec1)?;
                    second.next(&mut self.rec2)?;
                    files.taken += 1;
                    let name1 = named(&self.rec1, files.taken)?;
                    let name2 = named(&self.rec2, files.taken)?;
                    for (number, name) in [(1, name1), (2, name2)] {
                        if name.is_empty() {
                            return Err(Error::Metric(format!(
                                "Pair read name {number} cannot be empty: FASTQ record {} \
                                 (line {}) of the pair",
                                files.taken,
                                4 * files.taken - 3
                            )));
                        }
                    }
                    if name1 != name2 {
                        return Err(Error::Metric(format!(
                            "In paired mode, read name 1 ({}) does not match read name 2 ({})",
                            String::from_utf8_lossy(name1),
                            String::from_utf8_lossy(name2)
                        )));
                    }
                    let name = name1.to_vec();
                    *out = self
                        .build
                        .record(&self.rec1, &name, 0x1 | 0x4 | 0x8 | 0x40)?;
                    self.second = Some(self.build.record(
                        &self.rec2,
                        &name,
                        0x1 | 0x4 | 0x8 | 0x80,
                    )?);
                    return Ok(true);
                }
            }
        }
    }
}

/// The SAM name of `rec`, the `taken`th record of its file; a header of
/// `@` alone has none.
fn named(rec: &FastqRecord, taken: u64) -> Result<&[u8]> {
    if rec.name.is_empty() {
        return Err(Error::Metric(format!(
            "FASTQ record {taken} (line {}) has no read name: its header line is @ alone",
            4 * taken - 3
        )));
    }
    Ok(sam_read_name(&rec.name))
}

/// Bytes of BAM records a [`RecordStream`] holds before it converts more.
const STREAM_BUFFER: usize = 1 << 16;

/// The records of a [`Converter`] as the stream a BAM holds after its
/// header: `block_size` and the record, one after another, for the loop
/// that reads a BAM. A failure is an `io::Error` holding the sentence.
pub struct RecordStream {
    converter: Converter,
    buffer: Vec<u8>,
    at: usize,
    done: bool,
    record: RawRecord,
}

impl RecordStream {
    pub fn new(converter: Converter) -> Self {
        Self {
            converter,
            buffer: Vec::with_capacity(STREAM_BUFFER),
            at: 0,
            done: false,
            record: RawRecord::default(),
        }
    }

    fn refill(&mut self) -> io::Result<()> {
        self.buffer.clear();
        self.at = 0;
        while !self.done && self.buffer.len() < STREAM_BUFFER {
            match self.converter.next(&mut self.record) {
                Ok(true) => self.record.write_to(&mut self.buffer)?,
                Ok(false) => self.done = true,
                Err(e) => return Err(io::Error::other(e.to_string())),
            }
        }
        Ok(())
    }
}

impl Read for RecordStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.at == self.buffer.len() {
            self.refill()?;
        }
        let n = out.len().min(self.buffer.len() - self.at);
        out[..n].copy_from_slice(&self.buffer[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    run(&opts)?;
    Ok(ToolOutput::NONE)
}

/// Convert the FASTQ files of `opts` into `OUTPUT` (and its index and MD5
/// when asked), each under a temporary name until every file is complete.
pub fn run(opts: &Options) -> Result<()> {
    record_edit::check_output(&opts.writer)?;
    let mut converter = Converter::new(opts)?;
    let header = converter.header();
    let mut record = RawRecord::default();
    match opts.order() {
        None => {
            let mut out = Out::create(&opts.writer, &header)?;
            while converter.next(&mut record)? {
                out.write(&mut record, Mode::Rewrite)?;
            }
            out.finish(&header, &opts.writer)
        }
        Some(order) => {
            let temp = TempDir::new(opts.tmp_dir.as_deref(), "fastq-to-sam");
            let limits = Limits {
                records: opts.records_in_ram,
                bytes: usize::MAX,
                threads: opts.writer.threads,
            };
            let mut sorter = RecordSorter::new(order, &header, &temp, limits);
            while converter.next(&mut record)? {
                sorter.push(std::mem::take(&mut record))?;
            }
            let (mut sorted, _) = sorter.finish()?;
            let mut out = Out::create(&opts.writer, &header)?;
            while let Some(mut record) = sorted.next_record()? {
                out.write(&mut record, Mode::Rewrite)?;
            }
            out.finish(&header, &opts.writer)
        }
    }
}

/// The lower-case endings of a FASTQ chain's source (`R1.fastq.gz`): a
/// chain tells a FASTQ by its name, since FASTQ and SAM text both start
/// with `@`.
const SOURCE_NAMES: [&str; 4] = [".fastq", ".fq", ".fastq.gz", ".fq.gz"];

/// True when `path` names a FASTQ by its ending, upper or lower case: the
/// source of a FASTQ chain, whose first step is `fastq-to-sam`.
pub fn is_fastq_name(path: &Path) -> bool {
    let name = path.to_string_lossy().to_ascii_lowercase();
    SOURCE_NAMES.iter().any(|ending| name.ends_with(ending))
}

/// The options of the `fastq-to-sam` step, checked before the first read.
pub fn check_stage(inv: &Invocation) -> Result<()> {
    Options::for_stage(inv).map(|_| ())
}

/// `FastqToSam` as the first step of a FASTQ chain: the records of
/// [`FastqSource`] in `SORT_ORDER` under the tool's header. `unsorted`
/// hands them on as read; any other order holds them in a sort, as the
/// tool sorts them before it writes.
pub fn stage<'t>(inv: &Invocation, _frame: &Frame, temp: &'t TempDir) -> Result<Stage<'t>> {
    let opts = Options::for_stage(inv)?;
    let header = opts.header();
    let Some(order) = opts.order() else {
        return Ok(Stage::Transform(Box::new(InOrder { header, records: 0 })));
    };
    let limits = Limits {
        records: opts.records_in_ram,
        bytes: inv.sort_memory.unwrap_or(usize::MAX),
        threads: inv.threads,
    };
    Ok(Stage::Barrier(Box::new(Sorting {
        sorter: RecordSorter::new(order, &header, temp, limits),
        header,
        records: 0,
    })))
}

/// The step with `SORT_ORDER=unsorted`: the records as read.
struct InOrder {
    header: sam::Header,
    records: u64,
}

impl Transform for InOrder {
    fn header(&self, _up: &sam::Header) -> Result<sam::Header> {
        Ok(self.header.clone())
    }

    fn apply(&mut self, batch: &mut Vec<RawRecord>) -> Result<()> {
        self.records += batch.len() as u64;
        Ok(())
    }

    fn counters(&self) -> Counters {
        Counters {
            records_in: self.records,
            records_out: self.records,
            changed: 0,
        }
    }
}

/// The step with a sort order: every record held, then handed on sorted.
struct Sorting<'t> {
    sorter: RecordSorter<'t>,
    header: sam::Header,
    records: u64,
}

impl<'t> Barrier<'t> for Sorting<'t> {
    fn push(&mut self, batch: &[RawRecord]) -> Result<()> {
        for record in batch {
            self.sorter.push(record.clone())?;
            self.records += 1;
        }
        Ok(())
    }

    fn seal(self: Box<Self>) -> Result<Sealed<'t>> {
        let Sorting {
            sorter,
            header,
            records,
        } = *self;
        let (sorted, _) = sorter.finish()?;
        Ok(Sealed {
            header,
            next: Next::Records(Box::new(sorted)),
            products: Products {
                counters: Some(Counters {
                    records_in: records,
                    records_out: records,
                    changed: 0,
                }),
                ..Products::default()
            },
        })
    }
}

/// The source of a FASTQ chain: the records [`Converter`] makes of the
/// `fastq-to-sam` step's `FASTQ` and `FASTQ2`, in file order, under the
/// tool's header.
pub struct FastqSource {
    opts: Options,
    label: String,
}

impl FastqSource {
    /// The source of the step whose options are `inv`.
    pub fn new(inv: &Invocation) -> Result<Self> {
        let opts = Options::for_stage(inv)?;
        let label = opts.fastq.display().to_string();
        Ok(Self { opts, label })
    }

    /// The files read: `FASTQ` and `FASTQ2`.
    fn files(&self) -> Vec<PathBuf> {
        std::iter::once(&self.opts.fastq)
            .chain(&self.opts.fastq2)
            .cloned()
            .collect()
    }
}

impl Source for FastqSource {
    fn read(
        &self,
        _threads: usize,
        bytes: &Arc<AtomicU64>,
        consume: &mut dyn FnMut(Frame, &mut dyn Records) -> Result<()>,
    ) -> Result<()> {
        let converter = Converter::new(&self.opts)?;
        let mut frame = Frame::new(converter.header(), self.label.clone());
        frame.reads = self.files();
        let mut records = ConverterRecords { converter };
        consume(frame, &mut records)?;
        let size: u64 = self
            .files()
            .iter()
            .filter_map(|path| fs::metadata(path).ok())
            .map(|meta| meta.len())
            .sum();
        bytes.fetch_add(size, Ordering::Relaxed);
        Ok(())
    }

    fn replayable(&self) -> bool {
        self.files()
            .iter()
            .all(|path| fs::metadata(path).is_ok_and(|m| m.is_file()) && !path.starts_with("/dev"))
    }

    fn spool(&self, _temp: &TempDir) -> Result<Box<dyn Source>> {
        Err(Error::Usage(format!(
            "{}: a FASTQ that is no regular file is read once, and a step after fastq-to-sam \
             reads its stream twice: give the FASTQ as a file",
            self.label
        )))
    }
}

/// The records of a [`Converter`] in batches.
struct ConverterRecords {
    converter: Converter,
}

impl Records for ConverterRecords {
    fn next_batch(&mut self, out: &mut Vec<RawRecord>) -> Result<bool> {
        let mut filled = 0;
        while filled < BATCH_RECORDS {
            if filled == out.len() {
                out.push(RawRecord::default());
            }
            if !self.converter.next(&mut out[filled])? {
                break;
            }
            filled += 1;
        }
        out.truncate(filled);
        Ok(filled > 0)
    }
}

#[cfg(test)]
mod tests;
