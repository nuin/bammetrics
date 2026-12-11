//! `CollectIndependentReplicateMetrics`, mirroring Picard 3.5.0: from a
//! BAM and a VCF of the same sample, the rate at which reads that look like
//! duplicates are independent observations, from duplicate sets of two
//! and three reads over heterozygous sites. One `IndependentReplicateMetric`
//! row, three `Byte` histograms (`alleleBalanceCount`, `diffAllelesCount`,
//! `sameAllelesCount`) and, with `MATRIX_OUTPUT`, the UMI confusion matrix.
//! Picard 3.5.0 marks the tool experimental; two Picard runs on one input
//! give the same files, so its output is the oracle.
//!
//! Picard reads the VCF's heterozygous SNP sites for the sample
//! ([`sites::read_sites`]), then queries the indexed BAM for the records
//! that overlap a site. Here one coordinate pass keeps the same records,
//! in file order ([`sites::Overlap`]); the stand-alone tool still refuses
//! an input without an index beside it (`INPUT file must have an index.`),
//! and never opens the index. The records that pass Picard's filters
//! (mapped, primary, `MAPQ >= MINIMUM_MQ`, and with
//! `FILTER_UNPAIRED_READS` paired with the mate mapped) are sorted as
//! `DuplicateSetIterator` sorts them (`SAMRecordDuplicateComparator`,
//! `MAX_RECORDS_IN_RAM`, `TMP_DIR`) and walked set by set
//! ([`walk::Walk`]).
//!
//! As a chain tap the tool reads no index; it needs a stream whose header
//! says `SO:coordinate`, and a record that starts before the one before it
//! fails naming both, since the index query returns records in coordinate
//! order. `STOP_AFTER` counts duplicate sets after the sort, so it never
//! shortens the read ([`crate::stage::tap_limits`]).
//!
//! Where Picard fails with an exception that has no sentence of its own,
//! the tool fails at the same point with one of these (probed on Picard
//! 3.5.0): an `Integer` option given `null` fails as
//! `OPTION=null: Picard fails here with a NullPointerException`, where
//! Picard unboxes it: `MINIMUM_GQ` before the sites are read, `MINIMUM_MQ`
//! after the sites and before the first record (also on an empty VCF),
//! `MINIMUM_BQ` at the first base read at a site, `STOP_AFTER` at the end
//! of the first set of two or three reads that reaches the check,
//! `BARCODE_BQ` and `BARCODE_TAG` at the first set of two, and
//! `MINIMUM_BARCODE_BQ` at the first barcode quality compared (never, when
//! no read has a `BARCODE_BQ` tag). `PROGRESS_STEP_INTERVAL=0` fails at the
//! first duplicate set, a kept site on a contig without a `##contig` line
//! when the site is read, and a read without base qualities at a site when
//! its quality is read.

pub mod sites;
pub mod walk;

use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::{bam, sam};

use crate::bam_index_stats::find_any_index;
use crate::bam_raw::RawRecord;
use crate::compare_metrics::{JavaFile, check_writable};
use crate::duplicate_sets::DuplicateSets;
use crate::error::{Error, Result};
use crate::metric::ToolOutput;
use crate::pass::{self, Accumulator, Collector};
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_order::{Libraries, Order, Scoring};
use crate::sam_sort::{Keyed, Limits, SPILL_LEVEL};
use crate::simple_mark_duplicates_with_mate_cigar::Member;
use crate::spill::{DirRef, Sorted, Sorter, TempDir};
use crate::vcf::{self, Contig, Dictionary, VcfReader};

pub use sites::{Overlap, Site};
pub use walk::{Flow, Report, Row, Walk};

const UNMAPPED: u16 = 0x4;
const PAIRED: u16 = 0x1;
const MATE_UNMAPPED: u16 = 0x8;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// Picard's `MAX_RECORDS_IN_RAM` default.
const DEFAULT_RECORDS_IN_RAM: i64 = 500_000;

pub const TOOL: Tool = Tool {
    name: "CollectIndependentReplicateMetrics",
    summary: "one IndependentReplicateMetric row: how many reads that look like duplicates \
              are independent replicates, from sets of two and three reads over the VCF's \
              heterozygous sites, with three histograms and, with MATRIX_OUTPUT, the UMI \
              confusion matrix. Picard 3.5.0 marks this tool experimental.",
    options: &[
        Opt::path(
            &["VCF", "V"],
            "The VCF with the sample's genotypes, plain or gzip.",
        )
        .required(),
        Opt::path(
            &["MATRIX_OUTPUT", "MO"],
            "Write the UMI confusion matrix of the same-allele sets of two to this file.",
        )
        .written(),
        Opt::int(
            &["MINIMUM_GQ", "GQ"],
            "Lowest GQ of a site to use; a missing GQ is -1 (default 90).",
        ),
        Opt::int(
            &["MINIMUM_MQ", "MQ"],
            "Lowest mapping quality of a read to use (default 40).",
        ),
        Opt::int(
            &["MINIMUM_BQ", "BQ"],
            "A set with a read whose base quality at the site is at most this is skipped \
             (default 17).",
        ),
        Opt::text(
            &["SAMPLE", "ALIAS"],
            "The VCF sample; may be left out when the VCF holds one sample.",
        ),
        Opt::int(
            &["STOP_AFTER"],
            "Stop after this many duplicate sets, counted after the sort; 0 reads them all.",
        ),
        Opt::text(&["BARCODE_TAG"], "The UMI tag (default RX)."),
        Opt::text(
            &["BARCODE_BQ"],
            "The UMI base quality tag, Phred+33 (default QX).",
        ),
        Opt::int(
            &["MINIMUM_BARCODE_BQ", "MBQ"],
            "A set of two whose UMI has a base quality below this does not use its UMIs \
             (default 30).",
        ),
        Opt::bool(
            &["FILTER_UNPAIRED_READS", "FUR"],
            "Drop reads that are not paired or whose mate is unmapped (default true).",
        ),
        Opt::int(
            &["PROGRESS_STEP_INTERVAL"],
            "Progress is not logged; 0 fails at the first duplicate set, as Picard's \
             progress logger divides by it (default 100000).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the sorted runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Records held in memory before a sorted run spills to TMP_DIR, 1 or more \
             (default 500000).",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: Some(collector),
    status: None,
};

/// The options as Picard reads them; `None` for an `Integer` or `String`
/// given `null`, which fails where Picard unboxes or reads it.
#[derive(Clone, Debug)]
pub struct Options {
    pub vcf: PathBuf,
    pub matrix: Option<PathBuf>,
    pub minimum_gq: Option<i32>,
    pub minimum_mq: Option<i32>,
    pub minimum_bq: Option<i32>,
    pub sample: Option<String>,
    pub stop_after: Option<i32>,
    pub barcode_tag: Option<String>,
    pub barcode_bq: Option<String>,
    pub minimum_barcode_bq: Option<i32>,
    pub filter_unpaired: bool,
    pub progress_interval: i32,
    /// `MAX_RECORDS_IN_RAM` as given; below 1 fails when the sort is made.
    pub records_in_ram: i64,
    pub limits: Limits,
    pub tmp_dir: Option<PathBuf>,
}

/// An `Integer` option: `None` for `null`.
fn nullable_int(inv: &Invocation, name: &str, default: i32) -> Result<Option<i32>> {
    match inv.get(name) {
        Some("null") => Ok(None),
        _ => inv.parse(name, default).map(Some),
    }
}

/// A `String` option: `None` for `null`.
fn nullable_text(inv: &Invocation, name: &str, default: Option<&str>) -> Option<String> {
    match inv.get(name) {
        Some("null") => None,
        Some(value) => Some(value.to_owned()),
        None => default.map(str::to_owned),
    }
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let vcf = inv
            .get("VCF")
            .filter(|v| *v != "null")
            .ok_or_else(|| Error::Usage("Option 'VCF' is required.".to_owned()))?;
        let records_in_ram: i64 = inv.parse("MAX_RECORDS_IN_RAM", DEFAULT_RECORDS_IN_RAM)?;
        Ok(Self {
            vcf: PathBuf::from(vcf),
            matrix: inv
                .get("MATRIX_OUTPUT")
                .filter(|v| *v != "null")
                .map(PathBuf::from),
            minimum_gq: nullable_int(inv, "MINIMUM_GQ", 90)?,
            minimum_mq: nullable_int(inv, "MINIMUM_MQ", 40)?,
            minimum_bq: nullable_int(inv, "MINIMUM_BQ", 17)?,
            sample: nullable_text(inv, "SAMPLE", None),
            stop_after: nullable_int(inv, "STOP_AFTER", 0)?,
            barcode_tag: nullable_text(inv, "BARCODE_TAG", Some("RX")),
            barcode_bq: nullable_text(inv, "BARCODE_BQ", Some("QX")),
            minimum_barcode_bq: nullable_int(inv, "MINIMUM_BARCODE_BQ", 30)?,
            filter_unpaired: inv.flag("FILTER_UNPAIRED_READS", true)?,
            progress_interval: inv.parse("PROGRESS_STEP_INTERVAL", 100_000)?,
            records_in_ram,
            limits: Limits {
                records: usize::try_from(records_in_ram).unwrap_or(0).max(1),
                bytes: inv.sort_memory.unwrap_or(usize::MAX),
                threads: inv.threads.max(1),
            },
            tmp_dir: inv.all("TMP_DIR").first().map(PathBuf::from),
        })
    }
}

/// `IOUtil.assertFileIsReadable` with htsjdk's messages.
fn assert_readable(path: &Path) -> Result<()> {
    let file = JavaFile::new(&path.to_string_lossy());
    let absolute = Path::new(&file.absolute);
    if !absolute.exists() {
        return Err(Error::Metric(format!(
            "Cannot read non-existent file: {}",
            file.uri()
        )));
    }
    if absolute.is_dir() {
        return Err(Error::Metric(format!(
            "Cannot read file because it is a directory: {}",
            file.uri()
        )));
    }
    Ok(())
}

/// The checks of `doWork` before the VCF header is read, in Picard's
/// order: `VCF` then `INPUT` readable, an index beside `INPUT` (`hasIndex`:
/// SAM text and standard input have none; the index is never opened), then
/// `OUTPUT` and `MATRIX_OUTPUT` writable.
pub fn check_input(inv: &Invocation) -> Result<()> {
    let opts = Options::from_invocation(inv)?;
    assert_readable(&opts.vcf)?;
    assert_readable(&inv.input)?;
    let regular = std::fs::metadata(&inv.input).is_ok_and(|m| m.is_file());
    if find_any_index(&inv.input).is_none() || (regular && crate::cram::is_sam(&inv.input)) {
        return Err(Error::Metric("INPUT file must have an index.".to_owned()));
    }
    for output in inv.output.iter().chain(&opts.matrix) {
        check_writable(&output.to_string_lossy())?;
    }
    Ok(())
}

/// How the records reach the tool.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    /// The tool on its own: an indexed file read whole.
    Alone,
    /// A chain tap: the stream must be in coordinate order.
    Tap,
}

/// The dictionary of a SAM header as `getSequenceDictionary` gives it.
fn header_dictionary(header: &sam::Header) -> Dictionary {
    header
        .reference_sequences()
        .iter()
        .map(|(name, map)| Contig {
            name: String::from_utf8_lossy(name).into_owned(),
            length: Some(usize::from(map.length()) as i64),
        })
        .collect()
}

/// The VCF header checks and the sites: the dictionaries, the sample, then
/// `getQueryIntervalsMap`.
fn read_vcf(inv: &Invocation, opts: &Options, header: &sam::Header) -> Result<Vec<Site>> {
    let mut reader = VcfReader::open(&opts.vcf)?;
    let vcf_dictionary = reader.dictionary();
    let bam_dictionary = header_dictionary(header);
    vcf::assert_dictionaries_equal_or_absent(
        Some(&bam_dictionary),
        &JavaFile::new(&inv.input.to_string_lossy()).absolute,
        vcf_dictionary.as_ref(),
        &JavaFile::new(&opts.vcf.to_string_lossy()).absolute,
    )?;
    let samples = reader.samples();
    let sample = match &opts.sample {
        None if samples.len() != 1 => {
            return Err(Error::Metric(format!(
                "When sample is null, VCF must have exactly 1 sample. found {}",
                samples.len()
            )));
        }
        None => 0,
        Some(name) => samples.iter().position(|s| s == name).ok_or_else(|| {
            Error::Metric(format!(
                "When sample is not null, VCF must contain supplied sample. Cannot find \
                 sample {name} in vcf."
            ))
        })?,
    };
    let minimum_gq = opts
        .minimum_gq
        .ok_or_else(|| walk::null_option("MINIMUM_GQ"))?;
    sites::read_sites(&mut reader, sample, minimum_gq, vcf_dictionary.as_ref())
}

/// A noodles record as the raw bytes of a BAM record, for the sort: the
/// fixed fields, the name, the CIGAR, the packed bases, the qualities and
/// the tags. The bin is left 0; nothing here reads it.
pub(crate) fn raw_of(record: &bam::Record) -> Result<RawRecord> {
    let invalid = |e: std::io::Error| Error::Record(e);
    let reference = |id: Option<std::io::Result<usize>>| -> Result<i32> {
        id.transpose()
            .map_err(invalid)
            .map(|id| id.map_or(-1, |id| id as i32))
    };
    let position = |pos: Option<std::io::Result<noodles::core::Position>>| -> Result<i32> {
        pos.transpose()
            .map_err(invalid)
            .map(|p| p.map_or(-1, |p| usize::from(p) as i32 - 1))
    };
    let name: &[u8] = record.name().map_or(b"*", |n| n.as_ref());
    let cigar = record.cigar();
    let cigar: &[u8] = cigar.as_ref();
    let sequence = record.sequence();
    let qualities = record.quality_scores();
    let data = record.data();
    let mut buf = Vec::with_capacity(
        32 + name.len() + 1 + cigar.len() + sequence.as_bytes().len() + sequence.len(),
    );
    buf.extend_from_slice(&reference(record.reference_sequence_id())?.to_le_bytes());
    buf.extend_from_slice(&position(record.alignment_start())?.to_le_bytes());
    buf.push(u8::try_from(name.len() + 1).unwrap_or(u8::MAX));
    buf.push(record.mapping_quality().map_or(255, u8::from));
    buf.extend_from_slice(&0u16.to_le_bytes());
    buf.extend_from_slice(
        &u16::try_from(cigar.len() / 4)
            .unwrap_or(u16::MAX)
            .to_le_bytes(),
    );
    buf.extend_from_slice(&u16::from(record.flags()).to_le_bytes());
    buf.extend_from_slice(&(sequence.len() as i32).to_le_bytes());
    buf.extend_from_slice(&reference(record.mate_reference_sequence_id())?.to_le_bytes());
    buf.extend_from_slice(&position(record.mate_alignment_start())?.to_le_bytes());
    buf.extend_from_slice(&record.template_length().to_le_bytes());
    buf.extend_from_slice(name);
    buf.push(0);
    buf.extend_from_slice(cigar);
    buf.extend_from_slice(sequence.as_bytes());
    let quality_bytes: &[u8] = qualities.as_ref();
    if quality_bytes.len() == sequence.len() {
        buf.extend_from_slice(quality_bytes);
    } else {
        buf.extend(std::iter::repeat_n(0xFF, sequence.len()));
    }
    buf.extend_from_slice(data.as_ref());
    RawRecord::from_bytes(buf).map_err(Error::Record)
}

/// The kept records of one read, sorted at the end, then walked.
struct Replicates {
    opts: Options,
    mode: Mode,
    /// `MINIMUM_MQ`, known to be given once the tool is built.
    minimum_mq: i32,
    sites: Vec<Site>,
    overlap: Overlap,
    libraries: Libraries,
    sorter: Sorter<'static, Keyed>,
    /// The raw record of the one kept record whose key failed, and the
    /// failure: htsjdk computes the key only when it compares two records.
    held: Option<(RawRecord, Error)>,
    kept: u64,
    /// The last record's place and name, for the order check of a tap.
    last: Option<(u32, i64, String)>,
    reference_names: Vec<String>,
}

impl Replicates {
    /// The place of a record in coordinate order: unplaced records last.
    fn order_check(&mut self, record: &bam::Record) -> Result<()> {
        let contig = match record
            .reference_sequence_id()
            .transpose()
            .map_err(Error::Record)?
        {
            Some(id) => u32::try_from(id).unwrap_or(u32::MAX - 1),
            None => u32::MAX,
        };
        let start = record
            .alignment_start()
            .transpose()
            .map_err(Error::Record)?
            .map_or(0, |p| usize::from(p) as i64);
        let name = record
            .name()
            .map_or_else(|| "*".to_owned(), |n| n.to_string());
        if let Some((last_contig, last_start, last_name)) = &self.last
            && (contig, start) < (*last_contig, *last_start)
        {
            let place = |contig: u32, start: i64| {
                let name = self
                    .reference_names
                    .get(contig as usize)
                    .map_or("*", String::as_str);
                format!("{name}:{start}")
            };
            return Err(Error::Metric(format!(
                "CollectIndependentReplicateMetrics reads a coordinate-sorted stream: record \
                 {name} at {} starts before record {last_name} at {}",
                place(contig, start),
                place(*last_contig, *last_start)
            )));
        }
        self.last = Some((contig, start, name));
        Ok(())
    }

    /// The overlap query, then the filters of `AggregateFilter` in order.
    fn kept(&self, record: &bam::Record) -> Result<bool> {
        let flags = u16::from(record.flags());
        if flags & UNMAPPED != 0 {
            return Ok(false);
        }
        let Some(contig) = record
            .reference_sequence_id()
            .transpose()
            .map_err(Error::Record)?
        else {
            return Ok(false);
        };
        let Some(start) = record
            .alignment_start()
            .transpose()
            .map_err(Error::Record)?
        else {
            return Ok(false);
        };
        let start = usize::from(start) as i64;
        let end = crate::blocks::alignment_end(record)?.unwrap_or(start - 1);
        let clamp = |v: i64| i32::try_from(v).unwrap_or(i32::MAX);
        if !self.overlap.keeps(contig, clamp(start), clamp(end)) {
            return Ok(false);
        }
        if flags & (SECONDARY | SUPPLEMENTARY) != 0 {
            return Ok(false);
        }
        let quality = record
            .mapping_quality()
            .map_or(255, |q| i32::from(u8::from(q)));
        if quality < self.minimum_mq {
            return Ok(false);
        }
        if self.opts.filter_unpaired && (flags & PAIRED == 0 || flags & MATE_UNMAPPED != 0) {
            return Ok(false);
        }
        Ok(true)
    }
}

impl Accumulator for Replicates {
    type Output = ToolOutput;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        if self.mode == Mode::Tap {
            self.order_check(record)?;
        }
        if !self.kept(record)? {
            return Ok(());
        }
        let raw = raw_of(record)?;
        self.kept += 1;
        match Keyed::new(raw.clone(), Order::Duplicate, &self.libraries) {
            Ok(keyed) => self.sorter.push(keyed)?,
            Err(error) => {
                self.held.get_or_insert((raw, error));
            }
        }
        if self.kept >= 2
            && let Some((_, error)) = self.held.take()
        {
            return Err(error);
        }
        Ok(())
    }

    fn finish(self) -> Result<ToolOutput> {
        let mut walk = Walk::new(self.sites, &self.opts);
        if let Some((record, _)) = self.held {
            // One record kept: one set of one, never compared.
            walk.set(&[&record])?;
        } else {
            let sorted = self.sorter.finish()?;
            walk_sets(sorted, &mut walk)?;
        }
        Ok(files(&walk.finish(), self.opts.matrix.as_deref()))
    }
}

/// `DuplicateSetIterator.next` over the sorted records, each set walked
/// until the walk stops.
fn walk_sets(mut sorted: Sorted<'static, Keyed>, walk: &mut Walk) -> Result<()> {
    let mut scoring = Scoring::default();
    let mut sets = DuplicateSets::new(std::iter::from_fn(|| {
        let keyed = match sorted.next_item() {
            Ok(Some(keyed)) => keyed,
            Ok(None) => return None,
            Err(error) => return Some(Err(error)),
        };
        Some(
            keyed
                .into_duplicate()
                .ok_or_else(|| {
                    Error::Metric("a duplicate sort without a key: an internal error".to_owned())
                })
                .and_then(|(record, key)| {
                    scoring.next(&key)?;
                    Ok(Member { record, key })
                }),
        )
    }));
    while let Some(set) = sets.next_set()? {
        let records: Vec<&RawRecord> = set.iter().map(|member| &member.record).collect();
        if walk.set(&records)? == Flow::Stop {
            break;
        }
    }
    Ok(())
}

fn build(inv: &Invocation, header: &sam::Header, mode: Mode) -> Result<Box<dyn Collector>> {
    let opts = Options::from_invocation(inv)?;
    if mode == Mode::Tap {
        let order = pass::sort_order(header);
        if order != "coordinate" {
            return Err(Error::Usage(format!(
                "CollectIndependentReplicateMetrics reads a coordinate-sorted stream: Picard \
                 queries it through an index, and this stream's header says the sort order \
                 is {order}"
            )));
        }
    }
    let sites = read_vcf(inv, &opts, header)?;
    let minimum_mq = opts
        .minimum_mq
        .ok_or_else(|| walk::null_option("MINIMUM_MQ"))?;
    if opts.records_in_ram <= 0 {
        return Err(Error::Metric("maxRecordsInRam must be > 0".to_owned()));
    }
    let temp = Arc::new(TempDir::new(
        opts.tmp_dir.as_deref(),
        "independent-replicate",
    ));
    let sorter = Sorter::in_dir(DirRef::Shared(temp), "replicates", opts.limits.records)
        .byte_limit(opts.limits.bytes)
        .compressed(SPILL_LEVEL, opts.limits.threads);
    let reference_names = header
        .reference_sequences()
        .keys()
        .map(|name| String::from_utf8_lossy(name).into_owned())
        .collect();
    let replicates = Replicates {
        overlap: Overlap::new(&sites),
        sites,
        libraries: Libraries::new(header),
        sorter,
        held: None,
        kept: 0,
        last: None,
        reference_names,
        mode,
        minimum_mq,
        opts,
    };
    Ok(pass::boxed(replicates, Ok))
}

/// The tool as a chain tap: no index, a coordinate-sorted stream.
pub fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn Collector>> {
    build(inv, header, Mode::Tap)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    check_input(inv)?;
    inv.read_whole(&inv.input, |header| build(inv, header, Mode::Alone))
}

/// The files of a report: `OUTPUT`, and `MATRIX_OUTPUT` when given.
pub fn files(report: &Report, matrix: Option<&Path>) -> ToolOutput {
    let mut output = ToolOutput::file(report.output());
    if let Some(path) = matrix {
        output
            .extra
            .push((path.to_path_buf(), report.matrix_output()));
    }
    output
}

#[cfg(test)]
mod tests;
