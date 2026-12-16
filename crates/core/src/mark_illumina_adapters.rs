//! `MarkIlluminaAdapters`, mirroring Picard 3.5.0
//! (`picard.illumina.MarkIlluminaAdapters`): each read gets `XT:i`, the
//! 1-based position of the first adapter base in sequencing order, through
//! [`AdapterMarker`] ([`crate::adapter_clip`]). Any `XT` the input holds is
//! removed first.
//!
//! A single-end record is matched alone, in any order. A paired record
//! needs a header `SO:queryname` (checked at the first paired record, as
//! Picard checks it) and its mate as the next record; the pair is matched
//! read 1 against the 3' adapter, read 2 against the 5' adapter in read
//! order. No record is filtered.
//!
//! `METRICS` gets the histogram `clipped_bases` (read length less `XT`
//! plus one) by `read_count`, one count per record with an `XT`, mates
//! counted apart; no metrics class, and no `## HISTOGRAM` line when no read
//! has an `XT`. `OUTPUT` is optional: every record, in input order, under
//! the input header with `@HD VN:1.6` (htsjdk's writer), no `@PG` line; a
//! BAM, SAM text for a `.sam` name, a CRAM for a `.cram` name.
//!
//! At the threshold call of the marker (`PRUNE_ADAPTER_LIST_AFTER_THIS_
//! MANY_ADAPTERS_SEEN`), a record or pair whose adapter pair is dropped
//! loses `XT` and has every other tag set again, as Picard's
//! `fixAlreadySeenReads` does: a `B:C`, `B:S` or `B:I` array becomes `B:c`,
//! `B:s` or `B:i` over the same bytes. Picard also strips the records of
//! that pair it still holds; a SAM or BAM writer has written those, so
//! only the record or pair of the threshold call changes. A CRAM writer
//! of htsjdk still holds the records of its open container and Picard
//! strips them too; bammetrics strips only the threshold record or pair
//! there as well.
//!
//! In a chain the step marks the stream at its position ([`stage`], stream
//! `adapters`); `--metrics` is required there.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use noodles::sam;

use crate::adapter_clip::{
    self, AdapterMarker, AdapterPair, IlluminaAdapterPair, MarkerOptions, read_order_bases,
};
use crate::bam_raw::{RawRecord, TagValue};
use crate::cram::Kind;
use crate::error::{Error, Result};
use crate::header_merge::SortOrder;
use crate::metric::{HistogramSection, HistogramSeries, MetricsOutput, ToolOutput};
use crate::metrics_file::KeyClass;
use crate::pass;
use crate::record_edit::{self, Mode, Out, Restore};
use crate::registry::{Invocation, Opt, Tool};
use crate::spill::TempDir;
use crate::stage::{Counters, Frame, Products, Stage, Transform};

pub const TOOL: Tool = Tool {
    name: "MarkIlluminaAdapters",
    summary: "the clipped_bases histogram (read length less XT plus one, by read_count) of the \
              reads given an XT tag; OUTPUT, when given, gets every record with XT:i set to the \
              1-based position of the first adapter base, as Picard's MarkIlluminaAdapters \
              does.",
    options: &[
        Opt::path(
            &["OUTPUT", "O"],
            "The BAM to write, SAM text for a name ending in .sam, or a CRAM (with \
             REFERENCE_SEQUENCE) for one ending in .cram: every record with its XT tag. \
             Without it only METRICS is written.",
        )
        .written(),
        Opt::output(&["METRICS", "M"])
            .with_help("The histogram of clipped bases per read.")
            .required(),
        Opt::int(
            &["MIN_MATCH_BASES_SE"],
            "Adapter bases a single read must match (default 12).",
        ),
        Opt::int(
            &["MIN_MATCH_BASES_PE"],
            "Adapter bases each read of a pair must match (default 6).",
        ),
        Opt::float(
            &["MAX_ERROR_RATE_SE"],
            "Mismatches allowed per adapter base compared, single reads (default 0.1).",
        ),
        Opt::float(
            &["MAX_ERROR_RATE_PE"],
            "Mismatches allowed per adapter base compared, pairs (default 0.1).",
        ),
        Opt::ignored_bool(
            &["PAIRED_RUN", "PE"],
            "deprecated in Picard, which reads and ignores it",
        ),
        Opt::text(
            &["ADAPTERS"],
            "An IlluminaAdapterPair to match (PAIRED_END, INDEXED, SINGLE_END, NEXTERA_V1, \
             NEXTERA_V2, DUAL_INDEXED, FLUIDIGM, TRUSEQ_SMALLRNA, ALTERNATIVE_SINGLE_END); each \
             adds to the default INDEXED, DUAL_INDEXED, PAIRED_END, null clears.",
        )
        .repeated(),
        Opt::text(
            &["FIVE_PRIME_ADAPTER"],
            "The 5' adapter of a custom pair, matched after ADAPTERS; needs THREE_PRIME_ADAPTER.",
        ),
        Opt::text(
            &["THREE_PRIME_ADAPTER"],
            "The 3' adapter of a custom pair; needs FIVE_PRIME_ADAPTER.",
        ),
        Opt::int(
            &["ADAPTER_TRUNCATION_LENGTH"],
            "Adapter bases kept for matching, trailing Ns dropped (default 30).",
        ),
        Opt::int(
            &["PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN", "APT"],
            "After this many reads with an adapter, keep only the most frequent adapter pairs; \
             below 1 never (default 100).",
        ),
        Opt::int(
            &["NUM_ADAPTERS_TO_KEEP"],
            "Adapter pairs kept after the prune, at least 1 (default 1).",
        ),
        record_edit::COMPRESSION_OPTION,
        record_edit::INDEX_OPTION,
        record_edit::MD5_OPTION,
        record_edit::RECORDS_IN_RAM_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        crate::registry::REFERENCE_OPTION,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// `XT`, the tag Picard writes.
const XT: [u8; 2] = *b"XT";
/// The default `ADAPTERS`.
const DEFAULT_ADAPTERS: [IlluminaAdapterPair; 3] = [
    IlluminaAdapterPair::Indexed,
    IlluminaAdapterPair::DualIndexed,
    IlluminaAdapterPair::PairedEnd,
];

/// The options of a run.
#[derive(Clone, Debug)]
pub struct Options {
    pub input: PathBuf,
    pub output: Option<PathBuf>,
    pub metrics: PathBuf,
    /// `ADAPTERS`, then the custom pair.
    pub adapters: Vec<AdapterPair>,
    pub marker: MarkerOptions,
}

impl Options {
    /// The options of `inv`, checked as Picard checks them before reading,
    /// and `NUM_ADAPTERS_TO_KEEP` above 0.
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let metrics = inv
            .output
            .clone()
            .ok_or_else(|| Error::Usage("METRICS is required".to_owned()))?;
        let (adapters, marker) = marking_options(inv)?;
        Ok(Self {
            input: inv.input.clone(),
            output: inv.get("OUTPUT").map(PathBuf::from),
            metrics,
            adapters,
            marker,
        })
    }
}

/// The adapter list and the marker settings of `inv`; the marker is built
/// once, so a setting it refuses fails here.
fn marking_options(inv: &Invocation) -> Result<(Vec<AdapterPair>, MarkerOptions)> {
    let five = text_or_null(inv, "FIVE_PRIME_ADAPTER");
    let three = text_or_null(inv, "THREE_PRIME_ADAPTER");
    if five.is_some() != three.is_some() {
        return Err(Error::Usage(
            "THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set."
                .to_owned(),
        ));
    }
    let mut adapters: Vec<AdapterPair> = inv
        .list("ADAPTERS", DEFAULT_ADAPTERS.to_vec(), |text| {
            IlluminaAdapterPair::parse(text).ok_or_else(|| {
                Error::Usage(format!(
                    "ERROR: '{text}' is not a valid value for IlluminaAdapterPair."
                ))
            })
        })?
        .into_iter()
        .map(IlluminaAdapterPair::pair)
        .collect();
    if let (Some(five), Some(three)) = (five, three) {
        adapters.push(AdapterPair::custom(five.as_bytes(), three.as_bytes()));
    }
    let marker = MarkerOptions {
        adapter_length: int(
            inv,
            "ADAPTER_TRUNCATION_LENGTH",
            adapter_clip::DEFAULT_ADAPTER_LENGTH,
        )?,
        min_match_se: int(inv, "MIN_MATCH_BASES_SE", adapter_clip::MIN_MATCH_BASES)?,
        min_match_pe: int(inv, "MIN_MATCH_BASES_PE", adapter_clip::MIN_MATCH_PE_BASES)?,
        max_error_se: double(inv, "MAX_ERROR_RATE_SE", adapter_clip::MAX_ERROR_RATE)?,
        max_error_pe: double(inv, "MAX_ERROR_RATE_PE", adapter_clip::MAX_PE_ERROR_RATE)?,
        prune_after: int(
            inv,
            "PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN",
            adapter_clip::DEFAULT_PRUNE_AFTER,
        )?,
        keep: int(
            inv,
            "NUM_ADAPTERS_TO_KEEP",
            adapter_clip::DEFAULT_NUM_ADAPTERS_TO_KEEP,
        )?,
    };
    AdapterMarker::new(&adapters, &marker)?;
    Ok((adapters, marker))
}

/// A Picard `String` option: `null` is none.
fn text_or_null<'a>(inv: &'a Invocation, name: &str) -> Option<&'a str> {
    inv.get(name).filter(|text| *text != "null")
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

/// A Picard `double` option.
fn double(inv: &Invocation, name: &str, default: f64) -> Result<f64> {
    match inv.get(name) {
        None => Ok(default),
        Some(text) => {
            crate::java::parse_double(text).map_err(|e| Error::Usage(format!("{name}={text}: {e}")))
        }
    }
}

const PAIRED: u16 = 0x1;
const FIRST: u16 = 0x40;
const SECOND: u16 = 0x80;

/// The record loop of `doWork`: XT removed, pairs matched as they come
/// adjacent, XT set, the histogram counted.
#[derive(Debug)]
pub struct Marking {
    marker: AdapterMarker,
    /// A paired record waiting for its mate.
    held: Option<RawRecord>,
    histogram: BTreeMap<i64, f64>,
    queryname: bool,
}

impl Marking {
    /// The marking of records under `header`.
    pub fn new(opts: &Options, header: &sam::Header) -> Result<Self> {
        Self::with(&opts.adapters, &opts.marker, header)
    }

    fn with(
        adapters: &[AdapterPair],
        marker: &MarkerOptions,
        header: &sam::Header,
    ) -> Result<Self> {
        Ok(Self {
            marker: AdapterMarker::new(adapters, marker)?,
            held: None,
            histogram: BTreeMap::new(),
            queryname: SortOrder::of(header) == SortOrder::Queryname,
        })
    }

    /// Take `rec`; the records it completes go to `out` in input order.
    pub fn push(&mut self, rec: RawRecord, out: &mut Vec<RawRecord>) -> Result<()> {
        if let Some(first) = self.held.take() {
            return self.pair(first, rec, out);
        }
        if rec.flags() & PAIRED == 0 {
            let mut tags = rec.tags().map_err(Error::Record)?;
            tags.remove(XT);
            let mut rec = rec;
            let xt = self.marker.mark_single(&read_order_bases(&rec));
            self.finish_record(&mut rec, tags, xt)?;
            out.push(rec);
            return Ok(());
        }
        if !self.queryname {
            return Err(Error::Metric(
                "Input file must be sorted by queryname".to_owned(),
            ));
        }
        self.held = Some(rec);
        Ok(())
    }

    /// After the last record: a paired record still waiting fails.
    pub fn finish(&mut self, _out: &mut Vec<RawRecord>) -> Result<()> {
        match self.held.take() {
            Some(rec) => Err(Error::Metric(format!(
                "Missing mate pair for paired read: {}",
                String::from_utf8_lossy(rec.name())
            ))),
            None => Ok(()),
        }
    }

    /// The histogram: clipped bases by read count.
    pub fn histogram(&self) -> &BTreeMap<i64, f64> {
        &self.histogram
    }

    /// `rec` (paired, held) and `rec2`, the next record.
    fn pair(&mut self, rec: RawRecord, rec2: RawRecord, out: &mut Vec<RawRecord>) -> Result<()> {
        let name = |r: &RawRecord| String::from_utf8_lossy(r.name()).into_owned();
        if rec.name() != rec2.name() {
            return Err(Error::Metric(format!(
                "Adjacent reads expected to be mate-pairs have different names: {}, {}",
                name(&rec),
                name(&rec2)
            )));
        }
        let (flags, flags2) = (rec.flags(), rec2.flags());
        // `getSecondOfPairFlag` and `getFirstOfPairFlag` of an unpaired
        // record throw in htsjdk.
        let paired2 = |rec2: &RawRecord| {
            if rec2.flags() & PAIRED == 0 {
                Err(Error::Metric(format!(
                    "Inappropriate call if not paired read: {}",
                    name(rec2)
                )))
            } else {
                Ok(())
            }
        };
        let rec_first = if flags & FIRST != 0 {
            paired2(&rec2)?;
            flags2 & SECOND != 0
        } else {
            false
        };
        let rec_second = !rec_first && flags & SECOND != 0 && {
            paired2(&rec2)?;
            flags2 & FIRST != 0
        };
        if !rec_first && !rec_second {
            return Err(Error::Metric(format!(
                "Two reads with same name but not correctly marked as 1st/2nd of pair: {}",
                name(&rec)
            )));
        }
        let (mut rec, mut rec2) = (rec, rec2);
        let mut tags = rec.tags().map_err(Error::Record)?;
        let mut tags2 = rec2.tags().map_err(Error::Record)?;
        tags.remove(XT);
        tags2.remove(XT);
        let (bases, bases2) = (read_order_bases(&rec), read_order_bases(&rec2));
        let (xt, xt2) = if rec_first {
            self.marker.mark_pair(&bases, &bases2)
        } else {
            let (first, second) = self.marker.mark_pair(&bases2, &bases);
            (second, first)
        };
        self.finish_record(&mut rec, tags, xt)?;
        self.finish_record(&mut rec2, tags2, xt2)?;
        out.push(rec);
        out.push(rec2);
        Ok(())
    }

    /// Set `XT` to `xt` on `rec` with the rest of `tags`, and count it.
    fn finish_record(
        &mut self,
        rec: &mut RawRecord,
        mut tags: crate::bam_raw::Tags,
        xt: Option<i32>,
    ) -> Result<()> {
        if self.marker.dropped() {
            tags = signed_arrays(&tags);
        }
        if let Some(value) = xt {
            tags.set(XT, TagValue::Int(i64::from(value)));
            let key = rec.sequence_length() as i64 - i64::from(value) + 1;
            *self.histogram.entry(key).or_insert(0.0) += 1.0;
        }
        rec.set_tags(&tags).map_err(Error::Record)
    }
}

/// The tags as `setAttribute` leaves them when each is set again: an
/// unsigned array is held as a signed one.
fn signed_arrays(tags: &crate::bam_raw::Tags) -> crate::bam_raw::Tags {
    crate::bam_raw::Tags::from_unsorted(
        tags.iter()
            .map(|(name, value)| {
                let value = match value {
                    TagValue::Array(subtype @ (b'C' | b'S' | b'I'), count, bytes) => {
                        TagValue::Array(subtype.to_ascii_lowercase(), *count, bytes.clone())
                    }
                    other => other.clone(),
                };
                (*name, value)
            })
            .collect(),
    )
}

/// The `METRICS` file: the histogram alone, key class `Integer`; with no
/// bin, no `## HISTOGRAM` section.
pub fn metrics_output(histogram: &BTreeMap<i64, f64>) -> MetricsOutput {
    let mut bins = crate::histogram::Histogram::new();
    for (&key, &count) in histogram {
        bins.increment_by(key, count);
    }
    MetricsOutput::histogram_only(HistogramSection {
        key_label: "clipped_bases",
        key_class: KeyClass::Integer,
        series: vec![HistogramSeries {
            label: "read_count".to_owned(),
            histogram: bins,
        }],
    })
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let writer = match &opts.output {
        Some(output) => {
            let writer = record_edit::Options::with_output(inv, output.clone())?;
            record_edit::check_output(&writer)?;
            Some(writer)
        }
        None => None,
    };
    refuse_metrics_path(writer.as_ref(), &opts.metrics, &inv.inputs)?;
    let histogram = run(&opts, writer.as_ref(), inv)?;
    Ok(metrics_output(&histogram).into())
}

/// Refuse a `METRICS` that is an input or a file `OUTPUT` writes, or one in
/// a directory no file can be made in, before anything is read.
fn refuse_metrics_path(
    writer: Option<&record_edit::Options>,
    path: &Path,
    inputs: &[PathBuf],
) -> Result<()> {
    if let Some(other) = writer
        .map(record_edit::Options::written)
        .unwrap_or_default()
        .iter()
        .find(|w| crate::mark_duplicates::same_file(w, path))
    {
        return Err(Error::Usage(format!(
            "METRICS={}: OUTPUT writes {} there; one file cannot hold both",
            path.display(),
            other.display()
        )));
    }
    crate::registry::check_writable([path], inputs)?;
    crate::cleanup::AtomicFile::probe(path).map_err(|source| Error::Output {
        path: path.to_path_buf(),
        source,
    })
}

/// The tool on its own: read `opts.input` once, mark every record, write
/// them to `writer` when given. Returns the histogram.
fn run(
    opts: &Options,
    writer: Option<&record_edit::Options>,
    inv: &Invocation,
) -> Result<BTreeMap<i64, f64>> {
    pass::with_record_stream_kind(
        &opts.input,
        inv.reference(),
        inv.threads,
        inv.stringency()?,
        |header, reader, kind| {
            let cram = kind == Kind::Cram;
            let mut marking = Marking::new(opts, header)?;
            let mut out = match writer {
                Some(w) => {
                    record_edit::check_sort_order(header, w.stringency, &opts.input)?;
                    let out_header = record_edit::with_version(header.clone(), true);
                    let restore =
                        Restore::new(cram, Mode::Rewrite, w.reference.as_deref(), header)?;
                    Some((Out::create(w, &out_header)?, out_header, restore))
                }
                None => None,
            };
            let references = header.reference_sequences().len();
            let mut done = Vec::new();
            let mut emit = |done: &mut Vec<RawRecord>| -> Result<()> {
                if let Some((file, _, restore)) = out.as_mut() {
                    for mut record in done.drain(..) {
                        record_edit::check_reference_ids(&record, references)?;
                        restore.apply(&mut record)?;
                        file.write(&mut record, Mode::Rewrite)?;
                    }
                }
                done.clear();
                Ok(())
            };
            let mut record = RawRecord::default();
            while record
                .read_from(reader)
                .map_err(|e| pass::read_error(&opts.input, cram, e))?
            {
                marking.push(std::mem::take(&mut record), &mut done)?;
                emit(&mut done)?;
            }
            marking.finish(&mut done)?;
            emit(&mut done)?;
            drop(emit);
            if let (Some((file, out_header, _)), Some(w)) = (out, writer) {
                file.finish(&out_header, w)?;
            }
            Ok(marking.histogram)
        },
    )
}

/// A usage error for the options a chain step cannot take: the file
/// options of the BAM belong to `write`, `--metrics` is required, and the
/// marking options are checked as the tool checks them.
pub fn check_stage(inv: &Invocation) -> Result<()> {
    record_edit::check_stage(inv)?;
    if inv.output.is_none() {
        return Err(Error::Usage(
            "the mark-illumina-adapters step needs --metrics FILE (Picard: METRICS), the \
             histogram of clipped bases"
                .to_owned(),
        ));
    }
    marking_options(inv).map(|_| ())
}

/// `MarkIlluminaAdapters` as a step of a chain: a [`Transform`] that marks
/// the records of the stream at its position. `METRICS` gets the histogram.
pub fn stage<'t>(inv: &Invocation, frame: &Frame, _temp: &'t TempDir) -> Result<Stage<'t>> {
    check_stage(inv)?;
    let (adapters, marker) = marking_options(inv)?;
    Ok(Stage::Transform(Box::new(Adapters {
        marking: Marking::with(&adapters, &marker, &frame.header)?,
        restore: Restore::new(frame.cram, Mode::Chain, inv.reference(), &frame.header)?,
        references: frame.header.reference_sequences().len(),
        counters: Counters::default(),
        done: Vec::new(),
    })))
}

/// The transform of [`stage`].
struct Adapters {
    marking: Marking,
    restore: Restore,
    references: usize,
    counters: Counters,
    done: Vec<RawRecord>,
}

impl Adapters {
    fn emit(&mut self, batch: &mut Vec<RawRecord>) -> Result<()> {
        for mut record in self.done.drain(..) {
            record_edit::check_reference_ids(&record, self.references)?;
            self.restore.apply(&mut record)?;
            record.set_codec_bin();
            self.counters.records_out += 1;
            batch.push(record);
        }
        Ok(())
    }
}

impl Transform for Adapters {
    fn header(&self, up: &sam::Header) -> Result<sam::Header> {
        Ok(record_edit::with_version(up.clone(), true))
    }

    fn apply(&mut self, batch: &mut Vec<RawRecord>) -> Result<()> {
        for record in std::mem::take(batch) {
            self.counters.records_in += 1;
            self.marking.push(record, &mut self.done)?;
        }
        self.emit(batch)
    }

    fn finish(&mut self, out: &mut Vec<RawRecord>) -> Result<()> {
        self.marking.finish(&mut self.done)?;
        self.emit(out)
    }

    fn counters(&self) -> Counters {
        self.counters
    }

    fn products(&mut self) -> Result<Products> {
        Ok(Products {
            output: metrics_output(self.marking.histogram()).into(),
            ..Products::default()
        })
    }
}

#[cfg(test)]
mod tests;
