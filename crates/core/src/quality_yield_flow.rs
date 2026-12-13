//! `CollectQualityYieldMetricsFlow`, mirroring Picard 3.5.0
//! `CollectQualityYieldMetricsFlow.QualityYieldMetricsCollectorFlow`.
//! Picard marks the tool experimental; bammetrics holds it to Picard on
//! hand-built flow BAMs only (tier D, best effort).
//!
//! One row for the whole file, a `SinglePassSamProgram`. A record with no
//! bases is skipped, then a secondary or supplementary alignment unless its
//! option asks for it; every other record counts in `TOTAL_READS`. A
//! QC-failed record stops there. A PF record needs a flow platform read
//! group (`PL` `ULTIMA` or `LS454` with `FO`, `mc` the maximal class,
//! default 12) and a signed `tp` array; its flows ([`crate::flow`]) count in
//! `PF_FLOWS`, its flow qualities in `PF_Q20_FLOWS`, `PF_Q30_FLOWS` and the
//! yield (the sum over 20, integer division).
//!
//! `INCLUDE_BQ_HISTOGRAM=true` adds one `## HISTOGRAM` keyed by `KEY`:
//! `QUAL_COUNT` (flows by quality) and, per cycle of 4 flows, the mean,
//! median, 25th and 75th percentile (`SeriesStats`) of each read's mean
//! quality in that cycle. A reverse-strand read counts its cycles from the
//! last. The read's bases are used as stored, so only the cycle number
//! turns.
//!
//! The read group of each `@RG` line is decided once per run. Picard keeps
//! them in a static map, so in one JVM a later file reuses an earlier
//! file's flow order for the same read group ID; one bammetrics run reads
//! one header.

use std::collections::HashMap;

use noodles::{bam, sam};

use crate::bam_raw::HtsjdkTags;
use crate::error::{Error, Result};
use crate::flow::read::FlowRead;
use crate::flow::series_stats::SeriesStats;
use crate::flow::{FlowArgs, FlowGroup, group_info};
use crate::histogram::Histogram;
use crate::metric::{
    HistogramSection, HistogramSeries, MetricRow, MetricsOutput, ToolOutput, Value,
};
use crate::metrics_file::KeyClass;
use crate::pass::{self, Accumulator};
use crate::quality_yield::skipped;
use crate::registry::{Invocation, Opt, Tool};

/// The class name Picard writes after `## METRICS CLASS`.
pub const CLASS: &str = "picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow";

/// The columns in Picard 3.5.0 file order.
pub const COLUMNS: [&str; 9] = [
    "TOTAL_READS",
    "PF_READS",
    "MEAN_PF_READ_NUMBER_OF_FLOWS",
    "PF_FLOWS",
    "PF_Q20_FLOWS",
    "PCT_PF_Q20_FLOWS",
    "PF_Q30_FLOWS",
    "PCT_PF_Q30_FLOWS",
    "PF_Q20_EQUIVALENT_YIELD",
];

/// The histogram labels, in the order Picard adds the histograms.
pub const HISTOGRAM_KEY: &str = "KEY";
pub const SERIES: [&str; 5] = [
    "QUAL_COUNT",
    "MEAN_CYCLE_QUAL",
    "MEDIAN_CYCLE_QUAL",
    "Q25_CYCLE_QUAL",
    "Q75_CYCLE_QUAL",
];

/// `CYCLE_LENGTH`: flows per cycle of the histogram.
const CYCLE_LENGTH: usize = 4;

const RG: [u8; 2] = *b"RG";

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Options {
    pub include_secondary_alignments: bool,
    pub include_supplemental_alignments: bool,
    pub include_bq_histogram: bool,
    pub flow: FlowArgs,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Ok(Self {
            include_secondary_alignments: inv.flag("INCLUDE_SECONDARY_ALIGNMENTS", false)?,
            include_supplemental_alignments: inv.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false)?,
            include_bq_histogram: inv.flag("INCLUDE_BQ_HISTOGRAM", false)?,
            flow: FlowArgs {
                ignore_t0_tag: inv.flag("FLOW_IGNORE_T0_TAG", false)?,
                filling_value: inv.parse("FLOW_FILL_EMPTY_BINS_VALUE", 0.0)?,
            },
        })
    }
}

/// The `QualityYieldMetricsFlow` row before `finish`: the yield is still
/// the sum of the qualities.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Row {
    pub total_reads: i64,
    pub pf_reads: i64,
    pub pf_flows: i64,
    pub pf_q20_flows: i64,
    pub pf_q30_flows: i64,
    pub quality_sum: i64,
}

impl MetricRow for Row {
    const CLASS: &'static str = CLASS;
    const COLUMNS: &'static [&'static str] = &COLUMNS;

    fn values(&self) -> Vec<Value> {
        let mean = if self.pf_reads == 0 {
            0
        } else {
            (self.pf_flows / self.pf_reads) as i32
        };
        let pct = |count: i64| {
            if self.pf_flows == 0 {
                0.0
            } else {
                count as f64 / self.pf_flows as f64
            }
        };
        vec![
            self.total_reads.into(),
            self.pf_reads.into(),
            i64::from(mean).into(),
            self.pf_flows.into(),
            self.pf_q20_flows.into(),
            pct(self.pf_q20_flows).into(),
            self.pf_q30_flows.into(),
            pct(self.pf_q30_flows).into(),
            (self.quality_sum / 20).into(),
        ]
    }
}

/// The quality histogram and one `SeriesStats` per cycle.
#[derive(Debug, Default)]
pub struct Cycles {
    pub qualities: Histogram,
    pub stats: Vec<SeriesStats>,
}

/// What the pass returns: the row and, with the option, the histograms.
#[derive(Debug, Default)]
pub struct Report {
    pub row: Row,
    pub cycles: Option<Cycles>,
}

impl Report {
    /// The `## HISTOGRAM` section, `None` without the option.
    pub fn histogram(&self) -> Option<HistogramSection> {
        let cycles = self.cycles.as_ref()?;
        let mut series = vec![cycles.qualities.clone()];
        let stats: [fn(&SeriesStats) -> f64; 4] = [
            SeriesStats::mean,
            SeriesStats::median,
            |s| s.percentile(25.0),
            |s| s.percentile(75.0),
        ];
        for stat in stats {
            let mut histogram = Histogram::new();
            for (index, s) in cycles.stats.iter().enumerate() {
                histogram.increment_by(index as i64, stat(s));
            }
            series.push(histogram);
        }
        Some(HistogramSection {
            key_label: HISTOGRAM_KEY,
            key_class: KeyClass::Integer,
            series: SERIES
                .iter()
                .zip(series)
                .map(|(label, histogram)| HistogramSeries {
                    label: (*label).to_owned(),
                    histogram,
                })
                .collect(),
        })
    }

    pub fn into_output(self) -> MetricsOutput {
        let histogram = self.histogram();
        MetricsOutput::from_rows(&[self.row], histogram)
    }
}

/// The `FlowReadGroupInfo` of each `@RG` line, or the failure Picard ends
/// with at the first PF read of that group.
type Groups = HashMap<Vec<u8>, std::result::Result<FlowGroup, String>>;

/// `CollectQualityYieldMetricsFlow` as a pass [`Accumulator`].
pub struct QualityYieldFlow {
    opts: Options,
    groups: Groups,
    report: Report,
    tags: HtsjdkTags,
}

impl QualityYieldFlow {
    pub fn new(opts: &Options, header: &sam::Header) -> Self {
        let groups = header
            .read_groups()
            .keys()
            .filter_map(|id| {
                let info = group_info(header, id)?.map_err(|e| match e {
                    Error::Metric(text) => text,
                    other => other.to_string(),
                });
                Some((id.to_vec(), info))
            })
            .collect();
        Self {
            opts: opts.clone(),
            groups,
            report: Report {
                cycles: opts.include_bq_histogram.then(Cycles::default),
                ..Report::default()
            },
            tags: HtsjdkTags::default(),
        }
    }

    /// `FlowBasedKeyCodec.getReadGroupInfo`: the record's `RG` against the
    /// header.
    fn group(&self, record: &bam::Record) -> Result<&FlowGroup> {
        let npe = || {
            Error::Metric(
                "java.lang.NullPointerException: Cannot invoke \
                 \"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" because the return \
                 value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null"
                    .to_owned(),
            )
        };
        let id: Vec<u8> = match self.tags.position(RG) {
            None => return Err(npe()),
            Some(index) => match record.data().iter().nth(index) {
                None => return Err(npe()),
                Some(field) => match field?.1 {
                    noodles::sam::alignment::record::data::field::Value::String(text) => {
                        <_ as AsRef<[u8]>>::as_ref(&text).to_vec()
                    }
                    _ => {
                        return Err(Error::Metric(
                            "java.lang.ClassCastException: the RG tag is not a String".to_owned(),
                        ));
                    }
                },
            },
        };
        match self.groups.get(&id) {
            None => Err(npe()),
            Some(Ok(group)) => Ok(group),
            Some(Err(text)) => Err(Error::Metric(text.clone())),
        }
    }
}

/// `(int) Math.ceil((float) length / CYCLE_LENGTH)`: Picard's cycle count
/// in `float`, which rounds a length above 2^24 down, so the last cycles of
/// such a read have no slot.
pub(crate) fn cycle_count(flows: usize) -> usize {
    ((flows as f32) / CYCLE_LENGTH as f32).ceil() as usize
}

/// The cycle of `flow` in arrays of `cycle_count` slots, or the
/// `ArrayIndexOutOfBoundsException` Picard throws where the `float` count
/// fell short.
pub(crate) fn cycle_index(flow: usize, cycle_count: usize) -> Result<usize> {
    let cycle = flow / CYCLE_LENGTH;
    if cycle < cycle_count {
        Ok(cycle)
    } else {
        Err(Error::Metric(format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {cycle} out of bounds for length \
             {cycle_count}"
        )))
    }
}

impl Accumulator for QualityYieldFlow {
    type Output = Report;

    fn accept(&mut self, record: &bam::Record) -> Result<()> {
        if record.sequence().is_empty() {
            return Ok(());
        }
        let flags = record.flags();
        if skipped(
            flags,
            self.opts.include_secondary_alignments,
            self.opts.include_supplemental_alignments,
        ) {
            return Ok(());
        }
        self.report.row.total_reads += 1;
        if flags.is_qc_fail() {
            return Ok(());
        }
        self.tags.try_load(
            record
                .data()
                .iter()
                .map(|field| field.map(|(tag, _)| *tag.as_ref())),
        )?;
        let group = self.group(record)?;
        let read = FlowRead::new(record, &self.tags, group, &self.opts.flow)?;
        let qualities = read.flow_qualities();
        let row = &mut self.report.row;
        row.pf_reads += 1;
        row.pf_flows += read.key().len() as i64;
        let cycle_count = cycle_count(qualities.len());
        let mut cycle_counts = vec![
            0i32;
            if self.report.cycles.is_some() {
                cycle_count
            } else {
                0
            }
        ];
        let mut cycle_sums = cycle_counts.clone();
        for (flow, &q) in qualities.iter().enumerate() {
            row.quality_sum += i64::from(q);
            if q >= 30 {
                row.pf_q20_flows += 1;
                row.pf_q30_flows += 1;
            } else if q >= 20 {
                row.pf_q20_flows += 1;
            }
            if let Some(cycles) = self.report.cycles.as_mut() {
                cycles.qualities.increment(i64::from(q));
                let cycle = cycle_index(flow, cycle_count)?;
                cycle_counts[cycle] += 1;
                cycle_sums[cycle] += q;
            }
        }
        if let Some(cycles) = self.report.cycles.as_mut() {
            while cycles.stats.len() < cycle_count {
                cycles.stats.push(SeriesStats::default());
            }
            let reverse = flags.is_reverse_complemented();
            for cycle in 0..cycle_count {
                let id = if reverse {
                    cycle_count - 1 - cycle
                } else {
                    cycle
                };
                cycles.stats[id].add(f64::from(cycle_sums[cycle]) / f64::from(cycle_counts[cycle]));
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<Report> {
        Ok(self.report)
    }
}

pub const TOOL: Tool = Tool {
    name: "CollectQualityYieldMetricsFlow",
    summary: "one row of read and flow totals of a flow-based (Ultima, LS454) BAM: PF flows, \
              flows at flow quality 20 and 30, and the yield; INCLUDE_BQ_HISTOGRAM adds the \
              flow quality histogram and the per-cycle quality statistics. Best effort (tier D).",
    options: &[
        Opt::bool(
            &["INCLUDE_BQ_HISTOGRAM"],
            "Add the flow quality histogram and the mean, median, 25th and 75th percentile \
             quality of each cycle of 4 flows (default false).",
        ),
        Opt::bool(
            &["INCLUDE_SECONDARY_ALIGNMENTS"],
            "Count secondary alignments (default false).",
        ),
        Opt::bool(
            &["INCLUDE_SUPPLEMENTAL_ALIGNMENTS"],
            "Count supplementary alignments (default false).",
        ),
        // The legacy key is Picard's field name; Picard 3's own syntax takes the
        // kebab full name, `--flow-ignore-t0-tag`, which a dash-led word looks up
        // as written.
        Opt::bool(
            &["FLOW_IGNORE_T0_TAG", "IGNORET0TAG", "flow-ignore-t0-tag"],
            "Ignore the t0 tag when the flow matrix is built (default false).",
        ),
        Opt::float(
            &[
                "FLOW_FILL_EMPTY_BINS_VALUE",
                "FILLINGVALUE",
                "flow-fill-empty-bins-value",
            ],
            "The error probability of an empty matrix cell; 0 takes it from the read's \
             highest base quality (default 0).",
        ),
        crate::registry::STOP_AFTER_OPTION,
    ],
    run: run_tool,
    collector: Some(collector),
    status: None,
};

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    inv.run_collector(collector)
}

fn collector(inv: &Invocation, header: &sam::Header) -> Result<Box<dyn pass::Collector>> {
    let opts = Options::from_invocation(inv)?;
    Ok(pass::boxed(
        QualityYieldFlow::new(&opts, header),
        |report| Ok(report.into_output().into()),
    ))
}
