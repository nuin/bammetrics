//! `CollectSamErrorMetrics` of Picard 3.5.0 (waves W32 and W33): the locus
//! walk, the three calculators and the aggregations they feed.
//!
//! `processData` and `createSamLocusAndReferenceIterator` (Picard lines 377
//! to 476) run in this order, which [`run`] keeps: the reference's
//! dictionary is read (`ReferenceSequenceFileWalker`, no error yet when the
//! FASTA has no `.dict`), the VCF is opened with its index required
//! ([`walk::VcfSkip::open`]), the header must say exactly `SO:coordinate`
//! (`Input BAM must be sorted by coordinate`), the reference dictionary
//! must equal the BAM's (`assertSameDictionary`; with no `.dict` Picard
//! fails there with a `NullPointerException`), then each `INTERVALS` list
//! is read, its dictionary checked against the reference's, and the lists
//! intersected (`getIntervals`, lines 754 to 776). The locus engine runs
//! with [`Setup::SamError`] and no accumulation cap; [`walk::ErrorSink`]
//! does the rest.
//!
//! `assertSameDictionary` compares names, lengths and alternate names here;
//! htsjdk compares `M5` checksums in place of names when both records have
//! one.

pub mod calculators;
pub mod directive;
pub mod options;
pub mod stratify;
pub mod walk;

use std::path::{Path, PathBuf};

use noodles::sam;
use noodles::sam::header::record::value::map::header::tag::SORT_ORDER;
use noodles::sam::header::record::value::map::reference_sequence::tag::{
    ALTERNATIVE_NAMES, ASSEMBLY_ID,
};

use crate::error::{Error, Result};
use crate::interval_ops::{IntervalList, intersection};
use crate::intervals::{Interval, uniqued};
use crate::locus::{Classic, Engine, Finished, Settings as LocusSettings, Setup};
use crate::metric::{MetricRow, MetricsOutput, ToolOutput, Value};
use crate::pass::{self, Limits};
use crate::reference::Reference;
use crate::registry::{Invocation, Opt, Tool, check_writable};
use crate::sort_vcf::{DictRecord, assert_same_dictionary};
use crate::variant_calling_metrics::output_path;

use self::calculators::{ErrorType, Metric};
use self::options::Options;
use self::stratify::{Context, Stratified};
use self::walk::{Aggregate, ErrorSink, VcfSkip, WalkSettings};

/// `CollectSamErrorMetrics`, registry tool 115: every file is an extra of
/// the [`ToolOutput`], so Python gets one row per file (file and rows).
pub const TOOL: Tool = Tool {
    name: "CollectSamErrorMetrics",
    summary: "error rates of the bases of a coordinate-sorted BAM against the reference, one \
              file per ERROR_METRICS directive at OUTPUT.<error>_by_<stratifiers> plus \
              FILE_EXTENSION (the 26 defaults without ERROR_METRICS); Python returns one row \
              per file, its path and its rows.",
    options: &[
        Opt::output(&["OUTPUT", "O"])
            .with_help("The prefix of every file: OUTPUT.<suffix>.")
            .required(),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "Reference FASTA with its .fai and .dict.",
        )
        .required(),
        Opt::text(
            &["ERROR_METRICS"],
            "ERROR, OVERLAPPING_ERROR or INDEL_ERROR, then :STRATIFIER terms; each adds to the 26 \
             defaults, null clears.",
        )
        .repeated(),
        Opt::text(
            &["ERROR_VALUE"],
            "Picard's list of error types; any value fails.",
        ),
        Opt::text(
            &["STRATIFIER_VALUE"],
            "Picard's list of stratifiers; any value fails.",
        ),
        Opt::path(
            &["VCF", "V"],
            "Known variants, indexed: a locus a variant covers is skipped.",
        ),
        Opt::path(
            &["INTERVALS", "L"],
            "An interval list; several are intersected.",
        )
        .repeated(),
        Opt::int(
            &["MIN_MAPPING_Q", "MQ"],
            "Minimum mapping quality of a read (default 20).",
        ),
        Opt::int(
            &["MIN_BASE_Q", "BQ"],
            "Minimum base quality of a base (default 20).",
        ),
        Opt::int(
            &["PRIOR_Q", "PE"],
            "The prior error as a Phred score, 0 to 100 (default 30).",
        ),
        Opt::int(
            &["MAX_LOCI", "MAX"],
            "Stop after this many loci; 0 for no limit (default 0).",
        ),
        Opt::int(
            &["LONG_HOMOPOLYMER", "LH"],
            "Shortest homopolymer BINNED_HOMOPOLYMER calls long (default 6).",
        ),
        Opt::int(
            &["LOCATION_BIN_SIZE", "LBS"],
            "The bin FLOWCELL_X and FLOWCELL_Y divide by (default 2500).",
        ),
        Opt::float(
            &["PROBABILITY", "P"],
            "The chance a locus is used, drawn from Random(42) (default 1).",
        ),
        Opt::int(
            &["PROGRESS_STEP_INTERVAL"],
            "Picard's progress log interval; no log is printed (default 100000).",
        ),
        Opt::bool(
            &["INTERVAL_ITERATOR"],
            "Look each locus up among the VCF's records in place of one walk (default false).",
        ),
        Opt::text(
            &["FILE_EXTENSION", "EXT"],
            "Appended to every file name as given, no dot added (default empty).",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// A `BaseErrorMetric` row.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ErrorRow {
    pub error_bases: u64,
    pub q_score: i32,
    pub covariate: String,
    pub total_bases: u64,
}

impl MetricRow for ErrorRow {
    const CLASS: &'static str = "picard.sam.SamErrorMetric.BaseErrorMetric";
    const COLUMNS: &'static [&'static str] =
        &["ERROR_BASES", "Q_SCORE", "COVARIATE", "TOTAL_BASES"];

    fn values(&self) -> Vec<Value> {
        vec![
            count(self.error_bases),
            Value::Int(i64::from(self.q_score)),
            Value::Str(self.covariate.clone()),
            count(self.total_bases),
        ]
    }
}

/// An `OverlappingErrorMetric` row.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OverlappingRow {
    pub overlapping: u64,
    pub reference_only: u64,
    pub reference_only_q: i32,
    pub reference_and_mate: u64,
    pub reference_and_mate_q: i32,
    pub three_way: u64,
    pub three_way_q: i32,
    pub covariate: String,
    pub total_bases: u64,
}

impl MetricRow for OverlappingRow {
    const CLASS: &'static str = "picard.sam.SamErrorMetric.OverlappingErrorMetric";
    const COLUMNS: &'static [&'static str] = &[
        "NUM_BASES_WITH_OVERLAPPING_READS",
        "NUM_DISAGREES_WITH_REFERENCE_ONLY",
        "DISAGREES_WITH_REFERENCE_ONLY_Q",
        "NUM_DISAGREES_WITH_REF_AND_MATE",
        "DISAGREES_WITH_REF_AND_MATE_ONLY_Q",
        "NUM_THREE_WAYS_DISAGREEMENT",
        "THREE_WAYS_DISAGREEMENT_ONLY_Q",
        "COVARIATE",
        "TOTAL_BASES",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            count(self.overlapping),
            count(self.reference_only),
            Value::Int(i64::from(self.reference_only_q)),
            count(self.reference_and_mate),
            Value::Int(i64::from(self.reference_and_mate_q)),
            count(self.three_way),
            Value::Int(i64::from(self.three_way_q)),
            Value::Str(self.covariate.clone()),
            count(self.total_bases),
        ]
    }
}

/// An `IndelErrorMetric` row.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IndelRow {
    pub insertions: u64,
    pub inserted_bases: u64,
    pub insertions_q: i32,
    pub deletions: u64,
    pub deleted_bases: u64,
    pub deletions_q: i32,
    pub error_bases: u64,
    pub q_score: i32,
    pub covariate: String,
    pub total_bases: u64,
}

impl MetricRow for IndelRow {
    const CLASS: &'static str = "picard.sam.SamErrorMetric.IndelErrorMetric";
    const COLUMNS: &'static [&'static str] = &[
        "NUM_INSERTIONS",
        "NUM_INSERTED_BASES",
        "INSERTIONS_Q",
        "NUM_DELETIONS",
        "NUM_DELETED_BASES",
        "DELETIONS_Q",
        "ERROR_BASES",
        "Q_SCORE",
        "COVARIATE",
        "TOTAL_BASES",
    ];

    fn values(&self) -> Vec<Value> {
        vec![
            count(self.insertions),
            count(self.inserted_bases),
            Value::Int(i64::from(self.insertions_q)),
            count(self.deletions),
            count(self.deleted_bases),
            Value::Int(i64::from(self.deletions_q)),
            count(self.error_bases),
            Value::Int(i64::from(self.q_score)),
            Value::Str(self.covariate.clone()),
            count(self.total_bases),
        ]
    }
}

/// A Java `long` count.
fn count(value: u64) -> Value {
    Value::Int(i64::try_from(value).unwrap_or(i64::MAX))
}

/// `writeMetricsFileForAggregator` (lines 542 to 557): the rows of one
/// aggregation in key order; a row with no counted base is dropped when the
/// suffix starts with `error`.
pub fn file(aggregation: &Stratified, prior_q: u32) -> MetricsOutput {
    let simple = aggregation.suffix().starts_with("error");
    let rows: Vec<(String, Metric)> = aggregation
        .metrics(prior_q)
        .into_iter()
        .filter(|(_, metric)| !(simple && metric.total_bases() == 0))
        .collect();
    match aggregation.error {
        ErrorType::Error => {
            let rows: Vec<ErrorRow> = rows
                .into_iter()
                .filter_map(|(covariate, metric)| match metric {
                    Metric::Error {
                        error_bases,
                        q_score,
                        total_bases,
                    } => Some(ErrorRow {
                        error_bases,
                        q_score,
                        covariate,
                        total_bases,
                    }),
                    _ => None,
                })
                .collect();
            MetricsOutput::from_rows(&rows, None)
        }
        ErrorType::OverlappingError => {
            let rows: Vec<OverlappingRow> = rows
                .into_iter()
                .filter_map(|(covariate, metric)| match metric {
                    Metric::Overlapping {
                        overlapping,
                        reference_only,
                        reference_only_q,
                        reference_and_mate,
                        reference_and_mate_q,
                        three_way,
                        three_way_q,
                        total_bases,
                    } => Some(OverlappingRow {
                        overlapping,
                        reference_only,
                        reference_only_q,
                        reference_and_mate,
                        reference_and_mate_q,
                        three_way,
                        three_way_q,
                        covariate,
                        total_bases,
                    }),
                    _ => None,
                })
                .collect();
            MetricsOutput::from_rows(&rows, None)
        }
        ErrorType::IndelError => {
            let rows: Vec<IndelRow> = rows
                .into_iter()
                .filter_map(|(covariate, metric)| match metric {
                    Metric::Indel {
                        insertions,
                        inserted_bases,
                        insertions_q,
                        deletions,
                        deleted_bases,
                        deletions_q,
                        error_bases,
                        q_score,
                        total_bases,
                    } => Some(IndelRow {
                        insertions,
                        inserted_bases,
                        insertions_q,
                        deletions,
                        deleted_bases,
                        deletions_q,
                        error_bases,
                        q_score,
                        covariate,
                        total_bases,
                    }),
                    _ => None,
                })
                .collect();
            MetricsOutput::from_rows(&rows, None)
        }
    }
}

/// Every file of a finished walk, `OUTPUT.<suffix><FILE_EXTENSION>` in
/// directive order.
pub fn files(
    prefix: &Path,
    extension: &str,
    aggregations: &[Stratified],
    prior_q: u32,
) -> ToolOutput {
    ToolOutput {
        main: None,
        extra: aggregations
            .iter()
            .map(|a| {
                let name = format!("{}{extension}", a.suffix());
                (output_path(prefix, &name), file(a, prior_q))
            })
            .collect(),
        status: 0,
    }
}

/// The files a run of `inv` writes, for a chain's plan: one per directive.
pub fn planned_files(inv: &Invocation) -> Result<Vec<PathBuf>> {
    Ok(Options::from_invocation(inv)?.targets())
}

/// `doWork`: the options and directives, the readability checks, the
/// writability of every file, the walk, then the files (written by the
/// registry only when the walk has succeeded).
///
/// Picard checks `OUTPUT + suffix + FILE_EXTENSION`, with no dot after the
/// prefix, through `IOUtil.assertFileIsWritable` (line 464); this port
/// checks the path it writes, with htsjdk's messages.
fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    for path in opts.readable(&inv.input) {
        crate::merge_ped_into_vcf::assert_readable(path)?;
    }
    let targets = opts.targets();
    for target in &targets {
        crate::normalize_fasta::assert_writable(target)?;
    }
    check_writable(targets.iter().map(PathBuf::as_path), &inv.inputs)?;
    let aggregations: Vec<Stratified> = opts
        .directives
        .iter()
        .map(|d| Stratified::new(d.error, d.fold.clone()))
        .collect();
    let sink = run(inv, &opts.settings, aggregations)?;
    Ok(files(
        &opts.prefix,
        &opts.file_extension,
        &sink.aggregations,
        opts.settings.prior_q,
    ))
}

/// The values of the options the walk reads, as `Options` parses them.
#[derive(Clone, Debug)]
pub struct Settings {
    pub reference: PathBuf,
    pub vcf: Option<PathBuf>,
    pub intervals: Vec<PathBuf>,
    pub min_mapping_quality: i32,
    pub min_base_quality: i32,
    pub prior_q: u32,
    /// `MAX_LOCI`; 0 for no limit.
    pub max_loci: i64,
    pub probability: f64,
    pub interval_iterator: bool,
    /// `LONG_HOMOPOLYMER`.
    pub long_homopolymer: i32,
    /// `LOCATION_BIN_SIZE`.
    pub location_bin_size: i32,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            reference: PathBuf::new(),
            vcf: None,
            intervals: Vec::new(),
            min_mapping_quality: 20,
            min_base_quality: 20,
            prior_q: 30,
            max_loci: 0,
            probability: 1.0,
            interval_iterator: false,
            long_homopolymer: 6,
            location_bin_size: 2500,
        }
    }
}

/// The walk of `inv.input` with the invocation's threads and stringency.
pub fn run<A: Aggregate>(
    inv: &Invocation,
    settings: &Settings,
    aggregations: Vec<A>,
) -> Result<ErrorSink<A>> {
    run_on(
        &inv.input,
        inv.threads,
        Limits {
            stringency: inv.stringency()?,
            ..Limits::default()
        },
        settings,
        aggregations,
    )
}

/// The walk of `input`: every check of `createSamLocusAndReferenceIterator`,
/// then one read through the locus engine. A CRAM is decoded with the `NM`
/// htsjdk rebuilds ([`Limits::restore_cram_tags`]).
pub fn run_on<A: Aggregate>(
    input: &Path,
    threads: usize,
    limits: Limits,
    settings: &Settings,
    aggregations: Vec<A>,
) -> Result<ErrorSink<A>> {
    let reference_dictionary = match crate::indexed_fasta::dictionary_path(&settings.reference)? {
        Some(path) => Some(crate::sort_vcf::read_dictionary(&path)?),
        None => None,
    };
    let Finished { sink, .. } = pass::run_limited(
        input,
        Some(&settings.reference),
        threads,
        Limits {
            restore_cram_tags: true,
            ..limits
        },
        |header| {
            let contigs: Vec<String> = header
                .reference_sequences()
                .keys()
                .map(ToString::to_string)
                .collect();
            let vcf = VcfSkip::open(
                settings.vcf.as_deref(),
                settings.interval_iterator,
                &contigs,
            )?;
            check_coordinate_order(header)?;
            let dictionary = reference_dictionary.as_ref().ok_or_else(|| {
                Error::Metric(
                    "java.lang.NullPointerException: Cannot invoke \
                     \"htsjdk.samtools.SAMSequenceDictionary.assertSameDictionary(htsjdk.samtools.SAMSequenceDictionary)\" \
                     because \"this.sequenceDictionary\" is null"
                        .to_owned(),
                )
            })?;
            assert_same_dictionary(dictionary, &header_dictionary(header))?;
            let unique = region_of_interest(&settings.intervals, dictionary)?;
            let reference = Reference::open(&settings.reference, header)?;
            let sink = ErrorSink::new(
                aggregations,
                WalkSettings {
                    min_base_quality: settings.min_base_quality,
                    probability: settings.probability,
                    max_loci: settings.max_loci,
                },
                vcf,
                Context {
                    long_homopolymer: settings.long_homopolymer,
                    location_bin_size: settings.location_bin_size,
                    read_groups: header
                        .read_groups()
                        .keys()
                        .map(|id| id.to_vec().into_boxed_slice())
                        .collect(),
                    ..Context::default()
                },
            );
            Ok(Engine::new(
                Classic,
                sink,
                reference,
                header,
                unique.as_deref(),
                LocusSettings {
                    minimum_mapping_quality: settings.min_mapping_quality,
                    setup: Setup::SamError {
                        min_base_quality: settings.min_base_quality,
                    },
                    locus_accumulation_cap: None,
                    stop_after: 0,
                },
            ))
        },
    )?;
    Ok(sink)
}

/// `sam.getFileHeader().getSortOrder() != coordinate`: none, `unsorted`
/// and any other order fail.
fn check_coordinate_order(header: &sam::Header) -> Result<()> {
    let order = header
        .header()
        .and_then(|h| h.other_fields().get(&SORT_ORDER))
        .map(ToString::to_string);
    if order.as_deref() == Some("coordinate") {
        return Ok(());
    }
    Err(Error::Metric(
        "Input BAM must be sorted by coordinate".to_owned(),
    ))
}

/// The BAM header's `@SQ` lines as `assertSameDictionary` reads them.
fn header_dictionary(header: &sam::Header) -> Vec<DictRecord> {
    header
        .reference_sequences()
        .iter()
        .map(|(name, map)| {
            let field = |tag| map.other_fields().get(&tag).map(ToString::to_string);
            let mut alternates: Vec<String> = Vec::new();
            for alt in field(ALTERNATIVE_NAMES).unwrap_or_default().split(',') {
                if !alt.is_empty() && !alternates.iter().any(|a| a == alt) {
                    alternates.push(alt.to_owned());
                }
            }
            DictRecord {
                name: name.to_string(),
                length: i32::try_from(map.length().get()).unwrap_or(0),
                assembly: field(ASSEMBLY_ID),
                alternates,
            }
        })
        .collect()
}

/// `getIntervals`: each list read, its dictionary checked against the
/// reference's, the lists intersected in order; `None` without a list.
/// The result is uniqued for the locus mask.
fn region_of_interest(
    paths: &[PathBuf],
    dictionary: &[DictRecord],
) -> Result<Option<Vec<Interval>>> {
    let mut region: Option<IntervalList> = None;
    for path in paths {
        if !path.exists() {
            return Err(Error::Metric(format!(
                "java.lang.IllegalArgumentException: Input file {} doesn't seem to exist. ",
                path.display()
            )));
        }
        let list = IntervalList::read(path)?;
        let list_dictionary: Vec<DictRecord> = list
            .header
            .sequences
            .iter()
            .map(|s| {
                let attribute = |tag: &str| {
                    s.attributes
                        .iter()
                        .find(|(t, _)| t == tag)
                        .map(|(_, v)| v.clone())
                };
                let mut alternates: Vec<String> = Vec::new();
                for alt in attribute("AN").unwrap_or_default().split(',') {
                    if !alt.is_empty() && !alternates.iter().any(|a| a == alt) {
                        alternates.push(alt.to_owned());
                    }
                }
                DictRecord {
                    name: s.name.clone(),
                    length: s.length,
                    assembly: attribute("AS"),
                    alternates,
                }
            })
            .collect();
        assert_same_dictionary(dictionary, &list_dictionary)?;
        region = Some(match region {
            None => list,
            Some(previous) => intersection(&previous, &list)?,
        });
    }
    Ok(region.map(|list| {
        let intervals: Vec<Interval> = list
            .intervals
            .iter()
            .map(|i| Interval {
                contig: i.contig,
                start: i64::from(i.start),
                end: i64::from(i.end),
            })
            .collect();
        uniqued(&intervals)
    }))
}

#[cfg(test)]
mod tests;
