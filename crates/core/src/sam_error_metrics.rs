//! `CollectSamErrorMetrics` of Picard 3.5.0, part 1 (wave W32): the locus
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
use crate::pass::{self, Limits};
use crate::reference::Reference;
use crate::registry::Invocation;
use crate::sort_vcf::{DictRecord, assert_same_dictionary};

use self::walk::{Aggregate, ErrorSink, VcfSkip, WalkSettings};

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
/// then one read through the locus engine.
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
        limits,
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
