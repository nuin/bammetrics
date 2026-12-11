//! The loop of Picard 3.5.0 `CollectSamErrorMetrics.processData` (lines
//! 377 to 427) as a [`Sink`] of the locus engine.
//!
//! Per emitted locus, in this order:
//! 1. `random.nextDouble() > PROBABILITY` skips it; `random` is
//!    `new Random(42)` and draws once per emitted locus, skipped or not.
//! 2. The VCF check (`checkLocusForVariantOverlap`, lines 343 to 359)
//!    skips a locus a known variant covers.
//!    - Default mode (`advanceIteratorAndCheckLocus`, lines 569 to 575):
//!      one forward iterator over the whole VCF. Records are dropped while
//!      the next one is filtered (any `FILTER` but `PASS` and `.`) or lies
//!      wholly before the locus (`CompareVariantContextToLocus`, lines 657
//!      to 672: contigs by reference dictionary index, a contig the
//!      dictionary lacks is -1 and so always before; then `start` and the
//!      inclusive `end`). The locus is skipped when the next record holds
//!      it. Genotypes and `ALT` play no part.
//!    - `INTERVAL_ITERATOR=true` (`checkLocus`, lines 683 to 699): an
//!      index query per locus, skipped on any unfiltered overlap. Here
//!      every unfiltered record on a dictionary contig is loaded once into
//!      per-contig intervals, which answer the same question.
//!    - `new VCFFileReader(path, true)` needs an index in both modes. htsjdk
//!      5.0.0 `AbstractFeatureReader.isTabix` takes a block-compressed name
//!      with a `.tbi` beside it to `TabixFeatureReader`; anything else goes
//!      to `TribbleIndexedFeatureReader`, which looks for `.idx` and
//!      otherwise fails with `An index is required, but none found with file
//!      ending .idx`, then `, for input source: ` and the file's URI. A
//!      `.vcf.gz` without its `.tbi` gets that `.idx` text too.
//! 3. `addLocusBases` (lines 704 to 719): the match entries, then the
//!    deletions, then the insertions, each through `addRecordAndOffset`
//!    (lines 624 to 642). A deletion entry first goes through
//!    `processDeletionLocus` (lines 597 to 614): a map from record to the
//!    last locus it was seen at. On a deletion entry at a new locus
//!    (`withinDistanceOf(locus, 0)`: another contig or position), every
//!    record last seen more than one base away (or on another contig) is
//!    dropped; a record still in the map is then not counted again. So a
//!    deletion counts once while its loci are processed one after another,
//!    and twice when a skipped locus splits it. The key is the record's
//!    content (`SAMRecord.equals`), here its BAM bytes: two equal records
//!    share an entry. Then, per aggregation, the MAPQ test (the iterator's
//!    cutoff has already applied it) and, for a match or insertion entry,
//!    `getBaseQualities()[offset] >= MIN_BASE_Q` as a Java `byte`; a read
//!    with `*` qualities fails there.
//! 4. `nProcessedLoci++`; with `MAX_LOCI` other than 0 the walk stops once
//!    `nProcessedLoci >= MAX_LOCI`.

use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::java_random::JavaRandom;
use crate::locus::{BaseEntry, EntryKind, Sink};
use crate::vcf::{MAX_LINE_BYTES, Site, SiteReader};

use super::calculators::{Calculator, Locus, MateSet, java_index};
use super::stratify::Context;

/// One aggregation of the walk: where each entry goes.
pub trait Aggregate {
    fn add(
        &mut self,
        entry: &BaseEntry,
        locus: &Locus,
        mates: &mut MateSet,
        cx: &Context,
    ) -> Result<()>;
}

/// The `ALL` stratifier: every entry into one calculator.
#[derive(Clone, Debug)]
pub struct Total {
    pub calculator: Calculator,
}

impl Aggregate for Total {
    fn add(
        &mut self,
        entry: &BaseEntry,
        locus: &Locus,
        mates: &mut MateSet,
        _: &Context,
    ) -> Result<()> {
        self.calculator.add(entry, locus, mates)
    }
}

/// `INTERVAL_ITERATOR`'s index refusal of htsjdk: the file needs a `.tbi`
/// (block-compressed name) or an `.idx` beside it.
pub fn check_index(path: &Path) -> Result<()> {
    let name = path.to_string_lossy();
    let compressed = [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|ext| name.ends_with(ext));
    let tbi = Path::new(&format!("{name}.tbi")).exists();
    let idx = Path::new(&format!("{name}.idx")).exists();
    if (compressed && tbi) || idx {
        return Ok(());
    }
    Err(Error::Metric(format!(
        "An index is required, but none found with file ending .idx, for input source: {}",
        crate::create_sequence_dictionary::file_uri(path)?
    )))
}

/// What Picard 3.5.0 prints when the VCF of an `INTERVAL_ITERATOR` run has no index.
fn query_refusal() -> Error {
    Error::Metric(
        "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFFileReader.close()\" \
         because \"this.vcfFileReader\" is null"
            .to_string(),
    )
}

/// The variant source of the walk.
pub enum VcfSkip {
    None,
    Walk(Box<SiteWalk>),
    Query(SiteIntervals),
}

impl VcfSkip {
    /// `initializeVcfDataSource`: no VCF, the forward walk, or (with
    /// `query`) the intervals. `contigs` are the dictionary's names in order.
    pub fn open(path: Option<&Path>, query: bool, contigs: &[String]) -> Result<Self> {
        let Some(path) = path else {
            return Ok(VcfSkip::None);
        };
        if let Err(error) = check_index(path) {
            // With INTERVAL_ITERATOR the TribbleException is swallowed and the
            // `finally` closes a reader that was never made.
            return Err(if query { query_refusal() } else { error });
        }
        let reader = SiteReader::open(path, MAX_LINE_BYTES, u64::MAX, u64::MAX)?;
        let index: HashMap<String, usize> = contigs
            .iter()
            .enumerate()
            .map(|(i, name)| (name.clone(), i))
            .collect();
        Ok(if query {
            VcfSkip::Query(SiteIntervals::load(reader, &index, contigs.len())?)
        } else {
            VcfSkip::Walk(Box::new(SiteWalk {
                reader: Some(reader),
                peeked: None,
                index,
            }))
        })
    }

    /// True when a variant covers the locus.
    pub fn skips(&mut self, contig: usize, position: i64) -> Result<bool> {
        match self {
            VcfSkip::None => Ok(false),
            VcfSkip::Walk(walk) => walk.skips(contig, position),
            VcfSkip::Query(intervals) => Ok(intervals.overlaps(contig, position)),
        }
    }
}

/// The `PeekableIterator` over the VCF of the default mode.
pub struct SiteWalk {
    /// `None` once the file is read to its end.
    reader: Option<SiteReader>,
    /// The peeked record and its dictionary index (-1 when unknown).
    peeked: Option<(i64, Site)>,
    index: HashMap<String, usize>,
}

/// `CompareVariantContextToLocus`: negative when the record is before the
/// locus, 0 when it holds it, positive after.
fn compare(index: i64, site: &Site, contig: usize, position: i64) -> i64 {
    let diff = index - contig as i64;
    if diff != 0 {
        return diff;
    }
    if position < i64::from(site.start) {
        return i64::from(site.start) - position;
    }
    if position > i64::from(site.end) {
        return i64::from(site.end) - position;
    }
    0
}

impl SiteWalk {
    fn peek(&mut self) -> Result<Option<&(i64, Site)>> {
        if self.peeked.is_none()
            && let Some(reader) = self.reader.as_mut()
        {
            match reader.next_site()? {
                Some(site) => {
                    let index = self.index.get(&site.contig).map_or(-1, |&i| i as i64);
                    self.peeked = Some((index, site));
                }
                None => self.reader = None,
            }
        }
        Ok(self.peeked.as_ref())
    }

    /// `advanceIteratorAndCheckLocus`.
    fn skips(&mut self, contig: usize, position: i64) -> Result<bool> {
        loop {
            let Some((index, site)) = self.peek()? else {
                return Ok(false);
            };
            let order = compare(*index, site, contig, position);
            if site.filtered || order < 0 {
                self.peeked = None;
                continue;
            }
            return Ok(order == 0);
        }
    }
}

/// At most this many intervals are held for `INTERVAL_ITERATOR=true`
/// (8 bytes each, 400 MiB at the cap). Overlapping and adjacent records
/// merge at each compaction; a VCF with more than half the cap of disjoint
/// runs fails, since `INTERVAL_ITERATOR=false` walks it in constant memory.
pub const MAX_QUERY_INTERVALS: usize = 50_000_000;

/// The first compaction of the held intervals.
const FIRST_COMPACTION: usize = 1 << 20;

/// The unfiltered records of a VCF per dictionary contig, as an index
/// query of one locus sees them: disjoint runs of covered positions,
/// sorted by start. A point lies in the union of the records exactly when
/// it lies in one run, so the query answers as the record list does.
pub struct SiteIntervals {
    per_contig: Vec<Vec<(i32, i32)>>,
}

/// Sorts one contig's intervals and merges those that overlap or touch.
fn compact(list: &mut Vec<(i32, i32)>) {
    list.sort_unstable();
    let mut kept = 0;
    for i in 0..list.len() {
        let (start, end) = list[i];
        if kept > 0 && i64::from(start) <= i64::from(list[kept - 1].1) + 1 {
            list[kept - 1].1 = list[kept - 1].1.max(end);
        } else {
            list[kept] = (start, end);
            kept += 1;
        }
    }
    list.truncate(kept);
}

impl SiteIntervals {
    fn load(reader: SiteReader, index: &HashMap<String, usize>, contigs: usize) -> Result<Self> {
        Self::load_capped(reader, index, contigs, MAX_QUERY_INTERVALS)
    }

    /// `load` with the cap given, for tests.
    pub(super) fn load_capped(
        mut reader: SiteReader,
        index: &HashMap<String, usize>,
        contigs: usize,
        cap: usize,
    ) -> Result<Self> {
        let mut per_contig: Vec<Vec<(i32, i32)>> = vec![Vec::new(); contigs];
        let mut held = 0usize;
        let mut next = FIRST_COMPACTION.min(cap);
        while let Some(site) = reader.next_site()? {
            // A record whose end is before its start covers no position.
            if site.filtered || site.end < site.start {
                continue;
            }
            let Some(&c) = index.get(&site.contig) else {
                continue;
            };
            per_contig[c].push((site.start, site.end));
            held += 1;
            if held >= next {
                per_contig.iter_mut().for_each(compact);
                held = per_contig.iter().map(Vec::len).sum();
                if held > cap / 2 {
                    return Err(Error::Metric(format!(
                        "VCF has more than {} disjoint variant intervals for \
                         INTERVAL_ITERATOR=true; use INTERVAL_ITERATOR=false, which walks the \
                         VCF in constant memory",
                        cap / 2
                    )));
                }
                next = held.saturating_mul(2).max(FIRST_COMPACTION).min(cap);
            }
        }
        for list in &mut per_contig {
            compact(list);
            list.shrink_to_fit();
        }
        Ok(Self { per_contig })
    }

    pub(super) fn overlaps(&self, contig: usize, position: i64) -> bool {
        self.per_contig.get(contig).is_some_and(|list| {
            let n = list.partition_point(|&(start, _)| i64::from(start) <= position);
            n > 0 && i64::from(list[n - 1].1) >= position
        })
    }
}

/// `previouslySeenDeletions` and `currentLocus` of `processDeletionLocus`.
#[derive(Debug, Default)]
pub struct DeletionMap {
    current: Option<(usize, i64)>,
    seen: HashMap<Arc<[u8]>, (usize, i64)>,
}

impl DeletionMap {
    /// True when the record was seen at the previous locus already; the
    /// record is marked as seen here either way.
    pub fn seen(&mut self, record: &Arc<[u8]>, contig: usize, position: i64) -> bool {
        let here = (contig, position);
        match self.current {
            None => self.current = Some(here),
            Some(current) if current != here => {
                self.current = Some(here);
                self.seen
                    .retain(|_, &mut (c, p)| c == contig && (p - position).abs() <= 1);
            }
            Some(_) => {}
        }
        self.seen.insert(Arc::clone(record), here).is_some()
    }
}

/// The settings of the walk.
#[derive(Clone, Debug)]
pub struct WalkSettings {
    pub min_base_quality: i32,
    pub probability: f64,
    /// `MAX_LOCI`; 0 for no limit.
    pub max_loci: i64,
}

/// The sink of `CollectSamErrorMetrics`: the walk and its aggregations.
pub struct ErrorSink<A> {
    pub aggregations: Vec<A>,
    settings: WalkSettings,
    random: JavaRandom,
    vcf: VcfSkip,
    deletions: DeletionMap,
    mates: MateSet,
    cx: Context,
    /// `nTotalLoci`, `nProcessedLoci`, `nSkippedLoci`.
    pub total_loci: u64,
    pub processed_loci: u64,
    pub skipped_loci: u64,
    stopped: bool,
}

impl<A: Aggregate> ErrorSink<A> {
    pub fn new(aggregations: Vec<A>, settings: WalkSettings, vcf: VcfSkip, cx: Context) -> Self {
        Self {
            aggregations,
            settings,
            random: JavaRandom::new(42),
            vcf,
            deletions: DeletionMap::default(),
            mates: MateSet::default(),
            cx,
            total_loci: 0,
            processed_loci: 0,
            skipped_loci: 0,
            stopped: false,
        }
    }

    /// `addRecordAndOffset`.
    fn add_entry(&mut self, entry: &BaseEntry, locus: &Locus) -> Result<()> {
        if entry.kind == EntryKind::Deletion {
            let raw = entry
                .read
                .detail
                .as_ref()
                .and_then(|d| d.raw.as_ref())
                .ok_or_else(|| {
                    entry
                        .read
                        .malformed("a deletion entry without the record's detail")
                })?;
            if self.deletions.seen(raw, locus.contig, locus.position) {
                return Ok(());
            }
        }
        for aggregation in &mut self.aggregations {
            if entry.kind != EntryKind::Deletion {
                let quality = java_index(&entry.read.qualities, entry.offset)? as i8;
                if i32::from(quality) < self.settings.min_base_quality {
                    continue;
                }
            }
            aggregation.add(entry, locus, &mut self.mates, &self.cx)?;
        }
        Ok(())
    }
}

impl<A: Aggregate> Sink<BaseEntry> for ErrorSink<A> {
    fn locus(
        &mut self,
        contig: usize,
        position: i64,
        entries: &[BaseEntry],
        reference: &[u8],
        _reference_n: bool,
        _counter: i64,
    ) -> Result<()> {
        if self.random.next_double() > self.settings.probability {
            return Ok(());
        }
        self.total_loci += 1;
        if self.vcf.skips(contig, position)? {
            self.skipped_loci += 1;
            return Ok(());
        }
        let reference_base = if position == 0 {
            b'-'
        } else {
            usize::try_from(position - 1)
                .ok()
                .and_then(|i| reference.get(i))
                .copied()
                .ok_or_else(|| {
                    Error::Metric(format!(
                        "locus {position} is past the end of contig {contig}"
                    ))
                })?
        };
        let locus = Locus {
            contig,
            position,
            reference_base,
            entries,
        };
        for kind in [EntryKind::Match, EntryKind::Deletion, EntryKind::Insertion] {
            for entry in entries.iter().filter(|e| e.kind == kind) {
                self.add_entry(entry, &locus)?;
            }
        }
        self.processed_loci += 1;
        if self.settings.max_loci != 0 && self.processed_loci as i64 >= self.settings.max_loci {
            self.stopped = true;
        }
        Ok(())
    }

    fn done(&self) -> bool {
        self.stopped
    }
}
