//! The record walk of `AbstractAlignmentMerger.mergeAlignment`: the
//! unmapped reads in file order against the aligned records grouped by
//! name (`MultiHitAlignedReadIterator`), each read or pair merged with its
//! hits through a [`Transfer`], or passed through unchanged.

use super::Transfer;
use super::hits::{
    FIRST, HitsForInsert, PAIRED, SECOND, SECONDARY, SUPPLEMENTARY, UNMAPPED,
    cigar_maps_no_bases_to_ref, replace_hard_with_soft_clips, secondary_or_supplementary,
    set_secondary, set_tag,
};
use super::options::Options;
use super::strategy::{fragment, pick_primary};
use crate::bam_raw::{RawRecord, TagValue};
use crate::error::{Error, Result};
use crate::header_merge::RecordSource;
use crate::java_random::JavaRandom;
use crate::sam_text;

/// What the walk needs beyond the options.
pub struct Context<'a> {
    pub opts: &'a Options,
    /// The `@PG` ID set on every unmapped read, when there is a program
    /// record.
    pub program_id: Option<&'a str>,
    /// The reference names of the aligned header, for the SAM line of an
    /// aligned record in an error.
    pub references: &'a [Vec<u8>],
}

/// The counts of the closing log line Picard prints (`Wrote N alignment
/// records and M unmapped reads.`), which bammetrics does not print.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub aligned: u64,
    pub unmapped: u64,
}

/// The message prefixes of the `IllegalStateException`s on which Picard
/// sorts the aligned records by query name and walks again.
const RETRIED: [&str; 3] = [
    "Underlying iterator is not queryname sorted: ",
    "Aligned record iterator (",
    "Reads remaining on alignment iterator: ",
];

/// True for an error of the walk that makes Picard sort the aligned
/// records and try again.
pub(crate) fn retryable(error: &Error) -> bool {
    matches!(error, Error::Metric(text) if RETRIED.iter().any(|p| text.starts_with(p)))
}

/// The SAM line of `record` without its line end (`SAMRecord.toString`).
pub(crate) fn sam_line(record: &RawRecord, references: &[Vec<u8>]) -> String {
    let mut line = Vec::new();
    match sam_text::write_record(&mut line, record, references) {
        Ok(()) => {
            line.pop();
            String::from_utf8_lossy(&line).into_owned()
        }
        Err(_) => String::from_utf8_lossy(record.name()).into_owned(),
    }
}

fn name_text(record: &RawRecord) -> String {
    String::from_utf8_lossy(record.name()).into_owned()
}

fn read(source: &mut dyn RecordSource) -> Result<Option<RawRecord>> {
    let mut record = RawRecord::default();
    Ok(source.next_record(&mut record)?.then_some(record))
}

/// `MultiHitAlignedReadIterator` over the `MAX_INSERTIONS_OR_DELETIONS`
/// filter: one group of hits read ahead, its primary already chosen.
struct AlignedGroups<'s, 'c> {
    source: &'s mut dyn RecordSource,
    ctx: &'c Context<'c>,
    /// The next record that passes both filters.
    peek: Option<RawRecord>,
    /// `theNext`.
    next: Option<HitsForInsert>,
}

impl<'s, 'c> AlignedGroups<'s, 'c> {
    fn new(
        source: &'s mut dyn RecordSource,
        ctx: &'c Context<'c>,
        random: &mut JavaRandom,
    ) -> Result<Self> {
        let mut groups = Self {
            source,
            ctx,
            peek: None,
            next: None,
        };
        groups.fill()?;
        groups.advance(random)?;
        Ok(groups)
    }

    /// `SamAlignmentMerger.ignoreAlignment`: more `I` and `D` elements than
    /// `MAX_INSERTIONS_OR_DELETIONS` (-1 none).
    fn too_many_gaps(&self, record: &RawRecord) -> bool {
        let max = self.ctx.opts.max_gaps;
        max != -1
            && record.cigar().filter(|(_, op)| matches!(op, 1 | 2)).count()
                > usize::try_from(max).unwrap_or(0)
    }

    /// Read the next record that passes the gap filter and is mapped with
    /// an aligned base into `peek`.
    fn fill(&mut self) -> Result<()> {
        self.peek = loop {
            let Some(record) = read(self.source)? else {
                break None;
            };
            if self.too_many_gaps(&record)
                || record.flags() & UNMAPPED != 0
                || cigar_maps_no_bases_to_ref(record.cigar())
            {
                continue;
            }
            break Some(record);
        };
        Ok(())
    }

    fn advance(&mut self, random: &mut JavaRandom) -> Result<()> {
        while self.peek.is_some() {
            let hits = self.next_maybe_empty(random)?;
            if hits.num_hits() > 0 {
                self.next = Some(hits);
                return Ok(());
            }
        }
        self.next = None;
        Ok(())
    }

    fn sam(&self, record: &RawRecord) -> String {
        sam_line(record, self.ctx.references)
    }

    /// `nextMaybeEmpty`: the records of one name, checked in query-name
    /// order, hard clips made soft, split by end, the primary chosen.
    fn next_maybe_empty(&mut self, random: &mut JavaRandom) -> Result<HitsForInsert> {
        let name = self
            .peek
            .as_ref()
            .expect("called with a record")
            .name()
            .to_vec();
        let mut hits = HitsForInsert::default();
        let mut paired: Option<bool> = None;
        loop {
            let mut record = self.peek.take().expect("a record of the group");
            self.fill()?;
            replace_hard_with_soft_clips(&mut record)?;
            if let Some(next) = &self.peek
                && record.name() > next.name()
            {
                return Err(Error::Metric(format!(
                    "Underlying iterator is not queryname sorted: {} > {}",
                    self.sam(&record),
                    self.sam(next)
                )));
            }
            let is_paired = record.flags() & PAIRED != 0;
            match paired {
                None => paired = Some(is_paired),
                Some(p) if p != is_paired => {
                    return Err(Error::Metric(format!(
                        "Got a mix of paired and unpaired alignments for read {}",
                        String::from_utf8_lossy(&name)
                    )));
                }
                Some(_) => {}
            }
            let supplementary = record.flags() & SUPPLEMENTARY != 0;
            if !is_paired || record.flags() & FIRST != 0 {
                if supplementary {
                    hits.supplemental_first.push(record);
                } else {
                    hits.first.push(Some(record));
                }
            } else if record.flags() & SECOND != 0 {
                if supplementary {
                    hits.supplemental_second.push(record);
                } else {
                    hits.second.push(Some(record));
                }
            } else {
                return Err(Error::Metric(format!(
                    "Read is marked as pair but neither first or second: {}",
                    String::from_utf8_lossy(&name)
                )));
            }
            if !self.peek.as_ref().is_some_and(|next| next.name() == name) {
                break;
            }
        }
        if hits.num_hits() <= 1 {
            for list in [&mut hits.first, &mut hits.second] {
                if let Some(Some(record)) = list.first_mut() {
                    set_tag(record, *b"HI", None)?;
                    set_secondary(record, false);
                }
            }
        } else {
            let references = self.ctx.references;
            let sam = |record: &RawRecord| sam_line(record, references);
            pick_primary(self.ctx.opts.strategy, &mut hits, random, &sam)?;
        }
        Ok(hits)
    }

    /// `next()`: the group read ahead, and the one after it read.
    fn next_group(&mut self, random: &mut JavaRandom) -> Result<Option<HitsForInsert>> {
        let group = self.next.take();
        if group.is_some() {
            self.advance(random)?;
        }
        Ok(group)
    }
}

/// The name of a group (`HitsForInsert.getReadName`).
fn group_name(hits: &HitsForInsert) -> &[u8] {
    hits.representative().map_or(&[], RawRecord::name)
}

/// Walk the unmapped reads of `ubam` against the aligned records of
/// `aligned`, handing each output record to `sink` in Picard's order.
pub fn walk(
    ubam: &mut dyn RecordSource,
    aligned: &mut dyn RecordSource,
    ctx: &Context<'_>,
    random: &mut JavaRandom,
    transfer: &mut dyn Transfer,
    sink: &mut dyn FnMut(RawRecord) -> Result<()>,
) -> Result<Counts> {
    let opts = ctx.opts;
    let mut groups = AlignedGroups::new(aligned, ctx, random)?;
    let mut next_aligned = groups.next_group(random)?;
    let mut counts = Counts::default();
    let program = ctx.program_id.filter(|_| opts.add_pg_tag_to_reads);
    let set_program = |record: &mut RawRecord| -> Result<()> {
        match program {
            Some(id) => set_tag(
                record,
                *b"PG",
                Some(TagValue::String(id.as_bytes().to_vec())),
            ),
            None => Ok(()),
        }
    };
    let include = opts.include_secondary;
    while let Some(mut record) = read(ubam)? {
        set_program(&mut record)?;
        let mate = if record.flags() & PAIRED != 0 {
            let mut mate = read(ubam)?.ok_or_else(|| {
                Error::Metric(format!(
                    "UNMAPPED_BAM ends after the paired record {}: its mate is missing \
                     (Picard: NoSuchElementException)",
                    name_text(&record)
                ))
            })?;
            set_program(&mut mate)?;
            check_pair(&record, &mate)?;
            Some(mate)
        } else {
            None
        };
        let matched = next_aligned
            .as_ref()
            .is_some_and(|hits| group_name(hits) == record.name());
        if !matched {
            if let Some(hits) = &next_aligned
                && record.name() > group_name(hits)
            {
                return Err(Error::Metric(format!(
                    "Aligned record iterator ({}) is behind the unmapped reads ({})",
                    String::from_utf8_lossy(group_name(hits)),
                    name_text(&record)
                )));
            }
            if !opts.aligned_reads_only {
                sink(record)?;
                counts.unmapped += 1;
                if let Some(mate) = mate {
                    sink(mate)?;
                    counts.unmapped += 1;
                }
            }
            continue;
        }
        let hits = next_aligned.take().expect("matched a group");
        let contaminant = opts.unmap_contaminant_reads && transfer.is_contaminant(&hits);
        match mate {
            Some(mate) => {
                let merged = Merge {
                    hits: &hits,
                    contaminant,
                    include,
                };
                merged.pair(&record, &mate, transfer, &mut counts, sink)?
            }
            None => {
                let sam = |r: &RawRecord| sam_line(r, ctx.references);
                for i in 0..hits.num_hits() {
                    let aligned = fragment(&hits, i, &sam)?;
                    let primary = !secondary_or_supplementary(aligned);
                    let mut out = record.clone();
                    transfer.fragment(&mut out, aligned, contaminant)?;
                    let unmapped = out.flags() & UNMAPPED != 0;
                    if !unmapped || primary {
                        add(sink, include, out)?;
                    }
                    count(&mut counts, unmapped);
                }
                for supplemental in &hits.supplemental_first {
                    let mut out = record.clone();
                    transfer.supplemental(&mut out, supplemental, None, contaminant)?;
                    if out.flags() & UNMAPPED == 0 {
                        add(sink, include, out)?;
                        counts.aligned += 1;
                    } else {
                        counts.unmapped += 1;
                    }
                }
            }
        }
        next_aligned = groups.next_group(random)?;
    }
    if let Some(left) = groups.next.as_ref() {
        return Err(Error::Metric(format!(
            "Reads remaining on alignment iterator: {}!",
            String::from_utf8_lossy(group_name(left))
        )));
    }
    Ok(counts)
}

fn count(counts: &mut Counts, unmapped: bool) {
    if unmapped {
        counts.unmapped += 1;
    } else {
        counts.aligned += 1;
    }
}

/// The four checks of a pair of unmapped records, in Picard's order.
fn check_pair(first: &RawRecord, second: &RawRecord) -> Result<()> {
    let error = |text: String| Err(Error::Metric(text));
    if first.name() != second.name() {
        return error(format!(
            "Second read from pair not found in unmapped bam: {}, {}",
            name_text(first),
            name_text(second)
        ));
    }
    if first.flags() & FIRST == 0 {
        return error(format!(
            "First record in unmapped bam is not first of pair: {}",
            name_text(first)
        ));
    }
    if second.flags() & PAIRED == 0 {
        return error(format!(
            "Second record in unmapped bam is not marked as paired: {}",
            name_text(second)
        ));
    }
    if second.flags() & SECOND == 0 {
        return error(format!(
            "Second record in unmapped bam is not second of pair: {}",
            name_text(second)
        ));
    }
    Ok(())
}

/// `addIfNotFiltered`: a secondary record is dropped without
/// `INCLUDE_SECONDARY_ALIGNMENTS`.
fn add(
    sink: &mut dyn FnMut(RawRecord) -> Result<()>,
    include_secondary: bool,
    record: RawRecord,
) -> Result<()> {
    if include_secondary || record.flags() & SECONDARY == 0 {
        sink(record)?;
    }
    Ok(())
}

/// The hits of one read name being merged.
struct Merge<'h> {
    hits: &'h HitsForInsert,
    contaminant: bool,
    include: bool,
}

impl Merge<'_> {
    /// One paired read and its hits: each hit's two records (an end that
    /// stays unmapped only for a primary hit), then the supplementary
    /// records of read 1 and of read 2, each given the other end's primary
    /// as its mate.
    fn pair(
        &self,
        first: &RawRecord,
        second: &RawRecord,
        transfer: &mut dyn Transfer,
        counts: &mut Counts,
        sink: &mut dyn FnMut(RawRecord) -> Result<()>,
    ) -> Result<()> {
        let hits = self.hits;
        let mut primaries: (Option<RawRecord>, Option<RawRecord>) = (None, None);
        for i in 0..hits.num_hits() {
            let (first_aligned, second_aligned) = (hits.first_of_pair(i), hits.second_of_pair(i));
            let primary = [first_aligned, second_aligned]
                .into_iter()
                .flatten()
                .any(|r| !secondary_or_supplementary(r));
            let (mut one, mut two) = (first.clone(), second.clone());
            transfer.pair(
                &mut one,
                &mut two,
                first_aligned,
                second_aligned,
                self.contaminant,
            )?;
            if primary {
                primaries = (Some(one.clone()), Some(two.clone()));
            }
            for out in [one, two] {
                let unmapped = out.flags() & UNMAPPED != 0;
                if !unmapped || primary {
                    add(sink, self.include, out)?;
                    count(counts, unmapped);
                }
            }
        }
        for (source, list, mate) in [
            (first, &hits.supplemental_first, &primaries.1),
            (second, &hits.supplemental_second, &primaries.0),
        ] {
            for supplemental in list {
                let mut out = source.clone();
                transfer.supplemental(&mut out, supplemental, mate.as_ref(), self.contaminant)?;
                if out.flags() & UNMAPPED == 0 {
                    add(sink, self.include, out)?;
                    counts.aligned += 1;
                } else {
                    counts.unmapped += 1;
                }
            }
        }
        Ok(())
    }
}
