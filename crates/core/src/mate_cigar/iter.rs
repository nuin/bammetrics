//! `MarkDuplicatesWithMateCigarIterator` as a push engine: each record of
//! the input goes in through [`Marker::push`], and the records that have a
//! result come out in input order at the points the iterator's `flush()`
//! would hand them out, so every check runs after the same input.

use std::borrow::Cow;

use noodles::sam;

use super::buffer::Buffer;
use super::ends::EndMc;
use super::queue::MarkQueue;
use super::{Counts, EngineOptions};
use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::mark_duplicates::Scoring;
use crate::mark_duplicates::build::{ReadGroups, TagCache, mate_cigar, string_tag};
use crate::optical::OpticalDuplicateFinder;
use crate::sam_order::CoordinateKey;
use crate::spill::TempDir;

const DUPLICATE: u16 = 0x400;

pub struct Marker<'t> {
    opts: EngineOptions,
    finder: OpticalDuplicateFinder,
    groups: ReadGroups,
    /// The header's reference names, for a record's SAM text.
    references: Vec<Vec<u8>>,
    queue: MarkQueue,
    buffer: Buffer<'t>,
    counts: Counts,
    tags: TagCache,
    /// `referenceIndex`: the contig being read; the dictionary size after
    /// the input or at the unmapped tail.
    reference_index: i32,
    /// `toMarkQueueMinimumDistance`.
    distance: i32,
    /// `foundUnmappedEOFReads`.
    tail: bool,
    /// File order of the last record handed out.
    previous: Option<(i32, i32)>,
}

impl<'t> Marker<'t> {
    /// The engine for an input with `header`, its coordinate order checked
    /// by the caller. Every `@RG` library gets a row. Held records spill to
    /// `temp`.
    pub fn new(header: &sam::Header, opts: EngineOptions, temp: &'t TempDir) -> Result<Self> {
        if opts.scoring == Scoring::SumOfBaseQualities {
            return Err(Error::Metric(
                "SUM_OF_BASE_QUALITIES not supported as this may cause inconsistencies across \
                 ends in a pair.  Please use a different scoring strategy."
                    .to_owned(),
            ));
        }
        let Ok(block_size) = usize::try_from(opts.block_size) else {
            return Err(Error::Metric(
                "maxRecordsInRamQueue must be >= 0".to_owned(),
            ));
        };
        let groups = ReadGroups::new(header);
        let mut counts = Counts::default();
        for (id, _) in header.read_groups() {
            let library = groups.library(Some(id.as_ref())).to_owned();
            counts.row(&library);
        }
        Ok(Self {
            finder: OpticalDuplicateFinder {
                parser: opts.read_name.clone(),
                pixel_distance: opts.optical_pixel_distance,
                max_set_size: opts.max_optical_set_size,
            },
            groups,
            references: header
                .reference_sequences()
                .keys()
                .map(|name| name.to_vec())
                .collect(),
            queue: MarkQueue::new(),
            buffer: Buffer::new(temp, block_size, opts.ram),
            counts,
            tags: TagCache::default(),
            reference_index: 0,
            distance: opts.minimum_distance,
            tail: false,
            previous: None,
            opts,
        })
    }

    /// Records held, waiting for a result.
    pub fn held(&self) -> u64 {
        self.buffer.len()
    }

    /// One input record; the records ready for output are appended to
    /// `out` with the duplicate flag set to their result.
    pub fn push(&mut self, mut record: RawRecord, out: &mut Vec<RawRecord>) -> Result<()> {
        let flags = record.flags() & !DUPLICATE;
        record.set_flags(flags);
        self.tags.load(&record)?;
        let paired = flags & 0x1 != 0;
        let mate_mapped = flags & 0x8 == 0;
        let unmapped = flags & 0x4 != 0;
        let secondary = flags & 0x900 != 0;
        let no_mate_cigar = paired && mate_mapped && mate_cigar(&record, &self.tags)?.is_none();
        let library = self.library()?;
        if no_mate_cigar {
            let row = self.counts.row(&library);
            if secondary {
                row.secondary_or_supplementary_rds += 1;
            } else if unmapped {
                row.unmapped_reads += 1;
            } else {
                row.read_pairs_examined += 1;
            }
            if !self.opts.skip_pairs_with_no_mate_cigar {
                return Err(Error::Metric(format!(
                    "Read {} was mapped and had a mapped mate, but no mate cigar (\"MC\") tag.",
                    String::from_utf8_lossy(record.name())
                )));
            }
            let ordinal = self.buffer_record(record)?;
            self.buffer.set_result(ordinal, false)?;
            self.counts.no_mate_cigar += 1;
            return Ok(());
        }
        let mut end = None;
        let mut polled = false;
        if unmapped {
            if record.reference_id() == -1 {
                return self.tail_record(record, &library, out);
            }
            if !secondary {
                self.counts.row(&library).unmapped_reads += 1;
            }
        } else {
            if self.distance == -1 {
                self.distance =
                    (2 * record.sequence_length() as i64).clamp(100, i64::from(i32::MAX)) as i32;
            }
            let library_id = self.counts.library_id(&library);
            let current = EndMc::of(
                &record,
                &self.tags,
                self.buffer.next_ordinal(),
                library_id,
                &self.groups,
                &self.opts.read_name,
                self.opts.scoring,
            )?;
            self.check_window(&current)?;
            polled = self.poll(false, Some(&current))?;
            end = Some(current);
        }
        let ordinal = self.buffer_record(record)?;
        self.counts.row(&library);
        match end {
            Some(end) if !secondary => {
                let row = self.counts.row(&library);
                if !paired || !mate_mapped {
                    row.unpaired_reads_examined += 1;
                } else {
                    row.read_pairs_examined += 1;
                }
                let buffer = &mut self.buffer;
                self.queue
                    .add(end, &mut |o, d| buffer.set_result(o, d), &mut self.counts)?;
            }
            _ => {
                self.buffer.set_result(ordinal, false)?;
                if secondary {
                    self.counts.row(&library).secondary_or_supplementary_rds += 1;
                }
            }
        }
        if polled {
            self.drain(out)?;
        }
        Ok(())
    }

    /// The end of the input: every end leaves the queue and every record
    /// the buffer.
    pub fn finish(&mut self, out: &mut Vec<RawRecord>) -> Result<()> {
        self.poll(true, None)?;
        self.reference_index = self.references.len() as i32;
        self.drain(out)?;
        match self.buffer.head() {
            None => Ok(()),
            Some(head) => Err(Error::Metric(format!(
                "Read {} was never resolved as a duplicate or not: its other end never reached \
                 the mark queue",
                String::from_utf8_lossy(head.name())
            ))),
        }
    }

    /// The counts, with the optical total.
    pub fn counts(mut self) -> Counts {
        self.take_counts()
    }

    /// The counts, with the optical total, leaving empty ones behind: for
    /// a caller that holds the engine by reference (a chain step).
    pub fn take_counts(&mut self) -> Counts {
        let mut counts = std::mem::take(&mut self.counts);
        counts.optical_clusters = counts.optical_by_library.values().sum::<f64>() as u64;
        counts
    }

    /// Records written to spill files so far.
    pub fn spilled(&self) -> u64 {
        self.buffer.spilled()
    }

    /// `LibraryIdGenerator.getLibraryName` of the loaded record.
    fn library(&self) -> Result<String> {
        let rg = string_tag(&self.tags, *b"RG")?;
        Ok(self.groups.library(rg).to_owned())
    }

    /// An unmapped record without a reference: the unmapped tail. The first
    /// one empties the queue and the buffer; each leaves unbuffered.
    fn tail_record(
        &mut self,
        record: RawRecord,
        library: &str,
        out: &mut Vec<RawRecord>,
    ) -> Result<()> {
        if !self.tail {
            self.tail = true;
            self.reference_index = self.references.len() as i32;
            self.poll(true, None)?;
            self.drain(out)?;
        }
        if record.flags() & 0x900 == 0 {
            self.counts.row(library).unmapped_reads += 1;
        }
        if !self.buffer.is_empty() {
            return Err(Error::Metric(
                "Encountered unmapped reads at the end of the file, but the alignment start \
                 buffer was not empty."
                    .to_owned(),
            ));
        }
        self.emit(record, out)
    }

    /// `addRecordToTheOutputBuffer`: a later reference empties the queue.
    fn buffer_record(&mut self, record: RawRecord) -> Result<u64> {
        let reference = record.reference_id();
        if reference < self.reference_index {
            return Err(Error::Metric(format!(
                "Records out of order: {reference} < {}",
                self.reference_index
            )));
        }
        if self.reference_index < reference {
            self.poll(true, None)?;
            self.reference_index = reference;
        }
        self.buffer.push(record)
    }

    /// `tryPollingTheToMarkQueue`: true when an end left the queue.
    fn poll(&mut self, flush: bool, current: Option<&EndMc>) -> Result<bool> {
        if self.queue.is_empty() {
            return Ok(false);
        }
        if self.buffer.is_empty() {
            return Err(Error::Metric(
                "0 < toMarkQueue && outputBuffer.isEmpty()".to_owned(),
            ));
        }
        let mut polled = false;
        while let Some(head) = self.queue.peek() {
            let go = match current {
                _ if flush => true,
                None => true,
                Some(current) => {
                    self.reference_index != current.ref1
                        || i64::from(self.distance)
                            < i64::from(current.coord1) - i64::from(head.coord1)
                }
            };
            if !go {
                break;
            }
            let buffer = &mut self.buffer;
            let Some(mut next) = self
                .queue
                .poll(&mut |o, d| buffer.set_result(o, d), &mut self.counts)?
            else {
                break;
            };
            polled = true;
            if next.in_locations() && next.first_of_pair {
                let set = next.locations.take().ok_or_else(|| {
                    Error::Metric("Already called getReadEndSetForOpticalDuplicates".to_owned())
                })?;
                if !set.is_empty() {
                    crate::mark_duplicates::optical_sets::track_optical_duplicates(
                        &set.read_ends(),
                        None,
                        &self.finder,
                        &mut self.counts.optical_by_library,
                        &mut self.counts.sets,
                    )?;
                }
            }
        }
        Ok(polled)
    }

    /// `checkForMinimumDistanceFailure` against the queue's head.
    fn check_window(&mut self, current: &EndMc) -> Result<()> {
        let Some(other) = self.queue.peek() else {
            return Ok(());
        };
        let gap = i64::from(other.coord1) - i64::from(current.coord1);
        if other.ref1 != current.ref1 || i64::from(self.distance) > gap {
            return Ok(());
        }
        let (ordinal, skip) = (other.ordinal, other.has_skip);
        let distance = self.distance;
        let sam = self.sam_text(ordinal)?;
        let needed = gap - 1;
        Err(Error::Metric(if skip {
            format!(
                "Found a samRecordWithOrdinal with sufficiently large code length that we may \
                 have\n missed including it in an early duplicate marking iteration.  Alignment \
                 contains skipped reference bases (N's). If this is an\n RNAseq aligned bam, \
                 please use MarkDuplicates instead, as this tool does not work well with spliced \
                 reads.\n Minimum distance set to {distance} but {needed} would be required.\n\
                 Record was: {sam}"
            )
        } else {
            format!(
                "Found a samRecordWithOrdinal with sufficiently large clipping that we may \
                 have\n missed including it in an early duplicate marking iteration.  Please \
                 increase the minimum distance to at least {needed}bp\nto ensure it is \
                 considered (was {distance}).\nRecord was: {sam}"
            )
        }))
    }

    /// The SAM line of the held record at `ordinal`, without its line end.
    fn sam_text(&mut self, ordinal: u64) -> Result<String> {
        let Some(mut record) = self.buffer.record(ordinal)? else {
            return Ok(String::new());
        };
        // htsjdk prints the record as it decoded it: the tags in its order.
        let tags = record.tags().map_err(Error::Record)?;
        record.set_tags(&tags).map_err(Error::Record)?;
        let mut line = Vec::new();
        crate::sam_text::write_record(&mut line, &record, &self.references)?;
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        Ok(String::from_utf8_lossy(&line).into_owned())
    }

    /// `flush()` until no head has a result.
    fn drain(&mut self, out: &mut Vec<RawRecord>) -> Result<()> {
        while let Some((mut record, duplicate)) = self.buffer.pop_ready()? {
            let flags = record.flags();
            record.set_flags(if duplicate {
                flags | DUPLICATE
            } else {
                flags & !DUPLICATE
            });
            if duplicate && self.opts.remove_duplicates {
                continue;
            }
            self.emit(record, out)?;
        }
        Ok(())
    }

    /// Hand a record out after the iterator's file-order check.
    fn emit(&mut self, record: RawRecord, out: &mut Vec<RawRecord>) -> Result<()> {
        let at = (record.reference_id(), record.alignment_start());
        if let Some(previous) = self.previous
            && file_key(previous).file_order(&file_key(at)).is_gt()
        {
            return Err(Error::Metric(
                "Records were not found coordinate sort order".to_owned(),
            ));
        }
        self.previous = Some(at);
        out.push(record);
        Ok(())
    }
}

/// A [`CoordinateKey`] holding only what `fileOrderCompare` reads.
fn file_key((reference_id, start): (i32, i32)) -> CoordinateKey<'static> {
    CoordinateKey {
        reference_id,
        start,
        flags: 0,
        name: Cow::Borrowed(&[]),
        mapping_quality: 0,
        mate_reference_id: -1,
        mate_start: 0,
        template_length: 0,
    }
}
