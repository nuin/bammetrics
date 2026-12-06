//! The record sources of `MergeBamAlignment`: one opened file, several
//! `ALIGNED_BAM`s merged in query-name order, the two ends of
//! `READ1_ALIGNED_BAM` and `READ2_ALIGNED_BAM` interleaved by name, and
//! the aligned records sorted for the retry.

use std::cmp::Ordering;
use std::io::Read;
use std::path::Path;

use noodles::sam;

use super::hits::{FIRST, PAIRED, SECOND};
use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::header_merge::{Merger, RecordSource};
use crate::pass;
use crate::record_edit::{Mode, Restore};
use crate::sam_sort::SortedRecords;

/// The records of one opened file, `MD` and `NM` of a CRAM rebuilt as
/// htsjdk decodes them.
pub(crate) struct StreamSource<'a> {
    path: &'a Path,
    cram: bool,
    reader: &'a mut (dyn Read + 'static),
    restore: Restore,
}

impl<'a> StreamSource<'a> {
    pub(crate) fn new(
        path: &'a Path,
        header: &sam::Header,
        reader: &'a mut (dyn Read + 'static),
        cram: bool,
        reference: &Path,
    ) -> Result<Self> {
        Ok(Self {
            path,
            cram,
            reader,
            restore: Restore::new(cram, Mode::Rewrite, Some(reference), header)?,
        })
    }
}

impl RecordSource for StreamSource<'_> {
    fn next_record(&mut self, record: &mut RawRecord) -> Result<bool> {
        let more = record
            .read_from(self.reader)
            .map_err(|e| pass::read_error(self.path, self.cram, e))?;
        if more {
            self.restore.apply(record)?;
        }
        Ok(more)
    }
}

/// An input of a [`Merger`] that holds no record: the positions of the
/// other end's files in the merged header of separate ends.
pub(crate) struct Empty;

impl RecordSource for Empty {
    fn next_record(&mut self, _: &mut RawRecord) -> Result<bool> {
        Ok(false)
    }
}

/// A [`Merger`] as one source.
pub(crate) struct Merged<'a>(pub(crate) Merger<'a>);

impl RecordSource for Merged<'_> {
    fn next_record(&mut self, record: &mut RawRecord) -> Result<bool> {
        self.0.next(record)
    }
}

/// The records of a finished sort.
pub(crate) struct Sorted<'d>(pub(crate) SortedRecords<'d>);

impl RecordSource for Sorted<'_> {
    fn next_record(&mut self, record: &mut RawRecord) -> Result<bool> {
        match self.0.next_record()? {
            Some(next) => {
                *record = next;
                Ok(true)
            }
            None => Ok(false),
        }
    }
}

/// A source with one record read ahead (`PeekableIterator`).
struct Peeked<'a> {
    source: Box<dyn RecordSource + 'a>,
    head: Option<RawRecord>,
}

impl<'a> Peeked<'a> {
    fn new(mut source: Box<dyn RecordSource + 'a>) -> Result<Self> {
        let head = read(source.as_mut())?;
        Ok(Self { source, head })
    }

    fn take(&mut self) -> Result<Option<RawRecord>> {
        let next = read(self.source.as_mut())?;
        Ok(std::mem::replace(&mut self.head, next))
    }
}

fn read(source: &mut dyn RecordSource) -> Result<Option<RawRecord>> {
    let mut record = RawRecord::default();
    Ok(source.next_record(&mut record)?.then_some(record))
}

/// `SeparateEndAlignmentIterator`: the read 1 and read 2 records, each
/// name without a trailing `/1` or `/2`, taken by `String.compareTo` of
/// the names, read 1 first on a tie, each flagged paired and first or
/// second by its stream.
pub(crate) struct SeparateEnds<'a> {
    read1: Peeked<'a>,
    read2: Peeked<'a>,
}

impl<'a> SeparateEnds<'a> {
    pub(crate) fn new(
        read1: Box<dyn RecordSource + 'a>,
        read2: Box<dyn RecordSource + 'a>,
    ) -> Result<Self> {
        Ok(Self {
            read1: Peeked::new(Box::new(Trimmed(read1, b"/1")))?,
            read2: Peeked::new(Box::new(Trimmed(read2, b"/2")))?,
        })
    }
}

impl RecordSource for SeparateEnds<'_> {
    fn next_record(&mut self, record: &mut RawRecord) -> Result<bool> {
        let first = match (&self.read1.head, &self.read2.head) {
            (None, None) => return Ok(false),
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (Some(a), Some(b)) => a.name().cmp(b.name()) != Ordering::Greater,
        };
        let taken = if first {
            self.read1.take()?
        } else {
            self.read2.take()?
        };
        *record = taken.expect("the head was there");
        let end = if first { FIRST } else { SECOND };
        record.set_flags((record.flags() & !(FIRST | SECOND)) | PAIRED | end);
        Ok(true)
    }
}

/// `SuffixTrimingSamRecordIterator`.
struct Trimmed<'a>(Box<dyn RecordSource + 'a>, &'static [u8]);

impl RecordSource for Trimmed<'_> {
    fn next_record(&mut self, record: &mut RawRecord) -> Result<bool> {
        if !self.0.next_record(record)? {
            return Ok(false);
        }
        if let Some(name) = record.name().strip_suffix(self.1) {
            let name = name.to_vec();
            record.set_name(&name).map_err(Error::Record)?;
        }
        Ok(true)
    }
}

/// `SAMSequenceDictionary.assertSameDictionary`: each sequence of `other`
/// the same as the one at its index in `first` (name, length, `M5`), and
/// as many. Picard throws an `AssertionError`.
pub(crate) fn assert_same_dictionary(
    first: &sam::Header,
    other: &sam::Header,
    path: &Path,
) -> Result<()> {
    let (a, b) = (first.reference_sequences(), other.reference_sequences());
    let mismatch = |what: String| {
        Error::Metric(format!(
            "ALIGNED_BAM {}: SAM dictionaries are not the same: {what}.",
            path.display()
        ))
    };
    for (i, (name, map)) in a.iter().enumerate() {
        let Some((other_name, other_map)) = b.get_index(i) else {
            return Err(mismatch(format!(
                "{} is present in only one dictionary",
                String::from_utf8_lossy(name)
            )));
        };
        if !crate::header_merge::same_sequence(name, map, other_name, other_map)? {
            return Err(mismatch(format!(
                "{} was found when {} was expected",
                String::from_utf8_lossy(other_name),
                String::from_utf8_lossy(name)
            )));
        }
    }
    if let Some((name, _)) = b.get_index(a.len()) {
        return Err(mismatch(format!(
            "{} is present in only one dictionary",
            String::from_utf8_lossy(name)
        )));
    }
    Ok(())
}
