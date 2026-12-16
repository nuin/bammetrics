//! Where the merged records go (`AbstractAlignmentMerger.Sink`). A
//! coordinate `SORT_ORDER` puts every record into a stable sort and writes
//! the file after the walk, so a failed walk leaves no file. Any other
//! order writes each record as the walk hands it on, through htsjdk's
//! presorted writer: `queryname` checks the names, `duplicate` the
//! duplicate order, `unsorted` and `unknown` nothing.

use std::path::Path;

use noodles::sam;

use super::hits::UNMAPPED;
use super::options::Options;
use super::walk::sam_line;
use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::header_merge::SortOrder;
use crate::record_edit::{self, Mode, Out, Reorder};
use crate::sam_order::{DuplicateKey, Libraries, Order};
use crate::sam_sort::{Limits, RecordSorter};
use crate::spill::TempDir;

/// The options of the file written, in `record_edit`'s terms.
pub(crate) fn writer_options(opts: &Options) -> record_edit::Options {
    let mut reads = opts.aligned_files();
    reads.extend(
        crate::indexed_fasta::files_read(&opts.reference)
            .into_iter()
            .filter(|path| path.exists()),
    );
    record_edit::Options {
        input: opts.unmapped_bam.clone(),
        output: opts.output.clone(),
        reference: Some(opts.reference.clone()),
        reads,
        compression_level: opts.compression_level,
        create_index: opts.create_index,
        create_md5: opts.create_md5,
        threads: opts.threads,
        stringency: opts.stringency,
        mode: Mode::Rewrite,
        reorder: Reorder::default(),
    }
}

/// htsjdk's presorted check of a `duplicate` writer
/// (`SAMRecordDuplicateComparator.fileOrderCompare`). The message holds
/// the SAM line of the offending record in both brackets, as Picard 3.5.0
/// prints it.
pub(crate) struct DuplicateOrder {
    libraries: Libraries,
    previous: Option<DuplicateKey<'static>>,
    references: Vec<Vec<u8>>,
    file: String,
}

impl DuplicateOrder {
    fn new(header: &sam::Header, output: &Path) -> Self {
        let absolute = std::path::absolute(output).unwrap_or_else(|_| output.to_path_buf());
        Self {
            libraries: Libraries::new(header),
            previous: None,
            references: header
                .reference_sequences()
                .keys()
                .map(|name| name.to_vec())
                .collect(),
            file: format!("file://{}", absolute.display()),
        }
    }

    fn check(&mut self, record: &RawRecord) -> Result<()> {
        let key = DuplicateKey::of(record, &self.libraries)?.into_owned();
        if let Some(previous) = &self.previous
            && previous.file_order(&key).is_gt()
        {
            let line = sam_line(record, &self.references);
            return Err(Error::Metric(format!(
                "Alignments added out of order in SAMFileWriterImpl.addAlignment for {}. Sort \
                 order is duplicate. Offending records are at [{line}] and [{line}]",
                self.file
            )));
        }
        self.previous = Some(key);
        Ok(())
    }
}

/// The records of a run on their way to `OUTPUT`.
pub(crate) enum Sink<'d> {
    /// `SORT_ORDER=coordinate`: sorted after the walk.
    Sorted(RecordSorter<'d>),
    /// Any other order: written as the walk hands them on.
    Presorted(Box<Out>, Option<DuplicateOrder>),
}

impl<'d> Sink<'d> {
    /// The sink of `header` (whose `SO` is the order asked). A presorted
    /// sink opens `OUTPUT` here, under its temporary name.
    pub(crate) fn new(opts: &Options, header: &sam::Header, temp: &'d TempDir) -> Result<Self> {
        if opts.sort_order == SortOrder::Coordinate {
            let limits = Limits {
                records: opts.max_records_in_ram,
                bytes: usize::MAX,
                threads: opts.threads,
            };
            return Ok(Self::Sorted(RecordSorter::new(
                Order::Coordinate,
                header,
                temp,
                limits,
            )));
        }
        let out = Out::create(&writer_options(opts), header)?;
        let duplicate = (opts.sort_order == SortOrder::Duplicate)
            .then(|| DuplicateOrder::new(header, &opts.output));
        Ok(Self::Presorted(Box::new(out), duplicate))
    }

    pub(crate) fn add(&mut self, mut record: RawRecord, references: usize) -> Result<()> {
        match self {
            Self::Sorted(sorter) => sorter.push(record),
            Self::Presorted(out, duplicate) => {
                record_edit::check_reference_ids(&record, references)?;
                if let Some(order) = duplicate {
                    order.check(&record)?;
                }
                out.write(&mut record, Mode::Rewrite)
            }
        }
    }

    /// Write what the sort holds, `fix` called on each mapped record first
    /// (NM, MD and UQ), then close the file and its companions.
    pub(crate) fn finish(
        self,
        header: &sam::Header,
        opts: &Options,
        fix: &mut dyn FnMut(&mut RawRecord) -> Result<()>,
    ) -> Result<()> {
        let writer = writer_options(opts);
        match self {
            Self::Sorted(sorter) => {
                let (mut sorted, _) = sorter.finish()?;
                let mut out = Out::create(&writer, header)?;
                let references = header.reference_sequences().len();
                while let Some(mut record) = sorted.next_record()? {
                    if record.flags() & UNMAPPED == 0 {
                        fix(&mut record)?;
                    }
                    record_edit::check_reference_ids(&record, references)?;
                    out.write(&mut record, Mode::Rewrite)?;
                }
                out.finish(header, &writer)
            }
            Self::Presorted(out, _) => out.finish(header, &writer),
        }
    }
}
