//! `MergeBamAlignment`, mirroring Picard 3.5.0
//! (`picard.sam.MergeBamAlignment`, `SamAlignmentMerger`,
//! `AbstractAlignmentMerger`): the reads of an unmapped BAM get the
//! alignments of one or more aligned files, matched by read name.
//!
//! This module holds the options ([`Options`]), the inputs (one
//! `ALIGNED_BAM` as read, several merged in query-name order, or the two
//! ends of `READ1_ALIGNED_BAM` and `READ2_ALIGNED_BAM` interleaved by name,
//! `/1` and `/2` cut from the names), the output header
//! ([`merged_header`]), the grouping of the aligned records by name with
//! the choice of a primary hit ([`HitsForInsert`], [`pick_primary`]), the
//! record walk ([`walk`]) and where the records go (coordinate output is
//! sorted after the walk; any other order is written as walked). What each
//! merged record takes from its alignment is the [`Transfer`]'s work.
//!
//! An aligned input out of query-name order makes Picard sort the aligned
//! records and walk again ([`run_with`]): the order errors of the walk
//! (`is not queryname sorted`, `is behind the unmapped reads`, `Reads
//! remaining`) trigger one retry over the aligned records sorted by
//! `SAMRecordQueryNameComparator` in runs of 500,000 under `TMP_DIR`. The
//! one `java.util.Random(1)` of the primary strategy goes on from the
//! failed attempt. An unmapped BAM that is not a regular file cannot be
//! read twice, and the run fails with Picard's sentence and the first
//! error.
//!
//! The `.dict` beside `REFERENCE_SEQUENCE` gives the reference dictionary
//! the aligned one is merged with; its `.fai` must be there too (the
//! coordinate output reads contigs through [`crate::reference`]). Picard's
//! log lines are not printed. A failed run leaves no file.

use std::path::{Path, PathBuf};

use noodles::sam;

use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::header_merge::{HeaderMerger, MergeOrder, Merger, RecordSource, SortOrder};
use crate::java_random::JavaRandom;
use crate::metric::ToolOutput;
use crate::pass;
use crate::record_edit;
use crate::reference::Reference;
use crate::registry::{Invocation, Tool};
use crate::sam_order::Order;
use crate::sam_sort::{Limits, RecordSorter};
use crate::sam_text::Stringency;
use crate::spill::TempDir;

mod contaminant;
mod header;
mod hits;
mod inputs;
mod options;
mod overlap;
mod sink;
mod strategy;
mod transfer;
mod walk;

pub use header::{merge_dictionaries, merged_header};
pub use hits::HitsForInsert;
pub use options::{DEFAULT_RECORDS_IN_RAM, OPTIONS, Options, Strategy, UnmappingStrategy};
pub use strategy::pick_primary;
pub use transfer::{PicardTransfer, fix_nm_md_uq, make_read_unmapped};
pub use walk::{Context, Counts, walk};

use inputs::{Empty, Merged, SeparateEnds, Sorted, StreamSource, assert_same_dictionary};
use sink::Sink;

pub const TOOL: Tool = Tool {
    name: "MergeBamAlignment",
    summary: "no rows; OUTPUT gets the reads of UNMAPPED_BAM with the alignments of ALIGNED_BAM \
              (or READ1_ALIGNED_BAM and READ2_ALIGNED_BAM) matched by read name, the uBAM's \
              tags and read groups kept, adapters clipped from XT, overlapping mates clipped, \
              mate fields set, and NM, MD and UQ recomputed on coordinate output: a BAM, SAM \
              text for a name ending in .sam, or a CRAM for one ending in .cram.",
    options: OPTIONS,
    run: run_tool,
    collector: None,
    status: None,
};

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let mut transfer = PicardTransfer::new(&opts);
    run_with(&opts, &mut transfer)?;
    Ok(ToolOutput::NONE)
}

/// What one merged record takes from its alignment: Picard's
/// `transferAlignmentInfoToFragment` and `transferAlignmentInfoToPairedRead`.
/// The walk decides which records are merged, cloned, written and counted.
pub trait Transfer {
    /// Called once per walk, before the first record: the output header
    /// and the header of the aligned records.
    fn start(&mut self, merged: &sam::Header, aligned: &sam::Header) -> Result<()> {
        let _ = (merged, aligned);
        Ok(())
    }

    /// `UNMAP_CONTAMINANT_READS`: whether the template of `hits` is a
    /// contaminant, judged on its earliest primary hit.
    fn is_contaminant(&self, hits: &HitsForInsert) -> bool;

    /// An unpaired read and one hit.
    fn fragment(
        &mut self,
        unaligned: &mut RawRecord,
        aligned: &RawRecord,
        contaminant: bool,
    ) -> Result<()>;

    /// Both reads of a pair and one hit; an end without an alignment stays
    /// as it was read.
    fn pair(
        &mut self,
        first: &mut RawRecord,
        second: &mut RawRecord,
        first_aligned: Option<&RawRecord>,
        second_aligned: Option<&RawRecord>,
        contaminant: bool,
    ) -> Result<()>;

    /// A supplementary alignment of one read, with the other end's primary
    /// output record as its mate when there is one.
    fn supplemental(
        &mut self,
        out: &mut RawRecord,
        aligned: &RawRecord,
        mate_primary: Option<&RawRecord>,
        contaminant: bool,
    ) -> Result<()>;

    /// A mapped record of coordinate output, just before it is written
    /// (`fixNmMdAndUq`). Nothing by default.
    fn fix_mapped(&mut self, record: &mut RawRecord) -> Result<()> {
        let _ = record;
        Ok(())
    }
}

/// Picard's sentence when the walk must be retried and the unmapped BAM
/// cannot be read again.
const NOT_REGULAR: &str = "Input is not regular file, cannot sort and restart. Please queryname \
                           sort the input prior to piping it in.";

/// The `.dict` beside `reference`, Picard's sentence without one.
fn reference_dictionary(reference: &Path) -> Result<PathBuf> {
    let missing = || {
        let absolute = std::path::absolute(reference).unwrap_or_else(|_| reference.to_path_buf());
        Error::Reference {
            path: reference.to_path_buf(),
            message: format!(
                "Could not find dictionary next to reference file file://{}",
                absolute.display()
            ),
        }
    };
    crate::indexed_fasta::dictionary_path(reference)
        .ok()
        .flatten()
        .ok_or_else(missing)
}

/// Run the merge with `transfer`: the checks before any file, the walk,
/// the retry of an unsorted aligned input, and the output.
pub fn run_with(opts: &Options, transfer: &mut dyn Transfer) -> Result<Counts> {
    record_edit::check_output(&sink::writer_options(opts))?;
    let dictionary = reference_dictionary(&opts.reference)?;
    Reference::open_unchecked(&opts.reference)?;
    let reference_dict = pass::read_header_at(&dictionary, Stringency::Silent)?;
    let temp = TempDir::new(opts.tmp_dir.as_deref(), "merge-bam-alignment");
    let mut random = JavaRandom::new(1);
    match attempt(opts, &reference_dict, &temp, false, &mut random, transfer) {
        Err(first) if walk::retryable(&first) => {
            let regular = std::fs::metadata(&opts.unmapped_bam).is_ok_and(|meta| meta.is_file());
            if !regular {
                return Err(Error::Metric(format!("{NOT_REGULAR} {first}")));
            }
            attempt(opts, &reference_dict, &temp, true, &mut random, transfer)
        }
        other => other,
    }
}

/// The aligned records as one source, the headers the program record is
/// looked for in, and the header of the records.
type Aligned<'a> = (Box<dyn RecordSource + 'a>, Vec<sam::Header>, sam::Header);

/// The aligned records of `streams` (one per file of `files`).
fn aligned_source<'a>(
    opts: &Options,
    files: &'a [PathBuf],
    streams: Vec<crate::mark_duplicates::inputs::Stream<'a>>,
) -> Result<Aligned<'a>> {
    let headers: Vec<sam::Header> = streams.iter().map(|s| s.0.clone()).collect();
    let reference = opts.reference.as_path();
    if !opts.separate_ends() {
        for (header, path) in headers.iter().zip(files).skip(1) {
            assert_same_dictionary(&headers[0], header, path)?;
        }
        let merged = HeaderMerger::merge_with(&headers, SortOrder::Queryname, false)?;
        let header = merged.header.clone();
        let mut sources: Vec<Box<dyn RecordSource + 'a>> = Vec::new();
        for ((stream_header, reader, cram), path) in streams.into_iter().zip(files) {
            sources.push(Box::new(StreamSource::new(
                path,
                &stream_header,
                reader,
                cram,
                reference,
            )?));
        }
        let merger = Merger::from_sources(sources, merged, MergeOrder::Queryname)?;
        return Ok((Box::new(Merged(merger)), headers, header));
    }
    let ends = opts.read1_aligned.len();
    let first = HeaderMerger::merge_with(&headers, SortOrder::Coordinate, false)?;
    let second = HeaderMerger::merge_with(&headers, SortOrder::Coordinate, false)?;
    let header = first.header.clone();
    let mut read1: Vec<Box<dyn RecordSource + 'a>> = Vec::new();
    let mut read2: Vec<Box<dyn RecordSource + 'a>> = Vec::new();
    for (i, ((stream_header, reader, cram), path)) in streams.into_iter().zip(files).enumerate() {
        let source = Box::new(StreamSource::new(
            path,
            &stream_header,
            reader,
            cram,
            reference,
        )?);
        if i < ends {
            read1.push(source);
            read2.push(Box::new(Empty));
        } else {
            read1.push(Box::new(Empty));
            read2.push(source);
        }
    }
    let read1 = Merger::from_sources(read1, first, MergeOrder::Coordinate)?;
    let read2 = Merger::from_sources(read2, second, MergeOrder::Coordinate)?;
    let source = SeparateEnds::new(Box::new(Merged(read1)), Box::new(Merged(read2)))?;
    Ok((Box::new(source), vec![header.clone()], header))
}

/// One walk over freshly opened inputs; `forced` sorts the aligned records
/// by query name first.
fn attempt(
    opts: &Options,
    reference_dict: &sam::Header,
    temp: &TempDir,
    forced: bool,
    random: &mut JavaRandom,
    transfer: &mut dyn Transfer,
) -> Result<Counts> {
    let reference = opts.reference.as_path();
    let files = opts.aligned_files();
    pass::with_record_stream_at(
        &opts.unmapped_bam,
        Some(reference),
        opts.threads,
        opts.stringency,
        |ubam_header, ubam_reader, ubam_cram| {
            let mut ubam = StreamSource::new(
                &opts.unmapped_bam,
                ubam_header,
                ubam_reader,
                ubam_cram,
                reference,
            )?;
            crate::mark_duplicates::inputs::open_all(
                &files,
                Some(reference),
                opts.threads,
                opts.stringency,
                |streams| {
                    let (mut source, headers, aligned_header) =
                        aligned_source(opts, &files, streams)?;
                    if forced {
                        let limits = Limits {
                            records: DEFAULT_RECORDS_IN_RAM,
                            bytes: usize::MAX,
                            threads: opts.threads,
                        };
                        let mut sorter =
                            RecordSorter::new(Order::Queryname, &aligned_header, temp, limits);
                        let mut record = RawRecord::default();
                        while source.next_record(&mut record)? {
                            sorter.push(std::mem::take(&mut record))?;
                        }
                        let (sorted, _) = sorter.finish()?;
                        source = Box::new(Sorted(sorted));
                    }
                    let (header, program) =
                        merged_header(ubam_header, &headers, reference_dict, opts)?;
                    let references: Vec<Vec<u8>> = aligned_header
                        .reference_sequences()
                        .keys()
                        .map(|name| name.to_vec())
                        .collect();
                    transfer.start(&header, &aligned_header)?;
                    let ctx = Context {
                        opts,
                        program_id: program.as_deref(),
                        references: &references,
                    };
                    let mut sink = Sink::new(opts, &header, temp)?;
                    let count = header.reference_sequences().len();
                    let counts = walk(
                        &mut ubam,
                        source.as_mut(),
                        &ctx,
                        random,
                        transfer,
                        &mut |record| sink.add(record, count),
                    )?;
                    sink.finish(&header, opts, &mut |record| transfer.fix_mapped(record))?;
                    Ok(counts)
                },
            )
        },
    )
}

#[cfg(test)]
mod tests;
