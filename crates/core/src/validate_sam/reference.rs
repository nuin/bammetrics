//! `REFERENCE_SEQUENCE` of `ValidateSamFile` (wave W30, rulings R22 and R23):
//! htsjdk 5.0.0's `ReferenceSequenceFileWalker` over the FASTA
//! `ReferenceSequenceFileFactory.getReferenceSequenceFile` opens, through
//! [`crate::indexed_fasta::open`] (FASTA extensions, `.fai`, `.gzi`, `.dict`).
//!
//! `ReferenceSequenceFileWalker.get(index)` (lines 79 to 103) as [`Walker::get`]
//! ports it:
//!
//! - The contig held is returned when its index is `index`.
//! - A held contig with a larger index throws `SAMException("Requesting
//!   earlier reference sequence: <index> < <held>")`; the held contig stays
//!   (the throw comes before `referenceSequence = null`).
//! - Otherwise the held contig is dropped. With a `.fai` and a `.dict`, the
//!   dictionary's `getSequence(index)` (null outside `0..size`, so for -1)
//!   names the contig, read whole by name. Without a `.dict`, `nextSequence`
//!   is called until a contig of index `index` or more comes, or none: the
//!   `.fai` entries in order, the last one read held.
//! - A contig of another index, or none, throws `SAMException("Reference
//!   sequence (<index>) not found in <FASTA's absolute path>")`.
//!
//! So `get(-1)`, a mapped record on `*` or on a name the header lacks, throws
//! `not found` when nothing is held (with a `.dict`; without one the first
//! contig is read and held, then the same throw), and `Requesting earlier`
//! once a contig is held.
//!
//! `SamFileValidator.validateSamRecordsAndQualityFormat` (lines 321 to 334)
//! runs `validateNmTag` only when `validateCigar` found nothing, inside
//! `catch (SAMException e) { if (hasValidSortOrder) throw e; }`: the
//! walker's throws, a `countMismatches` failure (`Exception counting
//! mismatches for read ...`) and a `MAX_OUTPUT` stop are swallowed on a record
//! that failed the sort check and end the run (-1) on one that passed it.
//! Every [`Crash`] here is [`Crash::swallowable`]. `getIntegerAttribute`'s
//! failures are `RuntimeException`s and never swallowed
//! ([`super::rules::nm`]).
//!
//! A FASTA without its `.fai` (or a BGZF one without its `.gzi`) is refused:
//! htsjdk walks it with `nextSequence` from the start, which this port does
//! not hold (R23, owner question 1, KNOWN_DIFFERENCES). One contig is held at
//! a time, as htsjdk holds one.

use std::path::{Path, PathBuf};

use super::reader::Crash;
use crate::indexed_fasta::{self, IndexedFasta, Opened};
use crate::interval_ops::Header;
use crate::{Error, Result};

#[cfg(test)]
mod tests;

/// `ReferenceSequenceFileWalker` over an indexed FASTA.
pub struct Walker {
    fasta: IndexedFasta,
    /// `getAbsolutePath` of the FASTA: `toString` of the reference file.
    source: String,
    /// The contig held: its index and its bases as stored.
    held: Option<(i32, Vec<u8>)>,
    /// Without a `.dict`: the `.fai` entry `nextSequence` reads next.
    next: usize,
    /// The FASTA's size in bytes: the most bases a contig can hold, so a
    /// forged `.fai` length reserves no more than the file backs.
    bytes: u64,
}

impl Walker {
    /// Open `path` as `getReferenceSequenceFile` opens it. A FASTA with no
    /// `.fai` (or a BGZF FASTA with no `.gzi`) is a usage error.
    pub fn open(path: &Path) -> Result<Walker> {
        let fasta = match indexed_fasta::open(path)? {
            Opened::Indexed(fasta) => fasta,
            Opened::Unindexed { .. } => {
                let fai = indexed_fasta::fai_path(path);
                let missing = if fai.is_file() {
                    let mut gzi = path.as_os_str().to_owned();
                    gzi.push(".gzi");
                    PathBuf::from(gzi)
                } else {
                    fai
                };
                return Err(Error::Usage(format!(
                    "REFERENCE_SEQUENCE needs an index: {} not found",
                    missing.display()
                )));
            }
        };
        let bytes = std::fs::metadata(path)
            .map_err(|source| Error::Input {
                path: path.to_path_buf(),
                source,
            })?
            .len();
        Ok(Walker {
            fasta,
            source: crate::java::absolute_path(path),
            held: None,
            next: 0,
            bytes,
        })
    }

    /// `getSequenceDictionary`: the `.dict`, when there is one.
    pub fn dictionary(&self) -> Option<&Header> {
        self.fasta.dictionary()
    }

    /// `get(index)`: the bases of contig `index` as stored. Every error is
    /// a swallowable `SAMException`, except a read failure of the FASTA.
    pub fn get(&mut self, index: i32) -> std::result::Result<&[u8], Crash> {
        if let Some((held, _)) = &self.held
            && *held > index
        {
            return Err(swallowable(format!(
                "Requesting earlier reference sequence: {index} < {held}"
            )));
        }
        if self.held.as_ref().is_none_or(|(held, _)| *held != index) {
            self.held = None;
            let target = match self.fasta.dictionary() {
                Some(dictionary) => usize::try_from(index)
                    .ok()
                    .and_then(|i| dictionary.sequences.get(i))
                    .and_then(|sequence| self.fasta.find(&sequence.name)),
                None => {
                    // `nextSequence` until an index of `index` or more.
                    let first = usize::try_from(index).unwrap_or(0).max(self.next);
                    let entries = self.fasta.entries().len();
                    self.next = (first + 1).min(entries);
                    (first < entries).then_some(first)
                }
            };
            if let Some(position) = target {
                // `walk` checks the length; the reserve stays within the file.
                let length = u64::try_from(self.fasta.entries()[position].length)
                    .unwrap_or(0)
                    .min(self.bytes);
                let mut bases = Vec::with_capacity(usize::try_from(length).unwrap_or(0));
                self.fasta
                    .walk(position, |run| bases.extend_from_slice(run))
                    .map_err(|error| Crash::other(error.to_string()))?;
                self.held = Some((position as i32, bases));
            }
        }
        match &self.held {
            Some((held, bases)) if *held == index => Ok(bases),
            _ => Err(swallowable(format!(
                "Reference sequence ({index}) not found in {}",
                self.source
            ))),
        }
    }
}

/// A `SAMException` the NM step swallows on a record out of order.
fn swallowable(message: String) -> Crash {
    Crash {
        message,
        in_loop: false,
        swallowable: true,
    }
}
