//! `MarkDuplicates.generateDuplicateIndexes`: duplicate sets from the
//! sorted `ReadEnds`.
//!
//! Rules copied from Picard 3.5.0:
//! * Pairs come first. A run of pairs equal in library, barcodes, both
//!   ends' reference and coordinate and orientation is a set. In a set of
//!   two or more the first pair of highest score is kept and every other
//!   pair's records are duplicates; a single pair counts as a set of 1.
//! * With a `READ_NAME_REGEX`, a set's optical duplicates are found
//!   against the kept pair (`optical_sets.rs`). Without a regex only
//!   single pairs reach the histograms.
//! * Fragments next: a run equal in library, barcodes, reference,
//!   coordinate and orientation is a set. When it holds a paired read,
//!   every unpaired fragment in it is a duplicate; otherwise the first
//!   fragment of highest score is kept.
//! * `TAG_DUPLICATE_SET_MEMBERS` records, for each record of a pair set,
//!   the kept pair's `read1` index and the set size.

use std::collections::HashMap;

use super::Options;
use super::build::Built;
use super::optical_sets::{OpticalByLibrary, SetHistograms, track_optical_duplicates};
use super::read_ends::{ReadEnds, Representative};
use crate::error::Result;
use crate::spill::{Sorted, Sorter, TempDir};

/// The index lists and counts the second read needs.
pub struct Marks<'d> {
    pub duplicates: Sorted<'d, u64>,
    pub optical: Option<Sorted<'d, u64>>,
    pub representatives: Option<Sorted<'d, Representative>>,
    pub library_ids: HashMap<String, i16>,
    pub pg_ids: Vec<Option<Vec<u8>>>,
    /// Optical duplicates per library ID.
    pub optical_by_library: OpticalByLibrary,
    pub sets: SetHistograms,
}

struct Marker<'a, 'd> {
    opts: &'a Options,
    duplicates: Sorter<'d, u64>,
    optical: Option<Sorter<'d, u64>>,
    representatives: Option<Sorter<'d, Representative>>,
    optical_by_library: OpticalByLibrary,
    sets: SetHistograms,
}

pub fn run<'d>(opts: &Options, built: Built<'d>, temp: &'d TempDir) -> Result<Marks<'d>> {
    let limit = opts.records_in_ram.saturating_mul(8);
    let mut marker = Marker {
        opts,
        duplicates: Sorter::new(temp, "duplicates", limit),
        optical: opts
            .index_optical()
            .then(|| Sorter::new(temp, "optical", limit)),
        representatives: opts
            .tag_duplicate_set_members
            .then(|| Sorter::new(temp, "representatives", limit)),
        optical_by_library: OpticalByLibrary::new(),
        sets: SetHistograms::default(),
    };
    let mut pairs = built.pairs.finish()?;
    let mut chunk: Vec<ReadEnds> = Vec::with_capacity(200);
    while let Some(next) = pairs.next_item()? {
        if chunk
            .first()
            .is_some_and(|first| first.same_set(&next, true))
        {
            chunk.push(next);
        } else {
            marker.pair_set(&chunk)?;
            chunk.clear();
            chunk.push(next);
        }
    }
    marker.pair_set(&chunk)?;
    drop(pairs);
    chunk.clear();
    let mut fragments = built.fragments.finish()?;
    let (mut has_pairs, mut has_fragments) = (false, false);
    while let Some(next) = fragments.next_item()? {
        if chunk
            .first()
            .is_some_and(|first| first.same_set(&next, false))
        {
            has_pairs |= next.is_paired();
            has_fragments |= !next.is_paired();
            chunk.push(next);
        } else {
            if chunk.len() > 1 && has_fragments {
                marker.fragment_set(&chunk, has_pairs)?;
            }
            chunk.clear();
            has_pairs = next.is_paired();
            has_fragments = !next.is_paired();
            chunk.push(next);
        }
    }
    marker.fragment_set(&chunk, has_pairs)?;
    drop(fragments);
    Ok(Marks {
        duplicates: marker.duplicates.finish()?,
        optical: marker.optical.map(Sorter::finish).transpose()?,
        representatives: marker.representatives.map(Sorter::finish).transpose()?,
        library_ids: built.library_ids,
        pg_ids: built.pg_ids,
        optical_by_library: marker.optical_by_library,
        sets: marker.sets,
    })
}

/// The first entry of highest score (`end.score > maxScore || best == null`).
fn best(list: &[ReadEnds]) -> usize {
    let mut best = 0;
    for (i, end) in list.iter().enumerate().skip(1) {
        if end.score > list[best].score {
            best = i;
        }
    }
    best
}

impl Marker<'_, '_> {
    fn duplicate(&mut self, index: i64) -> Result<()> {
        self.duplicates.push(index as u64)
    }

    /// `handleChunk`.
    fn pair_set(&mut self, list: &[ReadEnds]) -> Result<()> {
        match list.len() {
            0 => Ok(()),
            1 => {
                self.sets.singleton();
                Ok(())
            }
            _ => {
                self.duplicate_pairs(list)?;
                if self.representatives.is_some() {
                    self.representative_indexes(list)?;
                }
                Ok(())
            }
        }
    }

    /// `markDuplicatePairs`.
    fn duplicate_pairs(&mut self, list: &[ReadEnds]) -> Result<()> {
        let keeper = best(list);
        let optical = if matches!(
            self.opts.finder.parser,
            crate::optical::ReadNameParser::None
        ) {
            vec![false; list.len()]
        } else {
            track_optical_duplicates(
                list,
                Some(keeper),
                &self.opts.finder,
                &mut self.optical_by_library,
                &mut self.sets,
            )?
        };
        for (i, end) in list.iter().enumerate() {
            if i == keeper {
                continue;
            }
            self.duplicate(end.read1_index)?;
            if end.read2_index != end.read1_index {
                self.duplicate(end.read2_index)?;
            }
            if optical[i]
                && let Some(sorter) = self.optical.as_mut()
            {
                sorter.push(end.read1_index as u64)?;
                if end.read2_index != end.read1_index {
                    sorter.push(end.read2_index as u64)?;
                }
            }
        }
        Ok(())
    }

    /// `addRepresentativeReadIndex`.
    fn representative_indexes(&mut self, list: &[ReadEnds]) -> Result<()> {
        let representative = list[best(list)].read1_index as i32;
        let set_size = list.len() as i32;
        let sorter = self
            .representatives
            .as_mut()
            .expect("checked by the caller");
        for end in list {
            sorter.push(Representative {
                read_index: end.read1_index as i32,
                representative_index: representative,
                set_size,
            })?;
            if end.read1_index != end.read2_index {
                sorter.push(Representative {
                    read_index: end.read2_index as i32,
                    representative_index: representative,
                    set_size,
                })?;
            }
        }
        Ok(())
    }

    /// `markDuplicateFragments`.
    fn fragment_set(&mut self, list: &[ReadEnds], has_pairs: bool) -> Result<()> {
        if has_pairs {
            for end in list.iter().filter(|e| !e.is_paired()) {
                self.duplicate(end.read1_index)?;
            }
            return Ok(());
        }
        if list.is_empty() {
            return Ok(());
        }
        let keeper = best(list);
        for (i, end) in list.iter().enumerate() {
            if i != keeper {
                self.duplicate(end.read1_index)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_first_highest_score_is_kept() {
        let ends = |scores: &[i16]| -> Vec<ReadEnds> {
            scores
                .iter()
                .map(|&score| ReadEnds {
                    score,
                    ..ReadEnds::default()
                })
                .collect()
        };
        assert_eq!(best(&ends(&[5, 9, 9, 1])), 1);
        assert_eq!(best(&ends(&[-3, -5])), 0);
        assert_eq!(best(&ends(&[-5, -3])), 1);
    }
}
