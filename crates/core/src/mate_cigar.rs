//! The mate-CIGAR duplicate marker of Picard 3.5.0
//! `MarkDuplicatesWithMateCigar`: `MarkDuplicatesWithMateCigarIterator`,
//! `MarkQueue`, `ReadEndsForMateCigar` and htsjdk 5.0.0
//! `SamRecordTrackingBuffer`, as a push engine ([`Marker::push`],
//! [`Marker::finish`]) that the tool and its chain step both drive.
//!
//! One pass over coordinate-sorted records. Each mapped primary record is
//! one end keyed by its own unclipped 5' position and, when its mate is
//! mapped, the mate's unclipped 5' position from `MC`. The queue keeps the
//! best end per key and marks a worse one at once. An end leaves the queue
//! once a record's 5' position is more than `MINIMUM_DISTANCE` past it, or
//! the reference changes. Records leave in input order once each has a
//! result. Each end of a pair is decided at its own key.
//!
//! Where it departs from Picard: Picard's unresolved head recurses into a
//! `StackOverflowError`; here it is an error naming the read. Picard's
//! `BLOCK_SIZE < 0` fails at the first buffered record; here [`Marker::new`]
//! refuses it. Picard's log lines are not printed.

mod buffer;
mod ends;
mod iter;
mod queue;
#[cfg(test)]
mod tests;

use std::collections::{BTreeMap, HashMap};

pub use buffer::{Buffer, BufferLimits};
pub use ends::{EndMc, Key, LocationSet, Member, compare_ends};
pub use iter::Marker;
pub use queue::{MarkQueue, Results};

use crate::duplicate_metrics::Row;
use crate::mark_duplicates::Scoring;
use crate::mark_duplicates::optical_sets::{OpticalByLibrary, SetHistograms};
use crate::optical::ReadNameParser;

/// The options the engine reads.
#[derive(Clone, Debug)]
pub struct EngineOptions {
    /// `MINIMUM_DISTANCE`: -1 takes `max(2 * read length, 100)` from the
    /// first record that reaches the mapped branch; any other value is
    /// used as given.
    pub minimum_distance: i32,
    /// `SKIP_PAIRS_WITH_NO_MATE_CIGAR` (default true).
    pub skip_pairs_with_no_mate_cigar: bool,
    pub remove_duplicates: bool,
    /// `DUPLICATE_SCORING_STRATEGY`; `SumOfBaseQualities` is refused.
    pub scoring: Scoring,
    /// `READ_NAME_REGEX`; `ReadNameParser::None` turns optical detection
    /// off.
    pub read_name: ReadNameParser,
    /// `OPTICAL_DUPLICATE_PIXEL_DISTANCE` (100).
    pub optical_pixel_distance: i32,
    /// `MAX_OPTICAL_DUPLICATE_SET_SIZE` (300000; -1 turns optical off).
    pub max_optical_set_size: i64,
    /// `BLOCK_SIZE` (100000): records per spill file; below 0 refused.
    pub block_size: i32,
    pub ram: BufferLimits,
}

impl Default for EngineOptions {
    fn default() -> Self {
        Self {
            minimum_distance: -1,
            skip_pairs_with_no_mate_cigar: true,
            remove_duplicates: false,
            scoring: Scoring::TotalMappedReferenceLength,
            read_name: ReadNameParser::Default,
            optical_pixel_distance: crate::optical::DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
            max_optical_set_size: crate::optical::DEFAULT_MAX_DUPLICATE_SET_SIZE,
            block_size: 100_000,
            ram: BufferLimits {
                records: 500_000,
                bytes: None,
            },
        }
    }
}

/// What a run counted, for `finalizeAndWriteMetrics`.
#[derive(Clone, Debug, Default)]
pub struct Counts {
    /// `DuplicationMetrics` per library, before the pair counts are halved.
    pub rows: BTreeMap<String, Row>,
    /// `LibraryIdGenerator` IDs, from 1 in order of each library's first
    /// mapped record.
    pub library_ids: HashMap<String, i16>,
    pub optical_by_library: OpticalByLibrary,
    pub sets: SetHistograms,
    /// Ends marked (`Marking N records as duplicates.`).
    pub duplicates: u64,
    /// Records with a mapped mate and no `MC`, passed through.
    pub no_mate_cigar: u64,
    /// Optical duplicates found (`Found N optical duplicate clusters.`).
    pub optical_clusters: u64,
    /// The library name of each ID.
    names: HashMap<i16, String>,
}

impl Counts {
    /// The row of `library`, made when absent (`getMetrics`).
    pub fn row(&mut self, library: &str) -> &mut Row {
        self.rows.entry(library.to_owned()).or_insert_with(|| Row {
            library: library.to_owned(),
            ..Row::default()
        })
    }

    /// `LibraryIdGenerator.getLibraryId`.
    pub fn library_id(&mut self, library: &str) -> i16 {
        if let Some(id) = self.library_ids.get(library) {
            return *id;
        }
        let id = (self.library_ids.len() as i16).wrapping_add(1);
        self.library_ids.insert(library.to_owned(), id);
        self.names.insert(id, library.to_owned());
        id
    }

    /// `updateDuplicationMetrics` against the row of library `id`.
    pub fn mark(&mut self, id: i16, unpaired: bool) {
        let library = self.names.get(&id).cloned().unwrap_or_default();
        let row = self.row(&library);
        if unpaired {
            row.unpaired_read_duplicates += 1;
        } else {
            row.read_pair_duplicates += 1;
        }
        self.duplicates += 1;
    }
}
