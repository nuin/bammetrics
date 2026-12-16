//! `validateSortOrder` (SamFileValidator lines 501 to 517) over htsjdk
//! 5.0.0's `SAMSortOrderChecker` (lines 29 to 54): each record is compared
//! with the record read just before it, in order or not, by the
//! `fileOrderCompare` of the header's sort order; a result above 0 is
//! `RECORD_OUT_OF_ORDER`, its message naming the previous record's read
//! name, reference index and 1-based start (`prior coodinates`, Picard's
//! spelling). `unsorted` and `unknown` (a bad `SO` decodes as `unknown`)
//! have no comparator and check nothing.
//!
//! The comparisons are those of [`crate::sam_order`]:
//!
//! - `coordinate`: [`CoordinateKey::file_order`], reference index with -1
//!   last, then start, in Java `int` arithmetic.
//! - `queryname`: `SAMRecordQueryNameComparator.fileOrderCompare`, the read
//!   names alone (`String.compareTo`; a BAM name is one character per byte,
//!   so byte order).
//! - `duplicate`: [`DuplicateKey::file_order`] (`fileOrderCompare(a, b,
//!   false, true)`), which scores nothing. Its key reads the mate's CIGAR
//!   from `MC` for a mapped record of a pair whose mate is mapped, so such a
//!   record without `MC` throws `SAMException` (`Mate CIGAR (Tag MC) not
//!   found`) the first time it is compared: at its own step when it is not
//!   the first record, else at the second record's step (Picard 3.5.0 probe:
//!   exit -1, no line). An unmapped record with a mapped mate and no `MC`
//!   ([`DuplicateKey::unscored`]) is never scored here and compares cleanly:
//!   `r_order_duplicate_unscored` exits 3 on its two `MATE_NOT_FOUND`
//!   lines (probe, 2026-12-10).

use std::borrow::Cow;
use std::cmp::Ordering;

use super::{RecordView, RefIndex, latin1};
use crate::interval_ops::{Header, SortOrder};
use crate::sam_order::{CoordinateKey, DuplicateKey, Libraries};
use crate::validate_sam::reader::Crash;
use crate::validate_sam::types::Type;

/// The last record read, as the next comparison and the message read it.
struct Previous {
    /// `getReadName`, which a message decodes only when it is printed.
    name: Result<Vec<u8>, Crash>,
    /// `getReferenceIndex`.
    reference: i32,
    /// `getAlignmentStart`.
    start: i32,
    /// The duplicate order's key, or the exception building it throws.
    key: Option<Result<DuplicateKey<'static>, Crash>>,
}

/// `SAMSortOrderChecker` of the header's sort order.
pub struct SortChecker {
    order: SortOrder,
    libraries: Libraries,
    previous: Option<Previous>,
}

/// `getReferenceIndex` of a view: -1 for `*` and for a name the
/// dictionary lacks.
pub fn reference_index(index: &RefIndex) -> i32 {
    match index {
        RefIndex::Known(index) => *index,
        RefIndex::Star | RefIndex::Unknown(_) => -1,
    }
}

/// The duplicate-order key of a record, or the exception building it threw.
fn duplicate_key(previous: &Previous) -> Result<&DuplicateKey<'static>, Crash> {
    previous
        .key
        .as_ref()
        .expect("a duplicate key under SO:duplicate")
        .as_ref()
        .map_err(Crash::clone)
}

fn coordinate(reference: i32, start: i32) -> CoordinateKey<'static> {
    CoordinateKey {
        reference_id: reference,
        start,
        flags: 0,
        name: Cow::Borrowed(&[]),
        mapping_quality: 0,
        mate_reference_id: -1,
        mate_start: 0,
        template_length: 0,
    }
}

impl SortChecker {
    /// The checker of `order`; the duplicate order numbers the libraries
    /// of `header`'s read groups (`populateLibraryIds`).
    pub fn new(order: SortOrder, header: &Header) -> Self {
        let libraries = Libraries::from_read_groups(header.read_groups.iter().map(|group| {
            let id = group.id.chars().map(|c| u32::from(c) as u8).collect();
            let library = group
                .attributes
                .iter()
                .find(|(key, _)| key == "LB")
                .map(|(_, value)| value.clone());
            (id, library)
        }));
        Self {
            order,
            libraries,
            previous: None,
        }
    }

    /// Whether the order has a comparator.
    fn compares(&self) -> bool {
        matches!(
            self.order,
            SortOrder::Coordinate | SortOrder::Queryname | SortOrder::Duplicate
        )
    }

    /// `validateSortOrder` of the next record: `None` in order, else the
    /// `RECORD_OUT_OF_ORDER` type and message. `name` is the record's
    /// `getReadName`; `duplicate` builds its duplicate-order key, called
    /// only under `SO:duplicate`. A key that cannot be built fails the
    /// comparison that reads it.
    pub fn check(
        &mut self,
        r: &impl RecordView,
        name: Result<&[u8], Crash>,
        duplicate: impl FnOnce(&Libraries) -> Result<DuplicateKey<'static>, Crash>,
    ) -> Result<Option<(Type, String)>, Crash> {
        if !self.compares() {
            return Ok(None);
        }
        let current = Previous {
            name: name.map(<[u8]>::to_vec),
            reference: reference_index(&r.ref_index()),
            start: r.pos(),
            key: (self.order == SortOrder::Duplicate).then(|| duplicate(&self.libraries)),
        };
        let Some(previous) = self.previous.replace(current) else {
            return Ok(None);
        };
        let current = self.previous.as_ref().expect("just set");
        let order = match self.order {
            SortOrder::Coordinate => coordinate(previous.reference, previous.start)
                .file_order(&coordinate(current.reference, current.start)),
            SortOrder::Queryname => {
                let before = previous.name.as_ref().map_err(Crash::clone)?;
                let after = current.name.as_ref().map_err(Crash::clone)?;
                before.cmp(after)
            }
            _ => duplicate_key(&previous)?.file_order(duplicate_key(current)?),
        };
        if order != Ordering::Greater {
            return Ok(None);
        }
        let message = format!(
            "The record is out of [{}] order, prior read name [{}], prior coodinates [{}:{}]",
            self.order.as_str(),
            latin1(&previous.name?),
            previous.reference,
            previous.start
        );
        Ok(Some((Type::RECORD_OUT_OF_ORDER, message)))
    }
}
