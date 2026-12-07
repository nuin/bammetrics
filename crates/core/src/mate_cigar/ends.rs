//! `ReadEndsForMateCigar`: one end per mapped record, keyed by its own
//! unclipped 5' position and, when the mate is mapped, the mate's unclipped
//! 5' position from `MC`; and the two comparators of `MarkQueue`.

use std::cmp::{Ordering, Reverse};
use std::collections::{HashMap, HashSet};

use crate::bam_raw::RawRecord;
use crate::error::Result;
use crate::mark_duplicates::Scoring;
use crate::mark_duplicates::build::{
    ReadGroups, TagCache, latin1, mate_unclipped, score_with_mate_cigar, string_tag, unclipped_ends,
};
use crate::mark_duplicates::read_ends::{F, FF, FR, R, ReadEnds, orientation_byte};
use crate::optical::{Location, ReadNameParser};

/// One read end in the mark queue.
#[derive(Clone, Debug)]
pub struct EndMc {
    pub library_id: i16,
    pub ref1: i32,
    pub coord1: i32,
    pub orientation: i8,
    pub ref2: i32,
    pub coord2: i32,
    /// The record's paired flag (`ReadEndsForMateCigar.isPaired`), true for
    /// a paired read whose mate is unmapped.
    pub paired: bool,
    /// Paired with an unmapped mate.
    pub has_unmapped: bool,
    pub first_of_pair: bool,
    /// `computeDuplicateScore(record, strategy, assumeMateCigar = true)`.
    pub score: i16,
    /// `SAMUtils.getCanonicalRecordName`: `RG:name`, or the name alone.
    pub canonical: Vec<u8>,
    pub name: Vec<u8>,
    pub orientation_optical: i8,
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub read_group: i16,
    /// The record's place in the input (`SamRecordWithOrdinal`).
    pub ordinal: u64,
    /// The CIGAR holds an `N` (the window error names skipped bases).
    pub has_skip: bool,
    /// `PhysicalLocationForMateCigarSet` of the end, while it heads its key.
    pub locations: Option<LocationSet>,
}

/// `MarkQueueComparator` as a total order: library, reference, coordinate,
/// orientation descending (pairs before fragments), then the mate's
/// reference and coordinate.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Key {
    pub library_id: i16,
    pub ref1: i32,
    pub coord1: i32,
    pub orientation: Reverse<i8>,
    pub ref2: i32,
    pub coord2: i32,
}

impl EndMc {
    /// The end of the mapped `record` (tags loaded in `tags`) at input
    /// position `ordinal`.
    pub fn of(
        record: &RawRecord,
        tags: &TagCache,
        ordinal: u64,
        library_id: i16,
        groups: &ReadGroups,
        parser: &ReadNameParser,
        scoring: Scoring,
    ) -> Result<Self> {
        let flags = record.flags();
        let negative = flags & 0x10 != 0;
        let mate_negative = flags & 0x20 != 0;
        let paired = flags & 0x1 != 0;
        let first_of_pair = flags & 0x40 != 0;
        let (start, end) = unclipped_ends(record);
        let mut this = Self {
            library_id,
            ref1: record.reference_id(),
            coord1: if negative { end } else { start },
            orientation: if negative { R } else { F },
            ref2: -1,
            coord2: -1,
            paired,
            has_unmapped: paired && flags & 0x8 != 0,
            first_of_pair,
            score: score_with_mate_cigar(record, scoring, tags)?,
            canonical: Vec::new(),
            name: record.name().to_vec(),
            orientation_optical: -1,
            tile: -1,
            x: -1,
            y: -1,
            read_group: -1,
            ordinal,
            has_skip: record.cigar().any(|(_, op)| op == 3),
            locations: None,
        };
        if paired && flags & 0x8 == 0 {
            this.ref2 = record.mate_reference_id();
            this.coord2 = mate_unclipped(record, tags, mate_negative)?;
            this.orientation = orientation_byte(negative, mate_negative);
            this.orientation_optical = if first_of_pair {
                orientation_byte(negative, mate_negative)
            } else {
                orientation_byte(mate_negative, negative)
            };
        }
        let rg = string_tag(tags, *b"RG")?;
        this.canonical = match rg {
            Some(rg) => [rg, b":", record.name()].concat(),
            None => record.name().to_vec(),
        };
        let mut location = Location::default();
        if parser.read_location(&latin1(record.name()), &mut location)? {
            this.read_group = groups.number(rg);
        }
        this.tile = location.tile;
        this.x = location.x;
        this.y = location.y;
        Ok(this)
    }

    pub fn key(&self) -> Key {
        Key {
            library_id: self.library_id,
            ref1: self.ref1,
            coord1: self.coord1,
            orientation: Reverse(self.orientation),
            ref2: self.ref2,
            coord2: self.coord2,
        }
    }

    /// `MarkQueue.shouldBeInLocations`: paired, mate mapped.
    pub fn in_locations(&self) -> bool {
        self.paired && !self.has_unmapped
    }

    /// The duplicate counts as `UNPAIRED_READ_DUPLICATES`.
    pub fn unpaired(&self) -> bool {
        !self.paired || self.has_unmapped
    }

    /// `PhysicalLocationForMateCigar` equality: library, read group, tile,
    /// y, x.
    fn place(&self) -> Place {
        (self.library_id, self.read_group, self.tile, self.y, self.x)
    }

    /// The fields `trackOpticalDuplicates` reads.
    fn read_ends(&self) -> ReadEnds {
        ReadEnds {
            library_id: self.library_id,
            read1_reference: self.ref1,
            read1_coordinate: self.coord1,
            orientation: self.orientation,
            read2_reference: self.ref2,
            read2_coordinate: self.coord2,
            tile: self.tile,
            x: self.x,
            y: self.y,
            read_group: self.read_group,
            score: self.score,
            orientation_for_optical: self.orientation_optical,
            ..ReadEnds::default()
        }
    }

    /// The orientation of the fragment key `MarkQueue.poll` searches.
    pub fn fragment_orientation(&self) -> i8 {
        if matches!(self.orientation, FF | FR | F) {
            F
        } else {
            R
        }
    }
}

/// The sign of a Java `int` subtraction.
fn java_difference(lhs: i32, rhs: i32) -> Ordering {
    lhs.wrapping_sub(rhs).cmp(&0)
}

/// `ReadEndsMCComparator`: the key fields, then paired first, mate mapped
/// first, the mate fields, then `DuplicateScoringStrategy.compare` (higher
/// score first, then the canonical name), the read name, and between two
/// paired ends the first of pair first. `Less` means `lhs` is the better
/// end. Equal only for two unpaired ends of one name and read group.
pub fn compare_ends(lhs: &EndMc, rhs: &EndMc) -> Ordering {
    let order = java_difference(i32::from(lhs.library_id), i32::from(rhs.library_id))
        .then_with(|| java_difference(lhs.ref1, rhs.ref1))
        .then_with(|| java_difference(lhs.coord1, rhs.coord1))
        .then_with(|| java_difference(i32::from(rhs.orientation), i32::from(lhs.orientation)));
    if order != Ordering::Equal {
        return order;
    }
    if lhs.paired != rhs.paired {
        return if lhs.paired {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    let order = lhs
        .has_unmapped
        .cmp(&rhs.has_unmapped)
        .then_with(|| java_difference(lhs.ref2, rhs.ref2))
        .then_with(|| java_difference(lhs.coord2, rhs.coord2))
        .then_with(|| (i32::from(rhs.score) - i32::from(lhs.score)).cmp(&0))
        .then_with(|| lhs.canonical.cmp(&rhs.canonical))
        .then_with(|| lhs.name.cmp(&rhs.name));
    if order == Ordering::Equal && lhs.paired && rhs.paired {
        return if lhs.first_of_pair {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    order
}

/// Library, read group, tile, y, x.
type Place = (i16, i16, i16, i32, i32);

/// An end as a location set holds it.
#[derive(Clone, Debug)]
pub struct Member {
    ordinal: u64,
    place: Place,
    ends: ReadEnds,
    name: Vec<u8>,
}

impl Member {
    pub fn of(end: &EndMc) -> Self {
        Self {
            ordinal: end.ordinal,
            place: end.place(),
            ends: end.read_ends(),
            name: end.name.clone(),
        }
    }

    pub fn name(&self) -> &[u8] {
        &self.name
    }
}

/// `PhysicalLocationForMateCigarSet`: the ends at one key, one per distinct
/// place. Ends are told apart by their ordinal, as Java's `HashSet` of
/// `ReadEnds` tells them by identity. Picard holds two `HashSet`s; here the
/// places are a `HashSet` and the members a vector in insertion order with
/// a hash index by ordinal, so `add`, `remove` and `replace` cost O(1) and
/// `read_ends` hands the members back in the order they joined.
#[derive(Clone, Debug, Default)]
pub struct LocationSet {
    /// Members in insertion order; `None` where a member left.
    members: Vec<Option<Member>>,
    /// The slot in `members` of each member, by ordinal.
    slots: HashMap<u64, usize>,
    places: HashSet<Place>,
}

impl LocationSet {
    /// `add`: the end joins when no member holds its place.
    pub fn add(&mut self, member: Member) {
        if self.places.insert(member.place) && !self.slots.contains_key(&member.ordinal) {
            self.slots.insert(member.ordinal, self.members.len());
            self.members.push(Some(member));
        }
    }

    /// `remove`: when its place is held, the end leaves (if it is a member)
    /// and so does the place.
    fn remove(&mut self, end: &EndMc) {
        if self.places.remove(&end.place())
            && let Some(slot) = self.slots.remove(&end.ordinal)
        {
            self.members[slot] = None;
            if self.slots.len() * 2 < self.members.len() {
                self.compact();
            }
        }
    }

    /// Drops the empty slots, keeping the members' order.
    fn compact(&mut self) {
        self.members.retain(Option::is_some);
        for (slot, member) in self.members.iter().flatten().enumerate() {
            self.slots.insert(member.ordinal, slot);
        }
    }

    /// `replace`: `current` leaves, `other` joins.
    pub fn replace(&mut self, current: &EndMc, other: &EndMc) -> Result<()> {
        if !self.places.contains(&current.place()) {
            return Err(crate::error::Error::Metric(
                "Trying to replace something not in the set".to_owned(),
            ));
        }
        self.remove(current);
        self.add(Member::of(other));
        Ok(())
    }

    pub fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    /// The members as `trackOpticalDuplicates` takes them.
    pub fn read_ends(&self) -> Vec<ReadEnds> {
        self.members
            .iter()
            .flatten()
            .map(|m| m.ends.clone())
            .collect()
    }
}
