//! `MarkQueue`: the best end per key, the other end of a pair whose two
//! ends share a key, and the location set of each pair key.
//!
//! Both sets are Java `TreeSet`s under `MarkQueueComparator`, a total order
//! on [`Key`], so each is a `BTreeMap`. `TreeSet.add` keeps an entry already
//! there, so an end whose key the other-end set already holds is dropped
//! (and never gets a result: the unresolved case of `unresolved.sam`).

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use super::Counts;
use super::ends::{EndMc, Key, LocationSet, Member, compare_ends};
use crate::error::{Error, Result};

/// Sets a record's result in the output buffer: ordinal, duplicate.
pub type Results<'a> = dyn FnMut(u64, bool) -> Result<()> + 'a;

#[derive(Debug, Default)]
pub struct MarkQueue {
    main: BTreeMap<Key, EndMc>,
    other_end: BTreeMap<Key, EndMc>,
    /// The library of `tmpReadEnds`, the fragment search key of `poll`:
    /// taken from the first paired end ever polled and never changed.
    search_library: Option<i16>,
}

impl MarkQueue {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_empty(&self) -> bool {
        self.main.is_empty()
    }

    /// The lowest key: the head of the lowest library.
    pub fn peek(&self) -> Option<&EndMc> {
        self.main.first_key_value().map(|(_, end)| end)
    }

    /// `MarkQueue.add`: `other` takes its key, or loses to the end there,
    /// or, as the mate of that end (same canonical name), waits in the
    /// other-end set. A paired end with its mate mapped joins the location
    /// set of its key unless its mate is the end there.
    pub fn add(
        &mut self,
        mut other: EndMc,
        results: &mut Results<'_>,
        counts: &mut Counts,
    ) -> Result<()> {
        let key = other.key();
        let member = Member::of(&other);
        let wants_location = other.in_locations();
        let library_id = other.library_id;
        // Whether the key's head holds the location set `other` joins.
        let mut set_known = false;
        let mut duplicate = None;
        match self.main.entry(key) {
            Entry::Vacant(slot) => {
                if other.in_locations() {
                    other.locations = Some(LocationSet::default());
                    set_known = true;
                }
                slot.insert(other);
            }
            Entry::Occupied(mut slot) => {
                let current = slot.get_mut();
                let better = compare_ends(current, &other).is_gt();
                if current.canonical == other.canonical {
                    let joins = if better {
                        let in_locations = other.in_locations();
                        if in_locations {
                            let mut set = current.locations.take().ok_or_else(|| {
                                Error::Metric("location set was null: unexpected error".to_owned())
                            })?;
                            set.replace(current, &other)?;
                            other.locations = Some(set);
                        }
                        let current = slot.insert(other);
                        self.other_end.entry(key).or_insert(current);
                        !in_locations
                    } else {
                        let joins = !current.in_locations();
                        self.other_end.entry(key).or_insert(other);
                        joins
                    };
                    if joins && wants_location {
                        return Err(null_set(&member));
                    }
                    return Ok(());
                }
                if better {
                    other.locations = if current.in_locations() {
                        current.locations.take()
                    } else {
                        Some(LocationSet::default())
                    };
                    set_known = other.locations.is_some();
                    let current = slot.insert(other);
                    if let Some(pair) = self.other_end.remove(&key) {
                        results(pair.ordinal, true)?;
                        counts.mark(library_id, pair.unpaired());
                    }
                    duplicate = Some(current);
                } else {
                    set_known = current.in_locations() && current.locations.is_some();
                    duplicate = Some(other);
                }
            }
        }
        if wants_location {
            match self
                .main
                .get_mut(&key)
                .and_then(|head| head.locations.as_mut())
            {
                Some(set) if set_known => set.add(member),
                _ => return Err(null_set(&member)),
            }
        }
        if let Some(duplicate) = duplicate {
            results(duplicate.ordinal, true)?;
            counts.mark(library_id, duplicate.unpaired());
        }
        Ok(())
    }

    /// `MarkQueue.poll`: the head leaves with result false; for a paired
    /// head its other end gets false and the fragment at the search key
    /// (the stale library, the head's position and strand) is a duplicate.
    pub fn poll(
        &mut self,
        results: &mut Results<'_>,
        counts: &mut Counts,
    ) -> Result<Option<EndMc>> {
        let Some((key, current)) = self.main.pop_first() else {
            return Ok(None);
        };
        if current.paired {
            if let Some(pair) = self.other_end.remove(&key) {
                results(pair.ordinal, false)?;
            }
            let library_id = *self.search_library.get_or_insert(current.library_id);
            let search = Key {
                library_id,
                ref1: current.ref1,
                coord1: current.coord1,
                orientation: std::cmp::Reverse(current.fragment_orientation()),
                ref2: -1,
                coord2: -1,
            };
            if let Some(duplicate) = self.main.remove(&search) {
                results(duplicate.ordinal, true)?;
                counts.mark(duplicate.library_id, duplicate.unpaired());
            }
        }
        results(current.ordinal, false)?;
        Ok(Some(current))
    }
}

/// `MarkQueue.add`'s error for a location set that was never made.
fn null_set(member: &Member) -> Error {
    Error::Metric(format!(
        "location nonDuplicateReadEndsSet was null: {}",
        String::from_utf8_lossy(member.name())
    ))
}
