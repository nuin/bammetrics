//! `AbstractMarkDuplicatesCommandLineProgram.trackOpticalDuplicates`: the
//! optical duplicates of one duplicate set and the three set-size
//! histograms. `MarkDuplicates` passes the set's keeper,
//! `MarkDuplicatesWithMateCigar` none (`keeper == null`).
//!
//! A set holding both `FR` and `RF` optical orientations is split and each
//! half searched. With a keeper, the half that holds it keeps it, and the
//! other half has no keeper but needs 4 reads for the graph (Picard passes
//! the keeper to both halves). Without a keeper the graph starts at 3 reads.

use std::collections::HashMap;

use super::read_ends::{FR, RF, ReadEnds};
use crate::error::{Error, Result};
use crate::histogram::Histogram;
use crate::optical::OpticalDuplicateFinder;

/// The `set_size` histograms of the metrics file.
#[derive(Clone, Debug, Default)]
pub struct SetHistograms {
    pub all_sets: Histogram,
    pub optical_sets: Histogram,
    pub non_optical_sets: Histogram,
}

impl SetHistograms {
    /// `addSingletonToCount`.
    pub fn singleton(&mut self) {
        self.all_sets.increment(1);
        self.non_optical_sets.increment(1);
    }
}

/// Optical duplicates per library ID (`getOpticalDuplicatesByLibraryIdMap`).
pub type OpticalByLibrary = HashMap<i16, f64>;

/// The optical flag of each entry of `list`; the optical count goes to the
/// library of the list's (or half's) first entry, and the set to the
/// histograms.
pub fn track_optical_duplicates(
    list: &[ReadEnds],
    keeper: Option<usize>,
    finder: &OpticalDuplicateFinder,
    optical_by_library: &mut OpticalByLibrary,
    sets: &mut SetHistograms,
) -> Result<Vec<bool>> {
    let has_fr = list.iter().any(|e| e.orientation_for_optical == FR);
    let has_rf = list.iter().any(|e| e.orientation_for_optical == RF);
    let mut flags = vec![false; list.len()];
    let count = if has_fr && has_rf {
        let mut halves: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (i, end) in list.iter().enumerate() {
            match end.orientation_for_optical {
                FR => halves[0].push(i),
                RF => halves[1].push(i),
                _ => {
                    return Err(Error::Metric(format!(
                        "Found an unexpected orientation: {}",
                        end.orientation
                    )));
                }
            }
        }
        let mut total = 0;
        for half in &halves {
            let members: Vec<&ReadEnds> = half.iter().map(|&i| &list[i]).collect();
            let at = match keeper {
                Some(k) => Keeper::Elsewhere(half.iter().position(|&i| i == k)),
                None => Keeper::None,
            };
            let found = optical_in(&members, at, finder, optical_by_library);
            for (&i, &flag) in half.iter().zip(&found) {
                flags[i] = flag;
            }
            total += found.iter().filter(|&&f| f).count();
        }
        total
    } else {
        let members: Vec<&ReadEnds> = list.iter().collect();
        let at = match keeper {
            Some(k) => Keeper::Elsewhere(Some(k)),
            None => Keeper::None,
        };
        let found = optical_in(&members, at, finder, optical_by_library);
        let count = found.iter().filter(|&&f| f).count();
        flags = found;
        count
    };
    let size = list.len() as i64;
    let count = count as i64;
    sets.all_sets.increment(size);
    if size - count > 0 {
        sets.non_optical_sets.increment(size - count);
    }
    if count > 0 {
        sets.optical_sets.increment(count + 1);
    }
    Ok(flags)
}

/// The keeper Picard passes for one list.
enum Keeper {
    /// `keeper == null`: the graph from 3 reads.
    None,
    /// A keeper was given: at this index of the list, or in the other half
    /// (no read kept, the graph from 4 reads).
    Elsewhere(Option<usize>),
}

/// The private `trackOpticalDuplicates` for one list: flags, and the count
/// added to the list's library.
fn optical_in(
    members: &[&ReadEnds],
    keeper: Keeper,
    finder: &OpticalDuplicateFinder,
    optical_by_library: &mut OpticalByLibrary,
) -> Vec<bool> {
    let locations: Vec<_> = members.iter().map(|e| e.location()).collect();
    let flags = match keeper {
        Keeper::None => finder.find_optical_duplicates(&locations, None),
        Keeper::Elsewhere(Some(k)) => finder.find_optical_duplicates(&locations, Some(k)),
        Keeper::Elsewhere(None) => finder.find_optical_duplicates_keeper_elsewhere(&locations),
    };
    let count = flags.iter().filter(|&&f| f).count();
    if count > 0 {
        *optical_by_library
            .entry(members[0].library_id)
            .or_insert(0.0) += count as f64;
    }
    flags
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::optical::ReadNameParser;

    fn finder() -> OpticalDuplicateFinder {
        OpticalDuplicateFinder {
            parser: ReadNameParser::new(None).unwrap(),
            pixel_distance: 100,
            max_set_size: 300_000,
        }
    }

    /// An end on tile 1101 at `(x, y)` with optical orientation `o`.
    fn end(x: i32, y: i32, o: i8) -> ReadEnds {
        ReadEnds {
            library_id: 1,
            read_group: 0,
            tile: 1101,
            x,
            y,
            orientation: o,
            orientation_for_optical: o,
            ..ReadEnds::default()
        }
    }

    fn bins(histogram: &Histogram) -> BTreeMap<i64, f64> {
        histogram
            .keys()
            .map(|k| (k, histogram.get(k).unwrap_or(0.0)))
            .collect()
    }

    fn run(
        list: &[ReadEnds],
        keeper: Option<usize>,
    ) -> (Vec<bool>, OpticalByLibrary, SetHistograms) {
        let mut by_library = OpticalByLibrary::new();
        let mut sets = SetHistograms::default();
        let flags =
            track_optical_duplicates(list, keeper, &finder(), &mut by_library, &mut sets).unwrap();
        (flags, by_library, sets)
    }

    #[test]
    fn keeper_none_uses_graph_from_3() {
        // A chain a - b - c: a and c are 120 apart, each 60 from b. The
        // graph joins all three and keeps the smallest x; the fast path
        // (pairs, no keeper) flags b at (a, b) and c at (b, c) too, so the
        // chain is told by d, close to c only, at the far end.
        let list = [
            end(1000, 1000, FR),
            end(1060, 1000, FR),
            end(1120, 1000, FR),
        ];
        let (flags, by_library, sets) = run(&list, None);
        assert_eq!(flags, [false, true, true]);
        assert_eq!(by_library.get(&1), Some(&2.0));
        assert_eq!(bins(&sets.all_sets), BTreeMap::from([(3, 1.0)]));
        assert_eq!(bins(&sets.optical_sets), BTreeMap::from([(3, 1.0)]));
        assert_eq!(bins(&sets.non_optical_sets), BTreeMap::from([(1, 1.0)]));
        // The graph keeps the smallest x of a cluster, the fast path keeps
        // the first read of each close pair: with the far read first the
        // two differ.
        let list = [
            end(1120, 1000, FR),
            end(1060, 1000, FR),
            end(1000, 1000, FR),
        ];
        assert_eq!(run(&list, None).0, [true, true, false]);
    }

    #[test]
    fn keeper_some_uses_graph_from_4() {
        // Three reads with a keeper take the fast path: the keeper's
        // neighbour is flagged, then the pair (b, c) flags c.
        let list = [
            end(1120, 1000, FR),
            end(1060, 1000, FR),
            end(1000, 1000, FR),
        ];
        let (flags, _, _) = run(&list, Some(0));
        assert_eq!(flags, [false, true, true]);
        let (flags, _, _) = run(&list, Some(2));
        assert_eq!(flags, [true, true, false]);
        // Four reads with a keeper take the graph: the keeper stays.
        let list = [
            end(1180, 1000, FR),
            end(1120, 1000, FR),
            end(1060, 1000, FR),
            end(1000, 1000, FR),
        ];
        let (flags, _, sets) = run(&list, Some(1));
        assert_eq!(flags, [true, false, true, true]);
        assert_eq!(bins(&sets.optical_sets), BTreeMap::from([(4, 1.0)]));
    }

    #[test]
    fn fr_rf_split() {
        // Two FR and two RF ends, all close: each half is searched alone.
        // With keeper 0 (FR), the FR half keeps it and flags the other;
        // the RF half has no keeper and 2 reads (fast path): it flags one.
        let list = [
            end(1000, 1000, FR),
            end(1000, 1010, RF),
            end(1010, 1000, FR),
            end(1010, 1010, RF),
        ];
        let (flags, by_library, sets) = run(&list, Some(0));
        assert_eq!(flags, [false, false, true, true]);
        assert_eq!(by_library.get(&1), Some(&2.0));
        assert_eq!(bins(&sets.all_sets), BTreeMap::from([(4, 1.0)]));
        assert_eq!(bins(&sets.optical_sets), BTreeMap::from([(3, 1.0)]));
        assert_eq!(bins(&sets.non_optical_sets), BTreeMap::from([(2, 1.0)]));
        // Without a keeper each half of 2 flags its second read.
        let (flags, _, _) = run(&list, None);
        assert_eq!(flags, [false, false, true, true]);
        // An orientation other than FR or RF in a split set is Picard's error.
        let mut odd = list.to_vec();
        odd.push(end(1020, 1000, crate::mark_duplicates::read_ends::FF));
        let mut by_library = OpticalByLibrary::new();
        let mut sets = SetHistograms::default();
        let error = track_optical_duplicates(&odd, None, &finder(), &mut by_library, &mut sets)
            .unwrap_err();
        assert_eq!(error.to_string(), "Found an unexpected orientation: 2");
    }
}
