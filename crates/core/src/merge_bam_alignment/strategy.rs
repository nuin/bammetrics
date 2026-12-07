//! The four primary alignment strategies of Picard 3.5.0
//! (`PrimaryAlignmentSelectionStrategy`). Each Picard strategy holds its
//! own `new Random(1)` for the whole run; here the run holds the one
//! [`JavaRandom`] and passes it in, so the stream goes on across groups and
//! across the retry of an unsorted aligned input.

use std::cmp::Ordering;

use super::hits::{HitsForInsert, PAIRED, Primaries, REVERSE, UNMAPPED};
use super::options::Strategy;
use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::java_random::JavaRandom;

/// `PrimaryAlignmentSelectionStrategy.pickPrimaryAlignment`, called on a
/// group of more than one hit. `sam` gives the SAM line of a record for
/// an error.
pub fn pick_primary(
    strategy: Strategy,
    hits: &mut HitsForInsert,
    random: &mut JavaRandom,
    sam: &dyn Fn(&RawRecord) -> String,
) -> Result<()> {
    if hits.num_hits() == 0 {
        return Err(Error::Metric("No alignments to pick from".to_owned()));
    }
    match strategy {
        Strategy::BestMapq => best_mapq(hits, random),
        Strategy::EarliestFragment => earliest_fragment(hits, random, sam),
        Strategy::BestEndMapq => best_end_mapq(hits, random),
        Strategy::MostDistant => most_distant(hits, random),
    }
}

/// `SAMUtils.combineMapqs`: 255 counts 1, any other MAPQ 100 times itself.
pub(crate) fn combine_mapqs(m1: i32, m2: i32) -> i32 {
    let scale = |m: i32| if m == 255 { 1 } else { m * 100 };
    scale(m1) + scale(m2)
}

/// `SAMUtils.compareMapqs`: 0 below 255 below 1 to 254.
pub(crate) fn compare_mapqs(m1: i32, m2: i32) -> Ordering {
    if m1 == m2 {
        Ordering::Equal
    } else if m1 == 0 {
        Ordering::Less
    } else if m2 == 0 {
        Ordering::Greater
    } else if m1 == 255 {
        Ordering::Less
    } else if m2 == 255 {
        Ordering::Greater
    } else {
        m1.cmp(&m2)
    }
}

fn mapq(record: Option<&RawRecord>) -> i32 {
    record.map_or(0, |r| i32::from(r.mapping_quality()))
}

/// `Random.nextInt(bound)` as an index.
fn draw(random: &mut JavaRandom, bound: usize) -> usize {
    random.next_int_bound(i32::try_from(bound).unwrap_or(i32::MAX)) as usize
}

/// `BestMapqPrimaryAlignmentSelectionStrategy`.
fn best_mapq(hits: &mut HitsForInsert, random: &mut JavaRandom) -> Result<()> {
    hits.coordinate_by_hit_index()?;
    let (first, second) = (hits.tally_primaries(true), hits.tally_primaries(false));
    let undecided = (first == Primaries::None && second == Primaries::None)
        || first == Primaries::MoreThanOne
        || second == Primaries::MoreThanOne;
    if !undecided {
        return Ok(());
    }
    let mut best = Vec::new();
    let mut best_mapq = -1;
    for i in 0..hits.num_hits() {
        let score = combine_mapqs(mapq(hits.first_of_pair(i)), mapq(hits.second_of_pair(i)));
        if score > best_mapq {
            best_mapq = score;
            best.clear();
        }
        if score == best_mapq {
            best.push(i);
        }
    }
    let chosen = if best.len() == 1 {
        best[0]
    } else {
        best[draw(random, best.len())]
    };
    hits.set_primary(chosen);
    Ok(())
}

/// `EarliestFragmentPrimaryAlignmentSelectionStrategy`.
fn earliest_fragment(
    hits: &mut HitsForInsert,
    random: &mut JavaRandom,
    sam: &dyn Fn(&RawRecord) -> String,
) -> Result<()> {
    let mut earliest = Vec::new();
    let mut earliest_base = i64::MAX;
    let mut best_mapq = -1;
    for i in 0..hits.num_hits() {
        let record = fragment(hits, i, sam)?;
        if record.flags() & UNMAPPED != 0 {
            continue;
        }
        let base = first_aligned_base(record);
        let quality = i32::from(record.mapping_quality());
        if base < earliest_base || (base == earliest_base && quality > best_mapq) {
            earliest.clear();
            earliest.push(i);
            earliest_base = base;
            best_mapq = quality;
        } else if base == earliest_base && quality == best_mapq {
            earliest.push(i);
        }
    }
    let chosen = if earliest.len() == 1 {
        earliest[0]
    } else if earliest.is_empty() {
        // `random.nextInt(0)`: Java's IllegalArgumentException.
        return Err(Error::Metric("bound must be positive".to_owned()));
    } else {
        earliest[draw(random, earliest.len())]
    };
    hits.set_primary(chosen);
    Ok(())
}

/// `HitsForInsert.getFragment(i)`: a paired hit is an error.
pub(crate) fn fragment<'h>(
    hits: &'h HitsForInsert,
    i: usize,
    sam: &dyn Fn(&RawRecord) -> String,
) -> Result<&'h RawRecord> {
    let record = hits.first_of_pair(i).ok_or_else(|| {
        Error::Metric(format!(
            "read {}: hit {i} has no fragment alignment (Picard: NullPointerException)",
            hits.representative()
                .map(|r| String::from_utf8_lossy(r.name()).into_owned())
                .unwrap_or_default()
        ))
    })?;
    if record.flags() & PAIRED != 0 {
        return Err(Error::Metric(format!(
            "getFragment called for paired read: {}",
            sam(record)
        )));
    }
    Ok(record)
}

/// `getIndexOfFirstAlignedBase`: the 1-based read position of the first
/// aligned base from the 5' end.
fn first_aligned_base(record: &RawRecord) -> i64 {
    let mut blocks = Vec::new();
    let mut read = 1i64;
    for (length, op) in record.cigar() {
        let length = i64::from(length);
        match op {
            0 | 7 | 8 => {
                blocks.push((read, length));
                read += length;
            }
            1 | 4 => read += length,
            _ => {}
        }
    }
    let read_length = record.sequence_length() as i64;
    if record.flags() & REVERSE != 0 {
        blocks
            .last()
            .map_or(0, |&(start, length)| read_length - (start + length - 1) + 1)
    } else {
        blocks.first().map_or(0, |&(start, _)| start)
    }
}

/// `BestEndMapqPrimaryAlignmentStrategy`.
fn best_end_mapq(hits: &mut HitsForInsert, random: &mut JavaRandom) -> Result<()> {
    sort_by_mapq(&mut hits.first);
    sort_by_mapq(&mut hits.second);
    best_to_head(&mut hits.first, random);
    best_to_head(&mut hits.second, random);
    hits.set_primary(0);
    let paired = hits
        .representative()
        .is_some_and(|r| r.flags() & PAIRED != 0);
    if paired {
        slide_second(hits);
    }
    Ok(())
}

/// `MapqComparator`, stable: unmapped last, then MAPQ descending in
/// `compareMapqs` order.
fn sort_by_mapq(list: &mut [Option<RawRecord>]) {
    list.sort_by(|a, b| {
        let (a, b) = (
            a.as_ref().expect("no None before the sort"),
            b.as_ref().expect("no None before the sort"),
        );
        match (a.flags() & UNMAPPED != 0, b.flags() & UNMAPPED != 0) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Greater,
            (false, true) => Ordering::Less,
            (false, false) => compare_mapqs(
                i32::from(a.mapping_quality()),
                i32::from(b.mapping_quality()),
            )
            .reverse(),
        }
    });
}

/// `randomlySelectPrimaryFromBest`: a draw over the records that share
/// the first record's MAPQ, even when it is alone, and the drawn one
/// swapped with the first.
fn best_to_head(list: &mut [Option<RawRecord>], random: &mut JavaRandom) {
    let Some(Some(first)) = list.first() else {
        return;
    };
    let best = first.mapping_quality();
    let tied = 1 + list[1..]
        .iter()
        .take_while(|r| r.as_ref().is_some_and(|r| r.mapping_quality() == best))
        .count();
    let chosen = draw(random, tied);
    list.swap(0, chosen);
}

/// The shift of both pair-unaware strategies: with more than one hit on
/// each end, `#first - 1` empty entries after the first of read 2, so the
/// secondary hits carry no mate.
fn slide_second(hits: &mut HitsForInsert) {
    if hits.first.len() <= 1 || hits.second.len() <= 1 {
        return;
    }
    for _ in 0..hits.first.len() - 1 {
        hits.second.insert(1, None);
    }
}

/// `getAlignmentEnd`.
fn alignment_end(record: &RawRecord) -> i64 {
    i64::from(record.alignment_start()) + i64::from(record.reference_length()) - 1
}

/// `MostDistantPrimaryAlignmentSelectionStrategy`.
fn most_distant(hits: &mut HitsForInsert, random: &mut JavaRandom) -> Result<()> {
    let unmapped = |r: &RawRecord| r.flags() & UNMAPPED != 0;
    let mut first_best = Best::default();
    let mut second_best = Best::default();
    let mut pair_best: (i64, i32, Vec<(usize, usize)>) = (-1, -1, Vec::new());
    for (i, record) in hits.first.iter().enumerate() {
        let record = record.as_ref().expect("no None before the strategy");
        if unmapped(record) {
            return Err(Error::Metric("IllegalStateException".to_owned()));
        }
        first_best.consider(i, record);
    }
    for (j, second) in hits.second.iter().enumerate() {
        let second = second.as_ref().expect("no None before the strategy");
        if unmapped(second) {
            return Err(Error::Metric("IllegalStateException".to_owned()));
        }
        second_best.consider(j, second);
        for (i, first) in hits.first.iter().enumerate() {
            let first = first.as_ref().expect("no None before the strategy");
            if first.reference_id() != second.reference_id() {
                continue;
            }
            let pair_mapq = combine_mapqs(
                i32::from(first.mapping_quality()),
                i32::from(second.mapping_quality()),
            );
            let start = first.alignment_start().min(second.alignment_start());
            let end = alignment_end(first).max(alignment_end(second));
            let distance = end - i64::from(start) + 1;
            let (best_distance, best_mapq, pairs) = &mut pair_best;
            if distance > *best_distance || (distance == *best_distance && pair_mapq > *best_mapq) {
                *best_distance = distance;
                *best_mapq = pair_mapq;
                pairs.clear();
                pairs.push((i, j));
            } else if distance == *best_distance && pair_mapq == *best_mapq {
                pairs.push((i, j));
            }
        }
    }
    let (first_pick, second_pick) = if pair_best.0 != -1 {
        let pairs = &pair_best.2;
        let (i, j) = pairs[draw(random, pairs.len())];
        (Some(i), Some(j))
    } else {
        let i = first_best.pick(random);
        let j = second_best.pick(random);
        (i, j)
    };
    if let Some(i) = first_pick {
        let chosen = hits.first.remove(i);
        hits.first.insert(0, chosen);
    }
    if let Some(j) = second_pick {
        let chosen = hits.second.remove(j);
        hits.second.insert(0, chosen);
    }
    hits.set_primary(0);
    slide_second(hits);
    Ok(())
}

/// `BestEndAlignmentsAccumulator`: the hits of one end with the best MAPQ
/// in `compareMapqs` order.
#[derive(Default)]
struct Best {
    mapq: Option<i32>,
    indices: Vec<usize>,
}

impl Best {
    fn consider(&mut self, i: usize, record: &RawRecord) {
        let quality = i32::from(record.mapping_quality());
        match self.mapq {
            None => {
                self.mapq = Some(quality);
                self.indices.push(i);
            }
            Some(best) => match compare_mapqs(best, quality) {
                Ordering::Less => {
                    self.mapq = Some(quality);
                    self.indices.clear();
                    self.indices.push(i);
                }
                Ordering::Equal => self.indices.push(i),
                Ordering::Greater => {}
            },
        }
    }

    fn pick(&self, random: &mut JavaRandom) -> Option<usize> {
        self.mapq?;
        Some(self.indices[draw(random, self.indices.len())])
    }
}
