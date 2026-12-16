//! `LiftOver.liftOver` and `LiftOver.diagnosticLiftover`.

use super::{Chain, ChainSet, Lifted, Query};
use crate::error::{Error, Result};
use crate::java;

/// `LiftOver` over a [`ChainSet`]: the below-threshold log switch and
/// counter, and the log lines through the caller's closure.
pub struct Lifter<'c> {
    set: &'c ChainSet,
    /// `setShouldLogFailedIntervalsBelowThreshold`; true by default.
    pub log_failed: bool,
    failed_below_threshold: u64,
    log: Box<dyn FnMut(&str) + 'c>,
}

/// `LiftOver.TargetIntersection`.
struct Intersection {
    length: i32,
    start_offset: i32,
    offset_from_end: i32,
    first: usize,
    last: usize,
}

/// `Interval.getName()` in string concatenation.
fn name_or_null(name: Option<&str>) -> &str {
    name.unwrap_or("null")
}

/// `Interval.length()`.
fn length(q: &Query) -> i32 {
    q.end.wrapping_sub(q.start).wrapping_add(1)
}

fn zero_length(q: &Query) -> Error {
    Error::Metric(format!(
        "Zero-length interval cannot be lifted over.  Interval: {}",
        name_or_null(q.name)
    ))
}

fn strand(negative: bool) -> char {
    if negative { '-' } else { '+' }
}

impl<'c> Lifter<'c> {
    pub fn new(set: &'c ChainSet, log: impl FnMut(&str) + 'c) -> Self {
        Self {
            set,
            log_failed: true,
            failed_below_threshold: 0,
            log: Box::new(log),
        }
    }

    /// `liftOver(interval, minMatch)`: the lifted interval, or `None` when
    /// no chain, or more than one, holds `minMatch` of its bases.
    pub fn lift(&mut self, q: &Query, min_match: f64) -> Result<Option<Lifted>> {
        let length = length(q);
        if length == 0 {
            return Err(zero_length(q));
        }
        let min_match_size = min_match * f64::from(length);
        let set = self.set;
        let mut hit: Option<(&Chain, Intersection)> = None;
        let mut below = false;
        for i in set.overlaps(q.contig, q.start, q.end) {
            let chain = set.chain(i);
            let Some(candidate) = target_intersection(chain, q.start, q.end)? else {
                continue;
            };
            if f64::from(candidate.length) >= min_match_size {
                if hit.is_some() {
                    return Ok(None);
                }
                hit = Some((chain, candidate));
            } else {
                below = true;
                if self.log_failed {
                    let line = format!(
                        "Interval {} failed to match chain {} because intersection length {} < minMatchSize {} ({} < {})",
                        name_or_null(q.name),
                        chain.id,
                        candidate.length,
                        java::double_to_string(min_match_size),
                        java::float_to_string(candidate.length as f32 / length as f32),
                        java::double_to_string(min_match),
                    );
                    (self.log)(&line);
                }
            }
        }
        match hit {
            None => {
                if below {
                    self.failed_below_threshold += 1;
                }
                Ok(None)
            }
            Some((chain, intersection)) => {
                to_interval(chain, &intersection, q.negative, q.name).map(Some)
            }
        }
    }

    /// `diagnosticLiftover(interval)` as `PartialLiftover.toString` prints
    /// each entry: one line per overlapping chain.
    pub fn diagnostic(&self, q: &Query) -> Result<Vec<String>> {
        let length = length(q);
        if length == 0 {
            return Err(zero_length(q));
        }
        let mut lines = Vec::new();
        for i in self.set.overlaps(q.contig, q.start, q.end) {
            let chain = self.set.chain(i);
            let (chain_start, chain_end) = chain.from_interval();
            let (start, end) = (q.start.max(chain_start), q.end.min(chain_end));
            let from = format!(
                "{}:{start}-{end}\t{}\t{} intersection null (len {})",
                q.contig,
                strand(q.negative),
                name_or_null(q.name),
                end.wrapping_sub(start).wrapping_add(1),
            );
            let line = match target_intersection(chain, start, end)? {
                None => format!("{from}=>null using chain {}", chain.id),
                Some(intersection) => {
                    let to = to_interval(chain, &intersection, q.negative, q.name)?;
                    format!(
                        "{from}=>{}:{}-{}\t{}\t{}({}) using chain {} ; pct matched {}",
                        to.contig,
                        to.start,
                        to.end,
                        strand(to.negative),
                        q.name.unwrap_or("."),
                        strand(to.negative),
                        chain.id,
                        java::float_to_string(intersection.length as f32 / length as f32),
                    )
                }
            };
            lines.push(line);
        }
        Ok(lines)
    }

    /// `getFailedIntervalsBelowThreshold`: intervals that lifted on no
    /// chain and fell short on at least one.
    pub fn failed_below_threshold(&self) -> u64 {
        self.failed_below_threshold
    }
}

/// `targetIntersection(chain, interval)` for the 1-based closed
/// `start..=end`: the bases of the chain's blocks inside it.
fn target_intersection(chain: &Chain, start: i32, end: i32) -> Result<Option<Intersection>> {
    let start = start.wrapping_sub(1);
    let blocks = chain.blocks();
    // htsjdk's loop skips the blocks that end at or before `start`; in an
    // ordered chain they are a prefix.
    let from = if chain.ordered() {
        blocks.partition_point(|b| b.from_end() <= start)
    } else {
        0
    };
    let mut found: Option<Intersection> = None;
    for (i, block) in blocks.iter().enumerate().skip(from) {
        if block.from_start >= end {
            break;
        } else if block.from_end() <= start {
            continue;
        }
        let entry = found.get_or_insert(Intersection {
            length: 0,
            start_offset: if start > block.from_start {
                start.wrapping_sub(block.from_start)
            } else {
                0
            },
            offset_from_end: 0,
            first: i,
            last: i,
        });
        entry.last = i;
        entry.offset_from_end = if block.from_end() > end {
            block.from_end().wrapping_sub(end)
        } else {
            0
        };
        let this = end
            .min(block.from_end())
            .wrapping_sub(start.max(block.from_start));
        if this <= 0 {
            return Err(Error::Metric(
                "Should have been some intersection.".to_owned(),
            ));
        }
        entry.length = entry.length.wrapping_add(this);
    }
    Ok(found.filter(|f| f.length != 0))
}

/// `createToInterval`.
fn to_interval(
    chain: &Chain,
    intersection: &Intersection,
    negative: bool,
    name: Option<&str>,
) -> Result<Lifted> {
    let blocks = chain.blocks();
    let mut to_start = blocks[intersection.first]
        .to_start
        .wrapping_add(intersection.start_offset);
    let mut to_end = blocks[intersection.last]
        .to_end()
        .wrapping_sub(intersection.offset_from_end);
    if to_end <= to_start || to_start < 0 {
        return Err(Error::Metric(format!(
            "Something strange lifting over interval {}",
            name_or_null(name)
        )));
    }
    if chain.to_negative {
        (to_start, to_end) = (
            chain.to_size.wrapping_sub(to_end),
            chain.to_size.wrapping_sub(to_start),
        );
    }
    Ok(Lifted {
        contig: chain.to_name.clone(),
        start: to_start.wrapping_add(1),
        end: to_end,
        negative: negative != chain.to_negative,
    })
}
