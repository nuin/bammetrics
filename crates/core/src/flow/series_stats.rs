//! `picard.util.SeriesStats`: the mean and the percentiles of a series of
//! doubles, the percentiles over a `TreeMap<Double, AtomicLong>` of the
//! distinct values and their counts.

use std::cmp::Ordering;
use std::collections::BTreeMap;

/// A double ordered as `Double.compareTo` orders it (`-0.0` before `0.0`).
#[derive(Clone, Copy, Debug)]
struct Key(f64);

impl PartialEq for Key {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Key {}

impl PartialOrd for Key {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Key {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0)
    }
}

#[derive(Clone, Debug, Default)]
pub struct SeriesStats {
    last: f64,
    count: i32,
    sum: f64,
    bins: BTreeMap<Key, i64>,
}

impl SeriesStats {
    pub fn add(&mut self, value: f64) {
        self.last = value;
        self.sum += value;
        self.count += 1;
        *self.bins.entry(Key(value)).or_insert(0) += 1;
    }

    pub fn count(&self) -> i32 {
        self.count
    }

    /// `getMean`: the sum over the count, NaN for no value.
    pub fn mean(&self) -> f64 {
        if self.count == 0 {
            f64::NAN
        } else {
            self.sum / f64::from(self.count)
        }
    }

    /// `getMedian`: the 50th percentile.
    pub fn median(&self) -> f64 {
        self.percentile(50.0)
    }

    /// `getPercentile`: NaN for no value, the value for one; else the bin
    /// that covers index `(int)(count * p / 100)` of the sorted values, or
    /// the largest value past the last bin.
    pub fn percentile(&self, percentile: f64) -> f64 {
        match self.count {
            0 => f64::NAN,
            1 => self.last,
            count => {
                let wanted = (f64::from(count) * percentile / 100.0) as i32;
                let wanted = i64::from(wanted);
                let mut index = 0i64;
                for (key, &size) in &self.bins {
                    if wanted >= index && wanted < index + size {
                        return key.0;
                    }
                    index += size;
                }
                self.bins
                    .last_key_value()
                    .map_or(f64::NAN, |(key, _)| key.0)
            }
        }
    }
}
