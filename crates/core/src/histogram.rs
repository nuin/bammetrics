//! Picard `Histogram<Integer>`: a sorted map from key to a double count.
//!
//! Every statistic iterates bins in ascending key order, as Java's `TreeMap`
//! does, so medians and modes match Picard bin for bin.

use std::collections::BTreeMap;
use std::ops::Bound;

#[derive(Clone, Default, Debug, PartialEq)]
pub struct Histogram {
    bins: BTreeMap<i64, f64>,
}

impl Histogram {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn increment(&mut self, key: i64) {
        self.increment_by(key, 1.0);
    }

    pub fn increment_by(&mut self, key: i64, by: f64) {
        *self.bins.entry(key).or_insert(0.0) += by;
    }

    pub fn is_empty(&self) -> bool {
        self.bins.is_empty()
    }

    /// Sum of all bin counts (`Histogram.getCount`).
    pub fn count(&self) -> f64 {
        self.bins.values().sum()
    }

    /// `Histogram.getSum`: sum(count * key), in ascending key order.
    pub fn sum(&self) -> f64 {
        self.bins.iter().fold(0.0, |s, (&k, &c)| s + c * k as f64)
    }

    /// Smallest key present. Picard's `getMin` returns a key, not a count.
    pub fn min(&self) -> Option<i64> {
        self.bins.keys().next().copied()
    }

    /// Largest key present (`getMax`).
    pub fn max(&self) -> Option<i64> {
        self.bins.keys().next_back().copied()
    }

    pub fn get(&self, key: i64) -> Option<f64> {
        self.bins.get(&key).copied()
    }

    /// Keys present, ascending.
    pub fn keys(&self) -> impl Iterator<Item = i64> + '_ {
        self.bins.keys().copied()
    }

    /// `Histogram.getMean`: sum(key * count) / sum(count). NaN when empty.
    pub fn mean(&self) -> f64 {
        let (weighted, total) = self
            .bins
            .iter()
            .fold((0.0, 0.0), |(w, t), (&k, &c)| (w + k as f64 * c, t + c));
        weighted / total
    }

    /// `Histogram.getStandardDeviation`: sample SD with denominator count - 1.
    pub fn standard_deviation(&self) -> f64 {
        let mean = self.mean();
        let (count, squares) = self.bins.iter().fold((0.0, 0.0), |(n, s), (&k, &c)| {
            (n + c, s + c * (k as f64 - mean).powi(2))
        });
        (squares / (count - 1.0)).sqrt()
    }

    /// `Histogram.getSumOfValues`: the counts added in ascending key order.
    pub fn sum_of_values(&self) -> f64 {
        self.bins.values().fold(0.0, |s, &c| s + c)
    }

    /// `Histogram.getMeanBinSize`: the sum of the counts over the number of
    /// bins; NaN with no bin.
    pub fn mean_bin_size(&self) -> f64 {
        self.sum_of_values() / self.bins.len() as f64
    }

    /// `Histogram.getStandardDeviationBinSize(mean)`: the counts' spread
    /// around `mean`, `Math.pow(count - mean, 2)` summed in key order over
    /// `max(1, bins - 1)`.
    pub fn standard_deviation_bin_size(&self, mean: f64) -> f64 {
        let total = self.bins.values().fold(0.0, |s, &c| {
            let d = c - mean;
            s + d * d
        });
        (total / (self.bins.len().saturating_sub(1).max(1)) as f64).sqrt()
    }

    /// `Histogram.addHistogram`: every bin of `other` added to this one.
    pub fn add_histogram(&mut self, other: &Histogram) {
        for (&key, &count) in &other.bins {
            self.increment_by(key, count);
        }
    }

    /// `Histogram.divideByHistogram`: bin by bin `this / divisor`, `None`
    /// where the key sets differ (Picard's `Attempting to divide Histograms
    /// with non-identical bins`).
    pub fn divide_by(&self, divisor: &Histogram) -> Option<Histogram> {
        if !self.bins.keys().eq(divisor.bins.keys()) {
            return None;
        }
        let bins = self
            .bins
            .iter()
            .zip(divisor.bins.values())
            .map(|((&key, &a), &b)| (key, a / b))
            .collect();
        Some(Histogram { bins })
    }

    /// `Histogram.getMode`: key of the largest count. A bin replaces the
    /// current mode only when strictly greater, so ties keep the lowest key.
    pub fn mode(&self) -> Option<i64> {
        let mut best: Option<(i64, f64)> = None;
        for (&k, &c) in &self.bins {
            if best.is_none_or(|(_, bc)| c > bc) {
                best = Some((k, c));
            }
        }
        best.map(|(k, _)| k)
    }

    /// `Histogram.getMedian`. Even count: mean of the bins holding items
    /// count/2 and count/2 + 1. Odd count: both picks are the same bin.
    /// A count of exactly 1 returns the first key, even when that bin is
    /// empty and the item sits in a later one.
    pub fn median(&self) -> f64 {
        let count = self.count();
        if count == 0.0 {
            return 0.0;
        }
        if count == 1.0 {
            return self.min().map_or(0.0, |k| k as f64);
        }
        let (mid_low, mid_high) = if (count as i64) % 2 == 0 {
            (count / 2.0, count / 2.0 + 1.0)
        } else {
            let mid = (count / 2.0).ceil();
            (mid, mid)
        };
        let mut running = 0.0;
        let (mut low_value, mut high_value) = (None, None);
        for (&k, &c) in &self.bins {
            running += c;
            if low_value.is_none() && running >= mid_low {
                low_value = Some(k as f64);
            }
            if high_value.is_none() && running >= mid_high {
                high_value = Some(k as f64);
            }
            if high_value.is_some() {
                break;
            }
        }
        match (low_value, high_value) {
            (Some(l), Some(h)) => (l + h) / 2.0,
            // Unreachable for non-empty bins; 0 matches the empty case.
            _ => 0.0,
        }
    }

    /// `Histogram.getMedianAbsoluteDeviation`: the median of a histogram keyed
    /// by |key - median|. The median can be a half integer, so deviations are
    /// keyed doubled (always integral) and halved at the end.
    pub fn median_absolute_deviation(&self) -> f64 {
        let median = self.median();
        let mut deviations = Histogram::new();
        for (&k, &c) in &self.bins {
            let doubled = ((k as f64 - median).abs() * 2.0).round() as i64;
            deviations.increment_by(doubled, c);
        }
        deviations.median() / 2.0
    }

    /// `Histogram.getPercentile`: the first key at which the running count
    /// reaches `percentile` of the total. `None` when the total is 0, where
    /// htsjdk throws.
    pub fn percentile(&self, percentile: f64) -> Option<f64> {
        let total = self.count();
        if total == 0.0 {
            return None;
        }
        let mut so_far = 0.0;
        self.bins.iter().find_map(|(&k, &c)| {
            so_far += c;
            (so_far / total >= percentile).then_some(k as f64)
        })
    }

    /// Number of bins (`Histogram.size`), empty ones included.
    pub fn len(&self) -> usize {
        self.bins.len()
    }

    /// `Histogram.trimByWidth`: drop every bin whose key exceeds `width`.
    pub fn trim_by_width(&mut self, width: i64) {
        self.bins.retain(|&k, _| k <= width);
    }

    /// `Histogram.trimByTailLimit`: keep every bin up to the mode, then
    /// each bin after it while its key follows the previous bin's key by
    /// exactly 1 and its count is at least the mode's count / `tail_limit`
    /// (a double division: 0 keeps nothing past the mode, a negative limit
    /// keeps every consecutive bin). The first bin that fails ends the
    /// walk, and every later bin is dropped with it.
    pub fn trim_by_tail_limit(&mut self, tail_limit: i64) {
        let Some(mode) = self.mode() else {
            return;
        };
        let minimum = self.bins[&mode] / tail_limit as f64;
        let mut last = mode;
        let cut = self
            .bins
            .range((Bound::Excluded(mode), Bound::Unbounded))
            .find_map(|(&key, &count)| {
                let stop = key != last + 1 || count < minimum;
                last = key;
                stop.then_some(key)
            });
        if let Some(cut) = cut {
            self.bins.split_off(&cut);
        }
    }
}

#[cfg(test)]
mod tests {
    /// htsjdk `getMeanBinSize`, `getStandardDeviationBinSize` and
    /// `divideByHistogram` on the per-tile counts of the basecalling probe:
    /// tiles of 1 and 2 PF clusters out of 2 and 4.
    #[test]
    fn histogram_mean_sd() {
        let mut total = super::Histogram::new();
        let mut pf = super::Histogram::new();
        total.increment_by(1101, 2.0);
        total.increment_by(1102, 4.0);
        pf.increment_by(1101, 1.0);
        pf.increment_by(1102, 2.0);
        pf.increment_by(1102, 1.0);
        assert_eq!(total.mean_bin_size(), 3.0);
        assert_eq!(total.standard_deviation_bin_size(3.0), 2f64.sqrt());
        let pct = pf.divide_by(&total).expect("same keys");
        assert_eq!(pct.mean_bin_size(), 0.625);
        assert_eq!(pct.standard_deviation_bin_size(0.625), (0.03125f64).sqrt());
        let mut one = super::Histogram::new();
        one.increment_by(7, 5.0);
        assert_eq!(one.standard_deviation_bin_size(one.mean_bin_size()), 0.0);
        assert!(super::Histogram::new().mean_bin_size().is_nan());
        assert_eq!(
            super::Histogram::new().standard_deviation_bin_size(f64::NAN),
            0.0
        );
        one.add_histogram(&total);
        assert_eq!(one.keys().collect::<Vec<_>>(), [7, 1101, 1102]);
        assert!(one.divide_by(&total).is_none());
    }

    use super::*;

    fn hist(items: &[(i64, f64)]) -> Histogram {
        let mut h = Histogram::new();
        for &(k, c) in items {
            h.increment_by(k, c);
        }
        h
    }

    #[test]
    fn empty_histogram() {
        let h = Histogram::new();
        assert!(h.is_empty());
        assert_eq!(h.count(), 0.0);
        assert_eq!(h.median(), 0.0);
        assert_eq!(h.min(), None);
        assert_eq!(h.max(), None);
        assert_eq!(h.mode(), None);
        assert!(h.mean().is_nan());
    }

    #[test]
    fn single_item_median_is_its_key() {
        assert_eq!(hist(&[(7, 1.0)]).median(), 7.0);
    }

    #[test]
    fn single_item_median_is_the_first_key_even_if_empty() {
        // htsjdk returns values().iterator().next() when the count is 1.
        assert_eq!(hist(&[(0, 0.0), (1, 0.0), (5, 1.0)]).median(), 0.0);
    }

    #[test]
    fn percentile_is_first_key_reaching_the_fraction() {
        let h = hist(&[(0, 1.0), (3, 0.0), (4, 3.0), (9, 1.0)]);
        assert_eq!(h.percentile(0.2), Some(0.0));
        assert_eq!(h.percentile(0.21), Some(4.0));
        assert_eq!(h.percentile(0.9), Some(9.0));
        assert_eq!(Histogram::new().percentile(0.2), None);
        assert_eq!(h.len(), 4);
    }

    #[test]
    fn odd_count_median_is_middle_item() {
        // items 1,2,2,9,9: item 3 is a 2
        assert_eq!(hist(&[(1, 1.0), (2, 2.0), (9, 2.0)]).median(), 2.0);
    }

    #[test]
    fn even_count_median_averages_two_middle_items() {
        // items 1,2,4,9: middle items 2 and 4
        assert_eq!(
            hist(&[(1, 1.0), (2, 1.0), (4, 1.0), (9, 1.0)]).median(),
            3.0
        );
    }

    #[test]
    fn even_count_median_inside_one_bin() {
        // items 5,5,5,5: both middle picks land in the same bin
        assert_eq!(hist(&[(5, 4.0)]).median(), 5.0);
    }

    #[test]
    fn half_integer_median() {
        // items 10,11: median 10.5
        let h = hist(&[(10, 1.0), (11, 1.0)]);
        assert_eq!(h.median(), 10.5);
    }

    #[test]
    fn mad_with_half_integer_median_is_exact() {
        // items 10,11: median 10.5, deviations 0.5 and 0.5, MAD 0.5
        let h = hist(&[(10, 1.0), (11, 1.0)]);
        assert_eq!(h.median_absolute_deviation(), 0.5);
    }

    #[test]
    fn mad_integer_median() {
        // items 1,2,3,4,100: median 3, deviations 2,1,0,1,97, sorted 0,1,1,2,97
        let h = hist(&[(1, 1.0), (2, 1.0), (3, 1.0), (4, 1.0), (100, 1.0)]);
        assert_eq!(h.median(), 3.0);
        assert_eq!(h.median_absolute_deviation(), 1.0);
    }

    #[test]
    fn mode_tie_keeps_lowest_key() {
        assert_eq!(hist(&[(3, 2.0), (8, 2.0), (9, 1.0)]).mode(), Some(3));
    }

    #[test]
    fn mean_and_sample_sd() {
        // items 2,4,4,4,5,5,7,9: mean 5, sum of squares 32, SD sqrt(32/7)
        let h = hist(&[(2, 1.0), (4, 3.0), (5, 2.0), (7, 1.0), (9, 1.0)]);
        assert_eq!(h.mean(), 5.0);
        assert!((h.standard_deviation() - (32.0f64 / 7.0).sqrt()).abs() < 1e-12);
    }

    #[test]
    fn min_max_are_keys_not_counts() {
        let h = hist(&[(5, 100.0), (50, 1.0)]);
        assert_eq!((h.min(), h.max()), (Some(5), Some(50)));
    }

    #[test]
    fn trim_by_tail_limit_walks_consecutive_bins_past_the_mode() {
        // Mode 10 (count 8). 11 and 12 follow and hold at least 8 / 4 = 2;
        // 13 holds 1, so 13 and everything after it go. Bins below the
        // mode stay whatever their count.
        let mut h = hist(&[
            (2, 1.0),
            (10, 8.0),
            (11, 3.0),
            (12, 2.0),
            (13, 1.0),
            (14, 5.0),
        ]);
        h.trim_by_tail_limit(4);
        assert_eq!(h.keys().collect::<Vec<_>>(), [2, 10, 11, 12]);
        // A gap after the mode ends the walk even with a large count.
        let mut gap = hist(&[(10, 8.0), (12, 8.0)]);
        gap.trim_by_tail_limit(10_000);
        assert_eq!(gap.keys().collect::<Vec<_>>(), [10]);
        // Limit 0: the minimum is infinite, nothing past the mode stays.
        let mut zero = hist(&[(10, 8.0), (11, 8.0)]);
        zero.trim_by_tail_limit(0);
        assert_eq!(zero.keys().collect::<Vec<_>>(), [10]);
        // A negative limit keeps every consecutive bin.
        let mut negative = hist(&[(10, 8.0), (11, 1.0), (12, 1.0)]);
        negative.trim_by_tail_limit(-1);
        assert_eq!(negative.keys().collect::<Vec<_>>(), [10, 11, 12]);
        let mut empty = Histogram::new();
        empty.trim_by_tail_limit(10);
        assert!(empty.is_empty());
    }

    #[test]
    fn trim_by_width_keeps_keys_up_to_width() {
        let mut h = hist(&[(1, 1.0), (10, 1.0), (11, 1.0)]);
        h.trim_by_width(10);
        assert_eq!((h.min(), h.max()), (Some(1), Some(10)));
    }

    /// Trap 4: an even count gives a half-integer median, so the deviations
    /// are `x.5`. Items 10,11,12,13: median 11.5, deviations 1.5,.5,.5,1.5,
    /// MAD (0.5 + 1.5) / 2 = 1. Rounding each deviation to an integer first
    /// gives 2,1,1,2 and a MAD of 1.5.
    #[test]
    fn trap_4_even_count_mad_keeps_half_integer_deviations() {
        let h = hist(&[(10, 1.0), (11, 1.0), (12, 1.0), (13, 1.0)]);
        assert_eq!(h.median(), 11.5);
        assert_eq!(h.median_absolute_deviation(), 1.0);
        // The same shape with weights: 20 x 300, 10 x 301 -> median 300.5.
        let weighted = hist(&[(300, 20.0), (301, 20.0)]);
        assert_eq!(weighted.median(), 300.5);
        assert_eq!(weighted.median_absolute_deviation(), 0.5);
    }

    /// Trap 5: `min`/`max` return keys. A bin with a count of 0 still has a key.
    #[test]
    fn trap_5_min_max_are_keys_even_for_empty_bins() {
        let h = hist(&[(3, 0.0), (40, 7.0), (900, 1.0)]);
        assert_eq!((h.min(), h.max()), (Some(3), Some(900)));
    }

    /// Trap 6: the sample SD divides by n - 1. Items 1,3: mean 2, squares 2,
    /// SD sqrt(2), where a population SD would be 1. One item is 0/0 = NaN.
    #[test]
    fn trap_6_sample_sd_divides_by_n_minus_one() {
        let h = hist(&[(1, 1.0), (3, 1.0)]);
        assert!((h.standard_deviation() - 2.0f64.sqrt()).abs() < 1e-15);
        assert!(hist(&[(5, 1.0)]).standard_deviation().is_nan());
    }

    /// Trap 7: on equal counts the mode is the lowest key, however many
    /// bins tie and whatever order they were added in.
    #[test]
    fn trap_7_mode_ties_resolve_to_the_lowest_key() {
        assert_eq!(hist(&[(9, 4.0), (2, 4.0), (5, 4.0)]).mode(), Some(2));
        assert_eq!(hist(&[(9, 4.0), (2, 3.0)]).mode(), Some(9));
    }
}
