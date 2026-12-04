//! The order `java.util.Arrays.parallelSort(a, from, to, cmp)` leaves
//! objects in (JDK 27, `ArraysParallelSortHelpers.FJObject`), which
//! htsjdk's `SortingCollection` sorts each run of records with.
//!
//! - At most 8,192 items, or a common pool of parallelism 1, take
//!   `TimSort`: a stable sort.
//! - Past that the range is cut in quarters down to a granularity of
//!   `n / (4 p)` items (at least 8,192), each sorted stably, then merged in
//!   pairs. A merge cuts the larger run at its middle item and finds in the
//!   smaller run the first item not less than it. When the right run is
//!   the larger, an item of the left run equal to the middle item goes
//!   after the right items before the middle: equal items can leave their
//!   input order. The tasks write disjoint ranges, so the order depends on
//!   `n` and `p` alone, never on the threads; it is computed here in one
//!   thread.
//! - `p` is `ForkJoinPool.getCommonPoolParallelism()`: the processors the
//!   process may use, less one, at least 1 ([`common_parallelism`]). A
//!   Picard run on a machine of another size orders equal records
//!   otherwise.

use std::cmp::Ordering;

/// `Arrays.MIN_ARRAY_SORT_GRAN`.
const MIN_ARRAY_SORT_GRAN: usize = 1 << 13;

/// `ForkJoinPool.getCommonPoolParallelism()` with no system property:
/// `max(1, availableProcessors() - 1)`.
pub fn common_parallelism() -> usize {
    std::thread::available_parallelism()
        .map_or(1, |n| n.get())
        .saturating_sub(1)
        .max(1)
}

/// The indexes of `keys` in the order `parallelSort` leaves the items
/// whose keys they are, under `cmp`, with common pool parallelism `p`.
pub fn order<K>(keys: &[K], p: usize, cmp: impl Fn(&K, &K) -> Ordering + Copy) -> Vec<u32> {
    let n = keys.len();
    let mut a: Vec<u32> = (0..n as u32).collect();
    let by = |x: &u32, y: &u32| cmp(&keys[*x as usize], &keys[*y as usize]);
    if n <= MIN_ARRAY_SORT_GRAN || p <= 1 {
        a.sort_by(by);
        return a;
    }
    // `n / (p << 2)` in Java `int` arithmetic: `p` is at most 32,767.
    let g = (n / (p.min(32_767) << 2)).max(MIN_ARRAY_SORT_GRAN);
    let mut w = vec![0u32; n];
    sorter(&mut a, &mut w, 0, n, 0, g, &by);
    a
}

/// `FJObject.Sorter`: `a[b..b + n]` sorted, `w[wb..wb + n]` the work
/// space. Quarters sorted, the first two merged into `w`, the last two
/// into `w`, then both halves back into `a`.
fn sorter(
    a: &mut [u32],
    w: &mut [u32],
    b: usize,
    n: usize,
    wb: usize,
    g: usize,
    by: &impl Fn(&u32, &u32) -> Ordering,
) {
    if n <= g {
        a[b..b + n].sort_by(by);
        return;
    }
    let h = n >> 1;
    let q = h >> 1;
    let u = h + q;
    sorter(a, w, b, q, wb, g, by);
    sorter(a, w, b + q, h - q, wb + q, g, by);
    sorter(a, w, b + h, q, wb + h, g, by);
    sorter(a, w, b + u, n - u, wb + u, g, by);
    merger(a, w, (b, q), (b + q, h - q), wb, g, by);
    merger(a, w, (b + h, q), (b + u, n - u), wb + h, g, by);
    merger(w, a, (wb, h), (wb + h, n - h), b, g, by);
}

/// `FJObject.Merger`: the sorted runs `src[left]` and `src[right]` (start,
/// length) merged into `dst` from `k`. While the larger run is over `g`
/// items it is cut at its middle item, the smaller at the first item not
/// less than that, and the upper parts merge on their own.
fn merger(
    src: &[u32],
    dst: &mut [u32],
    (lb, mut ln): (usize, usize),
    (rb, mut rn): (usize, usize),
    k: usize,
    g: usize,
    by: &impl Fn(&u32, &u32) -> Ordering,
) {
    loop {
        let (lh, rh);
        if ln >= rn {
            if ln <= g {
                break;
            }
            lh = ln >> 1;
            rh = first_not_less(src, rb, rn, &src[lb + lh], by);
        } else {
            if rn <= g {
                break;
            }
            rh = rn >> 1;
            lh = first_not_less(src, lb, ln, &src[rb + rh], by);
        }
        merger(
            src,
            dst,
            (lb + lh, ln - lh),
            (rb + rh, rn - rh),
            k + lh + rh,
            g,
            by,
        );
        ln = lh;
        rn = rh;
    }
    let (mut l, mut r, mut k) = (lb, rb, k);
    let (lf, rf) = (lb + ln, rb + rn);
    while l < lf && r < rf {
        if by(&src[l], &src[r]) != Ordering::Greater {
            dst[k] = src[l];
            l += 1;
        } else {
            dst[k] = src[r];
            r += 1;
        }
        k += 1;
    }
    let rest = if r < rf { &src[r..rf] } else { &src[l..lf] };
    dst[k..k + rest.len()].copy_from_slice(rest);
}

/// The first index `i` of `src[base..base + len]` with `split <= src[base +
/// i]`, by Java's binary search of the merger.
fn first_not_less(
    src: &[u32],
    base: usize,
    len: usize,
    split: &u32,
    by: &impl Fn(&u32, &u32) -> Ordering,
) -> usize {
    let (mut lo, mut hi) = (0, len);
    while lo < hi {
        let mid = (lo + hi) >> 1;
        if by(split, &src[base + mid]) != Ordering::Greater {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

#[cfg(test)]
mod tests {
    use super::*;

    fn keys(n: usize, distinct: u32, seed: u64) -> Vec<u32> {
        let mut state = seed;
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state % u64::from(distinct)) as u32
            })
            .collect()
    }

    #[test]
    fn small_ranges_and_one_thread_sort_stably() {
        let k = keys(8192, 50, 3);
        let stable = |p| {
            let o = order(&k, p, |a, b| a.cmp(b));
            o.windows(2).all(|w| {
                let (x, y) = (w[0] as usize, w[1] as usize);
                k[x] < k[y] || (k[x] == k[y] && x < y)
            })
        };
        assert!(stable(19));
        let big = keys(100_000, 50, 3);
        let o = order(&big, 1, |a, b| a.cmp(b));
        assert!(
            o.windows(2)
                .all(|w| (big[w[0] as usize], w[0]) < (big[w[1] as usize], w[1]))
        );
    }

    #[test]
    fn large_ranges_are_sorted_and_may_move_equal_items() {
        let k = keys(600_000, 3000, 11);
        let o = order(&k, 19, |a, b| a.cmp(b));
        let mut seen = vec![false; k.len()];
        for &i in &o {
            assert!(!seen[i as usize]);
            seen[i as usize] = true;
        }
        assert!(o.windows(2).all(|w| k[w[0] as usize] <= k[w[1] as usize]));
        // The merge's cut leaves some equal items out of input order.
        assert!(
            o.windows(2)
                .any(|w| k[w[0] as usize] == k[w[1] as usize] && w[0] > w[1])
        );
    }
}
