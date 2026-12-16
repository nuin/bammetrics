//! The iteration order of a `java.util.concurrent.ConcurrentHashMap` filled
//! from one thread by `putAll` of one map after another, as
//! `FingerprintChecker.fingerprintFiles` fills its `retval` at
//! `NUM_THREADS=1` (OpenJDK 27 source).
//!
//! The steps kept: the constructor's table size (`tableSizeFor(1 + n /
//! 0.75f)`), the table made by the first `putVal` (`initTable`), `putAll`'s
//! `tryPresize(size() + m.size())` once a table exists, `putVal` appending a new key at its bin's tail,
//! `treeifyBin` growing a table under 64 slots through `tryPresize(n << 1)`,
//! `addCount`'s resize once the count reaches `sizeCtl`, and `transfer`'s
//! split of a bin at its `lastRun` node: the nodes before `lastRun` are
//! prepended to their half, so their order reverses.

/// `ConcurrentHashMap.MAXIMUM_CAPACITY`.
const MAXIMUM_CAPACITY: usize = 1 << 30;
/// `TREEIFY_THRESHOLD`: a bin whose walk passed this many nodes is treeified.
const TREEIFY_THRESHOLD: usize = 8;
/// `MIN_TREEIFY_CAPACITY`: a smaller table grows instead.
const MIN_TREEIFY_CAPACITY: usize = 64;

/// `ConcurrentHashMap.spread`: the hash with its upper half folded in, sign
/// bit cleared.
fn spread(hash: i32) -> u32 {
    ((hash ^ ((hash as u32) >> 16) as i32) as u32) & 0x7fff_ffff
}

/// `tableSizeFor(c)`: the power of two at or above `c`, 1 for 0 or 1.
fn table_size_for(c: usize) -> usize {
    c.max(1).next_power_of_two().min(MAXIMUM_CAPACITY)
}

struct Table {
    hashes: Vec<u32>,
    /// `None` until the table is made.
    bins: Option<Vec<Vec<usize>>>,
    /// `sizeCtl`: the size to make before the table exists, then the count
    /// at which it doubles.
    size_ctl: usize,
    count: usize,
}

impl Table {
    /// `transfer`: every bin split into the bins `i` and `i + n` of a table
    /// twice the size; `sizeCtl` becomes three quarters of the new size.
    fn transfer(&mut self) {
        let bins = self.bins.as_ref().expect("a table");
        let n = bins.len();
        let mut next: Vec<Vec<usize>> = vec![Vec::new(); n * 2];
        for (i, bin) in bins.iter().enumerate() {
            let Some(&first) = bin.first() else {
                continue;
            };
            let bit = |key: usize| self.hashes[key] as usize & n;
            let mut run_bit = bit(first);
            let mut last_run = 0;
            for (at, &key) in bin.iter().enumerate().skip(1) {
                let b = bit(key);
                if b != run_bit {
                    run_bit = b;
                    last_run = at;
                }
            }
            let (mut low, mut high): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
            let tail = &bin[last_run..];
            if run_bit == 0 {
                low.extend_from_slice(tail);
            } else {
                high.extend_from_slice(tail);
            }
            for &key in &bin[..last_run] {
                if bit(key) == 0 {
                    low.insert(0, key);
                } else {
                    high.insert(0, key);
                }
            }
            next[i] = low;
            next[i + n] = high;
        }
        self.bins = Some(next);
        self.size_ctl = (n << 1) - (n >> 1);
    }

    /// `tryPresize(size)` from one thread.
    fn try_presize(&mut self, size: usize) {
        let c = if size >= MAXIMUM_CAPACITY >> 1 {
            MAXIMUM_CAPACITY
        } else {
            table_size_for(size + (size >> 1) + 1)
        };
        loop {
            match &self.bins {
                None => {
                    let n = self.size_ctl.max(c);
                    self.bins = Some(vec![Vec::new(); n]);
                    self.size_ctl = n - (n >> 2);
                }
                Some(bins) => {
                    if c <= self.size_ctl || bins.len() >= MAXIMUM_CAPACITY {
                        return;
                    }
                    self.transfer();
                }
            }
        }
    }

    /// `putVal` of a new key and its `addCount`. False when its bin turns
    /// into a tree.
    fn put(&mut self, key: usize) -> bool {
        if self.bins.is_none() {
            // `initTable`.
            let n = if self.size_ctl > 0 { self.size_ctl } else { 16 };
            self.bins = Some(vec![Vec::new(); n]);
            self.size_ctl = n - (n >> 2);
        }
        let bins = self.bins.as_mut().expect("a table");
        let n = bins.len();
        let at = self.hashes[key] as usize & (n - 1);
        let walked = bins[at].len();
        bins[at].push(key);
        if walked >= TREEIFY_THRESHOLD {
            if n >= MIN_TREEIFY_CAPACITY {
                return false;
            }
            self.try_presize(n << 1);
        }
        self.count += 1;
        while self.count >= self.size_ctl {
            let n = self.bins.as_ref().expect("a table").len();
            if n >= MAXIMUM_CAPACITY {
                break;
            }
            self.transfer();
        }
        true
    }
}

/// The order `new ConcurrentHashMap<>(initial)` iterates its keys after
/// `putAll` of each map of `per_file` in turn, each map's keys (given by
/// their `hashCode`, distinct objects) in the order it iterates them.
/// Indices count the keys of all maps in that order. `None` when a bin
/// turns into a tree, whose order this does not model.
pub fn concurrent_hash_map_order(initial: usize, per_file: &[Vec<i32>]) -> Option<Vec<usize>> {
    // `ConcurrentHashMap(initialCapacity, 0.75f, 1)`: the size in float
    // arithmetic, as Java divides a long by a float.
    let initial = initial.max(1);
    let size = (1.0 + f64::from(initial as f32 / 0.75f32)) as usize;
    let mut table = Table {
        hashes: per_file.iter().flatten().map(|&h| spread(h)).collect(),
        bins: None,
        size_ctl: if size >= MAXIMUM_CAPACITY {
            MAXIMUM_CAPACITY
        } else {
            table_size_for(size)
        },
        count: 0,
    };
    let mut next = 0;
    for keys in per_file {
        if table.bins.is_some() {
            table.try_presize(table.count + keys.len());
        }
        for _ in keys {
            if !table.put(next) {
                return None;
            }
            next += 1;
        }
    }
    Some(
        table
            .bins
            .unwrap_or_default()
            .into_iter()
            .flatten()
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::java_random::JavaRandom;

    /// The draws of `JavaCrosscheck.draw`, in its order.
    fn draw(r: &mut JavaRandom) -> Vec<Vec<i32>> {
        let bound = if r.next_int_bound(4) == 0 { 200 } else { 12 };
        let files = 1 + r.next_int_bound(bound);
        let mode = r.next_int_bound(4);
        let pool: Vec<i32> = (0..32).map(|_| r.next_int()).collect();
        let per_file = if r.next_int_bound(3) == 0 { 41 } else { 9 };
        (0..files)
            .map(|_| {
                let len = r.next_int_bound(per_file);
                (0..len)
                    .map(|_| {
                        let base = pool[r.next_int_bound(32) as usize];
                        match mode {
                            0 => base,
                            1 => base.wrapping_add(r.next_int_bound(4) << 4),
                            2 => base ^ (r.next_int_bound(8) << 6),
                            _ => r.next_int(),
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// `crates/core/src/java/chm.tsv` (`tests/data/JavaCrosscheck.java chm
    /// 2727 2000` on OpenJDK 27): every list-bin row's order equal by its
    /// checksum, every tree row refused.
    #[test]
    fn chm_table() {
        let mut r = JavaRandom::new(2727);
        let (mut equal, mut refused) = (0, 0);
        for line in include_str!("chm.tsv").lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            let files = draw(&mut r);
            let keys: usize = files.iter().map(Vec::len).sum();
            assert_eq!(keys.to_string(), fields[1], "row {}", fields[0]);
            match concurrent_hash_map_order(files.len(), &files) {
                Some(order) => {
                    assert_eq!(fields[2], "list", "row {} is a tree in Java", fields[0]);
                    let checksum = order.iter().fold(0i64, |c, &i| {
                        c.wrapping_mul(1_000_003).wrapping_add(i as i64)
                    });
                    assert_eq!(checksum.to_string(), fields[3], "row {}", fields[0]);
                    equal += 1;
                }
                None => refused += 1,
            }
        }
        assert_eq!(equal + refused, 2000);
        assert!(equal >= 1600, "{equal} rows compared");
    }

    /// One bin of 16 slots holding keys whose bit 16 alternates: at the
    /// doubling the nodes before `lastRun` reverse.
    #[test]
    fn chm_reverses_after_transfer() {
        // Spread hashes 1, 17, 1, 17, 1 in a table of 16: one bin; at 32 the
        // bit 16 splits them. lastRun is the last node (bit 0), so keys 0 and
        // 2 are prepended in turn (2 before 0) ahead of key 4.
        let mut table = Table {
            hashes: vec![1, 17, 1, 17, 1],
            bins: Some(vec![Vec::new(); 16]),
            size_ctl: 12,
            count: 0,
        };
        table.bins.as_mut().unwrap()[1] = vec![0, 1, 2, 3, 4];
        table.transfer();
        let bins = table.bins.unwrap();
        assert_eq!(bins[1], [2, 0, 4]);
        assert_eq!(bins[17], [3, 1]);
        // One file of 13 keys 16 apart in a map sized for one file (as the
        // JVM printed it): `initTable` makes 2 slots, the count doubles it
        // to 16, where all share one bin; the ninth key's `treeifyBin`
        // grows the table to 128 through `tryPresize(32)`.
        let one = vec![(0..13).map(|i| i * 16 + 1).collect::<Vec<i32>>()];
        let order = concurrent_hash_map_order(1, &one).unwrap();
        assert_eq!(order, [0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 6, 7]);
    }

    /// Nine keys of one hash: a table of 32 slots grows to 256 at the
    /// ninth (`treeifyBin`'s `tryPresize(64)`), one of 256 slots (a map
    /// sized for 64 files) turns the bin into a tree.
    #[test]
    fn chm_tree_bin_refused() {
        let order = concurrent_hash_map_order(1, &[vec![5; 9]]).unwrap();
        assert_eq!(order, (0..9).collect::<Vec<usize>>());
        assert_eq!(concurrent_hash_map_order(64, &[vec![5; 9]]), None);
        assert!(concurrent_hash_map_order(64, &[vec![5; 8]]).is_some());
    }
}
