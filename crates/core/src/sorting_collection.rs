//! The order htsjdk's `SortingCollection` leaves records of equal key in.
//!
//! Picard sorts each run of `maxRecordsInRam` records (all of them when
//! fewer) with `Arrays.parallelSort` ([`crate::java_parallel_sort`]) and
//! merges the runs, ties to the earlier run. Each record here gets a tie
//! key: its run's first record number plus its place in that run's sorted
//! order. A sort by (key, tie) then gives Picard's order whatever runs the
//! sort here uses.
//!
//! `parallelSort` sorts a run of at most [`HELD_RUN`] records, or any run
//! at a common pool parallelism of 1, with TimSort, which is stable. Then
//! the tie is the push number and no record is held
//! ([`RunKeys::direct`]). Past that the run's records wait until the run
//! is whole and its order known.
//!
//! [`RunKeys`] holds the keys of a run and says where each record goes; the
//! caller holds the records, in memory or in a file (`SortVcf`).
//! [`RunOrder`] holds them in memory.

use std::cmp::Ordering;

/// `Arrays.MIN_ARRAY_SORT_GRAN`: the most records of a run that
/// `parallelSort` sorts stably at any parallelism.
pub const HELD_RUN: usize = 8192;

/// True when a run of `run_size` records waits until it is whole at
/// `parallelism`: more than [`HELD_RUN`] records and more than one thread.
pub fn run_is_held(run_size: u64, parallelism: usize) -> bool {
    parallelism > 1 && run_size > HELD_RUN as u64
}

/// What [`RunKeys::push`] did with a key.
#[derive(Debug, PartialEq, Eq)]
pub enum Push {
    /// A stable run: the record's tie key, known now.
    Now(u64),
    /// The record waits for its run to end.
    Held,
    /// The record waited and its run is now whole.
    Closed(Closed),
}

/// A whole run: the tie key of each of its records in push order.
#[derive(Debug, PartialEq, Eq)]
pub struct Closed {
    first: u64,
    place: Vec<u32>,
}

impl Closed {
    /// The records of the run.
    pub fn len(&self) -> usize {
        self.place.len()
    }

    pub fn is_empty(&self) -> bool {
        self.place.is_empty()
    }

    /// The tie key of the run's record `at`, in push order.
    pub fn tie(&self, at: usize) -> u64 {
        self.first + u64::from(self.place[at])
    }

    /// Every tie key of the run, in push order.
    pub fn ties(&self) -> impl Iterator<Item = u64> + '_ {
        self.place.iter().map(|&p| self.first + u64::from(p))
    }
}

/// The keys of the current run and the record count, under the
/// comparator `cmp` of Picard's sort.
pub struct RunKeys<K, C> {
    run_size: u64,
    parallelism: usize,
    cmp: C,
    keys: Vec<K>,
    pushed: u64,
}

impl<K, C: Fn(&K, &K) -> Ordering> RunKeys<K, C> {
    /// Runs of `run_size` records (at least 1) at common pool
    /// `parallelism`.
    pub fn new(run_size: u64, parallelism: usize, cmp: C) -> Self {
        Self {
            run_size: run_size.max(1),
            parallelism,
            cmp,
            keys: Vec::new(),
            pushed: 0,
        }
    }

    /// True when every run is sorted stably, so no record is held.
    pub fn direct(&self) -> bool {
        !run_is_held(self.run_size, self.parallelism)
    }

    /// The records pushed so far.
    pub fn pushed(&self) -> u64 {
        self.pushed
    }

    /// The records of the current run that wait.
    pub fn waiting(&self) -> usize {
        self.keys.len()
    }

    /// The next record's key.
    pub fn push(&mut self, key: K) -> Push {
        if self.direct() {
            self.pushed += 1;
            return Push::Now(self.pushed - 1);
        }
        self.keys.push(key);
        self.pushed += 1;
        if self.keys.len() as u64 == self.run_size {
            Push::Closed(self.close())
        } else {
            Push::Held
        }
    }

    /// The run in progress ended by the end of the input; `None` when no
    /// record waits.
    pub fn finish(&mut self) -> Option<Closed> {
        (!self.keys.is_empty()).then(|| self.close())
    }

    fn close(&mut self) -> Closed {
        let keys = std::mem::take(&mut self.keys);
        let first = self.pushed - keys.len() as u64;
        if keys.len() <= HELD_RUN {
            // TimSort: stable.
            return Closed {
                first,
                place: (0..keys.len() as u32).collect(),
            };
        }
        let cmp = &self.cmp;
        let order = crate::java_parallel_sort::order(&keys, self.parallelism, |a, b| cmp(a, b));
        drop(keys);
        let mut place = vec![0u32; order.len()];
        for (at, &record) in order.iter().enumerate() {
            place[record as usize] = at as u32;
        }
        Closed { first, place }
    }
}

/// [`RunKeys`] with the records held in memory: `push` gives back each
/// record with its tie key once its place is known.
pub struct RunOrder<K, P, C = fn(&K, &K) -> Ordering> {
    keys: RunKeys<K, C>,
    held: Vec<P>,
}

impl<K: Ord, P> RunOrder<K, P> {
    /// Runs of `run_size` records at `parallelism`, keys in their own
    /// order.
    pub fn new(run_size: usize, parallelism: usize) -> Self {
        Self::with_comparator(run_size, parallelism, K::cmp)
    }
}

impl<K, P, C: Fn(&K, &K) -> Ordering> RunOrder<K, P, C> {
    /// Runs of `run_size` records at `parallelism` under `cmp`.
    pub fn with_comparator(run_size: usize, parallelism: usize, cmp: C) -> Self {
        Self {
            keys: RunKeys::new(run_size as u64, parallelism, cmp),
            held: Vec::new(),
        }
    }

    /// True when no record is ever held.
    pub fn direct(&self) -> bool {
        self.keys.direct()
    }

    /// The records held now.
    pub fn held(&self) -> usize {
        self.held.len()
    }

    /// The next record: the records whose tie keys are now known, or
    /// `None` while the run waits.
    pub fn push(&mut self, key: K, payload: P) -> Option<Vec<(u64, P)>> {
        match self.keys.push(key) {
            Push::Now(tie) => Some(vec![(tie, payload)]),
            Push::Held => {
                self.held.push(payload);
                None
            }
            Push::Closed(closed) => {
                self.held.push(payload);
                Some(self.release(&closed))
            }
        }
    }

    /// The records of the last run.
    pub fn finish(mut self) -> Vec<(u64, P)> {
        match self.keys.finish() {
            Some(closed) => self.release(&closed),
            None => Vec::new(),
        }
    }

    fn release(&mut self, closed: &Closed) -> Vec<(u64, P)> {
        closed.ties().zip(self.held.drain(..)).collect()
    }
}

#[cfg(test)]
mod tests;
