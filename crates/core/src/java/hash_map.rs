//! A `java.util.HashMap` reduced to what its iteration order depends on, with
//! `remove` and `clear` (ruling R25): `SamFileValidator` keeps its pending
//! mates in one, and `CoordinateSortedPairInfoMap` reuses one map for every
//! reference and copies a `HashSet<Integer>` of reference indices.
//!
//! A bin's list keeps insertion order through every `put`, `remove` and
//! `resize` (a resize splits a bin into two halves, each in order), so the
//! map iterates its entries by bucket index at the current table size, then
//! by insertion number. The table only grows: `resize` doubles it once the
//! size passes three quarters of it, and `treeifyBin` doubles a table under
//! 64 slots when a `put` appends the ninth entry of a bin; `clear` keeps
//! it. At 64 slots and more that bin turns into a red-black tree, whose
//! order this model does not follow: `put` returns [`TreeBin`] instead, and
//! `put_unordered` inserts the entry as a list bin would hold it and marks the
//! map [`JavaHashMap::left_model`], so a caller whose output does not depend
//! on the order can go on.
//! Each operation is O(1) but a resize, which recounts the bins.

use std::borrow::Borrow;
use std::collections::HashMap;
use std::hash::Hash;

/// `HashMap.TREEIFY_THRESHOLD`.
const TREEIFY_THRESHOLD: u32 = 8;
/// `HashMap.MIN_TREEIFY_CAPACITY`.
const MIN_TREEIFY_CAPACITY: usize = 64;
/// `HashMap.MAXIMUM_CAPACITY`.
const MAXIMUM_CAPACITY: usize = 1 << 30;

/// A `put` would turn a bin into a red-black tree.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TreeBin;

/// The `hashCode` of a Java key.
pub trait JavaHash {
    fn java_hash(&self) -> i32;
}

/// A `String` of chars up to U+00FF, given as bytes.
impl JavaHash for Box<[u8]> {
    fn java_hash(&self) -> i32 {
        crate::java_hash_set::bytes_hash_code(self)
    }
}

/// `Integer.hashCode`: the value.
impl JavaHash for i32 {
    fn java_hash(&self) -> i32 {
        *self
    }
}

/// `HashMap.hash`.
fn spread(hash: i32) -> i32 {
    hash ^ ((hash as u32) >> 16) as i32
}

/// `tableSizeFor`: the power of two at or above `c`, 1 for 0 or 1.
fn table_size_for(c: usize) -> usize {
    c.clamp(1, MAXIMUM_CAPACITY).next_power_of_two()
}

#[derive(Clone, Debug)]
struct Slot<V> {
    /// Insertion number.
    seq: u64,
    /// The spread hash.
    hash: i32,
    value: V,
}

/// A `HashMap<K, V>` that iterates as Java's does.
#[derive(Clone, Debug)]
pub struct JavaHashMap<K, V> {
    entries: HashMap<K, Slot<V>>,
    /// The table size the first `put` makes.
    initial: usize,
    /// Table slots; 0 before the first `put`.
    capacity: usize,
    /// Entries per bucket at `capacity`.
    bins: Vec<u32>,
    next_seq: u64,
    /// A `put_unordered` made a bin Java holds as a tree.
    left_model: bool,
}

impl<K: Eq + Hash + JavaHash, V> Default for JavaHashMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: Eq + Hash + JavaHash, V> JavaHashMap<K, V> {
    /// `new HashMap<>()`: 16 slots at the first `put`.
    pub fn new() -> Self {
        Self::with_capacity(16)
    }

    /// `new HashMap<>(initial)`: `tableSizeFor(initial)` slots at the first
    /// `put`.
    pub fn with_capacity(initial: usize) -> Self {
        Self {
            entries: HashMap::new(),
            initial: table_size_for(initial),
            capacity: 0,
            bins: Vec::new(),
            next_seq: 0,
            left_model: false,
        }
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The table size, 0 before the first `put`.
    pub fn capacity(&self) -> usize {
        self.capacity
    }

    pub fn contains_key<Q>(&self, key: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: Hash + Eq + ?Sized,
    {
        self.entries.contains_key(key)
    }

    pub fn get<Q>(&self, key: &Q) -> Option<&V>
    where
        K: Borrow<Q>,
        Q: Hash + Eq + ?Sized,
    {
        self.entries.get(key).map(|slot| &slot.value)
    }

    fn bucket(&self, hash: i32) -> usize {
        (hash as u32 as usize) & (self.capacity - 1)
    }

    /// The table at `capacity` slots, every bin recounted.
    fn resize(&mut self, capacity: usize) {
        self.capacity = capacity;
        self.bins = vec![0; capacity];
        for slot in self.entries.values() {
            let bucket = (slot.hash as u32 as usize) & (capacity - 1);
            self.bins[bucket] += 1;
        }
    }

    /// `put`: a key already there keeps its place and takes the value.
    pub fn put(&mut self, key: K, value: V) -> Result<Option<V>, TreeBin> {
        self.insert(key, value, false)
    }

    /// `put` that goes on past a tree bin: `treeifyBin` at 64 slots or more
    /// keeps the table, so the entry joins its bin with no resize, and from
    /// then on [`JavaHashMap::order`] may differ from Java's.
    pub fn put_unordered(&mut self, key: K, value: V) -> Option<V> {
        match self.insert(key, value, true) {
            Ok(old) => old,
            Err(TreeBin) => unreachable!("an unordered put never refuses"),
        }
    }

    /// Whether a `put_unordered` made a tree bin, so the order is a guess.
    pub fn left_model(&self) -> bool {
        self.left_model
    }

    fn insert(&mut self, key: K, value: V, unordered: bool) -> Result<Option<V>, TreeBin> {
        if let Some(slot) = self.entries.get_mut(&key) {
            return Ok(Some(std::mem::replace(&mut slot.value, value)));
        }
        if self.capacity == 0 {
            self.resize(self.initial);
        }
        let hash = spread(key.java_hash());
        let bucket = self.bucket(hash);
        // `putVal` calls `treeifyBin` when it appends to a bin of 8 or more.
        let full = self.bins[bucket] >= TREEIFY_THRESHOLD;
        let tree = full && self.capacity >= MIN_TREEIFY_CAPACITY;
        if tree {
            if !unordered {
                return Err(TreeBin);
            }
            self.left_model = true;
        }
        let seq = self.next_seq;
        self.next_seq += 1;
        self.entries.insert(key, Slot { seq, hash, value });
        self.bins[bucket] += 1;
        if full && !tree {
            self.resize(self.capacity * 2);
        }
        // `threshold`: `(int) (capacity * 0.75f)`.
        if self.entries.len() > self.capacity * 3 / 4 {
            self.resize(self.capacity * 2);
        }
        Ok(None)
    }

    /// `remove`.
    pub fn remove<Q>(&mut self, key: &Q) -> Option<V>
    where
        K: Borrow<Q>,
        Q: Hash + Eq + ?Sized,
    {
        let slot = self.entries.remove(key)?;
        let bucket = self.bucket(slot.hash);
        self.bins[bucket] -= 1;
        Some(slot.value)
    }

    /// `clear`: every entry goes, the table stays.
    pub fn clear(&mut self) {
        for slot in self.entries.values() {
            let bucket = (slot.hash as u32 as usize) & (self.capacity - 1);
            self.bins[bucket] = 0;
        }
        self.entries.clear();
    }

    /// The entries in iteration order.
    pub fn order(&self) -> Vec<(&K, &V)> {
        let mut entries: Vec<(&K, &Slot<V>)> = self.entries.iter().collect();
        let mask = self.capacity.wrapping_sub(1);
        entries.sort_unstable_by_key(|(_, slot)| ((slot.hash as u32 as usize) & mask, slot.seq));
        entries
            .into_iter()
            .map(|(key, slot)| (key, &slot.value))
            .collect()
    }

    /// The entries in iteration order, taken out; then [`JavaHashMap::clear`].
    pub fn drain_ordered(&mut self) -> Vec<(K, V)> {
        let mask = self.capacity.wrapping_sub(1);
        let mut entries: Vec<(K, Slot<V>)> = self.entries.drain().collect();
        for (_, slot) in &entries {
            self.bins[(slot.hash as u32 as usize) & mask] = 0;
        }
        entries.sort_unstable_by_key(|(_, slot)| ((slot.hash as u32 as usize) & mask, slot.seq));
        entries
            .into_iter()
            .map(|(key, slot)| (key, slot.value))
            .collect()
    }
}

/// A `HashMap<String, _>` reduced to its keys' iteration order; keys are
/// strings of chars up to U+00FF given as bytes (BAM read names).
#[derive(Clone, Debug, Default)]
pub struct StringHashMapOrder(JavaHashMap<Box<[u8]>, ()>);

impl StringHashMapOrder {
    pub fn new() -> Self {
        Self(JavaHashMap::new())
    }

    pub fn with_capacity(initial: usize) -> Self {
        Self(JavaHashMap::with_capacity(initial))
    }

    /// `put`; a key already there keeps its place.
    pub fn put(&mut self, key: &[u8]) -> Result<(), TreeBin> {
        self.0.put(key.into(), ()).map(|_| ())
    }

    /// `remove`: whether the key was there.
    pub fn remove(&mut self, key: &[u8]) -> bool {
        self.0.remove(key).is_some()
    }

    /// The table size, 0 before the first `put`.
    pub fn capacity(&self) -> usize {
        self.0.capacity()
    }

    /// The keys in iteration order.
    pub fn order(&self) -> Vec<&[u8]> {
        self.0.order().into_iter().map(|(key, _)| &**key).collect()
    }
}

/// The table size `new HashSet<>(c)` asks for on OpenJDK 19 and later
/// (`HashMap.newHashMap(Math.max(c.size(), 12))`): `ceil(n / 0.75)`.
pub fn hash_set_copy_capacity(n: usize) -> usize {
    let n = n.max(12);
    (n as f64 / 0.75).ceil() as usize
}

/// The iteration order of a `HashSet<Integer>` made with `initial` slots and
/// given `values` by `add` in order (a value already there stays where it
/// is): `new HashSet<Integer>(keySet)` then `add(index)` takes
/// [`hash_set_copy_capacity`] of the key set's size.
pub fn integer_hash_set_order(values: &[i32], initial: usize) -> Result<Vec<i32>, TreeBin> {
    let mut set = JavaHashMap::with_capacity(initial);
    for &value in values {
        set.put(value, ())?;
    }
    Ok(set.order().into_iter().map(|(key, _)| *key).collect())
}
