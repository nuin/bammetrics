//! The tribble `.idx` beside a plain VCF (docs/07 decision D238, wave
//! W17), as htsjdk 5.0.0's `IndexingVariantContextWriter` builds it for
//! Picard 3.5.0: a `DynamicIndexCreator` at `FOR_SEEK_TIME` fed one
//! feature per record (its contig, `POS`, its end and the file offset where
//! the record starts), finished at the file's length.
//!
//! - Two creators take every feature: a `LinearIndexCreator` with bins of
//!   2000 bases and an `IntervalIndexCreator` with 75 features per
//!   interval. At the end the linear index scores
//!   `2000 x features / bases seen x ceil(longest / 2000)` and the
//!   interval tree 75; the lower score wins. The linear index is then
//!   `optimize`d: its bins are merged in pairs while the densest block
//!   holds at most 100 average features.
//! - The interval tree is htsjdk's red-black `IntervalTree` (an interval
//!   goes left of a node whose start is not smaller), written in pre-order.
//! - The header: magic `TIDX`, the type (1 linear, 2 interval tree),
//!   version 3, the VCF's `file://` URI, its size and modification time in
//!   milliseconds, an empty MD5, flags 0, then the properties: `DICT:name`
//!   to the length of each dictionary contig, then `FEATURE_LENGTH_MEAN`,
//!   `FEATURE_LENGTH_STD_DEV`, `MEAN_FEATURE_VARIANCE` (over the running
//!   longest feature length after each record, as htsjdk pushes it) and
//!   `FEATURE_COUNT`.
//! - Records out of order are indexed as htsjdk indexes them, without a
//!   failure: a contig that comes back replaces its earlier entry in place.
//! - A tie between the two scores is decided in htsjdk by the iteration
//!   order of a `HashMap` keyed by an enum, which changes between runs;
//!   here the interval tree wins it.
//!
//! Every string is written as the low byte of each UTF-16 unit and a zero
//! byte (`LittleEndianOutputStream.writeString`); a contig name comes from
//! the file, whose bytes are already those.

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::vcf::Dictionary;

#[cfg(test)]
mod tests;

/// `AbstractIndex.MAGIC_NUMBER`: `TIDX` read as a little-endian int.
const MAGIC: i32 = 1_480_870_228;
/// `AbstractIndex.VERSION`.
const VERSION: i32 = 3;
/// `AbstractIndex.IndexType.LINEAR`.
const LINEAR: i32 = 1;
/// `AbstractIndex.IndexType.INTERVAL_TREE`.
const INTERVAL_TREE: i32 = 2;
/// `max(200, LinearIndexCreator.DEFAULT_BIN_WIDTH / 4)` at `FOR_SEEK_TIME`.
const BIN_WIDTH: i32 = 2000;
/// `max(20, IntervalIndexCreator.DEFAULT_FEATURE_COUNT / 8)`.
const FEATURES_PER_INTERVAL: i32 = 75;
/// `LinearIndex.MAX_FEATURES_PER_BIN`.
const MAX_FEATURES_PER_BIN: f64 = 100.0;
/// `LinearIndex.MAX_BIN_WIDTH`.
const MAX_BIN_WIDTH: i32 = 1_000_000_000;
/// `LinearIndex.MAX_BIN_WIDTH_FOR_OCCUPIED_CHR_INDEX`.
const MAX_BIN_WIDTH_FOR_OCCUPIED: i64 = 1_024_000;
/// The merges `ChrIndex.optimize` allows before it fails.
const MAX_MERGES: u32 = 30;

/// htsjdk's `MathUtils.RunningStat`.
#[derive(Default)]
struct RunningStat {
    old_mean: f64,
    new_mean: f64,
    old_sum: f64,
    new_sum: f64,
    count: i64,
}

impl RunningStat {
    fn push(&mut self, x: f64) {
        self.count += 1;
        if self.count == 1 {
            self.old_mean = x;
            self.new_mean = x;
            self.old_sum = 0.0;
        } else {
            self.new_mean = self.old_mean + (x - self.old_mean) / self.count as f64;
            self.new_sum = self.old_sum + (x - self.old_mean) * (x - self.new_mean);
            self.old_mean = self.new_mean;
            self.old_sum = self.new_sum;
        }
    }

    fn mean(&self) -> f64 {
        if self.count > 0 { self.new_mean } else { 0.0 }
    }

    fn variance(&self) -> f64 {
        if self.count > 1 {
            self.new_sum / (self.count - 1) as f64
        } else {
            0.0
        }
    }
}

/// `Block`: a start offset and a size in bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Block {
    start: u64,
    size: u64,
}

/// `LinearIndex.ChrIndex`.
#[derive(Clone, Debug)]
struct LinearChr {
    name: Vec<u8>,
    bin_width: i32,
    longest: i32,
    features: i32,
    blocks: Vec<Block>,
}

impl LinearChr {
    fn average_feature_size(&self) -> f64 {
        let total: u64 = self.blocks.iter().map(|b| b.size).sum();
        total as f64 / f64::from(self.features)
    }

    /// `optimizeScore`: the average features of the densest block.
    fn score(&self) -> f64 {
        let average = self.average_feature_size();
        let mut best = -1.0;
        for block in &self.blocks {
            let features = block.size as f64 / average;
            if best == -1.0 || features > best {
                best = features;
            }
        }
        best
    }

    fn bad_bin_width(&self) -> bool {
        if self.bin_width > MAX_BIN_WIDTH || self.bin_width < 0 {
            return true;
        }
        self.features > 1 && i64::from(self.bin_width) > MAX_BIN_WIDTH_FOR_OCCUPIED
    }

    /// `mergeBlocks`: bins twice as wide, each block the sum of a pair.
    fn merged(&self) -> Self {
        let blocks = self
            .blocks
            .chunks(2)
            .map(|pair| Block {
                start: pair[0].start,
                size: pair.iter().map(|b| b.size).sum(),
            })
            .collect();
        Self {
            name: self.name.clone(),
            bin_width: self.bin_width.wrapping_mul(2),
            longest: self.longest,
            features: self.features,
            blocks,
        }
    }

    /// `ChrIndex.optimize(MAX_FEATURES_PER_BIN)`: the last index reached
    /// before one whose densest block is over the limit, of one block, or
    /// of a bin width htsjdk refuses.
    fn optimized(self) -> Result<Self> {
        let mut best = self.clone();
        let mut current = self;
        let mut merges = 0;
        loop {
            if current.score() > MAX_FEATURES_PER_BIN
                || current.blocks.len() == 1
                || current.bad_bin_width()
            {
                return Ok(best);
            }
            let next = current.merged();
            best = current;
            current = next;
            merges += 1;
            if merges > MAX_MERGES {
                return Err(Error::Metric("Too many iterations".to_owned()));
            }
        }
    }

    fn write(&self, out: &mut Vec<u8>) {
        put_string(out, &self.name);
        put_i32(out, self.bin_width);
        put_i32(out, self.blocks.len() as i32);
        put_i32(out, self.longest);
        put_i32(out, 0);
        put_i32(out, self.features);
        let mut last = Block { start: 0, size: 0 };
        for block in &self.blocks {
            put_i64(out, block.start as i64);
            last = *block;
        }
        put_i64(out, (last.start + last.size) as i64);
    }
}

/// `LinearIndexCreator` with bins of [`BIN_WIDTH`].
#[derive(Default)]
struct LinearCreator {
    chrs: Vec<LinearChr>,
    /// The blocks of the last contig, their sizes set when it ends.
    blocks: Vec<Block>,
    longest: i32,
}

impl LinearCreator {
    /// Each block ends where the next starts, the last at `end`; they go
    /// to the last contig.
    fn close_blocks(&mut self, end: u64) {
        let Some(chr) = self.chrs.last_mut() else {
            return;
        };
        for i in 0..self.blocks.len() {
            let stop = self.blocks.get(i + 1).map_or(end, |next| next.start);
            let mut block = self.blocks[i];
            block.size = stop - block.start;
            chr.blocks.push(block);
        }
    }

    fn add(&mut self, contig: &[u8], start: i32, end: i32, offset: u64) {
        if self.chrs.last().is_none_or(|chr| chr.name != contig) {
            self.close_blocks(offset);
            self.chrs.push(LinearChr {
                name: contig.to_vec(),
                bin_width: BIN_WIDTH,
                longest: 0,
                features: 0,
                blocks: Vec::new(),
            });
            self.blocks.clear();
            self.blocks.push(Block {
                start: offset,
                size: 0,
            });
            self.longest = 0;
        }
        // htsjdk multiplies in `int`; past 2^31 it would never stop.
        while i64::from(start) > self.blocks.len() as i64 * i64::from(BIN_WIDTH) {
            self.blocks.push(Block {
                start: offset,
                size: 0,
            });
        }
        let length = end.wrapping_sub(start).wrapping_add(1);
        let chr = self.chrs.last_mut().expect("a contig was pushed");
        if length > self.longest {
            self.longest = length;
            chr.longest = chr.longest.max(length);
        }
        chr.features += 1;
    }

    /// `finalizeIndex` then `optimize`: the contigs in `LinkedHashMap`
    /// order, a contig that came back replacing its first entry.
    fn finish(mut self, end: u64) -> Result<Vec<LinearChr>> {
        self.close_blocks(end);
        self.blocks.clear();
        let mut chrs: Vec<LinearChr> = Vec::with_capacity(self.chrs.len());
        for chr in self.chrs {
            match chrs.iter_mut().find(|held| held.name == chr.name) {
                Some(held) => *held = chr,
                None => chrs.push(chr),
            }
        }
        chrs.into_iter().map(LinearChr::optimized).collect()
    }
}

/// `MutableInterval`.
#[derive(Clone, Copy)]
struct Pending {
    start: i32,
    stop: i32,
    start_offset: u64,
    end_offset: u64,
}

/// `Interval` with its `Block`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Interval {
    start: i32,
    end: i32,
    offset: u64,
    size: u64,
}

/// The sentinel of [`IntervalTree`].
const NIL: usize = 0;

#[derive(Clone, Copy)]
struct Node {
    interval: Interval,
    left: usize,
    right: usize,
    parent: usize,
    red: bool,
}

/// htsjdk's red-black `IntervalTree`, nodes in an arena with the sentinel
/// at 0.
struct IntervalTree {
    nodes: Vec<Node>,
    root: usize,
}

impl IntervalTree {
    fn new() -> Self {
        let nil = Node {
            interval: Interval {
                start: 0,
                end: 0,
                offset: 0,
                size: 0,
            },
            left: NIL,
            right: NIL,
            parent: NIL,
            red: false,
        };
        Self {
            nodes: vec![nil],
            root: NIL,
        }
    }

    fn left_rotate(&mut self, x: usize) {
        let y = self.nodes[x].right;
        self.nodes[x].right = self.nodes[y].left;
        if self.nodes[y].left != NIL {
            let child = self.nodes[y].left;
            self.nodes[child].parent = x;
        }
        let parent = self.nodes[x].parent;
        self.nodes[y].parent = parent;
        if parent == NIL {
            self.root = y;
        } else if self.nodes[parent].left == x {
            self.nodes[parent].left = y;
        } else {
            self.nodes[parent].right = y;
        }
        self.nodes[y].left = x;
        self.nodes[x].parent = y;
    }

    fn right_rotate(&mut self, x: usize) {
        let y = self.nodes[x].left;
        self.nodes[x].left = self.nodes[y].right;
        if self.nodes[y].right != NIL {
            let child = self.nodes[y].right;
            self.nodes[child].parent = x;
        }
        let parent = self.nodes[x].parent;
        self.nodes[y].parent = parent;
        if parent == NIL {
            self.root = y;
        } else if self.nodes[parent].right == x {
            self.nodes[parent].right = y;
        } else {
            self.nodes[parent].left = y;
        }
        self.nodes[y].right = x;
        self.nodes[x].parent = y;
    }

    fn insert(&mut self, interval: Interval) {
        let z = self.nodes.len();
        self.nodes.push(Node {
            interval,
            left: NIL,
            right: NIL,
            parent: NIL,
            red: true,
        });
        // treeInsert: left when the start is not greater.
        let mut x = self.root;
        let mut y = NIL;
        while x != NIL {
            y = x;
            x = if interval.start <= self.nodes[x].interval.start {
                self.nodes[x].left
            } else {
                self.nodes[x].right
            };
        }
        self.nodes[z].parent = y;
        if y == NIL {
            self.root = z;
        } else if interval.start <= self.nodes[y].interval.start {
            self.nodes[y].left = z;
        } else {
            self.nodes[y].right = z;
        }
        let mut z = z;
        while z != self.root && self.nodes[self.nodes[z].parent].red {
            let parent = self.nodes[z].parent;
            let grand = self.nodes[parent].parent;
            if parent == self.nodes[grand].left {
                let uncle = self.nodes[grand].right;
                if self.nodes[uncle].red {
                    self.nodes[parent].red = false;
                    self.nodes[uncle].red = false;
                    self.nodes[grand].red = true;
                    z = grand;
                } else {
                    if z == self.nodes[parent].right {
                        z = parent;
                        self.left_rotate(z);
                    }
                    let parent = self.nodes[z].parent;
                    let grand = self.nodes[parent].parent;
                    self.nodes[parent].red = false;
                    self.nodes[grand].red = true;
                    self.right_rotate(grand);
                }
            } else {
                let uncle = self.nodes[grand].left;
                if self.nodes[uncle].red {
                    self.nodes[parent].red = false;
                    self.nodes[uncle].red = false;
                    self.nodes[grand].red = true;
                    z = grand;
                } else {
                    if z == self.nodes[parent].left {
                        z = parent;
                        self.right_rotate(z);
                    }
                    let parent = self.nodes[z].parent;
                    let grand = self.nodes[parent].parent;
                    self.nodes[parent].red = false;
                    self.nodes[grand].red = true;
                    self.left_rotate(grand);
                }
            }
        }
        let root = self.root;
        self.nodes[root].red = false;
    }

    /// `getIntervals`: node, then its left subtree, then its right.
    fn pre_order(&self) -> Vec<Interval> {
        let mut out = Vec::with_capacity(self.nodes.len() - 1);
        let mut stack = vec![self.root];
        while let Some(node) = stack.pop() {
            if node == NIL {
                continue;
            }
            out.push(self.nodes[node].interval);
            stack.push(self.nodes[node].right);
            stack.push(self.nodes[node].left);
        }
        out
    }
}

/// `IntervalIndexCreator` with [`FEATURES_PER_INTERVAL`].
#[derive(Default)]
struct IntervalCreator {
    /// Each contig with the intervals it was given.
    chrs: Vec<(Vec<u8>, Vec<Interval>)>,
    pending: Vec<Pending>,
    count: i32,
}

impl IntervalCreator {
    /// `addIntervalsToLastChr`: the last pending interval ends at `end`.
    fn close_intervals(&mut self, end: u64) {
        let Some((_, intervals)) = self.chrs.last_mut() else {
            return;
        };
        if let Some(last) = self.pending.last_mut() {
            last.end_offset = end;
        }
        intervals.extend(self.pending.iter().map(|p| Interval {
            start: p.start,
            end: p.stop,
            offset: p.start_offset,
            size: p.end_offset.wrapping_sub(p.start_offset),
        }));
    }

    fn add(&mut self, contig: &[u8], start: i32, end: i32, offset: u64) {
        if self.chrs.last().is_none_or(|(name, _)| name != contig) {
            if !self.chrs.is_empty() {
                self.close_intervals(offset);
            }
            self.chrs.push((contig.to_vec(), Vec::new()));
            self.pending.clear();
        }
        if self.count >= FEATURES_PER_INTERVAL || self.pending.is_empty() {
            if let Some(last) = self.pending.last_mut() {
                last.end_offset = offset;
            }
            self.count = 0;
            self.pending.push(Pending {
                start,
                stop: 0,
                start_offset: offset,
                end_offset: 0,
            });
        }
        let last = self.pending.last_mut().expect("an interval was pushed");
        last.stop = end.max(last.stop);
        self.count += 1;
    }

    /// The contigs in `LinkedHashMap` order, each tree in pre-order.
    fn finish(mut self, end: u64) -> Vec<(Vec<u8>, Vec<Interval>)> {
        self.close_intervals(end);
        let mut chrs: Vec<(Vec<u8>, Vec<Interval>)> = Vec::with_capacity(self.chrs.len());
        for (name, intervals) in self.chrs {
            let mut tree = IntervalTree::new();
            for interval in intervals {
                tree.insert(interval);
            }
            let written = tree.pre_order();
            match chrs.iter_mut().find(|(held, _)| *held == name) {
                Some(held) => held.1 = written,
                None => chrs.push((name, written)),
            }
        }
        chrs
    }
}

/// htsjdk's `DynamicIndexCreator` at `FOR_SEEK_TIME`: one feature per
/// record, in file order.
pub struct IndexBuilder {
    uri: Vec<u8>,
    dictionary: Vec<(Vec<u8>, i32)>,
    linear: LinearCreator,
    interval: IntervalCreator,
    longest: i32,
    count: i64,
    stats: RunningStat,
    bases_seen: i64,
    last_start: Option<i32>,
}

impl IndexBuilder {
    /// The index of the VCF at `path` (its `file://` URI is written), with
    /// the `DICT:` lines of `dictionary`.
    pub fn new(path: &Path, dictionary: Option<&Dictionary>) -> Result<Self> {
        let uri = crate::create_sequence_dictionary::file_uri(path)?;
        let dictionary = dictionary
            .map(|contigs| {
                contigs
                    .iter()
                    .map(|contig| {
                        (
                            crate::record_edit::java_text(&contig.name),
                            contig.length.unwrap_or(0) as i32,
                        )
                    })
                    .collect()
            })
            .unwrap_or_default();
        Ok(Self {
            uri: crate::record_edit::java_text(&uri),
            dictionary,
            linear: LinearCreator::default(),
            interval: IntervalCreator::default(),
            longest: 0,
            count: 0,
            stats: RunningStat::default(),
            bases_seen: 0,
            last_start: None,
        })
    }

    /// One record: its contig as the file holds it, `POS`, its end and the
    /// offset of its first byte.
    pub fn add(&mut self, contig: &[u8], start: i32, end: i32, offset: u64) {
        self.count += 1;
        self.bases_seen += match self.last_start {
            Some(last) if start.wrapping_sub(last) >= 0 => i64::from(start.wrapping_sub(last)),
            _ => i64::from(start),
        };
        let length = end.wrapping_sub(start).wrapping_add(1);
        self.longest = self.longest.max(length);
        self.stats.push(f64::from(self.longest));
        self.linear.add(contig, start, end, offset);
        self.interval.add(contig, start, end, offset);
        self.last_start = Some(start);
    }

    /// True when the linear index wins the score: a NaN score sorts last
    /// in a `TreeMap<Double>`, and a tie goes to the interval tree.
    fn linear_wins(&self) -> bool {
        let density = self.count as f64 / self.bases_seen as f64;
        let width = f64::from(BIN_WIDTH);
        let linear = width * density * (f64::from(self.longest) / width).ceil();
        !linear.is_nan() && linear < f64::from(FEATURES_PER_INTERVAL)
    }

    /// The `.idx` bytes of a VCF of `file_size` bytes last modified at
    /// `mtime_ms`.
    pub fn finish(self, file_size: u64, mtime_ms: i64) -> Result<Vec<u8>> {
        let linear = self.linear_wins();
        let mut out = Vec::new();
        put_i32(&mut out, MAGIC);
        put_i32(&mut out, if linear { LINEAR } else { INTERVAL_TREE });
        put_i32(&mut out, VERSION);
        put_string(&mut out, &self.uri);
        put_i64(&mut out, file_size as i64);
        put_i64(&mut out, mtime_ms);
        put_string(&mut out, b"");
        put_i32(&mut out, 0);
        let mut properties: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        for (name, length) in &self.dictionary {
            let mut key = b"DICT:".to_vec();
            key.extend_from_slice(name);
            let value = length.to_string().into_bytes();
            match properties.iter_mut().find(|(held, _)| *held == key) {
                Some(held) => held.1 = value,
                None => properties.push((key, value)),
            }
        }
        let java = crate::java::double_to_string;
        for (key, value) in [
            ("FEATURE_LENGTH_MEAN", java(self.stats.mean())),
            ("FEATURE_LENGTH_STD_DEV", java(self.stats.variance().sqrt())),
            ("MEAN_FEATURE_VARIANCE", java(self.stats.variance())),
            ("FEATURE_COUNT", self.count.to_string()),
        ] {
            properties.push((key.as_bytes().to_vec(), value.into_bytes()));
        }
        put_i32(&mut out, properties.len() as i32);
        for (key, value) in &properties {
            put_string(&mut out, key);
            put_string(&mut out, value);
        }
        if linear {
            let chrs = self.linear.finish(file_size)?;
            put_i32(&mut out, chrs.len() as i32);
            for chr in &chrs {
                chr.write(&mut out);
            }
        } else {
            let chrs = self.interval.finish(file_size);
            put_i32(&mut out, chrs.len() as i32);
            for (name, intervals) in &chrs {
                put_string(&mut out, name);
                put_i32(&mut out, intervals.len() as i32);
                for interval in intervals {
                    put_i32(&mut out, interval.start);
                    put_i32(&mut out, interval.end);
                    put_i64(&mut out, interval.offset as i64);
                    put_i32(&mut out, interval.size as i32);
                }
            }
        }
        Ok(out)
    }
}

fn put_i32(out: &mut Vec<u8>, value: i32) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn put_i64(out: &mut Vec<u8>, value: i64) {
    out.extend_from_slice(&value.to_le_bytes());
}

fn put_string(out: &mut Vec<u8>, text: &[u8]) {
    out.extend_from_slice(text);
    out.push(0);
}

/// The `.idx` of the plain VCF at `vcf` (renamed to `shown` later, whose
/// URI it names), into a file to be renamed to `target`. Each record line
/// is read back for `CHROM`, `POS` and its end; its offset is where the
/// line starts. The size and time are the finished file's.
pub(crate) fn write_index(
    vcf: &Path,
    shown: &Path,
    dictionary: Option<&Dictionary>,
    target: &Path,
) -> Result<AtomicFile> {
    let read = |source| Error::Input {
        path: shown.to_path_buf(),
        source,
    };
    let failed = |message: String| Error::Metric(format!("{}: {message}", shown.display()));
    let file = File::open(vcf).map_err(read)?;
    let metadata = file.metadata().map_err(read)?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut builder = IndexBuilder::new(shown, dictionary)?;
    let mut line = Vec::new();
    let mut offset = 0u64;
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line).map_err(read)?;
        if n == 0 {
            break;
        }
        let start = offset;
        offset += n as u64;
        if line.first() == Some(&b'#') {
            continue;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        let (contig, first, last) = super::tabix::record_span(&line).map_err(failed)?;
        builder.add(contig, first, last, start);
    }
    let bytes = builder.finish(offset, mtime_ms(&metadata))?;
    let index = AtomicFile::new(target);
    let written = |source| Error::Output {
        path: target.to_path_buf(),
        source,
    };
    let mut out = BufWriter::new(index.create().map_err(written)?);
    out.write_all(&bytes)
        .and_then(|()| out.flush())
        .map_err(written)?;
    Ok(index)
}

/// The `.idx` `builder` holds, for the file at `written` (its size and
/// time), into a file to be renamed to `target`: a BCF's index, whose
/// features the writer gave as it wrote each record.
pub(crate) fn write_built(
    builder: IndexBuilder,
    written: &Path,
    shown: &Path,
    target: &Path,
) -> Result<AtomicFile> {
    let metadata = std::fs::metadata(written).map_err(|source| Error::Input {
        path: shown.to_path_buf(),
        source,
    })?;
    let bytes = builder.finish(metadata.len(), mtime_ms(&metadata))?;
    let index = AtomicFile::new(target);
    let failed = |source| Error::Output {
        path: target.to_path_buf(),
        source,
    };
    let mut out = BufWriter::new(index.create().map_err(failed)?);
    out.write_all(&bytes)
        .and_then(|()| out.flush())
        .map_err(failed)?;
    Ok(index)
}

/// `FileTime.toMillis` of the modification time.
fn mtime_ms(metadata: &std::fs::Metadata) -> i64 {
    use std::os::unix::fs::MetadataExt;
    let seconds = metadata.mtime();
    let nanos = metadata.mtime_nsec();
    seconds.saturating_mul(1000) + nanos.div_euclid(1_000_000)
}
