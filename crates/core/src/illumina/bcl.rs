//! BCL files (`BclReader`, `BaseBclReader`): one file per tile and cycle,
//! plain or gzip, a u32 cluster count, then one byte per cluster. Bits 0
//! and 1 hold the base (A, C, G, T) and bits 2 to 7 the quality; byte 0 is
//! a no-call, `N` at quality 2. Qualities go through
//! `BclQualityEvaluationStrategy.reviseAndConditionallyLogQuality`, which
//! raises 0 to 1 and, when a [`LowQualityTally`] is given, counts each raw
//! quality below 2 (`BclQualityEvaluationStrategy`).
//!
//! The clusters of a tile are whatever the first cycle's file holds after
//! its header; every cycle is read in step with it, 128 clusters at a time.
//! A plain file must hold exactly its header's count. A gzip file may not
//! inflate past its header's count, and a later cycle shorter than the
//! first fails (Picard leaves the previous chunk's bytes in place there).

use std::fs::File;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use super::bytes::file_len;
use super::{MAX_CLUSTERS, absolute, named, picard};
use crate::error::Result;
use crate::gzip::GzipReader;

/// Clusters decoded per step, as `BclReader.QUEUE_SIZE`.
pub const CHUNK: usize = 128;

/// The quality of a no-call (`ILLUMINA_ALLEGED_MINIMUM_QUALITY`).
pub const NO_CALL_QUALITY: u8 = 2;

/// `BCL_BASE_LOOKUP` and `BCL_QUAL_LOOKUP` with the quality revised.
pub fn decode_byte(byte: u8) -> (u8, u8) {
    if byte == 0 {
        return (b'N', NO_CALL_QUALITY);
    }
    let base = b"ACGT"[usize::from(byte & 3)];
    (base, (byte >> 2).max(1))
}

/// `BclQualityEvaluationStrategy`'s count of raw BCL qualities below
/// `ILLUMINA_ALLEGED_MINIMUM_QUALITY` (2), shared by the tile threads: a
/// raw byte 1 to 3 holds quality 0, 4 to 7 quality 1. Byte 0 (a no-call,
/// quality 2) and CBCL calls are never counted. Picard builds the strategy
/// in a field initializer before the options are parsed, so its threshold
/// is always 2.
#[derive(Debug, Default)]
pub struct LowQualityTally {
    q0: AtomicU64,
    q1: AtomicU64,
}

impl LowQualityTally {
    pub fn new() -> Self {
        Self::default()
    }

    /// The counts of quality 0 and quality 1.
    pub fn counts(&self) -> [u64; 2] {
        [
            self.q0.load(Ordering::Relaxed),
            self.q1.load(Ordering::Relaxed),
        ]
    }

    /// Adds counts of quality 0 and 1.
    pub fn add(&self, counts: [u64; 2]) {
        if counts[0] > 0 {
            self.q0.fetch_add(counts[0], Ordering::Relaxed);
        }
        if counts[1] > 0 {
            self.q1.fetch_add(counts[1], Ordering::Relaxed);
        }
    }

    /// `assertMinimumQualities` over the counts times `multiplier`:
    /// Picard's sentence naming the qualities seen, 0 before 1 (the keys of
    /// its `HashMap<Byte>`), or nothing when none was seen.
    pub fn check(&self, multiplier: u64) -> Result<()> {
        let counts = self.counts().map(|n| n.saturating_mul(multiplier));
        low_quality_check(counts)
    }
}

/// The exit-1 sentence of `assertMinimumQualities` for counts of quality 0
/// and 1.
pub fn low_quality_check(counts: [u64; 2]) -> Result<()> {
    let tokens: Vec<String> = counts
        .iter()
        .enumerate()
        .filter(|&(_, &n)| n > 0)
        .map(|(quality, n)| format!("quality {quality} observed {n} times"))
        .collect();
    if tokens.is_empty() {
        return Ok(());
    }
    Err(picard(format!(
        "Found BCL qualities that fell beneath minimum threshold of {NO_CALL_QUALITY}: {}.",
        tokens.join("; ")
    )))
}

/// The tally slot of a raw BCL byte: 0 or 1 for a quality below 2.
fn low_quality(byte: u8) -> Option<usize> {
    match byte {
        1..=3 => Some(0),
        4..=7 => Some(1),
        _ => None,
    }
}

/// One cluster's calls over every output cycle, reads one after another.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Cluster {
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub pf: bool,
    pub x: f32,
    pub y: f32,
}

enum Stream {
    Plain(BufReader<File>),
    Gzip(Box<GzipReader<BufReader<File>>>),
}

impl Read for Stream {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        match self {
            Stream::Plain(r) => r.read(out),
            Stream::Gzip(r) => r.read(out),
        }
    }
}

/// One cycle's file, positioned after its header.
struct Cycle {
    path: PathBuf,
    stream: Stream,
    gzip: bool,
    header_count: u64,
    read: u64,
}

impl Cycle {
    fn open(path: &Path) -> Result<Self> {
        let shown = absolute(path);
        let file = File::open(path).map_err(|_| picard(format!("File not found: ({shown})")))?;
        let gzip = path.to_string_lossy().ends_with(".gz");
        let reader = BufReader::new(file);
        let mut stream = if gzip {
            Stream::Gzip(Box::new(GzipReader::new(reader)))
        } else {
            Stream::Plain(reader)
        };
        let mut header = [0u8; 4];
        let got = fill(&mut stream, &mut header)
            .map_err(|_| picard(format!("Error reading file: ({shown})")))?;
        if got != 4 {
            return Err(picard(format!("BCL {shown} has invalid header structure.")));
        }
        let count = i32::from_le_bytes(header);
        if !gzip {
            let elements = file_len(path) as i64 - 4;
            if i64::from(count) != elements {
                return Err(picard(format!(
                    "Expected {count} in file {shown} but found {elements}"
                )));
            }
        }
        Ok(Self {
            path: path.to_path_buf(),
            stream,
            gzip,
            header_count: u64::from(count as u32),
            read: 0,
        })
    }

    /// Up to `out.len()` bytes; fewer only at the end of the file.
    fn next(&mut self, out: &mut [u8], cycle: usize) -> Result<usize> {
        let got = fill(&mut self.stream, out).map_err(|_| {
            picard(format!(
                "Error while reading from BCL file for cycle {cycle}. Offending file on disk is {}",
                absolute(&self.path)
            ))
        })?;
        self.read += got as u64;
        if self.gzip && self.read > self.header_count {
            return Err(named(format!(
                "{} inflates past the {} clusters its header names",
                absolute(&self.path),
                self.header_count
            )));
        }
        if self.read > MAX_CLUSTERS {
            return Err(named(format!(
                "{} holds more than {MAX_CLUSTERS} clusters",
                absolute(&self.path)
            )));
        }
        Ok(got)
    }

    /// The clusters this file holds in all, for the short-cycle error.
    fn total(&mut self) -> u64 {
        let mut rest = 0u64;
        let mut sink = [0u8; 8192];
        while let Ok(n) = self.stream.read(&mut sink) {
            if n == 0 || self.read + rest > MAX_CLUSTERS {
                break;
            }
            rest += n as u64;
        }
        self.read + rest
    }
}

/// Read until `out` is full or the stream ends.
fn fill(stream: &mut impl Read, out: &mut [u8]) -> std::io::Result<usize> {
    let mut got = 0;
    while got < out.len() {
        match stream.read(&mut out[got..])? {
            0 => break,
            n => got += n,
        }
    }
    Ok(got)
}

/// The clusters of one tile from its BCL files, one per output cycle in
/// order, split into reads of `lengths`.
pub struct BclTile {
    cycles: Vec<Cycle>,
    lengths: Vec<u32>,
}

impl BclTile {
    /// `new BclReader(files, outputLengths, ...)`: every file opened and
    /// its header checked, in cycle order.
    pub fn open(files: &[PathBuf], lengths: &[u32]) -> Result<Self> {
        let cycles = files
            .iter()
            .map(|f| Cycle::open(f))
            .collect::<Result<Vec<_>>>()?;
        let total: u32 = lengths.iter().sum();
        if cycles.len() != total as usize {
            return Err(named(format!(
                "{} BCL files for {total} output cycles",
                cycles.len()
            )));
        }
        Ok(Self {
            cycles,
            lengths: lengths.to_vec(),
        })
    }

    pub fn lengths(&self) -> &[u32] {
        &self.lengths
    }

    /// The cluster count of the first cycle's header.
    pub fn header_clusters(&self) -> u64 {
        self.cycles.first().map_or(0, |c| c.header_count)
    }

    /// The next clusters, at most [`CHUNK`]; empty at the end of the tile.
    pub fn next_chunk(&mut self) -> Result<Vec<Cluster>> {
        self.next_chunk_tallied(None)
    }

    /// [`BclTile::next_chunk`], counting the low raw qualities of every
    /// cycle read into `tally`.
    pub fn next_chunk_tallied(&mut self, tally: Option<&LowQualityTally>) -> Result<Vec<Cluster>> {
        let mut low = [0u64; 2];
        let chunk = self.read_chunk(tally.map(|_| &mut low));
        if let Some(tally) = tally {
            tally.add(low);
        }
        chunk
    }

    fn read_chunk(&mut self, mut low: Option<&mut [u64; 2]>) -> Result<Vec<Cluster>> {
        let Some((first, rest)) = self.cycles.split_first_mut() else {
            return Ok(Vec::new());
        };
        let mut buffer = [0u8; CHUNK];
        let n = first.next(&mut buffer, 1)?;
        if n == 0 {
            return Ok(Vec::new());
        }
        let width = rest.len() + 1;
        let mut clusters: Vec<Cluster> = (0..n)
            .map(|_| Cluster {
                bases: Vec::with_capacity(width),
                quals: Vec::with_capacity(width),
                pf: false,
                x: 0.0,
                y: 0.0,
            })
            .collect();
        push_cycle(&mut clusters, &buffer[..n], low.as_deref_mut());
        for (i, cycle) in rest.iter_mut().enumerate() {
            let got = cycle.next(&mut buffer[..n], i + 2)?;
            if got < n {
                let first_total = first.total();
                return Err(named(format!(
                    "{} holds {} clusters, the first cycle holds {first_total}",
                    absolute(&cycle.path),
                    cycle.total()
                )));
            }
            push_cycle(&mut clusters, &buffer[..n], low.as_deref_mut());
        }
        Ok(clusters)
    }
}

fn push_cycle(clusters: &mut [Cluster], bytes: &[u8], low: Option<&mut [u64; 2]>) {
    if let Some(low) = low {
        for &byte in bytes {
            if let Some(slot) = low_quality(byte) {
                low[slot] += 1;
            }
        }
    }
    for (cluster, &byte) in clusters.iter_mut().zip(bytes) {
        let (base, quality) = decode_byte(byte);
        cluster.bases.push(base);
        cluster.quals.push(quality);
    }
}
