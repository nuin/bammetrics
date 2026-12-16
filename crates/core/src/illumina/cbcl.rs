//! CBCL files (`CbclReader`): one file per lane surface and cycle,
//! `L00n/C<c>.1/L00n_<surface>.cbcl`. The header: u16 version (not
//! checked), u32 header size `H`, then in the next `H - 6` bytes u8 bits
//! per base call, u8 bits per quality, u32 bin count and per bin u32
//! `from` and u32 `to` (the quality, cut to a byte), u32 tile count and per
//! tile u32 tile, u32 clusters, u32 inflated and u32 deflated block size,
//! then u8 `pfExcluded`. The tile blocks follow at byte `H`, each a gzip
//! stream of two calls per byte, low nibble first: bits 0 and 1 the base,
//! bits 2 and 3 the quality bin, nibble 0 a no-call at quality 2.
//!
//! With `pfExcluded` 0 a block holds every cluster and the tile's
//! `.filter` picks the ones that passed; with 1 it holds those alone. A
//! tile ends at the shorter of a cycle's calls and its header count.
//! Positions come from the run-level `s.locs`, one per filter value, kept
//! where the cluster passed. Every CBCL cluster passed filter.
//!
//! [`HeaderCache`] holds each file's header once per lane, so a lane of many
//! tiles reads each `(surface, cycle)` header once instead of once per tile
//! (Picard reads them per tile).

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use super::bcl::{Cluster, NO_CALL_QUALITY};
use super::bytes::{Cursor, file_len};
use super::locs::Position;
use super::{
    MAX_CBCL_BLOCK_BYTES, MAX_CBCL_HEADER_BYTES, MAX_CBCL_TILE_BYTES, MAX_TILES, absolute, named,
    pattern, picard,
};
use crate::error::Result;

/// The first header bytes read alone (`INITIAL_HEADER_SIZE`).
const INITIAL_HEADER: usize = 6;

/// One tile's entry in a CBCL header (`TileData`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CbclTile {
    pub tile: i32,
    pub clusters: i32,
    pub uncompressed: i32,
    pub compressed: i32,
    /// The block's offset after the header (`filePosition`).
    pub offset: i64,
}

/// A CBCL header.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CbclHeader {
    pub version: i16,
    /// `H`, the header size.
    pub size: i32,
    pub bits_per_call: i8,
    pub bits_per_quality: i8,
    /// The `to` of each quality bin, cut to a byte.
    pub bins: Vec<u8>,
    pub tiles: Vec<CbclTile>,
    pub pf_excluded: bool,
}

/// The cycle, lane and surface of a CBCL file, from its absolute path and
/// `^.+C(\d{1,4}).+L(\d{1,3})_(\d).cbcl$` (greedy: the last `C<digits>`).
pub fn cycle_lane_surface(path: &Path) -> Result<(i32, i32, i32)> {
    let shown = absolute(path);
    let found = pattern(r"^.+C([0-9]{1,4}).+L([0-9]{1,3})_([0-9]).cbcl$")
        .captures(&shown)
        .ok_or_else(|| {
            picard(format!(
                "CBCL File {shown} does not match expected pattern."
            ))
        })?;
    let number = |i: usize| found[i].parse::<i32>().expect("at most four digits");
    Ok((number(1), number(2), number(3)))
}

/// `sortCbcls`: by surface (ascending), then by cycle.
pub fn sort_cbcls(files: &[PathBuf]) -> Result<BTreeMap<i32, HashMap<i32, PathBuf>>> {
    let mut sorted: BTreeMap<i32, HashMap<i32, PathBuf>> = BTreeMap::new();
    for file in files {
        let (cycle, _, surface) = cycle_lane_surface(file)?;
        sorted
            .entry(surface)
            .or_default()
            .insert(cycle, file.clone());
    }
    Ok(sorted)
}

/// The header of the CBCL file at `path`, as `readHeader` reads it.
pub fn read_cbcl_header(path: &Path) -> Result<CbclHeader> {
    let shown = absolute(path);
    let mut file =
        BufReader::new(File::open(path).map_err(|_| picard(format!("File not found: ({shown})")))?);
    let invalid = || picard(format!("BCL {shown} has invalid header structure."));
    let mut first = [0u8; INITIAL_HEADER];
    if read_full(&mut file, &mut first).map_err(|_| invalid())? != INITIAL_HEADER {
        return Err(invalid());
    }
    let version = i16::from_le_bytes([first[0], first[1]]);
    let size = i32::from_le_bytes(first[2..].try_into().expect("4 bytes"));
    if size < INITIAL_HEADER as i32 {
        return Err(named(format!(
            "{shown}: the header size {size} is smaller than the {INITIAL_HEADER} bytes read before it"
        )));
    }
    if i64::from(size) > MAX_CBCL_HEADER_BYTES {
        return Err(named(format!(
            "{shown}: the header size {size} is larger than {MAX_CBCL_HEADER_BYTES} bytes"
        )));
    }
    let mut rest = vec![0u8; size as usize - INITIAL_HEADER];
    if read_full(&mut file, &mut rest).map_err(|_| invalid())? != rest.len() {
        return Err(invalid());
    }
    parse_header_rest(&shown, version, size, &rest)
}

/// The `H - 6` bytes after the first six.
fn parse_header_rest(shown: &str, version: i16, size: i32, rest: &[u8]) -> Result<CbclHeader> {
    let what = format!("the CBCL header of {shown}");
    let mut c = Cursor::new(rest, &what);
    let bits_per_call = c.i8()?;
    let bits_per_quality = c.i8()?;
    if bits_per_call != 2 && bits_per_call != bits_per_quality {
        return Err(picard(format!(
            "CBCL data not encoded in nibbles. (not currently supported) bitsPerBasecall : {bits_per_call} bitsPerQualityScore : {bits_per_quality}"
        )));
    }
    let bin_count = c.i32()?;
    let bins = counted(&mut c, bin_count, 8, "quality bins")?
        .as_chunks::<8>()
        .0
        .iter()
        .map(|bin| bin[4])
        .collect();
    // A negative tile count runs Picard's loop zero times.
    let tile_count = c.i32()?.max(0);
    let tile_bytes = counted(&mut c, tile_count, 16, "tiles")?;
    if tile_count as usize > MAX_TILES {
        return Err(named(format!("{shown} names more than {MAX_TILES} tiles")));
    }
    let mut tiles = Vec::with_capacity(tile_count as usize);
    let mut offset: i64 = 0;
    for record in tile_bytes.as_chunks::<16>().0 {
        let mut t = Cursor::new(record, &what);
        let tile = CbclTile {
            tile: t.i32()?,
            clusters: t.i32()?,
            uncompressed: t.i32()?,
            compressed: t.i32()?,
            offset,
        };
        offset += i64::from(tile.compressed);
        tiles.push(tile);
    }
    let pf_excluded = c.u8()? == 1;
    Ok(CbclHeader {
        version,
        size,
        bits_per_call,
        bits_per_quality,
        bins,
        tiles,
        pf_excluded,
    })
}

/// `count` records of `width` bytes, checked against the bytes the header
/// holds before anything is made from the count.
fn counted<'a>(c: &mut Cursor<'a>, count: i32, width: usize, what: &str) -> Result<&'a [u8]> {
    if count < 0 {
        return Err(named(format!("a CBCL header names {count} {what}")));
    }
    let bytes = (count as usize)
        .checked_mul(width)
        .filter(|&n| n <= c.remaining())
        .ok_or_else(|| {
            named(format!(
                "a CBCL header names {count} {what}, more than its {} bytes left hold",
                c.remaining()
            ))
        })?;
    c.take(bytes)
}

fn read_full(file: &mut impl Read, out: &mut [u8]) -> std::io::Result<usize> {
    let mut got = 0;
    while got < out.len() {
        match file.read(&mut out[got..])? {
            0 => break,
            n => got += n,
        }
    }
    Ok(got)
}

/// One output cycle of a tile: the file, its header and the tile's entry.
struct CycleBlock {
    path: PathBuf,
    header: Arc<CbclHeader>,
    tile: CbclTile,
}

/// The clusters of one CBCL tile, decoded as `CbclReader` decodes them.
pub struct CbclTileData {
    /// Inflated blocks, one per output cycle, two calls per byte.
    blocks: Vec<Vec<u8>>,
    cycles: Vec<CycleBlock>,
    /// The raw index of each cluster that passed filter, when the blocks
    /// hold every cluster.
    pf_index: Option<Vec<u32>>,
    positions: Vec<Position>,
    clusters: usize,
    next: usize,
    /// `Ignoring tile N there are no PF reads.` lines.
    pub warnings: Vec<String>,
}

/// What a tile decode needs besides the tile number.
pub struct CbclInputs<'a> {
    /// `sortCbcls` of the lane's files.
    pub surfaces: &'a BTreeMap<i32, HashMap<i32, PathBuf>>,
    /// The tile's `.filter` file.
    pub filter: &'a Path,
    /// The run-level `s.locs`, read whole.
    pub locs: &'a [Position],
    /// `OutputMapping.getOutputCycles`.
    pub output_cycles: &'a [u32],
}

/// The headers of a lane's CBCL files, each read the first time a tile
/// needs it. A header that fails to read is not kept: the next tile reads
/// it again and fails the same way.
#[derive(Debug, Default)]
pub struct HeaderCache {
    headers: Mutex<HashMap<PathBuf, Arc<CbclHeader>>>,
}

impl HeaderCache {
    pub fn new() -> Self {
        Self::default()
    }

    /// The header of `path`, read once.
    pub fn get(&self, path: &Path) -> Result<Arc<CbclHeader>> {
        let mut headers = self.headers.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(header) = headers.get(path) {
            return Ok(Arc::clone(header));
        }
        let header = Arc::new(read_cbcl_header(path)?);
        headers.insert(path.to_path_buf(), Arc::clone(&header));
        Ok(header)
    }

    /// The headers read so far.
    pub fn len(&self) -> usize {
        self.headers.lock().unwrap_or_else(|e| e.into_inner()).len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl CbclTileData {
    pub fn read(tile: i32, inputs: &CbclInputs<'_>) -> Result<Self> {
        let cycles = tile_blocks(tile, inputs, None)?;
        Self::from_blocks(tile, inputs, cycles)
    }

    /// [`CbclTileData::read`] with the headers from `cache`.
    pub fn read_cached(tile: i32, inputs: &CbclInputs<'_>, cache: &HeaderCache) -> Result<Self> {
        let cycles = tile_blocks(tile, inputs, Some(cache))?;
        Self::from_blocks(tile, inputs, cycles)
    }

    fn from_blocks(tile: i32, inputs: &CbclInputs<'_>, cycles: Vec<CycleBlock>) -> Result<Self> {
        let filter = super::filter::read_filter(inputs.filter)?;
        let positions = pf_positions(&filter, inputs.locs)?;
        let mut out = Self {
            blocks: Vec::with_capacity(cycles.len()),
            cycles: Vec::new(),
            pf_index: None,
            positions,
            clusters: 0,
            next: 0,
            warnings: Vec::new(),
        };
        let mut total: u64 = 0;
        for (i, cycle) in cycles.iter().enumerate() {
            total += cycle.tile.uncompressed.max(0) as u64;
            if total > MAX_CBCL_TILE_BYTES {
                return Err(named(format!(
                    "tile {tile} inflates past {MAX_CBCL_TILE_BYTES} bytes over its cycles"
                )));
            }
            if cycle.tile.uncompressed == 0 {
                out.warnings.push(format!(
                    "Ignoring tile {} there are no PF reads.",
                    cycle.tile.tile
                ));
            }
            let block = inflate_block(cycle, i + 1)?;
            let calls = block.len() * 2;
            if !cycle.header.pf_excluded && filter.len() > calls {
                return Err(named(format!(
                    "{} holds {calls} calls for tile {tile}, fewer than its {} filter values",
                    absolute(&cycle.path),
                    filter.len()
                )));
            }
            out.blocks.push(block);
        }
        out.set_extent(&filter, &cycles);
        out.cycles = cycles;
        Ok(out)
    }

    /// The clusters the tile yields and the PF index map.
    fn set_extent(&mut self, filter: &[bool], cycles: &[CycleBlock]) {
        let mut clusters = usize::MAX;
        for (block, cycle) in self.blocks.iter().zip(cycles) {
            let calls = block.len() * 2;
            let kept = if cycle.header.pf_excluded {
                calls
            } else {
                filter.iter().filter(|&&pf| pf).count()
            };
            clusters = clusters.min(kept).min(cycle.tile.clusters.max(0) as usize);
        }
        self.clusters = if self.blocks.is_empty() { 0 } else { clusters };
        if cycles.iter().any(|c| !c.header.pf_excluded) {
            let index = filter
                .iter()
                .enumerate()
                .filter(|&(_, &pf)| pf)
                .map(|(i, _)| i as u32)
                .collect();
            self.pf_index = Some(index);
        }
    }

    /// The number of clusters the tile yields.
    pub fn len(&self) -> usize {
        self.clusters
    }

    pub fn is_empty(&self) -> bool {
        self.clusters == 0
    }

    /// The next cluster (bases, qualities, position), or `None` at the end.
    pub fn next_cluster(&mut self) -> Result<Option<Cluster>> {
        if self.next >= self.clusters {
            return Ok(None);
        }
        let k = self.next;
        self.next += 1;
        let mut cluster = Cluster {
            bases: Vec::with_capacity(self.blocks.len()),
            quals: Vec::with_capacity(self.blocks.len()),
            pf: true,
            x: 0.0,
            y: 0.0,
        };
        for (block, cycle) in self.blocks.iter().zip(&self.cycles) {
            let raw = match (&self.pf_index, cycle.header.pf_excluded) {
                (Some(index), false) => index[k] as usize,
                _ => k,
            };
            let byte = block[raw / 2];
            let nibble = if raw % 2 == 0 { byte & 0x0f } else { byte >> 4 };
            let (base, quality) = decode_nibble(nibble, &cycle.header.bins).ok_or_else(|| {
                named(format!(
                    "{}: quality bin {} of a call is past the {} bins of the header",
                    absolute(&cycle.path),
                    nibble >> 2,
                    cycle.header.bins.len()
                ))
            })?;
            cluster.bases.push(base);
            cluster.quals.push(quality);
        }
        let position = self.positions.get(k).ok_or_else(|| {
            named(format!(
                "s.locs holds {} positions of clusters that passed filter, cluster {} has none",
                self.positions.len(),
                k + 1
            ))
        })?;
        cluster.x = position.x;
        cluster.y = position.y;
        Ok(Some(cluster))
    }
}

/// `decodeQualityBinnedBasecall`.
fn decode_nibble(nibble: u8, bins: &[u8]) -> Option<(u8, u8)> {
    if nibble == 0 {
        return Some((b'N', NO_CALL_QUALITY));
    }
    let base = b"ACGT"[usize::from(nibble & 3)];
    bins.get(usize::from(nibble >> 2)).map(|&q| (base, q))
}

/// `readHeader(tile)`: every surface's file of every output cycle, the
/// tile's entry taken from the last surface that holds it.
fn tile_blocks(
    tile: i32,
    inputs: &CbclInputs<'_>,
    cache: Option<&HeaderCache>,
) -> Result<Vec<CycleBlock>> {
    let mut found: Vec<Option<CycleBlock>> =
        (0..inputs.output_cycles.len()).map(|_| None).collect();
    for (surface, by_cycle) in inputs.surfaces {
        for (i, &cycle) in inputs.output_cycles.iter().enumerate() {
            let path = by_cycle.get(&(cycle as i32)).ok_or_else(|| {
                picard(format!(
                    "Expected cbcl file for surface {surface} cycle {} but it was not found.",
                    i + 1
                ))
            })?;
            let header = match cache {
                Some(cache) => cache.get(path)?,
                None => Arc::new(read_cbcl_header(path)?),
            };
            if let Some(entry) = header.tiles.iter().rev().find(|t| t.tile == tile).copied() {
                found[i] = Some(CycleBlock {
                    path: path.clone(),
                    header,
                    tile: entry,
                });
            }
        }
    }
    found
        .into_iter()
        .map(|block| block.ok_or_else(|| picard(format!("Could not find tile {tile}"))))
        .collect()
}

/// `cacheFilterAndLocs`: one `s.locs` position per filter value, kept
/// where the cluster passed.
fn pf_positions(filter: &[bool], locs: &[Position]) -> Result<Vec<Position>> {
    if locs.len() < filter.len() {
        return Err(named(format!(
            "s.locs holds {} positions, fewer than the {} filter values",
            locs.len(),
            filter.len()
        )));
    }
    Ok(filter
        .iter()
        .zip(locs)
        .filter(|&(&pf, _)| pf)
        .map(|(_, &position)| position)
        .collect())
}

/// `cacheTile` and `decompressTile` for one output cycle (1-based
/// `cycle`).
fn inflate_block(block: &CycleBlock, cycle: usize) -> Result<Vec<u8>> {
    let shown = absolute(&block.path);
    let read_error = || {
        picard(format!(
            "Error while reading from BCL file for cycle {cycle}. Offending file on disk is {shown}"
        ))
    };
    let tile = block.tile;
    let start = i64::from(block.header.size) + tile.offset;
    let left = file_len(&block.path) as i64 - start;
    if tile.compressed < 0 || i64::from(tile.compressed) > left.max(0) {
        return Err(read_error());
    }
    if tile.uncompressed < 0 || i64::from(tile.uncompressed) > MAX_CBCL_BLOCK_BYTES {
        return Err(named(format!(
            "{shown}: tile {} names an inflated block of {} bytes",
            tile.tile, tile.uncompressed
        )));
    }
    let mut file = File::open(&block.path).map_err(|_| read_error())?;
    file.seek(SeekFrom::Start(start as u64))
        .map_err(|_| read_error())?;
    let mut compressed = vec![0u8; tile.compressed as usize];
    if read_full(&mut file, &mut compressed).map_err(|_| read_error())? != compressed.len() {
        return Err(read_error());
    }
    let mut out = vec![0u8; tile.uncompressed as usize];
    if out.is_empty() {
        return Ok(out);
    }
    let eof = |got: usize| {
        picard(format!(
            "Unexpected end of file {shown} this file is likely corrupt or truncated. We have read {got} and were expecting to read {}",
            tile.uncompressed
        ))
    };
    if compressed.is_empty() {
        return Err(eof(0));
    }
    let mut reader = crate::gzip::GzipReader::new(compressed.as_slice());
    let mut got = 0;
    while got < out.len() {
        match reader.read(&mut out[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Err(eof(got)),
            Err(_) => {
                return Err(picard(format!(
                    "Error while reading from CBCL file for cycle {cycle}. Offending file on disk is {shown}"
                )));
            }
        }
    }
    if got != out.len() {
        return Err(picard(format!(
            "Error while decompressing from BCL file for cycle {cycle}. Offending file on disk is {shown}"
        )));
    }
    Ok(out)
}
