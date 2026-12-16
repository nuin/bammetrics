//! `IlluminaDataProviderFactory` and its two providers, shared by
//! `CollectHiSeqXPfFailMetrics`, `ExtractIlluminaBarcodes` and
//! `CollectIlluminaBasecallingMetrics`.
//!
//! [`Factory::new`] makes the factory's checks in Picard's order: the data
//! types, the format per type, the tiles every chosen format holds (in
//! `TILE_NUMBER_COMPARATOR` order) and the run-level files. Per tile,
//! [`Factory::prepare`] makes the checks of `makeDataProvider(tile)` and
//! keeps no file open; [`TileSource::open`] reads the tile.
//!
//! A BCL lane (`IlluminaDataProvider`) reads one parser per chosen format in
//! `SupportedIlluminaFormat` order: the BCL files of the output cycles
//! (BaseCalls, QualityScores; EAMSS on every output read), the positions
//! (Position), the filter (PF), the barcode file (Barcodes). The first
//! drives the cluster count. A later positions or filter file that runs out
//! first fails with a named error; one with clusters left fails with
//! Picard's `Unequal length Illumina files`, naming the parser. A barcode
//! file of another length fails with a named error.
//!
//! A CBCL lane (`NewIlluminaDataProvider`) reads every output cycle of the
//! tile whatever types were asked, the run-level `s.locs` and the tile's
//! filter, and yields only clusters that passed the filter. Its barcode
//! files are read only when [`Factory::read_cbcl_barcodes`] asks for them:
//! a tile without a file has no matched barcode, a shorter file fails,
//! extra lines are ignored. The lane's files are found once, on the first
//! tile that succeeds, and each CBCL header is read once per lane.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use super::barcode_file::BarcodeFileReader;
use super::bcl::{BclTile, Cluster, LowQualityTally};
use super::cbcl::{CbclInputs, CbclTileData, HeaderCache, sort_cbcls};
use super::eamss::eamss_in_place;
use super::file_util::{
    DataType, Format, LaneFiles, Util, cbcl_files, file_to_tile, has_cbcls, lane_tile_pattern,
};
use super::filter::read_filter;
use super::locs::{Position, qseq, read_locs, read_positions};
use super::read_structure::ReadStructure;
use super::tile_order::sort_tiles;
use super::{
    absolute, assert_readable, java_path, list_matching, multi_tile_refusal, named, picard,
};
use crate::error::Result;

/// `IlluminaDataProviderFactory` for one lane.
pub struct Factory {
    /// `BASECALLS_DIR` as `File.toString` prints it.
    basecalls: String,
    lane: i32,
    types: BTreeSet<DataType>,
    formats: Vec<Format>,
    tiles: Vec<i32>,
    cycles: Vec<u32>,
    lengths: Vec<u32>,
    output_descriptors: Vec<(u32, super::read_structure::Kind)>,
    files: Mutex<LaneFiles>,
    cbcl: Mutex<Option<bool>>,
    cbcl_lane: Mutex<Option<Arc<CbclLane>>>,
    read_cbcl_barcodes: bool,
    apply_eamss: bool,
}

/// `sortCbcls` of a lane: per surface, the CBCL file of each cycle.
type Surfaces = BTreeMap<i32, HashMap<i32, PathBuf>>;

/// What every CBCL tile of the lane reads alike.
pub struct CbclLane {
    cbcls: Vec<PathBuf>,
    locs: Vec<Position>,
    filters: BTreeMap<i32, PathBuf>,
    barcodes: BTreeMap<i32, PathBuf>,
    surfaces: Mutex<Option<Arc<Surfaces>>>,
    headers: HeaderCache,
}

/// One tile's files after `makeDataProvider(tile)`'s checks.
pub enum TileSource {
    Bcl {
        tile: i32,
        bcls: Option<Vec<PathBuf>>,
        positions: Option<PathBuf>,
        filter: Option<PathBuf>,
        barcode: Option<PathBuf>,
    },
    Cbcl {
        tile: i32,
        filter: PathBuf,
        surfaces: Arc<Surfaces>,
        lane: Arc<CbclLane>,
    },
}

impl TileSource {
    pub fn tile(&self) -> i32 {
        match self {
            TileSource::Bcl { tile, .. } | TileSource::Cbcl { tile, .. } => *tile,
        }
    }

    /// Reads the tile: BCL files opened and the first chunk decoded, then
    /// the positions and the filter read whole, then the barcode file
    /// opened; a CBCL tile's blocks inflated. Low BCL qualities go to
    /// `tally`.
    pub fn open<'t>(
        &self,
        factory: &Factory,
        tally: Option<&'t LowQualityTally>,
    ) -> Result<TileReader<'t>> {
        let mut bounds = Vec::with_capacity(factory.lengths.len() + 1);
        let mut at = 0usize;
        bounds.push(0);
        for &length in &factory.lengths {
            at += length as usize;
            bounds.push(at);
        }
        let cluster = ClusterData {
            bounds,
            ..ClusterData::default()
        };
        match self {
            TileSource::Bcl {
                tile,
                bcls,
                positions,
                filter,
                barcode,
            } => {
                let mut bcl = None;
                let mut chunk = Vec::new();
                if let Some(files) = bcls {
                    let mut reader = BclTile::open(files, &factory.lengths)?;
                    chunk = reader.next_chunk_tallied(tally)?;
                    bcl = Some(reader);
                }
                let xy = positions.as_deref().map(read_positions).transpose()?;
                let pf = filter.as_deref().map(read_filter).transpose()?;
                let bound = match (&bcl, &xy, &pf) {
                    (Some(reader), _, _) => reader.header_clusters(),
                    (None, Some(xy), _) => xy.len() as u64,
                    (None, None, Some(pf)) => pf.len() as u64,
                    _ => u64::MAX - 1,
                };
                let barcodes = barcode
                    .as_deref()
                    .map(|path| BarcodeFileReader::open(path, bound + 1))
                    .transpose()?;
                Ok(TileReader {
                    tile: *tile,
                    kind: Kind::Bcl(Box::new(BclState {
                        reader: bcl,
                        chunk: chunk.into_iter(),
                        positions: xy.map(|v| (v, positions.clone().unwrap_or_default())),
                        filter: pf.map(|v| (v, filter.clone().unwrap_or_default())),
                        barcodes,
                        k: 0,
                        basecalls: factory.basecalls.clone(),
                        lane: factory.lane,
                        apply_eamss: factory.apply_eamss,
                        done: false,
                    })),
                    cluster,
                    tally,
                })
            }
            TileSource::Cbcl {
                tile,
                filter,
                surfaces,
                lane,
            } => {
                let inputs = CbclInputs {
                    surfaces,
                    filter,
                    locs: &lane.locs,
                    output_cycles: &factory.cycles,
                };
                let data = CbclTileData::read_cached(*tile, &inputs, &lane.headers)?;
                let barcodes = match lane.barcodes.get(tile) {
                    Some(path) if factory.read_cbcl_barcodes => {
                        Some(BarcodeFileReader::open(path, data.len() as u64 + 1)?)
                    }
                    _ => None,
                };
                Ok(TileReader {
                    tile: *tile,
                    kind: Kind::Cbcl(Box::new(CbclState { data, barcodes })),
                    cluster,
                    tally,
                })
            }
        }
    }
}

/// One cluster as the provider hands it out: the output reads' bases and
/// qualities one read after another.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ClusterData {
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub pf: bool,
    pub x: f32,
    pub y: f32,
    /// The matched barcode of the tile's barcode file (`getMatchedBarcode`).
    pub barcode: Option<String>,
    bounds: Vec<usize>,
}

impl ClusterData {
    /// The number of output reads.
    pub fn reads(&self) -> usize {
        self.bounds.len().saturating_sub(1)
    }

    /// The bases of output read `i`; empty when BaseCalls was not read.
    pub fn read(&self, i: usize) -> &[u8] {
        self.bases
            .get(self.bounds[i]..self.bounds[i + 1])
            .unwrap_or(&[])
    }

    /// The qualities of output read `i`; empty when they were not read.
    pub fn read_quals(&self, i: usize) -> &[u8] {
        self.quals
            .get(self.bounds[i]..self.bounds[i + 1])
            .unwrap_or(&[])
    }

    /// `xQseqCoord`.
    pub fn qseq_x(&self) -> i32 {
        qseq(self.x)
    }

    /// `yQseqCoord`.
    pub fn qseq_y(&self) -> i32 {
        qseq(self.y)
    }
}

struct BclState {
    reader: Option<BclTile>,
    chunk: std::vec::IntoIter<Cluster>,
    positions: Option<(Vec<Position>, PathBuf)>,
    filter: Option<(Vec<bool>, PathBuf)>,
    barcodes: Option<BarcodeFileReader>,
    k: usize,
    basecalls: String,
    lane: i32,
    apply_eamss: bool,
    done: bool,
}

struct CbclState {
    data: CbclTileData,
    barcodes: Option<BarcodeFileReader>,
}

enum Kind {
    Bcl(Box<BclState>),
    Cbcl(Box<CbclState>),
}

/// The clusters of one tile.
pub struct TileReader<'t> {
    tile: i32,
    kind: Kind,
    cluster: ClusterData,
    tally: Option<&'t LowQualityTally>,
}

impl TileReader<'_> {
    pub fn tile(&self) -> i32 {
        self.tile
    }

    /// The next cluster; `None` after the last, once the other files were
    /// found to end with it.
    pub fn next_cluster(&mut self) -> Result<Option<&ClusterData>> {
        let more = match &mut self.kind {
            Kind::Bcl(state) => next_bcl(state, self.tile, &mut self.cluster, self.tally)?,
            Kind::Cbcl(state) => next_cbcl(state, self.tile, &mut self.cluster)?,
        };
        Ok(more.then_some(&self.cluster))
    }
}

fn next_bcl(
    state: &mut BclState,
    tile: i32,
    out: &mut ClusterData,
    tally: Option<&LowQualityTally>,
) -> Result<bool> {
    if state.done {
        return Ok(false);
    }
    let k = state.k;
    let driver = if let Some(reader) = &mut state.reader {
        let next = match state.chunk.next() {
            Some(cluster) => Some(cluster),
            None => {
                state.chunk = reader.next_chunk_tallied(tally)?.into_iter();
                state.chunk.next()
            }
        };
        match next {
            Some(mut cluster) => {
                if state.apply_eamss {
                    let mut start = 0;
                    for pair in out.bounds.windows(2) {
                        let end = start + (pair[1] - pair[0]);
                        eamss_in_place(&cluster.bases[start..end], &mut cluster.quals[start..end]);
                        start = end;
                    }
                }
                out.bases = std::mem::take(&mut cluster.bases);
                out.quals = std::mem::take(&mut cluster.quals);
                Some("the BCL files")
            }
            None => None,
        }
    } else if let Some((xy, _)) = &state.positions {
        (k < xy.len()).then_some("the position file")
    } else if let Some((pf, _)) = &state.filter {
        (k < pf.len()).then_some("the filter file")
    } else {
        None
    };
    let Some(driver) = driver else {
        state.done = true;
        return finish_bcl(state, tile).map(|()| false);
    };
    let short = |path: &Path, held: usize| {
        named(format!(
            "tile {tile}: {} holds {held} clusters, {driver} more",
            absolute(path)
        ))
    };
    if let Some((xy, path)) = &state.positions {
        let position = xy.get(k).ok_or_else(|| short(path, xy.len()))?;
        out.x = position.x;
        out.y = position.y;
    }
    if let Some((pf, path)) = &state.filter {
        out.pf = *pf.get(k).ok_or_else(|| short(path, pf.len()))?;
    }
    if let Some(reader) = &mut state.barcodes {
        out.barcode = reader.next_barcode()?.ok_or_else(|| {
            named(format!(
                "tile {tile}: {} holds {k} lines, {driver} more clusters",
                absolute(reader.path())
            ))
        })?;
    }
    state.k = k + 1;
    Ok(true)
}

/// The end of a BCL tile: a later parser with clusters left.
fn finish_bcl(state: &mut BclState, tile: i32) -> Result<()> {
    let k = state.k;
    let longer = |held: usize, driven: bool| driven && held > k;
    let positions_driven = state.reader.is_some();
    let filter_driven = state.reader.is_some() || state.positions.is_some();
    let parser = if state
        .positions
        .as_ref()
        .is_some_and(|(xy, _)| longer(xy.len(), positions_driven))
    {
        Some("PosParser")
    } else if state
        .filter
        .as_ref()
        .is_some_and(|(pf, _)| longer(pf.len(), filter_driven))
    {
        Some("FilterParser")
    } else {
        None
    };
    if let Some(parser) = parser {
        return Err(picard(format!(
            "Unequal length Illumina files in {}, lane {}. Failing parser: \
             picard.illumina.parser.{parser}",
            state.basecalls, state.lane
        )));
    }
    if let Some(reader) = &mut state.barcodes
        && reader.has_next()?
    {
        return Err(named(format!(
            "tile {tile}: {} holds more lines than the tile's {k} clusters",
            absolute(reader.path())
        )));
    }
    Ok(())
}

fn next_cbcl(state: &mut CbclState, tile: i32, out: &mut ClusterData) -> Result<bool> {
    let Some(cluster) = state.data.next_cluster()? else {
        return Ok(false);
    };
    out.bases = cluster.bases;
    out.quals = cluster.quals;
    out.pf = cluster.pf;
    out.x = cluster.x;
    out.y = cluster.y;
    out.barcode = None;
    if let Some(reader) = &mut state.barcodes {
        let held = reader.lines_read();
        out.barcode = reader.next_barcode()?.ok_or_else(|| {
            named(format!(
                "NoSuchElementException: tile {tile}: {} holds {held} lines, the tile more clusters",
                absolute(reader.path())
            ))
        })?;
    }
    Ok(true)
}

impl Factory {
    /// `new IlluminaDataProviderFactory(basecalls, barcodes, lane,
    /// readStructure, types)`.
    pub fn new(
        basecalls: &Path,
        barcodes: Option<&Path>,
        lane: i32,
        rs: &ReadStructure,
        types: &[DataType],
    ) -> Result<Self> {
        let shown = java_path(basecalls);
        if types.is_empty() {
            return Err(picard(format!(
                "No data types have been specified for basecall output {shown}, lane {lane}"
            )));
        }
        let mut files = LaneFiles::scan_with_barcodes(basecalls, barcodes, lane)?;
        let (chosen, unmatched) = files.determine_formats(types)?;
        if !unmatched.is_empty() {
            let names: Vec<&str> = unmatched.iter().map(|t| t.name()).collect();
            return Err(picard(format!(
                "Could not find a format with available files for the following data types: {}",
                names.join(", ")
            )));
        }
        let formats: Vec<Format> = chosen.iter().map(|(f, _)| *f).collect();
        let mut tiles = files.actual_tiles(&formats)?;
        if tiles.is_empty() {
            return Err(picard(format!(
                "No available tiles were found, make sure that {} has a lane {lane}",
                absolute(basecalls)
            )));
        }
        sort_tiles(&mut tiles)?;
        for &format in &formats {
            files.set_tiles_for_per_run_file(format, &tiles)?;
        }
        Ok(Self {
            basecalls: shown,
            lane,
            types: types.iter().copied().collect(),
            formats,
            tiles,
            cycles: rs.output_cycles(),
            lengths: rs.output_lengths(),
            output_descriptors: rs.output_descriptors(),
            files: Mutex::new(files),
            cbcl: Mutex::new(None),
            cbcl_lane: Mutex::new(None),
            read_cbcl_barcodes: false,
            apply_eamss: true,
        })
    }

    /// Whether a CBCL tile reads the barcode files of the barcodes
    /// directory (`NewIlluminaDataProvider` always does; the default is
    /// false).
    pub fn read_cbcl_barcodes(mut self, read: bool) -> Self {
        self.read_cbcl_barcodes = read;
        self
    }

    /// Whether a BCL tile runs Picard's EAMSS quality filter on each output
    /// read (default true; CBCL never runs EAMSS).
    pub fn apply_eamss(mut self, apply: bool) -> Self {
        self.apply_eamss = apply;
        self
    }

    /// The non-skip descriptors (`getOutputReadStructure`).
    pub fn output_descriptors(&self) -> &[(u32, super::read_structure::Kind)] {
        &self.output_descriptors
    }

    /// `getAvailableTiles`, in `TILE_NUMBER_COMPARATOR` order.
    pub fn tiles(&self) -> &[i32] {
        &self.tiles
    }

    pub fn lane(&self) -> i32 {
        self.lane
    }

    /// The output read lengths.
    pub fn lengths(&self) -> &[u32] {
        &self.lengths
    }

    /// The CBCL headers read so far.
    pub fn cbcl_header_reads(&self) -> usize {
        self.cbcl_lane
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .as_ref()
            .map_or(0, |lane| lane.headers.len())
    }

    /// `hasCbcls`, listed once on success.
    fn has_cbcls(&self) -> Result<bool> {
        let mut known = self.cbcl.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(found) = *known {
            return Ok(found);
        }
        let found = has_cbcls(Path::new(&self.basecalls), self.lane)?;
        *known = Some(found);
        Ok(found)
    }

    /// `makeDataProvider(tile)`'s checks.
    pub fn prepare(&self, tile: i32) -> Result<TileSource> {
        if self.has_cbcls()? {
            return self.prepare_cbcl(tile);
        }
        let mut files = self.files.lock().unwrap_or_else(|e| e.into_inner());
        if self.formats.iter().any(|f| f.is_multi_tile()) {
            return Err(multi_tile_refusal(&files.paths.basecall_lane_dir));
        }
        let wants = |t: DataType| self.types.contains(&t);
        let bcls = if wants(DataType::BaseCalls) || wants(DataType::QualityScores) {
            let bcls = match files.util(Format::Bcl)? {
                Util::PerTileCycle(util) => util.tile_files(tile, &self.cycles)?,
                _ => return Err(named("the BaseCalls format is not per tile and cycle")),
            };
            drop(BclTile::open(&bcls, &self.lengths)?);
            Some(bcls)
        } else {
            None
        };
        let positions = if wants(DataType::Position) {
            let format = self
                .formats
                .iter()
                .copied()
                .find(|f| matches!(f, Format::Locs | Format::Clocs | Format::Pos))
                .ok_or_else(|| named("no position format was chosen"))?;
            Some(per_tile_file(&mut files, format, tile)?)
        } else {
            None
        };
        let filter = if wants(DataType::PF) {
            Some(per_tile_file(&mut files, Format::Filter, tile)?)
        } else {
            None
        };
        let barcode = if wants(DataType::Barcodes) {
            Some(per_tile_file(&mut files, Format::Barcode, tile)?)
        } else {
            None
        };
        Ok(TileSource::Bcl {
            tile,
            bcls,
            positions,
            filter,
            barcode,
        })
    }

    /// `makeDataProvider(tile)` then the read.
    pub fn open<'t>(
        &self,
        tile: i32,
        tally: Option<&'t LowQualityTally>,
    ) -> Result<TileReader<'t>> {
        self.prepare(tile)?.open(self, tally)
    }

    fn prepare_cbcl(&self, tile: i32) -> Result<TileSource> {
        let lane = self.cbcl_lane()?;
        let filter = lane
            .filters
            .get(&tile)
            .cloned()
            .ok_or_else(|| picard(format!("Filter file for tile {tile} does not exist.")))?;
        let surfaces = {
            let mut sorted = lane.surfaces.lock().unwrap_or_else(|e| e.into_inner());
            match sorted.as_ref() {
                Some(found) => Arc::clone(found),
                None => {
                    let found = Arc::new(sort_cbcls(&lane.cbcls)?);
                    *sorted = Some(Arc::clone(&found));
                    found
                }
            }
        };
        Ok(TileSource::Cbcl {
            tile,
            filter,
            surfaces,
            lane,
        })
    }

    /// The `NewIlluminaDataProvider` constructor's lane files, found once.
    fn cbcl_lane(&self) -> Result<Arc<CbclLane>> {
        let mut known = self.cbcl_lane.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(lane) = known.as_ref() {
            return Ok(Arc::clone(lane));
        }
        let paths = self
            .files
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .paths
            .clone();
        let cbcls = cbcl_files(&paths.basecall_dir, self.lane)?;
        if cbcls.is_empty() {
            return Err(picard("No CBCL files found."));
        }
        for file in &cbcls {
            assert_readable(file)?;
        }
        let locs_file = paths.intensity_dir.join("s.locs");
        assert_readable(&locs_file)?;
        let locs = read_locs(&locs_file)?;
        let mut barcodes = BTreeMap::new();
        if self.read_cbcl_barcodes {
            let pattern = lane_tile_pattern(r"_barcode.txt(\.gz|\.bz2)?", self.lane)?;
            let listed = list_matching(&paths.barcode_dir, &pattern)?.ok_or_else(|| {
                named(format!(
                    "NullPointerException: the barcodes directory {} cannot be listed",
                    absolute(&paths.barcode_dir)
                ))
            })?;
            for file in listed {
                if let Some(tile) = file_to_tile(&super::file_name(&file)) {
                    barcodes.insert(tile, file);
                }
            }
        }
        let pattern = lane_tile_pattern(".filter", self.lane)?;
        let listed = list_matching(&paths.basecall_lane_dir, &pattern)?.unwrap_or_default();
        for file in &listed {
            assert_readable(file)?;
        }
        let mut filters = BTreeMap::new();
        for file in listed {
            if let Some(tile) = file_to_tile(&super::file_name(&file)) {
                filters.insert(tile, file);
            }
        }
        let lane = Arc::new(CbclLane {
            cbcls,
            locs,
            filters,
            barcodes,
            surfaces: Mutex::new(None),
            headers: HeaderCache::new(),
        });
        *known = Some(Arc::clone(&lane));
        Ok(lane)
    }
}

/// The tile's file of a per-tile format (`PerTileParser`'s constructor).
fn per_tile_file(files: &mut LaneFiles, format: Format, tile: i32) -> Result<PathBuf> {
    match files.util(format)? {
        Util::PerTile(util) => util.files().get(&tile).cloned().ok_or_else(|| {
            let held: Vec<String> = util.files().keys().map(i32::to_string).collect();
            named(format!(
                "NextTile ({tile}) is not contained by tilesToFiles ({})",
                held.join(",")
            ))
        }),
        _ => Err(named(format!("the {format:?} format is not per tile"))),
    }
}

/// `f` on every tile, `pool` tiles at once; the results in tile order.
/// The pool is cut to `pass::MAX_THREADS`: Picard's `NUM_PROCESSORS` has no
/// bound, and the results do not depend on the thread count. The calling
/// thread is one worker; a thread the system refuses leaves its tiles to
/// the others.
pub fn run_tiles<T: Send>(
    tiles: &[i32],
    pool: usize,
    f: impl Fn(usize, i32) -> Result<T> + Sync,
) -> Vec<Result<T>> {
    let slots: Vec<Mutex<Option<Result<T>>>> = tiles.iter().map(|_| Mutex::new(None)).collect();
    let next = AtomicUsize::new(0);
    let threads = pool.min(crate::pass::MAX_THREADS).min(tiles.len()).max(1);
    let work = || {
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            let Some(&tile) = tiles.get(i) else {
                break;
            };
            let result = f(i, tile);
            *slots[i].lock().unwrap_or_else(|e| e.into_inner()) = Some(result);
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..threads {
            if std::thread::Builder::new()
                .spawn_scoped(scope, work)
                .is_err()
            {
                break;
            }
        }
        work();
    });
    slots
        .into_iter()
        .map(|slot| {
            slot.into_inner()
                .unwrap_or_else(|e| e.into_inner())
                .unwrap_or_else(|| Err(named("a tile was not read")))
        })
        .collect()
}

#[cfg(test)]
mod tests;
