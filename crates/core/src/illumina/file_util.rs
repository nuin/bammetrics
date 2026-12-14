//! The lane file maps of `IlluminaFileUtil`, `ParameterizedFileUtil` and
//! its subclasses, the `.bci` tile index (`TileIndex`), and the format
//! choice of `IlluminaDataProviderFactory`.
//!
//! Picard builds each format's file map the first time it asks about that
//! format, and some of those constructors fail (`Not all BCL files in ...
//! have the same extension!`, `More than one filter file found in ...`, a
//! bad `.bci`). [`LaneFiles`] builds them in the same order, so the same
//! failure comes first.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use regex::Regex;

use super::bytes::file_len;
use super::{
    MAX_CYCLE_DIRS, MAX_TILES, absolute, assert_directory_is_readable, file_name, java_child,
    java_parent, java_path, list_matching, named, pattern, picard,
};
use crate::error::Result;

/// `IlluminaFileUtil.SupportedIlluminaFormat`, in declaration order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Format {
    Bcl,
    Cbcl,
    Locs,
    Clocs,
    Pos,
    Filter,
    Barcode,
    MultiTileFilter,
    MultiTileLocs,
    MultiTileBcl,
}

impl Format {
    pub const ALL: [Format; 10] = [
        Format::Bcl,
        Format::Cbcl,
        Format::Locs,
        Format::Clocs,
        Format::Pos,
        Format::Filter,
        Format::Barcode,
        Format::MultiTileFilter,
        Format::MultiTileLocs,
        Format::MultiTileBcl,
    ];

    pub fn is_multi_tile(self) -> bool {
        matches!(
            self,
            Format::MultiTileFilter | Format::MultiTileLocs | Format::MultiTileBcl
        )
    }
}

/// `IlluminaDataType`, in declaration order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DataType {
    Position,
    BaseCalls,
    QualityScores,
    PF,
    Barcodes,
}

impl DataType {
    pub const ALL: [DataType; 5] = [
        DataType::Position,
        DataType::BaseCalls,
        DataType::QualityScores,
        DataType::PF,
        DataType::Barcodes,
    ];

    /// `IlluminaDataType.valueOf`: the exact name.
    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|t| t.name() == name)
    }

    pub fn name(self) -> &'static str {
        match self {
            DataType::Position => "Position",
            DataType::BaseCalls => "BaseCalls",
            DataType::QualityScores => "QualityScores",
            DataType::PF => "PF",
            DataType::Barcodes => "Barcodes",
        }
    }

    /// `DATA_TYPE_TO_PREFERRED_FORMATS`.
    pub fn preferred_formats(self) -> &'static [Format] {
        match self {
            DataType::BaseCalls | DataType::QualityScores => {
                &[Format::MultiTileBcl, Format::Bcl, Format::Cbcl]
            }
            DataType::PF => &[Format::MultiTileFilter, Format::Filter],
            DataType::Position => &[
                Format::MultiTileLocs,
                Format::Locs,
                Format::Clocs,
                Format::Pos,
            ],
            DataType::Barcodes => &[Format::Barcode],
        }
    }
}

/// `IlluminaFileUtil.longLaneStr`: `L`, then the lane's decimal text padded
/// with zeros to three characters (`L001`, `L1234`, `L0-1`).
pub fn long_lane_str(lane: i32) -> String {
    format!("L{:0>3}", lane.to_string())
}

/// The directories `new IlluminaFileUtil(basecallDir, lane)` derives.
#[derive(Clone, Debug)]
pub struct RunPaths {
    pub lane: i32,
    pub basecall_dir: PathBuf,
    pub intensity_dir: PathBuf,
    pub basecall_lane_dir: PathBuf,
    pub intensity_lane_dir: PathBuf,
    /// Where `_barcode.txt` files are listed: `barcodeDirectory`, which
    /// defaults to `basecall_dir`.
    pub barcode_dir: PathBuf,
    /// `InterOp/TileMetricsOut.bin` beside `Data`; relative to the working
    /// directory when `Data` has no parent in the path as given.
    pub tile_metrics_out: PathBuf,
}

impl RunPaths {
    pub fn new(basecall_dir: &Path, lane: i32) -> Result<Self> {
        let given = java_path(basecall_dir);
        let intensity = java_parent(&given).ok_or_else(|| {
            picard(
                "java.lang.NullPointerException: Cannot invoke \"java.io.File.getParentFile()\" because \"this.intensityDir\" is null",
            )
        })?;
        let data = java_parent(&intensity).ok_or_else(|| {
            named(format!(
                "{given} needs two parent directories (Data/Intensities/BaseCalls) to find InterOp"
            ))
        })?;
        let run = java_parent(&data);
        let interop = java_child(run.as_deref(), "InterOp");
        let lane_name = long_lane_str(lane);
        Ok(Self {
            lane,
            basecall_dir: PathBuf::from(&given),
            intensity_dir: PathBuf::from(&intensity),
            basecall_lane_dir: Path::new(&given).join(&lane_name),
            intensity_lane_dir: Path::new(&intensity).join(&lane_name),
            barcode_dir: PathBuf::from(&given),
            tile_metrics_out: interop.join("TileMetricsOut.bin"),
        })
    }
}

/// `PerTilePerCycleFileUtil.getCycleFromDir`.
pub fn cycle_of_dir(dir: &Path) -> Result<i32> {
    let name = file_name(dir);
    let digits = name
        .strip_prefix('C')
        .and_then(|rest| rest.strip_suffix(".1"))
        .filter(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()))
        .ok_or_else(|| picard(format!("Invalid cycle directory name {name}")))?;
    let cycle = crate::java::parse_integer(digits, 32).map_err(picard)?;
    Ok(cycle as i32)
}

/// `IlluminaFileUtil.CYCLE_SUBDIRECTORY_PATTERN`.
pub fn cycle_dir_pattern() -> Regex {
    pattern(r"^C([0-9]+)\.1$")
}

/// The `C<n>.1` entries of `dir`, sorted by name; `None` when `dir`
/// cannot be listed.
pub fn cycle_dirs(dir: &Path) -> Result<Option<Vec<PathBuf>>> {
    let found = list_matching(dir, &cycle_dir_pattern())?;
    if let Some(dirs) = &found
        && dirs.len() > MAX_CYCLE_DIRS
    {
        return Err(named(format!(
            "{} holds more than {MAX_CYCLE_DIRS} cycle directories",
            absolute(dir)
        )));
    }
    Ok(found)
}

/// `IlluminaFileUtil.hasCbcls`: a `L00n_<tile>.cbcl` in any `C<n>.1` of the
/// lane directory.
pub fn has_cbcls(basecall_dir: &Path, lane: i32) -> Result<bool> {
    Ok(!cbcl_files(basecall_dir, lane)?.is_empty())
}

/// The CBCL files of a lane, cycle directory by cycle directory, as
/// `CheckIlluminaDirectory` and `NewIlluminaDataProvider` collect them.
pub fn cbcl_files(basecall_dir: &Path, lane: i32) -> Result<Vec<PathBuf>> {
    let lane_dir = basecall_dir.join(long_lane_str(lane));
    let Some(dirs) = cycle_dirs(&lane_dir)? else {
        return Ok(Vec::new());
    };
    let cbcl = pattern(&format!(r"^{}_([0-9]{{1,5}}).cbcl$", long_lane_str(lane)));
    let mut out = Vec::new();
    for dir in dirs {
        let files = list_matching(&dir, &cbcl)?.ok_or_else(|| {
            named(format!(
                "{} matches the cycle directory pattern but is not a directory",
                absolute(&dir)
            ))
        })?;
        out.extend(files);
    }
    Ok(out)
}

/// `ParameterizedFileUtil.makeLaneTileRegex`, `\d` as `[0-9]`.
pub fn lane_tile_pattern(end: &str, lane: i32) -> Result<Regex> {
    if lane < 0 {
        return Err(picard(format!("Lane ({lane}) cannot be negative")));
    }
    Ok(pattern(&format!("^s_{lane}_([0-9]{{1,5}}){end}$")))
}

/// `processTxtExtension`: a `.txt` file may be `.gz` or `.bz2` too.
fn end_pattern(extension: &str) -> String {
    if extension.ends_with(".txt") {
        format!(r"{extension}(\.gz|\.bz2)?")
    } else {
        extension.to_owned()
    }
}

/// `BaseIlluminaDataProvider.fileToTile`: `^s_\d+_(\d{1,5}).+`.
pub fn file_to_tile(name: &str) -> Option<i32> {
    let found = pattern(r"^s_[0-9]+_([0-9]{1,5}).+$").captures(name)?;
    found[1].parse().ok()
}

/// `ParameterizedFileUtil.getTiledFiles`: the non-empty (or every) files
/// of `dir` matching `pattern`, by tile; a later name wins a tile.
fn tiled_files(dir: &Path, pattern: &Regex, skip_empty: bool) -> Result<BTreeMap<i32, PathBuf>> {
    let mut map = BTreeMap::new();
    if !dir.exists() {
        return Ok(map);
    }
    assert_directory_is_readable(dir)?;
    for file in list_matching(dir, pattern)?.unwrap_or_default() {
        if skip_empty && file_len(&file) == 0 {
            continue;
        }
        let name = file_name(&file);
        let tile = pattern.captures(&name).expect("listed by this pattern")[1]
            .parse::<i32>()
            .expect("at most five digits");
        map.insert(tile, file);
        if map.len() > MAX_TILES {
            return Err(named(format!(
                "{} holds files for more than {MAX_TILES} tiles",
                absolute(dir)
            )));
        }
    }
    Ok(map)
}

/// `PerTileFileUtil`, and `PerTileOrPerRunFileUtil` when `run_file` may be
/// set.
#[derive(Clone, Debug)]
pub struct PerTile {
    extension: &'static str,
    base: PathBuf,
    files: BTreeMap<i32, PathBuf>,
    tiles: Vec<i32>,
    run_file: Option<PathBuf>,
}

impl PerTile {
    fn new(extension: &'static str, base: &Path, lane: i32, skip_empty: bool) -> Result<Self> {
        let regex = lane_tile_pattern(&end_pattern(extension), lane)?;
        let files = tiled_files(base, &regex, skip_empty)?;
        Ok(Self {
            extension,
            base: base.to_path_buf(),
            tiles: files.keys().copied().collect(),
            files,
            run_file: None,
        })
    }

    /// `PerTileOrPerRunFileUtil`: also one `s<extension>` (a `.` matching
    /// any character) in the parent of `base`.
    fn with_run_file(extension: &'static str, base: &Path, lane: i32) -> Result<Self> {
        let mut util = Self::new(extension, base, lane, true)?;
        let parent = base.parent().unwrap_or(Path::new(""));
        if parent.exists() {
            assert_directory_is_readable(parent)?;
            let found = list_matching(parent, &pattern(&format!("^s{extension}$")))?;
            if let Some(files) = found
                && files.len() == 1
            {
                util.run_file = files.into_iter().next();
            }
        }
        Ok(util)
    }

    pub fn files(&self) -> &BTreeMap<i32, PathBuf> {
        &self.files
    }

    pub fn run_file(&self) -> Option<&Path> {
        self.run_file.as_deref()
    }

    /// `verifyPerTile`.
    fn verify(&self, expected: &[i32]) -> Vec<String> {
        let base = match &self.run_file {
            Some(file) => file.parent().unwrap_or(Path::new("")).to_path_buf(),
            None => self.base.clone(),
        };
        if !base.exists() {
            return vec![format!(
                "Base directory({}) does not exist!",
                absolute(&base)
            )];
        }
        let missing: Vec<String> = expected
            .iter()
            .filter(|t| !self.tiles.contains(t))
            .map(i32::to_string)
            .collect();
        if missing.is_empty() {
            Vec::new()
        } else {
            vec![format!(
                "Missing tile [{}] for file type {}.",
                missing.join(", "),
                self.extension
            )]
        }
    }
}

/// `PerTilePerCycleFileUtil`: the BCL files by cycle, then tile.
#[derive(Clone, Debug)]
pub struct PerTileCycle {
    extension: &'static str,
    base: PathBuf,
    cycles: BTreeMap<i32, BTreeMap<i32, PathBuf>>,
    /// `HashSet<Integer>` order of every tile seen; `None` (Java's null)
    /// when the lane has no cycle directory.
    tiles: Option<Vec<i32>>,
}

impl PerTileCycle {
    fn new(extension: &'static str, base: &Path, lane: i32) -> Result<Self> {
        let regex = lane_tile_pattern(extension, lane)?;
        let mut util = Self {
            extension,
            base: base.to_path_buf(),
            cycles: BTreeMap::new(),
            tiles: None,
        };
        let dirs = cycle_dirs(base)?.unwrap_or_default();
        if dirs.is_empty() {
            return Ok(util);
        }
        let numbers = dirs
            .iter()
            .map(|dir| cycle_of_dir(dir))
            .collect::<Result<Vec<_>>>()?;
        let mut seen = Vec::new();
        let mut unique = BTreeSet::new();
        for (dir, cycle) in dirs.iter().zip(numbers) {
            let files = tiled_files(dir, &regex, true)?;
            for &tile in files.keys() {
                if unique.insert(tile) {
                    seen.push(tile);
                }
            }
            if unique.len() > MAX_TILES {
                return Err(named(format!(
                    "{} holds files for more than {MAX_TILES} tiles",
                    absolute(base)
                )));
            }
            util.cycles.insert(cycle, files);
        }
        let order = crate::java::integer_hash_set_order(&seen, 16)
            .map_err(|_| named("the BCL tiles fill one hash bin past Java's list limit"))?;
        util.tiles = Some(order);
        Ok(util)
    }

    fn available(&self) -> bool {
        self.cycles.values().any(|files| !files.is_empty())
    }

    pub fn extension(&self) -> &'static str {
        self.extension
    }

    /// `getFiles(tiles, cycles)`: the detected cycles among `cycles`, each
    /// with the files of `tiles` it holds.
    fn kept(&self, tiles: &[i32], cycles: &[u32]) -> BTreeMap<i32, BTreeMap<i32, PathBuf>> {
        let mut out = BTreeMap::new();
        for &cycle in cycles {
            let cycle = cycle as i32;
            if let Some(files) = self.cycles.get(&cycle) {
                let kept = tiles
                    .iter()
                    .filter_map(|t| files.get(t).map(|f| (*t, f.clone())))
                    .collect();
                out.insert(cycle, kept);
            }
        }
        out
    }

    fn verify(&self, expected: &[i32], cycles: &[u32]) -> Vec<String> {
        if !self.base.exists() {
            return vec![format!(
                "Base directory({}) does not exist!",
                absolute(&self.base)
            )];
        }
        let kept = self.kept(expected, cycles);
        let mut first_length: BTreeMap<i32, u64> = BTreeMap::new();
        let mut failures = Vec::new();
        for &cycle in cycles {
            let Some(files) = kept.get(&(cycle as i32)) else {
                failures.push(format!(
                    "Missing file for cycle {cycle} in directory {} for file type {}",
                    absolute(&self.base),
                    self.extension
                ));
                continue;
            };
            for &tile in expected {
                let Some(file) = files.get(&tile) else {
                    failures.push(format!(
                        "File type {} is missing a file for cycle {cycle} and tile {tile}",
                        self.extension
                    ));
                    continue;
                };
                let length = file_len(file);
                match first_length.get(&tile) {
                    None => {
                        first_length.insert(tile, length);
                    }
                    Some(&first) if self.extension != ".bcl.gz" && first != length => {
                        failures.push(format!(
                            "File type {} has cycles files of different length.  Current cycle ({cycle}) Length of first non-empty file ({first}) length of current cycle ({length}) File({})",
                            self.extension,
                            absolute(file)
                        ));
                    }
                    Some(_) => {}
                }
            }
        }
        failures
    }

    /// The BCL files of one tile for the output cycles, as `makeParser`
    /// checks them (`CycleIlluminaFileMap.assertValid`) and `BclReader`
    /// opens them.
    pub fn tile_files(&self, tile: i32, cycles: &[u32]) -> Result<Vec<PathBuf>> {
        let kept = self.kept(&[tile], cycles);
        if kept.len() != cycles.len() {
            return Err(picard(format!(
                "Expected CycledIlluminaFileMap to contain {} cycles but only {} were found!",
                cycles.len(),
                kept.len()
            )));
        }
        let first = kept.values().next().map_or(0, BTreeMap::len);
        if first != 1 {
            return Err(picard(format!(
                "Expected CycledIlluminaFileMap to contain 1 tiles but only {first} were found!"
            )));
        }
        kept.values()
            .enumerate()
            .map(|(i, files)| {
                files
                    .get(&tile)
                    .cloned()
                    .ok_or_else(|| picard(format!("Could not find BCL file for cycle {i}")))
            })
            .collect()
    }
}

/// htsjdk-free `TileIndex`: the `(tile, clusters)` records of a `.bci`.
pub fn read_tile_index(path: &Path) -> Result<Vec<(i32, i32)>> {
    let problem = || picard(format!("Problem reading {}", absolute(path)));
    if path.is_dir() {
        return Err(problem());
    }
    let len = file_len(path);
    if len / 8 > MAX_TILES as u64 {
        return Err(named(format!(
            "{} holds more than {MAX_TILES} tile records",
            absolute(path)
        )));
    }
    let raw = std::fs::read(path).map_err(|_| problem())?;
    let mut records = Vec::with_capacity(raw.len() / 8);
    for chunk in raw.chunks(8) {
        if chunk.len() < 8 {
            return Err(picard(format!(
                "{} has incomplete last block",
                absolute(path)
            )));
        }
        let tile = i32::from_le_bytes(chunk[..4].try_into().expect("4 bytes"));
        if tile < 0 {
            return Err(picard(format!(
                "Tile number too large in {}",
                absolute(path)
            )));
        }
        let clusters = i32::from_le_bytes(chunk[4..].try_into().expect("4 bytes"));
        if clusters < 0 {
            return Err(picard(format!(
                "Cluster size too large in {}",
                absolute(path)
            )));
        }
        records.push((tile, clusters));
    }
    Ok(records)
}

/// `MultiTileFileUtil` (filter and locs) and `MultiTileBclFileUtil`: a
/// `.bci` and the data files; detected and verified, never decoded.
#[derive(Clone, Debug)]
pub struct MultiTile {
    extension: &'static str,
    base: PathBuf,
    bci: PathBuf,
    tile_index: Option<Vec<(i32, i32)>>,
    data_file: Option<PathBuf>,
    /// `MultiTileBclFileUtil`: the `NNNN.bcl.bgzf` cycles.
    bgzf_cycles: BTreeSet<i32>,
}

impl MultiTile {
    /// `MultiTileFilterFileUtil` (`base` and `bci_dir` the BaseCalls lane
    /// directory) or `MultiTileLocsFileUtil` (`base` the Intensities lane
    /// directory).
    fn new(extension: &'static str, base: &Path, bci_dir: &Path, lane: i32) -> Result<Self> {
        let bci = bci_dir.join(format!("s_{lane}.bci"));
        let tile_index = if bci.exists() {
            Some(read_tile_index(&bci)?)
        } else {
            None
        };
        let files = list_matching(base, &pattern(&format!("^s_{lane}{extension}$")))?;
        let data_file = match files {
            None => None,
            Some(files) if files.len() > 1 => {
                return Err(picard(format!(
                    "More than one filter file found in {}",
                    absolute(base)
                )));
            }
            Some(files) => files.into_iter().next(),
        };
        Ok(Self {
            extension,
            base: base.to_path_buf(),
            bci,
            tile_index,
            data_file,
            bgzf_cycles: BTreeSet::new(),
        })
    }

    fn new_bcl(base: &Path, lane: i32) -> Result<Self> {
        let bci = base.join(format!("s_{lane}.bci"));
        let mut util = Self {
            extension: ".bcl.bgzf",
            base: base.to_path_buf(),
            bci: bci.clone(),
            tile_index: None,
            data_file: None,
            bgzf_cycles: BTreeSet::new(),
        };
        let files = list_matching(base, &pattern(r"^([0-9]{4}).bcl.bgzf$"))?;
        if bci.exists() {
            util.tile_index = Some(read_tile_index(&bci)?);
            for file in files.unwrap_or_default() {
                let name = file_name(&file);
                let cycle = name.split('.').next().unwrap_or_default();
                util.bgzf_cycles.insert(cycle.parse().expect("four digits"));
            }
        }
        Ok(util)
    }

    fn available(&self) -> bool {
        if self.extension == ".bcl.bgzf" {
            return self.bci.exists() && !self.bgzf_cycles.is_empty();
        }
        self.tile_index.is_some() && self.data_file.as_ref().is_some_and(|f| f.exists())
    }

    fn tiles(&self) -> Vec<i32> {
        self.tile_index
            .as_ref()
            .map(|index| index.iter().map(|&(tile, _)| tile).collect())
            .unwrap_or_default()
    }

    fn verify(&self, expected: &[i32], cycles: &[u32]) -> Vec<String> {
        let Some(index) = &self.tile_index else {
            return vec![format!(
                "Tile index({}) does not exist!",
                absolute(&self.bci)
            )];
        };
        let tiles: BTreeSet<i32> = index.iter().map(|&(tile, _)| tile).collect();
        let mut failures: Vec<String> = expected
            .iter()
            .filter(|t| !tiles.contains(t))
            .map(|t| format!("Tile {t} not found in {}", absolute(&self.bci)))
            .collect();
        if self.extension == ".bcl.bgzf" {
            for &cycle in cycles {
                if !self.bgzf_cycles.contains(&(cycle as i32)) {
                    failures.push(format!(
                        "{cycle}.bcl.bgzf not found in {}",
                        java_path(&self.base)
                    ));
                }
            }
        }
        failures
    }
}

/// One format's file map.
#[derive(Clone, Debug)]
pub enum Util {
    PerTile(PerTile),
    PerTileCycle(PerTileCycle),
    /// The CBCL "util": available when the lane has CBCLs; its tile list
    /// is Java's null.
    Cbcl {
        available: bool,
    },
    MultiTile(MultiTile),
}

impl Util {
    pub fn extension(&self) -> &'static str {
        match self {
            Util::PerTile(util) => util.extension,
            Util::PerTileCycle(util) => util.extension,
            Util::Cbcl { .. } => ".cbcl",
            Util::MultiTile(util) => util.extension,
        }
    }

    pub fn files_available(&self) -> bool {
        match self {
            Util::PerTile(util) => !util.files.is_empty() || util.run_file.is_some(),
            Util::PerTileCycle(util) => util.available(),
            Util::Cbcl { available } => *available,
            Util::MultiTile(util) => util.available(),
        }
    }

    /// `getTiles`; `None` for Java's null.
    pub fn tiles(&self) -> Option<Vec<i32>> {
        match self {
            Util::PerTile(util) => Some(util.tiles.clone()),
            Util::PerTileCycle(util) => util.tiles.clone(),
            Util::Cbcl { .. } => None,
            Util::MultiTile(util) => Some(util.tiles()),
        }
    }

    /// `checkTileCount`.
    pub fn check_tile_count(&self) -> bool {
        match self {
            Util::PerTile(util) => util.run_file.is_none(),
            Util::Cbcl { .. } => false,
            _ => true,
        }
    }
}

/// The formats `determineFormats` chose, each with the types it serves,
/// and the types no format serves.
pub type FormatChoice = (Vec<(Format, Vec<DataType>)>, Vec<DataType>);

/// The lane's file maps, built as Picard first asks for each format.
pub struct LaneFiles {
    pub paths: RunPaths,
    utils: BTreeMap<Format, Util>,
}

impl LaneFiles {
    /// `new IlluminaFileUtil(basecallDir, lane)`.
    pub fn scan(basecall_dir: &Path, lane: i32) -> Result<Self> {
        Self::scan_with_barcodes(basecall_dir, None, lane)
    }

    /// `new IlluminaFileUtil(basecallDir, barcodeDir, lane)`: barcode files
    /// listed in `barcode_dir` when given.
    pub fn scan_with_barcodes(
        basecall_dir: &Path,
        barcode_dir: Option<&Path>,
        lane: i32,
    ) -> Result<Self> {
        let mut paths = RunPaths::new(basecall_dir, lane)?;
        if let Some(dir) = barcode_dir {
            paths.barcode_dir = PathBuf::from(java_path(dir));
        }
        Ok(Self {
            paths,
            utils: BTreeMap::new(),
        })
    }

    /// `getUtil(format)`.
    pub fn util(&mut self, format: Format) -> Result<&mut Util> {
        if !self.utils.contains_key(&format) {
            let built = self.build(format)?;
            self.utils.insert(format, built);
        }
        Ok(self.utils.get_mut(&format).expect("inserted above"))
    }

    fn build(&self, format: Format) -> Result<Util> {
        let p = &self.paths;
        let lane = p.lane;
        Ok(match format {
            Format::Bcl => {
                let plain = PerTileCycle::new(".bcl", &p.basecall_lane_dir, lane)?;
                let gz = PerTileCycle::new(".bcl.gz", &p.basecall_lane_dir, lane)?;
                match (plain.available(), gz.available()) {
                    (true, true) => {
                        return Err(picard(format!(
                            "Not all BCL files in {} have the same extension!",
                            absolute(&p.basecall_lane_dir)
                        )));
                    }
                    (false, true) => Util::PerTileCycle(gz),
                    _ => Util::PerTileCycle(plain),
                }
            }
            Format::Cbcl => Util::Cbcl {
                available: has_cbcls(&p.basecall_dir, lane)?,
            },
            Format::Locs => Util::PerTile(PerTile::with_run_file(
                ".locs",
                &p.intensity_lane_dir,
                lane,
            )?),
            Format::Clocs => {
                Util::PerTile(PerTile::new(".clocs", &p.intensity_lane_dir, lane, true)?)
            }
            Format::Pos => Util::PerTile(PerTile::new("_pos.txt", &p.intensity_dir, lane, true)?),
            Format::Filter => {
                Util::PerTile(PerTile::new(".filter", &p.basecall_lane_dir, lane, true)?)
            }
            Format::Barcode => {
                Util::PerTile(PerTile::new("_barcode.txt", &p.barcode_dir, lane, false)?)
            }
            Format::MultiTileFilter => Util::MultiTile(MultiTile::new(
                ".filter",
                &p.basecall_lane_dir,
                &p.basecall_lane_dir,
                lane,
            )?),
            Format::MultiTileLocs => {
                let base = p.intensity_dir.join(long_lane_str(lane));
                Util::MultiTile(MultiTile::new(".locs", &base, &p.basecall_lane_dir, lane)?)
            }
            Format::MultiTileBcl => {
                Util::MultiTile(MultiTile::new_bcl(&p.basecall_lane_dir, lane)?)
            }
        })
    }

    /// `IlluminaDataProviderFactory.determineFormats` and
    /// `findUnmatchedTypes`: per type in enum order the first preferred
    /// format with files, grouped by format in enum order; then the types
    /// no format serves, in enum order (Picard's `HashSet` order of enum
    /// constants follows identity hashes, which no JVM order fixes).
    pub fn determine_formats(&mut self, types: &[DataType]) -> Result<FormatChoice> {
        let wanted: BTreeSet<DataType> = types.iter().copied().collect();
        let mut chosen: BTreeMap<Format, Vec<DataType>> = BTreeMap::new();
        let mut unmatched = Vec::new();
        for data_type in wanted {
            let mut found = None;
            for &format in data_type.preferred_formats() {
                if self.util(format)?.files_available() {
                    found = Some(format);
                    break;
                }
            }
            match found {
                Some(format) => chosen.entry(format).or_default().push(data_type),
                None => unmatched.push(data_type),
            }
        }
        Ok((chosen.into_iter().collect(), unmatched))
    }

    /// `getActualTiles`: the tiles of the first format that checks its tile
    /// count, after every such format is found to hold the same tiles.
    pub fn actual_tiles(&mut self, formats: &[Format]) -> Result<Vec<i32>> {
        if formats.is_empty() {
            return Err(picard(
                "0 Formats were specified.  You need to specify at least SupportedIlluminaFormat to use getTiles",
            ));
        }
        let mut checked = Vec::new();
        for &format in formats {
            let util = self.util(format)?;
            if util.check_tile_count() {
                checked.push(util.tiles().unwrap_or_default());
            }
        }
        let Some(first) = checked.first().cloned() else {
            return Ok(Vec::new());
        };
        for tiles in &checked {
            if first.len() != tiles.len() || !tiles.iter().all(|t| first.contains(t)) {
                return Err(picard(format!(
                    "Formats do not have the same number of tiles! {}",
                    self.summarize_tile_counts(formats)?
                )));
            }
        }
        Ok(first)
    }

    fn summarize_tile_counts(&mut self, formats: &[Format]) -> Result<String> {
        let mut parts = Vec::new();
        for &format in std::iter::once(&formats[0]).chain(formats) {
            let util = self.util(format)?;
            let tiles = util.tiles().ok_or_else(|| {
                named("the CBCL format has no tile list to print beside the other formats")
            })?;
            let tiles: Vec<String> = tiles.iter().map(i32::to_string).collect();
            parts.push(format!("{}({})", util.extension(), tiles.join(", ")));
        }
        Ok(parts.join(", "))
    }

    /// `setTilesForPerRunFile`: a run-level `s.locs` serves every tile.
    pub fn set_tiles_for_per_run_file(&mut self, format: Format, tiles: &[i32]) -> Result<()> {
        if let Util::PerTile(util) = self.util(format)?
            && let Some(run_file) = util.run_file.clone()
        {
            for &tile in tiles {
                util.files.insert(tile, run_file.clone());
            }
            util.tiles = tiles.to_vec();
        }
        Ok(())
    }

    /// `ParameterizedFileUtil.verify`: one line per failure. CBCL has no
    /// verify in Picard (`UnsupportedOperationException`).
    pub fn verify(&mut self, format: Format, tiles: &[i32], cycles: &[u32]) -> Result<Vec<String>> {
        Ok(match self.util(format)? {
            Util::PerTile(util) => util.verify(tiles),
            Util::PerTileCycle(util) => util.verify(tiles, cycles),
            Util::MultiTile(util) => util.verify(tiles, cycles),
            Util::Cbcl { .. } => {
                return Err(named(
                    "CBCL files are checked by their headers, not by verify",
                ));
            }
        })
    }
}
