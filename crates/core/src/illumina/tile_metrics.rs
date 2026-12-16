//! `InterOp/TileMetricsOut.bin` (`TileMetricsOutReader`, versions 2 and 3),
//! `EmpiricalPhasingMetricsOut.bin` (`EmpiricalPhasingMetricsOutReader`),
//! and the file lookups of `TileMetricsUtil` and
//! `IlluminaFileUtil.getExpectedTiles`.
//!
//! Version 2: a 2-byte header (version, record size 10), then records of
//! u16 lane, u16 tile, u16 metric code, f32 value. Version 3: a 6-byte
//! header (version, record size 15, f32 density), then records of u16
//! lane, i32 tile, u8 type (`t` for a cluster record), f32 value and 4
//! bytes not read; every version 3 record has metric code 0. Bytes after
//! the last whole record are ignored.

use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};

use super::bytes::{Cursor, read_binary};
use super::file_util::RunPaths;
use super::{
    MAX_CYCLE_DIRS, MAX_INTEROP_BYTES, MAX_LANES, MAX_TILES, absolute, assert_readable, java_path,
    list_matching, named, pattern, picard,
};
use crate::error::Result;
use crate::java::{JavaHash, JavaHashMap};

/// The version of a tile metrics file.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Version {
    V2,
    /// The header float (`uIntToFloat`), which Picard takes as the density.
    V3 {
        density: f32,
    },
}

impl Version {
    pub fn number(self) -> u8 {
        match self {
            Version::V2 => 2,
            Version::V3 { .. } => 3,
        }
    }
}

/// One record of a tile metrics file.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TileRecord {
    pub lane: u16,
    pub tile: i32,
    /// The metric code (0 for every version 3 record).
    pub code: u16,
    /// The version 3 record type (`b't'` for a cluster record), 0 in v2.
    pub kind: u8,
    pub value: f32,
}

impl TileRecord {
    /// `IlluminaTileMetrics.isClusterRecord`.
    pub fn is_cluster_record(&self) -> bool {
        self.kind == b't'
    }

    /// `renderMetricLocationKey`: `lane:tile`.
    pub fn location(&self) -> String {
        format!("{}:{}", self.lane, self.tile)
    }
}

/// The version of the file at `path`, read from its first byte alone, as
/// `new TileMetricsOutReader` does first.
pub fn read_version(path: &Path) -> Result<u8> {
    let raw = read_binary(path, 1, MAX_INTEROP_BYTES)?;
    Ok(raw[0])
}

/// Every record of a tile metrics file, in file order.
pub fn read_tile_metrics(path: &Path) -> Result<(Version, Vec<TileRecord>)> {
    let raw = read_binary(path, 1, MAX_INTEROP_BYTES)?;
    let (header, record) = match raw[0] {
        2 => (2u64, 10usize),
        3 => (6, 15),
        other => {
            return Err(named(format!(
                "{}: tile metrics version {other} is not supported (Picard 3.5.0 reads versions 2 and 3)",
                absolute(path)
            )));
        }
    };
    if header > raw.len() as u64 {
        return Err(picard(format!(
            "Header size({header}) is greater than file size({}) for file {}",
            raw.len(),
            absolute(path)
        )));
    }
    let what = absolute(path);
    let mut cursor = Cursor::new(&raw, &what);
    let version_byte = cursor.u8()?;
    let size = cursor.u8()?;
    if usize::from(size) != record {
        return Err(picard(format!(
            "TileMetricsOutReader expects the record size to be {record}.  Actual Record Size in Header({size})"
        )));
    }
    let version = if version_byte == 3 {
        Version::V3 {
            density: cursor.f32()?,
        }
    } else {
        Version::V2
    };
    let count = cursor.remaining() / record;
    let mut records = Vec::with_capacity(count);
    for _ in 0..count {
        let bytes = cursor.take(record)?;
        let mut one = Cursor::new(bytes, &what);
        records.push(match version {
            Version::V2 => TileRecord {
                lane: one.u16()?,
                tile: i32::from(one.u16()?),
                code: one.u16()?,
                kind: 0,
                value: one.f32()?,
            },
            Version::V3 { .. } => TileRecord {
                lane: one.u16()?,
                tile: one.i32()?,
                code: 0,
                kind: one.u8()?,
                value: one.f32()?,
            },
        });
    }
    Ok((version, records))
}

/// `TileMetricsUtil.findTileMetricsFiles`: `InterOp/TileMetricsOut.bin`,
/// then `InterOp/C<c>.1/TileMetricsOut.bin` for `c` from `total_cycles`
/// down to 1, those that exist.
pub fn find_tile_metrics_files(run: &Path, total_cycles: u32) -> Result<Vec<PathBuf>> {
    if total_cycles as usize > MAX_CYCLE_DIRS {
        return Err(named(format!(
            "{total_cycles} cycles is more than the {MAX_CYCLE_DIRS} cycle directories looked at"
        )));
    }
    let interop = run.join("InterOp");
    let mut candidates = vec![interop.join("TileMetricsOut.bin")];
    for cycle in (1..=total_cycles).rev() {
        candidates.push(
            interop
                .join(format!("C{cycle}.1"))
                .join("TileMetricsOut.bin"),
        );
    }
    let files: Vec<PathBuf> = candidates.into_iter().filter(|p| p.exists()).collect();
    if files.is_empty() {
        let shown = java_path(&interop);
        return Err(picard(format!(
            "No InterOp file found in {shown} or any of its cycle directories.\""
        )));
    }
    Ok(files)
}

/// The key of `determineLastValueForLaneTileMetricsCode`'s map.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct LaneTileCode(i32, i32, i32);

impl JavaHash for LaneTileCode {
    /// `IlluminaLaneTileCode.hashCode`.
    fn java_hash(&self) -> i32 {
        self.0
            .wrapping_mul(31)
            .wrapping_add(self.1)
            .wrapping_mul(31)
            .wrapping_add(self.2)
    }
}

/// `determineLastValueForLaneTileMetricsCode`: the last record of each
/// lane, tile and code, in the iteration order of Picard's `HashMap`.
pub fn latest_records(records: &[TileRecord]) -> Result<Vec<TileRecord>> {
    let mut map: JavaHashMap<LaneTileCode, TileRecord> = JavaHashMap::new();
    for record in records {
        let key = LaneTileCode(i32::from(record.lane), record.tile, i32::from(record.code));
        map.put(key, *record).map_err(|_| {
            named("the tile metrics records fill one hash bin past Java's list limit")
        })?;
    }
    Ok(map.order().into_iter().map(|(_, record)| *record).collect())
}

/// The lanes of `records`, first seen first, at most [`MAX_LANES`].
pub fn lanes(records: &[TileRecord]) -> Result<Vec<u16>> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for record in records {
        if seen.insert(record.lane) {
            if out.len() == MAX_LANES {
                return Err(named(format!(
                    "the tile metrics hold more than {MAX_LANES} lanes"
                )));
            }
            out.push(record.lane);
        }
    }
    Ok(out)
}

/// `partitionTileMetricsByLocation`: records grouped by `lane:tile` in the
/// iteration order of `Collectors.groupingBy`'s `HashMap`; each group keeps
/// the order of `records`.
pub fn group_by_location(records: &[TileRecord]) -> Result<Vec<(String, Vec<TileRecord>)>> {
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut groups: Vec<(String, Vec<TileRecord>)> = Vec::new();
    for record in records {
        let key = record.location();
        let at = *index.entry(key.clone()).or_insert_with(|| {
            groups.push((key, Vec::new()));
            groups.len() - 1
        });
        groups[at].1.push(*record);
    }
    let hashes: Vec<i32> = groups
        .iter()
        .map(|(key, _)| crate::java::string_hash_code(key))
        .collect();
    let order = crate::java::compute_if_absent_order(&hashes)
        .ok_or_else(|| named("the tile locations fill one hash bin past Java's list limit"))?;
    let mut slots: Vec<Option<(String, Vec<TileRecord>)>> = groups.into_iter().map(Some).collect();
    Ok(order
        .into_iter()
        .map(|i| slots[i].take().expect("each index once"))
        .collect())
}

/// One record of `EmpiricalPhasingMetricsOut.bin`: a 2-byte header not
/// checked, then 16-byte records of u16 lane, i32 tile, u16 cycle (not
/// used), f32 phasing and f32 prephasing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PhasingRecord {
    pub lane: u16,
    pub tile: i32,
    pub phasing: f32,
    pub prephasing: f32,
}

pub fn read_empirical_phasing(path: &Path) -> Result<Vec<PhasingRecord>> {
    let raw = read_binary(path, 2, MAX_INTEROP_BYTES)?;
    let what = absolute(path);
    let body = &raw[2..];
    let mut records = Vec::with_capacity(body.len() / 16);
    for chunk in body.as_chunks::<16>().0 {
        let mut one = Cursor::new(chunk, &what);
        let lane = one.u16()?;
        let tile = one.i32()?;
        one.u16()?;
        records.push(PhasingRecord {
            lane,
            tile,
            phasing: one.f32()?,
            prephasing: one.f32()?,
        });
    }
    Ok(records)
}

/// `renderPhasingMetricsFilesFromBasecallingDirectory`: the first file
/// whose name matches `EmpiricalPhasingMetricsOut.bin` (a `.` matching any
/// character) in each `InterOp/C<c>.1`, by cycle.
pub fn phasing_files(run: &Path) -> Result<HashMap<i32, PathBuf>> {
    let interop = run.join("InterOp");
    let cycle_dirs = list_matching(&interop, &pattern(r"^C([0-9]+)\.1$"))?.ok_or_else(|| {
        named(format!(
            "{} cannot be listed for EmpiricalPhasingMetricsOut.bin files",
            absolute(&interop)
        ))
    })?;
    if cycle_dirs.len() > MAX_CYCLE_DIRS {
        return Err(named(format!(
            "{} holds more than {MAX_CYCLE_DIRS} cycle directories",
            absolute(&interop)
        )));
    }
    let file_pattern = pattern("^EmpiricalPhasingMetricsOut.bin$");
    let mut out = HashMap::new();
    for dir in cycle_dirs {
        let files = list_matching(&dir, &file_pattern)?
            .ok_or_else(|| named(format!("{} is not a directory", absolute(&dir))))?;
        if let Some(first) = files.into_iter().next() {
            out.insert(super::file_util::cycle_of_dir(&dir)?, first);
        }
    }
    Ok(out)
}

/// `IlluminaFileUtil.getExpectedTiles`: every tile of `lane` in
/// `InterOp/TileMetricsOut.bin` beside the run's `Data` directory, unique
/// and ascending.
pub fn expected_tiles(paths: &RunPaths) -> Result<Vec<i32>> {
    let file = &paths.tile_metrics_out;
    assert_readable(file)?;
    let (_, records) = read_tile_metrics(file)?;
    let mut tiles = BTreeSet::new();
    for record in records {
        if i32::from(record.lane) == paths.lane {
            tiles.insert(record.tile);
            if tiles.len() > MAX_TILES {
                return Err(named(format!(
                    "{} lists more than {MAX_TILES} tiles for lane {}",
                    absolute(file),
                    paths.lane
                )));
            }
        }
    }
    Ok(tiles.into_iter().collect())
}
