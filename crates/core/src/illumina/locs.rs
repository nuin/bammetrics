//! Cluster positions: `.locs` (`LocsFileReader`), `.clocs`
//! (`ClocsFileReader`) and `_pos.txt` (`PosFileReader`), each checked as
//! `AbstractIlluminaPositionFileReader.PositionInfo` checks a position.

use std::io::BufRead;
use std::path::Path;

use super::bytes::{Cursor, assert_total_elements, read_binary, read_capped};
use super::{
    MAX_CLUSTER_FILE_BYTES, MAX_POS_LINE_BYTES, absolute, assert_readable, file_name, named,
    pattern, picard,
};
use crate::error::Result;

/// `PositionInfo.MIN_POS` and `MAX_POS` (`9999999.99f` is `1.0E7`).
const MIN_POS: f32 = -10.0;
const MAX_POS: f32 = 9_999_999.99;

/// One cluster position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Position {
    pub x: f32,
    pub y: f32,
    pub lane: i32,
    pub tile: i32,
}

impl Position {
    /// `new PositionInfo(x, y, lane, tile)`.
    pub fn new(x: f32, y: f32, lane: i32, tile: i32) -> Result<Self> {
        if x < MIN_POS || y < MIN_POS || x > MAX_POS || y > MAX_POS {
            let f = |v: f32| crate::vcf::format_fixed(f64::from(v), 6);
            return Err(picard(format!(
                "Cluster location not in the range {}..{}. x: {}; y: {}; lane: {lane}; tile: {tile}",
                f(MIN_POS),
                f(MAX_POS),
                f(x),
                f(y)
            )));
        }
        Ok(Self { x, y, lane, tile })
    }

    /// `xQseqCoord`: `Math.round(x * 10 + 1000)` in float arithmetic.
    pub fn qseq_x(&self) -> i32 {
        qseq(self.x)
    }

    pub fn qseq_y(&self) -> i32 {
        qseq(self.y)
    }
}

/// `PositionInfo`'s qseq coordinate of `pos`.
pub fn qseq(pos: f32) -> i32 {
    let value = pos * 10.0_f32 + 1000.0_f32;
    crate::java::java_round(f64::from(value)) as i32
}

/// The positions of a `.locs`, `.clocs` or `_pos.txt` file, by its name;
/// `s.locs` (a run-level file) has lane and tile 0.
pub fn read_positions(path: &Path) -> Result<Vec<Position>> {
    let name = file_name(path);
    if name.ends_with(".clocs") {
        read_clocs(path)
    } else if name.ends_with(".locs") {
        read_locs(path)
    } else {
        read_pos_txt(path)
    }
}

/// `fileNameToLaneAndTile`, or 0 and 0 for `s.locs`.
fn lane_and_tile(path: &Path) -> Result<(i32, i32)> {
    let name = file_name(path);
    if name == "s.locs" {
        return Ok((0, 0));
    }
    let last = name.rsplit(':').next().unwrap_or_default();
    let regex =
        pattern(r"^s_([0-9]+)_([0-9]+)(_pos\.txt|\.locs|\.clocs|_pos\.txt.gz|_pos\.txt.bz2)$");
    let bad = || {
        picard(format!(
            "File name not of the right structure: <filePath>/s_<lane>_<tile>(_pos.txt|_pos.txt.gz|_pos.txt.bz2.locs|.clocs).  File name ({name})"
        ))
    };
    let found = regex.captures(last).ok_or_else(bad)?;
    let number = |i: usize| -> Result<i32> {
        Ok(crate::java::parse_integer(&found[i], 32).map_err(picard)? as i32)
    };
    Ok((number(1)?, number(2)?))
}

/// `.locs`: i32 1, f32 1.0, u32 cluster count, then x and y floats.
pub fn read_locs(path: &Path) -> Result<Vec<Position>> {
    let (lane, tile) = lane_and_tile(path)?;
    read_locs_as(path, lane, tile)
}

/// `new LocsFileReader(file, lane, tile)`.
pub fn read_locs_as(path: &Path, lane: i32, tile: i32) -> Result<Vec<Position>> {
    const HEADER: u64 = 12;
    let raw = read_binary(path, HEADER, MAX_CLUSTER_FILE_BYTES)?;
    let what = absolute(path);
    let mut cursor = Cursor::new(&raw, &what);
    let first = cursor.i32()?;
    if first != 1 {
        return Err(picard(format!(
            "First header byte of locs files should be 1 value found({first})"
        )));
    }
    if cursor.f32()? != 1.0 {
        return Err(picard(format!(
            "First header byte of locs files should be 1.0 value found({first})"
        )));
    }
    let clusters = cursor.u32()?;
    assert_total_elements(path, raw.len() as u64, HEADER, 4, clusters * 2)?;
    let mut out = Vec::with_capacity(clusters as usize);
    for _ in 0..clusters {
        let x = cursor.f32()?;
        let y = cursor.f32()?;
        out.push(Position::new(x, y, lane, tile)?);
    }
    Ok(out)
}

/// `ClocsFileReader`: u8 (not used), u32 bin count, then per bin a u8
/// count and that many pairs of u8 x and y in tenths of a pixel; bins run
/// in rows of 82 (`ceil(2048 / 25)`), each 25 pixels wide and tall.
pub fn read_clocs(path: &Path) -> Result<Vec<Position>> {
    const HEADER: u64 = 5;
    const BLOCK: f32 = 25.0;
    const BINS_IN_ROW: i64 = 82;
    let (lane, tile) = lane_and_tile(path)?;
    let raw = read_binary(path, HEADER, MAX_CLUSTER_FILE_BYTES)?;
    let what = absolute(path);
    let mut cursor = Cursor::new(&raw, &what);
    cursor.u8()?;
    let bins = cursor.u32()?;
    if bins > cursor.remaining() as i64 {
        return Err(named(format!(
            "{what} names {bins} bins, but only {} bytes follow its header",
            cursor.remaining()
        )));
    }
    let short = || named(format!("{what} ends inside a bin"));
    let next_byte = |c: &mut Cursor<'_>| c.u8().map_err(|_| short());
    let (mut x_offset, mut y_offset) = (0.0_f32, 0.0_f32);
    let mut bin: i64 = 0;
    let mut in_bin = i64::from(next_byte(&mut cursor)?);
    let mut taken: i64 = 0;
    let mut out = Vec::with_capacity(cursor.remaining() / 2);
    loop {
        // checkAndAdvanceBin: skip finished and empty bins.
        while taken >= in_bin && bin < bins {
            if (bin + 1) % BINS_IN_ROW == 0 {
                x_offset = 0.0;
                y_offset += BLOCK;
            } else {
                x_offset += BLOCK;
            }
            bin += 1;
            if bin < bins {
                in_bin = i64::from(next_byte(&mut cursor)?);
                taken = 0;
            }
        }
        // hasNext.
        let remain = taken < in_bin || bin < bins - 1;
        if !remain {
            if cursor.remaining() > 0 {
                return Err(picard(format!(
                    "Read the number of expected bins( {bins}) but still had more elements in file( {what}) "
                )));
            }
            return Ok(out);
        }
        let x = f32::from(next_byte(&mut cursor)?) / 10.0 + x_offset;
        let y = f32::from(next_byte(&mut cursor)?) / 10.0 + y_offset;
        taken += 1;
        out.push(Position::new(x, y, lane, tile)?);
    }
}

/// `PosFileReader`: two floats per line, white space between them, no
/// negative value; blank lines are skipped. A `.gz` file is inflated; a
/// `.bz2` one is refused.
pub fn read_pos_txt(path: &Path) -> Result<Vec<Position>> {
    let (lane, tile) = lane_and_tile(path)?;
    assert_readable(path)?;
    let name = file_name(path);
    if name.ends_with(".bz2") {
        return Err(named(format!(
            "{}: bzip2 position files are not supported",
            absolute(path)
        )));
    }
    let raw = read_capped(path, MAX_CLUSTER_FILE_BYTES)?;
    let text = if name.ends_with(".gz") {
        inflate(path, &raw)?
    } else {
        raw
    };
    let mut out = Vec::new();
    let mut reader = std::io::Cursor::new(text);
    let mut line = Vec::new();
    let mut number = 0usize;
    loop {
        line.clear();
        let read = std::io::Read::take(&mut reader, MAX_POS_LINE_BYTES as u64 + 1)
            .read_until(b'\n', &mut line)
            .expect("in memory");
        if read == 0 {
            return Ok(out);
        }
        number += 1;
        if line.len() > MAX_POS_LINE_BYTES {
            return Err(named(format!(
                "{} line {number} is longer than {MAX_POS_LINE_BYTES} bytes",
                absolute(path)
            )));
        }
        let text = String::from_utf8_lossy(&line);
        let text = text.trim_end_matches(['\n', '\r']);
        let fields: Vec<&str> = text.split([' ', '\t']).filter(|f| !f.is_empty()).collect();
        if fields.is_empty() {
            continue;
        }
        let context =
            || format!("pos file( {name} ) on line number( {number} ) with current line = {text}");
        if fields.len() != 2 {
            return Err(picard(format!(
                "Pos file number of values != 2, found ({}){}",
                fields.len(),
                context()
            )));
        }
        let value = |t: &str| {
            crate::java::parse_float(t)
                .ok()
                .filter(|v| v.partial_cmp(&0.0) != Some(std::cmp::Ordering::Less))
        };
        match (value(fields[0]), value(fields[1])) {
            (Some(x), Some(y)) => out.push(Position::new(x, y, lane, tile)?),
            _ => return Err(picard(format!("Bad x or y value in {}", context()))),
        }
    }
}

fn inflate(path: &Path, raw: &[u8]) -> Result<Vec<u8>> {
    use std::io::Read;
    let mut out = Vec::new();
    crate::gzip::GzipReader::new(raw)
        .take(MAX_CLUSTER_FILE_BYTES + 1)
        .read_to_end(&mut out)
        .map_err(|e| named(format!("{}: {e}", absolute(path))))?;
    if out.len() as u64 > MAX_CLUSTER_FILE_BYTES {
        return Err(named(format!(
            "{} inflates past {MAX_CLUSTER_FILE_BYTES} bytes",
            absolute(path)
        )));
    }
    Ok(out)
}
