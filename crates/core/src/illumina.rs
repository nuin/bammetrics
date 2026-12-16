//! Readers of an Illumina run folder as Picard 3.5.0 reads it (wave W35):
//! `RunInfo.xml`, the read structure, the lane file maps and the format
//! choice of `IlluminaFileUtil` and `IlluminaDataProviderFactory`, BCL
//! (plain and gzip), CBCL, `.filter`, `.locs`, `.clocs`, `_pos.txt`, the
//! `.bci` tile index, `InterOp/TileMetricsOut.bin` (versions 2 and 3) and
//! `EmpiricalPhasingMetricsOut.bin`.
//!
//! Every binary file is little endian. Every count read from a file is
//! checked against the file length or one of the caps below before a
//! buffer of that size is made, so a forged header fails with an error
//! instead of an allocation. Where Picard throws a Java runtime exception
//! on odd input (`NullPointerException`, `BufferUnderflowException`,
//! `NegativeArraySizeException`, `ArrayIndexOutOfBoundsException`,
//! `NoSuchElementException`), the reader fails with a sentence that starts
//! `bammetrics: `; the other messages are Picard's and htsjdk's texts.
//!
//! Multi-tile (NextSeq) layouts are reachable in Picard 3.5.0: the factory
//! prefers `MultiTileBcl`, `MultiTileFilter` and `MultiTileLocs` over the
//! per-tile formats. [`file_util`] detects them as Picard does and reads
//! their `.bci` tile index; nothing here decodes their records
//! ([`multi_tile_refusal`]).
//!
//! Wave W36 adds the shared tile [`provider`], the barcode [`matcher`], the
//! barcode list parser [`barcode_params`] and the `_barcode.txt` reader
//! [`barcode_file`].
//!
//! Directory listings are sorted by file name, where Picard takes the order
//! `readdir` gives. `ParameterizedFileUtil.escapePeriods` changes nothing
//! (its replacement `\.` is a literal `.`), so a `.` in a file-name pattern
//! matches any character here too.

pub mod barcode_file;
pub mod barcode_params;
pub mod basecalls_converter;
pub mod bcl;
pub mod bytes;
pub mod cbcl;
pub mod eamss;
pub mod file_util;
pub mod filter;
pub mod locs;
pub mod matcher;
pub mod provider;
pub mod read_structure;
pub mod run_info;
pub mod tile_metrics;
pub mod tile_order;

#[cfg(test)]
mod tests;

use std::path::{Path, PathBuf};

use regex::Regex;

use crate::error::{Error, Result};

/// `RunInfo.xml` is read whole under this size.
pub const MAX_RUN_INFO_BYTES: u64 = 16 << 20;
/// `<Read>` elements kept from `RunInfo.xml`.
pub const MAX_READS: usize = 1_000;
/// Descriptors of a read structure.
pub const MAX_DESCRIPTORS: usize = 1_000;
/// Cycles of a read structure (Picard sums them in a Java `int`).
pub const MAX_TOTAL_CYCLES: i64 = 100_000;
/// A `TileMetricsOut.bin` or `EmpiricalPhasingMetricsOut.bin` is read whole
/// under this size.
pub const MAX_INTEROP_BYTES: u64 = 256 << 20;
/// `C<n>.1` cycle directories of one lane or `InterOp` folder.
pub const MAX_CYCLE_DIRS: usize = 100_000;
/// Lanes of one tile metrics file.
pub const MAX_LANES: usize = 1_000;
/// Tiles of one lane (file maps, `.bci`, CBCL headers, tile metrics).
pub const MAX_TILES: usize = 100_000;
/// A CBCL header size `H` (the fixtures hold 65 bytes).
pub const MAX_CBCL_HEADER_BYTES: i64 = 1 << 20;
/// One CBCL tile block, inflated.
pub const MAX_CBCL_BLOCK_BYTES: i64 = 1 << 30;
/// The inflated CBCL blocks of one tile over every cycle decoded.
pub const MAX_CBCL_TILE_BYTES: u64 = 1 << 30;
/// Clusters of one BCL tile (Picard counts them in a Java `int`).
pub const MAX_CLUSTERS: u64 = i32::MAX as u64;
/// A `.filter`, `.locs`, `.clocs` or `_pos.txt` file (a real `s.locs`
/// holds 32.7 MB).
pub const MAX_CLUSTER_FILE_BYTES: u64 = 1 << 30;
/// One line of a `_pos.txt` file.
pub const MAX_POS_LINE_BYTES: usize = 1 << 20;
/// Matching entries kept from one directory listing.
pub const MAX_DIR_ENTRIES: usize = 1_000_000;

/// A failure Picard reports as a Java runtime exception, named here.
pub(crate) fn named(text: impl std::fmt::Display) -> Error {
    Error::Metric(format!("bammetrics: {text}"))
}

/// A failure with Picard's or htsjdk's message.
pub(crate) fn picard(text: impl Into<String>) -> Error {
    Error::Metric(text.into())
}

/// `File.getAbsolutePath`.
pub fn absolute(path: &Path) -> String {
    crate::java::absolute_path(path)
}

/// `File.getPath`: the path as given, repeated `/` collapsed and a trailing
/// `/` dropped.
pub fn java_path(path: &Path) -> String {
    crate::java::normalize_path(&path.to_string_lossy())
}

/// `new File(path).getParentFile()`, as text: `None` for a path with no
/// `/` (`BaseCalls`) and for `/`.
pub fn java_parent(path: &str) -> Option<String> {
    let path = crate::java::normalize_path(path);
    let index = path.rfind('/')?;
    if index == 0 {
        return (path.len() > 1).then(|| "/".to_owned());
    }
    Some(path[..index].to_owned())
}

/// `new File(parent, child)` with a parent that may be null.
pub fn java_child(parent: Option<&str>, child: &str) -> PathBuf {
    match parent {
        Some(parent) => Path::new(parent).join(child),
        None => PathBuf::from(child),
    }
}

/// htsjdk `IOUtil.assertFileIsReadable` (the `file://` messages).
pub fn assert_readable(path: &Path) -> Result<()> {
    crate::merge_ped_into_vcf::assert_readable(path)
}

/// htsjdk `IOUtil.assertDirectoryIsReadable` (`getAbsolutePath` texts).
pub fn assert_directory_is_readable(dir: &Path) -> Result<()> {
    let message = if !dir.exists() {
        "Directory does not exist"
    } else if !dir.is_dir() {
        "Cannot read from directory because it is not a directory"
    } else if std::fs::read_dir(dir).is_err() {
        "Directory exists but is not readable"
    } else {
        return Ok(());
    };
    Err(picard(format!("{message}: {}", absolute(dir))))
}

/// A Java file-name pattern: `\d` ported as `[0-9]` by the caller, matched
/// against the whole name.
pub(crate) fn pattern(text: &str) -> Regex {
    Regex::new(text).expect("the illumina patterns compile")
}

/// `IOUtil.getFilesMatchingRegexp`: the entries of `dir` whose whole name
/// matches, sorted by name; `None` where `File.listFiles` gives null (no
/// directory, or one that cannot be listed).
pub fn list_matching(dir: &Path, pattern: &Regex) -> Result<Option<Vec<PathBuf>>> {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return Ok(None);
    };
    let mut names = Vec::new();
    for entry in entries.flatten() {
        let name = entry.file_name();
        if pattern.is_match(&name.to_string_lossy()) {
            if names.len() == MAX_DIR_ENTRIES {
                return Err(named(format!(
                    "{} holds more than {MAX_DIR_ENTRIES} files matching {}",
                    absolute(dir),
                    pattern.as_str()
                )));
            }
            names.push(name);
        }
    }
    names.sort_by(|a, b| a.as_encoded_bytes().cmp(b.as_encoded_bytes()));
    Ok(Some(names.into_iter().map(|name| dir.join(name)).collect()))
}

/// The file name of `path` as Java's `File.getName` gives it.
pub(crate) fn file_name(path: &Path) -> String {
    path.file_name()
        .map_or_else(String::new, |name| name.to_string_lossy().into_owned())
}

/// The refusal of a lane whose chosen format is a multi-tile one.
pub fn multi_tile_refusal(lane_dir: &Path) -> Error {
    named(format!(
        "multi-tile (NextSeq) run folders are not supported: {}",
        absolute(lane_dir)
    ))
}
