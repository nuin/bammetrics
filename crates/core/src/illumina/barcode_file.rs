//! `s_<lane>_<tile>_barcode.txt[.gz]` files as `BarcodeFileReader` reads
//! them: htsjdk's `BasicInputParser(false, file)` (space and tab split a
//! line, two in a row give an empty field; empty lines and `#` lines
//! skipped; the field count from the first line), one line per cluster.
//! A line whose second field is exactly `Y` gives its third field, the
//! matched barcode; any other line gives none.
//!
//! The file is read line by line, at most `max_lines` lines and
//! [`MAX_LINE_BYTES`](super::barcode_params::MAX_LINE_BYTES) per line. A
//! `.bz2` name matches Picard's file pattern, but htsjdk reads it as plain
//! text; here it is refused.

use std::path::{Path, PathBuf};

use super::barcode_params::{Delimiters, InputParser};
use super::{absolute, named};
use crate::error::Result;

/// `BarcodeFileReader`.
pub struct BarcodeFileReader {
    parser: InputParser,
    path: PathBuf,
    read: u64,
    max_lines: u64,
}

impl BarcodeFileReader {
    /// Opens `path`; `max_lines` bounds the lines handed out.
    pub fn open(path: &Path, max_lines: u64) -> Result<Self> {
        if super::file_name(path).ends_with(".bz2") {
            return Err(named(format!(
                "bzip2 barcode files are not supported: {}",
                absolute(path)
            )));
        }
        Ok(Self {
            parser: InputParser::open(path, Delimiters::SpaceOrTab)?,
            path: path.to_path_buf(),
            read: 0,
            max_lines,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The lines handed out so far.
    pub fn lines_read(&self) -> u64 {
        self.read
    }

    /// `hasNext`.
    pub fn has_next(&mut self) -> Result<bool> {
        self.parser.has_next()
    }

    /// `next`: `None` past the last line, `Some(None)` for a cluster without
    /// a matched barcode, `Some(Some(barcode))` for a `Y` line.
    pub fn next_barcode(&mut self) -> Result<Option<Option<String>>> {
        if self.read == self.max_lines && self.parser.has_next()? {
            return Err(named(format!(
                "{} holds more than {} lines",
                absolute(&self.path),
                self.max_lines
            )));
        }
        let Some(fields) = self.parser.next()? else {
            return Ok(None);
        };
        self.read += 1;
        let shown = || absolute(&self.path);
        let yes = match fields.get(1) {
            None => {
                return Err(named(format!(
                    "{}: line {} has one field, a barcode line needs at least 2",
                    shown(),
                    self.read
                )));
            }
            Some(None) => {
                return Err(named(format!(
                    "{}: line {} has an empty second field",
                    shown(),
                    self.read
                )));
            }
            Some(Some(field)) => field == "Y",
        };
        if !yes {
            return Ok(Some(None));
        }
        match fields.get(2) {
            Some(barcode) => Ok(Some(barcode.clone())),
            None => Err(named(format!(
                "{}: line {} is a Y line with no barcode field",
                shown(),
                self.read
            ))),
        }
    }
}
