//! htsjdk `SamRecordTrackingBuffer`: the records in input order, each with
//! a result once it has been through duplicate marking. The head leaves
//! once it has a result. Records past the memory limit go to spill files of
//! `block_size` records under the run's [`TempDir`] and come back in order;
//! output does not depend on either size.
//!
//! Records held in memory always come before the spilled ones: once one
//! record is spilled, later records are spilled too until the spill files
//! are read back. The head is always in memory, so a message can name it.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::PathBuf;

use crate::bam_raw::RawRecord;
use crate::error::{Error, Result};
use crate::spill::TempDir;

/// What the buffer holds in memory before it spills.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BufferLimits {
    /// Records (`MAX_RECORDS_IN_RAM`).
    pub records: usize,
    /// Bytes of record data, when bounded (a chain's `--sort-memory`).
    pub bytes: Option<usize>,
}

/// No result yet.
const UNEXAMINED: u8 = 0;
const KEPT: u8 = 1;
const DUPLICATE: u8 = 2;

/// One spill file: `count` records from ordinal `first`.
struct SpillFile {
    path: PathBuf,
    first: u64,
    count: u64,
    /// Open while records are added.
    writer: Option<BufWriter<File>>,
    /// Open once records are read back; `read` of them so far.
    reader: Option<BufReader<File>>,
    read: u64,
}

pub struct Buffer<'t> {
    temp: &'t TempDir,
    block_size: u64,
    limits: BufferLimits,
    /// Ordinal of the head.
    head: u64,
    /// One state per held record, from the head.
    states: VecDeque<u8>,
    /// The first held records.
    memory: VecDeque<RawRecord>,
    memory_bytes: usize,
    /// The held records after `memory`, oldest file first.
    spilled: VecDeque<SpillFile>,
    /// Records written to spill files so far.
    spilled_records: u64,
}

impl<'t> Buffer<'t> {
    /// `block_size` records per spill file (0 is taken as 1).
    pub fn new(temp: &'t TempDir, block_size: usize, limits: BufferLimits) -> Self {
        Self {
            temp,
            block_size: block_size.max(1) as u64,
            limits,
            head: 0,
            states: VecDeque::new(),
            memory: VecDeque::new(),
            memory_bytes: 0,
            spilled: VecDeque::new(),
            spilled_records: 0,
        }
    }

    /// Records written to spill files so far.
    pub fn spilled(&self) -> u64 {
        self.spilled_records
    }

    /// Records held.
    pub fn len(&self) -> u64 {
        self.states.len() as u64
    }

    pub fn is_empty(&self) -> bool {
        self.states.is_empty()
    }

    /// The ordinal the next pushed record gets.
    pub fn next_ordinal(&self) -> u64 {
        self.head + self.len()
    }

    /// The head record.
    pub fn head(&self) -> Option<&RawRecord> {
        self.memory.front()
    }

    /// Append `record`; its ordinal.
    pub fn push(&mut self, record: RawRecord) -> Result<u64> {
        let ordinal = self.next_ordinal();
        let size = record.as_bytes().len();
        let fits = self.spilled.is_empty()
            && (self.memory.is_empty()
                || (self.memory.len() < self.limits.records
                    && self
                        .limits
                        .bytes
                        .is_none_or(|limit| self.memory_bytes + size <= limit)));
        if fits {
            self.memory_bytes += size;
            self.memory.push_back(record);
        } else {
            self.spill(&record, ordinal)?;
        }
        self.states.push_back(UNEXAMINED);
        Ok(ordinal)
    }

    fn spill(&mut self, record: &RawRecord, ordinal: u64) -> Result<()> {
        self.spilled_records += 1;
        let open = self
            .spilled
            .back()
            .is_some_and(|f| f.writer.is_some() && f.count < self.block_size);
        if !open {
            let (path, file) = self.temp.create_file("held")?;
            self.spilled.push_back(SpillFile {
                path,
                first: ordinal,
                count: 0,
                writer: Some(BufWriter::new(file)),
                reader: None,
                read: 0,
            });
        }
        let Some(last) = self.spilled.back_mut() else {
            unreachable!("a spill file was just opened")
        };
        let path = last.path.clone();
        let Some(writer) = last.writer.as_mut() else {
            unreachable!("the last spill file is open")
        };
        record
            .write_to(writer)
            .map_err(|source| Error::Output { path, source })?;
        last.count += 1;
        Ok(())
    }

    /// The result of the record at `ordinal`; the last call wins.
    pub fn set_result(&mut self, ordinal: u64, duplicate: bool) -> Result<()> {
        let slot = ordinal
            .checked_sub(self.head)
            .and_then(|i| self.states.get_mut(i as usize))
            .ok_or_else(|| {
                Error::Metric(format!(
                    "Attempted to set examined information on a samRecordWithOrdinal whose index \
                     is not found in the SamRecordTrackingBuffer. recordIndex: {ordinal}"
                ))
            })?;
        *slot = if duplicate { DUPLICATE } else { KEPT };
        Ok(())
    }

    /// The head and its result, once it has one.
    pub fn pop_ready(&mut self) -> Result<Option<(RawRecord, bool)>> {
        match self.states.front() {
            None | Some(&UNEXAMINED) => return Ok(None),
            Some(_) => {}
        }
        let state = self.states.pop_front().unwrap_or(UNEXAMINED);
        let Some(record) = self.memory.pop_front() else {
            unreachable!("the head is held in memory")
        };
        self.memory_bytes -= record.as_bytes().len();
        self.head += 1;
        if self.memory.is_empty() && !self.spilled.is_empty() {
            let next = self.read_spilled()?;
            self.memory_bytes += next.as_bytes().len();
            self.memory.push_back(next);
        }
        Ok(Some((record, state == DUPLICATE)))
    }

    /// The next spilled record; a file read to its end is removed.
    fn read_spilled(&mut self) -> Result<RawRecord> {
        let Some(front) = self.spilled.front_mut() else {
            unreachable!("a spill file is held")
        };
        let path = front.path.clone();
        let input = |source| Error::Input {
            path: path.clone(),
            source,
        };
        if let Some(mut writer) = front.writer.take() {
            writer.flush().map_err(input)?;
        }
        if front.reader.is_none() {
            front.reader = Some(BufReader::new(File::open(&path).map_err(input)?));
        }
        let Some(reader) = front.reader.as_mut() else {
            unreachable!("the reader was just opened")
        };
        let mut record = RawRecord::default();
        if !record.read_from(reader).map_err(input)? {
            return Err(input(std::io::ErrorKind::UnexpectedEof.into()));
        }
        front.read += 1;
        if front.read == front.count {
            self.spilled.pop_front();
            self.temp.remove(&path);
        }
        Ok(record)
    }

    /// The record at `ordinal`, read from its spill file when spilled; for
    /// a message.
    pub fn record(&mut self, ordinal: u64) -> Result<Option<RawRecord>> {
        let Some(index) = ordinal.checked_sub(self.head).filter(|&i| i < self.len()) else {
            return Ok(None);
        };
        if let Some(record) = self.memory.get(index as usize) {
            return Ok(Some(record.clone()));
        }
        let Some(file) = self
            .spilled
            .iter_mut()
            .find(|f| f.first <= ordinal && ordinal < f.first + f.count)
        else {
            return Ok(None);
        };
        let input = |source| Error::Input {
            path: file.path.clone(),
            source,
        };
        if let Some(writer) = file.writer.as_mut() {
            writer.flush().map_err(input)?;
        }
        let mut reader = BufReader::new(File::open(&file.path).map_err(input)?);
        let mut record = RawRecord::default();
        for _ in file.first..=ordinal {
            if !record.read_from(&mut reader).map_err(input)? {
                return Ok(None);
            }
        }
        Ok(Some(record))
    }

    /// Spill files held.
    pub fn spill_files(&self) -> usize {
        self.spilled.len()
    }
}
