//! The FASTQ files of one run, as one set: each planned before the first
//! record (so a run that cannot write one fails before it reads), made at
//! once or at its first record, and renamed into place together after the
//! last record ([`crate::split_sam::commit_all`]). A run that fails leaves
//! none of them; Picard leaves every file it opened.
//!
//! At most [`MAX_OPEN_FILES`] are open at once, as in
//! [`crate::split_sam::Fanout`]: the least recently written is suspended and
//! opened again for append, after its device and inode are checked. Picard
//! keeps every `OUTPUT_PER_RG` file open; a gzip file reopened here holds one
//! member per stretch, the same text after inflation (docs/07 D369).

use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::fastq::{FastqRecord, Writer};
use crate::split_sam::MAX_OPEN_FILES;

#[cfg(test)]
thread_local! {
    /// The cap of this thread's runs, raised by a test to compare a capped
    /// run with an uncapped one.
    pub(super) static MAX_OPEN: std::cell::Cell<usize> =
        const { std::cell::Cell::new(MAX_OPEN_FILES) };
}

fn max_open() -> usize {
    #[cfg(test)]
    return MAX_OPEN.with(std::cell::Cell::get);
    #[cfg(not(test))]
    MAX_OPEN_FILES
}

/// One planned file.
struct Slot {
    path: PathBuf,
    /// What planned it, for the refusal of two slots on one file.
    role: String,
    writer: Option<Writer>,
    last_used: u64,
}

/// The files of a run, by index.
pub(crate) struct Files {
    slots: Vec<Slot>,
    level: u32,
    md5: bool,
    /// The slots whose writer holds a descriptor.
    open: Vec<usize>,
    clock: u64,
}

/// A name as the file system compares it here: absolute, with `.` and
/// `..` taken lexically.
fn key(path: &Path) -> PathBuf {
    let absolute = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    let mut out = PathBuf::new();
    for part in absolute.components() {
        match part {
            std::path::Component::ParentDir => {
                out.pop();
            }
            std::path::Component::CurDir => {}
            other => out.push(other),
        }
    }
    out
}

impl Files {
    pub(crate) fn new(level: u32, md5: bool) -> Self {
        Self {
            slots: Vec::new(),
            level,
            md5,
            open: Vec::new(),
            clock: 0,
        }
    }

    /// Plan `path` for `role`. Two roles on one file are refused before any
    /// file is made: Picard opens two writers on it and the second
    /// truncates what the first wrote (docs/07).
    pub(crate) fn plan(&mut self, path: PathBuf, role: String) -> Result<usize> {
        let wanted = key(&path);
        if let Some(other) = self.slots.iter().find(|s| key(&s.path) == wanted) {
            return Err(Error::Usage(format!(
                "{} and {} both name the file {}: Picard writes one over the other; give \
                 each its own name",
                other.role,
                role,
                path.display()
            )));
        }
        self.slots.push(Slot {
            path,
            role,
            writer: None,
            last_used: 0,
        });
        Ok(self.slots.len() - 1)
    }

    /// Every planned path, for the checks before the read.
    pub(crate) fn paths(&self) -> impl Iterator<Item = &Path> {
        self.slots.iter().map(|s| s.path.as_path())
    }

    /// Make the file of `slot` now: Picard creates it before the first
    /// record, so it exists, empty, after a run with none for it.
    pub(crate) fn open(&mut self, slot: usize) -> Result<()> {
        if !self.slots[slot]
            .writer
            .as_ref()
            .is_some_and(Writer::is_open)
        {
            self.make_room()?;
            let s = &mut self.slots[slot];
            match &mut s.writer {
                Some(writer) => writer.resume()?,
                None => s.writer = Some(Writer::create(&s.path, self.level, self.md5)?),
            }
            self.open.push(slot);
        }
        self.clock += 1;
        self.slots[slot].last_used = self.clock;
        Ok(())
    }

    /// Suspend the least recently written open files until one more fits.
    fn make_room(&mut self) -> Result<()> {
        while self.open.len() >= max_open().max(1) {
            let (at, _) = self
                .open
                .iter()
                .enumerate()
                .min_by_key(|(_, slot)| self.slots[**slot].last_used)
                .expect("the open set is full");
            let slot = self.open.swap_remove(at);
            if let Some(writer) = &mut self.slots[slot].writer {
                writer.suspend()?;
            }
        }
        Ok(())
    }

    /// The files open now: at most [`MAX_OPEN_FILES`].
    #[cfg(test)]
    pub(super) fn open_files(&self) -> usize {
        self.open.len()
    }

    /// Write `record` to `slot`, making its file first when it is lazy.
    pub(crate) fn write(&mut self, slot: usize, record: &FastqRecord) -> Result<()> {
        self.open(slot)?;
        self.slots[slot]
            .writer
            .as_mut()
            .expect("opened above")
            .write(record)
    }

    /// Finish every file made and rename the set into place. Returns their
    /// paths, MD5 files included, in the order they were planned.
    pub(crate) fn finish(self) -> Result<Vec<PathBuf>> {
        crate::split_sam::commit_all(self.stage()?)
    }

    /// [`Self::finish`] up to the renames.
    pub(crate) fn stage(self) -> Result<Vec<crate::cleanup::AtomicFile>> {
        let mut staged = Vec::new();
        for slot in self.slots {
            if let Some(writer) = slot.writer {
                staged.extend(writer.staged()?);
            }
        }
        Ok(staged)
    }
}
