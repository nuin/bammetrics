//! The FASTQ files of one run, as one set: each planned before the first
//! record (so a run that cannot write one fails before it reads), made at
//! once or at its first record, and renamed into place together after the
//! last record ([`crate::split_sam::commit_all`]). A run that fails leaves
//! none of them; Picard leaves every file it opened.

use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::fastq::{FastqRecord, Writer};

/// One planned file.
struct Slot {
    path: PathBuf,
    /// What planned it, for the refusal of two slots on one file.
    role: String,
    writer: Option<Writer>,
}

/// The files of a run, by index.
pub(super) struct Files {
    slots: Vec<Slot>,
    level: u32,
    md5: bool,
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
    pub(super) fn new(level: u32, md5: bool) -> Self {
        Self {
            slots: Vec::new(),
            level,
            md5,
        }
    }

    /// Plan `path` for `role`. Two roles on one file are refused before any
    /// file is made: Picard opens two writers on it and the second
    /// truncates what the first wrote (docs/07).
    pub(super) fn plan(&mut self, path: PathBuf, role: String) -> Result<usize> {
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
        });
        Ok(self.slots.len() - 1)
    }

    /// Every planned path, for the checks before the read.
    pub(super) fn paths(&self) -> impl Iterator<Item = &Path> {
        self.slots.iter().map(|s| s.path.as_path())
    }

    /// Make the file of `slot` now: Picard creates it before the first
    /// record, so it exists, empty, after a run with none for it.
    pub(super) fn open(&mut self, slot: usize) -> Result<()> {
        let s = &mut self.slots[slot];
        if s.writer.is_none() {
            s.writer = Some(Writer::create(&s.path, self.level, self.md5)?);
        }
        Ok(())
    }

    /// Write `record` to `slot`, making its file first when it is lazy.
    pub(super) fn write(&mut self, slot: usize, record: &FastqRecord) -> Result<()> {
        self.open(slot)?;
        self.slots[slot]
            .writer
            .as_mut()
            .expect("opened above")
            .write(record)
    }

    /// Finish every file made and rename the set into place. Returns their
    /// paths, MD5 files included, in the order they were planned.
    pub(super) fn finish(self) -> Result<Vec<PathBuf>> {
        let mut staged = Vec::new();
        for slot in self.slots {
            if let Some(writer) = slot.writer {
                staged.extend(writer.staged()?);
            }
        }
        crate::split_sam::commit_all(staged)
    }
}
