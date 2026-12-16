//! `IntervalList.write`: the header as `SAMTextHeaderCodec.encode` writes
//! it, then one line per interval (`IntervalListWriter`).

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use super::header::Header;
use super::{Interval, IntervalList};
use crate::cleanup::{AtomicFile, MadeDirs};
use crate::error::{Error, Result};
use crate::spill::TempDir;

impl IntervalList {
    /// The file `IntervalList.write` writes: the header lines, then
    /// `contig`, `start`, `end`, `+` or `-` and the name (`.` without one),
    /// tab-separated, each line ended by `\n`.
    pub fn write_to(&self, out: &mut (impl Write + ?Sized)) -> io::Result<()> {
        write_intervals(&self.header, &self.intervals, out)
    }

    /// [`IntervalList::write_to`] as text.
    pub fn to_text(&self) -> String {
        let mut bytes = Vec::new();
        self.write_to(&mut bytes)
            .expect("writing to memory cannot fail");
        String::from_utf8(bytes).expect("the header and names are text")
    }
}

/// [`IntervalList::write_to`] for a header and intervals held apart: the
/// lists of a scatter share one header.
pub(super) fn write_intervals(
    header: &Header,
    intervals: &[Interval],
    out: &mut (impl Write + ?Sized),
) -> io::Result<()> {
    out.write_all(header.encode().as_bytes())?;
    for interval in intervals {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}",
            header.sequences[interval.contig].name,
            interval.start,
            interval.end,
            if interval.negative_strand { '-' } else { '+' },
            interval.name.as_deref().unwrap_or(".")
        )?;
    }
    Ok(())
}

/// True for a name htsjdk's `IOUtil.openFileForWriting` compresses.
pub(crate) fn gzip_name(path: &Path) -> bool {
    path.file_name().is_some_and(|name| {
        let name = name.to_string_lossy();
        [".gz", ".gzip", ".bfq"].iter().any(|e| name.ends_with(e))
    })
}

/// Refuse `target` when it is one of `inputs` (by name or by device and
/// inode), or a link or non-regular file another user owns.
pub(crate) fn check_target(target: &Path, inputs: &[PathBuf]) -> Result<()> {
    if let Some(refused) = crate::cleanup::refusal(target) {
        return Err(Error::Output {
            path: target.to_path_buf(),
            source: refused,
        });
    }
    if let Some(missing) = crate::cleanup::unresolved_parent(target) {
        return Err(Error::Usage(format!(
            "{}: the directory {} does not exist and a `..` follows it",
            target.display(),
            missing.display()
        )));
    }
    if inputs
        .iter()
        .any(|input| crate::mark_duplicates::same_file(input, target))
    {
        return Err(Error::Usage(format!(
            "{} is an input; writing it would destroy it",
            target.display()
        )));
    }
    Ok(())
}

/// Write `header` and `intervals` into `file`: plain text, or BGZF (a gzip
/// file htsjdk reads back) under a name [`gzip_name`] accepts.
pub(super) fn stage(header: &Header, intervals: &[Interval], file: &AtomicFile) -> Result<()> {
    stage_with(file, |out| {
        write_intervals(header, intervals, out).map_err(Error::Record)
    })
}

/// Write what `body` writes into `file`: plain text, or BGZF under a name
/// [`gzip_name`] accepts, as `IOUtil.openFileForBufferedWriting` opens a
/// file (Picard writes plain gzip there; both inflate to the same text).
/// An I/O error of `body` (`Error::Record`) is reported against the file;
/// any other error is the run's, as it is.
fn stage_with(file: &AtomicFile, body: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    let handle = file.create().map_err(|source| Error::Output {
        path: file.path().to_path_buf(),
        source,
    })?;
    write_into(handle, file.path(), body)
}

/// Write what `body` writes into `handle`, compressed as `target`'s name
/// asks; errors name `target`.
fn write_into(
    handle: File,
    target: &Path,
    body: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    let output = |source| Error::Output {
        path: target.to_path_buf(),
        source,
    };
    let against_file = |e: Error| match e {
        Error::Record(source) => output(source),
        other => other,
    };
    if gzip_name(target) {
        let mut writer = noodles::bgzf::io::Writer::new(BufWriter::new(handle));
        body(&mut writer).map_err(against_file)?;
        writer
            .finish()
            .and_then(|mut inner| inner.flush())
            .map_err(output)?;
    } else {
        let mut writer = BufWriter::new(handle);
        body(&mut writer).map_err(against_file)?;
        writer.flush().map_err(output)?;
    }
    Ok(())
}

/// [`write_list`] for a list made while it is written: `header`, then
/// the lines `body` writes, so no interval is held. The file rules are
/// [`write_list`]'s; a failed `body` leaves `path` as it was. A path
/// written in place (`/dev/stdout`, a pipe, a link this user owns) cannot
/// take back bytes, so the list goes to a file in the system temporary
/// directory first and is copied to `path` once `body` has finished.
pub fn write_streamed(
    header: &Header,
    path: &Path,
    inputs: &[PathBuf],
    body: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    check_target(path, inputs)?;
    let output = |source| Error::Output {
        path: path.to_path_buf(),
        source,
    };
    let mut dirs = MadeDirs::default();
    dirs.create_parent(path).map_err(output)?;
    let file = AtomicFile::new(path);
    let whole = |out: &mut dyn Write| {
        out.write_all(header.encode().as_bytes())
            .map_err(Error::Record)?;
        body(out)
    };
    if file.writing() == file.path() {
        let temp = TempDir::new(None, "interval-list");
        let (staged, handle) = temp.create_file("list")?;
        write_into(handle, path, whole)?;
        let mut from = File::open(&staged).map_err(output)?;
        let mut to = file.create().map_err(output)?;
        io::copy(&mut from, &mut to)
            .and_then(|_| to.flush())
            .map_err(output)?;
    } else {
        stage_with(&file, whole)?;
    }
    file.commit().map_err(output)?;
    dirs.keep();
    Ok(())
}

/// `IntervalList.write(path)` with the file rules of the crate: no input
/// is replaced, the file is written under a temporary name and renamed
/// into place (keeping the mode of a file it replaces), and a failed write
/// leaves `path` and its directory as they were.
pub fn write_list(list: &IntervalList, path: &Path, inputs: &[PathBuf]) -> Result<()> {
    write_text(path, inputs, |out| {
        list.write_to(out).map_err(|source| Error::Output {
            path: path.to_path_buf(),
            source,
        })
    })
}

/// Any text file a tool of this layer writes (an interval list, a BED),
/// under the rules of [`write_list`]: `path` may not be one of `inputs`,
/// a link or a non-regular file another user owns is refused, the text
/// goes to a temporary name renamed into place (BGZF under a gzip name),
/// and a failed run, `write` failing included, leaves `path` and the
/// directories above it as they were.
pub fn write_text(
    path: &Path,
    inputs: &[PathBuf],
    write: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    check_target(path, inputs)?;
    let mut dirs = MadeDirs::default();
    dirs.create_parent(path).map_err(|source| Error::Output {
        path: path.to_path_buf(),
        source,
    })?;
    let file = AtomicFile::new(path);
    stage_with(&file, write)?;
    file.commit().map_err(|source| Error::Output {
        path: path.to_path_buf(),
        source,
    })?;
    dirs.keep();
    Ok(())
}

/// One file of [`write_lists`]: a header, its intervals and the path.
pub struct ListFile<'a> {
    pub header: &'a Header,
    pub intervals: &'a [Interval],
    pub path: &'a Path,
}

/// Several interval lists written as one set: every file under a temporary
/// name first, then all renamed into place, so a failure leaves none of
/// them and an earlier file under any name whole. No path is one of
/// `inputs` or another path of the set.
pub fn write_lists(files: &[ListFile<'_>], inputs: &[PathBuf]) -> Result<Vec<PathBuf>> {
    for (i, file) in files.iter().enumerate() {
        check_target(file.path, inputs)?;
        if let Some(other) = files[..i]
            .iter()
            .find(|o| crate::mark_duplicates::same_file(o.path, file.path))
        {
            return Err(Error::Usage(format!(
                "{} is {} too; one file cannot hold both",
                file.path.display(),
                other.path.display()
            )));
        }
    }
    let mut dirs = MadeDirs::default();
    let mut staged = Vec::with_capacity(files.len());
    for file in files {
        dirs.create_parent(file.path)
            .map_err(|source| Error::Output {
                path: file.path.to_path_buf(),
                source,
            })?;
        let target = AtomicFile::new(file.path);
        stage(file.header, file.intervals, &target)?;
        staged.push(target);
    }
    let written = crate::split_sam::commit_all(staged)?;
    dirs.keep();
    Ok(written)
}
