//! htsjdk 5.0.0 `BasicFastqWriter` over `IOUtil.openFileForWriting`.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use zlib_rs::{Deflate, DeflateFlush, Status};

use super::FastqRecord;
use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::md5::{Md5, hex};

/// `IOUtil.hasGzipFileExtension` for writing: a name ending in one of these,
/// case and all, is written as gzip.
const GZIP_SUFFIXES: [&str; 3] = [".gz", ".gzip", ".bfq"];

/// The buffer between the record text and the file.
const BUFFER_BYTES: usize = 1 << 16;

/// The gzip header `java.util.zip.GZIPOutputStream` writes: deflate, no
/// flag, no time, no extra flag, OS 0xff.
const JAVA_GZIP_HEADER: [u8; 10] = [0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];

/// True when `path` is written as gzip.
pub fn gzip_name(path: &Path) -> bool {
    let name = path.to_string_lossy();
    GZIP_SUFFIXES.iter().any(|suffix| name.ends_with(suffix))
}

/// One gzip member as `GZIPOutputStream` over a `Deflater(level, true)`
/// writes it: Java's header, raw deflate (zlib-rs, so the deflated bytes may
/// differ from Java's; the inflated bytes do not), CRC-32 and length.
pub struct GzipWriter<W: Write> {
    inner: W,
    deflate: Deflate,
    crc: u32,
    length: u32,
    out: Vec<u8>,
}

impl<W: Write> GzipWriter<W> {
    /// The member's header written to `inner`; `level` 0 to 9.
    pub fn new(mut inner: W, level: u32) -> io::Result<Self> {
        inner.write_all(&JAVA_GZIP_HEADER)?;
        let level = i32::try_from(level.min(9)).expect("at most 9");
        Ok(Self {
            inner,
            deflate: Deflate::new(level, false, 15),
            crc: 0,
            length: 0,
            out: vec![0; BUFFER_BYTES],
        })
    }

    /// Deflate `input` with `flush`, writing what comes out.
    fn deflate(&mut self, mut input: &[u8], flush: DeflateFlush) -> io::Result<()> {
        loop {
            let (read, written) = (self.deflate.total_in(), self.deflate.total_out());
            let status = self
                .deflate
                .compress(input, &mut self.out, flush)
                .map_err(|e| io::Error::other(e.as_str()))?;
            let used = usize::try_from(self.deflate.total_in() - read).expect("fits");
            let made = usize::try_from(self.deflate.total_out() - written).expect("fits");
            self.inner.write_all(&self.out[..made])?;
            input = &input[used..];
            let done = match flush {
                DeflateFlush::Finish => status == Status::StreamEnd,
                _ => input.is_empty() && made < self.out.len(),
            };
            if done {
                return Ok(());
            }
        }
    }

    /// End the member: the last deflate block, CRC-32 and length. Returns
    /// the writer underneath.
    pub fn finish(mut self) -> io::Result<W> {
        self.deflate(&[], DeflateFlush::Finish)?;
        self.inner.write_all(&self.crc.to_le_bytes())?;
        self.inner.write_all(&self.length.to_le_bytes())?;
        Ok(self.inner)
    }
}

impl<W: Write> Write for GzipWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.crc = zlib_rs::crc32::crc32(self.crc, buf);
        // ISIZE is the length modulo 2^32.
        self.length = self.length.wrapping_add(buf.len() as u32);
        self.deflate(buf, DeflateFlush::NoFlush)?;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

enum Sink {
    Plain(BufWriter<File>),
    Gzip(GzipWriter<BufWriter<File>>),
}

impl Sink {
    fn out(&mut self) -> &mut dyn Write {
        match self {
            Sink::Plain(out) => out,
            Sink::Gzip(out) => out,
        }
    }

    /// The finished file.
    fn finish(self) -> io::Result<File> {
        let buffered = match self {
            Sink::Plain(out) => out,
            Sink::Gzip(out) => out.finish()?,
        };
        buffered
            .into_inner()
            .map_err(io::IntoInnerError::into_error)
    }
}

impl Sink {
    /// The sink over `file`: a new gzip member when `path` is gzip.
    fn over(path: &Path, file: File, level: u32) -> io::Result<Sink> {
        let buffered = BufWriter::with_capacity(BUFFER_BYTES, file);
        Ok(if gzip_name(path) {
            Sink::Gzip(GzipWriter::new(buffered, level)?)
        } else {
            Sink::Plain(buffered)
        })
    }
}

/// Device and inode of an open file.
fn identity(file: &File) -> io::Result<(u64, u64)> {
    use std::os::unix::fs::MetadataExt;
    let meta = file.metadata()?;
    Ok((meta.dev(), meta.ino()))
}

/// A FASTQ file written record by record under a temporary name. Dropped
/// without [`Writer::commit`] or [`Writer::staged`], it leaves no file.
/// [`Writer::suspend`] releases its descriptor and [`Writer::resume`]
/// appends again; a gzip file gets one member per stretch, which inflates
/// to the same text.
pub struct Writer {
    path: PathBuf,
    file: AtomicFile,
    /// None while suspended.
    sink: Option<Sink>,
    /// Device and inode of the file as created, asked again on resume.
    identity: (u64, u64),
    level: u32,
    /// The MD5 of the record text, before any gzip, when asked.
    md5: Option<Md5>,
}

impl Writer {
    /// Start `path`: gzip at `level` when [`gzip_name`] says so, plain text
    /// otherwise; `md5` adds `PATH.md5`, the MD5 of the FASTQ text, as
    /// htsjdk's `Md5CalculatingOutputStream` sits above the gzip stream:
    /// a `.fastq.gz` gets the digest of the text it inflates to.
    pub fn create(path: &Path, level: u32, md5: bool) -> Result<Writer> {
        let output = |source| Error::Output {
            path: path.to_path_buf(),
            source,
        };
        let file = AtomicFile::new(path);
        let handle = file.create().map_err(output)?;
        let identity = identity(&handle).map_err(output)?;
        let sink = Sink::over(path, handle, level).map_err(output)?;
        Ok(Writer {
            path: path.to_path_buf(),
            file,
            sink: Some(sink),
            identity,
            level,
            md5: md5.then(Md5::new),
        })
    }

    /// True while the file holds a descriptor.
    pub fn is_open(&self) -> bool {
        self.sink.is_some()
    }

    /// Write out what is buffered, end a gzip member, release the
    /// descriptor. The MD5 goes on across [`Writer::resume`].
    pub fn suspend(&mut self) -> Result<()> {
        if let Some(sink) = self.sink.take() {
            sink.finish().map_err(|e| self.output(e))?;
        }
        Ok(())
    }

    /// Open the file again for append, after checking it is the file this
    /// writer created; a gzip file starts a new member.
    pub fn resume(&mut self) -> Result<()> {
        if self.sink.is_some() {
            return Ok(());
        }
        let file = File::options()
            .append(true)
            .open(self.file.writing())
            .map_err(|e| self.output(e))?;
        if identity(&file).map_err(|e| self.output(e))? != self.identity {
            return Err(self.output(io::Error::other(
                "the file was replaced while it was written",
            )));
        }
        let sink = Sink::over(&self.path, file, self.level).map_err(|e| self.output(e))?;
        self.sink = Some(sink);
        Ok(())
    }

    /// The final path.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// `FastqEncoder.write` then a line end: `@name`, bases, `+` alone (the
    /// quality header is not written), qualities.
    pub fn write(&mut self, rec: &FastqRecord) -> Result<()> {
        if let Some(md5) = &mut self.md5 {
            for part in [
                b"@".as_slice(),
                &rec.name,
                b"\n",
                &rec.bases,
                b"\n+\n",
                &rec.qualities,
                b"\n",
            ] {
                md5.update(part);
            }
        }
        let Some(sink) = self.sink.as_mut() else {
            return Err(self.output(io::Error::other("the file is suspended")));
        };
        let out = sink.out();
        let written = out
            .write_all(b"@")
            .and_then(|()| out.write_all(&rec.name))
            .and_then(|()| out.write_all(b"\n"))
            .and_then(|()| out.write_all(&rec.bases))
            .and_then(|()| out.write_all(b"\n+\n"))
            .and_then(|()| out.write_all(&rec.qualities))
            .and_then(|()| out.write_all(b"\n"));
        written.map_err(|source| self.output(source))
    }

    fn output(&self, source: io::Error) -> Error {
        Error::Output {
            path: self.path.clone(),
            source,
        }
    }

    /// The finished file, and its MD5 file when asked, under their
    /// temporary names, for [`crate::split_sam::commit_all`] to rename with
    /// the rest of a set.
    pub fn staged(self) -> Result<Vec<AtomicFile>> {
        let Writer {
            path,
            file,
            sink,
            md5,
            ..
        } = self;
        let output = |path: &Path, source| Error::Output {
            path: path.to_path_buf(),
            source,
        };
        if let Some(sink) = sink {
            sink.finish().map_err(|e| output(&path, e))?;
        }
        let mut staged = vec![file];
        if let Some(md5) = md5 {
            let md5_path = PathBuf::from(format!("{}.md5", path.display()));
            let md5_file = AtomicFile::new(&md5_path);
            md5_file
                .create()
                .and_then(|mut out| out.write_all(hex(&md5.finish()).as_bytes()))
                .map_err(|e| output(&md5_path, e))?;
            staged.push(md5_file);
        }
        Ok(staged)
    }

    /// Finish the file and rename it, with its MD5 file, into place.
    pub fn commit(self) -> Result<()> {
        crate::split_sam::commit_all(self.staged()?).map(|_| ())
    }
}
