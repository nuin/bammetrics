//! The BAM file a tool or a chain writes: header and [`RawRecord`]s into
//! BGZF blocks compressed on worker threads, under a temporary name
//! ([`AtomicFile`]) until [`finish`] renames it into place with its index
//! and MD5. `MarkDuplicates` and the `write` step of a chain
//! ([`crate::stage`]) share it, so both write the same bytes for the same
//! header and records.
//!
//! The header is written byte for byte, as htsjdk writes it; noodles' own
//! writer refuses bytes outside printable ASCII, which a valid BAM may hold
//! (`@RG SM:s\xc3\xa9`, a tab in `@CO`).

use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::num::NonZero;
use std::path::{Path, PathBuf};

use noodles::bgzf;
use noodles::sam;

use crate::bam_raw::RawRecord;
use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::mark_duplicates::SortOrder;

/// The fields of one header record as `(tag, value)` byte pairs.
fn fields<'a, K, V>(
    other: impl IntoIterator<Item = (&'a K, &'a V)>,
) -> impl Iterator<Item = (&'a [u8], &'a [u8])>
where
    K: AsRef<[u8; 2]> + 'a,
    V: AsRef<[u8]> + 'a,
{
    other
        .into_iter()
        .map(|(t, v)| (t.as_ref().as_slice(), v.as_ref()))
}

/// One header line: `kind`, then a tab and `TAG:value` per field.
fn header_line<'a>(
    text: &mut Vec<u8>,
    kind: &[u8],
    fields: impl IntoIterator<Item = (&'a [u8], &'a [u8])>,
) {
    text.extend_from_slice(kind);
    for (tag, value) in fields {
        text.push(b'\t');
        text.extend_from_slice(tag);
        text.push(b':');
        text.extend_from_slice(value);
    }
    text.push(b'\n');
}

/// The SAM header text: `@HD`, `@SQ`, `@RG`, `@PG` and `@CO` lines in
/// that order, each record's fields in the order noodles keeps them, the
/// order noodles' own writer uses. Values are written byte for byte.
pub fn header_bytes(header: &sam::Header) -> Vec<u8> {
    let mut text = Vec::new();
    if let Some(map) = header.header() {
        let version = map.version();
        let version = format!("{}.{}", version.major(), version.minor());
        let vn = std::iter::once((b"VN".as_slice(), version.as_bytes()));
        header_line(&mut text, b"@HD", vn.chain(fields(map.other_fields())));
    }
    for (name, map) in header.reference_sequences() {
        let length = map.length().to_string();
        let sn_ln = [
            (b"SN".as_slice(), name.as_ref()),
            (b"LN".as_slice(), length.as_bytes()),
        ];
        header_line(
            &mut text,
            b"@SQ",
            sn_ln.into_iter().chain(fields(map.other_fields())),
        );
    }
    for (id, map) in header.read_groups() {
        let id = std::iter::once((b"ID".as_slice(), id.as_ref()));
        header_line(&mut text, b"@RG", id.chain(fields(map.other_fields())));
    }
    for (id, map) in header.programs().as_ref() {
        let id = std::iter::once((b"ID".as_slice(), id.as_ref()));
        header_line(&mut text, b"@PG", id.chain(fields(map.other_fields())));
    }
    for comment in header.comments() {
        text.extend_from_slice(b"@CO\t");
        text.extend_from_slice(comment);
        text.push(b'\n');
    }
    text
}

/// The BAM header: magic, the text, the reference list.
pub(crate) fn write_bam_header(out: &mut impl Write, header: &sam::Header) -> io::Result<()> {
    let invalid = |e| io::Error::new(io::ErrorKind::InvalidInput, e);
    let text = header_bytes(header);
    out.write_all(b"BAM\x01")?;
    out.write_all(&i32::try_from(text.len()).map_err(invalid)?.to_le_bytes())?;
    out.write_all(&text)?;
    let references = header.reference_sequences();
    out.write_all(
        &i32::try_from(references.len())
            .map_err(invalid)?
            .to_le_bytes(),
    )?;
    for (name, map) in references {
        let length = u32::try_from(name.len() + 1).map_err(invalid)?;
        out.write_all(&length.to_le_bytes())?;
        out.write_all(name)?;
        out.write_all(&[0])?;
        let length = i32::try_from(usize::from(map.length())).map_err(invalid)?;
        out.write_all(&length.to_le_bytes())?;
    }
    Ok(())
}

/// The BGZF output, compressed on worker threads. Records must come in the
/// header's order ([`Presorted`]).
pub struct BamWriter {
    path: PathBuf,
    /// The output under its temporary name.
    file: AtomicFile,
    inner: noodles::bam::io::Writer<bgzf::io::MultithreadedWriter<BufWriter<File>>>,
    order: Presorted,
    /// The BGZF workers, which also read the file back for its index.
    threads: usize,
}

/// htsjdk's `SAMFileWriterImpl.assertPresorted`: each record must follow
/// the one before it in the header's order, coordinate (reference, then
/// start) or query name. Any other order is not checked. The BAM and the
/// SAM text writers both ask it.
pub(crate) struct Presorted {
    order: SortOrder,
    /// Reference and start of the last record written, and its name.
    previous: Option<(i32, i32)>,
    previous_name: Vec<u8>,
}

impl Presorted {
    pub(crate) fn of(header: &sam::Header) -> Self {
        Self {
            order: SortOrder::of(header),
            previous: None,
            previous_name: Vec::new(),
        }
    }

    /// An error when `record`, written to `path`, comes before the last one.
    pub(crate) fn check(&mut self, record: &RawRecord, path: &Path) -> Result<()> {
        if !matches!(self.order, SortOrder::Coordinate | SortOrder::Queryname) {
            return Ok(());
        }
        if let Some((reference, start)) = self.previous {
            let out_of_order = match self.order {
                // `SAMRecordCoordinateComparator.fileOrderCompare`: two
                // records without a reference are equal whatever their start.
                SortOrder::Coordinate => match (reference, record.reference_id()) {
                    (-1, -1) => false,
                    (-1, _) => true,
                    (_, -1) => false,
                    (reference, next) => reference
                        .cmp(&next)
                        .then(start.cmp(&record.alignment_start()))
                        .is_gt(),
                },
                _ => self.previous_name.as_slice() > record.name(),
            };
            if out_of_order {
                return Err(Error::Metric(format!(
                    "Alignments added out of order in SAMFileWriterImpl.addAlignment for {}. \
                     Sort order is {}. Offending records are at [{}] and [{}]",
                    path.display(),
                    self.order.name(),
                    String::from_utf8_lossy(&self.previous_name),
                    String::from_utf8_lossy(record.name())
                )));
            }
        }
        self.previous = Some((record.reference_id(), record.alignment_start()));
        self.previous_name.clear();
        self.previous_name.extend_from_slice(record.name());
        Ok(())
    }
}

impl BamWriter {
    /// Start `path` under its temporary name and write `header`.
    /// `compression_level` is 0 to 9; `threads` BGZF workers compress.
    pub fn create(
        path: &Path,
        compression_level: u8,
        threads: usize,
        header: &sam::Header,
    ) -> Result<Self> {
        let path = path.to_path_buf();
        let error = |source| Error::Output {
            path: path.clone(),
            source,
        };
        let atomic = AtomicFile::new(&path);
        let file = atomic.create().map_err(error)?;
        let level = bgzf::io::writer::CompressionLevel::try_from(compression_level)
            .map_err(|e| error(io::Error::new(io::ErrorKind::InvalidInput, e)))?;
        let workers = NonZero::new(threads).unwrap_or(NonZero::<usize>::MIN);
        let bgzf = bgzf::io::multithreaded_writer::Builder::default()
            .set_compression_level(level)
            .set_worker_count(workers)
            .build_from_writer(BufWriter::with_capacity(1 << 20, file));
        let mut inner = noodles::bam::io::Writer::from(bgzf);
        write_bam_header(inner.get_mut(), header).map_err(error)?;
        Ok(Self {
            path,
            file: atomic,
            inner,
            order: Presorted::of(header),
            threads,
        })
    }

    pub fn write(&mut self, record: &RawRecord) -> Result<()> {
        self.order.check(record, &self.path)?;
        record
            .write_to(self.inner.get_mut())
            .map_err(|source| Error::Output {
                path: self.path.clone(),
                source,
            })
    }

    /// Write the last block and the EOF marker. The file keeps its
    /// temporary name until [`finish`] or [`AtomicFile::commit`].
    pub fn close(mut self) -> Result<AtomicFile> {
        let error = |source| Error::Output {
            path: self.path.clone(),
            source,
        };
        let mut file = self.inner.get_mut().finish().map_err(error)?;
        file.flush().map_err(error)?;
        Ok(self.file)
    }

    /// The writer without the order check: records go out as they come,
    /// as htsjdk's block copy of a BAM writes them
    /// (`BamFileIoUtils.reheaderBamFile`).
    #[must_use]
    pub fn unchecked(mut self) -> Self {
        self.order.order = SortOrder::Unsorted;
        self
    }
}

/// What [`finish`] writes beside the BAM.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Companions {
    /// A `.bai` named by [`index_path`], for a coordinate-sorted header
    /// (a block copy also under `unsorted`: [`finish_file`]).
    pub index: bool,
    /// `<BAM>.md5`: the hex MD5 of the file.
    pub md5: bool,
}

/// Close `writer`, write the index and the MD5 asked for from the finished
/// file, then rename all of them into place. Returns the final paths, the
/// BAM first. `header` is the one the writer was created with.
pub fn finish(
    writer: BamWriter,
    header: &sam::Header,
    companions: Companions,
) -> Result<Vec<PathBuf>> {
    crate::split_sam::commit_all(stage(writer, header, companions)?)
}

/// [`finish`] up to the renames: the BAM, then its index and MD5 when
/// asked, under their temporary names, for
/// [`crate::split_sam::commit_all`] to rename as one set.
pub fn stage(
    writer: BamWriter,
    header: &sam::Header,
    companions: Companions,
) -> Result<Vec<AtomicFile>> {
    let threads = writer.threads;
    let index_path = index_path(&writer.path);
    let output = writer.close()?;
    let index = companions.index && indexes(header, false);
    stage_paths(output, index, companions.md5, &index_path, threads)
}

/// Where htsjdk's `BAMFileWriter.createBamIndex` writes the `.bai` of
/// `output`: `.bam` at the end of the name becomes `.bai` (`out.bam` gives
/// `out.bai`), and any other name gets `.bai` appended (`out.dat.bai`).
pub fn index_path(output: &Path) -> PathBuf {
    use std::os::unix::ffi::{OsStrExt, OsStringExt};
    let name = output.as_os_str().as_bytes();
    let mut index = name.strip_suffix(b".bam").unwrap_or(name).to_vec();
    index.extend_from_slice(b".bai");
    PathBuf::from(std::ffi::OsString::from_vec(index))
}

/// [`finish`] with the `.bai` at `index_path`: htsjdk's block copy of a
/// BAM names it `<BAM>.bai` (`out.bam.bai`), its writers `out.bai`. With
/// `block_copy`, the index is written as [`finish_file`] writes it.
pub fn finish_with_index(
    writer: BamWriter,
    header: &sam::Header,
    companions: Companions,
    index_path: &Path,
    block_copy: bool,
) -> Result<Vec<PathBuf>> {
    let threads = writer.threads;
    let output = writer.close()?;
    let index = companions.index && indexes(header, block_copy);
    finish_paths(output, index, companions.md5, index_path, threads)
}

/// Whether `CREATE_INDEX` writes a `.bai` under `header`. htsjdk's
/// writers index a `SO:coordinate` file alone. Its block copy
/// (`StreamInflatingIndexingOutputStream`) builds a `BAMIndexer`, which
/// takes `coordinate` and `unsorted` (also a header without `SO`) and
/// throws on any other order in its own thread, so the run ends with no
/// index and exit 0.
pub(crate) fn indexes(header: &sam::Header, block_copy: bool) -> bool {
    match SortOrder::of(header) {
        SortOrder::Coordinate => true,
        SortOrder::Unsorted => block_copy,
        _ => false,
    }
}

/// [`finish_with_index`] for a BAM block copied under its temporary name
/// ([`crate::bgzf_copy`]): the index and the MD5 from the file, read back on
/// `threads` workers, then every file renamed into place. The index follows
/// the records whatever their order under a `coordinate` or `unsorted`
/// header; a record the indexer refuses fails the run and nothing is
/// renamed (Picard's indexing thread dies, leaves an empty `.bai` and the
/// run exits 0).
pub fn finish_file(
    output: AtomicFile,
    header: &sam::Header,
    companions: Companions,
    index_path: &Path,
    threads: usize,
) -> Result<Vec<PathBuf>> {
    crate::split_sam::commit_all(stage_file(output, header, companions, index_path, threads)?)
}

/// [`finish_file`] up to the renames.
pub fn stage_file(
    output: AtomicFile,
    header: &sam::Header,
    companions: Companions,
    index_path: &Path,
    threads: usize,
) -> Result<Vec<AtomicFile>> {
    let index = companions.index && indexes(header, true);
    stage_paths(output, index, companions.md5, index_path, threads)
}

/// The BAM, its index and its MD5 renamed into place as one set: a rename
/// that fails removes the files of the set renamed before it.
fn finish_paths(
    output: AtomicFile,
    index: bool,
    md5: bool,
    index_path: &Path,
    threads: usize,
) -> Result<Vec<PathBuf>> {
    crate::split_sam::commit_all(stage_paths(output, index, md5, index_path, threads)?)
}

/// The index and MD5 of the closed BAM `output`, the three under their
/// temporary names, the BAM first.
fn stage_paths(
    output: AtomicFile,
    index: bool,
    md5: bool,
    index_path: &Path,
    threads: usize,
) -> Result<Vec<AtomicFile>> {
    let target = output.path().to_path_buf();
    let index = if index {
        Some(write_index(output.writing(), &target, index_path, threads)?)
    } else {
        None
    };
    let md5 = if md5 {
        Some(write_md5(output.writing(), &md5_path(&target))?)
    } else {
        None
    };
    Ok(std::iter::once(output).chain(index).chain(md5).collect())
}

/// The BAI of the BAM at `bam`, into a file to be renamed to `target`:
/// the bytes htsjdk's `BAMIndexer` writes for that file ([`crate::bai`]).
/// The finished BAM is read once more, its blocks inflated by `threads`
/// workers, so the offsets are the ones of the file as written. Messages
/// name `shown`, the path the BAM is renamed to.
pub(crate) fn write_index(
    bam: &Path,
    shown: &Path,
    target: &Path,
    threads: usize,
) -> Result<AtomicFile> {
    let output = |source| Error::Output {
        path: target.to_path_buf(),
        source,
    };
    let file = AtomicFile::new(target);
    let out = BufWriter::with_capacity(1 << 16, file.create().map_err(output)?);
    let (mut out, _) = crate::bai::index_bam(bam, shown, threads, out, target)?;
    out.flush().map_err(output)?;
    Ok(file)
}

/// Where `CREATE_MD5_FILE` writes: the BAM's path with `.md5` appended.
pub fn md5_path(output: &Path) -> PathBuf {
    let mut name = output.as_os_str().to_owned();
    name.push(".md5");
    PathBuf::from(name)
}

/// The hex MD5 of the file at `path`, as htsjdk writes it, into a file to
/// be renamed to `target`.
pub(crate) fn write_md5(path: &Path, target: &Path) -> Result<AtomicFile> {
    let input = |source| Error::Input {
        path: path.to_path_buf(),
        source,
    };
    let mut file = File::open(path).map_err(input)?;
    let mut md5 = crate::md5::Md5::new();
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        let n = file.read(&mut buffer).map_err(input)?;
        if n == 0 {
            break;
        }
        md5.update(&buffer[..n]);
    }
    let file = AtomicFile::new(target);
    file.create()
        .and_then(|mut out| out.write_all(crate::md5::hex(&md5.finish()).as_bytes()))
        .map_err(|source| Error::Output {
            path: target.to_path_buf(),
            source,
        })?;
    Ok(file)
}

#[cfg(test)]
mod tests {
    use std::os::unix::fs::DirBuilderExt;

    use super::*;
    use crate::bam_raw::build;

    #[test]
    fn the_index_replaces_a_bam_suffix_and_is_appended_to_any_other_name() {
        for (output, index) in [
            ("out.bam", "out.bai"),
            ("dir/x.y.bam", "dir/x.y.bai"),
            ("out", "out.bai"),
            ("out.bam.out", "out.bam.out.bai"),
            ("out.dat", "out.dat.bai"),
            ("out.BAM", "out.BAM.bai"),
        ] {
            assert_eq!(index_path(Path::new(output)), Path::new(index), "{output}");
        }
    }

    /// `fileOrderCompare`: two records without a reference are equal, so
    /// their starts are never compared; one without a reference sorts last.
    #[test]
    fn records_without_a_reference_are_in_order_whatever_their_start() {
        let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n"
            .parse()
            .expect("header");
        let path = Path::new("out.bam");
        let mut order = Presorted::of(&header);
        for (name, reference, pos0) in [("r1", 0, 9), ("u1", -1, 4), ("u2", -1, -1)] {
            let record = build(name, 4, reference, pos0, &[], &[], b"");
            order.check(&record, path).expect(name);
        }
        let mut order = Presorted::of(&header);
        order
            .check(&build("u1", 4, -1, 4, &[], &[], b""), path)
            .expect("first");
        let error = order
            .check(&build("r1", 0, 0, 9, &[], &[], b""), path)
            .expect_err("a placed record after an unplaced one");
        assert!(error.to_string().contains("[u1] and [r1]"), "{error}");
    }

    #[test]
    fn an_index_error_names_the_output_and_leaves_no_file() {
        let dir = std::env::temp_dir().join(format!("bammetrics-writer-{}", std::process::id()));
        std::fs::DirBuilder::new()
            .mode(0o700)
            .create(&dir)
            .expect("scratch dir");
        let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:big\tLN:600000000\n"
            .parse()
            .expect("header");
        let out = dir.join("out.bam");
        let mut writer = BamWriter::create(&out, 1, 1, &header).expect("writer");
        writer
            .write(&build(
                "a",
                0,
                0,
                (1 << 29) - 10,
                &[(50, 0)],
                &[30; 50],
                b"",
            ))
            .expect("record");
        let companions = Companions {
            index: true,
            md5: false,
        };
        let message = finish(writer, &header, companions)
            .expect_err("past the last BAI bin")
            .to_string();
        assert!(
            message.starts_with(&format!("{}: ", out.display())),
            "{message}"
        );
        assert!(message.contains("Read position too high"), "{message}");
        let left = std::fs::read_dir(&dir).expect("scratch dir").count();
        std::fs::remove_dir(&dir).expect("scratch dir empty");
        assert_eq!(left, 0);
    }
}
