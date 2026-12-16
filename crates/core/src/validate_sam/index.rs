//! The index check of `ValidateSamFile` (wave W31, rulings R35 to R38):
//! htsjdk 5.0.0's `BamIndexValidator.exhaustivelyTestIndex`, which
//! `SamFileValidator` runs after the pair sweep and reports as one
//! `INVALID_INDEX_FILE_POINTER` line with the exception's message.
//!
//! What htsjdk does, by source line:
//!
//! - The index is found as `SamFiles.findIndex` finds it
//!   ([`bam_index_stats::find_index`]); its name decides BAI or CSI. It is
//!   opened lazily, so a bad magic, an index cut short (`null`, a
//!   `BufferUnderflowException`) and every other read failure are the line.
//! - `AbstractBAMFileIndex.query(i, 1, -1)` per reference of the index's own
//!   count: the bins in ascending number (`BinList`), a repeated number
//!   keeping the last, the metadata bin 37450 left out, bins past 37448
//!   (`regionToBins`) holding no chunk, a bin past
//!   `4681 + (length >> 14)` an `ArrayIndexOutOfBoundsException`.
//! - Per chunk, `reader.iterator(new BAMFileSpan(c))` outside the `try`:
//!   `BAMFileIndexIterator`'s constructor seeks to the chunk start and
//!   decodes the first record, so its failure is the raw message. Then
//!   `iter.next()` inside the `try` decodes the next record while
//!   `getFilePointer()` is below the chunk end; its failure is `Exception in
//!   BamIndexValidator. Last good record null in chunk <Chunk>
//!   chunkCount=<n>` (`sam` is never assigned when `next()` throws;
//!   `chunkCount` 1-based over all references).
//! - BAI only, per non-zero linear entry `l`: the iterator over
//!   `Chunk(l, l + 1)` and its `next()`, both inside the `try`: `Linear index
//!   access failure <l> indexCount=<n>`, `n` the entries that passed.
//! - The seek is `BlockCompressedInputStream.seek` (`reader/bgzf.rs`), the
//!   decode `BAMRecordCodec.decode` and the `BAMRecord` constructor's
//!   reference checks at `SILENT` ([`Reader::decode_at`]): `Invalid record
//!   length`, `Premature EOF ... received <the bytes the file held>`,
//!   `Reference name for '<id>' not found in sequence dictionary.`.
//!
//! The index is read whole, at most [`MAX_INDEX_BYTES`]; a longer one is an
//! exception at the check (exit 255, a departure: htsjdk caches one
//! reference at a time). A `.bai` is read by [`bai::Index::read`], a `.csi`
//! (BGZF) inflated and read by [`csi::read_csi_full`]; a failure to read
//! either past the magic is `null`, as an index cut short is.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use super::reader::{Crash, Dictionary, Reader};
use crate::bai::{self, Chunk, csi};
use crate::bam_index_stats;

pub use crate::bai::MAX_INDEX_BYTES;

/// `BinningIndexContent`'s metadata bin (`GenomicIndexUtil.MAX_BINS`).
const METADATA_BIN: u32 = 37450;
/// The last bin `regionToBins(1, -1)` sets.
const LAST_REGION_BIN: u32 = 37448;
/// The first bin of the 16 kb level.
const FIRST_LEAF_BIN: i64 = 4681;

/// An index by the name it was found under.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexKind {
    Bai,
    Csi,
}

/// `SamFiles.findIndex` for a BAM (R36): `x.bai`, `x.csi`, `x.bam.bai`,
/// `x.bam.csi`, then beside a symbolic link's target.
pub fn find(input: &Path) -> Option<(PathBuf, IndexKind)> {
    let path = bam_index_stats::find_index(input)?;
    let kind = if path.extension().is_some_and(|e| e == "csi") {
        IndexKind::Csi
    } else {
        IndexKind::Bai
    };
    Some((path, kind))
}

/// `exhaustivelyTestIndex` of `index` against the BAM at `input`: the
/// message of the one `INVALID_INDEX_FILE_POINTER` line, `None` when the
/// index passes. An index over [`MAX_INDEX_BYTES`] and a BAM that cannot be
/// opened again are a [`Crash`].
pub fn check(
    input: &Path,
    index: &Path,
    kind: IndexKind,
    dictionary: &Dictionary,
) -> Result<Option<String>, Crash> {
    check_capped(input, index, kind, dictionary, MAX_INDEX_BYTES)
}

/// [`check`] with the index bytes capped at `cap`.
pub(crate) fn check_capped(
    input: &Path,
    index: &Path,
    kind: IndexKind,
    dictionary: &Dictionary,
    cap: u64,
) -> Result<Option<String>, Crash> {
    let references = match read_index(index, kind, cap)? {
        Ok(references) => references,
        Err(message) => return Ok(Some(message)),
    };
    let mut reader = Reader::at_pointers(input, dictionary.clone())
        .map_err(|e| Crash::other(format!("{}: {e}", input.display())))?;
    Ok(walk(&mut reader, &references, kind, dictionary).err())
}

/// One reference of the index as the check reads it.
struct Reference {
    /// Bin numbers in file order, for the bin-range check.
    numbers: Vec<u32>,
    /// Chunks in ascending bin order, a repeated bin keeping its last.
    chunks: Vec<Chunk>,
    /// The linear index (BAI).
    intervals: Vec<u64>,
}

impl Reference {
    /// `last_bin` is the last bin `regionToBins(1, -1)` sets: 37448 for a
    /// `.bai`, none for a `.csi`, whose reader already drops the bins from
    /// `getMaxBins()` on (a depth of 6 or more has leaf bins past 37448).
    fn new(bins: Vec<(u32, Vec<Chunk>)>, intervals: Vec<u64>, last_bin: Option<u32>) -> Self {
        let numbers = bins.iter().map(|(bin, _)| *bin).collect();
        let sorted: BTreeMap<u32, Vec<Chunk>> = bins
            .into_iter()
            .filter(|(bin, _)| last_bin.is_none_or(|last| *bin <= last))
            .collect();
        Self {
            numbers,
            chunks: sorted.into_values().flatten().collect(),
            intervals,
        }
    }
}

/// The index file's references, or the message of the line it gives.
fn read_index(
    index: &Path,
    kind: IndexKind,
    cap: u64,
) -> Result<Result<Vec<Reference>, String>, Crash> {
    let name = index
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let too_long = || {
        Crash::other(format!(
            "ValidateSamFile reads an index of at most {cap} bytes: {} is longer than that",
            index.display()
        ))
    };
    let open = |e: std::io::Error| Crash::other(format!("{}: {e}", index.display()));
    let null = || Ok(Err("null".to_owned()));
    let mut bytes = Vec::new();
    match kind {
        IndexKind::Bai => {
            File::open(index)
                .map_err(open)?
                .take(cap + 1)
                .read_to_end(&mut bytes)
                .map_err(open)?;
        }
        IndexKind::Csi => {
            let file = File::open(index).map_err(open)?;
            // A read failure keeps the bytes before it: the magic is
            // checked first, as `verifyIndexMagicNumber` checks it at open.
            let _ = crate::gzip::GzipReader::new(std::io::BufReader::new(file))
                .take(cap + 1)
                .read_to_end(&mut bytes);
        }
    }
    if bytes.len() as u64 > cap {
        return Err(too_long());
    }
    let (magic, what) = match kind {
        IndexKind::Bai => (bai::MAGIC, "BAM index"),
        IndexKind::Csi => (csi::MAGIC, "BAM CSI index"),
    };
    let Some(head) = bytes.get(..4) else {
        return null();
    };
    if head != magic {
        return Ok(Err(format!(
            "Invalid file header in {what} {name}: {}",
            String::from_utf8_lossy(head)
        )));
    }
    let references = match kind {
        IndexKind::Bai => match bai::Index::read(&mut bytes.as_slice()) {
            Ok(index) => index
                .references
                .into_iter()
                .map(|r| Reference::new(r.bins, r.intervals, Some(LAST_REGION_BIN)))
                .collect(),
            Err(_) => return null(),
        },
        IndexKind::Csi => match csi::read_csi_full(bytes.as_slice()) {
            Ok(references) => references
                .into_iter()
                .map(|r| Reference::new(r.bins, Vec::new(), None))
                .collect(),
            Err(_) => return null(),
        },
    };
    Ok(Ok(references))
}

/// `Chunk.toString`: block address and offset of the start, then of the end.
pub(crate) fn chunk_text(start: u64, end: u64) -> String {
    let (start, end) = (start as i64, end as i64);
    format!(
        "{}:{}-{}:{}",
        start >> 16,
        start & 0xFFFF,
        end >> 16,
        end & 0xFFFF
    )
}

/// The bins array of `query`: `new Bin[getMaxBinNumberForReference(i) + 1]`
/// filled by bin number, in file order.
fn check_bins(numbers: &[u32], length: Option<i32>) -> Result<(), String> {
    let size = match length {
        Some(length) => FIRST_LEAF_BIN + i64::from(length >> 14) + 1,
        None => i64::from(METADATA_BIN) + 1,
    };
    if size < 0 {
        return Err(size.to_string());
    }
    for &number in numbers {
        let bin = number as i32;
        if bin < 0 {
            return Err(format!("bitIndex < 0: {bin}"));
        }
        if number != METADATA_BIN && i64::from(bin) >= size {
            return Err(format!("Index {bin} out of bounds for length {size}"));
        }
    }
    Ok(())
}

/// `BAMFileIndexIterator` over one chunk.
struct Span {
    start: u64,
    end: u64,
    /// `mFilePointerLimit`, -1 until the seek.
    limit: i64,
    sought: bool,
}

impl Span {
    fn new(start: u64, end: u64) -> Self {
        Self {
            start,
            end,
            limit: -1,
            sought: false,
        }
    }

    /// `getNextRecord`: seek once the pointer reaches the limit, then decode.
    fn next(&mut self, reader: &mut Reader) -> Result<bool, String> {
        while reader.file_pointer() as i64 >= self.limit {
            if self.sought {
                return Ok(false);
            }
            self.sought = true;
            reader.seek(self.start)?;
            self.limit = self.end as i64;
        }
        reader.decode_at()
    }
}

/// The chunk walk and, for a `.bai`, the linear walk.
fn walk(
    reader: &mut Reader,
    references: &[Reference],
    kind: IndexKind,
    dictionary: &Dictionary,
) -> Result<(), String> {
    let mut chunk_count = 0u64;
    let mut index_count = 0u64;
    for (i, reference) in references.iter().enumerate() {
        if kind == IndexKind::Bai {
            let length = i32::try_from(i).ok().and_then(|i| dictionary.length(i));
            check_bins(&reference.numbers, length)?;
        }
        for chunk in &reference.chunks {
            let mut span = Span::new(chunk.start, chunk.end);
            span.next(reader)?;
            chunk_count += 1;
            if span.next(reader).is_err() {
                return Err(format!(
                    "Exception in BamIndexValidator. Last good record null in chunk {} \
                     chunkCount={chunk_count}",
                    chunk_text(chunk.start, chunk.end)
                ));
            }
        }
        for &l in &reference.intervals {
            if l == 0 {
                continue;
            }
            let mut span = Span::new(l, l.wrapping_add(1));
            if span.next(reader).and_then(|_| span.next(reader)).is_err() {
                return Err(format!(
                    "Exception in BamIndexValidator. Linear index access failure {} \
                     indexCount={index_count}",
                    l as i64
                ));
            }
            index_count += 1;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
