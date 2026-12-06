//! `BamToBfq`, mirroring Picard 3.5.0 (`BamToBfq` over `SamToBfqWriter`):
//! the reads of a BAM as the binary fastq files an old Maq or bfast
//! pipeline reads, `<prefix><chunk>.<end>.bfq`, each a gzip member.
//!
//! One record is the name with `/1` or `/2` (length and NUL), the base
//! count, then a byte per base, `(base << 6) | quality`, `A C G T` as 0 to 3
//! and `N` as 0 with the quality of a no-call. Nothing is complemented and
//! no adapter is searched: `CLIP_ADAPTERS` reads the `XT` tag only.
//!
//! Every file of a run is written under a temporary name and renamed into
//! place after the last record as one set, so a failed run leaves none
//! (Picard leaves the files it had opened, docs/07). A CRAM is read with
//! `REFERENCE_SEQUENCE`, where Picard fails at the write pass.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::bam_raw::{RawRecord, TagValue};
use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::fastq::{GzipWriter, java_low_bytes};
use crate::metric::ToolOutput;
use crate::pass;
use crate::registry::{Invocation, Opt, Tool};
use crate::sam_text::Stringency;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_FIRST: u16 = 0x40;
const FLAG_NON_PF: u16 = 0x200;

/// `SamToBfqWriter.SEED_REGION_LENGTH`: no-calls inside it count toward the
/// two that keep quality 1.
const SEED_REGION_LENGTH: usize = 28;

/// Picard's default `READ_CHUNK_SIZE`.
const DEFAULT_CHUNK: i64 = 2_000_000;

pub const TOOL: Tool = Tool {
    name: "BamToBfq",
    summary: "no rows; ANALYSIS_DIR gets <prefix><chunk>.<end>.bfq, a gzip file of binary fastq \
              records (name, base count, one byte per base: base << 6 | quality), a new chunk \
              every READ_CHUNK_SIZE reads or pairs.",
    options: &[
        Opt::path(
            &["ANALYSIS_DIR"],
            "The directory the .bfq files go to; it must exist.",
        )
        .required()
        .written(),
        Opt::text(
            &["FLOWCELL_BARCODE", "F"],
            "The flowcell barcode of the output file names; required unless OUTPUT_FILE_PREFIX is \
             given.",
        ),
        Opt::int(
            &["LANE", "L"],
            "The lane of the output file names (the text null when absent).",
        ),
        Opt::text(
            &["OUTPUT_FILE_PREFIX"],
            "The output file name prefix, in place of FLOWCELL_BARCODE.LANE.",
        ),
        Opt::int(
            &["READS_TO_ALIGN", "NUM"],
            "Write about this many reads or pairs, every n-th, from a queryname-sorted input.",
        ),
        Opt::int(
            &["READ_CHUNK_SIZE", "CHUNK"],
            "Reads or pairs per chunk file; 0 or less writes one chunk (default 2000000).",
        ),
        Opt::bool(
            &["PAIRED_RUN", "PE"],
            "True for a paired run: records are taken two at a time and written to the .1 and \
             .2 files.",
        )
        .required(),
        Opt::text(
            &["RUN_BARCODE", "RB"],
            "The run barcode, the read name prefix RUN_BARCODE: (deprecated).",
        ),
        Opt::text(
            &["READ_NAME_PREFIX"],
            "The text cut from the start of each read name.",
        ),
        Opt::bool(
            &["INCLUDE_NON_PF_READS", "NONPF"],
            "Write reads that fail the vendor quality check (default false).",
        ),
        Opt::bool(
            &["CLIP_ADAPTERS"],
            "Keep only the bases before the XT clip point, at least 28 (default true).",
        ),
        Opt::int(
            &["BASES_TO_WRITE"],
            "Bases written per read: longer reads are cut, shorter ones padded.",
        ),
        Opt::int(
            &["COMPRESSION_LEVEL"],
            "Gzip compression level of each .bfq file, 0 to 9 (default 5).",
        ),
        Opt::ignored(&["TMP_DIR"], "no temporary files are written"),
        Opt::rejected(&["OUTPUT", "O"]),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        crate::registry::REFERENCE_OPTION,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The options as Picard's parser and `customCommandLineValidation` take
/// them.
struct Options {
    dir: PathBuf,
    prefix: String,
    name_prefix: Vec<u8>,
    paired: bool,
    reads_to_align: Option<i32>,
    chunk: i64,
    include_non_pf: bool,
    clip: bool,
    bases_to_write: Option<i32>,
    level: u32,
}

fn integer(inv: &Invocation, name: &str) -> Result<Option<i32>> {
    match inv.get(name) {
        None | Some("null") => Ok(None),
        Some(text) => crate::java::parse_integer(text, 32)
            .map(|v| Some(i32::try_from(v).expect("32 bits")))
            .map_err(|e| Error::Usage(format!("{name}={text}: {e}"))),
    }
}

fn given<'a>(inv: &'a Invocation, name: &str) -> Option<&'a str> {
    inv.get(name).filter(|v| *v != "null")
}

impl Options {
    fn from_invocation(inv: &Invocation) -> Result<Self> {
        let prefix_given = given(inv, "OUTPUT_FILE_PREFIX");
        let flowcell = given(inv, "FLOWCELL_BARCODE");
        let lane = integer(inv, "LANE")?;
        if prefix_given.is_some() {
            for (name, present) in [
                ("FLOWCELL_BARCODE", flowcell.is_some()),
                ("LANE", lane.is_some()),
            ] {
                if present {
                    return Err(Error::Usage(format!(
                        "ERROR: Option '{name}' cannot be used in conjunction with option(s) \
                         OUTPUT_FILE_PREFIX"
                    )));
                }
            }
        }
        if flowcell.is_none() && prefix_given.is_none() {
            return Err(Error::Usage(
                "ERROR: Option 'FLOWCELL_BARCODE' is required unless any of [OUTPUT_FILE_PREFIX] \
                 are specified."
                    .to_owned(),
            ));
        }
        if inv.get("PAIRED_RUN").is_none() {
            return Err(Error::Usage(
                "ERROR: Option 'PAIRED_RUN' is required.".to_owned(),
            ));
        }
        let paired = inv.flag("PAIRED_RUN", false)?;
        let run_barcode = given(inv, "RUN_BARCODE");
        let read_prefix = given(inv, "READ_NAME_PREFIX");
        if run_barcode.is_some() && read_prefix.is_some() {
            return Err(Error::Usage(
                "ERROR: Option 'RUN_BARCODE' cannot be used in conjunction with option(s) \
                 READ_NAME_PREFIX"
                    .to_owned(),
            ));
        }
        let name_prefix = match read_prefix {
            Some(prefix) => prefix.to_owned(),
            None => format!("{}:", run_barcode.unwrap_or("null")),
        };
        let prefix = match prefix_given {
            Some(prefix) => prefix.to_owned(),
            None => format!(
                "{}.{}",
                flowcell.unwrap_or("null"),
                lane.map_or_else(|| "null".to_owned(), |l| l.to_string())
            ),
        };
        let dir = inv
            .get("ANALYSIS_DIR")
            .ok_or_else(|| Error::Usage("ERROR: Option 'ANALYSIS_DIR' is required.".to_owned()))
            .map(|d| PathBuf::from(d.trim_end_matches('/')).to_path_buf())?;
        let dir = if dir.as_os_str().is_empty() {
            PathBuf::from("/")
        } else {
            dir
        };
        let level: i64 = inv.parse("COMPRESSION_LEVEL", 5)?;
        let level = u32::try_from(level)
            .ok()
            .filter(|l| *l <= 9)
            .ok_or_else(|| Error::Usage(format!("Invalid compression level: {level}")))?;
        let chunk = match inv.get("READ_CHUNK_SIZE") {
            None | Some("null") => DEFAULT_CHUNK,
            Some(_) => i64::from(integer(inv, "READ_CHUNK_SIZE")?.unwrap_or(0)),
        };
        Ok(Self {
            dir,
            prefix,
            name_prefix: java_low_bytes(name_prefix.as_bytes()).into_owned(),
            paired,
            reads_to_align: integer(inv, "READS_TO_ALIGN")?,
            chunk,
            include_non_pf: inv.flag("INCLUDE_NON_PF_READS", false)?,
            clip: inv.flag("CLIP_ADAPTERS", true)?,
            bases_to_write: integer(inv, "BASES_TO_WRITE")?,
            level,
        })
    }
}

/// The tag as an `Integer`: `None` when absent, an error for another type,
/// where Picard throws a `ClassCastException` (R3).
fn integer_tag(record: &RawRecord, tag: &[u8; 2]) -> Result<Option<i32>> {
    match record.tag(*tag).map_err(tag_error)? {
        None => Ok(None),
        Some(TagValue::Int(v)) => i32::try_from(v).map(Some).map_err(|_| not_integer(tag)),
        Some(_) => Err(not_integer(tag)),
    }
}

fn not_integer(tag: &[u8; 2]) -> Error {
    Error::Metric(format!(
        "java.lang.ClassCastException: the {} tag is not an Integer",
        String::from_utf8_lossy(tag)
    ))
}

fn tag_error(source: std::io::Error) -> Error {
    Error::Metric(format!("a record has a malformed tag: {source}"))
}

/// `TagFilter(XN, 1)`: the record's `XN` is the Integer 1.
fn xn_is_one(record: &RawRecord) -> Result<bool> {
    Ok(matches!(
        record.tag(*b"XN").map_err(tag_error)?,
        Some(TagValue::Int(1))
    ))
}

fn has_xn(record: &RawRecord) -> Result<bool> {
    Ok(record.tag(*b"XN").map_err(tag_error)?.is_some())
}

/// `WholeReadClippedFilter`: the record's `XT` is 1.
fn whole_read_clipped(record: &RawRecord) -> Result<bool> {
    Ok(integer_tag(record, b"XT")? == Some(1))
}

fn non_pf(record: &RawRecord) -> bool {
    record.flags() & FLAG_NON_PF != 0
}

/// One `.bfq` file: a gzip member under a temporary name.
struct BfqFile {
    file: AtomicFile,
    out: GzipWriter<BufWriter<File>>,
}

impl BfqFile {
    fn create(path: &Path, level: u32) -> Result<Self> {
        let output = |source| Error::Output {
            path: path.to_path_buf(),
            source,
        };
        let file = AtomicFile::new(path);
        let handle = file.create().map_err(output)?;
        let out =
            GzipWriter::new(BufWriter::with_capacity(1 << 16, handle), level).map_err(output)?;
        Ok(Self { file, out })
    }

    fn write(&mut self, bytes: &[u8]) -> Result<()> {
        let path = self.file.path().to_path_buf();
        self.out
            .write_all(bytes)
            .map_err(|source| Error::Output { path, source })
    }

    fn finish(self) -> Result<AtomicFile> {
        let Self { file, out } = self;
        let path = file.path().to_path_buf();
        let output = |source| Error::Output {
            path: path.clone(),
            source,
        };
        out.finish()
            .and_then(|mut buffered| buffered.flush())
            .map_err(output)?;
        Ok(file)
    }
}

/// The chunk files of a run: one per end, a new set after every
/// `READ_CHUNK_SIZE` records written.
struct Chunks<'a> {
    opts: &'a Options,
    index: u64,
    current: Vec<BfqFile>,
    done: Vec<AtomicFile>,
    written: i64,
}

impl<'a> Chunks<'a> {
    fn new(opts: &'a Options) -> Result<Self> {
        let mut chunks = Self {
            opts,
            index: 0,
            current: Vec::new(),
            done: Vec::new(),
            written: 0,
        };
        chunks.open()?;
        Ok(chunks)
    }

    fn open(&mut self) -> Result<()> {
        let ends = if self.opts.paired { 2 } else { 1 };
        for end in 1..=ends {
            let name = format!("{}.{}.{end}.bfq", self.opts.prefix, self.index);
            self.current
                .push(BfqFile::create(&self.opts.dir.join(name), self.opts.level)?);
        }
        Ok(())
    }

    /// Write `record` to the file of `end` (0 or 1).
    fn put(&mut self, end: usize, record: &[u8]) -> Result<()> {
        self.current[end].write(record)
    }

    /// One read or pair is written: open the next chunk on a full one.
    fn wrote(&mut self) -> Result<()> {
        self.written += 1;
        if self.opts.chunk > 0 && self.written % self.opts.chunk == 0 {
            for file in self.current.drain(..) {
                self.done.push(file.finish()?);
            }
            self.index += 1;
            self.open()?;
        }
        Ok(())
    }

    /// Finish every file and rename the set into place.
    fn commit(mut self) -> Result<()> {
        for file in self.current.drain(..) {
            self.done.push(file.finish()?);
        }
        crate::split_sam::commit_all(self.done).map(|_| ())
    }
}

/// One read as `SamToBfqWriter.writeFastqRecord` writes it, appended to
/// `out`.
fn encode(opts: &Options, record: &RawRecord, end: u8, out: &mut Vec<u8>) -> Result<()> {
    let mut name = record.name().to_vec();
    name.push(b'/');
    name.push(b'0' + end);
    let name = name
        .strip_prefix(opts.name_prefix.as_slice())
        .unwrap_or(&name);
    out.clear();
    let name_length = i32::try_from(name.len() + 1)
        .map_err(|_| Error::Metric("a read name is too long for a bfq record".to_owned()))?;
    out.extend_from_slice(&name_length.to_le_bytes());
    out.extend_from_slice(name);
    out.push(0);

    // A record without SEQ is the one character `*`, as `getReadString` has
    // it: the base loop then fails on it (Picard's `Unknown base`).
    let mut bases = record.bases();
    if bases.is_empty() {
        bases.push(b'*');
    }
    let length = bases.len();
    let mut retained = length;
    if opts.clip
        && let Some(clip) = integer_tag(record, b"XT")?
    {
        let keep = i64::from(clip.saturating_sub(1)).max(SEED_REGION_LENGTH as i64);
        retained = retained.min(usize::try_from(keep).unwrap_or(usize::MAX));
    }
    let size = match opts.bases_to_write {
        None => length,
        Some(n) => usize::try_from(n)
            .map_err(|_| Error::Metric(format!("java.lang.NegativeArraySizeException: {n}")))?,
    };
    out.extend_from_slice(&(i32::try_from(size).expect("a record fits 32 bits")).to_le_bytes());

    let qualities = record.qualities();
    let no_qualities = qualities.first() == Some(&0xff);
    let start = out.len();
    out.resize(start + size, 1);
    let mut seed_no_calls = 0;
    for i in 0..retained.min(length).min(size) {
        // The base is judged before its quality is read: a record without
        // SEQ has no quality to read and fails on its `*`.
        if !matches!(
            bases[i],
            b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'N' | b'n' | b'.'
        ) {
            return Err(Error::Metric(format!(
                "picard.PicardException: Unknown base when writing bfq file: {}",
                char::from(bases[i])
            )));
        }
        let quality = if no_qualities {
            if i >= 1 {
                return Err(Error::Metric(
                    "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1 \
                     (a record without QUAL)"
                        .to_owned(),
                ));
            }
            9
        } else {
            qualities[i].min(63)
        };
        let (base, quality) = match bases[i] {
            b'A' | b'a' => (0, quality),
            b'C' | b'c' => (1, quality),
            b'G' | b'g' => (2, quality),
            b'T' | b't' => (3, quality),
            b'N' | b'n' | b'.' => {
                let call = if i < SEED_REGION_LENGTH {
                    seed_no_calls += 1;
                    u8::from(seed_no_calls <= 2)
                } else {
                    1
                };
                (0, call)
            }
            _ => unreachable!("judged above"),
        };
        out[start + i] = (base << 6) | quality;
    }
    Ok(())
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let stringency = inv.stringency()?;
    let absolute = std::path::absolute(&inv.input).unwrap_or_else(|_| inv.input.clone());
    let increment = match opts.reads_to_align {
        Some(wanted) => Some(increment(
            count_writable(inv, &opts, stringency, &absolute)?,
            wanted,
        )),
        None => None,
    };
    let mut chunks = Chunks::new(&opts)?;
    pass::with_record_stream_kind(
        &inv.input,
        inv.reference(),
        inv.threads,
        stringency,
        |_, reader, kind| {
            let cram = kind == crate::cram::Kind::Cram;
            let mut walk = Walk {
                opts: &opts,
                increment,
                chunks: &mut chunks,
                seen: 0,
                buffer: Vec::new(),
            };
            let read = |record: &mut RawRecord, reader: &mut dyn std::io::Read| {
                record
                    .read_from(reader)
                    .map_err(|e| pass::read_error(&inv.input, cram, e))
            };
            let mut first = RawRecord::default();
            if opts.paired {
                let mut second = RawRecord::default();
                while read(&mut first, reader)? {
                    if !read(&mut second, reader)? {
                        return Err(Error::Metric(format!(
                            "picard.PicardException: Mismatched number of records in {}",
                            absolute.display()
                        )));
                    }
                    walk.pair(&first, &second, &absolute)?;
                }
            } else {
                while read(&mut first, reader)? {
                    walk.single(&first)?;
                }
            }
            Ok(())
        },
    )?;
    chunks.commit()?;
    Ok(ToolOutput::NONE)
}

/// `READS_TO_ALIGN`: the stride, `floor(count / wanted)` as a Java `int`
/// cast, 0 made 1.
fn increment(count: i64, wanted: i32) -> i32 {
    #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
    let stride = (count as f64 / f64::from(wanted)).floor() as i32;
    if stride == 0 { 1 } else { stride }
}

struct Walk<'a, 'b> {
    opts: &'a Options,
    increment: Option<i32>,
    chunks: &'b mut Chunks<'a>,
    /// Reads or pairs that passed every filter.
    seen: i64,
    buffer: Vec<u8>,
}

impl Walk<'_, '_> {
    /// True when a record that passed the filters is written: every one, or
    /// every `increment`-th.
    fn sampled(&mut self) -> bool {
        self.seen += 1;
        self.increment
            .is_none_or(|stride| self.seen % i64::from(stride) == 0)
    }

    fn single(&mut self, record: &RawRecord) -> Result<()> {
        let drop = xn_is_one(record)?
            || whole_read_clipped(record)?
            || (!self.opts.include_non_pf && non_pf(record));
        if drop || !self.sampled() {
            return Ok(());
        }
        encode(self.opts, record, 1, &mut self.buffer)?;
        self.chunks.put(0, &self.buffer)?;
        self.chunks.wrote()
    }

    fn pair(&mut self, first: &RawRecord, second: &RawRecord, input: &Path) -> Result<()> {
        let same_end = |a: &RawRecord, b: &RawRecord| -> Result<bool> {
            for record in [a, b] {
                if record.flags() & FLAG_PAIRED == 0 {
                    return Err(Error::Metric(
                        "java.lang.IllegalStateException: Inappropriate call if not paired read"
                            .to_owned(),
                    ));
                }
            }
            Ok((a.flags() & FLAG_FIRST != 0) == (b.flags() & FLAG_FIRST != 0))
        };
        if first.name() != second.name() || same_end(first, second)? {
            return Err(Error::Metric(format!(
                "picard.PicardException: Unmatched read pairs in {}: {}, {}.",
                input.display(),
                String::from_utf8_lossy(first.name()),
                String::from_utf8_lossy(second.name())
            )));
        }
        let drop = (xn_is_one(first)? && xn_is_one(second)?)
            || (!self.opts.include_non_pf && (non_pf(first) || non_pf(second)))
            || whole_read_clipped(first)?
            || whole_read_clipped(second)?;
        if drop || !self.sampled() {
            return Ok(());
        }
        for (record, end) in [(first, 1), (second, 2)] {
            encode(self.opts, record, end, &mut self.buffer)?;
            let file = usize::from(record.flags() & FLAG_FIRST == 0);
            self.chunks.put(file, &self.buffer)?;
        }
        self.chunks.wrote()
    }
}

/// `SamToBfqWriter.countWritableRecords`: a first pass over a queryname
/// sorted input, with its own filters: no `XT` filter, any `XN` on both ends
/// of a pair, and the vendor check whatever `INCLUDE_NON_PF_READS` says.
fn count_writable(
    inv: &Invocation,
    opts: &Options,
    stringency: Stringency,
    input: &Path,
) -> Result<i64> {
    pass::with_record_stream_kind(
        &inv.input,
        inv.reference(),
        inv.threads,
        stringency,
        |header, reader, kind| {
            let queryname = header
                .header()
                .and_then(|hd| {
                    hd.other_fields()
                        .get(&noodles::sam::header::record::value::map::header::tag::SORT_ORDER)
                })
                .is_some_and(|order| order.as_slice() == b"queryname");
            if !queryname {
                return Err(Error::Metric(format!(
                    "picard.PicardException: Input file ({}) needs to be sorted by queryname.",
                    input.display()
                )));
            }
            let cram = kind == crate::cram::Kind::Cram;
            let read = |record: &mut RawRecord, reader: &mut dyn std::io::Read| {
                record
                    .read_from(reader)
                    .map_err(|e| pass::read_error(&inv.input, cram, e))
            };
            let mut count = 0i64;
            let mut first = RawRecord::default();
            let mut second = RawRecord::default();
            while read(&mut first, reader)? {
                // The count filters ignore INCLUDE_NON_PF_READS: a read that
                // fails the vendor check is never counted (probed, W22).
                if !opts.paired {
                    if !xn_is_one(&first)? && !non_pf(&first) {
                        count += 1;
                    }
                    continue;
                }
                let have_second = read(&mut second, reader)?;
                // Picard's `PeekableIterator.next` gives null for a missing
                // second record, and the first test that reaches it throws.
                let counted = if has_xn(&first)? {
                    if !have_second {
                        return Err(Error::Metric(
                            "java.lang.NullPointerException: Cannot invoke \
                             \"htsjdk.samtools.SAMRecord.getAttribute(String)\" because \
                             \"second\" is null"
                                .to_owned(),
                        ));
                    }
                    !has_xn(&second)? && !non_pf(&first) && !non_pf(&second)
                } else if non_pf(&first) {
                    false
                } else if !have_second {
                    return Err(Error::Metric(
                        "java.lang.NullPointerException: Cannot invoke \
                         \"htsjdk.samtools.SAMRecord.getReadFailsVendorQualityCheckFlag()\" \
                         because \"second\" is null"
                            .to_owned(),
                    ));
                } else {
                    !non_pf(&second)
                };
                if counted {
                    count += 1;
                }
            }
            Ok(count)
        },
    )
}

#[cfg(test)]
mod tests;
