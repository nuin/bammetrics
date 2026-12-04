//! Picard 3.5.0 `SortGff` (`picard.annotation.SortGff`): the feature lines
//! of a GFF3 sorted by contig, then start, with `###` where no later
//! feature can link to an earlier one.
//!
//! - `INPUT` is checked readable and `OUTPUT` writable with htsjdk's
//!   sentences, then `Gff3Codec.canDecode` must take `INPUT`: a name ending
//!   `.gff3`, `.gff`, `.gff3.gz` or `.gff.gz`, a version line first and a
//!   first feature line of 9 fields ([`crate::gff3::can_decode`]). Then
//!   `SEQUENCE_DICTIONARY` is read, then `nRecordsInMemory` must be above 0.
//! - Every line is decoded as the SHALLOW `Gff3Codec` decodes it
//!   ([`crate::gff3::Codec`]): the first error ends the run with htsjdk's
//!   message and the reader's `, for input source: <absolute path>`.
//! - Features sort by contig name (`String.compareTo`), or with a
//!   dictionary by its index, a contig it lacks at -1 so ahead of every
//!   known one; then by start as Java `int` subtraction. Features of one
//!   place come in Picard's order: its `SortingCollection` sorts runs of
//!   `nRecordsInMemory` features with `Arrays.parallelSort`, which keeps
//!   the input order of at most 8,192 and past that moves some on a
//!   machine of more than two processors ([`crate::sorting_collection`]);
//!   the runs merge ties to the earlier run.
//! - More than `nRecordsInMemory` features: Picard writes every feature to
//!   a run file and reads it back before it is written
//!   ([`crate::gff3::read_back`]), so a key that decoded to `=`, `%` or a
//!   tab fails or changes, and a value with a space at an edge comes back
//!   trimmed, its `ID` then missing from the start map (Picard's
//!   `NullPointerException`). Both are done here by the count.
//! - The output: `##gff-version 3.1.25`, every comment in file order,
//!   every `##sequence-region` in file order, then the features, with
//!   `###` before a feature whose start is past the latest start the
//!   features written on its contig link to, or on another contig
//!   ([`Flush`]). Unknown directives, `###` and a FASTA section are
//!   dropped; Picard's `WARN` line for an unknown directive is a note.
//! - `OUTPUT` is checked for a GFF3 extension after the read, as htsjdk's
//!   writer does; a `.gz` name is written BGZF (Picard: BGZF too, other
//!   deflate bytes). The file is renamed into place after the last
//!   feature: a failed run leaves no new file and keeps an earlier
//!   `OUTPUT` (Picard leaves what it wrote). An `OUTPUT` that is `INPUT`
//!   or `SEQUENCE_DICTIONARY` is refused before any file is read; Picard
//!   sorts in place.
//! - Picard prints `hi` on standard output for a feature at start 113982
//!   in a run file and for an `ID` the map lacks; this tool does not.
//!
//! The sort holds at most 500,000 features and 256 MiB of lines, runs
//! under the first `TMP_DIR`. A run of more than 8,192 features waits in
//! memory until its order is known, as Picard holds it.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

use crate::compare_metrics::JavaFile;
use crate::error::{Error, Result};
use crate::gff3::{self, Codec, Feature, Gff3Writer, GffError};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::sorting_collection::RunOrder;
use crate::spill::{
    Sorter, Spill, TempDir, get_u64, need_bytes, need_i64, need_u64, put_bytes, put_i64, put_u64,
};
use crate::text_input::LineReader;

pub const TOOL: Tool = Tool {
    name: "SortGff",
    summary: "writes OUTPUT: the GFF3 features of INPUT sorted by contig (SEQUENCE_DICTIONARY \
              order, else by name) and start, ties in Picard's order, after the comments and \
              sequence regions, with ### where no later feature links to an earlier one. \
              Returns one row: the features written.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The GFF3 to sort: a name ending .gff3, .gff, .gff3.gz or .gff.gz.",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The sorted GFF3: a name ending .gff3, .gff, .gff3.gz or .gff.gz (.gz written \
             block-compressed).",
        )
        .written()
        .required(),
        Opt::path(
            &["SEQUENCE_DICTIONARY", "SD"],
            "Contig order: a .dict, a FASTA with its .dict, a SAM, BAM, CRAM, VCF or interval \
             list; without it contigs sort by name.",
        ),
        Opt::int(
            &[
                "nRecordsInMemory",
                "N_RECORDS_IN_MEMORY",
                "NRECORDSINMEMORY",
                "nrecordsinmemory",
            ],
            "Features in one sorted run (default 50000); past it every feature is written \
             and read back as Picard's run files do. Must be above 0.",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the sorted runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::ignored(
            &["MAX_RECORDS_IN_RAM"],
            "nRecordsInMemory sets the sort's runs",
        ),
        Opt::ignored_bool(&["CREATE_INDEX"], "no index of a GFF3 is written"),
        Opt::ignored_bool(&["CREATE_MD5_FILE"], "no MD5 of a GFF3 is written"),
        Opt::ignored(
            &["COMPRESSION_LEVEL"],
            "a .gz OUTPUT is written at the BGZF default",
        ),
        registry::STRINGENCY_NO_RECORDS,
        registry::REFERENCE_NOT_DECODED,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The columns of the row returned to Python.
pub const COLUMNS: [&str; 1] = ["features"];

/// Picard's `nRecordsInMemory` default.
pub const DEFAULT_RECORDS_IN_MEMORY: i64 = 50_000;
/// The most features the sort here holds, whatever `nRecordsInMemory`.
const SORT_RECORDS: usize = 500_000;
/// The most bytes of features the sort here holds.
const SORT_BYTES: usize = 256 << 20;
/// Bytes an [`Item`] holds besides its texts.
const ITEM_BYTES: usize = 120;

/// `latestStartMap.get(id)` unboxed when the map lacks the `ID`.
const MISSING_ID: &str = "java.lang.NullPointerException: Cannot invoke \
     \"java.lang.Integer.intValue()\" because the return value of \
     \"java.util.Map.get(Object)\" is null";

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub sequence_dictionary: Option<PathBuf>,
    /// `nRecordsInMemory` as given: Picard checks it after the dictionary.
    pub records_in_memory: i64,
    pub tmp: Vec<PathBuf>,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let output = inv
            .get("OUTPUT")
            .ok_or_else(|| Error::Usage("SortGff: OUTPUT (O) is required".to_owned()))?;
        let records_in_memory = match inv.get("nRecordsInMemory") {
            None => DEFAULT_RECORDS_IN_MEMORY,
            Some(text) => crate::java::parse_integer(text, 32)
                .map_err(|message| Error::Usage(format!("nRecordsInMemory={text}: {message}")))?,
        };
        Ok(Self {
            input: inv.input.clone(),
            output: output.into(),
            sequence_dictionary: inv.get("SEQUENCE_DICTIONARY").map(PathBuf::from),
            records_in_memory,
            tmp: inv.all("TMP_DIR").iter().map(PathBuf::from).collect(),
        })
    }
}

/// The sort key of a feature as Picard's `FeatureComparator` reads it.
#[derive(Clone, Debug)]
struct Key {
    /// The contig's dictionary index (-1 when the dictionary lacks it), 0
    /// without a dictionary.
    index: i32,
    /// The contig without a dictionary, empty with one.
    name: Box<str>,
    start: i32,
}

/// `FeatureComparator.compare`: the dictionary index difference or
/// `String.compareTo`, then the start difference, as Java `int`s.
fn compare(index: (i32, i32), name: (&str, &str), start: (i32, i32)) -> Ordering {
    index
        .0
        .wrapping_sub(index.1)
        .cmp(&0)
        .then_with(|| java_compare(name.0, name.1))
        .then_with(|| start.0.wrapping_sub(start.1).cmp(&0))
}

fn key_order(a: &Key, b: &Key) -> Ordering {
    compare((a.index, b.index), (&a.name, &b.name), (a.start, b.start))
}

/// `String.compareTo`: UTF-16 code units in order.
fn java_compare(a: &str, b: &str) -> Ordering {
    if a.is_ascii() && b.is_ascii() {
        return a.cmp(b);
    }
    a.encode_utf16().cmp(b.encode_utf16())
}

/// One feature in the sort: its key, its place among features of one key
/// and the line `Gff3Writer` writes for it, with the `ID` and `Parent`
/// values the start map is read with.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Item {
    key_index: i32,
    key_name: Box<str>,
    start: i32,
    tie: u64,
    contig: Box<str>,
    line: Box<str>,
    id: Option<Box<str>>,
    parents: Vec<Box<str>>,
}

impl Ord for Item {
    /// The key, then the tie. Java `int` subtraction is no total order for
    /// starts of opposite extreme sign: runs sort with
    /// [`crate::timsort`], which never panics.
    fn cmp(&self, other: &Self) -> Ordering {
        compare(
            (self.key_index, other.key_index),
            (&self.key_name, &other.key_name),
            (self.start, other.start),
        )
        .then_with(|| self.tie.cmp(&other.tie))
    }
}

impl PartialOrd for Item {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn need_text(input: &mut impl BufRead) -> io::Result<Box<str>> {
    String::from_utf8(need_bytes(input)?)
        .map(String::into_boxed_str)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "spill file: text not UTF-8"))
}

fn need_i32(input: &mut impl BufRead) -> io::Result<i32> {
    i32::try_from(need_i64(input)?).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "spill file: a number past 32 bits",
        )
    })
}

impl Spill for Item {
    fn encode(&self, out: &mut Vec<u8>) {
        put_u64(out, u64::from(self.key_index.cast_unsigned()));
        put_bytes(out, self.key_name.as_bytes());
        put_i64(out, i64::from(self.start));
        put_u64(out, self.tie);
        put_bytes(out, self.contig.as_bytes());
        put_bytes(out, self.line.as_bytes());
        match &self.id {
            None => put_u64(out, 0),
            Some(id) => {
                put_u64(out, 1);
                put_bytes(out, id.as_bytes());
            }
        }
        put_u64(out, self.parents.len() as u64);
        for parent in &self.parents {
            put_bytes(out, parent.as_bytes());
        }
    }

    fn decode(input: &mut impl BufRead) -> io::Result<Option<Self>> {
        let Some(index) = get_u64(input)? else {
            return Ok(None);
        };
        let key_index = u32::try_from(index)
            .map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "spill file: an index past 32 bits",
                )
            })?
            .cast_signed();
        let key_name = need_text(input)?;
        let start = need_i32(input)?;
        let tie = need_u64(input)?;
        let contig = need_text(input)?;
        let line = need_text(input)?;
        let id = match need_u64(input)? {
            0 => None,
            _ => Some(need_text(input)?),
        };
        let count = need_u64(input)?;
        let mut parents = Vec::new();
        for _ in 0..count {
            parents.push(need_text(input)?);
        }
        Ok(Some(Self {
            key_index,
            key_name,
            start,
            tie,
            contig,
            line,
            id,
            parents,
        }))
    }

    fn memory(&self) -> usize {
        ITEM_BYTES
            + self.key_name.len()
            + self.contig.len()
            + self.line.len()
            + self.id.as_ref().map_or(0, |id| id.len())
            + self.parents.iter().map(|p| 16 + p.len()).sum::<usize>()
    }

    fn sort_run(run: &mut Vec<Self>) -> Result<()> {
        crate::timsort::sort_by(run, Ord::cmp).map_err(|v| Error::Metric(v.to_string()))
    }
}

/// `updateLatestStart` over the start map the read filled: the latest
/// start the features written on the current contig link to.
struct Flush<'m> {
    map: &'m HashMap<String, i32>,
    latest: i32,
    chrom: Option<String>,
}

impl<'m> Flush<'m> {
    fn new(map: &'m HashMap<String, i32>) -> Self {
        Self {
            map,
            latest: 0,
            chrom: None,
        }
    }

    /// True when `###` goes before a feature at `contig`, `start`.
    fn needs(&self, contig: &str, start: i32) -> bool {
        start > self.latest || self.chrom.as_deref() != Some(contig)
    }

    /// The feature written: its contig, start, `ID` and `Parent` values.
    fn update(
        &mut self,
        contig: &str,
        start: i32,
        id: Option<&str>,
        parents: &[impl AsRef<str>],
    ) -> Result<()> {
        if self.chrom.as_deref() != Some(contig) {
            self.chrom = Some(contig.to_owned());
            self.latest = 0;
        }
        if let Some(id) = id {
            let at = self
                .map
                .get(id)
                .ok_or_else(|| Error::Metric(MISSING_ID.to_owned()))?;
            self.latest = self.latest.max(*at);
        }
        // `parents.stream().map(map::get).max(..).orElse(start)`: a null
        // fails in `Optional.of` or in the comparator.
        let mut reach: Option<i32> = None;
        for parent in parents {
            let at = self
                .map
                .get(parent.as_ref())
                .ok_or_else(|| Error::Metric("java.lang.NullPointerException".to_owned()))?;
            reach = Some(reach.map_or(*at, |r| r.max(*at)));
        }
        self.latest = self.latest.max(reach.unwrap_or(start));
        Ok(())
    }
}

/// The read pass's update of `latestStartMap` for one feature, in file
/// order: its `ID` takes its start, and each parent the latest start of
/// the feature (one level, order dependent, as Picard has it).
fn record_starts(map: &mut HashMap<String, i32>, feature: &Feature) {
    let start = feature.start;
    let current = match feature.id() {
        None => start,
        Some(id) => match map.get_mut(id) {
            Some(at) => {
                *at = (*at).max(start);
                *at
            }
            None => {
                map.insert(id.to_owned(), start);
                start
            }
        },
    };
    for parent in feature.attribute("Parent") {
        match map.get_mut(parent.as_str()) {
            Some(at) => *at = (*at).max(current),
            None => {
                map.insert(parent.clone(), current);
            }
        }
    }
}

/// `IOUtil.assertFileIsReadable`.
fn assert_readable(path: &Path) -> Result<()> {
    let file = JavaFile::new(&path.to_string_lossy());
    let on_disk = Path::new(&file.absolute);
    let message = if !on_disk.exists() {
        "Cannot read non-existent file"
    } else if on_disk.is_dir() {
        "Cannot read file because it is a directory"
    } else if File::open(on_disk).is_err() {
        "File exists but is not readable"
    } else {
        return Ok(());
    };
    Err(Error::Metric(format!("{message}: {}", file.uri())))
}

/// The contig index of each name of `SEQUENCE_DICTIONARY`, `None` without
/// one or for a VCF with no `##contig` line.
fn dictionary(path: Option<&Path>) -> Result<Option<HashMap<String, i32>>> {
    let Some(path) = path else {
        return Ok(None);
    };
    if !path.exists() {
        return Err(Error::Metric(format!(
            "Could not open sequence dictionary file: {}",
            path.display()
        )));
    }
    let Some(records) =
        crate::update_vcf_sequence_dictionary::extract_dictionary(path, Stringency::Strict, false)?
    else {
        return Ok(None);
    };
    let mut index = HashMap::with_capacity(records.len());
    for (at, record) in records.into_iter().enumerate() {
        index
            .entry(record.name)
            .or_insert(i32::try_from(at).unwrap_or(i32::MAX));
    }
    Ok(Some(index))
}

/// The text of `INPUT` line by line, through gzip under a `.gz` name.
fn open_lines(path: &Path) -> Result<LineReader<Box<dyn BufRead>>> {
    let file = File::open(path).map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })?;
    let reader: Box<dyn BufRead> = if path.to_string_lossy().ends_with(".gz") {
        Box::new(BufReader::with_capacity(
            1 << 20,
            crate::gzip::GzipReader::new(BufReader::new(file)),
        ))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, file))
    };
    Ok(LineReader::new(reader, gff3::MAX_LINE_BYTES))
}

type KeyOrder = fn(&Key, &Key) -> Ordering;

/// Features pushed in file order, handed to the sort with the tie of
/// Picard's run order.
struct Pushing<'d> {
    order: RunOrder<Key, Item, KeyOrder>,
    sorter: Sorter<'d, Item>,
    dictionary: Option<HashMap<String, i32>>,
    pushed: u64,
}

impl Pushing<'_> {
    fn push(&mut self, feature: &Feature) -> Result<()> {
        let (key_index, key_name) = match &self.dictionary {
            None => (0, Box::from(feature.contig.as_str())),
            Some(index) => (*index.get(&feature.contig).unwrap_or(&-1), Box::from("")),
        };
        let key = Key {
            index: key_index,
            name: Box::clone(&key_name),
            start: feature.start,
        };
        let item = Item {
            key_index,
            key_name,
            start: feature.start,
            tie: 0,
            contig: Box::from(feature.contig.as_str()),
            line: gff3::feature_line(feature).into_boxed_str(),
            id: feature.id().map(Box::from),
            parents: feature
                .attribute("Parent")
                .iter()
                .map(|p| Box::from(p.as_str()))
                .collect(),
        };
        self.pushed += 1;
        if let Some(known) = self.order.push(key, item) {
            self.release(known)?;
        }
        Ok(())
    }

    fn release(&mut self, items: Vec<(u64, Item)>) -> Result<()> {
        for (tie, mut item) in items {
            item.tie = tie;
            self.sorter.push(item)?;
        }
        Ok(())
    }
}

/// What the read pass leaves for the write.
struct Read {
    comments: Vec<String>,
    regions: Vec<gff3::SequenceRegion>,
    starts: HashMap<String, i32>,
}

/// The read pass: every line decoded, each feature pushed and its starts
/// recorded.
fn read(path: &Path, pushing: &mut Pushing<'_>) -> Result<Read> {
    let source = PathBuf::from(JavaFile::new(&path.to_string_lossy()).absolute);
    let mut codec = Codec::new(|line| crate::note!("WARN\tGff3Codec\t{line}"));
    let mut lines = open_lines(path)?;
    let mut starts = HashMap::new();
    let mut previous: Option<(String, i32, i32)> = None;
    while let Some(line) = lines.next_line().map_err(|source| Error::Input {
        path: path.to_path_buf(),
        source,
    })? {
        let feature = codec.decode_line(&line).map_err(|e| {
            let at = previous.as_ref().map(|(c, s, e)| (c.as_str(), *s, *e));
            Error::Metric(e.into_message(&source, at))
        })?;
        if let Some(feature) = feature {
            pushing.push(&feature)?;
            record_starts(&mut starts, &feature);
            previous = Some((feature.contig, feature.start, feature.end));
        }
    }
    Ok(Read {
        comments: codec.comments().to_vec(),
        regions: codec.sequence_regions().to_vec(),
        starts,
    })
}

/// A run file's feature read back: htsjdk's error as it is, with no
/// source named.
fn read_back(line: &str) -> Result<Feature> {
    gff3::read_back(line).map_err(|e| match e {
        GffError::Tribble(m) | GffError::Raw(m) | GffError::Number(m) => Error::Metric(m),
    })
}

/// One feature line and its line end.
fn write_line(out: &mut dyn Write, line: &str) -> io::Result<()> {
    out.write_all(line.as_bytes())?;
    out.write_all(b"\n")
}

/// Run the tool: the features written.
pub fn sort(opts: &Options) -> Result<u64> {
    let mut read_files = vec![opts.input.clone()];
    read_files.extend(opts.sequence_dictionary.iter().cloned());
    crate::interval_ops::check_target(&opts.output, &read_files)?;
    assert_readable(&opts.input)?;
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    match gff3::can_decode(&opts.input) {
        Ok(true) => {}
        Ok(false) => {
            return Err(Error::Metric(format!(
                "java.lang.IllegalArgumentException: Input file {} cannot be read by Gff3Codec",
                opts.input.display()
            )));
        }
        Err(e) => {
            return Err(Error::Metric(format!(
                "java.lang.NullPointerException: {e}"
            )));
        }
    }
    let dictionary = dictionary(opts.sequence_dictionary.as_deref())?;
    if opts.records_in_memory <= 0 {
        return Err(Error::Metric(
            "java.lang.IllegalArgumentException: maxRecordsInRam must be > 0".to_owned(),
        ));
    }
    let run_size = usize::try_from(opts.records_in_memory).unwrap_or(usize::MAX);
    let dir = TempDir::new(opts.tmp.first().map(PathBuf::as_path), "sort-gff");
    let order: RunOrder<Key, Item, KeyOrder> = RunOrder::with_comparator(
        run_size,
        crate::java_parallel_sort::common_parallelism(),
        key_order,
    );
    let mut pushing = Pushing {
        order,
        sorter: Sorter::new(&dir, "sort-gff", run_size.min(SORT_RECORDS)).byte_limit(SORT_BYTES),
        dictionary,
        pushed: 0,
    };
    let read = read(&opts.input, &mut pushing)?;
    let Pushing {
        order,
        mut sorter,
        pushed,
        ..
    } = pushing;
    for (tie, mut item) in order.finish() {
        item.tie = tie;
        sorter.push(item)?;
    }
    gff3::check_extension(&opts.output).map_err(|e| Error::Metric(e.to_string()))?;
    let spilled = pushed > opts.records_in_memory.cast_unsigned();
    let mut sorted = sorter.finish()?;
    crate::interval_ops::write_text(&opts.output, &read_files, |out| {
        let mut writer = Gff3Writer::new(out).map_err(Error::Record)?;
        for comment in &read.comments {
            writer.comment(comment).map_err(Error::Record)?;
        }
        for region in &read.regions {
            writer.sequence_region(region).map_err(Error::Record)?;
        }
        let out = writer.into_inner();
        let mut flush = Flush::new(&read.starts);
        let mut first = true;
        while let Some(item) = sorted.next_item()? {
            if spilled {
                let feature = read_back(&item.line)?;
                if !first && flush.needs(&feature.contig, feature.start) {
                    out.write_all(b"###\n").map_err(Error::Record)?;
                }
                write_line(out, &gff3::feature_line(&feature)).map_err(Error::Record)?;
                flush.update(
                    &feature.contig,
                    feature.start,
                    feature.id(),
                    feature.attribute("Parent"),
                )?;
            } else {
                if !first && flush.needs(&item.contig, item.start) {
                    out.write_all(b"###\n").map_err(Error::Record)?;
                }
                write_line(out, &item.line).map_err(Error::Record)?;
                flush.update(&item.contig, item.start, item.id.as_deref(), &item.parents)?;
            }
            first = false;
        }
        Ok(())
    })?;
    Ok(pushed)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let features = sort(&Options::from_invocation(inv)?)?;
    let features = i64::try_from(features).unwrap_or(i64::MAX);
    Ok(MetricsOutput::text(&COLUMNS, vec![vec![Value::Int(features)]], String::new()).into())
}

#[cfg(test)]
mod tests;
