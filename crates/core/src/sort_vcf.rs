//! Picard 3.5.0 `SortVcf`: the records of one or more VCFs in one VCF,
//! sorted by contig, then position.
//!
//! - Every `INPUT` is read as given, in order (no list of paths). A BCF is
//!   read by its magic.
//! - Each input's header is read before any record. Its `##contig` lines
//!   are its dictionary. An input without any takes the dictionary of
//!   `SEQUENCE_DICTIONARY`, else that of the first input with one, else it
//!   fails with Picard's sentence. An input with `##contig` lines keeps
//!   them; they must be the same dictionary as `SEQUENCE_DICTIONARY` or the
//!   first input's (`assertSameDictionary`: names in order, or a name in
//!   the other's `AN` alternate names; lengths equal unless either is 0).
//! - Every input must name the same samples as the first input that names
//!   any, in any column order. The output's sample columns are those names
//!   sorted (`getSampleNamesInOrder`), each genotype written under its
//!   name; a record of an input with no samples gets `GT` and `./.` per
//!   sample.
//! - The output header is `smartMergeHeaders` of the input headers
//!   ([`crate::vcf::merge_header`]), written as `VCFv4.2`.
//! - Records sort by the merged header's `##contig` order, then `POS`.
//!   Records of one place come in Picard's order: its sort takes the
//!   records in runs of `MAX_RECORDS_IN_RAM` (inputs in the order given,
//!   each in file order), sorts each run with `Arrays.parallelSort` and
//!   merges the runs, ties to the earlier run. `parallelSort` keeps the
//!   input order of at most 8,192 records; past that, on a machine of more
//!   than two processors, it moves some equal records
//!   ([`crate::java_parallel_sort`]), and so does this sort, for the
//!   processors of the machine it runs on.
//! - A record on a contig the header lacks fails once there are two
//!   records (Picard's `NullPointerException` in its comparator); one
//!   record alone is written, unless a `.tbi` is asked for.
//! - At most `MAX_RECORDS_IN_RAM` records (default 500,000) Picard writes
//!   each record once, as read; past it each record is written under the
//!   output header, read back and written again (its `SortingCollection`
//!   codec). Both are done here by the count. The sort itself holds at
//!   most 500,000 records and 256 MiB ([`crate::vcf::sort`]), BGZF runs
//!   under the first `TMP_DIR`.
//! - A key the output header lacks fails at every `VALIDATION_STRINGENCY`:
//!   Picard's writer replaces its options. `CREATE_INDEX` defaults to true:
//!   a `.tbi` beside a `.vcf.gz`, an `.idx` beside a plain VCF.
//! - The output is renamed into place after the last record: a failed run
//!   leaves no new file and keeps an earlier `OUTPUT` (Picard leaves a
//!   header-only file on a failure in its sort). An `OUTPUT` that is an
//!   input is refused before the first read; Picard overwrites it.
//!
//! In a chain, one VCF stream is sorted ([`variant_transform`], stream
//! `sorted`): the lines are held until the stream ends.

use std::io::{BufReader, BufWriter, Write as _};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::sorting_collection::{Closed, Push, RunKeys};
use crate::spill::{DirRef, Spill as _, TempDir};
use crate::split_vcfs::{self, WriterOptions};
use crate::stage::Counters;
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::vcf::order::{Comparator, Place, key_order};
use crate::vcf::sort::{SortItem, SortedItems, VcfSorter};
use crate::vcf::{self, Encoder, SequenceRecord, VcfHeader, VcfLines};
use crate::vcf_writer::{VcfFormat, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "SortVcf",
    summary: "no rows; OUTPUT gets the records of every INPUT VCF sorted by contig and \
              position under the merged header, the samples in sorted order; the inputs must \
              share their dictionary (or take SEQUENCE_DICTIONARY) and their samples.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "A VCF to sort (plain, gzip or BGZF by its first bytes); repeat for several, read \
             in the order given.",
        )
        .repeated()
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed for a name ending in .gz, .bgz, .gzip or \
             .bgzf, plain for .vcf.",
        )
        .written()
        .required(),
        Opt::path(
            &["SEQUENCE_DICTIONARY", "SD"],
            "The dictionary of an input without ##contig lines, and the one every input's \
             lines must equal: a .dict, a SAM, BAM or CRAM header, or an interval list.",
        ),
        INDEX_OPTION,
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::int(
            &["MAX_RECORDS_IN_RAM"],
            "Past this many records each is written under the output header and read back \
             before it is written, as Picard's sort does; 1 or more (default 500000).",
        ),
        Opt::path(
            &["TMP_DIR"],
            "Directory for the sorted runs (default: the system temporary directory).",
        )
        .repeated(),
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default), LENIENT or SILENT: past MAX_RECORDS_IN_RAM a key the header \
             lacks passes the first write; the output write fails on it at every level.",
        ),
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

const INDEX_OPTION: Opt = Opt::bool(
    &["CREATE_INDEX"],
    "Write a .tbi beside a .vcf.gz OUTPUT and an .idx beside a plain one (default true).",
);

/// Picard's `MAX_RECORDS_IN_RAM` default.
pub const DEFAULT_RECORDS_IN_RAM: i64 = 500_000;
/// The most records the sort holds, whatever `MAX_RECORDS_IN_RAM` says.
pub const SORT_RECORDS: usize = 500_000;
/// The most inputs read: every header is held until the last record.
pub const MAX_INPUTS: usize = 1000;

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub inputs: Vec<PathBuf>,
    pub output: PathBuf,
    pub sequence_dictionary: Option<PathBuf>,
    /// `MAX_RECORDS_IN_RAM` as given: Picard checks it after the headers.
    pub records_in_ram: i64,
    pub tmp: Vec<PathBuf>,
    pub stringency: Stringency,
    pub writer: WriterOptions,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let output = inv
            .get("OUTPUT")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
        let inputs: Vec<PathBuf> = inv.all("INPUT").iter().map(PathBuf::from).collect();
        if inputs.len() > MAX_INPUTS {
            return Err(Error::Usage(format!(
                "INPUT: {} inputs, more than the {MAX_INPUTS} read at most",
                inputs.len()
            )));
        }
        Ok(Self {
            inputs,
            output,
            sequence_dictionary: inv.get("SEQUENCE_DICTIONARY").map(PathBuf::from),
            records_in_ram: inv.parse("MAX_RECORDS_IN_RAM", DEFAULT_RECORDS_IN_RAM)?,
            tmp: inv.all("TMP_DIR").iter().map(PathBuf::from).collect(),
            stringency: inv.stringency()?,
            writer: WriterOptions::from_invocation(inv)?,
        })
    }
}

/// One `SAMSequenceRecord` as `assertSameDictionary` compares and prints
/// it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DictRecord {
    pub name: String,
    /// 0 when unknown.
    pub length: i32,
    pub assembly: Option<String>,
    /// `AN`, split at commas, each once, in order.
    pub alternates: Vec<String>,
}

impl DictRecord {
    /// `SAMSequenceRecord.toString` at index `at`.
    fn text(&self, at: usize) -> String {
        format!(
            "SAMSequenceRecord(name={},length={},dict_index={at},assembly={},alternate_names=[{}])",
            self.name,
            self.length,
            self.assembly.as_deref().unwrap_or("null"),
            self.alternates.join(", ")
        )
    }

    /// `isSameSequence`: lengths equal unless either is 0; names equal, or
    /// one in the other's alternate names. Places are compared by the
    /// caller. No record of a VCF has an `M5`, so none is compared.
    fn same_as(&self, other: &Self) -> bool {
        let lengths = self.length == 0 || other.length == 0 || self.length == other.length;
        lengths
            && (self.name == other.name
                || self.alternates.contains(&other.name)
                || other.alternates.contains(&self.name))
    }

    fn record(&self) -> SequenceRecord {
        SequenceRecord {
            name: self.name.clone(),
            length: self.length,
            assembly: self.assembly.clone(),
        }
    }
}

/// `SAMSequenceDictionary.assertSameDictionary` of `this` against `that`,
/// as the `IllegalArgumentException` that wraps its `AssertionError`
/// prints it.
pub fn assert_same_dictionary(this: &[DictRecord], that: &[DictRecord]) -> Result<()> {
    let differ = |what: String| {
        Error::Metric(format!(
            "java.lang.AssertionError: SAM dictionaries are not the same: {what}."
        ))
    };
    for (at, expected) in this.iter().enumerate() {
        let Some(found) = that.get(at) else {
            return Err(differ(format!(
                "{} is present in only one dictionary",
                expected.text(at)
            )));
        };
        if !found.same_as(expected) {
            return Err(differ(format!(
                "{} was found when {} was expected",
                found.text(at),
                expected.text(at)
            )));
        }
    }
    if let Some(extra) = that.get(this.len()) {
        return Err(differ(format!(
            "{} is present in only one dictionary",
            extra.text(this.len())
        )));
    }
    Ok(())
}

/// `VCFHeader.getSequenceDictionary`: the `##contig` lines as records, the
/// first line of an `ID` kept; `None` without any.
fn header_dictionary(header: &VcfHeader) -> Result<Option<Vec<DictRecord>>> {
    let mut records: Vec<DictRecord> = Vec::new();
    for contig in &header.contig_lines() {
        if records.iter().any(|r| r.name == contig.id) {
            continue;
        }
        let length = match &contig.length {
            None => 0,
            Some(text) => crate::java::parse_integer(text, 32)
                .ok()
                .and_then(|n| i32::try_from(n).ok())
                .ok_or_else(|| {
                    Error::Metric(format!(
                        "java.lang.NumberFormatException: For input string: \"{text}\""
                    ))
                })?,
        };
        records.push(DictRecord {
            name: contig.id.clone(),
            length,
            assembly: contig.assembly.clone(),
            alternates: Vec::new(),
        });
    }
    Ok((!records.is_empty()).then_some(records))
}

/// The dictionary of `SEQUENCE_DICTIONARY` as
/// `SamReaderFactory.getFileHeader(...).getSequenceDictionary()` gives it,
/// each record's `AS` and `AN` kept.
pub fn read_dictionary(path: &Path) -> Result<Vec<DictRecord>> {
    let checked = split_vcfs::read_sequence_dictionary(path)?;
    let fields = if checked.is_empty() {
        Vec::new()
    } else {
        crate::bed_to_interval_list::read_sequences(path)?
    };
    let mut records = Vec::with_capacity(checked.len());
    for (at, contig) in checked.into_iter().enumerate() {
        let length = contig
            .length
            .and_then(|n| i32::try_from(n).ok())
            .unwrap_or(0);
        let others = fields
            .get(at)
            .filter(|s| s.name == contig.name)
            .map_or(&[][..], |s| s.other_fields.as_slice());
        let value = |tag: &str| {
            others
                .iter()
                .find_map(|f| f.strip_prefix(tag))
                .map(str::to_owned)
        };
        let mut alternates: Vec<String> = Vec::new();
        for name in value("AN:").unwrap_or_default().split(',') {
            if !name.is_empty() && !alternates.iter().any(|a| a == name) {
                alternates.push(name.to_owned());
            }
        }
        records.push(DictRecord {
            name: contig.name,
            length,
            assembly: value("AS:"),
            alternates,
        });
    }
    Ok(records)
}

/// A path as `File.getAbsolutePath` prints it.
fn absolute(path: &Path) -> String {
    if path.is_absolute() {
        return path.display().to_string();
    }
    std::env::current_dir()
        .map(|dir| dir.join(path))
        .unwrap_or_else(|_| path.to_path_buf())
        .display()
        .to_string()
}

/// The sample names of `header` as `getSampleNamesInOrder` gives them:
/// sorted.
fn sorted_samples(header: &VcfHeader) -> Vec<String> {
    let mut samples = header.samples().to_vec();
    samples.sort_by(|a, b| vcf::java_compare(a, b));
    samples
}

/// The headers of a sort: each input's as Picard keeps it, and the
/// output's.
pub struct Headers {
    pub inputs: Vec<Arc<VcfHeader>>,
    pub output: Arc<VcfHeader>,
}

/// `collectFileReadersAndHeaders`, then the merged output header. Each
/// input is its header and the path its messages name.
pub fn collect(
    inputs: Vec<(Arc<VcfHeader>, PathBuf)>,
    external: Option<Vec<DictRecord>>,
) -> Result<Headers> {
    let mut reference = external;
    let mut samples: Vec<String> = Vec::new();
    let mut headers = Vec::with_capacity(inputs.len());
    for (mut header, path) in inputs {
        match header_dictionary(&header)? {
            None => {
                let Some(dictionary) = &reference else {
                    return Err(Error::Metric(format!(
                        "Sequence dictionary was missing or empty for the VCF: {} Please add a \
                         sequence dictionary to this VCF or specify SEQUENCE_DICTIONARY.",
                        absolute(&path)
                    )));
                };
                let records: Vec<SequenceRecord> =
                    dictionary.iter().map(DictRecord::record).collect();
                Arc::make_mut(&mut header)
                    .set_sequence_dictionary(&records)
                    .map_err(Error::Metric)?;
            }
            Some(own) => match &reference {
                None => reference = Some(own),
                Some(dictionary) => assert_same_dictionary(dictionary, &own)?,
            },
        }
        let names = sorted_samples(&header);
        if samples.is_empty() {
            samples = names;
        } else if samples != names {
            return Err(Error::Metric(format!(
                "Input file {} has sample names that don't match the other files.",
                absolute(&path)
            )));
        }
        headers.push(header);
    }
    let refs: Vec<&VcfHeader> = headers.iter().map(Arc::as_ref).collect();
    let output = vcf::merge_header::smart_merge(&refs)?.into_header(samples)?;
    Ok(Headers {
        inputs: headers,
        output: Arc::new(output),
    })
}

/// The input column of each output sample when the input names them in
/// another order; `None` when the orders agree or the input has none.
fn picks(input: &[String], output: &[String]) -> Option<Vec<usize>> {
    if input == output || input.len() != output.len() {
        return None;
    }
    output
        .iter()
        .map(|name| input.iter().position(|n| n == name))
        .collect()
}

/// How the sorted lines are written: each input's encoder, and Picard's
/// regime by the record count.
pub struct Encoding {
    output: Arc<VcfHeader>,
    /// The input's encoder under the output header, at the writer's
    /// strictness. A record of an input with no samples gets `GT` and
    /// `./.` per sample from the encoder.
    direct: Vec<Encoder>,
    /// Past `MAX_RECORDS_IN_RAM`: the spill codec's encoders (a key the
    /// header lacks passes unless `STRICT`), then the output header's own.
    round_trip: Option<(Vec<Encoder>, Encoder)>,
    scratch: String,
}

impl Encoding {
    /// The encoding of `records` records under `headers`, with
    /// `records_in_ram` Picard's `MAX_RECORDS_IN_RAM`.
    pub fn new(headers: &Headers, records: u64, records_in_ram: i64, lenient: bool) -> Self {
        let output = Arc::clone(&headers.output);
        let encoder = |input: &VcfHeader, allow: bool| {
            let mut encoder = Encoder::new_for(input, &output);
            encoder.allow_missing_fields(allow);
            if let Some(picks) = picks(input.samples(), output.samples()) {
                encoder.reorder(picks);
            }
            encoder
        };
        let direct = headers
            .inputs
            .iter()
            .map(|input| encoder(input, false))
            .collect();
        let spilled = u64::try_from(records_in_ram).is_ok_and(|max| records > max);
        let round_trip = spilled.then(|| {
            let first = headers
                .inputs
                .iter()
                .map(|input| encoder(input, lenient))
                .collect();
            (first, Encoder::new(&output))
        });
        Self {
            output,
            direct,
            round_trip,
            scratch: String::new(),
        }
    }

    /// True when a record keeps the side record it was read with: Picard
    /// holds every record in memory. Past `MAX_RECORDS_IN_RAM` its sort
    /// writes each record as VCF text and reads it back, so a float is
    /// what its printed text gives.
    pub fn keeps_side(&self) -> bool {
        self.round_trip.is_none()
    }

    /// The side record of `item` as the writer takes it ([`Self::keeps_side`]).
    pub fn side<'i>(&self, item: &'i SortItem) -> Option<&'i crate::bcf::SideRecord> {
        if self.keeps_side() {
            item.side.as_deref()
        } else {
            None
        }
    }

    /// The text of `item` as the output holds it, into `out`.
    pub fn encode(&mut self, item: &SortItem, out: &mut String) -> std::result::Result<(), String> {
        let input = usize::from(item.input);
        out.clear();
        match &self.round_trip {
            None => {
                self.direct[input].encode(&self.output, &item.line, out)?;
            }
            Some((first, second)) => {
                self.scratch.clear();
                first[input].encode(&self.output, &item.line, &mut self.scratch)?;
                second.encode(&self.output, &self.scratch, out)?;
            }
        }
        Ok(())
    }
}

/// The sentence of Picard's comparator meeting a contig the header lacks.
fn unknown_contig(contig: &str) -> Error {
    Error::Metric(format!(
        "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" \
         because the return value of \"java.util.Map.get(Object)\" is null (a record on \
         {contig}, a contig the ##contig lines of the output header lack)"
    ))
}

/// The sentence of the tabix indexer meeting a contig the dictionary
/// lacks.
fn unknown_contig_index(contig: &str) -> Error {
    Error::Metric(format!(
        "java.lang.NullPointerException: Cannot invoke \
         \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the return value of \
         \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" is null (a record on \
         {contig}, a contig the ##contig lines of the output header lack)"
    ))
}

/// The checks Picard makes before the sort holds a record: the
/// comparator of the output header `output`, then `MAX_RECORDS_IN_RAM`.
pub(crate) fn sort_checks_of(output: &VcfHeader, records_in_ram: i64) -> Result<Comparator> {
    let comparator = Comparator::of_header(output);
    if comparator.is_empty() {
        return Err(Error::Metric(
            "java.lang.IllegalArgumentException: One or more header lines must be in the header \
             line collection."
                .to_owned(),
        ));
    }
    if records_in_ram <= 0 {
        return Err(Error::Metric(
            "java.lang.IllegalArgumentException: maxRecordsInRam must be > 0".to_owned(),
        ));
    }
    Ok(comparator)
}

fn sort_checks(headers: &Headers, records_in_ram: i64) -> Result<Comparator> {
    sort_checks_of(&headers.output, records_in_ram)
}

/// The most records of a Picard run held in memory before they go to a
/// file: `parallelSort` keeps the input order of up to this many.
pub use crate::sorting_collection::HELD_RUN;

/// Bytes a record takes in a wait file beside its line: the five 8-byte
/// fields of `SortItem::encode`.
pub const WAIT_FIELD_BYTES: u64 = 40;

/// True when a run of `records_in_ram` (`MAX_RECORDS_IN_RAM`) records
/// waits in a plain file at `parallelism` threads: more than [`HELD_RUN`]
/// records and more than one thread. The file holds the run's records,
/// [`WAIT_FIELD_BYTES`] plus the line each, until the run ends.
pub fn run_waits_in_file(records_in_ram: u64, parallelism: usize) -> bool {
    crate::sorting_collection::run_is_held(records_in_ram, parallelism)
}

type KeyOrder = fn(&(u32, i32), &(u32, i32)) -> std::cmp::Ordering;

/// Records pushed by contig index in the order htsjdk's sort leaves them,
/// with the first contig the comparator lacks.
///
/// Picard's `SortingCollection` sorts each run of `MAX_RECORDS_IN_RAM`
/// records and merges the runs, ties to the earlier run
/// ([`crate::sorting_collection`]). The sort here is by (contig, start,
/// tie), so it gives Picard's order whatever its own runs are. A run of
/// more than [`HELD_RUN`] records waits in a file until its order is
/// known. With one thread, or runs of at most [`HELD_RUN`] records, no
/// record is held ([`RunKeys::direct`]).
pub(crate) struct Pushing<'d> {
    sorter: VcfSorter<'d>,
    dir: DirRef<'d>,
    comparator: Comparator,
    unknown: Option<String>,
    /// Picard's `MAX_RECORDS_IN_RAM`.
    run_size: u64,
    parallelism: usize,
    /// The keys of the current run, built at the first push.
    keys: Option<RunKeys<(u32, i32), KeyOrder>>,
    /// The records of the current run while they are few.
    held: Vec<SortItem>,
    /// The records of the current run once they are many.
    waiting: Option<(PathBuf, BufWriter<std::fs::File>)>,
    pushed: u64,
    scratch: Vec<u8>,
}

impl<'d> Pushing<'d> {
    pub(crate) fn new(
        sorter: VcfSorter<'d>,
        dir: DirRef<'d>,
        comparator: Comparator,
        records_in_ram: i64,
    ) -> Self {
        Self {
            sorter,
            dir,
            comparator,
            unknown: None,
            run_size: u64::try_from(records_in_ram).unwrap_or(u64::MAX).max(1),
            parallelism: crate::java_parallel_sort::common_parallelism(),
            keys: None,
            held: Vec::new(),
            waiting: None,
            pushed: 0,
            scratch: Vec::new(),
        }
    }

    /// Push the record `line` of input `input`; a line the codec skips is
    /// not one.
    #[cfg(test)]
    pub(crate) fn push(&mut self, input: u16, line: &str) -> Result<()> {
        self.push_with(input, line, None)
    }

    /// [`Pushing::push`] of a line read from a BCF with its side record,
    /// which goes through the sort with the line. A rename's
    /// [`crate::bcf::SideRecord::renamed`] is dropped: a spill keeps none.
    pub(crate) fn push_with(
        &mut self,
        input: u16,
        line: &str,
        side: Option<Arc<crate::bcf::SideRecord>>,
    ) -> Result<()> {
        let place = Place::of(line).map_err(Error::Metric)?;
        let Some(place) = place else {
            return Ok(());
        };
        let contig = match self.comparator.index(&place.contig) {
            Ok(index) => index,
            Err(_) => {
                self.unknown.get_or_insert(place.contig);
                u32::MAX
            }
        };
        let mut item = SortItem {
            contig,
            start: place.start as i32,
            tie: 0,
            input,
            line: line.into(),
            side: side.map(|side| {
                if side.renamed.is_some() {
                    let mut kept = (*side).clone();
                    kept.renamed = None;
                    Arc::new(kept)
                } else {
                    side
                }
            }),
        };
        self.pushed += 1;
        let (run_size, parallelism) = (self.run_size, self.parallelism);
        let keys = self
            .keys
            .get_or_insert_with(|| RunKeys::new(run_size, parallelism, key_order));
        match keys.push((item.contig, item.start)) {
            Push::Now(tie) => {
                item.tie = tie;
                self.sorter.push(item)
            }
            Push::Held => self.hold(item),
            Push::Closed(closed) => {
                self.hold(item)?;
                self.end_run(&closed)
            }
        }
    }

    /// The records of the current run held in memory or in its file.
    #[cfg(test)]
    fn held(&self) -> usize {
        self.held.len() + self.keys.as_ref().map_or(0, RunKeys::waiting)
    }

    /// One record of a run that waits: in memory while the run is short,
    /// then in a file.
    fn hold(&mut self, item: SortItem) -> Result<()> {
        match &mut self.waiting {
            Some((path, out)) => {
                self.scratch.clear();
                item.encode(&mut self.scratch);
                out.write_all(&self.scratch)
                    .map_err(|source| Error::Output {
                        path: path.clone(),
                        source,
                    })?;
            }
            None => {
                self.held.push(item);
                if self.held.len() > HELD_RUN {
                    self.wait_in_file()?;
                }
            }
        }
        Ok(())
    }

    /// Move the held records of the run to a file.
    fn wait_in_file(&mut self) -> Result<()> {
        let (path, file) = self.dir.create_file("sort-vcf-run")?;
        let mut out = BufWriter::with_capacity(1 << 20, file);
        for item in self.held.drain(..) {
            self.scratch.clear();
            item.encode(&mut self.scratch);
            out.write_all(&self.scratch)
                .map_err(|source| Error::Output {
                    path: path.clone(),
                    source,
                })?;
        }
        self.waiting = Some((path, out));
        Ok(())
    }

    /// The run is whole: each record goes to the sort with its tie.
    fn end_run(&mut self, closed: &Closed) -> Result<()> {
        let Some((path, out)) = self.waiting.take() else {
            for (tie, mut item) in closed.ties().zip(self.held.drain(..)) {
                item.tie = tie;
                self.sorter.push(item)?;
            }
            return Ok(());
        };
        let read = |source| Error::Input {
            path: path.clone(),
            source,
        };
        out.into_inner().map_err(|e| read(e.into_error()))?;
        let mut input =
            BufReader::with_capacity(1 << 20, std::fs::File::open(&path).map_err(read)?);
        for tie in closed.ties() {
            let mut item = SortItem::decode(&mut input)
                .map_err(read)?
                .ok_or_else(|| read(std::io::ErrorKind::UnexpectedEof.into()))?;
            item.tie = tie;
            self.sorter.push(item)?;
        }
        drop(input);
        self.dir.remove(&path);
        Ok(())
    }

    /// The records pushed so far.
    pub(crate) fn count(&self) -> u64 {
        self.pushed
    }

    /// The failure Picard meets at the sort: a contig the header lacks
    /// once two records are compared.
    pub(crate) fn check(&self, index_bgzf: bool) -> Result<()> {
        let Some(contig) = &self.unknown else {
            return Ok(());
        };
        if self.pushed >= 2 {
            return Err(unknown_contig(contig));
        }
        if index_bgzf {
            return Err(unknown_contig_index(contig));
        }
        Ok(())
    }

    /// Every record in Picard's order.
    pub(crate) fn finish(mut self) -> Result<SortedItems<'d>> {
        if let Some(closed) = self.keys.as_mut().and_then(RunKeys::finish) {
            self.end_run(&closed)?;
        }
        self.sorter.finish()
    }
}

/// Run the tool.
pub fn sort(opts: &Options) -> Result<u64> {
    crate::gather_bam_files::check_readable(&opts.inputs)?;
    if let Some(dictionary) = &opts.sequence_dictionary {
        crate::gather_bam_files::check_readable(std::slice::from_ref(dictionary))?;
    }
    let format = VcfFormat::of(&opts.output)?;
    let vcf_options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let mut read: Vec<PathBuf> = opts.inputs.clone();
    read.extend(opts.sequence_dictionary.iter().cloned());
    registry::check_writable(
        vcf_options.files(&opts.output).iter().map(PathBuf::as_path),
        &read,
    )?;
    let external = opts
        .sequence_dictionary
        .as_deref()
        .map(read_dictionary)
        .transpose()?;
    let mut inputs = Vec::with_capacity(opts.inputs.len());
    for path in &opts.inputs {
        let mut lines = VcfLines::open(path)?;
        inputs.push((lines.take_header()?, path.clone()));
    }
    let headers = collect(inputs, external)?;
    let comparator = sort_checks(&headers, opts.records_in_ram)?;
    let dir = vcf::sort::temp_dir(&opts.tmp);
    let limit = usize::try_from(opts.records_in_ram)
        .unwrap_or(SORT_RECORDS)
        .min(SORT_RECORDS);
    let mut pushing = Pushing::new(
        VcfSorter::new(&dir, limit, opts.writer.threads),
        DirRef::Borrowed(&dir),
        comparator,
        opts.records_in_ram,
    );
    let mut line = String::new();
    let mut side = None;
    for (at, path) in opts.inputs.iter().enumerate() {
        let mut lines = VcfLines::open(path)?;
        let input = u16::try_from(at).unwrap_or(u16::MAX);
        while lines.next_line_with_side(&mut line, &mut side)? {
            pushing
                .push_with(input, &line, side.take())
                .map_err(|e| Error::Metric(format!("{}: {e}", path.display())))?;
        }
    }
    pushing.check(vcf_options.index && format == VcfFormat::Bgzf)?;
    let records = pushing.count();
    let mut encoding = Encoding::new(
        &headers,
        records,
        opts.records_in_ram,
        opts.stringency != Stringency::Strict,
    );
    let mut writer =
        VcfWriter::create_shared(&opts.output, Arc::clone(&headers.output), vcf_options)?;
    let mut text = String::new();
    for (n, item) in pushing.finish()?.enumerate() {
        let item = item?;
        encoding.encode(&item, &mut text).map_err(|message| {
            Error::Metric(format!(
                "{}: record {}: {message}",
                opts.output.display(),
                n + 1
            ))
        })?;
        writer.write_encoded_with(&text, encoding.side(&item))?;
    }
    writer.finish()?;
    Ok(records)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    sort(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput::NONE)
}

/// The options a transform of a chain leaves to its `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// Lines a [`SortTransform`] hands on per call of `finish`.
const FINISH_BATCH: usize = crate::stage::BATCH_RECORDS;

/// The tool as a transform of a variant stream (docs/chaining.md section
/// 34, stream `sorted`): the chain's one VCF sorted as the tool sorts one
/// `INPUT`, the lines held until the stream ends. The VCF is the chain's
/// `write` step's.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    if inv.all("INPUT").len() > 1 {
        return Err(Error::Usage(
            "SortVcf as a chain step sorts the chain's one VCF: several INPUTs are sorted \
             together by bammetrics sort-vcf on its own"
                .to_owned(),
        ));
    }
    let records_in_ram: i64 = inv.parse("MAX_RECORDS_IN_RAM", DEFAULT_RECORDS_IN_RAM)?;
    if records_in_ram <= 0 {
        return Err(Error::Usage(format!(
            "MAX_RECORDS_IN_RAM={records_in_ram}: expected 1 or more"
        )));
    }
    let lenient = inv.stringency()? != Stringency::Strict;
    let external = inv
        .get("SEQUENCE_DICTIONARY")
        .map(|path| read_dictionary(Path::new(path)))
        .transpose()?;
    let tmp: Vec<PathBuf> = inv.all("TMP_DIR").iter().map(PathBuf::from).collect();
    let threads = inv.threads.max(1);
    let source = inv.input.clone();
    Ok(Box::new(move |header: &mut Arc<VcfHeader>| {
        let headers = collect(vec![(Arc::clone(header), source)], external)?;
        let comparator = sort_checks(&headers, records_in_ram)?;
        let dir = Arc::new(vcf::sort::temp_dir(&tmp));
        let limit = usize::try_from(records_in_ram)
            .unwrap_or(SORT_RECORDS)
            .min(SORT_RECORDS);
        Ok(Box::new(SortTransform {
            pushing: Some(Pushing::new(
                VcfSorter::shared(Arc::clone(&dir), limit, threads),
                DirRef::Shared(Arc::clone(&dir)),
                comparator,
                records_in_ram,
            )),
            sorted: None,
            encoding: None,
            headers,
            records_in_ram,
            lenient,
            counters: Counters::default(),
            _dir: dir,
        }) as Box<dyn VariantTransform>)
    }))
}

/// The transform of [`variant_transform`].
struct SortTransform {
    /// `None` once the stream ended.
    pushing: Option<Pushing<'static>>,
    sorted: Option<SortedItems<'static>>,
    encoding: Option<Encoding>,
    headers: Headers,
    records_in_ram: i64,
    lenient: bool,
    counters: Counters,
    /// The directory of the sort's runs, removed when the step ends.
    _dir: Arc<TempDir>,
}

impl VariantTransform for SortTransform {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.headers.output))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        let Some(pushing) = &mut self.pushing else {
            return Err(Error::Metric(
                "the sort took a line after the stream ended".to_owned(),
            ));
        };
        for line in batch.drain(..) {
            self.counters.records_in += 1;
            pushing.push_with(0, &line.text, line.side)?;
        }
        Ok(())
    }

    fn finish(&mut self, out: &mut Vec<VcfLine>) -> Result<()> {
        if let Some(pushing) = self.pushing.take() {
            pushing.check(false)?;
            let records = pushing.count();
            self.encoding = Some(Encoding::new(
                &self.headers,
                records,
                self.records_in_ram,
                self.lenient,
            ));
            self.sorted = Some(pushing.finish()?);
        }
        let (Some(sorted), Some(encoding)) = (&mut self.sorted, &mut self.encoding) else {
            return Ok(());
        };
        while out.len() < FINISH_BATCH {
            let Some(item) = sorted.next() else {
                self.sorted = None;
                break;
            };
            let item = item?;
            let mut text = String::new();
            encoding.encode(&item, &mut text).map_err(|message| {
                Error::Metric(format!(
                    "record {}: {message}",
                    self.counters.records_out + 1
                ))
            })?;
            self.counters.records_out += 1;
            let side = if encoding.keeps_side() {
                item.side
            } else {
                None
            };
            out.push(VcfLine { text, side });
        }
        Ok(())
    }

    fn counters(&self) -> Counters {
        self.counters
    }
}

#[cfg(test)]
mod tests;
