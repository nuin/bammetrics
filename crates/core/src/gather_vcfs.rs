//! Picard 3.5.0 `GatherVcfs`: the records of several VCFs, in the order
//! given (or by their first records with `REORDER_INPUT_BY_FIRST_VARIANT`),
//! in one VCF.
//!
//! - `INPUT` is unrolled as `IOUtil.unrollPaths(INPUT, ".vcf", ".vcf.gz",
//!   ".vcf.bgz", ".bcf")`: a name ending in one of the four is an input,
//!   any other path a list of paths ([`crate::gather_bam_files::unroll_with`]).
//!   A `file:` URI names the path it holds. A BCF is refused until wave W20.
//! - Before anything is written, every input is checked as
//!   `assertSameSamplesAndValidOrdering` checks it, in the gather order: its
//!   `##contig` lines against the first input's (`assertSameDictionary`:
//!   names in order, lengths equal unless either is 0 or absent), its
//!   sample columns against the first's as a list, and its first record
//!   after the first record of the last input that has one (contig by the
//!   first input's `##contig` order, then position). An input without
//!   `##contig` lines fails: with `CREATE_INDEX` (default true) with
//!   Picard's sentence, without it as Picard's `NullPointerException` does.
//! - When every input name and the `OUTPUT` name are block-compressed names
//!   (`.gz`, `.gzip`, `.bgz`, `.bgzf` in any case), the BGZF blocks are
//!   copied ([`crate::bgzf_copy::copy_vcf`]): the first input whole, each
//!   later one from its first data byte, one end-of-file block at the end.
//!   No record is read, no overlap is checked, `COMMENT` is not written and
//!   no index is made (Picard's warning, unless `QUIET`). The block
//!   deflated again per later input holds zlib-rs bytes, which inflate to
//!   Picard's.
//! - Otherwise each record is read under its own input's header and written
//!   under the first's ([`crate::vcf_writer::VcfWriter::read_by`]) as
//!   htsjdk's `VCFWriter` writes it, the first `COMMENT` added as
//!   `##GatherVcfs.comment` when the first header has none. The first
//!   record of each input must come after the last record of the input
//!   before. `CREATE_INDEX` writes the `.tbi` of a `.vcf.gz` and the `.idx`
//!   of a plain `.vcf`.
//! - The output is written under a temporary name and renamed into place:
//!   a failed run leaves no new file and keeps an earlier `OUTPUT` (Picard
//!   deletes it on most failures). An `OUTPUT` that is an input is refused
//!   before the first read; Picard empties it.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::bgzf_copy;
use crate::cleanup::AtomicFile;
use crate::error::{Error, Result};
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs::{self, WriterOptions};
use crate::vcf::{self, VcfHeader, VcfLines};
use crate::vcf_writer::{self, VcfFormat, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "GatherVcfs",
    summary: "no rows; OUTPUT gets the records of every INPUT VCF in the order given under the \
              header of the first, after checking their dictionaries, samples and first \
              records; BGZF inputs into a .vcf.gz OUTPUT are block copied as Picard copies \
              them.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "A VCF to gather (.vcf, .vcf.gz or .vcf.bgz), or a text file of such paths, one \
             per line; repeat in the order to gather.",
        )
        .repeated()
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed for a name ending in .gz, .bgz, .gzip or \
             .bgzf, else plain text.",
        )
        .written()
        .required(),
        Opt::text(
            &["COMMENT", "CO"],
            "A ##GatherVcfs.comment line for the header; only the first is written, and none \
             when the first input has one or the blocks are copied. null clears.",
        )
        .repeated(),
        Opt::bool(
            &["REORDER_INPUT_BY_FIRST_VARIANT", "RI"],
            "Gather the inputs in the order of their first records, those with none last \
             (default false).",
        ),
        INDEX_OPTION,
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        registry::STRINGENCY_NO_RECORDS,
    ],
    run: run_tool,
    collector: None,
    status: None,
};

const INDEX_OPTION: Opt = Opt::bool(
    &["CREATE_INDEX"],
    "Write a .tbi beside a .vcf.gz OUTPUT and an .idx beside a plain one when the records are \
     written again (default true); a block copy writes none.",
);

/// The input names `IOUtil.unrollPaths` keeps as they are.
pub const EXTENSIONS: [&str; 4] = [".vcf", ".vcf.gz", ".vcf.bgz", ".bcf"];

/// The header key `COMMENT` writes.
pub const COMMENT_KEY: &str = "GatherVcfs.comment";

/// htsjdk's `AbstractFeatureReader.hasBlockCompressedExtension`: the name
/// ends in `.gz`, `.gzip`, `.bgz` or `.bgzf`, in any case.
pub fn block_compressed_name(path: &Path) -> bool {
    let name = path.to_string_lossy().to_ascii_lowercase();
    [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|suffix| name.ends_with(suffix))
}

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    /// `INPUT` as given: paths, `file:` URIs or lists.
    pub inputs: Vec<String>,
    pub output: PathBuf,
    pub comments: Vec<String>,
    pub reorder: bool,
    pub writer: WriterOptions,
    pub quiet: bool,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let output = inv
            .get("OUTPUT")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
        Ok(Self {
            inputs: inv.all("INPUT").to_vec(),
            output,
            comments: registry::picard_list(Vec::new(), inv.all("COMMENT"), |c| Ok(c.to_owned()))?,
            reorder: inv.flag("REORDER_INPUT_BY_FIRST_VARIANT", false)?,
            writer: WriterOptions::from_invocation(inv)?,
            quiet: inv.quiet,
        })
    }
}

/// The path of one `INPUT` value: a `file:` URI is the path it names,
/// anything else the text as given (`HtsPath`).
fn given_path(input: &str) -> Result<String> {
    if input
        .get(..5)
        .is_some_and(|scheme| scheme.eq_ignore_ascii_case("file:"))
    {
        let path = crate::make_vcf_sample_name_map::input_path(input)?;
        return Ok(path.to_string_lossy().into_owned());
    }
    Ok(input.to_owned())
}

/// A path as `Path.toAbsolutePath` prints it: joined to the current
/// directory, not normalised.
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

/// A record's place: its contig and start.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Place {
    pub contig: String,
    pub start: i64,
}

impl Place {
    /// The `CHROM` and `POS` of a record line, `None` for a line the codec
    /// skips (a `#` line or an empty one).
    pub fn of(line: &str) -> std::result::Result<Option<Self>, String> {
        if line.is_empty() || line.starts_with('#') {
            return Ok(None);
        }
        let mut fields = line.splitn(3, '\t');
        let contig = fields.next().unwrap_or_default();
        let pos = fields.next().unwrap_or_default();
        let start = pos
            .parse::<i64>()
            .map_err(|_| format!("a record whose POS is not a number: {pos:?}"))?;
        Ok(Some(Self {
            contig: contig.to_owned(),
            start,
        }))
    }
}

impl std::fmt::Display for Place {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}:{}", self.contig, self.start)
    }
}

/// htsjdk's `VariantContextComparator` over the first input's `##contig`
/// lines: contig by line order, then start. A contig the lines lack is
/// Picard's `NullPointerException`.
pub struct Comparator {
    order: HashMap<String, usize>,
}

impl Comparator {
    pub fn new(dictionary: &vcf::Dictionary) -> Self {
        let mut order = HashMap::with_capacity(dictionary.len());
        for (at, contig) in dictionary.iter().enumerate() {
            order.entry(contig.name.clone()).or_insert(at);
        }
        Self { order }
    }

    fn index(&self, contig: &str) -> Result<usize> {
        self.order.get(contig).copied().ok_or_else(|| {
            Error::Metric(format!(
                "a record on {contig}, a contig the ##contig lines of the first input lack \
                 (Picard fails with a NullPointerException comparing it)"
            ))
        })
    }

    pub fn compare(&self, a: &Place, b: &Place) -> Result<Ordering> {
        Ok(self
            .index(&a.contig)?
            .cmp(&self.index(&b.contig)?)
            .then(a.start.cmp(&b.start)))
    }
}

/// What the checks read of one input: its header's dictionary and samples
/// (compared with the first input's as read) and its first record.
struct Probe {
    path: PathBuf,
    first: Option<Place>,
    /// The dictionary or sample failure Picard meets at this input.
    problem: Option<Error>,
}

/// `SAMSequenceRecord.toString` of a `##contig` entry.
fn sequence_record(contig: &vcf::Contig, at: usize) -> String {
    format!(
        "SAMSequenceRecord(name={},length={},dict_index={at},assembly=null,alternate_names=[])",
        contig.name,
        contig.length.unwrap_or(0)
    )
}

/// `SAMSequenceDictionary.assertSameDictionary` of `first` against
/// `other`: the same count, and at each place the same name and length,
/// a length of 0 (or none) matching any.
fn same_dictionary(first: &vcf::Dictionary, other: &vcf::Dictionary, path: &Path) -> Result<()> {
    for (at, expected) in first.iter().enumerate() {
        let Some(found) = other.get(at) else {
            return Err(Error::Metric(format!(
                "SAM dictionaries are not the same: {} is present in only one dictionary \
                 ({} lacks it)",
                sequence_record(expected, at),
                path.display()
            )));
        };
        let lengths = match (expected.length.unwrap_or(0), found.length.unwrap_or(0)) {
            (0, _) | (_, 0) => true,
            (a, b) => a == b,
        };
        if expected.name != found.name || !lengths {
            return Err(Error::Metric(format!(
                "SAM dictionaries are not the same: {} was found when {} was expected.",
                sequence_record(found, at),
                sequence_record(expected, at)
            )));
        }
    }
    if let Some(extra) = other.get(first.len()) {
        return Err(Error::Metric(format!(
            "SAM dictionaries are not the same: {} is present in only one dictionary \
             ({} adds it)",
            sequence_record(extra, first.len()),
            path.display()
        )));
    }
    Ok(())
}

/// The names of `names` that `others` lacks, as a `TreeSet` prints them.
fn unique(names: &[String], others: &[String]) -> String {
    let mut left: Vec<&str> = names
        .iter()
        .filter(|n| !others.contains(n))
        .map(String::as_str)
        .collect();
    left.sort_by(|a, b| vcf::java_compare(a, b));
    left.dedup();
    format!("[{}]", left.join(", "))
}

/// The first record line of `lines`.
fn first_record(lines: &mut VcfLines) -> Result<Option<Place>> {
    let mut line = String::new();
    while lines.next_line(&mut line)? {
        let place = Place::of(&line)
            .map_err(|message| Error::Metric(format!("{}: {message}", lines.path().display())))?;
        if place.is_some() {
            return Ok(place);
        }
    }
    Ok(None)
}

/// Read every input's header and first record, and the first input's
/// dictionary.
fn probe(inputs: &[PathBuf], create_index: bool) -> Result<(vcf::Dictionary, Vec<Probe>)> {
    let mut lines = VcfLines::open(&inputs[0])?;
    let Some(dictionary) = lines.header().dictionary().cloned() else {
        return Err(if create_index {
            Error::Metric(format!(
                "{}: In order to index the resulting VCF input VCFs must contain ##contig lines.",
                inputs[0].display()
            ))
        } else {
            Error::Metric(format!(
                "{}: the first input has no ##contig lines, by which records are ordered \
                 (Picard fails with a NullPointerException)",
                inputs[0].display()
            ))
        });
    };
    let samples = lines.header().samples().to_vec();
    let mut probes = vec![Probe {
        path: inputs[0].clone(),
        first: first_record(&mut lines)?,
        problem: None,
    }];
    drop(lines);
    for path in &inputs[1..] {
        let mut lines = VcfLines::open(path)?;
        let header = lines.header();
        let problem = match header.dictionary() {
            None => Some(Error::Metric(format!(
                "{}: no ##contig lines to compare with the first input's (Picard fails with a \
                 NullPointerException)",
                path.display()
            ))),
            Some(other) => same_dictionary(&dictionary, other, path).err(),
        }
        .or_else(|| {
            (header.samples() != samples.as_slice()).then(|| {
                Error::Metric(format!(
                    "VCFs do not have identical sample lists. Samples unique to first file: {}. \
                     Samples unique to {}: {}.",
                    unique(&samples, header.samples()),
                    absolute(path),
                    unique(header.samples(), &samples)
                ))
            })
        });
        probes.push(Probe {
            path: path.clone(),
            first: first_record(&mut lines)?,
            problem,
        });
    }
    Ok((dictionary, probes))
}

/// `REORDER_INPUT_BY_FIRST_VARIANT`: a stable sort by first record, the
/// inputs without one last. With fewer than two first records no two are
/// compared, so a contig the dictionary lacks is not met here.
fn reorder(probes: Vec<Probe>, comparator: &Comparator) -> Result<Vec<Probe>> {
    let placed = probes.iter().filter(|p| p.first.is_some()).count();
    let mut keyed = Vec::with_capacity(probes.len());
    for probe in probes {
        let key = match &probe.first {
            Some(place) if placed >= 2 => Some((comparator.index(&place.contig)?, place.start)),
            Some(_) => Some((0, 0)),
            None => None,
        };
        keyed.push((key, probe));
    }
    keyed.sort_by(|(a, _), (b, _)| match (a, b) {
        (Some(x), Some(y)) => x.cmp(y),
        (Some(_), None) => Ordering::Less,
        (None, Some(_)) => Ordering::Greater,
        (None, None) => Ordering::Equal,
    });
    Ok(keyed.into_iter().map(|(_, probe)| probe).collect())
}

/// The checks in the gather order: each input's dictionary and samples,
/// then its first record after the last first record seen.
fn check(probes: &mut [Probe], comparator: &Comparator) -> Result<()> {
    let mut last: Option<(&Place, &Path)> = None;
    for probe in probes.iter_mut() {
        if let Some(problem) = probe.problem.take() {
            return Err(problem);
        }
        let Some(place) = &probe.first else {
            continue;
        };
        if let Some((before, file)) = last
            && comparator.compare(before, place)? != Ordering::Less
        {
            return Err(Error::Metric(format!(
                "First record in file {} is not after first record in previous file {}",
                absolute(&probe.path),
                absolute(file)
            )));
        }
        last = Some((place, &probe.path));
    }
    Ok(())
}

/// `gatherWithBlockCopying`: every input's end checked, then the copy.
fn gather_blocks(paths: &[PathBuf], opts: &Options) -> Result<()> {
    if opts.writer.create_index && !opts.quiet {
        crate::note!(
            "bammetrics GatherVcfs: Index creation not currently supported when gathering \
             block compressed VCFs."
        );
    }
    for path in paths {
        bgzf_copy::check_vcf_end(path)?;
    }
    let output = |source| Error::Output {
        path: opts.output.clone(),
        source,
    };
    let naming = |e| match e {
        Error::Record(source) => output(source),
        other => other,
    };
    let file = AtomicFile::new(&opts.output);
    let mut out = bgzf_copy::writer(file.create().map_err(output)?);
    for (at, path) in paths.iter().enumerate() {
        bgzf_copy::copy_vcf(&mut out, path, at == 0, opts.writer.compression_level)
            .map_err(naming)?;
    }
    out.write_all(&bgzf_copy::EOF_BLOCK).map_err(output)?;
    drop(out.into_inner().map_err(|e| output(e.into_error()))?);
    file.commit().map_err(output)
}

/// `gatherConventionally`: the first input's header with `COMMENT`, then
/// every record of every input, the first record of each after the last
/// record of the input before.
fn gather_records(
    paths: &[PathBuf],
    dictionary: vcf::Dictionary,
    comparator: &Comparator,
    opts: &Options,
) -> Result<()> {
    let mut lines = VcfLines::open(&paths[0])?;
    let mut header = lines.take_header()?;
    {
        let header: &mut VcfHeader = Arc::make_mut(&mut header);
        for comment in &opts.comments {
            header.add_other_if_absent(COMMENT_KEY, comment);
        }
    }
    let options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let mut writer =
        VcfWriter::create_indexed_by(&opts.output, header, options, Some(Arc::new(dictionary)))?;
    let mut last: Option<Place> = None;
    let mut last_file = paths[0].clone();
    let (mut line, mut previous) = (String::new(), String::new());
    for (at, path) in paths.iter().enumerate() {
        if at > 0 {
            lines = VcfLines::open(path)?;
        }
        if at > 0 {
            // The first input's records are read by the header the writer
            // holds, the first input's with `COMMENT`.
            writer.read_by(lines.header());
        }
        let mut first = true;
        let mut held = false;
        while lines.next_line(&mut line)? {
            let record = !line.is_empty() && !line.starts_with('#');
            if record
                && first
                && let Some(place) = place_of(&line, path)?
            {
                first = false;
                if let Some(before) = &last
                    && comparator.compare(&place, before)? != Ordering::Greater
                {
                    return Err(Error::Metric(format!(
                        "First variant in file {} is at {place} but last variant in earlier \
                         file {} is at {before}",
                        absolute(path),
                        absolute(&last_file)
                    )));
                }
            }
            writer.write_line(&line)?;
            if record {
                std::mem::swap(&mut line, &mut previous);
                held = true;
            }
        }
        if held && let Some(place) = place_of(&previous, path)? {
            last = Some(place);
        }
        last_file = path.clone();
    }
    writer.finish()?;
    Ok(())
}

fn place_of(line: &str, path: &Path) -> Result<Option<Place>> {
    Place::of(line).map_err(|message| Error::Metric(format!("{}: {message}", path.display())))
}

/// Run the tool.
pub fn gather(opts: &Options) -> Result<()> {
    let given = opts
        .inputs
        .iter()
        .map(|input| given_path(input))
        .collect::<Result<Vec<_>>>()?;
    let (inputs, lists) = crate::gather_bam_files::unroll_with(&given, &EXTENSIONS)?;
    if inputs.is_empty() {
        return Err(Error::Usage(
            "INPUT: the lists name no VCF to gather".to_owned(),
        ));
    }
    for input in &inputs {
        split_vcfs::refuse_bcf(input)?;
    }
    crate::gather_bam_files::check_readable(&inputs)?;
    let blocks =
        inputs.iter().all(|p| block_compressed_name(p)) && block_compressed_name(&opts.output);
    let mut targets = vec![opts.output.clone()];
    if !blocks {
        VcfFormat::of(&opts.output)?;
        if opts.writer.create_index {
            targets.push(vcf_writer::index_path(&opts.output));
        }
    }
    let read: Vec<PathBuf> = inputs.iter().chain(&lists).cloned().collect();
    registry::check_writable(targets.iter().map(PathBuf::as_path), &read)?;
    let (dictionary, mut probes) = probe(&inputs, opts.writer.create_index)?;
    let comparator = Comparator::new(&dictionary);
    if opts.reorder {
        probes = reorder(probes, &comparator)?;
    }
    check(&mut probes, &comparator)?;
    let paths: Vec<PathBuf> = probes.into_iter().map(|p| p.path).collect();
    if blocks {
        gather_blocks(&paths, opts)
    } else {
        gather_records(&paths, dictionary, &comparator, opts)
    }
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    gather(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput::NONE)
}

#[cfg(test)]
mod tests;
