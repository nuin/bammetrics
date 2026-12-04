//! Picard 3.5.0 `MergeVcfs`: the records of several sorted VCFs merged by
//! contig and start into one VCF.
//!
//! - `INPUT` is unrolled as `IOUtil.unrollPaths(INPUT, ".vcf", ".vcf.gz",
//!   ".vcf.bgz", ".bcf")` (a list of paths for any other name, `VCF_LIST`
//!   in the old spelling). All inputs are open at once, at most
//!   [`MAX_INPUTS`]; a BCF is refused until wave W20.
//! - Each input in turn is checked as Picard checks it: readable, header
//!   read, `##contig` lines (an input with none takes `SEQUENCE_DICTIONARY`,
//!   else the dictionary of the first input; with neither it fails), its
//!   contigs compatible with the first input's (same name at the same
//!   index; a subset passes), its sorted sample names equal to the first
//!   input's that has samples. The first input's `##contig` lines give
//!   the record order, whatever `SEQUENCE_DICTIONARY` says.
//! - The header is `smartMergeHeaders` of the inputs
//!   ([`crate::vcf::merge_header`]) with the sorted sample names; the first
//!   `COMMENT` is added to the first input's header as
//!   `##MergeVcfs.comment` when it has no such line.
//! - The records come from a `PriorityQueue` of the inputs
//!   ([`crate::vcf::merging::MergingLines`]): equal places in heap order,
//!   an input out of order failing when its record is handed out. Each
//!   record is read under its own input's header and written under the
//!   merged one.
//! - `CREATE_INDEX` (default true) writes a `.tbi` beside a block-compressed
//!   `OUTPUT` and an `.idx` beside a plain one, from `SEQUENCE_DICTIONARY`
//!   when given, else from the first input's dictionary.
//! - The output is written under a temporary name and renamed into place:
//!   a failed run leaves no new file and keeps an earlier `OUTPUT` (Picard
//!   leaves a partial file). An `OUTPUT` that is an input or a list is
//!   refused before the first read; Picard empties it.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::gather_vcfs::{EXTENSIONS, absolute, given_path};
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;
use crate::split_vcfs::{self, WriterOptions};
use crate::vcf::merge_header::smart_merge;
use crate::vcf::merging::MergingLines;
use crate::vcf::order::Comparator;
use crate::vcf::{self, Contig, SequenceRecord, VcfHeader, VcfLines};
use crate::vcf_writer::{self, VcfFormat, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "MergeVcfs",
    summary: "no rows; OUTPUT gets the records of every INPUT VCF merged by contig and start \
              under the merged header, the sample columns sorted by name; an input with no \
              ##contig lines takes SEQUENCE_DICTIONARY or the first input's.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "A sorted VCF to merge (.vcf, .vcf.gz or .vcf.bgz), or a text file of such paths, \
             one per line; repeat for each.",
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
        Opt::path(
            &["SEQUENCE_DICTIONARY", "D"],
            "The dictionary for an input with no ##contig lines and for the index: a .dict, a \
             SAM, BAM or CRAM header, or an interval list.",
        ),
        Opt::text(
            &["COMMENT", "CO"],
            "A ##MergeVcfs.comment line for the header; only the first is written, and none \
             when the first input has one. null clears.",
        )
        .repeated(),
        INDEX_OPTION,
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default), LENIENT or SILENT: read only for a SAM dictionary.",
        ),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

const INDEX_OPTION: Opt = Opt::bool(
    &["CREATE_INDEX"],
    "Write a .tbi beside a .vcf.gz OUTPUT and an .idx beside a plain one (default true).",
);

/// The header key `COMMENT` writes.
pub const COMMENT_KEY: &str = "MergeVcfs.comment";

/// The most inputs open at once: Picard holds one reader each.
pub const MAX_INPUTS: usize = 1_000;

const NO_DICTIONARY: &str = "A sequence dictionary must be available (either through the input \
                             file or by setting it explicitly).";

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    /// `INPUT` as given: paths, `file:` URIs or lists.
    pub inputs: Vec<String>,
    pub output: PathBuf,
    pub sequence_dictionary: Option<PathBuf>,
    pub comments: Vec<String>,
    pub stringency: Stringency,
    pub writer: WriterOptions,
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
            sequence_dictionary: inv.get("SEQUENCE_DICTIONARY").map(PathBuf::from),
            comments: registry::picard_list(Vec::new(), inv.all("COMMENT"), |c| Ok(c.to_owned()))?,
            stringency: inv.stringency()?,
            writer: WriterOptions::from_invocation(inv)?,
        })
    }
}

/// The records of `header`'s `##contig` lines, as `getSequenceDictionary`
/// makes them: a missing or unreadable length is 0.
fn records_of(header: &VcfHeader) -> Vec<SequenceRecord> {
    let assembly = |name: &str| {
        header
            .site()
            .contigs
            .iter()
            .find(|c| c.id == name)
            .and_then(|c| c.assembly.clone())
    };
    header
        .dictionary()
        .map(|contigs| {
            contigs
                .iter()
                .map(|c| SequenceRecord {
                    name: c.name.clone(),
                    length: c.length.and_then(|l| i32::try_from(l).ok()).unwrap_or(0),
                    assembly: assembly(&c.name),
                })
                .collect()
        })
        .unwrap_or_default()
}

/// `SamReaderFactory...getSequenceDictionary` of `SEQUENCE_DICTIONARY`.
fn read_dictionary(path: &Path, stringency: Stringency) -> Result<Vec<SequenceRecord>> {
    // The first read refuses a VCF and a repeated name as the other VCF
    // tools do; the second keeps the `AS` assembly.
    split_vcfs::read_sequence_dictionary(path)?;
    crate::update_vcf_sequence_dictionary::extract_dictionary(path, stringency, false)?
        .map(|sequences| crate::update_vcf_sequence_dictionary::sequence_records(&sequences))
        .ok_or_else(|| Error::Metric(NO_DICTIONARY.to_owned()))
}

/// The sorted sample names of `header` (`getSampleNamesInOrder`).
fn sorted_samples(header: &VcfHeader) -> Vec<String> {
    let mut names = header.samples().to_vec();
    names.sort_by(|a, b| vcf::java_compare(a, b));
    names
}

/// Open every input and check it, in Picard's order per input. Returns the
/// readers, the first input's comparator, the sample list and the
/// dictionary of the index.
struct Opened {
    lines: Vec<VcfLines>,
    comparator: Option<Comparator>,
    samples: Vec<String>,
    dictionary: Option<Vec<SequenceRecord>>,
}

fn open_all(inputs: &[PathBuf], opts: &Options) -> Result<Opened> {
    let mut dictionary = match &opts.sequence_dictionary {
        Some(path) => Some(read_dictionary(path, opts.stringency)?),
        None => None,
    };
    let mut opened = Opened {
        lines: Vec::with_capacity(inputs.len()),
        comparator: None,
        samples: Vec::new(),
        dictionary: None,
    };
    for (at, path) in inputs.iter().enumerate() {
        crate::gather_bam_files::check_readable(std::slice::from_ref(path))?;
        split_vcfs::refuse_bcf(path)?;
        let mut lines = VcfLines::open(path)?;
        if lines.header().dictionary().is_none() {
            let Some(records) = &dictionary else {
                return Err(Error::Metric(NO_DICTIONARY.to_owned()));
            };
            Arc::make_mut(lines.header_mut())
                .set_sequence_dictionary(records)
                .map_err(Error::Metric)?;
        }
        let header = lines.header();
        match &opened.comparator {
            None => {
                let comparator = Comparator::of_header(header);
                if comparator.is_empty() {
                    return Err(Error::Metric(
                        "One or more header lines must be in the header line collection."
                            .to_owned(),
                    ));
                }
                opened.comparator = Some(comparator);
            }
            Some(comparator) if !comparator.is_compatible(header) => {
                return Err(Error::Metric(format!(
                    "The contig entries in input path {} are not compatible with the others.",
                    absolute(path)
                )));
            }
            Some(_) => {}
        }
        let names = sorted_samples(header);
        if opened.samples.is_empty() {
            opened.samples = names;
        } else if opened.samples != names {
            return Err(Error::Metric(format!(
                "Input path {} has sample entries that don't match the other files.",
                absolute(path)
            )));
        }
        if dictionary.is_none() {
            dictionary = Some(records_of(header));
        }
        if at == 0 {
            let header = Arc::make_mut(lines.header_mut());
            for comment in &opts.comments {
                header.add_other_if_absent(COMMENT_KEY, comment);
            }
        }
        opened.lines.push(lines);
    }
    opened.dictionary = dictionary;
    Ok(opened)
}

/// Run the tool.
pub fn merge(opts: &Options) -> Result<()> {
    let given = opts
        .inputs
        .iter()
        .map(|input| given_path(input))
        .collect::<Result<Vec<_>>>()?;
    let (inputs, lists) = crate::gather_bam_files::unroll_with(&given, &EXTENSIONS)?;
    if inputs.len() > MAX_INPUTS {
        return Err(Error::Usage(format!(
            "INPUT: {} inputs, more than the {MAX_INPUTS} that are open at once",
            inputs.len()
        )));
    }
    let mut targets = vec![opts.output.clone()];
    if opts.writer.create_index && VcfFormat::of(&opts.output).is_ok() {
        targets.push(vcf_writer::index_path(&opts.output));
    }
    let read: Vec<PathBuf> = inputs.iter().chain(&lists).cloned().collect();
    registry::check_writable(targets.iter().map(PathBuf::as_path), &read)?;
    let opened = open_all(&inputs, opts)?;
    if opts.writer.create_index && opened.dictionary.is_none() {
        return Err(Error::Metric(format!(
            "Index creation failed. {NO_DICTIONARY}"
        )));
    }
    let options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let Opened {
        lines,
        comparator,
        samples,
        dictionary,
    } = opened;
    let Some(comparator) = comparator else {
        return Err(Error::Metric(
            "One or more CloseableIterators must be provided.".to_owned(),
        ));
    };
    let headers: Vec<&VcfHeader> = lines.iter().map(VcfLines::header).collect();
    let merged = smart_merge(&headers)?.into_header(samples)?;
    let index: Arc<vcf::Dictionary> = Arc::new(
        dictionary
            .unwrap_or_default()
            .iter()
            .map(|r| Contig {
                name: r.name.clone(),
                length: Some(i64::from(r.length)),
            })
            .collect(),
    );
    let mut writer =
        VcfWriter::create_indexed_by(&opts.output, Arc::new(merged), options, Some(index))?;
    let merging = MergingLines::new(lines, comparator)?;
    writer.read_inputs(&merging.headers().collect::<Vec<_>>());
    for item in merging {
        let (input, line) = item?;
        writer.write_line_from(input, &line)?;
    }
    writer.finish()?;
    Ok(())
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    merge(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput::NONE)
}

#[cfg(test)]
mod tests;
