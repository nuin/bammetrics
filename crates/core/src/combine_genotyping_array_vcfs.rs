//! Picard 3.5.0 `CombineGenotypingArrayVcfs`: the arrays VCFs of several
//! samples, one site list, combined into one VCF.
//!
//! - `INPUT` is unrolled as `IOUtil.unrollFiles(INPUT, ".vcf", ".vcf.gz",
//!   ".vcf.bgz", ".bcf")` ([`crate::gather_bam_files::unroll_with`]); a
//!   `file:` URI is a path only on a line of a list file, as `INPUT` is a
//!   `File`. A BCF is read by its magic.
//! - Each input is opened in turn: its header, then its sample names in
//!   sorted order (each name in one input only: `Input file ... contains a
//!   sample entry (...) that appears in another input file.`), then its
//!   first record, read ahead as htsjdk's iterator reads it. The output
//!   columns are each input's names sorted, input after input.
//! - The header is `smartMergeHeaders` of the input headers in input order
//!   ([`crate::vcf::merge_header::smart_merge`]; Picard iterates a
//!   `HashSet` of headers, whose order changes from one JVM run to the
//!   next) less the 37 sample-specific keys ([`SAMPLE_SPECIFIC`]).
//! - The records are read in lock step, one per input per round, and
//!   merged as [`crate::vcf::combine`] says. A round where some inputs are
//!   done and others are not fails: `Mismatch in number of variants among
//!   input VCFs`.
//! - The index is written whatever `CREATE_INDEX` says (htsjdk's builder
//!   keeps `INDEX_ON_THE_FLY` among its defaults): a `.tbi` beside a
//!   `.vcf.gz`, an `.idx` beside a plain `.vcf`, by the first input's
//!   `##contig` lines. Without them `CREATE_INDEX=true` fails, and so does
//!   a plain `OUTPUT`; a `.vcf.gz` with `CREATE_INDEX=false` gets the
//!   `.tbi` of no dictionary.
//! - The output is written under a temporary name and renamed into place:
//!   a failed run leaves no new file and keeps an earlier `OUTPUT` (Picard
//!   leaves a partial one). An `OUTPUT` or index that is an input or a list
//!   is refused before the first read.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::arrays::variant_calling::CONTROLS;
use crate::bcf::SideRecord;
use crate::error::{Error, Result};
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs::{self, WriterOptions};
use crate::vcf::combine::{Combiner, LineCheck};
use crate::vcf::{VcfHeader, VcfLines, java_compare};
use crate::vcf_writer::{self, VcfFormat, VcfOptions, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "CombineGenotypingArrayVcfs",
    summary: "no rows; OUTPUT gets the records of every INPUT arrays VCF combined site by site: \
              one sample list, the headers merged less the sample-specific lines, genotypes \
              pooled and AC, AF and AN counted anew.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "An arrays VCF to combine (.vcf, .vcf.gz or .vcf.bgz), or a text file of such paths, \
             one per line; every input holds the same sites in the same order.",
        )
        .repeated()
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed with a .tbi for a name ending in .gz, .bgz, \
             .gzip or .bgzf, else plain text with an .idx.",
        )
        .written()
        .required(),
        INDEX_OPTION,
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default) fails on an INFO, FILTER or FORMAT key the merged header lacks; \
             LENIENT or SILENT writes it as read.",
        ),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

const INDEX_OPTION: Opt = Opt::bool(
    &["CREATE_INDEX"],
    "Require ##contig lines in the first input (default true). The index is written either \
     way, as Picard writes it.",
);

/// The most inputs of one run (as `MergeSamFiles`): each is held open.
pub const MAX_INPUTS: usize = 1_000;

/// The keys of the 13 `InfiniumVcfFields` lines that describe one sample,
/// `fileDate`, then the 23 control lines ([`CONTROLS`]): Picard's
/// `sampleSpecificHeaders`.
const SAMPLE_KEYS: [&str; 14] = [
    "pipelineVersion",
    "analysisVersionNumber",
    "autocallDate",
    "autocallGender",
    "chipWellBarcode",
    "expectedGender",
    "fingerprintGender",
    "gtcCallRate",
    "imagingDate",
    "p95Green",
    "p95Red",
    "sampleAlias",
    "scannerName",
    "fileDate",
];

/// Every header key the merged header drops.
pub fn sample_specific() -> Vec<&'static str> {
    SAMPLE_KEYS.iter().chain(CONTROLS.iter()).copied().collect()
}

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    /// `INPUT` as given: paths or lists.
    pub inputs: Vec<String>,
    pub output: PathBuf,
    pub writer: WriterOptions,
    /// `VALIDATION_STRINGENCY` is not `STRICT`: a key the header lacks is
    /// written as read.
    pub allow_missing: bool,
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
            writer: WriterOptions::from_invocation(inv)?,
            allow_missing: inv.stringency()? != crate::sam_text::Stringency::Strict,
        })
    }
}

/// `File.getAbsolutePath`: joined to the current directory, not
/// normalised.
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

/// `INPUT` unrolled: the inputs in order, then the list files read. A
/// `file:` URI read from a list is the path it names (`IOUtil.getPath`);
/// one given as `INPUT` is a relative path, as a `File` holds it.
fn unroll(given: &[String]) -> Result<(Vec<PathBuf>, Vec<PathBuf>)> {
    let (inputs, lists) =
        crate::gather_bam_files::unroll_with(given, &crate::gather_vcfs::EXTENSIONS)?;
    let inputs = inputs
        .into_iter()
        .map(|path| {
            let text = path.to_string_lossy();
            let uri = text
                .get(..5)
                .is_some_and(|scheme| scheme.eq_ignore_ascii_case("file:"));
            if uri && !given.iter().any(|g| *g == text) {
                crate::make_vcf_sample_name_map::input_path(&text)
            } else {
                Ok(path)
            }
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((inputs, lists))
}

/// One input being read: its lines, how a record is read, and the record
/// read ahead.
struct Source {
    lines: VcfLines,
    reading: LineCheck,
    /// The record read ahead and its side record when the input is a BCF.
    ahead: Option<(String, Option<Arc<SideRecord>>)>,
}

impl Source {
    /// Read the next record line ahead, as htsjdk's iterator parses the
    /// record after the one it hands out.
    fn advance(&mut self) -> Result<()> {
        let mut line = String::new();
        let mut side = None;
        while self.lines.next_line_with_side(&mut line, &mut side)? {
            let record = self.reading.check(&line).map_err(|message| {
                Error::Metric(format!(
                    "{}: line {} of the records: {message}",
                    self.lines.path().display(),
                    self.lines.lines()
                ))
            })?;
            if record {
                self.ahead = Some((line, side));
                return Ok(());
            }
        }
        self.ahead = None;
        Ok(())
    }
}

/// Run the tool: the records written.
pub fn combine(opts: &Options) -> Result<u64> {
    let (inputs, lists) = unroll(&opts.inputs)?;
    if inputs.is_empty() {
        return Err(Error::Usage(
            "INPUT: the lists name no VCF to combine".to_owned(),
        ));
    }
    if inputs.len() > MAX_INPUTS {
        return Err(Error::Usage(format!(
            "INPUT: {} VCFs; at most {MAX_INPUTS} are combined in one run",
            inputs.len()
        )));
    }
    crate::gather_bam_files::check_readable(&inputs)?;
    let format = VcfFormat::of(&opts.output)?;
    let targets = [opts.output.clone(), vcf_writer::index_path(&opts.output)];
    let read: Vec<PathBuf> = inputs.iter().chain(&lists).cloned().collect();
    registry::check_writable(targets.iter().map(PathBuf::as_path), &read)?;

    // Each input in turn: header, samples, first record.
    let mut sources: Vec<Source> = Vec::with_capacity(inputs.len());
    let mut headers: Vec<Arc<VcfHeader>> = Vec::with_capacity(inputs.len());
    let mut seen = std::collections::HashSet::new();
    let mut samples: Vec<String> = Vec::new();
    for path in &inputs {
        let lines = VcfLines::open(path)?;
        let header = lines.shared_header();
        if headers.is_empty() {
            header
                .check_contig_names()
                .map_err(|message| Error::Metric(format!("{}: {message}", path.display())))?;
        }
        let mut names = header.samples().to_vec();
        names.sort_by(|a, b| java_compare(a, b));
        for name in names {
            if !seen.insert(name.clone()) {
                return Err(Error::Metric(format!(
                    "Input file {} contains a sample entry ({name}) that appears in another \
                     input file.",
                    absolute(path)
                )));
            }
            samples.push(name);
        }
        let mut source = Source {
            reading: LineCheck::new(&header),
            lines,
            ahead: None,
        };
        headers.push(header);
        source.advance()?;
        sources.push(source);
    }

    let dictionary = headers[0].dictionary().cloned().map(Arc::new);
    if opts.writer.create_index && dictionary.is_none() {
        return Err(Error::Metric(format!(
            "{}: A sequence dictionary must be available (either through the input file or by \
             setting it explicitly) when creating indexed output.",
            inputs[0].display()
        )));
    }
    if format == VcfFormat::Plain && dictionary.is_none() {
        return Err(vcf_writer::no_reference_dictionary(&opts.output));
    }
    let refs: Vec<&VcfHeader> = headers.iter().map(Arc::as_ref).collect();
    let mut merged = crate::vcf::merge_header::smart_merge(&refs)?;
    merged.remove_keys(&sample_specific());
    let output = Arc::new(merged.into_header(samples)?);
    let options = VcfOptions {
        compression_level: opts.writer.compression_level,
        threads: opts.writer.threads,
        index: true,
        md5: false,
    };
    let no_dictionary = dictionary.is_none();
    let mut writer =
        VcfWriter::create_indexed_by(&opts.output, Arc::clone(&output), options, dictionary)?;
    if no_dictionary {
        writer.index_without_dictionary();
    }
    let first_samples = headers[0].samples().len();
    let bcf = format == VcfFormat::Bcf;
    let combiner = Combiner::new(&headers, output, opts.allow_missing);
    let mut round: Vec<(String, Option<Arc<SideRecord>>)> = Vec::with_capacity(sources.len());
    let mut encoded = String::new();
    loop {
        round.clear();
        let mut closed = 0;
        for source in &mut sources {
            match source.ahead.take() {
                Some(line) => {
                    source.advance()?;
                    round.push(line);
                }
                None => closed += 1,
            }
        }
        if closed > 0 {
            if closed != sources.len() {
                return Err(Error::Metric(
                    "Mismatch in number of variants among input VCFs".to_owned(),
                ));
            }
            break;
        }
        let lines: Vec<&str> = round.iter().map(|(line, _)| line.as_str()).collect();
        let sides: Vec<Option<&SideRecord>> =
            round.iter().map(|(_, side)| side.as_deref()).collect();
        encoded.clear();
        let side = combiner
            .merge_with(&lines, &sides, &mut encoded)
            .map_err(|message| {
                Error::Metric(format!("record {}: {message}", writer.records() + 1))
            })?;
        if bcf {
            unshared_allele(&encoded, first_samples).map_or(Ok(()), |allele| {
                Err(Error::Metric(format!(
                    "java.lang.IllegalStateException: BUG: Couldn't find allele offset for \
                     allele {allele}"
                )))
            })?;
        }
        writer.write_encoded_with(&encoded, Some(&side))?;
    }
    let records = writer.records();
    writer.finish()?;
    Ok(records)
}

/// The allele htsjdk's `BCF2FieldWriter.GTWriter` cannot place in the
/// combined record `line`, as `Allele.toString` prints it (`*` after a
/// reference), else `None`. With at most two alleles it compares a
/// genotype's allele with the record's by identity: the record's alleles
/// are the first input's, so a genotype of a later input (a column after
/// the first `first_samples`) that holds an allele of more than one base,
/// which `Allele.create` does not share, is found nowhere. Single bases
/// are shared constants; with three alleles or more a map by value is used.
fn unshared_allele(line: &str, first_samples: usize) -> Option<String> {
    let fields: Vec<&str> = line.split('\t').collect();
    let (reference, alternates) = (fields.get(3)?, fields.get(4)?);
    let mut alleles = vec![*reference];
    if *alternates != "." {
        alleles.extend(alternates.split(','));
    }
    if alleles.len() > 2 || !fields.get(8)?.starts_with("GT") {
        return None;
    }
    fields.iter().skip(9 + first_samples).find_map(|column| {
        let gt = column.split(':').next().unwrap_or(".");
        gt.split(['/', '|']).find_map(|index| {
            let at: usize = index.parse().ok()?;
            let bases = alleles.get(at)?;
            (bases.len() > 1).then(|| {
                if at == 0 {
                    format!("{bases}*")
                } else {
                    (*bases).to_owned()
                }
            })
        })
    })
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    combine(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput::NONE)
}

#[cfg(test)]
mod tests;
