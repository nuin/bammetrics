//! Picard 3.5.0 `FilterVcf`: every record of a VCF kept, its `FILTER`
//! replaced by the site filters and its genotypes rewritten with their
//! genotype filters ([`crate::vcf::filter_record`]), written as htsjdk's
//! `VCFWriter` writes them ([`crate::vcf_writer`]).
//!
//! - The header gains `##FILTER` lines `AllGtsFiltered`, `AlleleBalance`,
//!   `StrandBias` and `LowQD` and `##FORMAT` `FT`, each only when no line
//!   of its kind holds its `ID`, even at the default thresholds.
//! - A plain `.vcf` `OUTPUT` needs the input's `##contig` lines, whatever
//!   `CREATE_INDEX` says, and checks their names; its `.idx` takes them as
//!   the dictionary. A `.vcf.gz` needs none: its `.tbi` lists the record
//!   contigs in file order, each of length 0, as Picard's writer, given no
//!   dictionary for such a name, writes it.
//! - A VCF 4.3 header fails before the first record (`Writing VCF version
//!   VCF4_3 is not implemented`).
//! - `JAVASCRIPT_FILE` (`JS`) is an unknown option: no JavaScript filter
//!   is run (docs/07 decision D16, question Q6).
//! - `OUTPUT` and its index are renamed into place after the last record;
//!   a failed run leaves none of them.

use std::path::PathBuf;
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs::{self, WriterOptions};
use crate::stage::Counters;
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::vcf::VcfHeader;
use crate::vcf::VcfLines;
use crate::vcf::filter_record::{self, RecordFilter, Thresholds};
use crate::vcf_writer::{VcfFormat, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "FilterVcf",
    summary: "writes OUTPUT: every record of the VCF with its FILTER set from the allele \
              balance, strand bias and QD filters and its genotypes filtered by GQ and DP \
              (FT). Returns one row: the records written.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF to read (plain, gzip or BGZF by its first bytes).",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed with a .tbi for a name ending in .gz, else \
             plain text with an .idx (a plain name needs the input's ##contig lines).",
        )
        .written()
        .required(),
        Opt::float(
            &["MIN_AB"],
            "A het allele balance under this filters the site AlleleBalance (default 0).",
        ),
        Opt::int(
            &["MIN_DP"],
            "A genotype with DP under this, or none, is filtered LowDP (default 0).",
        ),
        Opt::int(
            &["MIN_GQ"],
            "A genotype with GQ under this, or none, is filtered LowGQ (default 0).",
        ),
        Opt::float(
            &["MAX_FS"],
            "An FS over this filters the site StrandBias (default 1.7976931348623157E308).",
        ),
        Opt::float(
            &["MIN_QD"],
            "A QD of at least 0 and under this filters the site LowQD (default 0).",
        ),
        Opt::rejected(&["JAVASCRIPT_FILE", "JS"]),
        split_vcfs::INDEX_OPTION,
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
        Opt::text(
            &["VALIDATION_STRINGENCY"],
            "STRICT (default) fails on an INFO, FILTER or FORMAT key the header lacks; LENIENT \
             or SILENT writes it as read.",
        ),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The columns of the one row the tool returns.
pub const COLUMNS: [&str; 1] = ["records"];

/// Every option the tool takes.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub thresholds: Thresholds,
    pub writer: WriterOptions,
    /// `VALIDATION_STRINGENCY` is not `STRICT`: a key the header lacks is
    /// written as read.
    pub allow_missing: bool,
}

/// The thresholds, numbers read with Java's grammar as Picard reads them.
fn thresholds(inv: &Invocation) -> Result<Thresholds> {
    let d = Thresholds::default();
    let double = |name: &str, default: f64| -> Result<f64> {
        inv.get(name).map_or(Ok(default), |text| {
            crate::java::parse_double(text).map_err(|e| Error::Usage(format!("{name}={text}: {e}")))
        })
    };
    let int = |name: &str, default: i32| -> Result<i32> {
        inv.get(name).map_or(Ok(default), |text| {
            crate::java::parse_integer(text, 32)
                .map(|n| n as i32)
                .map_err(|e| Error::Usage(format!("{name}={text}: {e}")))
        })
    };
    Ok(Thresholds {
        min_ab: double("MIN_AB", d.min_ab)?,
        min_dp: int("MIN_DP", d.min_dp)?,
        min_gq: int("MIN_GQ", d.min_gq)?,
        max_fs: double("MAX_FS", d.max_fs)?,
        min_qd: double("MIN_QD", d.min_qd)?,
    })
}

/// `Options.ALLOW_MISSING_FIELDS_IN_HEADER`, set by Picard's
/// `CommandLineProgram` when `VALIDATION_STRINGENCY` is not `STRICT`.
fn allow_missing(inv: &Invocation) -> Result<bool> {
    Ok(inv.stringency()? != crate::sam_text::Stringency::Strict)
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let output = inv
            .get("OUTPUT")
            .map(PathBuf::from)
            .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?;
        Ok(Self {
            input: inv.input.clone(),
            output,
            thresholds: thresholds(inv)?,
            writer: WriterOptions::from_invocation(inv)?,
            allow_missing: allow_missing(inv)?,
        })
    }
}

/// `FilterVcf`'s refusal of a plain `OUTPUT` under a header with no
/// `##contig` line.
fn no_sequence_dictionary(input: &std::path::Path) -> Error {
    Error::Metric(format!(
        "{}: The input vcf must have a sequence dictionary in order to create indexed vcf or \
         bcfs.",
        input.display()
    ))
}

/// htsjdk 5.0.0's `VCFWriter.writeHeader` of a header it cannot write.
fn refuse_version(header: &VcfHeader) -> Result<()> {
    if header.minor() >= 3 {
        return Err(Error::Metric(format!(
            "Writing VCF version VCF4_{} is not implemented",
            header.minor()
        )));
    }
    Ok(())
}

/// Add the tool's header lines to `header`, the first line of an `ID`
/// winning.
fn add_lines(header: &mut Arc<VcfHeader>) {
    let header = Arc::make_mut(header);
    for line in filter_record::header_lines() {
        header.add_if_absent(line);
    }
}

/// Run the tool: the records written.
pub fn filter_vcf(opts: &Options) -> Result<u64> {
    split_vcfs::must_exist(&opts.input)?;
    let options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let files = options.files(&opts.output);
    registry::check_writable(
        files.iter().map(PathBuf::as_path),
        std::slice::from_ref(&opts.input),
    )?;
    let mut lines = VcfLines::open(&opts.input)?;
    let plain = VcfFormat::of(&opts.output)? == VcfFormat::Plain;
    if plain {
        if lines.header().dictionary().is_none() {
            return Err(no_sequence_dictionary(&opts.input));
        }
        lines
            .header()
            .check_contig_names()
            .map_err(|message| Error::Metric(format!("{}: {message}", opts.input.display())))?;
    }
    refuse_version(lines.header())?;
    add_lines(lines.header_mut());
    let header = Arc::clone(lines.header_mut());
    let mut filter = RecordFilter::new(&header, opts.thresholds);
    filter.allow_missing_fields(opts.allow_missing);
    let mut writer = VcfWriter::create_shared(&opts.output, Arc::clone(&header), options)?;
    if !plain {
        writer.index_without_dictionary();
    }
    let mut line = String::new();
    let mut edited = String::new();
    let mut read = 0u64;
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        read += 1;
        edited.clear();
        let site = filter
            .edit(&header, &line, side.as_deref(), &mut edited)
            .map_err(|message| {
                Error::Metric(format!(
                    "{}: record {read}: {message}",
                    opts.input.display()
                ))
            })?;
        if site.is_some() {
            writer.write_encoded_with(&edited, side.as_deref())?;
        }
    }
    let records = writer.records();
    writer.finish()?;
    Ok(records)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let records = filter_vcf(&opts)?;
    let rows = vec![vec![Value::from(records as i64)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

/// The options a transform of a chain leaves to its `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// The tool as a transform of a variant stream (docs/chaining.md section
/// 34): every record kept and filtered as the tool filters it, the header
/// with the tool's lines. The VCF is the chain's `write` step's, whose
/// index takes the header's `##contig` lines.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    if allow_missing(inv)? {
        return Err(Error::Usage(
            "VALIDATION_STRINGENCY other than STRICT lets FilterVcf write keys the header lacks, \
             and the steps after it in a chain check every key: run the tool on its own"
                .to_owned(),
        ));
    }
    let thresholds = thresholds(inv)?;
    Ok(Box::new(move |header: &mut Arc<VcfHeader>| {
        refuse_version(header)?;
        add_lines(header);
        Ok(Box::new(Filtering {
            filter: RecordFilter::new(header, thresholds),
            header: Arc::clone(header),
            counters: Counters::default(),
            edited: String::new(),
        }) as Box<dyn VariantTransform>)
    }))
}

/// The transform of [`variant_transform`]: one line out per line in.
struct Filtering {
    filter: RecordFilter,
    header: Arc<VcfHeader>,
    counters: Counters,
    edited: String,
}

impl VariantTransform for Filtering {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.header))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        for line in batch.iter_mut() {
            self.counters.records_in += 1;
            self.edited.clear();
            let site = self
                .filter
                .edit(
                    &self.header,
                    &line.text,
                    line.side.as_deref(),
                    &mut self.edited,
                )
                .map_err(|message| {
                    Error::Metric(format!("record {}: {message}", self.counters.records_in))
                })?;
            if site.is_some() {
                std::mem::swap(&mut line.text, &mut self.edited);
            }
            self.counters.records_out += 1;
            self.counters.changed += 1;
        }
        Ok(())
    }

    fn counters(&self) -> Counters {
        self.counters
    }
}

#[cfg(test)]
mod tests;
