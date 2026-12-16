//! Picard 3.5.0 `RenameSampleInVcf`: a one-sample VCF written with a new
//! sample name, the records as read, written as htsjdk's `VCFWriter`
//! writes them ([`crate::vcf_writer`]).
//!
//! - The header is `new VCFHeader(getMetaDataInInputOrder(), [NEW])`: the
//!   version line goes, so the output says `VCFv4.2` for a 4.3 input.
//! - A record with a genotype column is handed on as read: htsjdk writes
//!   the lazy genotype text unparsed, so `0/7` passes.
//! - An input with no sample gets `FORMAT` and `NEW`, and every record
//!   `GT ./.` ([`crate::vcf::SampleSubset`]).
//! - `CREATE_INDEX` defaults to false. A `.vcf.gz` index without `##contig`
//!   lines is `TabixIndexCreator`'s with no dictionary, record contigs in
//!   file order at length 0; a plain `.vcf` needs the lines.
//! - `OUTPUT` and its index are renamed into place after the last record;
//!   a failed run leaves none, and an `OUTPUT` that is the input is refused.

use std::path::PathBuf;
use std::sync::Arc;

use crate::error::{Error, Result};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs::{self, WriterOptions};
use crate::stage::Counters;
use crate::stage::variant::{BuildVariantTransform, VariantTransform, VcfLine};
use crate::vcf::{SampleSubset, VcfHeader, VcfLines};
use crate::vcf_writer::{VcfFormat, VcfWriter};

pub const TOOL: Tool = Tool {
    name: "RenameSampleInVcf",
    summary: "writes OUTPUT: the VCF with its one sample renamed to NEW_SAMPLE_NAME, records as \
              read. Returns one row: the records written.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF to read (plain, gzip or BGZF by its first bytes), with at most one sample.",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed for a name ending in .gz, else plain text.",
        )
        .written()
        .required(),
        Opt::text(
            &["OLD_SAMPLE_NAME"],
            "The name the input's sample must have; any other name fails (default: not checked).",
        ),
        Opt::text(&["NEW_SAMPLE_NAME"], "The sample column of the output.").required(),
        split_vcfs::INDEX_OPTION_FALSE,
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
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub old_name: Option<String>,
    pub new_name: String,
    pub writer: WriterOptions,
    /// `VALIDATION_STRINGENCY` is not `STRICT`: a key the header lacks is
    /// written as read.
    pub allow_missing: bool,
    pub quiet: bool,
}

/// A text option as Picard's parser holds it: the word `null` clears it.
fn text_option(inv: &Invocation, key: &str) -> Option<String> {
    inv.get(key).filter(|v| *v != "null").map(str::to_owned)
}

/// `NEW_SAMPLE_NAME` as Picard's command-line header takes it: a line feed
/// is refused (`StringHeader.setValue`), a tab or a carriage return passes,
/// and `null` leaves the required option unset.
fn new_name_of(inv: &Invocation) -> Result<String> {
    let name = text_option(inv, "NEW_SAMPLE_NAME")
        .ok_or_else(|| Error::Usage("Option 'NEW_SAMPLE_NAME' is required.".to_owned()))?;
    if name.contains('\n') {
        return Err(Error::Usage(format!(
            "NEW_SAMPLE_NAME={name:?}: Supplied String contains illegal character '\\n'"
        )));
    }
    Ok(name)
}

/// `Options.ALLOW_MISSING_FIELDS_IN_HEADER`, set on the writer when
/// `VALIDATION_STRINGENCY` is not `STRICT`.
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
            old_name: text_option(inv, "OLD_SAMPLE_NAME"),
            new_name: new_name_of(inv)?,
            writer: WriterOptions::from_invocation_with(inv, false)?,
            allow_missing: allow_missing(inv)?,
            quiet: inv.quiet,
        })
    }
}

/// The two checks of `doWork` on the header's samples, in Picard's order:
/// more than one sample, then `OLD_SAMPLE_NAME`.
fn check_samples(header: &VcfHeader, old_name: Option<&str>) -> Result<()> {
    let samples = header.samples();
    if samples.len() > 1 {
        return Err(Error::Metric("Input VCF must be single-sample.".to_owned()));
    }
    if let Some(old) = old_name {
        match samples.first() {
            None => {
                return Err(Error::Metric(
                    "Index 0 out of bounds for length 0".to_owned(),
                ));
            }
            Some(have) if have != old => {
                return Err(Error::Metric(format!(
                    "Input VCF did not contain expected sample. Contained: {have}"
                )));
            }
            Some(_) => {}
        }
    }
    Ok(())
}

/// The edit of the records: none for one sample, the `GT ./.` fill for
/// none.
/// True when the header's one sample is not `new_name`: a record read
/// from a BCF then loses its genotype ([`missing_sample`]).
fn renames(header: &VcfHeader, new_name: &str) -> bool {
    header.samples().first().is_some_and(|old| old != new_name)
}

/// `line` (read from a BCF) as htsjdk writes it under a header whose one
/// sample has another name: the decoded genotype keeps the BCF's name, so
/// `VCFEncoder` finds none for the new one and writes
/// `GenotypeBuilder.createMissing` at `getMaxPloidy(2)` under the `FORMAT`
/// keys of the decoded genotype: `GT` as no-calls, `FT` as `PASS` (an
/// unfiltered genotype), every other key missing, trailing missing values
/// cut. A text record's genotype is written unparsed, so it keeps its
/// values.
fn missing_sample(line: &mut String) {
    let mut fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 10 {
        return;
    }
    let gt = fields[9].split(':').next().unwrap_or(".");
    let ploidy = if gt == "." {
        1
    } else {
        gt.split(['/', '|']).count()
    };
    let mut values: Vec<String> = fields[8]
        .split(':')
        .map(|key| match key {
            "GT" => vec!["."; ploidy].join("/"),
            "FT" => "PASS".to_owned(),
            _ => ".".to_owned(),
        })
        .collect();
    while values.len() > 1 && values.last().is_some_and(|v| v == ".") {
        values.pop();
    }
    let column = values.join(":");
    fields[9] = &column;
    let rewritten = fields[..10].join("\t");
    *line = rewritten;
}

fn make_edit(header: &mut Arc<VcfHeader>, new_name: &str) -> Option<SampleSubset> {
    if header.samples().is_empty() {
        Some(SampleSubset::new_shared(header, &[new_name.to_owned()]))
    } else {
        Arc::make_mut(header).set_samples(vec![new_name.to_owned()]);
        None
    }
}

/// The check htsjdk's encoder makes on the `GT` key of the no-call column
/// an input with no sample gets: `GT` must be a `##FORMAT` line unless
/// `ALLOW_MISSING_FIELDS_IN_HEADER`.
fn check_no_call_key(header: &VcfHeader, allow_missing: bool, line: &str) -> Result<()> {
    if allow_missing || header.format("GT").is_some() {
        return Ok(());
    }
    let mut fields = line.split('\t');
    let (contig, start) = (fields.next().unwrap_or(""), fields.next().unwrap_or(""));
    Err(Error::Metric(format!(
        "Key GT found in VariantContext field FORMAT at {contig}:{start} but this key isn't \
         defined in the VCFHeader.  We require all VCFs to have complete VCF headers by default."
    )))
}

/// Run the tool: the records written.
pub fn rename(opts: &Options) -> Result<u64> {
    split_vcfs::must_exist(&opts.input)?;
    let options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let files = options.files(&opts.output);
    registry::check_writable(
        files.iter().map(PathBuf::as_path),
        std::slice::from_ref(&opts.input),
    )?;
    let mut lines = VcfLines::open(&opts.input)?;
    lines
        .header()
        .check_contig_names()
        .map_err(|message| Error::Metric(format!("{}: {message}", opts.input.display())))?;
    check_samples(lines.header(), opts.old_name.as_deref())?;
    let renamed = renames(lines.header(), &opts.new_name);
    // A BCF written from a BCF: the record keeps the input's sample name,
    // so htsjdk's `BCF2Writer` writes a missing genotype under the decoded
    // genotype's keys.
    let bcf_to_bcf = renamed
        && VcfFormat::of(&opts.output)? == VcfFormat::Bcf
        && crate::vcf::is_bcf_file(&opts.input);
    let input = bcf_to_bcf.then(|| lines.header().clone());
    let mut subset = make_edit(lines.header_mut(), &opts.new_name);
    if let Some(subset) = subset.as_mut() {
        subset.allow_missing_fields(opts.allow_missing);
    }
    let mut writer = VcfWriter::create_shared(&opts.output, lines.shared_header(), options)?;
    if let Some(input) = &input {
        writer.read_under(input, None);
    }
    writer.allow_missing_fields(opts.allow_missing);
    let mut line = String::new();
    let mut edited = String::new();
    let mut read = 0u64;
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        read += 1;
        match &subset {
            None if renamed && side.is_some() && !bcf_to_bcf => {
                missing_sample(&mut line);
                writer.write_encoded_with(&line, side.as_deref())?;
            }
            None => writer.write_line_with(&line, side.as_deref())?,
            Some(subset) => {
                let kept = subset.edit(&line, &mut edited).map_err(|message| {
                    Error::Metric(format!(
                        "{}: record {read}: {message}",
                        opts.input.display()
                    ))
                })?;
                if kept {
                    check_no_call_key(subset.header(), opts.allow_missing, &edited)?;
                    writer.write_line(&edited)?;
                }
            }
        }
    }
    let records = writer.records();
    writer.finish()?;
    Ok(records)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let records = rename(&opts)?;
    let rows = vec![vec![Value::from(records as i64)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

/// The options a transform of a chain leaves to its `write` step.
const WRITE_STEP_OPTIONS: [&str; 3] = ["OUTPUT", "CREATE_INDEX", "COMPRESSION_LEVEL"];

/// The tool as a transform of a variant stream (docs/chaining.md section
/// 34): the header's one sample renamed, each record as read. The VCF is
/// the chain's `write` step's.
pub fn variant_transform(inv: &Invocation) -> Result<BuildVariantTransform> {
    if let Some(name) = WRITE_STEP_OPTIONS.iter().find(|n| inv.get(n).is_some()) {
        return Err(Error::Usage(format!(
            "{name} belongs to the VCF a write step writes: a transform of a chain writes \
             none (-o r.vcf.gz or write PATH)"
        )));
    }
    let new_name = new_name_of(inv)?;
    if new_name.contains(['\t', '\r']) {
        return Err(Error::Usage(format!(
            "NEW_SAMPLE_NAME={new_name:?}: a tab or a carriage return splits the sample column \
             when the next step reads the header back: run the tool on its own"
        )));
    }
    let old_name = text_option(inv, "OLD_SAMPLE_NAME");
    Ok(Box::new(move |header: &mut Arc<VcfHeader>| {
        header.check_contig_names().map_err(Error::Metric)?;
        check_samples(header, old_name.as_deref())?;
        let renamed = renames(header, &new_name);
        let input = Arc::clone(header);
        Ok(Box::new(Renamed {
            renamed,
            input,
            subset: make_edit(header, &new_name),
            output: Arc::clone(header),
            counters: Counters::default(),
            edited: String::new(),
        }) as Box<dyn VariantTransform>)
    }))
}

/// The transform of [`variant_transform`].
struct Renamed {
    /// The sample's name changes ([`missing_sample`]).
    renamed: bool,
    /// The header the lines are read under, before the rename.
    input: Arc<VcfHeader>,
    /// Present for an input with no sample.
    subset: Option<SampleSubset>,
    output: Arc<VcfHeader>,
    counters: Counters,
    edited: String,
}

impl VariantTransform for Renamed {
    fn header(&self, _up: &Arc<VcfHeader>) -> Result<Arc<VcfHeader>> {
        Ok(Arc::clone(&self.output))
    }

    fn apply(&mut self, batch: &mut Vec<VcfLine>) -> Result<()> {
        let counters = &mut self.counters;
        counters.records_in += batch.len() as u64;
        let Some(subset) = &self.subset else {
            counters.records_out += batch.len() as u64;
            if self.renamed {
                for line in batch.iter_mut() {
                    let Some(side) = &line.side else {
                        continue;
                    };
                    let read = line.text.clone();
                    missing_sample(&mut line.text);
                    // A BCF write step writes what the staged tool writes
                    // into a BCF: the line as read, under this header.
                    let mut kept = (**side).clone();
                    kept.renamed = Some(Arc::new(crate::bcf::RenamedFrom {
                        header: Arc::clone(&self.input),
                        line: read,
                        text_hash: crate::bcf::text_hash(&line.text),
                    }));
                    line.side = Some(Arc::new(kept));
                }
            }
            return Ok(());
        };
        let mut failure = None;
        batch.retain_mut(|line| {
            if failure.is_some() {
                return false;
            }
            match subset.edit(&line.text, &mut self.edited) {
                Ok(true) => {
                    if let Err(error) = check_no_call_key(subset.header(), false, &self.edited) {
                        failure = Some(error);
                        return false;
                    }
                    std::mem::swap(&mut line.text, &mut self.edited);
                    counters.records_out += 1;
                    counters.changed += 1;
                    true
                }
                Ok(false) => false,
                Err(message) => {
                    failure = Some(Error::Metric(message));
                    false
                }
            }
        });
        failure.map_or(Ok(()), Err)
    }

    fn counters(&self) -> Counters {
        self.counters
    }
}

#[cfg(test)]
mod tests;
