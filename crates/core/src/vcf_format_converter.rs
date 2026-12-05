//! Picard 3.5.0 `VcfFormatConverter`: a VCF, a bgzip VCF or a BCF read
//! record by record and written in the format of `OUTPUT`'s name.
//!
//! - The input is told by its first bytes (a BCF 2.1 by its magic, text
//!   plain or block-compressed otherwise; docs/07 R2), the output by its
//!   name as `VariantContextWriterBuilder.determineOutputTypeFromFile` tells
//!   it: `.bcf` is a BCF 2.1, `.vcf` and a block-compressed name (`.gz`,
//!   `.bgz`, `.bgzf`, so `x.bcf.gz` too) are VCF text.
//! - `REQUIRE_INDEX` (default true) is checked as htsjdk's
//!   `TribbleIndexedFeatureReader` does, by the existence of the index
//!   file: `X.idx` for any name, `X.tbi` for a block-compressed name. The
//!   input is still read whole (docs/07 R8).
//! - `CREATE_INDEX` (default true) writes a tribble `X.idx` beside a `.vcf`
//!   or a `.bcf`, a `.tbi` beside a block-compressed name, and fails before
//!   any file is made when the header has no `##contig` line.
//! - `CREATE_MD5_FILE` is read and ignored: htsjdk's builder takes
//!   `Defaults.CREATE_MD5`, false.
//! - `OUTPUT` and its index are renamed into place after the last record; a
//!   failed run leaves none (Picard leaves a partial file).

use std::path::PathBuf;

use crate::error::{Error, Result};
use crate::metric::{MetricsOutput, ToolOutput, Value};
use crate::registry::{self, Invocation, Opt, Tool};
use crate::split_vcfs::{self, WriterOptions};
use crate::vcf::VcfLines;
use crate::vcf_writer::VcfWriter;

pub const TOOL: Tool = Tool {
    name: "VcfFormatConverter",
    summary: "writes OUTPUT: every record of a VCF, bgzip VCF or BCF in the format of the output \
              name (.bcf is a BCF 2.1, .vcf and .vcf.gz are VCF text), with an index beside it. \
              Returns one row: the records written.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The VCF (plain, gzip or BGZF) or BCF to read, told by its first bytes.",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The file to write: BCF for a name ending in .bcf, block-compressed VCF for .gz, \
             .bgz or .bgzf, plain VCF for .vcf.",
        )
        .written()
        .required(),
        Opt::bool(
            &["REQUIRE_INDEX"],
            "Fail when the input has no index file beside it (default true): X.idx, or X.tbi \
             beside a block-compressed name. The index is not read.",
        ),
        Opt::bool(
            &["CREATE_INDEX"],
            "Write an index beside OUTPUT (default true): X.idx beside a .vcf or .bcf, X.tbi \
             beside a block-compressed VCF. Needs ##contig lines in the header.",
        ),
        split_vcfs::MD5_OPTION,
        split_vcfs::COMPRESSION_OPTION,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
        registry::REFERENCE_NOT_DECODED,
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
    pub require_index: bool,
    pub writer: WriterOptions,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        Ok(Self {
            input: inv.input.clone(),
            output: inv
                .get("OUTPUT")
                .map(PathBuf::from)
                .ok_or_else(|| Error::Usage("OUTPUT is required".to_owned()))?,
            require_index: inv.flag("REQUIRE_INDEX", true)?,
            writer: WriterOptions::from_invocation(inv)?,
        })
    }
}

/// `TribbleIndexedFeatureReader`'s refusal of an input with no index.
fn index_required(input: &std::path::Path) -> Error {
    Error::Metric(format!(
        "An index is required, but none found with file ending .idx, for input source: {}",
        crate::create_sequence_dictionary::file_uri(input).unwrap_or_default()
    ))
}

/// Run the tool: the records written.
pub fn convert(opts: &Options) -> Result<u64> {
    split_vcfs::must_exist(&opts.input)?;
    let options = opts.writer.for_output("OUTPUT", &opts.output)?;
    let files = options.files(&opts.output);
    registry::check_writable(
        files.iter().map(PathBuf::as_path),
        std::slice::from_ref(&opts.input),
    )?;
    if opts.require_index && !crate::arrays::variant_calling::has_index(&opts.input) {
        return Err(index_required(&opts.input));
    }
    let mut lines = VcfLines::open(&opts.input)?;
    if options.index && lines.header().dictionary().is_none() {
        return Err(Error::Metric(
            "A sequence dictionary must be available in the input file when creating indexed \
             output."
                .to_owned(),
        ));
    }
    lines.defer_genotype_errors();
    let mut writer = VcfWriter::create_shared(&opts.output, lines.shared_header(), options)?;
    let mut line = String::new();
    let mut side = None;
    while lines.next_line_with_side(&mut line, &mut side)? {
        writer.write_line_with(&line, side.as_deref())?;
    }
    let records = writer.records();
    writer.finish()?;
    Ok(records)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let opts = Options::from_invocation(inv)?;
    let records = convert(&opts)?;
    let rows = vec![vec![Value::from(records as i64)]];
    Ok(MetricsOutput::text(&COLUMNS, rows, String::new()).into())
}

#[cfg(test)]
mod tests;
