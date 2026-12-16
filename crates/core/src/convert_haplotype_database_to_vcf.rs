//! Picard 3.5.0 `ConvertHaplotypeDatabaseToVcf`: a haplotype map, text or
//! VCF form ([`crate::haplotype_map`]), written as the VCF form against
//! `REFERENCE_SEQUENCE`.
//!
//! `doWork`: `INPUT` must be readable and `OUTPUT` writable (htsjdk's
//! `IOUtil` sentences), the map is read, then
//! [`HaplotypeMap::write_vcf`] checks the reference, the output name and
//! every SNP before any file is made. Picard leaves a header-only VCF and
//! its `.idx` when a SNP disagrees with the reference; a failed run here
//! leaves no file. Picard writes the index whatever `CREATE_INDEX` says and
//! no `.md5` whatever `CREATE_MD5_FILE` says. A `.bcf` name is refused
//! (docs/07 R15).

use std::path::PathBuf;

use crate::error::{Error, Result};
use crate::haplotype_map::HaplotypeMap;
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::vcf_writer::{VcfOptions, index_path};

pub const TOOL: Tool = Tool {
    name: "ConvertHaplotypeDatabaseToVcf",
    summary: "writes OUTPUT: the haplotype map INPUT (text or VCF form) as the VCF form against \
              REFERENCE_SEQUENCE, one record per SNP, blocks of two SNPs or more phased with PS \
              the block's first position, with an index beside it. Returns no rows.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The haplotype map to convert: VCF form for a name ending .vcf, .vcf.gz or .bcf, \
             else the text form (gunzipped for a .gz name).",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The VCF to write: block-compressed for .gz, .bgz or .bgzf, plain for .vcf (needs \
             the .dict beside REFERENCE_SEQUENCE for its .idx). A .bcf is refused.",
        )
        .written()
        .required(),
        Opt::path(
            &["REFERENCE_SEQUENCE", "R"],
            "The reference FASTA with its .fai: each SNP's base, and the .dict of the index.",
        )
        .required(),
        Opt::ignored_bool(
            &["CREATE_INDEX"],
            "the index is always written, as in Picard",
        ),
        Opt::ignored_bool(&["CREATE_MD5_FILE"], "no .md5 is written, as in Picard"),
        crate::split_vcfs::COMPRESSION_OPTION,
        registry::STRINGENCY_NO_RECORDS,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// The options of one run.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub reference: PathBuf,
    /// `COMPRESSION_LEVEL`, 0 to 9 (default 5).
    pub compression_level: u8,
    pub threads: usize,
}

impl Options {
    pub fn from_invocation(inv: &Invocation) -> Result<Self> {
        let path = |name: &str| {
            inv.get(name)
                .map(PathBuf::from)
                .ok_or_else(|| Error::Usage(format!("{name} is required")))
        };
        Ok(Self {
            input: inv.input.clone(),
            output: path("OUTPUT")?,
            reference: path("REFERENCE_SEQUENCE")?,
            compression_level: compression_level(inv)?,
            threads: inv.threads.max(1),
        })
    }
}

/// Run the tool.
pub fn convert(opts: &Options) -> Result<()> {
    crate::merge_ped_into_vcf::assert_readable(&opts.input)?;
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    let mut reads = vec![opts.input.clone()];
    reads.extend(crate::indexed_fasta::files_read(&opts.reference));
    let index = index_path(&opts.output);
    registry::check_writable([opts.output.as_path(), index.as_path()], &reads)?;
    let map = HaplotypeMap::read(&opts.input)?;
    let options = VcfOptions {
        compression_level: opts.compression_level,
        threads: opts.threads,
        index: true,
        md5: false,
    };
    map.write_vcf(&opts.output, &opts.reference, options)
}

/// `COMPRESSION_LEVEL`: 0 to 9, default 5.
fn compression_level(inv: &Invocation) -> Result<u8> {
    let level: i64 = inv.parse("COMPRESSION_LEVEL", 5)?;
    u8::try_from(level)
        .ok()
        .filter(|level| *level <= 9)
        .ok_or_else(|| Error::Usage(format!("COMPRESSION_LEVEL={level}: expected 0 to 9")))
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    convert(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput::NONE)
}
