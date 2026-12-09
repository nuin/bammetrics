//! Picard 3.5.0 `LiftOverHaplotypeMap`: a haplotype map, text or VCF form
//! ([`crate::haplotype_map`]), lifted SNP by SNP through a UCSC chain file
//! ([`crate::liftover`]) onto the dictionary of `SEQUENCE_DICTIONARY`, and
//! written as the text form.
//!
//! `doWork`: `INPUT`, `SEQUENCE_DICTIONARY` and `CHAIN` must be readable
//! and `OUTPUT` writable (htsjdk's `IOUtil` sentences); the chain file is
//! read, then the map, then the dictionary
//! (`SAMSequenceDictionaryExtractor`: a `.dict`, a FASTA with its `.dict`,
//! a VCF's `##contig` lines, SAM, BAM, CRAM or an interval list). Every
//! chain target must be in the dictionary. Each block, in the map's order,
//! becomes a new block of the same `maf`; each of its SNPs, in the
//! `HashMap` order of their names, is lifted as a one-base interval at
//! `minMatch` 0.95 and keeps its name, alleles (a minus-strand chain does
//! not complement them), `maf` and panels. A SNP that does not lift is
//! counted. Lifted SNPs of one block on two contigs fail as `addSnp` fails,
//! two SNPs on one locus as `addHaplotype` fails; a block with no lifted SNP
//! is kept and writes nothing. The map is written with the header
//! `new SAMFileHeader(dict)` (`@HD VN:1.6` and the `@SQ` lines with every
//! field), each block's anchor the lowest lifted position.
//!
//! The command exits 101 once `OUTPUT` is written when any SNP did not lift
//! ([`ToolOutput::status`]). Picard's `WARN Liftover failed for ...` lines
//! are not printed (docs/07 D374). An `OUTPUT` name ending `.gz` is written
//! as BGZF, which a gzip reader reads; a failed run leaves no file.

use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::haplotype_map::{HaplotypeBlock, HaplotypeMap, Header, Sequence, Snp};
use crate::liftover::{ChainSet, Lifter, Query};
use crate::metric::ToolOutput;
use crate::registry::{self, Invocation, Opt, Tool};
use crate::sam_text::Stringency;

pub const TOOL: Tool = Tool {
    name: "LiftOverHaplotypeMap",
    summary: "writes OUTPUT: the haplotype map INPUT (text or VCF form) lifted SNP by SNP \
              through CHAIN onto the dictionary of SEQUENCE_DICTIONARY, as the text form; \
              alleles, MAF and panels kept, each block's anchor its lowest lifted SNP. The \
              command line exits 101 when any SNP did not lift. Returns no rows.",
    options: &[
        Opt::path(
            &["INPUT", "I"],
            "The haplotype map to lift: VCF form for a name ending .vcf, .vcf.gz or .bcf, \
             else the text form (gunzipped for a .gz name).",
        )
        .required(),
        Opt::path(
            &["OUTPUT", "O"],
            "The lifted map, text form; block-compressed for a .gz name.",
        )
        .written()
        .required(),
        Opt::path(
            &["SEQUENCE_DICTIONARY", "SD"],
            "A .dict, FASTA with its .dict, SAM, BAM, CRAM, VCF or interval list whose \
             dictionary is the target's: the header of OUTPUT.",
        )
        .required(),
        Opt::path(
            &["CHAIN"],
            "The UCSC chain file; a name ending .gz, .gzip or .bfq is gunzipped.",
        )
        .required(),
        Opt::ignored_int(
            &["COMPRESSION_LEVEL"],
            "a .gz map is written as BGZF at the default level",
        ),
        Opt::ignored_bool(&["CREATE_INDEX"], "no BAM is written"),
        Opt::ignored_bool(&["CREATE_MD5_FILE"], "no .md5 is written, as in Picard"),
        registry::REFERENCE_NOT_DECODED,
        registry::STRINGENCY_NO_RECORDS,
        Opt::rejected(&["ASSUME_SORTED", "AS"]),
    ],
    run: run_tool,
    collector: None,
    status: None,
};

/// Picard's `LIFTOVER_FAILED_FOR_ONE_OR_MORE_SNPS`.
pub const LIFTOVER_FAILED: u8 = 101;

/// `LiftOver.DEFAULT_LIFTOVER_MINMATCH`.
const MIN_MATCH: f64 = 0.95;

/// The options of one run.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub input: PathBuf,
    pub output: PathBuf,
    pub sequence_dictionary: PathBuf,
    pub chain: PathBuf,
    pub stringency: Stringency,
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
            sequence_dictionary: path("SEQUENCE_DICTIONARY")?,
            chain: path("CHAIN")?,
            stringency: inv.stringency()?,
        })
    }
}

/// The lifted map and the number of SNPs that did not lift.
#[derive(Clone, Debug)]
pub struct Lifted {
    pub map: HaplotypeMap,
    pub failed: usize,
}

/// The loop of `doWork`: `validateToSequences`, then each block of `map`
/// in its order, each SNP in name order, lifted onto a map whose header is
/// `new SAMFileHeader(dictionary)`.
pub fn lift(map: &HaplotypeMap, chains: &ChainSet, dictionary: Vec<Sequence>) -> Result<Lifted> {
    let header = Header::new(dictionary);
    chains.validate_to_sequences(|name| header.sequence_index(name).is_some())?;
    let mut lifted = HaplotypeMap::new(header);
    // The INFO lines of a chain below minMatch are not printed (D374).
    let mut lifter = Lifter::new(chains, |_: &str| {});
    let mut failed = 0;
    for from in &map.blocks {
        let mut to = HaplotypeBlock::new(from.maf);
        for snp in from.snps_in_name_order()? {
            let query = Query {
                contig: &snp.chrom,
                start: snp.pos,
                end: snp.pos,
                negative: false,
                name: None,
            };
            match lifter.lift(&query, MIN_MATCH)? {
                Some(interval) => to.add_snp(Snp::new(
                    snp.name.clone(),
                    interval.contig,
                    interval.start,
                    snp.allele1,
                    snp.allele2,
                    snp.maf,
                    snp.panels.clone(),
                )?)?,
                None => failed += 1,
            }
        }
        lifted.add_haplotype(to)?;
    }
    Ok(Lifted {
        map: lifted,
        failed,
    })
}

/// Run the tool: every check of `doWork`, then the lift, then `OUTPUT`.
/// The number of SNPs that did not lift.
pub fn run(opts: &Options) -> Result<usize> {
    for path in [&opts.input, &opts.sequence_dictionary, &opts.chain] {
        crate::merge_ped_into_vcf::assert_readable(path)?;
    }
    crate::compare_metrics::check_writable(&opts.output.to_string_lossy())?;
    let reads = vec![
        opts.input.clone(),
        opts.sequence_dictionary.clone(),
        opts.chain.clone(),
    ];
    registry::check_writable([opts.output.as_path()], &reads)?;
    let chains = ChainSet::read(&opts.chain)?;
    let map = HaplotypeMap::read(&opts.input)?;
    let dictionary = dictionary(&opts.sequence_dictionary, opts.stringency)?;
    let lifted = lift(&map, &chains, dictionary)?;
    lifted.map.write_text(&opts.output, &reads)?;
    Ok(lifted.failed)
}

/// `extractDictionary(SEQUENCE_DICTIONARY)` as `@SQ` lines. A VCF with no
/// `##contig` line gives none, where Picard fails with a
/// `NullPointerException` in `validateToSequences`.
fn dictionary(path: &Path, stringency: Stringency) -> Result<Vec<Sequence>> {
    let sequences =
        crate::update_vcf_sequence_dictionary::extract_dictionary(path, stringency, false)?
            .ok_or_else(|| {
                Error::Metric(format!(
                    "{} has no ##contig lines, so it gives no sequence dictionary to lift onto \
                     (Picard fails with a NullPointerException)",
                    path.display()
                ))
            })?;
    Ok(crate::lift_over_interval_list::target_header(sequences, path)?.sequences)
}

fn run_tool(inv: &Invocation) -> Result<ToolOutput> {
    let failed = run(&Options::from_invocation(inv)?)?;
    Ok(ToolOutput {
        status: if failed > 0 { LIFTOVER_FAILED } else { 0 },
        ..ToolOutput::NONE
    })
}

#[cfg(test)]
mod tests;
