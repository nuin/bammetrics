//! `FingerprintUtils.writeFingerPrint`: one sample's fingerprint as a VCF,
//! as ExtractFingerprint and IdentifyContaminant write it.
//!
//! The header: the three standard `FORMAT` lines (`AD`, `DP`, `PL`), the
//! contigs of the reference's `.dict`, `##fileDate` (`Date.toString`,
//! printed in UTC here where Picard prints the JVM's zone), `##reference`
//! (the absolute path of the reference as given) and `##source`. One record
//! per block, its representative SNP (every SNP of the block with
//! `representatives_only` false): `ID`, `QUAL`, `FILTER` and `INFO` `.`,
//! `REF` the upper-cased reference base, which must be one of the SNP's
//! alleles; when it is allele 2 the alleles, `AD` and `PL` are reversed.
//! `AD` counts the two alleles, `DP` every base seen in the block,
//! `PL` is htsjdk's `GLsToPLs` of the block's log10 likelihoods (no cap at
//! 255). Records are sorted by the `.dict` index of the contig and the
//! position; of two SNPs at one position the first added stays
//! (`VariantContextSet`, a `TreeSet`).
//!
//! Picard catches every exception of the writer, logs it and exits 0,
//! leaving a header-only VCF, an empty one or none. Each of those causes
//! depends on the map, the reference and the output name only, so
//! [`check_writable`] finds them before the first read and fails with
//! Picard's message and [`SWALLOWED`]; a failed run leaves no file (docs/07
//! R15).

use std::collections::HashSet;
use std::path::Path;
use std::sync::Arc;

use super::{BlockOrder, Fingerprint};
use crate::error::{Error, Result};
use crate::haplotype_map::write::{NO_FORMAT, reference_base};
use crate::haplotype_map::{HaplotypeMap, upper};
use crate::indexed_fasta::{self, Opened};
use crate::interval_ops::Header;
use crate::vcf::{Contig, VcfHeader};
use crate::vcf_writer::{VcfFormat, VcfOptions, VcfWriter};

/// Appended to a message Picard 3.5.0 logs and then exits 0 on.
pub const SWALLOWED: &str = ": Picard 3.5.0 logs this and exits 0";

/// htsjdk's sentence for a plain VCF index with no `.dict`.
pub const NO_DICTIONARY: &str =
    "A reference dictionary is required for creating Tribble indices on the fly";

/// Picard's sentence for a written SNP neither of whose alleles is the
/// reference base.
pub const MISSING_REFERENCE_ALLELE: &str =
    "Don't know how to deal with missing reference allele in fingerprinting map";

/// What one fingerprint VCF holds.
pub struct FingerprintVcf<'a> {
    pub fp: &'a Fingerprint,
    pub map: &'a HaplotypeMap,
    pub reference: &'a Path,
    /// The sample column.
    pub sample: &'a str,
    /// The `##source` text.
    pub source: &'a str,
    /// One record per block; false writes every SNP.
    pub representatives_only: bool,
    /// The seconds since the epoch `##fileDate` prints.
    pub date: u64,
    /// BGZF workers of a `.vcf.gz`.
    pub threads: usize,
}

/// One record to write: the block and SNP slot, the reference base, and
/// the sort key.
struct Site {
    contig: i64,
    pos: i32,
    block: usize,
    slot: usize,
    reference: u8,
}

/// The `.dict` of the reference and the records in written order.
struct Plan {
    dictionary: Header,
    sites: Vec<Site>,
}

fn swallowed(message: impl std::fmt::Display) -> Error {
    Error::Metric(format!("{message}{SWALLOWED}"))
}

/// The written SNPs, block by block in `TreeMap` order: the
/// representative, or every SNP in the block's order.
fn written_snps(map: &HaplotypeMap, representatives_only: bool) -> Vec<(usize, usize)> {
    let order = BlockOrder::new(map);
    let mut blocks: Vec<usize> = (0..map.blocks.len()).collect();
    blocks.sort_by_key(|&b| order.key(b));
    let mut snps = Vec::new();
    for block in blocks {
        let haplotype = &map.blocks[block];
        if representatives_only {
            snps.push((block, haplotype.first_snp));
            continue;
        }
        for snp in haplotype.snps_sorted() {
            if let Some((_, slot)) = map.snp_at(&snp.chrom, snp.pos) {
                snps.push((block, slot));
            }
        }
    }
    snps
}

/// The first name written twice in the order of the `HashMap` of
/// `groupingBy` (filled by `computeIfAbsent`), null and empty names
/// skipped.
fn name_twice(map: &HaplotypeMap, snps: &[(usize, usize)]) -> Option<String> {
    let mut names: Vec<&str> = Vec::new();
    let mut counts: Vec<usize> = Vec::new();
    let mut at: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for &snp in snps {
        let name = map.snp(snp).name.as_str();
        if name.is_empty() {
            continue;
        }
        match at.get(name) {
            Some(&i) => counts[i] += 1,
            None => {
                at.insert(name, names.len());
                names.push(name);
                counts.push(1);
            }
        }
    }
    let hashes: Vec<i32> = names
        .iter()
        .map(|n| crate::java::string_hash_code(n))
        .collect();
    let order =
        crate::java::compute_if_absent_order(&hashes).unwrap_or_else(|| (0..names.len()).collect());
    order
        .into_iter()
        .find(|&i| counts[i] > 1)
        .map(|i| names[i].to_owned())
}

/// The steps of `writeFingerPrint` up to the first record, in Picard's
/// order: the `.dict` (for the writer and the sort), the names, the `.fai`
/// and each written SNP's reference base.
fn plan(map: &HaplotypeMap, reference: &Path, representatives_only: bool) -> Result<Plan> {
    let opened = indexed_fasta::open(reference).map_err(swallowed)?;
    let dictionary = match &opened {
        Opened::Indexed(fasta) => fasta.dictionary().cloned(),
        Opened::Unindexed { dictionary } => dictionary.clone(),
    };
    let Some(dictionary) = dictionary else {
        return Err(swallowed(NO_DICTIONARY));
    };
    let snps = written_snps(map, representatives_only);
    if let Some(name) = name_twice(map, &snps) {
        return Err(swallowed(format!(
            "Found same SNP name twice ({name}) in fingerprint. Cannot create a VCF."
        )));
    }
    let Opened::Indexed(mut fasta) = opened else {
        return Err(swallowed(format!(
            "Index does not appear to exist for {}.  samtools faidx can be used to create an \
             index",
            crate::haplotype_map::absolute_text(reference)
        )));
    };
    let mut sites: Vec<Site> = Vec::with_capacity(snps.len());
    let mut seen: HashSet<(i64, i32)> = HashSet::with_capacity(snps.len());
    for (block, slot) in snps {
        let snp = map.snp((block, slot));
        let base = upper(reference_base(&mut fasta, snp).map_err(swallowed)?);
        if snp.allele1 != base && snp.allele2 != base {
            return Err(swallowed(MISSING_REFERENCE_ALLELE));
        }
        let contig = dictionary
            .sequence_index(&snp.chrom)
            .map_or(-1, |i| i as i64);
        if seen.insert((contig, snp.pos)) {
            sites.push(Site {
                contig,
                pos: snp.pos,
                block,
                slot,
                reference: base,
            });
        }
    }
    sites.sort_by(|a, b| a.contig.cmp(&b.contig).then(a.pos.cmp(&b.pos)));
    Ok(Plan { dictionary, sites })
}

/// The refusal of a `.bcf` `OUTPUT`: no BCF writer here.
pub fn bcf_refusal(tool: &str) -> String {
    format!("{tool} writes VCF text: a .bcf OUTPUT is refused (Picard 3.5.0 writes BCF 2.1)")
}

/// Every cause of a failed write found before the first read, in Picard's
/// order: an `OUTPUT` that is no regular file path (Picard writes to the
/// device), a name of no VCF kind, a `.bcf` name, then [`plan`].
pub fn check_writable(
    tool: &str,
    map: &HaplotypeMap,
    reference: &Path,
    output: &Path,
    representatives_only: bool,
) -> Result<()> {
    let irregular = output.starts_with("/dev")
        || std::fs::metadata(output).is_ok_and(|m| !m.is_file() && !m.is_dir());
    if irregular {
        return Err(Error::Usage(format!(
            "{tool} writes OUTPUT and its index as files: {} is not a regular file (Picard \
             3.5.0 writes the VCF to it)",
            output.display()
        )));
    }
    let format = VcfFormat::of(output).map_err(|_| swallowed(NO_FORMAT))?;
    if format == VcfFormat::Bcf {
        return Err(Error::Usage(bcf_refusal(tool)));
    }
    plan(map, reference, representatives_only).map(drop)
}

/// htsjdk's `GLsToPLs`: the largest by `Math.max` from `-Infinity`, then
/// `(int) Math.round(Math.min(-10 * (gl - max), Integer.MAX_VALUE))`.
pub fn gls_to_pls(gls: &[f64; 3]) -> [i32; 3] {
    let mut adjust = f64::NEG_INFINITY;
    for &gl in gls {
        adjust = if gl.is_nan() || adjust.is_nan() {
            f64::NAN
        } else {
            adjust.max(gl)
        };
    }
    gls.map(|gl| {
        let x = -10.0 * (gl - adjust);
        let capped = if x.is_nan() {
            f64::NAN
        } else {
            x.min(f64::from(i32::MAX))
        };
        let rounded = if capped.is_nan() {
            0
        } else {
            crate::sensitivity::math_round(capped)
        };
        rounded as i32
    })
}

/// The header text of the fingerprint VCF.
fn header_text(vcf: &FingerprintVcf, dictionary: &Header) -> String {
    let mut text = String::from("##fileformat=VCFv4.2\n");
    text.push_str(
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt \
         alleles in the order listed\">\n",
    );
    text.push_str(
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads \
         with MQ=255 or with bad mates are filtered)\">\n",
    );
    text.push_str(
        "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled \
         likelihoods for genotypes as defined in the VCF specification\">\n",
    );
    for sequence in &dictionary.sequences {
        text.push_str(&format!(
            "##contig=<ID={},length={}>\n",
            sequence.name, sequence.length
        ));
    }
    text.push_str(&format!(
        "##fileDate={}\n",
        crate::metrics_file::java_date(vcf.date)
    ));
    text.push_str(&format!(
        "##reference={}\n",
        crate::haplotype_map::absolute_text(vcf.reference)
    ));
    text.push_str(&format!("##source={}\n", vcf.source));
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    text.push_str(vcf.sample);
    text.push('\n');
    text
}

/// The record lines, in written order.
fn record_lines(vcf: &FingerprintVcf, plan: &Plan) -> Vec<String> {
    let order = BlockOrder::new(vcf.map);
    plan.sites
        .iter()
        .map(|site| {
            let snp = vcf.map.snp((site.block, site.slot));
            let probs = vcf
                .fp
                .blocks
                .get(&order.key(site.block))
                .expect("every block is in the fingerprint");
            let (obs1, obs2) = probs.observations();
            let mut gls = probs.java_log_likelihoods();
            let swap = snp.allele2 == site.reference;
            let (reference, alternate, ad) = if swap {
                gls.reverse();
                (snp.allele2, snp.allele1, (obs2, obs1))
            } else {
                (snp.allele1, snp.allele2, (obs1, obs2))
            };
            let pl = gls_to_pls(&gls);
            format!(
                "{}\t{}\t.\t{}\t{}\t.\t.\t.\tAD:DP:PL\t{},{}:{}:{},{},{}",
                snp.chrom,
                snp.pos,
                char::from(reference),
                char::from(alternate),
                ad.0,
                ad.1,
                probs.total_obs(),
                pl[0],
                pl[1],
                pl[2]
            )
        })
        .collect()
}

/// Write the fingerprint VCF and its index (`.idx` beside a `.vcf`, `.tbi`
/// beside a `.vcf.gz`) through temporary names renamed together. No `.md5`.
pub fn write(vcf: &FingerprintVcf, output: &Path) -> Result<()> {
    let plan = plan(vcf.map, vcf.reference, vcf.representatives_only)?;
    let text = header_text(vcf, &plan.dictionary);
    let header = VcfHeader::read(&mut text.as_bytes()).map_err(Error::Metric)?;
    let dictionary: Arc<crate::vcf::Dictionary> = Arc::new(
        plan.dictionary
            .sequences
            .iter()
            .map(|s| Contig {
                name: s.name.clone(),
                length: Some(i64::from(s.length)),
            })
            .collect(),
    );
    let mut writer = VcfWriter::create_indexed_by(
        output,
        Arc::new(header),
        VcfOptions {
            compression_level: 5,
            threads: vcf.threads.max(1),
            index: true,
            md5: false,
        },
        Some(dictionary),
    )?;
    for line in record_lines(vcf, &plan) {
        writer.write_encoded(&line)?;
    }
    writer.finish()?;
    Ok(())
}
