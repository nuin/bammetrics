//! The VCF form of a haplotype map as `HaplotypeMap.fromVcf` reads it.
//!
//! - The header's `##contig` lines are the map's dictionary; none fails.
//! - Each record is checked in Picard's order: at most one sample, one
//!   alternate allele, a SNP, an `AF` INFO field, a phased genotype with a
//!   `PS` and heterozygous. Where Picard's message ends in
//!   `VariantContext.toString()`, this one ends in the record's
//!   `CONTIG:POS` (docs/07 R14).
//! - A genotype whose first allele is not the reference swaps the alleles:
//!   the alternate allele is the major one and the MAF is `1 - AF`.
//! - Records with a genotype holding `PS` share the block
//!   `PhaseSet_<contig>_<PS>`; every other record is a block of its own,
//!   `Synthetic_<contig>_<pos>`. A block's MAF is its first record's.
//! - The blocks go into the map in the `HashMap` order of those keys.

use std::path::Path;

use super::text::add_in_name_order;
use super::{HaplotypeBlock, HaplotypeMap, Header, Sequence, Snp, absolute_text, upper};
use crate::error::{Error, Result};
use crate::vcf::VcfLines;

/// The map of the VCF at `path`.
pub fn read(path: &Path) -> Result<HaplotypeMap> {
    let mut lines = VcfLines::open(path)?;
    let sequences: Vec<Sequence> = lines
        .header()
        .dictionary()
        .map(|contigs| {
            contigs
                .iter()
                .map(|c| Sequence::new(&c.name, c.length.unwrap_or(0) as i32))
                .collect()
        })
        .unwrap_or_default();
    if sequences.is_empty() {
        return Err(Error::Metric(format!(
            "Haplotype map VCF file must contain header: {}",
            absolute_text(path)
        )));
    }
    let samples = lines.header().samples().len();
    let mut map = HaplotypeMap::new(Header::new(sequences));
    let mut names: Vec<String> = Vec::new();
    let mut blocks: Vec<HaplotypeBlock> = Vec::new();
    let mut slot_of: std::collections::HashMap<String, usize> = Default::default();
    let mut line = String::new();
    while lines.next_line(&mut line)? {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if samples > 1 {
            return Err(Error::Metric(format!(
                "Haplotype map VCF file must contain at most one sample: {}",
                absolute_text(path)
            )));
        }
        let record = Record::parse(&line, samples)?;
        let (key, snp_maf, snp) = record.snp()?;
        let slot = match slot_of.get(&key) {
            Some(&slot) => slot,
            None => {
                slot_of.insert(key.clone(), blocks.len());
                names.push(key);
                blocks.push(HaplotypeBlock::new(snp_maf));
                blocks.len() - 1
            }
        };
        blocks[slot].add_snp(snp)?;
    }
    add_in_name_order(&mut map, names, blocks, "haplotype block keys")?;
    Ok(map)
}

/// The fields of one record line that `fromVcf` reads.
struct Record<'a> {
    contig: &'a str,
    pos: &'a str,
    id: &'a str,
    reference: &'a str,
    alternates: Vec<&'a str>,
    info: &'a str,
    /// The genotype of the one sample, when the file has one.
    genotype: Option<Genotype<'a>>,
}

/// The sample's genotype: its `GT` alleles, whether `|` phases them, and
/// its `PS` value when present and not missing.
struct Genotype<'a> {
    alleles: Vec<&'a str>,
    phased: bool,
    phase_set: Option<&'a str>,
}

impl<'a> Genotype<'a> {
    /// `GenotypeType` HET: every allele called, not all the same.
    fn is_het(&self) -> bool {
        !self.alleles.is_empty()
            && self.alleles.iter().all(|a| *a != ".")
            && self.alleles.iter().any(|a| *a != self.alleles[0])
    }
}

impl<'a> Record<'a> {
    fn parse(line: &'a str, samples: usize) -> Result<Self> {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 8 {
            return Err(Error::Metric(format!(
                "Haplotype map VCF record has {} fields, fewer than 8: {line}",
                fields.len()
            )));
        }
        let genotype = (samples == 1).then(|| {
            let keys: Vec<&str> = fields.get(8).map_or(Vec::new(), |f| f.split(':').collect());
            let values: Vec<&str> = fields.get(9).map_or(Vec::new(), |f| f.split(':').collect());
            let value = |key: &str| {
                keys.iter()
                    .position(|k| *k == key)
                    .and_then(|at| values.get(at).copied())
            };
            let gt = value("GT").unwrap_or("");
            Genotype {
                alleles: if gt.is_empty() {
                    Vec::new()
                } else {
                    gt.split(['/', '|']).collect()
                },
                phased: gt.contains('|'),
                phase_set: value("PS").filter(|v| *v != "."),
            }
        });
        Ok(Self {
            contig: fields[0],
            pos: fields[1],
            id: fields[2],
            reference: fields[3],
            alternates: if fields[4] == "." {
                Vec::new()
            } else {
                fields[4].split(',').collect()
            },
            info: fields[7],
            genotype,
        })
    }

    fn locus(&self) -> String {
        format!("{}:{}", self.contig, self.pos)
    }

    /// The value of INFO key `AF`, when the key is there.
    fn allele_frequency(&self) -> Option<Option<&'a str>> {
        if self.info == "." {
            return None;
        }
        self.info
            .split(';')
            .find_map(|entry| match entry.split_once('=') {
                Some(("AF", value)) => Some(Some(value)),
                None if entry == "AF" => Some(None),
                _ => None,
            })
    }

    /// `VariantContext.isSNP` of a record with one alternate allele: both
    /// alleles one base, the alternate not symbolic.
    fn is_snp(&self) -> bool {
        let alt = self.alternates[0];
        self.reference.len() == 1 && alt.len() == 1 && !alt.starts_with('<')
    }

    /// The checks of `fromVcf`, then the block key, the MAF and the SNP.
    fn snp(&self) -> Result<(String, f64, Snp)> {
        let fail = |message: String| Err(Error::Metric(message));
        if self.alternates.len() != 1 {
            return fail(format!(
                "Haplotype map VCF file must contain exactly one alternate allele per site: {}",
                self.locus()
            ));
        }
        if !self.is_snp() {
            return fail(format!(
                "Haplotype map VCF file must contain only SNPs: {}",
                self.locus()
            ));
        }
        let Some(af) = self.allele_frequency() else {
            return fail(format!(
                "Haplotype map VCF Variants must have an 'AF' INFO field: {}",
                self.locus()
            ));
        };
        if let Some(gt) = &self.genotype {
            if gt.phased && gt.phase_set.is_none() {
                return fail(format!(
                    "Haplotype map VCF Variants' genotypes that are phased must have a PhaseSet \
                     (PS) at {}",
                    self.locus()
                ));
            }
            if gt.phased && !gt.is_het() {
                return fail(format!(
                    "Haplotype map VCF Variants' genotypes that are phased must be HET at {}",
                    self.locus()
                ));
            }
        }
        let pos = crate::java::parse_integer(self.pos, 32).map_err(Error::Metric)? as i32;
        let reference = upper(self.reference.as_bytes()[0]);
        let alternate = upper(self.alternates[0].as_bytes()[0]);
        let af = match af {
            Some(text) => crate::java::parse_double(text).map_err(Error::Metric)?,
            None => {
                return fail(format!(
                    "Haplotype map VCF Variants must have a value in their 'AF' INFO field: {}",
                    self.locus()
                ));
            }
        };
        let swapped = match &self.genotype {
            Some(gt) => match gt.alleles.first() {
                Some(first) => *first != "0",
                None => {
                    return fail(format!(
                        "Haplotype map VCF genotype has no GT allele at {}",
                        self.locus()
                    ));
                }
            },
            None => false,
        };
        let (major, minor, maf) = if swapped {
            (alternate, reference, 1.0 - af)
        } else {
            (reference, alternate, af)
        };
        let key = match self.genotype.as_ref().and_then(|g| g.phase_set) {
            Some(phase_set) => format!("PhaseSet_{}_{phase_set}", self.contig),
            None => format!("Synthetic_{}_{pos}", self.contig),
        };
        let snp = Snp::new(
            self.id.to_owned(),
            self.contig.to_owned(),
            pos,
            major,
            minor,
            maf,
            Vec::new(),
        )?;
        Ok((key, maf, snp))
    }
}
