//! Picard 3.5.0's haplotype map (`picard.fingerprint.HaplotypeMap`): the
//! SNPs a fingerprint is read at, grouped into blocks of SNPs in linkage,
//! each block with its minor allele frequency.
//!
//! Two forms are read ([`HaplotypeMap::read`], `VcfUtils.isVariantFile` on
//! the name, case-sensitive): a name ending in `.vcf`, `.vcf.gz` or `.bcf`
//! is the VCF form ([`vcf_form`]), any other name the text form ([`text`]),
//! a SAM header then one tab-separated row per SNP. The text map is written
//! by [`HaplotypeMap::write_text`] (`writeToFile`), the VCF form by
//! [`HaplotypeMap::write_vcf`] (`writeAsVcf`).
//!
//! Java's orders are kept where they reach a file or a message: the blocks
//! in the order of a `HashMap` of anchor names, the SNPs of a block in the
//! order of a `HashMap` of their names ([`java_name_order`]), and a
//! `TreeSet<Snp>` by contig name (`String.compareTo`) then position. A
//! `HashMap` whose names fill one bin past 8 entries, which Java turns into
//! a tree, is refused: its order is not modelled.
//!
//! Allele bytes are Java's `(byte) field.charAt(0)`: the low byte of the
//! field's first UTF-16 unit. A SNP's three genotypes come from the byte
//! sum table of `DiploidGenotype.fromBases`, so every allele a map holds is
//! one of `A B C D E G T` once upper-cased (`B` + `B` sums to `A` + `C`).

use std::cmp::Ordering;
use std::collections::HashMap;
use std::path::Path;

use crate::error::{Error, Result};
pub use crate::interval_ops::{Header, Sequence};
use crate::vcf::java_compare;

pub mod text;
pub mod vcf_form;
pub mod write;

#[cfg(test)]
mod tests;

/// `DiploidGenotype`: the ten unordered pairs of `A`, `C`, `G` and `T`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DiploidGenotype {
    AA,
    AC,
    AG,
    AT,
    CC,
    CG,
    CT,
    GG,
    GT,
    TT,
}

impl DiploidGenotype {
    /// Every genotype in declaration order (`values()`).
    pub const ALL: [Self; 10] = [
        Self::AA,
        Self::AC,
        Self::AG,
        Self::AT,
        Self::CC,
        Self::CG,
        Self::CT,
        Self::GG,
        Self::GT,
        Self::TT,
    ];

    /// The two alleles, as written in the name.
    pub fn alleles(self) -> (u8, u8) {
        let name = self.name().as_bytes();
        (name[0], name[1])
    }

    /// The constant's name, `AC`.
    pub fn name(self) -> &'static str {
        match self {
            Self::AA => "AA",
            Self::AC => "AC",
            Self::AG => "AG",
            Self::AT => "AT",
            Self::CC => "CC",
            Self::CG => "CG",
            Self::CT => "CT",
            Self::GG => "GG",
            Self::GT => "GT",
            Self::TT => "TT",
        }
    }

    /// `isHeterozygous`.
    pub fn is_het(self) -> bool {
        let (a, b) = self.alleles();
        a != b
    }

    /// `fromBases(base1, base2)`: the genotype whose allele bytes sum to
    /// the sum of the two bytes upper-cased (Java `byte`s, so signed). The
    /// error names the bytes as given.
    pub fn from_bases(base1: u8, base2: u8) -> std::result::Result<Self, String> {
        let sum = i32::from(upper(base1) as i8) + i32::from(upper(base2) as i8);
        Self::ALL
            .into_iter()
            .find(|g| {
                let (a, b) = g.alleles();
                i32::from(a) + i32::from(b) == sum
            })
            .ok_or_else(|| {
                format!(
                    "Unknown genotype string [{}{}], any pair of ACTG case insensitive is \
                     acceptable",
                    char::from(base1),
                    char::from(base2)
                )
            })
    }
}

/// `StringUtil.toUpperCase(byte)`: ASCII letters only.
pub fn upper(byte: u8) -> u8 {
    byte.to_ascii_uppercase()
}

/// `(byte) text.charAt(0)`: the low byte of the first UTF-16 unit, `None`
/// for an empty text.
pub fn first_byte(text: &str) -> Option<u8> {
    text.encode_utf16().next().map(|unit| unit as u8)
}

/// One SNP of the map (`Snp`).
#[derive(Clone, Debug, PartialEq)]
pub struct Snp {
    pub name: String,
    pub chrom: String,
    pub pos: i32,
    /// Upper-cased.
    pub allele1: u8,
    /// Upper-cased; the allele `maf` is the frequency of.
    pub allele2: u8,
    pub maf: f64,
    /// As given (`null` is an empty list).
    pub panels: Vec<String>,
    /// Homozygous allele 1, heterozygous, homozygous allele 2.
    pub genotypes: [DiploidGenotype; 3],
}

impl Snp {
    /// `new Snp(...)`: alleles upper-cased, then the genotypes of
    /// `(a1, a1)`, `(a1, a2)` and `(a2, a2)` from the bytes as given, the
    /// first that has none failing.
    pub fn new(
        name: String,
        chrom: String,
        pos: i32,
        a1: u8,
        a2: u8,
        maf: f64,
        panels: Vec<String>,
    ) -> Result<Self> {
        let genotype = |x, y| DiploidGenotype::from_bases(x, y).map_err(Error::Metric);
        let genotypes = [genotype(a1, a1)?, genotype(a1, a2)?, genotype(a2, a2)?];
        Ok(Self {
            name,
            chrom,
            pos,
            allele1: upper(a1),
            allele2: upper(a2),
            maf,
            panels,
            genotypes,
        })
    }

    /// `compareTo`: the contig by `String.compareTo`, then the position.
    pub fn compare(&self, other: &Snp) -> Ordering {
        java_compare(&self.chrom, &other.chrom).then(self.pos.cmp(&other.pos))
    }

    /// `getAlleleString`: allele 1, then allele 2 in lower case (`Ga`).
    pub fn alleles_text(&self) -> String {
        format!(
            "{}{}",
            char::from(self.allele1),
            char::from(self.allele2.to_ascii_lowercase())
        )
    }

    /// `toString`: `CONTIG:POS`.
    pub fn locus(&self) -> String {
        format!("{}:{}", self.chrom, self.pos)
    }
}

/// One block of SNPs in linkage (`HaplotypeBlock`).
#[derive(Clone, Debug, PartialEq)]
pub struct HaplotypeBlock {
    pub maf: f64,
    /// Hardy-Weinberg frequencies of the three diploid haplotypes.
    pub freqs: [f64; 3],
    pub chrom: String,
    pub start: i32,
    pub end: i32,
    /// The slot of the SNP at `start` when it was added (`firstSnp`).
    pub first_snp: usize,
    /// One slot per name, in the order the names were first added; a
    /// name added again takes its slot.
    snps: Vec<Snp>,
    by_name: HashMap<String, usize>,
}

impl HaplotypeBlock {
    /// `new HaplotypeBlock(maf)`: frequencies computed as Picard computes
    /// them, `(1-m)(1-m)`, `(1-m) m 2`, `m m`.
    pub fn new(maf: f64) -> Self {
        let major = 1.0 - maf;
        Self {
            maf,
            freqs: [major * major, major * maf * 2.0, maf * maf],
            chrom: String::new(),
            start: 0,
            end: 0,
            first_snp: 0,
            snps: Vec::new(),
            by_name: HashMap::new(),
        }
    }

    /// `addSnp`: the first SNP sets the contig; a later one on another
    /// contig fails; a name added again replaces the earlier SNP. `start`
    /// and `end` keep every position added, replaced ones included.
    pub fn add_snp(&mut self, snp: Snp) -> Result<()> {
        if self.snps.is_empty() {
            self.chrom.clone_from(&snp.chrom);
            self.start = snp.pos;
            self.end = snp.pos;
            self.first_snp = 0;
        } else if self.chrom != snp.chrom {
            return Err(Error::Metric(format!(
                "Snp chromosome {} does not agree with chromosome of existing snp(s): {}",
                snp.chrom, self.chrom
            )));
        } else {
            let slot = self
                .by_name
                .get(&snp.name)
                .copied()
                .unwrap_or(self.snps.len());
            if snp.pos < self.start {
                self.start = snp.pos;
                self.first_snp = slot;
            }
            if snp.pos > self.end {
                self.end = snp.pos;
            }
        }
        match self.by_name.get(&snp.name) {
            Some(&slot) => self.snps[slot] = snp,
            None => {
                self.by_name.insert(snp.name.clone(), self.snps.len());
                self.snps.push(snp);
            }
        }
        Ok(())
    }

    /// The number of SNPs (`size`).
    pub fn len(&self) -> usize {
        self.snps.len()
    }

    pub fn is_empty(&self) -> bool {
        self.snps.is_empty()
    }

    /// The SNP in `slot`.
    pub fn snp(&self, slot: usize) -> &Snp {
        &self.snps[slot]
    }

    /// The SNP called `name` (`getSnp`).
    pub fn snp_named(&self, name: &str) -> Option<&Snp> {
        self.by_name.get(name).map(|&slot| &self.snps[slot])
    }

    /// Slots in the order `snpsByName.values()` iterates them.
    pub fn slots_in_name_order(&self) -> Result<Vec<usize>> {
        let names: Vec<&str> = self.snps.iter().map(|s| s.name.as_str()).collect();
        java_name_order(&names, "SNP names in one haplotype block")
    }

    /// The SNPs in `HashMap<String, Snp>` order of their names
    /// (`getSnps`).
    pub fn snps_in_name_order(&self) -> Result<Vec<&Snp>> {
        Ok(self
            .slots_in_name_order()?
            .into_iter()
            .map(|slot| &self.snps[slot])
            .collect())
    }

    /// The SNPs as a `TreeSet<Snp>` holds them.
    pub fn snps_sorted(&self) -> Vec<&Snp> {
        let mut snps: Vec<&Snp> = self.snps.iter().collect();
        snps.sort_by(|a, b| a.compare(b));
        snps
    }

    /// `compareTo`: the contig by `String.compareTo`, then start, then end.
    pub fn compare(&self, other: &HaplotypeBlock) -> Ordering {
        java_compare(&self.chrom, &other.chrom)
            .then(self.start.cmp(&other.start))
            .then(self.end.cmp(&other.end))
    }
}

/// A haplotype map: its SAM header and its blocks.
#[derive(Clone, Debug, Default)]
pub struct HaplotypeMap {
    pub header: Header,
    /// In the order `getHaplotypes` lists them.
    pub blocks: Vec<HaplotypeBlock>,
    /// `chrom:pos` to the block and slot holding the SNP there.
    by_locus: HashMap<(String, i32), (usize, usize)>,
}

impl HaplotypeMap {
    /// `new HaplotypeMap(header)`: no block.
    pub fn new(header: Header) -> Self {
        Self {
            header,
            blocks: Vec::new(),
            by_locus: HashMap::new(),
        }
    }

    /// `new HaplotypeMap(File)`: the VCF form for a name ending in `.vcf`,
    /// `.vcf.gz` or `.bcf`, else the text form.
    pub fn read(path: &Path) -> Result<Self> {
        if is_variant_file(path) {
            vcf_form::read(path)
        } else {
            text::read(path)
        }
    }

    /// `addHaplotype`: the block is listed, then each SNP in name order is
    /// indexed by its locus and placed on the header's contigs. A second
    /// SNP at one locus fails, as does a contig the header lacks.
    pub fn add_haplotype(&mut self, block: HaplotypeBlock) -> Result<()> {
        let index = self.blocks.len();
        let slots = block.slots_in_name_order()?;
        self.blocks.push(block);
        for slot in slots {
            let snp = &self.blocks[index].snps[slot];
            let key = (snp.chrom.clone(), snp.pos);
            if self.by_locus.contains_key(&key) {
                return Err(Error::Metric(format!(
                    "Same snp name cannot be used twice{}",
                    snp.locus()
                )));
            }
            self.by_locus.insert(key, (index, slot));
            if self.header.sequence_index(&snp.chrom).is_none() {
                return Err(Error::Metric(format!(
                    "Cannot add interval {}:{}-{}\t+\t{}, contig not in header",
                    snp.chrom, snp.pos, snp.pos, snp.name
                )));
            }
        }
        Ok(())
    }

    /// The block holding a SNP at `chrom:pos` (`getHaplotype(chrom, pos)`).
    pub fn haplotype_at(&self, chrom: &str, pos: i32) -> Option<usize> {
        self.snp_at(chrom, pos).map(|(block, _)| block)
    }

    /// The block and slot of the SNP at `chrom:pos` (`getSnp`).
    pub fn snp_at(&self, chrom: &str, pos: i32) -> Option<(usize, usize)> {
        self.by_locus.get(&(chrom.to_owned(), pos)).copied()
    }

    /// The SNP a pair from [`HaplotypeMap::snp_at`] names.
    pub fn snp(&self, (block, slot): (usize, usize)) -> &Snp {
        &self.blocks[block].snps[slot]
    }

    /// Every SNP as `new TreeSet<>(getAllSnps())` iterates them.
    pub fn all_snps_sorted(&self) -> Vec<(usize, usize)> {
        let mut all: Vec<(usize, usize)> = self.by_locus.values().copied().collect();
        all.sort_by(|&a, &b| self.snp(a).compare(self.snp(b)));
        all
    }

    /// `getIntervalList().sorted()`: one locus per SNP as the `@SQ` index
    /// and the position, by index then position.
    pub fn intervals(&self) -> Vec<(usize, i32)> {
        let mut loci: Vec<(usize, i32)> = self
            .by_locus
            .keys()
            .filter_map(|(chrom, pos)| Some((self.header.sequence_index(chrom)?, *pos)))
            .collect();
        loci.sort_unstable();
        loci.dedup();
        loci
    }

    /// The header's `@SQ` lines up to the last one a SNP lies on.
    pub fn active_dictionary(&self) -> &[Sequence] {
        let last = self
            .by_locus
            .keys()
            .filter_map(|(chrom, _)| self.header.sequence_index(chrom))
            .max();
        last.map_or(&[], |last| &self.header.sequences[..=last])
    }
}

/// `names` (no repeats, in insertion order) in the order a
/// `HashMap<String, _>` of them iterates. A bin that turns into a tree
/// fails, naming `what`: Picard's order then follows the tree.
pub fn java_name_order(names: &[&str], what: &str) -> Result<Vec<usize>> {
    let hashes: Vec<i32> = names
        .iter()
        .map(|name| crate::java::string_hash_code(name))
        .collect();
    crate::java::hash_map_order_checked(&hashes).ok_or_else(|| {
        Error::Metric(format!(
            "{} {what}: Picard's order of them depends on a HashMap tree bin, which \
             bammetrics does not reproduce",
            names.len()
        ))
    })
}

/// `VcfUtils.isVariantFile`: the name ends in `.vcf`, `.vcf.gz` or `.bcf`.
pub fn is_variant_file(path: &Path) -> bool {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    [".vcf", ".vcf.gz", ".bcf"]
        .iter()
        .any(|suffix| name.ends_with(suffix))
}

/// `File.getAbsolutePath` of `path`, as the map's errors print it.
pub(crate) fn absolute_text(path: &Path) -> String {
    crate::compare_metrics::JavaFile::new(&path.to_string_lossy()).absolute
}
