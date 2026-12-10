//! Writing a haplotype map: the text form as `HaplotypeMap.writeToFile`
//! writes it, and the VCF form as `writeAsVcf` writes it.
//!
//! Text form: the SAM header (`@HD VN:1.6` first), the column line, then
//! one row per SNP sorted by `@SQ` index, position, name, alleles, MAF,
//! anchor (none first) and panels. A block's SNPs are taken in `TreeSet`
//! order: the first has no anchor, each later one names the first. The
//! MAF is printed by `FormatUtil` (6 fraction digits, `?` for NaN and the
//! infinities), the panels sorted and joined by `,`. A name ending in `.gz`
//! is written as BGZF, which `GZIPInputStream` reads.
//!
//! VCF form, in Picard's order of failures, none leaving a file: the
//! reference needs its `.fai` (else `Problem writing haplotype map to
//! OUTPUT`); the output name gives the format; a plain `.vcf` needs the
//! `.dict` beside the reference for its `.idx`; every SNP, in `TreeSet`
//! order, needs one allele equal to the reference base (IUPAC masks,
//! case ignored); then each record is built, block by block. A `.bcf` name
//! is refused before any file is made (docs/07 R15). The records are
//! sorted by the map's contig order and position. Where allele 1 is the
//! reference base, REF is allele 2, ALT allele 1 and AF `1 - maf`, as
//! Picard writes them. A block of two SNPs or more is phased, `PS` the
//! position of its first SNP.

use std::cmp::Ordering;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::{HaplotypeMap, Snp, absolute_text};
use crate::error::{Error, Result};
use crate::indexed_fasta::{self, IndexedFasta, Opened};
use crate::metrics_file::format_double;
use crate::sequence::bases_equal;
use crate::vcf::format_vcf_double;
use crate::vcf::{Contig, Count, StructuredLine, VcfHeader, java_compare};
use crate::vcf_writer::{VcfFormat, VcfOptions, VcfWriter};

/// The sample of the VCF form.
pub const HET_GENOTYPE_FOR_PHASING: &str = "HetGenotypeForPhasing";

/// The column line of the text form.
pub const COLUMNS_LINE: &str =
    "#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS";

/// One row of the text form (`HaplotypeMapFileEntry`).
struct Entry<'a> {
    snp: &'a Snp,
    anchor: Option<&'a str>,
    panels: String,
}

/// `Double.compare`.
fn java_double_compare(a: f64, b: f64) -> Ordering {
    if a < b {
        return Ordering::Less;
    }
    if a > b {
        return Ordering::Greater;
    }
    let bits = |x: f64| {
        if x.is_nan() {
            f64::NAN.to_bits() as i64
        } else {
            x.to_bits() as i64
        }
    };
    bits(a).cmp(&bits(b))
}

impl HaplotypeMap {
    /// The text form, every line ended by `\n`.
    pub fn text(&self) -> String {
        let index = |chrom: &str| self.header.sequence_index(chrom).map_or(-1, |i| i as i64);
        let mut entries: Vec<Entry> = Vec::new();
        for block in &self.blocks {
            let mut anchor: Option<&str> = None;
            for snp in block.snps_sorted() {
                let mut panels = snp.panels.clone();
                panels.sort_by(|a, b| java_compare(a, b));
                entries.push(Entry {
                    snp,
                    anchor,
                    panels: panels.join(","),
                });
                if anchor.is_none() {
                    anchor = Some(&snp.name);
                }
            }
        }
        entries.sort_by(|x, y| {
            let (a, b) = (x.snp, y.snp);
            index(&a.chrom)
                .cmp(&index(&b.chrom))
                .then(a.pos.cmp(&b.pos))
                .then_with(|| java_compare(&a.name, &b.name))
                .then((a.allele1 as i8).cmp(&(b.allele1 as i8)))
                .then((a.allele2 as i8).cmp(&(b.allele2 as i8)))
                .then_with(|| java_double_compare(a.maf, b.maf))
                .then_with(|| match (x.anchor, y.anchor) {
                    (Some(p), Some(q)) => java_compare(p, q),
                    (Some(_), None) => Ordering::Greater,
                    (None, Some(_)) => Ordering::Less,
                    (None, None) => Ordering::Equal,
                })
                .then_with(|| java_compare(&x.panels, &y.panels))
        });
        let mut text = self.header.encode();
        text.push_str(COLUMNS_LINE);
        text.push('\n');
        for entry in entries {
            let snp = entry.snp;
            text.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                snp.chrom,
                snp.pos,
                snp.name,
                char::from(snp.allele1),
                char::from(snp.allele2),
                format_double(snp.maf),
                entry.anchor.unwrap_or(""),
                entry.panels
            ));
        }
        text
    }

    /// Write the text form to `path` (BGZF for a `.gz` name) through a
    /// temporary name; `inputs` are files it may not replace.
    pub fn write_text(&self, path: &Path, inputs: &[PathBuf]) -> Result<()> {
        let text = self.text();
        crate::interval_ops::write_text(path, inputs, |out: &mut dyn Write| {
            out.write_all(text.as_bytes()).map_err(Error::Record)
        })
    }

    /// The VCF header `writeAsVcf` writes: the contigs of the map's
    /// dictionary (with `assembly` from the reference's file name) and the
    /// reference as `file://` and its absolute path.
    pub fn vcf_header(&self, reference: &Path) -> Result<VcfHeader> {
        let name = reference
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let assembly = reference_assembly(&name);
        let mut text = String::from("##fileformat=VCFv4.2\n");
        text.push_str(
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT \
             allele, in the same order as listed\">\n",
        );
        text.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        for sequence in &self.header.sequences {
            text.push_str(&format!(
                "##contig=<ID={},length={}",
                sequence.name, sequence.length
            ));
            if let Some(assembly) = assembly {
                text.push_str(&format!(",assembly={assembly}"));
            }
            text.push_str(">\n");
        }
        text.push_str(&format!(
            "##reference=file://{}\n",
            absolute_text(reference)
        ));
        text.push_str("##source=HaplotypeMap::writeAsVcf\n");
        text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
        text.push_str(HET_GENOTYPE_FOR_PHASING);
        text.push('\n');
        // Built by Picard, not read: the codec's repair of the standard PS
        // line (an Integer) does not apply.
        let mut header = VcfHeader::read(&mut text.as_bytes()).map_err(Error::Metric)?;
        header.add_if_absent(StructuredLine::Format {
            id: "PS".to_owned(),
            number: Count::Fixed(1),
            ty: "String".to_owned(),
            description: "Phase-set identifier for phased genotypes.".to_owned(),
        });
        Ok(header)
    }

    /// `asVcf`, then the sort of `writeAsVcf`: every record line.
    pub fn vcf_lines(&self, reference: &mut IndexedFasta) -> Result<Vec<String>> {
        let mut allele1_is_reference = std::collections::HashMap::new();
        for at in self.all_snps_sorted() {
            let snp = self.snp(at);
            let base = reference_base(reference, snp)?;
            let matches = if bases_equal(base, snp.allele1) {
                true
            } else if bases_equal(base, snp.allele2) {
                false
            } else {
                return Err(Error::Metric(format!(
                    "One of the two alleles should agree with the reference: {}",
                    snp.locus()
                )));
            };
            allele1_is_reference.insert(at, matches);
        }
        let mut records: Vec<(usize, i32, String)> = Vec::new();
        for (index, block) in self.blocks.iter().enumerate() {
            let snps = block.snps_sorted();
            let Some(anchor) = snps.first().map(|s| s.pos) else {
                continue;
            };
            for snp in &snps {
                let slot = self.snp_at(&snp.chrom, snp.pos).map_or(0, |(_, s)| s);
                let swap = allele1_is_reference[&(index, slot)];
                let (reference, alternate, maf) = if swap {
                    (snp.allele2, snp.allele1, 1.0 - snp.maf)
                } else {
                    (snp.allele1, snp.allele2, snp.maf)
                };
                for allele in [reference, alternate] {
                    if !matches!(
                        allele.to_ascii_uppercase(),
                        b'A' | b'C' | b'G' | b'T' | b'N'
                    ) {
                        return Err(Error::Metric(format!(
                            "Unexpected base in allele bases '{}'",
                            char::from(allele.to_ascii_uppercase())
                        )));
                    }
                }
                let (reference, alternate) = (
                    reference.to_ascii_uppercase(),
                    alternate.to_ascii_uppercase(),
                );
                if reference == alternate {
                    return Err(Error::Metric(format!(
                        "Duplicate allele added to VariantContext: {}",
                        char::from(alternate)
                    )));
                }
                let genotype = if snps.len() > 1 {
                    format!("GT:PS\t{}:{anchor}", if swap { "1|0" } else { "0|1" })
                } else {
                    "GT\t0/1".to_owned()
                };
                let contig = self.header.sequence_index(&snp.chrom).unwrap_or(usize::MAX);
                records.push((
                    contig,
                    snp.pos,
                    format!(
                        "{}\t{}\t{}\t{}\t{}\t.\t.\tAF={}\t{genotype}",
                        snp.chrom,
                        snp.pos,
                        snp.name,
                        char::from(reference),
                        char::from(alternate),
                        format_vcf_double(maf)
                    ),
                ));
            }
        }
        records.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        Ok(records.into_iter().map(|(_, _, line)| line).collect())
    }

    /// `writeAsVcf(output, reference)` with the order of failures of the
    /// module doc; `output` and its index are renamed into place together.
    pub fn write_vcf(&self, output: &Path, reference: &Path, options: VcfOptions) -> Result<()> {
        let problem = || {
            Error::Metric(format!(
                "Problem writing haplotype map to {}",
                output.display()
            ))
        };
        if !reference.is_file() {
            return Err(problem());
        }
        let mut fasta = match indexed_fasta::open(reference).map_err(|_| problem())? {
            Opened::Indexed(fasta) => fasta,
            Opened::Unindexed { .. } => return Err(problem()),
        };
        let format = VcfFormat::of(output).map_err(|_| Error::Metric(NO_FORMAT.to_owned()))?;
        let dictionary: Option<Arc<crate::vcf::Dictionary>> = fasta.dictionary().map(|header| {
            Arc::new(
                header
                    .sequences
                    .iter()
                    .map(|s| Contig {
                        name: s.name.clone(),
                        length: Some(i64::from(s.length)),
                    })
                    .collect(),
            )
        });
        if format == VcfFormat::Plain && dictionary.is_none() {
            return Err(Error::Metric(
                "A reference dictionary is required for creating Tribble indices on the fly"
                    .to_owned(),
            ));
        }
        let header = self.vcf_header(reference)?;
        let lines = self.vcf_lines(&mut fasta)?;
        if format == VcfFormat::Bcf {
            return Err(Error::Usage(BCF_REFUSAL.to_owned()));
        }
        let mut writer = VcfWriter::create_indexed_by(
            output,
            Arc::new(header),
            VcfOptions {
                index: true,
                md5: false,
                ..options
            },
            dictionary,
        )?;
        if format == VcfFormat::Bgzf && fasta.dictionary().is_none() {
            writer.index_without_dictionary();
        }
        for line in &lines {
            writer.write_encoded(line)?;
        }
        writer.finish()?;
        Ok(())
    }
}

/// htsjdk's `VariantContextWriterBuilder` given a name of no VCF kind.
pub const NO_FORMAT: &str = "Output format type is not set, or could not be inferred from the \
                             output path. If a path was used, does it have a valid VCF \
                             extension (.vcf, .vcf.gz, .vcf.bgz, .bcf)?";

/// Why a `.bcf` OUTPUT is refused (docs/07 R15).
pub const BCF_REFUSAL: &str = "ConvertHaplotypeDatabaseToVcf writes VCF text: the PS values are \
                               Integers under a String header, which BCF cannot hold (Picard \
                               fails with a ClassCastException)";

/// `VCFUtils.getReferenceAssembly` of the reference's file name.
pub fn reference_assembly(name: &str) -> Option<&'static str> {
    if name.contains("b37") || name.contains("v37") {
        Some("b37")
    } else if name.contains("b36") {
        Some("b36")
    } else if name.contains("hg18") {
        Some("hg18")
    } else if name.contains("hg19") {
        Some("hg19")
    } else if name.contains("hg38") {
        Some("hg38")
    } else {
        None
    }
}

/// `getSubsequenceAt(chrom, pos, pos).getBases()[0]`, with htsjdk's
/// failures. A position below 1 reads the byte before the contig in
/// htsjdk, a line end or a header character that matches no allele; here
/// it is a byte that matches none.
pub(crate) fn reference_base(reference: &mut IndexedFasta, snp: &Snp) -> Result<u8> {
    let Some(index) = reference.find(&snp.chrom) else {
        return Err(Error::Metric(format!(
            "Unable to find entry for contig: {}",
            snp.chrom
        )));
    };
    let length = reference.entries()[index].length;
    if i64::from(snp.pos) > length {
        return Err(Error::Metric(
            "Query asks for data past end of contig".to_owned(),
        ));
    }
    if snp.pos < 1 {
        return Ok(b'\n');
    }
    let mut base = None;
    reference.subsequence(
        index,
        i64::from(snp.pos),
        i64::from(snp.pos),
        false,
        |piece| {
            if base.is_none() {
                base = piece.first().copied();
            }
        },
    )?;
    Ok(base.unwrap_or(b'\n'))
}
