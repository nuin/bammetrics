//! `MendelianViolationDetector.accumulate`: each record judged for each
//! trio in PED order, the counts of each trio and the violation records
//! of each family.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use super::Options;
use crate::error::Result;
use crate::pedigree::Sex;
use crate::vcf::{Genotype, GenotypeType, Variant, VariantType, VcfHeader};

/// One trio whose three samples are in the VCF.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trio {
    pub family: String,
    pub mother: String,
    pub father: String,
    pub offspring: String,
    pub sex: Sex,
    /// The VCF sample columns of mother, father and offspring.
    pub columns: [usize; 3],
}

/// One pseudo-autosomal region, 1-based and inclusive.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Par {
    pub contig: String,
    pub start: i32,
    pub end: i32,
}

/// The `@MergeByAdding` counts of one trio.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub variant_sites: i64,
    pub diploid_denovo: i64,
    pub homvar_homvar_het: i64,
    pub homref_homvar_hom: i64,
    pub hom_het_hom: i64,
    pub haploid_denovo: i64,
    pub haploid_other: i64,
    pub other: i64,
}

impl Counts {
    /// `calculateDerivedFields`: the seven violation counts.
    pub fn total_violations(&self) -> i64 {
        self.diploid_denovo
            + self.homvar_homvar_het
            + self.homref_homvar_hom
            + self.hom_het_hom
            + self.haploid_denovo
            + self.haploid_other
            + self.other
    }
}

/// `MendelianViolationDetector.MendelianViolation`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    DiploidDenovo,
    HomVarHomVarHet,
    HomRefHomVarHom,
    HomHetHom,
    HaploidDenovo,
    HaploidOther,
    Other,
}

impl Kind {
    /// `Enum.name()`, the `MV` value.
    pub fn name(self) -> &'static str {
        match self {
            Self::DiploidDenovo => "Diploid_Denovo",
            Self::HomVarHomVarHet => "HomVar_HomVar_Het",
            Self::HomRefHomVarHom => "HomRef_HomVar_Hom",
            Self::HomHetHom => "Hom_Het_Hom",
            Self::HaploidDenovo => "Haploid_Denovo",
            Self::HaploidOther => "Haploid_Other",
            Self::Other => "Other",
        }
    }
}

/// One violation record of a family: its place in the `TreeSet` order of
/// `VariantContextComparator` and its line, cut to the trio.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Violation {
    /// The contig's place among the `##contig` lines.
    pub rank: u32,
    pub start: i64,
    /// The trio of [`Detector::trios`] it was found in.
    pub trio: usize,
    /// The record's site columns with `MV` and the `*_Orig` keys added to
    /// `INFO`, `FORMAT`, then the genotype columns of the trio's distinct
    /// samples in the order mother, father, offspring.
    pub line: String,
}

/// The violations of each family, keyed by family id.
pub type Violations = HashMap<String, Vec<Violation>>;

/// The detector over one VCF header.
pub struct Detector {
    trios: Vec<Trio>,
    counts: Vec<Counts>,
    skip: HashSet<String>,
    male: HashSet<String>,
    female: HashSet<String>,
    par: Vec<Par>,
    min_gq: i64,
    min_dp: i64,
    min_het_fraction: f64,
    /// Contig name: its place among the `##contig` lines and its length.
    contigs: HashMap<String, (u32, i64)>,
    samples: usize,
    violations: Option<Violations>,
}

/// A Java exception thrown while a record is judged.
fn thrown(class: &str, message: impl std::fmt::Display) -> String {
    format!("{class}: {message}")
}

fn out_of_bounds(index: usize, length: usize) -> String {
    thrown(
        "java.lang.IndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

/// `Genotype.getAllele(i)`.
fn allele(g: &Genotype, i: usize) -> std::result::Result<Option<usize>, String> {
    g.alleles
        .get(i)
        .copied()
        .ok_or_else(|| out_of_bounds(i, g.alleles.len()))
}

fn is_called(g: &Genotype) -> bool {
    !matches!(g.kind(), GenotypeType::NoCall | GenotypeType::Unavailable)
}

fn is_hom(g: &Genotype) -> bool {
    matches!(g.kind(), GenotypeType::HomRef | GenotypeType::HomVar)
}

/// `Genotype.isHetNonRef`: a het whose first two alleles are alternates.
fn is_het_non_ref(g: &Genotype) -> bool {
    g.is_het() && g.alleles.len() >= 2 && g.alleles[0] != Some(0) && g.alleles[1] != Some(0)
}

impl Detector {
    pub fn new(
        opts: &Options,
        header: &Arc<VcfHeader>,
        trios: Vec<Trio>,
        par: Vec<Par>,
        keep_violations: bool,
    ) -> Result<Self> {
        let dictionary = header.dictionary().ok_or_else(|| {
            crate::error::Error::Metric(
                "the VCF has no ##contig line (Picard's VariantProcessor fails with a \
                 NullPointerException)"
                    .to_owned(),
            )
        })?;
        let mut contigs = HashMap::new();
        for (rank, contig) in dictionary.iter().enumerate() {
            contigs
                .entry(contig.name.clone())
                .or_insert((rank as u32, contig.length.unwrap_or(0)));
        }
        Ok(Self {
            counts: vec![Counts::default(); trios.len()],
            trios,
            skip: opts.skip.clone(),
            male: opts.male.clone(),
            female: opts.female.clone(),
            par,
            min_gq: i64::from(opts.min_gq),
            min_dp: i64::from(opts.min_dp),
            min_het_fraction: opts.min_het_fraction,
            contigs,
            samples: header.samples().len(),
            violations: keep_violations.then(HashMap::new),
        })
    }

    pub fn trios(&self) -> &[Trio] {
        &self.trios
    }

    /// The trios, their counts and the violations of each family.
    pub fn finish(self) -> (Vec<Trio>, Vec<Counts>, Violations) {
        (self.trios, self.counts, self.violations.unwrap_or_default())
    }

    /// Judge one line of the VCF; a header line is skipped. A record that
    /// Picard's segment queries do not find (a contig without a
    /// `##contig` line or its length, a position outside 1 to the length)
    /// is skipped.
    pub fn accept_line(&mut self, line: &str) -> std::result::Result<(), String> {
        self.accept_line_with_side(line, None)
    }

    /// [`Detector::accept_line`] with the record's BCF side record, whose
    /// stored `GQ` the `MIN_GQ` test reads: the line prints at most 99.
    pub fn accept_line_with_side(
        &mut self,
        line: &str,
        side: Option<&crate::bcf::SideRecord>,
    ) -> std::result::Result<(), String> {
        if line.starts_with('#') {
            return Ok(());
        }
        let contig = line.split('\t').next().unwrap_or_default();
        let Some(&(rank, length)) = self.contigs.get(contig) else {
            return Ok(());
        };
        let vc = crate::vcf::variant_from_stream_line(line, side, self.samples)?;
        if vc.start < 1 || vc.start > length {
            return Ok(());
        }
        self.accept(&vc, rank, line)
    }

    /// `accumulate` for one record.
    fn accept(&mut self, vc: &Variant, rank: u32, line: &str) -> std::result::Result<(), String> {
        if vc.filtered || vc.kind() == VariantType::NoVariation || self.skip.contains(&vc.contig) {
            return Ok(());
        }
        let place = |message: String| format!("{}:{}: {message}", vc.contig, vc.start);
        for t in 0..self.trios.len() {
            let found = self.judge(vc, t).map_err(place)?;
            let Some(kind) = found else { continue };
            if let Some(violations) = &mut self.violations {
                let trio = &self.trios[t];
                violations
                    .entry(trio.family.clone())
                    .or_default()
                    .push(Violation {
                        rank,
                        start: vc.start,
                        trio: t,
                        line: cut_line(line, trio, kind),
                    });
            }
        }
        Ok(())
    }

    /// One trio at one record: the counts added, the violation found.
    fn judge(&mut self, vc: &Variant, t: usize) -> std::result::Result<Option<Kind>, String> {
        let trio = &self.trios[t];
        let [mom, dad, kid] = trio.columns.map(|c| &vc.genotypes[c]);
        let trio_genotypes = [mom, dad, kid];
        // A no-call allele has no bases: length 0.
        let one_base = |a: &Option<usize>| {
            a.is_some_and(|i| vc.alleles[i].len() == 1 && !vc.alleles[i].symbolic)
        };
        let reference = &vc.alleles[0];
        if trio_genotypes.iter().any(|g| is_het_non_ref(g))
            || reference.len() != 1
            || reference.symbolic
            || trio_genotypes
                .iter()
                .any(|g| g.alleles.iter().any(|a| !one_base(a)))
        {
            return Ok(None);
        }
        let mut alleles: HashSet<usize> = HashSet::from([0]);
        alleles.extend(
            trio_genotypes
                .iter()
                .flat_map(|g| g.alleles.iter().flatten()),
        );
        if alleles.len() > 2 {
            return Ok(None);
        }
        if !trio_genotypes
            .iter()
            .any(|g| is_called(g) && !g.is_hom_ref())
        {
            return Ok(None);
        }
        if kid.is_het() {
            let Some(ad) = &kid.ad else {
                return Ok(None);
            };
            let mut depths = Vec::with_capacity(kid.alleles.len());
            for a in kid.alleles.iter().flatten() {
                depths.push(*ad.get(*a).ok_or_else(|| {
                    thrown(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {a} out of bounds for length {}", ad.len()),
                    )
                })? as i32);
            }
            let (a, b) = (depths[0], depths[1]);
            let fraction = f64::from(a.min(b)) / f64::from(a.wrapping_add(b));
            if fraction < self.min_het_fraction {
                return Ok(None);
            }
        }
        let mut haploid = false;
        let mut parent: Option<&Genotype> = None;
        // A female offspring, or a male one inside a PAR, stays diploid.
        if self.female.contains(&vc.contig)
            && trio.sex != Sex::Unknown
            && trio.sex != Sex::Female
            && !self.in_par(&vc.contig, vc.start)
        {
            haploid = true;
            parent = Some(mom);
        }
        if self.male.contains(&vc.contig) {
            if trio.sex != Sex::Male {
                return Ok(None);
            }
            haploid = true;
            parent = Some(dad);
        }
        let gq_low = |g: &Genotype| g.is_no_call() || g.gq < self.min_gq;
        if let Some(p) = parent.filter(|_| haploid) {
            if gq_low(p) {
                return Ok(None);
            }
        } else if gq_low(mom) || gq_low(dad) {
            return Ok(None);
        }
        if kid.is_no_call() {
            return Ok(None);
        }
        if mom.is_hom_ref() && dad.is_hom_ref() && !kid.is_hom_ref() {
            let pl = kid.pl.as_ref().ok_or_else(|| {
                thrown(
                    "java.lang.NullPointerException",
                    "the offspring's genotype has no PL (Picard reads PL[0] of a de novo \
                     candidate)",
                )
            })?;
            if pl[0] < self.min_gq {
                return Ok(None);
            }
        } else if kid.gq < self.min_gq {
            return Ok(None);
        }
        let dp_low = |g: &Genotype| g.dp < self.min_dp;
        if let Some(p) = parent.filter(|_| haploid) {
            if dp_low(kid) || dp_low(p) {
                return Ok(None);
            }
        } else if dp_low(kid) || dp_low(mom) || dp_low(dad) {
            return Ok(None);
        }
        let counts = &mut self.counts[t];
        counts.variant_sites += 1;
        if let Some(p) = parent.filter(|_| haploid) {
            if kid.is_het() {
                return Ok(None);
            }
            let first = allele(kid, 0)?;
            if p.alleles.contains(&first) {
                return Ok(None);
            }
            return Ok(Some(if kid.is_hom_ref() {
                counts.haploid_other += 1;
                Kind::HaploidOther
            } else {
                counts.haploid_denovo += 1;
                Kind::HaploidDenovo
            }));
        }
        let (a1, a2) = (allele(kid, 0)?, allele(kid, 1)?);
        let (m, d) = (&mom.alleles, &dad.alleles);
        if (m.contains(&a1) && d.contains(&a2)) || (d.contains(&a1) && m.contains(&a2)) {
            return Ok(None);
        }
        let kind = if mom.is_hom_ref() && dad.is_hom_ref() && !kid.is_hom_ref() {
            counts.diploid_denovo += 1;
            Kind::DiploidDenovo
        } else if mom.is_hom_var() && dad.is_hom_var() && kid.is_het() {
            counts.homvar_homvar_het += 1;
            Kind::HomVarHomVarHet
        } else if is_hom(kid)
            && ((mom.is_hom_ref() && dad.is_hom_var()) || (mom.is_hom_var() && dad.is_hom_ref()))
        {
            counts.homref_homvar_hom += 1;
            Kind::HomRefHomVarHom
        } else if is_hom(kid) && ((is_hom(mom) && dad.is_het()) || (mom.is_het() && is_hom(dad))) {
            counts.hom_het_hom += 1;
            Kind::HomHetHom
        } else {
            counts.other += 1;
            Kind::Other
        };
        Ok(Some(kind))
    }

    /// `isInPseudoAutosomalRegion`.
    fn in_par(&self, contig: &str, start: i64) -> bool {
        self.par
            .iter()
            .any(|p| p.contig == contig && start >= i64::from(p.start) && start <= i64::from(p.end))
    }
}

/// The `INFO` keys the violation record sets: `MV`, then `AC_Orig`,
/// `AF_Orig` and `AN_Orig` from `AC`, `AF` and `AN` when the record has
/// them. Entries of those keys already in `INFO` are replaced.
fn edited_info(info: &str, kind: Kind) -> String {
    let entries: Vec<&str> = if info == "." || info.is_empty() {
        Vec::new()
    } else {
        info.split(';').collect()
    };
    fn key(entry: &str) -> &str {
        entry.split_once('=').map_or(entry, |(k, _)| k)
    }
    // `parseInfo` fills a map: a repeated key keeps its last value.
    let value_of = |name: &str| entries.iter().rev().copied().find(|e| key(e) == name);
    let mut set: Vec<String> = vec![format!("MV={}", kind.name())];
    for (from, to) in [("AC", "AC_Orig"), ("AF", "AF_Orig"), ("AN", "AN_Orig")] {
        if let Some(entry) = value_of(from) {
            set.push(match entry.split_once('=') {
                Some((_, value)) => format!("{to}={value}"),
                None => to.to_owned(),
            });
        }
    }
    let replaced = |entry: &&str| set.iter().any(|s| key(s) == key(entry));
    entries
        .iter()
        .filter(|e| !replaced(e))
        .map(|e| (*e).to_owned())
        .chain(set.iter().cloned())
        .collect::<Vec<String>>()
        .join(";")
}

/// The line of a violation: `INFO` edited, the genotype columns of the
/// trio's distinct samples in the order mother, father, offspring.
fn cut_line(line: &str, trio: &Trio, kind: Kind) -> String {
    let parts: Vec<&str> = line.split('\t').collect();
    let mut out = String::with_capacity(line.len().min(4096));
    for (i, part) in parts.iter().take(9).enumerate() {
        if i > 0 {
            out.push('\t');
        }
        if i == 7 {
            out.push_str(&edited_info(part, kind));
        } else {
            out.push_str(part);
        }
    }
    for column in distinct(trio) {
        out.push('\t');
        out.push_str(parts.get(9 + trio.columns[column]).copied().unwrap_or("."));
    }
    out
}

/// The places (0 mother, 1 father, 2 offspring) of the trio's distinct
/// sample names, first of each kept.
pub fn distinct(trio: &Trio) -> Vec<usize> {
    let names = [&trio.mother, &trio.father, &trio.offspring];
    (0..3)
        .filter(|&i| !names[..i].contains(&names[i]))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn info_gets_mv_and_the_original_counts() {
        assert_eq!(
            edited_info("AC=1;AF=0.5;AN=2;DP=9", Kind::DiploidDenovo),
            "AC=1;AF=0.5;AN=2;DP=9;MV=Diploid_Denovo;AC_Orig=1;AF_Orig=0.5;AN_Orig=2"
        );
        assert_eq!(edited_info(".", Kind::Other), "MV=Other");
        assert_eq!(
            edited_info("MV=x;AC=1,2;AC_Orig=7;AF_Orig=3", Kind::HomHetHom),
            "AC=1,2;AF_Orig=3;MV=Hom_Het_Hom;AC_Orig=1,2"
        );
    }
}
