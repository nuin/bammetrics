//! `FingerprintChecker.loadFingerprints`: the genotypes of a VCF as one
//! fingerprint per sample, and `checkDictionaryGoodForFingerprinting`.
//!
//! Picard opens an index when one is beside the file and then queries each
//! SNP of the map in `TreeSet<Snp>` order, taking the first record over the
//! SNP that `subsetVCToMatchSnp` keeps; without an index it reads every
//! record in file order. bammetrics never opens the index: when one exists
//! (`.tbi` beside a block-compressed name, `.idx` beside any other), one
//! pass finds for each SNP the first record over it that the subset keeps,
//! and the records are then taken in SNP order. That is what the query
//! gives for an index that matches its file (docs/07, ruling R22).

use std::collections::{HashMap, HashSet};
use std::path::Path;

use noodles::sam;
use noodles::sam::header::record::value::map::reference_sequence::tag::MD5_CHECKSUM;

use crate::error::{Error, Result};
use crate::haplotype_map::{HaplotypeMap, Sequence, Snp, upper};
use crate::vcf::{Genotype, GenotypeType, Variant, VcfReader};

use super::{BlockOrder, Fingerprint, Probs};

/// `GenotypingErrorRate` of CheckFingerprint's checker: 0.01.
const GENOTYPING_ERROR_RATE: f64 = 0.01;

/// The `@SQ` lines of a SAM header as dictionary entries: name, length,
/// `M5`.
pub fn header_sequences(header: &sam::Header) -> Vec<Sequence> {
    header
        .reference_sequences()
        .iter()
        .map(|(name, map)| {
            let mut sequence = Sequence::new(
                &String::from_utf8_lossy(name),
                i32::try_from(map.length().get()).unwrap_or(i32::MAX),
            );
            if let Some(md5) = map.other_fields().get(&MD5_CHECKSUM) {
                sequence.attributes.push(("M5".to_owned(), md5.to_string()));
            }
            sequence
        })
        .collect()
}

/// A VCF's `##contig` lines as dictionary entries; a line without a length
/// has htsjdk's unknown length 0.
pub fn vcf_sequences(dictionary: &crate::vcf::Dictionary) -> Vec<Sequence> {
    dictionary
        .iter()
        .map(|c| {
            Sequence::new(
                &c.name,
                c.length.map_or(0, |l| i32::try_from(l).unwrap_or(i32::MAX)),
            )
        })
        .collect()
}

/// `checkDictionaryGoodForFingerprinting`: the file's dictionary must hold
/// at least the map's active dictionary (the map's `@SQ` lines up to the
/// last a SNP lies on) and begin with it. Picard compares names, lengths
/// and `M5`; a VCF's `##contig` lines give no `M5` here. A VCF without
/// `##contig` lines is Picard's `NullPointerException`, a sentence here.
pub fn check_dictionary(dict: Option<&[Sequence]>, map: &HaplotypeMap, path: &Path) -> Result<()> {
    let Some(dict) = dict else {
        return Err(Error::Metric(format!(
            "{} has no ##contig lines, so its dictionary cannot be checked against the haplotype map",
            path.display()
        )));
    };
    let active = map.active_dictionary();
    if dict.len() < active.len() {
        return Err(Error::Metric(
            "Dictionary on fingerprinted file smaller than that on Haplotype Database!".to_owned(),
        ));
    }
    let differ = || {
        Error::Metric(
            "Dictionary on fingerprinted file does not match dictionary in Haplotype Database."
                .to_owned(),
        )
    };
    let size = active.len().min(dict.len());
    if size == 0 {
        return Err(differ());
    }
    for (a, b) in active.iter().zip(dict).take(size) {
        if !a.same_as(b).map_err(Error::Metric)? {
            return Err(differ());
        }
    }
    Ok(())
}

/// What a record gives one sample after `subsetVCToMatchSnp`: the two
/// alleles (reference first, upper case) and the genotypes, each an
/// htsjdk genotype whose allele indices point into those two.
struct Usable {
    alleles: [u8; 2],
    genotypes: Vec<Genotype>,
}

/// Why a record is not used.
enum Skip {
    /// `subsetVCToMatchSnp` returned null.
    Null,
    /// An `IllegalArgumentException`: Picard skips the rest of the record
    /// (or, while querying an index, fails with the message).
    Illegal(String),
    /// A Java exception Picard does not catch: the run fails.
    Fatal(Error),
}

/// `AlleleSubsettingUtils.subsetVCToMatchSnp`.
fn subset(variant: &Variant, snp: &Snp) -> std::result::Result<Usable, Skip> {
    if variant.filtered {
        return Err(Skip::Null);
    }
    let reference = variant.reference();
    if reference.symbolic || reference.bases.len() != 1 {
        return Err(Skip::Null);
    }
    let ref_base = reference.bases.as_bytes()[0];
    let ref_allele = [snp.allele1, snp.allele2]
        .into_iter()
        .find(|&b| upper(b) == upper(ref_base))
        .ok_or(Skip::Null)?;
    let other = if snp.allele1 == ref_allele {
        snp.allele2
    } else {
        snp.allele1
    };
    let length_one = |a: &crate::vcf::Allele| !a.symbolic && a.bases.len() == 1;
    let alt = variant
        .alternates()
        .iter()
        .position(|a| length_one(a) && upper(a.bases.as_bytes()[0]) == upper(other));
    let biallelic = variant.alleles.len() == 2;
    if let Some(i) = alt {
        let alt_base = variant.alternates()[i].bases.as_bytes()[0];
        let genotypes = if biallelic {
            variant.genotypes.clone()
        } else {
            subset_genotypes(variant, i + 1)?
        };
        return Ok(Usable {
            alleles: [ref_base, alt_base],
            genotypes,
        });
    }
    let non_ref = variant
        .alternates()
        .iter()
        .position(|a| a.symbolic && a.bases == "<NON_REF>")
        .ok_or(Skip::Null)?;
    let genotypes = if biallelic {
        variant.genotypes.clone()
    } else {
        subset_genotypes(variant, non_ref + 1)?
    };
    // swapAlleles: `<NON_REF>` becomes the SNP's other allele.
    Ok(Usable {
        alleles: [ref_base, other],
        genotypes,
    })
}

/// `subsetAlleles(vc, [ref, alleles[keep]])` on the genotypes: each must
/// be diploid; a `PL` of other than three values is cut to the three of
/// the kept pair, less its minimum, and the genotype called from its first
/// minimum; any other genotype becomes `./.` without a `PL`.
fn subset_genotypes(variant: &Variant, keep: usize) -> std::result::Result<Vec<Genotype>, Skip> {
    let pair = keep * (keep + 1) / 2;
    let indices = [0, pair, pair + keep];
    let mut out = Vec::with_capacity(variant.genotypes.len());
    for g in &variant.genotypes {
        if g.alleles.len() != 2 {
            return Err(Skip::Illegal(
                "only implemented for ploidy 2 for now.".to_owned(),
            ));
        }
        let mut new = Genotype {
            alleles: vec![None, None],
            pl: None,
            ..g.clone()
        };
        if let Some(pl) = &g.pl
            && pl.len() != 3
        {
            let mut cut = [0i64; 3];
            for (cell, &i) in cut.iter_mut().zip(&indices) {
                *cell = *pl.get(i).ok_or_else(|| {
                    Skip::Fatal(Error::Metric(format!(
                        "{}:{}: a PL of {} values for {} alleles (Picard fails with an \
                         ArrayIndexOutOfBoundsException)",
                        variant.contig,
                        variant.start,
                        pl.len(),
                        variant.alleles.len()
                    )))
                })?;
            }
            let min = *cut.iter().min().expect("three values");
            for cell in &mut cut {
                *cell -= min;
            }
            let first_min = cut.iter().position(|&x| x == 0).expect("a minimum");
            new.alleles = match first_min {
                0 => vec![Some(0), Some(0)],
                1 => vec![Some(0), Some(1)],
                _ => vec![Some(1), Some(1)],
            };
            new.pl = Some(cut.to_vec());
        }
        out.push(new);
    }
    Ok(out)
}

/// `getFingerprintFromVc` for the samples in `samples` (indices into the
/// header's samples, `None` for a name the file lacks), in that order. A
/// skip of the record keeps what earlier samples got.
fn add_record(
    fingerprints: &mut [Fingerprint],
    samples: &[Option<usize>],
    names: &[String],
    variant: &Variant,
    map: &HaplotypeMap,
    order: &BlockOrder,
) -> std::result::Result<(), Skip> {
    let Ok(pos) = i32::try_from(variant.start) else {
        return Ok(());
    };
    let Some((block, slot)) = map.snp_at(&variant.contig, pos) else {
        return Ok(());
    };
    let snp = map.blocks[block].snp(slot);
    let usable = match subset(variant, snp) {
        Ok(usable) => usable,
        Err(Skip::Null) => return Ok(()),
        Err(other) => return Err(other),
    };
    if usable
        .alleles
        .iter()
        .any(|&b| b != snp.allele1 && b != snp.allele2)
    {
        return Err(Skip::Illegal(
            "Alleles do not match between database and file".to_owned(),
        ));
    }
    let key = order.key(block);
    for (fingerprint, (index, name)) in fingerprints.iter_mut().zip(samples.iter().zip(names)) {
        let Some(genotype) = index.and_then(|i| usable.genotypes.get(i)) else {
            return Err(Skip::Illegal(format!(
                "Cannot find sample {name} in provided file. "
            )));
        };
        if let Some(pl) = &genotype.pl {
            let probs = Probs::from_pl(snp, usable.alleles, pl).ok_or_else(|| {
                Skip::Illegal("LogGenotypueLikelihoods must be length 3".to_owned())
            })?;
            fingerprint.blocks.insert(key, probs);
            continue;
        }
        let kind = genotype.kind();
        if kind == GenotypeType::NoCall || fingerprint.blocks.contains_key(&key) {
            continue;
        }
        let first = genotype.alleles.first().ok_or_else(|| {
            Skip::Fatal(Error::Metric(format!(
                "Sample {name} has no GT and no PL at {}:{}; Picard fails with an \
                 IndexOutOfBoundsException",
                variant.contig, variant.start
            )))
        })?;
        let hom = matches!(kind, GenotypeType::HomRef | GenotypeType::HomVar);
        let allele = upper(first.map_or(b'.', |i| usable.alleles[i.min(1)]));
        let half = GENOTYPING_ERROR_RATE / 2.0;
        let accuracy = 1.0 - GENOTYPING_ERROR_RATE;
        let p = [
            if hom && allele == snp.allele1 {
                accuracy
            } else {
                half
            },
            if !hom { accuracy } else { half },
            if hom && allele == snp.allele2 {
                accuracy
            } else {
                half
            },
        ];
        fingerprint
            .blocks
            .insert(key, Probs::FromGenotype { p, slot });
    }
    Ok(())
}

/// `Tribble.indexPath` or `Tribble.tabixIndexPath` beside `path`: `.tbi`
/// for a block-compressed name, `.idx` for any other.
fn has_index(path: &Path) -> bool {
    let name = path.to_string_lossy();
    let compressed = [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|ext| name.ends_with(ext));
    let index = if compressed { ".tbi" } else { ".idx" };
    Path::new(&format!("{name}{index}")).exists()
}

/// The record `reader.query(snp)` would hand Picard first for each SNP:
/// state per SNP while the file is read once. A found record keeps only
/// the chosen samples' genotypes (`narrowed`).
enum Query {
    Open,
    Found(Box<Variant>),
    Failed(String),
}

/// The distinct header indices of the chosen samples, in first-seen order,
/// and each chosen sample's index into that list.
pub(crate) fn kept_samples(indices: &[Option<usize>]) -> (Vec<usize>, Vec<Option<usize>>) {
    let mut kept: Vec<usize> = Vec::new();
    let remapped = indices
        .iter()
        .map(|index| {
            index.map(|i| {
                kept.iter().position(|&k| k == i).unwrap_or_else(|| {
                    kept.push(i);
                    kept.len() - 1
                })
            })
        })
        .collect();
    (kept, remapped)
}

/// `variant` with the genotypes at `kept` alone. Run after `subset` has
/// judged the record on every sample: a subset of the genotypes passes
/// the same checks, so `add_record` on the narrowed record gives the
/// chosen samples what the whole record gives them.
pub(crate) fn narrowed(variant: &Variant, kept: &[usize]) -> Variant {
    Variant {
        contig: variant.contig.clone(),
        start: variant.start,
        end: variant.end,
        alleles: variant.alleles.clone(),
        filtered: variant.filtered,
        genotypes: kept
            .iter()
            .filter_map(|&i| variant.genotypes.get(i).cloned())
            .collect(),
    }
}

/// `loadFingerprints(path, null, false, sample)`: the fingerprints of the
/// VCF at `path`, one per header sample, in Picard's `HashMap` order. With
/// `sample`, only that sample gets evidence (the others are empty).
pub fn load_vcf(
    path: &Path,
    map: &HaplotypeMap,
    sample: Option<&str>,
) -> Result<Vec<(String, Fingerprint)>> {
    load_vcf_as(path, path, map, sample)
}

/// [`load_vcf`] of the file at `path`, its messages naming `shown`: a VCF
/// on standard input is read from its spooled copy and named as given.
pub fn load_vcf_as(
    path: &Path,
    shown: &Path,
    map: &HaplotypeMap,
    sample: Option<&str>,
) -> Result<Vec<(String, Fingerprint)>> {
    let mut reader = VcfReader::open(path)?;
    let dictionary = reader.dictionary().map(|d| vcf_sequences(&d));
    check_dictionary(dictionary.as_deref(), map, shown)?;
    let header = reader.samples();
    let position: HashMap<&str, usize> = header
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let order = BlockOrder::new(map);
    // The samples the first record sets up (`samples.forEach(put)`).
    let chosen: Vec<String> = match sample {
        Some(name) => vec![name.to_owned()],
        None => header.clone(),
    };
    let indices: Vec<Option<usize>> = chosen
        .iter()
        .map(|s| position.get(s.as_str()).copied())
        .collect();
    let mut fingerprints: Vec<Fingerprint> = chosen
        .iter()
        .map(|s| Fingerprint::new(Some(s.clone())))
        .collect();
    let mut saw_record = false;
    let mut take = |variant: &Variant,
                    indices: &[Option<usize>],
                    fingerprints: &mut Vec<Fingerprint>|
     -> Result<()> {
        saw_record = true;
        match add_record(fingerprints, indices, &chosen, variant, map, &order) {
            Ok(()) | Err(Skip::Null) | Err(Skip::Illegal(_)) => Ok(()),
            Err(Skip::Fatal(error)) => Err(error),
        }
    };
    if has_index(path) {
        let snps = map.all_snps_sorted();
        let mut slots: HashMap<(&str, i32), usize> = HashMap::new();
        for (i, &(block, slot)) in snps.iter().enumerate() {
            let snp = map.blocks[block].snp(slot);
            slots.insert((snp.chrom.as_str(), snp.pos), i);
        }
        let mut by_contig: HashMap<&str, Vec<i32>> = HashMap::new();
        for &(block, slot) in &snps {
            let snp = map.blocks[block].snp(slot);
            by_contig
                .entry(snp.chrom.as_str())
                .or_default()
                .push(snp.pos);
        }
        let (kept, remapped) = kept_samples(&indices);
        let mut state: Vec<Query> = (0..snps.len()).map(|_| Query::Open).collect();
        while let Some(variant) = reader.next_variant()? {
            let Some(positions) = by_contig.get(variant.contig.as_str()) else {
                continue;
            };
            let from = positions.partition_point(|&p| i64::from(p) < variant.start);
            for &pos in positions[from..]
                .iter()
                .take_while(|&&p| i64::from(p) <= variant.end)
            {
                let i = slots[&(variant.contig.as_str(), pos)];
                if !matches!(state[i], Query::Open) {
                    continue;
                }
                let (block, slot) = snps[i];
                match subset(&variant, map.blocks[block].snp(slot)) {
                    Ok(_) => state[i] = Query::Found(Box::new(narrowed(&variant, &kept))),
                    Err(Skip::Null) => {}
                    Err(Skip::Illegal(message)) => state[i] = Query::Failed(message),
                    Err(Skip::Fatal(error)) => return Err(error),
                }
            }
        }
        for query in state {
            match query {
                Query::Open => {}
                Query::Found(variant) => take(&variant, &remapped, &mut fingerprints)?,
                Query::Failed(message) => return Err(Error::Metric(message)),
            }
        }
    } else {
        while let Some(variant) = reader.next_variant()? {
            take(&variant, &indices, &mut fingerprints)?;
        }
    }
    // The map's keys in insertion order: the chosen samples when a record
    // was read (by `put`), then every header sample by `computeIfAbsent`.
    let mut names: Vec<String> = Vec::new();
    let mut seen: HashSet<&str> = HashSet::new();
    let mut ops: Vec<(i32, Insert)> = Vec::new();
    let mut held: Vec<Fingerprint> = Vec::new();
    if saw_record {
        for (name, fingerprint) in chosen.iter().zip(fingerprints) {
            if seen.insert(name.as_str()) {
                ops.push((crate::java::string_hash_code(name), Insert::Put));
                names.push(name.clone());
                held.push(fingerprint);
            }
        }
    }
    for name in &header {
        if seen.insert(name.as_str()) {
            ops.push((crate::java::string_hash_code(name), Insert::ComputeIfAbsent));
            names.push(name.clone());
            held.push(Fingerprint::new(Some(name.clone())));
        }
    }
    let order = java_map_order(&ops).ok_or_else(|| {
        Error::Metric(format!(
            "{} samples of {}: Picard's order of them depends on a HashMap tree bin, which \
             bammetrics does not reproduce",
            names.len(),
            shown.display()
        ))
    })?;
    let mut slots: Vec<Option<(String, Fingerprint)>> =
        names.into_iter().zip(held).map(Some).collect();
    Ok(order
        .into_iter()
        .map(|i| slots[i].take().expect("each index once"))
        .collect())
}

/// How a new key enters a `HashMap`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Insert {
    /// `put`: at the tail of its bin; the table grows after the insertion
    /// once the size passes three quarters of it.
    Put,
    /// `computeIfAbsent`: at the head of its bin; the table grows before
    /// the insertion when the size already passes three quarters of it.
    ComputeIfAbsent,
}

/// `HashMap.hash`.
fn spread(hash: i32) -> i32 {
    hash ^ ((hash as u32) >> 16) as i32
}

/// The iteration order of a `HashMap` whose distinct keys (by hash code)
/// arrive by `put` or `computeIfAbsent` in the order given. A bin of 8 (by
/// `computeIfAbsent`) or 9 (by `put`) in a table under 64 slots doubles
/// the table; in a larger table it turns into a tree, which is not
/// modelled (`None`).
pub(crate) fn java_map_order(ops: &[(i32, Insert)]) -> Option<Vec<usize>> {
    let bin = |hash: i32, capacity: usize| (spread(hash) & (capacity as i32 - 1)) as usize;
    let grow = |bins: &Vec<Vec<usize>>, capacity: usize| {
        let mut grown: Vec<Vec<usize>> = vec![Vec::new(); capacity * 2];
        for list in bins {
            for &i in list {
                grown[bin(ops[i].0, capacity * 2)].push(i);
            }
        }
        grown
    };
    let mut capacity = 16;
    let mut bins: Vec<Vec<usize>> = vec![Vec::new(); capacity];
    for (size, &(hash, how)) in ops.iter().enumerate() {
        if how == Insert::ComputeIfAbsent && size > capacity * 3 / 4 {
            bins = grow(&bins, capacity);
            capacity *= 2;
        }
        let at = bin(hash, capacity);
        let before = bins[at].len();
        let limit = match how {
            Insert::Put => {
                bins[at].push(size);
                8
            }
            Insert::ComputeIfAbsent => {
                bins[at].insert(0, size);
                7
            }
        };
        if before >= limit {
            if capacity >= 64 {
                return None;
            }
            bins = grow(&bins, capacity);
            capacity *= 2;
        }
        if how == Insert::Put && size + 1 > capacity * 3 / 4 {
            bins = grow(&bins, capacity);
            capacity *= 2;
        }
    }
    Some(bins.into_iter().flatten().collect())
}

/// `FingerprintChecker.fingerprintVcf`: every sample's fingerprint of the
/// VCF at `path` (messages naming `shown`), keyed by
/// [`IdDetails::of_vcf_sample`] with `file_uri`, put into a `HashMap` in the
/// order [`load_vcf_as`] gives, and returned in that map's order.
pub fn fingerprint_vcf(
    path: &Path,
    shown: &Path,
    map: &HaplotypeMap,
    file_uri: &str,
) -> Result<Vec<(super::IdDetails, Fingerprint)>> {
    let samples = load_vcf_as(path, shown, map, None)?;
    let keyed: Vec<(super::IdDetails, Fingerprint)> = samples
        .into_iter()
        .map(|(sample, fp)| (super::IdDetails::of_vcf_sample(&sample, file_uri), fp))
        .collect();
    let hashes: Vec<i32> = keyed.iter().map(|(d, _)| d.java_hash()).collect();
    let order = crate::java::hash_map_order_checked(&hashes).ok_or_else(|| {
        crate::error::Error::Metric(format!(
            "{} samples of {}: Picard's order of them depends on a HashMap tree bin, which \
             bammetrics does not reproduce",
            keyed.len(),
            shown.display()
        ))
    })?;
    let mut slots: Vec<Option<(super::IdDetails, Fingerprint)>> =
        keyed.into_iter().map(Some).collect();
    Ok(order
        .into_iter()
        .map(|i| slots[i].take().expect("each sample once"))
        .collect())
}
