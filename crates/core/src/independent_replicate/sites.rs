//! The heterozygous sites of `CollectIndependentReplicateMetrics`
//! (`getQueryIntervalsMap`) and the record filter that stands for Picard's
//! index query over them.

use std::collections::{BTreeMap, HashMap};

use crate::error::{Error, Result};
use crate::vcf::{Dictionary, VariantType, VcfReader};

/// One kept site: `QueryInterval(contig index, start, end)` and the two
/// first alleles of the sample's genotype, in `GT` order, as upper-case
/// bases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Site {
    pub contig: usize,
    pub pos: i32,
    pub end: i32,
    pub alleles: [u8; 2],
}

/// The sites of `reader` for the sample at `sample` (its index in the
/// header), in `QueryInterval` order. A record is kept when it passes, in
/// order: `isSNP`, `isNotFiltered`, `GQ >= minimum_gq` (a missing `GQ` is
/// -1) and `isHet`. Two kept records at one interval share a `TreeMap`
/// key, and the later record's alleles replace the earlier ones. The
/// contig index is the place of the record's contig among the `##contig`
/// lines of `dictionary`; a kept record on a contig with no such line is
/// Picard's `NullPointerException`, given a sentence here.
pub fn read_sites(
    reader: &mut VcfReader,
    sample: usize,
    minimum_gq: i32,
    dictionary: Option<&Dictionary>,
) -> Result<Vec<Site>> {
    let index: HashMap<&str, usize> = dictionary
        .into_iter()
        .flatten()
        .enumerate()
        .map(|(i, contig)| (contig.name.as_str(), i))
        .collect();
    let mut kept: BTreeMap<(usize, i32, i32), [u8; 2]> = BTreeMap::new();
    while let Some(variant) = reader.next_variant()? {
        if variant.kind() != VariantType::Snp || variant.filtered {
            continue;
        }
        let Some(genotype) = variant.genotypes.get(sample) else {
            continue;
        };
        if genotype.gq < i64::from(minimum_gq) || !genotype.is_het() {
            continue;
        }
        let Some(&contig) = index.get(variant.contig.as_str()) else {
            return Err(Error::Metric(format!(
                "VCF record at {}:{} names a contig with no ##contig line",
                variant.contig, variant.start
            )));
        };
        let base = |slot: usize| -> u8 {
            genotype
                .alleles
                .get(slot)
                .copied()
                .flatten()
                .and_then(|allele| variant.alleles.get(allele))
                .and_then(|allele| allele.bases.bytes().next())
                .unwrap_or(b'.')
        };
        let key = (
            contig,
            i32::try_from(variant.start).unwrap_or(i32::MAX),
            i32::try_from(variant.end).unwrap_or(i32::MAX),
        );
        kept.insert(key, [base(0), base(1)]);
    }
    Ok(kept
        .into_iter()
        .map(|((contig, pos, end), alleles)| Site {
            contig,
            pos,
            end,
            alleles,
        })
        .collect())
}

/// The records `SamReader.query(optimizeIntervals(sites), false)`
/// returns: one whose `[start, end]` overlaps a site. Per contig, the
/// sorted site starts; a record is kept when the first site at or after
/// its start is at or before its end. A site starts and ends at one base
/// (a SNP), so this is the overlap test.
#[derive(Clone, Debug, Default)]
pub struct Overlap {
    starts: Vec<Vec<i32>>,
}

impl Overlap {
    pub fn new(sites: &[Site]) -> Self {
        let mut starts: Vec<Vec<i32>> = Vec::new();
        for site in sites {
            if starts.len() <= site.contig {
                starts.resize_with(site.contig + 1, Vec::new);
            }
            starts[site.contig].push(site.pos);
        }
        for contig in &mut starts {
            contig.sort_unstable();
        }
        Self { starts }
    }

    /// True when `[start, end]` on `contig` holds a site.
    pub fn keeps(&self, contig: usize, start: i32, end: i32) -> bool {
        let Some(starts) = self.starts.get(contig) else {
            return false;
        };
        let at = starts.partition_point(|&pos| pos < start);
        starts.get(at).is_some_and(|&pos| pos <= end)
    }
}
