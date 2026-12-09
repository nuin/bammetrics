//! Picard 3.5.0's fingerprint model (`picard.fingerprint`): the evidence a
//! sample's reads or genotypes give for each haplotype block of a map
//! ([`probabilities::Probs`]), a sample's evidence over the blocks
//! ([`Fingerprint`], Picard's `TreeMap<HaplotypeBlock, _>`), the identity of
//! a read group's fingerprint ([`IdDetails`], `FingerprintIdDetails`), and
//! the three steps of `CheckFingerprint`: genotypes from a VCF
//! ([`vcf_load`]), evidence from reads ([`reads`], a sink of the locus
//! engine), and the match ([`matching`], `calculateMatchResults`).
//!
//! Java's orders are kept where they reach a file: blocks in
//! `HaplotypeBlock.compareTo` order, read-group fingerprints in the order of
//! a `HashMap<FingerprintIdDetails, _>`, VCF samples in the order of a
//! `HashMap<String, Fingerprint>` filled by `put` then `computeIfAbsent`.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::haplotype_map::HaplotypeMap;
use crate::java::string_hash_code;
use crate::levels::ReadGroupInfo;

pub mod matching;
pub mod probabilities;
pub mod reads;
pub mod vcf_load;

#[cfg(test)]
mod tests;

pub use probabilities::Probs;

/// A block's place among the map's blocks in `HaplotypeBlock.compareTo`
/// order (contig by `String.compareTo`, start, end), and its index in
/// [`HaplotypeMap::blocks`]. Keys from one [`BlockOrder`] sort as Picard's
/// `TreeMap` does.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BlockKey {
    rank: usize,
    pub block: usize,
}

/// The [`BlockKey`] of every block of one map.
#[derive(Clone, Debug)]
pub struct BlockOrder {
    keys: Vec<BlockKey>,
}

impl BlockOrder {
    pub fn new(map: &HaplotypeMap) -> Self {
        let mut sorted: Vec<usize> = (0..map.blocks.len()).collect();
        sorted.sort_by(|&a, &b| map.blocks[a].compare(&map.blocks[b]));
        let mut keys = vec![BlockKey { rank: 0, block: 0 }; map.blocks.len()];
        for (rank, &block) in sorted.iter().enumerate() {
            keys[block] = BlockKey { rank, block };
        }
        Self { keys }
    }

    /// The key of block `block`.
    pub fn key(&self, block: usize) -> BlockKey {
        self.keys[block]
    }
}

/// One sample's evidence, block by block (`Fingerprint`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Fingerprint {
    pub sample: Option<String>,
    pub blocks: BTreeMap<BlockKey, Probs>,
}

impl Fingerprint {
    pub fn new(sample: Option<String>) -> Self {
        Self {
            sample,
            blocks: BTreeMap::new(),
        }
    }

    /// `merge`: a block only `other` has is copied, a block both have is
    /// merged (`HaplotypeProbabilitiesFromSequence.merge`). Blocks are
    /// independent, so the order of Picard's `HashSet` of blocks does not
    /// matter.
    pub fn merge(&mut self, other: &Fingerprint) {
        for (key, probs) in &other.blocks {
            match self.blocks.get_mut(key) {
                Some(mine) => mine.merge(probs),
                None => {
                    self.blocks.insert(*key, probs.clone());
                }
            }
        }
    }
}

/// `FingerprintIdDetails` of a read group: its `PU` and the fields Picard
/// reads from it, `LB`, `SM` and the input's file URI.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IdDetails {
    pub platform_unit: Option<String>,
    pub run_barcode: String,
    pub run_lane: i32,
    pub molecular_barcode: String,
    pub library: Option<String>,
    pub file: String,
    pub sample: Option<String>,
}

impl IdDetails {
    /// `new FingerprintIdDetails(rg, file)`: the `PU` split at `.`; two or
    /// three pieces give the run barcode, the lane (`Integer.parseInt`, -1
    /// when it is no number) and the molecular barcode (empty for two);
    /// otherwise `?`, -1 and `?`.
    pub fn from_read_group(rg: &ReadGroupInfo, file_uri: &str) -> Self {
        let mut details = Self {
            platform_unit: rg.platform_unit.clone(),
            run_barcode: "?".to_owned(),
            run_lane: -1,
            molecular_barcode: "?".to_owned(),
            library: rg.library.clone(),
            file: file_uri.to_owned(),
            sample: rg.sample.clone(),
        };
        if let Some(pu) = &rg.platform_unit {
            let pieces = crate::haplotype_map::text::java_split(pu, '.');
            if pieces.len() == 2 || pieces.len() == 3 {
                details.run_barcode = pieces[0].to_owned();
                details.molecular_barcode = pieces.get(2).copied().unwrap_or("").to_owned();
                if let Ok(lane) = crate::java::parse_integer(pieces[1], 32) {
                    details.run_lane = lane as i32;
                }
            }
        }
        details
    }

    /// `hashCode`: `31 * h + field` over `PU`, run barcode, lane, molecular
    /// barcode, `LB`, file and `SM` (`String.hashCode`, 0 for null, the
    /// lane as its value).
    pub fn java_hash(&self) -> i32 {
        let text = |s: &Option<String>| s.as_deref().map_or(0, string_hash_code);
        let mut h = text(&self.platform_unit);
        for value in [
            string_hash_code(&self.run_barcode),
            self.run_lane,
            string_hash_code(&self.molecular_barcode),
            text(&self.library),
            string_hash_code(&self.file),
            text(&self.sample),
        ] {
            h = h.wrapping_mul(31).wrapping_add(value);
        }
        h
    }
}

/// `MatchResults.compareTo`: the larger LOD first, then the sample name
/// by `String.compareTo`.
pub(crate) fn match_order(a_lod: f64, a_sample: &str, b_lod: f64, b_sample: &str) -> Ordering {
    if a_lod != b_lod {
        if a_lod > b_lod {
            Ordering::Less
        } else {
            Ordering::Greater
        }
    } else {
        crate::vcf::java_compare(a_sample, b_sample)
    }
}
