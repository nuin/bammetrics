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

pub mod crosscheck;
pub mod matching;
pub mod probabilities;
pub mod reads;
pub mod tsv;
pub mod vcf_load;
pub mod vcf_out;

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

    /// `merge`: a block only `other` has is deep-copied (a capped block
    /// capped again), a block both have is merged. Blocks are independent,
    /// so the order of Picard's `HashSet` of blocks does not matter.
    pub fn merge(&mut self, other: &Fingerprint) {
        if let Err(message) = self.try_merge(other) {
            panic!("{message}");
        }
    }

    /// [`Fingerprint::merge`] with Picard's refusal of two blocks of
    /// different kinds ([`Probs::try_merge`]).
    pub fn try_merge(&mut self, other: &Fingerprint) -> Result<(), String> {
        for (key, probs) in &other.blocks {
            match self.blocks.get_mut(key) {
                Some(mine) => mine.try_merge(probs)?,
                None => {
                    self.blocks.insert(*key, probs.deep_copy());
                }
            }
        }
        Ok(())
    }
}

/// `FingerprintIdDetails`: a read group's `PU` and the fields Picard reads
/// from it, `LB`, `SM` and the input's file URI. A VCF sample's details
/// hold only the sample and the file; `null` fields are `None`. `group`,
/// the key of a merged group, is outside equality and the hash, as in Java.
#[derive(Clone, Debug, Default)]
pub struct IdDetails {
    pub platform_unit: Option<String>,
    pub run_barcode: Option<String>,
    pub run_lane: Option<i32>,
    pub molecular_barcode: Option<String>,
    pub library: Option<String>,
    pub file: String,
    pub sample: Option<String>,
    pub group: Option<String>,
}

impl PartialEq for IdDetails {
    fn eq(&self, other: &Self) -> bool {
        self.platform_unit == other.platform_unit
            && self.run_barcode == other.run_barcode
            && self.run_lane == other.run_lane
            && self.molecular_barcode == other.molecular_barcode
            && self.library == other.library
            && self.file == other.file
            && self.sample == other.sample
    }
}

impl Eq for IdDetails {}

impl std::hash::Hash for IdDetails {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.platform_unit.hash(state);
        self.run_barcode.hash(state);
        self.run_lane.hash(state);
        self.molecular_barcode.hash(state);
        self.library.hash(state);
        self.file.hash(state);
        self.sample.hash(state);
    }
}

/// `FingerprintIdDetails.multipleValuesString`.
pub const MULTIPLE_VALUES: &str = "<MULTIPLE_VALUES>";
/// The read group, library and sample of a read without a known `RG` under
/// `LENIENT` or `SILENT` (`createUnknownFP`, `defaultSampleID`).
pub const UNKNOWN: &str = "<UNKNOWN>";

/// `CrosscheckMetric.DataType`: what CrosscheckFingerprints groups
/// fingerprints by.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrosscheckBy {
    File,
    Sample,
    Library,
    ReadGroup,
}

impl CrosscheckBy {
    /// `name()`.
    pub fn name(self) -> &'static str {
        match self {
            CrosscheckBy::File => "FILE",
            CrosscheckBy::Sample => "SAMPLE",
            CrosscheckBy::Library => "LIBRARY",
            CrosscheckBy::ReadGroup => "READGROUP",
        }
    }

    /// `valueOf`, case-sensitive.
    pub fn parse(text: &str) -> Option<Self> {
        [
            CrosscheckBy::File,
            CrosscheckBy::Sample,
            CrosscheckBy::Library,
            CrosscheckBy::ReadGroup,
        ]
        .into_iter()
        .find(|by| by.name() == text)
    }
}

impl IdDetails {
    /// `new FingerprintIdDetails(rg, file)`: the `PU` split at `.`; two or
    /// three pieces give the run barcode, the lane (`Integer.parseInt`, -1
    /// when it is no number) and the molecular barcode (empty for two);
    /// otherwise `?`, -1 and `?`.
    pub fn from_read_group(rg: &ReadGroupInfo, file_uri: &str) -> Self {
        Self::from_fields(
            rg.platform_unit.clone(),
            rg.library.clone(),
            rg.sample.clone(),
            file_uri,
        )
    }

    fn from_fields(
        platform_unit: Option<String>,
        library: Option<String>,
        sample: Option<String>,
        file_uri: &str,
    ) -> Self {
        let mut details = Self {
            platform_unit,
            run_barcode: Some("?".to_owned()),
            run_lane: Some(-1),
            molecular_barcode: Some("?".to_owned()),
            library,
            file: file_uri.to_owned(),
            sample,
            group: None,
        };
        if let Some(pu) = &details.platform_unit {
            let pieces = crate::haplotype_map::text::java_split(pu, '.');
            if pieces.len() == 2 || pieces.len() == 3 {
                details.run_barcode = Some(pieces[0].to_owned());
                details.molecular_barcode = Some(pieces.get(2).copied().unwrap_or("").to_owned());
                if let Ok(lane) = crate::java::parse_integer(pieces[1], 32) {
                    details.run_lane = Some(lane as i32);
                }
            }
        }
        details
    }

    /// `createUnknownFP`: the details of `SAMReadGroupRecord("<UNKNOWN>:::"
    /// + uri)` with `LB` and `SM` `<UNKNOWN>` and `PU` `<UNKNOWN>.0.ZZZ`, so
    /// run barcode `<UNKNOWN>`, lane 0, molecular barcode `ZZZ`.
    pub fn unknown(file_uri: &str) -> Self {
        Self::unknown_of(file_uri, None)
    }

    /// [`IdDetails::unknown`] with `defaultSampleID` `sample` as `SM` (by
    /// default `<UNKNOWN>`).
    pub fn unknown_of(file_uri: &str, sample: Option<&str>) -> Self {
        Self::from_fields(
            Some(format!("{UNKNOWN}.0.ZZZ")),
            Some(UNKNOWN.to_owned()),
            Some(sample.unwrap_or(UNKNOWN).to_owned()),
            file_uri,
        )
    }

    /// `fingerprintVcf`'s details of one VCF sample: the sample and the
    /// file, every other field `null`.
    pub fn of_vcf_sample(sample: &str, file_uri: &str) -> Self {
        Self {
            file: file_uri.to_owned(),
            sample: Some(sample.to_owned()),
            ..Self::default()
        }
    }

    /// `merge(other)`, field by field `equalValueOrElse`: a `null` side
    /// takes the other, equal values stay, different ones become
    /// `<MULTIPLE_VALUES>` (the lane `Integer.MIN_VALUE`). `self` is the
    /// accumulated side, as in `finalId.merge(id)`; `group` is kept.
    pub fn merge(&self, other: &IdDetails) -> IdDetails {
        fn text(lhs: &Option<String>, rhs: &Option<String>) -> Option<String> {
            match (lhs, rhs) {
                (_, None) => lhs.clone(),
                (None, _) => rhs.clone(),
                (Some(a), Some(b)) if a == b => lhs.clone(),
                _ => Some(MULTIPLE_VALUES.to_owned()),
            }
        }
        let lane = match (self.run_lane, other.run_lane) {
            (lane, None) => lane,
            (None, lane) => lane,
            (Some(a), Some(b)) if a == b => Some(a),
            _ => Some(i32::MIN),
        };
        // `new FingerprintIdDetails()` holds a null file; the empty text
        // stands for it.
        let file = if self.file.is_empty() {
            other.file.clone()
        } else if other.file.is_empty() || self.file == other.file {
            self.file.clone()
        } else {
            MULTIPLE_VALUES.to_owned()
        };
        IdDetails {
            platform_unit: text(&self.platform_unit, &other.platform_unit),
            run_barcode: text(&self.run_barcode, &other.run_barcode),
            run_lane: lane,
            molecular_barcode: text(&self.molecular_barcode, &other.molecular_barcode),
            library: text(&self.library, &other.library),
            file,
            sample: text(&self.sample, &other.sample),
            group: self.group.clone(),
        }
    }

    /// `getFingerprintIdDetailsStringFunction(by)`: the `PU` (READGROUP),
    /// `sample + "::" + library` (LIBRARY), `file + "::" + sample` (FILE) or
    /// the sample (SAMPLE), Java's concatenation printing `null`; a `null`
    /// key becomes `Integer.toString(hashCode())`.
    pub fn group_key(&self, by: CrosscheckBy) -> String {
        let text = |s: &Option<String>| s.clone().unwrap_or_else(|| "null".to_owned());
        let key = match by {
            CrosscheckBy::ReadGroup => self.platform_unit.clone(),
            CrosscheckBy::Library => {
                Some(format!("{}::{}", text(&self.sample), text(&self.library)))
            }
            CrosscheckBy::File => Some(format!("{}::{}", self.file, text(&self.sample))),
            CrosscheckBy::Sample => self.sample.clone(),
        };
        key.unwrap_or_else(|| self.java_hash().to_string())
    }

    /// `hashCode`: `31 * h + field` over `PU`, run barcode, lane, molecular
    /// barcode, `LB`, file and `SM` (`String.hashCode`, the lane as its
    /// value, 0 for null).
    pub fn java_hash(&self) -> i32 {
        let text = |s: &Option<String>| s.as_deref().map_or(0, string_hash_code);
        let mut h = text(&self.platform_unit);
        for value in [
            text(&self.run_barcode),
            self.run_lane.unwrap_or(0),
            text(&self.molecular_barcode),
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
