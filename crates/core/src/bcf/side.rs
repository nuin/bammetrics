//! What a BCF record holds that its printed line loses: the float of each
//! `Float` value (the line prints `formatVCFDouble` of it), each `GQ`
//! uncapped (the line prints at most 99) and the samples with no alleles
//! beside called ones (the line prints `.`, which reads back as a no-call;
//! htsjdk's `VCFEncoder` refuses such a record). For the BCF writer it
//! also keeps what the line orders otherwise: the `INFO` keys and `FILTER`
//! names in the order the file stores them, the `QUAL` float, and the
//! genotype block as read, which htsjdk's `BCF2Writer` copies when the
//! genotypes were never decoded.

use std::sync::Arc;

/// What `BCF2Utils.headerLinesAreOrderedConsistently` compares of the
/// header a genotype block was read under: its samples and, in the order
/// the header holds them, the key and `ID` of each line with an `ID`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenotypeLayout {
    pub samples: Vec<String>,
    pub id_lines: Vec<(String, String)>,
}

/// A genotype block as the file holds it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RawGenotypes {
    /// The record's count of `FORMAT` fields.
    pub fields: usize,
    pub bytes: Vec<u8>,
    /// The header the block was read under, shared by every record of
    /// one file.
    pub layout: Arc<GenotypeLayout>,
    /// A hash of the genotype columns the line prints ([`text_hash`]):
    /// the block stands for the line's genotypes only while they print the
    /// same.
    pub text_hash: u64,
}

/// The hash [`RawGenotypes::text_hash`] holds of a line's `FORMAT` and
/// sample columns.
pub fn text_hash(text: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut hasher = std::hash::DefaultHasher::new();
    text.hash(&mut hasher);
    hasher.finish()
}

/// The typed side of one decoded record, for the tools that compute on a
/// value ([`crate::vcf::filter_record`], [`crate::vcf::lift`],
/// `genotype_concordance`).
#[derive(Clone, Debug, Default)]
pub struct SideRecord {
    /// Each `INFO` key with float values, the values as stored (missing
    /// ones dropped, as htsjdk drops them).
    pub info_floats: Vec<(String, Vec<f32>)>,
    /// Each `FORMAT` key, sample (column index) and its float values.
    pub format_floats: Vec<(String, usize, Vec<f32>)>,
    /// `GQ` per sample as stored, `None` for none; empty when no sample
    /// has one.
    pub gq_uncapped: Vec<Option<i32>>,
    /// The samples (column indexes) with no alleles whose `GT` the line
    /// prints as `.` beside a called sample.
    pub ploidy_zero: Vec<usize>,
    /// The bits of the `QUAL` float, `None` when it is missing.
    pub qual: Option<u32>,
    /// Each `INFO` key and value as decoded, in the order the record
    /// stores them: the line's text cannot hold every value (a `;` in a
    /// string).
    pub info: Vec<(String, super::Value)>,
    /// [`text_hash`] of the `INFO` column the line prints: [`Self::info`]
    /// stands for the line's `INFO` only while it prints the same.
    pub info_hash: u64,
    /// The `FILTER` names in the order the record stores them (empty for
    /// `.` and `PASS`).
    pub filter_order: Vec<String>,
    /// The genotype block when the reader would leave it undecoded (the
    /// header's samples are in sorted order), else `None`.
    pub raw_genotypes: Option<RawGenotypes>,
}

impl SideRecord {
    /// The `index`th float of `key`: an `INFO` value for `sample` `None`,
    /// else the `FORMAT` value of that sample.
    pub fn float(&self, key: &str, sample: Option<usize>, index: usize) -> Option<f32> {
        match sample {
            None => self
                .info_floats
                .iter()
                .find(|(k, _)| k == key)
                .and_then(|(_, values)| values.get(index).copied()),
            Some(sample) => self
                .format_floats
                .iter()
                .find(|(k, s, _)| k == key && *s == sample)
                .and_then(|(_, _, values)| values.get(index).copied()),
        }
    }

    /// True when the record stores `key` in `INFO` with no value: htsjdk
    /// decodes it as `null`, which its line prints as `.`.
    pub fn info_is_null(&self, key: &str) -> bool {
        self.info
            .iter()
            .any(|(k, value)| k == key && *value == super::Value::Null)
    }

    /// `GQ` of `sample` as stored.
    pub fn gq(&self, sample: usize) -> Option<i32> {
        self.gq_uncapped.get(sample).copied().flatten()
    }

    fn clear(&mut self) {
        self.info_floats.clear();
        self.format_floats.clear();
        self.gq_uncapped.clear();
        self.ploidy_zero.clear();
        self.qual = None;
        self.info.clear();
        self.info_hash = 0;
        self.filter_order.clear();
        self.raw_genotypes = None;
    }

    /// A side record emptied for the next record, its buffers kept.
    pub(super) fn reset(slot: &mut Option<SideRecord>) -> &mut SideRecord {
        let side = slot.get_or_insert_with(SideRecord::default);
        side.clear();
        side
    }
}

/// Floats compare by their bits, so a NaN equals itself.
impl PartialEq for SideRecord {
    fn eq(&self, other: &Self) -> bool {
        let bits = |values: &[f32]| values.iter().map(|f| f.to_bits()).collect::<Vec<_>>();
        self.gq_uncapped == other.gq_uncapped
            && self.ploidy_zero == other.ploidy_zero
            && self.qual == other.qual
            && self.info == other.info
            && self.info_hash == other.info_hash
            && self.filter_order == other.filter_order
            && self.raw_genotypes == other.raw_genotypes
            && self.info_floats.len() == other.info_floats.len()
            && self.format_floats.len() == other.format_floats.len()
            && self
                .info_floats
                .iter()
                .zip(&other.info_floats)
                .all(|((a, x), (b, y))| a == b && bits(x) == bits(y))
            && self
                .format_floats
                .iter()
                .zip(&other.format_floats)
                .all(|((a, s, x), (b, t, y))| a == b && s == t && bits(x) == bits(y))
    }
}

impl Eq for SideRecord {}
