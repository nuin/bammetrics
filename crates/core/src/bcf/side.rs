//! What a BCF record holds that its printed line loses: the float of each
//! `Float` value (the line prints `formatVCFDouble` of it), each `GQ`
//! uncapped (the line prints at most 99) and the samples with no alleles
//! beside called ones (the line prints `.`, which reads back as a no-call;
//! htsjdk's `VCFEncoder` refuses such a record).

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

    /// `GQ` of `sample` as stored.
    pub fn gq(&self, sample: usize) -> Option<i32> {
        self.gq_uncapped.get(sample).copied().flatten()
    }

    fn clear(&mut self) {
        self.info_floats.clear();
        self.format_floats.clear();
        self.gq_uncapped.clear();
        self.ploidy_zero.clear();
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
