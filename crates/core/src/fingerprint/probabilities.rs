//! Picard's `HaplotypeProbabilities` family as CheckFingerprint uses it:
//! `HaplotypeProbabilitiesFromSequence` (bases of reads),
//! `HaplotypeProbabilitiesFromGenotypeLikelihoods` (a VCF `PL`) and
//! `HaplotypeProbabilitiesFromGenotype` (a VCF `GT`); and as
//! ExtractFingerprint and IdentifyContaminant use it,
//! `HaplotypeProbabilitiesFromContaminatorSequence` (bases of a mix of two
//! people at a contamination rate).
//!
//! The first two keep normalized log10 likelihoods (`UsingLogLikelihoods`):
//! every update ends in `setLogLikelihoods`, and the likelihoods, the
//! posterior and the shifted log posterior are recomputed from them on
//! each call. Picard caches those three; the cache holds the same values,
//! since each is a function of the log likelihoods and the block's prior.
//! Every `log10` and `pow` goes through `java_math`, every sum through
//! `picard_math` in Picard's order.

use crate::haplotype_map::{DiploidGenotype, HaplotypeBlock, Snp};
use crate::java_math::log10;
use crate::picard_math::{
    error_probability, log10_dot, log10_math_sum, log10_value, multiply,
    p_normalize_log_probability, p_normalize_vector, set_log_likelihoods,
};

/// The evidence for one haplotype block.
#[derive(Clone, Debug, PartialEq)]
pub enum Probs {
    /// `HaplotypeProbabilitiesFromSequence`: log10 likelihoods of the three
    /// diploid haplotypes and the counts of allele 1, allele 2 and other
    /// bases seen.
    FromSequence {
        ll: [f64; 3],
        obs1: u32,
        obs2: u32,
        other: u32,
    },
    /// `HaplotypeProbabilitiesFromGenotypeLikelihoods`: log10 likelihoods
    /// from a VCF `PL`.
    FromGenotypeLikelihoods { ll: [f64; 3] },
    /// `HaplotypeProbabilitiesFromGenotype`: the likelihoods of a called
    /// genotype, and the slot of the SNP its record was at.
    FromGenotype { p: [f64; 3], slot: usize },
    /// `CappedHaplotypeProbabilities` (CrosscheckFingerprints): normalized
    /// log10 likelihoods none of which was below `floor` before the
    /// normalization (`-MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK`). No count is
    /// kept.
    Capped { ll: [f64; 3], floor: f64 },
    /// `HaplotypeProbabilitiesFromContaminatorSequence`: the log10
    /// likelihood of the bases under each pair of genotypes (`map[c][m]`,
    /// `c` the contaminant's, `m` the main person's), the counts of allele
    /// 1, allele 2 and other bases, the contamination and the block's
    /// prior. `ll` holds the contaminant's normalized log10 likelihoods
    /// Picard's `updateLikelihoods` derives from `map` and `prior`; it is
    /// recomputed after every base and merge, which gives the bits Picard's
    /// lazy update gives.
    FromContaminator {
        ll: [f64; 3],
        map: [[f64; 3]; 3],
        obs1: u32,
        obs2: u32,
        other: u32,
        contamination: f64,
        prior: [f64; 3],
    },
}

/// Picard's sentence when two contaminator blocks of different
/// contamination are merged.
pub const OTHER_CONTAMINATION: &str = "Can only merge HaplotypeProbabilitiesFromContaminatorSequence \
                                       with the same contamination value.";

/// `updateLikelihoods`: for each contaminant genotype `c`,
/// `LOG_10_MATH.sum(LOG_10_MATH.getLogValue(prior) + map[c])`, then
/// `setLogLikelihoods`.
fn contaminator_ll(map: &[[f64; 3]; 3], prior: &[f64; 3]) -> [f64; 3] {
    let log_prior = [
        log10_value(prior[0]),
        log10_value(prior[1]),
        log10_value(prior[2]),
    ];
    let mut ll = [0.0; 3];
    for (cell, row) in ll.iter_mut().zip(map) {
        let summed = [
            log_prior[0] + row[0],
            log_prior[1] + row[1],
            log_prior[2] + row[2],
        ];
        *cell = log10_math_sum(&summed);
    }
    set_log_likelihoods(&mut ll);
    ll
}

/// Why a base could not be added: htsjdk's quality table stops at 100.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QualityPastTable(pub u8);

impl Probs {
    /// A fresh `HaplotypeProbabilitiesFromSequence`: log likelihoods 0,
    /// no observation.
    pub fn from_sequence() -> Self {
        Probs::FromSequence {
            ll: [0.0; 3],
            obs1: 0,
            obs2: 0,
            other: 0,
        }
    }

    /// A fresh `HaplotypeProbabilitiesFromContaminatorSequence(block, c)`:
    /// an empty map, no observation; `prior` is the block's haplotype
    /// frequencies. The caller checks `c` (Picard's `validateArg`).
    pub fn from_contaminator(contamination: f64, prior: [f64; 3]) -> Self {
        let map = [[0.0; 3]; 3];
        Probs::FromContaminator {
            ll: contaminator_ll(&map, &prior),
            map,
            obs1: 0,
            obs2: 0,
            other: 0,
            contamination,
            prior,
        }
    }

    /// The contaminator's `addToProbs(snp, base, qual)`: a base of neither
    /// allele only counts (no quality is looked up); else the count, then
    /// for each contaminant genotype `c` and main genotype `m`, with
    /// `theta = 0.5 * ((1 - c) * m + c * c_g)`, `map[c][m]` gains
    /// `log10((alt ? theta : 1 - theta) * (1 - pErr) + (alt ? 1 - theta :
    /// theta) * pErr)`.
    fn add_contaminator_base(
        &mut self,
        snp: &Snp,
        base: u8,
        qual: u8,
    ) -> Result<(), QualityPastTable> {
        let Probs::FromContaminator {
            ll,
            map,
            obs1,
            obs2,
            other,
            contamination,
            prior,
        } = self
        else {
            unreachable!("contaminator evidence only")
        };
        let alt = if base == snp.allele1 {
            *obs1 += 1;
            false
        } else if base == snp.allele2 {
            *obs2 += 1;
            true
        } else {
            *other += 1;
            return Ok(());
        };
        let p_err = error_probability(qual).ok_or(QualityPastTable(qual))?;
        let c = *contamination;
        for (cont, row) in map.iter_mut().enumerate() {
            for (main, cell) in row.iter_mut().enumerate() {
                let theta = 0.5 * ((1.0 - c) * main as f64 + c * cont as f64);
                let (seen, unseen) = if alt {
                    (theta, 1.0 - theta)
                } else {
                    (1.0 - theta, theta)
                };
                *cell += log10(seen * (1.0 - p_err) + unseen * p_err);
            }
        }
        *ll = contaminator_ll(map, prior);
        Ok(())
    }

    /// `addToProbs(snp, base, qual)`: a base equal to allele 1 or allele 2
    /// adds `log10((1 - pAlt)(1 - pError) + pAlt pError)` to each of the
    /// three log likelihoods; any other base only counts. Then
    /// `setLogLikelihoods`, for every base. `base` is upper-cased by the
    /// caller.
    pub fn add_base(&mut self, snp: &Snp, base: u8, qual: u8) -> Result<(), QualityPastTable> {
        if matches!(self, Probs::FromContaminator { .. }) {
            return self.add_contaminator_base(snp, base, qual);
        }
        let Probs::FromSequence {
            ll,
            obs1,
            obs2,
            other,
        } = self
        else {
            unreachable!("bases are added to sequence evidence only")
        };
        let p_error = error_probability(qual).ok_or(QualityPastTable(qual))?;
        if base == snp.allele1 {
            *obs1 += 1;
            for (g, cell) in ll.iter_mut().enumerate() {
                let p_alt = g as f64 / 2.0;
                *cell += log10((1.0 - p_alt) * (1.0 - p_error) + p_alt * p_error);
            }
        } else if base == snp.allele2 {
            *obs2 += 1;
            for (g, cell) in ll.iter_mut().enumerate() {
                let p_alt = 1.0 - g as f64 / 2.0;
                *cell += log10((1.0 - p_alt) * (1.0 - p_error) + p_alt * p_error);
            }
        } else {
            *other += 1;
        }
        set_log_likelihoods(ll);
        Ok(())
    }

    /// `addToLogLikelihoods(snp, alleles, PL / -10.0)` on a fresh entry:
    /// `alleles` in the SNP's order add the vector, swapped add it
    /// reversed. `None` (Picard's `IllegalArgumentException`) when the
    /// vector is not three long or the alleles are neither order.
    pub fn from_pl(snp: &Snp, alleles: [u8; 2], pl: &[i64]) -> Option<Self> {
        if pl.len() != 3 {
            return None;
        }
        let v: Vec<f64> = pl.iter().map(|&x| x as f64 / -10.0).collect();
        let mut ll = [0.0; 3];
        if snp.allele1 == alleles[0] && snp.allele2 == alleles[1] {
            for (cell, value) in ll.iter_mut().zip(&v) {
                *cell += value;
            }
        } else if snp.allele2 == alleles[0] && snp.allele1 == alleles[1] {
            ll[0] += v[2];
            ll[1] += v[1];
            ll[2] += v[0];
        } else {
            return None;
        }
        set_log_likelihoods(&mut ll);
        Some(Probs::FromGenotypeLikelihoods { ll })
    }

    /// The log likelihoods of the three log-likelihood kinds.
    fn log_likelihoods(&self) -> Option<&[f64; 3]> {
        match self {
            Probs::FromSequence { ll, .. }
            | Probs::FromGenotypeLikelihoods { ll }
            | Probs::Capped { ll, .. }
            | Probs::FromContaminator { ll, .. } => Some(ll),
            Probs::FromGenotype { .. } => None,
        }
    }

    /// `getLogLikelihoods`: the stored log likelihoods, or for a genotype
    /// `MathUtil.getLogFromProbability` of its likelihoods (`-Infinity` for
    /// a 0).
    pub fn java_log_likelihoods(&self) -> [f64; 3] {
        match self.log_likelihoods() {
            Some(ll) => *ll,
            None => self.likelihoods().map(log10),
        }
    }

    /// `new CappedHaplotypeProbabilities(this, floor)`: the log likelihoods
    /// less their first largest value (`subtractMax`), each raised to
    /// `floor` by `Math.max` (`capFromBelow`), then `setLogLikelihoods`.
    pub fn cap(&self, floor: f64) -> Probs {
        let ll = self.java_log_likelihoods();
        let max = ll[crate::picard_math::index_of_max(&ll)];
        let mut capped = [0.0; 3];
        for (out, &value) in capped.iter_mut().zip(ll.iter()) {
            *out = java_max(value + -max, floor);
        }
        set_log_likelihoods(&mut capped);
        Probs::Capped { ll: capped, floor }
    }

    /// `deepCopy`: a capped block is capped again with its floor (its
    /// values move by a few units in the last place); the others are copied.
    pub fn deep_copy(&self) -> Probs {
        match self {
            Probs::Capped { floor, .. } => self.cap(*floor),
            _ => self.clone(),
        }
    }

    /// `HaplotypeProbabilityOfNormalGivenTumor.getLikelihoods`: the
    /// likelihoods of the normal genotype when this evidence came from a
    /// tumor that lost heterozygosity at rate `loh`, each from `0D` plus
    /// `tumor[gt] * T[gn][gt]` for gt 0, 1, 2, with `T = [[1, 0, 0], [loh /
    /// 2, 1 - loh, loh / 2], [0, 0, 1]]`; no normalization.
    pub fn normal_given_tumor(&self, loh: f64) -> [f64; 3] {
        let tumor = self.likelihoods();
        let t = [
            [1.0, 0.0, 0.0],
            [loh / 2.0, 1.0 - loh, loh / 2.0],
            [0.0, 0.0, 1.0],
        ];
        let mut normal = [0.0; 3];
        for (gn, cell) in normal.iter_mut().enumerate() {
            *cell = 0.0;
            for (gt, &value) in tumor.iter().enumerate() {
                *cell += value * t[gn][gt];
            }
        }
        normal
    }

    /// `getLikelihoods`: the normalized likelihoods
    /// (`pNormalizeLogProbability` of the log likelihoods), or a genotype's
    /// three values as given.
    pub fn likelihoods(&self) -> [f64; 3] {
        match self {
            Probs::FromGenotype { p, .. } => *p,
            _ => p_normalize_log_probability(self.log_likelihoods().expect("log kind")),
        }
    }

    /// `getShiftedLogPosterior0`: `ll[i] + log10(prior[i])`.
    fn shifted_log_posterior(ll: &[f64; 3], prior: &[f64; 3]) -> [f64; 3] {
        let mut out = [0.0; 3];
        for i in 0..3 {
            out[i] = ll[i] + log10(prior[i]);
        }
        out
    }

    /// `getPosteriorProbabilities`.
    pub fn posterior(&self, prior: &[f64; 3]) -> [f64; 3] {
        match self.log_likelihoods() {
            Some(ll) => p_normalize_log_probability(&Self::shifted_log_posterior(ll, prior)),
            None => p_normalize_vector(&multiply(&self.likelihoods(), prior)),
        }
    }

    /// `getMostLikelyGenotype(snp)`: the posterior's index, ties to the
    /// higher index, as the SNP's genotype.
    pub fn most_likely(&self, snp: &Snp, prior: &[f64; 3]) -> DiploidGenotype {
        let p = self.posterior(prior);
        let index = if p[0] > p[1] && p[0] > p[2] {
            0
        } else if p[1] > p[2] {
            1
        } else {
            2
        };
        snp.genotypes[index]
    }

    /// `getLodMostProbableGenotype`: the largest value less the second,
    /// over the shifted log posterior from `-Double.MAX_VALUE` for the log
    /// kinds, over the log10 of the clamped posterior from 0 for a
    /// genotype.
    pub fn lod_most_probable(&self, prior: &[f64; 3]) -> f64 {
        match self.log_likelihoods() {
            Some(ll) => {
                let (biggest, second) =
                    two_largest(&Self::shifted_log_posterior(ll, prior), -f64::MAX);
                biggest - second
            }
            None => {
                let (biggest, second) = two_largest(&self.posterior(prior), 0.0);
                log10(biggest) - log10(second)
            }
        }
    }

    /// `hasEvidence`: a log kind with a log likelihood other than 0, or
    /// sequence evidence with a base of either allele; a genotype always.
    pub fn has_evidence(&self) -> bool {
        match self {
            Probs::FromSequence { ll, obs1, obs2, .. }
            | Probs::FromContaminator { ll, obs1, obs2, .. } => {
                ll.iter().any(|&x| x != 0.0) || *obs1 > 0 || *obs2 > 0
            }
            Probs::FromGenotypeLikelihoods { ll } | Probs::Capped { ll, .. } => {
                ll.iter().any(|&x| x != 0.0)
            }
            Probs::FromGenotype { .. } => true,
        }
    }

    /// `shiftedLogEvidenceProbability`: `log10(sum L[i] * prior[i])`.
    pub fn shifted(&self, prior: &[f64; 3]) -> f64 {
        log10_dot(&self.likelihoods(), prior)
    }

    /// `shiftedLogEvidenceProbabilityGivenOtherEvidence(other)`:
    /// `log10(sum L[i] * (L_other[i] * prior[i]))`.
    pub fn shifted_given_other(&self, other: &Probs, prior: &[f64; 3]) -> f64 {
        log10_dot(&self.likelihoods(), &multiply(&other.likelihoods(), prior))
    }

    /// `HaplotypeProbabilitiesFromSequence.merge`: the log likelihoods
    /// summed, then `setLogLikelihoods`; the counts added. Two capped
    /// blocks merge as `UsingLogLikelihoods.merge`: `MathUtil.sum` element
    /// by element, then `setLogLikelihoods`.
    pub fn merge(&mut self, other: &Probs) {
        if let Err(message) = self.try_merge(other) {
            panic!("{message}");
        }
    }

    /// [`Probs::merge`], with Picard's refusal of two contaminator blocks of
    /// different contamination. Two contaminator blocks merge as Picard's
    /// `merge` leaves them: the counts added, the maps added row by row
    /// (`this + other`), the log likelihoods derived from the summed map
    /// (what `super.merge` set is discarded by the next update).
    pub fn try_merge(&mut self, other: &Probs) -> Result<(), String> {
        if let (
            Probs::FromContaminator {
                ll,
                map,
                obs1,
                obs2,
                other: o,
                contamination,
                prior,
            },
            Probs::FromContaminator {
                map: map2,
                obs1: a,
                obs2: b,
                other: c,
                contamination: contamination2,
                ..
            },
        ) = (&mut *self, other)
        {
            if *contamination != *contamination2 {
                return Err(OTHER_CONTAMINATION.to_owned());
            }
            *obs1 += a;
            *obs2 += b;
            *o += c;
            for (row, row2) in map.iter_mut().zip(map2) {
                for (x, y) in row.iter_mut().zip(row2) {
                    *x += y;
                }
            }
            *ll = contaminator_ll(map, prior);
            return Ok(());
        }
        match (self, other) {
            (Probs::Capped { ll, .. }, Probs::Capped { ll: ll2, .. }) => {
                let mut sum = [0.0; 3];
                for i in 0..3 {
                    sum[i] = ll[i] + ll2[i];
                }
                set_log_likelihoods(&mut sum);
                *ll = sum;
            }
            (
                Probs::FromSequence {
                    ll,
                    obs1,
                    obs2,
                    other: o,
                },
                Probs::FromSequence {
                    ll: ll2,
                    obs1: a,
                    obs2: b,
                    other: c,
                },
            ) => {
                for (x, y) in ll.iter_mut().zip(ll2) {
                    *x += y;
                }
                set_log_likelihoods(ll);
                *obs1 += a;
                *obs2 += b;
                *o += c;
            }
            // `UsingLogLikelihoods.merge`: any log-likelihood kind is summed.
            (Probs::FromGenotypeLikelihoods { ll }, other)
                if !matches!(other, Probs::FromGenotype { .. }) =>
            {
                let ll2 = other.java_log_likelihoods();
                let mut sum = [0.0; 3];
                for i in 0..3 {
                    sum[i] = ll[i] + ll2[i];
                }
                set_log_likelihoods(&mut sum);
                *ll = sum;
            }
            // `HaplotypeProbabilitiesFromGenotype.merge`: the likelihoods
            // multiplied, not normalized.
            (Probs::FromGenotype { p, .. }, Probs::FromGenotype { p: p2, .. }) => {
                for (x, y) in p.iter_mut().zip(p2) {
                    *x *= y;
                }
            }
            (Probs::FromGenotype { .. }, _) => {
                return Err("Can only merge HaplotypeProbabilities of same class.".to_owned());
            }
            (this, Probs::FromGenotype { .. }) => {
                return Err(format!(
                    "Can only merge HaplotypeProbabilities of same class. Found class \
                     picard.fingerprint.{} and class \
                     picard.fingerprint.HaplotypeProbabilitiesFromGenotype",
                    this.java_class()
                ));
            }
            (this, other) => {
                return Err(format!(
                    "Can only merge() HaplotypeProbabilities of same class: Tried to merge a \
                     picard.fingerprint.{} with a picard.fingerprint.{}.",
                    this.java_class(),
                    other.java_class()
                ));
            }
        }
        Ok(())
    }

    /// The simple name of the Picard class of this evidence.
    fn java_class(&self) -> &'static str {
        match self {
            Probs::FromSequence { .. } => "HaplotypeProbabilitiesFromSequence",
            Probs::FromGenotypeLikelihoods { .. } => {
                "HaplotypeProbabilitiesFromGenotypeLikelihoods"
            }
            Probs::FromGenotype { .. } => "HaplotypeProbabilitiesFromGenotype",
            Probs::Capped { .. } => "CappedHaplotypeProbabilities",
            Probs::FromContaminator { .. } => "HaplotypeProbabilitiesFromContaminatorSequence",
        }
    }

    /// `getObsAllele1`, `getObsAllele2`: 0 for VCF evidence.
    pub fn observations(&self) -> (u32, u32) {
        match self {
            Probs::FromSequence { obs1, obs2, .. } | Probs::FromContaminator { obs1, obs2, .. } => {
                (*obs1, *obs2)
            }
            _ => (0, 0),
        }
    }

    /// `getTotalObs`: allele 1, allele 2 and other bases; 0 for VCF
    /// evidence.
    pub fn total_obs(&self) -> u32 {
        match self {
            Probs::FromSequence {
                obs1, obs2, other, ..
            }
            | Probs::FromContaminator {
                obs1, obs2, other, ..
            } => obs1 + obs2 + other,
            _ => 0,
        }
    }

    /// `getRepresentativeSnp`: a genotype's own SNP, else the block's first.
    pub fn representative(&self, block: &HaplotypeBlock) -> usize {
        match self {
            Probs::FromGenotype { slot, .. } => *slot,
            _ => block.first_snp,
        }
    }
}

/// `Math.max(a, b)`: NaN when either is NaN, `+0.0` over `-0.0`.
fn java_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a == 0.0 && b == 0.0 {
        if a.is_sign_negative() { b } else { a }
    } else if a >= b {
        a
    } else {
        b
    }
}

/// The largest value and the one before it as Picard's loop finds them,
/// both starting at `start`.
fn two_largest(values: &[f64; 3], start: f64) -> (f64, f64) {
    let mut biggest = start;
    let mut second = start;
    for &value in values {
        if value > biggest {
            second = biggest;
            biggest = value;
            continue;
        }
        if value > second {
            second = value;
        }
    }
    (biggest, second)
}
