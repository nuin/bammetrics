//! Picard's `HaplotypeProbabilities` family as CheckFingerprint uses it:
//! `HaplotypeProbabilitiesFromSequence` (bases of reads),
//! `HaplotypeProbabilitiesFromGenotypeLikelihoods` (a VCF `PL`) and
//! `HaplotypeProbabilitiesFromGenotype` (a VCF `GT`).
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
    error_probability, log10_dot, multiply, p_normalize_log_probability, p_normalize_vector,
    set_log_likelihoods,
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

    /// `addToProbs(snp, base, qual)`: a base equal to allele 1 or allele 2
    /// adds `log10((1 - pAlt)(1 - pError) + pAlt pError)` to each of the
    /// three log likelihoods; any other base only counts. Then
    /// `setLogLikelihoods`, for every base. `base` is upper-cased by the
    /// caller.
    pub fn add_base(&mut self, snp: &Snp, base: u8, qual: u8) -> Result<(), QualityPastTable> {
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

    /// The log likelihoods of the two log-likelihood kinds.
    fn log_likelihoods(&self) -> Option<&[f64; 3]> {
        match self {
            Probs::FromSequence { ll, .. } | Probs::FromGenotypeLikelihoods { ll } => Some(ll),
            Probs::FromGenotype { .. } => None,
        }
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
            Probs::FromSequence { ll, obs1, obs2, .. } => {
                ll.iter().any(|&x| x != 0.0) || *obs1 > 0 || *obs2 > 0
            }
            Probs::FromGenotypeLikelihoods { ll } => ll.iter().any(|&x| x != 0.0),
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
    /// summed, then `setLogLikelihoods`; the counts added.
    pub fn merge(&mut self, other: &Probs) {
        match (self, other) {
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
            _ => unreachable!("only sequence evidence of one block is merged"),
        }
    }

    /// `getObsAllele1`, `getObsAllele2`: 0 for VCF evidence.
    pub fn observations(&self) -> (u32, u32) {
        match self {
            Probs::FromSequence { obs1, obs2, .. } => (*obs1, *obs2),
            _ => (0, 0),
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
