//! `FingerprintChecker.calculateMatchResults` and the `TreeSet` of
//! `MatchResults` CheckFingerprint takes the first of.

use crate::commons_math::mersenne::{MersenneTwister, next_permutation};
use crate::haplotype_map::{DiploidGenotype, HaplotypeMap};
use crate::picard_math::set_log_likelihoods;
use crate::tree_set::TreeSet;

use super::{Fingerprint, Probs, match_order};

/// One block present in both fingerprints (`LocusResult`).
#[derive(Clone, Debug, PartialEq)]
pub struct LocusResult {
    /// The representative SNP: block and slot.
    pub snp: (usize, usize),
    pub expected: DiploidGenotype,
    pub observed: DiploidGenotype,
    /// `getLodMostProbableGenotype` of the observed evidence.
    pub lod: f64,
    pub obs_a: u32,
    pub obs_b: u32,
}

/// The comparison of an observed fingerprint with one expected sample
/// (`MatchResults`).
#[derive(Clone, Debug, PartialEq)]
pub struct MatchResults {
    pub sample: String,
    /// `LL_EXPECTED_SAMPLE`: the log likelihood of the data given that both
    /// come from one sample.
    pub ll_expected: f64,
    /// `LL_RANDOM_SAMPLE`: the same for two unrelated samples.
    pub ll_random: f64,
    /// `ll_expected - ll_random`.
    pub lod: f64,
    /// In `Snp.compareTo` order (contig by `String.compareTo`, position).
    pub loci: Vec<LocusResult>,
}

/// The counts of a summary row (`FingerprintingSummaryMetrics`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Summary {
    pub with_genotypes: u32,
    pub checked: u32,
    pub matching: u32,
    pub het_as_hom: u32,
    pub hom_as_het: u32,
    pub hom_as_other_hom: u32,
}

impl MatchResults {
    /// The summary counts of `CheckFingerprint.doWork`: every locus has a
    /// genotype; one whose LOD reaches `threshold` is checked and compared.
    pub fn summary(&self, threshold: f64) -> Summary {
        let mut s = Summary::default();
        for locus in &self.loci {
            s.with_genotypes += 1;
            if locus.lod >= threshold {
                s.checked += 1;
                let (expected, observed) = (locus.expected, locus.observed);
                if expected == observed {
                    s.matching += 1;
                }
                if expected.is_het() && !observed.is_het() {
                    s.het_as_hom += 1;
                }
                if !expected.is_het() && observed.is_het() {
                    s.hom_as_het += 1;
                }
                if !expected.is_het() && !observed.is_het() && expected != observed {
                    s.hom_as_other_hom += 1;
                }
            }
        }
        s
    }
}

/// `calculateMatchResults(observed, expected, 0)`: over the expected
/// blocks in `TreeMap` order, each block the observed fingerprint also has
/// gives a locus result; when both have evidence its two log likelihoods
/// are added (`llSwap + (a + b)` for the random-sample one). The tumor and
/// normal LODs Picard also sums are not printed by CheckFingerprint.
pub fn calculate_match(
    observed: &Fingerprint,
    expected: &Fingerprint,
    map: &HaplotypeMap,
) -> MatchResults {
    let mut ll_no_swap = 0.0;
    let mut ll_swap = 0.0;
    let mut loci = Vec::new();
    for (key, probs2) in &expected.blocks {
        let Some(probs1) = observed.blocks.get(key) else {
            continue;
        };
        let block = &map.blocks[key.block];
        let prior = &block.freqs;
        let slot = probs2.representative(block);
        let snp = block.snp(slot);
        let (obs_a, obs_b) = probs1.observations();
        loci.push(LocusResult {
            snp: (key.block, slot),
            expected: probs2.most_likely(snp, prior),
            observed: probs1.most_likely(snp, prior),
            lod: probs1.lod_most_probable(prior),
            obs_a,
            obs_b,
        });
        if probs1.has_evidence() && probs2.has_evidence() {
            ll_no_swap += probs1.shifted_given_other(probs2, prior);
            ll_swap += probs1.shifted(prior) + probs2.shifted(prior);
        }
    }
    loci.sort_by(|a, b| map.snp(a.snp).compare(map.snp(b.snp)));
    MatchResults {
        sample: expected.sample.clone().unwrap_or_default(),
        ll_expected: ll_no_swap,
        ll_random: ll_swap,
        lod: ll_no_swap - ll_swap,
        loci,
    }
}

/// `FingerprintResults.getMatchResults().first()`: the observed fingerprint
/// matched against every expected one, in the order given, into a Java
/// `TreeSet` by LOD (largest first) then sample name. An empty expected
/// fingerprint has LOD 0, so it is first whenever the expected sample's
/// LOD is negative. `None` for no expected fingerprint.
pub fn best_match(
    observed: &Fingerprint,
    expected: &[(String, Fingerprint)],
    map: &HaplotypeMap,
) -> Option<MatchResults> {
    let mut set = TreeSet::with_capacity(expected.len());
    for (_, fingerprint) in expected {
        set.add(calculate_match(observed, fingerprint, map), |a, b| {
            match_order(a.lod, &a.sample, b.lod, &b.sample)
        });
    }
    set.poll_first()
}

/// The three LODs of a CrosscheckFingerprints row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairLods {
    /// `LOD_SCORE`: `llNoSwap - llSwap`.
    pub lod: f64,
    /// `LOD_SCORE_TUMOR_NORMAL`: 0 when tumor-aware results are off.
    pub tumor_normal: f64,
    /// `LOD_SCORE_NORMAL_TUMOR`: 0 when tumor-aware results are off.
    pub normal_tumor: f64,
}

/// `calculateMatchResults(lhs, rhs, loh, false, tumor_aware)`: over the
/// right fingerprint's blocks in `TreeMap` order, each block the left one
/// also has and both with evidence adds `p1.givenOther(p2)` to `llNoSwap`
/// and `p1.shifted() + p2.shifted()` to `llSwap`; with `tumor_aware`, the
/// tumor-normal sum adds `p1T.givenOther(p2) - p1T.shifted() - p2.shifted()`
/// and the normal-tumor sum `p2T.givenOther(p1) - p2T.shifted() -
/// p1.shifted()`, where `pT` is the block read as a tumor's
/// ([`Probs::normal_given_tumor`]). Each expression in Java's order.
pub fn calculate_pair(
    lhs: &Fingerprint,
    rhs: &Fingerprint,
    map: &HaplotypeMap,
    loh: f64,
    tumor_aware: bool,
) -> PairLods {
    use crate::picard_math::{log10_dot, multiply};
    let mut ll_no_swap = 0.0;
    let mut ll_swap = 0.0;
    let mut tumor_normal = 0.0;
    let mut normal_tumor = 0.0;
    for (key, probs2) in &rhs.blocks {
        let Some(probs1) = lhs.blocks.get(key) else {
            continue;
        };
        if !(probs1.has_evidence() && probs2.has_evidence()) {
            continue;
        }
        let prior = &map.blocks[key.block].freqs;
        ll_no_swap += probs1.shifted_given_other(probs2, prior);
        ll_swap += probs1.shifted(prior) + probs2.shifted(prior);
        if tumor_aware {
            let p1t = probs1.normal_given_tumor(loh);
            let p2t = probs2.normal_given_tumor(loh);
            tumor_normal += log10_dot(&p1t, &multiply(&probs2.likelihoods(), prior))
                - log10_dot(&p1t, prior)
                - probs2.shifted(prior);
            normal_tumor += log10_dot(&p2t, &multiply(&probs1.likelihoods(), prior))
                - log10_dot(&p2t, prior)
                - probs1.shifted(prior);
        }
    }
    PairLods {
        lod: ll_no_swap - ll_swap,
        tumor_normal,
        normal_tumor,
    }
}

/// `CalculateFingerprintMetrics.randomizeFingerprint`: a fingerprint of no
/// sample whose every block holds `HaplotypeProbabilitiesFromGenotypeLikelihoods`
/// of the block's log likelihoods (`getLogLikelihoods`) permuted by
/// `nextPermutation(3, 3)` on `rg`, blocks in `TreeMap` order. Each value
/// is added to a fresh `{0, 0, 0}` (`MathUtil.sum`, so `-0.0` becomes
/// `0.0`), then `setLogLikelihoods`.
pub fn randomize(fp: &Fingerprint, rg: &mut MersenneTwister) -> Fingerprint {
    let mut out = Fingerprint::new(None);
    for (key, probs) in &fp.blocks {
        let ll = probs.java_log_likelihoods();
        let p = next_permutation(rg, 3, 3);
        let mut sum = [0.0; 3];
        for (cell, &at) in sum.iter_mut().zip(&p) {
            *cell = 0.0 + ll[at as usize];
        }
        set_log_likelihoods(&mut sum);
        out.blocks
            .insert(*key, Probs::FromGenotypeLikelihoods { ll: sum });
    }
    out
}
