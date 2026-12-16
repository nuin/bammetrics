//! The contaminator evidence of ExtractFingerprint and IdentifyContaminant
//! (`HaplotypeProbabilitiesFromContaminatorSequence`), the sublist draw of
//! `locusMaxReads` and the sample of the `<UNKNOWN>` read group.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::super::probabilities::OTHER_CONTAMINATION;
use super::super::reads::{ReadOptions, fingerprint_reads_with, random_sublist};
use super::super::vcf_out::gls_to_pls;
use super::super::*;
use crate::haplotype_map::{HaplotypeMap, Snp};
use crate::java_random::JavaRandom;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fingerprint")
        .join(name)
}

fn snp() -> Snp {
    Snp::new(
        "s".to_owned(),
        "chr1".to_owned(),
        100,
        b'A',
        b'G',
        0.3,
        Vec::new(),
    )
    .unwrap()
}

fn map_of(probs: &Probs) -> [[f64; 3]; 3] {
    match probs {
        Probs::FromContaminator { map, .. } => *map,
        _ => panic!("contaminator evidence"),
    }
}

/// One base at quality 30 and contamination 0.2: each of the nine cells is
/// `log10` of the mixed term (values from Python's `math.log10`, to the
/// last few units).
#[test]
fn contaminator_add_base() {
    let snp = snp();
    let prior = [0.49, 0.42, 0.09];
    let expected_ref = [
        [
            -0.0004345117740176917,
            -0.22199353857649176,
            -0.6976690713156009,
        ],
        [
            -0.04614370177501413,
            -std::f64::consts::LOG10_2,
            -0.9965394678904936,
        ],
        [-0.09723585607591392, -0.3977229156998075, -3.0],
    ];
    let expected_alt = [
        [-3.0, -0.3977229156998074, -0.09723585607591392],
        [
            -0.9965394678904935,
            -std::f64::consts::LOG10_2,
            -0.04614370177501413,
        ],
        [
            -0.6976690713156006,
            -0.22199353857649168,
            -0.0004345117740176917,
        ],
    ];
    for (base, expected) in [(b'A', expected_ref), (b'G', expected_alt)] {
        let mut probs = Probs::from_contaminator(0.2, prior);
        probs.add_base(&snp, base, 30).unwrap();
        let map = map_of(&probs);
        for c in 0..3 {
            for m in 0..3 {
                assert!(
                    (map[c][m] - expected[c][m]).abs() < 1e-15,
                    "{c} {m}: {} {}",
                    map[c][m],
                    expected[c][m]
                );
            }
        }
        assert_eq!(probs.total_obs(), 1);
    }
    // A base of neither allele counts, looks up no quality, adds nothing.
    let mut probs = Probs::from_contaminator(0.2, prior);
    probs.add_base(&snp, b'T', 200).unwrap();
    assert_eq!(map_of(&probs), [[0.0; 3]; 3]);
    assert_eq!((probs.observations(), probs.total_obs()), ((0, 0), 1));
    // Allele 1 past htsjdk's quality table fails, after it counts.
    assert!(probs.add_base(&snp, b'A', 101).is_err());
}

/// Contamination 0: theta does not depend on the contaminant's genotype,
/// so every row is equal and every PL 0 (probe: ExtractFingerprint
/// `EXTRACT_CONTAMINATION=true C=0`).
#[test]
fn contaminator_c_zero_flat() {
    let snp = snp();
    let mut probs = Probs::from_contaminator(0.0, [0.49, 0.42, 0.09]);
    for (base, qual) in [(b'A', 30), (b'G', 20), (b'A', 35), (b'A', 40)] {
        probs.add_base(&snp, base, qual).unwrap();
    }
    assert_eq!(gls_to_pls(&probs.java_log_likelihoods()), [0, 0, 0]);
    // No base: the likelihoods of the prior alone, every PL 0.
    let empty = Probs::from_contaminator(0.3, [0.49, 0.42, 0.09]);
    assert_eq!(gls_to_pls(&empty.java_log_likelihoods()), [0, 0, 0]);
}

/// A merge adds the counts and the maps, and the likelihoods are those of
/// the summed map, as if one block had seen every base.
#[test]
fn contaminator_merge_sums_map() {
    let snp = snp();
    let prior = [0.49, 0.42, 0.09];
    let bases_a = [(b'A', 30), (b'G', 25), (b'C', 30)];
    let bases_b = [(b'G', 30), (b'G', 40)];
    let mut a = Probs::from_contaminator(0.2, prior);
    let mut b = Probs::from_contaminator(0.2, prior);
    let mut both = Probs::from_contaminator(0.2, prior);
    for &(base, qual) in &bases_a {
        a.add_base(&snp, base, qual).unwrap();
        both.add_base(&snp, base, qual).unwrap();
    }
    for &(base, qual) in &bases_b {
        b.add_base(&snp, base, qual).unwrap();
        both.add_base(&snp, base, qual).unwrap();
    }
    let (map_a, map_b) = (map_of(&a), map_of(&b));
    a.try_merge(&b).unwrap();
    let merged = map_of(&a);
    for c in 0..3 {
        for m in 0..3 {
            assert_eq!(
                merged[c][m].to_bits(),
                (map_a[c][m] + map_b[c][m]).to_bits()
            );
        }
    }
    assert_eq!(a.observations(), (1, 3));
    assert_eq!(a.total_obs(), 5);
    let pls = gls_to_pls(&a.java_log_likelihoods());
    let summed = gls_to_pls(&both.java_log_likelihoods());
    assert_eq!(pls, summed);
}

#[test]
fn contaminator_merge_refuses_other_c() {
    let prior = [0.49, 0.42, 0.09];
    let mut a = Probs::from_contaminator(0.2, prior);
    let b = Probs::from_contaminator(0.3, prior);
    assert_eq!(a.try_merge(&b).unwrap_err(), OTHER_CONTAMINATION);
    assert_eq!(
        OTHER_CONTAMINATION,
        "Can only merge HaplotypeProbabilitiesFromContaminatorSequence with the same \
         contamination value."
    );
}

/// `MathUtil.randomSublist` on `Random(42)`: no draw at or under the cap,
/// one `nextDouble` per item until full.
#[test]
fn random_sublist_draws() {
    let mut rng = JavaRandom::new(42);
    let list: Vec<usize> = (0..5).collect();
    assert_eq!(random_sublist(&list, 5, &mut rng), list);
    assert_eq!(random_sublist(&list, 9, &mut rng), list);
    // The stream is untouched by the two calls above.
    let mut fresh = JavaRandom::new(42);
    let picked = random_sublist(&list, 2, &mut rng);
    let mut expected = Vec::new();
    let (mut still, mut available) = (2usize, 5usize);
    for &item in &list {
        if fresh.next_double() < still as f64 / available as f64 {
            expected.push(item);
            still -= 1;
        }
        if still == 0 {
            break;
        }
        available -= 1;
    }
    assert_eq!(picked, expected);
    assert_eq!(rng.next_double().to_bits(), fresh.next_double().to_bits());
}

/// `defaultSampleID`: the `<UNKNOWN>` read group of a lenient run takes
/// `SAMPLE_ALIAS` as its sample; LB and PU stay `<UNKNOWN>`.
#[test]
fn default_sample_for_unknown_rg() {
    let details = IdDetails::unknown_of("file:///x.bam", Some("ZZ"));
    assert_eq!(details.sample.as_deref(), Some("ZZ"));
    assert_eq!(details.library.as_deref(), Some(UNKNOWN));
    assert_eq!(details.platform_unit.as_deref(), Some("<UNKNOWN>.0.ZZZ"));
    assert_eq!(
        IdDetails::unknown("file:///x.bam").sample.as_deref(),
        Some(UNKNOWN)
    );
    let map = Arc::new(HaplotypeMap::read(&data("map.haplotype_map.txt")).unwrap());
    let norg = data("norg.bam");
    let input = norg.to_string_lossy().into_owned();
    let options = ReadOptions {
        lenient: true,
        default_sample: Some("ZZ".to_owned()),
        contamination: Some(0.2),
        locus_max_reads: 50,
        ..ReadOptions::default()
    };
    let finished = crate::pass::run(&norg, 1, |header| {
        fingerprint_reads_with(
            header,
            Arc::clone(&map),
            &input,
            "file:///norg.bam",
            options,
        )
    })
    .unwrap();
    let file = finished.sink.finish().unwrap();
    let unknown = file
        .iter()
        .find(|(d, _)| d.platform_unit.as_deref() == Some("<UNKNOWN>.0.ZZZ"))
        .unwrap();
    assert_eq!(unknown.0.sample.as_deref(), Some("ZZ"));
    assert!(unknown.1.blocks.values().all(
        |p| matches!(p, Probs::FromContaminator { contamination, .. } if *contamination == 0.2)
    ));
}
