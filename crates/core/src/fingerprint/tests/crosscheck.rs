//! The CrosscheckFingerprints pieces against Picard 3.5.0's output for the
//! same input: the W27 probes (`.superpowers/sdd/w27-crosscheck/probes/`),
//! whose rows are copied here as literals.
//!
//! The probes read the W26 tier C corpus that
//! `tests/concordance/fingerprint_inputs.py target/fingerprint-corpus`
//! writes (about 13 s); the tests that fingerprint its BAMs skip with a
//! note when it is absent. The others need no file. Every probe input is
//! named by the URI the probe had, since the row order hashes it.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::bam;
use noodles::sam::alignment::io::Write as _;

use super::super::crosscheck::{
    FingerprintResult, Keyed, cap_all, first_map, matrix_text, merge_by, result,
};
use super::super::matching::calculate_pair;
use super::super::reads::{ReadOptions, check_read_group_samples, fingerprint_reads_with};
use super::super::tsv::{duplicates_sentence, multiple_samples_sentence, read_two_column};
use super::super::*;
use crate::haplotype_map::HaplotypeMap;
use crate::java::hash_map_order_checked;
use crate::metrics_file::format_double;

const SCRATCH: &str = "file:///private/tmp/claude-501/-Users-nuin-Projects-bammetrics/5ed84873-b6ae-4fd8-9226-2b0c16eefc17/scratchpad/";

/// The probe URI of corpus case `seed`.
fn case_uri(seed: u32) -> String {
    format!("{SCRATCH}fpc/cases/case_{seed}.bam")
}

/// The probe URI of a hand-made input.
fn in_uri(name: &str) -> String {
    format!("{SCRATCH}in/{name}")
}

/// The tier C corpus, when written.
fn corpus() -> Option<PathBuf> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/fingerprint-corpus");
    if dir.join("cases/case_1.bam").is_file() && dir.join("map_main.haplotype_map.txt").is_file() {
        Some(dir)
    } else {
        eprintln!(
            "skipped: no tier C corpus (tests/concordance/fingerprint_inputs.py \
             target/fingerprint-corpus)"
        );
        None
    }
}

fn scratch(name: &str) -> PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-crosscheck-{name}-{}-{call}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn main_map(corpus: &Path) -> Arc<HaplotypeMap> {
    Arc::new(HaplotypeMap::read(&corpus.join("map_main.haplotype_map.txt")).unwrap())
}

/// `fingerprintSamFile` of `path` as Picard saw it at `uri`.
fn fingerprints(
    map: &Arc<HaplotypeMap>,
    path: &Path,
    uri: &str,
    options: ReadOptions,
) -> crate::error::Result<Vec<(IdDetails, Fingerprint)>> {
    let input = path.to_string_lossy().into_owned();
    let finished = crate::pass::run(path, 1, |header| {
        fingerprint_reads_with(header, Arc::clone(map), &input, uri, options)
    })?;
    finished.sink.finish()
}

/// The three maps: first, capped, merged.
fn grouped(
    files: Vec<Vec<(IdDetails, Fingerprint)>>,
    by: CrosscheckBy,
    max_effect: f64,
) -> Vec<Keyed> {
    let count = files.len();
    merge_by(
        cap_all(first_map(files, count).unwrap(), max_effect).unwrap(),
        by,
    )
    .unwrap()
}

/// The first seven columns of every row of `crossCheckGrouped(groups,
/// groups)` and the matrix of LODs.
fn rows(
    groups: &[Keyed],
    map: &HaplotypeMap,
    by: CrosscheckBy,
    loh: f64,
    tumor: bool,
    threshold: f64,
) -> (Vec<String>, Vec<Vec<f64>>) {
    let mut lines = Vec::new();
    let mut matrix = Vec::new();
    for lhs in groups {
        let mut row = Vec::new();
        for rhs in groups {
            let lods = calculate_pair(&lhs.fp, &rhs.fp, map, loh, tumor);
            let expected = lhs.details.sample == rhs.details.sample;
            lines.push(format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                lhs.details.group.as_deref().unwrap_or(""),
                rhs.details.group.as_deref().unwrap_or(""),
                result(lods.lod, threshold, expected).name(),
                by.name(),
                format_double(lods.lod),
                format_double(lods.tumor_normal),
                format_double(lods.normal_tumor)
            ));
            row.push(lods.lod);
        }
        matrix.push(row);
    }
    (lines, matrix)
}

fn keys_of(groups: &[Keyed]) -> Vec<String> {
    groups
        .iter()
        .map(|g| g.details.group.clone().unwrap_or_default())
        .collect()
}

/// A copy of corpus case `seed` with each record changed by `edit`, given
/// the record's index.
fn edited_copy(
    corpus: &Path,
    seed: u32,
    name: &str,
    edit: impl Fn(usize, &mut noodles::sam::alignment::RecordBuf),
) -> PathBuf {
    let mut reader = bam::io::reader::Builder
        .build_from_path(corpus.join(format!("cases/case_{seed}.bam")))
        .unwrap();
    let header = reader.read_header().unwrap();
    let out = scratch(name).join(format!("{name}.bam"));
    let mut writer = bam::io::writer::Builder.build_from_path(&out).unwrap();
    writer.write_header(&header).unwrap();
    for (i, record) in reader.record_bufs(&header).enumerate() {
        let mut record = record.unwrap();
        edit(i, &mut record);
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish().unwrap();
    out
}

/// A header-only SAM file on the corpus dictionary with one read group.
fn header_only(name: &str, read_group: &str) -> PathBuf {
    let text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:60000\tM5:ddda98c55d797a5f800ec1b8588d9602\n\
         @SQ\tSN:chr2\tLN:40000\tM5:0447cdb52ad1276a07a8b781befb2de2\n\
         @SQ\tSN:chrM\tLN:12000\tM5:bdaf23b6061b4e24829b39f2105a202c\n\
         {read_group}\n"
    );
    let path = scratch(name).join(format!("{name}.sam"));
    std::fs::write(&path, text).unwrap();
    path
}

/// A sequence block with `obs1` bases of allele 1 and `obs2` of allele 2
/// at quality 30, on the first block of `map`.
fn evidence(map: &HaplotypeMap, obs1: u32, obs2: u32) -> Probs {
    let snp = map.blocks[0].snp(0);
    let mut probs = Probs::from_sequence();
    for _ in 0..obs1 {
        probs.add_base(snp, snp.allele1, 30).unwrap();
    }
    for _ in 0..obs2 {
        probs.add_base(snp, snp.allele2, 30).unwrap();
    }
    probs
}

fn small_map() -> HaplotypeMap {
    HaplotypeMap::read(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/fingerprint/probe/map.txt"),
    )
    .unwrap()
}

#[test]
fn cap_untouched_block() {
    let capped = Probs::from_sequence().cap(-3.0);
    let third = -crate::java_math::log10(3.0);
    let Probs::Capped { ll, floor } = capped else {
        panic!("a capped block")
    };
    assert_eq!(ll.map(f64::to_bits), [third.to_bits(); 3]);
    assert_eq!(floor, -3.0);
    assert!(capped.has_evidence());
    assert_eq!(capped.observations(), (0, 0));
}

#[test]
fn cap_negative_effect_uniform() {
    // `MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK=-1`: the floor is +1, so every
    // value is raised to it and every block is uniform.
    let map = small_map();
    let a = evidence(&map, 9, 0).cap(1.0);
    let b = evidence(&map, 2, 7).cap(1.0);
    assert_eq!(a, b);
    let Some(corpus) = corpus() else { return };
    // Probe `neg_effect`: cases 1 and 7 by SAMPLE, no LOD other than 0, so
    // Picard wrote no file.
    let map = main_map(&corpus);
    let files: Vec<_> = [1, 7]
        .iter()
        .map(|&s| {
            fingerprints(
                &map,
                &corpus.join(format!("cases/case_{s}.bam")),
                &case_uri(s),
                ReadOptions::default(),
            )
            .unwrap()
        })
        .collect();
    let groups = grouped(files, CrosscheckBy::Sample, -1.0);
    let (_, matrix) = rows(&groups, &map, CrosscheckBy::Sample, 0.5, true, 0.0);
    assert!(matrix.iter().flatten().all(|&lod| lod == 0.0), "{matrix:?}");
}

#[test]
fn deep_copy_recaps() {
    let map = small_map();
    let capped = evidence(&map, 5, 3).cap(-3.0);
    let copy = capped.deep_copy();
    assert_eq!(copy, capped.cap(-3.0));
    let (Probs::Capped { ll: a, .. }, Probs::Capped { ll: b, .. }) = (&capped, &copy) else {
        panic!("capped blocks")
    };
    for (x, y) in a.iter().zip(b) {
        assert!((x - y).abs() < 1e-15, "{x} {y}");
    }
    let sequence = evidence(&map, 5, 3);
    assert_eq!(sequence.deep_copy(), sequence);
    // A fingerprint merged into an empty one gets deep copies.
    let mut fp = Fingerprint::new(Some("S".to_owned()));
    let order = BlockOrder::new(&map);
    fp.blocks.insert(order.key(0), capped.clone());
    let mut merged = Fingerprint::new(None);
    merged.merge(&fp);
    assert_eq!(merged.blocks[&order.key(0)], copy);
}

#[test]
fn merge_sums_then_normalizes() {
    let map = small_map();
    let mut a = evidence(&map, 5, 3).cap(-3.0);
    let b = evidence(&map, 0, 4).cap(-3.0);
    let (Probs::Capped { ll: x, .. }, Probs::Capped { ll: y, .. }) = (&a, &b) else {
        panic!("capped blocks")
    };
    let mut sum = [x[0] + y[0], x[1] + y[1], x[2] + y[2]];
    crate::picard_math::set_log_likelihoods(&mut sum);
    a.merge(&b);
    assert_eq!(
        a,
        Probs::Capped {
            ll: sum,
            floor: -3.0
        }
    );
}

#[test]
fn tumor_aware_loh0_equals_lod() {
    let Some(corpus) = corpus() else { return };
    let (lines, _) = c1_c7_sample(&corpus, 0.0);
    assert_eq!(
        lines,
        [
            "P02\tP02\tEXPECTED_MATCH\tSAMPLE\t43.756854\t43.756854\t43.756854",
            "P02\tP05\tEXPECTED_MISMATCH\tSAMPLE\t-97.85302\t-97.85302\t-97.85302",
            "P05\tP02\tEXPECTED_MISMATCH\tSAMPLE\t-97.85302\t-97.85302\t-97.85302",
            "P05\tP05\tEXPECTED_MATCH\tSAMPLE\t39.538405\t39.538405\t39.538405",
        ]
    );
}

/// Cases 1 and 7 by SAMPLE at `LOSS_OF_HET_RATE` `loh` (probes `loh0`,
/// `loh1`).
fn c1_c7_sample(corpus: &Path, loh: f64) -> (Vec<String>, Vec<Vec<f64>>) {
    let map = main_map(corpus);
    let files: Vec<_> = [1, 7]
        .iter()
        .map(|&s| {
            fingerprints(
                &map,
                &corpus.join(format!("cases/case_{s}.bam")),
                &case_uri(s),
                ReadOptions::default(),
            )
            .unwrap()
        })
        .collect();
    let groups = grouped(files, CrosscheckBy::Sample, 3.0);
    rows(&groups, &map, CrosscheckBy::Sample, loh, true, 0.0)
}

#[test]
fn tumor_aware_loh1() {
    let Some(corpus) = corpus() else { return };
    let (lines, _) = c1_c7_sample(&corpus, 1.0);
    assert_eq!(
        lines,
        [
            "P02\tP02\tEXPECTED_MATCH\tSAMPLE\t43.756854\t13.946723\t13.946723",
            "P02\tP05\tEXPECTED_MISMATCH\tSAMPLE\t-97.85302\t-8.203057\t-38.323891",
            "P05\tP02\tEXPECTED_MISMATCH\tSAMPLE\t-97.85302\t-38.323891\t-8.203057",
            "P05\tP05\tEXPECTED_MATCH\tSAMPLE\t39.538405\t14.610175\t14.610175",
        ]
    );
}

#[test]
fn tn_equals_nt_swapped() {
    let Some(corpus) = corpus() else { return };
    let map = main_map(&corpus);
    let files: Vec<_> = [3, 7]
        .iter()
        .map(|&s| {
            fingerprints(
                &map,
                &corpus.join(format!("cases/case_{s}.bam")),
                &case_uri(s),
                ReadOptions::default(),
            )
            .unwrap()
        })
        .collect();
    let groups = grouped(files, CrosscheckBy::ReadGroup, 3.0);
    for a in &groups {
        for b in &groups {
            let ab = calculate_pair(&a.fp, &b.fp, &map, 0.5, true);
            let ba = calculate_pair(&b.fp, &a.fp, &map, 0.5, true);
            assert_eq!(
                format_double(ab.tumor_normal),
                format_double(ba.normal_tumor)
            );
            assert_eq!(format_double(ab.lod), format_double(ba.lod));
        }
    }
}

#[test]
fn empty_vs_minus_zero() {
    let Some(corpus) = corpus() else { return };
    // Probe `empty_vs`: a header-only file (PU pzz, SM PE) before cases 1
    // and 7, by read group.
    let map = main_map(&corpus);
    let empty = header_only("empty2", "@RG\tID:rg0\tSM:PE\tLB:lib0\tPU:pzz");
    let mut files =
        vec![fingerprints(&map, &empty, &in_uri("empty2.bam"), ReadOptions::default()).unwrap()];
    for s in [1, 7] {
        files.push(
            fingerprints(
                &map,
                &corpus.join(format!("cases/case_{s}.bam")),
                &case_uri(s),
                ReadOptions::default(),
            )
            .unwrap(),
        );
    }
    let groups = grouped(files, CrosscheckBy::ReadGroup, 3.0);
    let (lines, matrix) = rows(&groups, &map, CrosscheckBy::ReadGroup, 0.5, true, 0.0);
    assert_eq!(
        lines,
        [
            "pu1\tpu1\tEXPECTED_MATCH\tREADGROUP\t28.615429\t25.264041\t25.264041",
            "pu1\tpzz\tEXPECTED_MISMATCH\tREADGROUP\t-0\t0\t0",
            "pu1\tpu0\tEXPECTED_MISMATCH\tREADGROUP\t-17.34287\t-8.33111\t-7.594416",
            "pzz\tpu1\tINCONCLUSIVE\tREADGROUP\t0\t0\t0",
            "pzz\tpzz\tINCONCLUSIVE\tREADGROUP\t0\t0\t0",
            "pzz\tpu0\tINCONCLUSIVE\tREADGROUP\t0\t0\t0",
            "pu0\tpu1\tEXPECTED_MISMATCH\tREADGROUP\t-17.34287\t-7.594416\t-8.33111",
            "pu0\tpzz\tINCONCLUSIVE\tREADGROUP\t0\t0\t0",
            "pu0\tpu0\tEXPECTED_MATCH\tREADGROUP\t31.068321\t26.317214\t26.317214",
        ]
    );
    let keys = keys_of(&groups);
    assert_eq!(
        matrix_text(CrosscheckBy::ReadGroup, &keys, &keys, &matrix),
        "READGROUP\tpu1\tpzz\tpu0\n\
         pu1\t28.6154\t-0\t-17.3429\n\
         pzz\t0\t0\t0\n\
         pu0\t-17.3429\t0\t31.0683\n"
    );
    // The merged pu0 group: cases 1 (P02) and 7 (P05).
    let pu0 = &groups[2].details;
    assert_eq!(pu0.sample.as_deref(), Some(MULTIPLE_VALUES));
    assert_eq!(pu0.file, MULTIPLE_VALUES);
    assert_eq!(pu0.library.as_deref(), Some("lib0"));
    assert_eq!(pu0.run_lane, Some(-1));
}

#[test]
fn empty_alone_no_valid_checks() {
    let Some(corpus) = corpus() else { return };
    // Probe `empty_alone`: one header-only file; every LOD is exactly 0, so
    // Picard exits EXIT_CODE_WHEN_NO_VALID_CHECKS with no file.
    let map = main_map(&corpus);
    let empty = header_only("empty", "@RG\tID:rg0\tSM:P02\tLB:lib0\tPU:pu0");
    let files =
        vec![fingerprints(&map, &empty, &in_uri("empty.bam"), ReadOptions::default()).unwrap()];
    let groups = grouped(files, CrosscheckBy::ReadGroup, 3.0);
    let (_, matrix) = rows(&groups, &map, CrosscheckBy::ReadGroup, 0.5, true, 0.0);
    assert_eq!(matrix, [[0.0]]);
    assert!(matrix[0][0].is_sign_positive());
}

#[test]
fn notumor_prints_zero() {
    let Some(corpus) = corpus() else { return };
    let map = main_map(&corpus);
    let files = vec![
        fingerprints(
            &map,
            &corpus.join("cases/case_3.bam"),
            &case_uri(3),
            ReadOptions::default(),
        )
        .unwrap(),
    ];
    let groups = grouped(files, CrosscheckBy::ReadGroup, 3.0);
    let (lines, _) = rows(&groups, &map, CrosscheckBy::ReadGroup, 0.5, false, 0.0);
    assert_eq!(
        lines,
        [
            "pu1\tpu1\tEXPECTED_MATCH\tREADGROUP\t40.688878\t0\t0",
            "pu1\tpu0\tEXPECTED_MATCH\tREADGROUP\t39.980834\t0\t0",
            "pu1\tpu2\tEXPECTED_MATCH\tREADGROUP\t40.574552\t0\t0",
            "pu0\tpu1\tEXPECTED_MATCH\tREADGROUP\t39.980834\t0\t0",
            "pu0\tpu0\tEXPECTED_MATCH\tREADGROUP\t41.056338\t0\t0",
            "pu0\tpu2\tEXPECTED_MATCH\tREADGROUP\t39.866719\t0\t0",
            "pu2\tpu1\tEXPECTED_MATCH\tREADGROUP\t40.574552\t0\t0",
            "pu2\tpu0\tEXPECTED_MATCH\tREADGROUP\t39.866719\t0\t0",
            "pu2\tpu2\tEXPECTED_MATCH\tREADGROUP\t40.483283\t0\t0",
        ]
    );
}

/// The map_main cases in `INPUT` order, with each one's sample and read
/// group count (`rg<i>`, `lib<i>`, `pu<i>`).
const MAIN_CASES: [(u32, &str, usize); 60] = [
    (1, "P02", 1),
    (3, "P03", 3),
    (5, "P00", 3),
    (7, "P05", 2),
    (8, "P06", 1),
    (11, "P07", 2),
    (12, "P04", 3),
    (14, "P01", 3),
    (15, "P00", 3),
    (16, "P00", 2),
    (17, "P08", 2),
    (18, "MIX_P02_P01", 2),
    (20, "P02", 3),
    (22, "P11", 1),
    (24, "P02", 1),
    (25, "MIX_P06_P00", 2),
    (26, "P04", 3),
    (27, "P07", 2),
    (29, "P10", 3),
    (30, "P00", 1),
    (32, "P04", 2),
    (34, "P05", 1),
    (36, "P05", 1),
    (39, "P05", 1),
    (40, "P09", 1),
    (41, "MIX_P06_P05", 1),
    (42, "P10", 3),
    (43, "P05", 2),
    (44, "P06", 3),
    (46, "MIX_P01_P07", 3),
    (48, "P05", 3),
    (49, "P01", 2),
    (50, "P04", 3),
    (51, "P03", 3),
    (52, "P04", 3),
    (53, "P09", 2),
    (54, "P02", 3),
    (56, "P08", 2),
    (57, "P00", 3),
    (59, "MIX_P03_P01", 1),
    (60, "MIX_P04_P05", 1),
    (63, "P08", 2),
    (64, "MIX_P07_P01", 2),
    (65, "P06", 2),
    (71, "P05", 3),
    (73, "P04", 3),
    (74, "P09", 1),
    (78, "P01", 3),
    (81, "P08", 2),
    (82, "P02", 3),
    (84, "P04", 2),
    (87, "P02", 3),
    (88, "P06", 2),
    (89, "P05", 2),
    (90, "P01", 3),
    (91, "P03", 2),
    (93, "P07", 3),
    (97, "P03", 2),
    (98, "P05", 1),
    (100, "P02", 2),
];

/// One file's details in its `HashMap` order, with empty fingerprints:
/// the order of the maps depends on the details alone.
fn header_details(seed: u32) -> Vec<(IdDetails, Fingerprint)> {
    let (_, sample, groups) = MAIN_CASES
        .iter()
        .find(|c| c.0 == seed)
        .copied()
        .expect("a map_main case");
    let details: Vec<IdDetails> = (0..groups)
        .map(|i| {
            IdDetails::from_read_group(
                &crate::levels::ReadGroupInfo {
                    id: format!("rg{i}"),
                    sample: Some(sample.to_owned()),
                    library: Some(format!("lib{i}")),
                    platform_unit: Some(format!("pu{i}")),
                },
                &case_uri(seed),
            )
        })
        .collect();
    let hashes: Vec<i32> = details.iter().map(IdDetails::java_hash).collect();
    hash_map_order_checked(&hashes)
        .unwrap()
        .into_iter()
        .map(|i| {
            (
                details[i].clone(),
                Fingerprint::new(details[i].sample.clone()),
            )
        })
        .collect()
}

#[test]
fn row_order_l1_l2_l3() {
    // The column order of each probe's matrix (the same at NUM_THREADS 1,
    // 4 and 8), the case URI prefix cut to `case_<s>`.
    let expected: [(&str, &str, &str); 16] = [
        ("L1", "FILE", "case_8::P06 case_1::P02 case_34::P05"),
        ("L1", "SAMPLE", "P06 P02 P05"),
        ("L1", "LIBRARY", "P06::lib0 P02::lib0 P05::lib0"),
        ("L1", "READGROUP", "pu0"),
        ("L2", "FILE", "case_11::P07 case_7::P05 case_17::P08"),
        ("L2", "SAMPLE", "P07 P05 P08"),
        (
            "L2",
            "LIBRARY",
            "P05::lib1 P08::lib1 P07::lib0 P05::lib0 P08::lib0 P07::lib1",
        ),
        ("L2", "READGROUP", "pu0 pu1"),
        (
            "L3",
            "FILE",
            "case_20::P02 case_54::P02 case_14::P01 case_3::P03",
        ),
        ("L3", "SAMPLE", "P02 P01 P03"),
        (
            "L3",
            "LIBRARY",
            "P01::lib1 P02::lib0 P02::lib2 P03::lib1 P01::lib0 P01::lib2 P02::lib1 P03::lib2 \
             P03::lib0",
        ),
        ("L3", "READGROUP", "pu2 pu0 pu1"),
        (
            "BIG",
            "FILE",
            "case_24::P02 case_16::P00 case_42::P10 case_39::P05 case_50::P04 case_5::P00 \
             case_63::P08 case_40::P09 case_59::MIX_P03_P01 case_56::P08 case_78::P01 \
             case_11::P07 case_48::P05 case_17::P08 case_20::P02 case_60::MIX_P04_P05 \
             case_12::P04 case_93::P07 case_90::P01 case_71::P05 case_26::P04 case_100::P02 \
             case_15::P00 case_8::P06 case_25::MIX_P06_P00 case_82::P02 case_29::P10 \
             case_88::P06 case_34::P05 case_97::P03 case_1::P02 case_52::P04 case_89::P05 \
             case_44::P06 case_22::P11 case_53::P09 case_7::P05 case_41::MIX_P06_P05 \
             case_30::P00 case_18::MIX_P02_P01 case_36::P05 case_14::P01 case_74::P09 \
             case_91::P03 case_65::P06 case_46::MIX_P01_P07 case_73::P04 case_64::MIX_P07_P01 \
             case_84::P04 case_87::P02 case_32::P04 case_49::P01 case_81::P08 case_57::P00 \
             case_27::P07 case_54::P02 case_43::P05 case_98::P05 case_51::P03 case_3::P03",
        ),
        (
            "BIG",
            "SAMPLE",
            "P00 P01 P10 MIX_P04_P05 MIX_P01_P07 P04 P05 P02 P03 MIX_P07_P01 P11 MIX_P06_P05 \
             MIX_P03_P01 MIX_P06_P00 MIX_P02_P01 P08 P09 P06 P07",
        ),
        (
            "BIG",
            "LIBRARY",
            "MIX_P02_P01::lib0 P08::lib1 P05::lib1 P04::lib1 P07::lib1 P11::lib0 P06::lib1 \
             MIX_P06_P00::lib1 P01::lib1 MIX_P07_P01::lib1 P00::lib1 P03::lib1 P02::lib1 \
             MIX_P06_P05::lib0 MIX_P01_P07::lib1 P10::lib2 P10::lib1 MIX_P03_P01::lib0 \
             P07::lib2 MIX_P01_P07::lib0 P09::lib1 P00::lib0 P01::lib0 MIX_P02_P01::lib1 \
             MIX_P07_P01::lib0 P08::lib0 P09::lib0 P06::lib0 P07::lib0 MIX_P04_P05::lib0 \
             P04::lib0 P05::lib0 P02::lib0 P03::lib0 MIX_P06_P00::lib0 P01::lib2 P06::lib2 \
             P00::lib2 P05::lib2 MIX_P01_P07::lib2 P04::lib2 P03::lib2 P02::lib2 P10::lib0",
        ),
        ("BIG", "READGROUP", "pu2 pu0 pu1"),
    ];
    let prefix = format!("{SCRATCH}fpc/cases/");
    for (set, by, order) in expected {
        let seeds: Vec<u32> = match set {
            "L1" => vec![1, 8, 34],
            "L2" => vec![7, 11, 17],
            "L3" => vec![3, 14, 20, 54],
            _ => MAIN_CASES.iter().map(|c| c.0).collect(),
        };
        let files: Vec<_> = seeds.iter().map(|&s| header_details(s)).collect();
        let by = CrosscheckBy::parse(by).unwrap();
        let groups = grouped(files, by, 3.0);
        let keys: Vec<String> = keys_of(&groups)
            .into_iter()
            .map(|k| k.replace(&prefix, "").replace(".bam", ""))
            .collect();
        assert_eq!(keys.join(" "), order, "{set} {}", by.name());
    }
}

#[test]
fn unknown_read_group_lenient() {
    let Some(corpus) = corpus() else { return };
    // Probe `norg_lenient`: case 1 with its first 400 records' RG removed.
    let map = main_map(&corpus);
    let tag = noodles::sam::alignment::record::data::field::Tag::READ_GROUP;
    let norg = edited_copy(&corpus, 1, "norg", |i, record| {
        if i < 400 {
            record.data_mut().remove(&tag);
        }
    });
    let strict = fingerprints(&map, &norg, &in_uri("norg.bam"), ReadOptions::default());
    let message = strict.unwrap_err().to_string();
    assert!(
        message.contains(&format!(
            "Found read with no readgroup: c1_17 in file: {}",
            norg.display()
        )),
        "{message}"
    );
    let lenient = ReadOptions {
        lenient: true,
        ..ReadOptions::default()
    };
    let file = fingerprints(&map, &norg, &in_uri("norg.bam"), lenient).unwrap();
    let unknown = &file
        .iter()
        .find(|(d, _)| d.sample.as_deref() == Some(UNKNOWN))
        .unwrap()
        .0;
    assert_eq!(unknown.platform_unit.as_deref(), Some("<UNKNOWN>.0.ZZZ"));
    assert_eq!(unknown.run_barcode.as_deref(), Some(UNKNOWN));
    assert_eq!(unknown.run_lane, Some(0));
    assert_eq!(unknown.molecular_barcode.as_deref(), Some("ZZZ"));
    assert_eq!(unknown.library.as_deref(), Some(UNKNOWN));
    let groups = grouped(vec![file], CrosscheckBy::ReadGroup, 3.0);
    let (lines, _) = rows(&groups, &map, CrosscheckBy::ReadGroup, 0.5, true, 0.0);
    assert_eq!(
        lines,
        [
            "pu0\tpu0\tEXPECTED_MATCH\tREADGROUP\t43.049354\t34.858231\t34.858231",
            "pu0\t<UNKNOWN>.0.ZZZ\tUNEXPECTED_MATCH\tREADGROUP\t0.434424\t0.433638\t0.41297",
            "<UNKNOWN>.0.ZZZ\tpu0\tUNEXPECTED_MATCH\tREADGROUP\t0.434424\t0.41297\t0.433638",
            "<UNKNOWN>.0.ZZZ\t<UNKNOWN>.0.ZZZ\tEXPECTED_MATCH\tREADGROUP\t1.120106\t1.007808\t\
             1.007808",
        ]
    );
}

#[test]
fn allow_duplicates() {
    // The fixture of every read flagged duplicate: no evidence by default,
    // evidence with ALLOW_DUPLICATE_READS.
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/fingerprint");
    let map = Arc::new(HaplotypeMap::read(&data.join("map.haplotype_map.txt")).unwrap());
    let dups = data.join("dups.bam");
    let uri = "file:///dups.bam";
    let default = fingerprints(&map, &dups, uri, ReadOptions::default()).unwrap();
    assert!(
        default
            .iter()
            .all(|(_, fp)| fp.blocks.values().all(|p| !p.has_evidence()))
    );
    let allowed = ReadOptions {
        allow_duplicates: true,
        ..ReadOptions::default()
    };
    let with = fingerprints(&map, &dups, uri, allowed.clone()).unwrap();
    assert!(
        with.iter()
            .any(|(_, fp)| fp.blocks.values().any(Probs::has_evidence))
    );
    let Some(corpus) = corpus() else { return };
    // Probes `dup_allow` and `dup_default`: case 1 with every record
    // flagged duplicate, then case 1, by read group.
    let map = main_map(&corpus);
    let dup = edited_copy(&corpus, 1, "dup", |_, record| {
        let flags = record.flags() | noodles::sam::alignment::record::Flags::DUPLICATE;
        *record.flags_mut() = flags;
    });
    for (options, expected) in [
        (
            allowed,
            "pu0\tpu0\tEXPECTED_MATCH\tREADGROUP\t43.985272\t35.668659\t35.668659",
        ),
        (
            ReadOptions::default(),
            "pu0\tpu0\tEXPECTED_MATCH\tREADGROUP\t43.756854\t35.474175\t35.474175",
        ),
    ] {
        let files = vec![
            fingerprints(&map, &dup, &in_uri("dup.bam"), options.clone()).unwrap(),
            fingerprints(
                &map,
                &corpus.join("cases/case_1.bam"),
                &case_uri(1),
                options,
            )
            .unwrap(),
        ];
        let groups = grouped(files, CrosscheckBy::ReadGroup, 3.0);
        let (lines, _) = rows(&groups, &map, CrosscheckBy::ReadGroup, 0.5, true, 0.0);
        assert_eq!(lines, [expected]);
    }
}

#[test]
fn bigmatrix_cells() {
    let Some(corpus) = corpus() else { return };
    // Probe `bigmatrix`: the 60 map_main cases by SAMPLE at MAX_EFFECT 60.
    let map = main_map(&corpus);
    let files: Vec<_> = MAIN_CASES
        .iter()
        .map(|&(s, _, _)| {
            fingerprints(
                &map,
                &corpus.join(format!("cases/case_{s}.bam")),
                &case_uri(s),
                ReadOptions::default(),
            )
            .unwrap()
        })
        .collect();
    let groups = grouped(files, CrosscheckBy::Sample, 60.0);
    let (_, matrix) = rows(&groups, &map, CrosscheckBy::Sample, 0.5, false, 0.0);
    let keys = keys_of(&groups);
    let text = matrix_text(CrosscheckBy::Sample, &keys, &keys, &matrix);
    assert_eq!(text, include_str!("bigmatrix.matrix"));
    assert!(text.contains("\t-1,003.1087"));
}

#[test]
fn id_details_merge() {
    // Probe `lanes_SAMPLE`: three read groups of one sample, PUs
    // FC1.1.AAA (lib0), FC2.1 (lib2), FC1.2.AAA (lib1), merged by SAMPLE.
    let uri = in_uri("lanes.bam");
    let details: Vec<IdDetails> = [
        ("FC1.1.AAA", "lib0"),
        ("FC2.1", "lib2"),
        ("FC1.2.AAA", "lib1"),
    ]
    .iter()
    .map(|(pu, lib)| {
        IdDetails::from_read_group(
            &crate::levels::ReadGroupInfo {
                id: "x".to_owned(),
                sample: Some("P03".to_owned()),
                library: Some((*lib).to_owned()),
                platform_unit: Some((*pu).to_owned()),
            },
            &uri,
        )
    })
    .collect();
    let merged = details
        .iter()
        .fold(IdDetails::default(), |acc, d| acc.merge(d));
    assert_eq!(merged.run_barcode.as_deref(), Some(MULTIPLE_VALUES));
    assert_eq!(merged.run_lane, Some(i32::MIN));
    assert_eq!(merged.molecular_barcode.as_deref(), Some(MULTIPLE_VALUES));
    assert_eq!(merged.library.as_deref(), Some(MULTIPLE_VALUES));
    assert_eq!(merged.sample.as_deref(), Some("P03"));
    assert_eq!(merged.file, uri);
    assert_eq!(merged.platform_unit.as_deref(), Some(MULTIPLE_VALUES));
    // Lanes 1 and 1 stay 1; a null side takes the other.
    let two = details[0].merge(&details[1]);
    assert_eq!(two.run_lane, Some(1));
    assert_eq!(
        IdDetails::of_vcf_sample("A", "f")
            .merge(&details[0])
            .run_lane,
        Some(1)
    );
    // `group` stays outside equality.
    let mut grouped = details[0].clone();
    grouped.group = Some("g".to_owned());
    assert_eq!(grouped, details[0]);
}

#[test]
fn group_keys() {
    // Probe `lanes_RG`: the PU.
    let rg = |pu: Option<&str>, lib: &str, sample: &str| crate::levels::ReadGroupInfo {
        id: "x".to_owned(),
        sample: Some(sample.to_owned()),
        library: Some(lib.to_owned()),
        platform_unit: pu.map(str::to_owned),
    };
    let lanes = IdDetails::from_read_group(&rg(Some("FC2.1"), "lib2", "P03"), &in_uri("lanes.bam"));
    assert_eq!(lanes.group_key(CrosscheckBy::ReadGroup), "FC2.1");
    assert_eq!(lanes.group_key(CrosscheckBy::Library), "P03::lib2");
    assert_eq!(
        lanes.group_key(CrosscheckBy::File),
        format!("{}::P03", in_uri("lanes.bam"))
    );
    assert_eq!(lanes.group_key(CrosscheckBy::Sample), "P03");
    // Probe `nopu_RG`: read groups without PU group by their hash.
    let nopu = in_uri("nopu.bam");
    assert_eq!(
        IdDetails::from_read_group(&rg(None, "lib0", "P05"), &nopu)
            .group_key(CrosscheckBy::ReadGroup),
        "166754657"
    );
    assert_eq!(
        IdDetails::from_read_group(&rg(None, "lib1", "P05"), &nopu)
            .group_key(CrosscheckBy::ReadGroup),
        "166755618"
    );
    // Probes `vcf_LIB` and `vcf_RG`: a VCF sample's library is null.
    let people = format!("{SCRATCH}fpc/people/map_main/");
    let p00 = IdDetails::of_vcf_sample("P00", &format!("{people}P00.vcf.gz"));
    assert_eq!(p00.group_key(CrosscheckBy::Library), "P00::null");
    let p11 = IdDetails::of_vcf_sample("P11", &format!("{people}multi.pl.vcf.gz"));
    assert_eq!(p11.group_key(CrosscheckBy::ReadGroup), "-1943765660");
}

#[test]
fn no_sm_sentence() {
    let text = "@HD\tVN:1.6\tSO:coordinate\n\
                @SQ\tSN:chr1\tLN:60000\n\
                @SQ\tSN:chr2\tLN:40000\n\
                @SQ\tSN:chrM\tLN:12000\n\
                @RG\tID:rg0\tLB:lib0\tPU:pu0\n";
    let header: noodles::sam::Header = text.parse().unwrap();
    let strict = check_read_group_samples(&header, "/x/nosm.bam", true)
        .unwrap_err()
        .to_string();
    assert!(
        strict.contains(
            "Error parsing SAM header. @RG line missing SM tag. Line:\n@RG\tID:rg0\tLB:lib0\t\
             PU:pu0; File /x/nosm.bam; Line number 5"
        ),
        "{strict}"
    );
    let lenient = check_read_group_samples(&header, "/x/nosm.bam", false)
        .unwrap_err()
        .to_string();
    assert!(
        lenient.contains(
            "Read group rg0 in /x/nosm.bam has no SM tag; Picard 3.5.0 fails with a \
             NullPointerException when it compares it"
        ),
        "{lenient}"
    );
    let with_sample: noodles::sam::Header = text.replace("ID:rg0", "ID:rg0\tSM:S").parse().unwrap();
    assert!(check_read_group_samples(&with_sample, "x", true).is_ok());
}

#[test]
fn tsv_sentences() {
    let dir = scratch("tsv");
    let put = |name: &str, text: &str| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path
    };
    let message = |path: &Path| {
        read_two_column(path, "INPUT_SAMPLE_MAP")
            .unwrap_err()
            .to_string()
    };
    // Probe `ism_bad`.
    let bad = put("ism_bad.tsv", "P02\n");
    assert!(message(&bad).contains(&format!(
        "Each line of the INPUT_SAMPLE_MAP must have exactly two strings separated by a tab. \
         Found: [[P02]] right before [P02], in {}",
        bad.display()
    )));
    // Probe `ism_twice`.
    let twice = put("ism_twice.tsv", "P02\tA\nP02\tB\n");
    assert!(message(&twice).contains(&format!(
        "Strings in first column of the INPUT_SAMPLE_MAP must be unique. found [P02] twice. \
         Right before [P02\tB] in {}",
        twice.display()
    )));
    // Probe `ism_dup`: cases 1 (P02) and 7 (P05) with P02 mapped to P05.
    assert_eq!(
        duplicates_sentence("INPUT_SAMPLE_MAP", &["P05".to_owned(), "P05".to_owned()]).unwrap(),
        "After applying the mapping found in the INPUT_SAMPLE_MAP the resulting sample names \
         must be unique when taken together with the remaining unmapped samples. Duplicates \
         are: [P05]"
    );
    // Every distinct name is listed, not only the repeated one.
    assert_eq!(
        duplicates_sentence("X", &["A".to_owned(), "B".to_owned(), "A".to_owned()])
            .unwrap()
            .rsplit(": ")
            .next(),
        Some("[A, B]")
    );
    assert_eq!(
        duplicates_sentence("X", &["A".to_owned(), "B".to_owned()]),
        None
    );
    assert_eq!(
        multiple_samples_sentence("file:///x.bam", &["B", "A"]),
        "fingerprinting file (file:///x.bamin INPUT_SAMPLE_FILE_MAP contains multiple samples: AB"
    );
    // A shorter later line pads with null. Picard 3.5.0 maps `B` to null and
    // exits 0 when no sample is `B` (probe `short`); bammetrics refuses it.
    let short = put("short.tsv", "A\tX\nB\n");
    assert!(message(&short).contains("has an empty column ([B, null])"));
    // Picard fails with a NullPointerException on `P02` mapped to null
    // (probe `empty2`); bammetrics refuses it with its own sentence.
    let empty = put("empty2.tsv", "P02\t\n");
    assert!(message(&empty).contains("has an empty column ([P02, null])"));
}

/// Picard 3.5.0 `CrosscheckFingerprints I=case_1.bam CROSSCHECK_BY=SAMPLE
/// INPUT_SAMPLE_MAP=<file>`, one probe per file: the parser skips lines
/// that start with `#` and empty lines, a longer line fails with the
/// parser's index, and `getCurrentLine()` is the last line before the next
/// entry that is no comment.
#[test]
fn tsv_parser_against_picard_probes() {
    type Pairs = Vec<(String, String)>;
    let dir = scratch("tsv-probes");
    let pairs = |list: &[(&str, &str)]| -> Pairs {
        list.iter()
            .map(|(a, b)| ((*a).to_owned(), (*b).to_owned()))
            .collect()
    };
    // Picard exit 0; `skip` and `blank_first` print sample PX, `hash_only`
    // and `skip_two` print P02.
    let accepted: [(&str, &str, Pairs); 4] = [
        ("skip", "# a comment\nP02\tPX\n", pairs(&[("P02", "PX")])),
        ("blank_first", "\nP02\tPX\n", pairs(&[("P02", "PX")])),
        ("hash_only", "#P02\tPX\n", Vec::new()),
        (
            "skip_two",
            "# a comment\nA\tX\n\nB\tY\n# end\n",
            pairs(&[("A", "X"), ("B", "Y")]),
        ),
    ];
    for (name, text, want) in accepted {
        let path = dir.join(format!("{name}.tsv"));
        std::fs::write(&path, text).unwrap();
        assert_eq!(
            read_two_column(&path, "INPUT_SAMPLE_MAP").unwrap(),
            want,
            "{name}"
        );
    }
    // Picard exit 1: the text before the file's path, the text after it.
    let long = "Unexpected number of elements found when parsing file ";
    let twice = "Strings in first column of the INPUT_SAMPLE_MAP must be unique. found ";
    let refused: [(&str, &str, String, &str); 10] = [
        // The parser reads one entry ahead: the long line fails before the
        // repeated `P02` is checked.
        (
            "twice_then_long",
            "P02\tA\nP02\tB\nc\td\te\n",
            long.into(),
            ": 2.  Expected a maximum of 2 elements per line:c\td\te",
        ),
        (
            "twice_blank_long",
            "P02\tA\nP02\tB\n\nc\td\te\n",
            long.into(),
            ": 2.  Expected a maximum of 2 elements per line:c\td\te",
        ),
        (
            "long",
            "a\tb\nc\td\te\n",
            long.into(),
            ": 2.  Expected a maximum of 2 elements per line:c\td\te",
        ),
        (
            "long4",
            "a\tb\nc\td\te\tf\n",
            long.into(),
            ": 3.  Expected a maximum of 2 elements per line:c\td\te\tf",
        ),
        (
            "long_empty",
            "a\tb\nc\t\td\n",
            long.into(),
            ": 2.  Expected a maximum of 2 elements per line:c\t\td",
        ),
        (
            "space_hash",
            " # x\nP02\tPX\n",
            long.into(),
            ": 1.  Expected a maximum of 1 elements per line:P02\tPX",
        ),
        (
            "blank",
            "A\tX\nA\tY\n\nB\tZ\n",
            format!("{twice}[A] twice. Right before [] in "),
            "",
        ),
        (
            "blank_before",
            "A\tX\n\nA\tY\n",
            format!("{twice}[A] twice. Right before [A\tY] in "),
            "",
        ),
        (
            "skip_twice",
            "P02\tA\n# c\nP02\tB\n",
            format!("{twice}[P02] twice. Right before [P02\tB] in "),
            "",
        ),
        (
            "skip_twice_tail",
            "P02\tA\n# c\nP02\tB\n# d\n",
            format!("{twice}[P02] twice. Right before [P02\tB] in "),
            "",
        ),
    ];
    for (name, text, head, tail) in refused {
        let path = dir.join(format!("{name}.tsv"));
        std::fs::write(&path, text).unwrap();
        let got = read_two_column(&path, "INPUT_SAMPLE_MAP")
            .unwrap_err()
            .to_string();
        let want = format!("{head}{}{tail}", path.display());
        assert!(got.contains(&want), "{name}: {got}\nwant: {want}");
    }
}

#[test]
fn result_bands() {
    use FingerprintResult::*;
    for (lod, threshold, expected, want) in [
        (0.0, 0.0, true, Inconclusive),
        (0.0, 0.0, false, Inconclusive),
        (-0.0, 0.0, true, Inconclusive),
        (-1e-300, 0.0, true, UnexpectedMismatch),
        (-1e-300, 0.0, false, ExpectedMismatch),
        (1e-300, 0.0, false, UnexpectedMatch),
        (43.923158, 5.0, true, ExpectedMatch),
        (4.9, 5.0, true, UnexpectedMismatch),
        (-4.0, 5.0, false, UnexpectedMatch),
        (-6.0, 5.0, false, ExpectedMismatch),
        (25.095868, -50.0, true, Inconclusive),
        (-22.13161, -50.0, false, Inconclusive),
        (60.0, -50.0, true, ExpectedMatch),
        (-60.0, -50.0, true, UnexpectedMismatch),
        (60.0, -50.0, false, UnexpectedMatch),
    ] {
        assert_eq!(
            result(lod, threshold, expected),
            want,
            "{lod} {threshold} {expected}"
        );
    }
    assert!(ExpectedMismatch.is_expected() && !Inconclusive.is_expected());
    assert_eq!(UnexpectedMatch.name(), "UNEXPECTED_MATCH");
}

#[test]
fn first_map_keeps_a_repeated_key_in_place() {
    let a = IdDetails::of_vcf_sample("A", "f");
    let b = IdDetails::of_vcf_sample("B", "f");
    let fp = |s: &str| Fingerprint::new(Some(s.to_owned()));
    let map = first_map(
        vec![
            vec![(a.clone(), fp("1")), (b.clone(), fp("2"))],
            vec![(a.clone(), fp("3"))],
        ],
        2,
    )
    .unwrap();
    assert_eq!(map.len(), 2);
    let of_a = map.iter().find(|k| k.details == a).unwrap();
    assert_eq!(of_a.fp.sample.as_deref(), Some("3"));
}
