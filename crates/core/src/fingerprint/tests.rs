//! Each case against Picard 3.5.0's `CheckFingerprint` output for the same
//! input: the W26 probes, whose inputs `tests/data/make_fingerprint_fixtures.py`
//! writes to `tests/data/fingerprint/probe/` and whose output rows are
//! copied here as literals.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::sam;

use super::matching::{MatchResults, best_match};
use super::reads::{NOT_COORDINATE, ReadSink, fingerprint_reads};
use super::vcf_load::{Insert, check_dictionary, java_map_order, kept_samples, load_vcf, narrowed};
use super::*;
use crate::haplotype_map::{HaplotypeMap, Sequence};
use crate::java::{compute_if_absent_order, hash_map_order_checked};
use crate::locus::{BaseEntry, Read, Sink};
use crate::metrics_file::format_double;
use crate::picard_math::MAX_PROB_BELOW_ONE;

/// The directory the probes ran in: Picard's row order hashes the file URI
/// of `INPUT`, so each case passes the URI the probe had.
const PROBE_DIR: &str = "file:///private/tmp/claude-501/-Users-nuin-Projects-bammetrics/5ed84873-b6ae-4fd8-9226-2b0c16eefc17/scratchpad/fp/probe/";

fn probe(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fingerprint/probe")
        .join(name)
}

fn scratch(name: &str) -> PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-fingerprint-{name}-{}-{call}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

fn map() -> Arc<HaplotypeMap> {
    Arc::new(HaplotypeMap::read(&probe("map.txt")).unwrap())
}

/// `fingerprintSamFile` of the SAM text `sam`, named `input` in messages,
/// with the probe URI of `as_file`.
fn reads(sam: &Path, input: &str, as_file: &str) -> Result<Vec<(IdDetails, Fingerprint)>> {
    let map = map();
    let uri = format!("{PROBE_DIR}{as_file}");
    let finished = crate::pass::run(sam, 1, |header| {
        fingerprint_reads(header, Arc::clone(&map), input, &uri)
    })?;
    finished.sink.finish()
}

use crate::error::Result;

mod contaminator;
mod crosscheck;

/// The summary and detail data lines `CheckFingerprint.doWork` writes for
/// one result.
fn lines(
    read_group: Option<&str>,
    sample: &str,
    mr: &MatchResults,
    threshold: f64,
    map: &HaplotypeMap,
    summary: &mut Vec<String>,
    detail: &mut Vec<String>,
) {
    let rg = read_group.unwrap_or("");
    let s = mr.summary(threshold);
    summary.push(format!(
        "{rg}\t{sample}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        format_double(mr.ll_expected),
        format_double(mr.ll_random),
        format_double(mr.lod),
        s.with_genotypes,
        s.checked,
        s.matching,
        s.het_as_hom,
        s.hom_as_het,
        s.hom_as_other_hom
    ));
    for locus in &mr.loci {
        let snp = map.snp(locus.snp);
        detail.push(format!(
            "{rg}\t{sample}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            snp.name,
            snp.alleles_text(),
            snp.chrom,
            snp.pos,
            locus.expected.name(),
            locus.observed.name(),
            format_double(locus.lod),
            locus.obs_a,
            locus.obs_b
        ));
    }
}

/// CheckFingerprint on reads: `sam` as `as_file`, `GENOTYPES` the probe
/// file `genotypes`.
fn check_reads(
    as_file: &str,
    genotypes: &Path,
    expected: Option<&str>,
    ignore_read_groups: bool,
    threshold: f64,
) -> (Vec<String>, Vec<String>) {
    let map = map();
    let observed = reads(&probe("in.sam"), as_file, as_file).unwrap();
    let alias = expected.unwrap_or("S1");
    let expected_fps = load_vcf(genotypes, &map, Some(alias)).unwrap();
    let results: Vec<(Option<String>, Fingerprint)> = if ignore_read_groups {
        let mut combined = Fingerprint::new(Some(alias.to_owned()));
        for (_, fp) in &observed {
            combined.merge(fp);
        }
        vec![(None, combined)]
    } else {
        observed
            .into_iter()
            .map(|(id, fp)| (id.platform_unit, fp))
            .collect()
    };
    let (mut summary, mut detail) = (Vec::new(), Vec::new());
    for (rg, fp) in &results {
        let mr = best_match(fp, &expected_fps, &map).unwrap();
        lines(
            rg.as_deref(),
            alias,
            &mr,
            threshold,
            &map,
            &mut summary,
            &mut detail,
        );
    }
    (summary, detail)
}

/// CheckFingerprint on a VCF input.
fn check_vcf(
    input: &Path,
    observed: &str,
    genotypes: &Path,
    expected: &str,
) -> (Vec<String>, Vec<String>) {
    let map = map();
    let observed_fps = load_vcf(input, &map, Some(observed)).unwrap();
    let expected_fps = load_vcf(genotypes, &map, Some(expected)).unwrap();
    let (mut summary, mut detail) = (Vec::new(), Vec::new());
    for (_, fp) in &observed_fps {
        let mr = best_match(fp, &expected_fps, &map).unwrap();
        lines(None, expected, &mr, 5.0, &map, &mut summary, &mut detail);
    }
    (summary, detail)
}

const C1_SUMMARY: [&str; 2] = [
    "FC1.2\tS1\t-0.873601\t-1.743682\t0.870081\t2\t2\t2\t0\t0\t0",
    "FC1.1.ACGT\tS1\t-0.873601\t-1.743682\t0.870081\t2\t2\t2\t0\t0\t0",
];
const C1_DETAIL: [&str; 4] = [
    "FC1.2\tS1\trs3\tAc\tchr10\t200\tAC\tAC\t6.494937\t2\t2",
    "FC1.2\tS1\trs1\tGa\tchr2\t100\tAG\tAG\t13.524987\t4\t4",
    "FC1.1.ACGT\tS1\trs3\tAc\tchr10\t200\tAC\tAC\t12.994239\t5\t4",
    "FC1.1.ACGT\tS1\trs1\tGa\tchr2\t100\tAG\tAG\t30.648841\t10\t10",
];
const C4_DETAIL: [&str; 2] = [
    "\tS1\trs3\tAc\tchr10\t200\tAC\tAC\t19.790205\t7\t6",
    "\tS1\trs1\tGa\tchr2\t100\tAG\tAG\t44.240775\t14\t14",
];

#[test]
fn c1_rows() {
    let (summary, detail) = check_reads("in.bam", &probe("genotypes.vcf"), None, false, 5.0);
    assert_eq!(summary, C1_SUMMARY);
    assert_eq!(detail, C1_DETAIL);
}

#[test]
fn c2_empty_other_sample_wins() {
    let (summary, detail) = check_reads("in.bam", &probe("genotypes.vcf"), Some("S2"), false, 5.0);
    assert_eq!(
        summary,
        [
            "FC1.2\tS2\t0\t0\t0\t0\t0\t0\t0\t0\t0",
            "FC1.1.ACGT\tS2\t0\t0\t0\t0\t0\t0\t0\t0\t0"
        ]
    );
    assert!(detail.is_empty());
}

#[test]
fn c3_negative_lod() {
    let (summary, detail) = check_reads("in.bam", &probe("swap.vcf"), None, false, 5.0);
    assert_eq!(
        summary,
        [
            "FC1.2\tS1\t-5.299131\t-2.303299\t-2.995832\t3\t2\t0\t0\t2\t0",
            "FC1.1.ACGT\tS1\t-5.273692\t-2.283619\t-2.990073\t3\t2\t0\t0\t2\t0"
        ]
    );
    assert_eq!(
        detail,
        [
            "FC1.2\tS1\trs3\tAc\tchr10\t200\tAA\tAC\t6.494937\t2\t2",
            "FC1.2\tS1\trs1\tGa\tchr2\t100\tAA\tAG\t13.524987\t4\t4",
            "FC1.2\tS1\trs5\tAg\tchr2\t600\tAA\tAA\t1.857159\t4\t0",
            "FC1.1.ACGT\tS1\trs3\tAc\tchr10\t200\tAA\tAC\t12.994239\t5\t4",
            "FC1.1.ACGT\tS1\trs1\tGa\tchr2\t100\tAA\tAG\t30.648841\t10\t10",
            "FC1.1.ACGT\tS1\trs5\tAg\tchr2\t600\tAA\tAA\t3.35777\t9\t0"
        ]
    );
}

#[test]
fn c4_ignore_read_groups() {
    let (summary, detail) = check_reads("in.bam", &probe("genotypes.vcf"), None, true, 5.0);
    assert_eq!(
        summary,
        ["\tS1\t-0.873601\t-1.743682\t0.870081\t2\t2\t2\t0\t0\t0"]
    );
    assert_eq!(detail, C4_DETAIL);
}

#[test]
fn row_order_follows_file_uri() {
    // a.bam: FC1.1.ACGT first; b.bam (with or without its index, cb and
    // cb2) and sub/../a.bam: FC1.2 first. Every probe BAM holds in.bam's
    // records.
    let swapped = |rows: &[&str]| -> Vec<String> {
        let half = rows.len() / 2;
        rows[half..]
            .iter()
            .chain(&rows[..half])
            .map(|s| s.to_string())
            .collect()
    };
    let (summary, detail) = check_reads("a.bam", &probe("genotypes.vcf"), None, false, 5.0);
    assert_eq!(summary, swapped(&C1_SUMMARY));
    assert_eq!(detail, swapped(&C1_DETAIL));
    for file in ["b.bam", "sub/../a.bam"] {
        let (summary, detail) = check_reads(file, &probe("genotypes.vcf"), None, false, 5.0);
        assert_eq!(summary, C1_SUMMARY, "{file}");
        assert_eq!(detail, C1_DETAIL, "{file}");
    }
}

#[test]
fn q7_lod_threshold() {
    let (summary, detail) = check_reads("in.bam", &probe("genotypes.vcf"), None, false, 20.0);
    assert_eq!(
        summary,
        [
            "FC1.2\tS1\t-0.873601\t-1.743682\t0.870081\t2\t0\t0\t0\t0\t0",
            "FC1.1.ACGT\tS1\t-0.873601\t-1.743682\t0.870081\t2\t1\t1\t0\t0\t0"
        ]
    );
    assert_eq!(detail, C1_DETAIL);
}

#[test]
fn id_details_hash() {
    // scripts/order.py of the probes.
    let group = |pu: &str| crate::levels::ReadGroupInfo {
        id: "x".to_owned(),
        sample: Some("S1".to_owned()),
        library: Some("L1".to_owned()),
        platform_unit: Some(pu.to_owned()),
    };
    for (file, a, b) in [
        ("in.bam", -677_273_874, 1_982_527_344),
        ("a.bam", -1_768_003_622, 891_797_596),
        ("b.bam", -1_739_374_471, 920_426_747),
        ("sub/../a.bam", 1_417_463_378, -217_702_700),
    ] {
        let uri = format!("{PROBE_DIR}{file}");
        assert_eq!(
            IdDetails::from_read_group(&group("FC1.1.ACGT"), &uri).java_hash(),
            a
        );
        assert_eq!(
            IdDetails::from_read_group(&group("FC1.2"), &uri).java_hash(),
            b
        );
    }
    let details = IdDetails::from_read_group(&group("FC1.x.AC"), "f");
    assert_eq!(
        (details.run_barcode.as_deref(), details.run_lane),
        (Some("FC1"), Some(-1))
    );
    let details = IdDetails::from_read_group(&group("A.B.C.D"), "f");
    assert_eq!(
        (
            details.run_barcode.as_deref(),
            details.run_lane,
            details.molecular_barcode.as_deref()
        ),
        (Some("?"), Some(-1), Some("?"))
    );
    let details = IdDetails::from_read_group(&group("FC9.3"), "f");
    assert_eq!(
        (
            details.run_barcode.as_deref(),
            details.run_lane,
            details.molecular_barcode.as_deref()
        ),
        (Some("FC9"), Some(3), Some(""))
    );
}

#[test]
fn v1_vcf_input() {
    let (summary, detail) = check_vcf(&probe("genotypes.vcf"), "S1", &probe("swap.vcf"), "S1");
    assert_eq!(
        summary,
        [
            "\tS1\t-5.097432\t-2.096553\t-3.000879\t2\t0\t0\t0\t0\t0",
            "\tS1\t0\t0\t0\t0\t0\t0\t0\t0\t0"
        ]
    );
    assert_eq!(
        detail,
        [
            "\tS1\trs3\tAc\tchr10\t200\tAA\tAC\t2.69897\t0\t0",
            "\tS1\trs1\tGa\tchr2\t100\tAA\tAG\t2.933053\t0\t0"
        ]
    );
}

#[test]
fn v3_vcf_mismatch() {
    let (summary, detail) = check_vcf(&probe("swap.vcf"), "S1", &probe("genotypes.vcf"), "S1");
    assert_eq!(summary, ["\tS1\t0\t0\t0\t0\t0\t0\t0\t0\t0"]);
    assert!(detail.is_empty());
}

#[test]
fn dup_last_pl_wins() {
    // dup.vcf, and dupn.vcf.gz (the same without an index): the second PL
    // record at rs2 replaces the first.
    let (summary, detail) = check_reads("in.bam", &probe("dup.vcf"), None, true, 5.0);
    assert_eq!(summary, ["\tS1\t0\t0\t0\t0\t0\t0\t0\t0\t0"]);
    assert!(detail.is_empty());
}

#[test]
fn dupi_first_record_with_index() {
    // dupi.vcf.gz with its .tbi: the query takes the first record at rs2.
    let dir = scratch("dupi");
    let vcf = put(
        &dir,
        "dupi.vcf",
        &std::fs::read_to_string(probe("dup.vcf")).unwrap(),
    );
    put(&dir, "dupi.vcf.idx", "");
    let (summary, detail) = check_reads("in.bam", &vcf, None, true, 5.0);
    assert_eq!(
        summary,
        ["\tS1\t-0.873601\t-1.743682\t0.870081\t2\t2\t2\t0\t0\t0"]
    );
    assert_eq!(detail, C4_DETAIL);
}

#[test]
fn gl_to_pl() {
    // rs3 of S1 is `GL -3.04,-0.01,-2.56`: PL 30,0,26.
    let map = map();
    let fps = load_vcf(&probe("genotypes.vcf"), &map, Some("S1")).unwrap();
    let s1 = &fps.iter().find(|(n, _)| n == "S1").unwrap().1;
    let block = map.haplotype_at("chr10", 200).unwrap();
    let snp = map.snp(map.snp_at("chr10", 200).unwrap());
    let want = Probs::from_pl(snp, *b"AC", &[30, 0, 26]).unwrap();
    assert_eq!(s1.blocks[&BlockOrder::new(&map).key(block)], want);
}

#[test]
fn one_base_per_read_name() {
    // Read `shared` covers rs1 (start 95) and rs2 (start 125), one block:
    // it counts once, at rs1. rs1's 12 reads, its low-quality read (Q20
    // passes) and rs2's 12 reads, low-quality read and "other" base T
    // (rs2's allele 2) give 14 and 13; `shared` makes it 14 and 14.
    let fps = reads(&probe("in.sam"), "in.bam", "in.bam").unwrap();
    let map = map();
    let key = BlockOrder::new(&map).key(map.haplotype_at("chr2", 100).unwrap());
    let total: (u32, u32) = fps.iter().fold((0, 0), |acc, (_, fp)| {
        let (a, b) = fp.blocks[&key].observations();
        (acc.0 + a, acc.1 + b)
    });
    assert_eq!(total, (14, 14));
}

#[test]
fn other_base_renormalizes() {
    let map = map();
    let snp = map.snp(map.snp_at("chr2", 100).unwrap());
    let mut probs = Probs::from_sequence();
    assert!(!probs.has_evidence());
    probs.add_base(snp, b'T', 30).unwrap();
    let Probs::FromSequence {
        ll,
        obs1,
        obs2,
        other,
    } = &probs
    else {
        unreachable!()
    };
    let third = -crate::java_math::log10(3.0);
    assert_eq!((*ll, *obs1, *obs2, *other), ([third; 3], 0, 0, 1));
    assert!(probs.has_evidence());
}

#[test]
fn clamp_saturates_with_depth() {
    let map = map();
    let snp = map.snp(map.snp_at("chr2", 100).unwrap());
    let mut probs = Probs::from_sequence();
    // The het likelihood halves per base: past 55 bases it is under the floor.
    for _ in 0..80 {
        probs.add_base(snp, snp.allele1, 40).unwrap();
    }
    let floor = (1.0 - MAX_PROB_BELOW_ONE) / 2.0;
    assert_eq!(probs.likelihoods(), [MAX_PROB_BELOW_ONE, floor, floor]);
}

/// A VCF on the probe map's contigs, `S1` only, from record lines.
fn vcf(dir: &Path, name: &str, records: &str) -> PathBuf {
    put(
        dir,
        name,
        &format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=1000>\n##contig=<ID=chr10,length=1000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n\
             ##FILTER=<ID=LowQual,Description=\"x\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n{records}"
        ),
    )
}

/// S1's evidence at the block holding `chrom:pos`.
fn s1_at(path: &Path, chrom: &str, pos: i32) -> Option<Probs> {
    let map = map();
    let fps = load_vcf(path, &map, Some("S1")).unwrap();
    let key = BlockOrder::new(&map).key(map.haplotype_at(chrom, pos).unwrap());
    fps.into_iter()
        .find(|(n, _)| n == "S1")
        .unwrap()
        .1
        .blocks
        .get(&key)
        .cloned()
}

const HET: [f64; 3] = [0.005, 0.99, 0.005];

#[test]
fn gt_first_wins_pl_replaces() {
    let dir = scratch("gt-first");
    // rs1 then rs2, one block: the first GT stays, at rs1's slot.
    let path = vcf(
        &dir,
        "a.vcf",
        "chr2\t100\t.\tG\tA\t50\tPASS\t.\tGT\t1/1\nchr2\t150\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n",
    );
    let map = map();
    let rs1 = map.snp_at("chr2", 100).unwrap().1;
    assert_eq!(
        s1_at(&path, "chr2", 100),
        Some(Probs::FromGenotype {
            p: [0.005, 0.005, 0.99],
            slot: rs1
        })
    );
    // A PL after the GT replaces it; a GT after a PL does not.
    let path = vcf(
        &dir,
        "b.vcf",
        "chr2\t100\t.\tG\tA\t50\tPASS\t.\tGT\t1/1\nchr2\t150\t.\tC\tT\t50\tPASS\t.\tGT:PL\t0/1:20,0,30\n",
    );
    let snp = map.snp(map.snp_at("chr2", 150).unwrap());
    let pl = Probs::from_pl(snp, *b"CT", &[20, 0, 30]).unwrap();
    assert_eq!(s1_at(&path, "chr2", 100), Some(pl.clone()));
    let path = vcf(
        &dir,
        "c.vcf",
        "chr2\t150\t.\tC\tT\t50\tPASS\t.\tGT:PL\t0/1:20,0,30\nchr2\t100\t.\tG\tA\t50\tPASS\t.\tGT\t1/1\n",
    );
    assert_eq!(s1_at(&path, "chr2", 100), Some(pl));
}

#[test]
fn mixed_genotype_is_het() {
    let dir = scratch("mixed");
    let path = vcf(&dir, "m.vcf", "chr2\t600\t.\tA\tG\t50\tPASS\t.\tGT\t./1\n");
    let slot = map().snp_at("chr2", 600).unwrap().1;
    assert_eq!(
        s1_at(&path, "chr2", 600),
        Some(Probs::FromGenotype { p: HET, slot })
    );
}

#[test]
fn filtered_and_multiallelic_subset() {
    let dir = scratch("subset");
    let path = vcf(
        &dir,
        "f.vcf",
        "chr2\t600\t.\tA\tG\t50\tLowQual\t.\tGT\t0/1\n",
    );
    assert_eq!(s1_at(&path, "chr2", 600), None);
    // A, T, G: the PL of (A,A) (A,T) (T,T) (A,G) (T,G) (G,G) is cut to
    // (A,A) (A,G) (G,G), less its minimum, called from its first minimum.
    let path = vcf(
        &dir,
        "m.vcf",
        "chr2\t600\t.\tA\tT,G\t50\tPASS\t.\tGT:PL\t1/2:40,30,50,10,20,25\n",
    );
    let map = map();
    let snp = map.snp(map.snp_at("chr2", 600).unwrap());
    assert_eq!(
        s1_at(&path, "chr2", 600),
        Some(Probs::from_pl(snp, *b"AG", &[30, 0, 15]).unwrap())
    );
    // Without a PL the subset genotype is ./. and no fingerprint is made.
    let path = vcf(
        &dir,
        "g.vcf",
        "chr2\t600\t.\tA\tT,G\t50\tPASS\t.\tGT\t0/2\n",
    );
    assert_eq!(s1_at(&path, "chr2", 600), None);
    // A reference of two bases is no SNP.
    let path = vcf(&dir, "d.vcf", "chr2\t600\t.\tAC\tG\t50\tPASS\t.\tGT\t0/1\n");
    assert_eq!(s1_at(&path, "chr2", 600), None);
}

#[test]
fn non_ref_swapped() {
    let dir = scratch("nonref");
    let header = "##ALT=<ID=NON_REF,Description=\"n\">\n";
    let records = "chr2\t600\t.\tA\t<NON_REF>\t50\tPASS\t.\tGT\t1/1\n";
    let path = vcf(&dir, "n.vcf", records);
    let text = std::fs::read_to_string(&path).unwrap().replacen(
        "##contig",
        &format!("{header}##contig"),
        1,
    );
    std::fs::write(&path, text).unwrap();
    let slot = map().snp_at("chr2", 600).unwrap().1;
    // <NON_REF> is swapped for G, rs5's other allele: 1/1 is G/G.
    assert_eq!(
        s1_at(&path, "chr2", 600),
        Some(Probs::FromGenotype {
            p: [0.005, 0.005, 0.99],
            slot
        })
    );
}

#[test]
fn ploidy_three_skips_record() {
    let dir = scratch("ploidy");
    let records = "chr2\t600\t.\tA\tT,G\t50\tPASS\t.\tGT\t0/1/2\n";
    let path = vcf(&dir, "p.vcf", records);
    assert_eq!(s1_at(&path, "chr2", 600), None);
    // Through an index Picard's query throws outside its catch.
    let path = vcf(&dir, "q.vcf", records);
    put(&dir, "q.vcf.idx", "");
    let error = load_vcf(&path, &map(), Some("S1")).unwrap_err().to_string();
    assert_eq!(error, "only implemented for ploidy 2 for now.");
}

/// A VCF on the probe map's contigs with samples S1, S2 and S3.
fn three_sample_vcf(dir: &Path, name: &str, records: &str) -> PathBuf {
    let path = vcf(dir, name, records);
    let text = std::fs::read_to_string(&path)
        .unwrap()
        .replace("FORMAT\tS1\n", "FORMAT\tS1\tS2\tS3\n");
    std::fs::write(&path, text).unwrap();
    path
}

const THREE_SAMPLES: &str = "chr2\t100\t.\tG\tA\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\n\
     chr2\t600\t.\tA\tT,G\t50\tPASS\t.\tGT:PL\t0/0:0,9,9,9,9,9\t1/2:40,30,50,10,20,25\t2/2:9,9,9,9,9,0\n\
     chr10\t200\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\t./.\t0/1\n\
     chr10\t400\t.\tT\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t1/1\n";

#[test]
fn index_keeps_only_the_chosen_genotypes() {
    let (kept, remapped) = kept_samples(&[Some(2), None, Some(0), Some(2)]);
    assert_eq!(kept, [2, 0]);
    assert_eq!(remapped, [Some(0), None, Some(1), Some(0)]);
    let dir = scratch("narrow");
    let path = three_sample_vcf(&dir, "n.vcf", THREE_SAMPLES);
    let mut reader = crate::vcf::VcfReader::open(&path).unwrap();
    let variant = reader.next_variant().unwrap().unwrap();
    assert_eq!(variant.genotypes.len(), 3);
    let held = narrowed(&variant, &[1]);
    assert_eq!(held.genotypes, [variant.genotypes[1].clone()]);
    assert_eq!(held.alleles, variant.alleles);
    assert_eq!((held.start, held.end), (variant.start, variant.end));
}

#[test]
fn indexed_multi_sample_equals_scan() {
    // The index path keeps only the chosen samples' genotypes; each
    // sample's fingerprint equals the one a scan of the file gives.
    let dir = scratch("multi");
    let scan = three_sample_vcf(&dir, "s.vcf", THREE_SAMPLES);
    let indexed = three_sample_vcf(&dir, "i.vcf", THREE_SAMPLES);
    put(&dir, "i.vcf.idx", "");
    let map = map();
    for sample in [Some("S1"), Some("S2"), Some("S3"), None] {
        let a = load_vcf(&scan, &map, sample).unwrap();
        let b = load_vcf(&indexed, &map, sample).unwrap();
        assert_eq!(a, b, "sample {sample:?}");
        assert_eq!(b.len(), 3);
    }
    let s2 = load_vcf(&indexed, &map, Some("S2")).unwrap();
    let s2 = &s2.iter().find(|(n, _)| n == "S2").unwrap().1;
    assert_eq!(s2.blocks.len(), 3);
    // A genotype of another sample still fails the record through the
    // index: S3's ploidy 3 on a multiallelic record, S1 chosen.
    let records = "chr2\t600\t.\tA\tT,G\t50\tPASS\t.\tGT\t0/1\t0/2\t0/1/2\n";
    let path = three_sample_vcf(&dir, "p.vcf", records);
    put(&dir, "p.vcf.idx", "");
    let error = load_vcf(&path, &map, Some("S1")).unwrap_err().to_string();
    assert_eq!(error, "only implemented for ploidy 2 for now.");
}

#[test]
fn no_gt_no_pl_sentence() {
    let dir = scratch("nogt");
    let path = vcf(&dir, "n.vcf", "chr2\t600\t.\tA\tG\t50\tPASS\t.\tPL\t.\n");
    let error = load_vcf(&path, &map(), Some("S1")).unwrap_err().to_string();
    assert_eq!(
        error,
        "Sample S1 has no GT and no PL at chr2:600; Picard fails with an IndexOutOfBoundsException"
    );
}

#[test]
fn block_order_tree_map() {
    // chr10 sorts before chr2 by String.compareTo.
    let map = map();
    let order = BlockOrder::new(&map);
    let mut blocks: Vec<usize> = (0..map.blocks.len()).collect();
    blocks.sort_by_key(|&b| order.key(b));
    let starts: Vec<String> = blocks
        .iter()
        .map(|&b| format!("{}:{}", map.blocks[b].chrom, map.blocks[b].start))
        .collect();
    assert_eq!(starts, ["chr10:200", "chr10:400", "chr2:100", "chr2:600"]);
}

#[test]
fn sample_order_put_then_compute_if_absent() {
    // All computeIfAbsent: java::compute_if_absent_order (checked against
    // OpenJDK); all put: java::hash_map_order_checked.
    let names: Vec<String> = (0..40).map(|i| format!("sample{i}")).collect();
    let hashes: Vec<i32> = names
        .iter()
        .map(|n| crate::java::string_hash_code(n))
        .collect();
    let all = |how| hashes.iter().map(|&h| (h, how)).collect::<Vec<_>>();
    assert_eq!(
        java_map_order(&all(Insert::ComputeIfAbsent)),
        compute_if_absent_order(&hashes)
    );
    assert_eq!(
        java_map_order(&all(Insert::Put)),
        hash_map_order_checked(&hashes)
    );
    let same = vec![7; 11];
    let all_same = |how| same.iter().map(|&h| (h, how)).collect::<Vec<_>>();
    assert_eq!(
        java_map_order(&all_same(Insert::Put)),
        hash_map_order_checked(&same)
    );
    assert_eq!(
        java_map_order(&all_same(Insert::ComputeIfAbsent)),
        compute_if_absent_order(&same)
    );
}

#[test]
fn queryname_refused() {
    let error = reads(&probe("qn.sam"), "qn.bam", "qn.bam")
        .unwrap_err()
        .to_string();
    assert_eq!(error, NOT_COORDINATE);
}

#[test]
fn unsorted_out_of_order_refused() {
    // us.bam: no SO, records by name. Picard loses reads (q2); bammetrics
    // refuses the record out of order (ruling R21).
    let error = reads(&probe("us.sam"), "us.bam", "us.bam")
        .unwrap_err()
        .to_string();
    assert!(
        error.ends_with("is out of order: the input must be coordinate sorted"),
        "{error}"
    );
}

#[test]
fn no_read_group() {
    let error = reads(&probe("norg.sam"), "norg.bam", "norg.bam")
        .unwrap_err()
        .to_string();
    assert_eq!(error, "Found read with no readgroup: r4 in file: norg.bam");
}

#[test]
fn nocontig_vcf_sentence() {
    let path = probe("nocontig.vcf");
    let error = load_vcf(&path, &map(), Some("S1")).unwrap_err().to_string();
    assert_eq!(
        error,
        format!(
            "{} has no ##contig lines, so its dictionary cannot be checked against the haplotype map",
            path.display()
        )
    );
}

#[test]
fn dictionary_smaller() {
    let map = map();
    let one = [Sequence::new("chr2", 1000)];
    let error = check_dictionary(Some(&one), &map, Path::new("x"))
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Dictionary on fingerprinted file smaller than that on Haplotype Database!"
    );
}

#[test]
fn dictionary_prefix_differs() {
    // badg.vcf and badmap.txt: LN 999 where the other side says 1000.
    let error = load_vcf(&probe("badg.vcf"), &map(), Some("S1"))
        .unwrap_err()
        .to_string();
    let differ =
        "Dictionary on fingerprinted file does not match dictionary in Haplotype Database.";
    assert_eq!(error, differ);
    let bad = Arc::new(HaplotypeMap::read(&probe("badmap.txt")).unwrap());
    let error = crate::pass::run(&probe("in.sam"), 1, |header| {
        fingerprint_reads(header, Arc::clone(&bad), "in.bam", "file:///in.bam")
    })
    .err()
    .unwrap()
    .to_string();
    assert_eq!(error, differ);
    // A longer file dictionary whose start matches passes.
    let map = map();
    let longer = [
        Sequence::new("chr2", 1000),
        Sequence::new("chr10", 1000),
        Sequence::new("chr3", 5),
    ];
    check_dictionary(Some(&longer), &map, Path::new("x")).unwrap();
}

#[test]
fn quality_above_100() {
    let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:1000\n@SQ\tSN:chr10\tLN:1000\n@RG\tID:r1\tPU:FC1.1\tSM:S1\n"
        .parse()
        .unwrap();
    let mut sink = ReadSink::new(&header, map(), "in.bam", "file:///in.bam");
    let read = Arc::new(Read {
        name: b"hq".to_vec().into(),
        name_hash: 0,
        bases: b"A".to_vec().into(),
        qualities: vec![105].into(),
        start: 100,
        end: 100,
        blocks: Vec::new(),
        flags: Default::default(),
        read_group: Some(0),
        original_qualities: None,
        detail: None,
    });
    let entry = BaseEntry {
        read,
        offset: 0,
        kind: crate::locus::EntryKind::Match,
    };
    let error = sink
        .locus(0, 100, &[entry], &[], false, 0)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Read hq has base quality 105 at chr2:100; Picard's error table stops at 100"
    );
}
