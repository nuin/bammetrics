use std::collections::HashSet;
use std::path::PathBuf;
use std::sync::Arc;

use super::*;
use crate::pedigree::Sex;
use crate::vcf::VcfHeader;

const HEADER: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=1,length=100000>\n\
##contig=<ID=X,length=200000000>\n\
##contig=<ID=Y,length=100000>\n\
##contig=<ID=MT,length=16569>\n\
##contig=<ID=nolength>\n\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ac\">\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"af\">\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"an\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdad\tkid\tmom\n";

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-mendelian-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn header() -> Arc<VcfHeader> {
    Arc::new(VcfHeader::read(&mut HEADER.as_bytes()).expect("a header"))
}

fn options() -> Options {
    let set = |names: &[&str]| {
        names
            .iter()
            .map(|s| (*s).to_owned())
            .collect::<HashSet<_>>()
    };
    Options {
        trios: PathBuf::new(),
        min_gq: 30,
        min_dp: 0,
        min_het_fraction: 0.3,
        vcf_dir: None,
        skip: set(&["MT", "chrM"]),
        male: set(&["Y", "chrY"]),
        female: set(&["X", "chrX"]),
        par: DEFAULT_PAR.iter().map(|s| (*s).to_owned()).collect(),
        tab_mode: false,
        allow_missing: false,
    }
}

fn trio(sex: Sex) -> Trio {
    Trio {
        family: "F1".into(),
        mother: "mom".into(),
        father: "dad".into(),
        offspring: "kid".into(),
        sex,
        columns: [2, 0, 1],
    }
}

fn detector_for(opts: &Options, sex: Sex) -> Detector {
    let par = parse_par(&opts.par).expect("regions");
    Detector::new(opts, &header(), vec![trio(sex)], par, true).expect("a detector")
}

/// A record with genotypes for dad, kid, mom in that order.
fn record(contig: &str, pos: u32, dad: &str, kid: &str, mom: &str) -> String {
    format!(
        "{contig}\t{pos}\t.\tA\tC\t50\tPASS\tAC=1;AF=0.17;AN=6\tGT:GQ:DP:AD:PL\t{dad}\t{kid}\t{mom}"
    )
}

const HOMREF: &str = "0/0:40:20:10,0:0,30,300";
const HET: &str = "0/1:40:20:5,5:40,0,300";
const HOMVAR: &str = "1/1:40:20:0,10:300,30,0";

fn counts_of(lines: &[String], opts: &Options, sex: Sex) -> Counts {
    let mut d = detector_for(opts, sex);
    for line in lines {
        d.accept_line(line).expect("judged");
    }
    d.finish().1.remove(0)
}

#[test]
fn every_diploid_violation_type_is_counted() {
    let lines = vec![
        record("1", 100, HOMREF, HET, HOMREF),    // Diploid_Denovo
        record("1", 200, HOMVAR, HET, HOMVAR),    // HomVar_HomVar_Het
        record("1", 300, HOMREF, HOMREF, HOMVAR), // HomRef_HomVar_Hom
        record("1", 400, HET, HOMREF, HOMVAR),    // Hom_Het_Hom
        record("1", 500, HOMVAR, HOMREF, HOMVAR), // Other
        record("1", 600, HET, HET, HOMREF),       // no violation
    ];
    let c = counts_of(&lines, &options(), Sex::Male);
    assert_eq!(c.variant_sites, 6);
    assert_eq!(
        (
            c.diploid_denovo,
            c.homvar_homvar_het,
            c.homref_homvar_hom,
            c.hom_het_hom,
            c.other
        ),
        (1, 1, 1, 1, 1)
    );
    assert_eq!(c.total_violations(), 5);
}

#[test]
fn de_novo_candidates_are_judged_by_pl() {
    let kid = |pl0: u32, gq: u32| format!("0/1:{gq}:20:5,5:{pl0},0,300");
    let lines = vec![
        record("1", 100, HOMREF, &kid(29, 99), HOMREF),
        record("1", 200, HOMREF, &kid(30, 0), HOMREF),
    ];
    let c = counts_of(&lines, &options(), Sex::Male);
    assert_eq!((c.variant_sites, c.diploid_denovo), (1, 1));
    let mut d = detector_for(&options(), Sex::Male);
    let error = d
        .accept_line(&record("1", 100, HOMREF, "0/1:40:20:5,5", HOMREF))
        .expect_err("no PL");
    assert!(error.contains("NullPointerException"), "{error}");
    // A GL fills PL when there is none.
    let gl = "1\t100\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP:AD:GL\t0/0:40:20:10,0:0,-3,-30\t0/1:40:20:5,5:-3.1,0,-30\t0/0:40:20:10,0:0,-3,-30";
    let mut d = detector_for(&options(), Sex::Male);
    d.accept_line(gl).expect("judged");
    assert_eq!(d.finish().1[0].diploid_denovo, 1);
}

#[test]
fn trios_are_skipped_as_picard_skips_them() {
    let lines = vec![
        // A no-call in any genotype.
        record("1", 100, "./.", HET, HOMREF),
        record("1", 110, HOMREF, "./1:40:20:5,5:40,0,300", HOMREF),
        // Filtered, not variant, indel, two alternates in the trio.
        record("1", 120, HOMREF, HET, HOMREF).replace("PASS", "LowQual"),
        "1\t130\t.\tA\t.\t50\tPASS\t.\tGT:GQ:DP\t0/0:40:20\t0/0:40:20\t0/0:40:20".to_owned(),
        "1\t140\t.\tAC\tA\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/0:40:20\t0/1:40:20:5,5:40,0,300\t0/0:40:20".to_owned(),
        "1\t150\t.\tA\tC,G\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/0:40:20\t0/2:40:20:5,0,5:40,0,300\t0/1:40:20".to_owned(),
        // Missing DP is -1, under MIN_DP=0.
        record("1", 160, "0/0:40", HET, HOMREF),
        // A het offspring under MIN_HET_FRACTION, and without AD.
        record("1", 170, HOMREF, "0/1:40:20:2,8:40,0,300", HOMREF),
        record("1", 180, HOMREF, "0/1:40:20:.:40,0,300", HOMREF),
        // A parent under MIN_GQ.
        record("1", 190, "0/0:29:20:10,0:0,30,300", HET, HOMREF),
        // Skipped contig, a contig without a length, past the length.
        record("MT", 100, HOMREF, HET, HOMREF),
        record("nolength", 100, HOMREF, HET, HOMREF),
        record("1", 100001, HOMREF, HET, HOMREF),
        record("unknown", 100, HOMREF, HET, HOMREF),
    ];
    let c = counts_of(&lines, &options(), Sex::Male);
    assert_eq!(c, Counts::default());
    // 3 of 10 is 0.3 exactly; an AD sum of 0 is NaN, which is kept.
    let lines = vec![
        record("1", 100, HOMREF, "0/1:40:20:3,7:40,0,300", HOMREF),
        record("1", 200, HOMREF, "0/1:40:20:0,0:40,0,300", HOMREF),
    ];
    assert_eq!(counts_of(&lines, &options(), Sex::Male).diploid_denovo, 2);
    let mut d = detector_for(&options(), Sex::Male);
    let error = d
        .accept_line(&"1\t150\t.\tA\tC,G\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/0:40:20\t0/2:40:20:5,5:40,0,300\t0/0:40:20".to_owned())
        .expect_err("AD too short");
    assert!(
        error.contains("Index 2 out of bounds for length 2"),
        "{error}"
    );
}

#[test]
fn sex_chromosomes_are_haploid_outside_the_par() {
    let male_kid = |gt: &str| format!("{gt}:40:20:0,9:300,0");
    let lines = vec![
        // Outside the PAR: the mother's allele.
        record("X", 3_000_000, "0:40:20:10:0,300", &male_kid("1"), HOMREF),
        record("X", 3_000_100, "0:40:20:10:0,300", &male_kid("0"), HOMVAR),
        // A het offspring is a site and no violation.
        record("X", 3_000_200, HOMREF, HET, HOMREF),
        // Y: the father's allele.
        record("Y", 100, "0:40:20:10:0,300", &male_kid("1"), HOMREF),
    ];
    let c = counts_of(&lines, &options(), Sex::Male);
    assert_eq!(
        (c.variant_sites, c.haploid_denovo, c.haploid_other),
        (4, 2, 1)
    );
    // A female offspring on Y is skipped; on X she is diploid.
    let lines = vec![
        record("Y", 100, "0:40:20:10:0,300", &male_kid("1"), HOMREF),
        record("X", 3_000_000, HOMREF, HET, HOMREF),
    ];
    let c = counts_of(&lines, &options(), Sex::Female);
    assert_eq!((c.variant_sites, c.diploid_denovo), (1, 1));
    // In the PAR a male offspring is diploid: a haploid call fails there.
    let mut d = detector_for(&options(), Sex::Male);
    let error = d
        .accept_line(&record("X", 60001, HOMREF, &male_kid("1"), HOMREF))
        .expect_err("haploid in a diploid region");
    assert!(
        error.contains("Index 1 out of bounds for length 1"),
        "{error}"
    );
    let c = counts_of(
        &[record("X", 2_699_521, HOMREF, &male_kid("1"), HOMREF)],
        &options(),
        Sex::Male,
    );
    assert_eq!(c.haploid_denovo, 1);
}

#[test]
fn regions_and_sex_lists_fail_as_picard_does() {
    let regions =
        |list: &[&str]| parse_par(&list.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>());
    assert_eq!(
        regions(&["X:5-10"]).expect("one region"),
        [Par {
            contig: "X".into(),
            start: 5,
            end: 10
        }]
    );
    let message = |r: Result<Vec<Par>>| r.expect_err("fails").to_string();
    assert!(message(regions(&["X"])).contains("Index 1 out of bounds for length 1"));
    assert!(message(regions(&["X:5"])).contains("Index 1 out of bounds for length 1"));
    assert!(message(regions(&["X:a-b"])).contains("For input string: \"a\""));
    let both = overlap(
        &["X".into(), "chrX".into(), "Y".into()],
        &["Y".into(), "chrY".into(), "X".into()],
    );
    assert_eq!(both, ["X", "Y"]);
}

#[test]
fn rows_come_in_grouping_by_order_of_the_trio_keys() {
    let make = |family: &str, father: &str, mother: &str, kid: &str| Trio {
        family: family.into(),
        father: father.into(),
        mother: mother.into(),
        offspring: kid.into(),
        ..trio(Sex::Male)
    };
    // The order Picard 3.5.0 printed for families.ped of mendelian_vcfs.py:
    // the two keys of bin 8, the later first.
    let trios = vec![
        make("F1", "dad", "mom", "kid"),
        make("F2", "father2", "mother2", "sib1"),
        make("F2", "father2", "mother2", "sib2"),
    ];
    let rows = rows(&trios, &vec![Counts::default(); 3]).expect("rows");
    let got: Vec<&str> = rows.iter().map(|r| r.offspring.as_str()).collect();
    assert_eq!(got, ["sib1", "kid", "sib2"]);
}

#[test]
fn family_files_hold_the_violations_in_order() {
    let dir = scratch("family");
    let mut d = detector_for(&options(), Sex::Male);
    for line in [
        record("1", 300, HOMREF, HET, HOMREF),
        record("1", 100, HOMVAR, HET, HOMVAR),
        record("1", 100, HOMREF, HET, HOMREF),
        record("1", 200, HET, HET, HOMREF),
    ] {
        d.accept_line(&line).expect("judged");
    }
    let header = header();
    let plan = family_vcf::plan(dir.as_path(), d.trios(), &header, false).expect("a plan");
    let (_, _, violations) = d.finish();
    plan.write(&violations).expect("written");
    let text = std::fs::read_to_string(dir.as_path().join("F1.vcf")).expect("the file");
    let records: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        records,
        [
            "1\t100\t.\tA\tC\t50\tPASS\tAC=1;AC_Orig=1;AF=0.17;AF_Orig=0.17;AN=6;AN_Orig=6;MV=HomVar_HomVar_Het\tGT:AD:DP:GQ:PL\t1/1:0,10:20:40:300,30,0\t1/1:0,10:20:40:300,30,0\t0/1:5,5:20:40:40,0,300",
            "1\t300\t.\tA\tC\t50\tPASS\tAC=1;AC_Orig=1;AF=0.17;AF_Orig=0.17;AN=6;AN_Orig=6;MV=Diploid_Denovo\tGT:AD:DP:GQ:PL\t0/0:10,0:20:40:0,30,300\t0/0:10,0:20:40:0,30,300\t0/1:5,5:20:40:40,0,300",
        ]
    );
    assert!(
        text.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmom\tdad\tkid\n")
    );
    assert!(text.contains(
        "##INFO=<ID=MV,Number=1,Type=String,Description=\"Type of mendelian violation.\">\n"
    ));
}
