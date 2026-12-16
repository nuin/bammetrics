//! Each case runs a probe SAM of `tests/data/umi_aware` (written by
//! `tests/data/make_umi_aware_fixtures.py`) through
//! `SimpleMarkDuplicatesWithMateCigar` with the UMI hook, and holds the
//! records, the UMI metrics and the duplication metrics to the files Picard
//! 3.5.0 wrote for the same input and options (copied here as literals).

use std::path::{Path, PathBuf};

use super::*;
use crate::simple_mark_duplicates_with_mate_cigar::{Options, TOOL, run_with};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/umi_aware")
        .join(name)
}

/// What Picard wrote: each record as `name flag pos tags`, then the rows
/// of the UMI metrics and of the duplication metrics, tab as space.
struct Expected {
    records: &'static [&'static str],
    umi: &'static [&'static str],
    duplication: &'static [&'static str],
}

#[derive(Debug)]
struct Written {
    header: Vec<String>,
    records: Vec<String>,
    umi: Vec<String>,
    duplication: Vec<String>,
}

/// The rows of a metrics file after its column line.
fn rows(text: &str) -> Vec<String> {
    text.lines()
        .skip_while(|l| !l.starts_with("LIBRARY"))
        .skip(1)
        .take_while(|l| !l.is_empty())
        .map(|l| l.replace('\t', " "))
        .collect()
}

fn metrics_text(output: &MetricsOutput) -> String {
    let mut text = Vec::new();
    output.write(Vec::new(), &mut text).expect("metrics");
    String::from_utf8(text).expect("utf-8")
}

/// MI=MI.
fn with_mi() -> UmiOptions {
    UmiOptions {
        molecular_identifier: Some("MI".to_owned()),
        ..UmiOptions::default()
    }
}

/// Run `sam` with the Simple options `extra` and the UMI options `opts`
/// into a scratch directory, `OUTPUT` as SAM text.
fn run(case: &str, sam: &str, extra: &[&str], opts: UmiOptions) -> Result<Written> {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-umi-graph-{}-{case}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("dir");
    let mut args = vec![
        format!("I={}", fixture(sam).display()),
        format!("O={}", dir.join("out.sam").display()),
        format!("M={}", dir.join("dup.txt").display()),
    ];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let result = (|| {
        let inv = TOOL.parse(&args)?;
        let options = Options::from_invocation(&inv)?;
        let mut split = UmiSplit::new(opts);
        let duplication = run_with(&options, &inv, &mut split)?;
        let text = std::fs::read_to_string(dir.join("out.sam")).expect("out.sam");
        let (header, body): (Vec<&str>, Vec<&str>) = text.lines().partition(|l| l.starts_with('@'));
        Ok(Written {
            header: header.into_iter().map(str::to_owned).collect(),
            records: body
                .into_iter()
                .map(|line| {
                    let f: Vec<&str> = line.split('\t').collect();
                    let mut summary = vec![f[0], f[1], f[3]];
                    summary.extend(&f[11..]);
                    summary.join(" ")
                })
                .collect(),
            umi: rows(&metrics_text(&split.metrics())),
            duplication: rows(&metrics_text(&duplication)),
        })
    })();
    let left = std::fs::read_dir(&dir).map_or(0, |d| d.count());
    let _ = std::fs::remove_dir_all(&dir);
    if result.is_err() {
        assert_eq!(left, 0, "a failed run leaves no file");
    }
    result
}

fn check(written: &Written, expected: &Expected) {
    assert_eq!(written.records, expected.records, "records");
    assert_eq!(written.umi, expected.umi, "UMI metrics");
    assert_eq!(
        written.duplication, expected.duplication,
        "duplication metrics"
    );
}

fn error(case: &str, sam: &str, extra: &[&str], opts: UmiOptions) -> String {
    run(case, sam, extra, opts)
        .expect_err("Picard fails")
        .to_string()
}

#[test]
fn a_mi_families_and_row() {
    let written = run("a_mi", "a.sam", &[], with_mi()).expect("run");
    check(&written, &A_MI);
    let input = std::fs::read_to_string(fixture("a.sam")).expect("a.sam");
    let header: Vec<&str> = input.lines().filter(|l| l.starts_with('@')).collect();
    assert_eq!(written.header, header, "the header as read, no @PG line");
}

#[test]
fn plain_run_writes_no_mi() {
    check(
        &run("a_plain", "a.sam", &[], UmiOptions::default()).expect("run"),
        &A_PLAIN,
    );
}

#[test]
fn distance_0_and_minus_1_equal() {
    let zero = UmiOptions {
        max_edit_distance: 0,
        ..with_mi()
    };
    check(&run("a_d0", "a.sam", &[], zero).expect("run"), &A_D0);
    let minus = UmiOptions {
        max_edit_distance: -1,
        ..with_mi()
    };
    check(&run("a_dneg", "a.sam", &[], minus).expect("run"), &A_DNEG);
    assert_eq!(A_D0.records, A_DNEG.records);
}

#[test]
fn distance_2_joins_200() {
    let two = UmiOptions {
        max_edit_distance: 2,
        ..with_mi()
    };
    check(&run("a_d2", "a.sam", &[], two).expect("run"), &A_D2);
}

#[test]
fn chain_of_distance_1_joins() {
    let written = run("chain", "a.sam", &[], with_mi()).expect("run");
    let at_300: Vec<&String> = written
        .records
        .iter()
        .filter(|r| r.starts_with("a300"))
        .collect();
    assert_eq!(at_300.len(), 3);
    assert!(at_300.iter().all(|r| r.contains("MI:Z:chr1:0/AACGAA")));
}

#[test]
fn tie_goes_to_comparator_order() {
    let written = run("tie", "a.sam", &[], with_mi()).expect("run");
    let mi = |prefix: &str| -> Vec<String> {
        written
            .records
            .iter()
            .filter(|r| r.split(' ').nth(2) == Some(prefix))
            .map(|r| {
                r.split(' ')
                    .find(|t| t.starts_with("MI:"))
                    .unwrap_or("")
                    .to_owned()
            })
            .collect()
    };
    assert!(mi("400").iter().all(|t| t == "MI:Z:chr1:0/CCCCCA"));
    assert!(mi("450").iter().all(|t| t == "MI:Z:chr1:0/CCCCCC"));
}

#[test]
fn n_rules() {
    let written = run("n_rules", "a.sam", &[], with_mi()).expect("run");
    for (at, assigned) in [("500", "AAAAAA"), ("600", "NAAAAA"), ("650", "nAAAAA")] {
        let records: Vec<&String> = written
            .records
            .iter()
            .filter(|r| r.split(' ').nth(2) == Some(at))
            .collect();
        assert!(!records.is_empty());
        let want = format!("MI:Z:chr1:0/{assigned}");
        assert!(records.iter().all(|r| r.contains(&want)), "{at}");
    }
}

#[test]
fn remove_duplicates_counts_before_removal() {
    let written = run(
        "a_rm",
        "a.sam",
        &["REMOVE_DUPLICATES=true"],
        UmiOptions::default(),
    )
    .expect("run");
    check(&written, &A_RM);
    assert_eq!(written.records.len(), 12);
    assert_eq!(A_RM.umi, A_MI.umi);
}

#[test]
fn duplex_strands() {
    let duplex = UmiOptions {
        duplex: true,
        ..with_mi()
    };
    check(
        &run("b_duplex", "b.sam", &[], duplex).expect("run"),
        &B_DUPLEX,
    );
}

#[test]
fn simplex_row() {
    check(
        &run("b_simplex", "b.sam", &[], with_mi()).expect("run"),
        &B_SIMPLEX,
    );
}

#[test]
fn duplex_edge_strands() {
    let duplex = UmiOptions {
        duplex: true,
        ..with_mi()
    };
    check(
        &run("j_duplex", "j.sam", &[], duplex).expect("run"),
        &J_DUPLEX,
    );
}

#[test]
fn leading_dash_duplex() {
    let duplex = UmiOptions {
        duplex: true,
        ..with_mi()
    };
    check(
        &run("g2_duplex", "g2.sam", &[], duplex).expect("run"),
        &G2_DUPLEX,
    );
}

#[test]
fn dash_counts_in_base_qualities() {
    check(
        &run("dash", "dash.sam", &[], with_mi()).expect("run"),
        &DASH,
    );
}

#[test]
fn allow_missing_removes_tag() {
    let allow = UmiOptions {
        allow_missing: true,
        ..with_mi()
    };
    check(
        &run("c2_allow", "c2.sam", &[], allow).expect("run"),
        &C2_ALLOW,
    );
}

#[test]
fn no_umi_anywhere() {
    let allow = UmiOptions {
        allow_missing: true,
        ..with_mi()
    };
    check(
        &run("c3_allow", "c3.sam", &[], allow).expect("run"),
        &C3_ALLOW,
    );
}

#[test]
fn null_and_n_only_libraries() {
    check(
        &run("d2", "d2.sam", &[], UmiOptions::default()).expect("run"),
        &D2_LIBS,
    );
}

#[test]
fn scoring_strategy_decides_keeper() {
    check(
        &run("h_sum", "h.sam", &[], UmiOptions::default()).expect("run"),
        &H_SUM,
    );
    let tmrl = ["DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH"];
    check(
        &run("h_tmrl", "h.sam", &tmrl, UmiOptions::default()).expect("run"),
        &H_TMRL,
    );
}

/// The library rows of `many_libraries.sam` (20 libraries, one set each)
/// in the order of the file Picard 3.5.0 wrote.
#[test]
fn many_libraries_jvm_order() {
    let written = run("many", "many_libraries.sam", &[], with_mi()).expect("run");
    let libraries: Vec<&str> = written
        .umi
        .iter()
        .map(|r| r.split(' ').next().unwrap_or(""))
        .collect();
    assert_eq!(
        libraries.join(" "),
        "L10 L12 L01 L11 L00 L14 L03 L13 L02 L16 L05 L15 L04 L18 L07 L17 L06 L09 L19 L08"
    );
    assert!(
        written
            .umi
            .iter()
            .all(|r| r.ends_with(" 0 0 0 0 1 1 0 0 0 1"))
    );
}

const DIFFERENT_LENGTH: &str = "Attempted to determine if two strings of different length were within a specified edit \
     distance.";
const ILLEGAL: &str =
    "UMI found with illegal characters.  UMIs must match the regular expression ^[ATCGNatcgn-]*$.";
const DUPLEX_FORM: &str = "Duplex UMIs must be of the form X-Y where X and Y are equal length \
                           UMIs, for example AT-GA.  Found UMI, ";

#[test]
fn missing_umi_fails() {
    assert_eq!(
        error("c_strict", "c.sam", &[], UmiOptions::default()),
        "Read c1 does not contain a UMI with the RX attribute."
    );
}

#[test]
fn allow_missing_with_mixed_lengths_fails() {
    let allow = UmiOptions {
        allow_missing: true,
        ..with_mi()
    };
    assert_eq!(error("c_allow", "c.sam", &[], allow), DIFFERENT_LENGTH);
}

#[test]
fn duplex_empty_umi_fails() {
    let opts = UmiOptions {
        allow_missing: true,
        duplex: true,
        ..UmiOptions::default()
    };
    assert_eq!(error("c3_duplex", "c3.sam", &[], opts), DUPLEX_FORM);
}

#[test]
fn second_library_with_umis_fails() {
    assert_eq!(
        error("d", "d.sam", &[], UmiOptions::default()),
        "UMIs of differing lengths were found."
    );
}

#[test]
fn no_read_group_sentence() {
    assert_eq!(
        error("e", "e.sam", &[], UmiOptions::default()),
        "Read e0 has no read group in the header, so its library is unknown"
    );
}

#[test]
fn illegal_characters() {
    assert_eq!(error("f1", "f1.sam", &[], UmiOptions::default()), ILLEGAL);
}

#[test]
fn lengths_in_one_set() {
    assert_eq!(
        error("f2", "f2.sam", &[], UmiOptions::default()),
        DIFFERENT_LENGTH
    );
}

#[test]
fn lengths_across_sets() {
    assert_eq!(
        error("f3", "f3.sam", &[], UmiOptions::default()),
        "UMIs of differing lengths were found."
    );
}

#[test]
fn integer_umi_tag() {
    assert_eq!(
        error("f4", "f4.sam", &[], UmiOptions::default()),
        "Value for tag RX is not a String: class java.lang.Integer"
    );
}

#[test]
fn duplex_form_errors() {
    let duplex = UmiOptions {
        duplex: true,
        ..UmiOptions::default()
    };
    assert_eq!(
        error("g1", "g1.sam", &[], duplex.clone()),
        format!("{DUPLEX_FORM}AAACCC")
    );
    assert_eq!(
        error("g3", "g3.sam", &[], duplex),
        format!("{DUPLEX_FORM}AAA-")
    );
}

#[test]
fn duplex_unpaired_fails() {
    let duplex = UmiOptions {
        duplex: true,
        ..with_mi()
    };
    assert_eq!(
        error("dash_duplex", "dash.sam", &[], duplex),
        "Inappropriate call if not paired read"
    );
}

#[test]
fn umi_tag_null_sentence() {
    let null = UmiOptions {
        tag: None,
        ..UmiOptions::default()
    };
    assert_eq!(
        error("uminull", "h.sam", &[], null),
        "UMI_TAG_NAME is null, so read h_short has no UMI to read"
    );
}

#[test]
fn tag_length_errors() {
    let umi = UmiOptions {
        tag: Some("ABC".to_owned()),
        ..UmiOptions::default()
    };
    assert_eq!(
        error("umi3", "h.sam", &[], umi),
        "String tag does not have length() == 2: ABC"
    );
    let mi = UmiOptions {
        molecular_identifier: Some("ABC".to_owned()),
        ..UmiOptions::default()
    };
    assert_eq!(
        error("mi3", "h.sam", &[], mi),
        "String tag does not have length() == 2: ABC"
    );
}

#[test]
fn mi_over_umi_tag_fails() {
    let mi = UmiOptions {
        molecular_identifier: Some("RX".to_owned()),
        ..UmiOptions::default()
    };
    assert_eq!(error("mi_rx", "h.sam", &[], mi), ILLEGAL);
}

#[test]
fn an_empty_input_passes_with_a_null_tag() {
    let null = UmiOptions {
        tag: None,
        ..UmiOptions::default()
    };
    let written = run("empty", "../no_reads.bam", &[], null).expect("run");
    assert!(written.records.is_empty());
    assert!(written.umi.is_empty());
}

/// `families` against `UmiGraph.joinUmisIntoDuplicateSets` on OpenJDK 27:
/// `groupingBy` node order, `GraphUtils` union-find with its node list,
/// the `HashMap<Integer>` family order. Each case: the edit distance, the
/// UMIs of the records in order, the families as Java printed them.
#[test]
fn union_find_matches_graphutils() {
    for (max, umis, java) in GRAPH_CASES {
        let umis: Vec<String> = umis.split(',').map(str::to_owned).collect();
        let families = families(&umis, *max).expect("families");
        let text: Vec<String> = families
            .iter()
            .map(|f| {
                let items: Vec<String> = f.iter().map(usize::to_string).collect();
                format!("[{}]", items.join(","))
            })
            .collect();
        assert_eq!(text.join(";"), *java);
    }
}

#[test]
fn clusters_follow_the_node_list() {
    // The edge from node 0 to node 3 appends node 3 at list position 1,
    // so nodes 1 and 2 sit at positions 2 and 3: the roots are list
    // positions, not node numbers.
    let nodes = ["AAA", "CCC", "GGG", "AAT"];
    assert_eq!(clusters(&nodes, 1).expect("clusters"), [0, 2, 3, 0]);
}

#[test]
fn assigned_umi_rules() {
    let umis: Vec<String> = ["NNA", "NAA", "nAA", "AAT", "AAT", "AAA", "AAA"]
        .iter()
        .map(|u| (*u).to_owned())
        .collect();
    let mut counts = HashMap::new();
    for u in &umis {
        *counts.entry(u.clone()).or_insert(0) += 1;
    }
    assert_eq!(assigned_umi(&[0, 1], &umis, &counts), "NAA");
    assert_eq!(assigned_umi(&[0, 2], &umis, &counts), "nAA");
    assert_eq!(assigned_umi(&[3, 4, 5, 6], &umis, &counts), "AAT");
    assert_eq!(assigned_umi(&[5, 6, 3, 4], &umis, &counts), "AAA");
}

#[test]
fn java_split_keeps_leading_empty_parts() {
    assert_eq!(java_split_dash("AAA-CCC"), ["AAA", "CCC"]);
    assert_eq!(java_split_dash("-AAA"), ["", "AAA"]);
    assert_eq!(java_split_dash("AAA-"), ["AAA"]);
    assert_eq!(java_split_dash("AAA--"), ["AAA"]);
    assert_eq!(java_split_dash(""), [""]);
    assert!(java_split_dash("-").is_empty());
    assert_eq!(java_split_dash("A-B-C").len(), 3);
}

#[rustfmt::skip]
const GRAPH_CASES: &[(i32, &str, &str)] = &[
    (1, "AAAAAA,AAAAAT,AAAATT,AACGAA,AACCAA,ATCCAA,AAAAAA", "[3,4,5];[0,1,2,6]"),
    (1, "GGGA,CCTG,GGCT,ACTG,AGTA,GATG,GGCG,CGCG,TGAG,CTTG,ATCC,GGAT,GAGA,CTTT,CTCC,TTAG,GTAG,GTGA,TAAT,GCTC,CCTC,CATA,CTCG,CAGC,CTAC", "[1,2,3,6,7,9,10,11,13,14,19,20,22,24];[8,15,16];[5];[23];[4];[0,12,17];[21];[18]"),
    (2, "AAAA,AACC,CCCC,CCGG,GGGG,TTTT,AAAA", "[5];[0,1,2,3,4,6]"),
    (1, "TCC,GAG,AAN,TGC,GNT,AGG,TAC,NGG,GCT,NGC,CAC,CCN,ATC,ACN,GGA,NAN,GGC,GGN,NNG,AAC,NGN,GAC,NNC,GAN,NNN,GCT,AAT,TAT,TCT,GGG,GTN,GCA,CAG,GNA,TTA,GGT,NNT,TCC,GTT,TGT", "[34];[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,35,36,37,38,39]"),
    (0, "CCC,CCA,CCC,ACC", "[1];[3];[0,2]"),
    (1, "CACCAA,ACCTTG,GACCCC,GCTAGA,CAGGGG,CCGTTA,GTATGT,GACGGT,ATCATC,ACTGGC,CCATGT,GTAATT,AGCAAA,GGAGGG,TTGATG,TTTTGA,TCTTTT,ACAGAG,AATTTA,ATTGCA,AATATC,AACTTC,AGCACG,GCAAAG,TACCTA,CGAAGT,GGATAA,CCGCGA,CGCGAG,ATGCCA,CGCAAT,GCGCCG,TTGCAT,CGTGGT,TCGTCC,TGGATA,TTCTTG,TCAAAG,TGAGCA,CACGCA,GACCGC,CCGGTT,TTACAA,TATCTA,ACGGAA,GGGGGC,ACCGTA,AAGTTC,AAGGGT,ACGGGC,GCCGAC,CTACAA,CGGTCC,CACGAG,GCTCTG,TCACGC,AGGAGA,GGCGGC,CCTGGC,TGAGAC,GTACTA,GGCCAC,GGGCAA,TGGATC,TGCACT,CGCTCA,TCCCGC,TATTAA,AATTCC,AGCATG,AATCCC,GAGAAC,TCGCGC,AGGCTG,AGACGG,TGCATC,GTAATA,AGAGGT,TTCGAC,TATTGC,GTGGAG,GCAGCG,TCGCCG,GTTGTT,TGCATA,GTATAC,AGGTAT,CTCGCG,CGATTA,CGGTCT,TTAAAC,ATAAAT,CTCCGC,CAGTTT,TAACCT,ACTAAA,TATCAT,AGCTTG,CTTCCT,AGGCGG,CGTAGT,TGCATC,TAAGTA,CTCATA,AATAAC,TTTATA,TTATTT,AGTCGC,GTCGCT,GCCACT,AGGTTG,TTGAAG,TATGCC,CCAGGC,GACTTA,TGTTGC,GGATGC,ATCGTA,CATGAA,CCTACC", "[116];[54];[105];[31,82];[102];[94];[98];[55,66,72];[81];[78];[45,57];[23,37];[112];[4];[14,111];[88];[25,33,100];[20,104];[24,43];[11,60,76];[3];[64];[35,63,75,84,101];[79,115];[39];[30];[6];[46,117];[103];[52,89];[27];[36];[1,22,69,73,74,97,99,110];[118];[92];[29];[2,40];[13];[107];[77];[48];[83];[61];[42,51];[17];[26];[5];[21,47];[9,49,58,113];[106];[19];[93];[68,70];[71];[50];[32];[80];[44];[67];[114];[108];[38];[87];[8];[18];[95];[56];[91];[65];[28,53];[119];[16];[15];[34];[12];[0];[90];[109];[96];[10];[85];[59];[41];[62];[7];[86]"),
];

const A_MI: Expected = Expected {
    records: &[
        "a100_0 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_1 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_2 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_3 0 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAT",
        "a200_0 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a200_1 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a200_2 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a200_3 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a300_0 1024 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:ATCCAA",
        "a300_1 1024 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:AACCAA",
        "a300_2 0 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:AACGAA",
        "a400_2 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCC",
        "a400_3 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCC",
        "z400_0 0 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "z400_1 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "a450_2 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCA",
        "a450_3 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCA",
        "z450_0 0 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "z450_1 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "a500_0 1024 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:NAAAAA",
        "a500_1 1024 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:NAAAAA",
        "a500_2 1024 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:NAAAAA",
        "a500_3 0 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a600_0 0 600 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NNAAAA",
        "a600_1 1024 600 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a650_0 0 650 RG:Z:rg1 MI:Z:chr1:0/nAAAAA RX:Z:nAAAAA",
        "a650_1 1024 650 RG:Z:rg1 MI:Z:chr1:0/nAAAAA RX:Z:AAAAAA",
        "a700_r 16 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGG RX:Z:GGGGGG",
        "a700_s 1040 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGG RX:Z:GGGGGT",
        "unm_0 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTT RX:Z:TTTTTT",
        "unm_1 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTA RX:Z:TTTTTA",
    ],
    umi: &["L1 6 13 9 10 11 12 1.626153 1.45779 12 0.16129"],
    duplication: &["L1 29 0 0 2 19 0 0 0.655172 "],
};

const A_D0: Expected = Expected {
    records: &[
        "a100_0 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_1 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_2 0 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_3 0 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAT RX:Z:AAAAAT",
        "a200_0 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a200_1 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a200_2 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a200_3 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a300_0 0 300 RG:Z:rg1 MI:Z:chr1:0/ATCCAA RX:Z:ATCCAA",
        "a300_1 0 300 RG:Z:rg1 MI:Z:chr1:0/AACCAA RX:Z:AACCAA",
        "a300_2 0 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:AACGAA",
        "a400_2 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "a400_3 0 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "z400_0 0 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "z400_1 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "a450_2 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "a450_3 0 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "z450_0 0 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "z450_1 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "a500_0 1024 500 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a500_1 1024 500 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a500_2 0 500 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a500_3 0 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a600_0 0 600 RG:Z:rg1 MI:Z:chr1:0/NNAAAA RX:Z:NNAAAA",
        "a600_1 0 600 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a650_0 0 650 RG:Z:rg1 MI:Z:chr1:0/nAAAAA RX:Z:nAAAAA",
        "a650_1 0 650 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a700_r 16 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGG RX:Z:GGGGGG",
        "a700_s 16 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGT RX:Z:GGGGGT",
        "unm_0 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTT RX:Z:TTTTTT",
        "unm_1 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTA RX:Z:TTTTTA",
    ],
    umi: &["L1 6 13 13 0 11 21 1.626153 1.626153 -1 0.16129"],
    duplication: &["L1 29 0 0 2 10 0 0 0.344828 "],
};

const A_DNEG: Expected = Expected {
    records: &[
        "a100_0 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_1 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_2 0 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_3 0 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAT RX:Z:AAAAAT",
        "a200_0 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a200_1 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a200_2 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a200_3 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a300_0 0 300 RG:Z:rg1 MI:Z:chr1:0/ATCCAA RX:Z:ATCCAA",
        "a300_1 0 300 RG:Z:rg1 MI:Z:chr1:0/AACCAA RX:Z:AACCAA",
        "a300_2 0 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:AACGAA",
        "a400_2 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "a400_3 0 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "z400_0 0 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "z400_1 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "a450_2 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "a450_3 0 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "z450_0 0 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "z450_1 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "a500_0 1024 500 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a500_1 1024 500 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a500_2 0 500 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a500_3 0 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a600_0 0 600 RG:Z:rg1 MI:Z:chr1:0/NNAAAA RX:Z:NNAAAA",
        "a600_1 0 600 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a650_0 0 650 RG:Z:rg1 MI:Z:chr1:0/nAAAAA RX:Z:nAAAAA",
        "a650_1 0 650 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a700_r 16 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGG RX:Z:GGGGGG",
        "a700_s 16 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGT RX:Z:GGGGGT",
        "unm_0 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTT RX:Z:TTTTTT",
        "unm_1 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTA RX:Z:TTTTTA",
    ],
    umi: &["L1 6 13 13 0 11 21 1.626153 1.626153 -1 0.16129"],
    duplication: &["L1 29 0 0 2 10 0 0 0.344828 "],
};

const A_D2: Expected = Expected {
    records: &[
        "a100_0 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_1 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_2 1024 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a100_3 0 100 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAT",
        "a200_0 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAAAA",
        "a200_1 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAAAA",
        "a200_2 1024 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a200_3 0 200 RG:Z:rg1 MI:Z:chr1:0/AAAATT RX:Z:AAAATT",
        "a300_0 1024 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:ATCCAA",
        "a300_1 1024 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:AACCAA",
        "a300_2 0 300 RG:Z:rg1 MI:Z:chr1:0/AACGAA RX:Z:AACGAA",
        "a400_2 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCC",
        "a400_3 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCC",
        "z400_0 0 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "z400_1 1024 400 RG:Z:rg1 MI:Z:chr1:0/CCCCCA RX:Z:CCCCCA",
        "a450_2 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCA",
        "a450_3 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCA",
        "z450_0 0 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "z450_1 1024 450 RG:Z:rg1 MI:Z:chr1:0/CCCCCC RX:Z:CCCCCC",
        "a500_0 1024 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:NAAAAA",
        "a500_1 1024 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:NAAAAA",
        "a500_2 1024 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:NAAAAA",
        "a500_3 0 500 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "a600_0 0 600 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NNAAAA",
        "a600_1 1024 600 RG:Z:rg1 MI:Z:chr1:0/NAAAAA RX:Z:NAAAAA",
        "a650_0 0 650 RG:Z:rg1 MI:Z:chr1:0/nAAAAA RX:Z:nAAAAA",
        "a650_1 1024 650 RG:Z:rg1 MI:Z:chr1:0/nAAAAA RX:Z:AAAAAA",
        "a700_r 16 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGG RX:Z:GGGGGG",
        "a700_s 1040 700 RG:Z:rg1 MI:Z:chr1:700/GGGGGG RX:Z:GGGGGT",
        "unm_0 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTT RX:Z:TTTTTT",
        "unm_1 4 0 RG:Z:rg1 MI:Z:null:0/TTTTTA RX:Z:TTTTTA",
    ],
    umi: &["L1 6 13 9 14 11 11 1.626153 1.497056 10 0.16129"],
    duplication: &["L1 29 0 0 2 20 0 0 0.689655 "],
};

const A_RM: Expected = Expected {
    records: &[
        "a100_3 0 100 RG:Z:rg1 RX:Z:AAAAAT",
        "a200_1 0 200 RG:Z:rg1 RX:Z:AAAAAA",
        "a200_3 0 200 RG:Z:rg1 RX:Z:AAAATT",
        "a300_2 0 300 RG:Z:rg1 RX:Z:AACGAA",
        "z400_0 0 400 RG:Z:rg1 RX:Z:CCCCCA",
        "z450_0 0 450 RG:Z:rg1 RX:Z:CCCCCC",
        "a500_3 0 500 RG:Z:rg1 RX:Z:AAAAAA",
        "a600_0 0 600 RG:Z:rg1 RX:Z:NNAAAA",
        "a650_0 0 650 RG:Z:rg1 RX:Z:nAAAAA",
        "a700_r 16 700 RG:Z:rg1 RX:Z:GGGGGG",
        "unm_0 4 0 RG:Z:rg1 RX:Z:TTTTTT",
        "unm_1 4 0 RG:Z:rg1 RX:Z:TTTTTA",
    ],
    umi: &["L1 6 13 9 10 11 12 1.626153 1.45779 12 0.16129"],
    duplication: &["L1 29 0 0 2 19 0 0 0.655172 "],
};

const A_PLAIN: Expected = Expected {
    records: &[
        "a100_0 1024 100 RG:Z:rg1 RX:Z:AAAAAA",
        "a100_1 1024 100 RG:Z:rg1 RX:Z:AAAAAA",
        "a100_2 1024 100 RG:Z:rg1 RX:Z:AAAAAA",
        "a100_3 0 100 RG:Z:rg1 RX:Z:AAAAAT",
        "a200_0 1024 200 RG:Z:rg1 RX:Z:AAAAAA",
        "a200_1 0 200 RG:Z:rg1 RX:Z:AAAAAA",
        "a200_2 1024 200 RG:Z:rg1 RX:Z:AAAATT",
        "a200_3 0 200 RG:Z:rg1 RX:Z:AAAATT",
        "a300_0 1024 300 RG:Z:rg1 RX:Z:ATCCAA",
        "a300_1 1024 300 RG:Z:rg1 RX:Z:AACCAA",
        "a300_2 0 300 RG:Z:rg1 RX:Z:AACGAA",
        "a400_2 1024 400 RG:Z:rg1 RX:Z:CCCCCC",
        "a400_3 1024 400 RG:Z:rg1 RX:Z:CCCCCC",
        "z400_0 0 400 RG:Z:rg1 RX:Z:CCCCCA",
        "z400_1 1024 400 RG:Z:rg1 RX:Z:CCCCCA",
        "a450_2 1024 450 RG:Z:rg1 RX:Z:CCCCCA",
        "a450_3 1024 450 RG:Z:rg1 RX:Z:CCCCCA",
        "z450_0 0 450 RG:Z:rg1 RX:Z:CCCCCC",
        "z450_1 1024 450 RG:Z:rg1 RX:Z:CCCCCC",
        "a500_0 1024 500 RG:Z:rg1 RX:Z:NAAAAA",
        "a500_1 1024 500 RG:Z:rg1 RX:Z:NAAAAA",
        "a500_2 1024 500 RG:Z:rg1 RX:Z:NAAAAA",
        "a500_3 0 500 RG:Z:rg1 RX:Z:AAAAAA",
        "a600_0 0 600 RG:Z:rg1 RX:Z:NNAAAA",
        "a600_1 1024 600 RG:Z:rg1 RX:Z:NAAAAA",
        "a650_0 0 650 RG:Z:rg1 RX:Z:nAAAAA",
        "a650_1 1024 650 RG:Z:rg1 RX:Z:AAAAAA",
        "a700_r 16 700 RG:Z:rg1 RX:Z:GGGGGG",
        "a700_s 1040 700 RG:Z:rg1 RX:Z:GGGGGT",
        "unm_0 4 0 RG:Z:rg1 RX:Z:TTTTTT",
        "unm_1 4 0 RG:Z:rg1 RX:Z:TTTTTA",
    ],
    umi: &["L1 6 13 9 10 11 12 1.626153 1.45779 12 0.16129"],
    duplication: &["L1 29 0 0 2 19 0 0 0.655172 "],
};

const B_DUPLEX: Expected = Expected {
    records: &[
        "p_bot0 1187 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/B RX:Z:CCC-AAA",
        "p_bot1 1187 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/B RX:Z:CCC-AAT",
        "p_top0 99 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/A RX:Z:AAA-CCC",
        "p_top1 1123 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/A RX:Z:AAA-CCC",
        "p_bot0 1107 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/B RX:Z:CCC-AAA",
        "p_bot1 1107 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/B RX:Z:CCC-AAT",
        "p_top0 147 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/A RX:Z:AAA-CCC",
        "p_top1 1171 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC/A RX:Z:AAA-CCC",
        "p_oth0 99 2000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/GGG-TTT/A RX:Z:GGG-TTT",
        "p_oth1 99 2000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/TTT-GGG/A RX:Z:TTT-GGG",
        "p_oth0 147 2100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/GGG-TTT/A RX:Z:GGG-TTT",
        "p_oth1 147 2100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/TTT-GGG/A RX:Z:TTT-GGG",
    ],
    umi: &["L1 6 4 3 2 4 6 0.896241 0.625815 16 0"],
    duplication: &["L1 0 6 0 0 0 3 0 0.5 3"],
};

const B_SIMPLEX: Expected = Expected {
    records: &[
        "p_bot0 163 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/CCC-AAA RX:Z:CCC-AAA",
        "p_bot1 1187 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/CCC-AAA RX:Z:CCC-AAT",
        "p_top0 99 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC RX:Z:AAA-CCC",
        "p_top1 1123 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC RX:Z:AAA-CCC",
        "p_bot0 83 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/CCC-AAA RX:Z:CCC-AAA",
        "p_bot1 1107 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/CCC-AAA RX:Z:CCC-AAT",
        "p_top0 147 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC RX:Z:AAA-CCC",
        "p_top1 1171 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/AAA-CCC RX:Z:AAA-CCC",
        "p_oth0 99 2000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/GGG-TTT RX:Z:GGG-TTT",
        "p_oth1 99 2000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/TTT-GGG RX:Z:TTT-GGG",
        "p_oth0 147 2100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/GGG-TTT RX:Z:GGG-TTT",
        "p_oth1 147 2100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:2100/TTT-GGG RX:Z:TTT-GGG",
    ],
    umi: &["L1 6 5 4 2 4 8 1.125815 0.959148 16 0"],
    duplication: &["L1 0 6 0 0 0 2 0 0.333333 6"],
};

const J_DUPLEX: Expected = Expected {
    records: &[
        "u 73 300 MC:Z:* RG:Z:rg1 MI:Z:chr1:300/AAA-CCC RX:Z:AAA-CCC",
        "u 133 300 MC:Z:10M RG:Z:rg1 MI:Z:null:300/AAA-CCC RX:Z:AAA-CCC",
        "x 97 500 MC:Z:10M RG:Z:rg1 MI:Z:chr1:100/GGG-TTT/A RX:Z:GGG-TTT",
        "y 177 500 MC:Z:10M RG:Z:rg1 MI:Z:chr1:500/TTT-GGG/B RX:Z:GGG-TTT",
        "s 323 700 MC:Z:10M RG:Z:rg1 MI:Z:chr1:300/TAC-ACG/B RX:Z:ACG-TAC",
        "x 145 100 MC:Z:10M RG:Z:rg1 MI:Z:chr2:100/GGG-TTT/A RX:Z:GGG-TTT",
        "y 81 100 MC:Z:3S7M RG:Z:rg1 MI:Z:chr2:100/TTT-GGG/B RX:Z:GGG-TTT",
    ],
    umi: &["L1 6 4 4 0 6 6 0.975106 0.975106 -1 0"],
    duplication: &["L1 1 2 1 1 0 0 0 0 "],
};

const G2_DUPLEX: Expected = Expected {
    records: &[
        "g0 99 1000 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/-AAA/A RX:Z:-AAA",
        "g0 147 1100 MC:Z:10M RG:Z:rg1 MI:Z:chr1:1100/-AAA/A RX:Z:-AAA",
    ],
    umi: &["L1 3 1 1 0 2 2 0 0 -1 0"],
    duplication: &["L1 0 1 0 0 0 0 0 0 "],
};

const DASH: Expected = Expected {
    records: &[
        "x0 1024 800 RG:Z:rg1 MI:Z:chr1:0/AC-GTT RX:Z:AC-GTA",
        "x1 0 800 RG:Z:rg1 MI:Z:chr1:0/AC-GTT RX:Z:AC-GTT",
        "x2 0 900 RG:Z:rg1 MI:Z:chr1:0/AC-GTT RX:Z:AC-GTT",
    ],
    umi: &["L1 5 2 1 1 2 2 0.459148 0 13 0"],
    duplication: &["L1 3 0 0 0 1 0 0 0.333333 "],
};

const C2_ALLOW: Expected = Expected {
    records: &[
        "c0 0 100 RG:Z:rg1",
        "c1 1024 100 RG:Z:rg1",
        "c2 0 300 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAA",
        "c3 1024 300 RG:Z:rg1 MI:Z:chr1:0/AAAAAA RX:Z:AAAAAT",
    ],
    umi: &["L1 6 2 1 1 2 2 0.5 0 11 0"],
    duplication: &["L1 4 0 0 0 2 0 0 0.5 "],
};

const C3_ALLOW: Expected = Expected {
    records: &[
        "c0 0 100 RG:Z:rg1",
        "c1 1024 100 RG:Z:rg1",
        "c2 0 300 RG:Z:rg1",
    ],
    umi: &["L1 0 0 0 0 2 2 0 0 0 ?"],
    duplication: &["L1 3 0 0 0 1 0 0 0.333333 "],
};

const D2_LIBS: Expected = Expected {
    records: &[
        "d0 0 100 RG:Z:rg1 RX:Z:AAAAAA",
        "d1 1024 100 RG:Z:rg1 RX:Z:AAAAAT",
        "d2 0 300 RG:Z:rg2 RX:Z:NAAAAA",
        "d3 1024 300 RG:Z:rg2 RX:Z:NAAAAA",
        "d4 0 400 RG:Z:rg3 RX:Z:NNNNNN",
    ],
    umi: &[
        " 0 0 0 0 1 1 0 0 0 1",
        "L1 6 2 1 1 1 1 0.5 0 11 0",
        "L2 0 0 0 0 1 1 0 0 0 1",
    ],
    duplication: &[
        "L1 2 0 0 0 1 0 0 0.5 ",
        "L2 2 0 0 0 1 0 0 0.5 ",
        "Unknown Library 1 0 0 0 0 0 0 0 ",
    ],
};

const H_SUM: Expected = Expected {
    records: &[
        "h_long 1024 100 RG:Z:rg1 RX:Z:AAAAAA",
        "h_short 0 100 RG:Z:rg1 RX:Z:AAAAAA",
    ],
    umi: &["L1 6 1 1 0 1 1 0 0 -1 0"],
    duplication: &["L1 2 0 0 0 1 0 0 0.5 "],
};

const H_TMRL: Expected = Expected {
    records: &[
        "h_long 0 100 RG:Z:rg1 RX:Z:AAAAAA",
        "h_short 1024 100 RG:Z:rg1 RX:Z:AAAAAA",
    ],
    umi: &["L1 6 1 1 0 1 1 0 0 -1 0"],
    duplication: &["L1 2 0 0 0 1 0 0 0.5 "],
};
