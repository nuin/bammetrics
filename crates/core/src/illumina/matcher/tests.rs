//! The matcher against Picard 3.5.0: the JVM's `HashSet<ByteString>`
//! orders, the probe lines of spec-rules section 1 and the distance rules.

use std::path::{Path, PathBuf};

use super::*;
use crate::illumina::barcode_params::parse_input_file;
use crate::java_random::JavaRandom;

/// The 13 barcodes of `ExtractIlluminaBarcodesTest`, in its order.
const TEST_BARCODES: [&str; 13] = [
    "CAACTCTC", "CAACTCTG", "ACAGGTAT", "GACCGTTG", "ATTATCAA", "TGCTGCTG", "AACAATGG", "TGTAATCA",
    "GCCGTCGA", "GTCCACAG", "TTGTCTAT", "GTGGAGAC", "TTGCAAAT",
];

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

fn single(barcodes: &[&str]) -> Vec<Vec<Vec<u8>>> {
    barcodes
        .iter()
        .map(|b| vec![b.as_bytes().to_vec()])
        .collect()
}

fn matcher(opts: MatchOptions) -> Matcher {
    Matcher::new(&single(&TEST_BARCODES), &[8], opts).expect("matcher")
}

/// The tile-file columns 3 to 5 of a match.
fn line(found: &BarcodeMatch) -> String {
    format!(
        "{} {} {} {}",
        if found.matched { "Y" } else { "N" },
        String::from_utf8_lossy(&found.barcode),
        found.mismatches,
        found.mismatches_to_second_best
    )
}

fn best(m: &Matcher, read: &str) -> String {
    line(&m.find_best(&[read.as_bytes()], None).expect("match"))
}

/// R18: the JVM's order of the 13 test barcodes (capacity 16, resized to 32
/// at the 13th), as `JavaCrosscheck barcodes` printed it.
#[test]
fn matcher_jvm_order_13() {
    let m = matcher(MatchOptions::default());
    let order: Vec<String> = m
        .barcodes()
        .iter()
        .map(|b| String::from_utf8_lossy(&b[0]).into_owned())
        .collect();
    let table = include_str!("barcode_order.tsv");
    let fixed = table.lines().nth(1).expect("fixed row");
    let jvm: Vec<&str> = fixed
        .split('\t')
        .nth(3)
        .expect("order")
        .split(',')
        .collect();
    assert_eq!(order, jvm);
    assert_eq!(
        order,
        [
            "TGCTGCTG", "CAACTCTG", "TTGTCTAT", "ATTATCAA", "ACAGGTAT", "TTGCAAAT", "GCCGTCGA",
            "GACCGTTG", "TGTAATCA", "GTCCACAG", "CAACTCTC", "AACAATGG", "GTGGAGAC"
        ]
    );
}

/// `JavaCrosscheck barcodes 3636 400`: 400 seeded lists of 1 to 200
/// barcodes of 1 to 3 segments drawn from `ACGTN`; the order checksum of
/// each `HashSet<ByteString>` equal.
#[test]
fn matcher_jvm_order_rows() {
    let mut random = JavaRandom::new(3636);
    let mut rows = 0;
    for line in include_str!("barcode_order.tsv").lines().skip(2) {
        let cells: Vec<&str> = line.split('\t').collect();
        let bound = if random.next_int_bound(4) == 0 {
            200
        } else {
            40
        };
        let n = 1 + random.next_int_bound(bound);
        let segments = 1 + random.next_int_bound(3);
        let lengths: Vec<i32> = (0..segments)
            .map(|_| {
                let wide = random.next_int_bound(2) == 1;
                1 + random.next_int_bound(if wide { 3 } else { 10 })
            })
            .collect();
        let drawn: Vec<Vec<Vec<u8>>> = (0..n)
            .map(|_| {
                lengths
                    .iter()
                    .map(|&l| {
                        (0..l)
                            .map(|_| b"ACGTN"[random.next_int_bound(5) as usize])
                            .collect()
                    })
                    .collect()
            })
            .collect();
        assert_eq!(cells[1], n.to_string(), "row {}", cells[0]);
        let m = Matcher::new(
            &drawn,
            &vec![10; segments as usize],
            MatchOptions::default(),
        );
        let checksum = m
            .expect("no tree bin in the table")
            .barcodes()
            .iter()
            .map(|b| drawn.iter().position(|d| d == b).expect("drawn") as i64)
            .fold(0i64, |c, i| c.wrapping_mul(1_000_003).wrapping_add(i));
        assert_eq!(cells[3], checksum.to_string(), "row {}", cells[0]);
        rows += 1;
    }
    assert_eq!(rows, 400);
}

/// spec-rules finding 5 and 6: the probe lines of Picard 3.5.0 on the 13
/// test barcodes.
#[test]
fn matcher_probe_lines() {
    let m = matcher(MatchOptions::default());
    assert_eq!(best(&m, "NNNANNNN"), "N attatcaa 0 0");
    assert_eq!(best(&m, "NNNCNNNN"), "N caactctg 0 0");
    assert_eq!(best(&m, "NNNNNNNN"), "N  8 0");
    assert_eq!(best(&m, "CAACTCTC"), "Y CAACTCTC 0 1");
    let lenient = matcher(MatchOptions {
        mode: DistanceMode::LenientHamming,
        min_base_quality: 25,
        ..MatchOptions::default()
    });
    let low: &[u8] = &[2; 8];
    let found = lenient
        .find_best(&[b"GATTACAG"], Some(&[low]))
        .expect("match");
    assert_eq!(line(&found), "N tgctgctg 0 0");
    let delta = matcher(MatchOptions {
        min_mismatch_delta: 2,
        ..MatchOptions::default()
    });
    assert_eq!(best(&delta, "CAACTCTC"), "N  8 1");
}

/// The CBCL fixture's `barcodeData.1` (8B8B): line 1 of Picard's tile file.
#[test]
fn matcher_probe_cbcl_line() {
    let list = data().join("151T8B8B151T_cbcl/Data/Intensities/BaseCalls/barcodeData.1");
    let (rows, messages) = parse_input_file(&list, 2).expect("barcodeData.1");
    assert!(messages.is_empty(), "{messages:?}");
    let barcodes: Vec<Vec<Vec<u8>>> = rows
        .iter()
        .map(|r| r.parts.iter().map(|p| p.as_bytes().to_vec()).collect())
        .collect();
    let m = Matcher::new(&barcodes, &[8, 8], MatchOptions::default()).expect("matcher");
    let found = m
        .find_best(&[b"GCCNAGTA", b"CCTGGTAC"], None)
        .expect("match");
    assert_eq!(line(&found), "N ttgcggccggtttaac 3 3");
}

/// `DistanceMetric.distance` stops once the sum exceeds the limit, and
/// `hammingDistance` once its count exceeds what is left of it.
#[test]
fn hamming_early_exit() {
    let at = |max| {
        Single::new(b"AAAAAAAA", b"CCCCCCCC", None, 0, max)
            .expect("metric")
            .hamming()
            .expect("distance")
    };
    assert_eq!(at(0), 1);
    assert_eq!(at(2), 3);
    assert_eq!(at(100), 8);
    let m = Matcher::new(
        &[vec![b"AAAA".to_vec(), b"AAAA".to_vec()]],
        &[4, 4],
        MatchOptions::default(),
    )
    .expect("matcher");
    // limit min(1, 9) + 1 = 2: the first segment's 3 stops the sum there.
    assert_eq!(
        m.distance(&m.barcodes()[0], &[b"ACCC", b"CCCC"], None, 2)
            .expect("d"),
        3
    );
}

/// HAMMING counts an equal base under `MINIMUM_BASE_QUALITY` and skips a
/// read no-call; IUPAC codes and case compare as masks.
#[test]
fn hamming_low_quality_counts() {
    let q: &[u8] = &[30, 10, 30, 30];
    let d = |barcode: &[u8], read: &[u8]| {
        Single::new(barcode, read, Some(q), 20, 100)
            .expect("metric")
            .hamming()
            .expect("distance")
    };
    assert_eq!(d(b"ACGT", b"ACGT"), 1);
    assert_eq!(d(b"ACGT", b"ANGT"), 0);
    assert_eq!(d(b"acgt", b"ACGA"), 2);
    assert_eq!(d(b"NCGT", b"ACGT"), 2);
    assert_eq!(d(b"=CGT", b"XCGT"), 1);
}

/// LENIENT_HAMMING masks every low-quality base of a segment and then
/// ignores qualities.
#[test]
fn lenient_masks_segment() {
    let q: &[u8] = &[30, 30, 30, 2];
    let metric = Single::new(b"ACGT", b"ACGA", Some(q), 20, 100).expect("metric");
    assert_eq!(metric.lenient_hamming(), 0);
    assert_eq!(metric.hamming().expect("distance"), 1);
    let good: &[u8] = &[30; 4];
    let metric = Single::new(b"ACGT", b"TCGA", Some(good), 20, 100).expect("metric");
    assert_eq!(metric.lenient_hamming(), 2);
}

/// The plain edit distance with free leading and trailing indels: the
/// banded port must agree with it while the distance is within the band.
fn free_reference(barcode: &[u8], read: &[u8]) -> i32 {
    let b: Vec<u8> = barcode.iter().rev().copied().collect();
    let r: Vec<u8> = read.iter().rev().copied().collect();
    let n = b.len();
    let mut previous = vec![0i32; n + 1];
    for j in 1..=n {
        let mut cost = vec![0i32; n + 1];
        for i in 1..=n {
            cost[i] = if b[i - 1] == r[j - 1] || is_no_call(r[j - 1]) {
                previous[i - 1]
            } else {
                previous[i - 1].min(cost[i - 1]).min(previous[i]) + 1
            };
        }
        previous = cost;
    }
    previous[n]
}

#[test]
fn free_distance_cases() {
    let free = |b: &[u8], r: &[u8], max| Single::new(b, r, None, 0, max).expect("metric").free();
    assert_eq!(free(b"ACGTACGT", b"ACGTACGT", 2).expect("d"), 0);
    assert_eq!(free(b"ACGTACGT", b"ACGTACGA", 2).expect("d"), 1);
    assert_eq!(free(b"acgtacgt", b"ACGTACGT", 2).expect("d"), 3);
    assert_eq!(free(b"AAAAAAAA", b"CCCCCCCC", 2).expect("d"), 3);
    assert_eq!(free(b"ACGTACGT", b"NNNNNNNN", 0).expect("d"), 0);
    for (b, r) in [
        (&b"ACGTACGT"[..], &b"CGTACGTA"[..]),
        (b"ACGTACGT", b"TACGTACG"),
        (b"GATTACAG", b"ATTACAGG"),
        (b"TTGGCCAA", b"TGGCCAAT"),
    ] {
        let reference = free_reference(b, r);
        assert!(reference <= 4, "{reference}");
        assert_eq!(free(b, r, 8).expect("d"), reference, "{b:?} {r:?}");
    }
    let unequal = free(b"ACGTACG", b"ACGTACGT", 2)
        .map(|_| ())
        .unwrap_err()
        .to_string();
    assert_eq!(
        unequal,
        "bammetrics: IllegalArgumentException: This version of freeDistance is specifically made for comparing strings of equal length. found 7 and 8."
    );
    // FREE fails at startup when two barcodes differ in length.
    let mixed = Matcher::new(
        &single(&["ACGTACGT", "ACGTACG"]),
        &[8],
        MatchOptions {
            mode: DistanceMode::Free,
            ..MatchOptions::default()
        },
    );
    assert!(mixed.is_err());
}

/// The inline cutoff of a prefilled key counts whole reads: on 8B8B the
/// all-`N` read stops in read 1 with 8 bases counted, not 16.
#[test]
fn inline_no_call_cutoff_whole_reads() {
    let m = Matcher::new(
        &[vec![b"ACGTACGT".to_vec(), b"TTGGCCAA".to_vec()]],
        &[8, 8],
        MatchOptions::default(),
    )
    .expect("matcher");
    let found = m
        .find_best(&[b"NNNNNNNN", b"NNNNNNNN"], None)
        .expect("match");
    assert_eq!(line(&found), "N  8 0");
    // A computed read with three no-calls is not cut off.
    let found = m
        .find_best(&[b"ACGNNNGT", b"TTGGCCAA"], None)
        .expect("match");
    assert_eq!(line(&found), "N acgtacgtttggccaa 0 17");
}

/// Prefilled keys take the inline result with qualities 60; the same bases
/// with a low quality are computed (`MIN_MISMATCH_DELTA=2`).
#[test]
fn prefilled_keys_inline() {
    let opts = MatchOptions {
        min_mismatch_delta: 2,
        min_base_quality: 20,
        ..MatchOptions::default()
    };
    let m = matcher(opts);
    let good: &[u8] = &[30; 8];
    let found = m.find_best(&[b"CAACTCTC"], Some(&[good])).expect("match");
    assert_eq!(line(&found), "N  8 1");
    let computed = m
        .calculate(&[b"CAACTCTC"], Some(&[good]), false)
        .expect("match");
    assert_eq!(line(&computed), "N caactctc 0 1");
    let low: &[u8] = &[30, 30, 30, 30, 30, 30, 30, 5];
    let found = m.find_best(&[b"CAACTCTC"], Some(&[low])).expect("match");
    assert!(
        found.barcode.iter().all(u8::is_ascii_lowercase),
        "{}",
        line(&found)
    );
    // Above quality 60 the prefilled qualities count as low (open probe 7).
    let high = matcher(MatchOptions {
        min_base_quality: 61,
        ..MatchOptions::default()
    });
    let top: &[u8] = &[62; 8];
    let found = high.find_best(&[b"CAACTCTC"], Some(&[top])).expect("match");
    assert_eq!(line(&found), "N  8 3");
}

/// A barcode shorter than its read compares its prefix; a longer one is
/// refused (R30).
#[test]
fn prefix_compare_short_barcode() {
    let m = Matcher::new(
        &single(&["CAACTCT", "TTTTTTTT"]),
        &[8],
        MatchOptions::default(),
    )
    .expect("matcher");
    let found = m.find_best(&[b"CAACTCTC"], None).expect("match");
    let short_first = m.barcodes()[0][0] == b"CAACTCT";
    assert_eq!(
        line(&found),
        if short_first {
            "Y CAACTCT 0 2"
        } else {
            "Y CAACTCT 0 3"
        }
    );
    let long = Matcher::new(&single(&["CAACTCTCA"]), &[8], MatchOptions::default());
    assert_eq!(
        long.map(|_| ()).unwrap_err().to_string(),
        "bammetrics: barcode CAACTCTCA is longer than its 8 barcode cycles"
    );
}

/// R5: a `HashSet` whose bin would turn into a tree is refused. `Aa` and
/// `BB` share a Java hash, so 16 barcodes of four such pairs share a bin.
#[test]
fn tree_bin_refused() {
    let mut barcodes = Vec::new();
    for mask in 0..16u32 {
        let text: String = (0..4)
            .map(|bit| if mask >> bit & 1 == 1 { "Aa" } else { "BB" })
            .collect();
        barcodes.push(text);
    }
    for i in 0..40 {
        barcodes.push(format!("CCCC{i:04}"));
    }
    let refs: Vec<&str> = barcodes.iter().map(String::as_str).collect();
    let found = Matcher::new(&single(&refs), &[8], MatchOptions::default());
    assert_eq!(
        found.map(|_| ()).unwrap_err().to_string(),
        "bammetrics: the barcodes collide in one Java hash bin; their order cannot be reproduced"
    );
}

#[test]
fn distance_mode_names() {
    assert_eq!(
        DistanceMode::parse("FREE").expect("free"),
        DistanceMode::Free
    );
    assert_eq!(
        DistanceMode::parse("BOGUS").unwrap_err().to_string(),
        Error::Usage("'BOGUS' is not a valid value for DistanceMetric.".to_owned()).to_string()
    );
    assert!(DistanceMode::parse("hamming").is_err());
}
