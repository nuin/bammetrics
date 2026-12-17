//! The pair checks, the two pair maps and their sweep, each order as Picard
//! 3.5.0 printed it on the probe of spec-driver section 6, and the mate
//! CIGAR checks of spec-rules section 3.3 on whole BAMs.

use std::path::{Path, PathBuf};

use super::*;
use crate::validate_sam::run_cli;
use crate::validate_sam::testing::{Fields, RawBam, reg2bin, tag_z};

const UNSORTED: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";
const COORDINATE: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";
const REFS: [(&str, u32); 2] = [("chr1", 1000), ("chr2", 1000)];

/// A scratch directory of its own per test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-validate-sam-mates-{}-{test}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Scratch(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// `run_cli` on a BAM of `records` under `header`: status and output.
fn validate(
    scratch: &Scratch,
    header: &str,
    records: Vec<Fields>,
    extra: &[&str],
) -> (i32, String) {
    let bam = records
        .into_iter()
        .fold(RawBam::new(header, &REFS), RawBam::record);
    let path = scratch.path("in.bam");
    bam.write(&path).expect("scratch BAM");
    run(&path, extra)
}

fn run(path: &Path, extra: &[&str]) -> (i32, String) {
    let mut args = vec![format!("I={}", path.display())];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let status = run_cli(&args, &mut stdout, &mut stderr, "validate_sam: ");
    (status, String::from_utf8(stdout).expect("UTF-8"))
}

/// A paired mapped read `name` on reference `reference` at SAM position
/// `pos`, its mate on `mate` at `mate_pos`.
fn end(name: &str, flag: u16, reference: i32, pos: i32, mate: i32, mate_pos: i32) -> Fields {
    Fields {
        flag,
        ref_id: reference,
        pos: pos - 1,
        bin: reg2bin(pos - 1, pos + 9),
        mate_ref_id: mate,
        mate_pos: mate_pos - 1,
        ..Fields::mapped(name)
    }
}

const P1: u16 = 0x1 | 0x2 | 0x20 | 0x40;
const P2: u16 = 0x1 | 0x2 | 0x10 | 0x80;

/// The base pair: `p` at 100 and 200 on chr1, each pointing at the other.
fn pair() -> (Fields, Fields) {
    (end("p", P1, 0, 100, 0, 200), end("p", P2, 0, 200, 0, 100))
}

fn with_tags(mut fields: Fields, tags: &[u8]) -> Fields {
    fields.tags.extend_from_slice(tags);
    fields
}

fn lines(output: &str) -> Vec<&str> {
    output.lines().collect()
}

fn info(
    flags: u16,
    read: (i32, i32),
    mate: (i32, i32),
    mc: Option<&[u8]>,
    record: u64,
) -> PairEndInfo {
    PairEndInfo::from_parts(read.1, read.0, mate.1, mate.0, record, b"10M", mc, flags)
}

#[test]
fn the_five_checks_then_the_other_end_then_the_same_end() {
    // Both ends wrong in every field: each end's five, then the same end.
    let stored = info(
        MATE_REVERSE | MATE_UNMAPPED,
        (0, 100),
        (1, 300),
        Some(b"5M"),
        1,
    );
    let current = info(
        MATE_REVERSE | MATE_UNMAPPED,
        (0, 200),
        (1, 400),
        Some(b"5M"),
        7,
    );
    let errors = validate_mates(&stored, &current, b"p");
    let got: Vec<(Type, Option<u64>)> = errors.iter().map(|e| (e.kind, e.record)).collect();
    let five = [
        Type::MISMATCH_MATE_ALIGNMENT_START,
        Type::MISMATCH_FLAG_MATE_NEG_STRAND,
        Type::MISMATCH_MATE_REF_INDEX,
        Type::MISMATCH_FLAG_MATE_UNMAPPED,
        Type::MISMATCH_MATE_CIGAR_STRING,
    ];
    let mut want: Vec<(Type, Option<u64>)> = five.iter().map(|&k| (k, Some(1))).collect();
    want.extend(five.iter().map(|&k| (k, Some(7))));
    want.push((Type::MATES_ARE_SAME_END, Some(1)));
    assert_eq!(got, want);
    assert_eq!(
        errors[10].message,
        "Both mates are marked as second of pair"
    );
}

#[test]
fn a_matching_pair_has_no_error() {
    let stored = info(MATE_REVERSE | FIRST, (0, 100), (0, 200), Some(b"10M"), 1);
    let current = info(REVERSE, (0, 200), (0, 100), None, 2);
    assert!(validate_mates(&stored, &current, b"p").is_empty());
}

#[test]
fn same_end_second_when_neither() {
    let stored = info(0, (0, 100), (0, 100), None, 3);
    let current = info(0, (0, 100), (0, 100), None, 4);
    let errors = validate_mates(&stored, &current, b"p");
    assert_eq!(errors.len(), 1);
    assert_eq!(errors[0].message, "Both mates are marked as second of pair");
    assert_eq!(errors[0].record, Some(3));
    let first = info(FIRST, (0, 100), (0, 100), None, 3);
    let errors = validate_mates(&first, &info(FIRST, (0, 100), (0, 100), None, 4), b"p");
    assert_eq!(errors[0].message, "Both mates are marked as first of pair");
}

#[test]
fn mc_star_is_the_empty_cigar_and_mismatches() {
    // `MC:Z:*` checks clean as a CIGAR and differs from the mate's `10M`.
    let scratch = Scratch::new("mc_star");
    let (a, b) = pair();
    let (status, out) = validate(
        &scratch,
        UNSORTED,
        vec![with_tags(a, &tag_z("MC", "*")), b],
        &[],
    );
    assert_eq!(
        lines(&out),
        [
            "ERROR::MISMATCH_MATE_CIGAR_STRING:Record 1, Read name p, Mate CIGAR string does not match CIGAR string of mate"
        ]
    );
    assert_eq!(status, 3);
}

#[test]
fn mc_unparsable_crash() {
    let scratch = Scratch::new("mc_bad");
    let (a, b) = pair();
    let (status, out) = validate(
        &scratch,
        UNSORTED,
        vec![with_tags(a, &tag_z("MC", "abc")), b],
        &[],
    );
    assert_eq!((status, out.as_str()), (255, ""));
}

#[test]
fn mate_cigar_sites() {
    let scratch = Scratch::new("mate_cigar");
    // An invalid mate CIGAR: its `Cigar.isValid` errors, no `Mate ` prefix,
    // then the pair's mismatch.
    let (a, b) = pair();
    let (status, out) = validate(
        &scratch,
        UNSORTED,
        vec![with_tags(a, &tag_z("MC", "5M2H3M")), b],
        &[],
    );
    assert_eq!(
        lines(&out),
        [
            "ERROR::INVALID_CIGAR:Record 1, Read name p, Hard clipping operator not at start or end of CIGAR",
            "ERROR::MISMATCH_MATE_CIGAR_STRING:Record 1, Read name p, Mate CIGAR string does not match CIGAR string of mate",
        ]
    );
    assert_eq!(status, 3);
    // Off the mate's reference: once, `Mate CIGAR`.
    let a = end("q", P1, 0, 100, 0, 995);
    let (_, out) = validate(
        &scratch,
        UNSORTED,
        vec![with_tags(a, &tag_z("MC", "10M"))],
        &[],
    );
    assert_eq!(
        lines(&out)[0],
        "ERROR::CIGAR_MAPS_OFF_REFERENCE:Record 1, Read name q, Mate CIGAR M operator maps off end of reference"
    );
    // The mate unmapped with an `MC` tag.
    let a = end("u", P1 | MATE_UNMAPPED, 0, 100, 0, 100);
    let (_, out) = validate(
        &scratch,
        UNSORTED,
        vec![with_tags(a, &tag_z("MC", "10M"))],
        &[],
    );
    assert_eq!(
        lines(&out)[0],
        "ERROR::MATE_CIGAR_STRING_INVALID_PRESENCE:Record 1, Read name u, Mate CIGAR String (MC Attribute) present for a read whose mate is unmapped"
    );
}

#[test]
fn skip_mate_validation_keeps_mate_cigar() {
    let scratch = Scratch::new("skip");
    let a = with_tags(end("p", P1, 0, 100, 0, 200), &tag_z("MC", "5M2H3M"));
    let (status, out) = validate(&scratch, UNSORTED, vec![a], &["SKIP_MATE_VALIDATION=true"]);
    assert_eq!(
        lines(&out),
        [
            "ERROR::INVALID_CIGAR:Record 1, Read name p, Hard clipping operator not at start or end of CIGAR"
        ]
    );
    assert_eq!(status, 3);
}

#[test]
fn third_record_stored_again() {
    let scratch = Scratch::new("third");
    let (a, b) = pair();
    let c = end("p", P1, 0, 100, 0, 200);
    let (status, out) = validate(&scratch, UNSORTED, vec![a, b, c], &[]);
    assert_eq!(
        lines(&out),
        ["ERROR::MATE_NOT_FOUND:Read name p, Mate not found for paired read"]
    );
    assert_eq!(status, 3);
}

#[test]
fn secondary_skipped() {
    let scratch = Scratch::new("secondary");
    let a = end("s", P1 | SECONDARY, 0, 100, 0, 200);
    let b = end("t", P1 | SUPPLEMENTARY, 0, 100, 0, 200);
    let (status, out) = validate(&scratch, UNSORTED, vec![a, b], &[]);
    assert_eq!((status, out.as_str()), (0, "No errors found\n"));
}

fn mate_not_found(out: &str) -> Vec<&str> {
    out.lines()
        .map(|line| {
            line.strip_prefix("ERROR::MATE_NOT_FOUND:Read name ")
                .and_then(|rest| rest.strip_suffix(", Mate not found for paired read"))
                .expect("a MATE_NOT_FOUND line")
        })
        .collect()
}

#[test]
fn mnf_order_unsorted() {
    let scratch = Scratch::new("mnf_order");
    let names = [
        "palpha",
        "pb",
        "pzz9",
        "pq",
        "pread:1:2",
        "pA",
        "pAa",
        "pBB",
    ];
    let records = names.iter().map(|n| end(n, P1, 0, 100, 0, 200)).collect();
    let (status, out) = validate(&scratch, UNSORTED, records, &[]);
    assert_eq!(
        mate_not_found(&out),
        [
            "pq",
            "pA",
            "pAa",
            "pBB",
            "pb",
            "palpha",
            "pread:1:2",
            "pzz9"
        ]
    );
    assert_eq!(status, 3);
}

/// Three names on chr1 with their mates on chr2, two on chr2 with theirs on
/// chr1, three unplaced, in that order.
fn mnf_refs() -> Vec<Fields> {
    let mut records = Vec::new();
    for name in ["ak1", "ak2", "ak3"] {
        records.push(end(name, 0x1 | 0x40, 0, 100, 1, 100));
    }
    for name in ["bk1", "bk2"] {
        records.push(end(name, 0x1 | 0x40, 1, 100, 0, 100));
    }
    for name in ["ck1", "ck2", "ck3"] {
        records.push(Fields {
            flag: 0x1 | 0x4 | 0x8 | 0x40,
            ..Fields::unmapped(name)
        });
    }
    records
}

#[test]
fn mnf_refs_unsorted() {
    let scratch = Scratch::new("mnf_refs_unsorted");
    let (_, out) = validate(&scratch, UNSORTED, mnf_refs(), &[]);
    assert_eq!(
        mate_not_found(&out),
        ["ak1", "ak3", "bk2", "ck1", "ak2", "bk1", "ck3", "ck2"]
    );
}

#[test]
fn mnf_refs_coordinate() {
    // The sweep loads reference 0 (bk), then -1 (ck), then 1 (ak): the
    // fresh map takes them in that order.
    let scratch = Scratch::new("mnf_refs_coordinate");
    let (_, out) = validate(&scratch, COORDINATE, mnf_refs(), &[]);
    assert_eq!(
        mate_not_found(&out),
        ["ak1", "bk2", "ck1", "ak3", "bk1", "ak2", "ck3", "ck2"]
    );
}

#[test]
fn coordinate_pair_met_in_sweep() {
    // The first end files under its mate's reference 1, the second end asks
    // under its own reference 0: they meet only in the sweep.
    let scratch = Scratch::new("met_in_sweep");
    let a = end("p", 0x1 | 0x40, 0, 100, 1, 100);
    let b = end("p", 0x1 | 0x80, 0, 100, 0, 100);
    let (status, out) = validate(&scratch, COORDINATE, vec![a, b], &[]);
    assert_eq!(
        lines(&out),
        [
            "ERROR::MISMATCH_MATE_REF_INDEX:Record 1, Read name p, Mate reference index (MRNM) does not match reference index of mate"
        ]
    );
    assert_eq!(status, 3);
}

#[test]
fn cspi_put_twice_crash() {
    // Both ends file under reference 0, the second while reference 1 is in
    // memory: loading reference 0 in the sweep meets `p` twice. (`put` of a
    // name already in memory cannot happen: `remove` under that reference
    // ran first.)
    let scratch = Scratch::new("cspi_twice");
    let a = end("p", 0x1 | 0x40, 0, 100, 0, 200);
    let b = end("p", 0x1 | 0x40, 1, 100, 0, 200);
    let (status, out) = validate(&scratch, COORDINATE, vec![a, b], &[]);
    assert_eq!((status, out.as_str()), (255, ""));
}

#[test]
fn spill_files_removed() {
    let scratch = Scratch::new("spill");
    let tmp = scratch.path("tmp");
    std::fs::create_dir_all(&tmp).expect("TMP_DIR");
    let mut records = Vec::new();
    for i in 0..50 {
        records.push(end(&format!("a{i}"), 0x1 | 0x40, 0, 100, 1, 100));
    }
    for i in 0..20 {
        records.push(end(&format!("b{i}"), 0x1 | 0x40, 1, 100, 0, 100));
    }
    let tmp_arg = format!("TMP_DIR={}", tmp.display());
    let (status, out) = validate(&scratch, COORDINATE, records, &[tmp_arg.as_str()]);
    assert_eq!(status, 3);
    assert_eq!(out.lines().count(), 70);
    let left: Vec<_> = std::fs::read_dir(&tmp).expect("TMP_DIR").collect();
    assert!(left.is_empty(), "{left:?}");
}

#[test]
fn spilled_entries_round_trip() {
    let mut bytes = Vec::new();
    let with_mc = info(FIRST | MATE_REVERSE, (0, 100), (1, 300), Some(b"5M5S"), 9);
    let empty_mc = info(FIRST, (0, 100), (1, 300), Some(b""), 10);
    with_mc.encode(b"r\xe9", &mut bytes).expect("written");
    empty_mc.encode(b"s", &mut bytes).expect("written");
    let mut input = bytes.as_slice();
    let (name, back) = PairEndInfo::decode(&mut input).expect("read");
    assert_eq!((&*name, &back), (&b"r\xe9"[..], &with_mc));
    // `writeUTF` holds no null: an empty `MC` comes back as none.
    let (_, back) = PairEndInfo::decode(&mut input).expect("read");
    assert_eq!(back.mc(), None);
    assert!(with_mc.encodable(b"r"));
    let long = PairEndInfo::from_parts(1, 0, 1, 0, 1, &vec![b'M'; MAX_UTF + 1], None, 0);
    assert!(!long.encodable(b"r"));
}

/// Eleven names of one Java hash code ("Aa" and "BB" pairs): the eleventh
/// waiting end makes a tree bin in a table of 64 slots.
fn colliding_names() -> Vec<String> {
    (0..11u32)
        .map(|i| {
            (0..4)
                .map(|bit| if i >> bit & 1 == 1 { "BB" } else { "Aa" })
                .collect()
        })
        .collect()
}

#[test]
fn tree_bin_counts_in_summary() {
    for header in [UNSORTED, COORDINATE] {
        let scratch = Scratch::new("tree_bin_summary");
        let records = colliding_names()
            .iter()
            .map(|n| end(n, P1, 0, 100, 0, 200))
            .collect();
        let (status, out) = validate(&scratch, header, records, &["MODE=SUMMARY"]);
        assert_eq!(status, 3, "{out}");
        assert!(out.contains("ERROR:MATE_NOT_FOUND\t11\n"), "{out}");
    }
}

#[test]
fn tree_bin_refuses_verbose_lines() {
    let scratch = Scratch::new("tree_bin_verbose");
    let records = colliding_names()
        .iter()
        .map(|n| end(n, P1, 0, 100, 0, 200))
        .collect();
    let (status, out) = validate(&scratch, UNSORTED, records, &[]);
    assert_eq!(status, 1, "{out}");
    assert!(out.is_empty(), "{out}");
}

#[test]
fn tree_bin_with_every_mate_found() {
    for header in [UNSORTED, COORDINATE] {
        let scratch = Scratch::new("tree_bin_found");
        let names = colliding_names();
        let mut records: Vec<Fields> = names.iter().map(|n| end(n, P1, 0, 100, 0, 200)).collect();
        records.extend(names.iter().map(|n| end(n, P2, 0, 200, 0, 100)));
        let (status, out) = validate(&scratch, header, records, &[]);
        assert_eq!((status, out.as_str()), (0, "No errors found\n"));
    }
}
