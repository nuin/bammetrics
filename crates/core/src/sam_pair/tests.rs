//! `SamPairUtil` against the pairs Picard 3.5.0 `MergeBamAlignment` wrote
//! for the probes of spec-MergeBamAlignment-transfer section 4.

use super::*;
use crate::bam_raw::{Fields, Tags};
use crate::sam_text::parse_cigar;

const FIRST: u16 = 0x40;
const SECOND: u16 = 0x80;
const SUPPLEMENTARY: u16 = 0x800;

fn record(flags: u16, start: i32, cigar: &str, mapq: u8) -> RawRecord {
    let ops = if cigar == "*" {
        Vec::new()
    } else {
        parse_cigar(cigar.as_bytes()).expect("cigar")
    };
    let length = 100;
    RawRecord::from_fields(&Fields {
        name: b"p",
        flags,
        reference_id: if start == 0 { -1 } else { 0 },
        alignment_start: start,
        mapping_quality: mapq,
        cigar: &ops,
        mate_reference_id: -1,
        mate_alignment_start: 0,
        template_length: 0,
        bases: &[b'A'; 100][..length],
        qualities: Some(&[30; 100]),
        tags: &Tags::default(),
    })
    .expect("record")
}

fn text_tag(record: &RawRecord, tag: &[u8; 2]) -> Option<String> {
    match record.tag(*tag).expect("tag") {
        Some(TagValue::String(text)) => Some(String::from_utf8(text).expect("utf-8")),
        Some(TagValue::Int(v)) => Some(v.to_string()),
        Some(other) => Some(format!("{other:?}")),
        None => None,
    }
}

#[test]
fn one_end_mapped_mate_info() {
    // The first end mapped forward at 9001, the second unaligned: flags 73
    // and 133, the unmapped end placed at 9001 with MC and MQ of its mate.
    let mut first = record(PAIRED | MATE_UNMAPPED | FIRST, 9001, "100M", 60);
    let mut second = record(PAIRED | UNMAPPED | MATE_UNMAPPED | SECOND, 0, "*", 0);
    set_mate_info(&mut second, &mut first, true).expect("mates");
    assert_eq!((first.flags(), second.flags()), (73, 133));
    assert_eq!((second.reference_id(), second.alignment_start()), (0, 9001));
    assert_eq!(
        (first.mate_reference_id(), first.mate_alignment_start()),
        (0, 9001)
    );
    assert_eq!(text_tag(&second, b"MC").as_deref(), Some("100M"));
    assert_eq!(text_tag(&second, b"MQ").as_deref(), Some("60"));
    assert_eq!(text_tag(&first, b"MC"), None);
    assert_eq!(text_tag(&first, b"MQ"), None);
    assert_eq!((first.template_length(), second.template_length()), (0, 0));
}

#[test]
fn insert_size_signs() {
    // Equal 5' ends: +1 for the first argument and -1 for the second.
    let a = record(PAIRED, 1001, "100M", 60);
    let b = record(PAIRED | REVERSE, 902, "100M", 60);
    assert_eq!(compute_insert_size(&a, &b), 1);
    assert_eq!(compute_insert_size(&b, &a), 1);
    // A 5' end one base on: +2 and -2 once set as mates.
    let mut second = record(PAIRED | SECOND | REVERSE, 903, "100M", 60);
    let mut first = record(PAIRED | FIRST, 1001, "100M", 60);
    set_mate_info(&mut second, &mut first, true).expect("mates");
    assert_eq!((second.template_length(), first.template_length()), (-2, 2));
    let unmapped = record(PAIRED | UNMAPPED, 0, "*", 0);
    assert_eq!(compute_insert_size(&a, &unmapped), 0);
}

#[test]
fn rf_pair_not_proper_under_fr() {
    // The first end starts one base after its mate's end: RF, flags 97 and
    // 145 without the proper-pair flag.
    let mut first = record(
        PAIRED | MATE_UNMAPPED | FIRST | PROPER_PAIR,
        1101,
        "100M",
        60,
    );
    let mut second = record(
        PAIRED | MATE_UNMAPPED | SECOND | REVERSE | PROPER_PAIR,
        1001,
        "100M",
        60,
    );
    set_mate_info(&mut second, &mut first, true).expect("mates");
    assert_eq!(
        pair_orientation(&second).expect("orientation"),
        Orientation::Rf
    );
    set_proper_pair_flags(&mut second, &mut first, &[Orientation::Fr]).expect("flags");
    assert_eq!((first.flags(), second.flags()), (97, 145));
    set_proper_pair_flags(&mut second, &mut first, &[Orientation::Rf]).expect("flags");
    assert_eq!((first.flags(), second.flags()), (99, 147));
}

#[test]
fn tandem_and_fr_orientations() {
    let mut first = record(PAIRED | FIRST, 1001, "100M", 60);
    let mut second = record(PAIRED | SECOND | REVERSE, 1201, "100M", 60);
    set_mate_info(&mut second, &mut first, true).expect("mates");
    assert_eq!(pair_orientation(&first).expect("o"), Orientation::Fr);
    assert_eq!(pair_orientation(&second).expect("o"), Orientation::Fr);
    let mut a = record(PAIRED | FIRST, 1001, "100M", 60);
    let mut b = record(PAIRED | SECOND, 1201, "100M", 60);
    set_mate_info(&mut b, &mut a, true).expect("mates");
    assert_eq!(pair_orientation(&a).expect("o"), Orientation::Tandem);
    let unpaired = record(0, 1001, "100M", 60);
    assert!(pair_orientation(&unpaired).is_err());
}

#[test]
fn supplemental_takes_mate_primary() {
    // A first-end supplementary record takes the second end's primary as
    // its mate: flag 2145, MC 100M, MQ 60, TLEN minus the mate's.
    let mut supplementary = record(PAIRED | FIRST | SUPPLEMENTARY, 5001, "60S40M", 60);
    let mut mate = record(PAIRED | SECOND | REVERSE, 903, "100M", 60);
    mate.set_template_length(2);
    set_mate_info_on_supplemental(&mut supplementary, &mate, true).expect("mate");
    assert_eq!(supplementary.flags(), 2145);
    assert_eq!(supplementary.template_length(), -2);
    assert_eq!(text_tag(&supplementary, b"MC").as_deref(), Some("100M"));
    assert_eq!(text_tag(&supplementary, b"MQ").as_deref(), Some("60"));
    set_mate_info_on_supplemental(&mut supplementary, &mate, false).expect("mate");
    assert_eq!(text_tag(&supplementary, b"MC"), None);
}

#[test]
fn both_unmapped_lose_their_places() {
    let mut a = record(PAIRED | UNMAPPED | FIRST, 11001, "*", 0);
    let mut b = record(PAIRED | UNMAPPED | SECOND | REVERSE, 11001, "*", 0);
    set_mate_info(&mut b, &mut a, true).expect("mates");
    for r in [&a, &b] {
        assert_eq!((r.reference_id(), r.alignment_start()), (-1, 0));
        assert_ne!(r.flags() & MATE_UNMAPPED, 0);
    }
    assert_ne!(a.flags() & MATE_REVERSE, 0);
}
