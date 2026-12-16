//! `CigarUtil` against the CIGARs Picard 3.5.0 `MergeBamAlignment` wrote
//! for the probe reads of spec-MergeBamAlignment-transfer section 5.

use super::*;
use crate::bam_raw::{Fields, Tags};
use crate::sam_text::parse_cigar;

fn cigar(text: &str) -> Vec<(u32, u8)> {
    if text == "*" {
        return Vec::new();
    }
    parse_cigar(text.as_bytes()).expect("a CIGAR")
}

fn text(cigar: &[(u32, u8)]) -> String {
    cigar_text(cigar)
}

/// A mapped record of `bases` at `start` with `cigar_text`.
fn record(flags: u16, start: i32, cigar_text: &str, bases: &[u8], tags: Tags) -> RawRecord {
    let ops = cigar(cigar_text);
    let quals: Vec<u8> = (0..bases.len()).map(|i| 20 + (i % 20) as u8).collect();
    RawRecord::from_fields(&Fields {
        name: b"r",
        flags,
        reference_id: 0,
        alignment_start: start,
        mapping_quality: 60,
        cigar: &ops,
        mate_reference_id: -1,
        mate_alignment_start: 0,
        template_length: 0,
        bases,
        qualities: Some(&quals),
        tags: &tags,
    })
    .expect("record")
}

fn cigar_of(record: &RawRecord) -> String {
    text(&record.cigar().collect::<Vec<_>>())
}

#[test]
fn clip_adapters_from_xt() {
    // XT:i:71 on a reverse 29S71M at 5000 gives 30S70M at 5001.
    let mut rec = record(0x10, 5000, "29S71M", &[b'A'; 100], Tags::default());
    clip_3prime_end_of_read(&mut rec, 71, false).expect("clip");
    assert_eq!(
        (cigar_of(&rec), rec.alignment_start()),
        ("30S70M".into(), 5001)
    );
    // XT:i:41 on a reverse 59S41M at 7000 gives 60S40M at 7001.
    let mut rec = record(0x10, 7000, "59S41M", &[b'A'; 100], Tags::default());
    clip_3prime_end_of_read(&mut rec, 41, false).expect("clip");
    assert_eq!(
        (cigar_of(&rec), rec.alignment_start()),
        ("60S40M".into(), 7001)
    );
    // XT:i:51 on a forward 60M gives 50M10S at the same start.
    let mut rec = record(0, 100, "60M", &[b'A'; 60], Tags::default());
    clip_3prime_end_of_read(&mut rec, 51, false).expect("clip");
    assert_eq!(
        (cigar_of(&rec), rec.alignment_start()),
        ("50M10S".into(), 100)
    );
}

#[test]
fn a_shorter_alignment_drops_nm_md_uq() {
    let tags = Tags::from_unsorted(vec![
        (*b"NM", TagValue::Int(0)),
        (*b"MD", TagValue::String(b"60".to_vec())),
        (*b"UQ", TagValue::Int(0)),
        (*b"AS", TagValue::Int(60)),
    ]);
    let mut rec = record(0, 100, "60M", &[b'A'; 60], tags.clone());
    clip_3prime_end_of_read(&mut rec, 51, false).expect("clip");
    let kept: Vec<[u8; 2]> = rec.tags().expect("tags").iter().map(|(t, _)| *t).collect();
    assert_eq!(kept, vec![*b"AS"]);
    // A clip inside the soft clip changes no reference length: the tags stay.
    let mut rec = record(0, 100, "50M10S", &[b'A'; 60], tags);
    clip_3prime_end_of_read(&mut rec, 55, false).expect("clip");
    assert_eq!(cigar_of(&rec), "50M10S");
    assert_eq!(rec.tags().expect("tags").iter().count(), 4);
}

#[test]
fn clip_leaving_no_aligned_base_unmaps() {
    let mut rec = record(0, 100, "10S90M", &[b'A'; 100], Tags::default());
    clip_3prime_end_of_read(&mut rec, 5, false).expect("clip");
    assert_ne!(rec.flags() & 0x4, 0);
    assert_eq!(cigar_of(&rec), "*");
    assert_eq!(
        (
            rec.reference_id(),
            rec.alignment_start(),
            rec.mapping_quality()
        ),
        (-1, 0, 0)
    );
}

#[test]
fn an_invalid_cigar_is_left_alone() {
    // The CIGAR covers 90 bases of a read of 100: htsjdk logs and returns.
    let mut rec = record(0, 100, "90M", &[b'A'; 100], Tags::default());
    clip_3prime_end_of_read(&mut rec, 51, false).expect("no clip");
    assert_eq!(cigar_of(&rec), "90M");
}

#[test]
fn hard_clip_cuts_bases_and_merges_soft_clips() {
    let bases: Vec<u8> = b"ACGT".iter().copied().cycle().take(100).collect();
    let mut rec = record(0, 100, "70M30S", &bases, Tags::default());
    clip_3prime_end_of_read(&mut rec, 71, true).expect("clip");
    assert_eq!(cigar_of(&rec), "70M30H");
    assert_eq!(rec.bases(), bases[..70].to_vec());
    // On the reverse strand the clip is at the start of the CIGAR.
    let mut rec = record(0x10, 100, "30S70M", &bases, Tags::default());
    clip_3prime_end_of_read(&mut rec, 71, true).expect("clip");
    assert_eq!(
        (cigar_of(&rec), rec.alignment_start()),
        ("30H70M".into(), 100)
    );
    assert_eq!(rec.bases(), bases[30..].to_vec());
}

#[test]
fn clip_end_of_read_soft_and_hard() {
    for (old, from, op, new) in [
        ("100M", 71, SOFT_CLIP, "70M30S"),
        ("100M", 71, HARD_CLIP, "70M30H"),
        ("70M30S", 71, HARD_CLIP, "70M30H"),
        ("60M40S", 71, HARD_CLIP, "60M10S30H"),
        ("60M40S", 71, SOFT_CLIP, "60M40S"),
        ("90M10H", 81, SOFT_CLIP, "80M10S10H"),
        ("90M10H", 81, HARD_CLIP, "80M20H"),
        ("50M5I45M", 53, SOFT_CLIP, "50M50S"),
    ] {
        let got = clip_end_of_read(from, &cigar(old), op).expect("clip");
        assert_eq!(text(&got), new, "{old} from {from}");
    }
    assert!(clip_end_of_read(1, &[], SOFT_CLIP).is_err());
}

#[test]
fn trims_add_soft_clips() {
    for (old, negative, three, five, new) in [
        ("95M", false, 0, 5, "5S95M"),
        ("97M", false, 0, 3, "3S97M"),
        ("95M", false, 5, 0, "95M5S"),
        ("90M5S", false, 5, 0, "90M10S"),
        ("5H90M", false, 0, 5, "10S90M"),
        ("95M", true, 0, 5, "95M5S"),
        ("95M", true, 5, 0, "5S95M"),
        ("95M", false, -5, -1, "95M"),
    ] {
        let got = add_soft_clipped_bases_to_ends(&cigar(old), negative, three, five);
        assert_eq!(text(&got), new, "{old} {negative} {three} {five}");
    }
}

#[test]
fn overhang_soft_clipped_at_reference_end() {
    // A read of 100 bases at 4951 on a contig of 5000 bases.
    let got = clip_off_end(5000, 5050, 100, &cigar("100M")).expect("clip");
    assert_eq!(got.map(|c| text(&c)), Some("50M50S".to_owned()));
    assert_eq!(clip_off_end(5000, 5000, 100, &cigar("100M")), Ok(None));
}

#[test]
fn hard_clips_become_soft_with_n_and_quality_2() {
    let mut rec = record(0, 100, "5H10M", b"ACGTACGTAC", Tags::default());
    replace_hard_with_soft_clips(&mut rec).expect("softened");
    assert_eq!(cigar_of(&rec), "5S10M");
    assert_eq!(rec.bases(), b"NNNNNACGTACGTAC".to_vec());
    assert_eq!(&rec.qualities()[..5], &[2; 5]);
}

#[test]
fn read_position_with_deletions() {
    // 4M1D6M at 1: position 4 is read base 4, position 5 (deleted) the base
    // before when asked, 0 otherwise.
    let ops = cigar("4M1D6M");
    assert_eq!(read_position_at_reference_position(&ops, 1, 4, false), 4);
    assert_eq!(read_position_at_reference_position(&ops, 1, 5, true), 4);
    assert_eq!(read_position_at_reference_position(&ops, 1, 5, false), 0);
    assert_eq!(read_position_at_reference_position(&ops, 1, 6, false), 5);
    assert_eq!(read_position_at_reference_position(&ops, 1, 11, false), 10);
    assert_eq!(read_position_at_reference_position(&ops, 1, 12, false), 0);
    assert_eq!(read_position_at_reference_position(&ops, 1, 0, false), 0);
    // 3S9M at 1: reference 7 is read base 10.
    assert_eq!(
        read_position_at_reference_position(&cigar("3S9M"), 1, 7, false),
        10
    );
}

#[test]
fn unclipped_ends_count_soft_and_hard() {
    let ops = cigar("5H10S70M20S");
    assert_eq!(unclipped_start(100, &ops), 85);
    assert_eq!(unclipped_end(169, &ops), 189);
    assert!(cigar_maps_no_bases_to_ref(cigar("10S")));
    assert!(!cigar_maps_no_bases_to_ref(cigar("10S1=")));
}
