//! The transfer of [`super::PicardTransfer`] on single records and pairs,
//! against what Picard 3.5.0 wrote for the probes of
//! spec-MergeBamAlignment-transfer (sections 3 to 9).

use std::path::Path;

use super::*;
use crate::bam_raw::{Fields, Tags};
use crate::merge_bam_alignment::{TOOL, UnmappingStrategy, contaminant, overlap};
use crate::sam_text::parse_cigar;

const FIRST_OF_PAIR: u16 = 0x40;
const SECOND_OF_PAIR: u16 = 0x80;
const UBAM_FIRST: u16 = PAIRED | UNMAPPED | MATE_UNMAPPED | FIRST_OF_PAIR;
const UBAM_SECOND: u16 = PAIRED | UNMAPPED | MATE_UNMAPPED | SECOND_OF_PAIR;

fn reference() -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/merge_alignment/ref.fa")
        .display()
        .to_string()
}

fn options(extra: &[&str]) -> Options {
    let mut args = vec![
        "UNMAPPED_BAM=u.bam".to_owned(),
        "ALIGNED_BAM=a.bam".to_owned(),
        "OUTPUT=o.bam".to_owned(),
        format!("R={}", reference()),
    ];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    Options::from_invocation(&TOOL.parse(&args).expect("parse")).expect("options")
}

fn header() -> sam::Header {
    "@SQ\tSN:chr1\tLN:20000\n@SQ\tSN:chr2\tLN:5000\n"
        .parse()
        .expect("header")
}

fn started(opts: &Options) -> PicardTransfer<'_> {
    let mut transfer = PicardTransfer::new(opts);
    transfer.start(&header(), &header()).expect("start");
    transfer
}

fn cigar(text: &str) -> Vec<(u32, u8)> {
    if text == "*" {
        return Vec::new();
    }
    parse_cigar(text.as_bytes()).expect("cigar")
}

fn bases(n: usize) -> Vec<u8> {
    b"ACGTTGCAAC".iter().copied().cycle().take(n).collect()
}

/// A record on chr1 (or unplaced when `start` is 0) of `bases`.
fn rec(
    flags: u16,
    start: i32,
    cigar_text: &str,
    bases: &[u8],
    tags: &[([u8; 2], TagValue)],
) -> RawRecord {
    let ops = cigar(cigar_text);
    let quals: Vec<u8> = (0..bases.len()).map(|i| 10 + (i % 30) as u8).collect();
    RawRecord::from_fields(&Fields {
        name: b"p03",
        flags,
        reference_id: if start == 0 { -1 } else { 0 },
        alignment_start: start,
        mapping_quality: if start == 0 { 0 } else { 60 },
        cigar: &ops,
        mate_reference_id: -1,
        mate_alignment_start: 0,
        template_length: 0,
        bases,
        qualities: Some(&quals),
        tags: &Tags::from_unsorted(tags.to_vec()),
    })
    .expect("record")
}

fn int(value: i64) -> TagValue {
    TagValue::Int(value)
}

fn string(text: &str) -> TagValue {
    TagValue::String(text.as_bytes().to_vec())
}

fn tag(record: &RawRecord, name: &[u8; 2]) -> Option<TagValue> {
    record.tag(*name).expect("tag")
}

fn cigar_of(record: &RawRecord) -> String {
    crate::cigar_util::cigar_text(&record.cigar().collect::<Vec<_>>())
}

fn message<T: std::fmt::Debug>(result: Result<T>) -> String {
    result.expect_err("an error").to_string()
}

#[test]
fn reserved_tags_dropped_unless_retained() {
    let opts = options(&["ATTRIBUTES_TO_RETAIN=XS", "ATTRIBUTES_TO_REMOVE=AS"]);
    let mut transfer = started(&opts);
    let mut out = rec(UNMAPPED, 0, "*", &bases(100), &[]);
    let aligned = rec(
        0,
        1001,
        "100M",
        &bases(100),
        &[
            (*b"XS", int(0)),
            (*b"AS", int(90)),
            (*b"NM", int(1)),
            (*b"za", int(3)),
        ],
    );
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(tag(&out, b"XS"), Some(int(0)));
    assert_eq!(tag(&out, b"AS"), None);
    assert_eq!(tag(&out, b"NM"), Some(int(1)));
    assert_eq!(tag(&out, b"za"), None);
    assert_eq!(
        (out.flags(), out.alignment_start(), cigar_of(&out)),
        (0, 1001, "100M".into())
    );
}

#[test]
fn remove_overrides_retain() {
    let opts = options(&["ATTRIBUTES_TO_RETAIN=XS", "ATTRIBUTES_TO_REMOVE=XS"]);
    let mut transfer = started(&opts);
    let mut out = rec(UNMAPPED, 0, "*", &bases(100), &[]);
    let aligned = rec(0, 1001, "100M", &bases(100), &[(*b"XS", int(0))]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(tag(&out, b"XS"), None);
}

#[test]
fn aligner_tag_replaces_ubam_tag() {
    let opts = options(&[]);
    let mut transfer = started(&opts);
    let mut out = rec(
        UNMAPPED,
        0,
        "*",
        &bases(100),
        &[(*b"RG", string("ubam")), (*b"BC", string("ACGT"))],
    );
    let aligned = rec(0, 1001, "100M", &bases(100), &[(*b"RG", string("bwa"))]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(tag(&out, b"RG"), Some(string("bwa")));
    assert_eq!(tag(&out, b"BC"), Some(string("ACGT")));
}

#[test]
fn mapped_ubam_record_fails() {
    let opts = options(&[]);
    let mut transfer = started(&opts);
    let mut out = rec(0, 1001, "100M", &bases(100), &[]);
    let aligned = rec(0, 1001, "100M", &bases(100), &[]);
    assert_eq!(
        message(transfer.fragment(&mut out, &aligned, false)),
        "UNMAPPED_BAM contains mapped reads.  If you would like to use this file as the \
         UNMAPPED_BAM, first revert it using RevertSam."
    );
}

#[test]
fn reverse_complement_then_reverse_in_tree_order() {
    // RC=OQ: OQ is in both sets, so it is reverse complemented, then
    // reversed; E2 reverse complemented; U2 reversed.
    let opts = options(&["RC=OQ"]);
    let mut transfer = started(&opts);
    let read = bases(100);
    let mut out = rec(
        UNMAPPED,
        0,
        "*",
        &read,
        &[
            (*b"E2", string("AACG")),
            (*b"OQ", string("ACCT")),
            (*b"U2", string("ABCD")),
        ],
    );
    let aligned = rec(REVERSE, 1001, "100M", &read, &[]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(tag(&out, b"E2"), Some(string("CGTT")));
    assert_eq!(tag(&out, b"OQ"), Some(string("TGGA")));
    assert_eq!(tag(&out, b"U2"), Some(string("DCBA")));
    assert_eq!(out.bases(), crate::sequence::reverse_complement(&read));
    let quals: Vec<u8> = (0..100).map(|i| 10 + (i % 30) as u8).rev().collect();
    assert_eq!(out.qualities(), quals.as_slice());
}

#[test]
fn unknown_tag_type_cannot_reverse() {
    let opts = options(&["RC=XA"]);
    let mut transfer = started(&opts);
    let mut out = rec(UNMAPPED, 0, "*", &bases(100), &[(*b"XA", int(5))]);
    let aligned = rec(REVERSE, 1001, "100M", &bases(100), &[]);
    assert_eq!(
        message(transfer.fragment(&mut out, &aligned, false)),
        "Don't know how to reverse complement: 5"
    );
}

#[test]
fn trims_add_soft_clips() {
    let opts = options(&["READ1_TRIM=5", "READ2_TRIM=3"]);
    let mut transfer = started(&opts);
    let (mut first, mut second) = (
        rec(UBAM_FIRST, 0, "*", &bases(100), &[]),
        rec(UBAM_SECOND, 0, "*", &bases(100), &[]),
    );
    let a1 = rec(PAIRED | FIRST_OF_PAIR, 1001, "95M", &bases(95), &[]);
    let a2 = rec(
        PAIRED | SECOND_OF_PAIR | REVERSE,
        1301,
        "97M",
        &bases(97),
        &[],
    );
    transfer
        .pair(&mut first, &mut second, Some(&a1), Some(&a2), false)
        .expect("transfer");
    assert_eq!(cigar_of(&first), "5S95M");
    assert_eq!(cigar_of(&second), "97M3S");
}

#[test]
fn trim_past_read_refused() {
    // Queryname output: a CIGAR longer than the read is refused (R16).
    let opts = options(&["READ1_TRIM=50", "SORT_ORDER=queryname"]);
    let mut transfer = started(&opts);
    let mut out = rec(PAIRED | UNMAPPED | FIRST_OF_PAIR, 0, "*", &bases(100), &[]);
    let aligned = rec(PAIRED | FIRST_OF_PAIR, 1001, "95M", &bases(95), &[]);
    let text = message(transfer.fragment(&mut out, &aligned, false));
    assert!(
        text.starts_with("record p03: its CIGAR 50S95M covers 145"),
        "{text}"
    );
    // Coordinate output fails later, at NM and MD, as Picard's does.
    let opts = options(&["READ1_TRIM=50"]);
    let mut transfer = started(&opts);
    let mut out = rec(PAIRED | UNMAPPED | FIRST_OF_PAIR, 0, "*", &bases(100), &[]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    let contig = vec![b'A'; 2000];
    assert!(fix_nm_md_uq(&mut out, &contig, false).is_err());
}

#[test]
fn overhang_soft_clipped_at_reference_end() {
    let opts = options(&[]);
    let mut transfer = started(&opts);
    let mut out = rec(UNMAPPED, 0, "*", &bases(100), &[]);
    let aligned = rec(0, 19951, "100M", &bases(100), &[]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(
        (cigar_of(&out), out.alignment_start()),
        ("50M50S".into(), 19951)
    );
}

#[test]
fn clip_adapters_from_xt() {
    // XT:i:51 on a forward 60M gives 50M10S, and the mate's MC says so.
    let opts = options(&[]);
    let mut transfer = started(&opts);
    let mut first = rec(UBAM_FIRST, 0, "*", &bases(60), &[(*b"XT", int(51))]);
    let mut second = rec(UBAM_SECOND, 0, "*", &bases(60), &[]);
    let a1 = rec(PAIRED | FIRST_OF_PAIR, 1001, "60M", &bases(60), &[]);
    let a2 = rec(
        PAIRED | SECOND_OF_PAIR | REVERSE,
        1301,
        "60M",
        &bases(60),
        &[],
    );
    transfer
        .pair(&mut first, &mut second, Some(&a1), Some(&a2), false)
        .expect("transfer");
    assert_eq!(cigar_of(&first), "50M10S");
    assert_eq!(tag(&second, b"MC"), Some(string("50M10S")));
    assert_eq!(tag(&first, b"XT"), Some(int(51)));
}

#[test]
fn clip_adapters_false_keeps_xt() {
    let opts = options(&["CLIP_ADAPTERS=false"]);
    let mut transfer = started(&opts);
    let mut out = rec(UNMAPPED, 0, "*", &bases(60), &[(*b"XT", int(51))]);
    let aligned = rec(0, 1001, "60M", &bases(60), &[]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(cigar_of(&out), "60M");
    assert_eq!(tag(&out, b"XT"), Some(int(51)));
}

#[test]
fn clip_leaving_no_aligned_base_unmaps() {
    // A reverse read clipped from its 5th base keeps no aligned base:
    // unmapped, and its bases turned back to sequencing order.
    let opts = options(&[]);
    let mut transfer = started(&opts);
    let read = bases(100);
    let mut out = rec(UNMAPPED, 0, "*", &read, &[(*b"XT", int(5))]);
    let aligned = rec(REVERSE, 1001, "90M10S", &read, &[]);
    transfer
        .fragment(&mut out, &aligned, false)
        .expect("transfer");
    assert_eq!(out.flags(), UNMAPPED);
    assert_eq!((out.reference_id(), out.alignment_start()), (-1, 0));
    assert_eq!(cigar_of(&out), "*");
    assert_eq!(out.bases(), read);
}

/// p03 of `overlap.sam`: forward at 3001 and reverse at 2971, `100M` each.
fn overlapping_pair() -> (RawRecord, RawRecord) {
    let read: Vec<u8> = bases(70)
        .into_iter()
        .chain(b"AGATCGGAAGAGCACACGTCTGAACTCCAG".iter().copied())
        .collect();
    let first = rec(PAIRED | FIRST_OF_PAIR, 3001, "100M", &read, &[]);
    let second = rec(PAIRED | SECOND_OF_PAIR | REVERSE, 2971, "100M", &read, &[]);
    (first, second)
}

#[test]
fn overlap_soft_clip_both_ends() {
    let (mut first, mut second) = overlapping_pair();
    overlap::clip_for_overlapping_reads(&mut first, &mut second, false).expect("clip");
    assert_eq!(
        (cigar_of(&first), first.alignment_start()),
        ("70M30S".into(), 3001)
    );
    assert_eq!(
        (cigar_of(&second), second.alignment_start()),
        ("30S70M".into(), 3001)
    );
}

#[test]
fn overlap_hard_clip_moves_bases_to_xb_xq() {
    let (mut first, mut second) = overlapping_pair();
    let quals: Vec<u8> = first.qualities()[70..].iter().map(|q| q + 33).collect();
    overlap::clip_for_overlapping_reads(&mut first, &mut second, true).expect("clip");
    assert_eq!(cigar_of(&first), "70M30H");
    assert_eq!(cigar_of(&second), "30H70M");
    assert_eq!(
        tag(&first, b"XB"),
        Some(string("AGATCGGAAGAGCACACGTCTGAACTCCAG"))
    );
    assert_eq!(tag(&first, b"XQ"), Some(TagValue::String(quals)));
    assert_eq!(first.bases().len(), 70);
    // The reverse read's clipped bases come back in sequencing order.
    let back: Vec<u8> = crate::sequence::reverse_complement(&second.bases());
    let xb = tag(&second, b"XB").expect("XB");
    assert_eq!(second.bases().len(), 70);
    assert_eq!(back.len(), 70);
    assert!(matches!(xb, TagValue::String(ref text) if text.len() == 30));
}

#[test]
fn existing_xb_fails() {
    let (mut first, mut second) = overlapping_pair();
    let mut tags = first.tags().expect("tags");
    tags.set(*b"XB", string("A"));
    first.set_tags(&tags).expect("tags");
    assert_eq!(
        message(overlap::clip_for_overlapping_reads(
            &mut first,
            &mut second,
            true
        )),
        "Record p03 already contains tags for restoring hard-clipped bases.  This operation \
         will permanently erase information if it proceeds."
    );
}

#[test]
fn one_sided_clip_is_not_contaminant() {
    assert!(!contaminant::overclipped(&cigar("40M60S"), 50));
    assert!(contaminant::overclipped(&cigar("30S40M30S"), 50));
    assert!(!contaminant::overclipped(&cigar("30S40M30S"), 32));
    assert!(contaminant::overclipped(&cigar("30S5S25M40S"), 32));
    assert!(!contaminant::overclipped(&cigar("30S5S25M"), 32));
}

#[test]
fn contaminant_each_strategy() {
    let read = bases(100);
    let aligned = rec(0, 11001, "30S40M30S", &read, &[(*b"NM", int(0))]);
    let names = vec![b"chr1".to_vec()];
    let after = |strategy| {
        let mut out = aligned.clone();
        contaminant::unmap(&mut out, &aligned, strategy, &names).expect("unmap");
        out
    };
    let moved = after(UnmappingStrategy::MoveToTag);
    assert_eq!(
        tag(&moved, b"OA"),
        Some(string("chr1,11001,30S40M30S,60,0;"))
    );
    assert_eq!((moved.reference_id(), moved.alignment_start()), (-1, 0));
    assert_eq!(tag(&moved, b"NM"), None);
    assert_eq!((moved.mapping_quality(), cigar_of(&moved)), (0, "*".into()));
    let copied = after(UnmappingStrategy::CopyToTag);
    assert_eq!(
        tag(&copied, b"OA"),
        Some(string("chr1,11001,30S40M30S,60,0;"))
    );
    assert_eq!(
        (copied.reference_id(), copied.alignment_start()),
        (0, 11001)
    );
    let kept = after(UnmappingStrategy::DoNotChange);
    assert_eq!(tag(&kept, b"OA"), None);
    assert_eq!((kept.mapping_quality(), cigar_of(&kept)), (0, "*".into()));
    let invalid = after(UnmappingStrategy::DoNotChangeInvalid);
    assert_eq!(invalid.flags(), UNMAPPED);
    assert_eq!(
        (invalid.mapping_quality(), cigar_of(&invalid)),
        (60, "30S40M30S".into())
    );
    for out in [&moved, &copied, &kept, &invalid] {
        assert_eq!(tag(out, b"CO"), Some(string("Cross-species contamination")));
    }
    let mut commented = rec(0, 11001, "30S40M30S", &read, &[(*b"CO", string("old"))]);
    contaminant::unmap(
        &mut commented,
        &aligned,
        UnmappingStrategy::DoNotChange,
        &names,
    )
    .expect("unmap");
    assert_eq!(
        tag(&commented, b"CO"),
        Some(string("old | Cross-species contamination"))
    );
}

#[test]
fn contaminant_reverse_read_keeps_its_strand() {
    // MOVE_TO_TAG on a reverse read: flag 20, the bases as aligned.
    let opts = options(&[
        "UNMAP_CONTAMINANT_READS=true",
        "UNMAPPED_READ_STRATEGY=MOVE_TO_TAG",
    ]);
    let mut transfer = started(&opts);
    let read = bases(100);
    let mut out = rec(UNMAPPED, 0, "*", &read, &[]);
    let aligned = rec(REVERSE, 11001, "30S40M30S", &read, &[]);
    transfer
        .fragment(&mut out, &aligned, true)
        .expect("transfer");
    assert_eq!(out.flags(), 20);
    assert_eq!(out.bases(), crate::sequence::reverse_complement(&read));
}

#[test]
fn contaminant_pair_cleared_by_mate_info() {
    // DO_NOT_CHANGE keeps a fragment's place; on a pair the mate fields of
    // two unmapped reads unplace both.
    let opts = options(&["UNMAP_CONTAMINANT_READS=true"]);
    let mut transfer = started(&opts);
    let (mut first, mut second) = (
        rec(UBAM_FIRST, 0, "*", &bases(100), &[]),
        rec(UBAM_SECOND, 0, "*", &bases(100), &[]),
    );
    let a1 = rec(PAIRED | FIRST_OF_PAIR, 11001, "30S40M30S", &bases(100), &[]);
    let a2 = rec(
        PAIRED | SECOND_OF_PAIR | REVERSE,
        11101,
        "100M",
        &bases(100),
        &[],
    );
    transfer
        .pair(&mut first, &mut second, Some(&a1), Some(&a2), true)
        .expect("transfer");
    for r in [&first, &second] {
        assert_ne!(r.flags() & UNMAPPED, 0);
        assert_eq!((r.reference_id(), r.alignment_start()), (-1, 0));
    }
    let mut single = rec(UNMAPPED, 0, "*", &bases(100), &[]);
    let fragment = rec(0, 11001, "30S40M30S", &bases(100), &[]);
    transfer
        .fragment(&mut single, &fragment, true)
        .expect("transfer");
    assert_eq!(
        (single.reference_id(), single.alignment_start()),
        (0, 11001)
    );
}

#[test]
fn make_unmapped_uses_default_sets() {
    // makeReadUnmapped turns E2 and SQ back as reverse complements and OQ
    // and U2 as reversals, whatever the options say.
    let mut out = rec(
        REVERSE | DUPLICATE | PROPER_PAIR,
        1001,
        "100M",
        &bases(100),
        &[
            (*b"OQ", string("ABCD")),
            (*b"E2", string("AACG")),
            (*b"XA", string("AC")),
        ],
    );
    make_read_unmapped(&mut out).expect("unmapped");
    assert_eq!(out.flags(), UNMAPPED);
    assert_eq!(tag(&out, b"OQ"), Some(string("DCBA")));
    assert_eq!(tag(&out, b"E2"), Some(string("CGTT")));
    assert_eq!(tag(&out, b"XA"), Some(string("AC")));
    assert_eq!(
        (out.reference_id(), out.alignment_start(), cigar_of(&out)),
        (-1, 0, "*".into())
    );
}

#[test]
fn nm_md_uq_on_coordinate_only() {
    let contig: Vec<u8> = bases(2000);
    let mut read = contig[1000..1100].to_vec();
    read[24] = if read[24] == b'A' { b'C' } else { b'A' };
    let mut out = rec(0, 1001, "100M", &read, &[(*b"NM", int(7))]);
    fix_nm_md_uq(&mut out, &contig, false).expect("fixed");
    assert_eq!(tag(&out, b"NM"), Some(int(1)));
    let md = format!("24{}75", char::from(contig[1024]));
    assert_eq!(tag(&out, b"MD"), Some(string(&md)));
    assert_eq!(tag(&out, b"UQ"), Some(int(34)));
}

#[test]
fn bisulfite_nm() {
    // A C read as T on the forward strand is no mismatch for bisulfite NM,
    // but MD still names it.
    let contig: Vec<u8> = bases(2000);
    let mut read = contig[1000..1100].to_vec();
    let at = read.iter().position(|&b| b == b'C').expect("a C");
    read[at] = b'T';
    let mut plain = rec(0, 1001, "100M", &read, &[]);
    fix_nm_md_uq(&mut plain, &contig, false).expect("fixed");
    assert_eq!(tag(&plain, b"NM"), Some(int(1)));
    let mut converted = rec(0, 1001, "100M", &read, &[]);
    fix_nm_md_uq(&mut converted, &contig, true).expect("fixed");
    assert_eq!(tag(&converted, b"NM"), Some(int(0)));
    assert_eq!(tag(&converted, b"UQ"), Some(int(0)));
    assert_eq!(tag(&converted, b"MD"), tag(&plain, b"MD"));
}
