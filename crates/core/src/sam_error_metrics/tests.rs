use std::collections::VecDeque;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::io::Write as _;

use super::calculators::{Calculator, ErrorType, Locus, MateSet, Metric, q_score};
use super::walk::{Aggregate, ErrorSink, SiteIntervals, Total, VcfSkip, WalkSettings};
use crate::error::Result;
use crate::indexed_fasta::testing::{scratch, write_fasta};
use crate::java_random::JavaRandom;
use crate::locus::{
    BaseEntry, Classic, Engine, EntryKind, Piler, Read, Settings as LocusSettings, Setup, Sink,
};
use crate::pass::Accumulator;
use crate::reference::Reference;
use crate::sequence::bases_equal;

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:300\n@SQ\tSN:c2\tLN:300\n";

fn contig_bases() -> Vec<u8> {
    b"ACGTTGCA".iter().copied().cycle().take(300).collect()
}

/// A scratch directory with `ref.fa` (c1 and c2, 300 bases each, or the
/// given c1) and its `.fai` and `.dict`.
fn reference(name: &str, c1: Option<&[u8]>) -> (PathBuf, PathBuf) {
    let dir = scratch(&format!("sam-error-{name}"));
    let bases = contig_bases();
    let c1 = c1.unwrap_or(&bases);
    let fasta = write_fasta(&dir, "ref.fa", &[("c1", c1), ("c2", &bases)], 60, "\n");
    (dir, fasta)
}

fn other(base: u8) -> u8 {
    if base == b'A' { b'C' } else { b'A' }
}

/// The read bases of a record at `pos` (1-based) whose bases match the
/// reference: M from the reference, I and S as `T`.
fn seq_for(pos: usize, cigar: &str) -> Vec<u8> {
    let reference = contig_bases();
    let mut seq = Vec::new();
    let mut at = pos - 1;
    let mut number = 0usize;
    for c in cigar.chars() {
        if let Some(d) = c.to_digit(10) {
            number = number * 10 + d as usize;
            continue;
        }
        match c {
            'M' | '=' | 'X' => {
                seq.extend_from_slice(&reference[at..at + number]);
                at += number;
            }
            'I' | 'S' => seq.extend(std::iter::repeat_n(b'T', number)),
            'D' | 'N' => at += number,
            _ => {}
        }
        number = 0;
    }
    seq
}

/// One SAM line: MAPQ 60, qualities `?` (30) unless given.
fn line(
    name: &str,
    flag: u16,
    (contig, pos): (&str, usize),
    cigar: &str,
    seq: &[u8],
    qual: Option<&str>,
    mate: Option<(&str, usize)>,
) -> String {
    let qual = qual
        .map(str::to_owned)
        .unwrap_or_else(|| "?".repeat(seq.len()));
    let (rnext, pnext) = mate.unwrap_or(("*", 0));
    format!(
        "{name}\t{flag}\t{contig}\t{pos}\t60\t{cigar}\t{rnext}\t{pnext}\t0\t{}\t{qual}",
        String::from_utf8_lossy(seq)
    )
}

/// The records of SAM text, through BAM bytes.
fn records(lines: &[String]) -> (sam::Header, Vec<bam::Record>) {
    let mut text = HEADER.to_owned();
    for l in lines {
        text.push_str(l);
        text.push('\n');
    }
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().expect("header");
    let bufs: Vec<_> = reader
        .record_bufs(&header)
        .collect::<std::io::Result<_>>()
        .expect("records");
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).expect("header");
    for buf in &bufs {
        writer.write_alignment_record(&header, buf).expect("encode");
    }
    let bytes = writer.into_inner().finish().expect("finish");
    let mut reader = bam::io::Reader::new(bytes.as_slice());
    reader.read_header().expect("header");
    let mut out = Vec::new();
    loop {
        let mut record = bam::Record::default();
        if reader.read_record(&mut record).expect("decode") == 0 {
            break;
        }
        out.push(record);
    }
    (header, out)
}

type Entry = (String, i32, EntryKind);

/// Every emitted locus with its entries in accumulation order.
#[derive(Default)]
struct Capture {
    loci: Vec<(usize, i64, Vec<Entry>, bool)>,
}

impl Sink<BaseEntry> for Capture {
    fn locus(
        &mut self,
        contig: usize,
        position: i64,
        entries: &[BaseEntry],
        _reference: &[u8],
        reference_n: bool,
        _counter: i64,
    ) -> Result<()> {
        let entries = entries
            .iter()
            .map(|e| {
                (
                    String::from_utf8_lossy(&e.read.name).into_owned(),
                    e.offset,
                    e.kind,
                )
            })
            .collect();
        self.loci.push((contig, position, entries, reference_n));
        Ok(())
    }
}

fn settings(min_base_quality: i32) -> LocusSettings {
    LocusSettings {
        minimum_mapping_quality: 20,
        setup: Setup::SamError { min_base_quality },
        locus_accumulation_cap: None,
        stop_after: 0,
    }
}

fn drive<S: Sink<BaseEntry>>(
    fasta: &Path,
    lines: &[String],
    sink: S,
    min_base_quality: i32,
) -> Result<S> {
    let (header, records) = records(lines);
    let reference = Reference::open(fasta, &header)?;
    let mut engine = Engine::new(
        Classic,
        sink,
        reference,
        &header,
        None,
        settings(min_base_quality),
    );
    for record in &records {
        engine.accept(record)?;
    }
    Ok(engine.finish()?.sink)
}

fn pile(
    name: &str,
    lines: &[String],
    min_base_quality: i32,
) -> Vec<(usize, i64, Vec<Entry>, bool)> {
    let (_dir, fasta) = reference(name, None);
    drive(&fasta, lines, Capture::default(), min_base_quality)
        .expect("pile")
        .loci
}

fn at(
    loci: &[(usize, i64, Vec<Entry>, bool)],
    contig: usize,
    position: i64,
) -> Vec<(i32, EntryKind)> {
    loci.iter()
        .find(|l| l.0 == contig && l.1 == position)
        .map(|l| l.2.iter().map(|e| (e.1, e.2)).collect())
        .unwrap_or_default()
}

fn simple(pos: usize, name: &str, cigar: &str) -> String {
    line(
        name,
        0,
        ("c1", pos),
        cigar,
        &seq_for(pos, cigar),
        None,
        None,
    )
}

/// The three calculators of `ALL`.
fn totals() -> Vec<Total> {
    [
        ErrorType::Error,
        ErrorType::OverlappingError,
        ErrorType::IndelError,
    ]
    .into_iter()
    .map(|t| Total {
        calculator: t.calculator(),
    })
    .collect()
}

fn walk_settings() -> WalkSettings {
    WalkSettings {
        min_base_quality: 20,
        probability: 1.0,
        max_loci: 0,
    }
}

fn walk(
    name: &str,
    lines: &[String],
    walk: WalkSettings,
    vcf: Option<(&str, bool)>,
) -> Result<ErrorSink<Total>> {
    let (dir, fasta) = reference(name, None);
    let skip = match vcf {
        Some((text, query)) => {
            let path = dir.join("sites.vcf");
            std::fs::write(&path, text).expect("VCF");
            std::fs::write(dir.join("sites.vcf.idx"), b"").expect("index");
            VcfSkip::open(Some(&path), query, &["c1".to_owned(), "c2".to_owned()])?
        }
        None => VcfSkip::None,
    };
    let min = walk.min_base_quality;
    drive(&fasta, lines, ErrorSink::new(totals(), walk, skip), min)
}

fn metrics(sink: &ErrorSink<Total>) -> Vec<Metric> {
    sink.aggregations
        .iter()
        .map(|a| a.calculator.metric(30))
        .collect()
}

fn indel(sink: &ErrorSink<Total>) -> (u64, u64, u64, u64) {
    match &sink.aggregations[2].calculator {
        Calculator::Indel(c) => (c.insertions, c.inserted_bases, c.deletions, c.deleted_bases),
        _ => unreachable!(),
    }
}

const VCF_HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=c1,length=300>\n##contig=<ID=c2,length=300>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

#[test]
fn insertion_entry_at_previous_locus() {
    let loci = pile("ins", &[simple(10, "r1", "5M2I5M")], 20);
    assert_eq!(
        at(&loci, 0, 14),
        [(4, EntryKind::Match), (5, EntryKind::Insertion)]
    );
    assert_eq!(at(&loci, 0, 15), [(7, EntryKind::Match)]);
    assert_eq!(loci.first().map(|l| l.1), Some(10));
    assert_eq!(loci.last().map(|l| l.1), Some(19));
}

#[test]
fn leading_insertion_adds_position_zero() {
    let loci = pile("lead", &[simple(1, "r1", "2I5M")], 20);
    assert_eq!(loci[0].1, 0);
    assert_eq!(loci[0].2, [("r1".to_owned(), 0, EntryKind::Insertion)]);
    assert!(!loci[0].3, "position 0 is no no-call");
    assert_eq!(at(&loci, 0, 1), [(2, EntryKind::Match)]);

    /// The reference base each entry sees.
    struct Seen(Vec<(i64, u8)>);
    impl Aggregate for Seen {
        fn add(&mut self, _: &BaseEntry, locus: &Locus, _: &mut MateSet) -> Result<()> {
            self.0.push((locus.position, locus.reference_base));
            Ok(())
        }
    }
    let (_dir, fasta) = reference("lead-walk", None);
    let sink = drive(
        &fasta,
        &[simple(1, "r1", "2I5M")],
        ErrorSink::new(vec![Seen(Vec::new())], walk_settings(), VcfSkip::None),
        20,
    )
    .expect("walk");
    assert_eq!(sink.aggregations[0].0[0], (0, b'-'));
    assert_eq!(sink.aggregations[0].0[1], (1, b'A'));
    // The insertion counts its two bases.
    let sink = walk(
        "lead-total",
        &[simple(1, "r1", "2I5M")],
        walk_settings(),
        None,
    )
    .expect("walk");
    assert_eq!(metrics(&sink)[0].total_bases(), 7);
}

#[test]
fn deletion_offset_is_base_before() {
    let loci = pile(
        "del",
        &[simple(10, "r1", "5M2D5M"), simple(50, "r2", "3D5M")],
        20,
    );
    assert_eq!(at(&loci, 0, 15), [(4, EntryKind::Deletion)]);
    assert_eq!(at(&loci, 0, 16), [(4, EntryKind::Deletion)]);
    assert_eq!(at(&loci, 0, 17), [(5, EntryKind::Match)]);
    for p in 50..53 {
        assert_eq!(at(&loci, 0, p), [(-1, EntryKind::Deletion)]);
    }
    assert_eq!(at(&loci, 0, 53), [(0, EntryKind::Match)]);
}

#[test]
fn quality_cutoff_in_piler() {
    // Base 2 and the inserted base 5 at Q10, the rest at Q30.
    let seq = seq_for(10, "5M1I4M");
    let qual = "??+??+????";
    let lines = [line("r1", 0, ("c1", 10), "5M1I4M", &seq, Some(qual), None)];
    let loci = pile("cut20", &lines, 20);
    assert!(
        loci.iter().all(|l| l.1 != 12),
        "a locus with no entry is not emitted"
    );
    assert_eq!(at(&loci, 0, 14), [(4, EntryKind::Match)]);
    let loci = pile("cut0", &lines, 0);
    assert_eq!(at(&loci, 0, 12), [(2, EntryKind::Match)]);
    assert_eq!(
        at(&loci, 0, 14),
        [(4, EntryKind::Match), (5, EntryKind::Insertion)]
    );

    // A stored quality of 200 is -56 as a Java byte: under any cutoff but 0.
    let (_, records) = records(&[simple(10, "r1", "2M")]);
    let record = &records[0];
    let read = Arc::new(Read {
        name: b"r1".as_slice().into(),
        name_hash: 0,
        bases: b"AC".as_slice().into(),
        qualities: [200u8, 30].as_slice().into(),
        start: 10,
        end: 11,
        blocks: crate::blocks::alignment_blocks(record).expect("blocks"),
        flags: record.flags(),
        read_group: None,
        original_qualities: None,
        detail: Some(Box::new(crate::locus::read_detail(record).expect("detail"))),
    });
    for (cutoff, kept) in [(20, 1), (0, 2), (-60, 2)] {
        let mut acc = VecDeque::new();
        Classic
            .accumulate(
                &mut acc,
                0,
                &read,
                Setup::SamError {
                    min_base_quality: cutoff,
                },
            )
            .expect("accumulate");
        let entries: usize = acc.iter().map(|l| l.entries.len()).sum();
        assert_eq!(entries, kept, "cutoff {cutoff}");
    }
}

#[test]
fn emission_order() {
    /// Each entry's read name and kind, in the order the walk hands them on.
    struct Order(Vec<(i64, String, EntryKind)>);
    impl Aggregate for Order {
        fn add(&mut self, entry: &BaseEntry, locus: &Locus, _: &mut MateSet) -> Result<()> {
            self.0.push((
                locus.position,
                String::from_utf8_lossy(&entry.read.name).into_owned(),
                entry.kind,
            ));
            Ok(())
        }
    }
    let (_dir, fasta) = reference("order", None);
    let lines = [
        simple(10, "rA", "5M1I5M"),
        simple(11, "rB", "3M2D5M"),
        simple(14, "rC", "5M"),
    ];
    let sink = drive(
        &fasta,
        &lines,
        ErrorSink::new(vec![Order(Vec::new())], walk_settings(), VcfSkip::None),
        20,
    )
    .expect("walk");
    let at14: Vec<(String, EntryKind)> = sink.aggregations[0]
        .0
        .iter()
        .filter(|e| e.0 == 14)
        .map(|e| (e.1.clone(), e.2))
        .collect();
    assert_eq!(
        at14,
        [
            ("rA".to_owned(), EntryKind::Match),
            ("rC".to_owned(), EntryKind::Match),
            ("rB".to_owned(), EntryKind::Deletion),
            ("rA".to_owned(), EntryKind::Insertion),
        ]
    );
}

#[test]
fn deletion_counted_once() {
    let sink = walk("once", &[simple(11, "rB", "3M3D5M")], walk_settings(), None).expect("walk");
    assert_eq!(indel(&sink), (0, 0, 1, 3));
}

#[test]
fn deletion_counted_twice_across_skip() {
    // A site at 15, inside the deletion at 14..16, splits it.
    let vcf = format!("{VCF_HEAD}c1\t15\t.\tT\tA\t50\tPASS\t.\n");
    let sink = walk(
        "twice",
        &[simple(11, "rB", "3M3D5M")],
        walk_settings(),
        Some((&vcf, false)),
    )
    .expect("walk");
    assert_eq!(sink.skipped_loci, 1);
    assert_eq!(indel(&sink), (0, 0, 2, 6));
}

#[test]
fn identical_records_share_deletion() {
    let same = [simple(11, "rB", "3M3D5M"), simple(11, "rB", "3M3D5M")];
    let sink = walk("same", &same, walk_settings(), None).expect("walk");
    assert_eq!(indel(&sink), (0, 0, 1, 3));
    let named = [simple(11, "rB", "3M3D5M"), simple(11, "rC", "3M3D5M")];
    let sink = walk("named", &named, walk_settings(), None).expect("walk");
    assert_eq!(indel(&sink), (0, 0, 2, 6));
}

/// A proper pair on `contig`, both mates `5M` at `pos`, with read 1's and
/// read 2's bases given.
fn pair(name: &str, contig: &str, pos: usize, first: &[u8], second: &[u8]) -> [String; 2] {
    [
        line(name, 99, (contig, pos), "5M", first, None, Some(("=", pos))),
        line(
            name,
            147,
            (contig, pos),
            "5M",
            second,
            None,
            Some(("=", pos)),
        ),
    ]
}

fn overlapping(sink: &ErrorSink<Total>) -> (u64, u64, u64, u64) {
    match &sink.aggregations[1].calculator {
        Calculator::Overlapping(c) => (
            c.overlapping,
            c.reference_only,
            c.reference_and_mate,
            c.three_way,
        ),
        _ => unreachable!(),
    }
}

#[test]
fn overlap_set_ignores_contig() {
    // c1 ends at 100, c2 starts at 100: the set built at c1:100 stays for
    // c2:100, where no mate is found.
    let first = seq_for(96, "5M");
    let second = seq_for(100, "5M");
    let mut lines = pair("p1", "c1", 96, &first, &first).to_vec();
    lines.extend(pair("p2", "c2", 100, &second, &second));
    let sink = walk("h1", &lines, walk_settings(), None).expect("walk");
    assert_eq!(overlapping(&sink).0, 18);
}

#[test]
fn overlap_three_kinds() {
    let reference = seq_for(100, "5M");
    let mut first = reference.clone();
    let mut second = reference.clone();
    // 101: both the same mismatch. 102: read 1 alone. 103: two mismatches.
    first[1] = other(reference[1]);
    second[1] = other(reference[1]);
    first[2] = other(reference[2]);
    first[3] = other(reference[3]);
    second[3] = if other(reference[3]) == b'G' {
        b'T'
    } else {
        b'G'
    };
    first[4] = b'N';
    let sink = walk(
        "three",
        &pair("p", "c1", 100, &first, &second),
        walk_settings(),
        None,
    )
    .expect("walk");
    assert_eq!(overlapping(&sink), (8, 2, 1, 2));
}

#[test]
fn n_reference_is_error() {
    let mut c1 = contig_bases();
    c1[19] = b'N';
    c1[20] = c1[20].to_ascii_lowercase();
    let (_dir, fasta) = reference("nref", Some(&c1));
    let read = [c1[20].to_ascii_uppercase(), c1[20].to_ascii_uppercase()];
    let mut seq = read.to_vec();
    seq[0] = b'A';
    let lines = [line("r1", 0, ("c1", 20), "2M", &seq, None, None)];
    let sink = drive(
        &fasta,
        &lines,
        ErrorSink::new(totals(), walk_settings(), VcfSkip::None),
        20,
    )
    .expect("walk");
    assert_eq!(
        sink.aggregations[0].calculator,
        Calculator::Error(super::calculators::SimpleError {
            bases: 2,
            mismatches: 1
        })
    );
}

#[test]
fn iupac_bases_equal() {
    assert!(bases_equal(b'A', b'a'));
    assert!(!bases_equal(b'A', b'N'));
    assert!(!bases_equal(b'A', b'R'));
    assert!(bases_equal(b'=', b'X'));
    assert!(!bases_equal(b'A', 200));
    assert!(!bases_equal(b'A', b'-'));
}

#[test]
fn q_score_negative_halves() {
    assert_eq!(q_score(3, 0, 30), -5);
    assert_eq!(q_score(2, 0, 30), -3);
    assert_eq!(q_score(1, 0, 30), 0);
    assert_eq!(q_score(0, 0, 30), 30);
    assert_eq!(q_score(0, 7968, 30), 69);
    assert_eq!(q_score(8279, 825_568, 30), 20);
    assert_eq!(q_score(116, 10311, 30), 19);
    assert_eq!(q_score(0, 10311, 30), 70);
}

#[test]
fn random_42_one_draw_per_emitted_locus() {
    let mut random = JavaRandom::new(42);
    let kept = (0..20).filter(|_| random.next_double() <= 0.5).count() as u64;
    let settings = WalkSettings {
        probability: 0.5,
        ..walk_settings()
    };
    let sink = walk("random", &[simple(10, "r1", "20M")], settings, None).expect("walk");
    assert_eq!(sink.total_loci, kept);
    assert_eq!(sink.processed_loci, kept);
    assert_eq!(metrics(&sink)[0].total_bases(), kept);
}

#[test]
fn vcf_filtered_never_skips() {
    let vcf = format!(
        "{VCF_HEAD}c1\t12\t.\tG\tA\t50\tLowQual\t.\nc1\t13\t.\tT\tA\t50\tPASS\t.\nc1\t14\t.\tT\tA\t50\t.\t.\n"
    );
    let sink = walk(
        "filtered",
        &[simple(10, "r1", "10M")],
        walk_settings(),
        Some((&vcf, false)),
    )
    .expect("walk");
    assert_eq!((sink.total_loci, sink.skipped_loci), (10, 2));
    assert_eq!(metrics(&sink)[0].total_bases(), 8);
}

#[test]
fn vcf_unknown_contig_is_before() {
    let vcf = format!("{VCF_HEAD}cZ\t500\t.\tA\tG\t50\tPASS\t.\nc1\t12\t.\tG\tA\t50\tPASS\t.\n");
    let sink = walk(
        "unknown",
        &[simple(10, "r1", "10M")],
        walk_settings(),
        Some((&vcf, false)),
    )
    .expect("walk");
    assert_eq!(sink.skipped_loci, 1);
}

#[test]
fn vcf_end_inclusive() {
    let vcf = format!(
        "{VCF_HEAD}c1\t12\t.\tGTTG\tG\t50\tPASS\t.\nc1\t30\t.\tA\t<DEL>\t50\tPASS\tEND=33\n"
    );
    let lines = [simple(10, "r1", "10M"), simple(28, "r2", "10M")];
    let sink = walk("end", &lines, walk_settings(), Some((&vcf, false))).expect("walk");
    assert_eq!(sink.skipped_loci, 4 + 4);
}

#[test]
fn vcf_query_mode_out_of_order() {
    // c2 before c1: the walk never reaches the c1 record; the query does.
    let vcf = format!("{VCF_HEAD}c2\t105\t.\tA\tG\t50\tPASS\t.\nc1\t12\t.\tG\tA\t50\tPASS\t.\n");
    let lines = [
        simple(10, "r1", "10M"),
        line(
            "r2",
            0,
            ("c2", 100),
            "10M",
            &seq_for(100, "10M"),
            None,
            None,
        ),
    ];
    let sink = walk("walkmode", &lines, walk_settings(), Some((&vcf, false))).expect("walk");
    assert_eq!(sink.skipped_loci, 1);
    let sink = walk("querymode", &lines, walk_settings(), Some((&vcf, true))).expect("walk");
    assert_eq!(sink.skipped_loci, 2);
}

#[test]
fn vcf_without_index_refused() {
    let dir = scratch("sam-error-noindex");
    let path = dir.join("sites.vcf");
    std::fs::write(&path, VCF_HEAD).expect("VCF");
    for query in [false, true] {
        let error = VcfSkip::open(Some(&path), query, &["c1".to_owned()])
            .err()
            .expect("refused")
            .to_string();
        assert!(
            error.contains(
                "An index is required, but none found with file ending .idx, for input source: file://"
            ),
            "{error}"
        );
    }
    // A gzip name without its .tbi gets the same text.
    let gz = dir.join("sites.vcf.gz");
    std::fs::write(&gz, b"").expect("gz");
    let error = VcfSkip::open(Some(&gz), false, &[])
        .err()
        .expect("refused")
        .to_string();
    assert!(error.contains("file ending .idx"), "{error}");
}

#[test]
fn no_qualities_fails() {
    let seq = seq_for(10, "5M");
    let lines = [line("r1", 0, ("c1", 10), "5M", &seq, Some("*"), None)];
    for min in [20, 0] {
        let settings = WalkSettings {
            min_base_quality: min,
            ..walk_settings()
        };
        let error = walk("noqual", &lines, settings, None)
            .err()
            .expect("fails")
            .to_string();
        assert!(
            error.contains("ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"),
            "{error}"
        );
    }
}

#[test]
fn max_loci_stops() {
    let settings = WalkSettings {
        max_loci: 3,
        ..walk_settings()
    };
    let lines = [simple(10, "r1", "10M"), simple(40, "r2", "10M")];
    let sink = walk("maxloci", &lines, settings, None).expect("walk");
    assert_eq!(sink.processed_loci, 3);
    assert_eq!(metrics(&sink)[0].total_bases(), 3);
}

#[test]
fn indel_q_score_is_zero_and_error_bases_add_up() {
    let lines = [simple(10, "r1", "5M2I3D5M")];
    let sink = walk("indelq", &lines, walk_settings(), None).expect("walk");
    match &metrics(&sink)[2] {
        Metric::Indel {
            insertions,
            inserted_bases,
            deletions,
            deleted_bases,
            error_bases,
            q_score,
            total_bases,
            ..
        } => {
            assert_eq!(
                (*insertions, *inserted_bases, *deletions, *deleted_bases),
                (1, 2, 1, 3)
            );
            assert_eq!((*error_bases, *q_score, *total_bases), (5, 0, 12));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn deletion_insertion_deletion_drops_the_second() {
    // 10M1D2I3D20M: the second deletion starts at the locus after the
    // first, so the record is still in the map there.
    let sink = walk(
        "did",
        &[simple(10, "r1", "10M1D2I3D20M")],
        walk_settings(),
        None,
    )
    .expect("walk");
    assert_eq!(indel(&sink), (1, 2, 1, 1));
}

#[test]
fn filters_of_the_iterator() {
    // Duplicate, secondary, supplementary and MAPQ 19 are dropped; QC-fail
    // stays (non-PF reads are kept).
    let seq = seq_for(10, "5M");
    let mapq = |name: &str, q: u8| {
        line(name, 0, ("c1", 10), "5M", &seq, None, None).replacen("\t60\t", &format!("\t{q}\t"), 1)
    };
    let lines = [
        line("dup", 0x400, ("c1", 10), "5M", &seq, None, None),
        line("sec", 0x100, ("c1", 10), "5M", &seq, None, None),
        line("sup", 0x800, ("c1", 10), "5M", &seq, None, None),
        line("qc", 0x200, ("c1", 10), "5M", &seq, None, None),
        mapq("q19", 19),
        mapq("q20", 20),
    ];
    let loci = pile("flags", &lines, 20);
    let names: Vec<&str> = loci[0].2.iter().map(|e| e.0.as_str()).collect();
    assert_eq!(names, ["qc", "q20"]);
}

fn query_intervals(name: &str, records: &str, cap: usize) -> Result<SiteIntervals> {
    let dir = scratch(name);
    let path = dir.join("sites.vcf");
    std::fs::write(&path, format!("{VCF_HEAD}{records}")).expect("VCF");
    let reader =
        crate::vcf::SiteReader::open(&path, crate::vcf::MAX_LINE_BYTES, u64::MAX, u64::MAX)?;
    let index = [("c1".to_owned(), 0), ("c2".to_owned(), 1)]
        .into_iter()
        .collect();
    SiteIntervals::load_capped(reader, &index, 2, cap)
}

#[test]
fn vcf_query_merges_overlapping_records_under_the_cap() {
    // 40 records over c1 10..=50, out of order, a filtered one at 100 and
    // two disjoint on c2: three runs, under half of a cap of 8 held.
    let mut records = String::new();
    for pos in (10..50).rev() {
        records.push_str(&format!("c1\t{pos}\t.\tAC\tA\t50\tPASS\t.\n"));
    }
    records.push_str("c1\t100\t.\tA\tG\t50\tLowQual\t.\n");
    records.push_str("c2\t5\t.\tA\tG\t50\tPASS\t.\nc2\t7\t.\tA\tG\t50\t.\t.\n");
    let intervals = query_intervals("sam-error-merge", &records, 8).expect("load");
    let covered: Vec<i64> = (0..120).filter(|&p| intervals.overlaps(0, p)).collect();
    assert_eq!(covered, (10..=50).collect::<Vec<_>>());
    let covered: Vec<i64> = (0..20).filter(|&p| intervals.overlaps(1, p)).collect();
    assert_eq!(covered, vec![5, 7]);
}

#[test]
fn vcf_query_refuses_more_disjoint_intervals_than_the_cap() {
    let records: String = (0..10)
        .map(|i| format!("c1\t{}\t.\tA\tG\t50\tPASS\t.\n", 10 + 3 * i))
        .collect();
    let error = query_intervals("sam-error-cap", &records, 8)
        .err()
        .expect("over the cap")
        .to_string();
    assert!(error.contains("more than 4 disjoint"), "{error}");
    assert!(error.contains("INTERVAL_ITERATOR=false"), "{error}");
}
