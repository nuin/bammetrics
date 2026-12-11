use std::collections::VecDeque;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::io::Write as _;

use super::calculators::{Calculator, ErrorType, Locus, MateSet, Metric, q_score};
use super::stratify::Context;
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
    drive(
        &fasta,
        lines,
        ErrorSink::new(totals(), walk, skip, Context::default()),
        min,
    )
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
        fn add(
            &mut self,
            _: &BaseEntry,
            locus: &Locus,
            _: &mut MateSet,
            _: &Context,
        ) -> Result<()> {
            self.0.push((locus.position, locus.reference_base));
            Ok(())
        }
    }
    let (_dir, fasta) = reference("lead-walk", None);
    let sink = drive(
        &fasta,
        &[simple(1, "r1", "2I5M")],
        ErrorSink::new(
            vec![Seen(Vec::new())],
            walk_settings(),
            VcfSkip::None,
            Context::default(),
        ),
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
        fn add(
            &mut self,
            entry: &BaseEntry,
            locus: &Locus,
            _: &mut MateSet,
            _: &Context,
        ) -> Result<()> {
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
        ErrorSink::new(
            vec![Order(Vec::new())],
            walk_settings(),
            VcfSkip::None,
            Context::default(),
        ),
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
        ErrorSink::new(totals(), walk_settings(), VcfSkip::None, Context::default()),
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
        let expected = if query {
            "Cannot invoke \"htsjdk.variant.vcf.VCFFileReader.close()\" because \"this.vcfFileReader\" is null"
        } else {
            "An index is required, but none found with file ending .idx, for input source: file://"
        };
        assert!(error.contains(expected), "{error}");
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

// Wave W32 task 3: stratifiers, directives, options and files.

mod stratifiers {
    use super::*;
    use crate::metric::MetricRow;
    use crate::registry::Invocation;
    use crate::sam_error_metrics::calculators::ErrorType;
    use crate::sam_error_metrics::directive::{DEFAULTS, parse, parse_all};
    use crate::sam_error_metrics::options::Options;
    use crate::sam_error_metrics::stratify::{Fold, Key, Stratified, Stratifier};
    use crate::sam_error_metrics::{ErrorRow, IndelRow, OverlappingRow, TOOL, file};

    /// The key text of every entry an aggregation sees: `null`, or the
    /// error.
    struct Keys {
        fold: Fold,
        seen: Vec<(i64, i32, EntryKind, String)>,
    }

    impl Aggregate for Keys {
        fn add(
            &mut self,
            entry: &BaseEntry,
            locus: &Locus,
            _: &mut MateSet,
            cx: &Context,
        ) -> Result<()> {
            let text = match self.fold.key(entry, locus, cx) {
                Ok(Some(key)) => key.to_string(),
                Ok(None) => "null".to_owned(),
                Err(error) => error.to_string(),
            };
            self.seen
                .push((locus.position, entry.offset, entry.kind, text));
            Ok(())
        }
    }

    fn keys(
        name: &str,
        c1: Option<&[u8]>,
        lines: &[String],
        stratifiers: &[Stratifier],
    ) -> Vec<(i64, i32, EntryKind, String)> {
        let (_dir, fasta) = reference(name, c1);
        let aggregation = Keys {
            fold: Fold(stratifiers.to_vec()),
            seen: Vec::new(),
        };
        let mut sink = drive(
            &fasta,
            lines,
            ErrorSink::new(
                vec![aggregation],
                walk_settings(),
                VcfSkip::None,
                Context::default(),
            ),
            20,
        )
        .expect("walk");
        sink.aggregations.remove(0).seen
    }

    fn texts(seen: &[(i64, i32, EntryKind, String)]) -> Vec<&str> {
        seen.iter().map(|s| s.3.as_str()).collect()
    }

    fn read(name: &str, flag: u16, pos: usize, cigar: &str, qual: Option<&str>) -> String {
        line(
            name,
            flag,
            ("c1", pos),
            cigar,
            &seq_for(pos, cigar),
            qual,
            None,
        )
    }

    #[test]
    fn cycle_reverse_strand() {
        let forward = keys(
            "cyc-f",
            None,
            &[read("f", 0, 10, "10M", None)],
            &[Stratifier::Cycle],
        );
        assert_eq!(
            texts(&forward),
            ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10"]
        );
        let reverse = keys(
            "cyc-r",
            None,
            &[read("r", 16, 10, "10M", None)],
            &[Stratifier::Cycle],
        );
        assert_eq!(
            texts(&reverse),
            ["10", "9", "8", "7", "6", "5", "4", "3", "2", "1"]
        );
    }

    #[test]
    fn cycle_of_deletion_offset() {
        let forward = keys(
            "cyc-df",
            None,
            &[read("f", 0, 50, "3D5M", None)],
            &[Stratifier::Cycle],
        );
        // The walk counts a deletion once per record: the first deleted
        // locus only.
        assert_eq!(texts(&forward), ["0", "1", "2", "3", "4", "5"]);
        assert_eq!(forward[0].2, EntryKind::Deletion);
        let reverse = keys(
            "cyc-dr",
            None,
            &[read("r", 16, 50, "3D5M", None)],
            &[Stratifier::Cycle],
        );
        assert_eq!(texts(&reverse), ["6", "5", "4", "3", "2", "1"]);
    }

    #[test]
    fn base_quality_of_deletion_is_base_before() {
        // Qualities 32 to 41: the deletion after offset 4 reads 36.
        let seen = keys(
            "bq-del",
            None,
            &[read("r", 0, 10, "5M2D5M", Some("ABCDEFGHIJ"))],
            &[Stratifier::BaseQuality],
        );
        let deletions: Vec<&str> = seen
            .iter()
            .filter(|s| s.2 == EntryKind::Deletion)
            .map(|s| s.3.as_str())
            .collect();
        assert_eq!(deletions, ["36"]);
        assert_eq!(texts(&seen)[..5], ["32", "33", "34", "35", "36"]);
    }

    #[test]
    fn base_quality_leading_deletion_fails() {
        let (_dir, fasta) = reference("bq-lead", None);
        let aggregation = Stratified::new(ErrorType::Error, Fold(vec![Stratifier::BaseQuality]));
        let error = drive(
            &fasta,
            &[read("r", 0, 50, "3D5M", None)],
            ErrorSink::new(
                vec![aggregation],
                walk_settings(),
                VcfSkip::None,
                Context::default(),
            ),
            20,
        )
        .map(|_| ())
        .expect_err("a leading deletion fails BASE_QUALITY");
        assert!(
            error
                .to_string()
                .contains("ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 5"),
            "{error}"
        );
    }

    #[test]
    fn reference_base_upper_cased_and_complemented() {
        let mut c1: Vec<u8> = contig_bases().to_ascii_lowercase();
        c1[4] = b'r';
        let forward = keys(
            "ref-f",
            Some(&c1),
            &[read("f", 0, 1, "6M", None)],
            &[Stratifier::ReferenceBase],
        );
        // acgttg: upper-cased.
        assert_eq!(texts(&forward), ["A", "C", "G", "T", "R", "G"]);
        let reverse = keys(
            "ref-r",
            Some(&c1),
            &[read("r", 16, 1, "6M", None)],
            &[Stratifier::ReferenceBase],
        );
        // Complemented, then upper-cased; `r` is no ACGT base.
        assert_eq!(texts(&reverse), ["T", "G", "C", "A", "R", "C"]);
    }

    #[test]
    fn reference_base_null_on_no_call() {
        let mut c1 = contig_bases();
        c1[19] = b'N';
        c1[20] = b'n';
        let seen = keys(
            "ref-n",
            Some(&c1),
            &[read("r", 0, 19, "4M", None)],
            &[Stratifier::ReferenceBase],
        );
        assert_eq!(texts(&seen), ["G", "null", "null", "G"]);
    }

    #[test]
    fn reference_base_dash_at_zero() {
        for flag in [0, 16] {
            let seen = keys(
                &format!("ref-dash-{flag}"),
                None,
                &[read("r", flag, 1, "2I5M", None)],
                &[Stratifier::ReferenceBase],
            );
            assert_eq!(seen[0].0, 0);
            assert_eq!(seen[0].2, EntryKind::Insertion);
            assert_eq!(seen[0].3, "-");
        }
    }

    #[test]
    fn read_ordinality_null_unpaired() {
        let seen = keys(
            "ord",
            None,
            &[
                read("u", 0, 10, "1M", None),
                read("a", 73, 20, "1M", None),
                read("b", 137, 30, "1M", None),
            ],
            &[Stratifier::ReadOrdinality],
        );
        assert_eq!(texts(&seen), ["null", "FIRST", "SECOND"]);
    }

    #[test]
    fn fold_key_text_and_order() {
        let fold = Fold(vec![Stratifier::ReadOrdinality, Stratifier::Cycle]);
        assert_eq!(fold.suffix(), "read_ordinality_and_cycle");
        assert_eq!(
            Fold(vec![
                Stratifier::ReadOrdinality,
                Stratifier::Cycle,
                Stratifier::BaseQuality
            ])
            .suffix(),
            "read_ordinality_and_cycle_and_base_quality"
        );
        assert_eq!(Fold(Vec::new()).suffix(), "all");
        let seen = keys(
            "fold",
            None,
            &[
                read("u", 0, 10, "2M", Some("AB")),
                read("a", 73, 20, "2M", Some("AB")),
                read("b", 153, 30, "2M", Some("AB")),
            ],
            &[
                Stratifier::ReadOrdinality,
                Stratifier::Cycle,
                Stratifier::BaseQuality,
            ],
        );
        assert_eq!(
            texts(&seen),
            [
                "null",
                "null",
                "FIRST,1,32",
                "FIRST,2,33",
                "SECOND,2,32",
                "SECOND,1,33"
            ]
        );
        let pair = |o: u8, c: i32| Key::Pair(Box::new(ordinality(o)), Box::new(Key::Int(c)));
        let mut keys = [pair(1, 1), pair(0, 10), pair(0, 2)];
        keys.sort();
        let printed: Vec<String> = keys.iter().map(ToString::to_string).collect();
        assert_eq!(printed, ["FIRST,2", "FIRST,10", "SECOND,1"]);
    }

    fn ordinality(ordinal: u8) -> Key {
        Key::Enum {
            ordinal,
            name: ["FIRST", "SECOND"][usize::from(ordinal)],
        }
    }

    fn sorted_texts(mut keys: Vec<Key>) -> Vec<String> {
        keys.reverse();
        keys.sort();
        keys.iter().map(ToString::to_string).collect()
    }

    /// Orders Picard 3.5.0 printed in probe `w32` on the foundation corpus.
    #[test]
    fn key_order_pins_probe() {
        let cycles = sorted_texts((1..=100).rev().map(Key::Int).collect());
        let expected: Vec<String> = (1..=100).map(|c| c.to_string()).collect();
        assert_eq!(cycles, expected);

        let pairs = sorted_texts(
            (1..=100)
                .flat_map(|c| {
                    [0u8, 1].map(|o| Key::Pair(Box::new(ordinality(o)), Box::new(Key::Int(c))))
                })
                .collect(),
        );
        assert_eq!(pairs[0], "FIRST,1");
        assert_eq!(pairs[1], "FIRST,2");
        assert_eq!(pairs[99], "FIRST,100");
        assert_eq!(pairs[100], "SECOND,1");
        assert_eq!(pairs[199], "SECOND,100");

        let bases = sorted_texts(b"TNGCA-".iter().map(|&b| Key::Char(u16::from(b))).collect());
        assert_eq!(bases, ["-", "A", "C", "G", "N", "T"]);

        let qualities = [
            41, 2, 40, 4, 39, 5, 38, 8, 37, 9, 36, 10, 35, 11, 34, 12, 33, 13, 32, 14, 31, 15, 30,
            16, 29, 17, 28, 25, 27, 26,
        ];
        let printed = sorted_texts(qualities.iter().map(|&q| Key::Byte(q)).collect());
        assert_eq!(
            printed.join(" "),
            "2 4 5 8 9 10 11 12 13 14 15 16 17 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41"
        );
        // A Byte is signed: a quality byte of 200 is -56, first.
        let signed = sorted_texts(vec![Key::Byte(5), Key::Byte(200u8 as i8), Key::Byte(0)]);
        assert_eq!(signed, ["-56", "0", "5"]);
        assert_eq!(ordinality(0).to_string(), "FIRST");
        assert_eq!(Key::Str("all").to_string(), "all");
    }

    #[test]
    fn directive_errors() {
        let message = |text: &str| parse(text).expect_err("error").to_string();
        assert!(
            message("ERROR:FOO").contains(
                "java.lang.IllegalArgumentException: No enum constant \
                 picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.FOO"
            ),
            "{}",
            message("ERROR:FOO")
        );
        // Stratifiers are looked up before the head.
        assert!(message("BAD:BAR").ends_with("Stratifier.BAR"));
        assert!(
            message("BAD").ends_with("No enum constant picard.sam.SamErrorMetric.ErrorType.BAD")
        );
        assert!(message(":").ends_with("Found no directives at all. Cannot process."));
        let many = format!("ERROR{}", ":CYCLE".repeat(33));
        assert!(message(&many).ends_with(
            "Cannot parse more than the number of different stratifiers plus one (33) terms in \
             a single directive. (What are you trying to do?)"
        ));
        let at_limit = format!("ERROR{}", ":CYCLE".repeat(32));
        assert_eq!(parse(&at_limit).expect("33 terms").fold.0.len(), 32);
        assert!(message("ERROR:GC_CONTENT").ends_with("stratifier GC_CONTENT arrives in wave W33"));
        // Terms are trimmed; a leading separator is dropped.
        let d = parse(" ERROR : READ_ORDINALITY :CYCLE").expect("trimmed");
        assert_eq!(d.suffix(), "error_by_read_ordinality_and_cycle");
        assert_eq!(
            parse(":INDEL_ERROR").expect("leading").suffix(),
            "indel_error_by_all"
        );

        // `ERROR_METRICS=ERROR` without `null`: the 26 defaults parse, so
        // the 27th directive is the duplicated suffix.
        let mut list: Vec<&str> = DEFAULTS.to_vec();
        list.push("ERROR");
        let error = parse_all(&list).expect_err("duplicate").to_string();
        assert_eq!(
            error,
            "java.lang.IllegalArgumentException: Duplicated suffix (error_by_all) found in \
             aggregator class picard.sam.SamErrorMetric.BaseErrorAggregation."
        );
        // The defaults alone parse and then fail on a W33 stratifier.
        let error = parse_all(&DEFAULTS).expect_err("W33").to_string();
        assert!(
            error.ends_with("stratifier GC_CONTENT arrives in wave W33"),
            "{error}"
        );
    }

    fn invocation(extra: &[&str]) -> Result<Invocation> {
        let mut args: Vec<String> = ["I=in.bam", "O=out/x", "R=ref.fa"]
            .iter()
            .map(|s| (*s).to_owned())
            .collect();
        args.extend(extra.iter().map(|s| (*s).to_owned()));
        TOOL.parse(&args)
    }

    fn option_error(extra: &[&str]) -> String {
        Options::from_invocation(&invocation(extra).expect("parse"))
            .expect_err("refused")
            .to_string()
    }

    #[test]
    fn validation_messages() {
        let error = option_error(&[
            "ERROR_VALUE=ERROR",
            "STRATIFIER_VALUE=CYCLE",
            "MIN_MAPPING_Q=-1",
            "MIN_BASE_Q=-2",
            "PRIOR_Q=-3",
            "MAX_LOCI=-4",
            "LONG_HOMOPOLYMER=-5",
            "PROBABILITY=1.5",
        ]);
        let expected = [
            "ERROR_VALUE is a fake argument that is only there to show what are the different \
             Error aggregation options. Please use it within the ERROR_METRICS argument.",
            "STRATIFIER_VALUE is a fake argument that is only there to show what are the \
             different Stratification options. Please use it within the STRATIFIER_VALUE \
             argument.",
            "MIN_MAPPING_Q must be non-negative. found value: -1",
            "MIN_BASE_Q must be non-negative. found value: -2",
            "PRIOR_Q must be 2 or more. found value: -3",
            "MAX_LOCI must be non-negative. found value: -4",
            "LONG_HOMOPOLYMER must be non-negative. found value: -5",
            "PROBABILITY must be between 0 and 1. found value: 1.5",
        ];
        for line in expected {
            assert!(error.contains(line), "{line} missing from {error}");
        }
        let positions: Vec<usize> = expected
            .iter()
            .map(|l| error.find(l).expect("in"))
            .collect();
        assert!(positions.windows(2).all(|w| w[0] < w[1]), "Picard's order");
        // Defaults pass; directive parsing comes after the messages.
        let opts = Options::from_invocation(
            &invocation(&["ERROR_METRICS=null", "ERROR_METRICS=ERROR:CYCLE"]).expect("parse"),
        )
        .expect("options");
        assert_eq!(opts.settings.min_mapping_quality, 20);
        assert_eq!(opts.settings.prior_q, 30);
        assert_eq!(opts.directives.len(), 1);
        let error = option_error(&["MIN_BASE_Q=-1", "ERROR_METRICS=ERROR:FOO"]);
        assert!(error.contains("MIN_BASE_Q must be non-negative"), "{error}");
        // `PROBABILITY=0` and `1` are allowed, `-0.25` is not.
        assert!(option_error(&["PROBABILITY=-0.25"]).contains("found value: -0.25"));
    }

    #[test]
    fn prior_q_over_100() {
        assert!(
            option_error(&["PRIOR_Q=101"])
                .contains("PRIOR_Q must be 100 or less. found value: 101")
        );
        let opts = Options::from_invocation(
            &invocation(&["PRIOR_Q=100", "ERROR_METRICS=null", "ERROR_METRICS=ERROR"])
                .expect("parse"),
        )
        .expect("100 is allowed");
        assert_eq!(opts.settings.prior_q, 100);
    }

    #[test]
    fn file_extension_refused() {
        assert!(
            option_error(&["FILE_EXTENSION=txt"]).contains("FILE_EXTENSION arrives in wave W33")
        );
        assert!(option_error(&["EXT=.x"]).contains("FILE_EXTENSION arrives in wave W33"));
        Options::from_invocation(
            &invocation(&[
                "FILE_EXTENSION=",
                "ERROR_METRICS=null",
                "ERROR_METRICS=ERROR",
            ])
            .expect("parse"),
        )
        .expect("empty extension");
    }

    fn written(output: &crate::metric::MetricsOutput) -> String {
        let mut text = Vec::new();
        output
            .write(
                vec!["cmd".to_owned(), "Started on: then".to_owned()],
                &mut text,
            )
            .expect("write");
        String::from_utf8(text).expect("UTF-8")
    }

    #[test]
    fn empty_file_shape() {
        for error in [
            ErrorType::Error,
            ErrorType::OverlappingError,
            ErrorType::IndelError,
        ] {
            let aggregation = Stratified::new(error, Fold(Vec::new()));
            assert_eq!(
                written(&file(&aggregation, 30)),
                "## htsjdk.samtools.metrics.StringHeader\n# cmd\n\
                 ## htsjdk.samtools.metrics.StringHeader\n# Started on: then\n\n\n\n"
            );
        }
    }

    #[test]
    fn zero_total_dropped_for_error_only() {
        for error in [
            ErrorType::Error,
            ErrorType::OverlappingError,
            ErrorType::IndelError,
        ] {
            let mut aggregation = Stratified::new(error, Fold(vec![Stratifier::BaseQuality]));
            aggregation.strata.insert(Key::Byte(2), error.calculator());
            let output = file(&aggregation, 30);
            let expected = usize::from(error != ErrorType::Error);
            assert_eq!(output.rows.len(), expected, "{error:?}");
        }
        // The kept rows: Q 30 over zero bases, COVARIATE the key.
        let mut overlapping = Stratified::new(
            ErrorType::OverlappingError,
            Fold(vec![Stratifier::BaseQuality]),
        );
        overlapping
            .strata
            .insert(Key::Byte(2), ErrorType::OverlappingError.calculator());
        assert!(written(&file(&overlapping, 30)).contains("\n0\t0\t30\t0\t30\t0\t30\t2\t0\n"));
        let mut indel = Stratified::new(ErrorType::IndelError, Fold(Vec::new()));
        indel
            .strata
            .insert(Key::Str("all"), ErrorType::IndelError.calculator());
        assert!(written(&file(&indel, 30)).contains("\n0\t0\t30\t0\t0\t30\t0\t0\tall\t0\n"));
        assert_eq!(ErrorRow::COLUMNS.len(), 4);
        assert_eq!(OverlappingRow::COLUMNS.len(), 9);
        assert_eq!(IndelRow::COLUMNS.len(), 10);
    }

    /// A coordinate-sorted BAM of SAM `lines` in a scratch directory with
    /// the test reference.
    fn bam_on_disk(name: &str, lines: &[String]) -> (PathBuf, PathBuf, PathBuf) {
        let (dir, fasta) = reference(name, None);
        let mut text = HEADER.to_owned();
        for l in lines {
            text.push_str(l);
            text.push('\n');
        }
        let mut reader = sam::io::Reader::new(text.as_bytes());
        let header = reader.read_header().expect("header");
        let path = dir.join("in.bam");
        let mut writer = bam::io::Writer::new(std::fs::File::create(&path).expect("BAM"));
        writer.write_header(&header).expect("header");
        for record in reader.record_bufs(&header) {
            writer
                .write_alignment_record(&header, &record.expect("record"))
                .expect("encode");
        }
        writer.try_finish().expect("finish");
        (dir, fasta, path)
    }

    fn run(dir: &Path, fasta: &Path, bam: &Path, directives: &[&str]) -> Result<u8> {
        let mut args = vec![
            format!("I={}", bam.display()),
            format!("R={}", fasta.display()),
            format!("O={}", dir.join("x").display()),
            "ERROR_METRICS=null".to_owned(),
        ];
        args.extend(directives.iter().map(|d| format!("ERROR_METRICS={d}")));
        TOOL.run_cli(&args)
    }

    #[test]
    fn no_file_after_failure() {
        let (dir, fasta, bam) = bam_on_disk(
            "no-file",
            &[
                read("a", 0, 10, "10M", None),
                read("r", 0, 50, "3D5M", None),
            ],
        );
        let error = run(&dir, &fasta, &bam, &["ERROR", "ERROR:BASE_QUALITY"]).expect_err("fails");
        assert!(
            error.to_string().contains("Index -1 out of bounds"),
            "{error}"
        );
        assert!(!dir.join("x.error_by_all").exists());
        assert!(!dir.join("x.error_by_base_quality").exists());
        // Readability fails before the read: a missing VCF.
        let missing = dir.join("none.vcf");
        let mut args = vec![
            format!("I={}", bam.display()),
            format!("R={}", fasta.display()),
            format!("O={}", dir.join("y").display()),
            format!("VCF={}", missing.display()),
            "ERROR_METRICS=null".to_owned(),
            "ERROR_METRICS=ERROR".to_owned(),
        ];
        let error = TOOL.run_cli(&args).expect_err("missing VCF").to_string();
        assert!(
            error.contains("Cannot read non-existent file: file://"),
            "{error}"
        );
        args.truncate(3);
        args.push("ERROR_METRICS=ERROR:READ_BASE".to_owned());
        let error = TOOL.run_cli(&args).expect_err("W33").to_string();
        assert!(error.contains("arrives in wave W33"), "{error}");
        assert!(!dir.join("y.error_by_all").exists());
    }

    /// The 18 directives of wave W32.
    const W32: [&str; 18] = [
        "ERROR",
        "ERROR:READ_ORDINALITY",
        "ERROR:CYCLE",
        "ERROR:BASE_QUALITY",
        "ERROR:REFERENCE_BASE",
        "ERROR:READ_ORDINALITY:CYCLE",
        "OVERLAPPING_ERROR",
        "OVERLAPPING_ERROR:READ_ORDINALITY",
        "OVERLAPPING_ERROR:CYCLE",
        "OVERLAPPING_ERROR:BASE_QUALITY",
        "OVERLAPPING_ERROR:REFERENCE_BASE",
        "OVERLAPPING_ERROR:READ_ORDINALITY:CYCLE",
        "INDEL_ERROR",
        "INDEL_ERROR:READ_ORDINALITY",
        "INDEL_ERROR:CYCLE",
        "INDEL_ERROR:BASE_QUALITY",
        "INDEL_ERROR:REFERENCE_BASE",
        "INDEL_ERROR:READ_ORDINALITY:CYCLE",
    ];

    #[test]
    fn eighteen_file_names() {
        let (dir, fasta, bam) = bam_on_disk(
            "eighteen",
            &[
                read("a", 73, 10, "5M1I4M", None),
                read("b", 0, 30, "3M2D5M", None),
            ],
        );
        assert_eq!(run(&dir, &fasta, &bam, &W32).expect("run"), 0);
        let suffixes = [
            "error_by_all",
            "error_by_read_ordinality",
            "error_by_cycle",
            "error_by_base_quality",
            "error_by_ref_base",
            "error_by_read_ordinality_and_cycle",
            "overlapping_error_by_all",
            "overlapping_error_by_read_ordinality",
            "overlapping_error_by_cycle",
            "overlapping_error_by_base_quality",
            "overlapping_error_by_ref_base",
            "overlapping_error_by_read_ordinality_and_cycle",
            "indel_error_by_all",
            "indel_error_by_read_ordinality",
            "indel_error_by_cycle",
            "indel_error_by_base_quality",
            "indel_error_by_ref_base",
            "indel_error_by_read_ordinality_and_cycle",
        ];
        for suffix in suffixes {
            let path = dir.join(format!("x.{suffix}"));
            let text = std::fs::read_to_string(&path).expect(suffix);
            assert!(
                text.starts_with(
                    "## htsjdk.samtools.metrics.StringHeader\n# CollectSamErrorMetrics"
                )
            );
        }
        let all = std::fs::read_to_string(dir.join("x.indel_error_by_all")).expect("indel");
        // One insertion of 1 base, one deletion of 2 bases, 19 bases.
        assert!(all.contains("\n1\t1\t"), "{all}");
        let read_ordinality =
            std::fs::read_to_string(dir.join("x.error_by_read_ordinality")).expect("ordinality");
        assert!(
            read_ordinality.contains("\tFIRST\t10\n"),
            "{read_ordinality}"
        );
        assert!(!read_ordinality.contains("SECOND"));
    }
}

/// Wave W33: the record values `ReadDetail` keeps and the six stratifiers
/// that read them.
mod read_state {
    use super::*;
    use crate::locus::{ReadDetail, TagInt, read_detail};
    use crate::sam_error_metrics::stratify::{Fold, Key, Stratified, Stratifier};

    const HEADER_RG: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:300\n@SQ\tSN:c2\tLN:300\n\
                             @RG\tID:rgA\n@RG\tID:rgB\n";

    /// A SAM line with every field given: MAPQ, mate, TLEN and the tags
    /// (tab-separated, may be empty). The bases match the reference.
    #[allow(clippy::too_many_arguments)]
    fn full(
        name: &str,
        flag: u16,
        pos: usize,
        mapq: u8,
        cigar: &str,
        mate: (&str, usize),
        tlen: i64,
        tags: &str,
    ) -> String {
        let seq = seq_for(pos, cigar);
        let mut text = format!(
            "{name}\t{flag}\tc1\t{pos}\t{mapq}\t{cigar}\t{}\t{}\t{tlen}\t{}\t{}",
            mate.0,
            mate.1,
            String::from_utf8_lossy(&seq),
            "?".repeat(seq.len())
        );
        if !tags.is_empty() {
            text.push('\t');
            text.push_str(tags);
        }
        text
    }

    fn tagged(name: &str, flag: u16, pos: usize, cigar: &str, tags: &str) -> String {
        full(name, flag, pos, 60, cigar, ("*", 0), 0, tags)
    }

    /// The records of SAM text under `header`, through BAM bytes.
    fn records_in(header: &str, lines: &[String]) -> (sam::Header, Vec<bam::Record>) {
        let mut text = header.to_owned();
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

    fn context(header: &sam::Header) -> Context {
        Context {
            read_groups: header
                .read_groups()
                .keys()
                .map(|id| id.to_vec().into_boxed_slice())
                .collect(),
            ..Context::default()
        }
    }

    /// A sink that keeps the key text (or the error) of every entry.
    struct Keys {
        fold: Fold,
        seen: Vec<(i64, i32, EntryKind, String)>,
    }

    impl Aggregate for Keys {
        fn add(
            &mut self,
            entry: &BaseEntry,
            locus: &Locus,
            _: &mut MateSet,
            cx: &Context,
        ) -> Result<()> {
            let text = match self.fold.key(entry, locus, cx) {
                Ok(Some(key)) => key.to_string(),
                Ok(None) => "null".to_owned(),
                Err(error) => error.to_string(),
            };
            self.seen
                .push((locus.position, entry.offset, entry.kind, text));
            Ok(())
        }
    }

    fn walk_in<A: Aggregate>(name: &str, lines: &[String], aggregations: Vec<A>) -> Result<Vec<A>> {
        let (_dir, fasta) = reference(name, None);
        let (header, records) = records_in(HEADER_RG, lines);
        let reference = Reference::open(&fasta, &header)?;
        let sink = ErrorSink::new(
            aggregations,
            walk_settings(),
            VcfSkip::None,
            context(&header),
        );
        let mut engine = Engine::new(Classic, sink, reference, &header, None, settings(20));
        for record in &records {
            engine.accept(record)?;
        }
        Ok(engine.finish()?.sink.aggregations)
    }

    fn keys(
        name: &str,
        lines: &[String],
        stratifiers: &[Stratifier],
    ) -> Vec<(i64, i32, EntryKind, String)> {
        let keys = Keys {
            fold: Fold(stratifiers.to_vec()),
            seen: Vec::new(),
        };
        walk_in(name, lines, vec![keys])
            .expect("walk")
            .remove(0)
            .seen
    }

    fn texts(seen: &[(i64, i32, EntryKind, String)]) -> Vec<&str> {
        seen.iter().map(|s| s.3.as_str()).collect()
    }

    /// The distinct key texts in first-seen order.
    fn distinct(seen: &[(i64, i32, EntryKind, String)]) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for s in seen {
            if !out.contains(&s.3) {
                out.push(s.3.clone());
            }
        }
        out
    }

    /// The error the walk fails with when an aggregation of `stratifiers`
    /// stratifies `lines`.
    fn failure(name: &str, lines: &[String], stratifiers: &[Stratifier]) -> String {
        let aggregation = Stratified::new(ErrorType::Error, Fold(stratifiers.to_vec()));
        walk_in(name, lines, vec![aggregation])
            .map(|_| ())
            .expect_err("the walk fails")
            .to_string()
    }

    fn detail_of(line: &str) -> ReadDetail {
        let (_, records) = records_in(HEADER_RG, &[line.to_owned()]);
        read_detail(&records[0]).expect("detail")
    }

    #[test]
    fn tag_int_texts() {
        let nm = |tag: &str| detail_of(&tagged("r", 0, 10, "5M", tag)).nm;
        let not_number =
            |class: &str| TagInt::Error(format!("Value for tag NM is not Number: class {class}"));
        let range = |value: &str| {
            TagInt::Error(format!("Value for tag NM is not in Integer range: {value}"))
        };
        assert_eq!(nm(""), TagInt::Absent);
        assert_eq!(nm("NM:i:3"), TagInt::Value(3));
        assert_eq!(nm("NM:i:-5"), TagInt::Value(-5));
        assert_eq!(nm("NM:i:300"), TagInt::Value(300));
        assert_eq!(nm("NM:i:70000"), TagInt::Value(70000));
        assert_eq!(nm("NM:i:2147483647"), TagInt::Value(i32::MAX));
        assert_eq!(nm("NM:i:4000000000"), range("4000000000"));
        assert_eq!(nm("NM:f:2.9"), TagInt::Value(2));
        assert_eq!(nm("NM:f:-2.9"), TagInt::Value(-2));
        assert_eq!(nm("NM:f:NaN"), TagInt::Value(0));
        assert_eq!(nm("NM:f:inf"), range("9223372036854775807"));
        assert_eq!(nm("NM:f:-inf"), range("-9223372036854775808"));
        assert_eq!(nm("NM:f:3e9"), range("3000000000"));
        assert_eq!(nm("NM:Z:3"), not_number("java.lang.String"));
        assert_eq!(nm("NM:A:x"), not_number("java.lang.Character"));
        assert_eq!(nm("NM:H:1AE3"), not_number("[B"));
        assert_eq!(nm("NM:B:c,1"), not_number("[B"));
        assert_eq!(nm("NM:B:C,1"), not_number("[B"));
        assert_eq!(nm("NM:B:s,1"), not_number("[S"));
        assert_eq!(nm("NM:B:S,1"), not_number("[S"));
        assert_eq!(nm("NM:B:i,1"), not_number("[I"));
        assert_eq!(nm("NM:B:I,1"), not_number("[I"));
        assert_eq!(nm("NM:B:f,1.5"), not_number("[F"));
        let error = nm("NM:Z:3").get().expect_err("raised").to_string();
        assert!(
            error.contains(
                "java.lang.RuntimeException: Value for tag NM is not Number: class java.lang.String"
            ),
            "{error}"
        );
        let cd = detail_of(&tagged("r", 0, 10, "5M", "cD:Z:3")).consensus;
        assert_eq!(
            cd[2],
            TagInt::Error("Value for tag cD is not Number: class java.lang.String".to_owned())
        );
    }

    #[test]
    fn bad_tag_unused_is_fine() {
        let lines = [tagged(
            "r",
            0,
            10,
            "5M",
            "NM:Z:3\taD:Z:x\tbD:Z:y\tcD:Z:z\tRG:Z:rgA",
        )];
        let aggregations =
            walk_in("bad-unused", &lines, totals()).expect("no stratifier reads the tags");
        assert_eq!(aggregations[0].calculator.metric(30).total_bases(), 5);
    }

    #[test]
    fn raw_only_with_deletion() {
        assert!(detail_of(&tagged("m", 0, 10, "10M", "")).raw.is_none());
        assert!(detail_of(&tagged("i", 0, 10, "5M2I5M", "")).raw.is_none());
        assert!(detail_of(&tagged("s", 0, 10, "2S8M", "")).raw.is_none());
        assert!(detail_of(&tagged("d", 0, 10, "5M2D5M", "")).raw.is_some());
        // A deletion is still counted once per record.
        let lines = [
            tagged("d", 0, 10, "5M2D5M", ""),
            tagged("m", 0, 40, "10M", ""),
        ];
        let aggregations = walk_in("raw-del", &lines, totals()).expect("walk");
        assert_eq!(indel_of(&aggregations[2]), (0, 0, 1, 2));
    }

    fn indel_of(total: &Total) -> (u64, u64, u64, u64) {
        match &total.calculator {
            Calculator::Indel(c) => (c.insertions, c.inserted_bases, c.deletions, c.deleted_bases),
            _ => unreachable!(),
        }
    }

    #[test]
    fn read_groups_under_sam_error() {
        struct Groups(Vec<Option<usize>>);
        impl Aggregate for Groups {
            fn add(
                &mut self,
                entry: &BaseEntry,
                _: &Locus,
                _: &mut MateSet,
                _: &Context,
            ) -> Result<()> {
                self.0.push(entry.read.read_group);
                Ok(())
            }
        }
        let lines = [
            tagged("a", 0, 10, "1M", "RG:Z:rgB"),
            tagged("b", 0, 20, "1M", "RG:Z:rgA"),
            tagged("c", 0, 30, "1M", ""),
            tagged("d", 0, 40, "1M", "RG:Z:zzz"),
        ];
        let seen = walk_in("rg-index", &lines, vec![Groups(Vec::new())]).expect("walk");
        assert_eq!(seen[0].0, [Some(1), Some(0), None, None]);
    }

    #[test]
    fn mapping_quality_255_kept() {
        let lines = [
            full("a", 0, 10, 25, "1M", ("*", 0), 0, ""),
            full("b", 0, 20, 255, "1M", ("*", 0), 0, ""),
            full("c", 0, 30, 60, "1M", ("*", 0), 0, ""),
        ];
        let seen = keys("mapq", &lines, &[Stratifier::MappingQuality]);
        assert_eq!(texts(&seen), ["25", "255", "60"]);
    }

    #[test]
    fn insert_length_min_value() {
        let lines = [
            full("a", 0, 10, 60, "10M", ("*", 0), 400, ""),
            full("b", 0, 30, 60, "10M", ("*", 0), -50, ""),
            full("c", 0, 50, 60, "10M", ("*", 0), -2147483648, ""),
            full("d", 0, 70, 60, "10M", ("*", 0), 0, ""),
        ];
        let seen = keys("tlen", &lines, &[Stratifier::InsertLength]);
        let per_read: Vec<&str> = seen.iter().step_by(10).map(|s| s.3.as_str()).collect();
        assert_eq!(per_read, ["100", "50", "-2147483648", "0"]);
    }

    #[test]
    fn mismatches_minus_one_on_mismatch() {
        // The third base (offset 2) differs from the reference.
        let mut seq = seq_for(10, "5M");
        seq[2] = other(seq[2]);
        let text = line("r", 0, ("c1", 10), "5M", &seq, None, None) + "\tNM:i:2";
        let seen = keys("mism", &[text], &[Stratifier::MismatchesInRead]);
        assert_eq!(texts(&seen), ["2", "2", "1", "2", "2"]);
        // Raw bytes: a lower-case reference base differs from the read's.
        let insertion = tagged("i", 0, 30, "2M1I2M", "NM:i:1");
        let seen = keys("mism-ins", &[insertion], &[Stratifier::MismatchesInRead]);
        let inserted: Vec<&str> = seen
            .iter()
            .filter(|s| s.2 == EntryKind::Insertion)
            .map(|s| s.3.as_str())
            .collect();
        // The inserted `T` against the reference base of its locus.
        let reference = contig_bases();
        let expected = if reference[30] == b'T' { "1" } else { "0" };
        assert_eq!(inserted, [expected]);
    }

    #[test]
    fn mismatches_null_without_nm() {
        let seen = keys(
            "mism-none",
            &[tagged("r", 0, 10, "3M", "")],
            &[Stratifier::MismatchesInRead],
        );
        assert_eq!(texts(&seen), ["null", "null", "null"]);
        // A leading deletion without NM is null too: NM is read first.
        let seen = keys(
            "mism-lead",
            &[tagged("r", 0, 50, "3D20M", "")],
            &[Stratifier::MismatchesInRead],
        );
        assert_eq!(seen[0].2, EntryKind::Deletion);
        assert_eq!(seen[0].3, "null");
    }

    #[test]
    fn mismatches_leading_deletion_fails() {
        let error = failure(
            "mism-fail",
            &[tagged("r", 0, 50, "3D20M", "NM:i:3")],
            &[Stratifier::MismatchesInRead],
        );
        assert!(
            error.contains(
                "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 20"
            ),
            "{error}"
        );
        let error = failure(
            "mism-string",
            &[tagged("r", 0, 50, "5M", "NM:Z:3")],
            &[Stratifier::MismatchesInRead],
        );
        assert!(
            error.contains(
                "java.lang.RuntimeException: Value for tag NM is not Number: class java.lang.String"
            ),
            "{error}"
        );
    }

    /// One record of each `ProperPaired` value, in that order: DISCORDANT,
    /// CHIMERIC, UNKNOWN, IMPROPER, PROPER.
    fn pair_shapes() -> Vec<String> {
        vec![
            // Paired, both mapped, the mate on c2.
            full("disc", 65, 10, 60, "5M", ("c2", 10), 0, ""),
            // Unpaired, soft-clipped, with SA: CHIMERIC before the pair test.
            full(
                "chim",
                0,
                20,
                60,
                "2S3M",
                ("*", 0),
                0,
                "SA:Z:c2,5,+,3M2S,60,0;",
            ),
            // Paired, mate unmapped.
            full("unkn", 73, 30, 60, "5M", ("=", 30), 0, ""),
            // Paired, mate mapped on c1, no proper-pair flag.
            full("impr", 65, 40, 60, "5M", ("=", 100), 65, ""),
            // Properly paired.
            full("prop", 67, 50, 60, "5M", ("=", 100), 55, ""),
        ]
    }

    #[test]
    fn pair_properness_order() {
        let seen = keys("proper", &pair_shapes(), &[Stratifier::PairProperness]);
        assert_eq!(
            distinct(&seen),
            ["DISCORDANT", "CHIMERIC", "UNKNOWN", "IMPROPER", "PROPER"]
        );
        // Row order is the enum's.
        let aggregation = Stratified::new(ErrorType::Error, Fold(vec![Stratifier::PairProperness]));
        let done = walk_in("proper-rows", &pair_shapes(), vec![aggregation]).expect("walk");
        let rows: Vec<String> = done[0].strata.keys().map(ToString::to_string).collect();
        assert_eq!(
            rows,
            ["PROPER", "IMPROPER", "CHIMERIC", "DISCORDANT", "UNKNOWN"]
        );
    }

    #[test]
    fn pair_properness_unpaired_fails() {
        let error = failure(
            "proper-unpaired",
            &[tagged("u", 0, 10, "5M", "")],
            &[Stratifier::PairProperness],
        );
        assert!(
            error
                .contains("java.lang.IllegalStateException: Inappropriate call if not paired read"),
            "{error}"
        );
        // Clipped without SA is no CHIMERIC either.
        let error = failure(
            "proper-clip",
            &[tagged("u", 0, 10, "2S3M", "")],
            &[Stratifier::PairProperness],
        );
        assert!(
            error.contains("Inappropriate call if not paired read"),
            "{error}"
        );
    }

    #[test]
    fn consensus_five_shapes() {
        let lines = [
            tagged("a", 0, 10, "1M", "cD:i:1"),
            tagged("b", 0, 20, "1M", "cD:i:3"),
            tagged("c", 0, 30, "1M", "aD:i:1\tbD:i:3"),
            tagged("d", 0, 40, "1M", "aD:f:2.5\tbD:f:2.9"),
            tagged("e", 0, 50, "1M", ""),
            // aD without bD: neither read, so its error never shows.
            tagged("f", 0, 60, "1M", "aD:Z:x"),
            // aD and bD of 1 and 1, with cD of 2: DUPLEX_SINGLETON.
            tagged("g", 0, 70, "1M", "aD:i:1\tbD:i:1\tcD:i:2"),
        ];
        let seen = keys("consensus", &lines, &[Stratifier::Consensus]);
        assert_eq!(
            texts(&seen),
            [
                "SIMPLEX_SINGLETON",
                "SIMPLEX_CONSENSUS",
                "DUPLEX_SINGLETON",
                "DUPLEX_CONSENSUS",
                "UNKNOWN",
                "UNKNOWN",
                "DUPLEX_SINGLETON"
            ]
        );
        let error = failure(
            "consensus-bad",
            &[tagged("x", 0, 10, "1M", "aD:Z:x\tbD:Z:y\tcD:Z:z")],
            &[Stratifier::Consensus],
        );
        assert!(error.contains("Value for tag aD is not Number"), "{error}");
        let error = failure(
            "consensus-cd",
            &[tagged("x", 0, 10, "1M", "cD:Z:3")],
            &[Stratifier::Consensus],
        );
        assert!(
            error.contains(
                "java.lang.RuntimeException: Value for tag cD is not Number: class java.lang.String"
            ),
            "{error}"
        );
    }

    const NPE: &str = "java.lang.NullPointerException: Cannot invoke \
                       \"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" because the return \
                       value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null";

    #[test]
    fn read_group_missing_fails() {
        let seen = keys(
            "rg-keys",
            &[
                tagged("a", 0, 10, "1M", "RG:Z:rgB"),
                tagged("b", 0, 20, "1M", "RG:Z:rgA"),
            ],
            &[Stratifier::ReadGroup],
        );
        assert_eq!(texts(&seen), ["rgB", "rgA"]);
        let error = failure(
            "rg-missing",
            &[tagged("a", 0, 10, "1M", "")],
            &[Stratifier::ReadGroup],
        );
        assert!(error.contains(NPE), "{error}");
    }

    #[test]
    fn read_group_unknown_fails() {
        let error = failure(
            "rg-unknown",
            &[tagged("a", 0, 10, "1M", "RG:Z:zzz")],
            &[Stratifier::ReadGroup],
        );
        assert!(error.contains(NPE), "{error}");
    }

    #[test]
    fn read_group_latin1_text() {
        // A BAM header holds `rgÄ` as the bytes c3 84: two Java chars,
        // written back as UTF-8.
        let key = Key::latin1(b"rg\xc3\x84");
        assert_eq!(key.to_string().as_bytes(), b"rg\xc3\x83\xc2\x84");
        let mut keys = [
            Key::latin1(b"rg\xc3\x84"),
            Key::latin1(b"rgB"),
            Key::latin1(b"rgA"),
        ];
        keys.sort();
        let printed: Vec<String> = keys.iter().map(ToString::to_string).collect();
        assert_eq!(printed, ["rgA", "rgB", "rg\u{c3}\u{84}"]);
    }

    #[test]
    fn fold_evaluates_all_parts() {
        // READ_ORDINALITY is null on an unpaired read; PAIR_PROPERNESS
        // still runs and throws.
        let error = failure(
            "fold-all",
            &[tagged("u", 0, 10, "5M", "")],
            &[Stratifier::ReadOrdinality, Stratifier::PairProperness],
        );
        assert!(
            error.contains("Inappropriate call if not paired read"),
            "{error}"
        );
        // A null right part after a valid left part gives null.
        let seen = keys(
            "fold-null",
            &[tagged("u", 0, 10, "2M", "")],
            &[Stratifier::MappingQuality, Stratifier::MismatchesInRead],
        );
        assert_eq!(texts(&seen), ["null", "null"]);
        let seen = keys(
            "fold-text",
            &[full(
                "p",
                67,
                10,
                60,
                "1M",
                ("=", 100),
                95,
                "RG:Z:rgA\tNM:i:0",
            )],
            &[
                Stratifier::ReadOrdinality,
                Stratifier::ReadGroup,
                Stratifier::MappingQuality,
            ],
        );
        assert_eq!(texts(&seen), ["FIRST,rgA,60"]);
    }

    #[test]
    fn cram_nm_rebuilt() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data");
        let reference = data.join("validate_sam/w31/ref_100k.fa");
        let settings = crate::sam_error_metrics::Settings {
            reference,
            ..crate::sam_error_metrics::Settings::default()
        };
        let mismatches = |input: &Path| {
            let aggregation =
                Stratified::new(ErrorType::Error, Fold(vec![Stratifier::MismatchesInRead]));
            crate::sam_error_metrics::run_on(
                input,
                1,
                crate::pass::Limits::default(),
                &settings,
                vec![aggregation],
            )
            .expect("walk")
            .aggregations
            .remove(0)
            .strata
        };
        // The BAM has no NM: every entry is null.
        assert!(mismatches(&data.join("insert_size.bam")).is_empty());
        // The CRAM gets htsjdk's rebuilt NM.
        let cram = mismatches(&data.join("insert_size.cram"));
        assert!(!cram.is_empty());
        assert!(cram.keys().all(|k| matches!(k, Key::Int(n) if *n >= -1)));
    }
}
