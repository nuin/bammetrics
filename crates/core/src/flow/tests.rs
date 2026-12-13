use super::key::base_array_to_key;
use super::read::{FlowRead, estimate_filling_value, quality_of};
use super::series_stats::SeriesStats;
use super::*;
use crate::bam_raw::HtsjdkTags;
use crate::java_math::pow;
use crate::pass::Accumulator;
use crate::quality_yield_flow::{
    Options, QualityYieldFlow, Report, TOOL, cycle_count, cycle_index,
};
use noodles::bam;
use noodles::core::Position;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::cigar::op::{Kind, Op};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
use noodles::sam::alignment::record_buf::data::field::value::Array as BufArray;
use noodles::sam::alignment::record_buf::{Cigar, QualityScores, RecordBuf, Sequence};

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100000\n\
    @RG\tID:rg1\tSM:s\tPL:ULTIMA\tFO:TGCA\n\
    @RG\tID:rg2\tSM:s\tPL:ULTIMA\tFO:TACG\tmc:20\n\
    @RG\tID:ill\tSM:s\tPL:ILLUMINA\n\
    @RG\tID:nofo\tSM:s\tPL:ULTIMA\n\
    @RG\tID:ls\tSM:s\tPL:LS454\n\
    @RG\tID:badmc\tSM:s\tPL:LS454\tFO:TGCA\tmc:x\n";

fn header() -> sam::Header {
    HEADER.parse().expect("header")
}

/// What a record carries besides its bases.
#[derive(Clone)]
struct Spec {
    flags: u16,
    cigar: Vec<Op>,
    qualities: Option<Vec<u8>>,
    rg: Option<&'static str>,
    tp: Option<Vec<i8>>,
    tp_unsigned: bool,
    t0: Option<String>,
}

impl Spec {
    fn new(len: usize) -> Self {
        Spec {
            flags: 0x4,
            cigar: Vec::new(),
            qualities: Some(vec![30; len]),
            rg: Some("rg1"),
            tp: Some(vec![0; len]),
            tp_unsigned: false,
            t0: None,
        }
    }
}

fn record(bases: &[u8], spec: &Spec) -> bam::Record {
    let mapped = spec.flags & 0x4 == 0;
    let mut builder = RecordBuf::builder()
        .set_name("r1")
        .set_flags(Flags::from_bits_retain(spec.flags))
        .set_sequence(Sequence::from(bases.to_vec()));
    if let Some(q) = &spec.qualities {
        builder = builder.set_quality_scores(QualityScores::from(q.clone()));
    }
    if mapped {
        builder = builder
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).expect("position"))
            .set_cigar(Cigar::from(spec.cigar.clone()));
    }
    let mut buf = builder.build();
    let data = buf.data_mut();
    if let Some(rg) = spec.rg {
        data.insert(Tag::READ_GROUP, BufValue::from(rg.to_owned()));
    }
    if let Some(tp) = &spec.tp {
        let value = if spec.tp_unsigned {
            BufValue::Array(BufArray::UInt8(tp.iter().map(|&v| v as u8).collect()))
        } else {
            BufValue::Array(BufArray::Int8(tp.clone()))
        };
        data.insert(Tag::new(b't', b'p'), value);
    }
    if let Some(t0) = &spec.t0 {
        data.insert(Tag::new(b't', b'0'), BufValue::from(t0.clone()));
    }
    let header = header();
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).expect("header");
    writer
        .write_alignment_record(&header, &buf)
        .expect("encode");
    let bytes = writer.into_inner().finish().expect("finish");
    let mut reader = bam::io::Reader::new(bytes.as_slice());
    reader.read_header().expect("header");
    let mut out = bam::Record::default();
    reader.read_record(&mut out).expect("decode");
    out
}

fn tags_of(record: &bam::Record) -> HtsjdkTags {
    let mut tags = HtsjdkTags::default();
    tags.try_load(record.data().iter().map(|f| f.map(|(t, _)| *t.as_ref())))
        .expect("tags");
    tags
}

fn group(order: &[u8], max_class: i32) -> FlowGroup {
    FlowGroup {
        flow_order: Some(order.to_vec()),
        max_class,
    }
}

fn flow_read(bases: &[u8], spec: &Spec, args: &FlowArgs) -> Result<FlowRead> {
    let r = record(bases, spec);
    FlowRead::new(&r, &tags_of(&r), &group(b"TGCA", 12), args)
}

fn message(result: Result<impl std::fmt::Debug>) -> String {
    match result {
        Ok(v) => panic!("expected an error, got {v:?}"),
        Err(Error::Metric(text)) => text,
        Err(other) => other.to_string(),
    }
}

fn run(opts: &Options, records: &[bam::Record]) -> Result<Report> {
    let mut acc = QualityYieldFlow::new(opts, &header());
    for r in records {
        acc.accept(r)?;
    }
    acc.finish()
}

// --- key ------------------------------------------------------------------------------

#[test]
fn key_n_extends_run() {
    // TGCA: the N joins the T run; G reads nothing, then C and A.
    assert_eq!(
        base_array_to_key(b"TTNCA", b"TGCA", usize::MAX)
            .expect("key")
            .expect("under cap"),
        [3, 0, 1, 1]
    );
    // A leading N is read by the first flow.
    assert_eq!(
        base_array_to_key(b"NG", b"TGCA", usize::MAX)
            .expect("key")
            .expect("under cap"),
        [1, 1]
    );
    assert_eq!(
        base_array_to_key(b"GGAAT", b"TGCA", usize::MAX)
            .expect("key")
            .expect("under cap"),
        [0, 2, 0, 2, 1]
    );
}

#[test]
fn key_ends_at_nonzero_flow() {
    let key = base_array_to_key(b"AC", b"TGCA", usize::MAX)
        .expect("key")
        .expect("under cap");
    assert_eq!(key, [0, 0, 0, 1, 0, 0, 1]);
    assert_ne!(*key.last().expect("last"), 0);
    assert!(
        base_array_to_key(b"", b"TGCA", usize::MAX)
            .expect("key")
            .expect("under cap")
            .is_empty()
    );
}

#[test]
fn key_period_guard_text() {
    assert_eq!(
        message(base_array_to_key(b"TTGACC", b"TGC", usize::MAX)),
        "picard.PicardException: baseArrayToKey periodGuard tripped, on TTGACC, flowOrder: TGC \
         This probably indicates the presence of a base (value) in the sequence that is not \
         included in the provided flow order"
    );
}

#[test]
fn key_stops_past_its_cap() {
    // A flow order of 100,000 bases with A and T at its two ends: each
    // alternating base adds about 100,000 entries, so 1,000 bases would
    // ask for about 1e8. The key gives up after 1,001.
    let mut order = vec![b'C'; 100_000];
    order[0] = b'A';
    order[99_999] = b'T';
    let bases: Vec<u8> = b"AT".iter().copied().cycle().take(1_000).collect();
    assert!(
        base_array_to_key(&bases, &order, 1_000)
            .expect("key")
            .is_none()
    );
    // At the exact length the key is returned whole.
    let key = base_array_to_key(b"AC", b"TGCA", 7)
        .expect("key")
        .expect("under cap");
    assert_eq!(key.len(), 7);
    assert!(base_array_to_key(b"AC", b"TGCA", 6).expect("key").is_none());
}

#[test]
fn hostile_flow_order_refused_before_the_key_grows() {
    // FO of 100,000 flows with A first and T last, mc 12 (13 rows): a read
    // of 2,000 alternating A and T bases would need about 2e8 key entries
    // and 2.6e9 matrix cells. The key stops past 2^27 / 13 entries.
    let mut order = vec![b'C'; 100_000];
    order[0] = b'A';
    order[99_999] = b'T';
    let bases: Vec<u8> = b"AT".iter().copied().cycle().take(2_000).collect();
    let r = record(&bases, &Spec::new(bases.len()));
    let text = message(FlowRead::new(
        &r,
        &tags_of(&r),
        &group(&order, 12),
        &FlowArgs::default(),
    ));
    assert_eq!(
        text,
        format!(
            "record r1: a flow matrix of 13 x more than {} cells is over the limit of {} \
             (read group mc:12)",
            MAX_MATRIX_CELLS / 13,
            MAX_MATRIX_CELLS
        )
    );
}

// --- tp, t0 ---------------------------------------------------------------------------

#[test]
fn tp_unsigned_fails_on_bam() {
    let spec = Spec {
        tp_unsigned: true,
        ..Spec::new(4)
    };
    assert_eq!(
        message(flow_read(b"TGCA", &spec, &FlowArgs::default())),
        "htsjdk.samtools.SAMException: Value for tag tp is not signed"
    );
}

#[test]
fn tp_missing_text() {
    let spec = Spec {
        tp: None,
        ..Spec::new(4)
    };
    assert_eq!(
        message(flow_read(b"TGCA", &spec, &FlowArgs::default())),
        "picard.PicardException: read missing flow matrix attribute: tp"
    );
}

#[test]
fn tp_short_aioobe() {
    let spec = Spec {
        tp: Some(vec![0; 5]),
        ..Spec::new(6)
    };
    assert_eq!(
        message(flow_read(b"TGCATG", &spec, &FlowArgs::default())),
        "java.lang.ArrayIndexOutOfBoundsException: Index 5 out of bounds for length 5"
    );
    // A longer tp is never read past the bases.
    let spec = Spec {
        tp: Some(vec![0; 9]),
        ..Spec::new(6)
    };
    assert!(flow_read(b"TGCATG", &spec, &FlowArgs::default()).is_ok());
}

#[test]
fn t0_length_text() {
    let spec = Spec {
        t0: Some("III".to_owned()),
        ..Spec::new(4)
    };
    assert_eq!(
        message(flow_read(b"TGCA", &spec, &FlowArgs::default())),
        "picard.PicardException: Illegal read len(t0)!=len(qual): r1"
    );
    // Ignored, the length is not checked.
    let args = FlowArgs {
        ignore_t0_tag: true,
        ..FlowArgs::default()
    };
    assert!(flow_read(b"TGCA", &spec, &args).is_ok());
}

// --- read groups ----------------------------------------------------------------------

#[test]
fn rg_errors() {
    let h = header();
    assert!(group_info(&h, b"none").is_none());
    assert_eq!(
        message(group_info(&h, b"ill").expect("ill")),
        "picard.PicardException: Reads should originate from a flow based platform"
    );
    assert_eq!(
        message(group_info(&h, b"nofo").expect("nofo")),
        "java.lang.RuntimeException: Malformed Ultima read group identified, aborting: \
         SAMReadGroupRecord{SM=s, PL=ULTIMA}"
    );
    // LS454 without FO fails when the key is made, after the tp check.
    let ls = group_info(&h, b"ls").expect("ls").expect("ok");
    assert_eq!(ls.flow_order, None);
    let r = record(b"TGCA", &Spec::new(4));
    assert_eq!(
        message(FlowRead::new(&r, &tags_of(&r), &ls, &FlowArgs::default())),
        "java.lang.NullPointerException: Cannot invoke \"String.getBytes()\" because \
         \"flowOrder\" is null"
    );
    let npe = "java.lang.NullPointerException: Cannot invoke \
               \"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" because the return value \
               of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null";
    for rg in [None, Some("unknown")] {
        let r = record(b"TGCA", &Spec { rg, ..Spec::new(4) });
        assert_eq!(message(run(&Options::default(), &[r])), npe);
    }
}

#[test]
fn mc_sets_max_class() {
    let h = header();
    assert_eq!(
        group_info(&h, b"rg1").expect("rg1").expect("ok").max_class,
        12
    );
    assert_eq!(
        group_info(&h, b"rg2").expect("rg2").expect("ok").max_class,
        20
    );
    assert_eq!(
        message(group_info(&h, b"badmc").expect("badmc")),
        "java.lang.NumberFormatException: For input string: \"x\""
    );
}

// --- the matrix -----------------------------------------------------------------------

#[test]
fn filling_value_default_from_max_qual() {
    assert_eq!(estimate_filling_value(&[10, 30, 20]), pow(10.0, -3.0));
    assert_eq!(estimate_filling_value(&[]), pow(10.0, -4.0));
    assert_eq!(estimate_filling_value(&[0, 0]), pow(10.0, -4.0));
    assert_eq!(estimate_filling_value(&[-1]), pow(10.0, -4.0));
    // The read's maximal quality changes the flow qualities.
    let low = Spec {
        qualities: Some(vec![10, 10, 10, 10, 10, 10]),
        tp: Some(vec![1, 0, 0, 0, 0, -1]),
        ..Spec::new(6)
    };
    let high = Spec {
        qualities: Some(vec![10, 10, 10, 10, 10, 40]),
        ..low.clone()
    };
    let args = FlowArgs::default();
    let a = flow_read(b"TTGCAA", &low, &args)
        .expect("low")
        .flow_qualities();
    let b = flow_read(b"TTGCAA", &high, &args)
        .expect("high")
        .flow_qualities();
    assert_ne!(a, b);
}

#[test]
fn spread_on_hard_clip_and_unmapped() {
    let bases = b"TTTGGCAATT";
    let mapped = Spec {
        flags: 0,
        cigar: vec![Op::new(Kind::Match, 10)],
        qualities: Some(vec![20, 30, 40, 25, 35, 30, 30, 20, 30, 40]),
        tp: Some(vec![1, 0, -1, 1, -1, 0, 1, -1, 1, -1]),
        ..Spec::new(10)
    };
    let left = Spec {
        cigar: vec![Op::new(Kind::HardClip, 5), Op::new(Kind::Match, 10)],
        ..mapped.clone()
    };
    let right = Spec {
        cigar: vec![Op::new(Kind::Match, 10), Op::new(Kind::HardClip, 3)],
        ..mapped.clone()
    };
    let unmapped = Spec {
        flags: 0x4,
        ..mapped.clone()
    };
    let args = FlowArgs::default();
    let plain = flow_read(bases, &mapped, &args).expect("plain");
    let left = flow_read(bases, &left, &args).expect("left");
    let right = flow_read(bases, &right, &args).expect("right");
    let unmapped = flow_read(bases, &unmapped, &args).expect("unmapped");
    let last = plain.key().len() - 1;
    assert_ne!(plain.column(0), left.column(0));
    assert_eq!(plain.column(last), left.column(last));
    assert_eq!(plain.column(0), right.column(0));
    assert_ne!(plain.column(last), right.column(last));
    assert_eq!(unmapped.column(0), left.column(0));
    assert_eq!(unmapped.column(last), right.column(last));
    // From the call (3 T) to maxHmer every cell holds the same value.
    let first = left.column(0);
    assert!(first[3..].iter().all(|&c| c == first[3]));
    // A mapped record without a CIGAR fails as htsjdk's null element does.
    let bare = Spec {
        cigar: Vec::new(),
        ..mapped
    };
    assert!(message(flow_read(bases, &bare, &args)).contains("getFirstCigarElement()"));
}

#[test]
fn clip_probs() {
    // Quality 60 puts 1e-6, below perHmerMin (0.001 / 12), at length 2 of
    // the first flow; clipProbs puts it back to perHmerMin.
    let spec = Spec {
        flags: 0,
        cigar: vec![Op::new(Kind::Match, 4)],
        qualities: Some(vec![60, 30, 30, 30]),
        tp: Some(vec![1, 0, 0, 0]),
        ..Spec::new(4)
    };
    let args = FlowArgs {
        filling_value: 0.001,
        ..FlowArgs::default()
    };
    let read = flow_read(b"TGCA", &spec, &args).expect("read");
    let min = 0.001 / 12.0;
    assert_eq!(read.column(0)[2], min);
    for flow in 0..read.key().len() {
        for (hmer, &cell) in read.column(flow).iter().enumerate().take(12) {
            if read.key()[flow] != hmer as i32 {
                assert!(cell >= min, "flow {flow} hmer {hmer}: {cell}");
            }
        }
    }
}

#[test]
fn quality_clamp_and_zero_err() {
    assert_eq!(quality_of(0.0), 100);
    assert_eq!(quality_of(1e-20), 100);
    assert_eq!(quality_of(1.0), 0);
    assert_eq!(quality_of(2.0), 0);
    assert_eq!(quality_of(0.5), 3);
    assert_eq!(quality_of(0.001), 30);
    assert_eq!(quality_of(f64::NAN), 0);
}

#[test]
fn series_stats_percentiles() {
    let mut s = SeriesStats::default();
    assert!(s.mean().is_nan() && s.median().is_nan());
    s.add(7.5);
    assert_eq!((s.mean(), s.median(), s.percentile(25.0)), (7.5, 7.5, 7.5));
    let mut s = SeriesStats::default();
    for v in [4.0, 1.0, 3.0, 2.0] {
        s.add(v);
    }
    assert_eq!(s.mean(), 2.5);
    assert_eq!(
        (s.percentile(25.0), s.median(), s.percentile(75.0)),
        (2.0, 3.0, 4.0)
    );
    let mut s = SeriesStats::default();
    for v in [5.0, 5.0, 1.0] {
        s.add(v);
    }
    // (int)(3 * 50 / 100) = 1: the second of 1, 5, 5.
    assert_eq!(s.median(), 5.0);
    assert_eq!(s.percentile(25.0), 1.0);
    assert_eq!(s.percentile(100.0), 5.0);
}

// --- the collector --------------------------------------------------------------------

#[test]
fn filters_before_total_reads() {
    let empty = record(
        b"",
        &Spec {
            tp: None,
            rg: None,
            qualities: None,
            ..Spec::new(0)
        },
    );
    let secondary = record(
        b"TGCA",
        &Spec {
            flags: 0x104,
            ..Spec::new(4)
        },
    );
    let supplementary = record(
        b"TGCA",
        &Spec {
            flags: 0x804,
            ..Spec::new(4)
        },
    );
    let plain = record(b"TGCA", &Spec::new(4));
    let all = [empty, secondary, supplementary, plain];
    let report = run(&Options::default(), &all).expect("runs");
    assert_eq!((report.row.total_reads, report.row.pf_reads), (1, 1));
    let opts = Options {
        include_secondary_alignments: true,
        include_supplemental_alignments: true,
        ..Options::default()
    };
    let report = run(&opts, &all).expect("runs");
    assert_eq!((report.row.total_reads, report.row.pf_reads), (3, 3));
}

#[test]
fn non_pf_counts_total_only() {
    // A QC-failed record is never converted: no RG and no tp do not fail.
    let r = record(
        b"TGCA",
        &Spec {
            flags: 0x204,
            rg: None,
            tp: None,
            ..Spec::new(4)
        },
    );
    let report = run(&Options::default(), &[r]).expect("runs");
    assert_eq!(
        (
            report.row.total_reads,
            report.row.pf_reads,
            report.row.pf_flows
        ),
        (1, 0, 0)
    );
}

#[test]
fn reverse_cycle_id() {
    let opts = Options {
        include_bq_histogram: true,
        ..Options::default()
    };
    // TGCA TGCA: 8 flows, two cycles with different qualities.
    let spec = Spec {
        qualities: Some(vec![40, 40, 40, 40, 10, 10, 10, 10]),
        tp: Some(vec![1, 1, 1, 1, 1, 1, 1, 1]),
        ..Spec::new(8)
    };
    let forward = run(&opts, &[record(b"TGCATGCA", &spec)]).expect("forward");
    let reverse = run(
        &opts,
        &[record(
            b"TGCATGCA",
            &Spec {
                flags: 0x14,
                ..spec
            },
        )],
    )
    .expect("reverse");
    let f = &forward.cycles.as_ref().expect("cycles").stats;
    let r = &reverse.cycles.as_ref().expect("cycles").stats;
    assert_eq!(f.len(), 2);
    assert_ne!(f[0].mean(), f[1].mean());
    assert_eq!((f[0].mean(), f[1].mean()), (r[1].mean(), r[0].mean()));
}

#[test]
fn float_cycle_count_falls_short_above_2_pow_24() {
    // 16,777,217 flows: the float rounds to 2^24, so 4,194,304 cycles hold
    // flows 0 to 16,777,215 and flow 16,777,216 has no slot.
    assert_eq!(cycle_count(8), 2);
    assert_eq!(cycle_count(9), 3);
    assert_eq!(cycle_count(16_777_217), 4_194_304);
    let count = cycle_count(16_777_217);
    assert_eq!(
        cycle_index(16_777_215, count).expect("last slot"),
        4_194_303
    );
    assert_eq!(
        message(cycle_index(16_777_216, count)),
        "java.lang.ArrayIndexOutOfBoundsException: Index 4194304 out of bounds for length 4194304"
    );
}

fn text(report: Report) -> String {
    let mut out = Vec::new();
    report
        .into_output()
        .write(Vec::new(), &mut out)
        .expect("write");
    String::from_utf8(out).expect("utf8")
}

#[test]
fn histogram_union_zero_fill() {
    let opts = Options {
        include_bq_histogram: true,
        ..Options::default()
    };
    // Two cycles of 4 flows. The unmapped read spreads its first and last
    // flow (quality 0); no flow has quality 1.
    let r = record(b"TGCATGCA", &Spec::new(8));
    let text = text(run(&opts, &[r]).expect("runs"));
    let lines: Vec<&str> = text
        .lines()
        .skip_while(|l| !l.starts_with("KEY"))
        .filter(|l| !l.is_empty())
        .collect();
    assert_eq!(
        lines[0],
        "KEY\tQUAL_COUNT\tMEAN_CYCLE_QUAL\tMEDIAN_CYCLE_QUAL\tQ25_CYCLE_QUAL\tQ75_CYCLE_QUAL"
    );
    // Key 1 is cycle 1 and no flow quality: QUAL_COUNT prints 0 there;
    // quality keys above the two cycles print 0 in the cycle columns.
    let row = |key: &str| {
        lines
            .iter()
            .find(|l| l.split('\t').next() == Some(key))
            .copied()
    };
    assert_eq!(
        row("1").expect("key 1").split('\t').nth(1),
        Some("0"),
        "{text}"
    );
    let high = lines.last().expect("last");
    assert!(high.ends_with("\t0\t0\t0\t0"), "{high}");
}

#[test]
fn empty_series_dropped() {
    let opts = Options {
        include_bq_histogram: true,
        ..Options::default()
    };
    let r = record(
        b"TGCA",
        &Spec {
            flags: 0x204,
            ..Spec::new(4)
        },
    );
    let text = text(run(&opts, &[r]).expect("runs"));
    assert!(!text.contains("## HISTOGRAM"), "{text}");
}

// --- Picard's files for the committed fixture ---------------------------------------------

fn data(path: &str) -> String {
    format!(
        "{}/../../tests/data/flow/{path}",
        env!("CARGO_MANIFEST_DIR")
    )
}

fn from_class(text: &str) -> &str {
    &text[text.find("## METRICS CLASS").expect("class line")..]
}

#[test]
fn probe_files_equal() {
    let cases: [(&str, &[&str]); 7] = [
        ("flow", &[]),
        ("hist", &["INCLUDE_BQ_HISTOGRAM=true"]),
        ("ignoret0", &["IGNORET0TAG=true"]),
        ("fill", &["FILLINGVALUE=0.001"]),
        ("t0fill", &["IGNORET0TAG=true", "FILLINGVALUE=0.001"]),
        ("stop", &["STOP_AFTER=3"]),
        (
            "secsupp",
            &[
                "INCLUDE_SECONDARY_ALIGNMENTS=true",
                "INCLUDE_SUPPLEMENTAL_ALIGNMENTS=true",
                "INCLUDE_BQ_HISTOGRAM=true",
            ],
        ),
    ];
    for (name, args) in cases {
        let mut all = vec![format!("I={}", data("flow.bam"))];
        all.extend(args.iter().map(|a| (*a).to_owned()));
        let inv = TOOL.parse(&all).expect("parses");
        let output = (TOOL.run)(&inv).expect("runs");
        let mut out = Vec::new();
        output
            .main
            .expect("main")
            .write(Vec::new(), &mut out)
            .expect("write");
        let ours = String::from_utf8(out).expect("utf8");
        let picard = std::fs::read_to_string(data(&format!("picard/{name}.txt"))).expect("read");
        assert_eq!(from_class(&ours), from_class(&picard), "{name}");
    }
}

#[test]
fn picard_face_takes_the_legacy_and_the_new_names() {
    let forms: [&[&str]; 3] = [
        &["IGNORET0TAG=true", "FILLINGVALUE=0.001"],
        &[
            "--flow-ignore-t0-tag",
            "true",
            "--flow-fill-empty-bins-value",
            "0.001",
        ],
        &[
            "FLOW_IGNORE_T0_TAG=true",
            "FLOW_FILL_EMPTY_BINS_VALUE=0.001",
        ],
    ];
    for form in forms {
        let mut all = vec!["I=x.bam".to_owned()];
        all.extend(form.iter().map(|a| (*a).to_owned()));
        let opts = Options::from_invocation(&TOOL.parse(&all).expect("parses")).expect("opts");
        assert_eq!(
            opts.flow,
            FlowArgs {
                ignore_t0_tag: true,
                filling_value: 0.001
            },
            "{form:?}"
        );
    }
}
