use std::collections::VecDeque;
use std::path::{Path, PathBuf};

use super::hits::{FIRST, PAIRED, REVERSE, SECOND, SECONDARY, SUPPLEMENTARY, UNMAPPED};
use super::inputs::SeparateEnds;
use super::sink::Sink;
use super::*;
use crate::bam_raw::{Fields, TagValue, Tags};
use crate::metric::ToolOutput;
use crate::registry::{Invocation, Tool};

fn unused(_: &Invocation) -> Result<ToolOutput> {
    unreachable!("the tests only parse")
}

const TOOL: Tool = Tool {
    name: "MergeBamAlignment",
    summary: "",
    options: OPTIONS,
    run: unused,
    collector: None,
    status: None,
};

const BASE: [&str; 4] = [
    "UNMAPPED_BAM=u.sam",
    "ALIGNED_BAM=a.sam",
    "OUTPUT=o.sam",
    "R=ref.fa",
];

fn parse(args: &[&str]) -> Result<Options> {
    let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
    Options::from_invocation(&TOOL.parse(&args)?)
}

fn options(extra: &[&str]) -> Options {
    let mut args = BASE.to_vec();
    args.extend_from_slice(extra);
    parse(&args).expect("options")
}

fn message<T: std::fmt::Debug>(result: Result<T>) -> String {
    result.expect_err("an error").to_string()
}

/// The CIGAR text as BAM operators.
fn cigar(text: &str) -> Vec<(u32, u8)> {
    if text == "*" {
        return Vec::new();
    }
    let mut ops = Vec::new();
    let mut number = 0u32;
    for byte in text.bytes() {
        if byte.is_ascii_digit() {
            number = number * 10 + u32::from(byte - b'0');
        } else {
            let op = b"MIDNSHP=X".iter().position(|c| *c == byte).expect("op") as u8;
            ops.push((number, op));
            number = 0;
        }
    }
    ops
}

/// A record of `length` bases `A` with qualities 30.
fn rec(
    name: &str,
    flags: u16,
    start: i32,
    mapq: u8,
    cigar_text: &str,
    length: usize,
    tags: &[([u8; 2], TagValue)],
) -> RawRecord {
    let ops = cigar(cigar_text);
    let tags = Tags::from_unsorted(tags.to_vec());
    let bases = vec![b'A'; length];
    let quals = vec![30u8; length];
    RawRecord::from_fields(&Fields {
        name: name.as_bytes(),
        flags,
        reference_id: if flags & UNMAPPED != 0 && start == 0 {
            -1
        } else {
            0
        },
        alignment_start: start,
        mapping_quality: mapq,
        cigar: &ops,
        mate_reference_id: -1,
        mate_alignment_start: 0,
        template_length: 0,
        bases: &bases,
        qualities: Some(&quals),
        tags: &tags,
    })
    .expect("record")
}

/// An unmapped read of 10 bases.
fn unmapped(name: &str, flags: u16) -> RawRecord {
    rec(name, flags | UNMAPPED, 0, 0, "*", 10, &[])
}

/// A mapped hit of 10 bases.
fn hit(name: &str, flags: u16, start: i32, mapq: u8) -> RawRecord {
    rec(name, flags, start, mapq, "10M", 10, &[])
}

fn with_hi(mut record: RawRecord, hi: i64) -> RawRecord {
    let mut tags = record.tags().expect("tags");
    tags.set(*b"HI", TagValue::Int(hi));
    record.set_tags(&tags).expect("tags");
    record
}

struct Records(VecDeque<RawRecord>);

impl Records {
    fn of(records: Vec<RawRecord>) -> Self {
        Self(records.into())
    }
}

impl RecordSource for Records {
    fn next_record(&mut self, record: &mut RawRecord) -> Result<bool> {
        match self.0.pop_front() {
            Some(next) => {
                *record = next;
                Ok(true)
            }
            None => Ok(false),
        }
    }
}

/// A transfer that logs each call and copies the alignment fields.
#[derive(Default)]
struct Recording {
    log: Vec<String>,
}

fn copy_alignment(out: &mut RawRecord, aligned: &RawRecord) {
    let keep = out.flags() & (PAIRED | FIRST | SECOND);
    let take = aligned.flags() & (REVERSE | SECONDARY | SUPPLEMENTARY);
    out.set_flags(keep | take);
    out.set_reference_ids(aligned.reference_id(), out.mate_reference_id());
    out.set_alignment_start(aligned.alignment_start());
    out.set_mapping_quality(aligned.mapping_quality());
    out.set_cigar(&aligned.cigar().collect::<Vec<_>>())
        .expect("cigar");
}

fn name(record: &RawRecord) -> String {
    String::from_utf8_lossy(record.name()).into_owned()
}

impl Transfer for Recording {
    fn is_contaminant(&self, _: &HitsForInsert) -> bool {
        false
    }

    fn fragment(&mut self, out: &mut RawRecord, aligned: &RawRecord, _: bool) -> Result<()> {
        self.log.push(format!(
            "fragment {} {} {}",
            name(out),
            aligned.alignment_start(),
            aligned.flags()
        ));
        copy_alignment(out, aligned);
        Ok(())
    }

    fn pair(
        &mut self,
        first: &mut RawRecord,
        second: &mut RawRecord,
        first_aligned: Option<&RawRecord>,
        second_aligned: Option<&RawRecord>,
        _: bool,
    ) -> Result<()> {
        let start = |r: Option<&RawRecord>| r.map_or(0, RawRecord::alignment_start);
        self.log.push(format!(
            "pair {} {} {}",
            name(first),
            start(first_aligned),
            start(second_aligned)
        ));
        if let Some(aligned) = first_aligned {
            copy_alignment(first, aligned);
        }
        if let Some(aligned) = second_aligned {
            copy_alignment(second, aligned);
        }
        Ok(())
    }

    fn supplemental(
        &mut self,
        out: &mut RawRecord,
        aligned: &RawRecord,
        mate: Option<&RawRecord>,
        _: bool,
    ) -> Result<()> {
        self.log.push(format!(
            "supplemental {} {} {}",
            name(out),
            aligned.alignment_start(),
            mate.map_or(0, RawRecord::alignment_start)
        ));
        copy_alignment(out, aligned);
        Ok(())
    }
}

/// Walk `ubam` against `aligned` with `opts`; the records written and the
/// transfer's log.
fn run_walk(
    opts: &Options,
    program: Option<&str>,
    ubam: Vec<RawRecord>,
    aligned: Vec<RawRecord>,
) -> Result<(Vec<RawRecord>, Vec<String>)> {
    let references = vec![b"chr1".to_vec()];
    let ctx = Context {
        opts,
        program_id: program,
        references: &references,
    };
    let mut random = JavaRandom::new(1);
    let mut transfer = Recording::default();
    let mut written = Vec::new();
    walk(
        &mut Records::of(ubam),
        &mut Records::of(aligned),
        &ctx,
        &mut random,
        &mut transfer,
        &mut |record| {
            written.push(record);
            Ok(())
        },
    )?;
    Ok((written, transfer.log))
}

fn summary(records: &[RawRecord]) -> Vec<(String, u16, i32)> {
    records
        .iter()
        .map(|r| (name(r), r.flags(), r.alignment_start()))
        .collect()
}

// Options.

#[test]
fn validation_order() {
    let pg = parse(&[
        "UNMAPPED_BAM=u",
        "O=o",
        "R=r.fa",
        "PG=x",
        "READ1_ALIGNED_BAM=a",
    ]);
    assert!(message(pg).starts_with("PROGRAM_RECORD_ID, PROGRAM_GROUP_VERSION, and"));
    let ends = parse(&["UNMAPPED_BAM=u", "O=o", "R=r.fa", "READ1_ALIGNED_BAM=a"]);
    assert_eq!(
        message(ends),
        "READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must both be supplied or neither should be \
         included.  For single-end read use ALIGNED_BAM."
    );
    let none = parse(&["UNMAPPED_BAM=u", "O=o", "R=r.fa"]);
    assert_eq!(
        message(none),
        "Either ALIGNED_BAM or the combination of READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must \
         be supplied."
    );
    let all = parse(&[
        "UNMAPPED_BAM=u",
        "O=o",
        "R=r.fa",
        "PG=x",
        "PG_VERSION=1",
        "PG_COMMAND=c",
        "R1_ALIGNED=a",
        "R2_ALIGNED=b",
    ])
    .expect("all three PG options and both ends");
    assert!(all.separate_ends());
}

#[test]
fn aligned_and_read1_are_exclusive() {
    let mut args = BASE.to_vec();
    args.push("READ1_ALIGNED_BAM=r1.sam");
    assert_eq!(
        message(parse(&args)),
        "ERROR: Option 'ALIGNED_BAM' cannot be used in conjunction with option(s) \
         READ1_ALIGNED_BAM READ2_ALIGNED_BAM"
    );
}

#[test]
fn jump_size_sets_rf_and_excludes_orientations() {
    use crate::record::Orientation;
    assert_eq!(options(&[]).orientations, [Orientation::Fr]);
    assert_eq!(options(&["JUMP_SIZE=3000"]).orientations, [Orientation::Rf]);
    assert_eq!(
        options(&["ORIENTATIONS=TANDEM", "ORIENTATIONS=RF"]).orientations,
        [Orientation::Tandem, Orientation::Rf]
    );
    let mut args = BASE.to_vec();
    args.extend(["JUMP_SIZE=3000", "EXPECTED_ORIENTATIONS=FR"]);
    assert_eq!(
        message(parse(&args)),
        "ERROR: Option 'JUMP_SIZE' cannot be used in conjunction with option(s) \
         EXPECTED_ORIENTATIONS"
    );
}

#[test]
fn min_unclipped_negative_fails() {
    let mut args = BASE.to_vec();
    args.push("MIN_UNCLIPPED_BASES=-1");
    assert_eq!(
        message(parse(&args)),
        "unclippedBasesThreshold must be non-negative"
    );
    assert_eq!(options(&["MIN_UNCLIPPED_BASES=0"]).min_unclipped_bases, 0);
}

#[test]
fn defaults_and_lists() {
    let opts = options(&["RV=XQ", "RC=null", "RC=Z1", "ATTRIBUTES_TO_RETAIN=XS"]);
    assert_eq!(
        opts.attributes_to_reverse.iter().collect::<Vec<_>>(),
        ["OQ", "U2", "XQ"]
    );
    assert_eq!(
        opts.attributes_to_reverse_complement
            .iter()
            .collect::<Vec<_>>(),
        ["Z1"]
    );
    assert_eq!(opts.attributes_to_retain, ["XS"]);
    assert_eq!(opts.matching_dictionary_tags, ["M5", "LN"]);
    assert_eq!(opts.sort_order, SortOrder::Coordinate);
    assert_eq!(opts.strategy, Strategy::BestMapq);
    assert_eq!(opts.unmapped_read_strategy, UnmappingStrategy::DoNotChange);
    assert_eq!(opts.max_gaps, 1);
    assert!(opts.clip_adapters && opts.add_mate_cigar && opts.include_secondary);
    let removed = options(&["ATTRIBUTES_TO_RETAIN=XS", "ATTRIBUTES_TO_REMOVE=XS"]);
    assert!(removed.attributes_to_retain.is_empty());
    assert_eq!(
        message(parse(&[BASE[0], BASE[1], BASE[2], BASE[3], "SO=sorted"])),
        "ERROR: 'sorted' is not a valid value for SortOrder."
    );
}

// Header.

fn header(text: &str) -> sam::Header {
    text.parse().expect("header")
}

fn header_lines(header: &sam::Header) -> Vec<String> {
    let text = String::from_utf8(crate::sam_text::header_text(header, true)).expect("utf-8");
    text.lines()
        .filter(|l| l.starts_with("@SQ") || l.starts_with("@PG") || l.starts_with("@HD"))
        .map(str::to_owned)
        .collect()
}

#[test]
fn matching_tags_need_m5_and_ln() {
    let dict = header("@SQ\tSN:chr1\tLN:100\n");
    let only_ln = merge_dictionaries(
        dict.reference_sequences(),
        dict.reference_sequences(),
        &["LN".to_owned()],
    );
    assert_eq!(
        message(only_ln),
        "Both M5 and LN must be matched when merging dictionaries. Found: LN"
    );
    let opts = options(&[
        "MATCHING_DICTIONARY_TAGS=null",
        "MATCHING_DICTIONARY_TAGS=M5",
    ]);
    assert_eq!(opts.matching_dictionary_tags, ["M5"]);
}

#[test]
fn dictionary_tags_in_hash_set_order() {
    let aligned = header("@SQ\tSN:chr1\tLN:100\tAS:a1\tSP:human\tUR:aligned.fa\n");
    let reference = header("@SQ\tSN:chr1\tLN:100\tM5:abc\tUR:file:///ref.fa\n");
    let opts = options(&["SO=queryname"]);
    let ubam = header("@HD\tVN:1.6\tSO:queryname\n@RG\tID:rg1\tSM:s\n");
    let (merged, program) = merged_header(&ubam, &[aligned], &reference, &opts).expect("merged");
    assert_eq!(program, None);
    assert_eq!(
        header_lines(&merged),
        [
            "@HD\tVN:1.6\tSO:queryname",
            "@SQ\tSN:chr1\tLN:100\tAS:a1\tM5:abc\tSP:human\tUR:aligned.fa",
        ]
    );
    assert_eq!(merged.read_groups().len(), 1);
}

#[test]
fn dictionary_names_differ_fails() {
    let aligned = header("@SQ\tSN:chrX\tLN:100\n");
    let reference = header("@SQ\tSN:chr1\tLN:100\n");
    let tags = ["M5".to_owned(), "LN".to_owned()];
    assert_eq!(
        message(merge_dictionaries(
            aligned.reference_sequences(),
            reference.reference_sequences(),
            &tags
        )),
        "Do not use this function to merge dictionaries with different sequences in them. \
         Sequences must be in the same order as well. Found [chrX] and [chr1]."
    );
}

#[test]
fn dictionary_length_differs_fails() {
    let aligned = header("@SQ\tSN:chr1\tLN:100\n");
    let reference = header("@SQ\tSN:chr1\tLN:200\n");
    let tags = ["M5".to_owned(), "LN".to_owned()];
    assert_eq!(
        message(merge_dictionaries(
            aligned.reference_sequences(),
            reference.reference_sequences(),
            &tags
        )),
        "Cannot merge the two dictionaries. Found sequence entry for which lengths differ: chr1 \
         has lengths 100 and 200"
    );
}

#[test]
fn dictionary_value_differs_fails() {
    let aligned = header("@SQ\tSN:chr1\tLN:100\tM5:aaa\tUR:x\n");
    let reference = header("@SQ\tSN:chr1\tLN:100\tM5:bbb\tUR:y\n");
    let tags = ["M5".to_owned(), "LN".to_owned()];
    assert_eq!(
        message(merge_dictionaries(
            aligned.reference_sequences(),
            reference.reference_sequences(),
            &tags
        )),
        "Cannot merge dictionaries. Found sequence entry for which tags differ: chr1 and tag M5 \
         has the two values: aaa and bbb."
    );
    let same_md5 = header("@SQ\tSN:chr1\tLN:100\tM5:aaa\tUR:y\n");
    let merged = merge_dictionaries(
        aligned.reference_sequences(),
        same_md5.reference_sequences(),
        &tags,
    )
    .expect("UR is not matched: the aligned value is kept");
    let mut out = sam::Header::default();
    *out.reference_sequences_mut() = merged;
    assert_eq!(
        header_lines(&out)[1..],
        ["@SQ\tSN:chr1\tLN:100\tM5:aaa\tUR:x"]
    );
}

#[test]
fn program_record_from_options() {
    let opts = options(&["PG=myal", "PG_VERSION=1.0", "PG_COMMAND=x y", "PG_NAME=nm"]);
    let aligned = header("@SQ\tSN:chr1\tLN:100\n@PG\tID:bwa\tPN:bwa\n");
    let reference = header("@SQ\tSN:chr1\tLN:100\n");
    let (merged, program) =
        merged_header(&header(""), &[aligned], &reference, &opts).expect("merged");
    assert_eq!(program.as_deref(), Some("myal"));
    assert_eq!(
        header_lines(&merged)[2..],
        ["@PG\tID:myal\tVN:1.0\tCL:x y\tPN:nm"]
    );
}

#[test]
fn program_record_from_single_aligned_pg() {
    let opts = options(&[]);
    let none = header("@SQ\tSN:chr1\tLN:100\n");
    let bwa = header("@SQ\tSN:chr1\tLN:100\n@PG\tID:bwa\tPN:bwa\tVN:0.7\tCL:bwa mem\n");
    let (merged, program) =
        merged_header(&header(""), &[none.clone(), bwa], &none, &opts).expect("merged");
    assert_eq!(program.as_deref(), Some("bwa"));
    assert_eq!(
        header_lines(&merged)[2..],
        ["@PG\tID:bwa\tPN:bwa\tVN:0.7\tCL:bwa mem"]
    );
}

#[test]
fn no_program_record_with_two_aligned_pg() {
    let opts = options(&[]);
    let two = header("@SQ\tSN:chr1\tLN:100\n@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\n");
    let reference = header("@SQ\tSN:chr1\tLN:100\n");
    let (merged, program) = merged_header(&header(""), &[two], &reference, &opts).expect("merged");
    assert_eq!(program, None);
    assert!(merged.programs().as_ref().is_empty());
}

#[test]
fn program_id_in_ubam_fails() {
    let opts = options(&[]);
    let bwa = header("@SQ\tSN:chr1\tLN:100\n@PG\tID:bwa\tPN:bwa\n");
    let ubam = header("@PG\tID:bwa\tPN:other\n");
    assert_eq!(
        message(merged_header(
            &ubam,
            std::slice::from_ref(&bwa),
            &bwa,
            &opts
        )),
        "Program Record ID already in use in unmapped BAM file."
    );
}

// Grouping.

#[test]
fn max_gaps_counts_elements() {
    let gapped = rec("r1", 0, 101, 60, "40M3D27M4D33M", 100, &[]);
    let ubam = vec![rec("r1", UNMAPPED, 0, 0, "*", 100, &[])];
    let (written, log) =
        run_walk(&options(&[]), None, ubam.clone(), vec![gapped.clone()]).expect("walk");
    assert!(log.is_empty());
    assert_eq!(summary(&written), [("r1".to_owned(), UNMAPPED, 0)]);
    let (written, log) =
        run_walk(&options(&["MAX_GAPS=-1"]), None, ubam, vec![gapped]).expect("walk");
    assert_eq!(log, ["fragment r1 101 0"]);
    assert_eq!(summary(&written), [("r1".to_owned(), 0, 101)]);
}

#[test]
fn hard_clips_softened_with_n_and_q2() {
    let mut clipped = rec("r1", 0, 101, 60, "10H20M5H", 20, &[]);
    hits::replace_hard_with_soft_clips(&mut clipped).expect("soften");
    assert_eq!(clipped.cigar().collect::<Vec<_>>(), cigar("10S20M5S"));
    let bases = clipped.bases();
    assert_eq!(bases.len(), 35);
    assert_eq!(&bases[..10], b"NNNNNNNNNN");
    assert_eq!(bases[10..30], [b'A'; 20]);
    assert_eq!(&bases[30..], b"NNNNN");
    assert_eq!(clipped.qualities()[..10], [2; 10]);
    assert_eq!(clipped.qualities()[10..30], [30; 20]);
    assert_eq!(clipped.qualities()[30..], [2; 5]);
    let mut one = rec("r1", 0, 101, 60, "5H", 0, &[]);
    hits::replace_hard_with_soft_clips(&mut one).expect("a lone H is the first element");
    assert_eq!(one.cigar().collect::<Vec<_>>(), cigar("5S"));
}

#[test]
fn mixed_paired_group_fails() {
    let aligned = vec![hit("r1", 0, 101, 60), hit("r1", PAIRED | FIRST, 201, 60)];
    let ubam = vec![unmapped("r1", 0)];
    assert_eq!(
        message(run_walk(&options(&[]), None, ubam, aligned)),
        "Got a mix of paired and unpaired alignments for read r1"
    );
}

#[test]
fn pair_flag_without_end_fails() {
    let aligned = vec![hit("r1", PAIRED, 101, 60)];
    let ubam = vec![unmapped("r1", 0)];
    assert_eq!(
        message(run_walk(&options(&[]), None, ubam, aligned)),
        "Read is marked as pair but neither first or second: r1"
    );
}

/// Two tied pairs of one name, every hit flagged primary, `HI` 1 and 2.
fn tied_pairs(name: &str, starts: [i32; 2]) -> Vec<RawRecord> {
    let mut records = Vec::new();
    for (i, start) in starts.into_iter().enumerate() {
        records.push(with_hi(hit(name, PAIRED | FIRST, start, 60), i as i64 + 1));
        records.push(with_hi(
            hit(name, PAIRED | SECOND | REVERSE, start + 200, 60),
            i as i64 + 1,
        ));
    }
    records
}

#[test]
fn best_mapq_ties_draw_from_random_1() {
    let mut aligned = tied_pairs("r00", [1001, 5001]);
    aligned.extend(tied_pairs("r01", [2001, 6001]));
    let ubam = vec![
        unmapped("r00", PAIRED | FIRST),
        unmapped("r00", PAIRED | SECOND),
        unmapped("r01", PAIRED | FIRST),
        unmapped("r01", PAIRED | SECOND),
    ];
    let (written, _) = run_walk(&options(&[]), None, ubam, aligned).expect("walk");
    let primary_starts: Vec<(String, i32)> = written
        .iter()
        .filter(|r| r.flags() & SECONDARY == 0 && r.flags() & FIRST != 0)
        .map(|r| (name(r), r.alignment_start()))
        .collect();
    assert_eq!(
        primary_starts,
        [("r00".to_owned(), 5001), ("r01".to_owned(), 2001)]
    );
    let records = tied_pairs("r00", [1001, 5001]);
    let mut hits = HitsForInsert {
        first: records.iter().step_by(2).cloned().map(Some).collect(),
        second: records
            .iter()
            .skip(1)
            .step_by(2)
            .cloned()
            .map(Some)
            .collect(),
        ..HitsForInsert::default()
    };
    let sam = |r: &RawRecord| name(r);
    pick_primary(Strategy::BestMapq, &mut hits, &mut JavaRandom::new(1), &sam).expect("pick");
    let his: Vec<Option<TagValue>> = hits
        .first
        .iter()
        .flatten()
        .map(|r| r.tag(*b"HI").expect("tags"))
        .collect();
    assert_eq!(his, [Some(TagValue::Int(0)), Some(TagValue::Int(1))]);
}

#[test]
fn best_mapq_staggered_group() {
    // The probe's r02: read 1 primary at 11001 and secondary at 51001,
    // read 2 primary at 11241, no HI. Each end has one primary: no draw.
    let mut hits = HitsForInsert {
        first: vec![
            Some(hit("r02", PAIRED | FIRST, 11001, 60)),
            Some(hit("r02", PAIRED | FIRST | SECONDARY, 51001, 10)),
        ],
        second: vec![Some(hit("r02", PAIRED | SECOND | REVERSE, 11241, 60))],
        ..HitsForInsert::default()
    };
    let sam = |r: &RawRecord| name(r);
    let mut random = JavaRandom::new(1);
    pick_primary(Strategy::BestMapq, &mut hits, &mut random, &sam).expect("pick");
    assert_eq!(hits.num_hits(), 3);
    assert_eq!(hits.second.len(), 3);
    assert!(hits.second[0].is_none() && hits.second[1].is_none());
    assert_eq!(hits.index_of_earliest_primary(), Some(0));
    let flags: Vec<Option<u16>> = (0..3)
        .map(|i| {
            hits.first_of_pair(i)
                .or(hits.second_of_pair(i))
                .map(RawRecord::flags)
        })
        .collect();
    assert_eq!(
        flags,
        [
            Some(PAIRED | FIRST),
            Some(PAIRED | FIRST | SECONDARY),
            Some(PAIRED | SECOND | REVERSE),
        ]
    );
    assert_eq!(random.next_int(), JavaRandom::new(1).next_int());
}

#[test]
fn earliest_fragment_on_pair_fails() {
    let aligned = vec![
        hit("r1", PAIRED | FIRST, 101, 60),
        hit("r1", PAIRED | FIRST | SECONDARY, 201, 60),
    ];
    let ubam = vec![unmapped("r1", 0)];
    let text = message(run_walk(
        &options(&["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"]),
        None,
        ubam,
        aligned,
    ));
    assert_eq!(
        text,
        "getFragment called for paired read: \
         r1\t65\tchr1\t101\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t??????????"
    );
}

#[test]
fn earliest_fragment_picks_the_first_aligned_base() {
    let mut hits = HitsForInsert {
        first: vec![
            Some(rec("f", SECONDARY, 101, 60, "5S5M", 10, &[])),
            Some(rec("f", REVERSE | SECONDARY, 301, 60, "8M2S", 10, &[])),
        ],
        ..HitsForInsert::default()
    };
    let sam = |r: &RawRecord| name(r);
    pick_primary(
        Strategy::EarliestFragment,
        &mut hits,
        &mut JavaRandom::new(1),
        &sam,
    )
    .expect("pick");
    assert_eq!(hits.index_of_earliest_primary(), Some(1));
}

#[test]
fn best_end_mapq_draws_at_one() {
    let mut hits = HitsForInsert {
        first: vec![
            Some(hit("r00", PAIRED | FIRST, 1001, 30)),
            Some(hit("r00", PAIRED | FIRST, 51001, 60)),
        ],
        second: vec![
            Some(hit("r00", PAIRED | SECOND, 1241, 60)),
            Some(hit("r00", PAIRED | SECOND, 9001, 60)),
        ],
        ..HitsForInsert::default()
    };
    let sam = |r: &RawRecord| name(r);
    let mut random = JavaRandom::new(1);
    pick_primary(Strategy::BestEndMapq, &mut hits, &mut random, &sam).expect("pick");
    let mut expected = JavaRandom::new(1);
    expected.next_int_bound(1);
    let second_draw = expected.next_int_bound(2);
    assert_eq!(random.next_int(), expected.next_int());
    assert_eq!(
        hits.first_of_pair(0).map(RawRecord::alignment_start),
        Some(51001)
    );
    let second_start = if second_draw == 0 { 1241 } else { 9001 };
    assert_eq!(
        hits.second_of_pair(0).map(RawRecord::alignment_start),
        Some(second_start)
    );
    assert_eq!(hits.second.len(), 3);
    assert!(hits.second[1].is_none());
    assert_eq!(hits.index_of_earliest_primary(), Some(0));
}

#[test]
fn most_distant_picks_longest_span() {
    let mut hits = HitsForInsert {
        first: vec![
            Some(hit("r02", PAIRED | FIRST, 11001, 60)),
            Some(hit("r02", PAIRED | FIRST | SECONDARY, 51001, 10)),
        ],
        second: vec![Some(hit("r02", PAIRED | SECOND, 11241, 60))],
        ..HitsForInsert::default()
    };
    let sam = |r: &RawRecord| name(r);
    pick_primary(
        Strategy::MostDistant,
        &mut hits,
        &mut JavaRandom::new(1),
        &sam,
    )
    .expect("pick");
    assert_eq!(
        hits.first_of_pair(0)
            .map(|r| (r.alignment_start(), r.flags() & SECONDARY)),
        Some((51001, 0))
    );
    assert_eq!(
        hits.first_of_pair(1).map(|r| r.flags() & SECONDARY),
        Some(SECONDARY)
    );
    assert_eq!(
        hits.second_of_pair(0).map(RawRecord::alignment_start),
        Some(11241)
    );
}

// The walk.

#[test]
fn emission_order() {
    let aligned = vec![
        with_hi(hit("r1", PAIRED | FIRST, 101, 60), 1),
        with_hi(hit("r1", PAIRED | FIRST | SECONDARY, 301, 0), 2),
        hit("r1", PAIRED | FIRST | SUPPLEMENTARY, 501, 60),
        with_hi(hit("r1", PAIRED | SECOND | REVERSE, 201, 60), 1),
        with_hi(hit("r1", PAIRED | SECOND | SECONDARY, 401, 0), 2),
        hit("r1", PAIRED | SECOND | SUPPLEMENTARY, 601, 60),
    ];
    let ubam = vec![
        unmapped("r1", PAIRED | FIRST),
        unmapped("r1", PAIRED | SECOND),
    ];
    let (written, log) = run_walk(&options(&[]), None, ubam, aligned).expect("walk");
    assert_eq!(
        log,
        [
            "pair r1 101 201",
            "pair r1 301 401",
            "supplemental r1 501 201",
            "supplemental r1 601 101",
        ]
    );
    let starts: Vec<i32> = written.iter().map(RawRecord::alignment_start).collect();
    assert_eq!(starts, [101, 201, 301, 401, 501, 601]);
}

#[test]
fn unmapped_end_written_for_primary_only() {
    let aligned = vec![
        hit("r1", PAIRED | FIRST, 101, 60),
        with_hi(hit("r1", PAIRED | FIRST | SECONDARY, 301, 0), 1),
    ];
    let ubam = vec![
        unmapped("r1", PAIRED | FIRST),
        unmapped("r1", PAIRED | SECOND),
    ];
    // The hit with HI sorts first; read 2 of that secondary hit stays
    // unmapped and is not written; read 2 of the primary hit is.
    let (written, _) = run_walk(&options(&[]), None, ubam, aligned).expect("walk");
    assert_eq!(
        summary(&written),
        [
            ("r1".to_owned(), PAIRED | FIRST | SECONDARY, 301),
            ("r1".to_owned(), PAIRED | FIRST, 101),
            ("r1".to_owned(), PAIRED | SECOND | UNMAPPED, 0),
        ]
    );
}

#[test]
fn ubam_pair_errors() {
    let cases: [(Vec<RawRecord>, &str); 4] = [
        (
            vec![
                unmapped("a", PAIRED | FIRST),
                unmapped("b", PAIRED | SECOND),
            ],
            "Second read from pair not found in unmapped bam: a, b",
        ),
        (
            vec![
                unmapped("a", PAIRED | SECOND),
                unmapped("a", PAIRED | SECOND),
            ],
            "First record in unmapped bam is not first of pair: a",
        ),
        (
            vec![unmapped("a", PAIRED | FIRST), unmapped("a", SECOND)],
            "Second record in unmapped bam is not marked as paired: a",
        ),
        (
            vec![unmapped("a", PAIRED | FIRST), unmapped("a", PAIRED | FIRST)],
            "Second record in unmapped bam is not second of pair: a",
        ),
    ];
    for (ubam, expected) in cases {
        assert_eq!(
            message(run_walk(&options(&[]), None, ubam, vec![])),
            expected
        );
    }
    let lone = message(run_walk(
        &options(&[]),
        None,
        vec![unmapped("z", PAIRED | FIRST)],
        vec![],
    ));
    assert!(lone.contains("its mate is missing"), "{lone}");
}

#[test]
fn one_trailing_group_dropped() {
    let ubam = vec![unmapped("r1", 0)];
    let aligned = vec![hit("r1", 0, 101, 60), hit("r9", 0, 201, 60)];
    let (written, _) = run_walk(&options(&[]), None, ubam, aligned).expect("walk");
    assert_eq!(summary(&written), [("r1".to_owned(), 0, 101)]);
}

#[test]
fn two_trailing_groups_fail() {
    let ubam = vec![unmapped("r1", 0)];
    let aligned = vec![
        hit("r1", 0, 101, 60),
        hit("r8", 0, 201, 60),
        hit("r9", 0, 301, 60),
    ];
    let error = run_walk(&options(&[]), None, ubam, aligned).expect_err("two groups left");
    assert_eq!(
        error.to_string(),
        "Reads remaining on alignment iterator: r9!"
    );
    assert!(walk::retryable(&error));
}

#[test]
fn aligned_behind_and_unsorted_are_retryable() {
    let behind = run_walk(
        &options(&[]),
        None,
        vec![unmapped("r2", 0), unmapped("r1", 0)],
        vec![hit("r1", 0, 101, 60), hit("r2", 0, 201, 60)],
    )
    .expect_err("behind");
    assert_eq!(
        behind.to_string(),
        "Aligned record iterator (r1) is behind the unmapped reads (r2)"
    );
    assert!(walk::retryable(&behind));
    let unsorted = run_walk(
        &options(&[]),
        None,
        vec![unmapped("r1", 0), unmapped("r2", 0)],
        vec![hit("r2", 0, 201, 60), hit("r1", 0, 101, 60)],
    )
    .expect_err("unsorted");
    assert!(walk::retryable(&unsorted));
    assert!(
        unsorted.to_string().starts_with(
            "Underlying iterator is not queryname sorted: r2\t0\tchr1\t201\t60\t10M\t*\t0\t0\t"
        ),
        "{unsorted}"
    );
    assert!(!walk::retryable(&Error::Metric(
        "Got a mix of paired and unpaired alignments for read r1".to_owned()
    )));
}

#[test]
fn aligned_reads_only_drops_unaligned() {
    let ubam = vec![unmapped("r1", 0), unmapped("r2", 0)];
    let aligned = vec![hit("r1", 0, 101, 60)];
    let (written, _) =
        run_walk(&options(&["ALIGNED_READS_ONLY=true"]), None, ubam, aligned).expect("walk");
    assert_eq!(summary(&written), [("r1".to_owned(), 0, 101)]);
}

#[test]
fn secondary_dropped_at_sink() {
    let ubam = vec![unmapped("r1", 0)];
    let aligned = vec![
        hit("r1", 0, 101, 60),
        hit("r1", SECONDARY, 301, 0),
        hit("r1", SUPPLEMENTARY, 501, 60),
    ];
    let (written, log) = run_walk(
        &options(&["INCLUDE_SECONDARY_ALIGNMENTS=false"]),
        None,
        ubam,
        aligned,
    )
    .expect("walk");
    assert_eq!(log.len(), 3);
    assert_eq!(
        summary(&written),
        [
            ("r1".to_owned(), 0, 101),
            ("r1".to_owned(), SUPPLEMENTARY, 501),
        ]
    );
}

#[test]
fn pg_tag_on_every_ubam_record() {
    let ubam = vec![unmapped("r1", 0), unmapped("r2", 0)];
    let aligned = vec![hit("r1", 0, 101, 60)];
    let (written, _) =
        run_walk(&options(&[]), Some("bwa"), ubam.clone(), aligned.clone()).expect("walk");
    assert_eq!(written.len(), 2);
    for record in &written {
        assert_eq!(
            record.tag(*b"PG").expect("tags"),
            Some(TagValue::String(b"bwa".to_vec()))
        );
    }
    let (written, _) = run_walk(
        &options(&["ADD_PG_TAG_TO_READS=false"]),
        Some("bwa"),
        ubam,
        aligned,
    )
    .expect("walk");
    assert!(
        written
            .iter()
            .all(|r| r.tag(*b"PG").expect("tags").is_none())
    );
}

#[test]
fn r1_r2_strip_names_and_interleave() {
    let read1 = Records::of(vec![unmapped("a/1", 0), unmapped("c/1", 0)]);
    let read2 = Records::of(vec![unmapped("a/2", 0), unmapped("b/2", 0)]);
    let mut ends = SeparateEnds::new(Box::new(read1), Box::new(read2)).expect("ends");
    let mut got = Vec::new();
    let mut record = RawRecord::default();
    while ends.next_record(&mut record).expect("next") {
        got.push((name(&record), record.flags() & (PAIRED | FIRST | SECOND)));
    }
    assert_eq!(
        got,
        [
            ("a".to_owned(), PAIRED | FIRST),
            ("a".to_owned(), PAIRED | SECOND),
            ("b".to_owned(), PAIRED | SECOND),
            ("c".to_owned(), PAIRED | FIRST),
        ]
    );
}

// Files: the retry and the sinks.

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-merge-bam-alignment-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch");
    dir
}

/// `ref.fa` of chr1 (1000 bases) with its `.fai` and `.dict`.
fn reference(dir: &Path) -> PathBuf {
    let fasta = dir.join("ref.fa");
    let bases = "ACGT".repeat(250);
    std::fs::write(&fasta, format!(">chr1\n{bases}\n")).expect("fasta");
    std::fs::write(dir.join("ref.fa.fai"), "chr1\t1000\t6\t1000\t1001\n").expect("fai");
    std::fs::write(dir.join("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("dict");
    fasta
}

fn sam_record(name: &str, flag: u16, pos: i32, cigar: &str) -> String {
    let (rname, mapq) = if flag & UNMAPPED != 0 {
        ("*", 0)
    } else {
        ("chr1", 60)
    };
    format!("{name}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n")
}

const UBAM_HEADER: &str = "@HD\tVN:1.6\tSO:queryname\n@RG\tID:rg1\tSM:s\n";
const ALIGNED_HEADER: &str = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n";

/// Write the `ubam` and `aligned` SAM bodies under `dir`; the options of a
/// run into `dir/o.sam`.
fn files(dir: &Path, ubam: &str, aligned: &str, extra: &[&str]) -> Options {
    let fasta = reference(dir);
    std::fs::write(dir.join("u.sam"), format!("{UBAM_HEADER}{ubam}")).expect("ubam");
    std::fs::write(dir.join("a.sam"), format!("{ALIGNED_HEADER}{aligned}")).expect("aligned");
    let args = [
        format!("UNMAPPED_BAM={}", dir.join("u.sam").display()),
        format!("ALIGNED_BAM={}", dir.join("a.sam").display()),
        format!("OUTPUT={}", dir.join("o.sam").display()),
        format!("R={}", fasta.display()),
        format!("TMP_DIR={}", dir.display()),
    ];
    let mut all: Vec<&str> = args.iter().map(String::as_str).collect();
    all.extend_from_slice(extra);
    parse(&all).expect("options")
}

/// The records of the output SAM as `name flag reference position`.
fn body(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .expect("output")
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').take(4).collect::<Vec<_>>().join(" "))
        .collect()
}

#[test]
fn aligned_behind_retries_sorted() {
    let dir = scratch("retry");
    let ubam = [sam_record("r1", 4, 0, "*"), sam_record("r2", 4, 0, "*")].concat();
    let aligned = [
        sam_record("r2", 0, 201, "10M"),
        sam_record("r1", 0, 101, "10M"),
    ]
    .concat();
    let opts = files(&dir, &ubam, &aligned, &["SO=queryname"]);
    let counts = run_with(&opts, &mut Recording::default()).expect("the retry sorts");
    assert_eq!(
        counts,
        Counts {
            aligned: 2,
            unmapped: 0
        }
    );
    assert_eq!(body(&opts.output), ["r1 0 chr1 101", "r2 0 chr1 201"]);
    std::fs::remove_file(&opts.output).expect("remove the first output");
    let behind = [sam_record("r2", 4, 0, "*"), sam_record("r1", 4, 0, "*")].concat();
    let sorted = [
        sam_record("r1", 0, 101, "10M"),
        sam_record("r2", 0, 201, "10M"),
    ]
    .concat();
    let opts = files(&dir, &behind, &sorted, &["SO=queryname"]);
    assert_eq!(
        message(run_with(&opts, &mut Recording::default())),
        "Aligned record iterator (r1) is behind the unmapped reads (r2)"
    );
    assert!(!opts.output.exists(), "a failed run leaves no file");
}

#[test]
fn retry_continues_random() {
    let dir = scratch("random");
    let ubam = [
        sam_record("r00", 4, 0, "*"),
        sam_record("r01", 4, 0, "*"),
        sam_record("r02", 4, 0, "*"),
    ]
    .concat();
    let tied = [
        sam_record("r00", 0, 101, "10M"),
        sam_record("r00", 0, 501, "10M"),
    ]
    .concat();
    let primary = |lines: &[String]| -> String {
        lines
            .iter()
            .find(|l| l.starts_with("r00 0 "))
            .cloned()
            .expect("a primary r00")
    };
    let sorted = [
        tied.clone(),
        sam_record("r01", 0, 201, "10M"),
        sam_record("r02", 0, 301, "10M"),
    ]
    .concat();
    let opts = files(&dir, &ubam, &sorted, &["SO=queryname"]);
    run_with(&opts, &mut Recording::default()).expect("sorted run");
    assert_eq!(primary(&body(&opts.output)), "r00 0 chr1 501");
    let unsorted = [
        tied,
        sam_record("r02", 0, 301, "10M"),
        sam_record("r01", 0, 201, "10M"),
    ]
    .concat();
    let opts = files(&dir, &ubam, &unsorted, &["SO=queryname"]);
    run_with(&opts, &mut Recording::default()).expect("the retry sorts");
    assert_eq!(primary(&body(&opts.output)), "r00 0 chr1 101");
}

#[test]
fn ubam_pipe_cannot_retry() {
    let dir = scratch("pipe");
    let aligned = [
        sam_record("r2", 0, 201, "10M"),
        sam_record("r1", 0, 101, "10M"),
    ]
    .concat();
    let mut opts = files(&dir, "", &aligned, &["SO=queryname"]);
    let fifo = dir.join("u.fifo");
    let made = std::process::Command::new("mkfifo")
        .arg(&fifo)
        .status()
        .expect("mkfifo");
    assert!(made.success());
    let text = format!(
        "{UBAM_HEADER}{}{}",
        sam_record("r1", 4, 0, "*"),
        sam_record("r2", 4, 0, "*")
    );
    let writer_path = fifo.clone();
    let writer = std::thread::spawn(move || {
        use std::io::Write;
        if let Ok(mut file) = std::fs::OpenOptions::new().write(true).open(&writer_path) {
            let _ = file.write_all(text.as_bytes());
        }
    });
    opts.unmapped_bam = fifo;
    let text = message(run_with(&opts, &mut Recording::default()));
    writer.join().expect("writer");
    assert!(
        text.starts_with(
            "Input is not regular file, cannot sort and restart. Please queryname sort the \
             input prior to piping it in. Underlying iterator is not queryname sorted: "
        ),
        "{text}"
    );
    assert!(!opts.output.exists());
}

#[test]
fn missing_dict_fails() {
    let dir = scratch("dict");
    let opts = files(&dir, "", "", &[]);
    std::fs::remove_file(dir.join("ref.dict")).expect("remove the .dict");
    let text = message(run_with(&opts, &mut Recording::default()));
    assert!(
        text.contains("Could not find dictionary next to reference file file:///"),
        "{text}"
    );
}

#[test]
fn coordinate_sink_is_stable() {
    let dir = scratch("stable");
    let opts = files(&dir, "", "", &["MAX_RECORDS_IN_RAM=1"]);
    let header = header(ALIGNED_HEADER);
    let temp = TempDir::new(Some(&dir), "merge-bam-alignment");
    let mut sink = Sink::new(&opts, &header, &temp).expect("sink");
    for tag in [3i64, 1, 2] {
        let record = rec(
            "same",
            0,
            101,
            60,
            "10M",
            10,
            &[(*b"XA", TagValue::Int(tag))],
        );
        sink.add(record, 1).expect("add");
    }
    sink.add(rec("early", 0, 11, 60, "10M", 10, &[]), 1)
        .expect("add");
    let mut fixed = 0;
    sink.finish(&header, &opts, &mut |_| {
        fixed += 1;
        Ok(())
    })
    .expect("finish");
    assert_eq!(fixed, 4);
    let tags: Vec<String> = std::fs::read_to_string(&opts.output)
        .expect("output")
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| {
            let fields: Vec<&str> = l.split('\t').collect();
            format!("{} {}", fields[0], fields.get(11).copied().unwrap_or(""))
        })
        .collect();
    assert_eq!(
        tags,
        ["early ", "same XA:i:3", "same XA:i:1", "same XA:i:2"]
    );
}

#[test]
fn duplicate_order_fails_presorted_check() {
    let dir = scratch("duplicate");
    let opts = files(&dir, "", "", &["SO=duplicate"]);
    let header = header(ALIGNED_HEADER);
    let temp = TempDir::new(Some(&dir), "merge-bam-alignment");
    let mut sink = Sink::new(&opts, &header, &temp).expect("sink");
    sink.add(rec("r06", UNMAPPED, 0, 0, "*", 10, &[]), 1)
        .expect("first record");
    let text = message(sink.add(rec("r07", 0, 101, 60, "10M", 10, &[]), 1));
    let line = "r07\t0\tchr1\t101\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t??????????";
    let absolute = std::path::absolute(&opts.output).expect("absolute");
    assert_eq!(
        text,
        format!(
            "Alignments added out of order in SAMFileWriterImpl.addAlignment for file://{}. \
             Sort order is duplicate. Offending records are at [{line}] and [{line}]",
            absolute.display()
        )
    );
    drop(sink);
    assert!(!opts.output.exists());
}
