use std::path::{Path, PathBuf};

use super::*;
use crate::registry::Tool;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fastq")
        .join(name)
}

fn args(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| (*s).to_owned()).collect()
}

fn options(list: &[&str]) -> Result<Options> {
    let inv = TOOL.parse(&args(list))?;
    Options::from_invocation(&inv)
}

fn single(extra: &[&str]) -> Vec<String> {
    let fq = fixture("single.fastq");
    let mut all = vec![
        format!("FASTQ={}", fq.display()),
        "OUTPUT=/nonexistent/out.bam".to_owned(),
        "SAMPLE_NAME=s1".to_owned(),
    ];
    all.extend(extra.iter().map(|s| (*s).to_owned()));
    all
}

fn records(converter: &mut Converter) -> Result<Vec<RawRecord>> {
    let mut out = Vec::new();
    let mut record = RawRecord::default();
    while converter.next(&mut record)? {
        out.push(record.clone());
    }
    Ok(out)
}

fn convert(list: &[String]) -> Result<(sam::Header, Vec<RawRecord>)> {
    let inv = TOOL.parse(list)?;
    let opts = Options::from_invocation(&inv)?;
    let mut converter = Converter::new(&opts)?;
    let header = converter.header();
    Ok((header, records(&mut converter)?))
}

fn text(header: &sam::Header) -> String {
    String::from_utf8(crate::sam_text::header_text(header, true)).unwrap()
}

#[test]
fn read_names_are_cut_at_the_first_space_and_lose_every_mate_suffix() {
    assert_eq!(sam_read_name(b"r1/1 desc"), b"r1");
    assert_eq!(sam_read_name(b"q/1/2"), b"q");
    assert_eq!(sam_read_name(b"q/2/1/2"), b"q");
    assert_eq!(sam_read_name(b"q/3"), b"q/3");
    assert_eq!(sam_read_name(b"a\tb c"), b"a\tb");
    assert_eq!(sam_read_name(b"x"), b"x");
    assert_eq!(sam_read_name(b" x"), b"");
}

#[test]
fn the_header_holds_hd_one_read_group_in_picard_order_and_the_comments() {
    let list = single(&[
        "READ_GROUP_NAME=rg7",
        "LIBRARY_NAME=lib",
        "PLATFORM=ILLUMINA",
        "PLATFORM_UNIT=pu",
        "SEQUENCING_CENTER=bi",
        "PREDICTED_INSERT_SIZE=300",
        "DESCRIPTION=desc",
        "RUN_DATE=2024-01-02",
        "PLATFORM_MODEL=nova",
        "PROGRAM_GROUP=pg",
        "COMMENT=first",
        "COMMENT=second",
    ]);
    let (header, _) = convert(&list).unwrap();
    assert_eq!(
        text(&header),
        "@HD\tVN:1.6\tSO:queryname\n\
         @RG\tID:rg7\tSM:s1\tLB:lib\tPL:ILLUMINA\tPU:pu\tCN:bi\tPI:300\tDS:desc\t\
         DT:2024-01-02T00:00:00+0000\tPM:nova\tPG:pg\n\
         @CO\tfirst\n@CO\tsecond\n"
    );
}

#[test]
fn every_sort_order_is_written_in_the_header() {
    for order in ["unsorted", "queryname", "coordinate", "duplicate"] {
        let (header, _) = convert(&single(&[&format!("SORT_ORDER={order}")])).unwrap();
        assert!(
            text(&header).starts_with(&format!("@HD\tVN:1.6\tSO:{order}\n@RG\tID:A\tSM:s1\n")),
            "{order}: {}",
            text(&header)
        );
    }
}

#[test]
fn unpaired_records_are_unmapped_with_the_read_group_tag() {
    let (_, records) = convert(&single(&[])).unwrap();
    assert_eq!(records.len(), 4);
    let first = &records[0];
    assert_eq!(first.name(), b"M1:7:FC1:1:1101:9000:9000");
    assert_eq!(first.flags(), 4);
    assert_eq!(first.reference_id(), -1);
    assert_eq!(first.alignment_start(), 0);
    assert_eq!(first.mate_reference_id(), -1);
    assert_eq!(first.template_length(), 0);
    assert!(first.qualities().iter().all(|&q| q == b':' - 33));
    let tags = first.tags().unwrap();
    assert_eq!(
        tags.get(*b"RG").and_then(TagValue::as_str),
        Some(b"A".as_slice())
    );
}

#[test]
fn paired_records_come_first_then_second_with_flags_77_and_141() {
    let list = vec![
        format!("FASTQ={}", fixture("suffix_1.fastq").display()),
        format!("FASTQ2={}", fixture("suffix_2.fastq").display()),
        "OUTPUT=/nonexistent/out.bam".to_owned(),
        "SAMPLE_NAME=s1".to_owned(),
    ];
    let (_, records) = convert(&list).unwrap();
    assert_eq!(records.len(), 136);
    assert_eq!(records[0].name(), b"s0");
    assert_eq!(records[0].flags(), 77);
    assert_eq!(records[1].name(), b"s0");
    assert_eq!(records[1].flags(), 141);
    assert_eq!(records[2].name(), b"s1");
}

#[test]
fn paired_names_that_differ_fail_with_picards_sentence() {
    let list = vec![
        format!("FASTQ={}", fixture("pair_1.fastq").display()),
        format!("FASTQ2={}", fixture("names_differ_2.fastq").display()),
        "OUTPUT=/nonexistent/out.bam".to_owned(),
        "SAMPLE_NAME=s1".to_owned(),
    ];
    let error = convert(&list).unwrap_err().to_string();
    assert!(
        error.starts_with("In paired mode, read name 1 ("),
        "{error}"
    );
}

#[test]
fn phred64_and_solexa_are_detected_and_converted() {
    let list = vec![
        format!("FASTQ={}", fixture("phred64.fastq").display()),
        "OUTPUT=/nonexistent/out.bam".to_owned(),
        "SAMPLE_NAME=s1".to_owned(),
    ];
    let (_, records) = convert(&list).unwrap();
    assert_eq!(records[0].qualities()[0], 0);
    assert_eq!(records[0].qualities()[29], 29);

    let list = vec![
        format!("FASTQ={}", fixture("solexa.fastq").display()),
        "OUTPUT=/nonexistent/out.bam".to_owned(),
        "SAMPLE_NAME=s1".to_owned(),
        "QUALITY_FORMAT=Solexa".to_owned(),
    ];
    let (_, records) = convert(&list).unwrap();
    // Below `@` the table gives 0, as Picard's does; `@` is Solexa 0, Phred 3.
    assert_eq!(records[0].qualities()[0], 0);
    assert_eq!(records[0].qualities()[5], 3);
}

#[test]
fn a_quality_outside_min_q_and_max_q_fails_naming_the_whole_header() {
    let error = convert(&single(&["MIN_Q=30"])).unwrap_err().to_string();
    assert_eq!(
        error,
        "Base quality 25 is not in the range 30..93 for read M1:7:FC1:1:1101:9000:9000"
    );
}

#[test]
fn the_usage_checks_come_in_picards_order() {
    let error = |extra: &[&str]| {
        options(&single(extra).iter().map(String::as_str).collect::<Vec<_>>())
            .unwrap_err()
            .to_string()
    };
    assert_eq!(error(&["MIN_Q=-1"]), "MIN_Q must be >= 0");
    assert_eq!(error(&["MAX_Q=94"]), "MAX_Q must be <= 93");
    assert_eq!(
        error(&["QUALITY_FORMAT=standard"]),
        "'standard' is not a valid value for FastqQualityFormat."
    );
    assert_eq!(
        error(&["PREDICTED_INSERT_SIZE=abc"]),
        "Problem constructing Integer from the string 'abc'."
    );
    assert_eq!(
        error(&["RUN_DATE=junk"]),
        "Problem constructing Iso8601Date from the string 'junk'."
    );
    assert!(error(&["SORT_ORDER=unknown"]).contains("SORT_ORDER=unknown"));
    assert!(error(&["SORT_ORDER=bogus"]).contains("'bogus' is not a valid value for SortOrder"));
    let missing = options(&[
        &format!("FASTQ={}", fixture("single.fastq").display()),
        "OUTPUT=/x/out.bam",
    ])
    .unwrap_err()
    .to_string();
    assert_eq!(missing, "Option 'SAMPLE_NAME' is required.");
}

#[test]
fn an_empty_fastq_needs_allow_empty_fastq() {
    let empty = |extra: &[&str]| {
        let mut list = vec![
            format!("FASTQ={}", fixture("empty.fastq").display()),
            "OUTPUT=/nonexistent/out.bam".to_owned(),
            "SAMPLE_NAME=s1".to_owned(),
        ];
        list.extend(extra.iter().map(|s| (*s).to_owned()));
        convert(&list)
    };
    assert_eq!(
        empty(&[]).unwrap_err().to_string(),
        "Input fastq is empty. Set ALLOW_EMPTY_FASTQ if you still want to write out a file \
         with no reads."
    );
    let (_, records) = empty(&["ALLOW_EMPTY_FASTQ=true"]).unwrap();
    assert!(records.is_empty());
}

#[test]
fn sequential_fastqs_stop_at_the_first_missing_number() {
    let list = vec![
        format!("FASTQ={}", fixture("x_001.fastq").display()),
        "OUTPUT=/nonexistent/out.bam".to_owned(),
        "SAMPLE_NAME=s1".to_owned(),
        "USE_SEQUENTIAL_FASTQS=true".to_owned(),
    ];
    let (_, records) = convert(&list).unwrap();
    assert_eq!(records.len(), 4);
    let files = sequential_files(&fixture("x_001.fastq")).unwrap();
    assert_eq!(files.len(), 2);
    let error = sequential_files(&fixture("single.fastq"))
        .unwrap_err()
        .to_string();
    assert!(
        error.starts_with(
            "Could not parse the FASTQ extension (expected '_001' + '[FASTQ, \
                           FASTQ_GZ, FQ, FQ_GZ, BFQ]'): "
        ),
        "{error}"
    );
}

#[test]
fn bases_are_upper_cased_and_a_base_a_bam_cannot_hold_fails() {
    let rec = FastqRecord {
        name: b"a".to_vec(),
        bases: b"acgt.".to_vec(),
        quality_header: Vec::new(),
        qualities: b"IIIII".to_vec(),
    };
    let mut built = Build::for_tests();
    let record = built.record(&rec, b"a", 0).unwrap();
    assert_eq!(record.bases(), b"ACGTN");
    let bad = FastqRecord {
        bases: b"AXGT".to_vec(),
        qualities: b"IIII".to_vec(),
        ..rec.clone()
    };
    assert_eq!(
        built.record(&bad, b"a", 0).unwrap_err().to_string(),
        "Bad base passed to charToCompressedBaseLow: X(88) in read: a"
    );
    let tab = FastqRecord {
        name: b"a\tb c".to_vec(),
        ..rec
    };
    assert!(
        built
            .record(&tab, b"a\tb", 0)
            .unwrap_err()
            .to_string()
            .contains("tab"),
    );
}

#[test]
fn the_tool_is_registered_without_input() {
    let tool: &Tool = &TOOL;
    assert!(!tool.takes_input());
    assert_eq!(
        tool.value_options().take(2).collect::<Vec<_>>(),
        ["FASTQ", "FASTQ2"]
    );
}
