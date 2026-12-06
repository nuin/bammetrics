//! `SamToFastq` and `SamToFastqWithTags` on records built here, each
//! expectation from Picard 3.5.0 (spec-SamToFastq probes).

use std::path::{Path, PathBuf};

use noodles::sam;

use super::*;
use crate::bam_raw::{Fields, Tags};

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-s2f-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch");
    dir
}

fn header(text: &str) -> sam::Header {
    text.parse().expect("header")
}

const RICH_HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:1000\n\
                           @RG\tID:r1\tSM:s\tPU:fc 1/x:y\n@RG\tID:r2\tSM:s\tPU:u2\n";

type Tag = ([u8; 2], TagValue);

/// A record: name, flags, bases, qualities as phred+33 text (`*` none),
/// tags.
fn record(name: &str, flags: u16, bases: &str, quals: &str, tags: Vec<Tag>) -> RawRecord {
    let qualities: Option<Vec<u8>> =
        (quals != "*").then(|| quals.bytes().map(|q| q - 33).collect());
    let tags = Tags::from_unsorted(tags);
    let bases = if bases == "*" {
        b"".as_slice()
    } else {
        bases.as_bytes()
    };
    RawRecord::from_fields(&Fields {
        name: name.as_bytes(),
        flags,
        reference_id: -1,
        alignment_start: 0,
        mapping_quality: 0,
        cigar: &[],
        mate_reference_id: -1,
        mate_alignment_start: 0,
        template_length: 0,
        bases,
        qualities: qualities.as_deref(),
        tags: &tags,
    })
    .expect("record")
}

fn rg(id: &str) -> Tag {
    (*b"RG", TagValue::String(id.as_bytes().to_vec()))
}

fn int(tag: &[u8; 2], value: i64) -> Tag {
    (*tag, TagValue::Int(value))
}

fn text(tag: &[u8; 2], value: &str) -> Tag {
    (*tag, TagValue::String(value.as_bytes().to_vec()))
}

fn options(tool: &Tool, args: &[String]) -> Result<Options> {
    let mut all = vec!["I=unused.bam".to_owned()];
    all.extend(args.iter().cloned());
    let inv = tool.parse(&all)?;
    let tags = if tool.name == WITH_TAGS_TOOL.name {
        Some(WithTagsOptions::from_invocation(&inv)?)
    } else {
        None
    };
    Options::from_invocation(&inv, tags)
}

/// Run the sink over `records` with `args`, the file options under `dir`.
fn convert(
    tool: &Tool,
    dir: &Path,
    args: &[&str],
    head: &str,
    records: &[RawRecord],
) -> Result<Vec<PathBuf>> {
    let args: Vec<String> = args
        .iter()
        .map(|a| match a.split_once('=') {
            Some((key, value)) if matches!(key, "F" | "F2" | "FU" | "ODIR") => {
                format!("{key}={}", dir.join(value).display())
            }
            _ => (*a).to_owned(),
        })
        .collect();
    let opts = options(tool, &args)?;
    let mut sink = Sink::new(&opts, &header(head))?;
    for r in records {
        sink.accept(r)?;
    }
    sink.finish()
}

fn read(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap_or_else(|_| panic!("{name} written"))
}

fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

fn heads(text: &str) -> Vec<&str> {
    text.lines().filter(|l| l.starts_with('@')).collect()
}

/// The records of the spec's `rich.sam`.
fn rich() -> Vec<RawRecord> {
    let tags = |id: &str, xt: Option<i64>, cr: &str, ur: &str| {
        let mut tags = vec![rg(id), text(b"CR", cr), text(b"UR", ur)];
        tags.extend(xt.map(|v| int(b"XT", v)));
        tags
    };
    vec![
        record(
            "p1",
            65,
            "AACCGGTTNR",
            "ABCDEFGHIJ",
            tags("r1", Some(6), "ACGT", "GG"),
        ),
        record(
            "p1",
            145,
            "TTGCAANCGA",
            "0123456789",
            tags("r1", Some(4), "TTTT", "CC"),
        ),
        record(
            "u1",
            0,
            "ACGTTGCAAC",
            "%%%%%IIIII",
            tags("r1", Some(3), "A", "C"),
        ),
        record(
            "u2",
            16,
            "ACGTTGCAAC",
            "IIIII%%%%%",
            tags("r2", Some(3), "G", "T"),
        ),
        record("nq", 4, "ACGTA", "*", tags("r2", None, "AA", "TT")),
        record("qf", 512, "GGGGG", "IIIII", tags("r1", None, "AA", "TT")),
        record("sc", 256, "CCCCC", "IIIII", tags("r1", None, "AA", "TT")),
        record("sp", 2048, "TTTTT", "IIIII", tags("r1", None, "AA", "TT")),
        record(
            "p2",
            129,
            "ACGTACGTAC",
            "IIIIII####",
            tags("r2", Some(11), "C", "A"),
        ),
        record(
            "p2",
            65,
            "CATGCATGCA",
            "III#######",
            tags("r2", Some(1), "C", "A"),
        ),
    ]
}

#[test]
fn pairs_as_they_complete_unpaired_at_once() {
    let dir = scratch("pairs");
    let files = convert(&TOOL, &dir, &["F=a.fq", "F2=b.fq"], RICH_HEADER, &rich()).expect("runs");
    assert_eq!(files.len(), 2);
    assert_eq!(
        read(&dir, "a.fq"),
        "@p1/1\nAACCGGTTNR\n+\nABCDEFGHIJ\n@u1\nACGTTGCAAC\n+\n%%%%%IIIII\n\
         @u2\nGTTGCAACGT\n+\n%%%%%IIIII\n@nq\nACGTA\n+\n*\n@p2/1\nCATGCATGCA\n+\nIII#######\n"
    );
    // The reverse-strand mate is reverse complemented, `N` kept, the
    // qualities reversed.
    assert_eq!(
        read(&dir, "b.fq"),
        "@p1/2\nTCGNTTGCAA\n+\n9876543210\n@p2/2\nACGTACGTAC\n+\nIIIIII####\n"
    );
}

#[test]
fn unpaired_fastq_interleave_and_re_reverse() {
    let dir = scratch("modes");
    let args = ["F=a.fq", "F2=b.fq", "FU=u.fq"];
    convert(&TOOL, &dir, &args, RICH_HEADER, &rich()).expect("runs");
    assert_eq!(heads(&read(&dir, "u.fq")), ["@u1", "@u2", "@nq"]);
    let args = ["F=i.fq", "INTERLEAVE=true", "RE_REVERSE=false"];
    convert(&TOOL, &dir, &args, RICH_HEADER, &rich()).expect("runs");
    let interleaved = read(&dir, "i.fq");
    assert!(
        interleaved
            .starts_with("@p1/1\nAACCGGTTNR\n+\nABCDEFGHIJ\n@p1/2\nTTGCAANCGA\n+\n0123456789\n")
    );
    assert!(interleaved.contains("@u2\nACGTTGCAAC\n+\nIIIII%%%%%\n"));
}

#[test]
fn a_pair_without_second_end_fastq_fails_and_leaves_nothing() {
    let dir = scratch("nof2");
    let error = convert(&TOOL, &dir, &["F=a.fq"], RICH_HEADER, &rich()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Input contains paired reads but no SECOND_END_FASTQ specified."
    );
    assert!(listing(&dir).is_empty(), "{:?}", listing(&dir));
}

#[test]
fn non_pf_and_non_primary_records_when_asked() {
    let dir = scratch("nonpf");
    let unpaired = |extra: &[&str]| {
        let mut args = vec!["F=a.fq", "F2=b.fq", "FU=u.fq"];
        args.extend(extra);
        convert(&TOOL, &dir, &args, RICH_HEADER, &rich()).expect("runs");
        heads(&read(&dir, "u.fq"))
            .into_iter()
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    assert_eq!(unpaired(&[]), ["@u1", "@u2", "@nq"]);
    assert_eq!(
        unpaired(&["NON_PF=true", "INCLUDE_NON_PRIMARY_ALIGNMENTS=true"]),
        ["@u1", "@u2", "@nq", "@qf", "@sc", "@sp"]
    );
}

#[test]
fn clipping_actions_in_stored_orientation() {
    let dir = scratch("clip");
    let ends = |action: &str, min: &str| {
        let action = format!("CLIP_ACT={action}");
        let min = format!("CLIP_MIN={min}");
        let args = ["F=a.fq", "F2=b.fq", "CLIP_ATTR=XT", &action, &min];
        convert(&TOOL, &dir, &args, RICH_HEADER, &rich()).expect("runs");
        (read(&dir, "a.fq"), read(&dir, "b.fq"))
    };
    let (a, b) = ends("X", "0");
    // p1/1 forward, XT 6: five bases kept.
    assert!(a.starts_with("@p1/1\nAACCG\n+\nABCDE\n"), "{a}");
    // p1/2 reverse, XT 4: the last three stored bases kept, then reversed.
    assert!(b.starts_with("@p1/2\nTCG\n+\n987\n"), "{b}");
    // p2/1 XT 1: nothing left.
    assert!(a.contains("@p2/1\n\n+\n\n"), "{a}");
    let (a, _) = ends("N", "0");
    assert!(a.starts_with("@p1/1\nAACCGNNNNN\n+\nABCDEFGHIJ\n"), "{a}");
    let (a, _) = ends("2", "0");
    assert!(a.starts_with("@p1/1\nAACCGGTTNR\n+\nABCDE#####\n"), "{a}");
    // `CLIP_MIN` 8 moves a point of 6 to 8, which keeps 7 bases.
    let (a, _) = ends("X", "8");
    assert!(a.starts_with("@p1/1\nAACCGGT\n+\nABCDEFG\n"), "{a}");
}

#[test]
fn clip_errors_name_the_record() {
    let dir = scratch("cliperr");
    let run = |xt: Tag, action: &str| {
        let records = [record("r", 4, "ACGTACGTAC", "IIIIIIIIII", vec![xt])];
        let action = format!("CLIP_ACT={action}");
        let args = ["F=a.fq", "CLIP_ATTR=XT", &action];
        convert(&TOOL, &dir, &args, RICH_HEADER, &records).map_err(|e| e.to_string())
    };
    let error = run(int(b"XT", 12), "X").unwrap_err();
    assert!(
        error.contains("record r") && error.contains("Range [0, 11) out of bounds for length 10"),
        "{error}"
    );
    let error = run(text(b"XT", "6"), "X").unwrap_err();
    assert!(error.contains("java.lang.String"), "{error}");
    let error = run(int(b"XT", 3), "100").unwrap_err();
    assert!(error.contains("Cannot encode phred score: 100"), "{error}");
    assert!(listing(&dir).is_empty());
    // `(byte) 300` is 44: `M`.
    run(int(b"XT", 3), "300").expect("runs");
    assert_eq!(read(&dir, "a.fq"), "@r\nACGTACGTAC\n+\nIIMMMMMMMM\n");
}

#[test]
fn trims_quality_and_max_bases() {
    let dir = scratch("trim");
    let records = [record("r", 4, "ACGTACGTAC", "IIIII#####", vec![])];
    let one = |extra: &str| {
        convert(&TOOL, &dir, &["F=a.fq", extra], RICH_HEADER, &records)
            .map(|_| read(&dir, "a.fq"))
            .map_err(|e| e.to_string())
    };
    assert_eq!(one("R1_TRIM=3").unwrap(), "@r\nTACGTAC\n+\nII#####\n");
    assert_eq!(one("Q=20").unwrap(), "@r\nACGTA\n+\nIIIII\n");
    // QUALITY=0 cuts every read to one base.
    assert_eq!(one("Q=0").unwrap(), "@r\nA\n+\nI\n");
    assert_eq!(one("R1_MAX_BASES=4").unwrap(), "@r\nACGT\n+\nIIII\n");
    assert_eq!(one("R1_MAX_BASES=0").unwrap(), "@r\n\n+\n\n");
    let error = one("R1_TRIM=11").unwrap_err();
    assert!(
        error.contains("Range [11, 10) out of bounds for length 10"),
        "{error}"
    );
}

#[test]
fn unpaired_mates_by_stringency() {
    let dir = scratch("mates");
    let records = [
        record("m", 65, "ACGT", "IIII", vec![]),
        record("u", 4, "ACGT", "IIII", vec![]),
    ];
    let error = convert(&TOOL, &dir, &["F=a.fq", "F2=b.fq"], RICH_HEADER, &records).unwrap_err();
    assert_eq!(
        error.to_string(),
        "SAM validation error: ERROR::MATE_NOT_FOUND:Found 1 unpaired mates"
    );
    assert!(listing(&dir).is_empty());
    for level in ["LENIENT", "SILENT"] {
        let stringency = format!("VALIDATION_STRINGENCY={level}");
        let args = ["F=a.fq", "F2=b.fq", &stringency];
        convert(&TOOL, &dir, &args, RICH_HEADER, &records).expect("runs");
        assert_eq!(read(&dir, "a.fq"), "@u\nACGT\n+\nIIII\n");
        assert_eq!(read(&dir, "b.fq"), "");
    }
}

#[test]
fn illegal_mate_state() {
    let dir = scratch("illegal");
    let records = [
        record("m", 65, "ACGT", "IIII", vec![]),
        record("m", 65, "ACGT", "IIII", vec![]),
    ];
    let error = convert(&TOOL, &dir, &["F=a.fq", "F2=b.fq"], RICH_HEADER, &records).unwrap_err();
    assert_eq!(error.to_string(), "Illegal mate state: m");
}

#[test]
fn records_waiting_for_mates_have_a_cap() {
    let dir = scratch("cap");
    let args = [
        format!("F={}", dir.join("a.fq").display()),
        format!("F2={}", dir.join("b.fq").display()),
    ];
    let mut opts = options(&TOOL, &args).expect("options");
    opts.max_pending_bytes = 100;
    let mut sink = Sink::new(&opts, &header(RICH_HEADER)).expect("sink");
    let failed = (0..10).find_map(|i| {
        let r = record(&format!("m{i}"), 65, "ACGTACGTAC", "IIIIIIIIII", vec![]);
        sink.accept(&r).err()
    });
    let message = failed.expect("the cap is reached").to_string();
    assert!(
        message.contains("sort-sam --sort-order queryname"),
        "{message}"
    );
    drop(sink);
    assert!(listing(&dir).is_empty());
}

#[test]
fn per_read_group_files() {
    let dir = scratch("perrg");
    let args = ["OUTPUT_PER_RG=true", "ODIR=."];
    convert(&TOOL, &dir, &args, RICH_HEADER, &rich()).expect("runs");
    assert_eq!(
        listing(&dir),
        [
            "fc_1_x_y_1.fastq",
            "fc_1_x_y_2.fastq",
            "u2_1.fastq",
            "u2_2.fastq"
        ]
    );
    assert!(read(&dir, "u2_1.fastq").starts_with("@u2\n"));
    // A group without pairs gets its `_1` file only, empty without records.
    let head = "@HD\tVN:1.6\n@RG\tID:r1\tPU:a\n@RG\tID:r9\tPU:empty\n";
    let dir = scratch("perrg-empty");
    let records = [record("u", 4, "ACGT", "IIII", vec![rg("r1")])];
    let args = ["OUTPUT_PER_RG=true", "ODIR=.", "RG_TAG=id", "GZOPRG=true"];
    convert(&TOOL, &dir, &args, head, &records).expect("runs");
    assert_eq!(listing(&dir), ["r1_1.fastq.gz", "r9_1.fastq.gz"]);
}

#[test]
fn per_read_group_refusals() {
    let dir = scratch("perrg-refused");
    let per_rg = ["OUTPUT_PER_RG=true", "ODIR=."];
    let error = |head: &str, records: &[RawRecord]| {
        convert(&TOOL, &dir, &per_rg, head, records)
            .unwrap_err()
            .to_string()
    };
    let message = error("@HD\tVN:1.6\n@RG\tID:r1\tPU:x y\n@RG\tID:r2\tPU:x/y\n", &[]);
    assert!(message.contains("x_y_1.fastq"), "{message}");
    assert_eq!(
        error("@HD\tVN:1.6\n@RG\tID:r1\tPU:a\n@RG\tID:r2\n", &[]),
        "The selected RG_TAG: PU is not present in the header."
    );
    assert_eq!(
        error("@HD\tVN:1.6\n", &[]),
        "unused.bam does not contain Read Groups, consider not using the OUTPUT_PER_RG option"
    );
    let records = [record("u", 4, "ACGT", "IIII", vec![])];
    let message = error("@HD\tVN:1.6\n@RG\tID:r1\tPU:a\n", &records);
    assert!(message.contains("NullPointerException"), "{message}");
    assert!(listing(&dir).is_empty(), "{:?}", listing(&dir));
    let args = ["F=a.fq", "F2=b.fq", "FU=a.fq"];
    let message = convert(&TOOL, &dir, &args, RICH_HEADER, &[])
        .unwrap_err()
        .to_string();
    assert!(
        message.contains("FASTQ and UNPAIRED_FASTQ both name the file"),
        "{message}"
    );
}

#[test]
fn parser_and_validation_messages() {
    let message = |args: &[&str]| {
        let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
        options(&TOOL, &args).unwrap_err().to_string()
    };
    assert_eq!(
        message(&["F=a.fq", "OUTPUT_PER_RG=true", "ODIR=.", "GZOPRG=true"]),
        "Option 'FASTQ' cannot be used in conjunction with option(s) OUTPUT_DIR \
         COMPRESS_OUTPUTS_PER_RG OUTPUT_PER_RG"
    );
    assert_eq!(
        message(&["F=a.fq", "ODIR=.", "OUTPUT_PER_RG=true"]),
        "Option 'FASTQ' cannot be used in conjunction with option(s) OUTPUT_DIR OUTPUT_PER_RG"
    );
    assert_eq!(
        message(&["F=a.fq", "GZOPRG=false"]),
        "Option 'FASTQ' cannot be used in conjunction with option(s) COMPRESS_OUTPUTS_PER_RG"
    );
    assert_eq!(
        message(&["OUTPUT_PER_RG=true", "ODIR=.", "F2=b.fq", "FU=c.fq"]),
        "Option 'SECOND_END_FASTQ' cannot be used in conjunction with option(s) OUTPUT_PER_RG"
    );
    assert_eq!(
        message(&["F2=b.fq"]),
        "Option 'FASTQ' is required unless any of [OUTPUT_DIR, COMPRESS_OUTPUTS_PER_RG, \
         OUTPUT_PER_RG] are specified."
    );
    assert_eq!(
        message(&["F=a.fq", "R1_MAX_BASES=abc"]),
        "Problem constructing Integer from the string 'abc'."
    );
    assert_eq!(
        message(&[
            "F=a.fq",
            "F2=b.fq",
            "INTERLEAVE=true",
            "FU=c.fq",
            "CLIP_ATTR=XT",
            "CLIP_ACT=x"
        ]),
        "Cannot set INTERLEAVE to true and pass in a SECOND_END_FASTQ\n\
         CLIPPING ACTION must be one of: N, X, or an integer"
    );
    assert_eq!(
        message(&["F=a.fq", "FU=c.fq", "CLIP_ATTR=XT"]),
        "UNPAIRED_FASTQ may only be set when also emitting read1 and read2 fastqs (so \
         SECOND_END_FASTQ must also be set).\n\
         Both or neither of CLIPPING_ATTRIBUTE and CLIPPING_ACTION should be set."
    );
    assert_eq!(
        message(&["OUTPUT_PER_RG=false", "ODIR=."]),
        "If OUTPUT_PER_RG is true, then OUTPUT_DIR should be set. If "
    );
    assert_eq!(
        message(&["OUTPUT_PER_RG=true", "ODIR=.", "RG_TAG=xx"]),
        "RG_TAG must be: PU or ID"
    );
}

/// The records of the spec's `tags.sam`.
fn tag_reads() -> Vec<RawRecord> {
    let tags = |cr: &str, cy: &str, ur: &str, uy: &str| {
        vec![
            rg("r1"),
            text(b"CR", cr),
            text(b"CY", cy),
            text(b"UR", ur),
            text(b"UY", uy),
        ]
    };
    vec![
        record("a", 77, "ACGTA", "IIIII", tags("AC", "FF", "G", "#")),
        record("a", 141, "ACGTA", "IIIII", tags("TT", "II", "C", "$")),
        record("b", 4, "ACGTA", "IIIII", tags("GG", "AB", "T", "%")),
    ]
}

const TAGS_HEADER: &str = "@HD\tVN:1.6\tSO:queryname\n@RG\tID:r1\tSM:s\tPU:u1\n";

#[test]
fn tag_groups() {
    let dir = scratch("tags");
    let args = ["F=a.fq", "F2=b.fq", "STG=CR,UR", "QTG=CY,UY", "SEP=AA"];
    convert(&WITH_TAGS_TOOL, &dir, &args, TAGS_HEADER, &tag_reads()).expect("runs");
    assert_eq!(listing(&dir), ["CR_UR.fastq", "a.fq", "b.fq"]);
    assert_eq!(
        read(&dir, "CR_UR.fastq"),
        "@a/1\nACAAG\n+\nFF~~#\n@a/2\nTTAAC\n+\nII~~$\n@b\nGGAAT\n+\nAB~~%\n"
    );
    let dir = scratch("tags-two");
    let args = ["F=a.fq", "F2=b.fq", "STG=CR", "STG=UR"];
    convert(&WITH_TAGS_TOOL, &dir, &args, TAGS_HEADER, &tag_reads()).expect("runs");
    assert!(read(&dir, "CR.fastq").starts_with("@a/1\nAC\n+\n~~\n"));
    assert!(read(&dir, "UR.fastq").ends_with("@b\nT\n+\n~\n"));
}

#[test]
fn tag_group_errors_and_names() {
    let dir = scratch("tags-errors");
    let args = ["F=a.fq", "F2=b.fq", "STG=CR,XX"];
    let error = convert(&WITH_TAGS_TOOL, &dir, &args, TAGS_HEADER, &tag_reads()).unwrap_err();
    assert_eq!(error.to_string(), "Record: a does have a value for tag: XX");
    let args = ["F=a.fq", "F2=b.fq", "STG=CRX"];
    let error = convert(&WITH_TAGS_TOOL, &dir, &args, TAGS_HEADER, &tag_reads()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "String tag does not have length() == 2: CRX"
    );
    assert!(listing(&dir).is_empty());
    let given = |args: &[&str]| {
        let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
        options(&WITH_TAGS_TOOL, &args).unwrap_err().to_string()
    };
    assert_eq!(
        given(&["F=a.fq"]),
        "Option 'SEQUENCE_TAG_GROUP' must be specified at least 1 times."
    );
    assert_eq!(
        given(&[
            "F=a.fq",
            "STG=CR",
            "STG=UR",
            "QTG=CY",
            "INTERLEAVE=true",
            "F2=b.fq"
        ]),
        "QUALITY_TAG_GROUP size must be equal to SEQUENCE_TAG_GROUP or not be specified at all."
    );
    let dir = scratch("tags-perrg");
    let args = ["OUTPUT_PER_RG=true", "ODIR=.", "STG= UR ", "GZOPTG=true"];
    convert(&WITH_TAGS_TOOL, &dir, &args, TAGS_HEADER, &tag_reads()).expect("runs");
    assert_eq!(
        listing(&dir),
        ["u1_1.fastq", "u1_2.fastq", "u1__UR.fastq.gz"]
    );
}

/// 80 paired read groups, records interleaved across groups, so a cap of
/// 64 open files suspends and reopens most of the 160.
fn many_groups() -> (String, Vec<RawRecord>) {
    let mut head = "@HD\tVN:1.6\tSO:unsorted\n".to_owned();
    for g in 0..80 {
        head.push_str(&format!("@RG\tID:g{g}\tPU:p{g}\n"));
    }
    let mut records = Vec::new();
    for round in 0..3 {
        for g in 0..80 {
            let name = format!("t{round}_{g}");
            let tags = || vec![rg(&format!("g{g}"))];
            records.push(record(&name, 77, "ACGTAC", "IIIIII", tags()));
            records.push(record(&name, 141, "TTGCAA", "#####I", tags()));
        }
    }
    (head, records)
}

fn file_bytes(dir: &Path) -> Vec<(String, Vec<u8>)> {
    listing(dir)
        .into_iter()
        .map(|name| {
            let bytes = std::fs::read(dir.join(&name)).expect("file");
            (name, bytes)
        })
        .collect()
}

fn inflate(bytes: &[u8]) -> String {
    use std::io::Read;
    let mut text = String::new();
    crate::gzip::GzipReader::new(bytes)
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

/// The run with at most `cap` files open, and the most files open at once.
fn per_group_run(name: &str, cap: usize, gzip: bool) -> (PathBuf, usize) {
    let (head, records) = many_groups();
    let dir = scratch(name);
    let mut args = vec![
        "OUTPUT_PER_RG=true".to_owned(),
        format!("ODIR={}", dir.display()),
        "CREATE_MD5_FILE=true".to_owned(),
    ];
    if gzip {
        args.push("GZOPRG=true".to_owned());
    }
    let opts = options(&TOOL, &args).expect("options");
    writers::MAX_OPEN.with(|max| max.set(cap));
    let mut sink = Sink::new(&opts, &header(&head)).expect("sink");
    let mut most = sink.files.open_files();
    for r in &records {
        sink.accept(r).expect("record");
        most = most.max(sink.files.open_files());
    }
    sink.finish().expect("finish");
    writers::MAX_OPEN.with(|max| max.set(crate::split_sam::MAX_OPEN_FILES));
    (dir, most)
}

#[test]
fn per_read_group_files_are_capped_and_reopened() {
    let (capped, most) = per_group_run("cap-plain", crate::split_sam::MAX_OPEN_FILES, false);
    assert!(most <= crate::split_sam::MAX_OPEN_FILES, "{most} open");
    let (open, most_open) = per_group_run("cap-plain-raised", 1000, false);
    assert_eq!(most_open, 160);
    let files = file_bytes(&capped);
    assert_eq!(files.len(), 320, "160 FASTQ files and their MD5 files");
    assert_eq!(files, file_bytes(&open));
    assert_eq!(read(&capped, "p7_1.fastq").lines().count(), 12);
}

#[test]
fn per_read_group_gzip_reopened_inflates_to_one_member_text() {
    let (capped, most) = per_group_run("cap-gz", crate::split_sam::MAX_OPEN_FILES, true);
    assert!(most <= crate::split_sam::MAX_OPEN_FILES, "{most} open");
    let (open, _) = per_group_run("cap-gz-raised", 1000, true);
    let capped_files = file_bytes(&capped);
    let open_files = file_bytes(&open);
    assert_eq!(capped_files.len(), 320);
    let mut members = 0;
    for ((name, bytes), (other, single)) in capped_files.iter().zip(&open_files) {
        assert_eq!(name, other);
        if name.ends_with(".md5") {
            assert_eq!(
                bytes, single,
                "{name}: the MD5 of the text goes on across reopen"
            );
        } else {
            assert_eq!(inflate(bytes), inflate(single), "{name}");
            members += usize::from(bytes != single);
        }
    }
    assert!(members > 0, "some file was reopened as a second member");
}
