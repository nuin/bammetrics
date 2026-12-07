use std::path::{Path, PathBuf};

use super::*;
use crate::pass;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn header(text: &str) -> sam::Header {
    text.parse().expect("header")
}

fn invocation(args: &[String]) -> Invocation {
    TOOL.parse(args).expect("arguments")
}

fn options(extra: &[&str]) -> Options {
    let mut args = vec![
        format!("I={}", data("markdup.bam").display()),
        "O=out.bam".to_owned(),
        "M=out.txt".to_owned(),
    ];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    Options::from_invocation(&invocation(&args)).expect("options")
}

fn read(path: &Path) -> (sam::Header, Vec<RawRecord>) {
    pass::with_record_stream(path, None, 1, |header, reader, _| {
        let mut records = Vec::new();
        let mut record = RawRecord::default();
        while record.read_from(reader).map_err(Error::Record)? {
            records.push(record.clone());
        }
        Ok((header.clone(), records))
    })
    .expect("read")
}

fn string(record: &RawRecord, tag: [u8; 2]) -> Option<Vec<u8>> {
    match record.tags().expect("tags").get(tag) {
        Some(TagValue::String(text)) => Some(text.clone()),
        _ => None,
    }
}

/// Run the tool on markdup.bam into a scratch directory; the records
/// written.
fn marked(name: &str, extra: &[&str]) -> (sam::Header, Vec<RawRecord>) {
    let dir = std::env::temp_dir().join(format!("bammetrics-mdwmc-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("dir");
    let mut args = vec![
        format!("I={}", data("markdup.bam").display()),
        format!("O={}", dir.join("out.bam").display()),
        format!("M={}", dir.join("out.txt").display()),
    ];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let inv = invocation(&args);
    let opts = Options::from_invocation(&inv).expect("options");
    run(&opts, &inv).expect("run");
    let out = read(&dir.join("out.bam"));
    let _ = std::fs::remove_dir_all(&dir);
    out
}

#[test]
fn pg_leaves_in_hash_set_order() {
    let input = header(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @PG\tID:bwa\tPN:bwa\n\
         @PG\tID:a\tPN:a\tPP:bwa\n\
         @PG\tID:zz\tPN:zz\n\
         @PG\tID:MarkDuplicates\tPN:x\n",
    );
    let (out, leaves) = output_header(&input, &options(&[])).expect("header");
    // Leaves: a, zz, MarkDuplicates (bwa is named in PP). Hashes: "a" 97,
    // "zz" 3904, "MarkDuplicates" in HashSet bucket order.
    let mut expected: Vec<&[u8]> = vec![b"a", b"zz", b"MarkDuplicates"];
    let hashes: Vec<i32> = expected.iter().map(|id| java_hash(id)).collect();
    let order = crate::java::hash_map_order_by_hash(&hashes);
    expected = order.iter().map(|&i| expected[i]).collect();
    let added: Vec<(Vec<u8>, Vec<u8>)> = out
        .programs()
        .as_ref()
        .iter()
        .skip(4)
        .map(|(id, map)| {
            let pp = map
                .other_fields()
                .get(&tag::PREVIOUS_PROGRAM_ID)
                .expect("PP");
            (id.to_vec(), pp.to_vec())
        })
        .collect();
    let previous: Vec<&[u8]> = added.iter().map(|(_, pp)| pp.as_slice()).collect();
    assert_eq!(previous, expected);
    // `MarkDuplicates` is taken: PgIdGenerator counts from the 4 IDs.
    let ids: Vec<&[u8]> = added.iter().map(|(id, _)| id.as_slice()).collect();
    assert_eq!(
        ids,
        [
            &b"MarkDuplicates.4"[..],
            b"MarkDuplicates.5",
            b"MarkDuplicates.6"
        ]
    );
    for (id, pp) in &added {
        assert_eq!(leaves.get(pp), Some(id));
    }
    let name = out
        .programs()
        .as_ref()
        .get(&b"MarkDuplicates.4"[..])
        .expect("added");
    assert_eq!(
        name.other_fields().get(&tag::NAME).map(|v| v.to_vec()),
        Some(b"MarkDuplicatesWithMateCigar".to_vec())
    );
}

#[test]
fn no_pg_header_gets_no_pg() {
    let input = header("@HD\tVN:1.6\tSO:coordinate\n");
    let (out, leaves) = output_header(&input, &options(&[])).expect("header");
    assert!(out.programs().as_ref().is_empty());
    assert!(leaves.is_empty());
    let with = header("@HD\tVN:1.6\tSO:coordinate\n@PG\tID:bwa\tPN:bwa\n");
    let (out, leaves) =
        output_header(&with, &options(&["PROGRAM_RECORD_ID=null"])).expect("header");
    assert_eq!(out.programs().as_ref().len(), 1);
    assert!(leaves.is_empty());
}

#[test]
fn retag_leaf_only() {
    let (header, records) = marked("retag", &[]);
    let ids: Vec<&[u8]> = header
        .programs()
        .as_ref()
        .keys()
        .map(|k| k.as_ref())
        .collect();
    assert_eq!(ids, [&b"bwa"[..], b"MarkDuplicates"]);
    let tagged = records
        .iter()
        .filter(|r| string(r, *b"PG").as_deref() == Some(b"MarkDuplicates"))
        .count();
    let untagged = records
        .iter()
        .filter(|r| string(r, *b"PG").is_none())
        .count();
    assert_eq!((records.len(), tagged, untagged), (36, 30, 6));
    // A PG that is not a leaf keeps its value; the tags are written in
    // htsjdk's order either way.
    let (_, input) = read(&data("markdup.bam"));
    let mut record = input[0].clone();
    let mut leaves = Leaves::new();
    leaves.insert(b"other".to_vec(), b"new".to_vec());
    retag(&mut record, &leaves).expect("retag");
    assert_eq!(string(&record, *b"PG").as_deref(), Some(&b"bwa"[..]));
    let names = |r: &RawRecord| -> Vec<[u8; 2]> {
        crate::bam_raw::TagIter::new(r.tag_bytes())
            .map(|t| t.expect("tag").0)
            .collect()
    };
    let mut sorted = names(&input[0]);
    sorted.sort_by_key(|n| i16::from_le_bytes(*n));
    assert_eq!(names(&record), sorted);
}

#[test]
fn dt_tags_pass_through() {
    let (_, input) = read(&data("markdup.bam"));
    let (_, records) = marked("dt", &["ADD_PG_TAG_TO_READS=false"]);
    let dt = |records: &[RawRecord]| {
        records
            .iter()
            .filter(|r| string(r, *b"DT").as_deref() == Some(b"SQ"))
            .count()
    };
    assert_eq!((dt(&input), dt(&records)), (2, 2));
    let bwa = records
        .iter()
        .filter(|r| string(r, *b"PG").as_deref() == Some(b"bwa"))
        .count();
    assert_eq!(bwa, 30);
}

#[test]
fn comment_lines_before_pg() {
    let input = header("@HD\tVN:1.6\tSO:coordinate\n@PG\tID:bwa\tPN:bwa\n@CO\tfirst\n");
    let opts = options(&["COMMENT=one", "CO=@CO\ttwo"]);
    let (out, _) = output_header(&input, &opts).expect("header");
    let comments: Vec<&[u8]> = out.comments().iter().map(|c| c.as_ref()).collect();
    assert_eq!(comments, [&b"first"[..], b"one", b"two"]);
    assert_eq!(out.programs().as_ref().len(), 2);
}

#[test]
fn sum_of_base_qualities_and_negative_block_size_are_refused() {
    let args = |extra: &str| {
        vec![
            "I=in.bam".to_owned(),
            "O=out.bam".to_owned(),
            "M=out.txt".to_owned(),
            extra.to_owned(),
        ]
    };
    let error = |extra| {
        Options::from_invocation(&invocation(&args(extra)))
            .expect_err("refused")
            .to_string()
    };
    assert!(error("DS=SUM_OF_BASE_QUALITIES").contains("SUM_OF_BASE_QUALITIES not supported"));
    assert!(error("BLOCK_SIZE=-1").contains("maxRecordsInRamQueue must be >= 0"));
    assert!(error("MAX_RECORDS_IN_RAM=-1").contains("maxRecordsInRamQueue must be >= 0"));
}
