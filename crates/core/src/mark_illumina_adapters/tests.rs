use super::*;
use crate::bam_raw::{Fields, Tags};
use crate::sequence::reverse_complement;

const IDX3: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACAAAAAAAAATCTCGTATGCCGTCTTCTGCTTG";
const PE3: &str = "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG";
const INSERT: &str = "TTGACCATGCAGGTACCTTAGCGATGCATTGCAGTCATGCAACTGGTACCA";
const FILLER: &str = "CATGGTCAACTTGCAGCTAGGCTTAACGGTTCAAGCTTAGGCATTCGATC";

fn header(order: &str) -> sam::Header {
    format!("@HD\tVN:1.6\tSO:{order}\n")
        .parse()
        .expect("header")
}

fn options() -> Options {
    Options {
        input: PathBuf::from("in.bam"),
        output: None,
        metrics: PathBuf::from("m.txt"),
        adapters: DEFAULT_ADAPTERS.iter().map(|p| p.pair()).collect(),
        marker: MarkerOptions {
            adapter_length: adapter_clip::DEFAULT_ADAPTER_LENGTH,
            min_match_se: adapter_clip::MIN_MATCH_BASES,
            min_match_pe: adapter_clip::MIN_MATCH_PE_BASES,
            max_error_se: adapter_clip::MAX_ERROR_RATE,
            max_error_pe: adapter_clip::MAX_PE_ERROR_RATE,
            prune_after: adapter_clip::DEFAULT_PRUNE_AFTER,
            keep: adapter_clip::DEFAULT_NUM_ADAPTERS_TO_KEEP,
        },
    }
}

/// 50 bases: `offset` insert bases, then `adapter`, then filler.
fn bases(offset: usize, adapter: &str) -> Vec<u8> {
    let text = format!("{}{adapter}{FILLER}", &INSERT[..offset]);
    text.as_bytes()[..50].to_vec()
}

fn record(name: &str, flags: u16, bases: &[u8], tags: &Tags) -> RawRecord {
    let qualities = vec![30; bases.len()];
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
        qualities: Some(&qualities),
        tags,
    })
    .expect("record")
}

fn xt(rec: &RawRecord) -> Option<i64> {
    match rec.tags().expect("tags").get(XT) {
        Some(TagValue::Int(v)) => Some(*v),
        None => None,
        other => panic!("XT {other:?}"),
    }
}

/// Read 1 with PAIRED_END's 3' adapter at `off`, read 2 with the 5' adapter
/// in read order after the reverse complement of the insert.
fn pair_bases(off: usize) -> (Vec<u8>, Vec<u8>) {
    let five_ro = reverse_complement(IlluminaAdapterPair::PairedEnd.five_prime().as_bytes());
    let mut r2 = reverse_complement(&INSERT.as_bytes()[..off]);
    r2.extend_from_slice(&five_ro);
    r2.extend_from_slice(FILLER.as_bytes());
    r2.truncate(50);
    (bases(off, PE3), r2)
}

#[test]
fn xt_removed_then_set() {
    let mut marking = Marking::new(&options(), &header("unsorted")).unwrap();
    let mut old = Tags::default();
    old.set(XT, TagValue::Char(b'U'));
    old.set(*b"RG", TagValue::String(b"A".to_vec()));
    let mut out = Vec::new();
    marking
        .push(record("none", 4, FILLER.as_bytes(), &old), &mut out)
        .unwrap();
    marking
        .push(record("hit", 4, &bases(20, IDX3), &old), &mut out)
        .unwrap();
    marking.finish(&mut out).unwrap();
    assert_eq!(out.len(), 2);
    assert_eq!(xt(&out[0]), None);
    assert_eq!(xt(&out[1]), Some(21));
    let names: Vec<[u8; 2]> = out[1].tags().unwrap().iter().map(|(n, _)| *n).collect();
    assert_eq!(names, vec![*b"RG", XT]);
}

#[test]
fn pairs_need_queryname_at_first_pair() {
    let mut marking = Marking::new(&options(), &header("coordinate")).unwrap();
    let mut out = Vec::new();
    let (r1, r2) = pair_bases(20);
    marking
        .push(
            record("single", 4, &bases(10, IDX3), &Tags::default()),
            &mut out,
        )
        .unwrap();
    assert_eq!(out.len(), 1);
    let error = marking
        .push(record("p", 77, &r1, &Tags::default()), &mut out)
        .unwrap_err();
    assert_eq!(error.to_string(), "Input file must be sorted by queryname");
    let mut marking = Marking::new(&options(), &header("queryname")).unwrap();
    let mut out = Vec::new();
    marking
        .push(record("p", 141, &r2, &Tags::default()), &mut out)
        .unwrap();
    marking
        .push(record("p", 77, &r1, &Tags::default()), &mut out)
        .unwrap();
    assert_eq!(
        out.iter().map(xt).collect::<Vec<_>>(),
        vec![Some(21), Some(21)]
    );
    assert_eq!(out[0].flags(), 141);
    let mut marking = Marking::new(&options(), &header("queryname")).unwrap();
    marking
        .push(record("lone", 77, &r1, &Tags::default()), &mut Vec::new())
        .unwrap();
    let error = marking.finish(&mut Vec::new()).unwrap_err();
    assert_eq!(error.to_string(), "Missing mate pair for paired read: lone");
    let mut marking = Marking::new(&options(), &header("queryname")).unwrap();
    marking
        .push(record("a", 77, &r1, &Tags::default()), &mut Vec::new())
        .unwrap();
    let error = marking
        .push(record("zz", 141, &r2, &Tags::default()), &mut Vec::new())
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "Adjacent reads expected to be mate-pairs have different names: a, zz"
    );
    let mut marking = Marking::new(&options(), &header("queryname")).unwrap();
    marking
        .push(record("a", 77, &r1, &Tags::default()), &mut Vec::new())
        .unwrap();
    let error = marking
        .push(record("a", 77, &r2, &Tags::default()), &mut Vec::new())
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "Two reads with same name but not correctly marked as 1st/2nd of pair: a"
    );
    let mut marking = Marking::new(&options(), &header("queryname")).unwrap();
    marking
        .push(record("a", 77, &r1, &Tags::default()), &mut Vec::new())
        .unwrap();
    let error = marking
        .push(record("a", 4, &r2, &Tags::default()), &mut Vec::new())
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "Inappropriate call if not paired read: a"
    );
}

#[test]
fn single_end_any_order() {
    for order in ["coordinate", "unsorted", "unknown"] {
        let mut marking = Marking::new(&options(), &header(order)).unwrap();
        let mut out = Vec::new();
        for (i, off) in [30, 10, 20].into_iter().enumerate() {
            marking
                .push(
                    record(&format!("r{i}"), 4, &bases(off, IDX3), &Tags::default()),
                    &mut out,
                )
                .unwrap();
        }
        marking.finish(&mut out).unwrap();
        assert_eq!(
            out.iter().map(xt).collect::<Vec<_>>(),
            vec![Some(31), Some(11), Some(21)]
        );
    }
}

#[test]
fn histogram_counts_each_mate() {
    let mut marking = Marking::new(&options(), &header("queryname")).unwrap();
    let mut out = Vec::new();
    let (r1, r2) = pair_bases(20);
    marking
        .push(record("p", 77, &r1, &Tags::default()), &mut out)
        .unwrap();
    marking
        .push(record("p", 141, &r2, &Tags::default()), &mut out)
        .unwrap();
    marking
        .push(record("s", 4, &bases(10, IDX3), &Tags::default()), &mut out)
        .unwrap();
    marking.finish(&mut out).unwrap();
    let want: BTreeMap<i64, f64> = [(30, 2.0), (40, 1.0)].into_iter().collect();
    assert_eq!(marking.histogram(), &want);
}

#[test]
fn threshold_strip_signs_unsigned_arrays() {
    let mut opts = options();
    opts.adapters = [IlluminaAdapterPair::Indexed, IlluminaAdapterPair::PairedEnd]
        .iter()
        .map(|p| p.pair())
        .collect();
    opts.marker.prune_after = 2;
    let mut tags = Tags::default();
    tags.set(*b"XC", TagValue::Array(b'C', 2, vec![200, 255]));
    let mut marking = Marking::new(&opts, &header("unsorted")).unwrap();
    let mut out = Vec::new();
    // INDEXED, then PAIRED_END: a tie at 1, INDEXED kept (later in hash order).
    marking
        .push(record("i", 4, &bases(20, IDX3), &tags), &mut out)
        .unwrap();
    marking
        .push(record("p", 4, &bases(20, PE3), &tags), &mut out)
        .unwrap();
    assert_eq!(xt(&out[0]), Some(21));
    assert_eq!(xt(&out[1]), None);
    assert_eq!(
        out[0].tags().unwrap().get(*b"XC"),
        Some(&TagValue::Array(b'C', 2, vec![200, 255]))
    );
    assert_eq!(
        out[1].tags().unwrap().get(*b"XC"),
        Some(&TagValue::Array(b'c', 2, vec![200, 255]))
    );
    let want: BTreeMap<i64, f64> = [(30, 1.0)].into_iter().collect();
    assert_eq!(marking.histogram(), &want);
}

fn headers() -> Vec<String> {
    vec![
        "MarkIlluminaAdapters INPUT=x".to_owned(),
        "Started on: now".to_owned(),
    ]
}

#[test]
fn empty_histogram_writes_header_lines_only() {
    let output = metrics_output(&BTreeMap::new());
    let mut bytes = Vec::new();
    output.write(headers(), &mut bytes).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    assert!(!text.contains("## HISTOGRAM"), "{text}");
    assert!(text.ends_with("\n\n\n\n"), "{text:?}");
    let full = metrics_output(&[(12, 2.0), (30, 1.0)].into_iter().collect());
    let mut bytes = Vec::new();
    full.write(headers(), &mut bytes).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    assert!(
        text.ends_with(
            "\n\n\n## HISTOGRAM\tjava.lang.Integer\nclipped_bases\tread_count\n12\t2\n30\t1\n\n"
        ),
        "{text:?}"
    );
}

#[test]
fn unknown_adapter_name_prints_picards_error_line() {
    let args: Vec<String> = ["I=x.sam", "M=m.txt", "ADAPTERS=nextera_v1"]
        .iter()
        .map(|a| (*a).to_owned())
        .collect();
    let inv = TOOL.parse(&args).expect("parse");
    let error = marking_options(&inv).expect_err("refused");
    assert_eq!(
        error.to_string(),
        "ERROR: 'nextera_v1' is not a valid value for IlluminaAdapterPair."
    );
}
