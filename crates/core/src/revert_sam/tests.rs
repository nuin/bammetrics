use std::path::{Path, PathBuf};

use super::edit::*;
use super::sanitize::*;
use super::*;
use crate::bam_raw::{Fields, TagValue, Tags};
use crate::fastq::quality_format::QualityFormat;
use crate::record_edit::{Outcome, RecordEdit};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-revert-sam-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch");
    dir
}

fn invocation(args: &[&str]) -> Invocation {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    TOOL.parse(&args).expect("parse")
}

fn options(args: &[&str]) -> Options {
    Options::from_invocation(&invocation(args)).expect("options")
}

/// A mapped record with its bases, qualities and tags.
fn mapped(name: &str, flags: u16, bases: &[u8], quals: Option<&[u8]>, tags: Tags) -> RawRecord {
    let cigar = [(bases.len() as u32, 0u8)];
    RawRecord::from_fields(&Fields {
        name: name.as_bytes(),
        flags,
        reference_id: 0,
        alignment_start: 100,
        mapping_quality: 60,
        cigar: if bases.is_empty() { &[] } else { &cigar },
        mate_reference_id: 0,
        mate_alignment_start: 300,
        template_length: 210,
        bases,
        qualities: quals,
        tags: &tags,
    })
    .expect("record")
}

fn tags(fields: Vec<([u8; 2], TagValue)>) -> Tags {
    Tags::from_unsorted(fields)
}

fn text(value: &str) -> TagValue {
    TagValue::String(value.as_bytes().to_vec())
}

fn default_edit() -> Revert {
    Revert::new(options(&["I=x", "O=y"]).edit, sam::Header::default())
}

#[test]
fn the_defaults_are_picards() {
    let o = options(&["I=x", "O=y"]);
    assert_eq!(o.order, SortOrder::Queryname);
    assert_eq!(o.edit.clear, DEFAULT_CLEAR);
    assert_eq!(o.edit.reverse, DEFAULT_REVERSE);
    assert_eq!(o.edit.reverse_complement, DEFAULT_REVERSE_COMPLEMENT);
    assert!(o.edit.restore_qualities && o.edit.remove_alignment && o.edit.restore_hardclips);
    assert!(!o.edit.sanitize && !o.by_read_group && !o.keep_first);
    assert!((o.max_discard - 0.01).abs() < 1e-12);
}

#[test]
fn a_list_option_adds_to_its_defaults_and_null_clears_it() {
    let o = options(&[
        "I=x",
        "O=y",
        "ATTRIBUTE_TO_CLEAR=XT",
        "RV=null",
        "RV=XA",
        "RC=E2",
    ]);
    assert_eq!(o.edit.clear.last().map(String::as_str), Some("XT"));
    assert_eq!(o.edit.clear.len(), 9);
    assert_eq!(o.edit.reverse, ["XA"]);
    assert_eq!(o.edit.reverse_complement, DEFAULT_REVERSE_COMPLEMENT);
}

#[test]
fn output_and_output_map_are_checked_as_the_parser_checks_them() {
    let neither = options(&["I=x"]).validate().expect_err("neither");
    assert_eq!(
        neither.to_string(),
        "Option 'OUTPUT' is required unless any of [OUTPUT_MAP] are specified."
    );
    let both = options(&["I=x", "O=y", "OM=z"])
        .validate()
        .expect_err("both");
    assert!(
        both.to_string().contains("cannot be used in conjunction"),
        "{both}"
    );
}

#[test]
fn every_validation_error_is_reported_in_picards_order() {
    let error = options(&["I=x", "OM=/nonexistent", "SANITIZE=true", "SO=coordinate"])
        .validate()
        .expect_err("invalid");
    assert_eq!(
        error.to_string(),
        "SORT_ORDER must be queryname when sanitization is enabled with SANITIZE=true.\n\
         Cannot provide OUTPUT_MAP when OUTPUT_BY_READGROUP=false. Provide OUTPUT instead.\n\
         OUTPUT is required when OUTPUT_BY_READGROUP=false"
    );
    let dir = scratch("validate");
    let error = options(&[
        "I=x",
        &format!("O={}", dir.display()),
        "KEEP_FIRST_DUPLICATE=true",
    ])
    .validate()
    .expect_err("invalid");
    assert_eq!(
        error.to_string(),
        format!(
            "OUTPUT {} should not be a directory when OUTPUT_BY_READGROUP=false\n\
             KEEP_FIRST_DUPLICATE cannot be used without SANITIZE",
            dir.display()
        )
    );
    let error = options(&["I=x", "O=/nonexistent/file", "OBR=true"])
        .validate()
        .expect_err("not a directory");
    assert_eq!(
        error.to_string(),
        "When OUTPUT_BY_READGROUP=true and OUTPUT is provided, it must be a directory: \
         /nonexistent/file"
    );
}

#[test]
fn the_output_map_needs_its_two_columns() {
    let dir = scratch("map");
    let bad = dir.join("bad.tsv");
    std::fs::write(&bad, "OUTPUT\tREAD_GROUP_ID\nrg1\tx.bam\n").expect("write");
    let error = options(&["I=x", &format!("OM={}", bad.display()), "OBR=true"])
        .validate()
        .expect_err("bad header");
    assert!(error.to_string().starts_with("Invalid header: "), "{error}");
    let good = dir.join("good.tsv");
    std::fs::write(
        &good,
        "READ_GROUP_ID\tOUTPUT\tNOTE\nrg1\ta.bam\tx\nrg1\tb.sam\n",
    )
    .expect("write");
    let rows = read_output_map(&good).expect("rows");
    assert_eq!(rows, vec![("rg1".to_owned(), PathBuf::from("b.sam"))]);
}

#[test]
fn complement_touches_only_acgt() {
    let mut bases = b"ACGTacgtNRYKM=".to_vec();
    bases.iter_mut().for_each(|b| *b = complement(*b));
    assert_eq!(bases, b"TGCAtgcaNRYKM=");
}

#[test]
fn a_reverse_strand_read_is_reverse_complemented_once_and_oq_restored() {
    let record_tags = tags(vec![
        (*b"RG", text("rgA")),
        (*b"OQ", text("01234567")),
        (*b"XB", text("GT")),
        (*b"XQ", text("!#")),
        (*b"E2", text("GTNNACGT")),
        (*b"NM", TagValue::Int(0)),
        (*b"XS", TagValue::Int(4)),
    ]);
    let flags = 0x1 | 0x2 | 0x10 | 0x40 | 0x400;
    let mut record = mapped("n1", flags, b"AACCGGTT", Some(b"ABCDEFGH"), record_tags);
    let mut edit = default_edit();
    assert_eq!(edit.record(&mut record).expect("edit"), Outcome::Changed);
    assert_eq!(record.flags(), 77);
    assert_eq!(record.reference_id(), -1);
    assert_eq!(record.alignment_start(), 0);
    assert_eq!(record.mate_reference_id(), -1);
    assert_eq!(record.template_length(), 0);
    assert_eq!(record.mapping_quality(), 0);
    assert_eq!(record.cigar().count(), 0);
    assert_eq!(record.bases(), b"AACCGGTTGT");
    let quals: Vec<u8> = record.qualities().iter().map(|q| q + 33).collect();
    assert_eq!(quals, b"76543210!#");
    let kept: Vec<[u8; 2]> = record
        .tags()
        .expect("tags")
        .iter()
        .map(|(n, _)| *n)
        .collect();
    assert!(!kept.contains(b"OQ") && !kept.contains(b"NM") && !kept.contains(b"XB"));
    assert_eq!(record.tag(*b"E2").expect("tag"), Some(text("ACGTNNAC")));
    assert_eq!(record.tag(*b"XS").expect("tag"), Some(TagValue::Int(4)));
}

#[test]
fn a_reversed_array_loses_its_unsigned_flag() {
    let record_tags = tags(vec![
        (*b"SQ", TagValue::Array(b'C', 3, vec![1, 2, 65])),
        (*b"U2", TagValue::Array(b'S', 2, vec![1, 0, 2, 0])),
    ]);
    let mut record = mapped("n", 0x10, b"ACGT", Some(&[30; 4]), record_tags);
    default_edit().record(&mut record).expect("edit");
    assert_eq!(
        record.tag(*b"SQ").expect("tag"),
        Some(TagValue::Array(b'c', 3, vec![b'T', 2, 1]))
    );
    assert_eq!(
        record.tag(*b"U2").expect("tag"),
        Some(TagValue::Array(b's', 2, vec![2, 0, 1, 0]))
    );
}

#[test]
fn an_integer_tag_cannot_be_reversed() {
    let mut edit = Revert::new(
        options(&["I=x", "O=y", "RV=XI"]).edit,
        sam::Header::default(),
    );
    let record_tags = tags(vec![(*b"XI", TagValue::Int(7))]);
    let mut record = mapped("n", 0x10, b"ACGT", Some(&[30; 4]), record_tags);
    let error = edit.record(&mut record).expect_err("int");
    assert!(
        error.to_string().contains("Don't know how to reverse: 7"),
        "{error}"
    );
}

#[test]
fn secondary_and_supplementary_records_are_dropped() {
    let mut edit = default_edit();
    for flags in [0x100, 0x800] {
        let mut record = mapped("n", flags, b"AC", Some(&[30, 30]), Tags::default());
        assert_eq!(edit.record(&mut record).expect("edit"), Outcome::Dropped);
    }
}

#[test]
fn kept_alignment_keeps_placement_and_moves_oq() {
    let args = [
        "I=x",
        "O=y",
        "REMOVE_ALIGNMENT_INFORMATION=false",
        "RHC=false",
    ];
    let mut edit = Revert::new(options(&args).edit, sam::Header::default());
    let record_tags = tags(vec![(*b"OQ", text("!!!!")), (*b"NM", TagValue::Int(1))]);
    let mut record = mapped("n", 1171, b"ACGT", Some(&[40; 4]), record_tags);
    edit.record(&mut record).expect("edit");
    assert_eq!(record.flags(), 147);
    assert_eq!(record.alignment_start(), 100);
    assert_eq!(record.qualities(), &[0; 4]);
    assert_eq!(record.tag(*b"NM").expect("tag"), Some(TagValue::Int(1)));
    assert_eq!(record.tag(*b"OQ").expect("tag"), None);
}

#[test]
fn an_empty_oq_is_no_oq() {
    let mut record = mapped(
        "n",
        0,
        b"AC",
        Some(&[40, 40]),
        tags(vec![(*b"OQ", text(""))]),
    );
    default_edit().record(&mut record).expect("edit");
    assert_eq!(record.qualities(), &[40, 40]);
    assert_eq!(record.tag(*b"OQ").expect("tag"), Some(text("")));
}

#[test]
fn qualities_of_another_length_fail_unless_sanitizing() {
    let record_tags = || tags(vec![(*b"XB", text("GT")), (*b"XQ", text("!#!"))]);
    let mut record = mapped("n", 0, b"ACGTT", Some(&[30; 5]), record_tags());
    let error = default_edit().record(&mut record).expect_err("lengths");
    assert!(
        error
            .to_string()
            .contains("Mismatch between read length and quals length"),
        "{error}"
    );
    let mut sanitizing = options(&["I=x", "O=y"]).edit;
    sanitizing.sanitize = true;
    let mut record = mapped("n", 0, b"ACGTT", Some(&[30; 5]), record_tags());
    Revert::new(sanitizing, sam::Header::default())
        .record(&mut record)
        .expect("kept for the sanitize step");
    assert!(mismatched(&record));
}

#[test]
fn a_missing_sequence_with_clip_tags_is_refused() {
    let record_tags = tags(vec![(*b"XB", text("GT")), (*b"XQ", text("!#"))]);
    let mut record = mapped("n", 4, b"", None, record_tags);
    let error = default_edit().record(&mut record).expect_err("SEQ *");
    assert!(error.to_string().contains("SEQ is *"), "{error}");
}

#[test]
fn a_clip_tag_that_is_no_string_is_left_in_place() {
    let record_tags = tags(vec![(*b"XB", TagValue::Int(3)), (*b"XQ", text("!!"))]);
    let mut record = mapped("n", 0, b"AC", Some(&[30, 30]), record_tags);
    default_edit().record(&mut record).expect("warned");
    assert_eq!(record.bases(), b"AC");
    assert_eq!(record.tag(*b"XB").expect("tag"), Some(TagValue::Int(3)));
}

#[test]
fn the_output_header_keeps_read_groups_and_drops_the_rest() {
    let input: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:10\n\
                              @RG\tID:a\tSM:s\tLB:l\n@RG\tID:b\tSM:s\tLB:m\n\
                              @PG\tID:bwa\tPN:bwa\n@CO\tx\n"
        .parse()
        .expect("header");
    let mut header_options = options(&["I=x", "O=y", "ALIAS=t"]).header_options();
    check_overrides(&input, &header_options).expect("one sample");
    let out = record_edit::with_version(out_header(&input, &header_options), true);
    let text = crate::sam_text::header_text(&out, false);
    assert_eq!(
        String::from_utf8_lossy(&text),
        "@HD\tVN:1.6\tSO:queryname\n@RG\tID:a\tSM:t\tLB:l\n@RG\tID:b\tSM:t\tLB:m\n"
    );
    header_options.library_name = Some("z".to_owned());
    let error = check_overrides(&input, &header_options).expect_err("two libraries");
    assert!(
        error
            .to_string()
            .starts_with("Read groups have multiple values for library name.")
    );
    header_options.library_name = None;
    header_options.remove_alignment = false;
    let out = out_header(&input, &header_options);
    assert_eq!(out.reference_sequences().len(), 1);
    assert_eq!(out.programs().as_ref().len(), 1);
    assert!(out.comments().is_empty());
    assert_eq!(group_header(&out, b"b").read_groups().len(), 1);
}

fn records(name: &str, flags: &[u16]) -> Vec<RawRecord> {
    flags
        .iter()
        .map(|&f| mapped(name, f | 0x4, b"ACGT", Some(&[30; 4]), Tags::default()))
        .collect()
}

#[test]
fn sanitize_keeps_one_pair_or_one_read() {
    let mut tally = Tally::default();
    assert_eq!(
        sanitize_group(records("ok", &[77, 141]), false, &mut tally).len(),
        2
    );
    assert_eq!(
        sanitize_group(records("u", &[4]), false, &mut tally).len(),
        1
    );
    assert!(sanitize_group(records("d", &[77, 77, 141]), false, &mut tally).is_empty());
    assert!(sanitize_group(records("uu", &[4, 4]), false, &mut tally).is_empty());
    assert_eq!(
        tally,
        Tally {
            total: 8,
            discarded: 5
        }
    );
    let mut kept = Tally::default();
    let first = sanitize_group(records("d", &[77, 141, 77, 141, 4]), true, &mut kept);
    assert_eq!(
        first.iter().map(RawRecord::flags).collect::<Vec<_>>(),
        [77, 141]
    );
    assert_eq!(
        sanitize_group(records("uu", &[4, 4, 4]), true, &mut kept).len(),
        1
    );
    assert_eq!(
        kept,
        Tally {
            total: 8,
            discarded: 5
        }
    );
    // One first, one second and an unpaired read: all kept, as Picard.
    assert_eq!(
        sanitize_group(records("p", &[77, 141, 4]), false, &mut kept).len(),
        3
    );
    let mut mismatch = Tally::default();
    let missing = vec![mapped("m", 4, b"ACGT", None, Tags::default())];
    assert!(sanitize_group(missing, true, &mut mismatch).is_empty());
    assert_eq!(mismatch.discarded, 1);
}

#[test]
fn percent_prints_as_decimal_format_prints_it() {
    for (value, text) in [
        (0.75, "75.000%"),
        (1.0 / 9.0, "11.111%"),
        (1.0 / 3000.0, "0.033%"),
        (0.0, "0.000%"),
        (0.1, "10.000%"),
        (0.0001, "0.010%"),
        (1.0, "100.000%"),
    ] {
        assert_eq!(percent(value), text, "{value}");
    }
    assert_eq!(percent(f64::NAN), "NaN");
}

#[test]
fn the_discard_check_is_strict() {
    let tally = Tally {
        total: 9,
        discarded: 1,
    };
    let error = check_discards(tally, 0.1).expect_err("over");
    assert_eq!(
        error.to_string(),
        "Discarded 11.111% which is above MAX_DISCARD_FRACTION of 10.000%"
    );
    check_discards(tally, 0.12).expect("under");
    check_discards(Tally::default(), 0.0).expect("no read: NaN passes");
}

#[test]
fn detection_reads_oq_when_restoring_and_flags_a_read_with_no_group() {
    let header: sam::Header = "@RG\tID:a\n@RG\tID:b\n".parse().expect("header");
    let mut detection = Detection::new(&header, true);
    let illumina = mapped(
        "x",
        4,
        b"AC",
        Some(&[40, 40]),
        tags(vec![(*b"RG", text("a"))]),
    );
    let oq = tags(vec![(*b"RG", text("b")), (*b"OQ", text("##"))]);
    let standard = mapped("y", 4, b"AC", Some(&[40, 40]), oq);
    detection.see(&illumina).expect("see");
    detection.see(&standard).expect("see");
    let formats = detection.formats().expect("formats");
    assert_eq!(formats[b"a".as_slice()], QualityFormat::Illumina);
    assert_eq!(formats[b"b".as_slice()], QualityFormat::Standard);
    let mut detection = Detection::new(&header, true);
    detection
        .see(&mapped("z", 4, b"AC", Some(&[40, 40]), Tags::default()))
        .expect("see");
    let error = detection.formats().expect_err("no group");
    assert!(error.to_string().contains("record z"), "{error}");
}

#[test]
fn revert_bam_by_default_as_picard() {
    let dir = scratch("default");
    let out = dir.join("out.sam");
    let input = data("revert.bam");
    let inv = invocation(&[
        &format!("I={}", input.display()),
        &format!("O={}", out.display()),
    ]);
    run_tool(&inv).expect("run");
    let written = std::fs::read_to_string(&out).expect("out");
    let reads = |name: &str, quals: &str, group: &str| {
        let bases = "ACGTACGTACGTACGTACGT";
        format!(
            "{name}\t77\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quals}\tRG:Z:{group}\n\
             {name}\t141\t*\t0\t0\t*\t*\t0\t0\t{bases}\tIIIIIIIIIIIIIIIIIIII\tRG:Z:{group}\n"
        )
    };
    let all_i = "IIIIIIIIIIIIIIIIIIII";
    let expected = [
        "@HD\tVN:1.6\tSO:queryname\n".to_owned(),
        "@RG\tID:rg1\tSM:s1\tLB:lib1\tPU:unit1\tPL:ILLUMINA\n".to_owned(),
        "@RG\tID:rg2\tSM:s1\tLB:lib2\tPU:unit2\tPL:ILLUMINA\n".to_owned(),
        reads("a1", "#$%&'()*+,-./0123456", "rg1").replacen("RG:Z:rg1\n", "RG:Z:rg1\tXI:i:7\n", 1),
        reads("a2", all_i, "rg2"),
        reads("a3", all_i, "rg1"),
        reads("a4", all_i, "rg1"),
        reads("a5", all_i, "rg1"),
        "u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTACGTACGTACGT\t#$%&'()*+,-./0123456\tRG:Z:rg1\n"
            .to_owned(),
        "u2\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII\tRG:Z:rg1\tOQ:Z:\n"
            .to_owned(),
    ]
    .concat();
    assert_eq!(written, expected);
}

#[test]
fn one_file_per_read_group() {
    let dir = scratch("by-group");
    let input = data("revert.bam");
    let inv = invocation(&[
        &format!("I={}", input.display()),
        &format!("O={}", dir.display()),
        "OBR=true",
        "OBRFF=sam",
    ]);
    run_tool(&inv).expect("run");
    let rg2 = std::fs::read_to_string(dir.join("rg2.sam")).expect("rg2");
    assert!(
        rg2.starts_with("@HD\tVN:1.6\tSO:queryname\n@RG\tID:rg2\t"),
        "{rg2}"
    );
    assert_eq!(rg2.lines().filter(|l| !l.starts_with('@')).count(), 2);
}

#[test]
fn a_header_read_group_missing_from_the_map_fails_before_any_file() {
    let dir = scratch("map-missing");
    let map = dir.join("map.tsv");
    let target = dir.join("x.bam");
    std::fs::write(
        &map,
        format!("READ_GROUP_ID\tOUTPUT\nrg1\t{}\n", target.display()),
    )
    .expect("map");
    let inv = invocation(&[
        &format!("I={}", data("revert.bam").display()),
        &format!("OM={}", map.display()),
        "OBR=true",
    ]);
    let error = run_tool(&inv).expect_err("rg2 missing");
    assert!(
        error
            .to_string()
            .starts_with("Read group id rg2 not found in OUTPUT_MAP {rg1="),
        "{error}"
    );
    assert!(!target.exists());
}

#[test]
fn unknown_order_on_another_input_order_is_refused() {
    let dir = scratch("unknown");
    let inv = invocation(&[
        &format!("I={}", data("revert.bam").display()),
        &format!("O={}", dir.join("o.bam").display()),
        "SO=unknown",
    ]);
    let error = run_tool(&inv).expect_err("unknown");
    assert!(
        error.to_string().starts_with("SORT_ORDER=unknown"),
        "{error}"
    );
    assert!(!dir.join("o.bam").exists());
}

#[test]
fn a_failed_sanitize_check_leaves_no_file() {
    let dir = scratch("discard");
    let sam = dir.join("in.sam");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:unsorted\n@RG\tID:a\tSM:s\n\
         d\t77\t*\t0\t0\t*\t*\t0\t0\tAC\t##\tRG:Z:a\n\
         d\t77\t*\t0\t0\t*\t*\t0\t0\tAC\t##\tRG:Z:a\n\
         ok\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t##\tRG:Z:a\n",
    )
    .expect("sam");
    let out = dir.join("o.sam");
    let inv = invocation(&[
        &format!("I={}", sam.display()),
        &format!("O={}", out.display()),
        "SANITIZE=true",
    ]);
    let error = run_tool(&inv).expect_err("discarded");
    assert_eq!(
        error.to_string(),
        "Discarded 66.667% which is above MAX_DISCARD_FRACTION of 1.000%"
    );
    assert!(!out.exists());
    let inv = invocation(&[
        &format!("I={}", sam.display()),
        &format!("O={}", out.display()),
        "SANITIZE=true",
        "KEEP_FIRST_DUPLICATE=true",
        "MAX_DISCARD_FRACTION=0.5",
    ]);
    run_tool(&inv).expect_err("one of two d discarded, d has no second: all discarded");
}

#[test]
fn a_read_group_id_that_leaves_the_directory_is_refused() {
    let dir = scratch("obr-ids");
    let out = dir.to_str().expect("path");
    let options = options(&["I=x", &format!("O={out}"), "OUTPUT_BY_READGROUP=true"]);
    for id in ["../x", "a/b", ".", ".."] {
        let header: sam::Header = format!("@RG\tID:{id}\n").parse().expect("header");
        let error = group_files(&options, &header).expect_err(id);
        assert!(matches!(error, Error::Usage(_)), "{id}: {error}");
        assert!(error.to_string().contains(id), "{id}: {error}");
    }
    let header: sam::Header = "@RG\tID:a b\n".parse().expect("header");
    let files = group_files(&options, &header).expect("a space is Picard's name");
    assert_eq!(files[0].1, dir.join("a b.bam"));
}

#[test]
fn a_run_with_an_escaping_read_group_id_makes_no_file() {
    let dir = scratch("obr-escape");
    let out = dir.join("out");
    std::fs::create_dir_all(&out).expect("out");
    let sam = dir.join("in.sam");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:c1\tLN:1000\n@RG\tID:../x\tSM:s\n\
         r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:../x\n",
    )
    .expect("sam");
    let inv = invocation(&[
        &format!("I={}", sam.display()),
        &format!("O={}", out.display()),
        "OUTPUT_BY_READGROUP=true",
    ]);
    let error = run_tool(&inv).expect_err("an ID with / names a file outside OUTPUT");
    assert!(matches!(error, Error::Usage(_)), "{error}");
    assert!(error.to_string().contains("../x"), "{error}");
    assert!(!dir.join("x.bam").exists());
    assert!(!dir.join("x.sam").exists());
    let made: Vec<_> = std::fs::read_dir(&out).expect("out").collect();
    assert!(made.is_empty(), "{made:?}");
}
