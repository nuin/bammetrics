//! The header of `ValidateSamFile` against Picard 3.5.0: each line below is
//! the byte content of a W30 probe report (`probes/out*`, the same bytes as
//! `tests/data/validate_sam/expected/`), with the input path as `<path>`.

use std::path::PathBuf;

use super::*;
use crate::interval_ops::Header;
use crate::validate_sam::report::Mode;
use crate::validate_sam::run_cli;
use crate::validate_sam::testing::{Breaker, Fields, RawBam};

const HD: &str = "@HD\tVN:1.6\tSO:unsorted\n";
const SQ: &str = "@SQ\tSN:chr1\tLN:1000\n";
const RG: &str = "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";
const REFS: [(&str, u32); 1] = [("chr1", 1000)];

/// Binary references: names and lengths.
type Refs = Vec<(&'static str, u32)>;

/// A scratch directory of its own per test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-validate-sam-header-{}-{test}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// `run_cli` on `bam` in `mode` (with `extra` arguments): the exit status
/// and standard output, the input's path written as `<path>`.
fn validate_bam(test: &str, bam: &RawBam, mode: &str, extra: &[&str]) -> (i32, String) {
    let scratch = Scratch::new(test);
    let path = scratch.0.join("in.bam");
    bam.write(&path).expect("scratch BAM");
    let mut args = vec![format!("I={}", path.display()), format!("MODE={mode}")];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let status = run_cli(&args, &mut stdout, &mut stderr, "validate_sam: ");
    let text = String::from_utf8(stdout).expect("UTF-8 report");
    (status, text.replace(&path.display().to_string(), "<path>"))
}

/// The VERBOSE report of a BAM with header `text`, the binary references
/// `refs` and no record.
fn verbose(test: &str, text: &str, refs: &[(&str, u32)]) -> (i32, String) {
    validate_bam(test, &RawBam::new(text, refs), "VERBOSE", &[])
}

/// A codec error line pair of a BAM.
fn codec(kind: &str, reason: &str, line: &str) -> String {
    format!("ERROR::{kind}:File <path>, Error parsing SAM header. {reason}. Line:\n{line}\n")
}

#[test]
fn codec_rows() {
    let cases: &[(&str, String, String)] = &[
        (
            "unrecognized_type",
            format!("{HD}{SQ}{RG}@XY\tAB:cd\n"),
            codec(
                "UNRECOGNIZED_HEADER_TYPE",
                "Unrecognized header record type",
                "@XY\tAB:cd",
            ),
        ),
        (
            "unrecognized_lower",
            format!("@hd\tVN:1.6\n{SQ}{RG}"),
            codec(
                "UNRECOGNIZED_HEADER_TYPE",
                "Unrecognized header record type",
                "@hd\tVN:1.6",
            ),
        ),
        (
            "poorly_formatted",
            format!("{HD}@SQ\tSN:chr1\tLN:1000\tXY\n{RG}"),
            codec(
                "POORLY_FORMATTED_HEADER_TAG",
                "Problem parsing @SQ key:value pair",
                "@SQ\tSN:chr1\tLN:1000\tXY",
            ),
        ),
        (
            "multiply_defined",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tSM:t\tPL:ILLUMINA\n"),
            codec(
                "HEADER_TAG_MULTIPLY_DEFINED",
                "Problem parsing @RG key:value pair SM:t clashes with SM:s",
                "@RG\tID:rg1\tSM:s\tSM:t\tPL:ILLUMINA",
            ),
        ),
        (
            "invalid_key",
            format!("{HD}@SQ\tSN:chr1\tLN:1000\tXYZ:1\n{RG}"),
            codec(
                "HEADER_TAG_INVALID_KEY",
                "Problem parsing @SQ key:value pair XYZ:<value> key is not two characters",
                "@SQ\tSN:chr1\tLN:1000\tXYZ:1",
            ),
        ),
        (
            "one_char_key",
            format!("{HD}@SQ\tSN:chr1\tLN:1000\tX:1\n{RG}"),
            codec(
                "HEADER_TAG_INVALID_KEY",
                "Problem parsing @SQ key:value pair X:<value> key is not two characters",
                "@SQ\tSN:chr1\tLN:1000\tX:1",
            ),
        ),
        (
            "rg_missing_sm",
            format!("{HD}{SQ}@RG\tID:rg1\tPL:ILLUMINA\n"),
            codec(
                "HEADER_RECORD_MISSING_REQUIRED_TAG",
                "@RG line missing SM tag",
                "@RG\tID:rg1\tPL:ILLUMINA",
            ),
        ),
        (
            "pg_missing_id",
            format!("{HD}{SQ}{RG}@PG\tPN:x\n"),
            codec(
                "HEADER_RECORD_MISSING_REQUIRED_TAG",
                "@PG line missing ID tag",
                "@PG\tPN:x",
            ),
        ),
        (
            "hd_missing_vn",
            format!("@HD\tSO:unsorted\n{SQ}{RG}"),
            codec(
                "HEADER_RECORD_MISSING_REQUIRED_TAG",
                "@HD line missing VN tag",
                "@HD\tSO:unsorted",
            ),
        ),
        (
            "go_bad",
            format!("@HD\tVN:1.6\tGO:bogus\n{SQ}{RG}"),
            codec(
                "HEADER_TAG_NON_CONFORMING_VALUE",
                "@HD line has non-conforming GO tag value: bogus.",
                "@HD\tVN:1.6\tGO:bogus",
            ),
        ),
        (
            "pi_bad",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tPI:abc\n"),
            codec(
                "INVALID_PREDICTED_MEDIAN_INSERT_SIZE",
                "PI is not numeric: abc",
                "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tPI:abc",
            ),
        ),
    ];
    for (name, text, expected) in cases {
        assert_eq!(verbose(name, text, &REFS), (3, expected.clone()), "{name}");
    }
}

#[test]
fn sq_missing_tags_drop_the_line() {
    // `@SQ SN:chr1`: no text dictionary, so the binary one is kept.
    let (status, text) = verbose("sq_missing_ln", &format!("{HD}@SQ\tSN:chr1\n{RG}"), &REFS);
    assert_eq!(status, 3);
    assert_eq!(
        text,
        codec(
            "HEADER_RECORD_MISSING_REQUIRED_TAG",
            "@SQ line missing LN tag",
            "@SQ\tSN:chr1"
        )
    );
    let (status, text) = verbose("sq_missing_sn", &format!("{HD}@SQ\tLN:1000\n{RG}"), &REFS);
    assert_eq!(status, 3);
    assert_eq!(
        text,
        codec(
            "HEADER_RECORD_MISSING_REQUIRED_TAG",
            "@SQ line missing SN tag",
            "@SQ\tLN:1000"
        )
    );
}

#[test]
fn rg_missing_id_then_no_read_group() {
    let (status, text) = verbose(
        "rg_missing_id",
        &format!("{HD}{SQ}@RG\tSM:s\tPL:ILLUMINA\n"),
        &REFS,
    );
    assert_eq!(status, 3);
    assert_eq!(
        text,
        codec(
            "HEADER_RECORD_MISSING_REQUIRED_TAG",
            "@RG line missing ID tag",
            "@RG\tSM:s\tPL:ILLUMINA"
        ) + "ERROR::MISSING_READ_GROUP:Read groups is empty\n"
    );
}

#[test]
fn dt_bad_is_a_warning() {
    let text = format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tDT:notadate\n");
    assert_eq!(
        verbose("dt_bad", &text, &REFS),
        (
            1,
            "WARNING::INVALID_DATE_STRING:File <path>, Error parsing SAM header. DT tag value \
             'notadate' is not parseable as a date. Line:\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tDT:notadate\n"
                .to_owned()
        )
    );
}

#[test]
fn line_three_errors_field_order() {
    let line = "@SQ\tSN:chr1\tLN:1000\tXY\tXYZ:1\tSN:chr2";
    let (status, text) = verbose("three", &format!("{HD}{line}\n{RG}"), &REFS);
    assert_eq!(status, 3);
    assert_eq!(
        text,
        codec(
            "POORLY_FORMATTED_HEADER_TAG",
            "Problem parsing @SQ key:value pair",
            line
        ) + &codec(
            "HEADER_TAG_INVALID_KEY",
            "Problem parsing @SQ key:value pair XYZ:<value> key is not two characters",
            line
        ) + &codec(
            "HEADER_TAG_MULTIPLY_DEFINED",
            "Problem parsing @SQ key:value pair SN:chr2 clashes with SN:chr1",
            line
        )
    );
}

#[test]
fn hd_vn_empty_two_lines() {
    let line = "@HD\tVN:\tSO:unsorted";
    let (status, text) = verbose("vn_empty", &format!("{line}\n{SQ}{RG}"), &REFS);
    assert_eq!(status, 3);
    assert_eq!(
        text,
        codec(
            "POORLY_FORMATTED_HEADER_TAG",
            "Problem parsing @HD key:value pair",
            line
        ) + &codec(
            "HEADER_RECORD_MISSING_REQUIRED_TAG",
            "@HD line missing VN tag",
            line
        )
    );
}

#[test]
fn rg_pl_empty_two_errors() {
    let line = "@RG\tID:rg1\tSM:s\tPL:";
    let (status, text) = verbose("pl_empty", &format!("{HD}{SQ}{line}\n"), &REFS);
    assert_eq!(status, 3);
    assert_eq!(
        text,
        codec(
            "POORLY_FORMATTED_HEADER_TAG",
            "Problem parsing @RG key:value pair",
            line
        ) + "ERROR::MISSING_PLATFORM_VALUE:Read name rg1, A platform (PL) attribute was not \
             found for read group \n"
    );
}

#[test]
fn validator_rows() {
    let cases: &[(&str, String, Refs, i32, &str)] = &[
        (
            "hd_vn_bad",
            format!("@HD\tVN:2.0\tSO:unsorted\n{SQ}{RG}"),
            REFS.to_vec(),
            3,
            "ERROR::INVALID_VERSION_NUMBER:Header version: 2.0 does not match any of the \
             acceptable versions: 1.0, 1.3, 1.4, 1.5, 1.6\n",
        ),
        (
            "long_ref",
            format!("{HD}@SQ\tSN:chr1\tLN:536870913\n{RG}"),
            vec![("chr1", 536870913)],
            1,
            "WARNING::REF_SEQ_TOO_LONG_FOR_BAI:Reference sequences are too long for BAI \
             indexing: SAMSequenceRecord(name=chr1,length=536870913,dict_index=0,assembly=null,\
             alternate_names=[])\n",
        ),
        (
            "long_ref_two",
            format!(
                "{HD}@SQ\tSN:chr1\tLN:536870913\tAS:b37\n@SQ\tSN:chr2\tLN:10\n\
                 @SQ\tSN:chr3\tLN:600000000\tAN:x,y\n{RG}"
            ),
            vec![("chr1", 536870913), ("chr2", 10), ("chr3", 600000000)],
            1,
            "WARNING::REF_SEQ_TOO_LONG_FOR_BAI:Reference sequences are too long for BAI \
             indexing: SAMSequenceRecord(name=chr1,length=536870913,dict_index=0,assembly=b37,\
             alternate_names=[]), SAMSequenceRecord(name=chr3,length=600000000,dict_index=2,\
             assembly=null,alternate_names=[x, y])\n",
        ),
        (
            "long_ref_alt_order",
            format!("{HD}@SQ\tSN:chr1\tLN:536870913\tAN:zz,a,mm,a\n{RG}"),
            vec![("chr1", 536870913)],
            1,
            "WARNING::REF_SEQ_TOO_LONG_FOR_BAI:Reference sequences are too long for BAI \
             indexing: SAMSequenceRecord(name=chr1,length=536870913,dict_index=0,assembly=null,\
             alternate_names=[zz, a, mm])\n",
        ),
        (
            "no_rg",
            format!("{HD}{SQ}"),
            REFS.to_vec(),
            3,
            "ERROR::MISSING_READ_GROUP:Read groups is empty\n",
        ),
        (
            "dup_rg",
            format!("{HD}{SQ}{RG}{RG}"),
            REFS.to_vec(),
            3,
            "ERROR::DUPLICATE_READ_GROUP_ID:Duplicate read group id: rg1\n",
        ),
        (
            "dup_rg_three",
            format!("{HD}{SQ}{RG}{RG}{RG}"),
            REFS.to_vec(),
            3,
            "ERROR::DUPLICATE_READ_GROUP_ID:Duplicate read group id: rg1\n\
             ERROR::DUPLICATE_READ_GROUP_ID:Duplicate read group id: rg1\n",
        ),
        (
            "rg_no_pl",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\n"),
            REFS.to_vec(),
            3,
            "ERROR::MISSING_PLATFORM_VALUE:Read name rg1, A platform (PL) attribute was not \
             found for read group \n",
        ),
        (
            "rg_pl_bad",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tPL:FOO\n"),
            REFS.to_vec(),
            3,
            "ERROR::INVALID_PLATFORM_VALUE:Read name rg1, The platform (PL) attribute (FOO) + \
             was not one of the valid values for read group \n",
        ),
    ];
    for (name, text, refs, status, expected) in cases {
        assert_eq!(
            verbose(name, text, refs),
            (*status, (*expected).to_owned()),
            "{name}"
        );
    }
}

#[test]
fn clean_cases() {
    let cases: &[(&str, String, Refs)] = &[
        (
            "trailing_tab",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tPL:ILLUMINA\t\n"),
            REFS.to_vec(),
        ),
        (
            "same_value_twice",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tSM:s\tPL:ILLUMINA\n"),
            REFS.to_vec(),
        ),
        (
            "colon_in_value",
            format!("{HD}@SQ\tSN:chr1\tLN:1000\tUR:file:/x\n{RG}"),
            REFS.to_vec(),
        ),
        ("no_hd", format!("{SQ}{RG}"), REFS.to_vec()),
        (
            "so_bad",
            format!("@HD\tVN:1.6\tSO:bogus\n{SQ}{RG}"),
            REFS.to_vec(),
        ),
        (
            "dt_good",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tDT:2020-01-01\n"),
            REFS.to_vec(),
        ),
        (
            "rg_pl_lower",
            format!("{HD}{SQ}@RG\tID:rg1\tSM:s\tPL:illumina\n"),
            REFS.to_vec(),
        ),
        (
            "long_ref_edge",
            format!("{HD}@SQ\tSN:chr1\tLN:536870912\n{RG}"),
            vec![("chr1", 536870912)],
        ),
    ];
    for (name, text, refs) in cases {
        assert_eq!(
            verbose(name, text, refs),
            (0, "No errors found\n".to_owned()),
            "{name}"
        );
    }
    // `LN:-5`, the binary length the same.
    let bam = RawBam::new(
        &format!("{HD}@SQ\tSN:chr1\tLN:-5\n{RG}"),
        &[("chr1", u32::MAX - 4)],
    );
    assert_eq!(
        validate_bam("ln_negative", &bam, "VERBOSE", &[]),
        (0, "No errors found\n".to_owned())
    );
    // No text `@SQ`, one binary reference and a mapped record: the binary
    // dictionary is the header's.
    let bam = RawBam::new(&format!("{HD}{RG}"), &REFS).record(Fields::mapped("r1"));
    assert_eq!(
        validate_bam("binary_only", &bam, "VERBOSE", &[]),
        (0, "No errors found\n".to_owned())
    );
}

#[test]
fn dup_pg_two_rgs_order() {
    let text = format!(
        "{HD}{SQ}@RG\tID:b\tSM:s\n@RG\tID:a\tSM:s\tPL:FOO\n@RG\tID:b\tSM:s\tPL:x\n\
         @PG\tID:p\tPN:x\n"
    );
    let (status, report) = verbose("pg_two_rgs", &text, &REFS);
    assert_eq!(status, 3);
    assert_eq!(
        report,
        "ERROR::MISSING_PLATFORM_VALUE:Read name b, A platform (PL) attribute was not found \
         for read group \n\
         ERROR::INVALID_PLATFORM_VALUE:Read name a, The platform (PL) attribute (FOO) + was not \
         one of the valid values for read group \n\
         ERROR::DUPLICATE_READ_GROUP_ID:Duplicate read group id: b\n\
         ERROR::INVALID_PLATFORM_VALUE:Read name b, The platform (PL) attribute (x) + was not \
         one of the valid values for read group \n"
    );
}

/// The header of probe `h_many`: every header rule at once.
fn h_many() -> RawBam {
    RawBam::new(
        "@HD\tVN:2.0\tGO:bogus\n@SQ\tSN:chr1\tLN:536870913\n@XY\tAB:cd\n\
         @RG\tID:rg1\tSM:s\tPI:abc\tDT:notadate\n@RG\tID:rg1\tSM:s\tPL:FOO\n@PG\tPN:x\n\
         @CO\tfree text\n",
        &[("chr1", 536870913)],
    )
}

const H_MANY_HEAD: &str = "ERROR::HEADER_TAG_NON_CONFORMING_VALUE:File <path>, Error parsing SAM \
     header. @HD line has non-conforming GO tag value: bogus.. Line:\n@HD\tVN:2.0\tGO:bogus\n\
     ERROR::UNRECOGNIZED_HEADER_TYPE:File <path>, Error parsing SAM header. Unrecognized header \
     record type. Line:\n@XY\tAB:cd\n";

#[test]
fn h_many_order() {
    let rest = "ERROR::INVALID_PREDICTED_MEDIAN_INSERT_SIZE:File <path>, Error parsing SAM \
         header. PI is not numeric: abc. Line:\n@RG\tID:rg1\tSM:s\tPI:abc\tDT:notadate\n\
         WARNING::INVALID_DATE_STRING:File <path>, Error parsing SAM header. DT tag value \
         'notadate' is not parseable as a date. Line:\n@RG\tID:rg1\tSM:s\tPI:abc\tDT:notadate\n\
         ERROR::HEADER_RECORD_MISSING_REQUIRED_TAG:File <path>, Error parsing SAM header. @PG \
         line missing ID tag. Line:\n@PG\tPN:x\n\
         ERROR::INVALID_VERSION_NUMBER:Header version: 2.0 does not match any of the acceptable \
         versions: 1.0, 1.3, 1.4, 1.5, 1.6\n\
         WARNING::REF_SEQ_TOO_LONG_FOR_BAI:Reference sequences are too long for BAI indexing: \
         SAMSequenceRecord(name=chr1,length=536870913,dict_index=0,assembly=null,\
         alternate_names=[])\n\
         ERROR::MISSING_PLATFORM_VALUE:Read name rg1, A platform (PL) attribute was not found \
         for read group \n\
         ERROR::DUPLICATE_READ_GROUP_ID:Duplicate read group id: rg1\n\
         ERROR::INVALID_PLATFORM_VALUE:Read name rg1, The platform (PL) attribute (FOO) + was \
         not one of the valid values for read group \n";
    assert_eq!(
        validate_bam("many", &h_many(), "VERBOSE", &[]),
        (2, format!("{H_MANY_HEAD}{rest}"))
    );
    let (status, summary) = validate_bam("many_summary", &h_many(), "SUMMARY", &[]);
    assert_eq!(status, 2);
    assert_eq!(
        summary,
        "\n\n## HISTOGRAM\tjava.lang.String\nError Type\tCount\n\
         ERROR:DUPLICATE_READ_GROUP_ID\t1\nERROR:HEADER_RECORD_MISSING_REQUIRED_TAG\t1\n\
         ERROR:HEADER_TAG_NON_CONFORMING_VALUE\t1\nERROR:INVALID_PLATFORM_VALUE\t1\n\
         ERROR:INVALID_PREDICTED_MEDIAN_INSERT_SIZE\t1\nERROR:INVALID_VERSION_NUMBER\t1\n\
         ERROR:MISSING_PLATFORM_VALUE\t1\nERROR:UNRECOGNIZED_HEADER_TYPE\t1\n\
         WARNING:INVALID_DATE_STRING\t1\nWARNING:REF_SEQ_TOO_LONG_FOR_BAI\t1\n\n"
    );
}

#[test]
fn h_many_max_output_two() {
    // Each two-line codec message counts once; the stop is caught inside
    // `validateSamFile`: no record walk, exit by the errors counted so far.
    let bam = h_many().record(Fields::mapped("r1"));
    assert_eq!(
        validate_bam("many_mo2", &bam, "VERBOSE", &["MAX_OUTPUT=2"]),
        (
            3,
            format!("{H_MANY_HEAD}Maximum output of [2] errors reached.\n")
        )
    );
    let (status, _) = validate_bam("many_mo2_summary", &bam, "SUMMARY", &["MAX_OUTPUT=2"]);
    assert_eq!(status, 2);
}

#[test]
fn open_crashes_print_nothing() {
    let cases: &[(&str, String, Refs)] = &[
        (
            "dup_pg",
            format!("{HD}{SQ}{RG}@PG\tID:p\tPN:x\n@PG\tID:p\tPN:y\n"),
            REFS.to_vec(),
        ),
        (
            "sq_ln_text",
            format!("{HD}@SQ\tSN:chr1\tLN:abc\n{RG}"),
            REFS.to_vec(),
        ),
        (
            "text_binary_name_differs",
            format!("{HD}{SQ}{RG}"),
            vec![("chrZ", 1000)],
        ),
    ];
    for (name, text, refs) in cases {
        // A missing terminator would print a line if the check ran first.
        let bam = RawBam::new(text, refs)
            .record(Fields::mapped("r1"))
            .breaker(Breaker::NoEof);
        for mode in ["VERBOSE", "SUMMARY"] {
            assert_eq!(
                validate_bam(name, &bam, mode, &[]),
                (255, String::new()),
                "{name} {mode}"
            );
        }
    }
}

#[test]
fn termination_then_header() {
    let bam =
        RawBam::new(&format!("@HD\tVN:1.6\tGO:bogus\n{SQ}{RG}"), &REFS).breaker(Breaker::NoEof);
    let scratch = Scratch::new("no_eof_and_header");
    let path = scratch.0.join("in.bam");
    bam.write(&path).expect("scratch BAM");
    let uri = crate::create_sequence_dictionary::file_uri(&path).expect("URI");
    let mut stdout = Vec::new();
    let status = run_cli(
        &[format!("I={}", path.display())],
        &mut stdout,
        &mut Vec::new(),
        "validate_sam: ",
    );
    assert_eq!(status, 2);
    assert_eq!(
        String::from_utf8(stdout).expect("UTF-8"),
        format!(
            "WARNING::BAM_FILE_MISSING_TERMINATOR_BLOCK:Read name {uri}, Older BAM file -- does \
             not have terminator block\n{}",
            codec(
                "HEADER_TAG_NON_CONFORMING_VALUE",
                "@HD line has non-conforming GO tag value: bogus.",
                "@HD\tVN:1.6\tGO:bogus"
            )
            .replace("<path>", &path.display().to_string())
        )
    );
}

#[test]
fn header_then_record() {
    let mut fields = Fields::mapped("r1");
    fields.flag |= 0x2;
    let bam = RawBam::new(&format!("@HD\tVN:1.6\tGO:bogus\n{SQ}{RG}"), &REFS).record(fields);
    assert_eq!(
        validate_bam("then_record", &bam, "VERBOSE", &[]),
        (
            3,
            codec(
                "HEADER_TAG_NON_CONFORMING_VALUE",
                "@HD line has non-conforming GO tag value: bogus.",
                "@HD\tVN:1.6\tGO:bogus"
            ) + "ERROR::INVALID_FLAG_PROPER_PAIR:Record 1, Read name r1, Proper pair flag \
                 should not be set for unpaired read.\n"
        )
    );
}

#[test]
fn latin1_line_quoted() {
    // A byte 0xE9 of the BAM text is the character U+00E9, written as UTF-8.
    let mut text = format!("{HD}{SQ}{RG}").into_bytes();
    text.extend_from_slice(b"@XY\tAB:caf\xe9\n");
    let bam = RawBam::with_text_bytes(&text, &REFS);
    assert_eq!(
        validate_bam("latin1", &bam, "VERBOSE", &[]),
        (
            3,
            codec(
                "UNRECOGNIZED_HEADER_TYPE",
                "Unrecognized header record type",
                "@XY\tAB:caf\u{e9}"
            )
        )
    );
}

#[test]
fn header_ends_at_a_line_without_at() {
    // Lines end at `\r` too; NUL padding is a line that does not start with
    // `@`, which ends the header, so the `@XY` after it is never read.
    let bam = RawBam::with_text_bytes(
        b"@HD\tVN:1.6\r\n@SQ\tSN:chr1\tLN:1000\r@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n\0\0@XY\tAB:cd\n",
        &REFS,
    );
    assert_eq!(
        validate_bam("no_at", &bam, "VERBOSE", &[]),
        (0, "No errors found\n".to_owned())
    );
}

#[test]
fn read_group_on_records() {
    let missing = "WARNING::RECORD_MISSING_READ_GROUP:Read name r1, A record is missing a read \
                   group\n";
    let bam = RawBam::new(&format!("{HD}{SQ}{RG}"), &REFS).record(Fields {
        tags: b"NMC\x00".to_vec(),
        ..Fields::mapped("r1")
    });
    assert_eq!(
        validate_bam("rg_missing", &bam, "VERBOSE", &[]),
        (1, missing.to_owned())
    );
    let mut tags = crate::validate_sam::testing::tag_z("RG", "rg1");
    tags.extend_from_slice(&crate::validate_sam::testing::tag_z("RG", "rgX"));
    tags.extend_from_slice(b"NMC\x00");
    let bam = RawBam::new(&format!("{HD}{SQ}{RG}"), &REFS).record(Fields {
        tags,
        ..Fields::mapped("r1")
    });
    // `RG RG NM`: the second `RG` replaces the appended tail, so the `NM`
    // after it is lost from the list (`bam_raw::HtsjdkTags`): Picard 3.5.0
    // prints `MISSING_TAG_NM` too (probe `t3probe3`, 2026-12-10).
    assert_eq!(
        validate_bam("dup_rg_tag", &bam, "VERBOSE", &[]),
        (
            2,
            format!(
                "ERROR::READ_GROUP_NOT_FOUND:Record 1, Read name r1, RG ID on SAMRecord not \
                 found in header: rgX\n{missing}WARNING::MISSING_TAG_NM:Record 1, Read name r1, \
                 NM tag (nucleotide differences) is missing\n"
            )
        )
    );
    let bam = RawBam::new(&format!("{HD}{SQ}{RG}"), &REFS).record(Fields {
        tags: b"RGC\x01NMC\x00".to_vec(),
        ..Fields::mapped("r1")
    });
    assert_eq!(
        validate_bam("rg_int", &bam, "VERBOSE", &[]),
        (255, String::new())
    );
}

#[test]
fn empty_dictionary_line_once() {
    let unplaced = |name: &str| Fields {
        ref_id: -1,
        pos: -1,
        ..Fields::mapped(name)
    };
    let bam = RawBam::new(&format!("{HD}{RG}"), &[])
        .record(unplaced("r1"))
        .record(unplaced("r2"));
    let (_, text) = validate_bam("empty_dictionary", &bam, "VERBOSE", &[]);
    assert_eq!(
        text.matches("ERROR::MISSING_SEQUENCE_DICTIONARY:Sequence dictionary is empty\n")
            .count(),
        1,
        "{text}"
    );
}

#[test]
fn is_same_dictionary_rules() {
    let seq = |name: &str, length: i32, attributes: &[(&str, &str)]| Sequence {
        name: name.to_owned(),
        length,
        attributes: attributes
            .iter()
            .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
            .collect(),
    };
    let file = [seq("chr1", 1000, &[])];
    assert_eq!(
        is_same_dictionary(&file, &[seq("chr1", 1000, &[])]),
        Ok(true)
    );
    assert_eq!(is_same_dictionary(&file, &[seq("chr1", 0, &[])]), Ok(true));
    assert_eq!(
        is_same_dictionary(&file, &[seq("chr1", 1200, &[])]),
        Ok(false)
    );
    assert_eq!(
        is_same_dictionary(&file, &[seq("chr1", 1000, &[]), seq("chr2", 5, &[])]),
        Ok(false)
    );
    assert_eq!(
        is_same_dictionary(&file, &[seq("1", 1000, &[("AN", "x,chr1")])]),
        Ok(true)
    );
    // `M5` on both: compared as numbers, the names not at all.
    let m5 = [seq("a", 1000, &[("M5", "00ABc")])];
    assert_eq!(
        is_same_dictionary(&m5, &[seq("b", 1000, &[("M5", "abc")])]),
        Ok(true)
    );
    assert!(is_same_dictionary(&m5, &[seq("a", 1000, &[("M5", "xyz")])]).is_err());
}

#[test]
fn interval_ops_decode_unchanged() {
    // `decode` still refuses a second `@RG` ID; the validating form keeps it.
    let lines = ["@HD\tVN:1.6", "@RG\tID:a\tSM:s", "@RG\tID:a\tSM:t"];
    assert_eq!(
        Header::decode(lines),
        Err("Read group with group id a already exists in SAMFileHeader!".to_owned())
    );
    let header = Header::decode_validating(&(lines.join("\n") + "\n")).expect("kept");
    assert_eq!(header.read_groups.len(), 2);
    assert!(Header::decode_validating("@PG\tID:p\n@PG\tID:p\n").is_err());
}

#[test]
fn clean_unchanged_for_view_sam() {
    // Outside collecting mode a `DT` is not checked, at any stringency.
    use crate::sam_text::{Stringency, clean_header_line};
    for stringency in [Stringency::Strict, Stringency::Lenient, Stringency::Silent] {
        assert_eq!(
            clean_header_line(b"@RG\tID:a\tSM:s\tDT:notadate", stringency).expect("kept"),
            Some(b"@RG\tID:a\tSM:s\tDT:notadate".to_vec())
        );
    }
    let mut errors = Vec::new();
    let kept = crate::sam_text::decode_collecting("@RG\tID:a\tSM:s\tDT:notadate\n", &mut errors)
        .expect("decoded");
    assert_eq!(kept, "@RG\tID:a\tSM:s\tDT:notadate\n");
    assert_eq!(errors.len(), 1);
    assert_eq!(errors[0].kind, CodecKind::InvalidDate);
}

#[test]
fn max_output_counts_a_codec_error_once() {
    let decoded = decode("@XY\tAB:cd\n@XZ\tAB:cd\n").expect("decoded");
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, Mode::Verbose { max_output: 1 }, &[], false);
    let stop = validate_header(&decoded, None, None, &mut report)
        .ok()
        .flatten();
    assert_eq!(stop, Some(Stop::MaxOutput));
    assert_eq!(
        String::from_utf8(out).expect("UTF-8"),
        "ERROR::UNRECOGNIZED_HEADER_TYPE:Error parsing SAM header. Unrecognized header record \
         type. Line:\n@XY\tAB:cd\n"
    );
}

#[test]
fn a_long_line_of_bad_fields_costs_linear_memory() {
    // A 1 MiB `@SQ` line of 524,282 bad fields (`X`, no colon). Memory bound:
    // one copy of the line, shared by every error, plus at most 96 bytes per
    // error (48 MiB here); no message is built in SUMMARY, two in VERBOSE
    // with MAX_OUTPUT=2. Time bound: 30 s in a debug build.
    let started = std::time::Instant::now();
    let mut line = String::from("@SQ\tSN:chr1\tLN:1000");
    while line.len() < 1 << 20 {
        line.push_str("\tX");
    }
    let decoded = decode(&format!("{HD}{line}\n{RG}")).expect("decoded");
    assert!(decoded.codec.len() > 500_000, "{}", decoded.codec.len());
    let first = &decoded.codec[0].line;
    assert!(
        decoded
            .codec
            .iter()
            .all(|e| std::sync::Arc::ptr_eq(&e.line, first))
    );
    assert!(std::mem::size_of::<crate::sam_text::CodecError>() <= 96);
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, Mode::Summary, &[], false);
    assert_eq!(
        validate_header(&decoded, Some("x"), None, &mut report).ok(),
        Some(None)
    );
    assert_eq!(report.finish(None).expect("written"), 3);
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, Mode::Verbose { max_output: 2 }, &[], false);
    let stop = validate_header(&decoded, None, None, &mut report)
        .ok()
        .flatten();
    assert_eq!(stop, Some(Stop::MaxOutput));
    let prefix = "ERROR::POORLY_FORMATTED_HEADER_TAG:Error parsing SAM header. Problem parsing \
                  @SQ key:value pair. Line:\n";
    assert_eq!(out.len(), 2 * (prefix.len() + line.len() + 1));
    assert!(started.elapsed() < std::time::Duration::from_secs(30));
}

#[test]
fn the_field_cap_refuses_before_the_errors() {
    let mut errors = Vec::new();
    let tabs = "\tX".repeat(crate::interval_ops::MAX_HEADER_FIELDS + 1);
    let result = crate::sam_text::decode_collecting(&format!("@SQ{tabs}\n"), &mut errors);
    assert!(result.is_err());
    assert!(errors.is_empty());
}

#[test]
fn the_line_cap_counts_lines_with_no_tab() {
    let mut errors = Vec::new();
    let lines = "@CO\n".repeat(crate::interval_ops::MAX_HEADER_FIELDS + 1);
    let result = crate::sam_text::decode_collecting(&lines, &mut errors);
    let message = result.expect_err("refused");
    assert!(message.contains("lines and fields"), "{message}");
    assert!(errors.is_empty());
}

#[test]
fn the_error_cap_refuses_a_header_of_bad_lines() {
    let mut errors = Vec::new();
    let cap = crate::sam_text::MAX_CODEC_ERRORS;
    let lines = "@X\n".repeat(cap + 1);
    let result = crate::sam_text::decode_collecting(&lines, &mut errors);
    let message = result.expect_err("refused");
    assert!(message.contains("errors, the most kept"), "{message}");
    assert_eq!(errors.len(), cap);
}
