//! The rule framework: the type table against htsjdk's, the line and table
//! forms, `MAX_OUTPUT`, `IGNORE`, the exit status, the options, and the
//! `OUTPUT` file.

use std::path::{Path, PathBuf};

use super::report::{Mode, Report, Stop};
use super::testing::{Breaker, Fields, RawBam};
use super::types::{Severity, Type, ValidationError};
use super::*;

const TYPES_TSV: &str = include_str!("../../../../tests/data/validate_sam/types.tsv");
const HEADER: &str =
    "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n";
const REFS: [(&str, u32); 1] = [("chr1", 1000)];

/// A scratch directory of its own per test, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "bammetrics-validate-sam-{}-{test}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("scratch directory");
        Scratch(dir)
    }

    fn bam(&self, name: &str, bam: &RawBam) -> PathBuf {
        let path = self.0.join(name);
        bam.write(&path).expect("scratch BAM");
        path
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn clean_bam() -> RawBam {
    RawBam::new(HEADER, &REFS).record(Fields::mapped("r1"))
}

/// `run_cli` on `args`: the exit status, standard output and standard error.
fn run(args: &[String]) -> (i32, String, String) {
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let status = run_cli(args, &mut stdout, &mut stderr, "validate_sam: ");
    (
        status,
        String::from_utf8(stdout).expect("UTF-8 output"),
        String::from_utf8(stderr).expect("UTF-8 errors"),
    )
}

fn arg(key: &str, value: impl AsRef<Path>) -> String {
    format!("{key}={}", value.as_ref().display())
}

/// `tests/data/validate_sam`.
pub(super) fn corpus() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/validate_sam")
}

/// The differences of the corpus case `name` (a row of `cases.tsv`, its input
/// and arguments) from Picard's report and exit status in both modes, as the
/// gate `crates/core/tests/validate_sam.rs` takes them: `<path>` and `<uri>`
/// put back, an array's hash after `[I@` masked. Empty when equal.
pub(super) fn corpus_case(name: &str) -> Vec<String> {
    let cases = std::fs::read_to_string(corpus().join("cases.tsv")).expect("cases.tsv");
    let row: Vec<&str> = cases
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .find(|fields| fields[0] == name)
        .unwrap_or_else(|| panic!("{name} is not in cases.tsv"));
    let input = std::path::absolute(corpus().join(row[2])).expect("absolute path");
    let codes = std::fs::read_to_string(corpus().join("expected/codes.tsv")).expect("codes");
    let uri = crate::create_sequence_dictionary::file_uri(&input).expect("URI");
    let mask = |text: &str| {
        let mut out = String::new();
        let mut rest = text;
        while let Some(at) = rest.find("[I@") {
            out.push_str(&rest[..at + 3]);
            rest = &rest[at + 3..];
            let digits = rest
                .find(|c: char| !c.is_ascii_hexdigit())
                .unwrap_or(rest.len());
            if digits > 0 {
                out.push_str("<hash>");
            }
            rest = &rest[digits..];
        }
        out + rest
    };
    let mut problems = Vec::new();
    for mode in ["VERBOSE", "SUMMARY"] {
        let expected =
            std::fs::read_to_string(corpus().join(format!("expected/{name}.{mode}.txt")))
                .unwrap_or_else(|_| panic!("{name}: no expected report"))
                .replace("<uri>", &uri)
                .replace("<path>", &input.display().to_string());
        let key = format!("{name}.{mode}\t");
        let code: i32 = codes
            .lines()
            .find_map(|line| line.strip_prefix(&key))
            .expect("a code")
            .parse()
            .expect("a number");
        let code = if code == -1 { 255 } else { code };
        let mut args = vec![arg("I", &input), format!("MODE={mode}")];
        for extra in row[3].split_whitespace() {
            args.push(match extra.split_once('=') {
                Some((key, value)) if corpus().join(value).is_file() => {
                    arg(key, corpus().join(value))
                }
                _ => extra.to_owned(),
            });
        }
        let (status, out, err) = run(&args);
        if (status, mask(&out)) != (code, mask(&expected)) {
            problems.push(format!(
                "{name} {mode}: status {status} (Picard {code})\n{out}--- Picard\n{expected}--- stderr\n{err}"
            ));
        }
    }
    problems
}

/// Every case of `names` equals Picard.
pub(super) fn assert_corpus(names: &[&str]) {
    let problems: Vec<String> = names.iter().flat_map(|name| corpus_case(name)).collect();
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

fn error(kind: Type) -> ValidationError {
    ValidationError::new(kind, "m").named(b"r".to_vec()).at(1)
}

/// The bytes a report writes for `errors` in `mode`, its stop and status.
fn report(mode: Mode, errors: &[ValidationError], ignore: &[Type], iw: bool) -> (String, i32) {
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, mode, ignore, iw);
    let mut stopped = None;
    for e in errors {
        if let Some(stop) = report.add(e.clone()).expect("written") {
            stopped = Some(stop);
            break;
        }
    }
    let status = report.finish(stopped).expect("written");
    (String::from_utf8(out).expect("UTF-8"), status)
}

#[test]
fn types_match_htsjdk() {
    let rows: Vec<Vec<&str>> = TYPES_TSV
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 68);
    assert_eq!(Type::ALL.len(), 68);
    for (kind, row) in Type::ALL.into_iter().zip(&rows) {
        assert_eq!(kind.name(), row[0]);
        assert_eq!(kind.severity().name(), row[1], "{}", row[0]);
        assert_eq!(kind.ordinal().to_string(), row[2], "{}", row[0]);
        assert_eq!(Type::parse(row[0]), Some(kind));
        assert_eq!(kind.histogram_string(), format!("{}:{}", row[1], row[0]));
    }
    let warnings = Type::ALL
        .into_iter()
        .filter(|t| t.severity() == Severity::Warning)
        .count();
    assert_eq!(warnings, 10);
    assert_eq!(Type::parse("invalid_cigar"), None);
}

#[test]
fn line_forms() {
    let line = |e: ValidationError| {
        let mut out = Vec::new();
        e.write_line(&mut out).expect("written");
        String::from_utf8(out).expect("UTF-8")
    };
    let flag = Type::INVALID_FLAG_PROPER_PAIR;
    let text = "Proper pair flag should not be set for unpaired read.";
    assert_eq!(
        line(ValidationError::new(flag, text).named(b"r1".to_vec()).at(1)),
        format!("ERROR::INVALID_FLAG_PROPER_PAIR:Record 1, Read name r1, {text}\n")
    );
    assert_eq!(
        line(
            ValidationError::new(Type::MATE_NOT_FOUND, "Mate not found for paired read")
                .named(b"p".to_vec())
        ),
        "ERROR::MATE_NOT_FOUND:Read name p, Mate not found for paired read\n"
    );
    assert_eq!(
        line(ValidationError::new(
            Type::TRUNCATED_FILE,
            "File is truncated"
        )),
        "ERROR::TRUNCATED_FILE:File is truncated\n"
    );
    assert_eq!(
        line(ValidationError::new(flag, text).named(Vec::new()).at(3)),
        format!("ERROR::INVALID_FLAG_PROPER_PAIR:Record 3, Read name , {text}\n")
    );
    assert_eq!(
        line(ValidationError::new(flag, text).named(b"*".to_vec()).at(2)),
        format!("ERROR::INVALID_FLAG_PROPER_PAIR:Record 2, Read name *, {text}\n")
    );
    assert_eq!(
        line(
            ValidationError::new(
                Type::BAM_FILE_MISSING_TERMINATOR_BLOCK,
                "Older BAM file -- does not have terminator block"
            )
            .named(b"file:///tmp/a%20b.bam".to_vec())
        ),
        "WARNING::BAM_FILE_MISSING_TERMINATOR_BLOCK:Read name file:///tmp/a%20b.bam, \
         Older BAM file -- does not have terminator block\n"
    );
    // A record number of 0 prints no slot (Java's `recordNumber > 0`); a name
    // byte above 0x7F is the Java character of that value, written as UTF-8.
    assert_eq!(
        line(
            ValidationError::new(flag, text)
                .named(vec![b'r', 0xE9])
                .at(0)
        ),
        format!("ERROR::INVALID_FLAG_PROPER_PAIR:Read name r\u{e9}, {text}\n")
    );
}

#[test]
fn summary_bytes() {
    let one = [ValidationError::new(Type::INVALID_FLAG_PROPER_PAIR, "x").at(1)];
    assert_eq!(
        report(Mode::Summary, &one, &[], false),
        (
            "\n\n## HISTOGRAM\tjava.lang.String\nError Type\tCount\nERROR:INVALID_FLAG_PROPER_PAIR\t1\n\n"
                .to_owned(),
            3
        )
    );
    // Probe `mix_s` of spec-driver section 3, its errors raised in file order.
    let mix: Vec<ValidationError> = [
        Type::MISSING_TAG_NM,
        Type::INVALID_MAPPING_QUALITY,
        Type::QUALITY_NOT_STORED,
        Type::INVALID_MAPPING_QUALITY,
        Type::MISSING_TAG_NM,
        Type::INVALID_MAPPING_QUALITY,
    ]
    .into_iter()
    .map(error)
    .collect();
    assert_eq!(
        report(Mode::Summary, &mix, &[], false),
        (
            "\n\n## HISTOGRAM\tjava.lang.String\nError Type\tCount\n\
             ERROR:INVALID_MAPPING_QUALITY\t3\nWARNING:MISSING_TAG_NM\t2\n\
             WARNING:QUALITY_NOT_STORED\t1\n\n"
                .to_owned(),
            2
        )
    );
}

#[test]
fn summary_order_error_first() {
    // Ordinal order would put QUALITY_NOT_STORED (63) after the errors too,
    // but ADJACENT_INDEL_IN_CIGAR (15) before them: the table sorts by key.
    let errors: Vec<ValidationError> = [
        Type::ADJACENT_INDEL_IN_CIGAR,
        Type::INVALID_FLAG_PROPER_PAIR,
        Type::MATES_ARE_SAME_END,
        Type::INVALID_FLAG_FIRST_OF_PAIR,
        Type::PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND,
    ]
    .into_iter()
    .map(error)
    .collect();
    let (text, _) = report(Mode::Summary, &errors, &[], false);
    let keys: Vec<&str> = text
        .lines()
        .skip(4)
        .filter_map(|l| l.split('\t').next())
        .filter(|k| !k.is_empty())
        .collect();
    assert_eq!(
        keys,
        [
            "ERROR:INVALID_FLAG_FIRST_OF_PAIR",
            "ERROR:INVALID_FLAG_PROPER_PAIR",
            "ERROR:MATES_ARE_SAME_END",
            "WARNING:ADJACENT_INDEL_IN_CIGAR",
            "WARNING:PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND",
        ]
    );
}

#[test]
fn summary_ignores_max_output() {
    let errors = vec![error(Type::INVALID_FLAG_PROPER_PAIR); 200];
    let (text, status) = report(Mode::Summary, &errors, &[], false);
    assert!(
        text.contains("ERROR:INVALID_FLAG_PROPER_PAIR\t200\n"),
        "{text}"
    );
    assert!(!text.contains("Maximum output"));
    assert_eq!(status, 3);
}

#[test]
fn max_output_counts_warnings() {
    let mut errors = vec![error(Type::INVALID_FLAG_PROPER_PAIR); 99];
    errors.push(error(Type::QUALITY_NOT_STORED));
    errors.push(error(Type::INVALID_FLAG_PROPER_PAIR));
    let (text, status) = report(Mode::Verbose { max_output: 100 }, &errors, &[], false);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 101);
    assert!(lines[99].starts_with("WARNING::QUALITY_NOT_STORED:"));
    assert_eq!(lines[100], "Maximum output of [100] errors reached.");
    assert_eq!(status, 2);

    // MAX_OUTPUT 0, and any value below it, stops after the first line.
    for max_output in [0, -5] {
        let (text, status) = report(Mode::Verbose { max_output }, &errors[98..], &[], false);
        assert_eq!(
            text,
            format!(
                "ERROR::INVALID_FLAG_PROPER_PAIR:Record 1, Read name r, m\n\
                 Maximum output of [{max_output}] errors reached.\n"
            )
        );
        assert_eq!(status, 3);
    }

    // Below the cap no sentence is written.
    let (text, _) = report(Mode::Verbose { max_output: 100 }, &errors[..2], &[], false);
    assert_eq!(text.lines().count(), 2);
}

#[test]
fn ignore_and_ignore_warnings_uncounted() {
    let errors: Vec<ValidationError> = [
        Type::QUALITY_NOT_STORED,
        Type::INVALID_MAPPING_QUALITY,
        Type::MISSING_TAG_NM,
    ]
    .into_iter()
    .map(error)
    .collect();
    let (text, status) = report(
        Mode::Verbose { max_output: 1 },
        &errors,
        &[Type::QUALITY_NOT_STORED],
        false,
    );
    assert_eq!(
        text,
        "ERROR::INVALID_MAPPING_QUALITY:Record 1, Read name r, m\nMaximum output of [1] errors reached.\n"
    );
    assert_eq!(status, 3);
    let (text, status) = report(Mode::Verbose { max_output: 100 }, &errors, &[], true);
    assert_eq!(
        text,
        "ERROR::INVALID_MAPPING_QUALITY:Record 1, Read name r, m\n"
    );
    assert_eq!(status, 3);
    let (text, status) = report(Mode::Summary, &errors[..1], &[], true);
    assert_eq!((text.as_str(), status), ("No errors found\n", 0));
    let (text, status) = report(
        Mode::Summary,
        &errors,
        &[
            Type::INVALID_MAPPING_QUALITY,
            Type::QUALITY_NOT_STORED,
            Type::MISSING_TAG_NM,
        ],
        false,
    );
    assert_eq!((text.as_str(), status), ("No errors found\n", 0));
}

#[test]
fn exit_codes() {
    let warning = error(Type::QUALITY_NOT_STORED);
    let failure = error(Type::INVALID_CIGAR);
    for mode in [Mode::Summary, Mode::Verbose { max_output: 100 }] {
        assert_eq!(report(mode, &[], &[], false).1, 0);
        assert_eq!(
            report(mode, std::slice::from_ref(&warning), &[], false).1,
            1
        );
        assert_eq!(
            report(mode, &[warning.clone(), failure.clone()], &[], false).1,
            2
        );
        assert_eq!(
            report(mode, std::slice::from_ref(&failure), &[], false).1,
            3
        );
    }
}

#[test]
fn crash_line_concatenation() {
    for (count, line) in [
        (0, "SAMFormatException on record 01\n"),
        (2, "SAMFormatException on record 21\n"),
        (8, "SAMFormatException on record 81\n"),
        (10, "SAMFormatException on record 101\n"),
    ] {
        let mut out = Vec::new();
        Report::new(&mut out, Mode::Summary, &[], false)
            .write_crash_line(count)
            .expect("written");
        assert_eq!(String::from_utf8(out).expect("UTF-8"), line);
    }
}

#[test]
fn no_errors_found() {
    let scratch = Scratch::new("no_errors_found");
    let bam = scratch.bam("clean.bam", &clean_bam());
    for mode in ["VERBOSE", "SUMMARY"] {
        let (status, out, err) = run(&[arg("I", &bam), format!("MODE={mode}")]);
        assert_eq!(
            (status, out.as_str(), err.as_str()),
            (0, "No errors found\n", "")
        );
    }
}

#[test]
fn termination_line_then_max_output_255() {
    let scratch = Scratch::new("termination_max_output");
    let bam = scratch.bam("no eof.bam", &clean_bam().breaker(Breaker::NoEof));
    let uri = crate::create_sequence_dictionary::file_uri(&bam).expect("URI");
    let line = format!(
        "WARNING::BAM_FILE_MISSING_TERMINATOR_BLOCK:Read name {uri}, \
         Older BAM file -- does not have terminator block\n"
    );
    assert!(uri.contains("no%20eof.bam"), "{uri}");
    let (status, out, _) = run(&[arg("I", &bam)]);
    assert_eq!((status, out.clone()), (1, line.clone()));
    // R14: the stop inside the termination check escapes doWork.
    for max_output in ["1", "0"] {
        let (status, out, err) = run(&[arg("I", &bam), format!("MAX_OUTPUT={max_output}")]);
        assert_eq!((status, out), (255, line.clone()));
        assert_eq!(err, "validate_sam: maxVerboseOutput exceeded.\n");
    }
    let (status, out, _) = run(&[arg("I", &bam), "MAX_OUTPUT=2".to_owned()]);
    assert_eq!((status, out), (1, line));
    let (status, out, _) = run(&[arg("I", &bam), "MODE=SUMMARY".to_owned(), "MO=1".to_owned()]);
    assert_eq!(
        (status, out.as_str()),
        (
            1,
            "\n\n## HISTOGRAM\tjava.lang.String\nError Type\tCount\n\
             WARNING:BAM_FILE_MISSING_TERMINATOR_BLOCK\t1\n\n"
        )
    );
    let (status, out, _) = run(&[arg("I", &bam), "IGNORE_WARNINGS=true".to_owned()]);
    assert_eq!((status, out.as_str()), (0, "No errors found\n"));
}

#[test]
fn walk_events() {
    let scratch = Scratch::new("walk_events");
    // A cut last block: the termination line, `File is truncated`, exit 3.
    // Record b is lost with the cut block: the reader reads one record ahead.
    let cut = RawBam::new(HEADER, &REFS)
        .break_block()
        .record(Fields::mapped("a"))
        .record(Fields::mapped("b"))
        .break_block()
        .record(Fields::mapped("c"))
        .breaker(Breaker::NoEof)
        .breaker(Breaker::CutLastBlock(12));
    let bam = scratch.bam("cut.bam", &cut);
    let uri = crate::create_sequence_dictionary::file_uri(&bam).expect("URI");
    let (status, out, _) = run(&[arg("I", &bam)]);
    assert_eq!(
        (status, out),
        (
            3,
            format!(
                "ERROR::TRUNCATED_FILE:Read name {uri}, BAM file has defective last gzip block\n\
                 ERROR::TRUNCATED_FILE:File is truncated\n"
            )
        )
    );
    // `block_size` 20 at record 3: the crash line with the count 1, exit 255.
    let mut short = Fields::mapped("r3");
    short.block_size_delta = 20 - (short.bytes().len() as i32 - 4);
    let short = RawBam::new(HEADER, &REFS)
        .record(Fields::mapped("r1"))
        .record(Fields::mapped("r2"))
        .raw(short.bytes());
    let bam = scratch.bam("short.bam", &short);
    for mode in ["VERBOSE", "SUMMARY"] {
        let (status, out, err) = run(&[arg("I", &bam), format!("M={mode}")]);
        assert_eq!(
            (status, out.as_str()),
            (255, "SAMFormatException on record 11\n")
        );
        assert_eq!(err, "validate_sam: Invalid record length: 20\n");
    }
    // A record whose reference id is outside the dictionary, as record 1:
    // nothing printed, exit 255.
    let mut far = Fields::mapped("r1");
    far.ref_id = 5;
    let bam = scratch.bam("far.bam", &RawBam::new(HEADER, &REFS).record(far));
    let (status, out, err) = run(&[arg("I", &bam)]);
    assert_eq!((status, out.as_str()), (255, ""));
    assert!(err.contains("Reference name for '5' not found"), "{err}");
}

#[test]
fn options_refused() {
    let scratch = Scratch::new("options_refused");
    let bam = scratch.bam("clean.bam", &clean_bam());
    let cases = [
        ("R=no_such_ref.fa", "no_such_ref.fa"),
        ("REFERENCE_SEQUENCE=ref.txt", "ref.txt"),
        ("IS_BISULFITE_SEQUENCED=maybe", "IS_BISULFITE_SEQUENCED"),
        (
            "VALIDATE_INDEX=false",
            "VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: VALIDATE_INDEX \
             is false and INDEX_VALIDATION_STRINGENCY is EXHAUSTIVE",
        ),
        (
            "INDEX_VALIDATION_STRINGENCY=NONE",
            "VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: VALIDATE_INDEX \
             is true and INDEX_VALIDATION_STRINGENCY is NONE",
        ),
        (
            "INDEX_VALIDATION_STRINGENCY=SOME",
            "'SOME' is not a valid value for IndexValidationStringency.",
        ),
        ("VALIDATE_INDEX=maybe", "VALIDATE_INDEX"),
        ("MODE=TERSE", "'TERSE' is not a valid value for Mode."),
        ("MODE=summary", "'summary' is not a valid value for Mode."),
        ("IGNORE=NOPE", "'NOPE' is not a valid value for Type."),
        ("MAX_OUTPUT=ten", "MAX_OUTPUT=ten"),
        ("ASSUME_SORTED=true", "Unrecognized option: ASSUME_SORTED"),
        ("STOP_AFTER=5", "STOP_AFTER"),
    ];
    for (extra, message) in cases {
        let (status, out, err) = run(&[arg("I", &bam), extra.to_owned()]);
        assert_eq!((status, out.as_str()), (1, ""), "{extra}");
        assert!(err.starts_with("validate_sam: "), "{extra}: {err}");
        assert!(err.contains(message), "{extra}: {err}");
    }
    let (status, _, err) = run(&["MODE=SUMMARY".to_owned()]);
    assert_eq!(status, 1);
    assert!(err.contains("INPUT is required"), "{err}");
    // Accepted with no effect.
    for extra in [
        "MAX_OPEN_TEMP_FILES=10",
        "VALIDATION_STRINGENCY=STRICT",
        "SKIP_MATE_VALIDATION=true",
        "SMV=false",
        "IGNORE=MISSING_TAG_NM",
        "IGNORE=null",
        "MO=7",
        "IS_BISULFITE_SEQUENCED=true",
        "BISULFITE=false",
        "VALIDATE_INDEX=true",
        "INDEX_VALIDATION_STRINGENCY=LESS_EXHAUSTIVE",
        "INDEX_VALIDATION_STRINGENCY=EXHAUSTIVE",
    ] {
        let (status, out, _) = run(&[arg("I", &bam), extra.to_owned()]);
        assert_eq!((status, out.as_str()), (0, "No errors found\n"), "{extra}");
    }
    let opts = Options::from_invocation(
        &TOOL
            .parse(&[
                arg("I", &bam),
                arg("TMP_DIR", &scratch.0),
                "IGNORE=QUALITY_NOT_STORED".to_owned(),
                "IGNORE=MATE_NOT_FOUND".to_owned(),
                "SMV=true".to_owned(),
                "IGNORE_WARNINGS=true".to_owned(),
                "M=SUMMARY".to_owned(),
            ])
            .expect("parsed"),
    )
    .expect("options");
    assert_eq!(
        opts.ignore,
        [Type::QUALITY_NOT_STORED, Type::MATE_NOT_FOUND]
    );
    assert!(opts.skip_mate_validation && opts.ignore_warnings);
    assert_eq!(opts.mode, Mode::Summary);
    assert_eq!(opts.tmp_dirs, std::slice::from_ref(&scratch.0));
    assert_eq!(opts.output, None);
}

#[test]
fn input_refused_or_missing() {
    let scratch = Scratch::new("input_refused");
    // BGZF data that is neither a BAM nor SAM text.
    let mut blocks = Vec::new();
    crate::bgzf_copy::write_blocks(&mut blocks, b"\0\x01binary\0", 6).expect("blocks");
    let other = scratch.0.join("a.bam");
    std::fs::write(&other, &blocks).expect("BGZF");
    let (status, out, err) = run(&[arg("I", &other)]);
    assert_eq!((status, out.as_str()), (1, ""));
    assert_eq!(err, format!("validate_sam: {}\n", reader::KIND_REFUSAL));
    assert_eq!(
        reader::KIND_REFUSAL,
        "ValidateSamFile reads BAM, CRAM and SAM text, and the input is none of them"
    );
    // A CRAM cut inside its file definition: htsjdk's header read fails at
    // open, exit -1.
    let cram = scratch.0.join("a.cram");
    std::fs::write(&cram, b"CRAM\x03\x00rest of a CRAM file").expect("CRAM");
    let (status, out, _) = run(&[arg("I", &cram)]);
    assert_eq!((status, out.as_str()), (255, ""));
    // SAM text is read: a header alone with no read group.
    let sam = scratch.0.join("a.sam");
    std::fs::write(&sam, "@HD\tVN:1.6\n").expect("SAM");
    let (status, out, _) = run(&[arg("I", &sam)]);
    assert_eq!(
        (status, out.as_str()),
        (3, "ERROR::MISSING_READ_GROUP:Read groups is empty\n")
    );
    let missing = scratch.0.join("missing.bam");
    let (status, out, err) = run(&[arg("I", &missing)]);
    assert_eq!((status, out.as_str()), (255, ""));
    assert!(err.contains("Cannot read non-existent file"), "{err}");
}

#[test]
fn output_file_equals_stdout() {
    let scratch = Scratch::new("output_file");
    let mut bad = Fields::mapped("r1");
    bad.flag = 0x2;
    let bam = scratch.bam("bad.bam", &clean_bam().record(bad).breaker(Breaker::NoEof));
    for mode in ["VERBOSE", "SUMMARY"] {
        let report = scratch.0.join(format!("{mode}.txt"));
        let (status, stdout, _) = run(&[arg("I", &bam), format!("MODE={mode}")]);
        let (file_status, file_stdout, _) =
            run(&[arg("I", &bam), format!("MODE={mode}"), arg("O", &report)]);
        assert_eq!(file_status, status);
        assert_eq!(file_stdout, "");
        assert_eq!(std::fs::read_to_string(&report).expect("report"), stdout);
    }
    // OUTPUT naming the input is refused before anything is written.
    let before = std::fs::read(&bam).expect("BAM");
    let (status, _, err) = run(&[arg("I", &bam), arg("O", &bam)]);
    assert_eq!(status, 1, "{err}");
    assert_eq!(std::fs::read(&bam).expect("BAM"), before);
    // A missing directory: Picard's stream fails inside doWork, exit 255.
    let (status, out, _) = run(&[arg("I", &bam), arg("O", scratch.0.join("no/such/r.txt"))]);
    assert_eq!((status, out.as_str()), (255, ""));
    // An input that crashes at open leaves no file.
    let cram = scratch.0.join("a.cram");
    std::fs::write(&cram, b"CRAM\x03\x00rest of a CRAM file").expect("CRAM");
    let report = scratch.0.join("refused.txt");
    let (status, _, _) = run(&[arg("I", &cram), arg("O", &report)]);
    assert_eq!(status, 255);
    assert!(!report.exists());
}

#[test]
fn output_dropped_on_255() {
    let scratch = Scratch::new("output_dropped");
    let mut short = Fields::mapped("r2");
    short.block_size_delta = 20 - (short.bytes().len() as i32 - 4);
    let bam = scratch.bam(
        "short.bam",
        &RawBam::new(HEADER, &REFS)
            .record(Fields::mapped("r1"))
            .raw(short.bytes()),
    );
    let report = scratch.0.join("report.txt");
    let (status, _, _) = run(&[arg("I", &bam), arg("O", &report)]);
    assert_eq!(status, 255);
    assert!(!report.exists());
    std::fs::write(&report, "earlier\n").expect("earlier report");
    let (status, out, _) = run(&[arg("I", &bam), arg("O", &report)]);
    assert_eq!((status, out.as_str()), (255, ""));
    assert_eq!(std::fs::read_to_string(&report).expect("kept"), "earlier\n");
    let names: Vec<_> = std::fs::read_dir(&scratch.0)
        .expect("listing")
        .map(|e| e.expect("entry").file_name())
        .collect();
    assert_eq!(names.len(), 2, "{names:?}");
}

#[test]
fn stop_is_reported_once() {
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, Mode::Verbose { max_output: 2 }, &[], false);
    assert_eq!(
        report.add(error(Type::INVALID_CIGAR)).expect("written"),
        None
    );
    assert_eq!(
        report.add(error(Type::INVALID_CIGAR)).expect("written"),
        Some(Stop::MaxOutput)
    );
    assert_eq!((report.errors(), report.warnings()), (2, 0));
}

/// Picard 3.5.0 on the same records (probe `tag_crash_after_isvalid_error`):
/// `isValid` decodes the tags at its read group check, so the proper pair
/// error of record 2 is lost with it and only the exception line prints.
#[test]
fn a_tag_that_does_not_decode_loses_the_records_is_valid_errors() {
    let scratch = Scratch::new("tag_crash_in_is_valid");
    let mut bad = Fields::mapped("b");
    bad.flag = 0x2;
    bad.tags.extend_from_slice(b"XYq\0");
    let bam = scratch.bam(
        "in.bam",
        &RawBam::new(HEADER, &REFS)
            .record(Fields::mapped("a"))
            .record(bad),
    );
    for mode in ["VERBOSE", "SUMMARY"] {
        let (status, stdout, _) = run(&[arg("I", &bam), format!("MODE={mode}")]);
        assert_eq!(
            (status, stdout.as_str()),
            (255, "SAMFormatException on record 11\n")
        );
    }
}

/// Picard 3.5.0 (probe `qual_star_one_base`): one base of phred 9 prints as
/// `*`, so `QUALITY_NOT_STORED` warns.
#[test]
fn one_base_of_phred_9_is_quality_not_stored() {
    let scratch = Scratch::new("phred_9");
    let mut record = Fields::unmapped("a");
    record.seq = b"A".to_vec();
    record.qual = vec![9];
    let bam = scratch.bam("in.bam", &RawBam::new(HEADER, &REFS).record(record));
    let (status, stdout, _) = run(&[arg("I", &bam)]);
    assert_eq!(status, 1);
    assert_eq!(
        stdout,
        "WARNING::QUALITY_NOT_STORED:Record 1, Read name a, QUAL field is set to * (unspecified \
         quality scores), this is allowed by the SAM specification but many tools expect reads \
         to include qualities \n"
    );
}

/// `add_times` of ten million copies: dropped ones cost nothing, VERBOSE
/// stops at `MAX_OUTPUT`, SUMMARY counts them in one step.
#[test]
fn add_times_skips_dropped_errors_and_stops_at_max_output() {
    let started = std::time::Instant::now();
    let many = 10_000_000;
    let warning = ValidationError::new(Type::ADJACENT_INDEL_IN_CIGAR, "m")
        .named(b"r".to_vec())
        .at(1);
    for (ignore, iw) in [
        (vec![Type::ADJACENT_INDEL_IN_CIGAR], false),
        (Vec::new(), true),
    ] {
        let mut out = Vec::new();
        let mut report = Report::new(&mut out, Mode::Verbose { max_output: 100 }, &ignore, iw);
        assert_eq!(
            report.add_times(warning.clone(), many).expect("written"),
            None
        );
        assert_eq!(report.finish(None).expect("written"), 0);
        assert_eq!(out, b"No errors found\n");
    }
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, Mode::Verbose { max_output: 100 }, &[], false);
    report.add(error(Type::INVALID_CIGAR)).expect("written");
    assert_eq!(
        report.add_times(warning.clone(), many).expect("written"),
        Some(Stop::MaxOutput)
    );
    assert_eq!((report.errors(), report.warnings()), (1, 99));
    let mut out = Vec::new();
    let mut report = Report::new(&mut out, Mode::Summary, &[], false);
    assert_eq!(report.add_times(warning, many).expect("written"), None);
    assert_eq!(report.warnings(), many);
    assert!(started.elapsed() < std::time::Duration::from_secs(2));
}
