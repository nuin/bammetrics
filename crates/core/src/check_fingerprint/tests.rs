//! `CheckFingerprint` against Picard 3.5.0's output for the fixtures of
//! `tests/data/fingerprint` (rows copied as literals) and its sentences.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::*;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fingerprint")
        .join(name)
}

/// The URI Picard hashed when it ran in the W26 worktree's
/// `tests/data/fingerprint` (`INPUT=rg20.bam`): the row order depends on it.
fn picard_uri(name: &str) -> String {
    format!("file:///Users/nuin/Projects/bammetrics-w26/tests/data/fingerprint/{name}")
}

fn invocation(args: &[&str]) -> Invocation {
    let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
    TOOL.parse(&args).unwrap()
}

/// The tool on the fixture BAM `name` with the URI Picard had.
fn run_reads(name: &str, extra: &[&str]) -> ToolOutput {
    let input = fixture(name);
    let mut args = vec![
        format!("I={}", input.display()),
        format!("G={}", fixture("people.vcf").display()),
        format!("H={}", fixture("map.haplotype_map.txt").display()),
        "O=/nonexistent/prefix".to_owned(),
    ];
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let opts = Options::from_invocation(&invocation(&args)).unwrap();
    let map = Arc::new(HaplotypeMap::read(&opts.map).unwrap());
    let uri = picard_uri(name);
    crate::pass::run(&input, 1, |header| {
        build_check(opts, Arc::clone(&map), header, &uri)
    })
    .unwrap()
}

/// Each row of a file as Picard prints it, tab separated.
fn lines(output: &MetricsOutput) -> Vec<String> {
    output
        .rows
        .iter()
        .map(|row| {
            row.iter()
                .map(Value::picard_text)
                .collect::<Vec<_>>()
                .join("\t")
        })
        .collect()
}

fn usage(args: &[&str]) -> String {
    match Options::from_invocation(&invocation(args)) {
        Err(Error::Usage(text)) => text,
        other => panic!("expected a usage error, got {other:?}"),
    }
}

#[test]
fn rg20_row_order() {
    let output = run_reads("rg20.bam", &[]);
    assert_eq!(output.status, 0);
    let summary = lines(&output.extra[0].1);
    let expected = [
        "FC4.14\tP0\t-2.860538\t-3.6189\t0.758362\t12\t0\t0\t0\t0\t0",
        "FC4.6\tP0\t-3.897447\t-5.23307\t1.335623\t12\t0\t0\t0\t0\t0",
        "FC4.8\tP0\t-0.832664\t-1.145975\t0.313311\t12\t0\t0\t0\t0\t0",
        "FC4.16\tP0\t-3.342597\t-4.663211\t1.320615\t12\t0\t0\t0\t0\t0",
        "FC4.19\tP0\t-5.954024\t-7.456548\t1.502524\t12\t0\t0\t0\t0\t0",
        "FC4.11\tP0\t-4.571522\t-6.488289\t1.916768\t12\t0\t0\t0\t0\t0",
        "FC4.17\tP0\t-3.548439\t-4.695296\t1.146857\t12\t0\t0\t0\t0\t0",
        "FC4.12\tP0\t-3.717272\t-4.253301\t0.53603\t12\t0\t0\t0\t0\t0",
        "FC4.18\tP0\t-2.843285\t-4.021204\t1.177919\t12\t0\t0\t0\t0\t0",
        "FC4.3\tP0\t-3.492109\t-5.247694\t1.755585\t12\t0\t0\t0\t0\t0",
        "FC4.20\tP0\t-4.228468\t-5.451686\t1.223219\t12\t0\t0\t0\t0\t0",
        "FC4.2\tP0\t-1.986147\t-2.154067\t0.16792\t12\t0\t0\t0\t0\t0",
        "FC4.9\tP0\t-4.867931\t-5.378413\t0.510482\t12\t0\t0\t0\t0\t0",
        "FC4.7\tP0\t-4.837652\t-6.673242\t1.835591\t12\t0\t0\t0\t0\t0",
        "FC4.13\tP0\t-4.597628\t-5.050911\t0.453282\t12\t0\t0\t0\t0\t0",
        "FC4.15\tP0\t-5.639741\t-7.222179\t1.582438\t12\t0\t0\t0\t0\t0",
        "FC4.5\tP0\t-4.395253\t-5.490678\t1.095425\t12\t0\t0\t0\t0\t0",
        "FC4.4\tP0\t-3.478052\t-4.67368\t1.195627\t12\t0\t0\t0\t0\t0",
        "FC4.10\tP0\t-3.941064\t-5.182462\t1.241398\t12\t0\t0\t0\t0\t0",
        "FC4.1\tP0\t-4.103104\t-5.968276\t1.865172\t12\t0\t0\t0\t0\t0",
    ];
    assert_eq!(summary, expected);
}

#[test]
fn rg_twin_rows() {
    let output = run_reads("rg_twin.bam", &[]);
    assert_eq!(
        lines(&output.extra[0].1),
        [
            "FC5.2\tP0\t-4.528719\t-8.368558\t3.83984\t12\t2\t2\t0\t0\t0",
            "FC5.1\tP0\t-4.283026\t-8.398452\t4.115426\t12\t4\t4\t0\t0\t0",
        ]
    );
    let detail = lines(&output.extra[1].1);
    assert_eq!(detail.len(), 24);
    assert_eq!(
        detail[0],
        "FC5.2\tP0\trs1\tTa\tchr1\t2427\tAT\tAT\t6.432986\t3\t2"
    );
    assert_eq!(
        detail[12],
        "FC5.1\tP0\trs1\tTa\tchr1\t2427\tAT\tAT\t3.035002\t2\t1"
    );
    assert_eq!(
        detail[23],
        "FC5.1\tP0\trs24\tGa\tchr1\t96153\tAG\tAG\t20.472288\t6\t7"
    );
}

#[test]
fn files_under_the_prefix() {
    let output = run_reads("p0.bam", &[]);
    assert!(output.main.is_none());
    assert_eq!(
        output.extra[0].0,
        PathBuf::from(format!("/nonexistent/prefix{SUMMARY_EXTENSION}"))
    );
    assert_eq!(
        output.extra[1].0,
        PathBuf::from(format!("/nonexistent/prefix{DETAIL_EXTENSION}"))
    );
}

#[test]
fn expected_sample_not_found_writes_nothing() {
    let output = run_reads(
        "p0.bam",
        &[
            "EXPECTED_SAMPLE_ALIAS=S9",
            "EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND=7",
        ],
    );
    assert!(output.main.is_none() && output.extra.is_empty());
    assert_eq!(output.status, 7);
}

#[test]
fn no_valid_checks_sets_the_exit_code() {
    let opts = Options::from_invocation(&invocation(&[
        "I=x.bam",
        "G=g.vcf",
        "H=m.txt",
        "O=p",
        "EXIT_CODE_WHEN_NO_VALID_CHECKS=300",
    ]))
    .unwrap();
    let zero = output(Vec::new(), Vec::new(), &opts);
    assert_eq!(zero.status, 44);
    assert_eq!(zero.extra.len(), 2);
    assert!(zero.extra.iter().all(|(_, file)| file.rows.is_empty()));
}

#[test]
fn barclay_sentences() {
    let base = ["I=x.bam", "G=g.vcf", "H=m.txt"];
    let with = |more: &[&'static str]| {
        let mut args = base.to_vec();
        args.extend_from_slice(more);
        usage(&args)
    };
    assert_eq!(
        with(&["O=p", "S=s"]),
        "ERROR: Option 'OUTPUT' cannot be used in conjunction with option(s) SUMMARY_OUTPUT"
    );
    assert_eq!(
        with(&[]),
        "ERROR: Option 'OUTPUT' is required unless any of [SUMMARY_OUTPUT, DETAIL_OUTPUT] are \
         specified."
    );
    assert_eq!(
        with(&["S=s"]),
        "ERROR: Option 'DETAIL_OUTPUT' is required unless any of [OUTPUT] are specified."
    );
}

#[test]
fn validation_sentences() {
    assert_eq!(
        usage(&[
            "I=x.vcf",
            "G=g.vcf",
            "H=m.txt",
            "O=p",
            "IGNORE_READ_GROUPS=true"
        ]),
        "The parameter IGNORE_READ_GROUPS can only be used with BAM/SAM/CRAM inputs."
    );
    assert_eq!(
        usage(&[
            "I=x.bam",
            "G=g.vcf",
            "H=m.txt",
            "O=p",
            "OBSERVED_SAMPLE_ALIAS=P1"
        ]),
        "The parameter OBSERVED_SAMPLE_ALIAS can only be used with a VCF input."
    );
    assert_eq!(
        usage(&["I=x.cram", "G=g.vcf", "H=m.txt", "O=p"]),
        "REFERENCE must be provided when using CRAM as input."
    );
}

#[test]
fn test_expected_sample_alias_is_unknown() {
    let args: Vec<String> = [
        "I=x.bam",
        "G=g.vcf",
        "H=m.txt",
        "O=p",
        "TEST_EXPECTED_SAMPLE_ALIAS=P0",
    ]
    .iter()
    .map(|a| (*a).to_owned())
    .collect();
    assert!(matches!(TOOL.parse(&args), Err(Error::Usage(_))));
}

#[test]
fn dictionary_mismatch_names_the_cause() {
    let a = vec![Sequence::new("chr1", 1000)];
    let mut b = vec![Sequence::new("chr1", 999)];
    b[0].attributes.push(("M5".to_owned(), "ab".to_owned()));
    assert_eq!(
        prefix_mismatch(&a, &b).unwrap().unwrap(),
        "Sequences at index 0 don't match: 0/1000/chr1 0/999/chr1/M5=ab"
    );
    assert_eq!(prefix_mismatch(&a, &a).unwrap(), None);
    assert_eq!(
        prefix_mismatch(&a, &[]).unwrap().unwrap(),
        "Neither of the dictionaries can be empty."
    );
}

#[test]
fn several_samples_in_the_header_fail() {
    let header: sam::Header = "@HD\tVN:1.6\n@RG\tID:a\tSM:P0\n@RG\tID:b\tSM:P1\n"
        .parse()
        .unwrap();
    assert_eq!(
        observed_of_header(&header).unwrap_err().to_string(),
        "inputPath SAM/BAM file must not contain data from multiple samples."
    );
    let header: sam::Header = "@HD\tVN:1.6\n@RG\tID:a\n@RG\tID:b\tSM:P1\n"
        .parse()
        .unwrap();
    assert_eq!(observed_of_header(&header).unwrap().as_deref(), Some("P1"));
}
