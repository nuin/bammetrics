//! `CrosscheckFingerprints` options, sentences and the whole run on the
//! fixtures of `tests/data/fingerprint`.

use std::path::{Path, PathBuf};

use super::*;

fn fixture(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/fingerprint")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-crosscheck-tool-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn invocation(args: &[String]) -> Invocation {
    TOOL.parse(args).unwrap()
}

fn args(list: &[&str]) -> Vec<String> {
    list.iter().map(|a| (*a).to_owned()).collect()
}

fn map_arg() -> String {
    format!("H={}", fixture("map.haplotype_map.txt"))
}

/// The run's error text.
fn error(list: &[String]) -> String {
    let inv = invocation(list);
    match Options::from_invocation(&inv).and_then(|opts| run_with(&inv, &opts)) {
        Ok(_) => panic!("{list:?} ran"),
        Err(e) => e.to_string(),
    }
}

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

#[test]
fn options_order_of_checks() {
    let dir = scratch("order");
    let missing = dir.join("nope/x.txt").to_string_lossy().into_owned();
    // The CRAM sentence comes before the map is looked at.
    let text = error(&args(&["I=a.cram", "H=nope.txt"]));
    assert!(
        text.contains("REFERENCE must be provided when using CRAM as input."),
        "{text}"
    );
    // The map readable, then OUTPUT writable.
    let text = error(&[
        format!("I={}", fixture("p0.bam")),
        "H=nope.txt".to_owned(),
        format!("O={missing}"),
    ]);
    assert!(text.contains("Cannot read non-existent file:"), "{text}");
    assert!(text.ends_with("nope.txt"), "{text}");
    // OUTPUT before MATRIX_OUTPUT.
    let text = error(&[
        format!("I={}", fixture("p0.bam")),
        map_arg(),
        format!("O={missing}"),
        format!("MO={}", dir.join("other/m.txt").display()),
    ]);
    assert!(text.contains("nope/x.txt"), "{text}");
    // MATRIX_OUTPUT before a map file.
    let text = error(&[
        format!("I={}", fixture("p0.bam")),
        map_arg(),
        format!("MO={missing}"),
        "INPUT_SAMPLE_MAP=nope.tsv".to_owned(),
    ]);
    assert!(text.contains("nope/x.txt"), "{text}");
    // A map file before any input.
    let text = error(&[
        "I=nope.bam".to_owned(),
        map_arg(),
        "SAMPLE_INDIVIDUAL_MAP=nope.tsv".to_owned(),
    ]);
    assert!(text.ends_with("nope.tsv"), "{text}");
    // The inputs, then NUM_THREADS.
    let text = error(&[
        "I=nope.bam".to_owned(),
        map_arg(),
        "NUM_THREADS=0".to_owned(),
    ]);
    assert!(text.ends_with("nope.bam"), "{text}");
    // The mutexes and enum values.
    let text = error(&args(&["I=a.bam", "H=m.txt", "SI=b.bam", "MO=m.txt"]));
    assert_eq!(
        text,
        "ERROR: Option 'SECOND_INPUT' cannot be used in conjunction with option(s) MATRIX_OUTPUT"
    );
    let text = error(&args(&[
        "I=a.bam",
        "H=m.txt",
        "INPUT_SAMPLE_MAP=a",
        "INPUT_SAMPLE_FILE_MAP=b",
        "SI=b.bam",
        "MO=m.txt",
    ]));
    assert!(
        text.starts_with("ERROR: Option 'INPUT_SAMPLE_MAP'"),
        "{text}"
    );
    let text = error(&args(&["I=a.bam", "H=m.txt", "CROSSCHECK_BY=PU"]));
    assert_eq!(text, "ERROR: 'PU' is not a valid value for DataType.");
    let text = error(&args(&["I=a.bam", "H=m.txt", "CROSSCHECK_MODE=BOGUS"]));
    assert_eq!(
        text,
        "ERROR: 'BOGUS' is not a valid value for CrosscheckMode."
    );
}

#[test]
fn si_forces_sample() {
    let inv = invocation(&args(&[
        "I=a.bam",
        "H=m.txt",
        "SI=b.vcf",
        "CROSSCHECK_BY=LIBRARY",
    ]));
    assert_eq!(
        Options::from_invocation(&inv).unwrap().by,
        CrosscheckBy::Sample
    );
    let inv = invocation(&args(&[
        "I=a.bam",
        "H=m.txt",
        "SI=b.vcf",
        "CROSSCHECK_BY=LIBRARY",
        "CROSSCHECK_MODE=CHECK_ALL_OTHERS",
    ]));
    assert_eq!(
        Options::from_invocation(&inv).unwrap().by,
        CrosscheckBy::Library
    );
    let inv = invocation(&args(&["I=a.bam", "H=m.txt", "CROSSCHECK_BY=FILE"]));
    assert_eq!(
        Options::from_invocation(&inv).unwrap().by,
        CrosscheckBy::File
    );
}

#[test]
fn threads_zero_sentence() {
    assert_eq!(
        check_threads(0).unwrap_err().to_string(),
        "NUM_THREADS must be at least 1: Picard 3.5.0 fails with an IllegalArgumentException \
         (maximumPoolSize must be positive)"
    );
    assert!(
        check_threads(-2)
            .unwrap_err()
            .to_string()
            .ends_with("(corePoolSize must be non-negative)")
    );
    assert_eq!(check_threads(4).unwrap(), 4);
}

fn run(list: &[String]) -> ToolOutput {
    let inv = invocation(list);
    let opts = Options::from_invocation(&inv).unwrap();
    run_with(&inv, &opts).unwrap()
}

#[test]
fn two_files_by_read_group() {
    let output = run(&[
        format!("I={}", fixture("p0.bam")),
        format!("I={}", fixture("p1.bam")),
        map_arg(),
    ]);
    let main = output.main.expect("metrics");
    let rows = lines(&main);
    // Three read groups: every pair once each way.
    assert_eq!(rows.len(), 9);
    let groups: Vec<(&str, &str, &str)> = rows
        .iter()
        .map(|r| {
            let f: Vec<&str> = r.split('\t').collect();
            (f[0], f[1], f[2])
        })
        .collect();
    for (left, right, result) in &groups {
        let same = left.starts_with("FC1") == right.starts_with("FC1");
        assert_eq!(
            *result,
            if same {
                "EXPECTED_MATCH"
            } else {
                "EXPECTED_MISMATCH"
            }
        );
    }
    assert_eq!(output.status, 0);
}

#[test]
fn threads_give_one_output() {
    let base = |threads: &str| {
        let output = run(&[
            format!("I={}", fixture("p0.bam")),
            format!("I={}", fixture("p1.bam")),
            format!("I={}", fixture("mix.bam")),
            format!("I={}", fixture("people.vcf")),
            map_arg(),
            "CROSSCHECK_BY=SAMPLE".to_owned(),
            format!("NUM_THREADS={threads}"),
        ]);
        lines(&output.main.unwrap())
    };
    let one = base("1");
    for threads in ["2", "4", "8"] {
        assert_eq!(base(threads), one, "NUM_THREADS={threads}");
    }
}

#[test]
fn zero_rows_print_three_empty_lines() {
    let output = MetricsOutput::from_rows::<Row>(&[], None);
    let mut text = Vec::new();
    output.write(vec!["CMD".to_owned()], &mut text).unwrap();
    let text = String::from_utf8(text).unwrap();
    // Picard's si_errors_only file: the header lines, then three empty lines.
    assert!(text.ends_with("\n\n\n\n"), "{text:?}");
    assert!(!text.contains("METRICS CLASS"));
}

#[test]
fn no_valid_checks_writes_nothing() {
    let output = run(&[
        format!("I={}", fixture("empty_rg.bam")),
        map_arg(),
        "EXIT_CODE_WHEN_NO_VALID_CHECKS=9".to_owned(),
    ]);
    assert!(output.main.is_none() && output.extra.is_empty());
    assert_eq!(output.status, 9);
}

#[test]
fn sample_map_renames_and_refuses() {
    let output = run(&[
        format!("I={}", fixture("p0.bam")),
        format!("I={}", fixture("p1.bam")),
        map_arg(),
        "CROSSCHECK_BY=SAMPLE".to_owned(),
        format!("INPUT_SAMPLE_MAP={}", fixture("sample_map.tsv")),
    ]);
    let rows = lines(&output.main.unwrap());
    assert!(rows.iter().any(|r| r.starts_with("PX\tPX\t")), "{rows:?}");
    let text = error(&[
        format!("I={}", fixture("p0.bam")),
        format!("I={}", fixture("p1.bam")),
        map_arg(),
        format!("INPUT_SAMPLE_MAP={}", fixture("sample_map_collide.tsv")),
    ]);
    assert!(
        text.starts_with(
            "After applying the mapping found in the INPUT_SAMPLE_MAP the resulting sample names \
             must be unique"
        ),
        "{text}"
    );
}

#[test]
fn require_index_sentences() {
    let text = error(&[
        format!("I={}", fixture("p0_noidx.bam")),
        map_arg(),
        "REQUIRE_INDEX_FILES=true".to_owned(),
    ]);
    assert_eq!(
        text,
        format!(
            "Input SAM file {} has no index while user required index to proceed.",
            fixture("p0_noidx.bam")
        )
    );
    let text = error(&[
        format!("I={}", fixture("people.vcf")),
        map_arg(),
        "REQUIRE_INDEX_FILES=true".to_owned(),
    ]);
    assert!(
        text.starts_with(
            "An index is required, but none found with file ending .idx, for input source: file:///"
        ),
        "{text}"
    );
    // The index map names p0.bam's index for the unindexed copy.
    let inv = invocation(&[
        format!("I={}", fixture("p0_noidx.bam")),
        map_arg(),
        "REQUIRE_INDEX_FILES=true".to_owned(),
    ]);
    let opts = Options::from_invocation(&inv).unwrap();
    let index = PathBuf::from(fixture("p0.bam.bai"));
    assert!(check_index(Path::new(&fixture("p0_noidx.bam")), Some(&index)).is_ok());
    drop(opts);
}

#[test]
fn hash_map_order_reput_moves_to_the_bin_tail() {
    // Keys 1 and 17 share bin 1 of 16; 17 removed and put back goes after 1
    // when it was first, and the order of other bins stays.
    let mut model = HashMapOrder::new();
    model.put(17, 0).unwrap();
    model.put(1, 1).unwrap();
    model.put(2, 2).unwrap();
    assert_eq!(model.order(), [0, 1, 2]);
    model.remove(0);
    model.put(17, 0).unwrap();
    assert_eq!(model.order(), [1, 0, 2]);
}

#[test]
fn tap_refuses_further_files() {
    for (option, value) in [
        ("INPUT", "other.bam"),
        ("SECOND_INPUT", "b.vcf"),
        ("SECOND_INPUT_INDEX_MAP", "m.tsv"),
        ("SECOND_INPUT_SAMPLE_MAP", "m.tsv"),
        ("INPUT_SAMPLE_FILE_MAP", "m.tsv"),
        ("INPUT_INDEX_MAP", "m.tsv"),
    ] {
        let inv = invocation(&args(&["I=a.bam", "H=m.txt", &format!("{option}={value}")]));
        let text = check_tap(&inv, "crosscheck-fingerprints")
            .unwrap_err()
            .to_string();
        assert_eq!(
            text,
            format!(
                "crosscheck-fingerprints as a chain step reads the chain's stream alone: \
                 {option} names further files; run it on its own"
            )
        );
    }
    let inv = invocation(&args(&["I=a.bam", "H=m.txt", "REQUIRE_INDEX_FILES=true"]));
    assert!(check_tap(&inv, "crosscheck-fingerprints").is_err());
    let inv = invocation(&args(&[
        "I=a.bam",
        "H=m.txt",
        "INPUT_SAMPLE_MAP=m.tsv",
        "SAMPLE_INDIVIDUAL_MAP=i.tsv",
        "MO=m.txt",
    ]));
    assert!(check_tap(&inv, "crosscheck-fingerprints").is_ok());
}

#[test]
fn tap_reads_the_sample_maps_before_the_first_record() {
    let header = crate::pass::read_header(Path::new(&fixture("p0.bam"))).unwrap();
    for option in ["INPUT_SAMPLE_MAP", "SAMPLE_INDIVIDUAL_MAP"] {
        let inv = invocation(&[
            format!("I={}", fixture("p0.bam")),
            map_arg(),
            format!("{option}={}", fixture("sample_map_short.tsv")),
        ]);
        let opts = Options::from_invocation(&inv).unwrap();
        let text = match tap(&inv, opts, &header) {
            Ok(_) => panic!("{option}: the tap was built"),
            Err(e) => e.to_string(),
        };
        assert!(
            text.starts_with(&format!(
                "Each line of the {option} must have exactly two strings"
            )),
            "{text}"
        );
    }
    let inv = invocation(&[
        format!("I={}", fixture("p0.bam")),
        map_arg(),
        format!("INPUT_SAMPLE_MAP={}", fixture("sample_map.tsv")),
        format!("SAMPLE_INDIVIDUAL_MAP={}", fixture("individual_map.tsv")),
    ]);
    let opts = Options::from_invocation(&inv).unwrap();
    assert!(tap(&inv, opts, &header).is_ok());
}

#[test]
fn individual_map_makes_two_samples_one_person() {
    let output = run(&[
        format!("I={}", fixture("p0.bam")),
        format!("I={}", fixture("p1.bam")),
        map_arg(),
        "CROSSCHECK_BY=SAMPLE".to_owned(),
        format!("SAMPLE_INDIVIDUAL_MAP={}", fixture("individual_map.tsv")),
    ]);
    let rows = lines(&output.main.unwrap());
    assert_eq!(rows.len(), 4, "{rows:?}");
    for row in &rows {
        let result = row.split('\t').nth(2).unwrap();
        assert_ne!(result, "EXPECTED_MISMATCH", "{rows:?}");
        assert_ne!(result, "UNEXPECTED_MATCH", "{rows:?}");
    }
}

#[test]
fn sample_file_map_refuses_one_file_twice() {
    let dir = scratch("file_twice");
    let file = dir.join("map.tsv");
    let bam = fixture("p0.bam");
    std::fs::write(&file, format!("A\t{bam}\nB\t{bam}\n")).unwrap();
    let text = remap_files(Vec::new(), &file).unwrap_err().to_string();
    let uri = file_uri(Path::new(&bam)).unwrap();
    assert_eq!(
        text,
        format!("Duplicate key {uri} (attempted merging values A and B)")
    );
}

/// 5,000 samples per side, each side's samples in another order, then
/// 5,000 renames: every lookup by sample or key is a hash lookup (10.4 s
/// before the fix). Measured at 190 ms in a debug build; the bound is 10
/// times that.
#[test]
fn many_samples_match_in_linear_time() {
    const N: usize = 5_000;
    let keyed = |sample: String, file: &str| Keyed {
        details: IdDetails {
            file: file.to_owned(),
            sample: Some(sample.clone()),
            ..IdDetails::default()
        },
        fp: Fingerprint::new(Some(sample)),
    };
    let left: Vec<Keyed> = (0..N).map(|i| keyed(format!("S{i}"), "left")).collect();
    let right: Vec<Keyed> = (0..N)
        .rev()
        .map(|i| keyed(format!("S{i}"), "right"))
        .collect();
    let inv = invocation(&args(&["I=left.bam", "SECOND_INPUT=right.bam", &map_arg()]));
    let opts = Options::from_invocation(&inv).unwrap();
    let map = HaplotypeMap::read(Path::new(&fixture("map.haplotype_map.txt"))).unwrap();
    let pairs: Vec<Pair> = (0..N).map(|i| (format!("S{i}"), format!("T{i}"))).collect();
    let started = std::time::Instant::now();
    let matched = check_by_sample(&opts, &map, left.clone(), right).unwrap();
    let renamed = remap_samples(left, &pairs, "INPUT_SAMPLE_MAP").unwrap();
    let elapsed = started.elapsed();
    assert_eq!(matched.rows.len(), N);
    assert!(
        matched
            .rows
            .iter()
            .all(|r| r.left_group_value == r.right_group_value)
    );
    assert_eq!(renamed.len(), N);
    assert!(renamed.iter().all(|k| {
        k.details
            .sample
            .as_deref()
            .is_some_and(|s| s.starts_with('T'))
    }));
    assert!(
        elapsed < std::time::Duration::from_millis(2_000),
        "{elapsed:?}"
    );
}
