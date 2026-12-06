//! The FASTQ side of `chain` (docs/chaining.md section 38): a FASTQ
//! source read by `fastq-to-sam` as step 1, the four read-level taps on
//! its stream equal to `fastq-to-sam` then each tool, `write` equal to the
//! tool's BAM, the `sam-to-fastq` sinks equal to the tools' files, and
//! every refusal of R8 with its sentence.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use bammetrics_core::bam_raw::RawRecord;
use bammetrics_core::pass;
use bammetrics_core::sam_text::Stringency;

const R1: &str = "tests/data/fastq/pair_1.fastq";
const R2: &str = "tests/data/fastq/pair_2.fastq";
const R1_GZ: &str = "tests/data/fastq/pair_1.fastq.gz";
const SINGLE: &str = "tests/data/fastq/single.fastq";
const MD: &str = "tests/data/markdup.bam";

/// The four read-level taps and the file each writes.
const TAPS: [(&str, &str); 4] = [
    ("quality-yield", "quality_yield_metrics"),
    ("mean-quality-by-cycle", "quality_by_cycle_metrics"),
    (
        "base-distribution-by-cycle",
        "base_distribution_by_cycle_metrics",
    ),
    ("quality-score-distribution", "quality_distribution_metrics"),
];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn bammetrics(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bammetrics"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("run bammetrics")
}

fn fresh_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-fastq-chain-{}-{name}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn text(path: &Path) -> String {
    path.display().to_string()
}

fn ok(output: &Output, what: &str) {
    assert!(
        output.status.success(),
        "{what}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// A metrics file without its `StringHeader` lines.
fn body(path: &Path) -> String {
    let text = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    String::from_utf8_lossy(&text)
        .split_inclusive('\n')
        .filter(|line| !line.starts_with("# "))
        .collect()
}

/// The header text of a BAM and every record as bytes.
fn bam(path: &Path) -> (String, Vec<RawRecord>) {
    pass::with_record_stream_at(path, None, 1, Stringency::Silent, |header, reader, _| {
        let text = bammetrics_core::bam_writer::header_bytes(header);
        let mut records = Vec::new();
        let mut record = RawRecord::default();
        while record.read_from(reader)? {
            records.push(record.clone());
        }
        Ok((String::from_utf8_lossy(&text).into_owned(), records))
    })
    .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The chain of a FASTQ source with the four taps and a write, against
/// `fastq-to-sam` then each tool's verb on its BAM.
fn taps_equal_staged(name: &str, fastq: &[&str], options: &[&str]) {
    let dir = fresh_dir(name);
    let chained = dir.join("chained");
    let staged = dir.join("staged");
    fs::create_dir_all(&staged).expect("dir");
    let prefix = text(&chained.join("q"));
    let written = text(&chained.join("u.bam"));
    let mut argv = vec!["chain", fastq[0], "-o", &prefix, "-q", "fastq-to-sam"];
    if let Some(second) = fastq.get(1) {
        argv.extend(["--fastq2", second]);
    }
    argv.extend(["--sample-name", "S"]);
    argv.extend(options);
    for (verb, _) in TAPS {
        argv.extend(["+", verb]);
    }
    argv.extend(["+", "write", &written]);
    ok(&bammetrics(&argv), "the chain");

    let unaligned = text(&staged.join("u.bam"));
    let mut argv = vec!["fastq-to-sam"];
    argv.extend(fastq);
    argv.extend(["-o", &unaligned, "--sample-name", "S", "-q"]);
    argv.extend(options);
    ok(&bammetrics(&argv), "fastq-to-sam");
    assert_eq!(
        bam(&chained.join("u.bam")),
        bam(&staged.join("u.bam")),
        "{name}: the BAM of write"
    );
    for (verb, extension) in TAPS {
        let out = text(&staged.join(extension));
        ok(&bammetrics(&[verb, &unaligned, "-o", &out, "-q"]), verb);
        let ours = chained.join(format!("q.{extension}"));
        assert_eq!(body(&ours), body(Path::new(&out)), "{name}: {verb}");
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn a_paired_fastq_feeds_the_four_read_level_taps() {
    taps_equal_staged("pair", &[R1, R2], &[]);
}

#[test]
fn every_sort_order_and_one_file_give_the_tool_s_records() {
    taps_equal_staged("unsorted", &[R1, R2], &["--sort-order", "unsorted"]);
    taps_equal_staged("coordinate", &[R1, R2], &["--sort-order", "coordinate"]);
    taps_equal_staged("single", &[SINGLE], &[]);
    taps_equal_staged("gzip", &[R1_GZ, R2], &["--read-group-name", "rg1"]);
}

/// `mark-duplicates` after `fastq-to-sam` reads the step's sorted stream
/// twice, through a spool.
#[test]
fn mark_duplicates_reads_the_sorted_unaligned_stream() {
    let dir = fresh_dir("replay");
    let chained = text(&dir.join("c.bam"));
    let metrics = text(&dir.join("c.txt"));
    let output = bammetrics(&[
        "chain",
        R1,
        "-q",
        "fastq-to-sam",
        "--fastq2",
        R2,
        "--sample-name",
        "S",
        "+",
        "mark-duplicates",
        "--metrics-file",
        &metrics,
        "+",
        "write",
        &chained,
    ]);
    ok(&output, "the chain");
    let unaligned = text(&dir.join("u.bam"));
    let staged = text(&dir.join("s.bam"));
    let staged_metrics = text(&dir.join("s.txt"));
    ok(
        &bammetrics(&[
            "fastq-to-sam",
            R1,
            R2,
            "-o",
            &unaligned,
            "--sample-name",
            "S",
            "-q",
        ]),
        "fastq-to-sam",
    );
    ok(
        &bammetrics(&[
            "mark-duplicates",
            &unaligned,
            "-o",
            &staged,
            "--metrics-file",
            &staged_metrics,
            "-q",
        ]),
        "mark-duplicates",
    );
    let (ours, theirs) = (bam(Path::new(&chained)), bam(Path::new(&staged)));
    assert_eq!(ours.1, theirs.1, "the records");
    assert_eq!(body(Path::new(&metrics)), body(Path::new(&staged_metrics)));
    let _ = fs::remove_dir_all(&dir);
}

/// The FASTQ files of a sink step, as `sam-to-fastq` writes them on the
/// stream's BAM.
#[test]
fn sam_to_fastq_steps_write_the_tool_s_files() {
    let dir = fresh_dir("sinks");
    let cases: [(&str, &str, &[&str]); 4] = [
        (
            "sam-to-fastq",
            "tests/data/oxog.bam",
            &[
                "--second-end-fastq",
                "OUT_2.fastq",
                "--include-non-primary-alignments",
            ],
        ),
        (
            "sam-to-fastq",
            "tests/data/mate_filter.queryname.bam",
            &[
                "--second-end-fastq",
                "OUT_2.fastq.gz",
                "--unpaired-fastq",
                "OUT_u.fastq",
            ],
        ),
        (
            "sam-to-fastq-with-tags",
            "tests/data/ubam_tags.bam",
            &[
                "--second-end-fastq",
                "OUT_2.fastq",
                "--sequence-tag-group",
                "CR",
                "--quality-tag-group",
                "CY",
            ],
        ),
        ("sam-to-fastq", "tests/data/revert.bam", &["--interleave"]),
    ];
    for (n, (verb, source, extra)) in cases.iter().enumerate() {
        for side in ["chained", "staged"] {
            fs::create_dir_all(dir.join(format!("{n}/{side}"))).expect("dir");
        }
        let fill = |side: &str| -> Vec<String> {
            extra
                .iter()
                .map(|arg| match arg.strip_prefix("OUT") {
                    Some(rest) => text(&dir.join(format!("{n}/{side}/out{rest}"))),
                    None => (*arg).to_owned(),
                })
                .collect()
        };
        let first = |side: &str| text(&dir.join(format!("{n}/{side}/out_1.fastq")));
        let chained_args = fill("chained");
        let mut argv: Vec<&str> = vec![
            "chain",
            source,
            "-q",
            "+",
            "add-comments-to-bam",
            "--comment",
            "x",
            "+",
            verb,
        ];
        let out = first("chained");
        argv.extend(["-o", &out]);
        argv.extend(chained_args.iter().map(String::as_str));
        let output = bammetrics(&argv);
        let staged_args = fill("staged");
        let out_staged = first("staged");
        let mut staged: Vec<&str> = vec![verb, source, "-o", &out_staged, "-q"];
        staged.extend(staged_args.iter().map(String::as_str));
        let tool = bammetrics(&staged);
        assert_eq!(
            output.status.code(),
            tool.status.code(),
            "{verb} on {source}: {} / {}",
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&tool.stderr)
        );
        let names = |side: &str| {
            let mut names: Vec<String> = fs::read_dir(dir.join(format!("{n}/{side}")))
                .expect("dir")
                .map(|entry| {
                    entry
                        .expect("entry")
                        .file_name()
                        .to_string_lossy()
                        .into_owned()
                })
                .collect();
            names.sort();
            names
        };
        assert_eq!(names("chained"), names("staged"), "{verb} on {source}");
        assert!(
            !names("staged").is_empty(),
            "{verb} on {source} wrote nothing"
        );
        for name in names("staged") {
            let read = |side: &str| fs::read(dir.join(format!("{n}/{side}/{name}"))).expect("file");
            assert_eq!(
                read("chained"),
                read("staged"),
                "{verb} on {source}: {name}"
            );
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

/// `OUTPUT_PER_RG` in a chain: one file per read group under the step's
/// `OUTPUT_DIR`, as the tool writes them.
#[test]
fn sam_to_fastq_per_read_group_in_a_chain() {
    let dir = fresh_dir("per-rg");
    let (chained, staged) = (dir.join("chained"), dir.join("staged"));
    fs::create_dir_all(&staged).expect("dir");
    let output = bammetrics(&[
        "chain",
        MD,
        "-q",
        "+",
        "sam-to-fastq",
        "--output-per-rg",
        "--rg-tag",
        "ID",
        "--output-dir",
        &text(&chained),
    ]);
    ok(&output, "the chain");
    let tool = bammetrics(&[
        "sam-to-fastq",
        MD,
        "--output-per-rg",
        "--rg-tag",
        "ID",
        "--output-dir",
        &text(&staged),
        "-q",
    ]);
    ok(&tool, "the tool");
    let names = |at: &Path| {
        let mut names: Vec<String> = fs::read_dir(at)
            .expect("dir")
            .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
            .collect();
        names.sort();
        names
    };
    assert_eq!(names(&chained), names(&staged));
    assert!(names(&staged).len() >= 2);
    for name in names(&staged) {
        assert_eq!(
            fs::read(chained.join(&name)).expect("ours"),
            fs::read(staged.join(&name)).expect("theirs"),
            "{name}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The `SEQUENCE_TAG_GROUP` files of `sam-to-fastq-with-tags` are in the
/// plan: by name beside `FASTQ`, and as one `<RG>` name per tag group
/// under `OUTPUT_PER_RG`.
#[test]
fn the_plan_lists_the_tag_group_files() {
    let dir = fresh_dir("tag-plan");
    let first = text(&dir.join("r_1.fastq"));
    let second = text(&dir.join("r_2.fastq"));
    let output = bammetrics(&[
        "chain",
        MD,
        "--dry-run",
        "+",
        "sam-to-fastq-with-tags",
        "-o",
        &first,
        "--second-end-fastq",
        &second,
        "--sequence-tag-group",
        "RX",
        "--sequence-tag-group",
        "RX,BC",
        "--create-md5-file",
    ]);
    ok(&output, "the plan");
    let plan = String::from_utf8_lossy(&output.stdout);
    for name in [
        "r_1.fastq",
        "r_2.fastq",
        "RX.fastq",
        "RX.fastq.md5",
        "RX_BC.fastq",
        "RX_BC.fastq.md5",
    ] {
        assert!(
            plan.contains(&text(&dir.join(name))),
            "{name} missing from:\n{plan}"
        );
    }
    let output = bammetrics(&[
        "chain",
        MD,
        "--dry-run",
        "+",
        "sam-to-fastq-with-tags",
        "--output-per-rg",
        "--rg-tag",
        "ID",
        "--output-dir",
        &text(&dir),
        "--sequence-tag-group",
        "RX",
        "--compress-outputs-per-tag-group",
    ]);
    ok(&output, "the per read group plan");
    let plan = String::from_utf8_lossy(&output.stdout);
    for name in ["<RG>_1.fastq", "<RG>_RX.fastq.gz"] {
        assert!(
            plan.contains(&text(&dir.join(name))),
            "{name} missing from:\n{plan}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// A resumed chain whose tag group file is gone runs the step again and
/// writes the file the first run wrote.
#[test]
fn a_resumed_chain_rewrites_a_missing_tag_group_file() {
    let dir = fresh_dir("tag-resume");
    let prefix = text(&dir.join("s"));
    let first = text(&dir.join("r_1.fastq"));
    let second = text(&dir.join("r_2.fastq"));
    let run = || {
        bammetrics(&[
            "chain",
            "tests/data/ubam_tags.bam",
            "-o",
            &prefix,
            "-q",
            "--resume",
            "+",
            "quality-yield",
            "+",
            "sam-to-fastq-with-tags",
            "-o",
            &first,
            "--second-end-fastq",
            &second,
            "--sequence-tag-group",
            "CR",
        ])
    };
    ok(&run(), "the first run");
    let tags = dir.join("CR.fastq");
    let written = fs::read(&tags).expect("the tag group file");
    ok(&run(), "the skipped run");
    fs::remove_file(&tags).expect("remove the tag group file");
    ok(&run(), "the resumed run");
    assert_eq!(fs::read(&tags).expect("the file again"), written);
    let _ = fs::remove_dir_all(&dir);
}

/// Each refusal of a FASTQ chain: exit 2 before the first read, with its
/// sentence.
#[test]
fn every_refusal_has_its_sentence() {
    let dir = fresh_dir("refusals");
    let out = text(&dir.join("x"));
    let cases: [(&[&str], &str); 10] = [
        (
            &[
                "chain",
                MD,
                "-o",
                &out,
                "+",
                "fastq-to-sam",
                "--sample-name",
                "S",
            ],
            "step 1 (fastq-to-sam): FastqToSam reads FASTQ files and makes the records of a \
             BAM, and this chain's source holds alignments: it cannot be a step here",
        ),
        (
            &["chain", R1, "-o", &out, "+", "quality-yield"],
            "step 1 (quality-yield): the source tests/data/fastq/pair_1.fastq is a FASTQ, and \
             only fastq-to-sam reads one: make fastq-to-sam step 1",
        ),
        (
            &[
                "chain",
                R1,
                "-o",
                &out,
                "+",
                "fastq-to-sam",
                "--sample-name",
                "S",
                "+",
                "fastq-to-sam",
                "--sample-name",
                "S",
            ],
            "step 2 (fastq-to-sam): FastqToSam reads the chain's FASTQ source, so it is step 1 \
             and comes once",
        ),
        (
            &[
                "chain",
                R1,
                "-o",
                &out,
                "+",
                "fastq-to-sam",
                "--sample-name",
                "S",
                "+",
                "qc",
            ],
            "step 2 (qc): qc reads the coverage of the source's alignments, and a FASTQ chain's \
             records are unaligned",
        ),
        (
            &["chain", MD, "-o", &out, "+", "write", "r.fastq"],
            "r.fastq: the write step writes BAM, SAM or CRAM, and a sam-to-fastq step writes \
             FASTQ",
        ),
        (
            &["chain", MD, "-o", &out, "+", "bam-to-bfq"],
            "BamToBfq writes binary fastq files in chunks",
        ),
        (
            &["chain", MD, "-o", &out, "+", "revert-sam", "--sanitize"],
            "SANITIZE in a chain: RevertSam as a step hands its records to the next step",
        ),
        (
            &[
                "chain",
                MD,
                "-o",
                &out,
                "+",
                "revert-sam",
                "--output-by-readgroup",
            ],
            "OUTPUT_BY_READGROUP in a chain: RevertSam as a step hands its records to the next \
             step",
        ),
        (
            &[
                "chain",
                R1,
                "-o",
                &out,
                "+",
                "fastq-to-sam",
                "--sample-name",
                "S",
                "--compression-level",
                "1",
            ],
            "COMPRESSION_LEVEL belongs to the write step in a chain",
        ),
        (
            &[
                "chain",
                R1,
                "-o",
                &out,
                "+",
                "fastq-to-sam",
                "--sample-name",
                "S",
                "-o",
                "u.bam",
            ],
            "-o names a BAM, and a transform writes none in a chain",
        ),
    ];
    for (argv, sentence) in cases {
        let output = bammetrics(argv);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(2), "{argv:?}: {stderr}");
        assert!(stderr.contains(sentence), "{argv:?}: {stderr}");
    }
    assert!(!dir.join("x").exists());
    let _ = fs::remove_dir_all(&dir);
}

/// `OUTPUT=x.fastq` of a tool that writes BAM, SAM or CRAM names
/// `sam-to-fastq` (R9).
#[test]
fn a_bam_writer_refuses_a_fastq_output_naming_sam_to_fastq() {
    let dir = fresh_dir("r9");
    let out = text(&dir.join("x.fastq"));
    for argv in [
        vec!["sort-sam", MD, "-o", &out, "--sort-order", "queryname"],
        vec!["clean-sam", MD, "-o", &out],
        vec!["gather-bam-files", MD, "-o", &out],
        vec!["fix-mate-information", MD, "-o", &out],
    ] {
        let output = bammetrics(&argv);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(2), "{argv:?}: {stderr}");
        assert!(
            stderr.contains("then run sam-to-fastq (SamToFastq) on it for FASTQ")
                || stderr.contains("name the OUTPUT .bam"),
            "{argv:?}: {stderr}"
        );
    }
    assert!(!Path::new(&out).exists());
    let _ = fs::remove_dir_all(&dir);
}
