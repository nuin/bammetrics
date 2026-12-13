use std::path::{Path, PathBuf};

use super::files;
use super::strategy::{self, masked_count};
use super::*;
use crate::indexed_fasta::testing::{scratch, write_fasta};

fn layout() -> Layout {
    Layout {
        bait_size: 120,
        bait_offset: 80,
        minimum_baits: 2,
        repeat_tolerance: 50,
        on_target_strand: false,
    }
}

fn header(contigs: &[(&str, i32)]) -> Header {
    let mut text = String::from("@HD\tVN:1.6\n");
    for (name, length) in contigs {
        text.push_str(&format!("@SQ\tSN:{name}\tLN:{length}\n"));
    }
    IntervalList::parse(&text).expect("header").header
}

fn interval(contig: usize, start: i32, end: i32, negative: bool, name: &str) -> Interval {
    Interval {
        contig,
        start,
        end,
        negative_strand: negative,
        name: Some(name.to_owned()),
    }
}

fn list(contigs: &[(&str, i32)], intervals: Vec<Interval>) -> IntervalList {
    IntervalList {
        header: header(contigs),
        intervals,
    }
}

fn names(baits: &[Bait]) -> Vec<(i32, i32, String)> {
    baits
        .iter()
        .map(|b| {
            (
                b.interval.start,
                b.interval.end,
                b.interval.name.clone().expect("named"),
            )
        })
        .collect()
}

/// A contig of `n` upper-case bases cycling ACGT.
fn bases(n: usize) -> Vec<u8> {
    (0..n).map(|i| b"ACGT"[i % 4]).collect()
}

/// A run of `TOOL` in `dir` with a 3,000-base contig `c1` and 1,500-base
/// `c2`, lower case at c1 1001 to 1200; the targets list `targets`.
fn fixture(dir: &Path, targets: &str) -> (PathBuf, PathBuf) {
    let mut c1 = bases(3000);
    for b in &mut c1[1000..1200] {
        *b = b.to_ascii_lowercase();
    }
    let c2 = bases(1500);
    let fasta = write_fasta(dir, "ref.fa", &[("c1", &c1), ("c2", &c2)], 60, "\n");
    let list = dir.join("t.interval_list");
    std::fs::write(
        &list,
        format!("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:3000\n@SQ\tSN:c2\tLN:1500\n{targets}"),
    )
    .expect("targets");
    (fasta, list)
}

fn options(fasta: &Path, list: &Path, out: &Path, extra: &[&str]) -> Options {
    let mut argv = vec![
        format!("TARGETS={}", list.display()),
        format!("R={}", fasta.display()),
        format!("O={}", out.display()),
    ];
    if !extra.iter().any(|a| a.starts_with("DESIGN_NAME=")) {
        argv.push("DESIGN_NAME=d".to_owned());
    }
    argv.extend(extra.iter().map(|s| (*s).to_owned()));
    Options::from_invocation(&TOOL.parse(&argv).expect("parses")).expect("options")
}

fn files_in(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .map(|entries| {
            entries
                .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    names
}

#[test]
fn estimate_baits_int_arithmetic() {
    let l = layout();
    // 300 bases: (300 - 120) / 80 = 2.25, truncated to 2, plus 1.
    assert_eq!(estimate_baits(&l, 1, 300), 3);
    // Shorter than a bait: the division is negative, truncated toward 0.
    assert_eq!(estimate_baits(&l, 1, 50), 2);
    // A negative length still gives the minimum.
    assert_eq!(estimate_baits(&l, 500, 100), 2);
    assert_eq!(estimate_baits(&l, 1, 1000), 12);
}

#[test]
fn merge_absorbs_unsorted() {
    let targets = list(
        &[("c1", 10_000)],
        vec![
            interval(0, 2000, 2100, false, "dupA"),
            interval(0, 2150, 2300, true, "near"),
            interval(0, 900, 1000, true, "back"),
            interval(0, 5000, 5050, false, "far"),
        ],
    );
    let merged = merged(&targets, &layout()).expect("merges");
    assert_eq!(
        merged.intervals,
        vec![
            interval(0, 2000, 2300, false, "dupA"),
            interval(0, 5000, 5050, false, "far"),
        ]
    );
}

#[test]
fn merge_empty_fails() {
    let empty = list(&[("c1", 100)], Vec::new());
    let error = merged(&empty, &layout()).expect_err("fails");
    assert_eq!(error.to_string(), "java.util.NoSuchElementException");
}

#[test]
fn no_unique_keeps_duplicates() {
    let dir = scratch("bait-dups");
    let (fasta, list) = fixture(&dir, "c1\t100\t160\t+\tt1\nc1\t100\t160\t+\tt1\n");
    let opts = options(
        &fasta,
        &list,
        &dir.join("out"),
        &["MERGE_NEARBY_TARGETS=false"],
    );
    let design = design(&opts).expect("designs");
    assert_eq!(design.targets.len(), 2);
    assert_eq!(design.baits.len(), 4);
    assert_eq!(design.baits[0], design.baits[2]);
}

#[test]
fn fixed_offset_widens_short_target() {
    let contig = bases(3000);
    let target = interval(0, 100, 160, false, "t1");
    let baits = strategy::design(Strategy::FixedOffset, &layout(), &target, &contig).expect("ok");
    // 61 bases widened to 200: 69 left, 70 right; 2 baits of 120 at 80.
    assert_eq!(
        names(&baits),
        vec![
            (31, 150, "t1_bait#1".to_owned()),
            (111, 230, "t1_bait#2".to_owned()),
        ]
    );
}

#[test]
fn fixed_offset_breaks_at_contig_end() {
    let contig = bases(1000);
    let target = interval(0, 950, 1000, false, "end1");
    let baits = strategy::design(Strategy::FixedOffset, &layout(), &target, &contig).expect("ok");
    // The widened target is 876..1000 (125 bases, 2 baits of 200 bases
    // centred): the first bait is 839..958, the second would end past 1000
    // and stops the loop.
    assert_eq!(names(&baits), vec![(839, 958, "end1_bait#1".to_owned())]);
}

#[test]
fn fixed_offset_masked_shift_back_then_forward() {
    let target = interval(0, 501, 700, false, "t");
    // Bait 1 planned at 501..620 with 561..620 lower case (60 masked):
    // moving back 10 leaves 50, so it goes to 491..610.
    let mut contig = bases(2000);
    for b in &mut contig[560..620] {
        *b = b.to_ascii_lowercase();
    }
    let baits = strategy::design(Strategy::FixedOffset, &layout(), &target, &contig).expect("ok");
    assert_eq!((baits[0].interval.start, baits[0].interval.end), (491, 610));
    // 501..560 lower case: moving back keeps all 60, moving forward 10
    // leaves 50, so it goes to 511..630.
    let mut contig = bases(2000);
    for b in &mut contig[500..560] {
        *b = b.to_ascii_lowercase();
    }
    let baits = strategy::design(Strategy::FixedOffset, &layout(), &target, &contig).expect("ok");
    assert_eq!((baits[0].interval.start, baits[0].interval.end), (511, 630));
}

#[test]
fn centered_one_bait() {
    let contig = bases(3000);
    let target = interval(0, 100, 160, true, "t1");
    let baits =
        strategy::design(Strategy::CenteredConstrained, &layout(), &target, &contig).expect("ok");
    // midpoint 100 + 61 / 2 = 130, start 130 - 60 = 70.
    assert_eq!(names(&baits), vec![(70, 189, "t1_bait#1".to_owned())]);
}

#[test]
fn centered_spacing_rounds_as_java() {
    let contig = bases(3000);
    let target = interval(0, 1, 301, false, "t");
    let baits =
        strategy::design(Strategy::CenteredConstrained, &layout(), &target, &contig).expect("ok");
    // 301 bases: 1 + ceil(181 / 80) = 4 baits, last start 182, shift 60.33.
    assert_eq!(
        baits.iter().map(|b| b.interval.start).collect::<Vec<_>>(),
        vec![1, 61, 122, 182]
    );
}

#[test]
fn centered_past_end_text() {
    let contig = bases(60_000);
    let target = interval(0, 59_950, 60_000, false, "end1");
    let error = strategy::design(Strategy::CenteredConstrained, &layout(), &target, &contig)
        .expect_err("past the end");
    assert_eq!(
        error.to_string(),
        "java.lang.ArrayIndexOutOfBoundsException: arraycopy: last source index 60034 out of \
         bounds for byte[60000]"
    );
}

#[test]
fn centered_before_start_text() {
    let contig = bases(3000);
    let target = interval(0, 1, 20, false, "s");
    let error = strategy::design(Strategy::CenteredConstrained, &layout(), &target, &contig)
        .expect_err("before the start");
    assert_eq!(
        error.to_string(),
        "java.lang.ArrayIndexOutOfBoundsException: arraycopy: source index -50 out of bounds \
         for byte[3000]"
    );
}

#[test]
fn simple_strict_less_than() {
    let contig = bases(1000);
    // last = min(1000, 1000 - 120) = 880; starts 720 and 800, 880 is not
    // below it; the total in the names is 1 + floor(160 / 80) = 3.
    let target = interval(0, 720, 1000, false, "s");
    let baits = strategy::design(Strategy::Simple, &layout(), &target, &contig).expect("ok");
    assert_eq!(
        names(&baits),
        vec![
            (720, 839, "s_bait#1".to_owned()),
            (800, 919, "s_bait#2".to_owned()),
        ]
    );
    let late = interval(0, 950, 1000, false, "late");
    assert!(
        strategy::design(Strategy::Simple, &layout(), &late, &contig)
            .expect("ok")
            .is_empty()
    );
}

#[test]
fn masked_counts_lower_case_and_n() {
    assert_eq!(masked_count(b"ACGTacgtNRx", 0, 11).expect("ok"), 7);
    assert_eq!(masked_count(b"ACGTa", 1, 5).expect("ok"), 1);
    assert_eq!(
        masked_count(b"ACGT", -1, 2).expect_err("out").to_string(),
        "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 4"
    );
}

#[test]
fn reverse_on_target_strand_keeps_case() {
    let mut contig = bases(400);
    contig[100] = b'a';
    contig[101] = b'N';
    let mut l = layout();
    l.on_target_strand = true;
    let target = interval(0, 101, 220, true, "r");
    let baits = strategy::design(Strategy::Simple, &l, &target, &contig).expect("ok");
    let forward = &contig[100..220];
    assert_eq!(baits[0].bases, crate::sequence::reverse_complement(forward));
    assert_eq!(&baits[0].bases[118..], b"Nt");
}

#[test]
fn names_grouped_width() {
    assert_eq!(strategy::bait_name("big", 1, 1500), "big_bait#00001");
    assert_eq!(strategy::bait_name("big", 999, 1500), "big_bait#00999");
    assert_eq!(strategy::bait_name("big", 1000, 1500), "big_bait#1,000");
    assert_eq!(strategy::bait_name(".", 1, 2), "._bait#1");
}

fn stats() -> Stats {
    Stats {
        target_territory: 486,
        target_count: 7,
        bait_territory: 1095,
        bait_count: 13,
        intersection: 746,
        zero_bait_targets: 0,
        efficiency: 486.0 / 1095.0,
    }
}

#[test]
fn parameters_25_lines() {
    let dir = scratch("bait-params");
    let (fasta, list) = fixture(&dir, "c1\t100\t160\t+\tt1\n");
    let mut opts = options(&fasta, &list, &dir.join("o//"), &[]);
    opts.targets_text = "./edge.interval_list".to_owned();
    let text = files::parameters(&opts, &stats());
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 25);
    assert_eq!(
        lines[0],
        "USAGE_SUMMARY=Designs oligonucleotide baits for hybrid selection reactions."
    );
    assert!(lines[1].ends_with("R=reference_sequence.fasta </pre> <hr />"));
    assert!(lines[1].contains("bait size  (120 bases) nd offsets"));
    assert!(lines[1].contains("equal numbersof each bait"));
    assert_eq!(
        &lines[2..8],
        &[
            "TARGETS=./edge.interval_list",
            "DESIGN_NAME=d",
            "LEFT_PRIMER=ATCGCACCAGCGTGT",
            "RIGHT_PRIMER=CACTGCGGCTCCTCA",
            "DESIGN_STRATEGY=FixedOffset",
            "BAIT_SIZE=120",
        ]
    );
    assert!(lines[17].starts_with("OUTPUT_DIRECTORY=") && lines[17].ends_with("/o"));
    assert_eq!(lines[24], "DESIGN_EFFICIENCY=0.4438356164383562");
    assert!(text.ends_with('\n'));
}

#[test]
fn parameters_null_primer_dropped() {
    let dir = scratch("bait-null-primer");
    let (fasta, list) = fixture(&dir, "c1\t100\t160\t+\tt1\n");
    let opts = options(
        &fasta,
        &list,
        &dir.join("o"),
        &["LEFT_PRIMER=null", "RIGHT_PRIMER=acgt"],
    );
    let text = files::parameters(&opts, &stats());
    assert_eq!(text.lines().count(), 24);
    assert!(!text.contains("LEFT_PRIMER"));
    assert!(text.contains("\nRIGHT_PRIMER=acgt\n"));
}

#[test]
fn efficiency_infinity_nan() {
    let targets = list(&[("c1", 1000)], vec![interval(0, 10, 20, false, "t")]);
    assert_eq!(statistics(&targets, &[]).efficiency, f64::INFINITY);
    let none = list(&[("c1", 1000)], Vec::new());
    assert!(statistics(&none, &[]).efficiency.is_nan());
    assert_eq!(crate::java::double_to_string(f64::INFINITY), "Infinity");
}

#[test]
fn intersection_counts_each_bait() {
    let targets = list(
        &[("c1", 1000)],
        vec![
            interval(0, 100, 200, false, "a"),
            interval(0, 100, 200, false, "a"),
            interval(0, 500, 510, false, "z"),
        ],
    );
    let bait = |start: i32, end: i32| Bait {
        interval: interval(0, start, end, false, "b"),
        bases: Vec::new(),
    };
    // Two baits at one place count once per target; each duplicated
    // target counts again: (61 + 101) * 2.
    let baits = vec![bait(50, 160), bait(50, 160), bait(90, 300)];
    let stats = statistics(&targets, &baits);
    assert_eq!(stats.intersection, 324);
    assert_eq!(stats.zero_bait_targets, 1);
    assert_eq!(stats.target_territory, 112);
    assert_eq!(stats.bait_territory, 251);
    assert_eq!(stats.target_count, 3);
    assert_eq!(stats.bait_count, 3);
}

#[test]
fn pools_copies_rc_and_numbering() {
    let dir = scratch("bait-pools");
    let (fasta, list) = fixture(&dir, "c1\t100\t160\t+\tt1\n");
    let out = dir.join("out");
    let opts = options(&fasta, &list, &out, &["POOL_SIZE=5", "LEFT_PRIMER=AAC"]);
    run(&opts).expect("runs");
    // 2 baits under a pool of 5: floor(5 / 2) = 2 copies, the second
    // reverse complemented, 4 written into pool0.
    assert_eq!(
        files_in(&out),
        vec![
            "d.baits.interval_list",
            "d.design.fasta",
            "d.design_parameters.txt",
            "d.pool0.design.fasta",
            "d.pool0.design.txt",
            "d.targets.interval_list",
        ]
    );
    let pool0 = std::fs::read_to_string(out.join("d.pool0.design.fasta")).expect("pool0");
    let records: Vec<&str> = pool0.lines().collect();
    assert_eq!(records.len(), 8);
    assert_eq!(records[0], ">t1_bait#1");
    assert!(records[1].starts_with("AAC"));
    assert_eq!(records[4], ">t1_bait#1");
    let forward = records[1].as_bytes();
    assert_eq!(
        records[5].as_bytes(),
        crate::sequence::reverse_complement(forward).as_slice()
    );
    // A pool of 1: one copy, a new pool per bait.
    let out = dir.join("out1");
    let opts = options(
        &fasta,
        &list,
        &out,
        &["POOL_SIZE=1", "OUTPUT_AGILENT_FILES=false"],
    );
    run(&opts).expect("runs");
    assert_eq!(
        files_in(&out),
        vec![
            "d.baits.interval_list",
            "d.design.fasta",
            "d.design_parameters.txt",
            "d.pool0.design.fasta",
            "d.pool1.design.fasta",
            "d.targets.interval_list",
        ]
    );
    let pool1 = std::fs::read_to_string(out.join("d.pool1.design.fasta")).expect("pool1");
    assert!(pool1.starts_with(">t1_bait#2\n"));
}

#[test]
fn agilent_prefix_and_restart() {
    assert_eq!(files::agilent_prefix("found_design"), "found_de_");
    assert_eq!(files::agilent_prefix("d"), "d_");
    let dir = scratch("bait-agilent");
    let (fasta, list) = fixture(&dir, "c1\t1100\t1160\t+\tt1\n");
    let out = dir.join("out");
    let opts = options(
        &fasta,
        &list,
        &out,
        &[
            "POOL_SIZE=10",
            "DESIGN_NAME=longdesignname",
            "REPEAT_TOLERANCE=200",
        ],
    );
    run(&opts).expect("runs");
    let txt = std::fs::read_to_string(out.join("longdesignname.pool0.design.txt")).expect("txt");
    let ids: Vec<&str> = txt
        .lines()
        .map(|l| l.split('\t').next().expect("id"))
        .collect();
    assert_eq!(
        ids,
        vec![
            "longdesi_000001",
            "longdesi_000002",
            "longdesi_000001",
            "longdesi_000002",
            "longdesi_000001",
            "longdesi_000002",
            "longdesi_000001",
            "longdesi_000002",
            "longdesi_000001",
            "longdesi_000002",
        ]
    );
    // Upper case in the Agilent file, case kept in the FASTA.
    assert!(
        txt.lines()
            .all(|l| !l.split('\t').nth(1).expect("seq").contains('a'))
    );
    let fasta_text = std::fs::read_to_string(out.join("longdesignname.design.fasta")).expect("fa");
    assert!(fasta_text.contains('a'));
}

#[test]
fn zero_baits_no_pool_file() {
    let dir = scratch("bait-zero");
    let (fasta, list) = fixture(&dir, "c1\t1050\t1150\t+\tm\n");
    let out = dir.join("out");
    let opts = options(&fasta, &list, &out, &["REPEAT_TOLERANCE=0"]);
    let stats = run(&opts).expect("runs");
    assert_eq!(stats.bait_count, 0);
    assert_eq!(stats.zero_bait_targets, 1);
    assert_eq!(
        files_in(&out),
        vec![
            "d.baits.interval_list",
            "d.design.fasta",
            "d.design_parameters.txt",
            "d.targets.interval_list",
        ]
    );
    let out = dir.join("out0");
    let opts = options(&fasta, &list, &out, &["POOL_SIZE=0"]);
    run(&opts).expect("runs");
    assert_eq!(files_in(&out).len(), 4);
}

#[test]
fn primer_texts_both() {
    let argv = |extra: &[&str]| {
        let mut argv = vec![
            "TARGETS=t".to_owned(),
            "R=r.fa".to_owned(),
            "DESIGN_NAME=d".to_owned(),
        ];
        argv.extend(extra.iter().map(|s| (*s).to_owned()));
        Options::from_invocation(&TOOL.parse(&argv).expect("parses"))
    };
    assert_eq!(
        argv(&["LEFT_PRIMER=ACGN", "RIGHT_PRIMER=xx"])
            .expect_err("bad")
            .to_string(),
        "Left primer ACGN is not a valid primer sequence.\nRight primer xx is not a valid primer \
         sequence."
    );
    assert_eq!(
        argv(&["RIGHT_PRIMER=xx"]).expect_err("bad").to_string(),
        "Right primer xx is not a valid primer sequence."
    );
    assert_eq!(
        argv(&["DESIGN_STRATEGY=fixedoffset"])
            .expect_err("bad")
            .to_string(),
        "ERROR: 'fixedoffset' is not a valid value for DesignStrategy."
    );
    assert!(argv(&["LEFT_PRIMER=", "RIGHT_PRIMER=acgtACGT"]).is_ok());
}

#[test]
fn earlier_contig_text() {
    let dir = scratch("bait-earlier");
    let (fasta, list) = fixture(&dir, "c2\t100\t160\t+\ta\nc1\t100\t160\t+\tb\n");
    let out = dir.join("out");
    let opts = options(&fasta, &list, &out, &[]);
    assert_eq!(
        run(&opts).expect_err("earlier").to_string(),
        "htsjdk.samtools.SAMException: Requesting earlier reference sequence: 0 < 1"
    );
    assert!(!out.exists(), "the made directory is removed");
}

#[test]
fn failed_run_leaves_nothing() {
    let dir = scratch("bait-failed");
    let (fasta, list) = fixture(&dir, "");
    let out = dir.join("a/b");
    let opts = options(&fasta, &list, &out, &[]);
    assert_eq!(
        run(&opts).expect_err("empty").to_string(),
        "java.util.NoSuchElementException"
    );
    assert!(!dir.join("a").exists());
    // A directory that was there stays, empty.
    std::fs::create_dir(dir.join("kept")).expect("dir");
    let opts = options(&fasta, &list, &dir.join("kept"), &[]);
    run(&opts).expect_err("empty");
    assert!(files_in(&dir.join("kept")).is_empty());
    // A missing reference fails before any directory is made.
    let opts = options(&dir.join("none.fa"), &list, &dir.join("c"), &[]);
    let error = run(&opts).expect_err("missing").to_string();
    assert!(
        error.starts_with("htsjdk.samtools.SAMException: Cannot read non-existent file: file:///"),
        "{error}"
    );
    assert!(!dir.join("c").exists());
}

#[test]
fn twodict_names_the_reference_first() {
    let dir = scratch("bait-twodict");
    let (fasta, _) = fixture(&dir, "");
    let list = dir.join("one.interval_list");
    std::fs::write(
        &list,
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:3000\nc1\t100\t160\t+\tt\n",
    )
    .expect("list");
    let opts = options(&fasta, &list, &dir.join("o"), &[]);
    let error = run(&opts).expect_err("differs").to_string();
    assert!(error.starts_with(&format!(
        "picard.PicardException: Sequence dictionary for ({}) does not match sequence \
         dictionary for ({})",
        fasta.display(),
        list.display()
    )));
    assert!(error.ends_with("Caused by: Sequence dictionaries are not the same size (2, 1)"));
}

/// The probe directories of the research (`w34probe/bait/<case>.cwd1`),
/// when present: each case run again from the arguments Picard logged,
/// every file compared.
#[test]
fn probe_files_equal() {
    let root = Path::new("/private/tmp/claude-501/w34probe/bait");
    let Ok(entries) = std::fs::read_dir(root) else {
        return;
    };
    let mut cases: Vec<String> = entries
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".cwd1") && root.join(n).join("out").is_dir())
        .collect();
    cases.sort();
    let mut compared = 0;
    for case in cases {
        let stderr =
            std::fs::read_to_string(root.join(format!("{case}.stderr"))).unwrap_or_default();
        if !stderr.contains("picard.util.BaitDesigner done.") || stderr.contains("Exception") {
            continue;
        }
        let Some(line) = stderr.lines().find(|l| l.contains("] BaitDesigner ")) else {
            continue;
        };
        let given = line.split("] BaitDesigner ").nth(1).expect("args");
        let given = given.split("    ").next().expect("args");
        let argv: Vec<String> = given.split(' ').map(str::to_owned).collect();
        let inputs_exist = argv.iter().all(|a| match a.split_once('=') {
            Some(("TARGETS" | "REFERENCE_SEQUENCE", path)) => Path::new(path).exists(),
            _ => true,
        });
        if !inputs_exist {
            continue;
        }
        let opts = Options::from_invocation(&TOOL.parse(&argv).expect("parses")).expect("opts");
        let design = design(&opts).unwrap_or_else(|e| panic!("{case}: {e}"));
        let expected = root.join(&case).join("out");
        // A corpus written again since the probe (another `UR` in its
        // header) is no longer the probe's input.
        let probe_targets = expected.join(format!("{}.targets.interval_list", opts.design_name));
        if std::fs::read_to_string(probe_targets).ok() != Some(design.original.to_text()) {
            continue;
        }
        let out = scratch(&format!("bait-probe-{case}"));
        write_files(&opts, &design, &out, &[]).expect("writes");
        assert_eq!(files_in(&out), files_in(&expected), "{case}");
        for name in files_in(&expected) {
            let a = std::fs::read(out.join(&name)).expect("ours");
            let b = std::fs::read(expected.join(&name)).expect("Picard's");
            assert!(a == b, "{case}/{name} differs");
        }
        compared += 1;
    }
    eprintln!("{compared} probe cases compared");
    assert!(compared > 0 || !root.exists(), "no probe case compared");
}

#[test]
fn child_path_keeps_the_directory_for_an_absolute_name() {
    assert_eq!(
        child_path(Path::new("out"), "/x/abs/name.design.fasta"),
        PathBuf::from("out//x/abs/name.design.fasta")
    );
    assert_eq!(
        child_path(Path::new("out"), "d.design.fasta"),
        PathBuf::from("out/d.design.fasta")
    );
}

#[test]
fn absolute_design_name_stays_under_the_directory() {
    let dir = scratch("bait-absolute");
    let (fasta, list) = fixture(&dir, "c1\t100\t300\t+\tt\n");
    let outside = dir.join("abs");
    std::fs::create_dir(&outside).expect("dir");
    let name = format!("DESIGN_NAME={}/name", outside.display());
    let out = dir.join("out");
    let opts = options(&fasta, &list, &out, &[&name, "POOL_SIZE=0"]);
    let error = run(&opts).expect_err("no such directory").to_string();
    assert!(
        error.starts_with("htsjdk.samtools.SAMException: Error opening file for writing: file:///"),
        "{error}"
    );
    assert!(
        error.contains(&format!(
            "/out{}/name.targets.interval_list",
            outside.display()
        )),
        "{error}"
    );
    assert!(files_in(&outside).is_empty(), "nothing written outside O");
    assert!(!out.exists(), "the made directory is removed");
}

#[test]
fn bait_offset_below_one_is_refused() {
    let argv = |offset: &str| {
        let argv = vec![
            "TARGETS=t".to_owned(),
            "R=r.fa".to_owned(),
            "DESIGN_NAME=d".to_owned(),
            format!("BAIT_OFFSET={offset}"),
        ];
        Options::from_invocation(&TOOL.parse(&argv).expect("parses"))
    };
    for offset in ["0", "-1", "-80"] {
        assert_eq!(
            argv(offset).expect_err("refused").to_string(),
            format!("BAIT_OFFSET must be at least 1, got {offset}")
        );
    }
    assert!(argv("1").is_ok());
}
