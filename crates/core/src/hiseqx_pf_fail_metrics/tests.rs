//! `CollectHiSeqXPfFailMetrics` on the committed folders, against the rows
//! Picard 3.5.0 wrote for them (data spike and Task 1 probes).

use std::fs;
use std::path::{Path, PathBuf};

use super::*;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

fn basecalls(folder: &str) -> PathBuf {
    data().join(folder).join("Data/Intensities/BaseCalls")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-hiseqx-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

fn copy_tree(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_tree(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), &target).unwrap();
        }
    }
}

fn invocation(basecalls: &Path, out: &Path, rest: &[&str]) -> Invocation {
    let mut args = vec![
        format!("B={}", basecalls.display()),
        format!("O={}", out.join("x").display()),
    ];
    args.extend(rest.iter().map(|s| (*s).to_owned()));
    TOOL.parse(&args).expect("arguments parse")
}

fn done(inv: &Invocation) -> ToolOutput {
    match collect(inv).expect("the run completes") {
        Outcome::Done(output) => output,
        Outcome::Failed(failed) => panic!("tiles failed: {failed:?}"),
    }
}

/// The summary rows as text cells.
fn summary(output: &ToolOutput) -> Vec<Vec<String>> {
    let (path, file) = output.extra.last().expect("the summary file");
    assert!(path.to_string_lossy().ends_with(SUMMARY_EXTENSION));
    file.rows
        .iter()
        .map(|row| row.iter().map(cell).collect())
        .collect()
}

fn cell(value: &Value) -> String {
    match value {
        Value::Str(s) => s.clone(),
        Value::Int(i) => i.to_string(),
        Value::Float(f) => crate::metrics_file::format_double(*f),
        other => format!("{other:?}"),
    }
}

/// The detailed rows, when the file is there.
fn details(output: &ToolOutput) -> Option<Vec<Vec<String>>> {
    let (path, file) = output.extra.first()?;
    if !path.to_string_lossy().ends_with(DETAIL_EXTENSION) {
        return None;
    }
    let mut rows = Vec::new();
    file.source
        .as_ref()
        .expect("a row source")
        .each(&mut |row| {
            rows.push(row.iter().map(cell).collect());
            Ok(())
        })
        .unwrap();
    Some(rows)
}

fn row(text: &str) -> Vec<String> {
    text.split(' ').map(str::to_owned).collect()
}

#[test]
fn classify_thresholds() {
    let bases = [b'A'; 24];
    let quals = |good: usize| {
        let mut q = [2u8; 24];
        for slot in q.iter_mut().take(good) {
            *slot = 30;
        }
        q
    };
    assert_eq!(classify(&bases, &quals(8)), Reason::Empty);
    assert_eq!(classify(&bases, &quals(9)), Reason::Unknown);
    assert_eq!(classify(&bases, &quals(11)), Reason::Unknown);
    assert_eq!(classify(&bases, &quals(12)), Reason::Polyclonal);
    let mut dots = bases;
    dots[..23].fill(b'.');
    assert_eq!(classify(&dots, &quals(24)), Reason::Misaligned);
    let mut two = bases;
    two[..2].fill(b'.');
    assert_eq!(classify(&two, &quals(24)), Reason::Unknown);
    let mut one = bases;
    one[0] = b'.';
    let class = read_class(&one, &quals(12));
    assert_eq!((class.num_n, class.num_q_gt_two), (1, 12));
    assert_eq!(class.reason, Reason::Polyclonal);
    // The decoders write N, which is not counted.
    assert_eq!(read_class(&[b'N'; 24], &[2; 24]).num_n, 0);
}

#[test]
fn hiseqx_fixture_summary_p1() {
    let out = scratch("p1");
    let output = done(&invocation(
        &basecalls("25T8B8B25T_hiseqx"),
        &out,
        &["L=1", "P=1"],
    ));
    let rows = summary(&output);
    assert_eq!(
        rows[0],
        row("All 120 120 1 4 0.033333 116 0.966667 0 0 0 0")
    );
    assert_eq!(rows.len(), 3);
    assert_eq!((rows[1][0].as_str(), rows[2][0].as_str()), ("1101", "1102"));
    assert!(rows[1..].iter().all(|r| r[1] == "60" && r[2] == "60"));
    let rows = details(&output).expect("a detailed file at P=1");
    assert_eq!(rows.len(), 120);
    assert!(rows[..60].iter().all(|r| r[0] == "1101"));
    assert!(rows[60..].iter().all(|r| r[0] == "1102"));
    assert!(rows.iter().all(|r| r[3] == "0"));
    // One s.locs serves both tiles: the same positions in both.
    let xy = |r: &Vec<String>| (r[1].clone(), r[2].clone());
    assert_eq!(
        rows[..60].iter().map(xy).collect::<Vec<_>>(),
        rows[60..].iter().map(xy).collect::<Vec<_>>()
    );
}

#[test]
fn detail_only_when_p_positive() {
    let out = scratch("p0");
    let output = done(&invocation(&basecalls("25T8B8B25T_hiseqx"), &out, &["L=1"]));
    assert_eq!(output.extra.len(), 1);
    assert!(details(&output).is_none());
    let nan = done(&invocation(
        &basecalls("25T8B8B25T_hiseqx"),
        &out,
        &["L=1", "P=NaN"],
    ));
    assert_eq!(
        nan.extra.len(),
        1,
        "NaN passes validation and writes no detailed file"
    );
}

#[test]
fn n_cycles_ignored() {
    let out = scratch("ncycles");
    let base = done(&invocation(&basecalls("25T8B8B25T_hiseqx"), &out, &["L=1"]));
    let ten = done(&invocation(
        &basecalls("25T8B8B25T_hiseqx"),
        &out,
        &["L=1", "N_CYCLES=10"],
    ));
    assert_eq!(summary(&base), summary(&ten));
}

#[test]
fn n_cycles_negative_text() {
    let out = scratch("ncycles-neg");
    let inv = invocation(
        &basecalls("25T8B8B25T_hiseqx"),
        &out,
        &["L=1", "N_CYCLES=-1"],
    );
    let message = collect(&inv).unwrap_err().to_string();
    assert_eq!(
        message,
        "Number of Cycles to look at must be greater than 0"
    );
}

#[test]
fn prob_validation_text() {
    let out = scratch("prob");
    let text = "PROB_EXPLICIT_READS must be a probability, i.e., 0 <= PROB_EXPLICIT_READS <= 1";
    for p in ["P=2", "P=-0.5"] {
        let inv = invocation(&basecalls("25T8B8B25T_hiseqx"), &out, &["L=1", p]);
        assert_eq!(collect(&inv).unwrap_err().to_string(), text);
    }
    let inv = invocation(
        &basecalls("25T8B8B25T_hiseqx"),
        &out,
        &["L=1", "P=2", "N_CYCLES=-1"],
    );
    assert_eq!(
        collect(&inv).unwrap_err().to_string(),
        format!("Number of Cycles to look at must be greater than 0\n{text}")
    );
}

#[test]
fn cbcl_all_pf() {
    let out = scratch("cbcl");
    let output = done(&invocation(
        &basecalls("synthetic/cbcl_ok"),
        &out,
        &["L=1", "P=1"],
    ));
    let rows = summary(&output);
    assert_eq!(rows[0][..3], ["All", "29", "0"]);
    assert!(rows.iter().all(|r| r[2] == "0"));
    assert_eq!(
        details(&output).expect("P=1 writes the file"),
        Vec::<Vec<String>>::new()
    );
    let pf_only = done(&invocation(
        &basecalls("synthetic/cbcl_pf_only"),
        &out,
        &["L=1"],
    ));
    assert_eq!(summary(&pf_only)[0][..3], ["All", "22", "0"]);
}

#[test]
fn eamss_applied_bcl_only() {
    // Picard 3.5.0 on synthetic/bcl_eamss: 120 reads, 45 PF fail, 8 empty,
    // 37 polyclonal, 0 unknown; without EAMSS more reads stay polyclonal.
    let out = scratch("eamss");
    let output = done(&invocation(
        &basecalls("synthetic/bcl_eamss"),
        &out,
        &["L=1"],
    ));
    let all = &summary(&output)[0];
    assert_eq!(
        [&all[1], &all[2], &all[4], &all[6], &all[8], &all[10]],
        ["120", "45", "8", "37", "0", "0"]
    );
}

#[test]
fn seeded_subset_of_p1() {
    let out = scratch("subset");
    let b = basecalls("25T8B8B25T_hiseqx");
    let every = details(&done(&invocation(&b, &out, &["L=1", "P=1"]))).unwrap();
    let half = details(&done(&invocation(&b, &out, &["L=1", "P=0.5"]))).unwrap();
    let again = details(&done(&invocation(&b, &out, &["L=1", "P=0.5"]))).unwrap();
    assert_eq!(half, again, "the seed fixes the rows");
    assert!(!half.is_empty() && half.len() < every.len());
    // A subsequence of the P=1 rows: each tile draws once per PF-fail read.
    let mut rest = every.iter();
    assert!(half.iter().all(|r| rest.any(|e| e == r)));
    let mut random = JavaRandom::new(1101);
    let kept = (0..60).filter(|_| random.next_double() < 0.5).count();
    assert_eq!(half.iter().filter(|r| r[0] == "1101").count(), kept);
}

#[test]
fn all_row_first_tile_order() {
    let out = scratch("order");
    let output = done(&invocation(&basecalls("25T8B25T"), &out, &["L=1", "P=1"]));
    let tiles: Vec<String> = summary(&output).into_iter().map(|r| r[0].clone()).collect();
    assert_eq!(tiles[0], "All");
    let mut sorted: Vec<i32> = tiles[1..].iter().map(|t| t.parse().unwrap()).collect();
    let given = sorted.clone();
    crate::illumina::tile_order::sort_tiles(&mut sorted).unwrap();
    assert_eq!(given, sorted);
    assert_eq!(summary(&output)[0][..3], ["All", "180", "32"]);
    let rows = details(&output).unwrap();
    assert_eq!(rows.len(), 32);
    let order: Vec<&String> = rows.iter().map(|r| &r[0]).collect();
    let mut seen: Vec<&String> = order.clone();
    seen.dedup();
    let expected: Vec<&String> = tiles[1..].iter().filter(|t| seen.contains(t)).collect();
    assert_eq!(seen, expected, "detail rows go tile by tile in tile order");
}

#[test]
fn np_does_not_change_rows() {
    let out = scratch("np");
    let b = basecalls("25T8B25T");
    let one = done(&invocation(&b, &out, &["L=1", "P=1"]));
    let four = done(&invocation(&b, &out, &["L=1", "P=1", "NP=4"]));
    let cores = done(&invocation(&b, &out, &["L=1", "P=1", "NP=0"]));
    let many = done(&invocation(&b, &out, &["L=1", "P=1", "NP=100000"]));
    assert_eq!(summary(&one), summary(&many));
    assert_eq!(summary(&one), summary(&four));
    assert_eq!(details(&one), details(&four));
    assert_eq!(summary(&one), summary(&cores));
    let inv = invocation(&b, &out, &["L=1", "NP=-100000"]);
    assert!(
        collect(&inv)
            .unwrap_err()
            .to_string()
            .contains("NUM_PROCESSORS=-100000")
    );
}

#[test]
fn exit_4_on_tile_failure() {
    let dir = scratch("exit4");
    let run = dir.join("run");
    copy_tree(&data().join("25T8B8B25T_hiseqx"), &run);
    let lane = run.join("Data/Intensities/BaseCalls/L001");
    // A filter file with version 2: Picard's FilterFileReader throws while
    // the tile is read, after every provider was made.
    let filter = lane.join("s_1_1102.filter");
    let mut bytes = fs::read(&filter).unwrap();
    bytes[4] = 2;
    fs::write(&filter, &bytes).unwrap();
    let b = run.join("Data/Intensities/BaseCalls");
    let inv = invocation(&b, &dir, &["L=1", "P=1"]);
    let Outcome::Failed(failed) = collect(&inv).unwrap() else {
        panic!("tile 1102 should fail");
    };
    assert_eq!(failed.len(), 1);
    assert_eq!(failed[0].0, 1102);
    assert!(
        failed[0]
            .1
            .to_string()
            .starts_with("Expected version is 3 but version found was 2")
    );
    let lines = failure_lines(&failed);
    assert_eq!(lines[0], (true, "Error processing tile 1102".to_owned()));
    assert_eq!(lines.last().unwrap(), &(true, ABANDONING.to_owned()));
    let status = status(&inv).unwrap();
    assert_eq!(status.code, 4);
    assert!(!dir.join("x.pffail_summary_metrics").exists());
    assert!(!dir.join("x.pffail_detailed_metrics").exists());
    assert!(run_tool(&inv).is_err());
    // A missing BCL cycle fails while the providers are made: exit 1.
    fs::remove_file(lane.join("C3.1/s_1_1101.bcl.gz")).unwrap();
    let inv = invocation(&b, &dir, &["L=1"]);
    assert!(collect(&inv).is_err());
}

#[test]
fn status_writes_both_files() {
    let dir = scratch("status");
    let inv = invocation(&basecalls("25T8B8B25T_hiseqx"), &dir, &["L=1", "P=1"]);
    let status = status(&inv).unwrap();
    assert_eq!(status.code, 0);
    let summary = fs::read_to_string(dir.join("x.pffail_summary_metrics")).unwrap();
    assert!(summary.contains("All\t120\t120\t1\t4\t0.033333\t116\t0.966667\t0\t0\t0\t0\n"));
    let detail = fs::read_to_string(dir.join("x.pffail_detailed_metrics")).unwrap();
    assert!(detail.contains("TILE\tX\tY\tNUM_N\tNUM_Q_GT_TWO\tCLASSIFICATION\n"));
    assert_eq!(detail.lines().filter(|l| l.starts_with("110")).count(), 120);
}
