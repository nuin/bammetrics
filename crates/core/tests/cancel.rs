//! The cancel flag stops a pass and a chain (docs/embedding.md).

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::Ordering;

use bammetrics_core::Error;
use bammetrics_core::cancel::{self, Flag};
use bammetrics_core::pass::{self, Limits, Progress};
use bammetrics_core::registry;
use bammetrics_core::stage::{ChainPlan, FileSource, Step, WriteOptions, run_chain};
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bammetrics-cancel-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir(&dir).expect("scratch dir");
    dir
}

/// `many_libraries.bam` (3,000 records) four times over: more than one
/// batch of the pass.
fn repeated_bam(dir: &Path) -> PathBuf {
    let mut reader = bam::io::reader::Builder
        .build_from_path(data("many_libraries.bam"))
        .expect("fixture");
    let header: sam::Header = reader.read_header().expect("header");
    let records: Vec<bam::Record> = reader.records().map(|r| r.expect("record")).collect();
    let path = dir.join("repeated.bam");
    let mut writer = bam::io::writer::Builder
        .build_from_path(&path)
        .expect("writer");
    writer.write_header(&header).expect("header written");
    for _ in 0..4 {
        for record in &records {
            writer
                .write_alignment_record(&header, record)
                .expect("record written");
        }
    }
    writer.try_finish().expect("finished");
    path
}

#[test]
fn run_isolated_stops() {
    let dir = scratch("isolated");
    let bam = repeated_bam(&dir);
    let tool = registry::find("CollectQualityYieldMetrics").expect("registered");
    let inv = tool
        .parse(&[format!("I={}", bam.display())])
        .expect("arguments");
    let flag: Flag = Arc::default();
    let _scope = cancel::enter(Some(Arc::clone(&flag)));
    let mut seen = 0;
    let mut on_progress = |p: Progress| {
        seen = p.records;
        flag.store(true, Ordering::Relaxed);
    };
    let result = pass::run_isolated(
        &bam,
        None,
        2,
        Limits::default(),
        Some(&mut on_progress),
        |h| vec![(tool.collector.expect("one pass"))(&inv, h)],
    );
    assert!(
        matches!(result, Err(Error::Cancelled)),
        "{:?}",
        result.err()
    );
    assert_eq!(seen, 4096);
    std::fs::remove_dir_all(&dir).expect("cleanup");
}

#[test]
fn run_chain_stops_in_segment_two() {
    let dir = scratch("chain");
    let source = data("markdup.bam");
    let markdup = registry::find("MarkDuplicates").expect("registered");
    let insert = registry::find("CollectInsertSizeMetrics").expect("registered");
    let input = format!("I={}", source.display());
    let plan = ChainPlan {
        source: Box::new(FileSource::new(&source, None)),
        steps: vec![
            Step::tool_stage(
                markdup,
                markdup
                    .parse(std::slice::from_ref(&input))
                    .expect("arguments"),
            )
            .expect("a stage"),
            Step::tool_tap(insert, insert.parse(&[input]).expect("arguments"))
                .expect("options")
                .expect("a tap"),
            Step::write(WriteOptions::new(&dir.join("out.bam")), 2),
        ],
        threads: 2,
        tmp_dir: Some(dir.clone()),
        lower: true,
    };
    let flag: Flag = Arc::default();
    let _scope = cancel::enter(Some(Arc::clone(&flag)));
    // Segment one reads the 36 records and reports twice (the batch, the
    // end); the flag is set before segment two reads.
    let mut reports = 0;
    let mut on_progress = |_: Progress| {
        reports += 1;
        if reports == 2 {
            flag.store(true, Ordering::Relaxed);
        }
    };
    let result = run_chain(plan, Some(&mut on_progress));
    assert!(
        matches!(result, Err(Error::Cancelled)),
        "{:?}",
        result.map(|r| r.len())
    );
    assert_eq!(reports, 2, "segment two read no batch");
    let left: Vec<_> = std::fs::read_dir(&dir)
        .expect("dir")
        .map(|e| e.expect("entry").file_name())
        .collect();
    assert!(left.is_empty(), "{left:?}");
    std::fs::remove_dir_all(&dir).expect("cleanup");
}
