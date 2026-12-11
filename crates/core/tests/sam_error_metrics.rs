//! `CollectSamErrorMetrics` walk totals on the foundation corpus against
//! Picard 3.5.0's probe runs `w32`, `w32_vcf` and `w32_prob` (ALL only).
//! Skipped without `tests/corpus/out/foundation`.

use std::path::{Path, PathBuf};

use bammetrics_core::pass::Limits;
use bammetrics_core::sam_error_metrics::calculators::{ErrorType, Metric};
use bammetrics_core::sam_error_metrics::walk::{ErrorSink, Total};
use bammetrics_core::sam_error_metrics::{Settings, run_on};

fn foundation() -> Option<PathBuf> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/out/foundation");
    dir.join("corpus.bam").exists().then_some(dir)
}

fn totals() -> Vec<Total> {
    [
        ErrorType::Error,
        ErrorType::OverlappingError,
        ErrorType::IndelError,
    ]
    .into_iter()
    .map(|t| Total {
        calculator: t.calculator(),
    })
    .collect()
}

fn walk(dir: &Path, settings: Settings) -> ErrorSink<Total> {
    let settings = Settings {
        reference: dir.join("ref.fa"),
        ..settings
    };
    run_on(
        &dir.join("corpus.bam"),
        2,
        Limits::default(),
        &settings,
        totals(),
    )
    .expect("walk")
}

fn metrics(sink: &ErrorSink<Total>) -> Vec<Metric> {
    sink.aggregations
        .iter()
        .map(|a| a.calculator.metric(30))
        .collect()
}

#[test]
fn foundation_totals_equal_picard() {
    let Some(dir) = foundation() else {
        eprintln!("skipped: no tests/corpus/out/foundation");
        return;
    };
    let sink = walk(&dir, Settings::default());
    let m = metrics(&sink);
    assert_eq!(
        m[0],
        Metric::Error {
            error_bases: 8279,
            q_score: 20,
            total_bases: 825_568
        }
    );
    assert_eq!(
        m[1],
        Metric::Overlapping {
            overlapping: 10311,
            reference_only: 0,
            reference_only_q: 70,
            reference_and_mate: 116,
            reference_and_mate_q: 19,
            three_way: 0,
            three_way_q: 70,
            total_bases: 825_568
        }
    );
    assert_eq!(
        m[2],
        Metric::Indel {
            insertions: 829,
            inserted_bases: 1673,
            insertions_q: 30,
            deletions: 841,
            deleted_bases: 1692,
            deletions_q: 30,
            error_bases: 3365,
            q_score: 0,
            total_bases: 825_568
        }
    );
    assert_eq!(sink.total_loci, 102_191);
}

#[test]
fn foundation_with_the_probe_sites() {
    let Some(dir) = foundation() else {
        eprintln!("skipped: no tests/corpus/out/foundation");
        return;
    };
    let scratch =
        std::env::temp_dir().join(format!("bammetrics-sam-error-sites-{}", std::process::id()));
    std::fs::create_dir_all(&scratch).expect("scratch");
    let vcf = scratch.join("sites.vcf");
    std::fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description=\"low\">\n\
         ##contig=<ID=chr1,length=60000>\n##contig=<ID=chr2,length=40000>\n\
         ##contig=<ID=chrM,length=12000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t1000\t.\tA\tG\t50\tPASS\t.\n\
         chr1\t1001\t.\tC\tT\t50\t.\t.\n\
         chr1\t1002\t.\tG\tA\t50\tLowQual\t.\n\
         chr1\t1477\t.\tC\tT\t50\tPASS\t.\n\
         chr1\t2000\t.\tAAGT\tA\t50\tPASS\t.\n\
         chr1\t4846\t.\tA\t.\t50\tPASS\t.\n\
         chr2\t900\t.\tG\tT\t50\tPASS\t.\n",
    )
    .expect("VCF");
    std::fs::write(scratch.join("sites.vcf.idx"), b"").expect("index");
    for query in [false, true] {
        let sink = walk(
            &dir,
            Settings {
                vcf: Some(vcf.clone()),
                interval_iterator: query,
                ..Settings::default()
            },
        );
        assert_eq!((sink.total_loci, sink.skipped_loci), (102_191, 9));
        let m = metrics(&sink);
        assert_eq!(m[0].total_bases(), 825_491);
        match &m[1] {
            Metric::Overlapping { overlapping, .. } => assert_eq!(*overlapping, 10307),
            other => panic!("{other:?}"),
        }
        match &m[2] {
            Metric::Indel {
                deletions,
                deleted_bases,
                ..
            } => assert_eq!((*deletions, *deleted_bases), (842, 1695)),
            other => panic!("{other:?}"),
        }
    }
    let _ = std::fs::remove_dir_all(&scratch);
}

#[test]
fn foundation_probability_and_max_loci() {
    let Some(dir) = foundation() else {
        eprintln!("skipped: no tests/corpus/out/foundation");
        return;
    };
    let sink = walk(
        &dir,
        Settings {
            probability: 0.5,
            max_loci: 3000,
            ..Settings::default()
        },
    );
    assert_eq!(sink.processed_loci, 3000);
    let m = metrics(&sink);
    assert_eq!(
        m[0],
        Metric::Error {
            error_bases: 222,
            q_score: 20,
            total_bases: 23401
        }
    );
    match &m[2] {
        Metric::Indel {
            insertions,
            inserted_bases,
            deletions,
            deleted_bases,
            deletions_q,
            ..
        } => assert_eq!(
            (
                *insertions,
                *inserted_bases,
                *deletions,
                *deleted_bases,
                *deletions_q
            ),
            (26, 53, 42, 96, 27)
        ),
        other => panic!("{other:?}"),
    }
}

/// The 18 directives of wave W32 and the rows each file holds on the
/// foundation corpus: probe `w32` for 16, this run for the two
/// `READ_ORDINALITY:CYCLE` files Picard was not asked for there.
const W32_FILES: [(&str, &str, usize); 18] = [
    ("ERROR", "error_by_all", 1),
    ("ERROR:READ_ORDINALITY", "error_by_read_ordinality", 2),
    ("ERROR:CYCLE", "error_by_cycle", 100),
    ("ERROR:BASE_QUALITY", "error_by_base_quality", 17),
    ("ERROR:REFERENCE_BASE", "error_by_ref_base", 4),
    (
        "ERROR:READ_ORDINALITY:CYCLE",
        "error_by_read_ordinality_and_cycle",
        200,
    ),
    ("OVERLAPPING_ERROR", "overlapping_error_by_all", 1),
    (
        "OVERLAPPING_ERROR:READ_ORDINALITY",
        "overlapping_error_by_read_ordinality",
        2,
    ),
    ("OVERLAPPING_ERROR:CYCLE", "overlapping_error_by_cycle", 100),
    (
        "OVERLAPPING_ERROR:BASE_QUALITY",
        "overlapping_error_by_base_quality",
        30,
    ),
    (
        "OVERLAPPING_ERROR:REFERENCE_BASE",
        "overlapping_error_by_ref_base",
        4,
    ),
    (
        "OVERLAPPING_ERROR:READ_ORDINALITY:CYCLE",
        "overlapping_error_by_read_ordinality_and_cycle",
        200,
    ),
    ("INDEL_ERROR", "indel_error_by_all", 1),
    (
        "INDEL_ERROR:READ_ORDINALITY",
        "indel_error_by_read_ordinality",
        2,
    ),
    ("INDEL_ERROR:CYCLE", "indel_error_by_cycle", 100),
    (
        "INDEL_ERROR:BASE_QUALITY",
        "indel_error_by_base_quality",
        30,
    ),
    ("INDEL_ERROR:REFERENCE_BASE", "indel_error_by_ref_base", 4),
    (
        "INDEL_ERROR:READ_ORDINALITY:CYCLE",
        "indel_error_by_read_ordinality_and_cycle",
        200,
    ),
];

#[test]
fn foundation_writes_the_eighteen_files() {
    let Some(dir) = foundation() else {
        eprintln!("skipped: no tests/corpus/out/foundation");
        return;
    };
    let scratch =
        std::env::temp_dir().join(format!("bammetrics-sam-error-files-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&scratch);
    std::fs::create_dir_all(&scratch).expect("scratch");
    let mut args = vec![
        format!("I={}", dir.join("corpus.bam").display()),
        format!("R={}", dir.join("ref.fa").display()),
        format!("O={}", scratch.join("x").display()),
        "ERROR_METRICS=null".to_owned(),
    ];
    args.extend(
        W32_FILES
            .iter()
            .map(|(d, _, _)| format!("ERROR_METRICS={d}")),
    );
    let code = bammetrics_core::sam_error_metrics::TOOL
        .run_cli(&args)
        .expect("run");
    assert_eq!(code, 0);
    for (_, suffix, rows) in W32_FILES {
        let text = std::fs::read_to_string(scratch.join(format!("x.{suffix}"))).expect(suffix);
        let lines: Vec<&str> = text.lines().collect();
        // Four header lines, an empty line, the class and column lines,
        // the rows, two empty lines.
        assert_eq!(lines.len(), 9 + rows, "{suffix}");
        assert!(lines[5].starts_with("## METRICS CLASS\tpicard.sam.SamErrorMetric."));
    }
    let all = std::fs::read_to_string(scratch.join("x.error_by_all")).expect("all");
    assert!(all.contains("\n8279\t20\tall\t825568\n"), "{all}");
    let bases = std::fs::read_to_string(scratch.join("x.error_by_ref_base")).expect("ref");
    let covariates: Vec<&str> = bases
        .lines()
        .skip(7)
        .filter_map(|l| l.split('\t').nth(2))
        .collect();
    assert_eq!(covariates, ["A", "C", "G", "T"]);
    let _ = std::fs::remove_dir_all(&scratch);
}
