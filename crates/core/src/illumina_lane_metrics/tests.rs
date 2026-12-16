//! `CollectIlluminaLaneMetrics` against the files Picard 3.5.0 wrote for
//! the committed run folders, plus bytes the tests write.

use std::fs;
use std::path::{Path, PathBuf};

use super::*;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "bammetrics-illumina-lane-{name}-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

/// A file's text as the tool writes it with no header lines, which is how
/// Picard's test wrote the expected files.
fn body<R: MetricRow>(rows: &[R]) -> String {
    let mut out = Vec::new();
    MetricsOutput::from_rows(rows, None)
        .write(Vec::new(), &mut out)
        .expect("write");
    String::from_utf8(out).expect("utf-8")
}

fn collect_in(
    run: &Path,
    rs: Option<&str>,
    stringency: Stringency,
) -> Result<(Vec<LaneRow>, Vec<PhasingRow>)> {
    let rs = match rs {
        Some(text) => ReadStructure::parse(text)?,
        None => read_structure_from_run_info(&run.join("RunInfo.xml"))?,
    };
    collect(run, &rs, stringency)
}

/// Run the tool through the registry into `out`, prefix `p`.
fn run_tool_in(out: &Path, args: &[String]) -> Result<ToolOutput> {
    let mut argv = vec![
        format!("OUTPUT_DIRECTORY={}", out.display()),
        "O=p".to_owned(),
    ];
    argv.extend(args.iter().cloned());
    let (inv, output) = TOOL.execute(&argv)?;
    registry::write_files(&inv, &output)?;
    Ok(output)
}

#[test]
fn lane_v2_fixture_bodies() {
    let d = data();
    let runs: [(PathBuf, Option<&str>, PathBuf, Option<PathBuf>); 5] = [
        (
            d.join("130321_SL-MAK_0035_FC000000000-A306B"),
            None,
            d.join("130321_SL-MAK_0035_FC000000000-A306B.illumina_lane_metrics"),
            None,
        ),
        (
            d.join("130401_SL-HAC_0022_BH07PBADXX"),
            None,
            d.join("130401_SL-HAC_0022_BH07PBADXX.illumina_lane_metrics"),
            None,
        ),
        (
            d.join("tileRuns/A7LE0"),
            Some("25T8B8B25T"),
            d.join("tileRuns/A7LE0/A7LE0.illumina_lane_metrics"),
            Some(d.join("tileRuns/A7LE0/A7LE0.illumina_phasing_metrics")),
        ),
        (
            d.join("tileRuns/H7BATADXX"),
            Some("76T8B76T"),
            d.join("tileRuns/H7BATADXX/H7BATADXX.illumina_lane_metrics"),
            Some(d.join("tileRuns/H7BATADXX/H7BATADXX.illumina_phasing_metrics")),
        ),
        (
            d.join("tileRuns/H7H7RADXX"),
            Some("101T8B8B101T"),
            d.join("tileRuns/H7H7RADXX/H7H7RADXX.illumina_lane_metrics"),
            Some(d.join("tileRuns/H7H7RADXX/H7H7RADXX.illumina_phasing_metrics")),
        ),
    ];
    for (run, rs, lane_file, phasing_file) in runs {
        let (lanes, phasing) = collect_in(&run, rs, Stringency::Strict)
            .unwrap_or_else(|e| panic!("{}: {e}", run.display()));
        assert_eq!(
            body(&lanes),
            fs::read_to_string(&lane_file).expect("expected lane file"),
            "{}",
            run.display()
        );
        if let Some(phasing_file) = phasing_file {
            assert_eq!(
                body(&phasing),
                fs::read_to_string(&phasing_file).expect("expected phasing file"),
                "{}",
                run.display()
            );
        }
    }
}

#[test]
fn lane_no_rows_headers_only() {
    let run = data().join("tileRuns/A67HY");
    let (lanes, phasing) = collect_in(&run, Some("8B8B"), Stringency::Strict).expect("A67HY");
    assert_eq!(
        body(&lanes),
        fs::read_to_string(run.join("A67HY.illumina_lane_metrics")).unwrap()
    );
    assert!(phasing.is_empty());
    assert_eq!(body(&phasing), "\n\n\n");
    assert_eq!(
        body(&phasing),
        fs::read_to_string(run.join("A67HY.illumina_phasing_metrics")).unwrap()
    );
}

#[test]
fn lane_missing_phasing_strict_text() {
    let run = data().join("missing_phasing");
    let error = collect_in(&run, None, Stringency::Strict)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains(
            "Don't have both phasing and prephasing values for FIRST read cycle 1.  Phasing \
             code was 200 and prephasing code was 201."
        ),
        "{error}"
    );
}

#[test]
fn lane_missing_phasing_silent_zeros() {
    let run = data().join("missing_phasing");
    for stringency in [Stringency::Silent, Stringency::Lenient] {
        let (lanes, phasing) = collect_in(&run, None, stringency).expect("missing_phasing");
        assert_eq!(
            body(&lanes),
            fs::read_to_string(run.join("missing_phasing.illumina_lane_metrics")).unwrap()
        );
        assert_eq!(
            body(&phasing),
            fs::read_to_string(run.join("missing_phasing.illumina_phasing_metrics")).unwrap()
        );
    }
}

/// `synthetic/lane_v3`: the rows Picard 3.5.0 wrote for it.
#[test]
fn lane_v3_synthetic() {
    let run = data().join("synthetic/lane_v3");
    let (lanes, phasing) = collect_in(&run, None, Stringency::Strict).expect("lane_v3");
    assert_eq!(
        body(&lanes),
        "\n## METRICS CLASS\tpicard.illumina.IlluminaLaneMetrics\nCLUSTER_DENSITY\tLANE\n\
         1.5\t1\n1.5\t2\n\n\n"
    );
    assert_eq!(
        body(&phasing),
        "\n## METRICS CLASS\tpicard.illumina.IlluminaPhasingMetrics\n\
         LANE\tTYPE_NAME\tPHASING_APPLIED\tPREPHASING_APPLIED\n\
         1\tFIRST\t0.00016\t-0.00988\n1\tSECOND\t0.00111\t0.00338\n\
         2\tFIRST\t0.00096\t-0.01334\n2\tSECOND\t0.00186\t-0.00368\n\n\n"
    );
}

/// Lanes 4 and 20 share a bin of a 16-slot `HashMap<Integer>`; their
/// `"lane:tile"` keys collide in a 64-slot one. The order is the one Picard
/// 3.5.0 printed for `tests/corpus/out/illumina/lanes_4_20` (the tier D
/// folder of `illumina_inputs.py`; skipped when it is not written).
#[test]
fn lane_hash_orders() {
    // groupingBy puts a new key first in its bin.
    assert_eq!(grouping_order(&[20, 4]).unwrap(), [1, 0]);
    assert_eq!(grouping_order(&[4, 20, 5]).unwrap(), [1, 0, 2]);
    assert_eq!(grouping_order(&[1, 2, 3]).unwrap(), [0, 1, 2]);
    let run =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/out/illumina/lanes_4_20");
    if !run.is_dir() {
        eprintln!("skipped: {} is absent", run.display());
        return;
    }
    let (lanes, phasing) = collect_in(&run, None, Stringency::Strict).expect("lanes_4_20");
    let order: Vec<i64> = lanes.iter().map(|r| r.lane).collect();
    assert_eq!(order, [4, 20]);
    assert_eq!(
        body(&phasing),
        "\n## METRICS CLASS\tpicard.illumina.IlluminaPhasingMetrics\n\
         LANE\tTYPE_NAME\tPHASING_APPLIED\tPREPHASING_APPLIED\n\
         4\tFIRST\t0.00265\t0.00033\n4\tSECOND\t0.0066\t-0.00114\n\
         20\tFIRST\t-0.00016\t0.01164\n20\tSECOND\t0.00476\t-0.00428\n\n\n"
    );
}

#[test]
fn lane_ext_no_dot() {
    let out = scratch("ext");
    let run = data().join("tileRuns/H7BATADXX");
    let output = run_tool_in(
        &out,
        &[
            format!("RUN_DIRECTORY={}", run.display()),
            "RS=76T8B76T".to_owned(),
            "EXT=txt".to_owned(),
        ],
    )
    .expect("the tool runs");
    assert!(output.main.is_none());
    let mut names: Vec<String> = fs::read_dir(&out)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(
        names,
        [
            "p.illumina_lane_metricstxt",
            "p.illumina_phasing_metricstxt"
        ]
    );
    let text = fs::read_to_string(out.join("p.illumina_lane_metricstxt")).unwrap();
    assert!(
        text.starts_with("## htsjdk.samtools.metrics.StringHeader\n"),
        "{text}"
    );
    assert!(
        text.ends_with(&fs::read_to_string(run.join("H7BATADXX.illumina_lane_metrics")).unwrap())
    );
    let _ = fs::remove_dir_all(&out);
}

/// A version 2 TileMetricsOut: per record lane, tile, code and value.
fn v2_file(path: &Path, records: &[(u16, u16, u16, f32)]) {
    let mut bytes = vec![2u8, 10];
    for &(lane, tile, code, value) in records {
        bytes.extend(lane.to_le_bytes());
        bytes.extend(tile.to_le_bytes());
        bytes.extend(code.to_le_bytes());
        bytes.extend(value.to_le_bytes());
    }
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, bytes).unwrap();
}

#[test]
fn lane_version_mismatch_text() {
    let run = scratch("mismatch");
    v2_file(
        &run.join("InterOp/C2.1/TileMetricsOut.bin"),
        &[(1, 1101, 100, 1.0), (1, 1101, 102, 2.0)],
    );
    // A version 3 file with no record, behind the version 2 one.
    let mut v3 = vec![3u8, 15];
    v3.extend(1.5f32.to_le_bytes());
    fs::create_dir_all(run.join("InterOp/C1.1")).unwrap();
    fs::write(run.join("InterOp/C1.1/TileMetricsOut.bin"), v3).unwrap();
    let rs = ReadStructure::parse("2T").unwrap();
    let error = collect(&run, &rs, Stringency::Strict)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Not all tile metrics files match expected version: 2"
    );
    let _ = fs::remove_dir_all(&run);
}

#[test]
fn lane_no_interop_text() {
    let run = scratch("no-interop");
    let rs = ReadStructure::parse("2T").unwrap();
    let error = collect(&run, &rs, Stringency::Strict)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        format!(
            "No InterOp file found in {}/InterOp or any of its cycle directories.\"",
            run.display()
        )
    );
    let _ = fs::remove_dir_all(&run);
}

#[test]
fn lane_missing_codes_text() {
    let run = scratch("codes");
    v2_file(
        &run.join("InterOp/TileMetricsOut.bin"),
        &[
            (1, 1101, 201, 1.0),
            (1, 1101, 200, 2.0),
            (1, 1101, 100, 3.0),
        ],
    );
    let rs = ReadStructure::parse("2T").unwrap();
    let error = collect(&run, &rs, Stringency::Strict)
        .unwrap_err()
        .to_string();
    assert_eq!(
        error,
        "Expected to find cluster and density record codes (102 and 100) in records read for \
         tile location 1:1101 (lane:tile), but found only [100, 200, 201]."
    );
    let _ = fs::remove_dir_all(&run);
}

#[test]
fn lane_three_template_reads_named() {
    let run = scratch("three");
    let mut records = vec![(1, 1101, 100, 3.0), (1, 1101, 102, 2.0)];
    for code in 200..206 {
        records.push((1, 1101, code, 0.1));
    }
    v2_file(&run.join("InterOp/TileMetricsOut.bin"), &records);
    let rs = ReadStructure::parse("1T1T1T").unwrap();
    let error = collect(&run, &rs, Stringency::Strict)
        .unwrap_err()
        .to_string();
    assert!(
        error.starts_with("bammetrics: tile 1:1101 has more than one SECOND"),
        "{error}"
    );
    let _ = fs::remove_dir_all(&run);
}

#[test]
fn linear_fit_float_arithmetic() {
    assert_eq!(linear_fit(&[1.0, 2.0], &[1.0, 3.0]).unwrap(), 2.0);
    assert_eq!(linear_fit(&[1.0, 1.0], &[1.0, 3.0]).unwrap(), 0.0);
    assert_eq!(
        linear_fit(&[1.0], &[1.0]).unwrap_err().to_string(),
        "Can not compute linear fit."
    );
    assert_eq!(
        linear_fit(&[1.0, 2.0, 3.0], &[1.0, 2.0])
            .unwrap_err()
            .to_string(),
        "Can not compute linear fit."
    );
    assert_eq!(ulp(1.0), f32::EPSILON);
    assert_eq!(ulp(0.0), f32::from_bits(1));
    assert_eq!(ulp(f32::MAX), 2f32.powi(104));
}

#[test]
fn lane_density_widens_each_tile() {
    let tile = |clusters: f32, density: f32| Tile {
        lane: 1,
        tile: 1,
        density,
        clusters,
        phasing: Vec::new(),
    };
    assert_eq!(lane_density(&[tile(10.0, 0.0)]), 0.0);
    let tiles = [tile(1.0, 3.0), tile(2.0, 3.0)];
    let area = f64::from(1.0f32 / 3.0) + f64::from(2.0f32 / 3.0);
    assert_eq!(lane_density(&tiles), 3.0 / area);
}
