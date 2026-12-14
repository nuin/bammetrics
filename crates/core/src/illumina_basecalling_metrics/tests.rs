//! `CollectIlluminaBasecallingMetrics` on the committed folders, against
//! the rows Picard 3.5.0 wrote for them (data spike runs c1, c3, c3c, c4).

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
    let dir = std::env::temp_dir().join(format!("bammetrics-cibm-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

fn run(basecalls: &Path, rest: &[&str]) -> Result<Vec<Row>> {
    let mut args = vec![format!("B={}", basecalls.display())];
    args.extend(rest.iter().map(|s| (*s).to_owned()));
    collect(&TOOL.parse(&args)?)
}

fn ok(basecalls: &Path, rest: &[&str]) -> Vec<Row> {
    run(basecalls, rest).expect("runs")
}

/// A row as Picard prints it, cells joined by tabs.
fn line(row: &Row) -> String {
    row.values()
        .iter()
        .map(Value::picard_text)
        .collect::<Vec<_>>()
        .join("\t")
}

fn c1_folder() -> PathBuf {
    basecalls("CollectIlluminaBasecallingMetrics/25T8B25T")
}

fn c1_input() -> String {
    format!("INPUT={}", c1_folder().join("barcodeData.1").display())
}

#[test]
fn cibm_reads_no_bcl() {
    // 125T125T holds filter and clocs only: Picard's c3 and c3c rows.
    let folder = basecalls("125T125T");
    let lane1 = ok(&folder, &["L=1", "RS=125T125T"]);
    assert_eq!(
        lane1.iter().map(line).collect::<Vec<_>>(),
        ["1\t\t\t500000\t465750\t4000\t3726\t2000\t1863\t2000\t0\t93.15\t0\t1863\t0"]
    );
    let lane2 = ok(&folder, &["L=2", "RS=125T125T"]);
    assert_eq!(lane2.len(), 1);
    assert_eq!(
        (lane2[0].total_clusters, lane2[0].pf_clusters),
        (2000, 1808)
    );
    assert_eq!(lane2[0].lane, "2");
}

#[test]
fn cibm_c1_rows() {
    let rows = ok(&c1_folder(), &["L=1", "RS=25T8B25T", &c1_input()]);
    let lines: Vec<String> = rows.iter().map(line).collect();
    assert_eq!(lines.len(), 35);
    for expected in [
        "1\tAACAATGG\ttagged_117\t100\t100\t4\t4\t2\t2\t2\t0\t100\t0\t2\t0",
        "1\tAACGCATT\ttagged_741\t150\t100\t6\t4\t3\t2\t3\t0\t66.67\t0\t2\t0",
        "1\tACAGGTAT\ttagged_375\t50\t50\t2\t2\t1\t1\t1\t0\t100\t0\t1\t0",
        "1\tACTAAGAC\ttagged_630\t100\t50\t4\t2\t2\t1\t2\t0\t50\t0\t1\t0",
        "1\tAGCATGGA\ttagged_908\t50\t50\t2\t2\t1\t1\t1\t0\t100\t0\t1\t0",
        "1\tAGGTAAGG\t\t50\t0\t2\t0\t1\t0\t1\t0\t0\t0\t0\t0",
        "1\tNNNNNNNN\t\t350\t50\t14\t2\t7\t1\t7\t0\t14.29\t0\t1\t0",
    ] {
        assert!(
            lines.contains(&expected.to_owned()),
            "{expected}\n{lines:#?}"
        );
    }
    assert_eq!(
        lines.last().unwrap(),
        "1\t\t\t3000\t2500\t120\t100\t60\t50\t60\t0\t83.33\t0\t50\t0"
    );
    // BARCODES_DIR holds the same tile file (data spike c2).
    let dir = format!(
        "BCD={}",
        data()
            .join("CollectIlluminaBasecallingMetrics/25T8B25T/barcodes_dir")
            .display()
    );
    let again = ok(&c1_folder(), &["L=1", "RS=25T8B25T", &c1_input(), &dir]);
    assert_eq!(again, rows);
}

#[test]
fn cibm_unmatched_key_length() {
    // 8B8B: the first column's 8 bases, not 16 (data spike c4).
    let cbcl = basecalls("151T8B8B151T_cbcl");
    let input = format!("INPUT={}", cbcl.join("barcodeData.1").display());
    let rows = ok(&cbcl, &["L=1", "RS=151T8B8B151T", &input]);
    let unmatched = rows
        .iter()
        .find(|r| r.barcode.as_deref() == Some("NNNNNNNN"))
        .expect("an NNNNNNNN row");
    assert_eq!(
        line(unmatched),
        "1\tNNNNNNNN\t\t13892\t13892\t92\t92\t46\t46\t23\t1\t100\t0\t23\t1"
    );
    assert_eq!(
        line(rows.last().unwrap()),
        "1\t\t\t15100\t15100\t100\t100\t50\t50\t25\t0\t100\t0\t25\t0"
    );
    // An empty first cell reads as the text null: four N.
    let dir = scratch("null");
    let list = dir.join("list.txt");
    fs::write(
        &list,
        "barcode_name\tbarcode_sequence_1\nfirst\t\nsecond\tAACAATGG\n",
    )
    .unwrap();
    let input = format!("INPUT={}", list.display());
    let rows = ok(&c1_folder(), &["L=1", "RS=25T8B25T", &input]);
    let keys: Vec<Option<&str>> = rows.iter().map(|r| r.barcode.as_deref()).collect();
    assert!(keys.contains(&Some("NNNN")), "{keys:?}");
    assert!(keys.contains(&Some("null")), "{keys:?}");
    let null = rows
        .iter()
        .find(|r| r.barcode.as_deref() == Some("null"))
        .unwrap();
    assert_eq!(
        (null.name.as_deref(), null.total_clusters),
        (Some("first"), 0)
    );
    let _ = fs::remove_dir_all(dir);
}

#[test]
fn cibm_tree_map_order() {
    let dir = scratch("order");
    let list = dir.join("list.txt");
    fs::write(
        &list,
        "barcode_name\tbarcode_sequence_1\nlow\taacaatgg\nup\tTTTTTTTT\nmid\tAACAATGG\n",
    )
    .unwrap();
    let input = format!("INPUT={}", list.display());
    let rows = ok(&c1_folder(), &["L=1", "RS=25T8B25T", &input]);
    let keys: Vec<&str> = rows.iter().filter_map(|r| r.barcode.as_deref()).collect();
    let mut sorted = keys.clone();
    sorted.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    assert_eq!(keys, sorted);
    assert_eq!(keys.last(), Some(&"aacaatgg"));
    assert_eq!(keys[0], "AACAATGG");
    assert!(keys.contains(&"TTTTTTTT"));
    let _ = fs::remove_dir_all(dir);
}

#[test]
fn cibm_lane_row_rule() {
    // No INPUT: every cluster under "", one row, no lane row.
    let alone = ok(&c1_folder(), &["L=1", "RS=25T8B25T"]);
    assert_eq!(alone.len(), 1);
    assert_eq!(alone[0].barcode.as_deref(), Some(""));
    assert_eq!(
        line(&alone[0]),
        "1\t\t\t3000\t2500\t120\t100\t60\t50\t60\t0\t83.33\t0\t50\t0"
    );
    // With INPUT the lane row comes last, barcode and name null.
    let listed = ok(&c1_folder(), &["L=1", "RS=25T8B25T", &c1_input()]);
    let last = listed.last().unwrap();
    assert_eq!((last.barcode.as_ref(), last.name.as_ref()), (None, None));
    // An INPUT whose rows hold no barcode (no B read): the "" row only.
    let empty = ok(&c1_folder(), &["L=1", "RS=50T", &c1_input()]);
    assert_eq!(empty.len(), 1);
    assert_eq!(empty[0].barcode.as_deref(), Some(""));
    assert_eq!((empty[0].total_reads, empty[0].total_bases), (60, 3000));
}

#[test]
fn cibm_round_and_format() {
    let rs = ReadStructure::parse("10T").unwrap();
    let row = |tiles: &[(i32, u32, u32)]| {
        let mut counts = Counts::default();
        for &(tile, clusters, pf) in tiles {
            for i in 0..clusters {
                counts.add_cluster(tile, i < pf);
            }
        }
        counts.row(1, Some("A"), &rs).unwrap()
    };
    // 1 of 1, 1 of 3: 66.67 and 47.14; 2 and 3 clusters: Math.round(2.5) is 3.
    let a = row(&[(1101, 1, 1), (1102, 3, 1)]);
    assert_eq!(
        (
            a.mean_pct_pf_clusters_per_tile,
            a.sd_pct_pf_clusters_per_tile
        ),
        (66.67, 47.14)
    );
    let b = row(&[(1101, 2, 2), (1102, 3, 1)]);
    assert_eq!(b.mean_clusters_per_tile, 3.0);
    let c = row(&[(1101, 2, 2), (1102, 2, 1)]);
    assert_eq!(
        (
            c.mean_pct_pf_clusters_per_tile,
            c.sd_pct_pf_clusters_per_tile
        ),
        (75.0, 35.36)
    );
    let d = row(&[(1101, 6, 5), (1102, 6, 5), (1103, 6, 5)]);
    assert_eq!(d.mean_pct_pf_clusters_per_tile, 83.33);
    let e = row(&[(1101, 7, 1)]);
    assert_eq!(e.mean_pct_pf_clusters_per_tile, 14.29);
    // No cluster: every mean and SD 0.
    let empty = Counts::default().row(1, Some("A"), &rs).unwrap();
    assert_eq!(line(&empty), "1\tA\t\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0");
}

#[test]
fn cibm_template_counts() {
    let counts = |text: &str| template_counts(&ReadStructure::parse(text).unwrap());
    assert_eq!(counts("25T8B25T"), (2, 50));
    assert_eq!(counts("36T10B10B"), (1, 36));
    assert_eq!(counts("8B4M8S"), (0, 0));
}

#[test]
fn cibm_cbcl_all_pf() {
    // Without INPUT a CBCL lane still reads the barcode files beside it,
    // so matched barcodes get rows and "" holds the rest: no lane row.
    let cbcl = basecalls("151T8B8B151T_cbcl");
    let rows = ok(&cbcl, &["L=1", "RS=151T8B8B151T"]);
    assert!(rows.iter().all(|r| r.total_clusters == r.pf_clusters));
    assert!(rows.iter().all(|r| r.barcode.is_some()));
    assert_eq!(rows.iter().map(|r| r.total_clusters).sum::<i64>(), 50);
}

#[test]
fn cibm_missing_barcode_name_text() {
    let params = data().join("barcode_params/25T8B8B25T.library.params");
    let input = format!("INPUT={}", params.display());
    let err = run(&basecalls("25T8B8B25T"), &["L=1", "RS=25T8B8B25T", &input])
        .expect_err("no barcode_name column")
        .to_string();
    assert_eq!(
        err,
        format!(
            "bammetrics: NoSuchElementException: column barcode_name in {}",
            absolute(&params)
        )
    );
}

#[test]
fn cibm_no_barcodes_format_text() {
    let err = run(&basecalls("125T125T"), &["L=1", "RS=25T8B25T", &c1_input()])
        .expect_err("no barcode files")
        .to_string();
    assert_eq!(
        err,
        "Could not find a format with available files for the following data types: Barcodes"
    );
}

#[test]
fn cibm_default_output_name() {
    assert_eq!(
        default_output(Path::new("run/BaseCalls"), 1),
        Path::new("run/BaseCalls/LANE1_basecalling_metrics")
    );
    let args = |list: &[&str]| list.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>();
    assert_eq!(
        with_default_output(&args(&["B=run/BaseCalls", "L=001", "RS=8B"])).unwrap(),
        args(&[
            "B=run/BaseCalls",
            "L=001",
            "RS=8B",
            "OUTPUT=run/BaseCalls/LANE1_basecalling_metrics"
        ])
    );
    let given = args(&["B=run/BaseCalls", "L=1", "RS=8B", "O=m.txt"]);
    assert_eq!(with_default_output(&given).unwrap(), given);
    let bad = args(&["B=run/BaseCalls", "L=x", "RS=8B"]);
    assert_eq!(with_default_output(&bad).unwrap(), bad);
}

#[test]
fn cibm_key_caps() {
    let dir = scratch("caps");
    let folder = c1_folder();
    let attempt = |text: &str| {
        let list = dir.join("list.txt");
        fs::write(&list, text).unwrap();
        let input = format!("INPUT={}", list.display());
        run(&folder, &["L=1", "RS=25T8B25T", &input])
            .expect_err("refused")
            .to_string()
    };
    let mut many = String::from("barcode_name\tbarcode_sequence_1\n");
    for i in 0..=MAX_KEYS {
        many.push_str(&format!("n\tK{i:07}\n"));
    }
    assert!(attempt(&many).contains("more than 100000 barcodes"));
    let long = format!(
        "barcode_name\tbarcode_sequence_1\nn\t{}\n",
        "A".repeat(MAX_KEY_BYTES + 1)
    );
    assert!(attempt(&long).contains("more than 4096"));
    let accented = "barcode_name\tbarcode_sequence_1\nn\tCAACTCT\u{c9}\n";
    assert!(attempt(accented).contains("is not ASCII text"));
    let _ = fs::remove_dir_all(dir);
}
