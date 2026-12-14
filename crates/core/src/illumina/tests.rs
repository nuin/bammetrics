//! Unit tests of the run-folder readers: Picard's reader test data under
//! `tests/data/illumina`, the synthetic folders of `run_folder.py` with the
//! numbers Picard 3.5.0 printed for them, bytes the tests write, and one
//! forged header per cap.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

use super::bcl::{BclTile, decode_byte};
use super::cbcl::{CbclInputs, CbclTileData, cycle_lane_surface, read_cbcl_header, sort_cbcls};
use super::eamss::eamss_in_place;
use super::file_util::{DataType, Format, LaneFiles, cbcl_files, long_lane_str, read_tile_index};
use super::filter::read_filter;
use super::locs::{Position, read_clocs, read_locs, read_pos_txt, read_positions};
use super::read_structure::{Kind, ReadStructure, int_values_to_string};
use super::run_info::read_structure_from_run_info;
use super::tile_metrics::{
    Version, expected_tiles, find_tile_metrics_files, group_by_location, lanes, latest_records,
    read_empirical_phasing, read_tile_metrics,
};
use super::tile_order::{sort_tiles, tile_number_compare};
use super::*;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

/// Picard's fetched test data, when this machine holds it.
fn cache() -> Option<PathBuf> {
    let home = std::env::var_os("HOME")?;
    let dir = Path::new(&home).join(".cache/bammetrics/picard-testdata/testdata/picard/illumina");
    if dir.is_dir() {
        Some(dir)
    } else {
        eprintln!("skipped: {} is absent", dir.display());
        None
    }
}

fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("bammetrics-illumina-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

fn write(path: &Path, bytes: &[u8]) {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).expect("parent");
    }
    fs::write(path, bytes).expect("write");
}

/// A sparse file of `len` bytes.
fn sparse(path: &Path, len: u64) {
    fs::File::create(path)
        .expect("create")
        .set_len(len)
        .expect("set_len");
}

fn message<T>(result: crate::error::Result<T>) -> String {
    match result {
        Ok(_) => panic!("an error was expected"),
        Err(error) => error.to_string(),
    }
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    let mut writer = noodles::bgzf::io::Writer::new(Vec::new());
    writer.write_all(bytes).expect("deflate");
    writer.finish().expect("finish")
}

fn le32(v: u32) -> [u8; 4] {
    v.to_le_bytes()
}

// ---------------------------------------------------------------- read structure

#[test]
fn read_structure_texts() {
    let rs = ReadStructure::parse("25T8B8M3S25T").expect("parses");
    assert_eq!(rs.total_cycles(), 69);
    assert_eq!(rs.to_string(), "25T8B8M3S25T");
    assert_eq!(rs.output_lengths(), vec![25, 8, 8, 25]);
    let cycles = rs.output_cycles();
    assert_eq!(cycles.len(), 66);
    assert_eq!(cycles[40], 41);
    assert_eq!(cycles[41], 45);
    assert_eq!(
        ReadStructure::parse("1S1T").unwrap().output_cycles(),
        vec![2]
    );
    assert_eq!(int_values_to_string(&[1, 2, 3]), "1, 2, 3");
    assert!(message(ReadStructure::parse("25X")).starts_with(
        "25X cannot be parsed as a ReadStructure! Read structure must be formatted as follows: <number of bases><type>"
    ));
    assert!(message(ReadStructure::parse("")).contains("cannot be parsed as a ReadStructure!"));
    assert!(message(ReadStructure::parse("T")).contains("cannot be parsed"));
    assert!(message(ReadStructure::parse("２T")).contains("cannot be parsed"));
    assert_eq!(
        message(ReadStructure::parse("25T0B")),
        "ReadStructure only supports ReadDescriptor lengths > 0, found(0)"
    );
    assert_eq!(
        message(ReadStructure::parse("99999999999T")),
        "For input string: \"99999999999\""
    );
    assert_eq!(
        message(ReadStructure::from_descriptors(Vec::new())),
        "ReadStructure does not support 0 length clusters!"
    );
    let skips = ReadStructure::parse("10S").unwrap();
    assert_eq!(
        message(skips.check_output()),
        "ReadStructure does not support 0 length clusters!"
    );
}

#[test]
fn cap_read_structure_descriptors() {
    let text = "1T".repeat(MAX_DESCRIPTORS + 1);
    assert!(message(ReadStructure::parse(&text)).contains("more than 1000"));
    assert!(ReadStructure::parse(&"1T".repeat(MAX_DESCRIPTORS)).is_ok());
}

#[test]
fn cap_read_structure_cycles() {
    assert!(ReadStructure::parse("100000T").is_ok());
    assert!(message(ReadStructure::parse("50000T50001T")).contains("more than 100000 cycles"));
    // Java would overflow the int sum; the cap fails first.
    assert!(message(ReadStructure::parse("2147483647T2T")).starts_with("bammetrics: "));
}

// ---------------------------------------------------------------- RunInfo.xml

fn run_info(dir: &Path, text: &str) -> PathBuf {
    let path = dir.join("RunInfo.xml");
    write(&path, text.as_bytes());
    path
}

#[test]
fn run_info_fixtures() {
    let committed = [
        ("130321_SL-MAK_0035_FC000000000-A306B", "101T8B101T"),
        ("130401_SL-HAC_0022_BH07PBADXX", "101T8B101T"),
        ("missing_phasing", "151T8B8B151T"),
        ("tileRuns/A67HY", "8B8B"),
        ("tileRuns/A7LE0", "25T8B8B25T"),
        ("tileRuns/H7BATADXX", "76T8B76T"),
        ("tileRuns/H7H7RADXX", "101T8B8B101T"),
        ("synthetic/lane_v3", "6T4B6T"),
    ];
    for (dir, expected) in committed {
        let rs = read_structure_from_run_info(&data().join(dir).join("RunInfo.xml"))
            .unwrap_or_else(|e| panic!("{dir}: {e}"));
        assert_eq!(rs.to_string(), expected, "{dir}");
    }
    let Some(cache) = cache() else { return };
    let lanes = cache.join("IlluminaLaneMetricsCollectorTest");
    let cached = [
        ("130318_SL-HBB_0226_BFCC1WYMACXX", "101T8B101T"),
        ("tileRuns/NovaSeq", "151T8B8B151T"),
        ("tileRuns/C2MFAACXX", "95T101T"),
    ];
    for (dir, expected) in cached {
        let rs = read_structure_from_run_info(&lanes.join(dir).join("RunInfo.xml")).unwrap();
        assert_eq!(rs.to_string(), expected, "{dir}");
    }
}

#[test]
fn run_info_out_of_order() {
    let dir = scratch("runinfo-order");
    let path = run_info(
        &dir,
        r#"<RunInfo><Reads><Read Number="2" NumCycles="5" IsIndexedRead="N"/></Reads></RunInfo>"#,
    );
    assert_eq!(
        message(read_structure_from_run_info(&path)),
        "Read number in RunInfo.xml was out of order: 1 != 2"
    );
    let path = run_info(
        &dir,
        r#"<RunInfo><Read Number="1" IsIndexedRead="N"/></RunInfo>"#,
    );
    assert_eq!(
        message(read_structure_from_run_info(&path)),
        "Cannot invoke \"org.w3c.dom.Node.getNodeValue()\" because the return value of \"org.w3c.dom.NamedNodeMap.getNamedItem(String)\" is null"
    );
    let path = run_info(&dir, "<RunInfo><Reads></Reads></RunInfo>");
    assert_eq!(
        message(read_structure_from_run_info(&path)),
        "ReadStructure does not support 0 length clusters!"
    );
    let path = run_info(
        &dir,
        "<RunInfo><Read Number=\"1\" NumCycles=\"\t76\" IsIndexedRead=\"N\"/></RunInfo>",
    );
    assert_eq!(
        message(read_structure_from_run_info(&path)),
        "For input string: \" 76\""
    );
    let missing = dir.join("none").join("RunInfo.xml");
    assert!(
        message(read_structure_from_run_info(&missing))
            .starts_with("Cannot read non-existent file: file://")
    );
}

#[test]
fn run_info_doctype_refused() {
    let dir = scratch("runinfo-doctype");
    let path = run_info(
        &dir,
        "<?xml version=\"1.0\"?>\n<!DOCTYPE RunInfo SYSTEM \"http://example.org/x.dtd\">\n<RunInfo/>",
    );
    let text = message(read_structure_from_run_info(&path));
    assert!(text.starts_with("bammetrics: "), "{text}");
    assert!(
        text.contains("line 2: a DOCTYPE declaration is not supported"),
        "{text}"
    );
    let path = run_info(&dir, "<RunInfo>\n<Reads>\n</RunInfo>");
    let text = message(read_structure_from_run_info(&path));
    assert!(text.contains("line 3: </RunInfo> closes <Reads>"), "{text}");
    let path = run_info(&dir, "<RunInfo><Read Number=\"1\" Number=\"1\"/></RunInfo>");
    assert!(message(read_structure_from_run_info(&path)).contains("given twice"));
}

#[test]
fn run_info_entities_and_crlf() {
    let dir = scratch("runinfo-entities");
    let text = "\u{feff}<?xml version=\"1.0\" encoding=\"utf-8\"?>\r\n<!-- a comment -->\r\n<RunInfo xmlns:xsd=\"x\">\r\n<Run><![CDATA[<Read Number=\"9\"/>]]><?pi x?>\r\n  <Read Number='&#49;' NumCycles=\"&#x31;0\" IsIndexedRead=\"y\" />\r\n  <x:Read Number=\"7\"/>\r\n  <Read\r\n Number=\"2\" NumCycles=\"4\" IsIndexedRead=\"&quot;N&quot;\"></Read>\r\n</Run></RunInfo>\r\n";
    let rs = read_structure_from_run_info(&run_info(&dir, text)).unwrap();
    assert_eq!(
        rs.descriptors,
        vec![(10, Kind::Barcode), (4, Kind::Template)]
    );
}

#[test]
fn cap_run_info_size() {
    let dir = scratch("runinfo-size");
    let path = dir.join("RunInfo.xml");
    sparse(&path, MAX_RUN_INFO_BYTES + 1);
    assert!(message(read_structure_from_run_info(&path)).contains("more than the 16777216"));
}

#[test]
fn cap_run_info_reads() {
    let dir = scratch("runinfo-reads");
    let reads: String = (1..=MAX_READS + 1)
        .map(|i| format!("<Read Number=\"{i}\" NumCycles=\"1\" IsIndexedRead=\"N\"/>"))
        .collect();
    let path = run_info(&dir, &format!("<RunInfo>{reads}</RunInfo>"));
    assert!(message(read_structure_from_run_info(&path)).contains("more than 1000 Read elements"));
}

// ---------------------------------------------------------------- tile metrics

fn v2_bytes(records: &[(u16, u16, u16, f32)]) -> Vec<u8> {
    let mut out = vec![2, 10];
    for &(lane, tile, code, value) in records {
        out.extend(lane.to_le_bytes());
        out.extend(tile.to_le_bytes());
        out.extend(code.to_le_bytes());
        out.extend(value.to_le_bytes());
    }
    out
}

fn v3_bytes(density: f32, records: &[(u16, i32, u8, f32)]) -> Vec<u8> {
    let mut out = vec![3, 15];
    out.extend(density.to_le_bytes());
    for &(lane, tile, kind, value) in records {
        out.extend(lane.to_le_bytes());
        out.extend(tile.to_le_bytes());
        out.push(kind);
        out.extend(value.to_le_bytes());
        out.extend([9, 9, 9, 9]);
    }
    out
}

#[test]
fn tile_metrics_v2_last_wins() {
    let dir = scratch("tm-v2");
    let path = dir.join("TileMetricsOut.bin");
    let mut bytes = v2_bytes(&[
        (1, 1101, 100, 1.0),
        (1, 1101, 102, 2.0),
        (1, 1101, 100, 3.0),
        (2, 1101, 100, 4.0),
    ]);
    bytes.extend([1, 2, 3]);
    write(&path, &bytes);
    let (version, records) = read_tile_metrics(&path).unwrap();
    assert_eq!(version, Version::V2);
    assert_eq!(records.len(), 4);
    let latest = latest_records(&records).unwrap();
    assert_eq!(latest.len(), 3);
    let density = latest
        .iter()
        .find(|r| r.lane == 1 && r.code == 100)
        .unwrap();
    assert_eq!(density.value, 3.0);
    let groups = group_by_location(&latest).unwrap();
    let keys: Vec<&str> = groups.iter().map(|(k, _)| k.as_str()).collect();
    assert_eq!(keys.len(), 2);
    assert!(keys.contains(&"1:1101") && keys.contains(&"2:1101"));
    assert_eq!(lanes(&records).unwrap(), vec![1, 2]);
}

#[test]
fn tile_metrics_v3_code_zero() {
    let dir = scratch("tm-v3");
    let path = dir.join("TileMetricsOut.bin");
    write(
        &path,
        &v3_bytes(
            1.5,
            &[
                (1, 2101, b't', 10.0),
                (1, 2101, b'r', 3.0),
                (1, -5, b't', 1.0),
            ],
        ),
    );
    let (version, records) = read_tile_metrics(&path).unwrap();
    assert_eq!(version, Version::V3 { density: 1.5 });
    assert!(records.iter().all(|r| r.code == 0));
    assert_eq!(records[2].tile, -5);
    let latest = latest_records(&records).unwrap();
    let last = latest.iter().find(|r| r.tile == 2101).unwrap();
    assert_eq!(last.kind, b'r');
    assert!(!last.is_cluster_record());
}

#[test]
fn tile_metrics_version_4_named_error() {
    let dir = scratch("tm-v4");
    let path = dir.join("TileMetricsOut.bin");
    write(&path, &[4, 10, 0, 0]);
    let text = message(read_tile_metrics(&path));
    assert!(
        text.starts_with("bammetrics: ") && text.contains("version 4"),
        "{text}"
    );
    write(&path, &[1, 10]);
    assert!(message(read_tile_metrics(&path)).contains("version 1"));
}

#[test]
fn tile_metrics_record_size_text() {
    let dir = scratch("tm-size");
    let path = dir.join("TileMetricsOut.bin");
    write(&path, &[2, 12, 0, 0]);
    assert_eq!(
        message(read_tile_metrics(&path)),
        "TileMetricsOutReader expects the record size to be 10.  Actual Record Size in Header(12)"
    );
}

#[test]
fn header_larger_than_file_text() {
    let dir = scratch("tm-header");
    let path = dir.join("TileMetricsOut.bin");
    write(&path, &[3, 15, 0]);
    let abs = absolute(&path);
    assert_eq!(
        message(read_tile_metrics(&path)),
        format!("Header size(6) is greater than file size(3) for file {abs}")
    );
    write(&path, &[]);
    assert_eq!(
        message(read_tile_metrics(&path)),
        format!("Header size(1) is greater than file size(0) for file {abs}")
    );
}

#[test]
fn find_files_order() {
    let dir = scratch("tm-find");
    let interop = dir.join("InterOp");
    write(&interop.join("TileMetricsOut.bin"), &[2, 10]);
    write(&interop.join("C3.1/TileMetricsOut.bin"), &[2, 10]);
    write(&interop.join("C1.1/TileMetricsOut.bin"), &[2, 10]);
    let files = find_tile_metrics_files(&dir, 4).unwrap();
    let names: Vec<String> = files
        .iter()
        .map(|f| f.strip_prefix(&dir).unwrap().display().to_string())
        .collect();
    assert_eq!(
        names,
        [
            "InterOp/TileMetricsOut.bin",
            "InterOp/C3.1/TileMetricsOut.bin",
            "InterOp/C1.1/TileMetricsOut.bin"
        ]
    );
    let empty = scratch("tm-find-none");
    let shown = java_path(&empty.join("InterOp"));
    assert_eq!(
        message(find_tile_metrics_files(&empty, 2)),
        format!("No InterOp file found in {shown} or any of its cycle directories.\"")
    );
}

#[test]
fn cap_cycle_dirs() {
    let dir = scratch("tm-cycles");
    let text = message(find_tile_metrics_files(&dir, MAX_CYCLE_DIRS as u32 + 1));
    assert!(
        text.contains("more than the 100000 cycle directories"),
        "{text}"
    );
}

#[test]
fn expected_tiles_tree_set() {
    let basecalls = data().join("25T8B25T/Data/Intensities/BaseCalls");
    let files = LaneFiles::scan(&basecalls, 1).unwrap();
    assert_eq!(
        expected_tiles(&files.paths).unwrap(),
        vec![1101, 1201, 2101]
    );
    let dir = scratch("tm-tiles");
    let basecalls = dir.join("Data/Intensities/BaseCalls");
    fs::create_dir_all(&basecalls).unwrap();
    write(
        &dir.join("InterOp/TileMetricsOut.bin"),
        &v2_bytes(&[
            (1, 2101, 100, 0.0),
            (2, 1, 0, 0.0),
            (1, 1101, 0, 0.0),
            (1, 2101, 1, 0.0),
        ]),
    );
    let files = LaneFiles::scan(&basecalls, 1).unwrap();
    assert_eq!(expected_tiles(&files.paths).unwrap(), vec![1101, 2101]);
}

#[test]
fn cap_tiles_per_lane() {
    let dir = scratch("tm-tile-cap");
    let basecalls = dir.join("Data/Intensities/BaseCalls");
    fs::create_dir_all(&basecalls).unwrap();
    let mut bytes = vec![3, 15, 0, 0, 0, 0];
    for tile in 0..=MAX_TILES as i32 {
        bytes.extend(1u16.to_le_bytes());
        bytes.extend(tile.to_le_bytes());
        bytes.extend([b't', 0, 0, 0, 0, 0, 0, 0, 0]);
    }
    write(&dir.join("InterOp/TileMetricsOut.bin"), &bytes);
    let files = LaneFiles::scan(&basecalls, 1).unwrap();
    assert!(message(expected_tiles(&files.paths)).contains("more than 100000 tiles"));
}

#[test]
fn cap_lanes() {
    let records: Vec<_> = (0..=MAX_LANES as u16)
        .map(|lane| super::tile_metrics::TileRecord {
            lane,
            tile: 1,
            code: 0,
            kind: 0,
            value: 0.0,
        })
        .collect();
    assert!(message(lanes(&records)).contains("more than 1000 lanes"));
}

#[test]
fn cap_tile_metrics_size() {
    let dir = scratch("tm-cap");
    let path = dir.join("TileMetricsOut.bin");
    sparse(&path, MAX_INTEROP_BYTES + 1);
    assert!(message(read_tile_metrics(&path)).contains("more than the 268435456"));
}

#[test]
fn empirical_phasing_records() {
    let dir = scratch("phasing");
    let path = dir.join("EmpiricalPhasingMetricsOut.bin");
    let mut bytes = vec![2, 16];
    for (lane, tile, cycle, phasing, prephasing) in [
        (1u16, 2101i32, 7u16, 0.25f32, 0.125f32),
        (2, -1, 8, 1.0, 2.0),
    ] {
        bytes.extend(lane.to_le_bytes());
        bytes.extend(tile.to_le_bytes());
        bytes.extend(cycle.to_le_bytes());
        bytes.extend(phasing.to_le_bytes());
        bytes.extend(prephasing.to_le_bytes());
    }
    bytes.extend([0; 15]);
    write(&path, &bytes);
    let records = read_empirical_phasing(&path).unwrap();
    assert_eq!(records.len(), 2);
    assert_eq!(
        (
            records[0].lane,
            records[0].tile,
            records[0].phasing,
            records[0].prephasing
        ),
        (1, 2101, 0.25, 0.125)
    );
    assert_eq!(records[1].tile, -1);
    let run = data().join("synthetic/lane_v3");
    let files = super::tile_metrics::phasing_files(&run).unwrap();
    assert!(files.len() >= 2, "{files:?}");
}

#[test]
fn cap_phasing_size() {
    let dir = scratch("phasing-cap");
    let path = dir.join("EmpiricalPhasingMetricsOut.bin");
    sparse(&path, MAX_INTEROP_BYTES + 1);
    assert!(message(read_empirical_phasing(&path)).contains("more than the"));
}

// ---------------------------------------------------------------- BCL

#[test]
fn bcl_passing_fixture() {
    let path = data().join("readerTests/bcl_passing.bcl");
    let mut tile = BclTile::open(&[path], &[1]).unwrap();
    let mut bases = Vec::new();
    let mut quals = Vec::new();
    loop {
        let chunk = tile.next_chunk().unwrap();
        if chunk.is_empty() {
            break;
        }
        for cluster in chunk {
            bases.push(cluster.bases[0]);
            quals.push(cluster.quals[0]);
        }
    }
    let text = String::from_utf8(bases).unwrap();
    assert_eq!(
        text,
        "CAAATCTGTAAGCCAACACCAACGATACAACATGCACAACGCAAGTGCACGTACAACGCACATTTAAGCGTCATGAGCTCTACGAACCCATATGGGCTGAANNGACCGTACAGTGTAN"
    );
    assert_eq!(&quals[..8], &[18, 29, 8, 17, 27, 25, 28, 27]);
    assert_eq!(quals[101], 2);
    assert_eq!(decode_byte(0), (b'N', 2));
    assert_eq!(decode_byte(1), (b'C', 1));
    assert_eq!(decode_byte(0xfe), (b'G', 63));
}

#[test]
fn bcl_plain_count_text() {
    for (name, count) in [("bcl_tooLong.bcl", 10), ("bcl_tooShort.bcl", 16_777_334)] {
        let path = data().join("readerTests").join(name);
        let text = message(BclTile::open(std::slice::from_ref(&path), &[1]));
        let len = fs::metadata(&path).unwrap().len() as i64 - 4;
        assert_eq!(
            text,
            format!(
                "Expected {count} in file {} but found {len}",
                absolute(&path)
            )
        );
    }
    let missing = data().join("readerTests/none.bcl");
    assert_eq!(
        message(BclTile::open(std::slice::from_ref(&missing), &[1])),
        format!("File not found: ({})", absolute(&missing))
    );
    let dir = scratch("bcl-header");
    let short = dir.join("s_1_1.bcl");
    write(&short, &[1, 0]);
    assert_eq!(
        message(BclTile::open(std::slice::from_ref(&short), &[1])),
        format!("BCL {} has invalid header structure.", absolute(&short))
    );
}

#[test]
fn bcl_gz_short_cycle_error() {
    let dir = scratch("bcl-gz");
    let first = dir.join("C1.1/s_1_1101.bcl.gz");
    let second = dir.join("C2.1/s_1_1101.bcl.gz");
    let mut one = le32(200).to_vec();
    one.extend(vec![5u8; 200]);
    let mut two = le32(200).to_vec();
    two.extend(vec![6u8; 150]);
    write(&first, &gzip(&one));
    write(&second, &gzip(&two));
    let mut tile = BclTile::open(&[first, second.clone()], &[2]).unwrap();
    assert_eq!(tile.next_chunk().unwrap().len(), 128);
    assert_eq!(
        message(tile.next_chunk()),
        format!(
            "bammetrics: {} holds 150 clusters, the first cycle holds 200",
            absolute(&second)
        )
    );
}

#[test]
fn cap_bcl_gz_inflated() {
    let dir = scratch("bcl-gz-cap");
    let path = dir.join("s_1_1101.bcl.gz");
    let mut body = le32(10).to_vec();
    body.extend(vec![5u8; 300]);
    write(&path, &gzip(&body));
    let mut tile = BclTile::open(&[path], &[1]).unwrap();
    assert!(message(tile.next_chunk()).contains("inflates past the 10 clusters its header names"));
}

#[test]
fn bcl_both_extensions_text() {
    let dir = scratch("bcl-both");
    let lane = dir.join("Data/Intensities/BaseCalls/L001");
    write(&lane.join("C1.1/s_1_1101.bcl"), &[1, 0, 0, 0, 4]);
    write(&lane.join("C2.1/s_1_1101.bcl.gz"), &gzip(&[1, 0, 0, 0, 4]));
    let mut files = LaneFiles::scan(&dir.join("Data/Intensities/BaseCalls"), 1).unwrap();
    assert_eq!(
        message(files.util(Format::Bcl)),
        format!(
            "Not all BCL files in {} have the same extension!",
            absolute(&lane)
        )
    );
    // An empty file is invisible to the file maps.
    write(&lane.join("C2.1/s_1_1101.bcl.gz"), &[]);
    let mut files = LaneFiles::scan(&dir.join("Data/Intensities/BaseCalls"), 1).unwrap();
    assert_eq!(files.util(Format::Bcl).unwrap().extension(), ".bcl");
}

// ---------------------------------------------------------------- filter

#[test]
fn filter_texts() {
    let dir = data().join("readerTests");
    let values = read_filter(&dir.join("pf_passing.filter")).unwrap();
    assert_eq!(values.len(), 64);
    assert_eq!(
        &values[..9],
        &[false, false, false, false, true, false, false, false, true]
    );
    let abs = |name: &str| absolute(&dir.join(name));
    let expect = [
        (
            "pf_badOpeningBytes.filter",
            "The first four bytes of a Filter File should be 0 but byte",
        ),
        (
            "pf_badVersionBytes.filter",
            "Expected version is 3 but version found was",
        ),
        ("pf_tooShort.filter", "elements in file but found"),
        ("pf_tooLarge.filter", "elements in file but found"),
        ("pf_failing1.filter", "Didn't recognize PF Byte (0x"),
        (
            "pf_failing2.filter",
            "Expected version is 3 but version found was 17",
        ),
    ];
    for (name, start) in expect {
        let text = message(read_filter(&dir.join(name)));
        assert!(text.contains(start), "{name}: {text}");
        assert!(text.contains(&abs(name)), "{name}: {text}");
    }
    let scratch_dir = scratch("filter-0x80");
    let path = scratch_dir.join("s_1_1101.filter");
    let mut bytes = vec![0, 0, 0, 0];
    bytes.extend(le32(3));
    bytes.extend(le32(3));
    bytes.extend([1, 0, 0x80]);
    write(&path, &bytes);
    assert_eq!(
        message(read_filter(&path)),
        format!(
            "Didn't recognize PF Byte (0xffffff80) for element (3) in file({})",
            absolute(&path)
        )
    );
    bytes[14] = 2;
    write(&path, &bytes);
    assert!(
        message(read_filter(&path)).contains("Didn't recognize PF Byte (0x02) for element (3)")
    );
}

#[test]
fn cap_filter_size() {
    let dir = scratch("filter-cap");
    let path = dir.join("s_1_1101.filter");
    sparse(&path, MAX_CLUSTER_FILE_BYTES + 1);
    assert!(message(read_filter(&path)).contains("more than the 1073741824"));
    // A count the file cannot back fails on the size check, before any buffer.
    let mut bytes = vec![0, 0, 0, 0];
    bytes.extend(le32(3));
    bytes.extend(le32(u32::MAX));
    write(&path, &bytes);
    assert!(
        message(read_filter(&path))
            .starts_with("Expected 4294967295 elements in file but found 0 elements!")
    );
}

// ---------------------------------------------------------------- positions

#[test]
fn locs_texts() {
    let dir = data().join("readerTests");
    let locs = read_locs(&dir.join("s_1_6.locs")).unwrap();
    assert_eq!(locs.len(), 200);
    assert_eq!((locs[0].x, locs[0].y), (1703.0117, 64.01593));
    assert_eq!((locs[0].qseq_x(), locs[0].qseq_y()), (18030, 1640));
    assert_eq!((locs[199].qseq_x(), locs[199].qseq_y()), (16639, 1791));
    assert_eq!((locs[0].lane, locs[0].tile), (1, 6));
    assert!(read_locs(&dir.join("s_1_7.locs")).is_err());
    let scratch_dir = scratch("locs");
    let path = scratch_dir.join("s_1_2.locs");
    let header = |first: i32, version: f32, n: u32| {
        let mut b = first.to_le_bytes().to_vec();
        b.extend(version.to_le_bytes());
        b.extend(n.to_le_bytes());
        b
    };
    write(&path, &header(2, 1.0, 0));
    assert_eq!(
        message(read_locs(&path)),
        "First header byte of locs files should be 1 value found(2)"
    );
    write(&path, &header(1, 2.0, 0));
    assert_eq!(
        message(read_locs(&path)),
        "First header byte of locs files should be 1.0 value found(1)"
    );
    let mut bytes = header(1, 1.0, 2);
    bytes.extend([0; 8]);
    write(&path, &bytes);
    assert_eq!(
        message(read_locs(&path)),
        format!(
            "Expected 4 elements in file but found 2 elements! File({})",
            absolute(&path)
        )
    );
    let mut bytes = header(1, 1.0, 1);
    bytes.extend([0; 10]);
    write(&path, &bytes);
    assert_eq!(
        message(read_locs(&path)),
        format!(
            "Malformed file, expected 20 bytes in file, found 22 bytes for file({})",
            absolute(&path)
        )
    );
    let bad = scratch_dir.join("x_1_2.locs");
    write(&bad, &header(1, 1.0, 0));
    assert!(
        message(read_locs(&bad))
            .starts_with("File name not of the right structure: <filePath>/s_<lane>_<tile>")
    );
    let run = scratch_dir.join("s.locs");
    write(&run, &header(1, 1.0, 0));
    assert!(read_positions(&run).unwrap().is_empty());
}

#[test]
fn cap_locs_count() {
    let dir = scratch("locs-cap");
    let path = dir.join("s.locs");
    let mut bytes = 1i32.to_le_bytes().to_vec();
    bytes.extend(1.0f32.to_le_bytes());
    bytes.extend(le32(u32::MAX));
    write(&path, &bytes);
    assert!(
        message(read_locs(&path))
            .starts_with("Expected 8589934590 elements in file but found 0 elements!")
    );
    sparse(&path, MAX_CLUSTER_FILE_BYTES + 1);
    assert!(message(read_locs(&path)).contains("more than the"));
}

#[test]
fn clocs_bins_and_trailing_byte() {
    let fixture = data().join("readerTests/s_3_2102.clocs");
    let positions = read_clocs(&fixture).unwrap();
    assert_eq!(positions.len(), 271);
    assert_eq!((positions[0].x, positions[0].y), (9.7, 1.0));
    assert_eq!(
        (positions[34].qseq_x(), positions[34].qseq_y()),
        (1185, 1226)
    );
    assert_eq!(
        (positions[270].qseq_x(), positions[270].qseq_y()),
        (2057, 1150)
    );
    assert_eq!((positions[0].lane, positions[0].tile), (3, 2102));
    let dir = scratch("clocs");
    let path = dir.join("s_1_5.clocs");
    let clocs = |bins: u32, body: &[u8]| {
        let mut b = vec![1];
        b.extend(le32(bins));
        b.extend(body);
        b
    };
    // Bin 0 empty, bin 1 one cluster: x offset 25.
    write(&path, &clocs(2, &[0, 1, 10, 20]));
    let positions = read_clocs(&path).unwrap();
    assert_eq!(
        positions,
        vec![Position {
            x: 26.0,
            y: 2.0,
            lane: 1,
            tile: 5
        }]
    );
    write(&path, &clocs(2, &[0, 1, 10, 20, 7]));
    assert_eq!(
        message(read_clocs(&path)),
        format!(
            "Read the number of expected bins( 2) but still had more elements in file( {}) ",
            absolute(&path)
        )
    );
    write(&path, &clocs(0, &[]));
    assert!(message(read_clocs(&path)).starts_with("bammetrics: "));
    write(&path, &clocs(0, &[0]));
    assert!(read_clocs(&path).unwrap().is_empty());
}

#[test]
fn cap_clocs_bins() {
    let dir = scratch("clocs-cap");
    let path = dir.join("s_1_5.clocs");
    let mut bytes = vec![1];
    bytes.extend(le32(u32::MAX));
    bytes.extend([0, 0]);
    write(&path, &bytes);
    assert!(message(read_clocs(&path)).contains("names 4294967295 bins, but only 2 bytes follow"));
}

#[test]
fn pos_txt_negative_refused() {
    let fixture = data().join("readerTests/s_2_1101_pos.txt");
    let positions = read_pos_txt(&fixture).unwrap();
    assert_eq!((positions[0].x, positions[0].y), (17.8, 0.3));
    assert_eq!((positions[0].lane, positions[0].tile), (2, 1101));
    let negative = data().join("readerTests/s_1_1101_pos.txt");
    assert_eq!(
        message(read_pos_txt(&negative)),
        "Bad x or y value in pos file( s_1_1101_pos.txt ) on line number( 8 ) with current line = 6.70 -2.80"
    );
    let dir = scratch("pos");
    let path = dir.join("s_1_7_pos.txt");
    write(&path, b"1.5 2.5\n\n-1.0\t3.0\n");
    let text = message(read_pos_txt(&path));
    assert_eq!(
        text,
        "Bad x or y value in pos file( s_1_7_pos.txt ) on line number( 3 ) with current line = -1.0\t3.0"
    );
    write(&path, b"1.5 2.5 3.5\n");
    assert!(message(read_pos_txt(&path)).starts_with("Pos file number of values != 2, found (3)"));
    let gz = dir.join("s_1_7_pos.txt.gz");
    write(&gz, &gzip(b"  102.0\t303.3\n"));
    let positions = read_pos_txt(&gz).unwrap();
    assert_eq!((positions[0].qseq_x(), positions[0].qseq_y()), (2020, 4033));
    let bz = dir.join("s_1_7_pos.txt.bz2");
    write(&bz, b"BZh");
    assert!(message(read_pos_txt(&bz)).starts_with("bammetrics: "));
}

#[test]
fn cap_pos_line() {
    let dir = scratch("pos-cap");
    let path = dir.join("s_1_7_pos.txt");
    write(&path, &vec![b' '; MAX_POS_LINE_BYTES + 2]);
    assert!(message(read_pos_txt(&path)).contains("is longer than 1048576 bytes"));
}

#[test]
fn position_range_text() {
    assert_eq!(
        message(Position::new(-10.5, 3.0, 1, 1101)),
        "Cluster location not in the range -10.000000..10000000.000000. x: -10.500000; y: 3.000000; lane: 1; tile: 1101"
    );
    assert!(Position::new(-10.0, 1.0e7, 1, 1).is_ok());
    assert!(Position::new(0.1, 1.0e7 + 1.0, 1, 1).is_err());
    let p = Position::new(0.05, 1.25, 1, 1).unwrap();
    assert_eq!((p.qseq_x(), p.qseq_y()), (1001, 1013));
}

// ---------------------------------------------------------------- CBCL

#[test]
fn cbcl_header_fixture() {
    let path = data().join("readerTests/cbcls/C1.1/L001_1.cbcl");
    let header = read_cbcl_header(&path).unwrap();
    assert_eq!(header.version, 1);
    assert_eq!((header.bits_per_call, header.bits_per_quality), (2, 2));
    assert_eq!((header.version, header.size), (1, 81));
    assert_eq!(header.bins, vec![0, 12, 23, 37]);
    assert!(header.pf_excluded);
    let tiles: Vec<_> = header
        .tiles
        .iter()
        .map(|t| (t.tile, t.clusters, t.uncompressed, t.compressed, t.offset))
        .collect();
    assert_eq!(tiles, vec![(1101, 4, 2, 22, 0), (1102, 4, 2, 22, 22)]);
    let Some(cache) = cache() else { return };
    let cbcl = cache.join("151T8B8B151T_cbcl/Data/Intensities/BaseCalls/L001/C1.1/L001_1.cbcl");
    let header = read_cbcl_header(&cbcl).unwrap();
    assert_eq!((header.version, header.size), (1, 65));
    assert_eq!(header.bins, vec![0, 12, 23, 37]);
    assert_eq!(header.tiles.len(), 1);
    let t = header.tiles[0];
    assert_eq!(
        (t.tile, t.clusters, t.uncompressed, t.compressed, t.offset),
        (1101, 28, 14, 34, 0)
    );
}

#[test]
fn cbcl_name_greedy_regex() {
    let dir = scratch("cbcl-name");
    let path = dir.join("C7.1x/C12.1/L002_3.cbcl");
    assert_eq!(cycle_lane_surface(&path).unwrap(), (12, 2, 3));
    let bad = dir.join("L001_1.cbcl");
    let abs = absolute(&bad);
    let text = message(cycle_lane_surface(&bad));
    if !abs.contains('C') {
        assert_eq!(
            text,
            format!("CBCL File {abs} does not match expected pattern.")
        );
    }
    let sorted = sort_cbcls(&[dir.join("C1.1/L001_2.cbcl"), dir.join("C1.1/L001_1.cbcl")]).unwrap();
    assert_eq!(sorted.keys().copied().collect::<Vec<_>>(), vec![1, 2]);
}

/// A CBCL file: the header, then each tile's block.
fn cbcl_file(bins: &[(u32, u32)], tiles: &[(u32, u32, Vec<u8>)], pf_excluded: bool) -> Vec<u8> {
    let blocks: Vec<(u32, u32, Vec<u8>, Vec<u8>)> = tiles
        .iter()
        .map(|(tile, clusters, raw)| (*tile, *clusters, raw.clone(), gzip(raw)))
        .collect();
    let mut rest = vec![2u8, 2];
    rest.extend(le32(bins.len() as u32));
    for &(from, to) in bins {
        rest.extend(le32(from));
        rest.extend(le32(to));
    }
    rest.extend(le32(blocks.len() as u32));
    for (tile, clusters, raw, packed) in &blocks {
        rest.extend(le32(*tile));
        rest.extend(le32(*clusters));
        rest.extend(le32(raw.len() as u32));
        rest.extend(le32(packed.len() as u32));
    }
    rest.push(u8::from(pf_excluded));
    let mut out = 1u16.to_le_bytes().to_vec();
    out.extend(le32(rest.len() as u32 + 6));
    out.extend(rest);
    for (_, _, _, packed) in blocks {
        out.extend(packed);
    }
    out
}

fn filter_bytes(values: &[bool]) -> Vec<u8> {
    let mut b = vec![0, 0, 0, 0];
    b.extend(le32(3));
    b.extend(le32(values.len() as u32));
    b.extend(values.iter().map(|&v| u8::from(v)));
    b
}

fn positions(n: usize) -> Vec<Position> {
    (0..n)
        .map(|i| Position::new(i as f32, 1.0, 0, 0).unwrap())
        .collect()
}

fn decode_all(tile: &mut CbclTileData) -> Vec<(String, Vec<u8>, f32)> {
    let mut out = Vec::new();
    while let Some(c) = tile.next_cluster().unwrap() {
        out.push((String::from_utf8(c.bases).unwrap(), c.quals, c.x));
    }
    out
}

#[test]
fn cbcl_nibbles_and_bins() {
    let fixture = data().join("readerTests/cbcls");
    let files = vec![
        fixture.join("C1.1/L001_1.cbcl"),
        fixture.join("C2.1/L001_1.cbcl"),
    ];
    let surfaces = sort_cbcls(&files).unwrap();
    let locs = read_locs(&data().join("readerTests/s_1_6.locs")).unwrap();
    let inputs = CbclInputs {
        surfaces: &surfaces,
        filter: &fixture.join("tile_1101.filter"),
        locs: &locs,
        output_cycles: &[1, 2],
    };
    let mut tile = CbclTileData::read(1101, &inputs).unwrap();
    let calls: Vec<(String, Vec<u8>)> = decode_all(&mut tile)
        .into_iter()
        .map(|(b, q, _)| (b, q))
        .collect();
    assert_eq!(
        calls,
        vec![
            ("GG".to_owned(), vec![37, 37]),
            ("CC".to_owned(), vec![37, 37]),
            ("GA".to_owned(), vec![37, 37]),
            ("AG".to_owned(), vec![37, 12]),
        ]
    );
    let empty = vec![fixture.join("C3.1/L001_1.cbcl")];
    let surfaces = sort_cbcls(&empty).unwrap();
    let inputs = CbclInputs {
        surfaces: &surfaces,
        output_cycles: &[3],
        ..inputs
    };
    let tile = CbclTileData::read(1101, &inputs).unwrap();
    assert!(tile.is_empty());
    let inputs = CbclInputs {
        output_cycles: &[1, 2],
        surfaces: &sort_cbcls(&files).unwrap(),
        ..inputs
    };
    assert_eq!(CbclTileData::read(1102, &inputs).unwrap().len(), 4);
    assert_eq!(
        message(CbclTileData::read(1103, &inputs)),
        "Could not find tile 1103"
    );

    // Fewer than four bins: a call in bin 3 is past them.
    let dir = scratch("cbcl-bins");
    let lane = dir.join("BaseCalls/L001");
    write(
        &lane.join("C1.1/L001_1.cbcl"),
        &cbcl_file(&[(0, 0), (1, 20)], &[(5, 2, vec![0x1d])], false),
    );
    write(&lane.join("s_1_5.filter"), &filter_bytes(&[true, true]));
    let files = cbcl_files(&dir.join("BaseCalls"), 1).unwrap();
    let surfaces = sort_cbcls(&files).unwrap();
    let locs = positions(2);
    let filter = lane.join("s_1_5.filter");
    let inputs = CbclInputs {
        surfaces: &surfaces,
        filter: &filter,
        locs: &locs,
        output_cycles: &[1],
    };
    let mut tile = CbclTileData::read(5, &inputs).unwrap();
    // Nibble 0xd: base C, bin 3; nibble 0x1: base C, bin 0.
    assert!(message(tile.next_cluster()).contains("quality bin 3"));
}

#[test]
fn cbcl_pf_excluded_odd() {
    let dir = scratch("cbcl-pf");
    let lane = dir.join("BaseCalls/L001");
    let bins = [(0, 2), (1, 10), (2, 20), (3, 30)];
    // Three PF clusters in two bytes: the fourth nibble is padding (G, bin 3).
    write(
        &lane.join("C1.1/L001_1.cbcl"),
        &cbcl_file(&bins, &[(7, 4, vec![0x51, 0xe6])], true),
    );
    write(
        &lane.join("s_1_7.filter"),
        &filter_bytes(&[true, false, true, false, true]),
    );
    let files = cbcl_files(&dir.join("BaseCalls"), 1).unwrap();
    let surfaces = sort_cbcls(&files).unwrap();
    let locs = positions(5);
    let filter = lane.join("s_1_7.filter");
    let inputs = CbclInputs {
        surfaces: &surfaces,
        filter: &filter,
        locs: &locs,
        output_cycles: &[1],
    };
    let mut tile = CbclTileData::read(7, &inputs).unwrap();
    assert_eq!(tile.len(), 4);
    let first: Vec<_> = (0..3)
        .map(|_| tile.next_cluster().unwrap().unwrap())
        .collect();
    assert_eq!(first.iter().map(|c| c.bases[0]).collect::<Vec<_>>(), b"CCG");
    assert_eq!(
        first.iter().map(|c| c.quals[0]).collect::<Vec<_>>(),
        vec![2, 10, 10]
    );
    assert_eq!(
        first.iter().map(|c| c.x).collect::<Vec<_>>(),
        vec![0.0, 2.0, 4.0]
    );
    // Picard's NoSuchElementException: the padding call has no position.
    assert!(message(tile.next_cluster()).contains("has none"));

    // pfExcluded 0: the filter's five values index four calls.
    write(
        &lane.join("C1.1/L001_1.cbcl"),
        &cbcl_file(&bins, &[(7, 5, vec![0x51, 0xe6])], false),
    );
    assert!(message(CbclTileData::read(7, &inputs)).contains("fewer than its 5 filter values"));
    // With a filter of four values, clusters 0 and 2 pass.
    write(
        &lane.join("s_1_7.filter"),
        &filter_bytes(&[true, false, true, false]),
    );
    let mut tile = CbclTileData::read(7, &inputs).unwrap();
    assert_eq!(tile.len(), 2);
    let calls: Vec<_> = decode_all(&mut tile)
        .into_iter()
        .map(|(b, q, x)| (b, q[0], x))
        .collect();
    assert_eq!(
        calls,
        vec![("C".to_owned(), 2, 0.0), ("G".to_owned(), 10, 2.0)]
    );
}

#[test]
fn cbcl_not_nibbles_text() {
    let dir = scratch("cbcl-nibbles");
    let path = dir.join("C1.1/L001_1.cbcl");
    let mut bytes = cbcl_file(&[(0, 2)], &[], false);
    bytes[6] = 4;
    bytes[7] = 8;
    write(&path, &bytes);
    assert_eq!(
        message(read_cbcl_header(&path)),
        "CBCL data not encoded in nibbles. (not currently supported) bitsPerBasecall : 4 bitsPerQualityScore : 8"
    );
    write(&path, &[1, 0, 65]);
    assert_eq!(
        message(read_cbcl_header(&path)),
        format!("BCL {} has invalid header structure.", absolute(&path))
    );
    let mut bytes = cbcl_file(&[(0, 2)], &[], false);
    bytes.truncate(10);
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).contains("has invalid header structure."));
}

#[test]
fn cap_cbcl_header_size() {
    let dir = scratch("cbcl-h");
    let path = dir.join("C1.1/L001_1.cbcl");
    let mut bytes = 1u16.to_le_bytes().to_vec();
    bytes.extend(i32::MAX.to_le_bytes());
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).contains("larger than 1048576"));
    let mut bytes = 1u16.to_le_bytes().to_vec();
    bytes.extend(5i32.to_le_bytes());
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).contains("smaller than the 6 bytes"));
    let mut bytes = 1u16.to_le_bytes().to_vec();
    bytes.extend(6i32.to_le_bytes());
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).starts_with("bammetrics: "));
}

#[test]
fn cap_cbcl_bins() {
    let dir = scratch("cbcl-bin-cap");
    let path = dir.join("C1.1/L001_1.cbcl");
    let mut bytes = cbcl_file(&[], &[], false);
    bytes[8..12].copy_from_slice(&i32::MAX.to_le_bytes());
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).contains("quality bins, more than"));
    bytes[8..12].copy_from_slice(&(-1i32).to_le_bytes());
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).contains("names -1 quality bins"));
}

#[test]
fn cap_cbcl_tiles() {
    let dir = scratch("cbcl-tile-cap");
    let path = dir.join("C1.1/L001_1.cbcl");
    let mut bytes = cbcl_file(&[], &[], false);
    bytes[12..16].copy_from_slice(&0x0fff_ffffi32.to_le_bytes());
    write(&path, &bytes);
    assert!(message(read_cbcl_header(&path)).contains("tiles, more than"));
}

fn cbcl_lane(
    dir: &Path,
    file: Vec<u8>,
    filter: &[bool],
) -> (
    std::collections::BTreeMap<i32, std::collections::HashMap<i32, PathBuf>>,
    PathBuf,
) {
    let lane = dir.join("BaseCalls/L001");
    write(&lane.join("C1.1/L001_1.cbcl"), &file);
    write(&lane.join("s_1_9.filter"), &filter_bytes(filter));
    let files = cbcl_files(&dir.join("BaseCalls"), 1).unwrap();
    (sort_cbcls(&files).unwrap(), lane.join("s_1_9.filter"))
}

#[test]
fn cap_cbcl_compressed() {
    let dir = scratch("cbcl-comp-cap");
    let mut file = cbcl_file(&[(0, 2)], &[(9, 2, vec![0x11])], false);
    // The compressed size field of tile 9 sits after version, H, bits,
    // bin count, one bin and tile count, tile, clusters, inflated.
    let at = 2 + 4 + 2 + 4 + 8 + 4 + 12;
    file[at..at + 4].copy_from_slice(&0x7fff_0000i32.to_le_bytes());
    let (surfaces, filter) = cbcl_lane(&dir, file, &[true, true]);
    let locs = positions(2);
    let inputs = CbclInputs {
        surfaces: &surfaces,
        filter: &filter,
        locs: &locs,
        output_cycles: &[1],
    };
    assert!(
        message(CbclTileData::read(9, &inputs))
            .starts_with("Error while reading from BCL file for cycle 1.")
    );
}

#[test]
fn cap_cbcl_uncompressed() {
    let dir = scratch("cbcl-unc-cap");
    let mut file = cbcl_file(&[(0, 2)], &[(9, 2, vec![0x11])], false);
    let at = 2 + 4 + 2 + 4 + 8 + 4 + 8;
    file[at..at + 4].copy_from_slice(&i32::MAX.to_le_bytes());
    let (surfaces, filter) = cbcl_lane(&dir, file, &[true, true]);
    let locs = positions(2);
    let inputs = CbclInputs {
        surfaces: &surfaces,
        filter: &filter,
        locs: &locs,
        output_cycles: &[1],
    };
    assert!(message(CbclTileData::read(9, &inputs)).contains("inflates past 1073741824 bytes"));
}

// ---------------------------------------------------------------- EAMSS

#[test]
fn eamss_cases() {
    // Picard's javadoc example: the tally peaks at index 2.
    let bases = b"AACTGATCA".to_vec();
    let mut quals = vec![30, 30, 10, 20, 5, 15, 40, 3, 1];
    eamss_in_place(&bases, &mut quals);
    assert_eq!(quals, vec![30, 30, 2, 2, 2, 2, 2, 2, 2]);
    // No positive tally: nothing masked.
    let mut quals = vec![35; 6];
    eamss_in_place(b"ACGTAC", &mut quals);
    assert_eq!(quals, vec![35; 6]);
    // The first call after the peak is a T: it takes the run's only
    // exception, so the next exception (the A) ends the run at six.
    let bases = b"GGGGGAGGGGGTT".to_vec();
    let mut quals = vec![30; 11]
        .into_iter()
        .chain([10, 10])
        .collect::<Vec<u8>>();
    eamss_in_place(&bases, &mut quals);
    assert_eq!(quals, [vec![30; 11], vec![2, 2]].concat());
    // A run of ten G before the peak moves the mask back over it.
    let bases = b"AGGGGGGGGGGTT".to_vec();
    let mut quals = vec![30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 10, 10];
    eamss_in_place(&bases, &mut quals);
    assert_eq!(quals, vec![30, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]);
    // The T at the peak takes one exception and eleven G follow: the run
    // of twelve stops at the A (a second exception needs (12 + 1) / 10 to
    // reach 2), and the mask moves back to index 22 - 12.
    let bases = [b"GGGGGGGGGAGGGGGGGGGG".as_slice(), b"GT"].concat();
    let mut quals = [vec![30u8; 21], vec![10]].concat();
    eamss_in_place(&bases, &mut quals);
    assert_eq!(quals, [vec![30; 10], vec![2; 12]].concat());
    // Empty read: maxTally stays Integer.MIN_VALUE.
    let mut empty: Vec<u8> = Vec::new();
    eamss_in_place(b"", &mut empty);
    assert!(empty.is_empty());
}

// ---------------------------------------------------------------- names and orders

#[test]
fn tile_number_comparator_prefix() {
    use std::cmp::Ordering::*;
    assert_eq!(tile_number_compare("10", "100"), Greater);
    assert_eq!(tile_number_compare("100", "10"), Less);
    assert_eq!(tile_number_compare("1101", "1102"), Less);
    assert_eq!(tile_number_compare("2", "11"), Greater);
    let mut tiles = vec![1102, 11, 1101, 2101, 110];
    sort_tiles(&mut tiles).unwrap();
    assert_eq!(tiles, vec![1101, 1102, 110, 11, 2101]);
}

#[test]
fn escape_periods_any_char() {
    let dir = scratch("periods");
    let lane = dir.join("Data/Intensities/BaseCalls/L001");
    write(&lane.join("s_1_1101Xfilter"), &filter_bytes(&[true]));
    write(&lane.join("s_1_1102.filter"), &filter_bytes(&[true]));
    write(&lane.join("s_1_1103.filterx"), &filter_bytes(&[true]));
    let mut files = LaneFiles::scan(&dir.join("Data/Intensities/BaseCalls"), 1).unwrap();
    assert_eq!(
        files.util(Format::Filter).unwrap().tiles(),
        Some(vec![1101, 1102])
    );
    assert_eq!(
        super::file_util::file_to_tile("s_1_1101.filter"),
        Some(1101)
    );
}

#[test]
fn long_lane_str_texts() {
    assert_eq!(long_lane_str(1), "L001");
    assert_eq!(long_lane_str(12), "L012");
    assert_eq!(long_lane_str(1234), "L1234");
    assert_eq!(long_lane_str(0), "L000");
    assert_eq!(long_lane_str(-1), "L0-1");
}

#[test]
fn run_paths_parents() {
    let text = message(LaneFiles::scan(Path::new("BaseCalls"), 1));
    assert!(text.contains("\"this.intensityDir\" is null"), "{text}");
    assert!(
        message(LaneFiles::scan(Path::new("Intensities/BaseCalls"), 1)).starts_with("bammetrics: ")
    );
    let files = LaneFiles::scan(Path::new("Data/Intensities/BaseCalls/"), 2).unwrap();
    assert_eq!(
        files.paths.tile_metrics_out,
        Path::new("InterOp/TileMetricsOut.bin")
    );
    assert_eq!(
        files.paths.basecall_lane_dir,
        Path::new("Data/Intensities/BaseCalls/L002")
    );
    assert_eq!(java_parent("/a"), Some("/".to_owned()));
    assert_eq!(java_parent("/"), None);
    assert_eq!(java_parent("a//b/"), Some("a".to_owned()));
}

// ---------------------------------------------------------------- file maps

#[test]
fn verify_texts() {
    let basecalls = data().join("synthetic/bcl_gap/Data/Intensities/BaseCalls");
    let mut files = LaneFiles::scan(&basecalls, 1).unwrap();
    let tiles = expected_tiles(&files.paths).unwrap();
    let types = [
        DataType::BaseCalls,
        DataType::QualityScores,
        DataType::Position,
        DataType::PF,
    ];
    let (formats, unmatched) = files.determine_formats(&types).unwrap();
    assert!(unmatched.is_empty());
    let rs = ReadStructure::parse("4T2B4T").unwrap();
    let cycles = rs.output_cycles();
    let mut failures = Vec::new();
    for (format, _) in &formats {
        files.set_tiles_for_per_run_file(*format, &tiles).unwrap();
        failures.extend(files.verify(*format, &tiles, &cycles).unwrap());
    }
    // Picard 3.5.0 counted 13 failures on this folder (Task 1 probe).
    assert_eq!(failures.len(), 13, "{failures:#?}");
}

#[test]
fn multi_tile_detected() {
    let dir = scratch("multitile");
    let lane = dir.join("Data/Intensities/BaseCalls/L001");
    let mut bci = Vec::new();
    for tile in [1101u32, 1102] {
        bci.extend(le32(tile));
        bci.extend(le32(10));
    }
    write(&lane.join("s_1.bci"), &bci);
    write(&lane.join("0001.bcl.bgzf"), b"x");
    write(&lane.join("s_1.filter"), b"x");
    let mut files = LaneFiles::scan(&dir.join("Data/Intensities/BaseCalls"), 1).unwrap();
    let (formats, unmatched) = files
        .determine_formats(&[DataType::BaseCalls, DataType::PF, DataType::Position])
        .unwrap();
    let chosen: Vec<Format> = formats.iter().map(|(f, _)| *f).collect();
    assert_eq!(chosen, vec![Format::MultiTileFilter, Format::MultiTileBcl]);
    assert_eq!(unmatched, vec![DataType::Position]);
    assert_eq!(
        files.util(Format::MultiTileBcl).unwrap().tiles(),
        Some(vec![1101, 1102])
    );
    let failures = files
        .verify(Format::MultiTileBcl, &[1101, 1201], &[1, 2])
        .unwrap();
    assert_eq!(failures.len(), 2, "{failures:?}");
    assert!(failures[0].starts_with("Tile 1201 not found in "));
    assert!(failures[1].starts_with("2.bcl.bgzf not found in "));
    assert!(message(Err::<(), _>(multi_tile_refusal(&lane))).contains("multi-tile (NextSeq)"));
    write(&lane.join("s_1Xfilter"), b"x");
    let mut files = LaneFiles::scan(&dir.join("Data/Intensities/BaseCalls"), 1).unwrap();
    assert!(
        message(files.util(Format::MultiTileFilter))
            .starts_with("More than one filter file found in ")
    );
    write(&lane.join("s_1.bci"), &[1, 0, 0]);
    let mut files = LaneFiles::scan(&dir.join("Data/Intensities/BaseCalls"), 1).unwrap();
    assert!(message(files.util(Format::MultiTileBcl)).ends_with("has incomplete last block"));
    write(&lane.join("s_1.bci"), &[0, 0, 0, 0x80, 0, 0, 0, 0]);
    assert!(
        message(read_tile_index(&lane.join("s_1.bci"))).starts_with("Tile number too large in ")
    );
}

#[test]
fn cap_bci_tiles() {
    let dir = scratch("bci-cap");
    let path = dir.join("s_1.bci");
    sparse(&path, 8 * (MAX_TILES as u64 + 1));
    assert!(message(read_tile_index(&path)).contains("more than 100000 tile records"));
}

// ---------------------------------------------------------------- whole tiles

/// Per tile: reads, PF-fail reads, and their EMPTY, POLYCLONAL and UNKNOWN
/// counts, as `CollectHiSeqXPfFailMetrics` classifies read 0 of `24T`.
fn pf_fail_counts(basecalls: &Path, lane: i32) -> [u64; 5] {
    let rs = ReadStructure::parse("24T").unwrap();
    let cycles = rs.output_cycles();
    let mut files = LaneFiles::scan(basecalls, lane).unwrap();
    let types = [
        DataType::BaseCalls,
        DataType::PF,
        DataType::QualityScores,
        DataType::Position,
    ];
    let (formats, unmatched) = files.determine_formats(&types).unwrap();
    assert!(unmatched.is_empty());
    let chosen: Vec<Format> = formats.iter().map(|(f, _)| *f).collect();
    let mut tiles = files.actual_tiles(&chosen).unwrap();
    sort_tiles(&mut tiles).unwrap();
    let mut counts = [0u64; 5];
    let mut classify = |pf: bool, quals: &[u8]| {
        counts[0] += 1;
        if pf {
            return;
        }
        counts[1] += 1;
        let good = quals.iter().filter(|&&q| q > 2).count();
        if good <= 24 / 3 {
            counts[2] += 1;
        } else if good >= 24 / 2 {
            counts[3] += 1;
        } else {
            counts[4] += 1;
        }
    };
    if chosen.contains(&Format::Cbcl) {
        let cbcls = cbcl_files(basecalls, lane).unwrap();
        let surfaces = sort_cbcls(&cbcls).unwrap();
        let locs = read_locs(&basecalls.parent().unwrap().join("s.locs")).unwrap();
        let lane_dir = basecalls.join(long_lane_str(lane));
        for tile in tiles {
            let filter = lane_dir.join(format!("s_{lane}_{tile}.filter"));
            let inputs = CbclInputs {
                surfaces: &surfaces,
                filter: &filter,
                locs: &locs,
                output_cycles: &cycles,
            };
            let mut data = CbclTileData::read(tile, &inputs).unwrap();
            while let Some(cluster) = data.next_cluster().unwrap() {
                classify(cluster.pf, &cluster.quals);
            }
        }
        return counts;
    }
    for &format in &chosen {
        files.set_tiles_for_per_run_file(format, &tiles).unwrap();
    }
    let position_format = chosen
        .iter()
        .copied()
        .find(|f| matches!(f, Format::Locs | Format::Clocs | Format::Pos))
        .unwrap();
    for tile in tiles {
        let bcls = match files.util(Format::Bcl).unwrap() {
            super::file_util::Util::PerTileCycle(util) => util.tile_files(tile, &cycles).unwrap(),
            _ => unreachable!(),
        };
        let pf_file = match files.util(Format::Filter).unwrap() {
            super::file_util::Util::PerTile(util) => util.files()[&tile].clone(),
            _ => unreachable!(),
        };
        let pos_file = match files.util(position_format).unwrap() {
            super::file_util::Util::PerTile(util) => util.files()[&tile].clone(),
            _ => unreachable!(),
        };
        let pf = read_filter(&pf_file).unwrap();
        let xy = read_positions(&pos_file).unwrap();
        let mut reader = BclTile::open(&bcls, rs.output_lengths().as_slice()).unwrap();
        let mut k = 0;
        loop {
            let chunk = reader.next_chunk().unwrap();
            if chunk.is_empty() {
                break;
            }
            for mut cluster in chunk {
                eamss_in_place(&cluster.bases, &mut cluster.quals);
                assert!(k < xy.len());
                classify(pf[k], &cluster.quals);
                k += 1;
            }
        }
        assert_eq!(k, pf.len());
    }
    counts
}

#[test]
fn pf_fail_counts_match_picard() {
    // Picard 3.5.0 CollectHiSeqXPfFailMetrics, the `All` rows (data spike
    // and Task 1 probes): reads, PF fail, empty, polyclonal, unknown.
    let bcls = |dir: &str| data().join(dir).join("Data/Intensities/BaseCalls");
    assert_eq!(
        pf_fail_counts(&bcls("25T8B8B25T_hiseqx"), 1),
        [120, 120, 4, 116, 0]
    );
    assert_eq!(
        pf_fail_counts(&bcls("synthetic/bcl_eamss"), 1),
        [120, 45, 8, 37, 0]
    );
    assert_eq!(pf_fail_counts(&bcls("synthetic/cbcl_ok"), 1)[..2], [29, 0]);
    assert_eq!(
        pf_fail_counts(&bcls("synthetic/cbcl_pf_only"), 1)[..2],
        [22, 0]
    );
    assert_eq!(pf_fail_counts(&bcls("25T8B25T"), 1)[..2], [180, 32]);
    assert_eq!(pf_fail_counts(&bcls("25T8B8B25T"), 1)[..2], [60, 60]);
}

#[test]
fn pf_fail_counts_match_picard_on_cached_runs() {
    // Picard 3.5.0 on the fetched runs (data spike): the `All` rows.
    let Some(cache) = cache() else { return };
    let cbcl = cache.join("151T8B8B151T_cbcl/Data/Intensities/BaseCalls");
    assert_eq!(pf_fail_counts(&cbcl, 1)[..2], [50, 0]);
    let Some(home) = std::env::var_os("HOME") else {
        return;
    };
    let nfcore = Path::new(&home).join(".cache/bammetrics");
    let miseq = nfcore.join(
        "nfcore-bcl/testdata/MiSeq/220422_M11111_0222_000000000-K9H97/Data/Intensities/BaseCalls",
    );
    if miseq.is_dir() {
        assert_eq!(
            pf_fail_counts(&miseq, 1),
            [673_257, 56_219, 6_001, 46_398, 3_820]
        );
    }
    let novaseq = nfcore.join(
        "nfcore-bcl-extract/novaseq/200624_A00834_0183_BHMTFYDRXX/Data/Intensities/BaseCalls",
    );
    if novaseq.is_dir() {
        assert_eq!(pf_fail_counts(&novaseq, 1)[..2], [3_405_706, 0]);
    }
}
