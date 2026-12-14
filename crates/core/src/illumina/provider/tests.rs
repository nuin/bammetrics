//! The shared provider: the clusters W35's readers give, the CBCL header
//! cache, the BCL low-quality tally and the barcode files of both paths.

use std::fs;
use std::path::{Path, PathBuf};

use super::*;
use crate::illumina::cbcl::CbclInputs;
use crate::illumina::file_util::cbcl_files;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/illumina")
}

fn basecalls(folder: &str) -> PathBuf {
    data().join(folder).join("Data/Intensities/BaseCalls")
}

fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("bammetrics-provider-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

fn copy_tree(from: &Path, to: &Path) {
    fs::create_dir_all(to).expect("directory");
    for entry in fs::read_dir(from).expect("listing") {
        let entry = entry.expect("entry");
        let target = to.join(entry.file_name());
        if entry.file_type().expect("type").is_dir() {
            copy_tree(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), &target).expect("copy");
        }
    }
}

fn rs(text: &str) -> ReadStructure {
    ReadStructure::parse(text).expect("read structure")
}

fn message<T>(result: Result<T>) -> String {
    match result {
        Ok(_) => panic!("an error was expected"),
        Err(e) => e.to_string(),
    }
}

/// Every cluster of every tile: (tile, bases, qualities, pf, x, y, barcode).
type Row = (i32, Vec<u8>, Vec<u8>, bool, f32, f32, Option<String>);

fn clusters(factory: &Factory, tally: Option<&LowQualityTally>) -> Result<Vec<Row>> {
    let mut out = Vec::new();
    for &tile in factory.tiles() {
        let mut reader = factory.open(tile, tally)?;
        while let Some(c) = reader.next_cluster()? {
            out.push((
                tile,
                c.bases.clone(),
                c.quals.clone(),
                c.pf,
                c.x,
                c.y,
                c.barcode.clone(),
            ));
        }
    }
    Ok(out)
}

const HISEQX_TYPES: [DataType; 4] = [
    DataType::BaseCalls,
    DataType::PF,
    DataType::QualityScores,
    DataType::Position,
];

/// The clusters W35's readers give for a BCL tile: the BCL files, EAMSS on
/// each read, the positions and the filter.
fn bcl_direct(basecalls: &Path, structure: &ReadStructure) -> Vec<Row> {
    let mut files = LaneFiles::scan(basecalls, 1).expect("lane");
    let (chosen, _) = files.determine_formats(&HISEQX_TYPES).expect("formats");
    let formats: Vec<Format> = chosen.iter().map(|(f, _)| *f).collect();
    let mut tiles = files.actual_tiles(&formats).expect("tiles");
    sort_tiles(&mut tiles).expect("sort");
    for &format in &formats {
        files
            .set_tiles_for_per_run_file(format, &tiles)
            .expect("run files");
    }
    let position = *formats
        .iter()
        .find(|f| matches!(f, Format::Locs | Format::Clocs | Format::Pos))
        .expect("positions");
    let lengths = structure.output_lengths();
    let mut out = Vec::new();
    for tile in tiles {
        let bcls = match files.util(Format::Bcl).expect("bcl") {
            Util::PerTileCycle(util) => util
                .tile_files(tile, &structure.output_cycles())
                .expect("files"),
            _ => panic!("not per tile and cycle"),
        };
        let xy =
            read_positions(&per_tile_file(&mut files, position, tile).expect("pos")).expect("xy");
        let pf = read_filter(&per_tile_file(&mut files, Format::Filter, tile).expect("filter"))
            .expect("pf");
        let mut reader = BclTile::open(&bcls, &lengths).expect("bcl");
        let mut k = 0;
        loop {
            let chunk = reader.next_chunk().expect("chunk");
            if chunk.is_empty() {
                break;
            }
            for mut c in chunk {
                let mut start = 0;
                for &length in &lengths {
                    let end = start + length as usize;
                    eamss_in_place(&c.bases[start..end], &mut c.quals[start..end]);
                    start = end;
                }
                out.push((tile, c.bases, c.quals, pf[k], xy[k].x, xy[k].y, None));
                k += 1;
            }
        }
    }
    out
}

/// The clusters W35's `CbclTileData::read` gives, headers read per tile.
fn cbcl_direct(basecalls: &Path, structure: &ReadStructure, tiles: &[i32]) -> Vec<Row> {
    let cbcls = cbcl_files(basecalls, 1).expect("cbcls");
    let surfaces = sort_cbcls(&cbcls).expect("surfaces");
    let locs = read_locs(&basecalls.parent().expect("Intensities").join("s.locs")).expect("locs");
    let cycles = structure.output_cycles();
    let mut out = Vec::new();
    for &tile in tiles {
        let filter = basecalls.join(format!("L001/s_1_{tile}.filter"));
        let inputs = CbclInputs {
            surfaces: &surfaces,
            filter: &filter,
            locs: &locs,
            output_cycles: &cycles,
        };
        let mut data = CbclTileData::read(tile, &inputs).expect("tile");
        while let Some(c) = data.next_cluster().expect("cluster") {
            out.push((tile, c.bases, c.quals, c.pf, c.x, c.y, None));
        }
    }
    out
}

/// R12: the provider HiSeqX now reads through gives every committed
/// folder's clusters as W35's readers did.
#[test]
fn provider_hiseqx_parity() {
    for (folder, structure) in [
        ("25T8B25T", "25T8B25T"),
        ("25T8B8B25T", "25T8B8B25T"),
        ("25T8B8B25T_hiseqx", "25T8B8B25T"),
        ("synthetic/bcl_eamss", "24T"),
    ] {
        let bc = basecalls(folder);
        let structure = rs(structure);
        let factory = Factory::new(&bc, None, 1, &structure, &HISEQX_TYPES).expect(folder);
        let got = clusters(&factory, None).expect(folder);
        let want = bcl_direct(&bc, &structure);
        assert!(!want.is_empty(), "{folder}");
        assert_eq!(got, want, "{folder}");
    }
    for (folder, structure) in [
        ("151T8B8B151T_cbcl", "151T8B8B151T"),
        ("synthetic/cbcl_ok", "24T"),
        ("synthetic/cbcl_barcodes", "4T8B8B4T"),
    ] {
        let bc = basecalls(folder);
        let structure = rs(structure);
        let factory = Factory::new(&bc, None, 1, &structure, &HISEQX_TYPES).expect(folder);
        let got = clusters(&factory, None).expect(folder);
        let want = cbcl_direct(&bc, &structure, factory.tiles());
        assert!(!want.is_empty(), "{folder}");
        assert_eq!(got, want, "{folder}");
    }
}

/// R12: each `(surface, cycle)` CBCL header is read once per lane: 2
/// surfaces of 24 cycles give 48 reads for the 3 tiles of
/// `synthetic/cbcl_barcodes`, where W35's `tile_blocks` read 144.
#[test]
fn cbcl_header_read_once() {
    let bc = basecalls("synthetic/cbcl_barcodes");
    let structure = rs("4T8B8B4T");
    let factory = Factory::new(
        &bc,
        None,
        1,
        &structure,
        &[DataType::BaseCalls, DataType::PF],
    )
    .expect("factory");
    assert_eq!(factory.tiles(), [1101, 1102, 2101]);
    assert_eq!(factory.cbcl_header_reads(), 0);
    let rows = clusters(&factory, None).expect("clusters");
    assert!(!rows.is_empty());
    assert_eq!(factory.cbcl_header_reads(), 2 * 24);
    clusters(&factory, None).expect("again");
    assert_eq!(factory.cbcl_header_reads(), 2 * 24);
}

/// R22: the BCL low-quality bytes of `synthetic/bcl_low_quality` (raw 1 and
/// 2 are quality 0, raw 7 quality 1), Picard's exit-1 sentence.
#[test]
fn provider_low_quality_tally() {
    let bc = basecalls("synthetic/bcl_low_quality");
    let factory = Factory::new(
        &bc,
        None,
        1,
        &rs("4T4B4T"),
        &[DataType::BaseCalls, DataType::PF],
    )
    .expect("factory");
    let tally = LowQualityTally::new();
    clusters(&factory, Some(&tally)).expect("clusters");
    assert_eq!(tally.counts(), [2, 1]);
    assert_eq!(
        message(tally.check(1)),
        "Found BCL qualities that fell beneath minimum threshold of 2: quality 0 observed 2 times; quality 1 observed 1 times."
    );
}

/// PF, Position and Barcodes on a BCL lane read no BCL file: the clusters
/// follow the positions, the barcodes the tile's `_barcode.txt.gz`.
#[test]
fn provider_bcl_barcodes() {
    let root = scratch("bcl_barcodes");
    copy_tree(
        &data().join("CollectIlluminaBasecallingMetrics/25T8B25T"),
        &root,
    );
    for entry in fs::read_dir(root.join("Data/Intensities/BaseCalls/L001")).expect("lane") {
        let path = entry.expect("entry").path();
        if path.is_dir() {
            fs::remove_dir_all(path).expect("remove cycle");
        }
    }
    let bc = root.join("Data/Intensities/BaseCalls");
    let types = [DataType::PF, DataType::Position, DataType::Barcodes];
    let factory = Factory::new(&bc, None, 1, &rs("25T8B25T"), &types).expect("factory");
    let rows = clusters(&factory, None).expect("clusters");
    let mut reader =
        BarcodeFileReader::open(&bc.join("s_1_1101_barcode.txt.gz"), 1_000).expect("barcodes");
    let mut want = Vec::new();
    while let Some(barcode) = reader.next_barcode().expect("line") {
        want.push(barcode);
    }
    let got: Vec<Option<String>> = rows.iter().map(|r| r.6.clone()).collect();
    assert_eq!(got, want);
    assert!(rows.iter().all(|r| r.1.is_empty()));
    assert!(got.iter().any(Option::is_some) && got.iter().any(Option::is_none));
    let other = Factory::new(
        &bc,
        Some(&root.join("barcodes_dir")),
        1,
        &rs("25T8B25T"),
        &types,
    )
    .expect("barcodes_dir");
    assert_eq!(clusters(&other, None).expect("clusters").len(), rows.len());

    // R21: a barcode file of another length fails with a named error.
    let lines: Vec<String> = (0..rows.len() - 1)
        .map(|_| "A Y ACGTACGT 0 1".to_owned())
        .collect();
    let file = bc.join("s_1_1101_barcode.txt.gz");
    fs::remove_file(&file).expect("remove");
    let short = bc.join("s_1_1101_barcode.txt");
    fs::write(&short, lines.join("\n")).expect("short");
    let factory = Factory::new(&bc, None, 1, &rs("25T8B25T"), &types).expect("factory");
    assert!(message(clusters(&factory, None)).contains(&format!(
        "holds {} lines, the position file more clusters",
        rows.len() - 1
    )));
    let lines: Vec<String> = (0..rows.len() + 1)
        .map(|_| "A Y ACGTACGT 0 1".to_owned())
        .collect();
    fs::write(&short, lines.join("\n")).expect("long");
    assert!(message(clusters(&factory, None)).contains("holds more lines than the tile's"));
}

/// A CBCL lane reads barcode files only when asked: a tile without one has
/// no barcode, a short file fails, extra lines are ignored.
#[test]
fn provider_cbcl_barcodes() {
    let root = scratch("cbcl_barcodes");
    copy_tree(&data().join("synthetic/cbcl_barcodes"), &root);
    let bc = root.join("Data/Intensities/BaseCalls");
    let line = "ACGTACGTTGCATGCA Y ACGTACGTTGCATGCA 0 1";
    fs::write(bc.join("s_1_1101_barcode.txt"), [line; 30].join("\n")).expect("long");
    fs::write(bc.join("s_1_1102_barcode.txt"), [line; 5].join("\n")).expect("short");
    let structure = rs("4T8B8B4T");
    let types = [DataType::BaseCalls, DataType::PF];
    let plain = Factory::new(&bc, None, 1, &structure, &types).expect("factory");
    assert!(
        clusters(&plain, None)
            .expect("clusters")
            .iter()
            .all(|r| r.6.is_none())
    );
    let reading = Factory::new(&bc, None, 1, &structure, &types)
        .expect("factory")
        .read_cbcl_barcodes(true);
    let mut first = reading.open(1101, None).expect("1101");
    let mut n = 0;
    while let Some(c) = first.next_cluster().expect("cluster") {
        assert_eq!(c.barcode.as_deref(), Some("ACGTACGTTGCATGCA"));
        n += 1;
    }
    assert!(n > 5, "{n}");
    let mut none = reading.open(2101, None).expect("2101");
    while let Some(c) = none.next_cluster().expect("cluster") {
        assert_eq!(c.barcode, None);
    }
    assert!(message(clusters(&reading, None)).contains("NoSuchElementException: tile 1102"));
}

/// `run_tiles` keeps tile order whatever the pool.
#[test]
fn run_tiles_in_tile_order() {
    let tiles = [1101, 1102, 1201, 2101, 2102];
    for pool in [1, 2, 8] {
        let got: Vec<i32> = run_tiles(&tiles, pool, |i, tile| {
            if i == 2 {
                Err(named("x"))
            } else {
                Ok(tile * 10)
            }
        })
        .into_iter()
        .map(|r| r.unwrap_or(-1))
        .collect();
        assert_eq!(got, [11010, 11020, -1, 21010, 21020]);
    }
}

/// A pool past `pass::MAX_THREADS` runs on at most that many threads and
/// keeps tile order.
#[test]
fn run_tiles_caps_the_pool() {
    let tiles: Vec<i32> = (0..2000).collect();
    let seen = std::sync::Mutex::new(std::collections::HashSet::new());
    let got: Vec<i32> = run_tiles(&tiles, 100_000, |_, tile| {
        seen.lock().unwrap().insert(std::thread::current().id());
        std::thread::yield_now();
        Ok(tile + 1)
    })
    .into_iter()
    .map(|r| r.unwrap_or(-1))
    .collect();
    assert_eq!(got, (1..2001).collect::<Vec<i32>>());
    let threads = seen.into_inner().unwrap().len();
    assert!(threads <= crate::pass::MAX_THREADS, "{threads} threads");
}

/// The factory's own refusals.
#[test]
fn factory_messages() {
    let bc = basecalls("25T8B25T");
    assert_eq!(
        message(Factory::new(&bc, None, 1, &rs("25T8B25T"), &[])),
        format!(
            "No data types have been specified for basecall output {}, lane 1",
            crate::illumina::java_path(&bc)
        )
    );
    assert!(
        message(Factory::new(
            &bc,
            None,
            1,
            &rs("25T8B25T"),
            &[DataType::Barcodes]
        ))
        .contains("following data types: Barcodes")
    );
}
