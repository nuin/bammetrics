use std::fs;
use std::path::{Path, PathBuf};

use super::*;
use crate::vcf::VcfLines;

/// `tests/data/vcf_tools/idx`: VCFs and the `.idx` Picard 3.5.0 wrote for
/// each (`make_vcf_tools_fixtures.py --idx`).
fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/vcf_tools/idx")
        .join(name)
}

/// The index bytes with the URI, the file size and the time cut out, and
/// those three.
fn masked(bytes: &[u8]) -> (Vec<u8>, String, i64, i64) {
    let uri_end = 12 + bytes[12..].iter().position(|&b| b == 0).expect("a URI");
    let uri = String::from_utf8_lossy(&bytes[12..uri_end]).into_owned();
    let number = |at: usize| i64::from_le_bytes(bytes[at..at + 8].try_into().expect("8 bytes"));
    let size = number(uri_end + 1);
    let time = number(uri_end + 9);
    let mut rest = bytes[..12].to_vec();
    rest.extend_from_slice(&bytes[uri_end + 17..]);
    (rest, uri, size, time)
}

/// Our index of the VCF Picard wrote, compared with Picard's masked; the
/// type it holds.
fn same_as_picard(name: &str) -> i32 {
    let vcf = fixture(name);
    let picard = fs::read(fixture(&format!("{name}.idx"))).expect("Picard's .idx");
    let header = VcfLines::open(&vcf).expect("opens").header().clone();
    let dir =
        std::env::temp_dir().join(format!("bammetrics-tribble-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch");
    let target = dir.join(format!("{name}.idx"));
    let file = write_index(&vcf, &vcf, header.dictionary(), &target).expect("indexes");
    file.commit().expect("renames");
    let ours = fs::read(&target).expect("our .idx");
    let (ours_rest, uri, size, time) = masked(&ours);
    let (picard_rest, ..) = masked(&picard);
    assert_eq!(
        ours_rest, picard_rest,
        "{name}: the index differs from Picard's"
    );
    assert_eq!(
        uri,
        crate::create_sequence_dictionary::file_uri(&vcf).unwrap()
    );
    let metadata = fs::metadata(&vcf).expect("the VCF");
    assert_eq!(size, metadata.len() as i64);
    assert_eq!(time, mtime_ms(&metadata));
    let _ = fs::remove_dir_all(&dir);
    i32::from_le_bytes(ours[4..8].try_into().unwrap())
}

#[test]
fn calls3_index_equals_picard_masked() {
    assert_eq!(same_as_picard("calls.vcf"), INTERVAL_TREE);
}

#[test]
fn linear_index_of_sparse_records_equals_picard_masked() {
    assert_eq!(same_as_picard("sparse.vcf"), LINEAR);
}

#[test]
fn interval_tree_chosen_for_dense_contig() {
    assert_eq!(same_as_picard("dense.vcf"), INTERVAL_TREE);
}

#[test]
fn out_of_order_records_are_indexed_as_picard_indexes_them() {
    assert_eq!(same_as_picard("ooo.vcf"), LINEAR);
}

#[test]
fn empty_vcf_index() {
    assert_eq!(same_as_picard("empty.vcf"), INTERVAL_TREE);
}

#[test]
fn running_stat_is_htsjdks() {
    let mut stat = RunningStat::default();
    assert_eq!((stat.mean(), stat.variance()), (0.0, 0.0));
    for x in [1.0, 2.0, 2.0, 7.0] {
        stat.push(x);
    }
    assert_eq!(stat.mean(), 3.0);
    assert_eq!(stat.variance(), 22.0 / 3.0);
}

#[test]
fn interval_tree_keeps_htsjdks_shape() {
    // Ascending starts: the red-black rotations put 2 at the root of 1..=5.
    let mut tree = IntervalTree::new();
    for start in 1..=5 {
        tree.insert(Interval {
            start,
            end: start,
            offset: 0,
            size: 0,
        });
    }
    let order: Vec<i32> = tree.pre_order().iter().map(|i| i.start).collect();
    assert_eq!(order, [2, 1, 4, 3, 5]);
    // An equal start goes left.
    let mut tree = IntervalTree::new();
    for end in [10, 20] {
        tree.insert(Interval {
            start: 5,
            end,
            offset: 0,
            size: 0,
        });
    }
    let ends: Vec<i32> = tree.pre_order().iter().map(|i| i.end).collect();
    assert_eq!(ends, [10, 20]);
}

#[test]
fn linear_bins_merge_until_a_block_is_too_dense() {
    // 300 features of 10 bytes in bin 0, one in each of the next 3 bins:
    // bin 0 holds over 100 average features, so nothing merges.
    let mut creator = LinearCreator::default();
    let mut offset = 0;
    for start in 1..=300 {
        creator.add(b"c", start, start, offset);
        offset += 10;
    }
    for start in [2001, 4001, 6001] {
        creator.add(b"c", start, start, offset);
        offset += 10;
    }
    let chrs = creator.finish(offset).expect("finishes");
    assert_eq!(chrs[0].bin_width, BIN_WIDTH);
    assert_eq!(chrs[0].blocks.len(), 4);
}
