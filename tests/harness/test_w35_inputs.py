"""The W35 inputs: the synthetic run-folder writer (tests/concordance/run_folder.py) against the
bytes of Picard's test data, the committed tree (tests/data/illumina) against its manifest, and the
tier D folders of tests/concordance/illumina_inputs.py. No JVM, no cargo."""
import gzip
import hashlib
import struct
import subprocess
import sys
from pathlib import Path

import pytest

import illumina_inputs
import run_folder
from run_folder import CbclTile

ROOT = Path(__file__).resolve().parents[2]
TREE = ROOT / "tests" / "data" / "illumina"
SCRIPT = ROOT / "tests" / "data" / "make_illumina_fixtures.py"
CACHE = Path.home() / ".cache" / "bammetrics" / "picard-testdata" / "testdata" / "picard" / "illumina"
READER_TESTS = TREE / "readerTests"

sys.path.insert(0, str(ROOT / "tests" / "data"))
import make_illumina_fixtures  # noqa: E402


def tile_metrics_records_v2(data):
    return [struct.unpack_from("<HHHf", data, i) for i in range(2, len(data), 10)]


def test_tile_metrics_v2_rewrites_a_picard_file_byte_for_byte(tmp_path):
    source = TREE / "tileRuns" / "A67HY" / "InterOp" / "TileMetricsOut.bin"
    data = source.read_bytes()
    assert data[:2] == b"\x02\x0a"
    run_folder.tile_metrics_v2(tmp_path / "t.bin", tile_metrics_records_v2(data))
    assert (tmp_path / "t.bin").read_bytes() == data


def test_filter_file_equals_the_passing_fixture(tmp_path):
    data = (READER_TESTS / "pf_passing.filter").read_bytes()
    pf = [b == 1 for b in data[12:]]
    run_folder.filter_file(tmp_path / "f", pf)
    assert (tmp_path / "f").read_bytes() == data


def test_locs_rewrites_a_fixture(tmp_path):
    data = (READER_TESTS / "s_1_6.locs").read_bytes()
    count = struct.unpack_from("<I", data, 8)[0]
    xy = [struct.unpack_from("<ff", data, 12 + 8 * i) for i in range(count)]
    run_folder.locs(tmp_path / "l", xy)
    assert (tmp_path / "l").read_bytes() == data


@pytest.mark.parametrize("name", ["s_3_2102.clocs", "s_3_2102.clocs"])
def test_clocs_rewrites_a_fixture(tmp_path, name):
    data = (READER_TESTS / name).read_bytes()
    num_bins, xy = run_folder.clocs_decode(data)
    run_folder.clocs(tmp_path / "c", xy, num_bins=num_bins)
    assert (tmp_path / "c").read_bytes() == data


def test_clocs_bins_are_row_major_and_a_bin_keeps_its_clusters_together(tmp_path):
    xy = [(30.0, 5.0), (5.0, 5.0), (5.5, 6.0)]
    run_folder.clocs(tmp_path / "c", xy)
    num_bins, back = run_folder.clocs_decode((tmp_path / "c").read_bytes())
    assert num_bins == 2
    assert back == [(5.0, 5.0), (5.5, 6.0), (30.0, 5.0)]


def test_pos_txt_rewrites_a_fixture(tmp_path):
    data = (READER_TESTS / "s_1_1101_pos.txt").read_bytes()
    xy = [tuple(float(v) for v in line.split()) for line in data.decode().splitlines()]
    run_folder.pos_txt(tmp_path / "p", xy)
    assert (tmp_path / "p").read_bytes() == data


def test_bcl_rewrites_a_fixture(tmp_path):
    data = (READER_TESTS / "bcl_passing.bcl").read_bytes()
    run_folder.bcl(tmp_path / "b", run_folder.bcl_decode(data))
    assert (tmp_path / "b").read_bytes() == data


def test_bcl_gz_is_a_gzip_of_the_plain_file(tmp_path):
    calls = [("A", 30), ("N", 0), ("T", 2), ("G", 63)]
    run_folder.bcl(tmp_path / "plain", calls)
    run_folder.bcl(tmp_path / "gz", calls, gz=True)
    assert gzip.decompress((tmp_path / "gz").read_bytes()) == (tmp_path / "plain").read_bytes()
    assert (tmp_path / "plain").read_bytes() == struct.pack("<I", 4) + bytes([30 << 2, 0, 2 << 2 | 3, 63 << 2 | 2])


def test_cbcl_header_equals_the_fixture_header(tmp_path):
    data = (READER_TESTS / "cbcls" / "C1.1" / "L001_1.cbcl").read_bytes()
    header_size = struct.unpack_from("<I", data, 2)[0]
    assert header_size == 0x51
    tiles = [CbclTile(1101, [1, 2, 3, 4]), CbclTile(1102, [5, 6, 7, 8])]
    run_folder.cbcl(tmp_path / "c.cbcl", tiles, pf_excluded=True)
    written = (tmp_path / "c.cbcl").read_bytes()
    # The header holds each block's compressed size, and the fixture's blocks were gzipped with
    # another time stamp and level: compare it with those two fields taken from the fixture.
    fixture_header = bytearray(data[:header_size])
    mine = bytearray(written[:header_size])
    for offset in (0x3c, 0x4c):
        assert fixture_header[offset:offset + 4] == struct.pack("<I", 22)
        mine[offset:offset + 4] = struct.pack("<I", 22)
    assert bytes(mine) == bytes(fixture_header)


def test_cbcl_blocks_hold_nibbles_low_first_and_the_sizes_add_up(tmp_path):
    tiles = [CbclTile(1101, [0x1, 0x2, 0x7]), CbclTile(2101, [])]
    run_folder.cbcl(tmp_path / "c.cbcl", tiles)
    data = (tmp_path / "c.cbcl").read_bytes()
    header_size = struct.unpack_from("<I", data, 2)[0]
    assert header_size == 6 + 2 + 4 + 4 * 8 + 4 + 2 * 16 + 1
    tile, clusters, uncompressed, compressed = struct.unpack_from("<IIII", data, header_size - 1 - 32)
    assert (tile, clusters, uncompressed) == (1101, 3, 2)
    assert struct.unpack_from("<IIII", data, header_size - 1 - 16) == (2101, 0, 0, 0)
    assert len(data) == header_size + compressed
    assert gzip.decompress(data[header_size:]) == bytes([0x21, 0x07])


def test_tile_metrics_v3_and_empirical_phasing_layouts(tmp_path):
    run_folder.tile_metrics_v3(tmp_path / "t", 1.5, [(2, 70000, "t", 100.0, 90.0), (2, 70000, "r", 1, 99.5)])
    data = (tmp_path / "t").read_bytes()
    assert data[:2] == b"\x03\x0f" and struct.unpack_from("<f", data, 2)[0] == 1.5
    assert len(data) == 6 + 30
    assert struct.unpack_from("<HIBff", data, 6) == (2, 70000, ord("t"), 100.0, 90.0)
    assert struct.unpack_from("<HIBIf", data, 21) == (2, 70000, ord("r"), 1, 99.5)
    run_folder.empirical_phasing(tmp_path / "e", [(1, 2101, 7, 0.25, 0.5)])
    assert (tmp_path / "e").read_bytes() == b"\x02\x10" + struct.pack("<HIHff", 1, 2101, 7, 0.25, 0.5)


@pytest.mark.skipif(not (CACHE / "IlluminaLaneMetricsCollectorTest" / "tileRuns" / "NovaSeq").is_dir(),
                    reason="Picard test data not fetched")
def test_v3_and_phasing_rewrite_the_novaseq_fixture(tmp_path):
    base = CACHE / "IlluminaLaneMetricsCollectorTest" / "tileRuns" / "NovaSeq" / "InterOp"
    data = (base / "C25.1" / "TileMetricsOut.bin").read_bytes()
    density = struct.unpack_from("<f", data, 2)[0]
    records = []
    for i in range(6, len(data), 15):
        lane, tile, code = struct.unpack_from("<HIB", data, i)
        if chr(code) == "r":
            first = struct.unpack_from("<I", data, i + 7)[0]
            second = struct.unpack_from("<f", data, i + 11)[0]
        else:
            first, second = struct.unpack_from("<ff", data, i + 7)
        records.append((lane, tile, chr(code), first, second))
    run_folder.tile_metrics_v3(tmp_path / "t", density, records)
    assert (tmp_path / "t").read_bytes() == data
    phasing = (base / "C1.1" / "EmpiricalPhasingMetricsOut.bin").read_bytes()
    run_folder.empirical_phasing(tmp_path / "e", [struct.unpack_from("<HIHff", phasing, i)
                                                  for i in range(2, len(phasing), 16)])
    assert (tmp_path / "e").read_bytes() == phasing


def test_run_info_names_every_read(tmp_path):
    run_folder.run_info(tmp_path / "RunInfo.xml", [(1, 25, False), (2, 8, True)], Id="x")
    text = (tmp_path / "RunInfo.xml").read_text()
    assert '<Run Id="x">' in text
    assert '<Read Number="1" NumCycles="25" IsIndexedRead="N" />' in text
    assert '<Read Number="2" NumCycles="8" IsIndexedRead="Y" />' in text


def test_read_structure_and_cycle_count():
    assert run_folder.read_structure("25T8B25T") == [(25, "T"), (8, "B"), (25, "T")]
    assert run_folder.total_cycles("25T8B8B25T") == 66
    with pytest.raises(AssertionError):
        run_folder.read_structure("25X")


def test_hiseq_folder_has_one_file_per_cycle_and_tile_and_is_deterministic(tmp_path):
    a = run_folder.hiseq_folder(tmp_path / "a", "4T2B4T", {1: [1101, 1201], 2: [2101]}, 12, positions="locs", seed=5)
    b = run_folder.hiseq_folder(tmp_path / "b", "4T2B4T", {1: [1101, 1201], 2: [2101]}, 12, positions="locs", seed=5)
    names = sorted(p.relative_to(tmp_path / "a") for p in (tmp_path / "a").rglob("*") if p.is_file())
    assert names == sorted(p.relative_to(tmp_path / "b") for p in (tmp_path / "b").rglob("*") if p.is_file())
    assert all((tmp_path / "a" / n).read_bytes() == (tmp_path / "b" / n).read_bytes() for n in names)
    assert len([n for n in names if n.suffix == ".bcl"]) == 10 * 3
    assert a == tmp_path / "a" / "Data" / "Intensities" / "BaseCalls"
    assert (a / "L002" / "C10.1" / "s_2_2101.bcl").is_file()
    assert (tmp_path / "a" / "Data" / "Intensities" / "L001" / "s_1_1201.locs").is_file()
    assert (tmp_path / "a" / "InterOp" / "TileMetricsOut.bin").read_bytes()[:2] == b"\x02\x0a"


def test_cbcl_folder_puts_tiles_on_their_surface(tmp_path):
    base = run_folder.cbcl_folder(tmp_path, "3T1B", 1, [1101, 1102, 2101], 2, 10, pf_excluded=False, seed=2)
    first = (base / "L001" / "C1.1" / "L001_1.cbcl").read_bytes()
    second = (base / "L001" / "C1.1" / "L001_2.cbcl").read_bytes()
    assert struct.unpack_from("<I", first, 0x2c)[0] == 2
    assert struct.unpack_from("<I", second, 0x2c)[0] == 1
    for data in (first, second):
        header = struct.unpack_from("<I", data, 2)[0]
        sizes = []
        tiles = struct.unpack_from("<I", data, 0x2c)[0]
        for k in range(tiles):
            sizes.append(struct.unpack_from("<I", data, 0x30 + 16 * k + 12)[0])
        assert len(data) == header + sum(sizes)
    assert (tmp_path / "Data" / "Intensities" / "s.locs").is_file()
    assert (base / "L001" / "s_1_2101.filter").is_file()


def test_bad_size_grows_one_file_by_a_byte(tmp_path):
    good = run_folder.cbcl_folder(tmp_path / "g", "2T", 1, [1101], 1, 8, seed=3)
    bad = run_folder.cbcl_folder(tmp_path / "b", "2T", 1, [1101], 1, 8, seed=3, bad_size=True)
    one = (good / "L001" / "C1.1" / "L001_1.cbcl").read_bytes()
    two = (bad / "L001" / "C1.1" / "L001_1.cbcl").read_bytes()
    assert two == one + b"\x00"
    assert (good / "L001" / "C2.1" / "L001_1.cbcl").read_bytes() == (bad / "L001" / "C2.1" / "L001_1.cbcl").read_bytes()


# --- the committed tree --------------------------------------------------------------------


def committed_files():
    return sorted(p for p in TREE.rglob("*") if p.is_file())


def test_committed_tree_is_under_one_mebibyte():
    assert sum(p.stat().st_size for p in committed_files()) < 1 << 20


W36_BARCODE_FOLDERS = ("151T8B8B151T_cbcl", "CollectIlluminaBasecallingMetrics", "barcode_params", "synthetic")


def test_committed_tree_holds_no_dropped_kind():
    for path in committed_files():
        name = path.name
        assert not name.startswith("._"), path
        assert not name.endswith((".bak", ".sam", ".fastq", ".fq", ".fastq.gz")), path
        if not path.relative_to(TREE).parts[0] in W36_BARCODE_FOLDERS:  # wave W36 commits barcode files
            assert not name.endswith("_barcode.txt.gz"), path
    assert committed_files()


def test_copied_files_match_the_manifest():
    for relative, sha in make_illumina_fixtures.MANIFEST.items():
        assert hashlib.sha256((TREE / relative).read_bytes()).hexdigest() == sha, relative


def test_every_bcl_folder_has_a_tile_metrics_file():
    for base_calls in TREE.rglob("BaseCalls"):
        if any(base_calls.glob("L*/C*/*.bcl*")):
            run = base_calls.parents[2]
            assert (run / "InterOp" / "TileMetricsOut.bin").read_bytes()[:2] == b"\x02\x0a", run


def test_committed_basecalls_paths_are_deeper_than_three_components():
    for base_calls in TREE.rglob("BaseCalls"):
        assert len(base_calls.relative_to(TREE).parts) > 3, base_calls


def test_named_synthetic_folders_exist():
    for name in ("cbcl_ok", "cbcl_bad_size", "cbcl_pf_only", "bcl_gap", "bcl_eamss", "lane_v3"):
        assert (TREE / "synthetic" / name).is_dir(), name


@pytest.mark.skipif(not CACHE.is_dir(), reason="Picard test data not fetched")
def test_the_generator_reproduces_the_committed_tree(tmp_path):
    first = make_illumina_fixtures.write_tree(tmp_path / "one", CACHE)
    second = make_illumina_fixtures.write_tree(tmp_path / "two", CACHE)
    assert first == second
    for relative in first:
        assert (tmp_path / "one" / relative).read_bytes() == (TREE / relative).read_bytes(), relative
    assert sorted(first) == sorted(str(p.relative_to(TREE)) for p in committed_files())


def test_the_script_runs_from_a_command_line_without_the_cache_only_to_verify():
    done = subprocess.run([sys.executable, str(SCRIPT), "--verify"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


# --- the tier D folders --------------------------------------------------------------------


def test_write_all_writes_every_named_folder(tmp_path):
    folders = illumina_inputs.write_all(tmp_path)
    assert set(folders) == set(illumina_inputs.NAMES)
    for name, path in folders.items():
        assert path.is_dir() and any(path.rglob("*")), name
    assert (tmp_path / illumina_inputs.STAMP_FILE).read_text().strip() == illumina_inputs.STAMP


def test_the_stamp_changes_with_either_script(tmp_path):
    base = illumina_inputs.script_stamp()
    assert base == illumina_inputs.STAMP
    assert illumina_inputs.script_stamp(run_folder_text="# changed\n") != base
    assert illumina_inputs.script_stamp(inputs_text="# changed\n") != base


def test_tier_d_folders_are_deterministic(tmp_path):
    a = illumina_inputs.write_all(tmp_path / "a")
    b = illumina_inputs.write_all(tmp_path / "b")
    for name in a:
        files_a = sorted(p.relative_to(a[name]) for p in a[name].rglob("*") if p.is_file())
        files_b = sorted(p.relative_to(b[name]) for p in b[name].rglob("*") if p.is_file())
        assert files_a == files_b, name
        for f in files_a:
            assert (a[name] / f).read_bytes() == (b[name] / f).read_bytes(), (name, f)


def test_the_colliding_lane_tile_keys_collide_in_a_java_hash_map():
    lane4, lane20 = illumina_inputs.COLLIDING
    assert illumina_inputs.java_bucket(f"4:{lane4}") == illumina_inputs.java_bucket(f"20:{lane20}")
    assert illumina_inputs.java_string_hash("Aa") == illumina_inputs.java_string_hash("BB") == 2112
    assert illumina_inputs.java_string_hash("4:1101") == 1543788455
