"""The W36 inputs: the barcode additions of the run-folder writer (tests/concordance/run_folder.py,
public sources only), the new rows of the committed tree (tests/data/illumina) against
tests/data/illumina_w36_manifest.json, and the barcode tier D folders of
tests/concordance/illumina_inputs.py. No JVM, no cargo."""
import bz2
import gzip
import hashlib
import json
import struct
import sys
from pathlib import Path

import pytest

import illumina_inputs
import run_folder

ROOT = Path(__file__).resolve().parents[2]
TREE = ROOT / "tests" / "data" / "illumina"
CACHE = Path.home() / ".cache" / "bammetrics" / "picard-testdata" / "testdata" / "picard" / "illumina"
sys.path.insert(0, str(ROOT / "tests" / "data"))
import make_illumina_fixtures  # noqa: E402

BARCODES = ["ACGTACGTTGCATGCA", "ACGTACCTTGCATGAA", "CATGCATGGTACGTAA", "TTAACCGGAATTCCGG"]
RS = "3T8B8B3T"
PLAN = ["exact", "mm1", "mm2", "tie", "nocall1", "nocall2", "nocall3", "allN", "lowq", "eamss_tail", "random"]


def distance(a, b):
    return sum(x != y for x, y in zip(a, b))


def b_text(base_calls, rs, lane, tile, count):
    """The B bases of every cluster of a BCL tile, read back from the cycle files."""
    cycles = run_folder.b_cycles(rs)
    columns = []
    for cycle in cycles:
        data = (base_calls / f"L{lane:03d}" / f"C{cycle}.1" / f"s_{lane}_{tile}.bcl").read_bytes()
        assert struct.unpack_from("<I", data)[0] == count
        columns.append(run_folder.bcl_decode(data))
    return ["".join(column[i][0] for column in columns) for i in range(count)]


def b_qualities(base_calls, rs, lane, tile, count):
    cycles = run_folder.b_cycles(rs)
    columns = [run_folder.bcl_decode((base_calls / f"L{lane:03d}" / f"C{c}.1" / f"s_{lane}_{tile}.bcl").read_bytes())
               for c in cycles]
    return [[column[i][1] for column in columns] for i in range(count)]


# --- bcl_byte ------------------------------------------------------------------------------


def test_bcl_byte_refuses_an_a_of_quality_zero_and_takes_the_other_low_bytes():
    with pytest.raises(ValueError):
        run_folder.bcl_byte("A", 0)
    assert [run_folder.bcl_byte(b, 0) for b in "CGT"] == [1, 2, 3]
    assert [run_folder.bcl_byte(b, 1) for b in "ACGT"] == [4, 5, 6, 7]
    assert run_folder.bcl_byte("N", 0) == 0
    with pytest.raises(ValueError):
        run_folder.bcl_byte("A", 64)


def test_bcl_decode_round_trips_the_low_quality_bytes(tmp_path):
    calls = [("C", 0), ("G", 0), ("T", 1), ("A", 1), ("N", 0)]
    run_folder.bcl(tmp_path / "b", calls)
    assert run_folder.bcl_decode((tmp_path / "b").read_bytes()) == calls


def test_read_structure_takes_m_segments():
    assert run_folder.read_structure("4T2M8B4T") == [(4, "T"), (2, "M"), (8, "B"), (4, "T")]
    assert run_folder.b_cycles("4T2M8B4T") == list(range(7, 15))
    assert run_folder.b_cycles("4T4B4B4B4T") == list(range(5, 17))
    assert run_folder.b_cycles("2T3B2T3B") == [3, 4, 5, 8, 9, 10]


# --- barcode_calls -------------------------------------------------------------------------


def test_barcode_calls_plants_each_plan_item_in_the_b_cycles(tmp_path):
    hook = run_folder.barcode_calls(BARCODES, PLAN, 7, RS)
    base = run_folder.hiseq_folder(tmp_path, RS, {1: [1101]}, 44, positions=None, seed=3, calls=hook)
    read = b_text(base, RS, 1, 1101, 44)
    assert read == hook.planted(1101, 44)
    plan = hook.plan_of(1101, 44)
    assert plan == [PLAN[i % len(PLAN)] for i in range(44)]
    for i, (item, bases) in enumerate(zip(plan, read)):
        k = (i // len(PLAN) + i) % len(BARCODES)
        barcode, other = BARCODES[k], BARCODES[(k + 1) % len(BARCODES)]
        if item == "exact" or item in ("lowq", "eamss_tail"):
            assert bases == barcode
        elif item in ("mm1", "mm2"):
            assert distance(bases, barcode) == int(item[-1])
        elif item == "tie":
            assert distance(bases, barcode) == distance(bases, other) >= 1
            assert bases != barcode and bases != other
        elif item.startswith("nocall"):
            assert bases.count("N") == int(item[-1])
            assert distance(bases.replace("N", "x"), barcode) == int(item[-1])
        elif item == "allN":
            assert bases == "N" * 16


def test_barcode_calls_qualities_for_lowq_and_the_eamss_tail(tmp_path):
    hook = run_folder.barcode_calls(BARCODES, PLAN, 7, RS)
    base = run_folder.hiseq_folder(tmp_path, RS, {1: [1101]}, 44, positions=None, seed=3, calls=hook)
    qualities = b_qualities(base, RS, 1, 1101, 44)
    for i, item in enumerate(hook.plan_of(1101, 44)):
        if item == "lowq":
            assert qualities[i] == [run_folder.LOW_QUALITY if at % 2 == 0 else run_folder.GOOD_QUALITY
                                    for at in range(16)]
        elif item == "eamss_tail":
            assert qualities[i][:13] == [run_folder.GOOD_QUALITY] * 13 and qualities[i][13:] == [5, 6, 7]
        elif item in ("exact", "mm1", "tie"):
            assert set(qualities[i]) == {run_folder.GOOD_QUALITY}


def test_barcode_calls_leaves_the_template_cycles_random_and_is_deterministic(tmp_path):
    a = run_folder.barcode_calls(BARCODES, PLAN, 7, RS)
    b = run_folder.barcode_calls(BARCODES, PLAN, 7, RS)
    assert a(1101, 1, 20) == b(1101, 1, 20) == b(1101, 1, 20)
    assert a(1101, 1, 20) != a(1101, 2, 20)
    assert a(1101, 1, 20) != a(1102, 1, 20)
    assert a.planted(1101, 20) == b.planted(1101, 20)
    assert run_folder.barcode_calls(BARCODES, PLAN, 8, RS).planted(1101, 44) != a.planted(1101, 44)


def test_barcode_calls_refuses_a_barcode_of_the_wrong_length_and_an_unknown_item():
    with pytest.raises(AssertionError):
        run_folder.barcode_calls(["ACGT"], ["exact"], 1, RS)
    with pytest.raises(AssertionError):
        run_folder.barcode_calls(BARCODES, ["exactly"], 1, RS)


def test_a_tie_needs_barcodes_an_even_distance_apart():
    odd = run_folder.barcode_calls(["AAAAAAAA", "AAAAAAAT"], ["tie"], 1, "8B")
    with pytest.raises(AssertionError):
        odd.planted(1101, 2)


def test_cbcl_folder_stores_the_planted_calls_in_nibbles(tmp_path):
    rs = "2T8B2T"
    barcodes = ["ACGTACGT", "TTGGCCAA"]
    hook = run_folder.barcode_calls(barcodes, ["exact", "nocall2", "mm1"], 9, rs)
    base = run_folder.cbcl_folder(tmp_path, rs, 1, [1101, 1102], 1, 12, seed=4, calls=hook)
    for tile in (1101, 1102):
        got = [[None] * 8 for _ in range(12)]
        for at, cycle in enumerate(run_folder.b_cycles(rs)):
            data = (base / "L001" / f"C{cycle}.1" / "L001_1.cbcl").read_bytes()
            header = struct.unpack_from("<I", data, 2)[0]
            tiles = struct.unpack_from("<I", data, 0x2c)[0]
            offset, found = header, None
            for k in range(tiles):
                number, count, _, size = struct.unpack_from("<IIII", data, 0x30 + 16 * k)
                if number == tile:
                    found = gzip.decompress(data[offset:offset + size])
                offset += size
            for i in range(12):
                nibble = (found[i // 2] >> (4 * (i % 2))) & 15
                got[i][at] = "N" if nibble == 0 else "ACGT"[nibble & 3]
        assert ["".join(row) for row in got] == hook.planted(tile, 12)


def test_cbcl_nibble_uses_the_bins_and_keeps_a_off_the_no_call_nibble():
    assert run_folder.cbcl_nibble("N", 0) == 0
    assert run_folder.cbcl_nibble("A", 35) == 2 << 2 | 0
    assert run_folder.cbcl_nibble("A", 37) == 3 << 2 | 0
    assert run_folder.cbcl_nibble("C", 24) == 2 << 2 | 1
    assert run_folder.cbcl_nibble("G", 12) == 1 << 2 | 2
    assert run_folder.cbcl_nibble("T", 5) == 0 << 2 | 3
    assert run_folder.cbcl_nibble("A", 5) == 1 << 2 | 0


def test_hiseq_folder_can_write_no_position_file(tmp_path):
    base = run_folder.hiseq_folder(tmp_path, "2T", {1: [1101]}, 6, positions=None, seed=1)
    assert (base / "L001" / "s_1_1101.filter").is_file()
    assert not list((tmp_path / "Data" / "Intensities").rglob("*.clocs"))
    assert not list((tmp_path / "Data" / "Intensities").rglob("*.locs"))


def test_the_w35_hook_signature_still_works(tmp_path):
    base = run_folder.hiseq_folder(tmp_path, "3T", {1: [1101]}, 10, seed=1, calls=run_folder.eamss_calls)
    assert len(run_folder.bcl_decode((base / "L001" / "C1.1" / "s_1_1101.bcl").read_bytes())) == 10


# --- barcode_params and barcode_txt --------------------------------------------------------


def test_barcode_params_writes_comments_header_rows_and_empty_cells(tmp_path):
    run_folder.barcode_params(tmp_path / "p", ["barcode_sequence_1", "barcode_name", "library_name"],
                              [["ACGT", "n1", None], ["TTTT", None, "lib"], "# between", ""],
                              comments=["one", "two"])
    assert (tmp_path / "p").read_text() == (
        "# one\n# two\nbarcode_sequence_1\tbarcode_name\tlibrary_name\nACGT\tn1\t\nTTTT\t\tlib\n# between\n\n")


def test_barcode_params_crlf_and_repeated_labels(tmp_path):
    run_folder.barcode_params(tmp_path / "p", ["barcode_sequence_1", "barcode_sequence_1", "BARCODE_NAME_2"],
                              [["A", "C", "x"]], crlf=True)
    assert (tmp_path / "p").read_bytes() == b"barcode_sequence_1\tbarcode_sequence_1\tBARCODE_NAME_2\r\nA\tC\tx\r\n"


def test_barcode_txt_is_the_text_picard_writes_and_the_gz_inflates_to_it(tmp_path):
    lines = [("ACGTACGT", "Y", "ACGTACGT", 0, 5), ("NNNANNNN", "N", "attatcaa", 0, 0), ("NNNNNNNN", "Y", "", 8, 0)]
    run_folder.barcode_txt(tmp_path / "t.txt", lines)
    run_folder.barcode_txt(tmp_path / "t.txt.gz", lines, gz=True)
    text = (tmp_path / "t.txt").read_text()
    assert text == "ACGTACGT\tY\tACGTACGT\t0\t5\nNNNANNNN\tN\tattatcaa\t0\t0\nNNNNNNNN\tY\t\t8\t0\n"
    assert gzip.decompress((tmp_path / "t.txt.gz").read_bytes()).decode() == text
    run_folder.barcode_bz2(tmp_path / "t.txt.bz2", lines)
    assert bz2.decompress((tmp_path / "t.txt.bz2").read_bytes()).decode() == text


# --- the committed rows --------------------------------------------------------------------

W35_FOLDERS = {
    "25T8B25T": "e72ac48dc395d7868ec1a4c73bbace0b797a8a1d12ebabd965aa7d7b5cc3ad83",
    "25T8B8B25T": "d2fc7a70607edf8f4dd849e322cb717d5b0bb356be43b1614015f3da760278bd",
    "25T8B8B25T_hiseqx": "e84208da2373467a104882da5ab4ca0e41f9dac166492b64c3fed98a3155b750",
}
W35_BYTES = 251192
NEW_FOLDERS = ["151T8B8B151T_cbcl", "CollectIlluminaBasecallingMetrics", "125T125T", "barcode_params",
               "synthetic/barcode_calls", "synthetic/bcl_low_quality", "synthetic/cbcl_barcodes",
               "synthetic/barcode_txt"]


def folder_hash(name):
    h = hashlib.sha256()
    for path in sorted(p for p in (TREE / name).rglob("*") if p.is_file()):
        h.update(str(path.relative_to(TREE / name)).encode() + b"\0" + hashlib.sha256(path.read_bytes()).digest())
    return h.hexdigest()


def test_the_w35_folders_keep_their_bytes_and_hold_no_barcode_file():
    for name, digest in W35_FOLDERS.items():
        assert folder_hash(name) == digest, name
        assert not [p for p in (TREE / name).rglob("*") if "barcode" in p.name], name


def test_added_bytes_are_under_150_kb():
    added = sum(p.stat().st_size for name in NEW_FOLDERS for p in (TREE / name).rglob("*") if p.is_file())
    assert 0 < added < 150_000, added
    total = sum(p.stat().st_size for p in TREE.rglob("*") if p.is_file())
    assert total < W35_BYTES + 150_000 and total < 1 << 20


def test_the_w36_manifest_matches_the_committed_rows():
    manifest = make_illumina_fixtures.w36_manifest()
    assert len(manifest["files"]) == 709 and len(manifest["derived"]) == 2
    for relative, digest in {**manifest["files"], **manifest["derived"]}.items():
        assert hashlib.sha256((TREE / relative).read_bytes()).hexdigest() == digest, relative
    assert make_illumina_fixtures.verify() == []


def test_the_new_cbcl_lane_holds_two_tiles_on_one_surface_each():
    base = TREE / "151T8B8B151T_cbcl" / "Data" / "Intensities" / "BaseCalls"
    assert len(list(base.glob("L001/C*.1/L001_*.cbcl"))) == 636
    assert sorted(p.name for p in base.glob("L001/*.filter")) == ["s_1_1101.filter", "s_1_1102.filter"]
    assert sorted(p.name for p in base.glob("*_barcode.txt.gz")) == ["s_1_1101_barcode.txt.gz", "s_1_1102_barcode.txt.gz"]
    assert not (base / "barcodes").exists()
    header = (base / "barcodeData.1").read_text().split("\n")[0]
    assert header == "barcode_name\tlibrary_name\tbarcode_sequence_1\tbarcode_sequence_2"


def test_the_cut_s_locs_holds_fifty_positions_with_its_header_count_rewritten():
    data = (TREE / "151T8B8B151T_cbcl" / "Data" / "Intensities" / "s.locs").read_bytes()
    assert len(data) == 12 + 8 * 50
    assert struct.unpack_from("<IfI", data) == (1, 1.0, 50)


def test_the_dual_barcode_file_is_library_params_with_picard_labels():
    params = (TREE / "barcode_params" / "25T8B8B25T.library.params").read_text().splitlines()
    dual = (TREE / "barcode_params" / "25T8B8B25T_dual.txt").read_text().splitlines()
    assert dual[0] == "barcode_sequence_1\tbarcode_sequence_2\tbarcode_name\tlibrary_name"
    assert len(dual) == len(params) == 65
    assert dual[1:] == ["\t".join(line.split("\t")) for line in params[1:]]
    assert params[0].split("\t") == ["BARCODE_1", "BARCODE_2", "SAMPLE_ALIAS", "LIBRARY_NAME"]


def test_the_basecalling_folder_is_whole():
    base = TREE / "CollectIlluminaBasecallingMetrics" / "25T8B25T" / "Data" / "Intensities" / "BaseCalls"
    assert len(list(base.glob("L001/C*.1/s_1_1101.bcl"))) == 58
    assert (base / "barcodeData.1").read_text().splitlines()[0] == "barcode_name\tlibrary_name\tbarcode_sequence_1"
    assert (base / "s_1_1101_barcode.txt.gz").is_file()
    assert (TREE / "CollectIlluminaBasecallingMetrics" / "25T8B25T" / "barcodes_dir" / "s_1_1101_barcode.txt.gz").is_file()


def test_the_125t125t_lanes_hold_filter_and_clocs_only():
    files = sorted(p.relative_to(TREE / "125T125T").as_posix() for p in (TREE / "125T125T").rglob("*") if p.is_file())
    assert files == ["Data/Intensities/BaseCalls/L001/s_1_1101.filter", "Data/Intensities/BaseCalls/L002/s_2_1101.filter",
                     "Data/Intensities/L001/s_1_1101.clocs", "Data/Intensities/L002/s_2_1101.clocs"]


def test_the_synthetic_barcode_folders_hold_their_planted_reads():
    base = TREE / "synthetic" / "barcode_calls" / "Data" / "Intensities" / "BaseCalls"
    hook = run_folder.barcode_calls(make_illumina_fixtures.PLAN_BARCODES, make_illumina_fixtures.PLAN, 361, "4T8B8B4T")
    assert b_text(base, "4T8B8B4T", 1, 1101, 44) == hook.planted(1101, 44)
    low = TREE / "synthetic" / "bcl_low_quality" / "Data" / "Intensities" / "BaseCalls" / "L001" / "C3.1" / "s_1_1101.bcl"
    raw = low.read_bytes()[4:]
    assert [raw[2], raw[5], raw[9]] == [1, 2, 7]
    assert all(raw[i] >= 8 or raw[i] == 0 for i in range(20) if i not in (2, 5, 9))
    txt = TREE / "synthetic" / "barcode_txt" / "Data" / "Intensities" / "BaseCalls"
    plain = (txt / "s_1_1101_barcode.txt").read_text().splitlines()
    assert plain[0].startswith("#") and len(plain) == 21
    assert gzip.decompress((txt / "s_1_1103_barcode.txt.gz").read_bytes()) == (txt / "s_1_1103_barcode.txt").read_bytes()
    assert not (txt / "s_1_1102_barcode.txt").exists()
    cbcl = TREE / "synthetic" / "cbcl_barcodes" / "Data" / "Intensities"
    assert (cbcl / "s.locs").is_file() and len(list(cbcl.glob("BaseCalls/L001/C*.1/L001_*.cbcl"))) == 48


@pytest.mark.skipif(not CACHE.is_dir(), reason="Picard test data not fetched")
def test_the_generator_twice_gives_the_same_w36_tree(tmp_path):
    first = make_illumina_fixtures.write_tree(tmp_path / "one", CACHE)
    second = make_illumina_fixtures.write_tree(tmp_path / "two", CACHE)
    assert first == second
    for relative in make_illumina_fixtures.w36_manifest()["files"]:
        assert first[relative] == hashlib.sha256((TREE / relative).read_bytes()).hexdigest()


# --- the tier D folders --------------------------------------------------------------------

W36_NAMES = ["bc_two_lanes", "bc_m_segments", "bc_read2", "bc_three_b", "bc_cbcl_tile", "bc_bz2", "bc_txt_short",
             "bc_txt_long"]


@pytest.fixture(scope="module")
def tier_d(tmp_path_factory):
    return illumina_inputs.write_all(tmp_path_factory.mktemp("tier_d"))


def test_write_all_writes_every_w36_folder(tier_d):
    for name in W36_NAMES:
        assert name in illumina_inputs.NAMES
        assert any(tier_d[name].rglob("*")), name


def test_two_lanes_hold_different_reads_under_their_own_seeds(tier_d):
    base = tier_d["bc_two_lanes"] / "Data" / "Intensities" / "BaseCalls"
    one = b_text(base, "4T8B4T", 1, 1101, 30)
    two = b_text(base, "4T8B4T", 2, 1101, 30)
    assert one != two
    assert (base / "L001" / "s_1_1102.filter").is_file() and (base / "L002" / "s_2_1101.filter").is_file()


def test_m_segments_move_the_b_cycles(tier_d):
    base = tier_d["bc_m_segments"] / "Data" / "Intensities" / "BaseCalls"
    hook = run_folder.barcode_calls(illumina_inputs.SINGLE_BARCODES, illumina_inputs.SINGLE_PLAN, 41 + 1, "4T2M8B4T")
    assert b_text(base, "4T2M8B4T", 1, 1101, 30) == hook.planted(1101, 30)
    assert len(list(base.glob("L001/C*.1/s_1_1101.bcl"))) == 18


def test_the_barcode_sits_in_the_third_segment_of_read2(tier_d):
    base = tier_d["bc_read2"] / "Data" / "Intensities" / "BaseCalls"
    assert run_folder.b_cycles("6T6T8B") == list(range(13, 21))
    hook = run_folder.barcode_calls(illumina_inputs.SINGLE_BARCODES, illumina_inputs.SINGLE_PLAN, 43, "6T6T8B")
    assert b_text(base, "6T6T8B", 1, 1101, 30) == hook.planted(1101, 30)
    assert not list((tier_d["bc_read2"] / "Data" / "Intensities").rglob("*.clocs"))


def test_three_b_reads_hold_a_24_base_barcode(tier_d):
    base = tier_d["bc_three_b"] / "Data" / "Intensities" / "BaseCalls"
    assert {len(x) for x in b_text(base, "4T4B4B4B4T", 1, 1101, 30)} == {12}


def test_the_cbcl_tile_has_a_barcode_file_for_one_tile_only(tier_d):
    base = tier_d["bc_cbcl_tile"] / "Data" / "Intensities" / "BaseCalls"
    assert (base / "s_1_1101_barcode.txt").is_file() and not (base / "s_1_1102_barcode.txt").exists()
    flags = (base / "L001" / "s_1_1101.filter").read_bytes()[12:]
    assert len((base / "s_1_1101_barcode.txt").read_text().splitlines()) == sum(flags)


def test_bz2_short_and_long_barcode_files(tier_d):
    base = lambda n: tier_d[n] / "Data" / "Intensities" / "BaseCalls"  # noqa: E731
    raw = (base("bc_bz2") / "s_1_1101_barcode.txt.bz2").read_bytes()
    assert raw[:3] == b"BZh" and len(bz2.decompress(raw).splitlines()) == 20
    assert len((base("bc_txt_short") / "s_1_1101_barcode.txt").read_text().splitlines()) == 15
    assert len((base("bc_txt_long") / "s_1_1101_barcode.txt").read_text().splitlines()) == 25
    for name in ("bc_bz2", "bc_txt_short", "bc_txt_long"):
        assert len((base(name) / "L001" / "s_1_1101.filter").read_bytes()) == 12 + 20


def test_the_stamp_names_the_w36_additions(tier_d):
    assert illumina_inputs.STAMP == illumina_inputs.script_stamp()
    assert json.dumps(sorted(illumina_inputs.NAMES)) == json.dumps(sorted(set(illumina_inputs.NAMES)))
