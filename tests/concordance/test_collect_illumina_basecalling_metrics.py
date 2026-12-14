"""CollectIlluminaBasecallingMetrics against Picard 3.5.0: the exit status and OUTPUT after its
header lines, or where the run fails, Picard's exception text in ours and no file written by
bammetrics. A departure names Picard's exit code and ours and the text ours prints.

Inputs: the committed folders of tests/data/illumina (data spike runs c1 to c12, k1 to k4, s2,
m1, m4), Picard's own ExtractIlluminaBarcodes output fed back through BARCODES_DIR, the
synthetic `barcode_txt` folder and the tier D folders of illumina_inputs.py, and the cached
25T8B8B25T, NovaSeq and MiSeq runs (s1, ns2, ms2, ms3), skipped when absent. The Picard face
without OUTPUT writes BASECALLS_DIR/LANE<lane>_basecalling_metrics in a scratch copy.
"""
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "CollectIlluminaBasecallingMetrics"
DATA = ROOT / "tests" / "data" / "illumina"
BASECALLS = Path("Data") / "Intensities" / "BaseCalls"
CIBM = DATA / "CollectIlluminaBasecallingMetrics" / "25T8B25T"
BD1 = CIBM / BASECALLS / "barcodeData.1"
DUAL = DATA / "barcode_params" / "25T8B8B25T_dual.txt"
PARAMS = DATA / "barcode_params" / "25T8B8B25T.library.params"
CBCL = DATA / "151T8B8B151T_cbcl"
CBCL_LIST = CBCL / BASECALLS / "barcodeData.1"
SINGLE = ["ACGTACGT", "TTGGCCAA", "GATTACAA", "CCATGGTT"]
TRIPLE = ["ACGTACGTACGT", "TTGGCCAATTGG", "GATTACAAGATT", "CCATGGTTCCAT"]
COUNTS = ("TOTAL_BASES", "PF_BASES", "TOTAL_READS", "PF_READS", "TOTAL_CLUSTERS", "PF_CLUSTERS",
          "MEAN_PCT_PF_CLUSTERS_PER_TILE")
SEEN = {"runs": 0, **{c: set() for c in COUNTS}}
UNMATCHED = "Could not find a format with available files for the following data types: "


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    return out


def body(path):
    """The metrics file without its StringHeader lines."""
    lines = Path(path).read_text().split("\n")
    return "\n".join(l for l in lines if not l.startswith("## htsjdk") and not l.startswith("# "))


def rows(text):
    lines = text.split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("## METRICS CLASS"))
    header = lines[start + 1].split("\t")
    return header, [l.split("\t") for l in lines[start + 2:] if l]


def note(metrics_body):
    header, data = rows(metrics_body)
    for row in data:
        for column in COUNTS:
            SEEN[column].add(row[header.index(column)])


def picard_exception(stderr):
    for line in stderr.splitlines():
        m = re.match(r"^Exception in thread \"main\" [\w.$]+: (.*)$", line)
        if m:
            return m.group(1)
    return None


def run_side(side, args, cwd):
    command = ["picard", TOOL, *args] if side == "picard" else [str(BAMMETRICS), TOOL, *args]
    return subprocess.run(command, env=env() if side == "picard" else None, capture_output=True,
                          text=True, cwd=cwd)


def run_both(tmp_path, label, run, args, departure=None):
    """Both tools on `run` (a run folder) with `args` and `O=<side>/m`. `departure` is
    (Picard's exit code, ours, a text ours prints) where they differ on purpose."""
    procs, dirs = {}, {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir(parents=True)
        dirs[side] = d
        procs[side] = run_side(side, [f"B={run / BASECALLS}", *args, f"O={d / 'm'}"], d)
    p, o = procs["picard"], procs["ours"]
    SEEN["runs"] += 1
    if departure is not None:
        want_p, want_o, text = departure
        assert (p.returncode, o.returncode) == (want_p, want_o), \
            f"{label}: exit {o.returncode}, Picard {p.returncode}:\n{o.stderr[-1500:]}\n{p.stderr[-1500:]}"
        assert text in o.stderr, f"{label}: {text!r} not in {o.stderr[-800:]!r}"
        if want_o != 0:
            assert not (dirs["ours"] / "m").exists(), f"{label}: a failed run left its file"
        RESULTS.append((f"{TOOL} {label}", 0, 0, f"departure: Picard {p.returncode}, ours {o.returncode}"))
        return p, o, dirs
    assert p.returncode == o.returncode, \
        f"{label}: exit {o.returncode}, Picard {p.returncode}:\n{o.stderr[-1500:]}\n{p.stderr[-1500:]}"
    if o.returncode != 0:
        assert not (dirs["ours"] / "m").exists(), f"{label}: a failed run left its file"
        error = picard_exception(p.stderr)
        assert error is not None, f"{label}: no Picard exception in {p.stderr[-800:]!r}"
        if error.startswith(UNMATCHED):
            # Picard's HashSet of enum constants follows identity hashes (W35 R23).
            ours = next(l for l in o.stderr.splitlines() if UNMATCHED in l)
            assert sorted(ours.split(UNMATCHED)[1].split(", ")) == sorted(error[len(UNMATCHED):].split(", "))
        else:
            assert error in o.stderr, f"{label}: {error!r} not in {o.stderr[-800:]!r}"
        RESULTS.append((f"{TOOL} {label}", 0, 0, f"Picard exit {p.returncode}, ours {o.returncode}, no file"))
        return p, o, dirs
    want, got = body(dirs["picard"] / "m"), body(dirs["ours"] / "m")
    assert got == want, f"{label}: metrics differ\n--- picard\n{want}\n--- bammetrics\n{got}"
    note(want)
    RESULTS.append((f"{TOOL} {label}", 1, 1, "identical"))
    return p, o, dirs


def stripped(run, tmp_path):
    """A scratch copy of `run` without its `_barcode.txt` files."""
    copy = tmp_path / "stripped"
    shutil.copytree(run, copy)
    for p in (copy / BASECALLS).rglob("*"):
        if p.is_file() and "_barcode.txt" in p.name:
            p.unlink()
    return copy


def extracted(tmp_path, run, args):
    """Picard's ExtractIlluminaBarcodes on a stripped copy of `run`: the directory of its tile
    files (the input of BARCODES_DIR), the copy itself."""
    copy = stripped(run, tmp_path)
    out = tmp_path / "eib"
    out.mkdir()
    proc = subprocess.run(["picard", "ExtractIlluminaBarcodes", f"B={copy / BASECALLS}", *args,
                           f"OUTPUT_DIR={out}", f"M={out / 'barcode_metrics'}"],
                          env=env(), capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-1500:]
    return out, copy


def barcode_list(tmp_path, rows_, name="list.txt"):
    """A barcode list: barcode_name and one barcode_sequence_<i> column per part."""
    parts = len(rows_[0][1])
    header = ["barcode_name", *[f"barcode_sequence_{i + 1}" for i in range(parts)]]
    lines = ["\t".join(header)] + ["\t".join([n, *seq]) for n, seq in rows_]
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n")
    return path


def single_list(tmp_path):
    return barcode_list(tmp_path, [(f"s{i}", (b,)) for i, b in enumerate(SINGLE)], "single.txt")


R25 = DATA / "25T8B25T"
R125 = DATA / "125T125T"
COMMITTED = [
    ("c1", CIBM, ["L=1", "RS=25T8B25T", f"INPUT={BD1}"]),
    ("c2_barcodes_dir", CIBM, ["L=1", "RS=25T8B25T", f"INPUT={BD1}",
                               f"BARCODES_DIR={CIBM / 'barcodes_dir'}"]),
    ("c1_short_input", CIBM, ["L=1", "RS=25T8B25T", f"I={BD1}"]),
    ("c1_no_input", CIBM, ["L=1", "RS=25T8B25T"]),
    ("c1_rs_50T", CIBM, ["L=1", "RS=50T", f"INPUT={BD1}"]),
    ("c1_rs_8B50T", CIBM, ["L=1", "RS=8B50T", f"INPUT={BD1}"]),
    ("c3_125T125T", R125, ["L=1", "RS=125T125T"]),
    ("c3c_125T125T_lane_2", R125, ["L=2", "RS=125T125T"]),
    ("m1b_125T125T_barcode_rs", R125, ["L=1", "RS=25T8B25T"]),
    ("c4_cbcl", CBCL, ["L=1", "RS=151T8B8B151T", f"INPUT={CBCL_LIST}"]),
    ("c4_cbcl_no_input", CBCL, ["L=1", "RS=151T8B8B151T"]),
    ("c7_no_barcode_files", R25, ["L=1", "RS=25T8B25T"]),
    ("barcode_txt", DATA / "synthetic" / "barcode_txt", ["L=1", "RS=4T8B4T", f"INPUT={BD1}"]),
    ("barcode_txt_no_input", DATA / "synthetic" / "barcode_txt", ["L=1", "RS=4T8B4T"]),
    ("hiseqx_no_input", DATA / "25T8B8B25T_hiseqx", ["L=1", "RS=25T8B8B25T"]),
]


@pytest.mark.parametrize("label,run,args", COMMITTED, ids=[c[0] for c in COMMITTED])
def test_committed_folders(tmp_path, label, run, args):
    run_both(tmp_path, label, run, args)


def test_barcode_txt_single_list(tmp_path):
    path = single_list(tmp_path)
    run_both(tmp_path / "cmp", "barcode_txt_single", DATA / "synthetic" / "barcode_txt",
             ["L=1", "RS=4T8B4T", f"INPUT={path}"])


def test_input_null_cells_and_order(tmp_path):
    """Finding 9: an empty cell reads as the text null (the unmatched key NNNN); lower case
    sorts after upper case; a repeated barcode keeps the later name."""
    path = tmp_path / "odd.txt"
    path.write_text("barcode_name\tlibrary_name\tbarcode_sequence_1\nfirst\tx\t\nlow\tx\taacaatgg\n"
                    "one\tx\tAACAATGG\ntwo\tx\tAACAATGG\n")
    run_both(tmp_path / "cmp", "null_cells_and_order", CIBM, ["L=1", "RS=25T8B25T", f"INPUT={path}"])


def test_input_header_only(tmp_path):
    path = tmp_path / "header.txt"
    path.write_text("barcode_name\tbarcode_sequence_1\n")
    run_both(tmp_path / "cmp", "header_only_input", CIBM, ["L=1", "RS=25T8B25T", f"INPUT={path}"])


def test_eib_output_fed_back(tmp_path):
    """c6 and c9: Picard's tile files of 25T8B25T (barcodeData.1) read through BARCODES_DIR."""
    out, copy = extracted(tmp_path, R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={BD1}"])
    run_both(tmp_path / "c6", "c6_eib_output", copy, ["L=1", "RS=25T8B25T", f"INPUT={BD1}",
                                                      f"BARCODES_DIR={out}"])
    run_both(tmp_path / "c9", "c9_rs_50T", copy, ["L=1", "RS=50T", f"INPUT={BD1}", f"BARCODES_DIR={out}"])


def test_k_dual_lanes(tmp_path):
    """k1, k2: both lanes of 25T8B8B25T through Picard's tile files and the dual list."""
    out, copy = extracted(tmp_path, DATA / "25T8B8B25T", ["L=1", "L=2", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}"])
    for lane in (1, 2):
        run_both(tmp_path / f"k{lane}", f"k{lane}_dual_lane_{lane}", copy,
                 ["L=" + str(lane), "RS=25T8B8B25T", f"INPUT={DUAL}", f"BARCODES_DIR={out}"])


def test_k3_hiseqx(tmp_path):
    run = DATA / "25T8B8B25T_hiseqx"
    out, copy = extracted(tmp_path, run, ["L=1", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}"])
    run_both(tmp_path / "cmp", "k3_hiseqx", copy, ["L=1", "RS=25T8B8B25T", f"INPUT={DUAL}",
                                                  f"BARCODES_DIR={out}"])


def test_k4_cbcl(tmp_path):
    out, copy = extracted(tmp_path, CBCL, ["L=1", "RS=151T8B8B151T", f"BARCODE_FILE={CBCL_LIST}"])
    run_both(tmp_path / "cmp", "k4_cbcl", copy, ["L=1", "RS=151T8B8B151T", f"INPUT={CBCL_LIST}",
                                                f"BARCODES_DIR={out}"])


def test_default_output(tmp_path):
    """c12: without OUTPUT both write BASECALLS_DIR/LANE1_basecalling_metrics."""
    files = {}
    for side in ("picard", "ours"):
        copy = tmp_path / side / "run"
        shutil.copytree(CIBM, copy)
        args = [f"B={copy / BASECALLS}", "L=1", "RS=25T8B25T", f"INPUT={BD1}"]
        proc = run_side(side, args, tmp_path / side)
        assert proc.returncode == 0, proc.stderr[-1500:]
        assert proc.stdout == "", proc.stdout
        files[side] = copy / BASECALLS / "LANE1_basecalling_metrics"
        assert files[side].is_file(), side
    assert body(files["ours"]) == body(files["picard"])
    SEEN["runs"] += 1
    RESULTS.append((f"{TOOL} c12_default_output", 1, 1, "identical"))


def test_barcode_file_missing_for_a_tile(tmp_path):
    """A BCL lane whose tile 1102 has no barcode file: the formats hold different tiles."""
    copy = tmp_path / "run"
    shutil.copytree(DATA / "synthetic" / "barcode_txt", copy)
    (copy / BASECALLS / "s_1_1102_barcode.txt.gz").unlink()
    run_both(tmp_path / "cmp", "barcode_file_missing_for_a_tile", copy, ["L=1", "RS=4T8B4T", f"INPUT={BD1}"])


ERRORS = [
    ("c8_no_barcode_files", R25, ["L=1", "RS=25T8B25T", f"INPUT={BD1}"]),
    ("no_barcodes_format_125T125T", R125, ["L=1", "RS=25T8B25T", f"INPUT={BD1}"]),
    ("c11_lane_3", CIBM, ["L=3", "RS=25T8B25T"]),
    ("c11_lane_3_input", CIBM, ["L=3", "RS=25T8B25T", f"INPUT={BD1}"]),
    ("s2_no_barcode_name", DATA / "25T8B8B25T_hiseqx", ["L=1", "RS=25T8B8B25T", f"INPUT={PARAMS}"]),
    ("bad_read_structure", CIBM, ["L=1", "RS=25X", f"INPUT={BD1}"]),
]


@pytest.mark.parametrize("label,run,args", ERRORS, ids=[c[0] for c in ERRORS])
def test_errors(tmp_path, label, run, args):
    run_both(tmp_path, label, run, args)


def test_c10_missing_input(tmp_path):
    run_both(tmp_path, "c10_missing_input", CIBM, ["L=1", "RS=25T8B25T", f"INPUT={tmp_path / 'none.txt'}"])


def test_missing_basecalls_dir(tmp_path):
    procs = {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir()
        procs[side] = run_side(side, [f"B={tmp_path / 'none'}", "L=1", "RS=25T8B25T", f"O={d / 'm'}"], d)
    p, o = procs["picard"], procs["ours"]
    assert (p.returncode, o.returncode) == (1, 1)
    assert picard_exception(p.stderr) in o.stderr
    RESULTS.append((f"{TOOL} missing_basecalls_dir", 0, 0, "Picard exit 1, ours 1, no file"))


def test_output_parent_missing(tmp_path):
    procs = {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir()
        procs[side] = run_side(side, [f"B={CIBM / BASECALLS}", "L=1", "RS=25T8B25T",
                                      f"O={d / 'none' / 'm'}"], d)
    p, o = procs["picard"], procs["ours"]
    assert (p.returncode, o.returncode) == (1, 1), o.stderr
    want = picard_exception(p.stderr).replace(str(tmp_path / "picard"), str(tmp_path / "ours"))
    assert want in o.stderr, (p.stderr[-600:], o.stderr)
    RESULTS.append((f"{TOOL} output_parent_missing", 0, 0, "Picard exit 1, ours 1, no file"))


# Tier D: folders of tests/concordance/illumina_inputs.py (run_folder.py, public sources only).
@pytest.fixture(scope="module")
def tier_d():
    import illumina_inputs
    out = illumina_inputs.OUT
    if not illumina_inputs.is_current(out):
        illumina_inputs.write_all(out)
    return out


def test_tier_d_txt_short_and_long(tmp_path, tier_d):
    """A BCL lane's barcode file one tile short or long: Picard fails (NoSuchElementException,
    or Unequal length naming a parser in identity-hash order); ours names the file, exit 1."""
    path = single_list(tmp_path)
    run_both(tmp_path / "short", "bc_txt_short", tier_d / "bc_txt_short", ["L=1", "RS=4T8B4T", f"INPUT={path}"],
             departure=(1, 1, "holds 15 lines"))
    run_both(tmp_path / "long", "bc_txt_long", tier_d / "bc_txt_long", ["L=1", "RS=4T8B4T", f"INPUT={path}"],
             departure=(1, 1, "holds more lines than the tile's 20 clusters"))


def test_tier_d_bz2(tmp_path, tier_d):
    """A bzip2 barcode file: Picard reads its bytes as text (NullPointerException); ours refuses
    it by name, both exit 1."""
    path = single_list(tmp_path)
    run_both(tmp_path / "cmp", "bc_bz2", tier_d / "bc_bz2", ["L=1", "RS=4T8B4T", f"INPUT={path}"],
             departure=(1, 1, "bzip2 barcode files are not supported"))


def test_tier_d_cbcl_tile_without_file(tmp_path, tier_d):
    """bc_cbcl_tile: tile 1101 has a barcode file, tile 1102 none. With INPUT the factory
    refuses the lane (the formats hold different tiles); without it the CBCL provider still
    reads the file of 1101 and counts every cluster of 1102 unmatched."""
    path = single_list(tmp_path)
    run_both(tmp_path / "cmp", "bc_cbcl_tile", tier_d / "bc_cbcl_tile", ["L=1", "RS=4T8B4T", f"INPUT={path}"])
    run_both(tmp_path / "plain", "bc_cbcl_tile_no_input", tier_d / "bc_cbcl_tile", ["L=1", "RS=4T8B4T"])


TIER_D = [
    ("bc_two_lanes", "bc_two_lanes", "4T8B4T", [1, 2], SINGLE, 1),
    ("bc_m_segments", "bc_m_segments", "4T2M8B4T", [1], SINGLE, 1),
    ("bc_read2", "bc_read2", "6T6T8B", [1], SINGLE, 1),
    ("bc_three_b", "bc_three_b", "4T4B4B4B4T", [1], TRIPLE, 3),
]


@pytest.mark.parametrize("label,name,rs,lanes,barcodes,parts", TIER_D, ids=[c[0] for c in TIER_D])
def test_tier_d_eib_fed_back(tmp_path, tier_d, label, name, rs, lanes, barcodes, parts):
    """Picard's tile files of each Task 3 tier D folder, read back with a list of the barcodes."""
    split = [tuple(b[i * len(b) // parts:(i + 1) * len(b) // parts] for i in range(parts)) for b in barcodes]
    path = barcode_list(tmp_path, [(f"b{i}", s) for i, s in enumerate(split)])
    out, copy = extracted(tmp_path, tier_d / name, [*(f"L={l}" for l in lanes), f"RS={rs}",
                                                    *(f"BARCODE={b}" for b in barcodes)])
    for lane in lanes:
        run_both(tmp_path / f"lane{lane}", f"{label}_lane_{lane}", copy,
                 [f"L={lane}", f"RS={rs}", f"INPUT={path}", f"BARCODES_DIR={out}"])


# Cache runs, skipped when absent.
CACHE = Path.home() / ".cache" / "bammetrics"
PICARD_25T8B8B25T = CACHE / "picard-testdata" / "testdata" / "picard" / "illumina" / "25T8B8B25T"
NOVASEQ = CACHE / "nfcore-bcl-extract" / "novaseq" / "200624_A00834_0183_BHMTFYDRXX"
MISEQ = CACHE / "nfcore-bcl" / "testdata" / "MiSeq" / "220422_M11111_0222_000000000-K9H97"
NOVASEQ_LIST = ("barcode_name\tlibrary_name\tbarcode_sequence_1\tbarcode_sequence_2\n"
                "Sample1\tLib1\tGAACTGAGCG\tTCGTGGAGCG\nSampleA\tLibA\tAGGTCAGATA\tCTACAAGATA\n"
                "Sample23\tLib23\tCGTCTCATAT\tTATAGTAGCT\nsampletest\tLibT\tATTCCATAAG\tTGCCTGGTGG\n")


def test_s1_shipped_barcode_files(tmp_path):
    """s1: the cached 25T8B8B25T with its shipped tile files (an older Picard wrote them)."""
    if not (PICARD_25T8B8B25T / BASECALLS).is_dir():
        pytest.skip("the Picard test data are not in the cache")
    for lane in (1, 2):
        run_both(tmp_path / f"lane{lane}", f"s1_shipped_lane_{lane}", PICARD_25T8B8B25T,
                 [f"L={lane}", "RS=25T8B8B25T", f"INPUT={DUAL}"])


def test_ns2_novaseq(tmp_path):
    if not (NOVASEQ / BASECALLS).is_dir():
        pytest.skip("the NovaSeq run is not in the cache")
    path = tmp_path / "ns.txt"
    path.write_text(NOVASEQ_LIST)
    out = tmp_path / "eib"
    out.mkdir()
    proc = subprocess.run(["picard", "ExtractIlluminaBarcodes", f"B={NOVASEQ / BASECALLS}", "L=1",
                           "RS=36T10B10B", f"BARCODE_FILE={path}", f"OUTPUT_DIR={out}",
                           f"M={out / 'barcode_metrics'}"], env=env(), capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-1500:]
    run_both(tmp_path / "cmp", "ns2_novaseq", NOVASEQ, ["L=1", "RS=36T10B10B", f"INPUT={path}",
                                                       f"BARCODES_DIR={out}"])
    run_both(tmp_path / "plain", "ns2_novaseq_no_input", NOVASEQ, ["L=1", "RS=36T10B10B"])


@pytest.mark.parametrize("label,rs", [("ms2_miseq_8B102T", "8B102T"), ("ms3_miseq_110T", "110T")])
def test_ms_miseq(tmp_path, label, rs):
    if not (MISEQ / BASECALLS).is_dir():
        pytest.skip("the MiSeq run is not in the cache")
    run_both(tmp_path, label, MISEQ, ["L=1", f"RS={rs}"])


def test_values_are_distinct():
    """Three distinct values in each count column and in MEAN_PCT_PF_CLUSTERS_PER_TILE."""
    assert SEEN["runs"] >= 30, SEEN["runs"]
    for column in COUNTS:
        assert len(SEEN[column]) >= 3, (column, SEEN[column])
