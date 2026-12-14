"""ExtractIlluminaBarcodes against Picard 3.5.0: the exit status, every s_<lane>_<tile>_barcode.txt
file whole (a .gz inflated), METRICS_FILE after its header lines, and where the run fails:
Picard's exception or validation text in ours, Picard's ERROR lines of an exit 4, and no file
written by bammetrics (R15: Picard keeps the files it wrote before failing).

Every run works on a scratch copy of a folder that holds shipped `_barcode.txt` files, with those
files removed (Picard's CBCL provider opens them; bammetrics never does, R16). Both tools write
into their own OUTPUT_DIR.

Inputs: the committed folders of tests/data/illumina (data spike runs a3, r1 to r6, o1 to o17,
f1 to f15, d1, h1, cb1, m2, ro), the synthetic barcode folders, the tier D folders of
illumina_inputs.py, and the cached NovaSeq and MiSeq runs (ns1, ms1), skipped when absent.
"""
import gzip
import os
import re
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "ExtractIlluminaBarcodes"
DATA = ROOT / "tests" / "data" / "illumina"
BASECALLS = Path("Data") / "Intensities" / "BaseCalls"
THIRTEEN = ["CAACTCTC", "CAACTCTG", "ACAGGTAT", "GACCGTTG", "ATTATCAA", "TGCTGCTG", "AACAATGG",
            "TGTAATCA", "GCCGTCGA", "GTCCACAG", "TTGTCTAT", "GTGGAGAC", "TTGCAAAT"]
PLAN = ["ACGTACGTTGCATGCA", "ACGTACCTTGCATGAA", "CATGCATGGTACGTAA", "TTAACCGGAATTCCGG"]
SINGLE = ["ACGTACGT", "TTGGCCAA", "GATTACAA", "CCATGGTT"]
TRIPLE = ["ACGTACGTACGT", "TTGGCCAATTGG", "GATTACAAGATT", "CCATGGTTCCAT"]
BD1 = DATA / "CollectIlluminaBasecallingMetrics" / "25T8B25T" / BASECALLS / "barcodeData.1"
DUAL = DATA / "barcode_params" / "25T8B8B25T_dual.txt"
CBCL_LIST = DATA / "151T8B8B151T_cbcl" / BASECALLS / "barcodeData.1"
COUNTS = ("READS", "PF_READS", "PERFECT_MATCHES", "PF_PERFECT_MATCHES", "ONE_MISMATCH_MATCHES",
          "PF_ONE_MISMATCH_MATCHES")
SEEN = {"runs": 0, "mismatches": set(), "second": set(), **{c: set() for c in COUNTS}}
PICARD_ERROR = re.compile(r"^ERROR\t\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\tExtractIlluminaBarcodes\t(.*)$")
OUR_ERROR = re.compile(r"^ERROR\tExtractIlluminaBarcodes\t(.*)$")
UNMATCHED = "Could not find a format with available files for the following data types: "
TILE_FILE = re.compile(r"^s_\d+_\d+_barcode\.txt(\.gz)?$")


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    return out


def thirteen():
    return [f"BARCODE={b}" for b in THIRTEEN]


def values(barcodes):
    return [f"BARCODE={b}" for b in barcodes]


def body(path):
    """The metrics file without its StringHeader lines."""
    lines = Path(path).read_text().split("\n")
    return "\n".join(l for l in lines if not l.startswith("## htsjdk") and not l.startswith("# "))


def rows(text):
    lines = text.split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("## METRICS CLASS"))
    header = lines[start + 1].split("\t")
    return header, [l.split("\t") for l in lines[start + 2:] if l]


def tile_text(path):
    data = path.read_bytes()
    return gzip.decompress(data) if path.name.endswith(".gz") else data


def tile_files(directory):
    return sorted(p.name for p in directory.iterdir() if TILE_FILE.match(p.name))


def picard_exception(stderr):
    for line in stderr.splitlines():
        m = re.match(r"^Exception in thread \"main\" [\w.$]+: (.*)$", line)
        if m:
            return m.group(1)
    return None


def error_lines(stderr, pattern):
    return [m.group(1) for m in map(pattern.match, stderr.splitlines()) if m]


def prepared(run, tmp_path):
    """`run` itself, or a scratch copy without its shipped `_barcode.txt` files."""
    basecalls = run / BASECALLS
    shipped = [p for p in basecalls.rglob("*") if p.is_file() and "_barcode.txt" in p.name]
    if not shipped:
        return run
    copy = tmp_path / "run"
    shutil.copytree(run, copy)
    for p in (copy / BASECALLS).rglob("*"):
        if p.is_file() and "_barcode.txt" in p.name:
            p.unlink()
    return copy


def note(metrics_body, out_dir):
    header, data = rows(metrics_body)
    for row in data:
        for column in COUNTS:
            SEEN[column].add(row[header.index(column)])
    for name in tile_files(out_dir):
        for line in tile_text(out_dir / name).decode().splitlines():
            fields = line.split("\t")
            SEEN["mismatches"].add(fields[3])
            SEEN["second"].add(fields[4])


def run_side(side, run, args, out, cwd):
    full = [f"B={run / BASECALLS}", *args]
    if not any(a.startswith("OUTPUT_DIR=") for a in args):
        full.append(f"OUTPUT_DIR={out}")
    if not any(a.startswith(("M=", "METRICS_FILE=")) or a == "NO_M" for a in args):
        full.append(f"M={out / 'm'}")
    full = [a for a in full if a != "NO_M"]
    command = ["picard", TOOL, *full] if side == "picard" else [str(BAMMETRICS), TOOL, *full]
    return subprocess.run(command, env=env() if side == "picard" else None, capture_output=True,
                          text=True, cwd=cwd)


def run_both(tmp_path, label, run, args, expect=None):
    """Both tools on `run` with `args`; equal exit codes unless `expect` names the departure
    (Picard's code, ours). On success the tile files and the metrics body must be equal."""
    run = prepared(run, tmp_path)
    procs, dirs = {}, {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir(parents=True)
        dirs[side] = d
        procs[side] = run_side(side, run, args, d, d)
    p, o = procs["picard"], procs["ours"]
    SEEN["runs"] += 1
    want = expect or (p.returncode, p.returncode)
    assert (p.returncode, o.returncode) == want, \
        f"{label}: exit {o.returncode}, Picard {p.returncode}:\n{o.stderr[-1500:]}\n{p.stderr[-1500:]}"
    if o.returncode != 0:
        left = [n for n in os.listdir(dirs["ours"]) if TILE_FILE.match(n) or n == "m"]
        assert not left, f"{label}: a failed run left {left}"
        if p.returncode == 4 and o.returncode == 4:
            want_lines = [l for l in error_lines(p.stderr, PICARD_ERROR) if not l.startswith("Error processing")]
            got_lines = [l for l in error_lines(o.stderr, OUR_ERROR) if not l.startswith("Error processing")]
            assert got_lines == want_lines, f"{label}: ERROR lines {got_lines} against {want_lines}"
        elif p.returncode == o.returncode:
            error = picard_exception(p.stderr)
            if error is not None and error.startswith(UNMATCHED):
                # Picard's HashSet of enum constants follows identity hashes (W35 R23).
                ours = next(l for l in o.stderr.splitlines() if UNMATCHED in l)
                assert sorted(ours.split(UNMATCHED)[1].split(", ")) == sorted(error[len(UNMATCHED):].split(", "))
            elif error is not None:
                assert error in o.stderr, f"{label}: {error!r} not in {o.stderr[-800:]!r}"
            else:
                # Barclay's and the validation messages: consecutive lines of Picard's
                # usage output (the first before it, the second after it).
                ours = [l.removeprefix("bammetrics: ") for l in o.stderr.strip().splitlines()]
                theirs = p.stderr.strip().splitlines()
                runs = [theirs[i:i + len(ours)] for i in range(len(theirs))]
                assert ours and ours in runs, f"{label}: {ours} against {theirs[-5:]}"
        RESULTS.append((f"{TOOL} {label}", 0, 0, f"Picard exit {p.returncode}, ours {o.returncode}, no file"))
        return p, o, dirs
    if p.returncode != 0:
        RESULTS.append((f"{TOOL} {label}", 0, 0, f"departure: Picard {p.returncode}, ours 0"))
        return p, o, dirs
    names = tile_files(dirs["picard"])
    assert tile_files(dirs["ours"]) == names, f"{label}: {tile_files(dirs['ours'])} against {names}"
    for name in names:
        want_text, got_text = tile_text(dirs["picard"] / name), tile_text(dirs["ours"] / name)
        if got_text != want_text:
            w, g = want_text.decode().split("\n"), got_text.decode().split("\n")
            first = next((i for i, (a, b) in enumerate(zip(w, g)) if a != b), min(len(w), len(g)))
            raise AssertionError(f"{label}: {name} line {first + 1}: Picard {w[first:first + 1]}, "
                                 f"ours {g[first:first + 1]}")
    want_body, got_body = body(dirs["picard"] / "m"), body(dirs["ours"] / "m")
    assert got_body == want_body, f"{label}: metrics differ\n--- picard\n{want_body}\n--- bammetrics\n{got_body}"
    note(want_body, dirs["picard"])
    RESULTS.append((f"{TOOL} {label}", len(names) + 1, len(names) + 1, "identical"))
    return p, o, dirs


def folder(name):
    return DATA / name


R25 = folder("25T8B25T")
COMMITTED = [
    ("a3", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={BD1}"]),
    ("thirteen", R25, ["L=1", "RS=25T8B25T", *thirteen()]),
    ("r1", R25, ["L=1", "RS=8B25T", *thirteen()]),
    ("r2", R25, ["L=1", "RS=8B4M21T", *thirteen()]),
    ("r3", R25, ["L=1", "RS=25T8B", *thirteen()]),
    ("r4", R25, ["L=1", "RS=4M21T8B", *thirteen()]),
    ("r5", R25, ["L=1", "RS=4M21T8B21T4M", *thirteen()]),
    ("r6", R25, ["L=1", "RS=25T25T8B", *thirteen()]),
    ("o1_max_mismatches_0", R25, ["L=1", "RS=25T8B25T", "MAX_MISMATCHES=0", *thirteen()]),
    ("o2_max_mismatches_2", R25, ["L=1", "RS=25T8B25T", "MAX_MISMATCHES=2", *thirteen()]),
    ("o3_delta_2", R25, ["L=1", "RS=25T8B25T", "MIN_MISMATCH_DELTA=2", *thirteen()]),
    ("o4_no_calls_0", R25, ["L=1", "RS=25T8B25T", "MAX_NO_CALLS=0", *thirteen()]),
    ("o5_quality_20", R25, ["L=1", "RS=25T8B25T", "MINIMUM_BASE_QUALITY=20", *thirteen()]),
    ("o5_quality_25", R25, ["L=1", "RS=25T8B25T", "Q=25", *thirteen()]),
    ("o6_lenient", R25, ["L=1", "RS=25T8B25T", "DISTANCE_MODE=LENIENT_HAMMING", *thirteen()]),
    ("o6_lenient_quality_25", R25, ["L=1", "RS=25T8B25T", "DISTANCE_MODE=LENIENT_HAMMING",
                                    "MINIMUM_BASE_QUALITY=25", *thirteen()]),
    ("o7_free", R25, ["L=1", "RS=25T8B25T", "DISTANCE_MODE=FREE", *thirteen()]),
    ("o8_gzip", R25, ["L=1", "RS=25T8B25T", "COMPRESS_OUTPUTS=true", *thirteen()]),
    ("o10_np_2", R25, ["L=1", "RS=25T8B25T", "NUM_PROCESSORS=2", *thirteen()]),
    ("o11_np_0", R25, ["L=1", "RS=25T8B25T", "NUM_PROCESSORS=0", *thirteen()]),
    ("o12_minimum_quality_30", R25, ["L=1", "RS=25T8B25T", "MINIMUM_QUALITY=30", *thirteen()]),
    ("o13_max_mismatches_negative", R25, ["L=1", "RS=25T8B25T", "MAX_MISMATCHES=-1", *thirteen()]),
    ("o14_no_calls_negative", R25, ["L=1", "RS=25T8B25T", "MAX_NO_CALLS=-1", *thirteen()]),
    ("o15_no_calls_8", R25, ["L=1", "RS=25T8B25T", "MAX_NO_CALLS=8", *thirteen()]),
    ("o16_lenient_mm3", R25, ["L=1", "RS=25T8B25T", "DISTANCE_MODE=LENIENT_HAMMING", "MAX_MISMATCHES=3",
                              *thirteen()]),
    ("o17_hamming_mm3", R25, ["L=1", "RS=25T8B25T", "MAX_MISMATCHES=3", *thirteen()]),
    ("quality_61", R25, ["L=1", "RS=25T8B25T", "MINIMUM_BASE_QUALITY=61", *thirteen()]),
    ("delta_0", R25, ["L=1", "RS=25T8B25T", "MIN_MISMATCH_DELTA=0", *thirteen()]),
    ("free_list", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={BD1}", "DISTANCE_MODE=FREE"]),
    ("f10_lower_case", R25, ["L=1", "RS=25T8B25T", "BARCODE=acgtacgn", "BARCODE=CAACTCTC"]),
    ("d1_two_lanes", folder("25T8B8B25T"), ["L=1", "L=2", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}"]),
    ("d1_lanes_reversed", folder("25T8B8B25T"), ["L=2", "L=1", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}"]),
    ("d1_lane_twice", folder("25T8B8B25T"), ["L=1", "L=1", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}"]),
    ("d1_quality_25", folder("25T8B8B25T"), ["L=1", "L=2", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}",
                                             "Q=25", "DISTANCE_MODE=LENIENT_HAMMING"]),
    ("h1_hiseqx", folder("25T8B8B25T_hiseqx"), ["L=1", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}"]),
    ("h1_gzip", folder("25T8B8B25T_hiseqx"), ["L=1", "RS=25T8B8B25T", f"BARCODE_FILE={DUAL}",
                                              "COMPRESS_OUTPUTS=true", "NUM_PROCESSORS=2"]),
    ("cb1_cbcl", folder("151T8B8B151T_cbcl"), ["L=1", "RS=151T8B8B151T", f"BARCODE_FILE={CBCL_LIST}"]),
    ("cb1_cbcl_quality", folder("151T8B8B151T_cbcl"), ["L=1", "RS=151T8B8B151T",
                                                       f"BARCODE_FILE={CBCL_LIST}", "Q=30", "MAX_MISMATCHES=3"]),
    ("cb1_cbcl_free", folder("151T8B8B151T_cbcl"), ["L=1", "RS=151T8B8B151T",
                                                    f"BARCODE_FILE={CBCL_LIST}", "DISTANCE_MODE=FREE"]),
    ("calls", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", *values(PLAN)]),
    ("calls_reversed", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", *values(PLAN[::-1])]),
    ("calls_no_calls_0", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "MAX_NO_CALLS=0",
                                                             *values(PLAN)]),
    ("calls_no_calls_8", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "MAX_NO_CALLS=8",
                                                             *values(PLAN)]),
    ("calls_quality_25", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "Q=25", *values(PLAN)]),
    ("calls_lenient_25", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "Q=25",
                                                             "DISTANCE_MODE=LENIENT_HAMMING", *values(PLAN)]),
    ("calls_delta_0", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "MIN_MISMATCH_DELTA=0",
                                                          *values(PLAN[::-1])]),
    ("calls_delta_2", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "MIN_MISMATCH_DELTA=2",
                                                          "MAX_MISMATCHES=2", *values(PLAN)]),
    ("calls_free", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "DISTANCE_MODE=FREE",
                                                       "MAX_MISMATCHES=2", *values(PLAN)]),
    ("calls_np_4", folder("synthetic/barcode_calls"), ["L=1", "RS=4T8B8B4T", "NUM_PROCESSORS=4",
                                                       *values(PLAN)]),
    ("cbcl_barcodes", folder("synthetic/cbcl_barcodes"), ["L=1", "RS=4T8B8B4T", *values(PLAN)]),
    ("cbcl_barcodes_quality", folder("synthetic/cbcl_barcodes"), ["L=1", "RS=4T8B8B4T", "Q=25",
                                                                  "MAX_MISMATCHES=2", *values(PLAN)]),
]


@pytest.mark.parametrize("label,run,args", COMMITTED, ids=[c[0] for c in COMMITTED])
def test_committed_folders(tmp_path, label, run, args):
    run_both(tmp_path, label, run, args)


def barcode_list(tmp_path, text, name="list.txt"):
    path = tmp_path / name
    path.write_bytes(text.encode() if isinstance(text, str) else text)
    return path


def test_f13_sequence_column_only(tmp_path):
    path = barcode_list(tmp_path, "barcode_sequence_1\nCAACTCTC\nACAGGTAT\nTGTAATCA\n")
    run_both(tmp_path / "cmp", "f13_sequence_only", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"])


def test_short_file_barcode(tmp_path):
    """A file barcode shorter than its B read compares its prefix (HAMMING); FREE fails each
    tile (exit 4)."""
    path = barcode_list(tmp_path, "barcode_sequence_1\tbarcode_name\nCAACTCT\tx\nACAGGTA\ty\n")
    run_both(tmp_path / "hamming", "short_file_barcode", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"])
    p, _, _ = run_both(tmp_path / "free", "short_file_barcode_free", R25,
                       ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}", "DISTANCE_MODE=FREE"])
    assert p.returncode == 4


def test_list_with_comments_and_crlf(tmp_path):
    path = barcode_list(tmp_path, "# a comment\r\nbarcode_sequence_1\tbarcode_name\tlibrary_name\r\n\r\n"
                                  "CAACTCTC\tone\t\r\n# another\r\nACAGGTAT\t\tlib\r\n")
    run_both(tmp_path / "cmp", "comments_crlf", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"])


ERRORS = [
    ("f1_mutex", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={BD1}", "BARCODE=CAACTCTC"]),
    ("f3_no_barcode_read", R25, ["L=1", "RS=50T", "BARCODE=ACGTACGT"]),
    ("f4_short_barcode", R25, ["L=1", "RS=25T8B25T", "BARCODE=ACGT"]),
    ("f5_dual_list_one_read", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={DUAL}"]),
    ("f7_lane_7", R25, ["L=7", "RS=25T8B25T", *thirteen()]),
    ("f8_repeated_barcode", R25, ["L=1", "RS=25T8B25T", "BARCODE=ACGTACGT", "BARCODE=ACGTACGT"]),
    ("f9_tile_cycles", R25, ["L=1", "RS=26T8B25T", f"BARCODE_FILE={BD1}"]),
    ("long_barcode", R25, ["L=1", "RS=25T8B25T", "BARCODE=CAACTCTCA"]),
    ("no_metrics_file", R25, ["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", "NO_M"]),
    ("low_quality", folder("synthetic/bcl_low_quality"), ["L=1", "RS=4T4B4T", "BARCODE=ACGT"]),
    ("low_quality_minimum_0", folder("synthetic/bcl_low_quality"), ["L=1", "RS=4T4B4T", "BARCODE=ACGT",
                                                                   "MINIMUM_QUALITY=0"]),
]


@pytest.mark.parametrize("label,run,args", ERRORS, ids=[c[0] for c in ERRORS])
def test_errors(tmp_path, label, run, args):
    run_both(tmp_path, label, run, args)


def test_f2_neither(tmp_path):
    run_both(tmp_path, "f2_neither", R25, ["L=1", "RS=25T8B25T"])


def test_f15_missing_list(tmp_path):
    p, o, _ = run_both(tmp_path, "f15_missing_list", R25,
                       ["L=1", "RS=25T8B25T", f"BARCODE_FILE={tmp_path / 'none.txt'}"])
    assert p.returncode == 1


def test_f14_repeated_in_list(tmp_path):
    path = barcode_list(tmp_path, "barcode_sequence_1\nACGTACGT\nACGTACGT\n", "dup.txt")
    run_both(tmp_path / "cmp", "f14_repeated_in_list", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"])


def test_all_n_list(tmp_path):
    path = barcode_list(tmp_path, "barcode_sequence_1\tbarcode_name\nNNNNNNNN\tx\n")
    run_both(tmp_path / "cmp", "all_n_list", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"])


def test_dash_in_cell(tmp_path):
    path = barcode_list(tmp_path, "barcode_sequence_1\tbarcode_name\nCAAC-TCT\tx\nACAGGTAT\ty\n")
    run_both(tmp_path / "cmp", "dash_in_cell", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"])


def test_long_file_barcode(tmp_path):
    path = barcode_list(tmp_path, "barcode_sequence_1\tbarcode_name\nCAACTCTCA\tx\nACAGGTATT\ty\n")
    p, o, _ = run_both(tmp_path / "cmp", "long_file_barcode", R25, ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"],
                       expect=None)
    assert p.returncode == 1


def test_missing_template_cycle(tmp_path):
    """Finding 1: a missing T cycle fails its tile (exit 4)."""
    run = tmp_path / "copy"
    shutil.copytree(R25, run)
    (run / BASECALLS / "L001" / "C40.1" / "s_1_1201.bcl").unlink()
    run_both(tmp_path / "cmp", "missing_template_cycle", run, ["L=1", "RS=25T8B25T", *thirteen()])


def test_m2_cbcl_without_s_locs(tmp_path):
    run = tmp_path / "copy"
    shutil.copytree(folder("151T8B8B151T_cbcl"), run)
    (run / "Data" / "Intensities" / "s.locs").unlink()
    run_both(tmp_path / "cmp", "m2_no_s_locs", run, ["L=1", "RS=151T8B8B151T", f"BARCODE_FILE={CBCL_LIST}"])


def test_pool_sizes(tmp_path):
    cores = os.cpu_count()
    for label, n in (("np_negative_pool", -(cores + 3)), ("np_zero_pool", -cores)):
        run_both(tmp_path / label, label, R25, ["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", f"NUM_PROCESSORS={n}"])


def test_output_dir_missing(tmp_path):
    run_both(tmp_path, "output_dir_missing", R25,
             ["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", f"OUTPUT_DIR={tmp_path / 'none'}"])


def test_f12_read_only_output_dir(tmp_path):
    out = tmp_path / "ro"
    out.mkdir()
    out.chmod(stat.S_IRUSR | stat.S_IXUSR)
    try:
        run_both(tmp_path / "cmp", "f12_read_only_output_dir", R25,
                 ["L=1", "RS=25T8B25T", "BARCODE=CAACTCTC", f"OUTPUT_DIR={out}", f"M={tmp_path / 'm'}"])
    finally:
        out.chmod(stat.S_IRWXU)


def test_ro_read_only_tile_file(tmp_path):
    """An existing read-only tile file: Picard fails that tile (exit 4) and keeps the others;
    bammetrics checks every output before the first read (R15) and exits 1 with no file."""
    procs = {}
    for side in ("picard", "ours"):
        out = tmp_path / side
        out.mkdir()
        old = out / "s_1_1101_barcode.txt"
        old.write_text("old\n")
        old.chmod(stat.S_IRUSR)
        procs[side] = run_side(side, R25, ["L=1", "RS=25T8B25T", *thirteen()], out, out)
    assert procs["picard"].returncode == 4, procs["picard"].stderr[-800:]
    assert procs["ours"].returncode == 1, procs["ours"].stderr
    assert tile_files(tmp_path / "ours") == ["s_1_1101_barcode.txt"]
    assert (tmp_path / "ours" / "s_1_1101_barcode.txt").read_text() == "old\n"
    assert not (tmp_path / "ours" / "m").exists()
    RESULTS.append((f"{TOOL} ro_read_only_tile_file", 0, 0, "departure: Picard 4, ours 1"))


def test_non_ascii_list_barcode(tmp_path):
    """Open probe 5: Picard takes a non-ASCII barcode (a row of 0 reads, exit 0); bammetrics
    refuses it before any read (R24, exit 1)."""
    path = barcode_list(tmp_path, "barcode_sequence_1\tbarcode_name\nCAACTCT\u00c9\tx\nCAACTCTG\ty\n")
    p, o, _ = run_both(tmp_path / "cmp", "non_ascii_list_barcode", R25,
                       ["L=1", "RS=25T8B25T", f"BARCODE_FILE={path}"], expect=(0, 1))
    assert "is not ASCII text" in o.stderr


# Tier D: folders of tests/concordance/illumina_inputs.py (run_folder.py, public sources only).
@pytest.fixture(scope="module")
def tier_d():
    import illumina_inputs
    out = illumina_inputs.OUT
    if not illumina_inputs.is_current(out):
        illumina_inputs.write_all(out)
    return out


TIER_D = [
    ("bc_two_lanes", "bc_two_lanes", ["L=1", "L=2", "RS=4T8B4T", *values(SINGLE)]),
    ("bc_two_lanes_reversed", "bc_two_lanes", ["L=2", "L=1", "RS=4T8B4T", *values(SINGLE[::-1])]),
    ("bc_two_lanes_no_calls_0", "bc_two_lanes", ["L=1", "L=2", "RS=4T8B4T", "MAX_NO_CALLS=0",
                                                 *values(SINGLE)]),
    ("bc_two_lanes_quality", "bc_two_lanes", ["L=1", "L=2", "RS=4T8B4T", "Q=25", "NUM_PROCESSORS=4",
                                              *values(SINGLE)]),
    ("bc_m_segments", "bc_m_segments", ["L=1", "RS=4T2M8B4T", *values(SINGLE)]),
    ("bc_read2", "bc_read2", ["L=1", "RS=6T6T8B", *values(SINGLE)]),
    ("bc_three_b", "bc_three_b", ["L=1", "RS=4T4B4B4B4T", *values(TRIPLE)]),
    ("bc_three_b_lenient", "bc_three_b", ["L=1", "RS=4T4B4B4B4T", "Q=25", "DISTANCE_MODE=LENIENT_HAMMING",
                                          "MAX_MISMATCHES=2", *values(TRIPLE)]),
    ("bc_cbcl_tile", "bc_cbcl_tile", ["L=1", "RS=4T8B4T", *values(SINGLE)]),
]


@pytest.mark.parametrize("label,name,args", TIER_D, ids=[c[0] for c in TIER_D])
def test_tier_d_folders(tmp_path, tier_d, label, name, args):
    run_both(tmp_path, label, tier_d / name, args)


# Cache runs (nf-core), skipped when absent.
NOVASEQ = Path.home() / ".cache" / "bammetrics" / "nfcore-bcl-extract" / "novaseq" / "200624_A00834_0183_BHMTFYDRXX"
MISEQ = Path.home() / ".cache" / "bammetrics" / "nfcore-bcl" / "testdata" / "MiSeq" / "220422_M11111_0222_000000000-K9H97"
NOVASEQ_LIST = ("barcode_sequence_1\tbarcode_sequence_2\tbarcode_name\tlibrary_name\n"
                "GAACTGAGCG\tTCGTGGAGCG\tSample1\tLib1\nAGGTCAGATA\tCTACAAGATA\tSampleA\tLibA\n"
                "CGTCTCATAT\tTATAGTAGCT\tSample23\tLib23\nATTCCATAAG\tTGCCTGGTGG\tsampletest\tLibT\n")


def test_ns1_novaseq(tmp_path):
    if not (NOVASEQ / BASECALLS).is_dir():
        pytest.skip("the NovaSeq run is not in the cache")
    path = barcode_list(tmp_path, NOVASEQ_LIST, "ns.txt")
    run_both(tmp_path / "cmp", "ns1_novaseq", NOVASEQ, ["L=1", "RS=36T10B10B", f"BARCODE_FILE={path}"])


def test_ms1_miseq(tmp_path):
    if not (MISEQ / BASECALLS).is_dir():
        pytest.skip("the MiSeq run is not in the cache")
    run_both(tmp_path, "ms1_miseq", MISEQ, ["L=1", "RS=8B102T", "BARCODE=GAACTGAG", "BARCODE=AGGTCAGA",
                                            "BARCODE=CGTCTCAT", "NUM_PROCESSORS=4"])


def test_values_are_distinct():
    """Three distinct values in each count column and in tile-file columns 4 and 5."""
    assert SEEN["runs"] >= 60, SEEN["runs"]
    for column in (*COUNTS, "mismatches", "second"):
        assert len(SEEN[column]) >= 3, (column, SEEN[column])
