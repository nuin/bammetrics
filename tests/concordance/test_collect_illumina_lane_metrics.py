"""CollectIlluminaLaneMetrics against Picard 3.5.0: both files whole after the header lines
(`PREFIX.illumina_lane_metrics` and `PREFIX.illumina_phasing_metrics`, FILE_EXTENSION added
with no dot), the exit status, and Picard's exception text where the run fails.

Inputs: the committed run folders of tests/data/illumina (TileMetricsOut version 2, Picard's
expected files beside them; the synthetic version 3 folder `synthetic/lane_v3`).
"""
import re
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "CollectIlluminaLaneMetrics"
DATA = ROOT / "tests" / "data" / "illumina"
EXTENSIONS = ("illumina_lane_metrics", "illumina_phasing_metrics")
SEEN = {"density": set(), "phasing": set()}


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    return out


def body(path):
    """The file without its StringHeader lines."""
    lines = Path(path).read_text().split("\n")
    return "\n".join(l for l in lines if not l.startswith("## htsjdk") and not l.startswith("# "))


def picard_error(stderr):
    """The message of the exception Picard ended with."""
    for line in stderr.splitlines():
        m = re.match(r"^Exception in thread \"main\" [\w.$]+: (.*)$", line)
        if m:
            return m.group(1)
    return None


def run_both(tmp_path, label, run, extra=(), ext=""):
    """Both tools on `run`; each writes into its own directory. Returns the Picard bodies."""
    procs, dirs = {}, {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir()
        dirs[side] = d
        args = [f"RUN_DIRECTORY={run}", f"OUTPUT_DIRECTORY={d}", "O=p", *extra]
        command = ["picard", TOOL, *args] if side == "picard" else [str(BAMMETRICS), TOOL, *args]
        procs[side] = subprocess.run(command, env=env() if side == "picard" else None,
                                     capture_output=True, text=True, cwd=d)
    p, o = procs["picard"], procs["ours"]
    assert o.returncode == p.returncode, f"{label}: exit {o.returncode}, Picard {p.returncode}:\n{o.stderr}\n{p.stderr[-1500:]}"
    names = [f"p.{e}{ext}" for e in EXTENSIONS]
    if p.returncode != 0:
        assert not any((dirs["ours"] / n).exists() for n in names), f"{label}: a failed run left a file"
        RESULTS.append((f"{TOOL} {label}", 0, 0, "both fail, no file"))
        return p, o, None
    bodies = {}
    for name in names:
        want, got = body(dirs["picard"] / name), body(dirs["ours"] / name)
        assert got == want, f"{label}: {name} differs\n--- picard\n{want}\n--- bammetrics\n{got}"
        bodies[name] = want
    for line in bodies[names[0]].split("\n")[3:]:
        if "\t" in line:
            SEEN["density"].add(line.split("\t")[0])
    for line in bodies[names[1]].split("\n")[3:]:
        if "\t" in line:
            SEEN["phasing"].update(line.split("\t")[2:4])
    RESULTS.append((f"{TOOL} {label}", 2, 2, "identical"))
    return p, o, bodies


COMMITTED = [
    ("a306b", "130321_SL-MAK_0035_FC000000000-A306B", []),
    ("bh07p", "130401_SL-HAC_0022_BH07PBADXX", []),
    ("a67hy", "tileRuns/A67HY", ["RS=8B8B"]),
    ("a7le0", "tileRuns/A7LE0", ["RS=25T8B8B25T"]),
    ("h7bat", "tileRuns/H7BATADXX", ["RS=76T8B76T"]),
    ("h7h7r", "tileRuns/H7H7RADXX", ["RS=101T8B8B101T"]),
    ("h7bat_run_info", "tileRuns/H7BATADXX", []),
    ("missing_phasing_silent", "missing_phasing", ["VALIDATION_STRINGENCY=SILENT"]),
    ("missing_phasing_lenient", "missing_phasing", ["VALIDATION_STRINGENCY=LENIENT"]),
    ("lane_v3", "synthetic/lane_v3", []),
]


@pytest.mark.parametrize("label,folder,extra", COMMITTED, ids=[c[0] for c in COMMITTED])
def test_committed_folders(tmp_path, label, folder, extra):
    run_both(tmp_path, label, DATA / folder, extra)


def test_file_extension_has_no_dot(tmp_path):
    run_both(tmp_path, "ext_txt", DATA / "tileRuns" / "H7BATADXX", ["RS=76T8B76T", "EXT=txt"], ext="txt")
    assert (tmp_path / "ours" / "p.illumina_lane_metricstxt").exists()


def test_missing_phasing_strict(tmp_path):
    p, o, _ = run_both(tmp_path, "missing_phasing_strict", DATA / "missing_phasing")
    want = picard_error(p.stderr)
    assert want and want in o.stderr, f"{want!r} not in {o.stderr!r}"


def test_no_run_info(tmp_path):
    p, o, _ = run_both(tmp_path, "no_run_info", DATA / "25T8B25T")
    want = picard_error(p.stderr)
    assert want and want in o.stderr, f"{want!r} not in {o.stderr!r}"


# Cache folders (Picard's lane-metrics test data and the nf-core runs), skipped when absent.
CACHE = Path.home() / ".cache" / "bammetrics" / "picard-testdata" / "testdata" / "picard" / "illumina"
LANE_CACHE = CACHE / "IlluminaLaneMetricsCollectorTest"
NFCORE_MISEQ = Path.home() / ".cache" / "bammetrics" / "nfcore-bcl" / "testdata" / "MiSeq" / "220422_M11111_0222_000000000-K9H97"
NFCORE_NOVASEQ = Path.home() / ".cache" / "bammetrics" / "nfcore-bcl-extract" / "novaseq" / "200624_A00834_0183_BHMTFYDRXX"

CACHED = [
    ("cache_130318", LANE_CACHE / "130318_SL-HBB_0226_BFCC1WYMACXX", []),
    ("cache_c2mfaacxx", LANE_CACHE / "tileRuns" / "C2MFAACXX", ["RS=99T101T"]),
    ("cache_novaseq_v3", LANE_CACHE / "tileRuns" / "NovaSeq", []),
    ("cache_metrics_mismatch", LANE_CACHE / "metrics-mismatch", ["RS=151T8B8B151T"]),
    ("nfcore_miseq", NFCORE_MISEQ, []),
    ("nfcore_novaseq", NFCORE_NOVASEQ, []),
]


@pytest.mark.parametrize("label,run,extra", CACHED, ids=[c[0] for c in CACHED])
def test_cached_folders(tmp_path, label, run, extra):
    if not run.is_dir():
        pytest.skip(f"{run} is absent")
    p, o, _ = run_both(tmp_path, label, run, extra)
    if p.returncode != 0:
        want = picard_error(p.stderr)
        assert want and want in o.stderr, f"{want!r} not in {o.stderr!r}"


# Tier D: folders of tests/concordance/illumina_inputs.py (run_folder.py, public sources only).
@pytest.fixture(scope="module")
def tier_d():
    import illumina_inputs
    out = illumina_inputs.OUT
    if not illumina_inputs.is_current(out):
        illumina_inputs.write_all(out)
    return out


def test_lanes_4_and_20(tmp_path, tier_d):
    _, _, bodies = run_both(tmp_path, "lanes_4_20", tier_d / "lanes_4_20")
    lanes = [l.split("\t")[1] for l in bodies["p.illumina_lane_metrics"].split("\n")[3:] if "\t" in l]
    assert lanes == ["4", "20"]


# Picard's Java runtime exceptions (R20): the same exit code, a named bammetrics sentence.
NAMED = [
    ("three_reads", "more than one SECOND template read"),
    ("v3_tile_no_phasing", "has no EmpiricalPhasingMetricsOut.bin record"),
    ("tile_metrics_v4", "tile metrics version 4 is not supported"),
]


@pytest.mark.parametrize("name,text", NAMED, ids=[n for n, _ in NAMED])
def test_named_errors(tmp_path, tier_d, name, text):
    p, o, _ = run_both(tmp_path, name, tier_d / name)
    assert p.returncode == 1
    assert "bammetrics: " in o.stderr and text in o.stderr, o.stderr


def test_v3_phasing_gap(tmp_path, tier_d):
    p, o, _ = run_both(tmp_path, "v3_phasing_gap", tier_d / "v3_phasing_gap")
    assert picard_error(p.stderr) == "Can not compute linear fit."
    assert "Can not compute linear fit." in o.stderr


def test_bad_read_structure(tmp_path):
    p, o, _ = run_both(tmp_path, "bad_rs", DATA / "missing_phasing", ["RS=12X"])
    assert "Problem constructing ReadStructure from the string '12X'" in p.stderr
    assert "12X cannot be parsed as a ReadStructure!" in o.stderr


def test_run_info_is_a_directory(tmp_path):
    run = tmp_path / "run"
    (run / "RunInfo.xml").mkdir(parents=True)
    (tmp_path / "cases").mkdir()
    p, o, _ = run_both(tmp_path / "cases", "run_info_directory", run)
    want = picard_error(p.stderr)
    assert want and want in o.stderr, f"{want!r} not in {o.stderr!r}"


def test_values_are_distinct():
    assert len(SEEN["density"]) >= 3, SEEN["density"]
    assert len(SEEN["phasing"]) >= 3, SEEN["phasing"]
