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
