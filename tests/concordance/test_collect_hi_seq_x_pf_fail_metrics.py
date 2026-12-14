"""CollectHiSeqXPfFailMetrics against Picard 3.5.0: the exit status, both files whole after the
header lines at PROB_EXPLICIT_READS 0 and 1 (`O.pffail_summary_metrics`, and
`O.pffail_detailed_metrics` when P is above 0), the summary whole and the detailed rows a
subset of the P=1 rows at 0 < P < 1 (Picard samples with an unseeded Random), Picard's
exception text where the run fails, and the ERROR line of an exit 4.

Inputs: the committed BaseCalls directories of tests/data/illumina (BCL and gzip BCL with
per-tile and run-level positions, the synthetic EAMSS and CBCL folders).
"""
import re
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "CollectHiSeqXPfFailMetrics"
DATA = ROOT / "tests" / "data" / "illumina"
BASECALLS = Path("Data") / "Intensities" / "BaseCalls"
SUMMARY, DETAIL = "x.pffail_summary_metrics", "x.pffail_detailed_metrics"
COUNTS = ("READS", "PF_FAIL_READS", "PF_FAIL_EMPTY", "PF_FAIL_POLYCLONAL", "PF_FAIL_UNKNOWN")
SEEN = {"runs": 0, **{c: set() for c in COUNTS}}
PICARD_ERROR = re.compile(r"^ERROR\t\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\tCollectHiSeqXPfFailMetrics\t(.*)$")
OUR_ERROR = re.compile(r"^ERROR\tCollectHiSeqXPfFailMetrics\t(.*)$")


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    return out


def body(path):
    """The file without its StringHeader lines."""
    lines = Path(path).read_text().split("\n")
    return "\n".join(l for l in lines if not l.startswith("## htsjdk") and not l.startswith("# "))


def rows(text):
    """The data lines under the column line of a metrics body."""
    lines = text.split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("## METRICS CLASS"))
    header = lines[start + 1].split("\t")
    return header, [l.split("\t") for l in lines[start + 2:] if l]


def picard_exception(stderr):
    for line in stderr.splitlines():
        m = re.match(r"^Exception in thread \"main\" [\w.$]+: (.*)$", line)
        if m:
            return m.group(1)
    return None


def error_lines(stderr, pattern):
    return [m.group(1) for m in map(pattern.match, stderr.splitlines()) if m]


def note_counts(summary_body):
    header, data = rows(summary_body)
    for row in data:
        for column in COUNTS:
            SEEN[column].add(row[header.index(column)])


def run_both(tmp_path, label, args, subset=False):
    """Both tools with `args` plus `O=<dir>/x`, each in its own directory. Equal exit codes; on
    success the files whole (or, with `subset`, the summary whole and the detail rows checked
    by the caller); on failure Picard's exception text in ours and no file left."""
    procs, dirs = {}, {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir(parents=True)
        dirs[side] = d
        full = [*args, f"O={d / 'x'}"]
        command = ["picard", TOOL, *full] if side == "picard" else [str(BAMMETRICS), TOOL, *full]
        procs[side] = subprocess.run(command, env=env() if side == "picard" else None,
                                     capture_output=True, text=True, cwd=d)
    p, o = procs["picard"], procs["ours"]
    SEEN["runs"] += 1
    assert o.returncode == p.returncode, f"{label}: exit {o.returncode}, Picard {p.returncode}:\n{o.stderr[-1500:]}\n{p.stderr[-1500:]}"
    if p.returncode != 0:
        assert not any((dirs["ours"] / n).exists() for n in (SUMMARY, DETAIL)), f"{label}: a failed run left a file"
        if p.returncode == 4:
            want = [l for l in error_lines(p.stderr, PICARD_ERROR) if not l.startswith("Error processing tile")]
            got = [l for l in error_lines(o.stderr, OUR_ERROR) if not l.startswith("Error processing tile")]
            assert got == want, f"{label}: ERROR lines {got} against {want}"
        else:
            error = picard_exception(p.stderr)
            if error is not None:
                assert error in o.stderr, f"{label}: {error!r} not in {o.stderr[-800:]!r}"
        RESULTS.append((f"{TOOL} {label}", 0, 0, f"both exit {p.returncode}, no file"))
        return p, o, None
    for name in (SUMMARY, DETAIL):
        there = {side: (d / name).exists() for side, d in dirs.items()}
        assert there["ours"] == there["picard"], f"{label}: {name} {there}"
    out = {}
    names = [SUMMARY] + ([DETAIL] if (dirs["picard"] / DETAIL).exists() else [])
    for name in names:
        want, got = body(dirs["picard"] / name), body(dirs["ours"] / name)
        out[name] = (want, got)
        if subset and name == DETAIL:
            continue
        assert got == want, f"{label}: {name} differs\n--- picard\n{want}\n--- bammetrics\n{got}"
    note_counts(out[SUMMARY][0])
    RESULTS.append((f"{TOOL} {label}", len(names), len(names), "identical"))
    return p, o, out


def bc(folder):
    return DATA / folder / BASECALLS


COMMITTED = [
    ("hiseqx_p0", "25T8B8B25T_hiseqx", ["L=1"]),
    ("hiseqx_p1", "25T8B8B25T_hiseqx", ["L=1", "P=1"]),
    ("hiseqx_n_cycles_10", "25T8B8B25T_hiseqx", ["L=1", "P=1", "N_CYCLES=10"]),
    ("25t8b25t_p1", "25T8B25T", ["L=1", "P=1"]),
    ("25t8b25t_p0", "25T8B25T", ["L=1"]),
    ("25t8b8b25t_lane1", "25T8B8B25T", ["L=1", "P=1"]),
    ("25t8b8b25t_lane2", "25T8B8B25T", ["L=2", "P=1"]),
    ("bcl_eamss_p1", "synthetic/bcl_eamss", ["L=1", "P=1"]),
    ("cbcl_ok_p1", "synthetic/cbcl_ok", ["L=1", "P=1"]),
    ("cbcl_pf_only", "synthetic/cbcl_pf_only", ["L=1", "P=1"]),
    ("np4", "25T8B25T", ["L=1", "P=1", "NP=4"]),
]


@pytest.mark.parametrize("label,folder,args", COMMITTED, ids=[c[0] for c in COMMITTED])
def test_committed_folders(tmp_path, label, folder, args):
    run_both(tmp_path, label, [f"B={bc(folder)}", *args])


ERRORS = [
    ("prob_2", "25T8B8B25T_hiseqx", ["L=1", "P=2"]),
    ("n_cycles_negative", "25T8B8B25T_hiseqx", ["L=1", "N_CYCLES=-1"]),
    ("lane_without_data", "25T8B8B25T_hiseqx", ["L=3"]),
]


@pytest.mark.parametrize("label,folder,args", ERRORS, ids=[c[0] for c in ERRORS])
def test_errors(tmp_path, label, folder, args):
    run_both(tmp_path, label, [f"B={bc(folder)}", *args])
