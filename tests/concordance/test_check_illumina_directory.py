"""CheckIlluminaDirectory against Picard 3.5.0: the exit status, the log lines without their
timestamps (CheckIlluminaDirectory and CbclReader entries, the blank line after the first),
`./errors.count` of each side (each tool runs in a directory of its own), and Picard's
exception text where the run fails.

Inputs: the committed BaseCalls directories of tests/data/illumina (BCL and gzip BCL lanes with
a synthetic InterOp/TileMetricsOut.bin; the synthetic CBCL and failing folders).
"""
import re
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "CheckIlluminaDirectory"
DATA = ROOT / "tests" / "data" / "illumina"
BASECALLS = Path("Data") / "Intensities" / "BaseCalls"
CLASSES = "CheckIlluminaDirectory|CbclReader"
PICARD_ENTRY = re.compile(rf"^(INFO|WARNING|ERROR|DEBUG)\t\d{{4}}-\d\d-\d\d \d\d:\d\d:\d\d\t({CLASSES})\t(.*)$")
OUR_ENTRY = re.compile(rf"^(INFO|WARNING|ERROR|DEBUG)\t({CLASSES})\t(.*)$")
SEEN = {"runs": 0, "lines": 0, "failures": set()}


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    return out


def log_lines(stderr, picard_side):
    """The entries as LEVEL\\tClass\\tmessage; an entry followed by an empty line (Picard's first
    message ends in a line end) gets "\\n" appended."""
    pattern = PICARD_ENTRY if picard_side else OUR_ENTRY
    lines = stderr.split("\n")
    entries = []
    for i, line in enumerate(lines):
        m = pattern.match(line)
        if not m or not m.group(3):
            continue
        entry = f"{m.group(1)}\t{m.group(2)}\t{m.group(3)}"
        if i + 2 < len(lines) and lines[i + 1] == "":
            entry += "\n"
        entries.append(entry)
    return entries


def picard_error(stderr):
    for line in stderr.splitlines():
        m = re.match(r"^Exception in thread \"main\" [\w.$]+: (.*)$", line)
        if m:
            return m.group(1)
    return None


def run_both(tmp_path, label, args, face=TOOL):
    """Both tools with `args`, each in its own working directory; the log lines, exit codes and
    errors.count files must be equal."""
    procs, dirs = {}, {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir()
        dirs[side] = d
        command = ["picard", TOOL, *args] if side == "picard" else [str(BAMMETRICS), face, *args]
        procs[side] = subprocess.run(command, env=env() if side == "picard" else None,
                                     capture_output=True, text=True, cwd=d)
    p, o = procs["picard"], procs["ours"]
    assert o.returncode == p.returncode, f"{label}: exit {o.returncode}, Picard {p.returncode}:\n{o.stderr[-1500:]}\n{p.stderr[-1500:]}"
    want, got = log_lines(p.stderr, True), log_lines(o.stderr, False)
    assert got == want, f"{label}: log lines differ\n--- picard\n" + "\n".join(want) + "\n--- bammetrics\n" + "\n".join(got)
    counts = {side: (d / "errors.count").read_bytes() if (d / "errors.count").exists() else None
              for side, d in dirs.items()}
    assert counts["ours"] == counts["picard"], f"{label}: errors.count {counts}"
    error = picard_error(p.stderr)
    if error is not None:
        assert error in o.stderr, f"{label}: {error!r} not in {o.stderr[-800:]!r}"
    SEEN["runs"] += 1
    SEEN["lines"] += len(want)
    if counts["picard"]:
        SEEN["failures"].add(counts["picard"])
    RESULTS.append((f"{TOOL} {label}", len(want), len(want), f"identical, exit {p.returncode}"))
    return p, o


def basecalls(folder):
    return DATA / folder / BASECALLS


COMMITTED = [
    ("25t8b25t", "25T8B25T", ["RS=25T8B25T", "L=1"]),
    ("25t8b8b25t_lanes", "25T8B8B25T", ["RS=25T8B8B25T", "L=1", "L=2"]),
    ("hiseqx", "25T8B8B25T_hiseqx", ["RS=25T8B8B25T", "L=1"]),
    ("hiseqx_tiles", "25T8B8B25T_hiseqx", ["RS=25T8B8B25T", "L=1", "T=1101"]),
    ("hiseqx_tile_absent", "25T8B8B25T_hiseqx", ["RS=25T8B8B25T", "L=1", "T=9999"]),
    ("lane_twice", "25T8B25T", ["RS=25T8B25T", "L=1", "L=1"]),
    ("data_type_barcodes", "25T8B25T", ["RS=25T8B25T", "L=1", "DT=Barcodes"]),
    ("data_type_pf", "25T8B25T", ["RS=25T8B25T", "L=1", "DT=PF"]),
    ("skips", "25T8B25T", ["RS=5S20T8S25T", "L=1"]),
    ("lane_two_missing", "25T8B25T", ["RS=25T8B25T", "L=1", "L=2"]),
    ("bcl_gap", "synthetic/bcl_gap", ["RS=25T8B25T", "L=1"]),
    ("bcl_gap_tiles", "synthetic/bcl_gap", ["RS=25T8B25T", "L=1", "T=1101"]),
    ("bcl_eamss", "synthetic/bcl_eamss", ["RS=24T", "L=1"]),
    ("cbcl_ok", "synthetic/cbcl_ok", ["RS=12T2B10T", "L=1"]),
    ("cbcl_ok_tiles_ignored", "synthetic/cbcl_ok", ["RS=12T2B10T", "L=1", "T=9999"]),
    ("cbcl_pf_only", "synthetic/cbcl_pf_only", ["RS=12T2B10T", "L=1"]),
    ("cbcl_bad_size", "synthetic/cbcl_bad_size", ["RS=12T2B10T", "L=1"]),
    ("lane_zero", "25T8B25T", ["RS=25T8B25T", "L=0"]),
    ("bad_read_structure", "25T8B25T", ["RS=25X", "L=1"]),
    ("verbosity_warning", "synthetic/bcl_gap", ["RS=25T8B25T", "L=1", "VERBOSITY=WARNING"]),
]


@pytest.mark.parametrize("label,folder,args", COMMITTED, ids=[c[0] for c in COMMITTED])
def test_committed_folders(tmp_path, label, folder, args):
    run_both(tmp_path, label, [f"B={basecalls(folder)}", *args])


def test_fake_files_refused(tmp_path):
    for option in ("FAKE_FILES=true", "LINK_LOCS=true"):
        o = subprocess.run([str(BAMMETRICS), TOOL, f"B={basecalls('25T8B25T')}", "RS=25T8B25T", "L=1", option],
                           capture_output=True, text=True, cwd=tmp_path)
        assert o.returncode != 0 and "writes into the run folder and is not supported" in o.stderr
        assert not (tmp_path / "errors.count").exists()


def test_verb_face_writes_errors_count(tmp_path):
    o = subprocess.run([str(BAMMETRICS), "check-illumina-directory", str(basecalls("synthetic/bcl_gap")),
                        "--read-structure", "25T8B25T", "--lanes", "1", "-q"],
                       capture_output=True, text=True, cwd=tmp_path)
    assert o.returncode == 1, o.stderr
    assert (tmp_path / "errors.count").read_text() == "61"
    RESULTS.append((f"{TOOL} verb face", 1, 1, "errors.count 61, exit 1"))
