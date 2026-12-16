"""CollectHiSeqXPfFailMetrics against Picard 3.5.0: the exit status, both files whole after the
header lines at PROB_EXPLICIT_READS 0 and 1 (`O.pffail_summary_metrics`, and
`O.pffail_detailed_metrics` when P is above 0), the summary whole and the detailed rows a
subset of the P=1 rows at 0 < P < 1 (Picard samples with an unseeded Random), Picard's
exception text where the run fails, and the ERROR line of an exit 4.

Inputs: the committed BaseCalls directories of tests/data/illumina (BCL and gzip BCL with
per-tile and run-level positions, the synthetic EAMSS and CBCL folders).
"""
import re
import shutil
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
UNMATCHED = "Could not find a format with available files for the following data types: "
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


def run_both(tmp_path, label, args, subset=False, cwd=None):
    """Both tools with `args` plus `O=<dir>/x`, each writing into its own directory (and running
    there, or in `cwd`). Equal exit codes; on success the files whole (or, with `subset`, the
    summary whole and the detail rows checked by the caller); on failure Picard's exception text
    in ours, Picard's ERROR line of an exit 4, and no file left."""
    procs, dirs = {}, {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir(parents=True)
        dirs[side] = d
        full = [*args, f"O={d / 'x'}"]
        command = ["picard", TOOL, *full] if side == "picard" else [str(BAMMETRICS), TOOL, *full]
        procs[side] = subprocess.run(command, env=env() if side == "picard" else None,
                                     capture_output=True, text=True, cwd=cwd or d)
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
            if error is not None and error.startswith(UNMATCHED):
                # Picard's HashSet of enum constants follows identity hashes (R23): the
                # same types, in enum order here.
                ours = next(l for l in o.stderr.splitlines() if UNMATCHED in l)
                assert sorted(ours.split(UNMATCHED)[1].split(", ")) == sorted(error[len(UNMATCHED):].split(", "))
            elif error is not None:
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


def test_relative_basecalls_with_one_parent(tmp_path):
    """B=BaseCalls run from Data/Intensities: Picard's NullPointerException text."""
    run_both(tmp_path, "relative_one_parent", ["B=BaseCalls", "L=1"],
             cwd=DATA / "25T8B8B25T_hiseqx" / "Data" / "Intensities")


def copy_run(tmp_path, folder):
    out = tmp_path / "run"
    shutil.copytree(DATA / folder, out)
    return out


def test_short_s_locs(tmp_path):
    """s.locs cut by one position: the tile fails while it is read (exit 4)."""
    run = copy_run(tmp_path, "25T8B8B25T_hiseqx")
    locs = run / "Data" / "Intensities" / "s.locs"
    data = locs.read_bytes()
    count = int.from_bytes(data[8:12], "little") - 1
    locs.write_bytes(data[:8] + count.to_bytes(4, "little") + data[12:12 + 8 * count])
    run_both(tmp_path / "cmp", "short_s_locs", [f"B={run / BASECALLS}", "L=1", "P=1"])


def test_bad_filter_version(tmp_path):
    """One tile's filter of version 2: that tile fails while it is read (exit 4)."""
    run = copy_run(tmp_path, "25T8B8B25T_hiseqx")
    path = run / BASECALLS / "L001" / "s_1_1102.filter"
    data = bytearray(path.read_bytes())
    data[4] = 2
    path.write_bytes(bytes(data))
    p, o, _ = run_both(tmp_path / "cmp", "bad_filter_version", [f"B={run / BASECALLS}", "L=1", "P=1"])
    assert p.returncode == 4


def test_missing_cycle_fails_before_reading(tmp_path):
    """A BCL cycle missing for one tile: the provider fails on the main thread (exit 1)."""
    run = copy_run(tmp_path, "25T8B8B25T_hiseqx")
    (run / BASECALLS / "L001" / "C3.1" / "s_1_1102.bcl.gz").unlink()
    run_both(tmp_path / "cmp", "missing_cycle", [f"B={run / BASECALLS}", "L=1"])


def test_sampled_rows_are_a_subset(tmp_path):
    """0 < P < 1: Picard's Random is unseeded, so the summary is compared whole and the
    detailed rows must be a subsequence of Picard's P=1 rows."""
    for folder in ("25T8B25T", "synthetic/bcl_eamss"):
        label = folder.replace("/", "_")
        _, _, out = run_both(tmp_path / label, f"{label}_p1_for_subset", [f"B={bc(folder)}", "L=1", "P=1"])
        _, every = rows(out[DETAIL][0])
        d = tmp_path / label / "half"
        d.mkdir()
        done = subprocess.run([str(BAMMETRICS), TOOL, f"B={bc(folder)}", "L=1", "P=0.5", f"O={d / 'x'}"],
                              capture_output=True, text=True)
        assert done.returncode == 0, done.stderr
        assert body(d / SUMMARY) == out[SUMMARY][0]
        _, half = rows(body(d / DETAIL))
        assert 0 < len(half) < len(every), (len(half), len(every))
        rest = iter(every)
        assert all(any(r == e for e in rest) for r in half), f"{label}: a sampled row is not a P=1 row"
        RESULTS.append((f"{TOOL} {label}_p0.5_subset", 1, 1, f"{len(half)} of {len(every)} rows"))


# Cache folders (Picard's test data and the nf-core runs), skipped when absent.
CACHE = Path.home() / ".cache" / "bammetrics" / "picard-testdata" / "testdata" / "picard" / "illumina"
NFCORE_MISEQ = Path.home() / ".cache" / "bammetrics" / "nfcore-bcl" / "testdata" / "MiSeq" / "220422_M11111_0222_000000000-K9H97"
NFCORE_NOVASEQ = Path.home() / ".cache" / "bammetrics" / "nfcore-bcl-extract" / "novaseq" / "200624_A00834_0183_BHMTFYDRXX"

CACHED = [
    ("cache_125t125t", CACHE / "125T125T", ["L=1", "P=1"]),
    ("cache_cbcl_p0", CACHE / "151T8B8B151T_cbcl", ["L=1"]),
    ("cache_cbcl_p1", CACHE / "151T8B8B151T_cbcl", ["L=1", "P=1"]),
    ("nfcore_novaseq_p0", NFCORE_NOVASEQ, ["L=1"]),
    ("nfcore_miseq_p0", NFCORE_MISEQ, ["L=1"]),
    ("nfcore_miseq_p1", NFCORE_MISEQ, ["L=1", "P=1", "NP=4"]),
]


@pytest.mark.parametrize("label,run,args", CACHED, ids=[c[0] for c in CACHED])
def test_cached_folders(tmp_path, label, run, args):
    if not (run / BASECALLS).is_dir():
        pytest.skip(f"{run} is not in the cache")
    run_both(tmp_path, label, [f"B={run / BASECALLS}", *args])


# Tier D: folders of tests/concordance/illumina_inputs.py (run_folder.py, public sources only).
@pytest.fixture(scope="module")
def tier_d():
    import illumina_inputs
    out = illumina_inputs.OUT
    if not illumina_inputs.is_current(out):
        illumina_inputs.write_all(out)
    return out


TIER_D = [
    ("hiseqx_clocs", "hiseqx_clocs", ["L=1", "P=1"]),
    ("hiseqx_clocs_lane_2", "hiseqx_clocs", ["L=2", "P=1"]),
    ("hiseqx_locs", "hiseqx_locs", ["L=1", "P=1"]),
    ("hiseqx_locs_lane_2", "hiseqx_locs", ["L=2", "P=1", "NP=4"]),
    ("cbcl_multilane", "cbcl_multilane", ["L=1", "P=1"]),
    ("cbcl_multilane_lane_2", "cbcl_multilane", ["L=2"]),
    ("cbcl_tiles", "cbcl_tiles", ["L=1", "P=1", "NP=4"]),
    ("cbcl_empty_block", "cbcl_empty_block", ["L=1"]),
    ("cbcl_short_header", "cbcl_short_header", ["L=1"]),
    ("bcl_mixed", "bcl_mixed", ["L=1"]),
    ("filter_0x80", "filter_0x80", ["L=1"]),
    ("locs_version2", "locs_version2", ["L=1"]),
]


@pytest.mark.parametrize("label,folder,args", TIER_D, ids=[c[0] for c in TIER_D])
def test_tier_d_folders(tmp_path, tier_d, label, folder, args):
    run_both(tmp_path, label, [f"B={tier_d / folder / BASECALLS}", *args])


def test_gz_short_cycle_is_refused(tmp_path, tier_d):
    """A gzip cycle shorter than the first: Picard reuses the bytes of the previous chunk and
    exits 0; bammetrics fails the tile (R22, KNOWN_DIFFERENCES) with exit 4 and no file."""
    args = [f"B={tier_d / 'gz_short_cycle' / BASECALLS}", "L=1", f"O={tmp_path / 'x'}"]
    picard = subprocess.run(["picard", TOOL, *args], env=env(), capture_output=True, text=True, cwd=tmp_path)
    assert picard.returncode == 0, picard.stderr[-800:]
    (tmp_path / "ours").mkdir()
    args[-1] = f"O={tmp_path / 'ours' / 'x'}"
    ours = subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True)
    assert ours.returncode == 4, ours.stderr
    assert "holds 15 clusters, the first cycle holds 20" in ours.stderr
    assert not (tmp_path / "ours" / SUMMARY).exists()
    RESULTS.append((f"{TOOL} gz_short_cycle", 0, 0, "departure: bammetrics exit 4, Picard 0"))


def test_values_are_distinct():
    """Three distinct values in each count column but PF_FAIL_MISALIGNED (always 0)."""
    assert SEEN["runs"] >= 30, SEEN["runs"]
    for column in COUNTS:
        assert len(SEEN[column]) >= 3, (column, SEEN[column])
