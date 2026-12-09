"""CrosscheckFingerprints and ClusterCrosscheckMetrics against Picard 3.5.0, oracle tier C
(wave W27, ruling R27): the exit criterion of docs/07 row W27.

Inputs are crosscheck_inputs.py: the 60 configurations (BAM sets of one, two and three
libraries per file, wide BAMs of 13, 20 and 40 read groups that cross HashMap's resize, VCF
sets, SECOND_INPUT, every value option, two more maps, empty read groups) and the cluster
graphs. Each configuration runs through one JVM (`PicardBatch.java`, class
`picard.fingerprint.CrosscheckFingerprints`, under the Picard queue lock) and once through
bammetrics, from the same absolute paths, so both read the file URIs the rows order by.

Gates:
- `NUM_THREADS=1`: exit codes equal in all 60; class, columns, row count and row order equal
  in all 60; strings, enums and integers equal; Doubles equal as printed in at least 58
  configurations, a near cell (one unit of the 6th digit) only where a group is merged
  (CROSSCHECK_BY not READGROUP), because Picard sums a merged group's log likelihoods in the
  order of a HashSet of identity hashes; the matrix likewise at 4 digits. The row order of
  L1, L2, L3 and the 13, 20 and 40 read group sets under all four CROSSCHECK_BY is the
  24-configuration gate of `test_row_order_three_library_counts`.
- `NUM_THREADS=4`: the same 60 matched on (LEFT_GROUP_VALUE, RIGHT_GROUP_VALUE), every Double
  within 1e-5 relative or 1.5e-6 absolute, strings and integers equal.
- ClusterCrosscheckMetrics: whole file after the two StringHeader lines byte for byte and
  exit codes equal, on the cluster graphs and on Picard's own crosscheck files.
"""
import subprocess
from collections import Counter

import pytest

import crosscheck_inputs as ci
from cases import BAMMETRICS
from compare import (compare_crosscheck_tier_c, compare_matrix, matrix_rule, tier_c_cell,
                     tier_c_cell_relative)
from conftest import RESULTS
from run_picard import picard_batch

CROSSCHECK = "picard.fingerprint.CrosscheckFingerprints"
CLUSTER = "picard.fingerprint.ClusterCrosscheckMetrics"
DOUBLE_CONFIGS_AT_LEAST = 58
ORDER_SET_PREFIXES = ("l1_", "l2_", "l3_", "w13_", "w20_", "w40_")
BYS = ("file", "sample", "library", "readgroup")


def arguments(config, threads, prefix):
    """The KEY=VALUE list of one side; MATRIX_OUTPUT only without SECOND_INPUT (Picard refuses
    both together)."""
    args = [*[f"INPUT={p}" for p in config.inputs],
            *[f"SECOND_INPUT={p}" for p in config.second_inputs],
            f"HAPLOTYPE_MAP={config.map}", *config.args, f"NUM_THREADS={threads}",
            f"OUTPUT={prefix}.txt"]
    if not config.second_inputs:
        args.append(f"MATRIX_OUTPUT={prefix}.matrix")
    return args


def run_configs(configs, threads, tmp_path):
    """Every configuration through Picard (one JVM) and bammetrics. Returns a list of dicts:
    `config`, `picard` and `ours` prefixes, `picard_code`, `ours_code`, `stderr`."""
    (tmp_path / "picard").mkdir()
    (tmp_path / "ours").mkdir()
    prefixes = [(tmp_path / "picard" / c.name, tmp_path / "ours" / c.name) for c in configs]
    lines = [[CROSSCHECK, *arguments(c, threads, p), "VERBOSITY=ERROR", "QUIET=true"]
             for c, (p, _) in zip(configs, prefixes)]
    codes = picard_batch(lines, tmp_path)
    done = []
    for c, (p, o), code in zip(configs, prefixes, codes):
        run = subprocess.run([str(BAMMETRICS), "CrosscheckFingerprints", *arguments(c, threads, o)],
                             capture_output=True, text=True)
        done.append({"config": c, "picard": p, "ours": o, "picard_code": code,
                     "ours_code": run.returncode, "stderr": run.stderr})
    return done


def suffixed(prefix, suffix):
    return prefix.with_name(prefix.name + suffix)


def both(result, suffix):
    return suffixed(result["picard"], suffix), suffixed(result["ours"], suffix)


@pytest.fixture(scope="module")
def configs():
    return ci.configs(ci.corpus())


@pytest.fixture(scope="module")
def threads_1(configs, tmp_path_factory):
    return run_configs(configs, 1, tmp_path_factory.mktemp("threads_1"))


@pytest.fixture(scope="module")
def threads_4(configs, tmp_path_factory):
    return run_configs(configs, 4, tmp_path_factory.mktemp("threads_4"))


def judge(results, by_key, metrics_rule, matrix_rule_, ordered):
    """Per configuration: problems, bad cells and near cells over the metrics file and the
    matrix. A file on one side only is a problem."""
    found = []
    for r in results:
        entry = {"name": r["config"].name, "problems": [], "bad": [], "near": [], "exact": 0}
        found.append(entry)
        if r["picard_code"] != r["ours_code"]:
            entry["problems"].append(f"exit Picard {r['picard_code']}, bammetrics "
                                     f"{r['ours_code']}: {r['stderr'][-200:]}")
            continue
        for suffix in (".txt", ".matrix"):
            picard, ours = both(r, suffix)
            if picard.exists() != ours.exists():
                entry["problems"].append(f"{suffix}: Picard {picard.exists()}, "
                                         f"bammetrics {ours.exists()}")
            if not picard.exists() or not ours.exists():
                continue
            tier = (compare_crosscheck_tier_c(picard, ours, by_key, metrics_rule)
                    if suffix == ".txt" else
                    compare_matrix(picard, ours, matrix_rule_, ordered=ordered))
            entry["problems"] += [f"{suffix}: {p}" for p in tier.problems]
            entry["bad"] += [(suffix, *cell) for cell in tier.bad_cells]
            entry["near"] += [(suffix, *cell) for cell in tier.near_cells]
            entry["exact"] += tier.exact_cells
    return found


def report(found):
    lines = []
    for e in found:
        lines += [f"{e['name']}: {p}" for p in e["problems"]]
        lines += [f"{e['name']} {s} row {k} {c}: Picard {a!r}, bammetrics {b!r}"
                  for s, k, c, a, b in e["bad"]]
    return lines


def test_row_order_three_library_counts(threads_1):
    """R27 a: row order, columns and counts equal on the 24 configurations of the sets with
    one, two and three libraries and 13, 20 and 40 read groups under the four CROSSCHECK_BY,
    and Picard's own exit code and files."""
    chosen = [r for r in threads_1 if r["config"].name.startswith(ORDER_SET_PREFIXES)
              and r["config"].name.rsplit("_", 1)[-1] in BYS and not r["config"].second_inputs
              and len(r["config"].args) == 1]
    assert len(chosen) == 24, [r["config"].name for r in chosen]
    found = judge(chosen, False, tier_c_cell, matrix_rule, True)
    problems = [p for e in found for p in e["problems"] if "row order" in p or "exit" in p
                or "count" in p or "columns" in p or "Picard" in p]
    assert not problems, "\n  ".join(problems[:20])
    orders = Counter(len(parse_rows(r)) for r in chosen)
    RESULTS.append(("Crosscheck row order tier C", 24, 24, f"rows per file {dict(orders)}"))


def parse_rows(result):
    from picard_metrics import parse_picard_metrics
    picard, _ = both(result, ".txt")
    return parse_picard_metrics(picard).rows if picard.exists() else []


def test_cases_threads_1(threads_1):
    """R27 b."""
    assert len(threads_1) == 60
    found = judge(threads_1, False, tier_c_cell, matrix_rule, True)
    lines = report(found)
    assert not lines, f"{len(lines)} differences:\n  " + "\n  ".join(lines[:30])
    near = [e for e in found if e["near"]]
    for e in near:
        by = [a for a in next(r for r in threads_1 if r["config"].name == e["name"])["config"].args
              if a.startswith("CROSSCHECK_BY")]
        assert by != ["CROSSCHECK_BY=READGROUP"], f"{e['name']}: a near cell without a merge"
    equal = len(found) - len(near)
    listing = "\n  ".join(f"{e['name']} {s} row {k} {c}: Picard {a} bammetrics {b}"
                          for e in near for s, k, c, a, b in e["near"])
    RESULTS.append(("Crosscheck tier C N=1", sum(e["exact"] for e in found),
                    sum(e["exact"] + len(e["near"]) for e in found),
                    f"{equal}/60 configurations equal as printed, {len(near)} near"))
    assert equal >= DOUBLE_CONFIGS_AT_LEAST, (
        f"Doubles equal as printed in {equal} of 60, the gate wants "
        f"{DOUBLE_CONFIGS_AT_LEAST}:\n  {listing}")
    if near:
        print(f"{len(near)} configurations with a Double one unit apart:\n  {listing}")


def test_cases_threads_4(threads_4):
    """R27 c: rows matched by key, 1e-5 relative."""
    assert len(threads_4) == 60
    found = judge(threads_4, True, tier_c_cell_relative, matrix_rule, False)
    lines = report(found)
    assert not lines, f"{len(lines)} differences:\n  " + "\n  ".join(lines[:30])
    exact = sum(e["exact"] for e in found)
    near = sum(len(e["near"]) for e in found)
    RESULTS.append(("Crosscheck tier C N=4", exact, exact + near, f"{near} near cells"))


def test_config_coverage(configs, threads_1):
    """The 60 configurations reach all four CROSSCHECK_BY, both modes, SECOND_INPUT, every
    value option and a VCF input, and the outcomes are not all one: files written with exit 0,
    files written with a mismatch exit, and no file."""
    args = {a.split("=")[0] + ("=" + a.split("=")[1] if a.startswith(("CROSSCHECK_BY", "CROSSCHECK_MODE"))
                               else "") for c in configs for a in c.args}
    for by in ("FILE", "SAMPLE", "LIBRARY", "READGROUP"):
        assert f"CROSSCHECK_BY={by}" in args, by
    assert {"CROSSCHECK_MODE=CHECK_ALL_OTHERS", "CROSSCHECK_MODE=CHECK_SAME_SAMPLE"} <= args
    for option in ("LOD_THRESHOLD", "LOSS_OF_HET_RATE", "MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK",
                   "CALCULATE_TUMOR_AWARE_RESULTS", "ALLOW_DUPLICATE_READS", "OUTPUT_ERRORS_ONLY"):
        assert option in args, option
    assert any(c.second_inputs for c in configs)
    assert any(str(p).endswith(".vcf.gz") for c in configs for p in c.inputs)
    assert len({c.name for c in configs}) == 60
    codes = Counter(r["picard_code"] for r in threads_1)
    written = Counter(both(r, ".txt")[0].exists() for r in threads_1)
    assert written[True] >= 40 and written[False] >= 1, (codes, written)
    assert codes[0] >= 10, codes
    RESULTS.append(("Crosscheck tier C coverage", len(configs), 60,
                    f"exit codes {dict(codes)}, files {dict(written)}"))


def after_headers(path):
    """The file after its two StringHeader lines (four lines)."""
    return path.read_bytes().split(b"\n", 4)[4]


def test_cluster_tier_c(threads_1, tmp_path):
    """The cluster graphs and Picard's own crosscheck files through both tools: exit codes
    equal, no file where Picard fails, the file after the header lines byte for byte."""
    inputs = dict(ci.cluster_cases(ci.corpus()))
    for r in threads_1:
        picard = suffixed(r["picard"], ".txt")
        if picard.exists():
            inputs[f"picard_{r['config'].name}"] = picard
    runs = [(name, path, lod) for name, path in inputs.items() for lod in (0, 5)
            if lod == 0 or name.startswith(("big", "picard_"))]
    (tmp_path / "picard").mkdir()
    lines = [[CLUSTER, f"INPUT={path}", f"OUTPUT={tmp_path / 'picard' / f'{k}.txt'}",
              f"LOD_THRESHOLD={lod}", "VERBOSITY=ERROR", "QUIET=true"]
             for k, (_, path, lod) in enumerate(runs)]
    codes = picard_batch(lines, tmp_path)
    problems, outcomes = [], Counter()
    for k, ((name, path, lod), code) in enumerate(zip(runs, codes)):
        picard_out = tmp_path / "picard" / f"{k}.txt"
        ours = tmp_path / f"ours_{k}.txt"
        run = subprocess.run([str(BAMMETRICS), "ClusterCrosscheckMetrics", f"INPUT={path}",
                              f"OUTPUT={ours}", f"LOD_THRESHOLD={lod}"], capture_output=True,
                             text=True)
        if run.returncode != code:
            problems.append(f"{name} LOD {lod}: exit Picard {code}, bammetrics "
                            f"{run.returncode}: {run.stderr[-200:]}")
        elif code != 0:
            outcomes["fail"] += 1
            if ours.exists():
                problems.append(f"{name} LOD {lod}: bammetrics left a file after exit {code}")
        else:
            outcomes["equal"] += 1
            if after_headers(picard_out) != after_headers(ours):
                problems.append(f"{name} LOD {lod}: the clustered files differ")
    assert not problems, f"{len(problems)} of {len(runs)} differ:\n  " + "\n  ".join(problems[:20])
    assert outcomes["equal"] >= 40, outcomes
    RESULTS.append(("ClusterCrosscheckMetrics tier C", len(runs), len(runs), f"{dict(outcomes)}"))
