"""CheckFingerprint and the two haplotype map tools against Picard 3.5.0, oracle tier C
(wave W26, ruling R24): the exit criterion of docs/07 row W26.

Inputs are the synthetic corpus of fingerprint_inputs.py: three haplotype maps on the
foundation reference, 12 synthetic people sampled to VCF (GT and PL) and BAM, and 100
seeded cases (50 the observed person sequenced, 10 a twin, 30 another person, 10 a 50/50
mix; depth 1 to 30; one to three read groups). All 100 CheckFingerprint cases run through
one JVM (`PicardBatch.java`, class `picard.fingerprint.CheckFingerprint`, under the Picard
queue lock) and once through bammetrics each, from the same absolute paths, so the read
group rows come in one order (Picard orders them by a hash of the input path).

Gate (R24):
- exit codes equal in all 100 cases (0, or 2 when a read group has no valid check, or 1
  when the expected sample is not in GENOTYPES);
- every string and integer cell equal in all 100 cases, class, columns, row counts and
  row order equal;
- every Double cell equal as printed in at least 98 cases; a Double that differs is one
  unit apart in the last printed digit, and the report lists the case, row and column.

The two map tools run on `map_tool_cases(out)` in one JVM batch: every case's exit code
equal, every VCF (header and record lines, the date and command lines aside) and every
lifted map equal as text, and no file where Picard fails.
"""
import gzip
import subprocess
from collections import Counter

import pytest

import fingerprint_inputs as fi
from cases import BAMMETRICS
from compare import compare_metrics_tier_c, diff_vcf
from conftest import RESULTS
from picard_metrics import parse_picard_metrics
from run_picard import picard_batch

CHECK = "picard.fingerprint.CheckFingerprint"
SUMMARY, DETAIL = ".fingerprinting_summary_metrics", ".fingerprinting_detail_metrics"
KEYS = {SUMMARY: ("READ_GROUP", "SAMPLE"), DETAIL: ("READ_GROUP", "SAMPLE", "SNP")}
CASE_SEEDS = fi.CASE_SEEDS
DOUBLE_CASES_AT_LEAST = 98


def picard_line(case, prefix):
    return [CHECK, f"I={case.bam}", f"G={case.genotypes}", f"H={case.map}", f"O={prefix}",
            *case.args, "VERBOSITY=ERROR", "QUIET=true"]


def run_cases(out, tmp_path):
    """Every case of `CASE_SEEDS` through Picard (one JVM) and bammetrics. Returns a
    list of dicts: `case`, `plan`, `picard` and `ours` prefixes, both exit codes."""
    cases = [fi.case(out, seed) for seed in CASE_SEEDS]
    (tmp_path / "picard").mkdir()
    (tmp_path / "ours").mkdir()
    lines = [picard_line(case, tmp_path / "picard" / f"c{case.seed}") for case in cases]
    codes = picard_batch(lines, tmp_path)
    done = []
    for case, code in zip(cases, codes):
        ours = tmp_path / "ours" / f"c{case.seed}"
        run = subprocess.run(
            [str(BAMMETRICS), "CheckFingerprint", f"I={case.bam}", f"G={case.genotypes}",
             f"H={case.map}", f"O={ours}", *case.args], capture_output=True, text=True)
        done.append({"case": case, "plan": fi.plan(case.seed), "picard_code": code,
                     "ours_code": run.returncode, "stderr": run.stderr,
                     "picard": tmp_path / "picard" / f"c{case.seed}", "ours": ours})
    return done


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    return run_cases(fi.corpus(), tmp_path_factory.mktemp("tier_c"))


def files_of(result):
    return {suffix: (result["picard"].with_name(result["picard"].name + suffix),
                     result["ours"].with_name(result["ours"].name + suffix))
            for suffix in (SUMMARY, DETAIL)}


def test_hundred_cases(results):
    """The R24 gate."""
    assert len(results) == 100
    problems, near, exact, per_case_near = [], [], 0, Counter()
    for r in results:
        seed = r["case"].seed
        if r["picard_code"] != r["ours_code"]:
            problems.append(f"case {seed}: exit Picard {r['picard_code']}, "
                            f"bammetrics {r['ours_code']}: {r['stderr'][-200:]}")
            continue
        for suffix, (picard, ours) in files_of(r).items():
            if not picard.exists() or not ours.exists():
                if picard.exists() != ours.exists():
                    problems.append(f"case {seed} {suffix}: file on one side only "
                                    f"(Picard {picard.exists()}, bammetrics {ours.exists()})")
                continue
            tier = compare_metrics_tier_c(picard, ours, KEYS[suffix])
            problems += [f"case {seed} {suffix}: {p}" for p in tier.problems]
            problems += [f"case {seed} {suffix} row {k} {c}: Picard {a!r}, bammetrics {b!r}"
                         for k, c, a, b in tier.bad_cells]
            exact += tier.exact_cells
            for k, c, a, b in tier.near_cells:
                near.append((seed, suffix, k, c, a, b))
                per_case_near[seed] += 1
    assert not problems, f"{len(problems)} differences:\n  " + "\n  ".join(problems[:30])
    equal_cases = len(results) - len(per_case_near)
    listing = "\n  ".join(f"case {s} {x} row {k} {c}: Picard {a} bammetrics {b}"
                          for s, x, k, c, a, b in near)
    RESULTS.append(("CheckFingerprint tier C", exact, exact + len(near),
                    f"{equal_cases}/100 cases equal as printed, {len(near)} near cells"))
    assert equal_cases >= DOUBLE_CASES_AT_LEAST, (
        f"Doubles equal as printed in {equal_cases} of 100 cases, the gate wants "
        f"{DOUBLE_CASES_AT_LEAST}:\n  {listing}")
    if near:
        print(f"{len(near)} Double cells one unit apart in the last printed digit:\n  {listing}")


def test_case_coverage(results):
    """Every option value of the case table is drawn, and the cases are not all one
    outcome: at least 10 cases exit 2 and at least 40 match (LOD_EXPECTED_SAMPLE above 5)."""
    plans = [r["plan"] for r in results]
    assert {p.kind for p in plans} == {"same", "twin", "other", "mix"}
    assert {p.map for p in plans} == {"map_small", "map_main", "map_edge"}
    assert {p.depth for p in plans} == set(fi.DEPTHS)
    assert {p.read_groups for p in plans} == {1, 2, 3}
    assert {p.with_pl for p in plans} == {True, False}
    flags = {a.split("=")[0] + "=" + a.split("=")[1] if a.startswith(
        ("GENOTYPE_LOD_THRESHOLD", "IGNORE_READ_GROUPS")) else a.split("=")[0] for p in plans
        for a in p.args}
    assert flags == {"EXPECTED_SAMPLE_ALIAS", "GENOTYPE_LOD_THRESHOLD=3.0",
                     "GENOTYPE_LOD_THRESHOLD=1.0", "IGNORE_READ_GROUPS=true"}, flags
    assert any(not any(a.startswith("EXPECTED_SAMPLE_ALIAS") for a in p.args) for p in plans)
    assert any(not any(a.startswith("GENOTYPE_LOD_THRESHOLD") for a in p.args) for p in plans)
    codes = Counter(r["picard_code"] for r in results)
    assert codes[2] >= 10, f"cases that exit 2: {codes}"
    matching = 0
    for r in results:
        summary = files_of(r)[SUMMARY][0]
        if summary.exists():
            rows = parse_picard_metrics(summary).rows
            matching += any(float(row["LOD_EXPECTED_SAMPLE"] or 0) > 5 for row in rows)
    assert matching >= 40, f"cases with a LOD above 5: {matching}"
    RESULTS.append(("CheckFingerprint tier C coverage", matching, 100,
                    f"exit codes {dict(codes)}, LOD above 5 in {matching}"))


def text_of(path):
    data = path.read_bytes()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def test_map_tool_cases(tmp_path):
    """ConvertHaplotypeDatabaseToVcf and LiftOverHaplotypeMap on the tier C inputs, whole
    files, one JVM batch (the JVM runs in the corpus directory: one case holds relative
    paths)."""
    out = fi.corpus()
    cases = fi.map_tool_cases(out)
    assert {c.tool for c in cases} == {"ConvertHaplotypeDatabaseToVcf", "LiftOverHaplotypeMap"}
    (tmp_path / "picard").mkdir()
    (tmp_path / "ours").mkdir()
    lines = [[f"picard.fingerprint.{c.tool}", *c.args, f"O={tmp_path / 'picard' / c.output}",
              "VERBOSITY=ERROR", "QUIET=true"] for c in cases]
    codes = picard_batch(lines, tmp_path, cwd=out)
    problems, outcomes = [], Counter()
    for case, code in zip(cases, codes):
        ours = tmp_path / "ours" / case.output
        run = subprocess.run([str(BAMMETRICS), case.tool, *case.args, f"O={ours}"],
                             cwd=out, capture_output=True, text=True)
        picard = tmp_path / "picard" / case.output
        if code in (0, 101):
            if run.returncode != code:
                problems.append(f"{case.name}: exit Picard {code}, bammetrics "
                                f"{run.returncode}: {run.stderr[-200:]}")
                continue
            outcomes["equal" if code == 0 else "partial"] += 1
            if case.tool.startswith("Convert"):
                found = diff_vcf(picard, ours)
                if found:
                    problems.append(f"{case.name}: {found[0]}")
            elif text_of(picard) != text_of(ours):
                problems.append(f"{case.name}: lifted maps differ")
        else:
            outcomes["fail"] += 1
            if run.returncode in (0, 101) or ours.exists():
                problems.append(f"{case.name}: Picard exit {code}, bammetrics "
                                f"{run.returncode}, file {ours.exists()}")
    assert not problems, f"{len(problems)} of {len(cases)} differ:\n  " + "\n  ".join(problems[:20])
    assert outcomes["equal"] >= 10 and outcomes["partial"] >= 3, outcomes
    RESULTS.append(("map tools tier C", len(cases), len(cases), f"{dict(outcomes)}"))
