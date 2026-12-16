"""ClusterCrosscheckMetrics against Picard 3.5.0 (wave W27).

Truth is Picard's own clustering of the same input at the same LOD_THRESHOLD: the whole file
after the two StringHeader lines byte for byte, and the exit code. Inputs:

- Picard's CrosscheckFingerprints files on the W26 tier C corpus (fingerprint_inputs.py):
  `cc_multi` (multi.vcf.gz by SAMPLE) and `cc_bams` (ten case BAMs by READGROUP), the inputs
  of spec-Cluster section 8;
- the graphs of crosscheck_inputs.cluster_cases (the 27 Picard clustered in the research,
  chain3 rebuilt, and big_10000);
- the cluster_*.txt fixtures of tests/data/fingerprint;
- the inputs of spec-Cluster section 5, built here from a fixture's text.

Picard fails: bammetrics fails, writes no file, and its sentence is in Picard's standard error,
or, for the three cases where Picard throws in its own code (a null LOD_SCORE, rows of another
class, no OUTPUT), Picard's exception is the one the sentence names.
"""
import subprocess
from pathlib import Path

import pytest

import crosscheck_inputs as ci
import fingerprint_inputs as fi
from cases import BAMMETRICS
from run_picard import picard_batch, picard_env

TOOL = "ClusterCrosscheckMetrics"
CLASS = "picard.fingerprint.ClusterCrosscheckMetrics"
CROSSCHECK = "picard.fingerprint.CrosscheckFingerprints"
REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
CLASS_LINE = "## METRICS CLASS\tpicard.fingerprint.CrosscheckMetric"


def after_headers(path):
    """The file after its two StringHeader lines (four lines)."""
    return path.read_bytes().split(b"\n", 4)[4]


def rows(path):
    """The data rows of a clustered file."""
    lines = path.read_text().split("\n")
    if "CLUSTER\tCLUSTER_SIZE" not in "\n".join(lines):
        return []
    start = next(i for i, line in enumerate(lines) if line.startswith("CLUSTER\t")) + 1
    out = []
    for line in lines[start:]:
        if not line:
            break
        out.append(line.split("\t"))
    return out


def ours(input_path, out, lod=None, cwd=REPO):
    args = [str(BAMMETRICS), TOOL, f"I={input_path}", f"O={out}"]
    if lod is not None:
        args.append(f"LOD={lod}")
    return subprocess.run(args, cwd=cwd, capture_output=True, text=True)


def compare_batch(runs, tmp_path):
    """`runs`: (label, input, lod). One JVM for every Picard run, then bammetrics on each;
    the exit codes and the files after the header lines equal."""
    lines, outs = [], []
    for k, (label, input_path, lod) in enumerate(runs):
        picard_out, our_out = tmp_path / f"picard_{k}.txt", tmp_path / f"ours_{k}.txt"
        lines.append([CLASS, f"I={input_path}", f"O={picard_out}", f"LOD={lod}",
                      "VERBOSITY=ERROR", "QUIET=true"])
        outs.append((label, input_path, lod, picard_out, our_out))
    codes = picard_batch(lines, tmp_path)
    for code, (label, input_path, lod, picard_out, our_out) in zip(codes, outs):
        done = ours(input_path, our_out, lod)
        assert done.returncode == code, f"{label} LOD={lod}: {done.stderr}"
        if code != 0:
            assert not our_out.exists(), label
            continue
        assert after_headers(picard_out) == after_headers(our_out), f"{label} LOD={lod}"
    return len(runs)


@pytest.fixture(scope="module")
def corpus():
    return fi.corpus()


@pytest.fixture(scope="module")
def crosschecks(corpus, tmp_path_factory):
    """Picard's crosscheck files of spec-Cluster section 8."""
    where = tmp_path_factory.mktemp("crosschecks")
    hmap = corpus / "map_main.haplotype_map.txt"
    multi = corpus / "people" / "map_main" / "multi.vcf.gz"
    bams = [corpus / "cases" / f"case_{s}.bam" for s in (1, 3, 5, 7, 8, 11, 12, 14, 15, 16)]
    lines = [
        [CROSSCHECK, f"INPUT={multi}", f"HAPLOTYPE_MAP={hmap}", "CROSSCHECK_BY=SAMPLE",
         f"OUTPUT={where / 'cc_multi.txt'}", "VERBOSITY=ERROR", "QUIET=true"],
        [CROSSCHECK, *(f"INPUT={b}" for b in bams), f"HAPLOTYPE_MAP={hmap}",
         "CROSSCHECK_BY=READGROUP", f"OUTPUT={where / 'cc_bams.txt'}", "VERBOSITY=ERROR",
         "QUIET=true"],
    ]
    picard_batch(lines, where)
    for name in ("cc_multi.txt", "cc_bams.txt"):
        assert (where / name).exists(), name
    return where


def test_cc_multi(crosschecks, tmp_path):
    runs = [("cc_multi", crosschecks / "cc_multi.txt", lod)
            for lod in ("0", "-1000", "-Infinity", "40", "100", "NaN")]
    compare_batch(runs, tmp_path)
    # The research's counts: one cluster of 12 at -1000 (144 rows), 6 rows at 40.
    assert [r[1] for r in rows(tmp_path / "ours_1.txt")] == ["12"] * 144
    assert len(rows(tmp_path / "ours_3.txt")) == 6


def test_cc_bams(crosschecks, tmp_path):
    runs = [("cc_bams", crosschecks / "cc_bams.txt", lod) for lod in ("0", "3", "-5")]
    compare_batch(runs, tmp_path)


def test_cases(tmp_path):
    cases = ci.cluster_cases(ci.corpus())
    runs = [(name, path, "0") for name, path in sorted(cases.items())]
    runs += [("rand_30_1", cases["rand_30_1"], "-2"), ("chain3", cases["chain3"], "6"),
             ("big_10000", cases["big_10000"], "-1")]
    assert compare_batch(runs, tmp_path) == len(cases) + 3


FIXTURES = ["cluster_chain3.txt", "cluster_ties.txt", "cluster_names.txt", "cluster_wrap5.txt",
            "cluster_clustered_in.txt", "cluster_other_empty.txt"]


def test_fixtures(tmp_path):
    runs = [(name, FP / name, lod) for name in FIXTURES for lod in ("0", "5", "-60")]
    compare_batch(runs, tmp_path)


def fixture_text():
    return (FP / "cluster_ties.txt").read_text()


def head(text):
    """The text up to and with its column line."""
    lines = text.split("\n")
    at = lines.index(CLASS_LINE)
    return "\n".join(lines[:at + 2]) + "\n"


def row(*cells):
    return "\t".join(list(cells) + [""] * (19 - len(cells)))


GOOD = row("P00", "P00", "EXPECTED_MATCH", "SAMPLE", "30")


def inputs(tmp):
    """{name: text} of spec-Cluster section 5."""
    text = fixture_text()
    base = head(text)
    quality = REPO / "tests" / "data" / "picard" / "NA12878" / "NA12878.quality_distribution_metrics"
    lane = row("P00", "P00", "EXPECTED_MATCH", "SAMPLE", "30", "", "", "", "x")
    cases = {
        "null_lod": (FP / "cluster_null_lod.txt").read_text(),
        "no_lod_column": base.replace("\tLOD_SCORE\t", "\t") + "\t".join(
            GOOD.split("\t")[:4] + GOOD.split("\t")[5:]) + "\n\n",
        "unknown_column": (FP / "cluster_unknown_column.txt").read_text(),
        "short_row": base + GOOD + "\nP02\tP01\tEXPECTED_MISMATCH\tSAMPLE\t-79.395057\n\n",
        "long_row": base + GOOD + "\textra\n\n",
        "bad_double": base + row("P00", "P00", "EXPECTED_MATCH", "SAMPLE", "abc") + "\n\n",
        "bad_enum": base + row("P00", "P00", "FOO", "SAMPLE", "30") + "\n\n",
        "bad_int": base + lane + "\n\n",
        "unknown_class": base.replace(CLASS_LINE, "## METRICS CLASS\tpicard.nope.Foo")
        + GOOD + "\n\n",
        "short_class": base.replace(CLASS_LINE, "## METRICS CLASS\tCrosscheckMetric")
        + GOOD + "\n\n",
        "no_column_line": base.split(CLASS_LINE)[0] + CLASS_LINE,
        "bom": "﻿" + text,
        "other_class": (FP / "cluster_other_class.txt").read_text(),
        "other_empty": (FP / "cluster_other_empty.txt").read_text(),
        "histogram_after_rows": text.rstrip("\n") + "\n\n## HISTOGRAM\tjava.lang.Integer\n"
        "BIN\tVALUE\n1\t2\n\n",
        "crlf": text.replace("\n", "\r\n"),
        "headers_only": base.split("\n## METRICS")[0].rstrip("\n") + "\n",
        "zero_bytes": "",
    }
    cases["histogram_only_other"] = quality.read_text()
    paths = {}
    for name, body in cases.items():
        path = tmp / f"{name}.in"
        path.write_text(body)
        paths[name] = path
    return paths


# Picard throws in its own code here; bammetrics prints a sentence naming the exception.
THROWS = {"null_lod": "NullPointerException", "no_lod_column": "NullPointerException",
          "other_class": "ClassCastException"}


def run_picard(args, cwd):
    return subprocess.run(["picard", TOOL, *args, "VERBOSITY=ERROR", "QUIET=true"], cwd=cwd,
                          env=picard_env(), capture_output=True, text=True)


def our_sentence(done):
    line = done.stderr.strip().splitlines()[0]
    return line.split(": ", 1)[1] if line.startswith("bammetrics") else line


def test_inputs(tmp_path):
    """Every input of section 5: both write the same file, or both fail with no file."""
    paths = inputs(tmp_path)
    for name, path in sorted(paths.items()):
        picard_out, our_out = tmp_path / f"{name}.picard", tmp_path / f"{name}.ours"
        picard = run_picard([f"I={path}", f"O={picard_out}"], tmp_path)
        done = ours(path, our_out)
        assert picard.returncode == done.returncode, f"{name}: {done.stderr}\n{picard.stderr[-1500:]}"
        if picard.returncode == 0:
            assert after_headers(picard_out) == after_headers(our_out), name
            continue
        assert not our_out.exists(), name
        if name in THROWS:
            assert THROWS[name] in picard.stderr, (name, picard.stderr[-1500:])
            assert THROWS[name] in done.stderr, (name, done.stderr)
        else:
            text = our_sentence(done)
            assert text in picard.stderr, f"{name}: {text!r}\n{picard.stderr[-1500:]}"


ERRORS = {
    "no_output": (["I={ties}"], "NullPointerException"),
    "missing_input": (["I={tmp}/nope.txt", "O={tmp}/x.txt"], None),
    "input_directory": (["I={tmp}", "O={tmp}/x.txt"], None),
    "output_no_parent": (["I={ties}", "O={tmp}/no/such/x.txt"], None),
    "output_directory": (["I={ties}", "O={tmp}"], None),
    "bad_lod": (["I={ties}", "O={tmp}/x.txt", "LOD=abc"], None),
    "twice": (["I={ties}", "O={tmp}/x.txt", "LOD_THRESHOLD=1", "LOD=2"], "more than once"),
    # The registry's sentence for every tool: `<Tool>: INPUT is required`.
    "no_input": (["O={tmp}/x.txt"], "is required"),
    "assume_sorted": (["I={ties}", "O={tmp}/x.txt", "ASSUME_SORTED=true"], "ASSUME_SORTED"),
}


@pytest.mark.parametrize("name", sorted(ERRORS))
def test_errors(name, tmp_path):
    """The parser, readable and writable checks: both fail, bammetrics writes nothing, and its
    sentence is Picard's (or the named text is in both)."""
    args, shared = ERRORS[name]
    args = [a.replace("{ties}", str(FP / "cluster_ties.txt")).replace("{tmp}", str(tmp_path))
            for a in args]
    before = sorted(p.name for p in tmp_path.iterdir())
    picard = run_picard(args, tmp_path)
    assert picard.returncode != 0, name
    done = subprocess.run([str(BAMMETRICS), TOOL, *args], cwd=tmp_path, capture_output=True,
                          text=True)
    assert done.returncode != 0, name
    assert sorted(p.name for p in tmp_path.iterdir()) == before, name
    if shared is not None:
        assert shared in picard.stderr and shared in done.stderr, (
            name, done.stderr, picard.stderr[-1500:])
    else:
        text = our_sentence(done)
        assert text in picard.stderr, f"{name}: {text!r}\n{picard.stderr[-1500:]}"
