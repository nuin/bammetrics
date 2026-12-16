"""CrosscheckReadGroupFingerprints against Picard 3.5.0 (wave W27).

Truth is Picard's own run of the same command in the same directory, on the fixtures of
tests/data/fingerprint (make_fingerprint_fixtures.py): the rows are ordered by a hash of each
input's file URI, and print it, so both sides read one path.

- Read groups (the default): the exit codes equal, the metrics file cell by cell and byte for
  byte after the header lines; without OUTPUT the same text on standard output.
- CROSSCHECK_SAMPLES and CROSSCHECK_LIBRARIES: OUTPUT holds the LOD matrix, byte for byte;
  Picard writes its metrics to /dev/null and bammetrics writes none; without OUTPUT neither
  writes anything and standard output stays empty.
- Picard fails: bammetrics fails, writes no file, and Picard's standard error holds its
  sentence.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import compare_written
from run_picard import picard_env

TOOL = "CrosscheckReadGroupFingerprints"
REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
MAP = FP / "map.haplotype_map.txt"

SEEN = []


def run(side, args, cwd):
    if side == "picard":
        cmd = ["picard", TOOL, *args, "VERBOSITY=ERROR", "QUIET=true"]
        env = picard_env()
    else:
        cmd = [str(BAMMETRICS), TOOL, *args]
        env = None
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)


def common(*inputs):
    return [f"I={FP / i}" for i in inputs] + [f"H={MAP}"]


def written(tmp):
    return sorted(p.name for p in tmp.iterdir())


def body(text):
    """A metrics text without its `#` header lines."""
    return "".join(line + "\n" for line in text.splitlines() if not line.startswith("#"))


SETS = {
    "p0": ["p0.bam"],
    "p0_p1": ["p0.bam", "p1.bam"],
    "p0_p1_mix": ["p0.bam", "p1.bam", "mix.bam"],
    "rg_twin_p1": ["rg_twin.bam", "p1.bam"],
    "rg20": ["rg20.bam"],
    "lanes": ["lanes.bam"],
    "nopu": ["nopu.bam", "p1.bam"],
    "empty": ["empty_rg.bam", "p0.bam"],
    "dups": ["dups.bam", "p1.bam"],
    "list": ["inputs.list"],
}


@pytest.mark.parametrize("name", sorted(SETS))
def test_fixtures(name, tmp_path):
    """The default mode, read groups, against Picard's metrics file."""
    args = common(*SETS[name])
    picard = run("picard", [*args, f"O={tmp_path / 'picard.txt'}"], REPO)
    ours = run("bammetrics", [*args, f"O={tmp_path / 'bammetrics.txt'}"], REPO)
    assert picard.returncode == ours.returncode, (name, ours.stderr)
    if not (tmp_path / "picard.txt").exists():
        assert written(tmp_path) == [], name
        return
    compare_written(TOOL, tmp_path, name, SEEN)


MODES = {
    "default": [],
    "samples": ["CROSSCHECK_SAMPLES=true"],
    "libraries": ["CROSSCHECK_LIBRARIES=true"],
    "both": ["CROSSCHECK_LIBRARIES=true", "CROSSCHECK_SAMPLES=true"],
    "expect_all": ["EXPECT_ALL_READ_GROUPS_TO_MATCH=true"],
    "samples_expect_all": ["CROSSCHECK_SAMPLES=true", "EXPECT_ALL_READ_GROUPS_TO_MATCH=true"],
    "libraries_errors_only": ["CROSSCHECK_LIBRARIES=true", "OUTPUT_ERRORS_ONLY=true"],
}


@pytest.mark.parametrize("inputs", ["p0_p1_mix", "rg20", "empty"])
@pytest.mark.parametrize("mode", sorted(MODES))
def test_modes(mode, inputs, tmp_path):
    """Each mode with OUTPUT (the files byte for byte after any header line) and without
    (standard output after its header lines)."""
    args = common(*SETS[inputs]) + MODES[mode]
    label = f"{mode} {inputs}"
    out = {side: tmp_path / "out" / side for side in ("picard", "bammetrics")}
    for path in out.values():
        path.mkdir(parents=True)
    done = {side: run(side, [*args, f"O={out[side] / 'o.txt'}"], REPO) for side in out}
    assert done["picard"].returncode == done["bammetrics"].returncode, (
        label, done["bammetrics"].stderr)
    assert written(out["picard"]) == written(out["bammetrics"]), label
    if written(out["picard"]):
        texts = {side: (out[side] / "o.txt").read_text() for side in out}
        assert body(texts["picard"]) == body(texts["bammetrics"]), label
        if mode != "default" and mode != "expect_all":
            assert texts["picard"] == texts["bammetrics"], label
    bare = {side: tmp_path / "bare" / side for side in out}
    for path in bare.values():
        path.mkdir(parents=True)
    done = {side: run(side, args, bare[side]) for side in bare}
    assert done["picard"].returncode == done["bammetrics"].returncode, (
        label, done["bammetrics"].stderr)
    assert written(bare["picard"]) == written(bare["bammetrics"]) == [], label
    assert body(done["picard"].stdout) == body(done["bammetrics"].stdout), label
    if mode not in ("default", "expect_all"):
        assert done["bammetrics"].stdout == "", label


def test_chain_tap_equals_picard(tmp_path):
    """The tap on a chain's BAM stream writes Picard's rows and matrix."""
    bam = FP / "rg_twin.bam"
    picard = run("picard", [f"I={bam}", f"H={MAP}", f"O={tmp_path / 'picard.txt'}"], REPO)
    assert picard.returncode == 0, picard.stderr[-2000:]
    chained = subprocess.run(
        [str(BAMMETRICS), "chain", str(bam), "-o", str(tmp_path / "c"), "+",
         "crosscheck-read-group-fingerprints", "-H", str(MAP)],
        cwd=REPO, capture_output=True, text=True)
    assert chained.returncode == 0, chained.stderr
    (tmp_path / "c.crosscheck_metrics").rename(tmp_path / "bammetrics.txt")
    compare_written(TOOL, tmp_path, "chain tap", SEEN)


def our_sentence(done):
    line = done.stderr.strip().splitlines()[0]
    return line.split(": ", 1)[1] if line.startswith("bammetrics") else line


ERRORS = {
    "by_sample": ["CROSSCHECK_BY=SAMPLE"],
    "by_file": ["CROSSCHECK_BY=FILE"],
    "by_null": ["CROSSCHECK_BY=null"],
    "by_bad": ["CROSSCHECK_BY=PU"],
    "matrix_output": ["MO={tmp}/m.txt"],
    "by_and_matrix": ["CROSSCHECK_BY=SAMPLE", "MO={tmp}/m.txt"],
    "second_input": [f"SI={FP / 'p1.bam'}", f"SI={FP / 'mix.bam'}"],
    "si_with_mo": [f"SI={FP / 'p1.bam'}", "MO={tmp}/m.txt"],
    "mutex": ["EXPECT_ALL_READ_GROUPS_TO_MATCH=true", "EXPECT_ALL_GROUPS_TO_MATCH=true"],
    "mutex_first": ["EXPECT_ALL_READ_GROUPS_TO_MATCH=true", "EXPECT_ALL_GROUPS_TO_MATCH=true",
                    f"SI={FP / 'p1.bam'}", "MO={tmp}/m.txt"],
    "cram_by_sample": ["CROSSCHECK_BY=SAMPLE", f"I={FP / 'p0.cram'}"],
    "cram": [f"I={FP / 'p0.cram'}"],
    "missing_input": [f"I={FP / 'nope.bam'}"],
    "no_sm": [f"I={FP / 'nosm.bam'}"],
}


@pytest.mark.parametrize("name", sorted(ERRORS))
def test_errors(name, tmp_path):
    """Both fail, bammetrics writes nothing, and its sentence is Picard's."""
    extra = [a.replace("{tmp}", str(tmp_path)) for a in ERRORS[name]]
    inputs = [] if any(a.startswith("I=") for a in extra) else [f"I={FP / 'p0.bam'}"]
    args = [*inputs, f"H={MAP}", *extra]
    picard = run("picard", [*args, f"O={tmp_path / 'picard.txt'}"], REPO)
    ours = run("bammetrics", [*args, f"O={tmp_path / 'bammetrics.txt'}"], REPO)
    assert picard.returncode != 0, name
    assert ours.returncode != 0, (name, ours.stderr)
    assert written(tmp_path) == [], name
    text = our_sentence(ours)
    assert text in picard.stderr, f"{name}: bammetrics says {text!r}; Picard:\n{picard.stderr[-2500:]}"
    if name.startswith("by_and") or name == "second_input":
        # Every line of the collected sentences is Picard's.
        for line in ours.stderr.strip().splitlines()[1:]:
            assert line in picard.stderr, (name, line)
