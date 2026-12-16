"""CollectIndependentReplicateMetrics against Picard 3.5.0 (wave W25): the
IndependentReplicateMetric row cell by cell, the three `Byte` histograms and
the `MATRIX_OUTPUT` confusion matrix, each file byte for byte after its
StringHeader lines (`compare_outputs` with `O=` and `MO=`).

Inputs: the hand-built sets of tests/data/replicates
(`make_replicate_fixtures.py`: the probe shapes of the wave), their defect
variants, the fixture whose duplicate order differs from coordinate order,
the foundation corpus with UMIs and 400 het sites at MINIMUM_MQ 40 and 0,
and three seeded sets of random replicate sets (`replicate_bams.py`); every option; a CRAM; the
chain tap. Where Picard fails, bammetrics must fail and leave no file
(`test_errors`). `test_picard_twice` repeats ruling R19's check that two
Picard runs give equal files; a difference would make the tool tier D.

The last test checks that every column took at least 3 distinct values over
all Picard files compared, the two `nMismatchingAlleles*` columns aside:
Picard drops the site of a set with a third base before it is merged, so
they are 0 in every file.
"""
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import pysam
import pytest

from cases import BAMMETRICS
from compare import body, compare_outputs, first_difference
from conftest import RESULTS
from picard_metrics import parse_picard_metrics
from replicate_bams import build_all
from run_picard import picard_env

TOOL = "CollectIndependentReplicateMetrics"
VERB = "independent-replicate"
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data" / "replicates"
SETS = DATA / "sets.bam"
SETS_VCF = DATA / "sets.vcf"
OUTPUTS = (("O", ".txt"), ("MO", ".matrix"))
SEEN = []
ALWAYS_ZERO = {"nMismatchingAllelesBiDups", "nMismatchingAllelesTriDups"}


@pytest.fixture(scope="module")
def corpus():
    built = build_all()
    if "foundation_bam" not in built or "foundation_vcf" not in built:
        pytest.skip("the foundation corpus is not built (make corpus)")
    return built


def compare(bam, vcf, args=(), label=None):
    args = [f"V={vcf}", *args]
    seen = []
    cells = compare_outputs(TOOL, bam, args, outputs=OUTPUTS, workdir=ROOT / "target", seen=seen)
    SEEN.extend(parsed for suffix, parsed in seen if suffix == ".txt")
    what = f"{TOOL} {Path(bam).name} {label or ' '.join(args)}"
    RESULTS.append((what, cells, cells, "row, histograms and matrix equal"))
    return cells


def test_sets_fixture():
    assert compare(SETS, SETS_VCF) > 0


VARIANTS = [
    ("nbase.bam", "sets.vcf", []),
    ("third_last.bam", "sets.vcf", []),
    ("norx.bam", "sets.vcf", []),
    ("sets.bam", "ab.vcf", []),
    ("sets.bam", "nod.vcf", []),
    ("sets.bam", "empty.vcf", []),
    ("sets.bam", "nogq.vcf", ["GQ=-1"]),
    ("sets.bam", "nogq.vcf", []),
    ("sets.bam", "two.vcf", ["SAMPLE=T"]),
    ("sets.bam", "two.vcf", ["SAMPLE=S"]),
    ("sets.bam", "sets.vcf", ["FUR=false", "MQ=0", "BQ=0", "MBQ=0"]),
]


@pytest.mark.parametrize("bam,vcf,args", VARIANTS, ids=lambda v: str(v))
def test_variants(bam, vcf, args):
    compare(DATA / bam, DATA / vcf, args)


@pytest.fixture(scope="module")
def built():
    return build_all()


@pytest.mark.parametrize("seed", [11, 23, 37])
@pytest.mark.parametrize("args", [[], ["MBQ=0", "BQ=5"], ["STOP_AFTER=7"]],
                         ids=lambda a: " ".join(a) or "defaults")
def test_random_sets(built, seed, args):
    bam = built[f"random_{seed}"]
    compare(bam, Path(str(bam) + ".vcf"), args)


def test_order_fixture():
    compare(DATA / "order.bam", DATA / "order.vcf")


@pytest.mark.parametrize("mq", ["40", "0"])
def test_foundation(corpus, mq):
    compare(corpus["foundation_bam"], corpus["foundation_vcf"], [f"MQ={mq}"])


OPTIONS = [
    ["GQ=-1"], ["GQ=0"], ["GQ=90"], ["GQ=99"],
    ["MQ=0"], ["MQ=40"],
    ["BQ=0"], ["BQ=17"], ["BQ=30"],
    ["MBQ=0"], ["MBQ=30"], ["MBQ=40"],
    ["FUR=false"],
    ["STOP_AFTER=1"], ["STOP_AFTER=3"],
    ["MAX_RECORDS_IN_RAM=3"],
    ["PROGRESS_STEP_INTERVAL=1"],
]


@pytest.mark.parametrize("args", OPTIONS, ids=lambda a: " ".join(a))
def test_options(args):
    compare(SETS, SETS_VCF, args)


@pytest.mark.parametrize("args", [["MQ=0"], ["STOP_AFTER=5"], ["BQ=30", "MBQ=40"]],
                         ids=lambda a: " ".join(a))
def test_options_foundation(corpus, args):
    compare(corpus["foundation_bam"], corpus["foundation_vcf"], args)


def test_other_tags(tmp_path):
    """BARCODE_TAG=XU and BARCODE_BQ=XQ on a copy whose RX and QX moved."""
    copy = tmp_path / "moved.bam"
    with pysam.AlignmentFile(str(SETS)) as reader, \
            pysam.AlignmentFile(str(copy), "wb", header=reader.header) as writer:
        for record in reader:
            for old, new in (("RX", "XU"), ("QX", "XQ")):
                if record.has_tag(old):
                    record.set_tag(new, record.get_tag(old), "Z")
                    record.set_tag(old, None)
            writer.write(record)
    pysam.index(str(copy))
    compare(copy, SETS_VCF, ["BARCODE_TAG=XU", "BARCODE_BQ=XQ"])
    compare(copy, SETS_VCF)


def test_cram():
    compare(DATA / "sets.cram", SETS_VCF, [f"R={DATA / 'ref.fa'}"])


def run_picard(args, cwd):
    return subprocess.run(["picard", TOOL, *args], env=picard_env(), cwd=cwd,
                          capture_output=True, text=True)


def run_ours(args, cwd):
    return subprocess.run([str(BAMMETRICS), TOOL, *args], cwd=cwd, capture_output=True, text=True)


def picard_message(stderr):
    """The message of the first Java exception line Picard printed."""
    for line in stderr.splitlines():
        if "Exception" in line and not line.startswith("\tat"):
            return line.split(": ", 1)[-1] if ": " in line else line
    return ""


# (label, input, vcf, extra arguments, True when bammetrics prints Picard's
# own message, False for an R24 sentence where Picard prints a Java NPE or
# array error).
ERRORS = [
    ("no index", "sets_noindex.bam", "sets.vcf", [], True),
    ("dictionary", "dictlen.bam", "sets.vcf", [], True),
    ("two samples", "sets.bam", "two.vcf", [], True),
    ("sample absent", "sets.bam", "two.vcf", ["SAMPLE=Q"], True),
    ("rx lengths", "rxlen.bam", "sets.vcf", [], True),
    ("no MC", "nomc.bam", "sets.vcf", [], False),
    ("QX integer", "qxint.bam", "sets.vcf", [], False),
    ("no qualities", "noqual.bam", "sets.vcf", [], False),
    ("no contig", "sets.bam", "nocontig.vcf", [], False),
    ("missing VCF", "sets.bam", "absent.vcf", [], False),
    ("progress 0", "sets.bam", "sets.vcf", ["PROGRESS_STEP_INTERVAL=0"], False),
    ("records in RAM 0", "sets.bam", "sets.vcf", ["MAX_RECORDS_IN_RAM=0"], False),
    *[(f"{option}=null", "sets.bam", "sets.vcf", [f"{option}=null"], False)
      for option in ("MINIMUM_GQ", "MINIMUM_MQ", "MINIMUM_BQ", "STOP_AFTER", "BARCODE_TAG",
                     "BARCODE_BQ", "MINIMUM_BARCODE_BQ")],
]


@pytest.mark.parametrize("label,bam,vcf,args,verbatim", ERRORS, ids=lambda e: str(e))
def test_errors(label, bam, vcf, args, verbatim):
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        work = Path(work)
        common = [f"I={DATA / bam}", f"V={DATA / vcf}", *args]
        picard = run_picard([*common, f"O={work / 'p.txt'}", f"MO={work / 'p.matrix'}"], work)
        ours = run_ours([*common, f"O={work / 'o.txt'}", f"MO={work / 'o.matrix'}"], work)
        assert picard.returncode != 0, f"{label}: Picard ran"
        assert ours.returncode != 0, f"{label}: bammetrics ran"
        assert not (work / "o.txt").exists() and not (work / "o.matrix").exists(), label
        if verbatim:
            message = picard_message(picard.stderr)
            assert message and message in ours.stderr, (
                f"{label}: Picard {message!r}, bammetrics {ours.stderr!r}")
    RESULTS.append((f"{TOOL} error {label}", 0, 0, "both fail, no file"))


@pytest.mark.parametrize("which", ["sets", "order", "foundation"])
def test_picard_twice(corpus, which):
    """R19: two Picard runs give equal files (the `Started on` line aside)."""
    bam, vcf = {
        "sets": (SETS, SETS_VCF),
        "order": (DATA / "order.bam", DATA / "order.vcf"),
        "foundation": (corpus["foundation_bam"], corpus["foundation_vcf"]),
    }[which]
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        work = Path(work)
        bodies = []
        for run in ("a", "b"):
            result = run_picard([f"I={bam}", f"V={vcf}", f"O={work / run}.txt",
                                 f"MO={work / run}.matrix"], work)
            assert result.returncode == 0, result.stderr[-2000:]
            bodies.append((body(work / f"{run}.txt"), body(work / f"{run}.matrix")))
        assert bodies[0] == bodies[1], f"{which}: two Picard runs differ"
    RESULTS.append((f"{TOOL} Picard twice {which}", 0, 0, "Picard deterministic"))


@pytest.mark.parametrize("which", ["sets", "foundation"])
def test_chain_tap_equals_picard(corpus, which):
    bam, vcf = {
        "sets": (SETS, SETS_VCF),
        "foundation": (corpus["foundation_bam"], corpus["foundation_vcf"]),
    }[which]
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        work = Path(work)
        picard = run_picard([f"I={bam}", f"V={vcf}", f"O={work / 'p.txt'}",
                             f"MO={work / 'p.matrix'}"], work)
        assert picard.returncode == 0, picard.stderr[-2000:]
        chain = subprocess.run(
            [str(BAMMETRICS), "chain", str(bam), "-o", str(work / "s"), "+", "insert-size",
             "+", VERB, "--vcf", str(vcf), "-o", str(work / "o.txt"),
             "--matrix-output", str(work / "o.matrix")],
            cwd=work, capture_output=True, text=True)
        assert chain.returncode == 0, chain.stderr
        for name in ("txt", "matrix"):
            p, o = body(work / f"p.{name}"), body(work / f"o.{name}")
            assert p == o, f"{which} {name}: " + first_difference(p, o)
    RESULTS.append((f"{TOOL} chain tap {which}", 0, 0, "tap equals Picard"))


def test_values_are_distinct():
    if not SEEN:
        pytest.skip("no file compared")
    values = defaultdict(set)
    for parsed in SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                values[column].add(value)
    columns = SEEN[0].columns
    few = {c: sorted(values[c]) for c in columns
           if c not in ALWAYS_ZERO and len(values[c]) < 3}
    assert not few, f"columns with fewer than 3 distinct values: {few}"
    for column in ALWAYS_ZERO:
        assert values[column] == {"0"}, column


def test_bammetrics_on_path():
    assert shutil.which("picard"), "picard is not on PATH"
    assert BAMMETRICS.exists()
