"""CollectQualityYieldMetricsFlow against Picard 3.5.0 (tier D, best effort): the one
QualityYieldMetricsFlow row and the INCLUDE_BQ_HISTOGRAM section on the hand-built flow BAMs
of flow_bams.py and the committed fixture tests/data/flow/flow.bam, every option in the legacy
keys (IGNORET0TAG, FILLINGVALUE) and in the new syntax (--flow-ignore-t0-tag,
--flow-fill-empty-bins-value), and error parity on the BAMs Picard fails on: a base outside
the flow order, a read group that is no flow platform, LS454 and ULTIMA without FO, no RG, no
tp, a tp shorter than the read, tp as B:C, and a t0 of another length than tp.

Each Picard run is its own JVM (compare_metrics calls `picard` once per case): Picard keeps the
flow read groups in a static map, so one JVM over several inputs would reuse the first input's
FO for a read group ID. Picard's own insert_size_metrics_test_flow.sam (56 Ultima reads) is
compared when it is present at tests/corpus/out/flow/picard_test_flow.sam; nothing downloads it.

The last test checks that every count column took at least 3 distinct non-default values over
all Picard files compared.
"""
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import pysam
import pytest

import flow_bams
from cases import BAMMETRICS, FIXTURES, ROOT
from compare import body, compare_metrics, diff_metrics, parse_picard_metrics
from conftest import RESULTS
from run_picard import picard_env

TOOL = "CollectQualityYieldMetricsFlow"
SEEN = []
COLUMNS = 9
FLOW = ROOT / "tests" / "corpus" / "out" / "flow"
PICARD_TEST_SAM = FLOW / "picard_test_flow.sam"


@pytest.fixture(scope="module")
def built():
    if not flow_bams.is_current(FLOW):
        flow_bams.write_all(FLOW)
    return {name: FLOW / f"{name}.bam" for name in flow_bams.NAMES}


def compare(bam, args, label, histogram=False):
    cells = compare_metrics(TOOL, bam, args, workdir=FLOW, expect_file=True, seen=SEEN)
    if not histogram:
        assert cells == COLUMNS, f"{TOOL} {label}: {cells} cells compared"
    RESULTS.append((f"{TOOL} {label}", cells, cells, "every cell and the file body identical"))
    return cells


INPUTS = ["flow", "hist", "noqual", "ls454", "t0len"]

OPTIONS = {
    "defaults": [],
    "histogram": ["INCLUDE_BQ_HISTOGRAM=true"],
    "ignore_t0": ["IGNORET0TAG=true"],
    "filling_value": ["FILLINGVALUE=0.001"],
    "filling_value_large": ["FILLINGVALUE=0.05", "INCLUDE_BQ_HISTOGRAM=true"],
    "secondary_supplemental": ["INCLUDE_SECONDARY_ALIGNMENTS=true",
                               "INCLUDE_SUPPLEMENTAL_ALIGNMENTS=true"],
    "stop_after": ["STOP_AFTER=3"],
    "everything": ["INCLUDE_BQ_HISTOGRAM=true", "IGNORET0TAG=true", "FILLINGVALUE=0.0001",
                   "INCLUDE_SECONDARY_ALIGNMENTS=true", "INCLUDE_SUPPLEMENTAL_ALIGNMENTS=true"],
}


@pytest.mark.parametrize("option", OPTIONS)
@pytest.mark.parametrize("name", INPUTS)
def test_inputs(built, name, option):
    args = OPTIONS[option]
    compare(built[name], args, f"{name} {option}", any("HISTOGRAM=true" in a for a in args))


@pytest.mark.parametrize("option", ["defaults", "histogram", "ignore_t0", "filling_value",
                                    "secondary_supplemental", "stop_after", "everything"])
def test_golden_fixture(option):
    """tests/data/flow/flow.bam, the fixture of the golden records and the unit tests."""
    args = OPTIONS[option]
    compare(FIXTURES / "flow" / "flow.bam", args, f"fixture {option}",
            any("HISTOGRAM=true" in a for a in args))


def test_new_syntax(built, tmp_path):
    """Picard 3's own syntax: --INPUT, --OUTPUT and the kebab names of the flow arguments."""
    bam = built["hist"]
    picard_out, ours_out = tmp_path / "picard.txt", tmp_path / "ours.txt"
    flags = ["--flow-ignore-t0-tag", "true", "--flow-fill-empty-bins-value", "0.001",
             "--INCLUDE_BQ_HISTOGRAM", "true"]
    subprocess.run(["picard", TOOL, "--INPUT", str(bam), "--OUTPUT", str(picard_out), *flags,
                    "--VERBOSITY", "ERROR", "--QUIET", "true"], check=True, env=picard_env(),
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([str(BAMMETRICS), TOOL, "--INPUT", str(bam), "--OUTPUT", str(ours_out),
                    *flags], check=True, capture_output=True)
    problems = diff_metrics(parse_picard_metrics(picard_out), parse_picard_metrics(ours_out))
    assert not problems, problems
    assert body(picard_out) == body(ours_out)
    SEEN.append(parse_picard_metrics(picard_out))
    RESULTS.append((f"{TOOL} new syntax", 1, 1, "file body identical"))


def test_picard_test_sam():
    """Picard's MIT test SAM of 56 Ultima reads, when present (never downloaded)."""
    if not PICARD_TEST_SAM.exists():
        pytest.skip(f"{PICARD_TEST_SAM} is absent")
    for args in ([], ["IGNORET0TAG=true"], ["INCLUDE_BQ_HISTOGRAM=true"]):
        compare(PICARD_TEST_SAM, args, f"picard test SAM {' '.join(args)}", bool(args))


# --- errors ---------------------------------------------------------------------------

def exception_line(stderr):
    """The text after Picard's `Exception in thread "main" `."""
    match = re.search(r'Exception in thread "main" (.*)', stderr)
    return match.group(1).strip() if match else None


def both_fail(bam, args, tmp_path, exact=True):
    picard_out, ours_out = tmp_path / "picard.txt", tmp_path / "ours.txt"
    picard = subprocess.run(["picard", TOOL, f"I={bam}", f"O={picard_out}", *args],
                            env=picard_env(), capture_output=True, text=True)
    assert picard.returncode != 0, f"Picard passed on {bam.name}"
    ours = subprocess.run([str(BAMMETRICS), TOOL, f"I={bam}", f"O={ours_out}", *args],
                          capture_output=True, text=True)
    assert ours.returncode == 1, ours.stderr
    assert not ours_out.exists()
    expected = exception_line(picard.stderr)
    assert expected, picard.stderr[-2000:]
    if exact:
        assert ours.stderr.strip() == f"bammetrics: {expected}", (
            f"{bam.name}: Picard {expected!r}, bammetrics {ours.stderr.strip()!r}")
    RESULTS.append((f"{TOOL} {bam.name} {' '.join(args)}", 0, 0,
                    "both exit non-zero with the same exception text, no file"))


FAILURES = ["badbase", "illumina", "ls454nofo", "nofo", "norg", "notp", "shorttp", "tpunsigned"]


@pytest.mark.parametrize("name", FAILURES)
def test_errors(built, name, tmp_path):
    both_fail(built[name], [], tmp_path)


@pytest.mark.parametrize("name", ["norg.bam", "illumina.bam", "tpunsigned.bam"])
def test_fixture_errors(name, tmp_path):
    both_fail(FIXTURES / "flow" / name, [], tmp_path)


def test_assume_sorted_false(built, tmp_path):
    """An unsorted header with ASSUME_SORTED=false: both refuse it (bammetrics' own sentence)."""
    both_fail(built["flow"], ["ASSUME_SORTED=false"], tmp_path, exact=False)


def test_t0_shorter_than_tp(built, tmp_path):
    """A t0 of 3 characters on a read of 10 bases: Picard's Illegal read len(t0)!=len(qual)."""
    bam = tmp_path / "t0short.bam"
    with pysam.AlignmentFile(str(built["flow"])) as src:
        header = src.header
        with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
            for record in src:
                if record.query_name == "u0":
                    record.set_tag("t0", "III", value_type="Z")
                    out.write(record)
                    break
    both_fail(bam, [], tmp_path)
    # Ignored, the t0 length is not checked.
    compare(bam, ["IGNORET0TAG=true"], "t0 shorter than tp, ignored")


def test_non_pf_reads_need_no_flow_tags(built, tmp_path):
    """The norg record flagged QC-failed: Picard counts it in TOTAL_READS and reads no RG."""
    bam = tmp_path / "norg_qcfail.bam"
    with pysam.AlignmentFile(str(built["norg"])) as src:
        with pysam.AlignmentFile(str(bam), "wb", header=src.header) as out:
            for record in src:
                record.flag |= 0x200
                out.write(record)
    compare(bam, [], "norg QC-failed")


# --- coverage of the values -----------------------------------------------------------

def test_values_are_distinct():
    """Each count column took at least 3 distinct non-default values over the Picard files."""
    assert SEEN, "no Picard file compared"
    values = defaultdict(set)
    for parsed in SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                if value not in ("0", ""):
                    values[column].add(value)
    columns = parsed.columns
    short = {c: sorted(values[c]) for c in columns if len(values[c]) < 3}
    assert not short, f"{TOOL}: columns with fewer than 3 distinct non-default values: {short}"
    fewest = min(columns, key=lambda c: len(values[c]))
    RESULTS.append((f"{TOOL} distinct values", len(columns), len(columns),
                    f"columns checked; fewest {fewest} {len(values[fewest])}"))
