"""BaitDesigner against Picard 3.5.0: every file of the design directory byte for byte, and error
parity.

Each case runs both tools with the same arguments, each in a sibling working directory with
`O=out`, so the `OUTPUT_DIRECTORY=out` line of the parameters file is the same; `TARGETS` and
`REFERENCE_SEQUENCE` are absolute paths, the same in both runs. Picard runs under
`-Duser.language=en -Duser.country=US`, the locale whose grouping bammetrics writes (`#1,000`).

Inputs: tests/data/bait_designer (make_bait_designer_fixtures.py) and the inputs of
bait_inputs.py in tests/corpus/out/bait: soft-masked copies of the foundation and exome
references, the hand-masked foundation reference, the corpus target lists and the edge lists.

Cases: the fixture with the default pool and POOL_SIZE=7; the foundation soft-masked with the
default pool (one pool of 54,978 lines) and POOL_SIZE=7; the exome soft-masked; CenteredConstrained
with DESIGN_ON_TARGET_STRAND; Simple with PADDING=30 and no merge; the edge list (duplicates, an
unsorted target, a `.` name, contig ends, minus strands) with the merge, without it and under
Simple; 1,500 baits of one target (grouped numbers); a target inside a masked run; no bait kept;
padding at contig ends; no `.dict`; a null primer; OUTPUT_AGILENT_FILES=false; FILL_POOLS=false;
an empty list without the merge; the default directory (no `O`).

Errors (both exit 1; bammetrics leaves no file and no directory; Picard's message, its working
directory replaced, is in bammetrics' standard error): bad primers (each, both), a strategy in
the wrong case, targets on an earlier contig, CenteredConstrained before a contig start and past
a contig end, an empty list
with the merge, two dictionaries, a missing list, a missing reference, DESIGN_NAME=rel/sub
without `O`, an absolute DESIGN_NAME with and without `O` (a file under the directory, as
`new File(dir, name)` names it).

Where bammetrics differs on purpose (KNOWN_DIFFERENCES.md), checked here: Picard leaves the
directory it made on a failure, bammetrics none."""
import os
import subprocess
from pathlib import Path

import pytest

import bait_inputs
from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "BaitDesigner"
FIXTURE = ROOT / "tests" / "data" / "bait_designer"
US = "-Duser.language=en -Duser.country=US"
STATS = ("TARGET_TERRITORY", "TARGET_COUNT", "BAIT_TERRITORY", "BAIT_COUNT",
         "BAIT_TARGET_TERRITORY_INTERSECTION", "ZERO_BAIT_TARGETS", "DESIGN_EFFICIENCY")
SEEN = {name: set() for name in STATS}


@pytest.fixture(scope="module")
def inputs(corpus, exome):
    out = bait_inputs.CORPUS / "bait"
    if not bait_inputs.is_current(out, corpus, exome):
        bait_inputs.write_all(out, corpus, exome)
    return out


def env():
    picard = picard_env()
    picard["JAVA_OPTS"] = f"{os.environ.get('JAVA_OPTS', '-Xmx8g')} {US}"
    return picard


def run(side, args, cwd):
    command = ["picard", TOOL] if side == "picard" else [str(BAMMETRICS), TOOL]
    return subprocess.run([*command, *args], env=env() if side == "picard" else None,
                          capture_output=True, text=True, cwd=cwd)


def tree(directory):
    """Every file under `directory`: relative name -> bytes."""
    return {str(p.relative_to(directory)): p.read_bytes()
            for p in sorted(Path(directory).rglob("*")) if p.is_file()}


def sides(tmp_path, label):
    dirs = {}
    for side in ("picard", "ours"):
        d = tmp_path / f"{label.replace(' ', '_')}.{side}"
        d.mkdir()
        dirs[side] = d
    return dirs


def compare(tmp_path, label, args, output=("O=out",), directory="out"):
    """Both tools from sibling directories; every file equal. Returns the parameters as a dict."""
    dirs = sides(tmp_path, label)
    for side, cwd in dirs.items():
        result = run(side, [*args, *output], cwd)
        assert result.returncode == 0, f"{side} {label}: {result.stderr[-1500:]}"
    picard, ours = tree(dirs["picard"] / directory), tree(dirs["ours"] / directory)
    assert sorted(ours) == sorted(picard), f"{label}: files {sorted(ours)} != {sorted(picard)}"
    for name, data in picard.items():
        if ours[name] != data:
            a, b = data.decode().splitlines(), ours[name].decode().splitlines()
            at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
            pytest.fail(f"{label} {name} line {at + 1}: picard {a[at:at + 1]!r} ours {b[at:at + 1]!r}")
    parameters = next(v for k, v in picard.items() if k.endswith(".design_parameters.txt"))
    values = dict(line.split("=", 1) for line in parameters.decode().splitlines())
    for name in STATS:
        SEEN[name].add(values[name])
    RESULTS.append((f"{TOOL} {label}", len(picard), len(picard), "files identical"))
    return values


def base_args(targets, reference, name="d", extra=()):
    return [f"T={targets}", f"R={reference}", f"DESIGN_NAME={name}", *extra]


def test_fixture_default_pool(tmp_path):
    values = compare(tmp_path, "fixture", base_args(FIXTURE / "targets.interval_list",
                                                    FIXTURE / "ref.fa"))
    assert values["POOL_SIZE"] == "55000"


def test_fixture_pool_7(tmp_path):
    compare(tmp_path, "fixture pool 7", base_args(FIXTURE / "targets.interval_list",
                                                  FIXTURE / "ref.fa", extra=["POOL_SIZE=7"]))


@pytest.mark.parametrize("pool", [None, "7"], ids=["default_pool", "pool_7"])
def test_foundation_soft_masked(inputs, tmp_path, pool):
    extra = [] if pool is None else [f"POOL_SIZE={pool}"]
    compare(tmp_path, f"foundation masked {pool or 'default'}",
            base_args(inputs / "foundation.interval_list", inputs / "foundation_masked.fa",
                      "found_design", extra))


def test_exome_soft_masked(inputs, tmp_path):
    values = compare(tmp_path, "exome masked",
                     base_args(inputs / "exome.interval_list", inputs / "exome_masked.fa", "exome"))
    assert int(values["TARGET_COUNT"]) > 100


CASES = [
    ("centered on target strand", "foundation.interval_list", "masked.fa",
     ["DESIGN_STRATEGY=CenteredConstrained", "DESIGN_ON_TARGET_STRAND=true", "POOL_SIZE=50"]),
    ("simple padded unmerged", "foundation.interval_list", "masked.fa",
     ["DESIGN_STRATEGY=Simple", "PADDING=30", "MERGE_NEARBY_TARGETS=false", "POOL_SIZE=50"]),
    ("masked fixed offset", "foundation.interval_list", "masked.fa", ["POOL_SIZE=50"]),
    ("edge", "edge.interval_list", "masked.fa", ["POOL_SIZE=0", "DESIGN_ON_TARGET_STRAND=true"]),
    ("edge unmerged", "edge.interval_list", "masked.fa",
     ["POOL_SIZE=0", "DESIGN_ON_TARGET_STRAND=true", "MERGE_NEARBY_TARGETS=false"]),
    ("edge simple", "edge.interval_list", "masked.fa", ["DESIGN_STRATEGY=Simple", "POOL_SIZE=0"]),
    ("big", "big.interval_list", "masked.fa", ["BAIT_SIZE=20", "BAIT_OFFSET=10", "POOL_SIZE=0"]),
    ("all masked", "allmasked.interval_list", "masked.fa", []),
    ("no bait", "none.interval_list", "masked.fa", ["REPEAT_TOLERANCE=0"]),
    ("pad", "pad.interval_list", "masked.fa", ["PADDING=200", "POOL_SIZE=0"]),
    ("no dict", "foundation.interval_list", "nodict.fa", ["POOL_SIZE=0"]),
    ("null primer", "foundation.interval_list", "masked.fa",
     ["LEFT_PRIMER=null", "RIGHT_PRIMER=acgt", "POOL_SIZE=0"]),
    ("no agilent", "foundation.interval_list", "masked.fa",
     ["OUTPUT_AGILENT_FILES=false", "POOL_SIZE=7"]),
    ("no fill", "foundation.interval_list", "masked.fa", ["FILL_POOLS=false", "POOL_SIZE=7"]),
    ("empty unmerged", "empty.interval_list", "masked.fa", ["MERGE_NEARBY_TARGETS=false"]),
]


@pytest.mark.parametrize("label,targets,reference,extra", CASES, ids=[c[0] for c in CASES])
def test_case(inputs, tmp_path, label, targets, reference, extra):
    compare(tmp_path, label, base_args(inputs / targets, inputs / reference, "d", extra))


def test_default_directory(tmp_path):
    values = compare(tmp_path, "default directory",
                     base_args(FIXTURE / "targets.interval_list", FIXTURE / "ref.fa", "dd",
                               ["POOL_SIZE=7"]), output=(), directory="dd")
    assert values["OUTPUT_DIRECTORY"] == "dd"


def picard_message(stderr):
    """Picard's message: the exception line, else the lines after the usage text."""
    for line in stderr.splitlines():
        if line.startswith('Exception in thread "main" '):
            return [line.removeprefix('Exception in thread "main" ')]
    return [line for line in stderr.splitlines()
            if line.startswith(("Left primer", "Right primer", "ERROR: '"))]


def assert_both_fail(tmp_path, label, args):
    dirs = sides(tmp_path, label)
    results = {side: run(side, args, cwd) for side, cwd in dirs.items()}
    for side, result in results.items():
        assert result.returncode == 1, f"{side} {label}: exit {result.returncode} {result.stderr[-800:]}"
    assert list(dirs["ours"].iterdir()) == [], f"{label}: bammetrics left {list(dirs['ours'].iterdir())}"
    message = picard_message(results["picard"].stderr)
    assert message, f"{label}: no Picard message in {results['picard'].stderr[-800:]}"
    ours = results["ours"].stderr.replace(str(dirs["ours"].resolve()), "CWD")
    for line in message:
        line = line.replace(str(dirs["picard"].resolve()), "CWD")
        assert line in ours, f"{label}: {line!r} not in {ours!r}"
    RESULTS.append((f"{TOOL} {label}", 0, 0, "both exit 1, same message, no file"))


ERRORS = [
    ("left primer", "fixture", ["LEFT_PRIMER=ACGN", "O=out"]),
    ("right primer", "fixture", ["RIGHT_PRIMER=xx", "O=out"]),
    ("both primers", "fixture", ["LEFT_PRIMER=ACGN", "RIGHT_PRIMER=xx", "O=out"]),
    ("strategy case", "fixture", ["DESIGN_STRATEGY=fixedoffset", "O=out"]),
    ("centered before the start", "fixture", ["DESIGN_STRATEGY=CenteredConstrained", "O=out"]),
    ("reversed", ("reversed.interval_list", "masked.fa"), ["O=out"]),
    ("centered past the end", ("edge.interval_list", "masked.fa"),
     ["DESIGN_STRATEGY=CenteredConstrained", "O=out"]),
    ("empty merged", ("empty.interval_list", "masked.fa"), ["O=out"]),
    ("two dictionaries", ("twodict.interval_list", "masked.fa"), ["O=out"]),
    ("missing targets", ("missing.interval_list", "masked.fa"), ["O=out"]),
    ("missing reference", ("edge.interval_list", "missing.fa"), ["O=out"]),
    ("design name with a slash", "fixture", ["DESIGN_NAME=rel/sub"]),
]


@pytest.mark.parametrize("label,where,extra", ERRORS, ids=[e[0] for e in ERRORS])
def test_error(inputs, tmp_path, label, where, extra):
    if where == "fixture":
        targets, reference = FIXTURE / "targets.interval_list", FIXTURE / "ref.fa"
    else:
        targets, reference = inputs / where[0], inputs / where[1]
    args = [f"T={targets}", f"R={reference}"]
    if not any(a.startswith("DESIGN_NAME=") for a in extra):
        args.append("DESIGN_NAME=d")
    assert_both_fail(tmp_path, label, [*args, *extra])


@pytest.mark.parametrize("output", [["O=out"], []], ids=["with_o", "without_o"])
def test_error_absolute_design_name(tmp_path, output):
    """An absolute DESIGN_NAME names a file under the directory, as `new File(dir, name)` does,
    where no directory exists: both fail opening the first file."""
    name = tmp_path / "abs" / "name"
    args = [f"T={FIXTURE / 'targets.interval_list'}", f"R={FIXTURE / 'ref.fa'}",
            f"DESIGN_NAME={name}", "POOL_SIZE=0", *output]
    assert_both_fail(tmp_path, f"absolute design name {'with' if output else 'without'} O", args)
    assert not list((tmp_path / "abs").glob("name.*")), "a file outside the directory"


def test_values_are_distinct():
    """Run last: three distinct values of each statistic over the cases."""
    if not SEEN["BAIT_COUNT"]:
        pytest.skip("no case ran")
    thin = {name: sorted(values) for name, values in SEEN.items() if len(values) < 3}
    assert not thin, f"fewer than three values: {thin}"
