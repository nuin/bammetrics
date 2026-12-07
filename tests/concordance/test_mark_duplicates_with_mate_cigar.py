"""MarkDuplicatesWithMateCigar against Picard 3.5.0 (wave W24): the
DuplicationMetrics file cell by cell and byte for byte from `## METRICS
CLASS` on, the BAM record by record as `samtools view` prints it, the @PG IDs
and PP links, and every record as bytes after BGZF inflation
(`record_bytes`: the `bin` field and the integer tag widths).

Inputs: tests/data/markdup.bam, the markdup_bams BAMs and the corpus BAMs
through `samtools fixmate -m` (`mate_cigar_bams.py`), the hand-written SAMs
of tests/data/mate_cigar (`make_mate_cigar_fixtures.py`), two inputs, a
CRAM, SAM output, every option, and the chain step. Where Picard fails,
bammetrics must fail with no output and neither may write a metrics file;
`test_errors` also holds the two tools' messages to each other (R15 lists
the sentences bammetrics gives where Picard prints a Java exception).

The last test checks that every metrics and histogram column took at least
3 distinct non-default values over all Picard files compared.
"""
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import (both_failed, compare_bam, diff_metrics_files, diff_sam_lines, run_both,
                     sam_view)
from conftest import RESULTS
from mate_cigar_bams import build_all
from run_picard import picard_env

TOOL = "MarkDuplicatesWithMateCigar"
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data"
FIXTURES = DATA / "mate_cigar"
MARKDUP = DATA / "markdup.bam"
SILENT = "VALIDATION_STRINGENCY=SILENT"
SEEN = []


@pytest.fixture(scope="module")
def bams():
    return build_all()


def compare(inputs, args=(), label=None, outcome="equal", suffix=".bam", reference=None,
            picard_extra=()):
    """`compare_bam` with the metrics file and the record bytes; Picard reads
    with VALIDATION_STRINGENCY=SILENT. Returns the `Written`."""
    inputs = [inputs] if isinstance(inputs, Path) else list(inputs)
    args = list(args)
    label = label or " ".join(args) or "defaults"
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        written = compare_bam(TOOL, inputs, [SILENT, *picard_extra, *args], args, workdir=work,
                              outcome=outcome, metrics_key="M", suffix=suffix,
                              reference=reference, label=label,
                              record_bytes=suffix == ".bam")
    what = f"{TOOL} {inputs[0].name} {label}"
    if written.outcome == "fail":
        RESULTS.append((what, 0, 0, "both fail, no output, no metrics file"))
        return written
    SEEN.append(written.metrics)
    duplicates = sum(1 for r in written.records if int(r.split("\t")[1]) & 0x400)
    RESULTS.append((what, written.cells, written.cells,
                    f"{len(written.records)} records equal, {duplicates} flagged"))
    return written


def test_markdup_fixture():
    written = compare(MARKDUP)
    duplicates = sum(1 for r in written.records if int(r.split("\t")[1]) & 0x400)
    assert (len(written.records), duplicates) == (36, 17)


# Coordinate-sorted inputs Picard reads; the three others fail the
# coordinate check in both tools.
MARKDUP_INPUTS = ["markdup", "markdup_duplex", "markdup_no_rg", "markdup_second",
                  "markdup_text", "mates_behind", "mates_late", "markdup_no_mate_unmapped"]
MARKDUP_FAILS = ["markdup_queryname", "markdup_unsorted", "markdup_natural",
                 "markdup_duplex_queryname", "markdup_second_queryname"]


@pytest.mark.parametrize("name", MARKDUP_INPUTS)
def test_markdup_corpus(bams, name):
    compare(bams[name], outcome="same" if name == "markdup_no_rg" else "equal")


@pytest.mark.parametrize("name", MARKDUP_FAILS)
def test_markdup_corpus_out_of_order(bams, name):
    compare(bams[name], outcome="fail")


@pytest.mark.parametrize("name", ["foundation", "t1", "t2", "t3", "exome"])
def test_corpora(bams, name):
    """The foundation corpus fails in both tools: an unmapped record at the
    end of the file with a mapped mate and no MC is buffered as Picard
    buffers it, and its reference -1 is out of order (`Records out of
    order: -1 < 3`)."""
    if name not in bams:
        pytest.skip(f"{name}: no corpus BAM under tests/corpus/out")
    compare(bams[name], outcome="fail" if name == "foundation" else "equal")


OPTIONS = [
    ["MINIMUM_DISTANCE=-1"],
    ["MINIMUM_DISTANCE=0"],
    ["MINIMUM_DISTANCE=50"],
    ["MINIMUM_DISTANCE=300"],
    ["MINIMUM_DISTANCE=2000"],
    ["REMOVE_DUPLICATES=true"],
    ["DUPLICATE_SCORING_STRATEGY=RANDOM"],
    ["DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH"],
    ["READ_NAME_REGEX=null"],
    ["OPTICAL_DUPLICATE_PIXEL_DISTANCE=10"],
    ["OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500"],
    ["MAX_OPTICAL_DUPLICATE_SET_SIZE=-1"],
    ["MAX_OPTICAL_DUPLICATE_SET_SIZE=2"],
    ["PROGRAM_RECORD_ID=null"],
    ["PG=MD2", "PG_VERSION=x", "PG_COMMAND=y", "PG_NAME=z"],
    ["ADD_PG_TAG_TO_READS=false"],
    ["COMMENT=first", "COMMENT=second"],
    ["ASSUME_SORT_ORDER=coordinate"],
    ["ASSUME_SORTED=true"],
    ["BLOCK_SIZE=1", "MAX_RECORDS_IN_RAM=1"],
    ["BLOCK_SIZE=0"],
    ["MAX_RECORDS_IN_RAM=0"],
    ["SKIP_PAIRS_WITH_NO_MATE_CIGAR=true"],
]


@pytest.mark.parametrize("args", OPTIONS, ids=lambda a: " ".join(a))
@pytest.mark.parametrize("name", ["markdup.bam", "markdup", "t1"])
def test_options(bams, name, args):
    """Picard decides: a small MINIMUM_DISTANCE fails the window check in
    both tools on some inputs."""
    bam = MARKDUP if name == "markdup.bam" else bams.get(name)
    if bam is None:
        pytest.skip(f"{name}: no corpus BAM")
    compare(bam, args, outcome="same")


def test_skip_false_passes_where_every_mate_has_mc(bams):
    compare(bams["markdup_no_mate_unmapped"], ["SKIP_PAIRS_WITH_NO_MATE_CIGAR=false"])
    if "t2" in bams:
        compare(bams["t2"], ["SKIP_PAIRS_WITH_NO_MATE_CIGAR=false", "MINIMUM_DISTANCE=500"])


# Picard's outcome on each fixture (task 1 probes): these fail in both.
FIXTURE_FAILS = {"bad_mc", "int_mc", "clip", "skip_n", "unsorted_recs", "win150", "order",
                 "unresolved"}


@pytest.mark.parametrize("path", sorted(FIXTURES.glob("*.[bs]am")), ids=lambda p: p.stem)
def test_fixtures(path):
    if path.stem == "split":
        compare(path, outcome="same")
        return
    compare(path, outcome="fail" if path.stem in FIXTURE_FAILS else "equal")


@pytest.mark.parametrize("args", [[], ["MINIMUM_DISTANCE=50", "REMOVE_DUPLICATES=true"]],
                         ids=["defaults", "options"])
@pytest.mark.parametrize("path", ["cross", "stale", "stale2", "optical_mix", "qc_fail", "tail"])
def test_fixture_options(path, args):
    compare(FIXTURES / f"{path}.sam", [*args, "READ_NAME_REGEX=[^:]+:[^:]+:[^:]+:([0-9]+):"
                                       "([0-9]+):([0-9]+)"])


def test_two_inputs(bams):
    compare([bams["markdup"], bams["markdup_second"]], outcome="same")
    compare([bams["markdup"], bams["markdup_second"]], ["ASSUME_SORT_ORDER=coordinate"],
            outcome="same")


def test_cram(bams, tmp_path):
    reference = bams["markdup"].parent / "ref.fa"
    cram = tmp_path / "markdup.cram"
    subprocess.run(["samtools", "view", "--no-PG", "-C", "-T", str(reference), "-o", str(cram),
                    str(bams["markdup"])], check=True)
    compare(cram, [f"R={reference}"])
    cram_output(cram, reference)


def cram_output(cram, reference):
    """A CRAM OUTPUT: htsjdk's CRAM writer stores the tags of a record in
    another order than bammetrics' (docs/07 D206 to D222), so each record is
    compared with its tags sorted; every other field and the header as
    `compare_bam` compares them, and the metrics file."""
    args = [f"R={reference}"]
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        sides = run_both(TOOL, [cram], [SILENT, *args], args, Path(work), ".cram", "I", "O", "M")
        assert not both_failed(f"{TOOL} CRAM output", sides["picard"], sides["bammetrics"],
                               "equal")
        (_, picard_out, picard_txt), (_, ours_out, ours_txt) = sides["picard"], sides["bammetrics"]
        _, problems, cells = diff_metrics_files(picard_txt, ours_txt)

        def records(path):
            return [line.split("\t")[:11] + sorted(line.split("\t")[11:])
                    for line in sam_view(path, False, reference)]

        problems += diff_sam_lines(sam_view(picard_out, True, reference), records(picard_out),
                                   sam_view(ours_out, True, reference), records(ours_out))
    assert not problems, "\n".join(str(p) for p in problems[:20])
    RESULTS.append((f"{TOOL} CRAM output", cells, cells, "records equal, tags sorted"))


def test_sam_output(bams):
    compare(MARKDUP, suffix=".sam")
    compare(bams["markdup"], ["REMOVE_DUPLICATES=true"], suffix=".sam")


# Each case: the input, the options, the sentence both tools print (or, for
# the R15 cases, Picard's and bammetrics' own).
ERRORS = {
    "queryname": ("markdup_queryname", [],
                  "This program requires inputs in coordinate SortOrder", None),
    "assume_queryname": ("markdup", ["ASSUME_SORT_ORDER=queryname"],
                         "This program requires inputs in coordinate SortOrder", None),
    "sum_of_base_qualities": ("markdup", ["DUPLICATE_SCORING_STRATEGY=SUM_OF_BASE_QUALITIES"],
                              "SUM_OF_BASE_QUALITIES not supported as this may cause "
                              "inconsistencies across ends in a pair.", None),
    "skip_false": ("markdup", ["SKIP_PAIRS_WITH_NO_MATE_CIGAR=false"],
                   "was mapped and had a mapped mate, but no mate cigar (\"MC\") tag.", None),
    "clip": ("clip", [], "Please increase the minimum distance to at least 247bp", None),
    "skip_n": ("skip_n", [], "Minimum distance set to 100 but 247 would be required.", None),
    "order": ("order", [], "Records were not found coordinate sort order", None),
    "tail_buffer": (["markdup.bam", "markdup.bam"], [],
                    "Encountered unmapped reads at the end of the file, but the alignment "
                    "start buffer was not empty.", None),
    "block_size": ("markdup", ["BLOCK_SIZE=-1"], "maxRecordsInRamQueue must be >= 0", None),
    "bad_mc": ("bad_mc", [], "Unrecognized CigarOperator",
               "has a mate cigar (\"MC\") tag that is not a CIGAR: 10Q"),
    "int_mc": ("int_mc", [], "Value for tag MC is not a String",
               "has a mate cigar (\"MC\") tag that is not a string"),
    "unresolved": ("unresolved", [], "StackOverflowError",
                   "was never resolved as a duplicate or not"),
    "assume_both": ("markdup", ["ASSUME_SORTED=true", "ASSUME_SORT_ORDER=coordinate"],
                    None, "cannot be used together"),
    "unknown_option": ("markdup", ["TAGGING_POLICY=All"], None, "TAGGING_POLICY"),
    "bad_strategy": ("markdup", ["DUPLICATE_SCORING_STRATEGY=BEST"], None, "BEST"),
}


def error_input(bams, name):
    if isinstance(name, list):
        return [DATA / n for n in name]
    if name in bams:
        return [bams[name]]
    return [FIXTURES / f"{name}.sam"]


@pytest.mark.parametrize("case", ERRORS)
def test_errors(bams, case):
    name, args, picard_says, ours_say = ERRORS[case]
    inputs = error_input(bams, name)
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        sides = run_both(TOOL, inputs, [SILENT, *args], args, Path(work), ".bam", "I", "O", "M")
        assert both_failed(f"{TOOL} {case}", sides["picard"], sides["bammetrics"], "fail")
        assert not any(Path(work).glob("bammetrics*")), "bammetrics left a file"
    picard_err, ours_err = sides["picard"][0].stderr, sides["bammetrics"][0].stderr
    if picard_says:
        assert picard_says in picard_err, f"{case}: Picard said {picard_err[-1500:]}"
    expected = ours_say or picard_says
    assert expected in ours_err, f"{case}: bammetrics said {ours_err}"
    RESULTS.append((f"{TOOL} error {case}", 1, 1, "both fail with the sentence"))


def test_chain_step_equals_picard(bams, tmp_path):
    for bam in (MARKDUP, bams["markdup"]):
        picard_bam, picard_txt = tmp_path / "picard.bam", tmp_path / "picard.txt"
        subprocess.run(["picard", TOOL, f"I={bam}", f"O={picard_bam}", f"M={picard_txt}", SILENT,
                        "REMOVE_DUPLICATES=true", "VERBOSITY=ERROR", "QUIET=true"],
                       env=picard_env(), check=True, capture_output=True)
        ours_bam, ours_txt = tmp_path / "chain.bam", tmp_path / "chain.txt"
        subprocess.run([str(BAMMETRICS), "chain", str(bam), "-q", "+",
                        "mark-duplicates-with-mate-cigar", "--metrics-file", str(ours_txt),
                        "--remove-duplicates", "+", "insert-size", "-o",
                        str(tmp_path / "s.insert_size_metrics"), "+", "write", str(ours_bam)],
                       check=True, capture_output=True)
        _, problems, cells = diff_metrics_files(picard_txt, ours_txt)
        problems += diff_sam_lines(sam_view(picard_bam, True), sam_view(picard_bam),
                                   sam_view(ours_bam, True), sam_view(ours_bam))
        assert not problems, "\n".join(problems[:20])
        RESULTS.append((f"{TOOL} chain step {bam.name}", cells, cells,
                        "records and metrics equal"))


DEFAULTS = {"0", "", "0.0"}


def test_values_are_distinct():
    if len(SEEN) < 40:
        pytest.skip("run the whole module: the check reads every Picard file compared above")
    values = defaultdict(set)
    columns = []
    for parsed in SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                if value not in DEFAULTS:
                    values[column].add(value)
        for key, row in parsed.histogram.items():
            values[parsed.histogram_columns[0]].add(key)
            for column, value in row.items():
                if value not in DEFAULTS:
                    values[column].add(value)
        for column in parsed.columns + parsed.histogram_columns:
            if column not in columns:
                columns.append(column)
    short = {c: sorted(values[c]) for c in columns if len(values[c]) < 3}
    assert not short, f"{TOOL}: columns with fewer than 3 distinct non-default values: {short}"
    fewest = min(columns, key=lambda c: len(values[c]))
    RESULTS.append((f"{TOOL} distinct values", len(columns), len(columns),
                    f"columns checked; fewest {fewest} {len(values[fewest])}"))
