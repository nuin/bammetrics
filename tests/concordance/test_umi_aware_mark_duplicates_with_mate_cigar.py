"""UmiAwareMarkDuplicatesWithMateCigar against Picard 3.5.0 (wave W25): the
DuplicationMetrics file and the UmiMetrics file (`UMI_METRICS`) cell by cell
and byte for byte from `## METRICS CLASS` on, the BAM record by record as
`samtools view` prints it (the `MI` tag included), the @PG IDs and PP links,
and every record as bytes after BGZF inflation (`record_bytes`).

Inputs: tests/data/umi_aware.bam, the probe SAMs of tests/data/umi_aware
(`make_umi_aware_fixtures.py`: the Picard probes of the wave, byte for byte),
the `umi_aware_bams.py` BAMs (template UMIs on the markdup corpus and the
corpus tiers), every MAX_EDIT_DISTANCE_TO_JOIN class, the three scoring
strategies, every option, 20 libraries, a CRAM and the chain step. Where
Picard fails, bammetrics must fail with no output and neither may write a
metrics file; `test_errors` holds the two tools' sentences to each other
(R13 lists the sentences bammetrics gives where Picard prints a Java
NullPointerException).

The last test checks that every UmiMetrics column took at least 3 distinct
values over all Picard files compared.
"""
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import pysam
import pytest

from cases import BAMMETRICS
from compare import compare_bam, diff_metrics_files, diff_sam_lines, run_both, sam_view
from conftest import RESULTS
from run_picard import picard_env
from umi_aware_bams import build_all

TOOL = "UmiAwareMarkDuplicatesWithMateCigar"
VERB = "umi-aware-mark-duplicates-with-mate-cigar"
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data"
PROBES = DATA / "umi_aware"
UMI_BAM = DATA / "umi_aware.bam"
MARKDUP = DATA / "markdup.bam"
SILENT = "VALIDATION_STRINGENCY=SILENT"
SEEN = []
UMI_SEEN = []


@pytest.fixture(scope="module")
def bams():
    return build_all()


def compare(inputs, args=(), label=None, outcome="equal", suffix=".bam", reference=None):
    """`compare_bam` with the duplication metrics, the UMI metrics and the
    record bytes; Picard reads with VALIDATION_STRINGENCY=SILENT. Returns
    the `Written` and the parsed Picard UMI metrics (None when both fail)."""
    inputs = [inputs] if isinstance(inputs, Path) else list(inputs)
    args = list(args)
    label = label or " ".join(args) or "defaults"
    what = f"{TOOL} {inputs[0].name} {label}"
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        picard_umi, ours_umi = Path(work) / "picard.umi", Path(work) / "ours.umi"
        written = compare_bam(TOOL, inputs, [SILENT, *args, f"UMI_METRICS={picard_umi}"],
                              [*args, f"UMI_METRICS={ours_umi}"], workdir=work,
                              outcome=outcome, metrics_key="M", suffix=suffix,
                              reference=reference, label=label, record_bytes=suffix == ".bam")
        if written.outcome == "fail":
            assert not picard_umi.exists() and not ours_umi.exists(), f"{what}: UMI metrics"
            RESULTS.append((what, 0, 0, "both fail, no output, no metrics file"))
            return written, None
        umi, problems, cells = diff_metrics_files(picard_umi, ours_umi)
    assert not problems, f"{what} UMI metrics:\n  " + "\n  ".join(problems[:20])
    SEEN.append(written.metrics)
    UMI_SEEN.append(umi)
    duplicates = sum(1 for r in written.records if int(r.split("\t")[1]) & 0x400)
    RESULTS.append((what, written.cells + cells, written.cells + cells,
                    f"{len(written.records)} records equal, {duplicates} flagged, "
                    f"{len(umi.rows)} UMI rows"))
    return written, umi


def flags(written):
    """`(name, flag)` of each record written."""
    return [(r.split("\t")[0], int(r.split("\t")[1])) for r in written.records]


def tag(record, name):
    """The value of tag `name` of a `samtools view` line, or None."""
    for field in record.split("\t")[11:]:
        if field.startswith(f"{name}:"):
            return field.split(":", 2)[2]
    return None


# The probes of the wave (`run.py`): each probe SAM with the options Picard
# ran it with, and whether Picard succeeded.
PROBE_CASES = [
    ("a_mi", "a.sam", ["MOLECULAR_IDENTIFIER_TAG=MI"], "equal"),
    ("a_plain", "a.sam", [], "equal"),
    ("a_d0", "a.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "MAX_EDIT_DISTANCE_TO_JOIN=0"], "equal"),
    ("a_d2", "a.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "MAX_EDIT_DISTANCE_TO_JOIN=2"], "equal"),
    ("a_dneg", "a.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "MAX_EDIT_DISTANCE_TO_JOIN=-1"], "equal"),
    ("a_rm", "a.sam", ["REMOVE_DUPLICATES=true"], "equal"),
    ("a_tag", "a.sam", ["UMI_TAG_NAME=RG", "ALLOW_MISSING_UMIS=true"], "fail"),
    ("b_duplex", "b.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "DUPLEX_UMI=true"], "equal"),
    ("b_simplex", "b.sam", ["MOLECULAR_IDENTIFIER_TAG=MI"], "equal"),
    ("c_strict", "c.sam", [], "fail"),
    ("c_allow", "c.sam", ["ALLOW_MISSING_UMIS=true", "MOLECULAR_IDENTIFIER_TAG=MI"], "fail"),
    ("c2_allow", "c2.sam", ["ALLOW_MISSING_UMIS=true", "MOLECULAR_IDENTIFIER_TAG=MI"], "equal"),
    ("c3_allow", "c3.sam", ["ALLOW_MISSING_UMIS=true", "MOLECULAR_IDENTIFIER_TAG=MI"], "equal"),
    ("c3_allow_duplex", "c3.sam", ["ALLOW_MISSING_UMIS=true", "DUPLEX_UMI=true"], "fail"),
    ("d_two_libs", "d.sam", [], "fail"),
    ("d2_libs", "d2.sam", [], "equal"),
    ("e_no_rg", "e.sam", [], "fail"),
    ("f1_illegal", "f1.sam", [], "fail"),
    ("f2_lengths_set", "f2.sam", [], "fail"),
    ("f3_lengths_two", "f3.sam", [], "fail"),
    ("f4_int_tag", "f4.sam", [], "fail"),
    ("g1_duplex", "g1.sam", ["DUPLEX_UMI=true"], "fail"),
    ("g2_duplex", "g2.sam", ["DUPLEX_UMI=true", "MOLECULAR_IDENTIFIER_TAG=MI"], "equal"),
    ("g3_duplex", "g3.sam", ["DUPLEX_UMI=true"], "fail"),
    ("h_sum", "h.sam", [], "equal"),
    ("h_tmrl", "h.sam", ["DUPLICATE_SCORING_STRATEGY=TOTAL_MAPPED_REFERENCE_LENGTH"], "equal"),
    ("i_unsorted", "i.sam", [], "fail"),
    ("dash", "dash.sam", ["MOLECULAR_IDENTIFIER_TAG=MI"], "equal"),
    ("dash_duplex", "dash.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "DUPLEX_UMI=true"], "fail"),
    ("j_duplex", "j.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "DUPLEX_UMI=true"], "equal"),
    ("t_umi3", "h.sam", ["UMI_TAG_NAME=ABC"], "fail"),
    ("t_uminull", "h.sam", ["UMI_TAG_NAME=null"], "fail"),
    ("t_mi3", "h.sam", ["MOLECULAR_IDENTIFIER_TAG=ABC"], "fail"),
    ("t_ednan", "h.sam", ["MAX_EDIT_DISTANCE_TO_JOIN=x"], "fail"),
    ("t_mi_rx", "h.sam", ["MOLECULAR_IDENTIFIER_TAG=RX"], "fail"),
    ("a_mdwmc_opt", "a.sam", ["MINIMUM_DISTANCE=10"], "fail"),
    ("a_assigned", "a.sam", ["ASSIGNED_UMI_TAG=XX"], "fail"),
    ("duplex", "duplex.sam", ["MOLECULAR_IDENTIFIER_TAG=MI", "DUPLEX_UMI=true"], "equal"),
    ("missing", "missing.sam", ["ALLOW_MISSING_UMIS=true", "MOLECULAR_IDENTIFIER_TAG=MI"],
     "equal"),
]


@pytest.mark.parametrize("case", PROBE_CASES, ids=lambda c: c[0])
def test_probes(case):
    name, sam, args, outcome = case
    compare(PROBES / sam, args, label=name, outcome=outcome, suffix=".sam")


def test_probe_answers():
    """The spec's probe answers: chains join (a300), a count tie goes to the
    first record in duplicate order (a400, a450), `N` loses to an N-free UMI
    (a500), lower-case `n` is not an `N` (a650); unmapped reads name the
    contig `null`."""
    written, umi = compare(PROBES / "a.sam", ["MOLECULAR_IDENTIFIER_TAG=MI"], suffix=".sam")
    mi = {r.split("\t")[0]: tag(r, "MI") for r in written.records}
    assert mi["a100_3"].endswith("/AAAAAA")
    assert flags(written)[[n for n, _ in flags(written)].index("a100_3")][1] & 0x400 == 0
    assert {mi[n] for n in mi if n.startswith("a300")} == {"chr1:0/AACGAA"}
    assert {mi[n] for n in mi if n.startswith("a400")} == {"chr1:0/CCCCCA"}
    assert {mi[n] for n in mi if n.startswith("a450")} == {"chr1:0/CCCCCC"}
    assert {mi[n] for n in mi if n.startswith("a500")} == {"chr1:0/AAAAAA"}
    assert {mi[n] for n in mi if n.startswith("a650")} == {"chr1:0/nAAAAA"}
    assert any(v.startswith("null:0/") for v in mi.values())
    row = umi.rows[0]
    assert (row["LIBRARY"], row["UMI_BASE_QUALITIES"], row["PCT_UMI_WITH_N"]) == (
        "L1", "12", "0.16129")


def test_umi_aware_fixture():
    written, umi = compare(UMI_BAM, ["MOLECULAR_IDENTIFIER_TAG=MI"])
    duplicates = sum(1 for _, flag in flags(written) if flag & 0x400)
    assert (len(written.records), duplicates) == (36, 11)
    assert all(tag(r, "MI") for r in written.records)
    assert not any("\tPG:Z:" in r for r in written.records)
    assert [row["LIBRARY"] for row in umi.rows] == ["lib1"]
    compare(UMI_BAM)


# The markdup corpus and the tiers carry two or more libraries with N-free
# UMIs, which Picard fails (`UMIs of differing lengths were found.`); the
# out-of-order copies fail the header check. Picard decides each.
CORPUS = ["umi_main", "markdup", "markdup_duplex", "markdup_no_rg", "markdup_second",
          "markdup_text", "markdup_mates_behind", "markdup_mates_late",
          "markdup_no_mate_unmapped", "markdup_queryname", "markdup_unsorted",
          "markdup_natural", "markdup_duplex_queryname", "markdup_second_queryname",
          "foundation", "t1", "t2", "t3", "exome"]


@pytest.mark.parametrize("name", CORPUS)
def test_corpora(bams, name):
    if name not in bams:
        pytest.skip(f"{name}: no corpus BAM under tests/corpus/out")
    compare(bams[name], outcome="same")


def one_library(source, target):
    """`source` with every read group in one library, so Picard's
    first-length rule passes on a corpus with N-free UMIs."""
    with pysam.AlignmentFile(str(source), "rb") as reader:
        header = reader.header.to_dict()
        for group in header.get("RG", []):
            group["LB"] = "one"
        with pysam.AlignmentFile(str(target), "wb", header=header) as writer:
            for record in reader:
                writer.write(record)
    return target


@pytest.mark.parametrize("name", ["markdup", "markdup_duplex", "markdup_second",
                                  "markdup_mates_late", "t1", "t2", "t3", "foundation", "exome",
                                  "umi_main"])
def test_corpora_one_library(bams, name, tmp_path):
    """The corpora in one library: Picard decides (a secondary record with a
    mapped mate and no MC fails the duplicate sort in both tools)."""
    if name not in bams:
        pytest.skip(f"{name}: no corpus BAM under tests/corpus/out")
    bam = one_library(bams[name], tmp_path / f"{name}.bam")
    compare(bam, ["MOLECULAR_IDENTIFIER_TAG=MI"], label=f"{name} one library", outcome="same")


DISTANCES = ["-1", "0", "1", "2", "6"]


@pytest.mark.parametrize("distance", DISTANCES)
@pytest.mark.parametrize("name", ["umi_aware.bam", "a.sam", "b.sam"])
def test_distances(name, distance):
    path = UMI_BAM if name == "umi_aware.bam" else PROBES / name
    compare(path, ["MOLECULAR_IDENTIFIER_TAG=MI", f"MAX_EDIT_DISTANCE_TO_JOIN={distance}"],
            suffix=".bam" if path.suffix == ".bam" else ".sam")


STRATEGIES = ["SUM_OF_BASE_QUALITIES", "TOTAL_MAPPED_REFERENCE_LENGTH", "RANDOM"]


@pytest.mark.parametrize("strategy", STRATEGIES)
@pytest.mark.parametrize("name", ["umi_aware.bam", "h.sam", "a.sam"])
def test_strategies(name, strategy):
    """Under TOTAL_MAPPED_REFERENCE_LENGTH the unmapped mate of `mateless`
    fails where Picard scores it: Picard decides."""
    path = UMI_BAM if name == "umi_aware.bam" else PROBES / name
    outcome = "same" if strategy == "TOTAL_MAPPED_REFERENCE_LENGTH" else "equal"
    compare(path, [f"DUPLICATE_SCORING_STRATEGY={strategy}", "MOLECULAR_IDENTIFIER_TAG=MI"],
            outcome=outcome, suffix=".bam" if path.suffix == ".bam" else ".sam")


OPTIONS = [
    ["DUPLEX_UMI=true"],
    ["MOLECULAR_IDENTIFIER_TAG=MI"],
    ["MOLECULAR_IDENTIFIER_TAG=MI", "DUPLEX_UMI=true"],
    ["ALLOW_MISSING_UMIS=true"],
    ["REMOVE_DUPLICATES=true"],
    ["PROGRAM_RECORD_ID=null"],
    ["READ_NAME_REGEX=null"],
    ["COMMENT=first", "COMMENT=second"],
    ["ASO=coordinate"],
    ["ASSUME_SORTED=true"],
    ["MAX_RECORDS_IN_RAM=3"],
    ["OPTICAL_DUPLICATE_PIXEL_DISTANCE=10"],
    ["UMI_TAG_NAME=RX"],
    ["PG=MD2", "PG_VERSION=x", "PG_COMMAND=y", "PG_NAME=z"],
    ["TAGGING_POLICY=All", "TAG_DUPLICATE_SET_MEMBERS=true", "REMOVE_SEQUENCING_DUPLICATES=true",
     "BARCODE_TAG=RX", "CLEAR_DT=false", "ADD_PG_TAG_TO_READS=false"],
    ["FLOW_MODE=true", "MAX_SEQS=10", "SORTING_COLLECTION_SIZE_RATIO=0.5"],
]


@pytest.mark.parametrize("args", OPTIONS, ids=lambda a: " ".join(a))
@pytest.mark.parametrize("name", ["umi_aware.bam", "duplex.sam"])
def test_options(name, args):
    """DUPLEX_UMI on umi_aware.bam fails in both (simplex UMIs, unpaired
    reads): Picard decides there."""
    path = UMI_BAM if name == "umi_aware.bam" else PROBES / name
    outcome = "same" if "DUPLEX_UMI=true" in args else "equal"
    compare(path, args, outcome=outcome, suffix=".bam" if path.suffix == ".bam" else ".sam")


def test_umi_tag_name(tmp_path):
    """UMI_TAG_NAME=XU on a copy whose UMIs are in XU: the records and both
    metrics files of the RX run, XU in place of RX."""
    copy = tmp_path / "xu.bam"
    with pysam.AlignmentFile(str(UMI_BAM), "rb") as reader, \
            pysam.AlignmentFile(str(copy), "wb", header=reader.header) as writer:
        for record in reader:
            record.set_tag("XU", record.get_tag("RX"), "Z")
            record.set_tag("RX", None)
            writer.write(record)
    written, umi = compare(copy, ["UMI_TAG_NAME=XU", "MOLECULAR_IDENTIFIER_TAG=MI"])
    plain, plain_umi = compare(UMI_BAM, ["MOLECULAR_IDENTIFIER_TAG=MI"])
    assert flags(written) == flags(plain)
    assert umi.rows == plain_umi.rows


def test_many_libraries():
    """20 libraries: the UMI metrics rows in Picard's HashMap order."""
    written, umi = compare(PROBES / "many_libraries.sam", ["MOLECULAR_IDENTIFIER_TAG=MI"],
                           suffix=".sam")
    assert [row["LIBRARY"] for row in umi.rows] == [
        "L10", "L12", "L01", "L11", "L00", "L14", "L03", "L13", "L02", "L16",
        "L05", "L15", "L04", "L18", "L07", "L17", "L06", "L09", "L19", "L08"]


def test_cram(tmp_path):
    reference = DATA / "ref_100k.fa"
    cram = tmp_path / "umi_aware.cram"
    subprocess.run(["samtools", "view", "--no-PG", "-C", "-T", str(reference), "-o", str(cram),
                    str(UMI_BAM)], check=True)
    compare(cram, [f"R={reference}", "MOLECULAR_IDENTIFIER_TAG=MI"])


# Each case: the input, the options, the sentence both tools print (or, for
# the R13 cases, Picard's and bammetrics' own).
ERRORS = {
    "missing_umi": (MARKDUP, [],
                    "Read M1:7:FC1:1:1101:9001:9000 does not contain a UMI with the RX attribute.",
                    None),
    "illegal_umi": (PROBES / "f1.sam", [], "UMI found with illegal characters.  UMIs must "
                    "match the regular expression ^[ATCGNatcgn-]*$.", None),
    "lengths_in_set": (PROBES / "f2.sam", [], "Attempted to determine if two strings of "
                       "different length were within a specified edit distance.", None),
    "lengths": (PROBES / "f3.sam", [], "UMIs of differing lengths were found.", None),
    "two_libraries": (PROBES / "d.sam", [], "UMIs of differing lengths were found.", None),
    "int_tag": (PROBES / "f4.sam", [],
                "Value for tag RX is not a String: class java.lang.Integer", None),
    "no_read_group": (PROBES / "e.sam", [], "NullPointerException",
                      "has no read group in the header, so its library is unknown"),
    "duplex_form": (PROBES / "g1.sam", ["DUPLEX_UMI=true"],
                    "Duplex UMIs must be of the form X-Y where X and Y are equal length UMIs, "
                    "for example AT-GA.  Found UMI, AAACCC", None),
    "duplex_unpaired": (PROBES / "dash.sam", ["DUPLEX_UMI=true"],
                        "Inappropriate call if not paired read", None),
    "allow_missing_lengths": (PROBES / "c.sam", ["ALLOW_MISSING_UMIS=true"],
                              "Attempted to determine if two strings of different length", None),
    "unsorted": (PROBES / "i.sam", [], "This program requires inputs in coordinate SortOrder",
                 None),
    "queryname": (DATA / "mate_filter.queryname.bam", [],
                  "This program requires inputs in coordinate SortOrder", None),
    "umi_tag_three": (PROBES / "h.sam", ["UMI_TAG_NAME=ABC"],
                      "String tag does not have length() == 2: ABC", None),
    "umi_tag_null": (PROBES / "h.sam", ["UMI_TAG_NAME=null"], "NullPointerException",
                     "UMI_TAG_NAME is null, so read "),
    "mi_tag_three": (PROBES / "h.sam", ["MOLECULAR_IDENTIFIER_TAG=ABC"],
                     "String tag does not have length() == 2: ABC", None),
    "mi_is_umi_tag": (PROBES / "h.sam", ["MOLECULAR_IDENTIFIER_TAG=RX"],
                      "UMI found with illegal characters.", None),
    "distance_text": (UMI_BAM, ["MAX_EDIT_DISTANCE_TO_JOIN=x"],
                      "Problem constructing Integer from the string 'x'.", None),
    "minimum_distance": (UMI_BAM, ["MINIMUM_DISTANCE=10"], "MINIMUM_DISTANCE", None),
    "block_size": (UMI_BAM, ["BLOCK_SIZE=10"], "BLOCK_SIZE", None),
    "skip_pairs": (UMI_BAM, ["SKIP_PAIRS_WITH_NO_MATE_CIGAR=false"],
                   "SKIP_PAIRS_WITH_NO_MATE_CIGAR", None),
    "assigned_umi_tag": (UMI_BAM, ["ASSIGNED_UMI_TAG=XA"], "ASSIGNED_UMI_TAG", None),
    "bad_strategy": (UMI_BAM, ["DUPLICATE_SCORING_STRATEGY=BEST"], None, "BEST"),
}


@pytest.mark.parametrize("case", ERRORS)
def test_errors(case):
    path, args, picard_says, ours_say = ERRORS[case]
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        umi = Path(work) / "umi.txt"
        sides = run_both(TOOL, [path], [SILENT, *args, f"UMI_METRICS={umi}.picard"],
                         [*args, f"UMI_METRICS={umi}.ours"], Path(work), ".bam", "I", "O", "M")
        (picard_done, _, picard_txt), (ours_done, ours_out, ours_txt) = (sides["picard"],
                                                                        sides["bammetrics"])
        assert picard_done.returncode != 0, f"{case}: Picard succeeded"
        assert ours_done.returncode != 0, f"{case}: bammetrics succeeded"
        left = sorted(p.name for p in Path(work).iterdir()
                      if not p.name.startswith("picard") and not p.name.endswith(".picard"))
        assert left == [], f"{case}: bammetrics left {left}"
        assert not picard_txt.exists() and not Path(f"{umi}.picard").exists()
    picard_err, ours_err = picard_done.stderr, ours_done.stderr
    if picard_says:
        assert picard_says in picard_err, f"{case}: Picard said {picard_err[-1500:]}"
    expected = ours_say or picard_says
    assert expected in ours_err, f"{case}: bammetrics said {ours_err}"
    RESULTS.append((f"{TOOL} error {case}", 1, 1, "both fail with the sentence"))


def test_no_umi_metrics():
    with tempfile.TemporaryDirectory(dir=ROOT / "target") as work:
        sides = run_both(TOOL, [UMI_BAM], [SILENT], [], Path(work), ".bam", "I", "O", "M")
        for side in ("picard", "bammetrics"):
            done, out, txt = sides[side]
            assert done.returncode != 0, side
            assert "Option 'UMI_METRICS_FILE' is required." in done.stderr, done.stderr[-800:]
            assert not out.exists() and not txt.exists()
    RESULTS.append((f"{TOOL} error no UMI_METRICS", 1, 1, "both fail with the sentence"))


def test_chain_step_equals_picard(tmp_path):
    for bam in (UMI_BAM, PROBES / "a.sam"):
        picard_bam, picard_txt = tmp_path / "picard.bam", tmp_path / "picard.txt"
        picard_umi = tmp_path / "picard.umi"
        subprocess.run(["picard", TOOL, f"I={bam}", f"O={picard_bam}", f"M={picard_txt}",
                        f"UMI_METRICS={picard_umi}", SILENT, "REMOVE_DUPLICATES=true",
                        "MOLECULAR_IDENTIFIER_TAG=MI", "VERBOSITY=ERROR", "QUIET=true"],
                       env=picard_env(), check=True, capture_output=True)
        ours_bam, ours_txt = tmp_path / "chain.bam", tmp_path / "chain.txt"
        ours_umi = tmp_path / "chain.umi"
        subprocess.run([str(BAMMETRICS), "chain", str(bam), "-q", "+", VERB,
                        "--metrics-file", str(ours_txt), "--umi-metrics-file", str(ours_umi),
                        "--remove-duplicates", "--molecular-identifier-tag", "MI", "+",
                        "insert-size", "-o", str(tmp_path / "s.insert_size_metrics"), "+",
                        "write", str(ours_bam)],
                       check=True, capture_output=True)
        _, problems, cells = diff_metrics_files(picard_txt, ours_txt)
        _, umi_problems, umi_cells = diff_metrics_files(picard_umi, ours_umi)
        problems += umi_problems
        problems += diff_sam_lines(sam_view(picard_bam, True), sam_view(picard_bam),
                                   sam_view(ours_bam, True), sam_view(ours_bam))
        assert not problems, "\n".join(problems[:20])
        RESULTS.append((f"{TOOL} chain step {bam.name}", cells + umi_cells, cells + umi_cells,
                        "records and both metrics files equal"))


def test_values_are_distinct():
    if len(UMI_SEEN) < 40:
        pytest.skip("run the whole module: the check reads every Picard file compared above")
    values = defaultdict(set)
    columns = []
    for parsed in UMI_SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                values[column].add(value)
        for column in parsed.columns:
            if column not in columns:
                columns.append(column)
    short = {c: sorted(values[c]) for c in columns if len(values[c]) < 3}
    assert not short, f"{TOOL}: UmiMetrics columns with fewer than 3 distinct values: {short}"
    fewest = min(columns, key=lambda c: len(values[c]))
    RESULTS.append((f"{TOOL} distinct values", len(columns), len(columns),
                    f"UmiMetrics columns checked; fewest {fewest} {len(values[fewest])}"))
