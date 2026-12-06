"""MarkIlluminaAdapters against Picard 3.5.0.

Each read gets `XT:i`, the 1-based position of the first adapter base in sequencing order,
from Picard's `ClippingUtility` and `AdapterMarker`; `METRICS` gets the `clipped_bases`
histogram. Every case goes through `compare.compare_bam` with `metrics_key="M"`: the header
lines, every record as samtools prints it (so every `XT`), and the metrics file after its
`StringHeader` lines byte for byte; BAM cases also compare every record as bytes after
inflation (tags in htsjdk's order and widths).

Inputs: the probe sets of `tests/data/illumina_adapters` (`single.sam`, `paired.sam`,
`prune.sam`, `unsigned.sam`, `ubam.bam`, and the four error inputs) and the `adapters.bam`
of corpus t1, t2 (paired) and t3 (single end) from `merge_alignment_bams.py` (RevertSam,
then adapters planted in 30% of the templates by `adapter_reads.py`). The exit criterion
of docs/07 row W23 is `test_xt_tags_equal_on_tiers`: on t1, t2 and t3 every record's `XT`
equals the one Picard set.

Options: every `ADAPTERS` value alone, `ADAPTERS=null`, a custom 5'/3' pair in lower case,
`ADAPTER_TRUNCATION_LENGTH` 10, 12 and 1000, both match settings, `NUM_ADAPTERS_TO_KEEP`
1 to 3, `PE=true`, the pruning threshold at -1, 1, 3, 5, 6 and 100 (6 is the tie of the
probe set). SAM output byte for byte, CRAM output equal outside the records Picard's CRAM
writer still held at the threshold (ruling R3, decision D370), the step of a chain against
Picard's file. Error parity: every record error, both validation errors,
`NUM_ADAPTERS_TO_KEEP=0` and `METRICS` in a missing directory.
"""
import subprocess
from pathlib import Path

import pytest

import merge_alignment_bams
from cases import BAMMETRICS, FIXTURES
from compare import body, compare_bam, compare_metrics, sam_view
from conftest import RESULTS
from run_picard import picard_env

TOOL = "MarkIlluminaAdapters"
DATA = FIXTURES / "illumina_adapters"
REF = FIXTURES / "ref_100k.fa"
PAIRS = ["PAIRED_END", "INDEXED", "SINGLE_END", "NEXTERA_V1", "NEXTERA_V2", "DUAL_INDEXED",
         "FLUIDIGM", "TRUSEQ_SMALLRNA", "ALTERNATIVE_SINGLE_END"]

# Histogram keys seen per input, for the distinct-value gate.
KEYS = {}


def tier_input(tier):
    return merge_alignment_bams.build(tier) / "adapters.bam"


def histogram_keys(written):
    if written.metrics is None:
        return set()
    return set(written.metrics.histogram)


def compare(source, args, label, outcome="equal", suffix=".bam"):
    """Both tools through compare_bam with the metrics file; BAM records as bytes too."""
    written = compare_bam(TOOL, [source], args, args, outcome=outcome, label=label,
                          metrics_key="M", suffix=suffix, record_bytes=suffix == ".bam")
    if written.outcome == "equal":
        KEYS.setdefault(str(source), set()).update(histogram_keys(written))
        tagged = sum("\tXT:i:" in line for line in written.records)
        detail = f"{len(written.records)} records equal, {tagged} with XT"
    else:
        detail = "both fail"
    RESULTS.append((f"{TOOL} {label}", len(written.records), len(written.records), detail))
    return written


def run(side, args):
    if side == "picard":
        return subprocess.run(["picard", TOOL, *args, "VERBOSITY=ERROR", "QUIET=true"],
                              env=picard_env(), capture_output=True, text=True)
    return subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True)


def test_single_end_probes():
    compare(DATA / "single.sam", [], "single.sam")


def test_paired_probes():
    compare(DATA / "paired.sam", [], "paired.sam")


OPTIONS = (
    [[f"ADAPTERS={pair}"] for pair in PAIRS]
    + [[*(f"ADAPTERS={pair}" for pair in ("null", *PAIRS))]]
    + [["ADAPTERS=null"],
       ["ADAPTERS=null", "FIVE_PRIME_ADAPTER=aatgatacggcgaccaccgagatctacac",
        "THREE_PRIME_ADAPTER=agatcggaagagcacacg"],
       ["FIVE_PRIME_ADAPTER=AATGATACGGCGACCACCGAGATCTACAC",
        "THREE_PRIME_ADAPTER=AGATCGGAAGAGCGGTTCAG"],
       ["ADAPTER_TRUNCATION_LENGTH=10"],
       ["ADAPTER_TRUNCATION_LENGTH=12"],
       ["ADAPTER_TRUNCATION_LENGTH=1000"],
       ["MIN_MATCH_BASES_SE=20", "MAX_ERROR_RATE_SE=0"],
       ["MIN_MATCH_BASES_PE=10", "MAX_ERROR_RATE_PE=0"],
       ["NUM_ADAPTERS_TO_KEEP=1", "APT=20"],
       ["NUM_ADAPTERS_TO_KEEP=2", "APT=20", "ADAPTERS=SINGLE_END"],
       ["NUM_ADAPTERS_TO_KEEP=3", "APT=20", "ADAPTERS=NEXTERA_V2", "ADAPTERS=SINGLE_END"],
       ["PE=true"]]
)


@pytest.mark.parametrize("args", OPTIONS, ids=[" ".join(a) for a in OPTIONS])
@pytest.mark.parametrize("source", ["single.sam", "paired.sam", "ubam.bam", "t1"])
def test_options(source, args):
    path = tier_input("t1") if source == "t1" else DATA / source
    compare(path, args, f"{source} {' '.join(args)}")


@pytest.mark.parametrize("apt", [-1, 1, 3, 5, 6, 100])
@pytest.mark.parametrize("source", ["prune.sam", "paired.sam", "t1"])
def test_pruning(source, apt):
    path = tier_input("t1") if source == "t1" else DATA / source
    compare(path, [f"APT={apt}"], f"{source} APT={apt}")


def test_unsigned_array_at_threshold():
    """Ruling R10: the record of the threshold call that loses XT has its B:C, B:S and
    B:I arrays written as B:c, B:s and B:i, as Picard's setAttribute leaves them."""
    written = compare(DATA / "unsigned.sam", ["APT=6"], "unsigned.sam APT=6")
    stripped = [line for line in written.records if line.startswith("pr05\t")]
    assert stripped and "XC:B:c," in stripped[0] and "\tXT:" not in stripped[0]


def test_metrics_only(tmp_path):
    for source in (DATA / "single.sam", DATA / "paired.sam", tier_input("t3")):
        cells = compare_metrics(TOOL, source, [], output_key="M", workdir=tmp_path,
                                expect_file=True)
        RESULTS.append((f"{TOOL} metrics only {source.name}", cells, cells, "no OUTPUT"))


def test_empty_histogram(tmp_path):
    cells = compare_metrics(TOOL, DATA / "single.sam", ["ADAPTERS=null"], output_key="M",
                            workdir=tmp_path, expect_file=True)
    assert cells == 0
    compare(DATA / "paired.sam", ["ADAPTERS=null"], "paired.sam ADAPTERS=null")


ERRORS = [
    ("coordinate_pairs.sam", []),
    ("lone_mate.sam", []),
    ("renamed_mate.sam", []),
    ("both_first.sam", []),
    ("single.sam", ["THREE_PRIME_ADAPTER=AGATCGGAAGAG"]),
    ("single.sam", ["FIVE_PRIME_ADAPTER=AGATCGGAAGAG"]),
    ("single.sam", ["ADAPTERS=nextera_v1"]),
    ("single.sam", ["NUM_ADAPTERS_TO_KEEP=0"]),
    ("paired.sam", ["NUM_ADAPTERS_TO_KEEP=-1"]),
]


@pytest.mark.parametrize("name,args", ERRORS, ids=[f"{n} {' '.join(a)}" for n, a in ERRORS])
def test_errors(name, args):
    compare(DATA / name, args, f"{name} {' '.join(args)}", outcome="fail")


def test_metrics_in_a_missing_directory(tmp_path):
    for side in ("picard", "bammetrics"):
        out = tmp_path / side
        out.mkdir()
        done = run(side, [f"I={DATA / 'single.sam'}", f"O={out / 'out.bam'}",
                          f"M={out / 'missing' / 'm.txt'}"])
        assert done.returncode != 0, side
    assert not any((tmp_path / "bammetrics").iterdir())
    RESULTS.append((f"{TOOL} METRICS in a missing directory", 1, 1, "both fail"))


def xt_by_record(lines):
    """(name, flag) to the XT text of each record, in file order."""
    found = []
    for line in lines:
        fields = line.split("\t")
        xt = next((f for f in fields[11:] if f.startswith("XT:")), None)
        found.append(((fields[0], fields[1]), xt))
    return found


@pytest.mark.parametrize("tier", ["t1", "t2", "t3"])
def test_xt_tags_equal_on_tiers(tier):
    """The exit criterion: the XT of every record equals Picard's on the three corpus
    inputs. Picard's file is the `marked.bam` merge_alignment_bams.py made with the
    default options; the whole case also runs through compare_bam."""
    directory = merge_alignment_bams.build(tier)
    written = compare(directory / "adapters.bam", [], f"{tier} adapters.bam")
    picard = xt_by_record(sam_view(directory / "marked.bam"))
    assert xt_by_record(written.records) == picard
    tagged = sum(xt is not None for _, xt in picard)
    assert tagged > 100, tier
    RESULTS.append((f"{TOOL} XT on {tier}", len(picard), len(picard), f"{tagged} with XT"))


def test_tag_order_bytes():
    compare(DATA / "unsigned.sam", [], "unsigned.sam tag order")
    compare(DATA / "ubam.bam", ["APT=3"], "ubam.bam tag order")


def tags_sorted(line):
    """A SAM line with its optional fields sorted: htsjdk's CRAM writer stores `RG` as a
    read group index, so `RG` comes back last from Picard's CRAM (decision D209)."""
    fields = line.split("\t")
    return "\t".join(fields[:11] + sorted(fields[11:]))


def cram_lines(tmp_path, source, args):
    lines = {}
    for side in ("picard", "bammetrics"):
        out = tmp_path / f"{side}.cram"
        done = run(side, [f"I={source}", f"O={out}", f"M={tmp_path / side}.txt", f"R={REF}",
                          *args])
        assert done.returncode == 0, f"{side}: {done.stderr[-800:]}"
        lines[side] = [tags_sorted(line) for line in sam_view(out, False, REF)]
    assert body(tmp_path / "picard.txt") == body(tmp_path / "bammetrics.txt")
    return lines["picard"], lines["bammetrics"]


def test_sam_and_cram_output(tmp_path):
    compare(DATA / "paired.sam", [], "paired.sam to SAM", suffix=".sam")
    compare(tier_input("t3"), [], "t3 to SAM", suffix=".sam")
    # BAM output of the R3 case equals Picard's.
    compare(DATA / "prune.sam", ["APT=6"], "prune.sam APT=6 to BAM")
    # CRAM: Picard's CRAM writer still holds pr01 and pr03 at the threshold and strips
    # their XT; bammetrics strips only pr05 (decision D370). Every other line is equal.
    picard, ours = cram_lines(tmp_path, DATA / "prune.sam", ["APT=6"])
    differ = []
    for theirs, mine in zip(picard, ours, strict=True):
        if theirs != mine:
            without = "\t".join(f for f in mine.split("\t") if not f.startswith("XT:"))
            assert without == theirs, f"{theirs}\n{mine}"
            differ.append(mine.split("\t")[0])
    assert differ == ["pr01", "pr03"], differ
    RESULTS.append((f"{TOOL} CRAM output prune.sam APT=6", len(picard),
                    len(picard) - len(differ), "pr01, pr03 keep XT (D370)"))
    for source in (DATA / "ubam.bam",):
        picard, ours = cram_lines(tmp_path, source, [])
        assert picard == ours, source.name
        RESULTS.append((f"{TOOL} CRAM output {source.name}", len(picard), len(picard),
                        "equal, tags as a set"))


def test_chain_step_equals_picard(tmp_path):
    from compare import diff_bam, diff_bam_bytes
    for source, apt in ((DATA / "ubam.bam", "100"), (tier_input("t1"), "6")):
        picard_out, ours_out = tmp_path / "picard.bam", tmp_path / "chained.bam"
        picard_m, ours_m = tmp_path / "picard.txt", tmp_path / "chained.txt"
        done = run("picard", [f"I={source}", f"O={picard_out}", f"M={picard_m}", f"APT={apt}"])
        assert done.returncode == 0, done.stderr[-800:]
        chain = subprocess.run([str(BAMMETRICS), "chain", str(source), "-o", str(tmp_path / "c"),
                                "+", "mark-illumina-adapters", "--metrics", str(ours_m),
                                f"--prune-adapter-list-after-this-many-adapters-seen={apt}",
                                "+", "write", str(ours_out)], capture_output=True, text=True)
        assert chain.returncode == 0, chain.stderr
        problems = diff_bam(picard_out, ours_out)
        problems += [] if problems else diff_bam_bytes(picard_out, ours_out)
        assert not problems, "\n".join(problems[:20])
        assert body(picard_m) == body(ours_m)
        RESULTS.append((f"{TOOL} chain step on {source.name} APT={apt}", 1, 1,
                        "chained equals Picard"))


def test_values_are_distinct():
    """single.sam, paired.sam, ubam.bam and the three tiers each give at least three
    histogram keys over their cases."""
    wanted = [DATA / "single.sam", DATA / "paired.sam", DATA / "ubam.bam",
              *(tier_input(tier) for tier in ("t1", "t2", "t3"))]
    for path in wanted:
        keys = KEYS.get(str(path), set())
        assert len(keys) >= 3, f"{path}: {sorted(keys)}"
