"""RevertSam against Picard 3.5.0.

Each primary record loses its alignment (placement, CIGAR, mate, the alignment tags), a
reverse-strand read is reverse complemented with its `E2`, `SQ`, `OQ` and `U2` tags, `QUAL`
comes from `OQ`, the hard clips of `XB` and `XQ` are appended, and the records are written
in SORT_ORDER (default queryname). Every single-file case goes through `compare.compare_bam`
with `record_bytes=True` (tier B: header lines, `@PG` ID and PP, every record as samtools
prints it, then every record as bytes after inflation: Picard encodes every record again,
tags in htsjdk's order and widths, `bin` 0). OUTPUT_BY_READGROUP compares every file of
the two directories the same way (`diff_bam`, `diff_bam_bytes`).

Inputs: the `revert_bams.py` records (coordinate, queryname and unsorted BAM, SAM text, a
CRAM), the fixture BAMs, `revert.sam`, `markdup.sam`, `insert_size.cram`, the hand-written
`TAGGED` records (reverse strand with `OQ`, `E2`, `SQ` as `B:C`, `U2` as `B:s`, `XB` and
`XQ`, an empty `OQ`, `XB` without `XQ`, a non-string `XB`), the `SANITIZE_SAM` records
(pairs, duplicated names, unpaired names, a read with `QUAL *`, an Illumina 1.3 read
group), corpus t1 and t2, the foundation corpus and the exome slice. Options: every
SORT_ORDER, RESTORE_ORIGINAL_QUALITIES, REMOVE_DUPLICATE_INFORMATION,
REMOVE_ALIGNMENT_INFORMATION with RESTORE_HARDCLIPS, the three tag lists (added to and
cleared), SAMPLE_ALIAS, LIBRARY_NAME, SANITIZE with KEEP_FIRST_DUPLICATE and
MAX_DISCARD_FRACTION, OUTPUT_BY_READGROUP with each file format and OUTPUT_MAP,
MAX_RECORDS_IN_RAM, CREATE_MD5_FILE. Error parity: the validation errors, a missing input,
SORT_ORDER=unknown, RESTORE_HARDCLIPS without REMOVE_ALIGNMENT_INFORMATION, two samples
under SAMPLE_ALIAS, a tag that cannot be reversed, a discard fraction over the limit, a
read group missing from OUTPUT_MAP. The distinct-value gate wants 1,000 records reverted and
written, 4 output orders and 3 sanitize outcomes.
"""
import subprocess
from pathlib import Path

import pytest

import revert_bams
from cases import BAMMETRICS, FIXTURES
from compare import diff_bam, diff_bam_bytes
from conftest import RESULTS
from test_add_comments_to_bam import SOURCES, compare, run_tool, source_path

TOOL = "RevertSam"
REF = FIXTURES / "ref_100k.fa"
SILENT = ["VALIDATION_STRINGENCY=SILENT"]

SEEN = {"reverted": 0, "orders": set(), "sanitize": set()}

HEAD = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n@RG\tID:rgA\tSM:s\tLB:l\n" \
       "@RG\tID:rgB\tSM:s\tLB:l\n@PG\tID:bwa\tPN:bwa\n@CO\tdropped\n"

# Records whose tags exercise the reverse complement, the clips and the empty OQ.
TAGGED = [
    "n1\t83\tc1\t100\t60\t8M2H\t=\t300\t-210\tAACCGGTT\tABCDEFGH\tRG:Z:rgA\tOQ:Z:01234567"
    "\tXB:Z:GT\tXQ:Z:!#\tSQ:B:C,1,2,65\tU2:B:s,1,-2,3\tE2:Z:GTNNACGT\tXS:i:4\tNM:i:0\tMD:Z:8",
    "n1\t163\tc1\t300\t60\t10M\t=\t100\t210\tAACCGGTTAC\tABCDEFGHIJ\tRG:Z:rgA\tXB:i:3\tXQ:Z:!!"
    "\tMC:Z:8M2H\tAS:i:10",
    "n2\t1105\tc1\t400\t30\t5S5M\t=\t500\t110\tRYKMNACGTA\t++++++++++\tRG:Z:rgB\tOQ:Z:",
    "n2\t1187\tc1\t500\t30\t10M\t=\t400\t-110\tTTTTTGGGGG\tJJJJJJJJJJ\tRG:Z:rgB\tXB:Z:AC",
    "n3\t256\tc1\t600\t0\t10M\t*\t0\t0\tNTACGTACGT\t!!!!!!!!!!\tRG:Z:rgA",
    "n3\t2064\tc1\t700\t0\t10M\t*\t0\t0\tNTACGTACGT\t!!!!!!!!!!\tRG:Z:rgA\tSA:Z:c1,600,+,10M,0,0;",
    "n4\t16\tc1\t800\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\tRG:Z:rgA\tE2:H:41C3",
]

# SANITIZE: a pair, a name with two first reads, a name read twice unpaired, a read with
# QUAL *, a pair whose read group's qualities are all Phred+64 (Illumina 1.3).
SANITIZE_SAM = [
    "ok\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\t####\tRG:Z:rgA",
    "ok\t141\t*\t0\t0\t*\t*\t0\t0\tGGGG\t####\tRG:Z:rgA",
    "r1x\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\t####\tRG:Z:rgA",
    "r1x\t77\t*\t0\t0\t*\t*\t0\t0\tTTTT\t####\tRG:Z:rgA",
    "r1x\t141\t*\t0\t0\t*\t*\t0\t0\tGGGG\t####\tRG:Z:rgA",
    "dupu\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t####\tRG:Z:rgA",
    "dupu\t4\t*\t0\t0\t*\t*\t0\t0\tCCCC\t####\tRG:Z:rgA",
    "noq\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\tRG:Z:rgA",
    "ill\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:rgB",
    "ill\t141\t*\t0\t0\t*\t*\t0\t0\tACGT\thhhh\tRG:Z:rgB",
]


def sam(directory, name, lines, head=HEAD):
    path = directory / f"{name}.sam"
    path.write_text(head + "\n".join(lines) + "\n")
    bam = directory / f"{name}.bam"
    subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(bam), str(path)], check=True)
    return path, bam


@pytest.fixture(scope="module")
def records(tmp_path_factory):
    return revert_bams.write(tmp_path_factory.mktemp("revert"))


@pytest.fixture(scope="module")
def hand(tmp_path_factory):
    directory = tmp_path_factory.mktemp("hand")
    tagged_sam, tagged = sam(directory, "tagged", TAGGED)
    head = "@HD\tVN:1.6\tSO:unsorted\n@RG\tID:rgA\tSM:s\n@RG\tID:rgB\tSM:s\n"
    sanitize_sam, sanitize = sam(directory, "sanitize", SANITIZE_SAM, head)
    return {"tagged": tagged, "tagged_sam": tagged_sam, "sanitize": sanitize,
            "sanitize_sam": sanitize_sam, "dir": directory}


def check(source, args, label, outcome="equal", suffix=".bam", reference=None):
    written = compare(TOOL, source, args, label, outcome, reference=reference, suffix=suffix)
    if written.outcome == "equal":
        SEEN["reverted"] += len(written.records)
    return written


@pytest.mark.parametrize("kind", ["bam", "queryname", "unsorted", "sam"])
def test_the_generated_records(records, kind):
    check(records[kind], SILENT, f"revert_bams {kind}")
    check(records[kind], SILENT, f"revert_bams {kind} into SAM text", suffix=".sam")


@pytest.mark.parametrize("order", ["unsorted", "queryname", "coordinate", "duplicate"])
def test_each_sort_order(records, hand, order):
    for name, source in (("revert_bams", records["bam"]), ("tagged", hand["tagged"])):
        written = check(source, [*SILENT, f"SORT_ORDER={order}"], f"{name} SORT_ORDER={order}")
        if written.outcome == "equal":
            SEEN["orders"].add(order)
    check(records["unsorted"], [*SILENT, f"SORT_ORDER={order}", "MAX_RECORDS_IN_RAM=20"],
          f"revert_bams unsorted SORT_ORDER={order} in runs of 20")


def test_unknown_order(records):
    check(records["bam"], [*SILENT, "SORT_ORDER=unknown"], "SORT_ORDER=unknown", "fail")
    check(records["fails"]["unknown_order"], [*SILENT, "SORT_ORDER=unknown"],
          "an unknown input written as unknown", "same")


def test_the_tagged_records(hand):
    check(hand["tagged"], [], "tagged")
    check(hand["tagged_sam"], [], "tagged SAM text", suffix=".sam")
    check(hand["tagged"], ["RV=null", "RC=null"], "no tag reversed")
    check(hand["tagged"], ["RC=XB", "RV=XQ", "ATTRIBUTE_TO_CLEAR=XS"], "tags added to the lists")
    check(hand["tagged"], ["ATTRIBUTE_TO_CLEAR=null"], "nothing cleared")
    check(hand["tagged"], ["RESTORE_HARDCLIPS=false"], "clips kept as tags")
    check(hand["tagged"], ["RESTORE_ORIGINAL_QUALITIES=false"], "OQ kept")
    check(hand["tagged"], ["REMOVE_DUPLICATE_INFORMATION=false"], "duplicate flag kept")
    check(hand["tagged"], ["REMOVE_ALIGNMENT_INFORMATION=false", "RESTORE_HARDCLIPS=false"],
          "alignment kept")
    check(hand["tagged"], ["RV=XS"], "an integer tag reversed", "fail")


def test_header_overrides(hand):
    check(SOURCES["markdup"], ["SAMPLE_ALIAS=x"], "markdup SAMPLE_ALIAS")
    check(SOURCES["markdup"], ["LIBRARY_NAME=x"], "markdup LIBRARY_NAME, two libraries", "fail")
    check(hand["tagged"], ["SAMPLE_ALIAS=x", "LIBRARY_NAME=y"], "tagged SAMPLE_ALIAS LIBRARY_NAME")


@pytest.mark.parametrize("name", [*SOURCES, "foundation", "exome"])
def test_every_input(corpus, exome, name):
    source = source_path(name, corpus, exome)
    check(source, SILENT, name, "same")


def test_sam_text_and_cram():
    check(FIXTURES / "markdup.sam", SILENT, "markdup.sam")
    check(FIXTURES / "revert.sam", [], "revert.sam", suffix=".sam")
    check(FIXTURES / "insert_size.cram", [f"R={REF}"], "insert_size.cram", reference=REF)
    check(FIXTURES / "insert_size.cram", [f"R={REF}", "REMOVE_ALIGNMENT_INFORMATION=false",
                                          "RESTORE_HARDCLIPS=false"],
          "insert_size.cram alignment kept", reference=REF)


@pytest.mark.parametrize("args", [
    [],
    ["KEEP_FIRST_DUPLICATE=true", "MAX_DISCARD_FRACTION=0.9"],
    ["MAX_DISCARD_FRACTION=0.9"],
    ["RESTORE_ORIGINAL_QUALITIES=false", "MAX_DISCARD_FRACTION=1"],
])
def test_sanitize(hand, args):
    written = check(hand["sanitize"], ["SANITIZE=true", *args], f"sanitize {' '.join(args)}",
                    "same")
    SEEN["sanitize"].add((written.outcome, len(written.records)))


def test_sanitize_inputs(records):
    for source in (records["bam"], SOURCES["markdup"], FIXTURES / "revert.bam"):
        for args in ([], ["KEEP_FIRST_DUPLICATE=true", "MAX_DISCARD_FRACTION=1"]):
            written = check(source, [*SILENT, "SANITIZE=true", *args],
                            f"{source.name} sanitize {' '.join(args)}", "same")
            SEEN["sanitize"].add((written.outcome, len(written.records)))


def by_read_group(source, args, tmp_path, label, outcome="equal", map_rows=None):
    """Both tools with OUTPUT_BY_READGROUP into a directory each (or an OUTPUT_MAP
    naming files there): the same file names, each file equal as `compare_bam` holds
    it."""
    done, files = {}, {}
    for side in ("picard", "bammetrics"):
        directory = tmp_path / side
        directory.mkdir()
        if map_rows is None:
            target = [f"O={directory}"]
        else:
            table = tmp_path / f"{side}.tsv"
            table.write_text("READ_GROUP_ID\tOUTPUT\n" + "".join(
                f"{rg}\t{directory / name}\n" for rg, name in map_rows))
            target = [f"OUTPUT_MAP={table}"]
        done[side] = run_tool(side, TOOL, [f"I={source}", "OBR=true", *target, *args])
        files[side] = sorted(p.name for p in directory.iterdir())
    picard, ours = done["picard"], done["bammetrics"]
    if outcome == "fail" or picard.returncode != 0:
        assert picard.returncode != 0 and ours.returncode != 0, (picard.stderr[-500:],
                                                                 ours.stderr[-500:])
        assert files["bammetrics"] == [], files["bammetrics"]
        RESULTS.append((f"{TOOL} {label}", 0, 0, "both fail"))
        return
    assert ours.returncode == 0, ours.stderr[-800:]
    assert files["picard"] == files["bammetrics"], files
    for name in files["picard"]:
        left, right = tmp_path / "picard" / name, tmp_path / "bammetrics" / name
        problems = diff_bam(left, right)
        if not problems and name.endswith(".bam"):
            problems = diff_bam_bytes(left, right)
        assert not problems, f"{label} {name}:\n  " + "\n  ".join(problems[:20])
    RESULTS.append((f"{TOOL} {label}", len(files["picard"]), len(files["picard"]),
                    "every file equal"))


@pytest.mark.parametrize("args", [[], ["OBRFF=sam"], ["OBRFF=bam", "SORT_ORDER=coordinate"],
                                  ["SANITIZE=true", "KEEP_FIRST_DUPLICATE=true",
                                   "MAX_DISCARD_FRACTION=1"]])
def test_output_by_read_group(tmp_path, args):
    by_read_group(SOURCES["markdup"], args, tmp_path, f"markdup OBR {' '.join(args)}")


def test_output_by_read_group_of_sam_text_and_a_map(tmp_path, hand):
    for sub in ("dynamic", "map", "short", "t"):
        (tmp_path / sub).mkdir()
    by_read_group(FIXTURES / "revert.sam", [], tmp_path / "dynamic", "revert.sam OBR")
    by_read_group(FIXTURES / "revert.bam", [], tmp_path / "map", "revert.bam OUTPUT_MAP",
                  map_rows=[("rg1", "first.sam"), ("rg2", "second.bam")])
    by_read_group(FIXTURES / "revert.bam", [], tmp_path / "short", "OUTPUT_MAP without rg2",
                  "fail", map_rows=[("rg1", "first.bam")])
    by_read_group(hand["tagged"], ["SANITIZE=true", "MAX_DISCARD_FRACTION=1"], tmp_path / "t",
                  "tagged OBR SANITIZE")


@pytest.mark.parametrize("args", [
    [],  # no OUTPUT
    ["O=OUT", "OM=map.tsv"],
    ["O=OUT/x.bam", "SANITIZE=true", "SORT_ORDER=coordinate"],
    ["O=OUT/x.bam", "KEEP_FIRST_DUPLICATE=true"],
    ["O=OUT/x.bam", "REMOVE_ALIGNMENT_INFORMATION=false"],
    ["O=OUT/x.bam", "SORT_ORDER=nope"],
    ["O=OUT/x.bam", "OBR=true"],
    ["O=OUT", "SORT_ORDER=queryname"],
    ["O=OUT/x.bam", "ASSUME_SORTED=true"],
])
def test_errors_as_picard(tmp_path, args):
    args = [a.replace("OUT", str(tmp_path / "out")) for a in args]
    (tmp_path / "out").mkdir()
    picard = run_tool("picard", TOOL, [f"I={SOURCES['markdup']}", *args])
    ours = run_tool("bammetrics", TOOL, [f"I={SOURCES['markdup']}", *args])
    assert picard.returncode != 0 and ours.returncode != 0, (args, picard.stderr[-400:],
                                                              ours.stderr[-400:])
    assert not (tmp_path / "out" / "x.bam").exists() or picard.returncode == 0
    RESULTS.append((f"{TOOL} error {' '.join(args)}", 0, 0, "both fail"))


def test_a_missing_input(tmp_path):
    check(tmp_path / "missing.bam", [], "a missing input", "fail")


def test_the_step_in_a_chain_equals_picard(records, tmp_path):
    """The step of Task 7 of wave W22; skipped until `revert-sam` is a chain step."""
    from test_add_comments_to_bam import chain_against_picard
    probe = subprocess.run([str(BAMMETRICS),
                            "chain", str(records["bam"]), "--dry-run", "+", "revert-sam", "+",
                            "write", str(tmp_path / "x.bam")], capture_output=True, text=True)
    if probe.returncode != 0:
        pytest.skip("revert-sam is not a chain step on this branch")
    chain_against_picard(TOOL, ["revert-sam"], records["bam"], SILENT, tmp_path)


def test_values_are_distinct():
    assert SEEN["reverted"] >= 1000, SEEN
    assert len(SEEN["orders"]) >= 4, SEEN
    assert len(SEEN["sanitize"]) >= 3, SEEN


def test_an_input_without_records(tmp_path):
    """A header and no record: the header-only file Picard writes, also per read group
    and under SANITIZE (0 of 0 discarded passes)."""
    no_reads = FIXTURES / "no_reads.bam"
    check(no_reads, [], "no_reads.bam")
    check(no_reads, ["SANITIZE=true"], "no_reads.bam SANITIZE")
    check(FIXTURES / "markdup.bam", ["SANITIZE=true", "MAX_DISCARD_FRACTION=1",
                                     "KEEP_FIRST_DUPLICATE=true", "OQ=false"],
          "markdup SANITIZE OQ=false")
    header = tmp_path / "groups_only.sam"
    header.write_text("@HD\tVN:1.6\tSO:coordinate\n@RG\tID:a\tSM:s\n@RG\tID:b\tSM:s\n")
    (tmp_path / "obr").mkdir()
    by_read_group(header, [], tmp_path / "obr", "read groups and no record")
