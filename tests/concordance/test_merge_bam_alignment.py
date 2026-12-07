"""MergeBamAlignment against Picard 3.5.0.

Each read of `UNMAPPED_BAM` takes the hits of the aligned file with its name: the
aligner's tags that are not reserved, the alignment fields, the reverse complement on the
reverse strand, soft clips for trimmed and unwritten bases, the adapter clip from `XT`, the
overlap clip, the mate fields and the proper-pair flag; coordinate output gets `NM`, `MD`
and `UQ` again from `R`. Every case goes through `compare.compare_bam`: the header lines
(`@PG` by `ID` and `PP`), and every record as samtools prints it.

Inputs: corpus t1, t2 (paired) and t3 (single end) from `merge_alignment_bams.py`
(RevertSam, adapters planted by `adapter_reads.py`, Picard MarkIlluminaAdapters, SamToFastq,
bwa mem, unsorted as bwa writes it, so every tier run goes through Picard's retry), and the
fixtures of `tests/data/merge_alignment` (`make_merge_alignment_fixtures.py`). The exit
criterion of docs/07 row W23 is `test_default_on_tiers` with `test_options_on_tiers`:
every option equal on the three aligned inputs, and `test_xt_clip_on_tiers`: every record
whose uBAM read carried `XT` equal with and without `CLIP_ADAPTERS`.
"""
import subprocess
from pathlib import Path

import pytest

import merge_alignment_bams
from cases import BAMMETRICS, FIXTURES
from compare import compare_bam, sam_view
from conftest import RESULTS
from run_picard import picard_env

TOOL = "MergeBamAlignment"
DATA = FIXTURES / "merge_alignment"
REF = DATA / "ref.fa"
CORPUS_REF = Path(__file__).resolve().parents[2] / "tests" / "corpus" / "out" / "reference.fa"

# Values seen per column over every equal run, for the distinct-value gate.
SEEN = {"flag": set(), "cigar": set(), "mapq": set(), "tlen": set(), "nm": set()}


def tier(name):
    return merge_alignment_bams.build(name)


def note(written, label):
    if written.outcome == "equal":
        for line in written.records:
            fields = line.split("\t")
            SEEN["flag"].add(fields[1])
            SEEN["mapq"].add(fields[4])
            SEEN["cigar"].add(fields[5])
            SEEN["tlen"].add(fields[8])
            SEEN["nm"].update(f for f in fields[11:] if f.startswith("NM:i:"))
        detail = f"{len(written.records)} records equal"
    else:
        detail = "both fail"
    RESULTS.append((f"{TOOL} {label}", len(written.records), len(written.records), detail))


def compare(ubam, aligned, args, label, ref=REF, outcome="equal", suffix=".bam",
            input_key="ALIGNED_BAM"):
    """Both tools on one uBAM and its aligned files."""
    full = [f"UNMAPPED_BAM={ubam}", f"R={ref}", *args]
    written = compare_bam(TOOL, aligned, full, full, outcome=outcome, label=label,
                          input_key=input_key, suffix=suffix, reference=ref)
    note(written, label)
    return written


def fixture(aligned, args=(), label=None, ubam="ubam.bam", outcome="equal", suffix=".bam"):
    return compare(DATA / ubam, [DATA / aligned], list(args),
                   label or f"{aligned} {' '.join(args)}", outcome=outcome, suffix=suffix)


def on_tier(name, args, label=None):
    built = tier(name)
    return compare(built / "marked.bam", [built / "aligned.bam"], list(args),
                   label or f"{name} {' '.join(args)}", ref=CORPUS_REF)


def run(side, args):
    if side == "picard":
        return subprocess.run(["picard", TOOL, *args, "VERBOSITY=ERROR", "QUIET=true"],
                              env=picard_env(), capture_output=True, text=True)
    return subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True)


ORDERS = ["SORT_ORDER=coordinate", "SORT_ORDER=queryname"]

# Each option of the tool, the default left out.
OPTIONS = [
    ["CLIP_ADAPTERS=false"],
    ["IS_BISULFITE_SEQUENCE=true"],
    ["ALIGNED_READS_ONLY=true"],
    ["MAX_INSERTIONS_OR_DELETIONS=-1"],
    ["MAX_INSERTIONS_OR_DELETIONS=0"],
    ["MAX_INSERTIONS_OR_DELETIONS=2"],
    ["ATTRIBUTES_TO_RETAIN=XS"],
    ["ATTRIBUTES_TO_REMOVE=AS"],
    ["ATTRIBUTES_TO_RETAIN=XS", "ATTRIBUTES_TO_REMOVE=XS"],
    ["RV=null", "RV=XA"],
    ["RC=null", "RC=SA"],
    ["EXPECTED_ORIENTATIONS=FR", "EXPECTED_ORIENTATIONS=RF"],
    ["EXPECTED_ORIENTATIONS=TANDEM"],
    ["JUMP_SIZE=3000"],
    ["ALIGNER_PROPER_PAIR_FLAGS=true"],
    ["PRIMARY_ALIGNMENT_STRATEGY=BestEndMapq"],
    ["PRIMARY_ALIGNMENT_STRATEGY=MostDistant"],
    ["CLIP_OVERLAPPING_READS=false"],
    ["HARD_CLIP_OVERLAPPING_READS=true"],
    ["INCLUDE_SECONDARY_ALIGNMENTS=false"],
    ["ADD_MATE_CIGAR=false"],
    ["UNMAP_CONTAMINANT_READS=true", "MIN_UNCLIPPED_BASES=60"],
    ["MATCHING_DICTIONARY_TAGS=M5", "MATCHING_DICTIONARY_TAGS=LN",
     "MATCHING_DICTIONARY_TAGS=UR"],
    ["ADD_PG_TAG_TO_READS=false"],
    ["PROGRAM_RECORD_ID=myal", "PROGRAM_GROUP_VERSION=1.0", "PROGRAM_GROUP_COMMAND_LINE=x y",
     "PROGRAM_GROUP_NAME=nm"],
    ["PAIRED_RUN=false"],
]

STRATEGIES = ["COPY_TO_TAG", "DO_NOT_CHANGE", "DO_NOT_CHANGE_INVALID", "MOVE_TO_TAG"]


@pytest.mark.parametrize("name", ["t1", "t2", "t3"])
def test_default_on_tiers(name):
    on_tier(name, [], f"{name} default")


@pytest.mark.parametrize("name", ["t1", "t2", "t3"])
@pytest.mark.parametrize("order", ORDERS + ["SORT_ORDER=unsorted"])
def test_orders_on_tiers(name, order):
    on_tier(name, [order])


@pytest.mark.parametrize("name", ["t1", "t2", "t3"])
@pytest.mark.parametrize("args", OPTIONS, ids=lambda a: "_".join(a))
@pytest.mark.parametrize("order", ORDERS)
def test_options_on_tiers(name, args, order):
    on_tier(name, [*args, order])


@pytest.mark.parametrize("name", ["t1", "t2", "t3"])
@pytest.mark.parametrize("strategy", STRATEGIES)
@pytest.mark.parametrize("minimum", [32, 60])
def test_contaminants_on_tiers(name, strategy, minimum):
    on_tier(name, ["UNMAP_CONTAMINANT_READS=true", f"MIN_UNCLIPPED_BASES={minimum}",
                   f"UNMAPPED_READ_STRATEGY={strategy}"])


def test_strategies_on_tiers():
    """BestMapq on t1; EarliestFragment equal on t3 (single end) and failing as Picard fails
    on t2, whose paired groups have several hits; on t1 no group needs a choice."""
    on_tier("t1", ["PRIMARY_ALIGNMENT_STRATEGY=BestMapq"])
    on_tier("t3", ["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"])
    on_tier("t1", ["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"])
    built = tier("t2")
    compare(built / "marked.bam", [built / "aligned.bam"],
            ["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"], "t2 EarliestFragment",
            ref=CORPUS_REF, outcome="fail")


@pytest.mark.parametrize("name", ["t1", "t2"])
@pytest.mark.parametrize("order", ORDERS)
def test_separate_ends_on_tiers(name, order):
    built = tier(name)
    compare(built / "marked.bam", [built / "r1.aligned.bam"],
            [f"READ2_ALIGNED_BAM={built / 'r2.aligned.bam'}", order], f"{name} R1/R2 {order}",
            ref=CORPUS_REF, input_key="READ1_ALIGNED_BAM")


@pytest.mark.parametrize("name", ["t1", "t2", "t3"])
def test_xt_clip_on_tiers(name):
    """Every record whose uBAM read carries XT: equal with and without the clip, and some
    clipped. A clip may unmap a supplementary record, which is then not written, so the
    counts may differ."""
    clipped = on_tier(name, [], f"{name} XT clip")
    kept = on_tier(name, ["CLIP_ADAPTERS=false"], f"{name} XT kept")
    xt = [line for line in clipped.records if "\tXT:i:" in line]
    assert xt, f"{name}: no record with XT"
    assert any("S" in line.split("\t")[5] for line in xt)
    assert [line for line in kept.records if "\tXT:i:" in line]


def split_aligned(built, directory, collide, sort):
    """`aligned.bam` of a tier as two `ALIGNED_BAM`s, read names alternating between
    them by first appearance. Both keep bwa's `@PG ID:bwa` and gain `@RG ID:al`, and
    every record carries `PG:Z:bwa` and `RG:Z:al`. With `collide`, the second file's
    `@PG` and `@RG` lines differ, so the header merge renames both IDs in it and in its
    records. With `sort`, each file is sorted by query name (bammetrics SortSam)."""
    header = sam_view(built / "aligned.bam", header=True)
    records = sam_view(built / "aligned.bam")
    names = {}
    for line in records:
        names.setdefault(line.split("\t", 1)[0], len(names))
    paths = []
    for part in (0, 1):
        own = []
        for line in header:
            if line.startswith("@PG") and collide and part:
                line = line.replace("\tVN:", "\tVN:second-")
            own.append(line)
        own.append(f"@RG\tID:al\tSM:{'other' if collide and part else 'aligned'}")
        kept = [f"{line}\tPG:Z:bwa\tRG:Z:al" for line in records
                if names[line.split("\t", 1)[0]] % 2 == part]
        sam = directory / f"part{part}.sam"
        sam.write_text("".join(f"{line}\n" for line in own + kept), encoding="latin-1")
        bam = directory / f"part{part}.bam"
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(bam), str(sam)],
                       check=True, capture_output=True)
        if sort:
            sorted_bam = directory / f"part{part}.qn.bam"
            subprocess.run([str(BAMMETRICS), "SortSam", f"I={bam}", f"O={sorted_bam}",
                            "SO=queryname"], check=True, capture_output=True)
            bam = sorted_bam
        paths.append(bam)
    return paths


SPLIT = [
    ("t1", False, False, []),
    ("t1", True, False, []),
    ("t1", True, True, []),
    ("t1", True, False, ["ADD_PG_TAG_TO_READS=false"]),
    ("t1", True, True, ["ADD_PG_TAG_TO_READS=false", "SORT_ORDER=queryname"]),
    ("t1", True, False, ["PROGRAM_RECORD_ID=myal", "PROGRAM_GROUP_VERSION=1.0",
                         "PROGRAM_GROUP_COMMAND_LINE=x y"]),
    ("t2", True, False, []),
    ("t2", True, True, ["SORT_ORDER=queryname"]),
    ("t3", True, False, []),
]


@pytest.mark.parametrize("name,collide,sort,args", SPLIT, ids=lambda x: str(x))
def test_several_aligned_bams(name, collide, sort, args, tmp_path):
    """Two `ALIGNED_BAM`s that share `@PG ID:bwa`: the dictionaries checked, the
    headers merged (colliding `@PG` and `@RG` IDs renamed, the record tags with them),
    the program record chained after the aligner's."""
    built = tier(name)
    parts = split_aligned(built, tmp_path, collide, sort)
    written = compare(built / "marked.bam", parts, list(args),
                      f"{name} two ALIGNED_BAM collide={collide} sort={sort} {' '.join(args)}",
                      ref=CORPUS_REF)
    pg = {f for line in written.records for f in line.split("\t")[11:]
          if f.startswith("PG:Z:")}
    assert {"PG:Z:bwa", "PG:Z:bwa.1"} & pg == ({"PG:Z:bwa", "PG:Z:bwa.1"} if collide
                                                else {"PG:Z:bwa"}), sorted(pg)


def test_retry_on_unsorted_aligned():
    """bwa's output is out of queryname order: both tools sort it and walk again."""
    fixture("aligned.bam")
    on_tier("t1", ["PRIMARY_ALIGNMENT_STRATEGY=BestMapq", "SORT_ORDER=queryname"],
            "t1 retry queryname")


HAND_BUILT = [
    ("aligned.bam", []),
    ("aligned.bam", ["SORT_ORDER=queryname"]),
    ("aligned.bam", ["SORT_ORDER=unsorted"]),
    ("aligned.bam", ["SORT_ORDER=unknown"]),
    ("aligned.bam", ["SORT_ORDER=duplicate"]),
    ("aligned.bam", ["CLIP_ADAPTERS=false", "CLIP_OVERLAPPING_READS=false"]),
    ("aligned.bam", ["HARD_CLIP_OVERLAPPING_READS=true"]),
    ("aligned.bam", ["HARD_CLIP_OVERLAPPING_READS=true", "SORT_ORDER=queryname"]),
    ("aligned.bam", ["IS_BISULFITE_SEQUENCE=true"]),
    ("aligned.bam", ["ADD_MATE_CIGAR=false"]),
    ("aligned.bam", ["ALIGNED_READS_ONLY=true", "INCLUDE_SECONDARY_ALIGNMENTS=false"]),
    ("multi_hits.sam", []),
    ("multi_hits.sam", ["SORT_ORDER=queryname"]),
    ("multi_hits.sam", ["PRIMARY_ALIGNMENT_STRATEGY=BestEndMapq"]),
    ("multi_hits.sam", ["PRIMARY_ALIGNMENT_STRATEGY=MostDistant"]),
    ("primaries.sam", []),
    ("primaries.sam", ["SORT_ORDER=queryname"]),
    ("fragments.sam", ["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"]),
    ("fragments.sam", ["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment", "SORT_ORDER=queryname"]),
    ("fragments.sam", []),
    ("chimera.sam", []),
    ("chimera.sam", ["SORT_ORDER=queryname"]),
    ("chimera.sam", ["PRIMARY_ALIGNMENT_STRATEGY=MostDistant"]),
    ("chimera.sam", ["ADD_MATE_CIGAR=false"]),
    ("indels.sam", []),
    ("indels.sam", ["MAX_INSERTIONS_OR_DELETIONS=2"]),
    ("indels.sam", ["MAX_INSERTIONS_OR_DELETIONS=0"]),
    ("indels.sam", ["MAX_INSERTIONS_OR_DELETIONS=-1"]),
    ("overlap.sam", []),
    ("overlap.sam", ["SORT_ORDER=queryname"]),
    ("overlap.sam", ["HARD_CLIP_OVERLAPPING_READS=true"]),
    ("overlap.sam", ["HARD_CLIP_OVERLAPPING_READS=true", "SORT_ORDER=queryname"]),
    ("overlap.sam", ["CLIP_ADAPTERS=false", "HARD_CLIP_OVERLAPPING_READS=true"]),
    ("overlap.sam", ["CLIP_OVERLAPPING_READS=false"]),
    ("trimmed.sam", ["READ1_TRIM=5", "READ2_TRIM=3"]),
    ("trimmed.sam", ["READ1_TRIM=5", "READ2_TRIM=3", "SORT_ORDER=queryname"]),
    ("dict_tags.sam", []),
    ("dict_tags.sam", ["MATCHING_DICTIONARY_TAGS=M5", "MATCHING_DICTIONARY_TAGS=LN",
                       "MATCHING_DICTIONARY_TAGS=SP"]),
    ("aligned.bam", ["PROGRAM_RECORD_ID=myal", "PROGRAM_GROUP_VERSION=1.0",
                     "PROGRAM_GROUP_COMMAND_LINE=x y", "PROGRAM_GROUP_NAME=nm"]),
    ("aligned.bam", ["ADD_PG_TAG_TO_READS=false"]),
    ("aligned.bam", ["ATTRIBUTES_TO_RETAIN=XS", "ATTRIBUTES_TO_REMOVE=AS"]),
    ("aligned.bam", ["RV=null", "RC=null"]),
    ("aligned.bam", ["RC=OQ"]),
    ("aligned.bam", ["EXPECTED_ORIENTATIONS=RF"]),
    ("aligned.bam", ["ALIGNER_PROPER_PAIR_FLAGS=true"]),
] + [
    ("contaminants.sam", ["UNMAP_CONTAMINANT_READS=true", f"MIN_UNCLIPPED_BASES={m}",
                          f"UNMAPPED_READ_STRATEGY={s}", order])
    for s in STRATEGIES for m in (32, 60) for order in ORDERS
]


@pytest.mark.parametrize("aligned,args", HAND_BUILT, ids=lambda x: str(x))
def test_hand_built(aligned, args):
    """Equal records, or both fail where Picard fails (duplicate order)."""
    fixture(aligned, args, outcome="same")


def test_sam_output():
    fixture("aligned.bam", [], "aligned.bam .sam", suffix=".sam")
    fixture("aligned.bam", ["SORT_ORDER=queryname"], "aligned.bam queryname .sam", suffix=".sam")


def tags_sorted(line):
    """A SAM line with its optional fields sorted: htsjdk's CRAM writer stores `RG` as a
    read group index, so `RG` comes back last from Picard's CRAM (decision D209)."""
    fields = line.split("\t")
    return "\t".join(fields[:11] + sorted(fields[11:]))


@pytest.mark.parametrize("order", ORDERS)
def test_cram_output(order, tmp_path):
    """CRAM output: every record equal with its tags sorted."""
    lines = {}
    for side in ("picard", "bammetrics"):
        out = tmp_path / f"{side}.cram"
        done = run(side, [f"UNMAPPED_BAM={DATA / 'ubam.bam'}",
                          f"ALIGNED_BAM={DATA / 'aligned.bam'}", f"R={REF}", f"O={out}", order])
        assert done.returncode == 0, f"{side}: {done.stderr[-800:]}"
        lines[side] = [tags_sorted(line) for line in sam_view(out, False, REF)]
    assert lines["picard"] == lines["bammetrics"]
    RESULTS.append((f"{TOOL} aligned.bam CRAM {order}", len(lines["picard"]),
                    len(lines["picard"]), "records equal, tags sorted"))


def test_separate_ends_fixture():
    compare(DATA / "ubam.bam", [DATA / "r1.aligned.bam"],
            [f"READ2_ALIGNED_BAM={DATA / 'r2.aligned.bam'}"], "r1/r2 fixture",
            input_key="READ1_ALIGNED_BAM")


def message(stderr, expect):
    """The text of the first stderr line holding `expect`, from `expect` on."""
    for line in stderr.splitlines():
        if expect in line:
            return line[line.index(expect):].rstrip()
    return None


def both_fail(tmp_path, args, expect, label):
    """Both tools fail on `args`; bammetrics leaves no file. With `expect`, the
    line of each standard error from `expect` on is the same text."""
    out = {side: tmp_path / f"{side}.bam" for side in ("picard", "bammetrics")}
    done = {side: run(side, [*args, f"O={out[side]}"]) for side in out}
    assert done["picard"].returncode != 0, done["picard"].stderr[-500:]
    assert done["bammetrics"].returncode != 0, done["bammetrics"].stderr
    assert not out["bammetrics"].exists()
    if expect is not None:
        picard = message(done["picard"].stderr, expect)
        assert picard is not None, f"Picard: {done['picard'].stderr[-1500:]}"
        assert message(done["bammetrics"].stderr, expect) == picard, done["bammetrics"].stderr
    RESULTS.append((f"{TOOL} error {label}", 0, 0,
                    "both fail" if expect is None else "both fail, same sentence"))


# (uBAM, aligned file, options, the start of Picard's sentence). `None`: Picard
# fails with `ArrayIndexOutOfBoundsException` and bammetrics names the record (R16).
ERRORS = [
    ("ubam.bam", "dict_mismatch.sam", [],
     "Cannot merge dictionaries. Found sequence entry for which tags differ"),
    ("ubam_mapped.sam", "aligned.bam", [], "UNMAPPED_BAM contains mapped reads."),
    ("ubam_xb.sam", "overlap.sam", ["HARD_CLIP_OVERLAPPING_READS=true"],
     "Record p03 already contains tags for restoring hard-clipped bases."),
    ("ubam.bam", "aligned.bam", ["MATCHING_DICTIONARY_TAGS=null", "MATCHING_DICTIONARY_TAGS=LN"],
     "Both M5 and LN must be matched when merging dictionaries."),
    ("ubam.bam", "aligned.bam", ["PROGRAM_RECORD_ID=x"],
     "PROGRAM_RECORD_ID, PROGRAM_GROUP_VERSION, and PROGRAM_GROUP_COMMAND_LINE must all"),
    ("ubam.bam", "aligned.bam", ["MIN_UNCLIPPED_BASES=-1"],
     "unclippedBasesThreshold must be non-negative"),
    ("ubam.bam", "multi_hits.sam", ["PRIMARY_ALIGNMENT_STRATEGY=EarliestFragment"],
     "getFragment called for paired read: "),
    ("ubam.bam", "trimmed.sam", ["READ1_TRIM=50", "READ2_TRIM=50"], None),
]


@pytest.mark.parametrize("ubam,aligned,args,expect", ERRORS, ids=lambda x: str(x))
def test_errors(ubam, aligned, args, expect, tmp_path):
    """Both tools fail with the same sentence; bammetrics leaves no file."""
    both_fail(tmp_path, [f"UNMAPPED_BAM={DATA / ubam}", f"ALIGNED_BAM={DATA / aligned}",
                         f"R={REF}", *args], expect, f"{ubam} {aligned} {' '.join(args)}")


# The aligned-file options of spec-walk section 2: the two parser mutexes, one
# end's file without the other's, and no aligned file at all.
OPTION_ERRORS = [
    (["ALIGNED_BAM=aligned.bam", "READ1_ALIGNED_BAM=r1.aligned.bam",
      "READ2_ALIGNED_BAM=r2.aligned.bam"],
     "Option 'ALIGNED_BAM' cannot be used in conjunction with option(s)"),
    (["ALIGNED_BAM=aligned.bam", "JUMP_SIZE=3000", "EXPECTED_ORIENTATIONS=FR"],
     "Option 'JUMP_SIZE' cannot be used in conjunction with option(s)"),
    (["READ1_ALIGNED_BAM=r1.aligned.bam"],
     "READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must both be supplied"),
    (["READ2_ALIGNED_BAM=r2.aligned.bam"],
     "READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must both be supplied"),
    ([], "Either ALIGNED_BAM or the combination of READ1_ALIGNED_BAM and READ2_ALIGNED_BAM"),
]


@pytest.mark.parametrize("args,expect", OPTION_ERRORS, ids=lambda x: str(x))
def test_option_errors(args, expect, tmp_path):
    files = []
    for arg in args:
        key, value = arg.split("=", 1)
        files.append(f"{key}={DATA / value}" if value.endswith(".bam") else arg)
    both_fail(tmp_path, [f"UNMAPPED_BAM={DATA / 'ubam.bam'}", f"R={REF}", *files], expect,
              " ".join(args) or "no aligned file")


def edited(tmp_path, name, source, edit):
    """`source` of `DATA` as SAM text, its record lines passed through `edit`."""
    header = sam_view(DATA / source, header=True)
    records = [line.split("\t") for line in sam_view(DATA / source)]
    path = tmp_path / name
    path.write_text("".join(f"{line}\n" for line in header)
                    + "".join("\t".join(fields) + "\n" for fields in edit(records)),
                    encoding="latin-1")
    return path


def on_p01(index, column, value):
    """An edit that sets `column` of the `index`th record named p01 to `value`."""
    def edit(records):
        p01 = [fields for fields in records if fields[0] == "p01"]
        p01[index][column] = value
        return records
    return edit


# The four checks of a uBAM pair, each on the pair p01.
UBAM_PAIR_ERRORS = [
    (on_p01(1, 0, "p01a"), "Second read from pair not found in unmapped bam: "),
    (on_p01(0, 1, "141"), "First record in unmapped bam is not first of pair: "),
    (on_p01(1, 1, "4"), "Second record in unmapped bam is not marked as paired: "),
    (on_p01(1, 1, "77"), "Second record in unmapped bam is not second of pair: "),
]


@pytest.mark.parametrize("edit,expect", UBAM_PAIR_ERRORS, ids=lambda x: str(x))
def test_ubam_pair_errors(edit, expect, tmp_path):
    ubam = edited(tmp_path, "ubam.sam", "ubam.bam", edit)
    both_fail(tmp_path, [f"UNMAPPED_BAM={ubam}", f"ALIGNED_BAM={DATA / 'aligned.bam'}",
                         f"R={REF}"], expect, expect.rstrip(": "))


def mixed_paired(records):
    """p01 gains a secondary hit without the paired flag."""
    first = next(i for i, fields in enumerate(records) if fields[0] == "p01")
    extra = records[first][:]
    extra[1:9] = ["256", "m1", "1501", "0", "100M", "*", "0", "0"]
    extra[11:] = []
    records.insert(first + 2, extra)
    return records


def trailing(records):
    """Two names after the last uBAM read."""
    template = next(fields for fields in records if fields[0] == "f01")
    for name, start in (("z01", "8001"), ("z02", "9001")):
        records.append([name, "0", "m1", start, "60", "100M", "*", "0", "0",
                        template[9], template[10]])
    return records


ALIGNED_ERRORS = [
    (mixed_paired, "Got a mix of paired and unpaired alignments for read "),
    (trailing, "Reads remaining on alignment iterator: "),
]


@pytest.mark.parametrize("edit,expect", ALIGNED_ERRORS, ids=lambda x: str(x))
def test_aligned_group_errors(edit, expect, tmp_path):
    aligned = edited(tmp_path, "aligned.sam", "aligned.bam", edit)
    both_fail(tmp_path, [f"UNMAPPED_BAM={DATA / 'ubam.bam'}", f"ALIGNED_BAM={aligned}",
                         f"R={REF}"], expect, expect.rstrip(": "))


def test_missing_dict_fails(tmp_path):
    ref = tmp_path / "ref.fa"
    ref.write_bytes(REF.read_bytes())
    (tmp_path / "ref.fa.fai").write_bytes((DATA / "ref.fa.fai").read_bytes())
    args = [f"UNMAPPED_BAM={DATA / 'ubam.bam'}", f"ALIGNED_BAM={DATA / 'aligned.bam'}",
            f"R={ref}"]
    picard = run("picard", [*args, f"O={tmp_path / 'p.bam'}"])
    ours = run("bammetrics", [*args, f"O={tmp_path / 'b.bam'}"])
    assert picard.returncode != 0 and ours.returncode != 0
    assert "Could not find dictionary next to reference file" in picard.stderr
    assert "Could not find dictionary next to reference file" in ours.stderr
    assert not (tmp_path / "b.bam").exists()


def test_values_are_distinct():
    """Three distinct values of flag, CIGAR, MAPQ, TLEN and NM over the equal runs."""
    if not SEEN["flag"]:
        pytest.skip("no run in this session")
    for column, values in SEEN.items():
        assert len(values) >= 3, f"{column}: {sorted(values)[:10]}"
