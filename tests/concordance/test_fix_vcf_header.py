"""FixVcfHeader against Picard 3.5.0.

Truth: compare_vcf's rule with the header rule of vcf_headers.json (vcf_tool_cases.py)
on the inventory case (I=calls3.vcf.gz H=calls3.vcf), replace mode with headers that add,
change and reorder lines and samples (ENFORCE_SAME_SAMPLES true and false, sorted and
unsorted input samples, a .vcf.gz HEADER), rebuild mode on calls3 with header lines
removed, on hand-written corner records and on the calls3 shards of vcf_shards.py,
CHECK_FIRST_N_RECORDS, a header without ##contig lines, and the writer options. Every
.tbi answers every tabix query as Picard's does; every plain output's .idx equals
Picard's with its URI, size and time masked. Error parity: both fail and bammetrics
leaves no file. Bammetrics alone refuses an output that names an input and keeps an
earlier output on a failure. The chain's transform writes what the tool writes.
"""
import shutil
import subprocess

import pytest

from compare import compare_idx, vcf_lines
from conftest import RESULTS
from test_vcf_writer import contigs_of, tabix_regions
from vcf_shards import build_shards
from vcf_tool_cases import bammetrics, compare_files, corpus, ours, picard

TOOL = "FixVcfHeader"

# Records whose keys a rebuild adds: END, PS, a PQ of dots only, DP twice, an empty INFO
# entry, an empty value, f1;f2;f1, a bare FLG, a cut FORMAT list, a GL turned into PL.
CORNER_HEADER = (
    "##fileformat=VCFv4.{version}\n##contig=<ID=c1,length=5000>\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
)
CORNER_RECORDS = [
    "c1\t100\t.\tA\tC\t30\tf1;f2;f1\tDP=10;NEWK=3;FLG\tGT:GQ:PS:PQ\t0/1:20:7:.\t1/1:30",
    "c1\t200\t.\tA\tG\t.\tPASS\tA=0;;B=\tGT:GQ\t./.:.\t0/0:5",
    "c1\t300\t.\tA\t<DEL>\t40\t.\tEND=350;DP=3;DP=4\tGT:GL:XX\t0/1:-1,-0.5,-3:.\t0/0",
    "c1\t400\t.\tAT\tA\t40\tq9\t.\tGT:AD:ZZ\t0/1:3,4:x\t1/1:0,5",
]


def corner(path, version=2, samples=("S2", "S1")):
    path.write_text(CORNER_HEADER.format(version=version, samples="\t".join(samples))
                    + "".join(r + "\n" for r in CORNER_RECORDS))
    return path


def swap_samples(text, order):
    """`text` with its sample columns put in `order` (indexes of the current columns)."""
    out = []
    for line in text.splitlines():
        if line.startswith("##"):
            out.append(line)
            continue
        fields = line.split("\t")
        out.append("\t".join(fields[:9] + [fields[9 + i] for i in order]))
    return "\n".join(out) + "\n"


def without(text, *prefixes):
    return "".join(line + "\n" for line in text.splitlines() if not line.startswith(prefixes))


def header_only(text):
    return "".join(line + "\n" for line in text.splitlines() if line.startswith("#"))


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    out = corpus(tmp_path_factory.mktemp("fix_vcf_header"))
    calls = (out / "calls3.vcf").read_text()
    head = header_only(calls)
    extra = head.replace(
        "#CHROM",
        '##INFO=<ID=NEW,Number=1,Type=Integer,Description="Added">\n'
        '##FILTER=<ID=newf,Description="Added filter">\n'
        '##FORMAT=<ID=NF,Number=1,Type=Float,Description="Added format">\n'
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">\n'
        "##zextra=1\n#CHROM", 1).replace('Description="Depth"', 'Description="Read depth"')
    (out / "h_extra.vcf").write_text(extra)
    with open(out / "h_extra.vcf.gz", "wb") as compressed:
        subprocess.run(["bgzip", "-c", str(out / "h_extra.vcf")], stdout=compressed,
                       check=True)
    (out / "h_reordered.vcf").write_text(swap_samples(head, [2, 0, 1]))
    (out / "unsorted.vcf").write_text(swap_samples(calls, [1, 0, 2]))
    (out / "h_more.vcf").write_text(head.replace("\tS3\n", "\tS3\tS4\n"))
    (out / "h_other.vcf").write_text(head.replace("\tS2\t", "\tS9\t"))
    (out / "h43.vcf").write_text(head.replace("VCFv4.2", "VCFv4.3"))
    (out / "h_nocontigs.vcf").write_text(without(head, "##contig"))
    (out / "h_short_dict.vcf").write_text(without(head, "##contig=<ID=c2"))
    (out / "no_meta.vcf").write_text(without(calls, "##INFO", "##FORMAT", "##FILTER"))
    (out / "no_format.vcf").write_text(without(calls, "##FORMAT"))
    (out / "no_meta_nocontigs.vcf").write_text(
        without(calls, "##INFO", "##FORMAT", "##FILTER", "##contig"))
    corner(out / "corner.vcf")
    corner(out / "corner_sorted.vcf", samples=("S1", "S2"))
    corner(out / "corner43.vcf", version=3)
    return out


def run(data, tmp, inputs, suffix, *args):
    """Both faces of FixVcfHeader on `inputs` (I= and H= names under `data`)."""
    sides = {}
    named = []
    for key, name in inputs:
        named.append(f"{key}={data / name}")
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp / f"{side}{suffix}"
        sides[side] = (tool(TOOL, *named, f"O={out}", *args), out)
    return sides


def assert_equal(sides, label):
    """Both fail (bammetrics leaving no file) or both write the same VCF and index."""
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-600:]}"
        assert not oout.exists(), f"{label}: bammetrics left {oout.name}"
        return 0
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    problems = compare_files([(pout, oout)])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    if str(oout).endswith(".gz"):
        assert pout.with_name(pout.name + ".tbi").exists(), label
        assert oout.with_name(oout.name + ".tbi").exists(), label
        if shutil.which("tabix"):
            contigs = contigs_of(vcf_lines(oout))
            assert tabix_regions(pout, contigs) == tabix_regions(oout, contigs), label
    else:
        # A rebuilt header's index names its contigs in Picard's HashSet order.
        problems = compare_idx(f"{pout}.idx", f"{oout}.idx")
        assert not problems, f"{label}: {problems}"
    assert not list(oout.parent.glob("*.md5")), f"{label}: no .md5"
    return len(vcf_lines(oout))


def record(label, lines):
    RESULTS.append((f"{TOOL} {label}", lines, lines,
                    "every line equal" if lines else "both fail"))


REPLACE = [
    # The inventory case of vcf_headers.json.
    ("inventory", [("I", "calls3.vcf.gz"), ("H", "calls3.vcf")], []),
    ("extra", [("I", "calls3.vcf.gz"), ("H", "h_extra.vcf")], []),
    ("gzip_header", [("I", "calls3.vcf"), ("H", "h_extra.vcf.gz")], []),
    # Sorted input names: the text goes under H's columns unread (Picard's bug).
    ("reordered", [("I", "calls3.vcf"), ("H", "h_reordered.vcf")], []),
    # Unsorted input names: the decoded genotypes follow H's names.
    ("unsorted_sorted_header", [("I", "unsorted.vcf"), ("H", "calls3.vcf")], []),
    ("unsorted_reordered_header", [("I", "unsorted.vcf"), ("H", "h_reordered.vcf")], []),
    ("truth_not_enforced", [("I", "calls3.vcf.gz"), ("H", "truth.vcf")],
     ["ENFORCE_SAME_SAMPLES=false"]),
    ("more_not_enforced", [("I", "unsorted.vcf"), ("H", "h_more.vcf")],
     ["ENFORCE_SAME_SAMPLES=false"]),
    ("v43_not_enforced", [("I", "calls3.vcf"), ("H", "h43.vcf")],
     ["ENFORCE_SAME_SAMPLES=false"]),
    ("nocontigs_gz", [("I", "calls3.vcf"), ("H", "h_nocontigs.vcf")], []),
]


@pytest.mark.parametrize("case", REPLACE, ids=lambda c: c[0])
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_replace(data, tmp_path, case, suffix):
    label, inputs, args = case
    if label == "nocontigs_gz" and suffix == ".vcf":
        pytest.skip("test_error_parity holds the plain output without ##contig lines")
    lines = assert_equal(run(data, tmp_path, inputs, suffix, *args), f"{label}{suffix}")
    assert lines, f"{label}: Picard failed"
    record(f"replace {label} -> {suffix}", lines)


REBUILD = [
    ("calls3", "calls3.vcf", []),
    ("calls3_gz", "calls3.vcf.gz", []),
    ("no_meta", "no_meta.vcf", []),
    ("no_format", "no_format.vcf", []),
    ("unsorted", "unsorted.vcf", []),
    ("first_0", "no_meta.vcf", ["CHECK_FIRST_N_RECORDS=0"]),
    ("first_1000", "no_meta.vcf", ["N=1000"]),
    ("corner", "corner.vcf", []),
    ("corner_sorted", "corner_sorted.vcf", []),
    ("corner_v43", "corner43.vcf", []),
    ("types", "types.vcf", []),
    ("gvcf", "gvcf.vcf.gz", []),
    ("sites_only", "sites_only.vcf.gz", []),
]


@pytest.mark.parametrize("case", REBUILD, ids=lambda c: c[0])
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_rebuild(data, tmp_path, case, suffix):
    label, name, args = case
    lines = assert_equal(run(data, tmp_path, [("I", name)], suffix, *args), f"{label}{suffix}")
    assert lines, f"{label}: Picard failed"
    record(f"rebuild {label} -> {suffix}", lines)


@pytest.fixture(scope="module")
def shards(tmp_path_factory):
    return build_shards(tmp_path_factory.mktemp("fix_vcf_header_shards"))


@pytest.mark.parametrize("name", ["c1.vcf", "c2.vcf.gz", "c3.vcf", "calls3_S1.c1.vcf.gz",
                                  "calls3_S1.c2.vcf", "big.c1.vcf.gz"])
def test_shards(shards, tmp_path, name):
    source = shards[name]
    lines = assert_equal(run(source.parent, tmp_path, [("I", source.name)], ".vcf.gz"), name)
    record(f"shard {name}", lines)


@pytest.mark.parametrize("args", [
    ["CREATE_INDEX=false"], ["CREATE_MD5_FILE=true"], ["COMPRESSION_LEVEL=0"],
    ["VALIDATION_STRINGENCY=SILENT"], ["MAX_RECORDS_IN_RAM=5"],
], ids=lambda a: a[0])
def test_options(data, tmp_path, args):
    """CREATE_INDEX=false still writes the .tbi; no .md5; the level changes the bytes."""
    lines = assert_equal(run(data, tmp_path, [("I", "calls3.vcf.gz"), ("H", "h_extra.vcf")],
                             ".vcf.gz", *args), " ".join(args))
    assert (tmp_path / "ours.vcf.gz.tbi").exists()
    record(" ".join(args), lines)


@pytest.mark.parametrize("case", [
    "sample_count", "sample_name", "v43_enforced", "n_with_header", "txt_output",
    "missing_input", "missing_header", "missing_key_silent", "first_1",
    "contig_outside_dictionary", "plain_without_contigs", "plain_without_contigs_rebuild",
])
def test_error_parity(data, tmp_path, case):
    suffix, args = ".vcf.gz", []
    inputs = {
        "sample_count": [("I", "calls3.vcf"), ("H", "truth.vcf")],
        "sample_name": [("I", "calls3.vcf"), ("H", "h_other.vcf")],
        "v43_enforced": [("I", "calls3.vcf"), ("H", "h43.vcf")],
        "n_with_header": [("I", "calls3.vcf"), ("H", "calls3.vcf")],
        "txt_output": [("I", "calls3.vcf")],
        "missing_input": [("I", "missing.vcf")],
        "missing_header": [("I", "calls3.vcf"), ("H", "missing.vcf")],
        "missing_key_silent": [("I", "corner.vcf"), ("H", "calls3.vcf")],
        "first_1": [("I", "corner.vcf")],
        "contig_outside_dictionary": [("I", "calls3.vcf"), ("H", "h_short_dict.vcf")],
        "plain_without_contigs": [("I", "calls3.vcf"), ("H", "h_nocontigs.vcf")],
        "plain_without_contigs_rebuild": [("I", "no_meta_nocontigs.vcf")],
    }[case]
    if case == "n_with_header":
        args = ["CHECK_FIRST_N_RECORDS=5"]
    elif case == "txt_output":
        suffix = ".txt"
    elif case == "missing_key_silent":
        args = ["VALIDATION_STRINGENCY=SILENT", "ENFORCE_SAME_SAMPLES=false"]
    elif case == "first_1":
        args = ["N=1"]
    elif case.startswith("plain"):
        suffix = ".vcf"
    sides = run(data, tmp_path, inputs, suffix, *args)
    assert sides["picard"][0].returncode != 0, f"{case}: Picard succeeded"
    assert assert_equal(sides, case) == 0
    record(f"error {case}", 0)


def test_rebuild_without_contigs_gz_lists_the_record_contigs(data, tmp_path):
    """No ##contig line: the .tbi holds the record contigs, length 0, as Picard's."""
    lines = assert_equal(run(data, tmp_path, [("I", "no_meta_nocontigs.vcf")], ".vcf.gz"),
                         "nocontigs gz")
    assert (tmp_path / "picard.vcf.gz.tbi").read_bytes() != b""
    record("rebuild without contigs -> .vcf.gz", lines)


def test_input_as_output_and_a_failed_run_keep_the_files(data, tmp_path):
    """Bammetrics alone: an output naming INPUT or HEADER is refused before a byte, and a
    failure keeps an earlier OUTPUT (Picard truncates both)."""
    source = tmp_path / "in.vcf"
    shutil.copy(data / "calls3.vcf", source)
    before = source.read_bytes()
    for args in ([f"I={source}", f"O={source}"],
                 [f"I={data / 'calls3.vcf.gz'}", f"H={source}", f"O={source}"]):
        result = ours(TOOL, *args)
        assert result.returncode != 0 and "is an input" in result.stderr, result.stderr
        assert source.read_bytes() == before
    out = tmp_path / "out.vcf.gz"
    out.write_bytes(b"earlier")
    result = ours(TOOL, f"I={data / 'corner.vcf'}", f"H={data / 'calls3.vcf'}",
                  "ENFORCE_SAME_SAMPLES=false", f"O={out}")
    assert result.returncode == 1, result.stderr
    assert out.read_bytes() == b"earlier"
    assert not (tmp_path / "out.vcf.gz.tbi").exists()
    bcf = tmp_path / "in.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    result = ours(TOOL, f"I={bcf}", f"O={tmp_path / 'b.vcf.gz'}")
    assert result.returncode != 0 and "BCF2Codec can only process BCF2 files with minor version = 1" in result.stderr, result.stderr
    record("bammetrics-only refusals", 0)


@pytest.mark.parametrize("case", [
    ("calls3.vcf.gz", "h_extra.vcf", []),
    ("unsorted.vcf", "h_reordered.vcf", []),
    ("calls3.vcf", "truth.vcf", ["--enforce-same-samples", "false"]),
], ids=lambda c: f"{c[0]}-{c[1]}")
def test_chain_equals_the_tool(data, tmp_path, case):
    """chain X fix-vcf-header --header H -o r.vcf.gz writes Picard's file."""
    name, head, extra = case
    chained = bammetrics("chain", str(data / name), "-q", "fix-vcf-header", "--header",
                         str(data / head), *extra, "-o", str(tmp_path / "r.vcf.gz"))
    picard_args = [f"I={data / name}", f"H={data / head}", f"O={tmp_path / 'p.vcf.gz'}"]
    picard_args += ["ENFORCE_SAME_SAMPLES=false"] if extra else []
    p = picard(TOOL, *picard_args)
    assert chained.returncode == 0 and p.returncode == 0, (chained.stderr, p.stderr[-800:])
    problems = compare_files([(tmp_path / "p.vcf.gz", tmp_path / "r.vcf.gz")])
    assert not problems, problems
    if shutil.which("tabix"):
        contigs = contigs_of(vcf_lines(tmp_path / "r.vcf.gz"))
        assert tabix_regions(tmp_path / "p.vcf.gz", contigs) == tabix_regions(
            tmp_path / "r.vcf.gz", contigs)
    record(f"chain {name} {head}", len(vcf_lines(tmp_path / "r.vcf.gz")))
