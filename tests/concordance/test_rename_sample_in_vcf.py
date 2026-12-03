"""RenameSampleInVcf against Picard 3.5.0.

Truth: compare_vcf's rule with the header rule of vcf_headers.json on every one-sample VCF of
variant_vcfs.py, the one-sample shards of calls3 cut by contig (vcf_shards.py), plain and
gzip input, plain and .vcf.gz output. The inventory's two rewrites (the repaired FT line and
the #CHROM sample) are the whole header difference. Names with a space, a tab, a carriage
return and a non-ASCII letter, OLD_SAMPLE_NAME, an input with no sample (GT ./.), a header
with no ##contig line (a .tbi of the record contigs, length 0), a bad genotype that passes,
a VCFv4.3 input written as 4.2. Error parity: both fail and bammetrics leaves no file.
Bammetrics alone: an output that is the input, a failed run, the chain.
"""
import shutil

import pytest

from compare import compare_idx, vcf_lines
from conftest import RESULTS
from test_vcf_writer import contigs_of, tabix_regions
from vcf_shards import build_shards
from vcf_tool_cases import (BAD_OUTPUT_SUFFIXES, BGZF_OUTPUT_SUFFIXES, INPUTS, bammetrics,
                            compare_files, corpus, files_in, ours, picard, review_inputs)

NEW = "NEW_SAMPLE_NAME=RENAMED"


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return corpus(tmp_path_factory.mktemp("rename"))


@pytest.fixture(scope="module")
def shards(tmp_path_factory):
    out = tmp_path_factory.mktemp("rename_shards")
    build_shards(out)
    return out


@pytest.fixture(scope="module")
def review(tmp_path_factory):
    return review_inputs(tmp_path_factory.mktemp("rename_review"))


def run(src, tmp, suffix, *args, name=None):
    src = src if name is None else src / name
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp / f"{side}{suffix}"
        sides[side] = (tool("RenameSampleInVcf", f"I={src}", f"O={out}", *args), out)
    return sides


def assert_equal(sides, label, tbi=True):
    """Equal files when Picard succeeds; else both fail and bammetrics leaves no file."""
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not"
        assert not oout.exists(), f"{label}: bammetrics left {oout.name}"
        return 0
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    problems = compare_files([(pout, oout)])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    picard_files = sorted(n[len("picard"):] for n in files_in(pout.parent) if n.startswith("picard"))
    our_files = sorted(n[len("ours"):] for n in files_in(pout.parent) if n.startswith("ours"))
    assert picard_files == our_files, f"{label}: {picard_files} / {our_files}"
    tbi_file = pout.with_name(pout.name + ".tbi")
    if tbi and str(oout).endswith(".gz") and shutil.which("tabix") and tbi_file.exists():
        contigs = contigs_of(vcf_lines(oout)) or sorted(
            {(l.split("\t")[0], 5000) for l in vcf_lines(oout) if not l.startswith("#")})
        assert tabix_regions(pout, contigs) == tabix_regions(oout, contigs), label
    idx = pout.with_name(pout.name + ".idx")
    if idx.exists():
        assert not compare_idx(idx, oout.with_name(oout.name + ".idx")), label
    return len(vcf_lines(oout))


def record(label, lines, what="every line equal"):
    RESULTS.append((f"RenameSampleInVcf {label}", lines, lines, what if lines else "both fail"))


@pytest.mark.parametrize("name", INPUTS)
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_corpus(data, tmp_path, name, suffix):
    """One-sample files rename; the two-sample and the no-sample files agree with Picard."""
    record(f"{name} -> {suffix}", assert_equal(run(data, tmp_path, suffix, NEW, name=name),
                                               f"{name}{suffix}"))


SHARDS = [f"calls3_S1.{c}.vcf{ext}" for c in ("c1", "c2", "c3") for ext in ("", ".gz")] + \
         [f"{c}.vcf" for c in ("c1", "c3")]


@pytest.mark.parametrize("name", SHARDS)
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_shards(shards, tmp_path, name, suffix):
    args = [NEW, "CREATE_INDEX=true"] if suffix == ".vcf.gz" else [NEW]
    record(f"shard {name} -> {suffix}", assert_equal(run(shards, tmp_path, suffix, *args, name=name),
                                                      f"{name}{suffix}"))


@pytest.mark.parametrize("new", ["RENAMED", "a b", "a\tb", "a\rb", "U", "é", "a\nb", "null"])
def test_names(data, tmp_path, new):
    lines = assert_equal(run(data, tmp_path, ".vcf", f"NEW_SAMPLE_NAME={new}", name="truth.vcf"),
                         repr(new))
    record(f"NEW_SAMPLE_NAME={new!r}", lines)


@pytest.mark.parametrize("args", [
    ["OLD_SAMPLE_NAME=T"], ["OLD_SAMPLE_NAME=WRONG"], ["COMPRESSION_LEVEL=1"],
    ["CREATE_MD5_FILE=true"], ["CREATE_INDEX=true"], ["CREATE_INDEX=false"],
    ["VALIDATION_STRINGENCY=SILENT"], ["VALIDATION_STRINGENCY=LENIENT"],
    ["MAX_RECORDS_IN_RAM=5"], ["VERBOSITY=ERROR"],
], ids=lambda a: a[0])
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_options(data, tmp_path, args, suffix):
    sides = run(data, tmp_path, suffix, NEW, *args, name="truth.vcf")
    lines = assert_equal(sides, " ".join(args))
    if "CREATE_MD5_FILE=true" in args:
        assert not list(tmp_path.glob("*.md5")), "Picard's VCF writers write no .md5"
    record(" ".join(args) + suffix, lines)


def test_default_index_is_off(data, tmp_path):
    sides = run(data, tmp_path, ".vcf.gz", NEW, name="truth.vcf")
    assert_equal(sides, "default")
    assert files_in(tmp_path) == ["ours.vcf.gz", "picard.vcf.gz"]
    sides = run(data, tmp_path, ".vcf", NEW, "CREATE_INDEX=true", name="truth.vcf")
    assert_equal(sides, "plain index")
    assert (tmp_path / "ours.vcf.idx").exists()
    record("default index off", 1, "no index beside either output")


def test_plain_output_is_picards_bytes(data, tmp_path):
    sides = run(data, tmp_path, ".vcf", NEW, name="truth.vcf")
    assert_equal(sides, "bytes")
    assert sides["picard"][1].read_bytes() == sides["ours"][1].read_bytes()
    record("plain bytes", 1, "file equal")


ZERO_HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=c1,length=1000>\n{fmt}"
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
GT_LINE = '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
ONE_HEADER = ("##fileformat=VCFv4.2\n{contig}"
              '##INFO=<ID=DP,Number=1,Type=Integer,Description="d">\n'
              '##FILTER=<ID=q10,Description="low">\n' + GT_LINE +
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tU\n")
CONTIG = "##contig=<ID=c1,length=1000>\n##contig=<ID=c2,length=1000>\n"
ONE = ["c1\t10\t.\tA\tC\t30\tPASS\tDP=3\tGT\t0/1", "c1\t20\t.\tAT\tA\t30\tPASS\tDP=3\tGT\t0/1"]
ZERO = ["c1\t20\t.\tA\tG\t50\tPASS\t.", "c1\t30\t.\tC\tT\t50\tPASS\t."]


def hand(tmp_path, name, header, records):
    path = tmp_path / name
    path.write_text(header + "".join(r + "\n" for r in records), encoding="utf-8")
    return path


HAND = {
    "zero_fmt": (ZERO_HEADER.format(fmt=GT_LINE), ZERO, []),
    "zero_nofmt": (ZERO_HEADER.format(fmt=""), ZERO, []),
    "zero_nofmt_lenient": (ZERO_HEADER.format(fmt=""), ZERO, ["VALIDATION_STRINGENCY=LENIENT"]),
    "zero_old": (ZERO_HEADER.format(fmt=GT_LINE), ZERO, ["OLD_SAMPLE_NAME=U"]),
    "zero_empty": (ZERO_HEADER.format(fmt=GT_LINE), [], []),
    "one_empty": (ONE_HEADER.format(contig=CONTIG), [], []),
    "bad_genotype": (ONE_HEADER.format(contig=CONTIG), ["c1\t10\t.\tA\tC\t30\tPASS\tDP=3\tGT\t0/7"], []),
    "mixed_case": (ONE_HEADER.format(contig=CONTIG),
                   ["c1\t10\t.\ta\tc\t30\tq10;PASS\tDP=3\tGT\t0/1"], []),
    "mixed8": (ONE_HEADER.format(contig=CONTIG), ONE + ["c1\t30\t.\tA\tC\t30\tPASS\tDP=3"], []),
    "undeclared_filter": (ONE_HEADER.format(contig=CONTIG),
                          ["c1\t10\t.\tA\tC\t30\tnope\tDP=3\tGT\t0/1"], []),
    "undeclared_filter_silent": (ONE_HEADER.format(contig=CONTIG),
                                 ["c1\t10\t.\tA\tC\t30\tnope\tDP=3\tGT\t0/1"],
                                 ["VALIDATION_STRINGENCY=SILENT"]),
    "unsorted": (ONE_HEADER.format(contig=CONTIG), [ONE[1], ONE[0]], []),
    "nocontig": (ONE_HEADER.format(contig=""), ONE, []),
}


@pytest.mark.parametrize("case", sorted(HAND))
@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz"])
@pytest.mark.parametrize("index", ["", "CREATE_INDEX=true"])
def test_hand_written(tmp_path, case, suffix, index):
    header, records, args = HAND[case]
    src = hand(tmp_path, f"{case}.vcf", header, records)
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp_path / f"{side}{suffix}"
        sides[side] = (tool("RenameSampleInVcf", f"I={src}", f"O={out}", NEW,
                            *args, *([index] if index else [])), out)
    lines = assert_equal(sides, f"{case}{suffix} {index}")
    record(f"{case} {suffix} {index}", lines)


def test_no_contig_tbi_lists_record_contigs(tmp_path):
    header, records, _ = HAND["nocontig"]
    src = hand(tmp_path, "nocontig.vcf", header, records + ["c2\t5\t.\tA\tC\t30\tPASS\tDP=3\tGT\t0/1"])
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp_path / f"{side}.vcf.gz"
        sides[side] = (tool("RenameSampleInVcf", f"I={src}", f"O={out}", NEW, "CREATE_INDEX=true"), out)
    assert sides["picard"][0].returncode == 0, sides["picard"][0].stderr[-800:]
    assert_equal(sides, "nocontig tbi")
    assert (tmp_path / "ours.vcf.gz.tbi").exists() and (tmp_path / "picard.vcf.gz.tbi").exists()
    record("no ##contig .tbi", 1, "every tabix query equal")


@pytest.mark.parametrize("name", ["v43.vcf", "v42.vcf", "undeclared_info.vcf", "extra_columns.vcf",
                                  "nonascii1.vcf", "nonascii3.vcf"])
def test_review_inputs(review, tmp_path, name):
    for args in ([], ["VALIDATION_STRINGENCY=LENIENT"]):
        case = tmp_path / ("len" if args else "strict")
        case.mkdir()
        record(f"review {name} {args}", assert_equal(run(review, case, ".vcf", NEW, *args, name=name),
                                                      f"{name} {args}"))


def test_v43_is_written_as_v42(review, tmp_path):
    sides = run(review, tmp_path, ".vcf", NEW, name="v43.vcf")
    assert sides["picard"][0].returncode == 0, sides["picard"][0].stderr[-800:]
    assert vcf_lines(sides["ours"][1])[0] == "##fileformat=VCFv4.2"
    assert assert_equal(sides, "v43")
    record("VCFv4.3 input", 1)


@pytest.mark.parametrize("case", ["missing_input", "no_new_name", "output_directory",
                                  "bad_compression", "two_samples", "bad_output_name"])
def test_error_parity(data, tmp_path, case):
    src, args, out = data / "truth.vcf", [NEW], tmp_path / "o.vcf"
    if case == "missing_input":
        src = data / "missing.vcf"
    elif case == "no_new_name":
        args = []
    elif case == "output_directory":
        out = tmp_path / "absent" / "o.vcf"
    elif case == "bad_compression":
        args.append("COMPRESSION_LEVEL=x")
    elif case == "two_samples":
        src = data / "calls3.vcf"
    elif case == "bad_output_name":
        out = tmp_path / "o.txt"
    results = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        target = out.with_name(f"{side}_{out.name}") if case != "output_directory" else out
        results[side] = tool("RenameSampleInVcf", f"I={src}", f"O={target}", *args)
    assert results["picard"].returncode != 0, f"{case}: Picard succeeded"
    assert results["ours"].returncode != 0, f"{case}: bammetrics succeeded"
    assert not list(tmp_path.glob("ours_*")), case
    record(f"error {case}", 1, "both fail")


@pytest.mark.parametrize("suffix", BAD_OUTPUT_SUFFIXES + BGZF_OUTPUT_SUFFIXES)
def test_output_names(data, tmp_path, suffix):
    sides = run(data, tmp_path, suffix, NEW, name="truth.vcf")
    assert (sides["picard"][0].returncode == 0) == (suffix in BGZF_OUTPUT_SUFFIXES)
    record(f"O=x{suffix}", assert_equal(sides, suffix, tbi=False))


def test_an_output_that_is_the_input_is_refused(data, tmp_path):
    src = tmp_path / "in.vcf"
    shutil.copy(data / "truth.vcf", src)
    before = src.read_bytes()
    done = ours("RenameSampleInVcf", f"I={src}", f"O={src}", NEW)
    assert done.returncode != 0
    assert src.read_bytes() == before
    record("input equals output refused", 1, "input unchanged")


def test_a_failed_run_keeps_an_earlier_output(data, tmp_path):
    out = tmp_path / "o.vcf"
    out.write_text("earlier\n")
    done = ours("RenameSampleInVcf", f"I={data / 'truth.vcf'}", f"O={out}", NEW,
                "OLD_SAMPLE_NAME=WRONG")
    assert done.returncode != 0 and out.read_text() == "earlier\n"
    assert files_in(tmp_path) == ["o.vcf"]
    record("failed run keeps output", 1, "earlier output whole")


def test_bcf_is_refused(data, tmp_path):
    bcf = tmp_path / "x.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    done = ours("RenameSampleInVcf", f"I={bcf}", f"O={tmp_path / 'o.vcf'}", NEW)
    assert done.returncode != 0 and not (tmp_path / "o.vcf").exists()
    record("BCF refused", 1, "refused until W20")


@pytest.mark.parametrize("name", ["truth.vcf", "truth.vcf.gz"])
@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz"])
def test_chain_equals_the_tool(data, tmp_path, name, suffix):
    """chain X rename-sample-in-vcf -o r writes Picard's file."""
    chained = bammetrics("chain", str(data / name), "-q", "rename-sample-in-vcf",
                         "--new-sample-name", "RENAMED", "-o", str(tmp_path / f"r{suffix}"))
    p = picard("RenameSampleInVcf", f"I={data / name}", f"O={tmp_path / f'p{suffix}'}", NEW)
    assert chained.returncode == 0 and p.returncode == 0, (chained.stderr, p.stderr[-800:])
    problems = compare_files([(tmp_path / f"p{suffix}", tmp_path / f"r{suffix}")])
    assert not problems, problems
    record(f"chain {name} {suffix}", 2, "chained equals Picard")


def test_chain_after_sites_only_fills_a_no_call(data, tmp_path):
    """make-sites-only-vcf then rename: zero samples at the end of the first, GT ./. after."""
    chained = bammetrics("chain", str(data / "truth.vcf"), "-q", "make-sites-only-vcf",
                         "rename-sample-in-vcf", "--new-sample-name", "RENAMED",
                         "-o", str(tmp_path / "r.vcf"))
    assert chained.returncode == 0, chained.stderr
    sites = tmp_path / "sites.vcf"
    assert picard("MakeSitesOnlyVcf", f"I={data / 'truth.vcf'}", f"O={sites}",
                  "CREATE_INDEX=false").returncode == 0
    both = picard("RenameSampleInVcf", f"I={sites}", f"O={tmp_path / 'p.vcf'}", NEW)
    assert both.returncode == 0, both.stderr[-800:]
    assert not compare_files([(tmp_path / "p.vcf", tmp_path / "r.vcf")])
    record("chain sites-only then rename", 1, "chained equals Picard")
