"""CombineGenotypingArrayVcfs against Picard 3.5.0 (tier B).

Inputs: combine_arrays_inputs.py (array_vcfs.py site lists cut by sample, and hand-written
VCFs for the merge checks and header merges) and the inventory pair of
vcf_header_inventory.py.

- Equal: compare_vcf's rule with the header rule of vcf_headers.json on every output (a
  .vcf.gz inflated). A plain output's .idx equals Picard's with its URI, size and time
  masked; a .vcf.gz output's .tbi answers every tabix query as Picard's does. Picard
  writes the index whatever CREATE_INDEX says, and so does bammetrics.
- Fail: both tools fail, and bammetrics leaves no output and no index (Picard leaves a
  partial file).
- Header lines that differ between inputs: Picard merges the headers of a HashSet, whose
  order changes per JVM run; bammetrics takes the first input's. Picard runs 8 times and
  the bammetrics output equals one of its outputs.
- bammetrics alone: an earlier OUTPUT kept on a failure, an OUTPUT that is an input
  refused, a BCF 2.2 refused, the chain refusal.
"""
import shutil
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from combine_arrays_inputs import build
from compare import compare_idx, vcf_lines
from conftest import RESULTS
from run_picard import picard_env
from test_vcf_writer import contigs_of, tabix_regions
from vcf_tool_cases import compare_files

TOOL = "CombineGenotypingArrayVcfs"


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    root = tmp_path_factory.mktemp("combine_arrays")
    build(root)
    # The inventory pair: arr1 (A1) and the same loci as arr2 (A2).
    from array_vcfs import build as build_array
    from vcf_header_inventory import array_write, complete_info
    build_array(root, "arr1", seed=1, samples=("A1",))
    arr1 = complete_info((root / "arr1.vcf").read_text().splitlines())
    array_write(root / "arr1.vcf", arr1)
    array_write(root / "arr2.vcf", [l[:-2] + "A2" if l.startswith("#CHROM") else l for l in arr1])
    (root / "ref.fa").write_text(">1\nACGT\n")
    return root


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", TOOL, *args, "QUIET=true", "VERBOSITY=ERROR"],
                              env=picard_env(), capture_output=True, text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True,
                          cwd=cwd)


def combine(tmp, inputs, args=(), suffix=".vcf", outcome="equal", cwd=None):
    """Run both tools; compare as the module doc says. Returns the outputs."""
    outs, done = {}, {}
    for side in ("picard", "ours"):
        out = tmp / f"{side}{suffix}"
        done[side] = run(side, [*(f"I={i}" for i in inputs), f"O={out}", *args], cwd=cwd)
        outs[side] = out
    label = f"{[Path(str(i)).name for i in inputs]} {list(args)} {suffix}"
    p, o = done["picard"], done["ours"]
    if outcome == "fail":
        assert p.returncode != 0, f"{label}: Picard did not fail"
        assert o.returncode != 0, f"{label}: bammetrics did not fail"
        left = [f.name for f in tmp.iterdir() if f.name.startswith("ours")]
        assert not left, f"{label}: bammetrics left {left}"
        RESULTS.append((f"{TOOL} fail {label}", 1, 1, "both fail"))
        return outs
    assert p.returncode == 0, f"{label}: Picard failed:\n{p.stderr[-800:]}"
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr[-800:]}"
    problems = compare_files([(outs["picard"], outs["ours"])])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    for index in (".idx", ".tbi"):
        picard_index = Path(str(outs["picard"]) + index)
        ours_index = Path(str(outs["ours"]) + index)
        assert picard_index.exists() == ours_index.exists(), f"{label}: {index}"
        if not picard_index.exists():
            continue
        if index == ".idx":
            assert not compare_idx(picard_index, ours_index), label
        else:
            contigs = contigs_of(vcf_lines(outs["picard"]))
            assert tabix_regions(outs["picard"], contigs) == tabix_regions(outs["ours"], contigs)
    assert not Path(str(outs["ours"]) + ".md5").exists(), label
    records = sum(1 for line in vcf_lines(outs["picard"]) if not line.startswith("#"))
    RESULTS.append((f"{TOOL} {label}", records, records, "records equal"))
    return outs


def paths(data, *names):
    return [data / (name if "." in name else f"{name}.vcf") for name in names]


EQUAL = {
    "two": (["two_0", "two_1"], [], ".vcf"),
    "two_gz": (["two_0.vcf.gz", "two_1.vcf.gz"], [], ".vcf.gz"),
    "two_mixed": (["two_0.vcf.gz", "two_1.vcf"], [], ".vcf"),
    "three": (["three_0", "three_1", "three_2"], [], ".vcf.gz"),
    "five": ([f"five_{i}" for i in range(5)], [], ".vcf"),
    "one": (["two_1"], [], ".vcf"),
    "multi": (["multi_0", "multi_1"], [], ".vcf"),
    "sites_only_mixed": (["mixed_0", "mixed_1", "mixed_2"], [], ".vcf"),
    "order": (["order_0", "order_1"], [], ".vcf"),
    "inventory": (["arr1.vcf.gz", "arr2.vcf.gz"], [], ".vcf"),
    "inventory_reference": (["arr1.vcf.gz", "arr2.vcf.gz"], ["@REF"], ".vcf"),
    "shapes": (["shapes_a", "shapes_b"], [], ".vcf"),
    "shapes_reversed": (["shapes_b", "shapes_a"], [], ".vcf.gz"),
    "shapes_one": (["shapes_b"], [], ".vcf"),
    "names": (["names_b1", "names_a1", "names_case"], [], ".vcf"),
    "sites_only": (["sites_a", "sites_b"], [], ".vcf"),
    "sites_only_reversed": (["sites_b", "sites_a"], [], ".vcf"),
    "sites_then_sampled": (["sites_a", "sites_sampled"], [], ".vcf"),
    "freq100": (["freq100"], [], ".vcf"),
    "freq1000": (["freq1000"], [], ".vcf.gz"),
    "info_fewer_later": (["pair_a", "info_fewer"], [], ".vcf"),
    "skipped_keys": (["pair_a", "skipped_keys"], [], ".vcf"),
    "depth_zero": (["depth_zero", "depth_zero_b"], [], ".vcf"),
    "number": (["number_a", "number_1"], [], ".vcf"),
    "extra_contig_later": (["names_a1", "extra_contig"], [], ".vcf"),
    "source_twice": (["source_twice", "names_b1"], [], ".vcf"),
    "second_no_contigs": (["names_a1", "nocontigs"], [], ".vcf"),
    "no_contigs_gz": (["nocontigs"], ["CREATE_INDEX=false"], ".vcf.gz"),
    "empty": (["empty", "empty_b"], [], ".vcf"),
    "no_counts_lenient": (["nocounts"], ["VALIDATION_STRINGENCY=LENIENT"], ".vcf"),
    "no_counts_silent": (["nocounts"], ["VALIDATION_STRINGENCY=SILENT"], ".vcf.gz"),
    "undeclared_filter_lenient": (["pair_a", "undeclared_filter"],
                                  ["VALIDATION_STRINGENCY=LENIENT"], ".vcf"),
    "no_index": (["two_0", "two_1"], ["CREATE_INDEX=false"], ".vcf"),
    "no_index_gz": (["two_0", "two_1"], ["CREATE_INDEX=false"], ".vcf.gz"),
    "level_1": (["two_0", "two_1"], ["COMPRESSION_LEVEL=1"], ".vcf.gz"),
    "level_9": (["two_0", "two_1"], ["COMPRESSION_LEVEL=9"], ".vcf.bgz"),
    "md5": (["two_0", "two_1"], ["CREATE_MD5_FILE=true"], ".vcf"),
    "strict": (["two_0", "two_1"], ["VALIDATION_STRINGENCY=STRICT"], ".vcf"),
    # Picard merges a VCFv4.3 header with a VCFv4.2 one: htsjdk's version policy needs a
    # version the headers its readers read do not hold.
    "version_43": (["v43", "names_b1"], [], ".vcf"),
    "version_43_second": (["names_b1", "v43"], [], ".vcf"),
    "record_off_dictionary": (["extra_contig_record"], [], ".vcf"),
}

FAIL = {
    "loci": (["pair_a", "loci"], [], ".vcf"),
    "contig": (["pair_a", "contig"], [], ".vcf"),
    "id": (["pair_a", "id"], [], ".vcf"),
    "ref": (["pair_a", "ref"], [], ".vcf"),
    "alt_count": (["pair_a", "alt_count"], [], ".vcf"),
    "alt_value": (["pair_a", "alt_value"], [], ".vcf"),
    "info_value": (["pair_a", "info_value"], [], ".vcf"),
    "info_extra": (["pair_a", "info_extra"], [], ".vcf"),
    "info_fewer_first": (["info_fewer", "pair_a"], [], ".vcf"),
    "depth": (["depth", "depth_zero"], [], ".vcf"),
    "depth_alone": (["depth"], [], ".vcf"),
    "depth_dot": (["depth_dot"], [], ".vcf"),
    "undeclared_filter": (["pair_a", "undeclared_filter"], [], ".vcf"),
    "first_longer": (["shapes_a", "short"], [], ".vcf"),
    "first_shorter": (["short", "shapes_a"], [], ".vcf"),
    "second_empty": (["names_a1", "empty"], [], ".vcf"),
    "same_sample": (["names_a1", "names_a1"], [], ".vcf"),
    "same_sample_two_files": (["names_a1", "order_1"], [], ".vcf"),
    "integer_string": (["number_1", "type_string"], [], ".vcf"),
    "format_types": (["format_float", "format_string"], [], ".vcf"),
    "no_counts_strict": (["nocounts"], [], ".vcf"),
    "no_contigs": (["nocontigs"], [], ".vcf.gz"),
    "no_contigs_plain": (["nocontigs"], ["CREATE_INDEX=false"], ".vcf"),
    "contig_not_in_first": (["nocontigs", "names_a1"], ["CREATE_INDEX=false"], ".vcf"),
    "record_off_dictionary_gz": (["extra_contig_record"], [], ".vcf.gz"),
    "txt_output": (["two_0"], [], ".txt"),
    "upper_output": (["two_0"], [], ".VCF"),
    "missing_input": (["two_0", "absent.vcf"], [], ".vcf"),
    # A name that ends in none of the four extensions (case-sensitive) is a list.
    "upper_extension_is_a_list": (["two_0.VCF"], [], ".vcf"),
}


def args_of(data, args):
    return [f"R={data / 'ref.fa'}" if a == "@REF" else a for a in args]


def off_dictionary(data):
    """extra_contig.vcf with its contig 3 line dropped and its record moved onto 3."""
    text = (data / "extra_contig.vcf").read_text().replace(
        "##contig=<ID=3,length=500>\n", "").replace("1\t100\t", "3\t100\t")
    (data / "extra_contig_record.vcf").write_text(text)


@pytest.mark.parametrize("case", sorted(EQUAL))
def test_equal(data, tmp_path, case):
    names, args, suffix = EQUAL[case]
    off_dictionary(data)
    combine(tmp_path, paths(data, *names), args_of(data, args), suffix)


@pytest.mark.parametrize("case", sorted(FAIL))
def test_both_fail(data, tmp_path, case):
    names, args, suffix = FAIL[case]
    off_dictionary(data)
    combine(tmp_path, paths(data, *names), args, suffix, outcome="fail")


def test_list_files(data, tmp_path):
    inner = tmp_path / "inner.list"
    inner.write_text(f"{(data / 'two_1.vcf.gz').as_uri()}\n")
    outer = tmp_path / "outer.list"
    outer.write_text(f"\n  {data / 'two_0.vcf'}  \n\n{inner}\n")
    combine(tmp_path, [outer], [], ".vcf")
    relative = tmp_path / "relative"
    relative.mkdir()
    (data / "relative.list").write_text("two_0.vcf\ntwo_1.vcf.gz\n")
    combine(relative, ["relative.list"], [], ".vcf", cwd=data)


def test_file_uri_input_is_a_relative_path(data, tmp_path):
    combine(tmp_path, [(data / "two_0.vcf").as_uri(), data / "two_1.vcf"], [], ".vcf",
            outcome="fail")


def test_list_naming_the_output_is_refused(data, tmp_path):
    out = tmp_path / "ours.vcf"
    listed = tmp_path / "inputs.list"
    listed.write_text(f"{data / 'two_0.vcf'}\n{out}\n")
    out.write_text("earlier")
    done = run("ours", [f"I={listed}", f"O={out}"])
    assert done.returncode == 1 and "is an input" in done.stderr, done.stderr
    done = ours("combine-genotyping-array-vcfs", listed, "-o", out)
    assert done.returncode == 2 and "is an input" in done.stderr, done.stderr
    assert out.read_text() == "earlier"


# Inputs whose headers hold one key with different lines, and the start of that key's
# line: the kept line depends on the order of the merge. Picard merges a HashSet of
# headers (identity-hash order); in 8 runs of each case here it kept the second input's
# line every time. bammetrics keeps the first input's (docs/07 decision).
ORDER_DEPENDENT = {
    "kept_value": (["names_b1", "names_other"], "##arrayType="),
    "float_then_integer": (["type_float", "number_1"], "##INFO=<ID=NB,"),
    "integer_then_float": (["number_1", "type_float"], "##INFO=<ID=NB,"),
    "filter_text": (["filter_text", "names_a1"], "##FILTER=<ID=DUPE,"),
}


@pytest.mark.parametrize("case", sorted(ORDER_DEPENDENT))
def test_header_lines_that_differ(data, tmp_path, case):
    """Every line but the one of the conflicting key equal to Picard's; that line the
    first input's in bammetrics, the same input's in every Picard run."""
    names, key = ORDER_DEPENDENT[case]
    inputs = paths(data, *names)
    seen = set()
    for i in range(8):
        out = tmp_path / f"picard{i}.vcf"
        done = run("picard", [*(f"I={p}" for p in inputs), f"O={out}"])
        assert done.returncode == 0, done.stderr[-800:]
        seen.add(tuple(vcf_lines(out)))
    ours = tmp_path / "ours.vcf"
    done = run("ours", [*(f"I={p}" for p in inputs), f"O={ours}"])
    assert done.returncode == 0, done.stderr
    first = [line for line in vcf_lines(inputs[0]) if line.startswith(key)]
    ours_lines = list(vcf_lines(ours))
    assert [line for line in ours_lines if line.startswith(key)] == first
    for picard in seen:
        rest = [line for line in picard if not line.startswith(key)]
        assert rest == [line for line in ours_lines if not line.startswith(key)], case
    kept = sorted({line for picard in seen for line in picard if line.startswith(key)})
    RESULTS.append((f"{TOOL} header lines that differ: {case}", len(seen), len(seen),
                    f"Picard kept {kept}, bammetrics {first}"))


def test_values_are_distinct(data, tmp_path):
    """AN, AC and AF take at least three values each over the cohort cases."""
    values = {"AN": set(), "AC": set(), "AF": set()}
    for case in ("five", "multi", "shapes", "freq100", "freq1000"):
        names, args, suffix = EQUAL[case]
        work = tmp_path / case
        work.mkdir()
        outs = combine(work, paths(data, *names), args, suffix)
        for line in vcf_lines(outs["ours"]):
            if line.startswith("#"):
                continue
            for entry in line.split("\t")[7].split(";"):
                key, _, value = entry.partition("=")
                if key in values:
                    values[key].add(value)
    for key, seen in values.items():
        assert len(seen) >= 3, f"{key}: {sorted(seen)}"
    RESULTS.append((f"{TOOL} distinct values", 3, min(len(v) for v in values.values()),
                    "AN, AC, AF"))


def ours(*args):
    return subprocess.run([str(BAMMETRICS), *map(str, args)], capture_output=True, text=True)


def test_bammetrics_alone(data, tmp_path):
    # A failed run keeps an earlier OUTPUT and writes no index.
    earlier = tmp_path / "earlier.vcf"
    earlier.write_text("earlier")
    done = ours(TOOL, f"I={data / 'shapes_a.vcf'}", f"I={data / 'short.vcf'}", f"O={earlier}")
    assert done.returncode == 1, done.stderr
    assert "Mismatch in number of variants among input VCFs" in done.stderr
    assert earlier.read_text() == "earlier"
    assert not Path(str(earlier) + ".idx").exists()
    # An OUTPUT that is an input is refused before it is touched.
    copy = tmp_path / "two_0.vcf"
    shutil.copy(data / "two_0.vcf", copy)
    before = copy.read_bytes()
    done = ours(TOOL, f"I={copy}", f"O={copy}")
    assert done.returncode == 1 and "is an input" in done.stderr, done.stderr
    done = ours("combine-genotyping-array-vcfs", copy, "-o", copy)
    assert done.returncode == 2 and "is an input" in done.stderr, done.stderr
    assert copy.read_bytes() == before
    # A BCF 2.2 input fails with htsjdk's version sentence.
    bcf = tmp_path / "x.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    done = ours(TOOL, f"I={data / 'two_0.vcf'}", f"I={bcf}", f"O={tmp_path / 'b.vcf'}")
    assert done.returncode != 0 and "BCF2Codec can only process BCF2 files with minor version = 1" in done.stderr, done.stderr
    # A `.bcf` output is a BCF 2.1 (wave W20).
    done = ours("combine-genotyping-array-vcfs", data / "two_0.vcf", "-o", tmp_path / "b.bcf")
    assert done.returncode == 0, done.stderr
    assert (tmp_path / "b.bcf").read_bytes()[:5] == b"BCF\x02\x01"
    # Not a chain step on either stream.
    root = Path(__file__).resolve().parents[2]
    for source in (data / "two_0.vcf", root / "tests/data/markdup.bam"):
        done = ours("chain", source, "combine-genotyping-array-vcfs", "-o", tmp_path / "r")
        assert done.returncode == 2 and "it cannot be a step" in done.stderr, done.stderr
    RESULTS.append((f"{TOOL} bammetrics alone", 5, 5, "refusals"))
