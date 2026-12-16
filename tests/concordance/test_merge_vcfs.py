"""MergeVcfs against Picard 3.5.0 (tier B).

Inputs: merge_vcfs_inputs.py (calls3 cut by contig, equal places, interleaved shards, header
disagreements, sample sets, dictionaries, versions, lists).

- Equal: compare_vcf's rule with the header rule of vcf_headers.json on every output (a
  .vcf.gz inflated). A plain output's .idx equals Picard's with its URI, size and time
  masked; a .vcf.gz output's .tbi answers every tabix query as Picard's does.
- Fail: both tools fail, and bammetrics leaves no output and no index.
- bammetrics alone: an earlier OUTPUT kept on a failure, an OUTPUT that is an input or a
  list refused, a BCF 2.2 refused, the sentences of the failures, `merge-vcfs` refused as a step.
"""
import shutil
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import compare_idx, vcf_lines
from conftest import RESULTS
from merge_vcfs_inputs import CASES, build
from run_picard import picard_env
from test_vcf_writer import contigs_of, tabix_regions
from vcf_tool_cases import compare_files


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    root = tmp_path_factory.mktemp("merge_vcfs")
    build(root)
    return root


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", "MergeVcfs", *args, "QUIET=true", "VERBOSITY=ERROR"],
                              env=picard_env(), capture_output=True, text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), "MergeVcfs", *args], capture_output=True, text=True,
                          cwd=cwd)


def merge(tmp, inputs, args=(), suffix=".vcf", outcome="equal", cwd=None):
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
        RESULTS.append((f"MergeVcfs fail {label}", 1, 1, "both fail"))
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
            contigs = contigs_of(vcf_lines(outs["picard"])) or [("c1", 5000)]
            assert tabix_regions(outs["picard"], contigs) == tabix_regions(outs["ours"], contigs)
    records = sum(1 for line in vcf_lines(outs["picard"]) if not line.startswith("#"))
    RESULTS.append((f"MergeVcfs {label}", records, records, "records equal"))
    return outs


def paths(data, *names):
    return [data / name for name in names]


def pair(case):
    return [f"hdr_{case}_a.vcf", f"hdr_{case}_b.vcf"]


NO_INDEX = ["CREATE_INDEX=false"]

EQUAL = {
    "shards": (["c1.vcf", "c2.vcf", "c3.vcf"], [], ".vcf"),
    "shards_gz_in": (["c1.vcf.gz", "c2.vcf.gz", "c3.vcf.gz"], [], ".vcf"),
    "shards_gz_out": (["c1.vcf", "c2.vcf", "c3.vcf"], [], ".vcf.gz"),
    "shards_bgz_out": (["c1.vcf", "c2.vcf"], [], ".vcf.bgz"),
    "shards_shuffled": (["c3.vcf", "c2.vcf", "c1.vcf"], [], ".vcf"),
    "shards_no_index": (["c1.vcf", "c2.vcf"], NO_INDEX, ".vcf"),
    "shards_no_index_gz": (["c1.vcf", "c2.vcf"], NO_INDEX, ".vcf.gz"),
    "level_0": (["c1.vcf", "c2.vcf"], ["COMPRESSION_LEVEL=0"], ".vcf.gz"),
    "one_input": (["c1.vcf"], [], ".vcf"),
    "same_twice": (["c1.vcf", "c1.vcf"], [], ".vcf"),
    "same_thrice": (["c1.vcf.gz", "c1.vcf", "c1.vcf.gz"], [], ".vcf"),
    "sample_cuts": (["calls3_S1.c1.vcf", "calls3_S1.c2.vcf"], [], ".vcf"),
    "ties_2": (["tie_1.vcf", "tie_2.vcf"], [], ".vcf"),
    "ties_3": (["tie_1.vcf", "tie_2.vcf", "tie_3.vcf"], [], ".vcf"),
    "ties_5": (["tie_1.vcf", "tie_2.vcf", "tie_3.vcf", "tie_4.vcf", "tie_5.vcf"], [], ".vcf"),
    "ties_5_reversed": (["tie_5.vcf", "tie_4.vcf", "tie_3.vcf", "tie_2.vcf", "tie_1.vcf"], [],
                        ".vcf"),
    "ties_5_gz": (["tie_1.vcf", "tie_2.vcf", "tie_3.vcf", "tie_4.vcf", "tie_5.vcf"], [], ".vcf.gz"),
    "interleave": (["odd.vcf", "even.vcf"], [], ".vcf"),
    "interleave_reversed": (["even.vcf", "odd.vcf"], [], ".vcf"),
    "interleave_empty": (["odd.vcf", "empty.vcf", "even.vcf"], [], ".vcf"),
    "empty_first": (["empty.vcf", "odd.vcf"], [], ".vcf"),
    "empty_alone": (["empty.vcf"], [], ".vcf"),
    "two_empty": (["empty.vcf", "empty.vcf"], [], ".vcf.gz"),
    "comment": (["c1.vcf", "c2.vcf"], ["COMMENT=b", "COMMENT=a"], ".vcf"),
    "comment_null": (["c1.vcf"], ["COMMENT=x", "COMMENT=null"], ".vcf"),
    "source_one": (["src_one.vcf"], [], ".vcf"),
    "source_two": (["src_one.vcf", "src_two.vcf"], [], ".vcf"),
    "samples_sorted_columns": (["s_unsorted.vcf", "s_sorted.vcf"], [], ".vcf"),
    "samples_sorted_columns_2": (["s_sorted.vcf", "s_unsorted.vcf"], [], ".vcf"),
    "samples_unsorted_alone": (["s_unsorted.vcf"], [], ".vcf"),
    "samples_sites_first": (["s_none.vcf", "s_sorted.vcf"], [], ".vcf"),
    "sites_only": (["s_none.vcf", "s_none.vcf"], [], ".vcf"),
    "no_contigs_first_dict": (["nc_a.vcf", "nc_b.vcf"], ["D=@d/ref.dict"], ".vcf"),
    "no_contigs_assembly": (["nc_a.vcf", "nc_b.vcf"], ["D=@d/as.dict"], ".vcf.gz"),
    "no_contigs_sam": (["nc_a.vcf", "nc_b.vcf"], ["D=@d/ref.sam"], ".vcf"),
    "no_contigs_second": (["odd.vcf", "nc_a.vcf"], [], ".vcf"),
    "no_contigs_second_dict": (["odd.vcf", "nc_a.vcf"], ["D=@d/ref.dict"], ".vcf"),
    "no_contigs_second_empty_dict": (["odd.vcf", "nc_a.vcf"], ["D=@d/empty.dict"], ".vcf"),
    "dict_other_order": (["c1.vcf", "c2.vcf"], ["D=@d/rev.dict"], ".vcf.gz"),
    "dict_with_contigs": (["c1.vcf", "c2.vcf"], ["D=@d/as.dict"], ".vcf"),
    "contig_subset": (["odd.vcf", "sub_c1.vcf"], [], ".vcf"),
    "contig_length_differs": (["odd.vcf", "len_c1.vcf"], [], ".vcf"),
    "versions_mixed": (["v40.vcf", "v41.vcf", "v42.vcf"], [], ".vcf"),
    "version_43_and_42": (["v43.vcf", "v42.vcf"], [], ".vcf"),
    "version_42_and_43": (["v42.vcf", "v43.vcf"], [], ".vcf.gz"),
    "version_43_and_40": (["v43.vcf", "v40.vcf"], [], ".vcf"),
    "unknown_contig_index": (["single_unk.vcf"], [], ".vcf"),
    "version_43": (["v43.vcf"], [], ".vcf"),
    "version_43_twice": (["v43.vcf", "v43.vcf"], [], ".vcf"),
    "gl_without_pl": (["gl.vcf"], [], ".vcf"),
    "unknown_contig_alone": (["single_unk.vcf"], NO_INDEX, ".vcf"),
}
for case in ("num", "numA", "int_float", "float_int", "fnum", "fint_float", "ffloat_int", "desc",
             "filter", "only_b", "source", "plain_a", "source_ver"):
    EQUAL[f"header_{case}"] = (pair(case), [], ".vcf")
    EQUAL[f"header_{case}_reversed"] = (pair(case)[::-1], [], ".vcf")
EQUAL["header_dup_info"] = (["hdr_dup_info_a.vcf"], [], ".vcf")
EQUAL["header_dup_info_two"] = (["hdr_dup_info_a.vcf", "hdr_dup_info_b.vcf"], [], ".vcf")

FAIL = {
    "unsorted_single": (["ooo.vcf"], NO_INDEX, ".vcf"),
    "unsorted_two": (["ooo.vcf", "odd.vcf"], NO_INDEX, ".vcf"),
    "unsorted_idx": (["ooo.vcf"], [], ".vcf"),
    "unsorted_tbi": (["ooo.vcf"], [], ".vcf.gz"),
    "header_int_str": (pair("int_str"), [], ".vcf"),
    "header_fint_str": (pair("fint_str"), [], ".vcf"),
    "samples_differ": (["s_sorted.vcf", "s_other.vcf"], [], ".vcf"),
    "samples_subset": (["s_sorted.vcf", "s_subset.vcf"], [], ".vcf"),
    "samples_then_sites_only": (["s_sorted.vcf", "s_none.vcf"], [], ".vcf"),
    "no_contigs": (["nc_a.vcf", "nc_b.vcf"], [], ".vcf"),
    "no_contigs_dict_not_a_subset": (["sub_c1.vcf", "nc_a.vcf"], ["D=@d/ref.dict"], ".vcf"),
    "unsorted_interleaved": (["ooo.vcf", "ooo_two.vcf"], NO_INDEX, ".vcf"),
    "empty_dict": (["nc_a.vcf"], ["D=@d/empty.dict"], ".vcf"),
    "contig_extra": (["odd.vcf", "extra_c4.vcf"], [], ".vcf"),
    "contig_order": (["odd.vcf", "order_c2c1.vcf"], [], ".vcf"),
    "unknown_contig_two": (["c1.vcf", "unk.vcf"], NO_INDEX, ".vcf"),
    "unknown_contig_tbi": (["single_unk.vcf"], [], ".vcf.gz"),
    "output_txt": (["c1.vcf", "c2.vcf"], [], ".txt"),
    "output_upper": (["c1.vcf", "c2.vcf"], [], ".VCF"),
    "output_txt_bad_input": (["c1.vcf", "absent.vcf"], [], ".txt"),
    "missing_input": (["c1.vcf", "absent.vcf"], [], ".vcf"),
    "empty_list": (["empty.list"], [], ".vcf"),
    "empty_list_no_index": (["empty.list"], NO_INDEX, ".vcf"),
    "missing_list": (["c1.vcf", "absent.list"], [], ".vcf"),
}


def substitute(data, args):
    return [a.replace("@d", str(data)) for a in args]


@pytest.mark.parametrize("case", sorted(EQUAL))
def test_merge(data, tmp_path, case):
    names, args, suffix = EQUAL[case]
    merge(tmp_path, paths(data, *names), substitute(data, args), suffix)


@pytest.mark.parametrize("case", sorted(FAIL))
def test_both_fail(data, tmp_path, case):
    names, args, suffix = FAIL[case]
    merge(tmp_path, paths(data, *names), substitute(data, args), suffix, outcome="fail")


def test_list_files(data, tmp_path):
    merge(tmp_path, [data / "inputs.list"], [], ".vcf")
    nested = tmp_path / "nested"
    nested.mkdir()
    merge(nested, [data / "nested.list"], [], ".vcf.gz")


def test_file_uri_input(data, tmp_path):
    merge(tmp_path, [(data / "c1.vcf").as_uri(), data / "c2.vcf"], [], ".vcf")


def test_gz_name_with_plain_text(data, tmp_path):
    # An input named .vcf.gz that is plain text: htsjdk chooses by name, bammetrics by magic.
    plain = tmp_path / "plain_c1.vcf.gz"
    shutil.copy(data / "c1.vcf", plain)
    outs = {}
    for side in ("picard", "ours"):
        out = tmp_path / f"{side}.vcf"
        done = run(side, [f"I={plain}", f"I={data / 'c2.vcf'}", f"O={out}", *NO_INDEX])
        outs[side] = (done.returncode, out)
    RESULTS.append(("MergeVcfs plain text named .vcf.gz", 1, 1,
                    f"picard rc {outs['picard'][0]}, ours rc {outs['ours'][0]}"))
    assert outs["ours"][0] == 0


def ours(*args, cwd=None):
    return subprocess.run([str(BAMMETRICS), "MergeVcfs", *map(str, args)], capture_output=True,
                          text=True, cwd=cwd)


def test_bammetrics_alone(data, tmp_path):
    # A failed run keeps an earlier OUTPUT and writes no index.
    earlier = tmp_path / "earlier.vcf"
    earlier.write_text("earlier")
    done = ours(f"I={data / 'ooo.vcf'}", f"O={earlier}")
    assert done.returncode == 1, done.stderr
    assert "not sorted" in done.stderr, done.stderr
    assert earlier.read_text() == "earlier"
    assert not Path(str(earlier) + ".idx").exists()
    # An OUTPUT that is an input, or a list, is refused before it is touched.
    copy = tmp_path / "c1.vcf"
    shutil.copy(data / "c1.vcf", copy)
    before = copy.read_bytes()
    done = ours(f"I={copy}", f"O={copy}")
    assert done.returncode != 0 and "is an input" in done.stderr, done.stderr
    assert copy.read_bytes() == before
    listing = tmp_path / "list.txt"
    listing.write_text(f"{data / 'c1.vcf'}\n")
    done = ours(f"I={listing}", f"O={listing}")
    assert done.returncode != 0 and listing.read_text() == f"{data / 'c1.vcf'}\n", done.stderr
    # A BCF 2.2 fails with htsjdk's version sentence.
    bcf = tmp_path / "x.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    done = ours(f"I={data / 'c1.vcf'}", f"I={bcf}", f"O={tmp_path / 'b.vcf'}")
    assert done.returncode != 0 and "BCF2Codec can only process BCF2 files with minor version = 1" in done.stderr, done.stderr
    # The sentences.
    sentences = {
        ("s_sorted.vcf", "s_other.vcf"): "sample entries that don't match the other files",
        ("odd.vcf", "extra_c4.vcf"): "are not compatible with the others",
        ("nc_a.vcf",): "A sequence dictionary must be available",
        ("ooo.vcf", "odd.vcf"): "not sorted according to the comparator",
        ("hdr_int_str_a.vcf", "hdr_int_str_b.vcf"): "Incompatible header types, collision",
    }
    for names, sentence in sentences.items():
        done = ours(*[f"I={data / n}" for n in names], f"O={tmp_path / 'x.vcf'}", *NO_INDEX)
        assert done.returncode == 1 and sentence in done.stderr, (names, done.stderr)
        assert not (tmp_path / "x.vcf").exists()
    done = ours(f"I={data / 'empty.list'}", f"O={tmp_path / 'x.vcf'}")
    assert "Index creation failed. A sequence dictionary must be available" in done.stderr
    done = ours(f"I={data / 'empty.list'}", f"O={tmp_path / 'x.vcf'}", *NO_INDEX)
    assert "One or more CloseableIterators must be provided." in done.stderr
    # The verb and the chain refusal.
    out = tmp_path / "verb.vcf.gz"
    done = subprocess.run([str(BAMMETRICS), "merge-vcfs", str(data / "c1.vcf"),
                           str(data / "c2.vcf"), "-o", str(out)], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert Path(str(out) + ".tbi").exists()
    done = subprocess.run([str(BAMMETRICS), "chain", str(data / "c1.vcf.gz"), "merge-vcfs", "-o",
                           str(tmp_path / "r")], capture_output=True, text=True)
    assert done.returncode == 2 and "it cannot be a step" in done.stderr, done.stderr
    RESULTS.append(("MergeVcfs bammetrics alone", 9, 9, "notes and refusals"))


def test_header_merge_cases_are_covered():
    assert set(CASES) >= {"num", "int_float", "float_int", "int_str", "desc", "filter"}
