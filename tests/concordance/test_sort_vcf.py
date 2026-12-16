"""SortVcf against Picard 3.5.0 (tier B, wave W18).

Records of one place: Picard sorts each run of MAX_RECORDS_IN_RAM records with
Arrays.parallelSort, which moves equal records on a machine of more than two processors
(crates/core/src/java_parallel_sort.rs); bammetrics takes the same order for the
processors of the machine it runs on, so the large cases match Picard run here.

Inputs: sort_inputs.py shuffles (1,000 and 600,000 records, plain and bgzip), the
vcf_shards.py shards given in reverse, the variant_vcfs.py corpus, every vcf_writer and
vcf_tools fixture, and the hand-written probes of probes() below (ties across inputs,
sample orders, dictionaries, header merges, missing keys, unknown contigs).

- Equal: compare_vcf's rule with the header rule of vcf_headers.json on every output (a
  .vcf.gz inflated). A plain output's .idx equals Picard's with its URI, size and time
  masked; a .vcf.gz output's .tbi answers every tabix query as Picard's does.
- Same: Picard decides; both fail, or both write and the files are equal
  (MAX_RECORDS_IN_RAM=2 against the default on every fixture).
- Fail: both tools fail, Picard's message text is in bammetrics' error, and bammetrics
  leaves no output and no index.
- bammetrics alone: an earlier OUTPUT kept on a failure, an OUTPUT that is an input
  refused (Picard overwrites it), a missing BCF refused.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from compare import compare_idx, vcf_lines
from conftest import RESULTS
from run_picard import picard_env
from sort_inputs import write_shuffled
from test_vcf_writer import contigs_of, tabix_regions
from variant_vcfs import build_all
from vcf_shards import build_shards
from vcf_tool_cases import compare_files

import pysam

HEAD = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "{extra}{contigs}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{columns}\n"
)
CONTIGS = "##contig=<ID=c1,length=1000>\n##contig=<ID=c2,length=1000>\n"


def head(samples=("A", "B"), contigs=CONTIGS, extra="", version=2):
    columns = "\tFORMAT\t" + "\t".join(samples) if samples else ""
    text = HEAD.format(extra=extra, contigs=contigs, columns=columns)
    return text.replace("VCFv4.2", f"VCFv4.{version}")


def rec(contig, pos, ident, info="DP=5", gts=("1/1:4", "0/1:3"), keys="GT:DP", qual="50",
        filt="."):
    fields = [contig, str(pos), ident, "A", "C", qual, filt, info]
    if gts:
        fields += [keys, *gts]
    return "\t".join(fields) + "\n"


def probes(out):
    """Hand-written inputs: {name: text}."""
    p = {}
    p["in1.vcf"] = head() + rec("c2", 10, "x1") + rec("c1", 50, "t1") + rec("c1", 5, "x2") \
        + rec("c1", 50, "t2") + rec("c1", 50, "t3")
    p["in2.vcf"] = head() + rec("c1", 50, "u1") + rec("c2", 1, "u0") + rec("c1", 50, "u2")
    p["in3.vcf"] = head() + rec("c1", 50, "v1") + rec("c1", 49, "v0")
    p["ba.vcf"] = head(("B", "A")) + rec("c1", 7, "ba1") + rec("c1", 3, "ba0")
    p["abc.vcf"] = head(("A", "B", "C")) + rec("c1", 7, "abc", gts=("0/1:1", "1/1:2", "0/0:3"))
    p["sitesonly.vcf"] = head(()) + rec("c1", 5, "s2", gts=()) + rec("c2", 10, "s1", gts=())
    p["nodict.vcf"] = head(contigs="") + rec("c2", 9, "n2") + rec("c1", 9, "n1")
    p["c2len.vcf"] = head(contigs="##contig=<ID=c1,length=1000>\n##contig=<ID=c2,length=999>\n") \
        + rec("c1", 1, "l1")
    p["c2unk.vcf"] = head(contigs="##contig=<ID=c1,length=1000>\n##contig=<ID=c2>\n") \
        + rec("c2", 1, "k1")
    p["swap.vcf"] = head(contigs="##contig=<ID=c2,length=1000>\n##contig=<ID=c1,length=1000>\n") \
        + rec("c1", 1, "w1")
    p["onlyc1.vcf"] = head(contigs="##contig=<ID=c1,length=1000>\n") + rec("c1", 1, "o1")
    p["assembly.vcf"] = head(contigs="##contig=<ID=c1,length=1000,assembly=hg99>\n"
                                     "##contig=<ID=c2,length=1000>\n") + rec("c1", 2, "as1")
    p["unk1.vcf"] = head() + rec("c3", 5, "z1")
    p["unk2.vcf"] = head() + rec("c3", 5, "z1") + rec("c1", 5, "z2")
    p["unk3.vcf"] = head() + rec("c1", 5, "z2") + rec("c3", 5, "z1") + rec("c2", 5, "z3")
    p["nokey.vcf"] = head() + rec("c1", 900, "nk", info="FOO=1") + rec("c1", 5, "ok")
    p["nofilter.vcf"] = head() + rec("c1", 900, "nf", filt="BAD") + rec("c1", 5, "ok")
    p["noformat.vcf"] = head() + rec("c1", 900, "nm", keys="GT:XX") + rec("c1", 5, "ok")
    info = '##INFO=<ID=XA,Number={n},Type={t},Description="{d}">\n'
    for name, n, t, d in [("xa_1", "1", "Integer", "one"), ("xa_2", "2", "Integer", "two"),
                          ("xa_a", "A", "Integer", "a"), ("xa_r", "R", "Integer", "r"),
                          ("xa_g", "G", "Integer", "g"), ("xa_dot", ".", "Integer", "dot"),
                          ("xa_float", "1", "Float", "float"),
                          ("xa_string", "1", "String", "str"), ("xa_flag", "0", "Flag", "flag"),
                          ("xa_desc", "1", "Integer", "other")]:
        p[f"{name}.vcf"] = head(extra=info.format(n=n, t=t, d=d)) + rec("c1", 5, name)
    fmt = '##FORMAT=<ID=XF,Number=1,Type={t},Description="f">\n'
    p["xf_int.vcf"] = head(extra=fmt.format(t="Integer")) + rec("c1", 5, "xf1")
    p["xf_str.vcf"] = head(extra=fmt.format(t="String")) + rec("c1", 6, "xf2")
    p["filter_lo.vcf"] = head(extra='##FILTER=<ID=lo,Description="lo">\n') + rec("c1", 5, "f1")
    p["filter_low.vcf"] = head(extra='##FILTER=<ID=lo,Description="LOW">\n') + rec("c1", 6, "f2")
    p["src1.vcf"] = head(extra="##source=one\n##foo=bar\n") + rec("c1", 5, "s1")
    p["src2.vcf"] = head(extra="##source=two\n##foo=baz\n##bar=1\n") + rec("c1", 6, "s2")
    p["v41.vcf"] = head(version=1) + rec("c1", 8, "v41") + rec("c1", 2, "v41b")
    p["records.vcf"] = head(extra='##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
                                  '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ad">\n') \
        + "c1\t30\tq1\tA\tC,G,T,AC\t1e2\t.\tDP=5;END=31\tGT:AD\t1|2:1,2,3,4,5\t1:.\n" \
        + "c1\t20\tq2\tAC\tGT\t33.30\t.\t.\tGT:DP\t./.:.\t0/1\n" \
        + "c1\t10\tq3\tA\t<DEL>\t.\t.\tEND=15\tGT\t.\t0|1\n"
    p["latin.vcf"] = head() + rec("c1", 5, "idé", info="DP=5") + rec("c1", 4, "plain")
    p["empty.vcf"] = head()
    p["dupsamples.vcf"] = head(("B", "B")) + rec("c1", 5, "d1")
    for name, text in p.items():
        (out / name).write_text(text, encoding="utf-8")
    dicts = {
        "ref.dict": "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:1000\tAS:hg38\tM5:0123456789abcdef0123456789abcdef"
                    "\tUR:file:/x.fa\n@SQ\tSN:c2\tLN:1000\n",
        "ref_long.dict": "@SQ\tSN:c1\tLN:1000\n@SQ\tSN:c2\tLN:1000\n@SQ\tSN:c3\tLN:1000\n",
        "ref_short.dict": "@SQ\tSN:c1\tLN:1000\n",
        "ref_swap.dict": "@SQ\tSN:c2\tLN:1000\n@SQ\tSN:c1\tLN:1000\n",
        "ref_len.dict": "@SQ\tSN:c1\tLN:1000\n@SQ\tSN:c2\tLN:999\n",
        "ref_zero.dict": "@SQ\tSN:c1\tLN:0\n@SQ\tSN:c2\tLN:1000\n",
        "ref_alt.dict": "@SQ\tSN:chr1\tLN:1000\tAN:c1,one\n@SQ\tSN:c2\tLN:1000\n",
    }
    for name, text in dicts.items():
        (out / name).write_text(text)
    for name in ("in1.vcf", "in2.vcf"):
        pysam.tabix_compress(str(out / name), str(out / (name + ".gz")), force=True)


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    root = tmp_path_factory.mktemp("sort_vcf")
    probes(root)
    write_shuffled(root / "shuffled1k.vcf", 1000, 18)
    pysam.tabix_compress(str(root / "shuffled1k.vcf"), str(root / "shuffled1k.vcf.gz"), force=True)
    write_shuffled(root / "shuffled600k.vcf", 600_000, 19)
    corpus = build_all(root / "corpus")
    for name in ("calls3.vcf", "truth.vcf", "call.vcf", "calls3.vcf.gz", "nocontigs.vcf"):
        (root / name).write_bytes(corpus[name].read_bytes())
    shards = build_shards(root / "shards")
    for name in ("c1.vcf", "c2.vcf", "c3.vcf", "big.c1.vcf.gz", "big.c2.vcf.gz"):
        (root / name).write_bytes(shards[name].read_bytes())
    return root


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", "SortVcf", *map(str, args), "QUIET=true",
                               "VERBOSITY=ERROR"], env=picard_env(), capture_output=True,
                              text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), "SortVcf", *map(str, args)], capture_output=True,
                          text=True, cwd=cwd)


def equal_files(label, outs):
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


def sort(tmp, inputs, args=(), suffix=".vcf", outcome="equal", says=None, tag=""):
    """Run both tools; compare as the module doc says. Returns the outputs."""
    outs, done = {}, {}
    for side in ("picard", "ours"):
        out = tmp / f"{side}{tag}{suffix}"
        done[side] = run(side, [*(f"I={i}" for i in inputs), f"O={out}", *args])
        outs[side] = out
    label = f"{[Path(str(i)).name for i in inputs]} {list(args)} {suffix}"
    p, o = done["picard"], done["ours"]
    if outcome == "same":
        outcome = "equal" if p.returncode == 0 else "fail"
    if outcome == "fail":
        assert p.returncode != 0, f"{label}: Picard did not fail"
        assert o.returncode != 0, f"{label}: bammetrics did not fail"
        left = [f.name for f in tmp.iterdir() if f.name.startswith(f"ours{tag}")]
        assert not left, f"{label}: bammetrics left {left}"
        if says is not None:
            assert says in p.stderr, f"{label}: Picard said {p.stderr[-1500:]!r}"
            assert says in o.stderr, f"{label}: bammetrics said {o.stderr!r}"
        RESULTS.append((f"SortVcf fail {label}", 1, 1, "both fail"))
        return outs
    assert p.returncode == 0, f"{label}: Picard failed:\n{p.stderr[-800:]}"
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr[-800:]}"
    equal_files(label, outs)
    records = sum(1 for line in vcf_lines(outs["picard"]) if not line.startswith("#"))
    RESULTS.append((f"SortVcf {label}", records, records, "records equal"))
    return outs


def paths(data, *names):
    return [data / name for name in names]


EQUAL = {
    "one": (["in1.vcf"], [], ".vcf"),
    "one_gz": (["in1.vcf"], [], ".vcf.gz"),
    "one_bgz": (["in1.vcf"], [], ".vcf.bgz"),
    "gz_input": (["in1.vcf.gz", "in2.vcf.gz"], [], ".vcf"),
    "ties_two": (["in1.vcf", "in2.vcf"], [], ".vcf"),
    "ties_two_reversed": (["in2.vcf", "in1.vcf"], [], ".vcf"),
    "ties_three": (["in3.vcf", "in1.vcf", "in2.vcf"], [], ".vcf"),
    "ties_spilled": (["in1.vcf", "in2.vcf", "in3.vcf"], ["MAX_RECORDS_IN_RAM=2"], ".vcf"),
    "ties_one_per_run": (["in2.vcf", "in1.vcf"], ["MAX_RECORDS_IN_RAM=1"], ".vcf.gz"),
    "samples_reordered": (["ba.vcf"], [], ".vcf"),
    "samples_mixed_order": (["in1.vcf", "ba.vcf"], [], ".vcf"),
    "sites_only_first": (["sitesonly.vcf", "in1.vcf"], [], ".vcf"),
    "sites_only_first_spilled": (["sitesonly.vcf", "in1.vcf"], ["MAX_RECORDS_IN_RAM=3"], ".vcf"),
    "sites_only_alone": (["sitesonly.vcf"], [], ".vcf.gz"),
    "dictionary_file": (["nodict.vcf"], ["SD=ref.dict"], ".vcf"),
    "dictionary_file_gz": (["nodict.vcf"], ["SD=ref.dict"], ".vcf.gz"),
    "dictionary_file_checks": (["in1.vcf"], ["SD=ref.dict"], ".vcf"),
    "dictionary_zero_length": (["in1.vcf"], ["SD=ref_zero.dict"], ".vcf"),
    "dictionary_alternate_name": (["in1.vcf"], ["SD=ref_alt.dict"], ".vcf"),
    "dictionary_from_first": (["in1.vcf", "nodict.vcf"], [], ".vcf"),
    "dictionary_unknown_length": (["in1.vcf", "c2unk.vcf"], [], ".vcf"),
    "assembly_kept": (["assembly.vcf", "nodict.vcf"], [], ".vcf"),
    "unknown_contig_alone": (["unk1.vcf"], [], ".vcf"),
    "unknown_contig_alone_no_index": (["unk1.vcf"], ["CREATE_INDEX=false"], ".vcf.gz"),
    "info_number_2": (["xa_1.vcf", "xa_2.vcf"], [], ".vcf"),
    "info_number_2_reversed": (["xa_2.vcf", "xa_1.vcf"], [], ".vcf"),
    "info_number_a": (["xa_1.vcf", "xa_a.vcf"], [], ".vcf"),
    "info_number_r": (["xa_r.vcf", "xa_1.vcf"], [], ".vcf"),
    "info_number_g": (["xa_g.vcf", "xa_dot.vcf"], [], ".vcf"),
    "info_integer_float": (["xa_1.vcf", "xa_float.vcf"], [], ".vcf"),
    "info_float_integer": (["xa_float.vcf", "xa_1.vcf"], [], ".vcf"),
    "info_description": (["xa_1.vcf", "xa_desc.vcf"], [], ".vcf"),
    "filter_description": (["filter_lo.vcf", "filter_low.vcf"], [], ".vcf"),
    "plain_keys": (["src1.vcf", "src2.vcf"], [], ".vcf"),
    "version_41": (["v41.vcf", "in1.vcf"], [], ".vcf"),
    "record_shapes": (["records.vcf"], [], ".vcf"),
    "record_shapes_spilled": (["records.vcf"], ["MAX_RECORDS_IN_RAM=1"], ".vcf"),
    "latin": (["latin.vcf"], [], ".vcf"),
    "empty": (["empty.vcf"], [], ".vcf"),
    "empty_gz": (["empty.vcf"], [], ".vcf.gz"),
    "no_index_plain": (["in1.vcf"], ["CREATE_INDEX=false"], ".vcf"),
    "no_index_gz": (["in1.vcf"], ["CREATE_INDEX=false"], ".vcf.gz"),
    "level_0": (["in1.vcf"], ["COMPRESSION_LEVEL=0"], ".vcf.gz"),
    "level_1": (["in1.vcf"], ["COMPRESSION_LEVEL=1"], ".vcf.gz"),
    "level_9": (["in1.vcf"], ["COMPRESSION_LEVEL=9"], ".vcf.gz"),
    "lenient": (["in1.vcf"], ["VALIDATION_STRINGENCY=LENIENT"], ".vcf"),
    "md5_ignored": (["in1.vcf"], ["CREATE_MD5_FILE=true"], ".vcf"),
    # Genotype keys are not checked: htsjdk's genotypes stay unread.
    "format_key_undeclared": (["noformat.vcf"], [], ".vcf"),
    "format_key_undeclared_spilled": (["noformat.vcf"], ["MAX_RECORDS_IN_RAM=1"], ".vcf"),
    "calls3": (["calls3.vcf"], [], ".vcf.gz"),
    "calls3_gz": (["calls3.vcf.gz"], ["MAX_RECORDS_IN_RAM=7"], ".vcf"),
    "truth_call": (["truth.vcf"], [], ".vcf"),
    "call": (["call.vcf"], ["MAX_RECORDS_IN_RAM=5"], ".vcf"),
    "corpus_nocontigs": (["nocontigs.vcf"], ["SD=corpus/ref.dict"], ".vcf"),
    "shards_reversed": (["c3.vcf", "c2.vcf", "c1.vcf"], [], ".vcf.gz"),
    "shuffled_1k": (["shuffled1k.vcf"], [], ".vcf"),
    "shuffled_1k_gz": (["shuffled1k.vcf.gz"], ["MAX_RECORDS_IN_RAM=100"], ".vcf.gz"),
}

FAIL = {
    # bammetrics names the path and the system's error, not htsjdk's sentence.
    "missing_input": (["in1.vcf", "absent.vcf"], [], ".vcf", None),
    "no_dictionary": (["nodict.vcf"], [], ".vcf", "Sequence dictionary was missing or empty"),
    "length_differs": (["in1.vcf", "c2len.vcf"], [], ".vcf", "was found when"),
    "order_differs": (["in1.vcf", "swap.vcf"], [], ".vcf", "was found when"),
    "fewer_contigs": (["in1.vcf", "onlyc1.vcf"], [], ".vcf", "is present in only one dictionary"),
    "dictionary_longer": (["in1.vcf"], ["SD=ref_long.dict"], ".vcf",
                          "is present in only one dictionary"),
    "dictionary_shorter": (["in1.vcf"], ["SD=ref_short.dict"], ".vcf",
                           "is present in only one dictionary"),
    "dictionary_reordered": (["in1.vcf"], ["SD=ref_swap.dict"], ".vcf", "was found when"),
    "dictionary_length": (["in1.vcf"], ["SD=ref_len.dict"], ".vcf", "was found when"),
    "samples_differ": (["in1.vcf", "abc.vcf"], [], ".vcf",
                       "has sample names that don't match the other files."),
    "sites_only_last": (["in1.vcf", "sitesonly.vcf"], [], ".vcf",
                        "has sample names that don't match the other files."),
    "info_string_integer": (["xa_1.vcf", "xa_string.vcf"], [], ".vcf",
                            "Incompatible header types, collision between these two types"),
    "info_flag_integer": (["xa_1.vcf", "xa_flag.vcf"], [], ".vcf",
                          "Incompatible header types, collision between these two types"),
    "format_string_integer": (["xf_int.vcf", "xf_str.vcf"], [], ".vcf",
                              "Incompatible header types, collision between these two types"),
    "missing_info": (["nokey.vcf"], [], ".vcf", "Key FOO found in VariantContext field INFO"),
    "missing_info_lenient": (["nokey.vcf"], ["VALIDATION_STRINGENCY=LENIENT"], ".vcf",
                             "Key FOO found in VariantContext field INFO"),
    "missing_info_lenient_spilled": (["nokey.vcf"],
                                     ["VALIDATION_STRINGENCY=LENIENT", "MAX_RECORDS_IN_RAM=1"],
                                     ".vcf", "Key FOO found in VariantContext field INFO"),
    "missing_filter": (["nofilter.vcf"], [], ".vcf", "found in VariantContext field FILTER"),
    "unknown_contig_two": (["unk2.vcf"], [], ".vcf", 'java.util.Map.get(Object)" is null'),
    "unknown_contig_three": (["unk3.vcf"], [], ".vcf.gz", 'java.util.Map.get(Object)" is null'),
    "unknown_contig_index": (["unk1.vcf"], [], ".vcf.gz", "SAMSequenceDictionary.getSequence"),
    "records_in_ram_0": (["in1.vcf"], ["MAX_RECORDS_IN_RAM=0"], ".vcf",
                         "maxRecordsInRam must be > 0"),
    "records_in_ram_negative": (["in1.vcf"], ["MAX_RECORDS_IN_RAM=-1"], ".vcf",
                                "maxRecordsInRam must be > 0"),
    "txt_output": (["in1.vcf"], [], ".txt", None),
}


@pytest.mark.parametrize("case", sorted(EQUAL))
def test_equal(data, tmp_path, case):
    names, args, suffix = EQUAL[case]
    args = [a.replace("SD=", f"SD={data}/") for a in args]
    sort(tmp_path, paths(data, *names), args, suffix)


@pytest.mark.parametrize("case", sorted(FAIL))
def test_both_fail(data, tmp_path, case):
    names, args, suffix, says = FAIL[case]
    args = [a.replace("SD=", f"SD={data}/") for a in args]
    sort(tmp_path, paths(data, *names), args, suffix, outcome="fail", says=says)


FIXTURES = sorted(
    [p for p in (ROOT / "tests/data/vcf_writer").iterdir() if p.name.endswith((".vcf", ".vcf.gz"))]
    + [p for p in (ROOT / "tests/data/vcf_tools").iterdir() if p.name.endswith(".vcf")]
    + [p for p in (ROOT / "tests/data/vcf_sort").iterdir() if p.name.endswith((".vcf", ".vcf.gz"))]
)


@pytest.mark.parametrize("fixture", FIXTURES, ids=[p.name for p in FIXTURES])
def test_records_in_ram_regimes(tmp_path, fixture):
    """MAX_RECORDS_IN_RAM=2 (every record written, read back, written again) against the
    default (written once), each against Picard: both fail or both write the same file."""
    sort(tmp_path, [fixture], [], ".vcf", outcome="same", tag="_default")
    sort(tmp_path, [fixture], ["MAX_RECORDS_IN_RAM=2"], ".vcf", outcome="same", tag="_two")


def test_duplicate_sample_names(data, tmp_path):
    """Trap 7: Picard writes one sample column header for `B B` and two genotypes."""
    sort(tmp_path, paths(data, "dupsamples.vcf"), [], ".vcf", outcome="same")


def test_big_shards_reversed(data, tmp_path):
    sort(tmp_path, paths(data, "big.c2.vcf.gz", "big.c1.vcf.gz"), [], ".vcf.gz")


def test_600k_records_spill(data, tmp_path):
    """Past the default MAX_RECORDS_IN_RAM: Picard's round trip, two Picard runs of
    parallelSort, whose merge moves records of one place (java_parallel_sort.rs)."""
    sort(tmp_path, paths(data, "shuffled600k.vcf"), [f"TMP_DIR={tmp_path}"], ".vcf.gz")


def test_600k_records_one_run(data, tmp_path):
    """All 600,000 in one parallelSort: equal records leave their input order there too."""
    sort(tmp_path, paths(data, "shuffled600k.vcf"), ["MAX_RECORDS_IN_RAM=1000000"], ".vcf")


def test_ties_in_runs_of_20000(data, tmp_path):
    """Runs over the 8,192 records parallelSort sorts with TimSort: each run's order, then
    the runs merged ties-earlier."""
    sort(tmp_path, paths(data, "shuffled600k.vcf"), ["MAX_RECORDS_IN_RAM=20000"], ".vcf.gz")


def ours(*args):
    return subprocess.run([str(BAMMETRICS), "SortVcf", *map(str, args)], capture_output=True,
                          text=True)


def test_bammetrics_alone(data, tmp_path):
    # A failed run keeps an earlier OUTPUT.
    earlier = tmp_path / "earlier.vcf"
    earlier.write_text("earlier")
    done = ours(f"I={data / 'unk2.vcf'}", f"O={earlier}")
    assert done.returncode == 1, done.stderr
    assert earlier.read_text() == "earlier"
    assert not (tmp_path / "earlier.vcf.idx").exists()
    # An OUTPUT that is an input is refused before the first read (Picard overwrites it).
    copy = tmp_path / "copy.vcf"
    copy.write_bytes((data / "in1.vcf").read_bytes())
    before = copy.read_bytes()
    done = ours(f"I={copy}", f"O={copy}")
    assert done.returncode != 0 and "is an input" in done.stderr, done.stderr
    assert copy.read_bytes() == before
    # A missing BCF input fails as a missing VCF does.
    done = ours(f"I={tmp_path / 'in.bcf'}", f"O={tmp_path / 'x.vcf'}")
    assert done.returncode != 0 and "No such file" in done.stderr, done.stderr
    RESULTS.append(("SortVcf bammetrics alone", 3, 3, "refusals"))


def test_chain_equals_picard(data, tmp_path):
    """The chain step on one VCF writes Picard's file."""
    source = data / "shuffled1k.vcf"
    picard_out = tmp_path / "picard.vcf.gz"
    done = run("picard", [f"I={source}", f"O={picard_out}"])
    assert done.returncode == 0, done.stderr[-800:]
    ours_out = tmp_path / "ours.vcf.gz"
    done = subprocess.run([str(BAMMETRICS), "chain", str(source), "-q", "sort-vcf",
                           "--max-records-in-ram", "100", "-o", str(ours_out)],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    equal_files("chain", {"picard": picard_out, "ours": ours_out})
    RESULTS.append(("SortVcf chain", 1000, 1000, "records equal"))
