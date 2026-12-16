"""The tribble .idx beside a plain VCF against Picard 3.5.0 (wave W17, docs/07 decision D238
as amended).

Truth: compare_idx (compare.py): each .idx with its URI, file size and time masked, every
other byte equal to Picard's for the same VCF bytes; ours names its own file's size and
URI. Writers: the chain's `write r.vcf --index` against VcfFormatConverter CREATE_INDEX=true
on the calls3 shards of vcf_shards.py (the 200,000-record shards give interval trees of
thousands of nodes, the sparse c2 a linear index), plain and bgzip sources; SplitVcfs and
MakeSitesOnlyVcf under their default CREATE_INDEX with plain outputs on every input of
vcf_tool_cases.py; records out of order (htsjdk indexes them without a failure); a REF of
2,500 bases (bins merged). Error parity: a header with no ##contig line fails both.
"""
import subprocess

import pytest

from compare import compare_idx, idx_header
from conftest import RESULTS
from run_picard import picard_env
from vcf_shards import build_shards
from vcf_tool_cases import INPUTS, bammetrics, corpus, files_in, ours, picard

SHARDS = ["c1.vcf", "c2.vcf", "c3.vcf", "calls3_S1.c1.vcf", "calls3_S1.c2.vcf", "big.c1.vcf",
          "big.c2.vcf"]
HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")


def site(contig, pos, ref="A", alt="G"):
    return f"{contig}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n"


EXTRA = {
    "unsorted.vcf": HEADER + "".join(site(c, p) for c, p in
                                     [("c1", 500), ("c1", 100), ("c2", 50), ("c1", 4000),
                                      ("c1", 20)]),
    "long_ref.vcf": HEADER + "".join([site("c1", p) for p in range(100, 5000, 97)]
                                     + [site("c1", 4990, "A" * 2500, "A")]
                                     + [site("c2", p) for p in range(10, 3000, 400)]),
    "nocontigs.vcf": "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     + site("c1", 10),
}


@pytest.fixture(scope="module")
def shards(tmp_path_factory):
    files = build_shards(tmp_path_factory.mktemp("idx_shards"))
    extra = tmp_path_factory.mktemp("idx_extra")
    for name, text in EXTRA.items():
        (extra / name).write_text(text)
        files[name] = extra / name
    return files


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return corpus(tmp_path_factory.mktemp("idx_corpus"))


def converter(src, out):
    return subprocess.run(["picard", "VcfFormatConverter", f"I={src}", f"O={out}",
                           "CREATE_INDEX=true", "REQUIRE_INDEX=false", "QUIET=true"],
                          env=picard_env(), capture_output=True, text=True)


def assert_same_idx(picard_vcf, ours_vcf, label):
    problems = compare_idx(f"{picard_vcf}.idx", f"{ours_vcf}.idx")
    assert not problems, f"{label}:\n  " + "\n  ".join(problems)
    return idx_header((ours_vcf.parent / f"{ours_vcf.name}.idx").read_bytes())["type"]


@pytest.mark.parametrize("name", SHARDS + ["unsorted.vcf", "long_ref.vcf"])
@pytest.mark.parametrize("source", ["plain", "bgzf"])
def test_write_step(shards, tmp_path, name, source):
    """`chain SRC write r.vcf --index` against VcfFormatConverter: the VCF bytes and the
    masked .idx equal."""
    src = shards[name]
    if source == "bgzf":
        if name + ".gz" not in shards:
            pytest.skip("no bgzip form")
        src = shards[name + ".gz"]
    p_out, o_out = tmp_path / "picard.vcf", tmp_path / "ours.vcf"
    p = converter(src, p_out)
    assert p.returncode == 0, p.stderr[-1500:]
    o = bammetrics("chain", str(src), "-q", "write", str(o_out), "--index")
    assert o.returncode == 0, o.stderr
    assert p_out.read_bytes() == o_out.read_bytes(), name
    kind = assert_same_idx(p_out, o_out, f"{name} {source}")
    RESULTS.append((f"tribble .idx write {name} {source}", 1, 1, f"index equal, type {kind}"))


def test_no_dictionary_fails_both(shards, tmp_path):
    src = shards["nocontigs.vcf"]
    p = converter(src, tmp_path / "picard.vcf")
    o = bammetrics("chain", str(src), "-q", "write", str(tmp_path / "ours.vcf"), "--index")
    assert p.returncode != 0 and o.returncode != 0, (p.stderr[-500:], o.stderr)
    assert "sequence dictionary must be available" in p.stderr
    assert "sequence dictionary must be available" in o.stderr
    assert not (tmp_path / "ours.vcf").exists() and not (tmp_path / "ours.vcf.idx").exists()
    RESULTS.append(("tribble .idx without a dictionary", 1, 1, "both fail"))


@pytest.mark.parametrize("name", INPUTS)
def test_split_vcfs_default_index(data, tmp_path, name):
    """SplitVcfs with plain outputs under the default CREATE_INDEX: an .idx beside each."""
    sides = {}
    for side, run in (("picard", picard), ("ours", ours)):
        directory = tmp_path / side
        directory.mkdir()
        sides[side] = (run("SplitVcfs", f"I={data / name}",
                           f"SNP_OUTPUT={directory / 'snp.vcf'}",
                           f"INDEL_OUTPUT={directory / 'indel.vcf'}", "STRICT=false"), directory)
    (p, pd), (o, od) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{name}: Picard failed, bammetrics did not"
        assert files_in(od) == [], f"{name}: bammetrics left {files_in(od)}"
        RESULTS.append((f"tribble .idx SplitVcfs {name} both fail", 1, 1, "both fail"))
        return
    assert o.returncode == 0, o.stderr
    assert files_in(od) == ["indel.vcf", "indel.vcf.idx", "snp.vcf", "snp.vcf.idx"], files_in(od)
    for kind in ("snp", "indel"):
        assert (pd / f"{kind}.vcf").read_bytes() == (od / f"{kind}.vcf").read_bytes()
        assert_same_idx(pd / f"{kind}.vcf", od / f"{kind}.vcf", f"{name} {kind}")
    RESULTS.append((f"tribble .idx SplitVcfs {name}", 2, 2, "both indexes equal"))


@pytest.mark.parametrize("name", INPUTS)
def test_make_sites_only_vcf_default_index(data, tmp_path, name):
    p_out, o_out = tmp_path / "picard.vcf", tmp_path / "ours.vcf"
    p = picard("MakeSitesOnlyVcf", f"I={data / name}", f"O={p_out}")
    o = ours("MakeSitesOnlyVcf", f"I={data / name}", f"O={o_out}")
    if p.returncode != 0:
        assert o.returncode != 0, f"{name}: Picard failed, bammetrics did not"
        assert not o_out.exists() and not (tmp_path / "ours.vcf.idx").exists()
        RESULTS.append((f"tribble .idx MakeSitesOnlyVcf {name} both fail", 1, 1, "both fail"))
        return
    assert o.returncode == 0, o.stderr
    assert p_out.read_bytes() == o_out.read_bytes(), name
    assert_same_idx(p_out, o_out, name)
    RESULTS.append((f"tribble .idx MakeSitesOnlyVcf {name}", 1, 1, "index equal"))
