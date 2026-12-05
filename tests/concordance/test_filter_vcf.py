"""FilterVcf against Picard 3.5.0 (wave W17).

Truth: compare_vcf's rule with the header rule of vcf_headers.json (vcf_tool_cases.py
compare_files) on every VCF of variant_vcfs.py and types.vcf, the calls3 shards of
vcf_shards.py and the corners of filter_vcf_inputs.py, plain and .vcf.gz output, at the
default thresholds and at the inventory's thresholds, each option alone. A .vcf.gz's
.tbi equals Picard's after inflation, each virtual offset read as an offset of the
inflated VCF (no dictionary: the record contigs only); a plain output's .idx equals Picard's with its URI, size and time masked. Error
parity: both fail and bammetrics leaves no file. bammetrics alone: JAVASCRIPT_FILE, BCF,
input as output, a failed run over an earlier output. The chain's transform writes what
the tool writes.
"""
import gzip
import json
import shutil
import struct
from pathlib import Path

import pytest

from compare import compare_idx, vcf_lines
from conftest import RESULTS
from filter_vcf_inputs import BAD_RECORDS, build
from test_vcf_writer import contigs_of, tabix_regions
from vcf_shards import build_shards
from vcf_tool_cases import INPUTS, bammetrics, compare_files, corpus, ours, picard

TOOL = "FilterVcf"
THRESHOLDS = ["MIN_DP=5", "MIN_GQ=10", "MIN_AB=0.2", "MAX_FS=60", "MIN_QD=2"]
EDGE_INPUTS = ["filter_edges.vcf", "filter_edges.vcf.gz", "ft_line.vcf", "mine_ab.vcf",
               "so.vcf", "so.vcf.gz"]
SHARDS = ["c1.vcf", "c2.vcf.gz", "c3.vcf", "calls3_S1.c1.vcf.gz"]
# Every value the filters can print, over the runs of this module.
SEEN = {"site": set(), "genotype": set()}


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    out = corpus(tmp_path_factory.mktemp("filter_vcf"))
    build(out)
    build_shards(out)
    return out


def run(data, tmp, name, suffix, *args):
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp / f"{side}{suffix}"
        sides[side] = (tool(TOOL, f"I={data / name}", f"O={out}", *args), out)
    return sides


def block_starts(vcf_gz):
    """{compressed offset: uncompressed offset} of each BGZF block of `vcf_gz`."""
    data, starts, at, plain = Path(vcf_gz).read_bytes(), {}, 0, 0
    while at < len(data):
        starts[at] = plain
        size = struct.unpack_from("<H", data, at + 16)[0] + 1
        plain += struct.unpack_from("<I", data, at + size - 4)[0]
        at += size
    return starts


def tbi_shape(tbi, vcf_gz):
    """The .tbi as a tuple, each virtual offset turned into the offset in the inflated
    file: two deflaters give the same index of the same text (BGZF bytes are never
    compared, docs/concordance.md)."""
    data, starts = gzip.decompress(Path(tbi).read_bytes()), block_starts(vcf_gz)
    at = 0

    def take(fmt):
        nonlocal at
        values = struct.unpack_from(fmt, data, at)
        at += struct.calcsize(fmt)
        return values

    def offset(virtual):
        return starts[virtual >> 16] + (virtual & 0xFFFF)

    magic, n_ref, *fields, names_length = take("<4si6ii")
    names = data[at:at + names_length]
    at += names_length
    refs = []
    for _ in range(n_ref):
        bins = []
        for _ in range(take("<i")[0]):
            number, chunks = take("<Ii")
            bins.append((number, [tuple(map(offset, take("<QQ"))) for _ in range(chunks)]))
        intervals = [offset(v) for v in take(f"<{take('<i')[0]}Q")]
        refs.append((bins, intervals))
    return magic, n_ref, fields, names, refs, data[at:]


def collect(path):
    """The FILTER values and genotype FT values of a written VCF."""
    for line in vcf_lines(path):
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        SEEN["site"].add(fields[6])
        if len(fields) > 9:
            keys = fields[8].split(":")
            if "FT" in keys:
                at = keys.index("FT")
                for sample in fields[9:]:
                    values = sample.split(":")
                    if at < len(values):
                        SEEN["genotype"].add(values[at])


def assert_equal(sides, label):
    """Both fail and bammetrics leaves no file, or both write equal files and
    indexes. Returns the record lines written (0 when both fail)."""
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-800:]}"
        assert not oout.exists(), f"{label}: bammetrics left {oout.name}"
        return 0
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    problems = compare_files([(pout, oout)])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    pidx, oidx = Path(f"{pout}.tbi"), Path(f"{oout}.tbi")
    if pidx.exists() or oidx.exists():
        assert pidx.exists() and oidx.exists(), f"{label}: one .tbi"
        assert tbi_shape(pidx, pout) == tbi_shape(oidx, oout), f"{label}: .tbi differs"
        if shutil.which("tabix"):
            contigs = contigs_of(vcf_lines(oout)) or [("c1", 5000)]
            assert tabix_regions(pout, contigs) == tabix_regions(oout, contigs), label
    pidx, oidx = Path(f"{pout}.idx"), Path(f"{oout}.idx")
    if pidx.exists() or oidx.exists():
        assert pidx.exists() and oidx.exists(), f"{label}: one .idx"
        problems = compare_idx(pidx, oidx)
        assert not problems, f"{label}: {problems}"
    collect(oout)
    return len([l for l in vcf_lines(oout) if not l.startswith("#")])


@pytest.mark.parametrize("name", INPUTS + EDGE_INPUTS + SHARDS)
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_default(data, tmp_path, name, suffix):
    lines = assert_equal(run(data, tmp_path, name, suffix), f"{name}{suffix}")
    RESULTS.append((f"FilterVcf {name} -> {suffix}", lines, lines,
                    "every line equal" if lines else "both fail"))


@pytest.mark.parametrize("name", ["calls3.vcf.gz", "types.vcf", "filter_edges.vcf",
                                  "ft_line.vcf", "so.vcf", "c1.vcf", "c2.vcf.gz"])
def test_thresholds(data, tmp_path, name):
    lines = assert_equal(run(data, tmp_path, name, ".vcf", *THRESHOLDS), name)
    assert lines
    RESULTS.append((f"FilterVcf thresholds {name}", lines, lines, "every line equal"))


@pytest.mark.parametrize("args", [
    ["MIN_DP=5"], ["MIN_GQ=10"], ["MIN_AB=0.2"], ["MIN_AB=0.3"], ["MAX_FS=60"], ["MIN_QD=2"],
    ["MAX_FS=8"], ["MIN_QD=1e1"], ["MIN_GQ=10", "MIN_DP=5", "MIN_AB=0.3"],
    ["MAX_FS=60", "MIN_QD=2", "MIN_GQ=10", "MIN_DP=5"],
], ids=" ".join)
def test_each_option(data, tmp_path, args):
    total = 0
    for name in ("calls3.vcf", "filter_edges.vcf.gz"):
        case = tmp_path / name
        case.mkdir()
        total += assert_equal(run(data, case, name, ".vcf.gz", *args), f"{name} {args}")
    RESULTS.append((f"FilterVcf {' '.join(args)}", total, total, "every line equal"))


@pytest.mark.parametrize("args", [
    ["CREATE_INDEX=false"], ["CREATE_MD5_FILE=true"], ["COMPRESSION_LEVEL=0"],
    ["COMPRESSION_LEVEL=9"], ["VALIDATION_STRINGENCY=LENIENT"],
], ids=" ".join)
def test_writer_options(data, tmp_path, args):
    for suffix in (".vcf.gz", ".vcf"):
        case = tmp_path / suffix[1:]
        case.mkdir()
        lines = assert_equal(run(data, case, "calls3.vcf", suffix, *args), f"{args} {suffix}")
        assert lines
        assert not list(case.glob("*.md5")), "Picard's VCF writers write no .md5"
        if "CREATE_INDEX=false" in args:
            assert not list(case.glob("*.tbi")) and not list(case.glob("*.idx"))
    RESULTS.append((f"FilterVcf {' '.join(args)}", lines, lines, "every line equal"))


def test_undeclared_key_written_as_read_under_silent(data, tmp_path):
    lines = assert_equal(run(data, tmp_path, "ps.vcf", ".vcf", "VALIDATION_STRINGENCY=SILENT"),
                         "ps SILENT")
    assert lines
    assert any("GT:DP:GQ:PS" in line for line in vcf_lines(tmp_path / "ours.vcf"))
    RESULTS.append(("FilterVcf undeclared PS SILENT", lines, lines, "every line equal"))


ERRORS = [
    *[(name, ".vcf.gz", []) for name in BAD_RECORDS],
    ("v43.vcf", ".vcf.gz", []),
    ("nc.vcf", ".vcf", []),
    ("nc.vcf", ".vcf", ["CREATE_INDEX=false"]),
    ("badc.vcf", ".vcf", []),
    ("badc.vcf", ".vcf", ["CREATE_INDEX=false"]),
    ("filter_edges.vcf", ".txt", []),
    ("missing.vcf", ".vcf", []),
    ("ps.vcf", ".vcf", []),
    ("ps.vcf", ".vcf.gz", ["CREATE_INDEX=false"]),
    ("unsorted.vcf", ".vcf.gz", []),
    ("filter_edges.vcf", ".vcf", ["MIN_GQ=1.5"]),
    ("filter_edges.vcf", ".vcf", ["MIN_AB=x"]),
    ("filter_edges.vcf", ".vcf.gz", ["COMPRESSION_LEVEL=10"]),
]


@pytest.mark.parametrize("case", range(len(ERRORS)), ids=lambda i: " ".join(
    [ERRORS[i][0], ERRORS[i][1], *ERRORS[i][2]]))
def test_error_parity(data, tmp_path, case):
    name, suffix, args = ERRORS[case]
    sides = run(data, tmp_path, name, suffix, *args)
    assert sides["picard"][0].returncode != 0, sides["picard"][0].stderr[-800:]
    assert assert_equal(sides, f"{name} {suffix} {args}") == 0
    assert not [p for p in tmp_path.iterdir() if p.name.startswith("ours")]
    RESULTS.append((f"FilterVcf error {name}{suffix} {' '.join(args)}", 1, 1, "both fail"))


@pytest.mark.parametrize("name", ["nc.vcf.gz", "badc.vcf.gz", "nc.vcf", "c2_first.vcf"])
def test_no_dictionary_gz_runs(data, tmp_path, name):
    """A .vcf.gz needs no ##contig line and checks no contig name; its .tbi lists the
    record contigs."""
    lines = assert_equal(run(data, tmp_path, name, ".vcf.gz"), name)
    assert lines
    RESULTS.append((f"FilterVcf {name} -> .vcf.gz", lines, lines, "every line equal, .tbi equal"))


def test_inventory_lines(data, tmp_path):
    """The header lines vcf_headers.json says FilterVcf adds, in both variants."""
    entry = next(e for e in json.loads((Path(__file__).parent / "vcf_headers.json").read_text())
                 if e["tool"] == TOOL)
    for variant in [entry] + entry["variants"]:
        args = [a for a in variant["picard_args"] if not a.startswith(("I=", "O="))]
        case = tmp_path / variant.get("label", "default")
        case.mkdir()
        sides = run(data, case, "calls3.vcf.gz", ".vcf", *args)
        assert assert_equal(sides, str(args))
        header = [l for l in vcf_lines(case / "ours.vcf") if l.startswith("##")]
        for line in variant["added"]:
            assert line in header, line
        for rewritten in variant["rewritten"]:
            assert rewritten["output"] in header
    RESULTS.append(("FilterVcf inventory", 2, 2, "added and rewritten lines present"))


def test_values_are_distinct():
    """Every site filter, both genotype filters and their pair were written (runs
    above in this module)."""
    if not SEEN["site"]:
        pytest.skip("runs after the comparisons")
    sites = {name for value in SEEN["site"] for name in value.split(";")}
    for name in ("PASS", "AllGtsFiltered", "AlleleBalance", "StrandBias", "LowQD"):
        assert name in sites, (name, sorted(SEEN["site"]))
    for value in ("PASS", "LowGQ", "LowDP", "LowDP;LowGQ"):
        assert value in SEEN["genotype"], (value, sorted(SEEN["genotype"]))
    RESULTS.append(("FilterVcf distinct values", len(sites), len(sites), "every filter seen"))


def test_bammetrics_refusals(data, tmp_path):
    """JAVASCRIPT_FILE is an unknown option (D16); a BCF 2.2 fails with htsjdk's version sentence; an output
    that is the input is refused; a failed run keeps an earlier output."""
    for args in (["JAVASCRIPT_FILE=x.js"], ["JS=x.js"]):
        done = ours(TOOL, f"I={data / 'calls3.vcf'}", f"O={tmp_path / 'j.vcf'}", *args)
        assert done.returncode != 0 and "Unrecognized option" in done.stderr, done.stderr
    bcf = tmp_path / "in.bcf"
    bcf.write_bytes(b"BCF\2\2")
    done = ours(TOOL, f"I={bcf}", f"O={tmp_path / 'o.vcf'}")
    assert done.returncode != 0 and "BCF2Codec can only process BCF2 files with minor version = 1" in done.stderr, done.stderr
    assert not (tmp_path / "o.vcf").exists()
    same = tmp_path / "same.vcf"
    shutil.copy(data / "calls3.vcf", same)
    before = same.read_bytes()
    assert ours(TOOL, f"I={same}", f"O={same}", "CREATE_INDEX=false").returncode != 0
    assert same.read_bytes() == before
    earlier = tmp_path / "earlier.vcf"
    earlier.write_text("earlier")
    assert ours(TOOL, f"I={data / 'fs_dot.vcf'}", f"O={earlier}").returncode != 0
    assert earlier.read_text() == "earlier"
    assert not Path(f"{earlier}.idx").exists()
    RESULTS.append(("FilterVcf refusals", 7, 7, "refused, files kept"))


@pytest.mark.parametrize("name", ["calls3.vcf.gz", "filter_edges.vcf", "types.vcf.gz"])
def test_chain_equals_the_tool(data, tmp_path, name):
    """chain X filter-vcf ... write r.vcf --index writes Picard's file and .idx; -o
    r.vcf.gz writes Picard's records (its .tbi takes the header's ##contig lines)."""
    flags = ["--min-gq", "10", "--min-dp", "5", "--min-ab", "0.3"]
    p = picard(TOOL, f"I={data / name}", f"O={tmp_path / 'p.vcf'}", "MIN_GQ=10", "MIN_DP=5",
               "MIN_AB=0.3")
    chained = bammetrics("chain", str(data / name), "-q", "filter-vcf", *flags, "write",
                         str(tmp_path / "r.vcf"), "--index")
    assert p.returncode == 0 and chained.returncode == 0, (p.stderr[-800:], chained.stderr)
    assert (tmp_path / "p.vcf").read_bytes() == (tmp_path / "r.vcf").read_bytes()
    assert not compare_idx(tmp_path / "p.vcf.idx", tmp_path / "r.vcf.idx")
    gz = bammetrics("chain", str(data / name), "-q", "filter-vcf", *flags, "-o",
                    str(tmp_path / "r.vcf.gz"))
    assert gz.returncode == 0, gz.stderr
    assert not compare_files([(tmp_path / "p.vcf", tmp_path / "r.vcf.gz")])
    RESULTS.append((f"FilterVcf chain {name}", 2, 2, "chained equals Picard"))
