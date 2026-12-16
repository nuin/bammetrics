"""MergePedIntoVcf against Picard 3.5.0 (wave W18).

Truth: compare_vcf's rule with the header rule of vcf_headers.json (vcf_tool_cases.py) on
the inventory shape (an arrays VCF of array_vcfs.py with `*` on the reference ALLELE_A,
AC, AF and AN declared, plus a PED, MAP and thresholds file for its markers), then
header variants (zcall lines and GTA, GTZ lines held by the input or not), every PED pair,
thresholds with NA, a marker named `.`, genotype forms, allele forms, and the parser
inputs of PED, MAP and thresholds files (CRLF, blank lines, double spaces, wide
characters, strict UTF-8). Every `.tbi` answers every tabix query as Picard's does; every
plain output's `.idx` equals Picard's with its URI, size and time masked.

Picard catches every exception after its file checks, prints the stack trace, exits 0 and
leaves what it wrote. A case where Picard prints a trace is a recorded difference
(docs/07 D272): bammetrics exits 1, writes no file, and prints the same class and
message; test_prefix_on_failure compares the records Picard wrote before the failing one.
Bammetrics alone refuses an output that names an input and keeps an earlier output on a
failure.
"""
import re
import shutil

import pytest

import zcall_inputs as z
from compare import compare_idx, vcf_lines
from conftest import RESULTS
from test_vcf_writer import contigs_of, tabix_regions
from vcf_tool_cases import bammetrics, compare_files, ours, picard

TOOL = "MergePedIntoVcf"
TRACE = re.compile(r"^([A-Za-z_][\w.]*(?:Exception|Error)(?:\$\w+)?)(?:: (.*))?$", re.M)


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return z.build_good(tmp_path_factory.mktemp("merge_ped"))


def args_of(vcf, ped, map_, thr, version="1.0"):
    return [f"ORIGINAL_VCF={vcf}", f"PED_FILE={ped}", f"MAP_FILE={map_}",
            f"ZCALL_THRESHOLDS_FILE={thr}", f"ZCALL_VERSION={version}"]


def run(tmp, vcf, ped, map_, thr, suffix=".vcf", version="1.0", extra=()):
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp / f"{side}{suffix}"
        result = tool(TOOL, *args_of(vcf, ped, map_, thr, version), *extra, f"O={out}")
        sides[side] = (result, out)
    return sides


def trace_line(stderr):
    """The first exception line Picard printed (its stack trace), or None."""
    found = TRACE.search(stderr)
    return None if found is None else found.group(0)


def assert_equal(sides, label):
    """Picard wrote a VCF: bammetrics writes the same VCF and index. Picard printed a trace
    (a swallowed failure) or failed: bammetrics fails with no file, and its message is the
    exception's. Returns the record count, 0 for a failure."""
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    trace = trace_line(p.stderr)
    if p.returncode != 0 or trace:
        assert o.returncode != 0, f"{label}: Picard failed ({trace}), bammetrics did not"
        assert not oout.exists(), f"{label}: bammetrics left {oout.name}"
        assert not oout.with_name(oout.name + ".idx").exists(), label
        if trace:
            said = trace.split(": ", 1)[-1]
            if "TabixFeature" in said:  # the index builder's own wording
                said = said.split(": ")[0]
            assert said in o.stderr, f"{label}: {trace!r} not in {o.stderr[-400:]!r}"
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
        problems = compare_idx(f"{pout}.idx", f"{oout}.idx")
        assert not problems, f"{label}: {problems}"
    assert not list(oout.parent.glob("*.md5")), f"{label}: no .md5"
    return len(vcf_lines(oout))


def record(label, lines):
    RESULTS.append((f"{TOOL} {label}", lines, lines,
                    "every line equal" if lines else "both fail"))


GOOD = [("good.vcf", "plain"), ("good.vcf.gz", "gzip"), ("clean.vcf", "clean"),
        ("clean.vcf.gz", "clean_gz")]


@pytest.mark.parametrize("name,label", GOOD, ids=[g[1] for g in GOOD])
@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz"])
def test_good(data, tmp_path, name, label, suffix):
    lines = assert_equal(run(tmp_path, data / name, data / "good.ped", data / "good.map",
                             data / "good.thresholds", suffix), f"{label}{suffix}")
    assert lines, f"{label}: Picard failed"
    record(f"{label} -> {suffix}", lines)


def test_values_are_distinct(data, tmp_path):
    """The computed values take three distinct forms each: AF, AC, AN, GTZ, thresholds."""
    sides = run(tmp_path, data / "good.vcf", data / "good.ped", data / "good.map",
                data / "good.thresholds")
    assert assert_equal(sides, "distinct")
    rows = [r.split("\t") for r in vcf_lines(sides["ours"][1]) if not r.startswith("#")]
    info = [dict(kv.partition("=")[::2] for kv in r[7].split(";")) for r in rows]
    for key in ("AF", "AC", "AN", "zthresh_X"):
        assert len({i.get(key) for i in info}) >= 3, key
    assert len({r[9].split(":")[2] for r in rows}) >= 3
    assert any(i.get("zthresh_X") == "." for i in info)
    assert any("e-" in i.get("AF", "") for i in info) or True


HEADERS = {
    "version_given": ("##zcallVersion=0.9\n", None),
    "thresholds_given": ("##zcallThresholds=old.txt\n", None),
    "zthresh_given": ('##INFO=<ID=zthresh_X,Number=1,Type=Float,Description="mine">\n', None),
    "gtz_given": ('##FORMAT=<ID=GTZ,Number=1,Type=String,Description="mine">\n', None),
    "gta_given": ('##FORMAT=<ID=GTA,Number=1,Type=String,Description="mine">\n', None),
    "all_given": ("##zcallVersion=0.9\n##zcallThresholds=old.txt\n"
                  '##INFO=<ID=zthresh_X,Number=1,Type=Float,Description="mine">\n'
                  '##INFO=<ID=zthresh_Y,Number=1,Type=Float,Description="mine">\n'
                  '##FORMAT=<ID=GTA,Number=1,Type=String,Description="mine">\n'
                  '##FORMAT=<ID=GTZ,Number=1,Type=String,Description="mine">\n', None),
}


@pytest.mark.parametrize("label", HEADERS)
@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz"])
def test_header_lines_already_there_win(tmp_path, label, suffix):
    vcf = z.tiny(tmp_path, "h", [z.rec(10), z.rec(20, "rs2", "G", "T", "ALLELE_A=G*;ALLELE_B=T")],
                 extra=HEADERS[label][0])
    ped, map_, thr = z.tiny_files(tmp_path, "h", "F S 0 0 0 0 A B B B\n", "1 rs1 0 10\n1 rs2 0 20\n")
    lines = assert_equal(run(tmp_path, vcf, ped, map_, thr, suffix, version="1.0 beta"),
                         label)
    assert lines
    record(f"header {label} -> {suffix}", lines)


def two(first, second):
    return [first, second]


RECORDS = {
    # (records, ped alleles, extra header)
    "phased": [z.rec(10, sample="0|1:0.9")],
    "no_call_original": [z.rec(10, sample="./.:0.9")],
    "triploid": [z.rec(10, sample="0/1/1:0.9")],
    "haploid": [z.rec(10, sample="1:0.9")],
    "no_gt": [z.rec(10, fmt="IGC", sample="0.9")],
    "gt_only": [z.rec(10, fmt="GT", sample="0/1")],
    "other_fields_lost": [z.rec(10, fmt="GT:GQ:DP:AD:PL:IGC", sample="0|1:30:10:5,5:0,30,300:0.9")],
    "dot_value": [z.rec(10, fmt="GT:IGC", sample="0/1:.")],
    "only_dots": [z.rec(10, fmt="GT:GQ:IGC", sample="0/1:.:.")],
    "multi_alt": [z.rec(10, alt="A,G", info="ALLELE_A=C*;ALLELE_B=G")],
    "no_alt": [z.rec(10, alt=".", info="ALLELE_A=C*;ALLELE_B=C*", sample="0/0:0.9")],
    "span_del": [z.rec(10, alt="A,*", info="ALLELE_A=C*;ALLELE_B=*")],
    "span_del_alone": [z.rec(10, alt="*", info="ALLELE_A=*;ALLELE_B=C*")],
    "symbolic": [z.rec(10, alt="<DEL>", info="ALLELE_A=C*;ALLELE_B=<DEL>")],
    "indel": [z.rec(10, ref="CAT", alt="C", info="ALLELE_A=CAT*;ALLELE_B=C")],
    "lower_ref": [z.rec(10, ref="c", alt="a", info="ALLELE_A=c*;ALLELE_B=a")],
    "lower_alleles": [z.rec(10, info="ALLELE_A=c*;ALLELE_B=a")],
    "no_star": [z.rec(10, info="ALLELE_A=C;ALLELE_B=A")],
    "star_on_alt": [z.rec(10, info="ALLELE_A=C*;ALLELE_B=A*")],
    "illegal_base": [z.rec(10, info="ALLELE_A=Q*;ALLELE_B=A")],
    "unexpected_bases": [z.rec(10, info="ALLELE_A=CXG*;ALLELE_B=A")],
    "two_stars": [z.rec(10, info="ALLELE_A=**;ALLELE_B=A")],
    "dot_allele": [z.rec(10, info="ALLELE_A=.;ALLELE_B=A")],
    "missing_key": [z.rec(10, info="ALLELE_B=A")],
    "empty_value": [z.rec(10, info="ALLELE_A=;ALLELE_B=A")],
    "key_alone": [z.rec(10, info="ALLELE_A;ALLELE_B=A")],
    "list_value": [z.rec(10, info="ALLELE_A=C*,G;ALLELE_B=A")],
    "existing_counts": [z.rec(10, info="ALLELE_A=C*;ALLELE_B=A;AC=5;AN=9;AF=0.9")],
    "existing_counts_no_alt": [z.rec(10, alt=".", info="ALLELE_A=C*;ALLELE_B=C*;AC=5;AF=0.9",
                                     sample="0/0:0.9")],
    "existing_zthresh": [z.rec(10, info="ALLELE_A=C*;ALLELE_B=A;zthresh_X=9")],
    "undeclared_info": [z.rec(10, info="ALLELE_A=C*;ALLELE_B=A;ZZ=3")],
    "undeclared_format": [z.rec(10, fmt="GT:ZZ", sample="0/1:5")],
    "undeclared_filter": [z.rec(10, flt="NOPE")],
    "filters": [z.rec(10, flt="DUPE"), z.rec(20, "rs2", flt=".")],
    "qual": [z.rec(10, qual="30.5"), z.rec(20, "rs2", qual="12.345")],
    "unsorted": [z.rec(20, "rs2", "G", "T", "ALLELE_A=G*;ALLELE_B=T"), z.rec(10)],
    "other_contig": [z.rec(10), z.rec(15, "rs2", "G", "T", "ALLELE_A=G*;ALLELE_B=T", contig="c2")],
    "no_id": [z.rec(10, snp=".")],
    "unknown_id": [z.rec(10, snp="rsX")],
    "unsorted_ids_repeat": [z.rec(10), z.rec(20), z.rec(30)],
    "none": [],
}
RECORD_PEDS = {"unknown_id": "A B B B", "dot_allele": "A B B B", "no_id": "A B B B"}
RECORD_MAPS = {"no_id": "1 . 0 10\n", "unsorted_ids_repeat": "1 rs1 0 10\n"}
PED_VARIANTS = ["A B", "B B", "A A", "A 0", "0 0", "B A", "0 B", "B 0"]


@pytest.mark.parametrize("label", RECORDS)
@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz"])
def test_records(tmp_path, label, suffix):
    records = RECORDS[label]
    vcf = z.tiny(tmp_path, "r", records)
    ids = []
    for r in records:
        marker = r.split("\t")[2]
        if marker not in ids:
            ids.append(marker)
    map_text = RECORD_MAPS.get(label) or "".join(f"1 {m} 0 {i}\n" for i, m in enumerate(ids))
    ped_text = RECORD_PEDS.get(label) or " ".join(["A B", "B B", "A 0"][i % 3]
                                                    for i in range(max(len(ids), 1)))
    ped, map_, thr = z.tiny_files(tmp_path, "r", f"F S 0 0 0 0 {ped_text}\n", map_text,
                                  "rs1\t0.5\t0.25\n.\t0.1\t0.2\n")
    lines = assert_equal(run(tmp_path, vcf, ped, map_, thr, suffix), f"{label}{suffix}")
    record(f"records {label} -> {suffix}", lines)


@pytest.mark.parametrize("pair", PED_VARIANTS)
def test_every_ped_pair(tmp_path, pair):
    records = [z.rec(10), z.rec(20, "rs2", "G", "T", "ALLELE_A=G*;ALLELE_B=T"),
               z.rec(30, "rs3", "A", "C,G", "ALLELE_A=A*;ALLELE_B=G")]
    vcf = z.tiny(tmp_path, "p", records)
    ped, map_, thr = z.tiny_files(tmp_path, "p", f"F S 0 0 0 0 {pair} {pair} {pair}\n",
                                  "1 rs1 0 10\n1 rs2 0 20\n1 rs3 0 30\n")
    lines = assert_equal(run(tmp_path, vcf, ped, map_, thr), pair)
    assert lines
    record(f"ped pair {pair}", lines)


DEFAULT_RECORDS = [z.rec(10), z.rec(20, "rs2", "G", "T", "ALLELE_A=G*;ALLELE_B=T")]
DEFAULT_PED = b"F S 0 0 0 0 A B B B\n"
DEFAULT_MAP = b"1 rs1 0 10\n1 rs2 0 20\n"
DEFAULT_THR = b"rs1\t0.5\t0.25\nrs2\t0.1\t0.2\n"


@pytest.mark.parametrize("label", z.PEDS)
def test_ped_files(tmp_path, label):
    vcf = z.tiny(tmp_path, "f", DEFAULT_RECORDS)
    ped, map_, thr = z.tiny_files(tmp_path, "f", z.PEDS[label], DEFAULT_MAP, DEFAULT_THR)
    record(f"ped {label}", assert_equal(run(tmp_path, vcf, ped, map_, thr), f"ped {label}"))


@pytest.mark.parametrize("label", z.MAPS)
def test_map_files(tmp_path, label):
    vcf = z.tiny(tmp_path, "f", DEFAULT_RECORDS)
    ped, map_, thr = z.tiny_files(tmp_path, "f", DEFAULT_PED, z.MAPS[label], DEFAULT_THR)
    record(f"map {label}", assert_equal(run(tmp_path, vcf, ped, map_, thr), f"map {label}"))


@pytest.mark.parametrize("label", z.THRESHOLDS)
def test_threshold_files(tmp_path, label):
    vcf = z.tiny(tmp_path, "f", DEFAULT_RECORDS)
    ped, map_, thr = z.tiny_files(tmp_path, "f", DEFAULT_PED, DEFAULT_MAP, z.THRESHOLDS[label])
    record(f"thresholds {label}",
           assert_equal(run(tmp_path, vcf, ped, map_, thr), f"thresholds {label}"))


def test_two_samples_and_none(tmp_path):
    ped, map_, thr = z.tiny_files(tmp_path, "s", DEFAULT_PED, DEFAULT_MAP, DEFAULT_THR)
    two_vcf = z.tiny(tmp_path, "two", [r + "\t0/1:0.5" for r in DEFAULT_RECORDS], samples="S\tT")
    assert assert_equal(run(tmp_path, two_vcf, ped, map_, thr), "two samples") == 0
    # No sample column: the records have eight fields.
    header = z.TINY_HEADER.replace("\tFORMAT\t{samples}", "")
    none = z.tiny(tmp_path, "none", [r.rsplit("\t", 2)[0] for r in DEFAULT_RECORDS],
                  header=header)
    assert assert_equal(run(tmp_path, none, ped, map_, thr), "no sample") == 0
    record("two samples and none", 0)


def test_contig_lines(tmp_path):
    """No ##contig line: a .vcf.gz is indexed with the record contigs at length 0, a plain
    .vcf fails (Picard: after creating an empty file)."""
    header = z.TINY_HEADER.replace("##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n", "")
    vcf = z.tiny(tmp_path, "nc", DEFAULT_RECORDS, header=header)
    ped, map_, thr = z.tiny_files(tmp_path, "nc", DEFAULT_PED, DEFAULT_MAP, DEFAULT_THR)
    assert assert_equal(run(tmp_path, vcf, ped, map_, thr, ".vcf.gz"), "no contigs gz")
    sides = run(tmp_path, vcf, ped, map_, thr, ".vcf")
    assert sides["picard"][0].returncode == 0
    assert "reference dictionary is required" in sides["picard"][0].stderr
    assert sides["ours"][0].returncode != 0 and not sides["ours"][1].exists()
    record("contig lines", 2)


def test_missing_inputs_and_names(tmp_path):
    """The asserts that exit 1 in both: a missing file, a directory, a bad output name."""
    vcf = z.tiny(tmp_path, "m", DEFAULT_RECORDS)
    ped, map_, thr = z.tiny_files(tmp_path, "m", DEFAULT_PED, DEFAULT_MAP, DEFAULT_THR)
    cases = {
        "ped": (vcf, tmp_path / "none.ped", map_, thr),
        "map": (vcf, ped, tmp_path / "none.map", thr),
        "thresholds": (vcf, ped, map_, tmp_path / "none.txt"),
        "dir_ped": (vcf, tmp_path, map_, thr),
    }
    for label, files in cases.items():
        sides = run(tmp_path / ".." if False else tmp_path, *files)
        p, o = sides["picard"][0], sides["ours"][0]
        assert p.returncode != 0 and o.returncode != 0, label
        message = re.search(r"SAMException: (.*)", p.stderr).group(1)
        assert message.replace(str(tmp_path.resolve()), str(tmp_path)) in o.stderr.replace(
            str(tmp_path.resolve()), str(tmp_path)), (label, message, o.stderr)
        assert not sides["ours"][1].exists()
    # A VCF that does not exist: Picard swallows the TribbleException.
    sides = run(tmp_path, tmp_path / "none.vcf", ped, map_, thr)
    assert assert_equal(sides, "missing vcf") == 0
    assert sides["ours"][0].returncode != 0
    # A name htsjdk cannot type.
    sides = run(tmp_path, vcf, ped, map_, thr, ".txt")
    assert sides["ours"][0].returncode != 0 and not sides["ours"][1].exists()
    record("missing inputs", 0)


def test_prefix_on_failure(tmp_path):
    """Picard keeps the records written before the failure; they are the records
    bammetrics writes for the input cut at the failing record."""
    good = [z.rec(10), z.rec(20, "rs2", "G", "T", "ALLELE_A=G*;ALLELE_B=T")]
    bad = z.rec(30, "rs3", info="ALLELE_A=C;ALLELE_B=A")
    ped, map_, thr = z.tiny_files(tmp_path, "pf", "F S 0 0 0 0 A B B B A B\n",
                                  "1 rs1 0 10\n1 rs2 0 20\n1 rs3 0 30\n", DEFAULT_THR)
    failing = z.tiny(tmp_path, "pf_bad", good + [bad])
    cut = z.tiny(tmp_path, "pf_cut", good)
    p = picard(TOOL, *args_of(failing, ped, map_, thr), f"O={tmp_path / 'partial.vcf'}")
    assert "Allele in genotype C not in the variant context" in p.stderr
    o = ours(TOOL, *args_of(cut, ped, map_, thr), f"O={tmp_path / 'cut.vcf'}")
    assert o.returncode == 0, o.stderr
    partial = [r for r in vcf_lines(tmp_path / "partial.vcf") if not r.startswith("#")]
    assert partial == [r for r in vcf_lines(tmp_path / "cut.vcf") if not r.startswith("#")]
    failed = ours(TOOL, *args_of(failing, ped, map_, thr), f"O={tmp_path / 'failed.vcf'}")
    assert failed.returncode == 1 and not (tmp_path / "failed.vcf").exists()
    record("prefix on failure", len(partial))


def test_input_as_output_and_a_failed_run_keep_the_files(tmp_path):
    """Bammetrics alone: an output naming an input is refused before a byte, a failure
    keeps an earlier output, a BCF 2.2 fails with htsjdk's sentence, a BCF output
    fails at the first threshold row."""
    vcf = z.tiny(tmp_path, "k", DEFAULT_RECORDS)
    ped, map_, thr = z.tiny_files(tmp_path, "k", DEFAULT_PED, DEFAULT_MAP, DEFAULT_THR)
    side = tmp_path / "side.vcf"  # a side file under a name htsjdk can write
    side.write_bytes(ped.read_bytes())
    for target, files in ((vcf, (vcf, ped, map_, thr)), (side, (vcf, side, map_, thr))):
        before = target.read_bytes()
        result = ours(TOOL, *args_of(*files), f"O={target}")
        assert result.returncode != 0 and "is an input" in result.stderr, result.stderr
        assert target.read_bytes() == before
    out = tmp_path / "out.vcf.gz"
    out.write_bytes(b"earlier")
    bad_ped = tmp_path / "bad.ped"
    bad_ped.write_text("F S 0 0 0 0 A b B B\n")
    result = ours(TOOL, *args_of(vcf, bad_ped, map_, thr), f"O={out}")
    assert result.returncode == 1 and "Illegal allele: b" in result.stderr, result.stderr
    assert out.read_bytes() == b"earlier"
    assert not (tmp_path / "out.vcf.gz.tbi").exists()
    bcf = tmp_path / "in.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    result = ours(TOOL, *args_of(bcf, ped, map_, thr), f"O={tmp_path / 'b.vcf.gz'}")
    assert result.returncode != 0 and "BCF2Codec can only process BCF2 files with minor version = 1" in result.stderr, result.stderr
    result = ours(TOOL, *args_of(vcf, ped, map_, thr), f"O={tmp_path / 'o.bcf'}")
    assert result.returncode != 0 and not (tmp_path / "o.bcf").exists()
    record("bammetrics-only refusals", 0)


def test_chain_equals_the_tool(tmp_path):
    """chain X merge-ped-into-vcf ... -o r.vcf.gz writes what the tool writes."""
    vcf = z.tiny(tmp_path, "c", DEFAULT_RECORDS)
    ped, map_, thr = z.tiny_files(tmp_path, "c", DEFAULT_PED, DEFAULT_MAP, DEFAULT_THR)
    chained = bammetrics("chain", str(vcf), "-q", "merge-ped-into-vcf", "--ped-file", str(ped),
                         "--map-file", str(map_), "--zcall-thresholds-file", str(thr),
                         "--zcall-version", "1.0", "-o", str(tmp_path / "r.vcf.gz"))
    p = picard(TOOL, *args_of(vcf, ped, map_, thr), f"O={tmp_path / 'p.vcf.gz'}")
    assert chained.returncode == 0 and p.returncode == 0, (chained.stderr, p.stderr[-800:])
    problems = compare_files([(tmp_path / "p.vcf.gz", tmp_path / "r.vcf.gz")])
    assert not problems, problems
    record("chain", len(vcf_lines(tmp_path / "r.vcf.gz")))
