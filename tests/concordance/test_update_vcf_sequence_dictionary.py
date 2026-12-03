"""UpdateVcfSequenceDictionary against Picard 3.5.0.

Truth: compare_vcf's rule (every header line and every record line equal; the tool adds no
date and no command line) on every VCF of variant_vcfs.py and types.vcf, plain and gzip
input, plain and .vcf.gz output, the calls3 shards of vcf_shards.py, every dictionary
source type of SAMSequenceDictionaryExtractor (.dict, FASTA with its .dict, SAM, BAM, CRAM,
VCF, interval list, plain and gzip), the lenient .dict reader (an @SQ line without LN is
dropped, a bad LN fails), and the writer options. CREATE_INDEX defaults to false: the .tbi
answers every tabix query as Picard's does and a plain output's .idx equals Picard's with
its URI, size and time masked. Error parity: both fail and bammetrics leaves no file. The
chain's transform writes what the tool writes. The tool computes no values, so there is no
distinct-value gate.
"""
import gzip
import shutil
import subprocess

import pytest

from compare import compare_idx, vcf_lines
from conftest import RESULTS
from test_vcf_writer import contigs_of, tabix_regions
from vcf_shards import build_shards
from vcf_tool_cases import (BAD_OUTPUT_SUFFIXES, BGZF_OUTPUT_SUFFIXES, INPUTS, REVIEW_CONTIGS,
                            bammetrics, compare_files, corpus, files_in, ours, picard,
                            review_inputs)

TOOL = "UpdateVcfSequenceDictionary"


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return corpus(tmp_path_factory.mktemp("update_dict"))


@pytest.fixture(scope="module")
def shards(tmp_path_factory):
    out = tmp_path_factory.mktemp("update_dict_shards")
    build_shards(out)
    return out


@pytest.fixture(scope="module")
def review(tmp_path_factory):
    return review_inputs(tmp_path_factory.mktemp("update_dict_review"))


def run(source, tmp, name, suffix, sd, *args):
    """Both tools on `name` of `source` (a directory, or an absolute path) with SD=sd."""
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp / f"{side}{suffix}"
        sides[side] = (tool(TOOL, f"I={source / name}", f"O={out}", f"SD={sd}", *args), out)
    return sides


def assert_equal(sides, label, queries=True):
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-600:]}"
        assert not oout.exists(), f"{label}: bammetrics left {oout.name}"
        return 0
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    problems = compare_files([(pout, oout)])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    pidx = pout.with_name(pout.name + ".tbi")
    if queries and str(oout).endswith(".gz") and shutil.which("tabix") and pidx.exists():
        assert oout.with_name(oout.name + ".tbi").exists(), f"{label}: no .tbi"
        contigs = contigs_of(vcf_lines(oout))
        assert tabix_regions(pout, contigs) == tabix_regions(oout, contigs), label
    else:
        assert pidx.exists() == oout.with_name(oout.name + ".tbi").exists(), f"{label}: .tbi"
    return len(vcf_lines(oout))


def dict_text(*records, header=True):
    return ("@HD\tVN:1.6\n" if header else "") + "".join(r + "\n" for r in records)


def sq(name, length, *tags):
    return "\t".join(["@SQ", f"SN:{name}", f"LN:{length}", *tags])


def write(path, text):
    if isinstance(text, bytes):
        path.write_bytes(text)
    else:
        path.write_text(text)
    return path


@pytest.mark.parametrize("name", INPUTS)
@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
def test_default(data, tmp_path, name, suffix):
    lines = assert_equal(run(data, tmp_path, name, suffix, data / "ref.dict"), f"{name}{suffix}")
    RESULTS.append((f"{TOOL} {name} -> {suffix}", lines, lines,
                    "every line equal" if lines else "both fail"))


def test_changed_dictionary_is_the_inventory_case(data, tmp_path):
    new = write(tmp_path / "ref_new.dict", dict_text(sq("c1", 6000), sq("c2", 3000),
                                                     sq("c3", 1000), sq("c4", 500)))
    lines = assert_equal(run(data, tmp_path, "calls3.vcf.gz", ".vcf", new), "changed")
    RESULTS.append((f"{TOOL} changed dictionary", lines, lines, "every line equal"))


DICTIONARIES = {
    "assembly": dict_text(sq("c1", 5000, "AS:GRCh99"), sq("c2", 3000), sq("c3", 1000)),
    "assembly_space": dict_text(sq("c1", 5000, "AS:GRC h 37"), sq("c2", 3000)),
    "assembly_comma": dict_text(sq("c1", 5000, 'AS:a,b"c'), sq("c2", 3000)),
    "dropped_tags": dict_text(sq("c1", 5000, "M5:abc", "SP:Homo sapiens", "UR:file:///x",
                                 "AN:c1a,c1b"), sq("c2", 3000), sq("c3", 1000)),
    "name_with_space": dict_text(sq("c1 extra", 5000), sq("c2", 3000)),
    "no_length": dict_text(sq("c1", 5000), "@SQ\tSN:c2", sq("c3", 1000)),
    "no_name": dict_text(sq("c1", 5000), "@SQ\tLN:5", sq("c3", 1000)),
    "bad_length": dict_text(sq("c1", "abc")),
    "big_length": dict_text(sq("c1", 99999999999)),
    "zero_length": dict_text(sq("c1", 0), sq("c2", 3000)),
    "repeated": dict_text(sq("c1", 5000), sq("c1", 5000)),
    "empty": "",
    "header_only": dict_text(),
    "crlf": "@HD\tVN:1.6\r\n" + "".join(sq(n, l) + "\r\n" for n, l in
                                       (("c1", 5000), ("c2", 3000), ("c3", 1000))),
    "cr": "@HD\tVN:1.6\r" + "".join(sq(n, l) + "\r" for n, l in
                                    (("c1", 5000), ("c2", 3000), ("c3", 1000))),
    "drop_c3": dict_text(sq("c1", 5000), sq("c2", 3000)),
    "reordered": dict_text(sq("c3", 1000), sq("c1", 5000), sq("c2", 3000)),
    "shorter_than_records": dict_text(sq("c1", 100), sq("c2", 100), sq("c3", 100)),
    "extra_contigs": dict_text(sq("c0", 7), sq("c1", 5000), sq("c4", 7)),
    "illegal_name": dict_text(sq("=bad", 5)),
    "stops_at_non_header": dict_text(sq("c1", 5000)) + "text\n" + sq("c2", 3000) + "\n",
    "no_hd": dict_text(sq("c1", 5000), sq("c2", 3000), header=False),
    "duplicate_tag": dict_text("\t".join(["@SQ", "SN:c1", "LN:5000", "LN:7", "AS:a", "AS:b"])),
    "other_lines": "@HD\tVN:1.6\n@RG\tID:x\n@PG\tID:y\n@CO\tnote\n" + sq("c1", 5000) + "\n",
}


@pytest.mark.parametrize("case", sorted(DICTIONARIES))
def test_dict_reader(data, tmp_path, case):
    sd = write(tmp_path / "in.dict", DICTIONARIES[case])
    lines = assert_equal(run(data, tmp_path, "calls3.vcf", ".vcf", sd), case)
    RESULTS.append((f"{TOOL} dict {case}", lines, lines,
                    "every line equal" if lines else "both fail"))


@pytest.fixture(scope="module")
def sources(tmp_path_factory, data):
    """The dictionary of c1 (5000), c2 (3000) and c3 (1000) in every file type."""
    out = tmp_path_factory.mktemp("update_dict_sources")
    text = dict_text(sq("c1", 5000, "AS:GRCh99"), sq("c2", 3000), sq("c3", 1000))
    header = text.replace("@HD\tVN:1.6", "@HD\tVN:1.6\tSO:coordinate")
    fasta = ">c1\nA\n>c2\nA\n>c3\nA\n"
    write(out / "ref.fa", fasta)
    write(out / "ref.dict", text)
    write(out / "nodict.fa", fasta)
    write(out / "gz.fasta.gz", gzip.compress(fasta.encode()))
    write(out / "gz.dict", text)
    write(out / "plain.txt", fasta)
    write(out / "plain.dict", text)
    write(out / "t.dict", text)
    write(out / "dict_as_txt.txt", text)
    write(out / "h.sam", header)
    write(out / "h.interval_list", text)
    write(out / "h.interval_list.gz", gzip.compress(text.encode()))
    with open(out / "h.bam", "wb") as bam:
        subprocess.run(["samtools", "view", "-b", "-H", str(out / "h.sam")], stdout=bam,
                       check=True)
    write(out / "cramref.fa", ">c1\n" + "A" * 5000 + "\n>c2\n" + "A" * 3000 + "\n>c3\n"
          + "A" * 1000 + "\n")
    subprocess.run(["samtools", "faidx", str(out / "cramref.fa")], check=True)
    with open(out / "h.cram", "wb") as cram:
        subprocess.run(["samtools", "view", "-C", "-T", str(out / "cramref.fa"), "-H",
                        str(out / "h.sam")], stdout=cram, check=True)
    shutil.copy(data / "calls3.vcf", out / "v.vcf")
    shutil.copy(data / "calls3.vcf.gz", out / "v.vcf.gz")
    write(out / "nocontigs.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    write(out / "nolength.vcf", "##fileformat=VCFv4.2\n##contig=<ID=c1>\n##contig=<ID=c2,length=3000>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    write(out / "assembly.vcf", "##fileformat=VCFv4.2\n##contig=<ID=c1,length=5000,assembly=b37>\n"
          '##contig=<ID=c2,length=3000,assembly="x y",md5=1>\n'
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    write(out / "biglength.vcf", "##fileformat=VCFv4.2\n##contig=<ID=c1,length=99999999999>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    write(out / "unknown.zzz", text)
    return out


SOURCE_FILES = ["ref.fa", "nodict.fa", "gz.fasta.gz", "plain.txt", "t.dict", "dict_as_txt.txt",
                "h.sam", "h.bam", "h.cram", "h.interval_list", "h.interval_list.gz", "v.vcf",
                "v.vcf.gz", "nocontigs.vcf", "nolength.vcf", "assembly.vcf", "biglength.vcf",
                "unknown.zzz"]


@pytest.mark.parametrize("source", SOURCE_FILES)
def test_dictionary_sources(data, sources, tmp_path, source):
    lines = assert_equal(run(data, tmp_path, "calls3.vcf", ".vcf", sources / source), source)
    RESULTS.append((f"{TOOL} SD={source}", lines, lines,
                    "every line equal" if lines else "both fail"))


@pytest.mark.parametrize("stringency", ["STRICT", "LENIENT", "SILENT"])
def test_stringency_reaches_a_sam_dictionary_only(data, sources, tmp_path, stringency):
    sam = write(tmp_path / "lacking.sam", "@HD\tVN:1.6\n@SQ\tSN:c1\n" + sq("c2", 3000) + "\n")
    lines = assert_equal(run(data, tmp_path, "calls3.vcf", ".vcf", sam,
                             f"VALIDATION_STRINGENCY={stringency}"), f"sam {stringency}")
    dictionary = write(tmp_path / "lacking.dict", "@SQ\tSN:c1\n" + sq("c2", 3000) + "\n")
    assert_equal(run(data, tmp_path, "calls3.vcf", ".vcf", dictionary,
                     f"VALIDATION_STRINGENCY={stringency}"), f"dict {stringency}")
    RESULTS.append((f"{TOOL} stringency {stringency}", lines, lines, "equal or both fail"))


@pytest.mark.parametrize("name", ["c1.vcf", "c2.vcf", "c3.vcf", "c1.vcf.gz", "c2.vcf.gz",
                                  "calls3_S1.c1.vcf", "calls3_S1.c2.vcf.gz"])
@pytest.mark.parametrize("dictionary", ["full", "other"])
def test_shards(data, shards, tmp_path, name, dictionary):
    sd = data / "ref.dict" if dictionary == "full" else write(
        tmp_path / "o.dict", dict_text(sq("c2", 4000), sq("c3", 9), sq("c1", 5001, "AS:x")))
    suffix = ".vcf.gz" if name.endswith(".gz") else ".vcf"
    lines = assert_equal(run(shards, tmp_path, name, suffix, sd), f"{name} {dictionary}")
    RESULTS.append((f"{TOOL} shard {name} {dictionary}", lines, lines, "every line equal"))


@pytest.mark.parametrize("args", [
    ["COMPRESSION_LEVEL=1"], ["COMPRESSION_LEVEL=0"], ["CREATE_MD5_FILE=true"],
    ["MAX_RECORDS_IN_RAM=5"], ["VERBOSITY=ERROR"], ["R=nothing.fa"],
], ids=lambda a: a[0])
def test_options(data, tmp_path, args):
    sides = run(data, tmp_path, "calls3.vcf.gz", ".vcf.gz", data / "ref.dict", *args)
    lines = assert_equal(sides, " ".join(args))
    if "CREATE_MD5_FILE=true" in args:
        assert not list(tmp_path.glob("*.md5")), "Picard's VCF writers write no .md5"
    RESULTS.append((f"{TOOL} {' '.join(args)}", lines, lines, "every line equal"))


def test_create_index_defaults_to_false(data, tmp_path):
    sides = run(data, tmp_path, "calls3.vcf.gz", ".vcf.gz", data / "ref.dict")
    assert_equal(sides, "default")
    assert files_in(tmp_path) == ["ours.vcf.gz", "picard.vcf.gz"]
    RESULTS.append((f"{TOOL} default writes no index", 1, 1, "no .tbi, no .idx"))


@pytest.mark.parametrize("name", ["calls3.vcf.gz", "calls3.vcf", "gvcf.vcf.gz", "types.vcf"])
def test_tbi_answers_picards_queries(data, tmp_path, name):
    sides = run(data, tmp_path, name, ".vcf.gz", data / "ref.dict", "CREATE_INDEX=true")
    lines = assert_equal(sides, f"{name} tbi")
    RESULTS.append((f"{TOOL} CREATE_INDEX {name}", lines, lines, "lines and tabix queries equal"))


@pytest.mark.parametrize("name", ["calls3.vcf", "truth.vcf", "types.vcf"])
def test_plain_output_idx_is_picards_masked(data, tmp_path, name):
    sides = run(data, tmp_path, name, ".vcf", data / "ref.dict", "CREATE_INDEX=true")
    assert_equal(sides, f"{name} idx")
    assert sides["picard"][1].read_bytes() == sides["ours"][1].read_bytes()
    problems = compare_idx(tmp_path / "picard.vcf.idx", tmp_path / "ours.vcf.idx")
    assert not problems, problems
    RESULTS.append((f"{TOOL} plain .idx {name}", 1, 1, "file equal, .idx equal masked"))


@pytest.mark.parametrize("suffix", [".vcf.gz", ".vcf"])
@pytest.mark.parametrize("case", ["missing_contig", "past_the_length", "empty_dictionary"])
def test_index_needs_the_dictionary_to_cover_the_records(data, tmp_path, suffix, case):
    sd = {"missing_contig": dict_text(sq("c1", 5000), sq("c3", 1000)),
          "past_the_length": dict_text(sq("c1", 100), sq("c2", 100), sq("c3", 100)),
          "empty_dictionary": ""}[case]
    sd = write(tmp_path / "d.dict", sd)
    sides = run(data, tmp_path, "calls3.vcf", suffix, sd, "CREATE_INDEX=true")
    assert_equal(sides, f"{case}{suffix}")
    RESULTS.append((f"{TOOL} index {case}{suffix}", 1, 1, "equal or both fail"))


@pytest.mark.parametrize("suffix", BAD_OUTPUT_SUFFIXES + BGZF_OUTPUT_SUFFIXES + [".vcf.bgz"])
def test_output_names(review, tmp_path, suffix):
    sides = run(review, tmp_path, "v42.vcf", suffix, review / "ok.dict")
    assert (sides["picard"][0].returncode == 0) == (suffix in BGZF_OUTPUT_SUFFIXES + [".vcf.bgz"])
    lines = assert_equal(sides, suffix)
    RESULTS.append((f"{TOOL} O=x{suffix}", lines, lines,
                    "every line equal" if lines else "both fail"))


@pytest.mark.parametrize("name", ["undeclared_info.vcf", "undeclared_filter.vcf",
                                  "undeclared_format.vcf", "undeclared_flag.vcf",
                                  "extra_columns.vcf", "unsorted_extra.vcf", "v43.vcf",
                                  "nonascii1.vcf", "nonascii3.vcf"])
@pytest.mark.parametrize("stringency", ["STRICT", "LENIENT", "SILENT"])
def test_review_inputs(review, tmp_path, name, stringency):
    """VALIDATION_STRINGENCY does not reach the writer: a key the header lacks fails at
    every level, VCFv4.3 fails, the rest passes through."""
    sides = run(review, tmp_path, name, ".vcf", review / "ok.dict",
                f"VALIDATION_STRINGENCY={stringency}")
    lines = assert_equal(sides, f"{name} {stringency}")
    RESULTS.append((f"{TOOL} review {name} {stringency}", lines, lines,
                    "every line equal" if lines else "both fail"))


@pytest.mark.parametrize("index", range(len(REVIEW_CONTIGS)))
def test_input_contig_names_are_never_checked(review, tmp_path, index):
    """The tool builds no dictionary from its input: an odd contig name passes."""
    sides = run(review, tmp_path, f"contig{index}.vcf", ".vcf", review / "ok.dict")
    assert sides["picard"][0].returncode == 0, sides["picard"][0].stderr[-600:]
    lines = assert_equal(sides, f"contig{index}")
    RESULTS.append((f"{TOOL} input contig {index}", lines, lines, "every line equal"))


@pytest.mark.parametrize("name", ["nosq.dict", "dup.dict", "big.dict", "badname.dict", "cr.dict",
                                  "mixed.dict"])
def test_review_dictionaries(review, tmp_path, name):
    sides = run(review, tmp_path, "v42.vcf", ".vcf", review / name)
    lines = assert_equal(sides, name)
    RESULTS.append((f"{TOOL} review {name}", lines, lines,
                    "every line equal" if lines else "both fail"))


def test_duplicate_contig_id_in_the_input(data, tmp_path):
    text = (data / "calls3.vcf").read_text().replace("##contig=<ID=c2,", "##contig=<ID=c1,length=9>\n"
                                                    "##contig=<ID=c2,", 1)
    bad = write(tmp_path / "dup.vcf", text)
    lines = assert_equal(run(tmp_path, tmp_path, "dup.vcf", ".vcf", data / "ref.dict"),
                         "duplicate contig")
    RESULTS.append((f"{TOOL} duplicate input contig", lines, lines, "equal or both fail"))
    assert bad.exists()


@pytest.mark.parametrize("case", ["missing_input", "missing_dictionary", "directory_input",
                                  "directory_dictionary", "output_parent_missing",
                                  "output_is_directory", "unknown_dictionary_suffix",
                                  "fasta_without_dict", "vcf_without_contigs", "bad_length",
                                  "repeated_name", "bad_compression", "bad_index_flag",
                                  "bad_stringency", "assume_sorted", "output_is_input",
                                  "bcf_input"])
def test_error_parity(data, sources, tmp_path, case):
    name, sd, out, args = "calls3.vcf.gz", data / "ref.dict", tmp_path / "o.vcf.gz", []
    if case == "missing_input":
        name = "missing.vcf"
    elif case == "missing_dictionary":
        sd = tmp_path / "missing.dict"
    elif case == "directory_input":
        name = "."
        (tmp_path / "dir").mkdir()
    elif case == "directory_dictionary":
        sd = tmp_path
    elif case == "output_parent_missing":
        out = tmp_path / "nope" / "o.vcf.gz"
    elif case == "output_is_directory":
        out = tmp_path / "dir.vcf.gz"
        out.mkdir()
    elif case == "unknown_dictionary_suffix":
        sd = sources / "unknown.zzz"
    elif case == "fasta_without_dict":
        sd = sources / "nodict.fa"
    elif case == "vcf_without_contigs":
        sd = sources / "nocontigs.vcf"
    elif case == "bad_length":
        sd = write(tmp_path / "bad.dict", DICTIONARIES["bad_length"])
    elif case == "repeated_name":
        sd = write(tmp_path / "rep.dict", DICTIONARIES["repeated"])
    elif case == "bad_compression":
        args = ["COMPRESSION_LEVEL=x"]
    elif case == "bad_index_flag":
        args = ["CREATE_INDEX=maybe"]
    elif case == "bad_stringency":
        args = ["VALIDATION_STRINGENCY=bogus"]
    elif case == "assume_sorted":
        args = ["ASSUME_SORTED=true"]
    elif case == "bcf_input":
        name = "x.bcf"
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        target = out if case in ("output_parent_missing", "output_is_directory") else \
            tmp_path / f"{side}.vcf.gz"
        sides[side] = (tool(TOOL, f"I={data / name}" if case != "output_is_input" else
                            f"I={tmp_path / 'in.vcf'}",
                            f"O={target}" if case != "output_is_input" else f"O={tmp_path / 'in.vcf'}",
                            f"SD={sd}", *args), target)
        if case == "output_is_input":
            shutil.copy(data / "calls3.vcf", tmp_path / "in.vcf")
    p, o = sides["picard"][0], sides["ours"][0]
    assert p.returncode != 0, f"{case}: Picard succeeded"
    assert o.returncode != 0, f"{case}: bammetrics succeeded"
    if case not in ("output_is_directory", "output_is_input"):
        assert not sides["ours"][1].exists(), case
    RESULTS.append((f"{TOOL} error {case}", 1, 1, "both fail"))


def test_failed_run_keeps_an_earlier_output(data, tmp_path):
    out = write(tmp_path / "o.vcf", "earlier\n")
    bad = write(tmp_path / "bad.dict", DICTIONARIES["bad_length"])
    result = ours(TOOL, f"I={data / 'calls3.vcf'}", f"O={out}", f"SD={bad}")
    assert result.returncode != 0
    assert out.read_text() == "earlier\n"
    assert files_in(tmp_path) == ["bad.dict", "o.vcf"]


def test_input_equal_to_output_is_refused_before_a_byte(data, tmp_path):
    shutil.copy(data / "calls3.vcf", tmp_path / "in.vcf")
    before = (tmp_path / "in.vcf").read_bytes()
    result = ours(TOOL, f"I={tmp_path / 'in.vcf'}", f"O={tmp_path / 'in.vcf'}",
                  f"SD={data / 'ref.dict'}")
    assert result.returncode != 0
    assert (tmp_path / "in.vcf").read_bytes() == before


def test_dictionary_equal_to_output_is_refused(data, tmp_path):
    shutil.copy(data / "ref.dict", tmp_path / "d.vcf")
    result = ours(TOOL, f"I={data / 'calls3.vcf'}", f"O={tmp_path / 'd.vcf'}",
                  f"SD={tmp_path / 'd.vcf'}")
    assert result.returncode != 0


# --- the chain -------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["calls3.vcf.gz", "truth.vcf", "gvcf.vcf.gz", "types.vcf.gz"])
@pytest.mark.parametrize("dictionary", ["ref.dict", "changed"])
def test_chain_equals_the_tool(data, tmp_path, name, dictionary):
    """chain X update-vcf-sequence-dictionary -o r.vcf.gz writes Picard's file."""
    sd = data / "ref.dict" if dictionary == "ref.dict" else write(
        tmp_path / "new.dict", dict_text(sq("c1", 6000, "AS:z"), sq("c2", 3000), sq("c4", 500)))
    chained = bammetrics("chain", str(data / name), "-q", "update-vcf-sequence-dictionary",
                         "--sequence-dictionary", str(sd), "-o", str(tmp_path / "r.vcf.gz"))
    p = picard(TOOL, f"I={data / name}", f"O={tmp_path / 'p.vcf.gz'}", f"SD={sd}")
    assert chained.returncode == 0 and p.returncode == 0, (chained.stderr, p.stderr[-800:])
    problems = compare_files([(tmp_path / "p.vcf.gz", tmp_path / "r.vcf.gz")])
    assert not problems, problems
    RESULTS.append((f"{TOOL} chain {name} {dictionary}", 1, 1, "chained equals Picard"))


def test_chain_after_a_transform_equals_picard_on_its_file(data, tmp_path):
    """chain X make-sites-only-vcf update-vcf-sequence-dictionary equals Picard run on
    MakeSitesOnlyVcf's file (the steps after a transform read what its file holds)."""
    sd = data / "ref.dict"
    chained = bammetrics("chain", str(data / "calls3.vcf.gz"), "-q", "make-sites-only-vcf",
                         "update-vcf-sequence-dictionary", "--sequence-dictionary", str(sd),
                         "-o", str(tmp_path / "r.vcf.gz"))
    first = picard("MakeSitesOnlyVcf", f"I={data / 'calls3.vcf.gz'}", f"O={tmp_path / 'm.vcf.gz'}")
    second = picard(TOOL, f"I={tmp_path / 'm.vcf.gz'}", f"O={tmp_path / 'p.vcf.gz'}", f"SD={sd}")
    assert chained.returncode == 0 and first.returncode == 0 and second.returncode == 0, (
        chained.stderr, first.stderr[-400:], second.stderr[-400:])
    problems = compare_files([(tmp_path / "p.vcf.gz", tmp_path / "r.vcf.gz")])
    assert not problems, problems
    RESULTS.append((f"{TOOL} chain after make-sites-only-vcf", 1, 1, "chained equals Picard"))


@pytest.mark.parametrize("output", ["r.vcf", "r.vcf.gz"])
def test_chain_index_equals_the_tool_with_an_index(data, tmp_path, output):
    """write PATH --index after the transform: the index of the VCF Picard writes with
    CREATE_INDEX=true."""
    sd = data / "ref.dict"
    chained = bammetrics("chain", str(data / "calls3.vcf.gz"), "-q",
                         "update-vcf-sequence-dictionary", "--sequence-dictionary", str(sd),
                         "write", str(tmp_path / output), "--index")
    p = picard(TOOL, f"I={data / 'calls3.vcf.gz'}", f"O={tmp_path / ('p' + output[1:])}",
               f"SD={sd}", "CREATE_INDEX=true")
    assert chained.returncode == 0 and p.returncode == 0, (chained.stderr, p.stderr[-800:])
    theirs, mine = tmp_path / ("p" + output[1:]), tmp_path / output
    assert not compare_files([(theirs, mine)])
    if output.endswith(".gz"):
        contigs = contigs_of(vcf_lines(mine))
        assert tabix_regions(theirs, contigs) == tabix_regions(mine, contigs)
    else:
        problems = compare_idx(theirs.with_name(theirs.name + ".idx"),
                               mine.with_name(mine.name + ".idx"))
        assert not problems, problems
    RESULTS.append((f"{TOOL} chain write --index {output}", 1, 1, "chained equals Picard"))


def test_chain_index_fails_on_a_contig_the_dictionary_lacks(data, tmp_path):
    sd = write(tmp_path / "d.dict", dict_text(sq("c1", 5000)))
    chained = bammetrics("chain", str(data / "calls3.vcf.gz"), "-q",
                         "update-vcf-sequence-dictionary", "--sequence-dictionary", str(sd),
                         "write", str(tmp_path / "r.vcf.gz"), "--index")
    p = picard(TOOL, f"I={data / 'calls3.vcf.gz'}", f"O={tmp_path / 'p.vcf.gz'}", f"SD={sd}",
               "CREATE_INDEX=true")
    assert p.returncode != 0
    assert chained.returncode != 0
    assert not (tmp_path / "r.vcf.gz").exists()
    RESULTS.append((f"{TOOL} chain index missing contig", 1, 1, "both fail"))
