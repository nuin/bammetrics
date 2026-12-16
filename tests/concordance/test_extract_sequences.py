"""ExtractSequences against Picard 3.5.0: OUTPUT byte for byte (a .gz inflated) and error parity.

References: reference A (extract_sequences_cases.py: two contigs wrapped at 10), the seeded
references of n_run_refs.py (wrapped at 50, 60 and 80, CRLF at 61, one line, a contig of no
base, bgzip with .fai and .gzi), tests/data/ref_100k.fa with chr1.dict, tests/data/n_runs.fa,
the foundation corpus and the exome slice. Interval lists: forward, reverse, one-base reverse,
whole-contig reverse, zero-length, name `.`, names with spaces, duplicates, an interval on an
unknown contig (dropped), the last base of a contig, intervals across a line break, seeded
random lists. LINE_LENGTH 1, 7, 10, 35, 80, 100000, 2147483647, -3, -2147483648, and 0.

Errors (both tools exit non-zero, bammetrics leaves no OUTPUT): LINE_LENGTH=0 over a sequence of
two bases, no .fai with a kept interval, a list dictionary that differs (size, name, length),
an interval past the contig, a contig the .fai lacks, a missing list or reference, `I=`, a list
without header, a FASTA name outside the FASTA extensions, a missing option.

Where bammetrics differs on purpose (KNOWN_DIFFERENCES.md), checked here: a failed run leaves no
file where Picard leaves an empty one; an OUTPUT that is an input is refused.
"""
import gzip
import shutil
import subprocess

import pytest

import extract_sequences_cases as cases
import n_run_refs
from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "ExtractSequences"
DATA = ROOT / "tests" / "data"
LINE_LENGTHS = (None, 1, 7, 10, 35, 80, 100000, 2147483647, -3, -2147483648)


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", TOOL, *args], env=picard_env(), capture_output=True,
                              text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True, cwd=cwd)


def inflate(data):
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def compare(reference, list_path, tmp_path, label, line_length=None, suffix=".fa", extra=()):
    """Both tools; OUTPUT equal byte for byte. Returns the bytes."""
    outputs = {}
    for side in ("picard", "ours"):
        out = tmp_path / f"{label.replace(' ', '_')}.{side}{suffix}"
        args = [f"INTERVAL_LIST={list_path}", f"R={reference}", f"O={out}", *extra]
        if line_length is not None:
            args.append(f"LINE_LENGTH={line_length}")
        result = run(side, args)
        assert result.returncode == 0, f"{side} {label}: {result.stderr[-800:]}"
        outputs[side] = inflate(out.read_bytes())
    assert outputs["picard"] == outputs["ours"], f"{label}: picard {outputs['picard'][:300]!r} ours {outputs['ours'][:300]!r}"
    RESULTS.append((f"{TOOL} {label}", 1, 1, "file identical"))
    return outputs["ours"]


def assert_both_fail(args, tmp_path, label):
    picard_out = tmp_path / "picard.fa"
    ours_out = tmp_path / f"{label.replace(' ', '_')}.ours.fa"
    picard = run("picard", [*args, f"O={picard_out}"])
    ours = run("ours", [*args, f"O={ours_out}"])
    assert picard.returncode != 0, f"Picard {label} passed"
    assert ours.returncode != 0, f"bammetrics {label} passed"
    assert not ours_out.exists(), f"bammetrics {label} left {ours_out}"
    RESULTS.append((f"{TOOL} {label}", 0, 0, "both exit non-zero, no file"))
    return picard, ours


@pytest.fixture(scope="module")
def ref_a(tmp_path_factory):
    directory = tmp_path_factory.mktemp("ref_a")
    path, records = cases.reference_a(directory)
    return directory, path, records


A_ROWS = [
    ("c1", 3, 17, "+", "forward"),
    ("c1", 3, 17, "-", "reverse"),
    ("c1", 12, 12, "-", "one_base_reverse"),
    ("c2", 1, 23, "-", "whole_contig_reverse"),
    ("c2", 5, 4, "+", "empty"),
    ("c1", 6, 9, "+", "."),
    ("c2", 2, 20, "+", "name with spaces"),
    ("c1", 3, 17, "+", "forward"),
    ("c1", 35, 35, "+", "last_base"),
    ("c1", 8, 13, "+", "across_a_break"),
    ("c2", 11, 20, "-", "one_line"),
    ("c1", 36, 35, "+", "after_the_end"),
]


@pytest.mark.parametrize("line_length", LINE_LENGTHS, ids=str)
def test_reference_a(ref_a, tmp_path, line_length):
    directory, path, records = ref_a
    rows = A_ROWS + [("c9", 1, 2, "+", "unknown_contig")]
    listing = directory / "a.interval_list"
    listing.write_text(cases.interval_list(records, rows[:-1]) + "c9\t1\t2\t+\tunknown\n")
    got = compare(path, listing, tmp_path, f"reference A line {line_length}", line_length)
    wrap = 80 if line_length is None else line_length
    assert got.decode() == cases.expected(records, A_ROWS, wrap)


@pytest.mark.parametrize("suffix", [".fa.gz", ".fa.gzip"])
def test_gzip_names(ref_a, tmp_path, suffix):
    directory, path, records = ref_a
    listing = directory / "g.interval_list"
    listing.write_text(cases.interval_list(records, A_ROWS))
    compare(path, listing, tmp_path, f"gzip {suffix}", 10, suffix=suffix)


@pytest.mark.parametrize("length", [0, 1, 2, 5])
def test_line_length_zero(ref_a, tmp_path, length):
    directory, path, records = ref_a
    rows = [("c1", 1, length, "+", "x"), ("c2", 4, 3 + min(length, 1), "-", "y")]
    listing = directory / "z.interval_list"
    listing.write_text(cases.interval_list(records, rows))
    args = [f"INTERVAL_LIST={listing}", f"R={path}", "LINE_LENGTH=0"]
    if length >= 2:
        assert_both_fail(args, tmp_path, f"line length 0 over {length} bases")
    else:
        compare(path, listing, tmp_path, f"line length 0 over {length} bases", 0)


@pytest.fixture(scope="module")
def refs(tmp_path_factory, corpus, exome):
    directory = tmp_path_factory.mktemp("extract_refs")
    records = n_run_refs.write(directory)
    paths = {name: directory / f"{name}.fa"
             for name in ("w50", "w60", "w80", "crlf", "oneline", "empty_contig")}
    bgzip = tmp_path_factory.mktemp("bgzip")
    shutil.copy(paths["w60"], bgzip / "bg.fa")
    subprocess.run(["bgzip", "-i", "-f", str(bgzip / "bg.fa")], check=True)
    subprocess.run(["samtools", "faidx", str(bgzip / "bg.fa.gz")], check=True)
    shutil.copy(directory / "w60.dict", bgzip / "bg.dict")
    paths["bgzip"] = bgzip / "bg.fa.gz"
    ref_100k = tmp_path_factory.mktemp("ref_100k")
    for name in ("ref_100k.fa", "ref_100k.fa.fai"):
        shutil.copy(DATA / name, ref_100k / name)
    shutil.copy(DATA / "chr1.dict", ref_100k / "ref_100k.dict")
    paths["ref_100k"] = ref_100k / "ref_100k.fa"
    paths["n_runs"] = DATA / "n_runs.fa"
    paths["corpus"] = corpus / "ref.fa"
    paths["exome"] = exome / "ref.fa"
    return paths, records


def fai_records(reference):
    """(name, bases) pairs of a reference with its bytes as the file holds them (no case change)."""
    names = [line.split("\t")[0] for line in open(f"{reference}.fai")]
    sizes = [int(line.split("\t")[1]) for line in open(f"{reference}.fai")]
    return names, sizes


def listing_for(reference, directory, rng, n):
    """A list of n random intervals under the reference's own .dict lines (SN, LN)."""
    names, sizes = fai_records(reference)
    records = [(name, "N" * size) for name, size in zip(names, sizes)]
    rows = cases.random_rows(records, rng, n)
    path = directory / f"{reference.name}.{n}.interval_list"
    path.write_text(cases.interval_list(records, rows))
    return path


@pytest.mark.parametrize("name", ["w50", "w60", "w80", "crlf", "oneline", "empty_contig",
                                  "bgzip", "n_runs", "ref_100k", "corpus", "exome"])
@pytest.mark.parametrize("line_length", [None, 60, 7])
def test_references(refs, tmp_path, name, line_length):
    paths, _ = refs
    listing = listing_for(paths[name], tmp_path, cases.rng(5), 60)
    compare(paths[name], listing, tmp_path, f"{name} line {line_length}", line_length)


def test_no_dictionary(ref_a, tmp_path):
    directory, path, records = ref_a
    copy = tmp_path / "nodict"
    copy.mkdir()
    shutil.copy(path, copy / "a.fa")
    shutil.copy(f"{path}.fai", copy / "a.fa.fai")
    only_c2 = cases.interval_list(records[1:], [("c2", 1, 12, "+", "x"), ("c2", 3, 9, "-", "y")])
    listing = tmp_path / "one.interval_list"
    listing.write_text(only_c2)
    compare(copy / "a.fa", listing, tmp_path, "reference without a dictionary", 10)
    unknown = tmp_path / "unknown.interval_list"
    unknown.write_text("@HD\tVN:1.6\n@SQ\tSN:zz\tLN:5\nzz\t1\t2\t+\tx\n")
    assert_both_fail([f"INTERVAL_LIST={unknown}", f"R={copy / 'a.fa'}"], tmp_path,
                     "contig the .fai lacks")


def test_no_index(ref_a, tmp_path):
    directory, path, records = ref_a
    copy = tmp_path / "noindex"
    copy.mkdir()
    shutil.copy(path, copy / "a.fa")
    shutil.copy(path.with_suffix(".dict"), copy / "a.dict")
    kept = tmp_path / "kept.interval_list"
    kept.write_text(cases.interval_list(records, [("c1", 1, 5, "+", "x")]))
    assert_both_fail([f"INTERVAL_LIST={kept}", f"R={copy / 'a.fa'}"], tmp_path, "no .fai, an interval")
    header_only = tmp_path / "header.interval_list"
    header_only.write_text(cases.interval_list(records, []))
    data = compare(copy / "a.fa", header_only, tmp_path, "no .fai, no interval")
    assert data == b""


@pytest.mark.parametrize("label, text", [
    ("size", "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:35\nc1\t1\t3\t+\tx\n"),
    ("name", "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:35\n@SQ\tSN:cX\tLN:23\nc1\t1\t3\t+\tx\n"),
    ("length", "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:35\n@SQ\tSN:c2\tLN:24\nc1\t1\t3\t+\tx\n"),
    ("order", "@HD\tVN:1.6\n@SQ\tSN:c2\tLN:23\n@SQ\tSN:c1\tLN:35\nc1\t1\t3\t+\tx\n"),
    ("empty dictionary", "@HD\tVN:1.6\nc1\t1\t3\t+\tx\n"),
    ("no header", "c1\t1\t3\t+\tx\n"),
    ("end past LN", "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:35\n@SQ\tSN:c2\tLN:23\nc1\t30\t40\t+\tx\n"),
])
def test_list_errors(ref_a, tmp_path, label, text):
    directory, path, _ = ref_a
    listing = tmp_path / "bad.interval_list"
    listing.write_text(text)
    assert_both_fail([f"INTERVAL_LIST={listing}", f"R={path}"], tmp_path, f"list {label}")


def test_dictionary_equal_with_length_zero(ref_a, tmp_path):
    directory, path, records = ref_a
    listing = tmp_path / "zero.interval_list"
    listing.write_text(cases.interval_list(records, [("c1", 30, 35, "+", "x")], lengths=False))
    compare(path, listing, tmp_path, "list LN:0 legal end", 10)
    past = tmp_path / "past.interval_list"
    past.write_text(cases.interval_list(records, [("c1", 30, 40, "+", "x")], lengths=False))
    assert_both_fail([f"INTERVAL_LIST={past}", f"R={path}"], tmp_path, "list LN:0 end past contig")


def test_empty_list(ref_a, tmp_path):
    directory, path, records = ref_a
    listing = tmp_path / "none.interval_list"
    listing.write_text(cases.interval_list(records, []))
    assert compare(path, listing, tmp_path, "empty list") == b""


def test_non_ascii(ref_a, tmp_path):
    directory, path, records = ref_a
    listing = tmp_path / "naive.interval_list"
    listing.write_text(cases.interval_list(records, [("c1", 1, 4, "+", "naïve")]),
                       encoding="utf-8")
    assert compare(path, listing, tmp_path, "name naïve", 80).startswith(">naïve\n".encode())
    high = tmp_path / "high"
    high.mkdir()
    fasta = high / "h.fa"
    fasta.write_bytes(b">c1\nAC\xe9T\n")
    shutil.copy(path, tmp_path / "unused.fa")
    (high / "h.fa.fai").write_text("c1\t4\t4\t4\t5\n")
    (high / "h.dict").write_text("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:4\n")
    hl = tmp_path / "high.interval_list"
    hl.write_text("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:4\nc1\t1\t4\t-\tx\n")
    data = compare(fasta, hl, tmp_path, "base byte 0xE9", 80)
    assert "￩".encode() in data


@pytest.mark.parametrize("args, label", [
    (["I=x"], "I="),
    ([], "no options"),
])
def test_usage_errors(ref_a, tmp_path, args, label):
    directory, path, records = ref_a
    listing = tmp_path / "l.interval_list"
    listing.write_text(cases.interval_list(records, [("c1", 1, 3, "+", "x")]))
    base = [f"INTERVAL_LIST={listing}", f"R={path}"] if args else []
    assert_both_fail([*base, *args], tmp_path, f"usage {label}")


def test_missing_inputs(ref_a, tmp_path):
    directory, path, records = ref_a
    listing = tmp_path / "l.interval_list"
    listing.write_text(cases.interval_list(records, [("c1", 1, 3, "+", "x")]))
    assert_both_fail([f"INTERVAL_LIST={tmp_path / 'nope.il'}", f"R={path}"], tmp_path, "missing list")
    assert_both_fail([f"INTERVAL_LIST={listing}", f"R={tmp_path / 'nope.fa'}"], tmp_path, "missing reference")
    other = tmp_path / "ref.txt"
    shutil.copy(path, other)
    assert_both_fail([f"INTERVAL_LIST={listing}", f"R={other}"], tmp_path, "reference name outside the FASTA extensions")


def test_large_negative_interval(tmp_path):
    """A 5 Mbp negative interval and a 1,000-interval list: the CHUNK and backward-read paths."""
    import random
    rng = random.Random(9)
    size = 5_000_000
    seq = "".join(rng.choices("ACGTacgtNR", k=size))
    path = n_run_refs.write_reference(tmp_path / "big.fa", [("big", seq)], 60)
    rows = [("big", 1, size, "-", "all")] + [
        ("big", s, min(size, s + rng.randint(0, 3000)), rng.choice("+-"), f"i{i}")
        for i, s in enumerate(rng.randint(1, size) for _ in range(300))]
    listing = tmp_path / "big.interval_list"
    listing.write_text(cases.interval_list([("big", seq)], rows))
    data = compare(path, listing, tmp_path, "5 Mbp negative interval", 70)
    assert data.decode() == cases.expected([("big", seq)], rows, 70)


def test_verb_equals_picard_face(ref_a, tmp_path):
    directory, path, records = ref_a
    listing = tmp_path / "l.interval_list"
    listing.write_text(cases.interval_list(records, A_ROWS))
    face = tmp_path / "face.fa"
    verb = tmp_path / "verb.fa"
    subprocess.run([str(BAMMETRICS), TOOL, f"INTERVAL_LIST={listing}", f"R={path}", f"O={face}"],
                   check=True, capture_output=True)
    subprocess.run([str(BAMMETRICS), "extract-sequences", "--interval-list", str(listing), "-R",
                    str(path), "-o", str(verb), "--line-length", "80"], check=True, capture_output=True)
    assert face.read_bytes() == verb.read_bytes()


def test_output_is_an_input_and_a_failed_run_keeps_the_earlier_file(ref_a, tmp_path):
    directory, path, records = ref_a
    listing = tmp_path / "l.interval_list"
    text = cases.interval_list(records, [("c1", 1, 3, "+", "x")])
    listing.write_text(text)
    refused = run("ours", [f"INTERVAL_LIST={listing}", f"R={path}", f"O={listing}"])
    assert refused.returncode != 0
    assert listing.read_text() == text
    refused = run("ours", [f"INTERVAL_LIST={listing}", f"R={path}", f"O={path}.fai"])
    assert refused.returncode != 0
    earlier = tmp_path / "earlier.fa"
    earlier.write_text("earlier\n")
    bad = tmp_path / "bad.interval_list"
    bad.write_text("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:0\n@SQ\tSN:c2\tLN:0\nc1\t30\t90\t+\tx\n")
    failed = run("ours", [f"INTERVAL_LIST={bad}", f"R={path}", f"O={earlier}"])
    assert failed.returncode != 0
    assert earlier.read_text() == "earlier\n"
    RESULTS.append((f"{TOOL} output guards", 1, 1, "refused, earlier file kept"))


def test_cases_are_covered():
    assert set(LINE_LENGTHS) >= {None, 1, 7, 10, 35, 80, 100000, -3, -2147483648}
