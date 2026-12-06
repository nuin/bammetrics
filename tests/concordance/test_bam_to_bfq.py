"""BamToBfq against Picard 3.5.0 (docs/07 wave W22).

Every `.bfq` file is gzip: both tools write one member, but zlib-rs and Java's zlib deflate
differently, so a file is compared after inflation (tier B). `compare_bfq` runs both tools
into directories of their own, requires the same file names (an empty trailing chunk
included), inflates each file, and on a difference decodes the records (name length, name,
base count, one byte per base) and names the first differing record, with the file, the
record index, the field and both values.

Inputs: hand-written queryname SAM text (every base, the no-call rules, `XT` and `XN` tags,
non-PF reads, name prefixes, pairs in either order, odd and unmatched pairs), the fixture
BAMs (`markdup.bam` single end, `insert_size.bam` paired), the foundation corpus and t1 sorted
by name with samtools. Options: every one of the table, chunk sizes that divide the record
count, `READS_TO_ALIGN` from 0 to -2. Error parity: both tools fail and bammetrics leaves no
file (Picard leaves the 10-byte files it had opened). Bammetrics only: a CRAM with `R=`
(Picard fails at the write pass without a reference), the verb, and the failure leaving no
file.
"""
import gzip
import struct
import subprocess
import tempfile
from pathlib import Path

import pytest

from cases import BAMMETRICS, CORPUS, FIXTURES
from compare import written_files
from conftest import RESULTS
from run_picard import picard_env

TOOL = "BamToBfq"
SILENT = ["VALIDATION_STRINGENCY=SILENT"]
REF = FIXTURES / "ref_100k.fa"
BASES = "ACGT"


def decode(data):
    """The records of an inflated bfq file as (name, bases byte list)."""
    records, at = [], 0
    while at < len(data):
        (n,) = struct.unpack_from("<i", data, at)
        name = data[at + 4:at + 4 + n - 1]
        at += 4 + n
        (length,) = struct.unpack_from("<i", data, at)
        records.append((name, list(data[at + 4:at + 4 + length])))
        at += 4 + length
    return records


def first_record_difference(name, a, b):
    """Where two inflated bfq files first differ, as a sentence."""
    try:
        left, right = decode(a), decode(b)
    except (struct.error, IndexError):
        left = right = None
    if left is None or right is None:
        at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        return f"{name}: bytes differ at {at} (Picard {len(a)} bytes, ours {len(b)})"
    for index, (x, y) in enumerate(zip(left, right)):
        if x[0] != y[0]:
            return f"{name}: record {index} name Picard {x[0]!r}, ours {y[0]!r}"
        if len(x[1]) != len(y[1]):
            return f"{name}: record {index} {x[0]!r} has {len(x[1])} bases, ours {len(y[1])}"
        for base, (p, o) in enumerate(zip(x[1], y[1])):
            if p != o:
                return (f"{name}: record {index} {x[0]!r} base {base} Picard 0x{p:02x} "
                        f"(base {p >> 6}, quality {p & 63}), ours 0x{o:02x} "
                        f"(base {o >> 6}, quality {o & 63})")
    return f"{name}: Picard has {len(left)} records, ours {len(right)}"


def inflated(path):
    return gzip.decompress(path.read_bytes())


def diff_bfq_dirs(picard_dir, ours_dir):
    picard, ours = written_files(picard_dir), written_files(ours_dir)
    problems = [f"{name}: written by {who} only"
                for who, mine, theirs in (("Picard", picard, ours), ("bammetrics", ours, picard))
                for name in mine if name not in theirs]
    for name in sorted(set(picard) & set(ours)):
        a, b = inflated(picard[name]), inflated(ours[name])
        if a != b:
            problems.append(first_record_difference(name, a, b))
    return problems


def compare_bfq(source, args, outcome="equal", label=None, bammetrics_args=None):
    """Both tools on `source` with `args` (KEY=VALUE). `outcome` is "equal", "fail" (both
    fail, bammetrics leaves no file) or "same" (Picard decides). Returns the file names
    Picard wrote."""
    what = f"{TOOL} {label if label is not None else ' '.join(args)}"
    with tempfile.TemporaryDirectory() as tmp:
        dirs, done = {}, {}
        for side in ("picard", "bammetrics"):
            dirs[side] = Path(tmp) / side
            dirs[side].mkdir()
            mine = list(args if side == "picard" or bammetrics_args is None else bammetrics_args)
            command = (["picard", TOOL] if side == "picard" else [str(BAMMETRICS), TOOL])
            tail = ["VERBOSITY=ERROR", "QUIET=true"] if side == "picard" else []
            done[side] = subprocess.run(
                [*command, f"I={source}", f"ANALYSIS_DIR={dirs[side]}", *mine, *tail],
                env=picard_env() if side == "picard" else None, capture_output=True, text=True)
        picard_failed = done["picard"].returncode != 0
        if outcome == "fail" or (outcome == "same" and picard_failed):
            assert picard_failed, f"{what}: Picard succeeded"
            assert done["bammetrics"].returncode != 0, f"{what}: Picard failed, bammetrics succeeded"
            assert done["bammetrics"].returncode == done["picard"].returncode, (
                f"{what}: exit {done['bammetrics'].returncode}, Picard "
                f"{done['picard'].returncode}:\n{done['bammetrics'].stderr}")
            left = sorted(written_files(dirs["bammetrics"]))
            assert not left, f"{what}: bammetrics failed and left {left}"
            RESULTS.append((what, 0, 0, "both fail"))
            return []
        assert not picard_failed, f"{what}: Picard failed:\n{done['picard'].stderr[-1500:]}"
        assert done["bammetrics"].returncode == 0, f"{what}: bammetrics failed: {done['bammetrics'].stderr}"
        problems = diff_bfq_dirs(dirs["picard"], dirs["bammetrics"])
        names = sorted(written_files(dirs["picard"]))
    assert not problems, f"{what}:\n  " + "\n  ".join(problems[:10])
    RESULTS.append((what, len(names), len(names), f"{len(names)} files equal"))
    return names


# Hand-written queryname SAM text


def line(name, flag, bases, quals, tags=""):
    return f"{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quals}{tags}\n"


def sam(path, lines, order="queryname"):
    path.write_text(f"@HD\tVN:1.6\tSO:{order}\n" + "".join(lines))
    return path


def quality_string(n):
    return "".join(chr(33 + (i * 7) % 60) for i in range(n))


def varied(name, n, flag=4, tags=""):
    return line(name, flag, "".join(BASES[(i * 3 + len(name)) % 4] for i in range(n)),
                quality_string(n), tags)


@pytest.fixture(scope="module")
def texts(tmp_path_factory):
    d = tmp_path_factory.mktemp("bfq")
    out = {}
    out["layout"] = sam(d / "layout.sam", [
        line("all", 4, "ACGTNACGTN", "!5?I~!5?I~"),
        line("calls", 4, "N" * 32, quality_string(32)),
        line("mixed", 4, "ANNANNNAANNNNNNNNNNNNNNNNNNNNNNNNNNNNNNANNN", quality_string(43)),
        line("lower", 4, "acgtn", "IIIII"),
        line("dots", 4, "AC.GT", "IIIII"),
        line("tilde", 4, "ACGT", "~~~~"),
        line("naïve", 4, "ACGT", "IIII"),
    ])
    out["star"] = sam(d / "star.sam", [line("empty", 4, "*", "*")])
    out["clip"] = sam(d / "clip.sam", [
        varied("xt5", 40, tags="\tXT:i:5"),
        varied("xt29", 40, tags="\tXT:i:29"),
        varied("xt30", 40, tags="\tXT:i:30"),
        varied("xt35", 40, tags="\tXT:i:35"),
        varied("xt100", 20, tags="\tXT:i:100"),
        varied("none", 40),
    ])
    out["filters"] = sam(d / "filters.sam", [
        varied("xn1", 30, tags="\tXN:i:1"),
        varied("xn2", 30, tags="\tXN:i:2"),
        varied("xnf", 30, tags="\tXN:f:1"),
        varied("xnz", 30, tags="\tXN:Z:1"),
        varied("xt1", 30, tags="\tXT:i:1"),
        varied("nonpf", 30, flag=4 | 0x200),
        varied("dup", 30, flag=4 | 0x400),
        varied("sec", 30, flag=4 | 0x100),
        varied("ok", 30),
    ])
    out["prefix"] = sam(d / "prefix.sam", [
        varied("run:a", 20), varied("run:", 20), varied("other", 20), varied("null:z", 20),
    ])
    out["many"] = sam(d / "many.sam", [varied(f"r{n:02d}", 20 + n % 5) for n in range(30)])
    out["empty"] = sam(d / "empty.sam", [])
    pair = []
    for n in range(12):
        pair += [varied(f"p{n:02d}", 30, 77), varied(f"p{n:02d}", 31, 141)]
    out["pairs"] = sam(d / "pairs.sam", pair)
    out["swapped"] = sam(d / "swapped.sam", [
        varied("p1", 30, 141), varied("p1", 30, 77), varied("p2", 30, 77), varied("p2", 30, 141)])
    out["pair_filters"] = sam(d / "pair_filters.sam", [
        varied("both_xn", 30, 77, "\tXN:i:1"), varied("both_xn", 30, 141, "\tXN:i:1"),
        varied("one_xn", 30, 77, "\tXN:i:1"), varied("one_xn", 30, 141),
        varied("nonpf", 30, 77 | 0x200), varied("nonpf", 30, 141),
        varied("xt", 30, 77), varied("xt", 30, 141, "\tXT:i:1"),
        varied("xn2", 30, 77, "\tXN:i:2"), varied("xn2", 30, 141, "\tXN:i:2"),
        varied("ok", 30, 77), varied("ok", 30, 141),
    ])
    out["odd"] = sam(d / "odd.sam", [varied("p", 30, 77), varied("p", 30, 141), varied("q", 30, 77)])
    out["unmatched"] = sam(d / "unmatched.sam", [varied("p", 30, 77), varied("q", 30, 141)])
    out["unpaired_flag"] = sam(d / "unpaired_flag.sam", [varied("p", 30, 0), varied("p", 30, 0)])
    out["same_end"] = sam(d / "same_end.sam", [varied("p", 30, 77), varied("p", 30, 77)])
    out["xt_string"] = sam(d / "xt_string.sam", [varied("a", 30, tags="\tXT:Z:5")])
    out["xt_float"] = sam(d / "xt_float.sam", [varied("a", 30, tags="\tXT:f:5")])
    out["bad_base"] = sam(d / "bad_base.sam", [line("a", 4, "ACRT", "IIII")])
    out["no_qual"] = sam(d / "no_qual.sam", [line("a", 4, "ACGT", "*")])
    out["no_qual_one"] = sam(d / "no_qual_one.sam", [line("a", 4, "A", "*")])
    out["coordinate"] = sam(d / "coordinate.sam", [varied("a", 30)], order="coordinate")
    return out


def bam_sorted_by_name(source, tmp_path_factory, name):
    path = tmp_path_factory.mktemp("byname") / f"{name}.bam"
    subprocess.run(["samtools", "sort", "-n", "-o", str(path), str(source)], check=True)
    return path


@pytest.fixture(scope="module")
def named(tmp_path_factory):
    out = {"markdup": FIXTURES / "markdup.bam", "insert_size": FIXTURES / "insert_size.bam"}
    for key, source in (("foundation", CORPUS / "foundation" / "corpus.bam"), ("t1", CORPUS / "t1.bam")):
        if source.exists():
            out[key] = bam_sorted_by_name(source, tmp_path_factory, key)
    return out


S = ["PAIRED_RUN=false", "OUTPUT_FILE_PREFIX=p"]
P = ["PAIRED_RUN=true", "OUTPUT_FILE_PREFIX=p"]


def test_layout_and_no_calls(texts):
    compare_bfq(texts["layout"], [*S])
    compare_bfq(texts["layout"], ["PE=false", "F=fc", "L=3"])
    compare_bfq(texts["layout"], ["PE=false", "F=fc"])


@pytest.mark.parametrize("args", [
    [], ["CLIP_ADAPTERS=false"], ["BASES_TO_WRITE=10"], ["BASES_TO_WRITE=60"],
    ["BASES_TO_WRITE=0"], ["BASES_TO_WRITE=60", "CLIP_ADAPTERS=false"], ["COMPRESSION_LEVEL=0"],
    ["COMPRESSION_LEVEL=9"],
])
def test_clip_adapters_and_bases_to_write(texts, args):
    compare_bfq(texts["clip"], [*S, *args])


@pytest.mark.parametrize("args", [[], ["INCLUDE_NON_PF_READS=true"], ["NONPF=true", "CLIP_ADAPTERS=false"]])
def test_single_end_filters(texts, args):
    compare_bfq(texts["filters"], [*S, *SILENT, *args])


@pytest.mark.parametrize("args", [
    [], ["READ_NAME_PREFIX=run:"], ["RB=run"], ["RUN_BARCODE=run"], ["READ_NAME_PREFIX=other"],
    ["READ_NAME_PREFIX=null:"], ["READ_NAME_PREFIX=ru"],
])
def test_name_prefix(texts, args):
    compare_bfq(texts["prefix"], [*S, *args])


@pytest.mark.parametrize("chunk", [1, 4, 5, 10, 15, 29, 30, 31, 0, -1, "null"])
def test_chunks(texts, chunk):
    compare_bfq(texts["many"], [*S, f"CHUNK={chunk}"])


@pytest.mark.parametrize("num", [1, 3, 7, 10, 29, 30, 31, 100, 0, -2])
def test_reads_to_align(texts, num):
    compare_bfq(texts["many"], [*S, f"NUM={num}"], outcome="same")


def test_reads_to_align_with_filters(texts):
    compare_bfq(texts["filters"], [*S, *SILENT, "NUM=3"], outcome="same")
    compare_bfq(texts["filters"], [*S, *SILENT, "NUM=3", "NONPF=true"], outcome="same")


def test_the_count_ignores_include_non_pf_reads(tmp_path):
    for flag, args, name in ((4 | 0x200, ["PAIRED_RUN=false"], "single"),
                             (77 | 0x200, ["PAIRED_RUN=true"], "pairs")):
        lines = []
        for n in range(6):
            lines += ([line(f"r{n}", flag, "ACGT", "IIII")] if name == "single" else
                      [line(f"r{n}", flag, "ACGT", "IIII"), line(f"r{n}", 141, "ACGT", "IIII")])
        source = sam(tmp_path / f"{name}.sam", lines)
        compare_bfq(source, [*args, "OUTPUT_FILE_PREFIX=p", "NUM=1", "NONPF=true"])


def test_empty_input(texts):
    assert compare_bfq(texts["empty"], [*S]) == ["p.0.1.bfq"]
    assert compare_bfq(texts["empty"], [*P]) == ["p.0.1.bfq", "p.0.2.bfq"]
    compare_bfq(texts["empty"], [*S, "NUM=2"], outcome="same")


def test_pairs(texts):
    compare_bfq(texts["pairs"], [*P])
    compare_bfq(texts["pairs"], [*P, "CHUNK=4"])
    compare_bfq(texts["pairs"], [*P, "CHUNK=12"])
    compare_bfq(texts["pairs"], [*P, "NUM=5"], outcome="same")
    compare_bfq(texts["pairs"], [*P, "NUM=5", "BASES_TO_WRITE=20"], outcome="same")
    compare_bfq(texts["swapped"], [*P])


@pytest.mark.parametrize("args", [[], ["NONPF=true"], ["CLIP_ADAPTERS=false"]])
def test_pair_filters(texts, args):
    compare_bfq(texts["pair_filters"], [*P, *args])
    compare_bfq(texts["pair_filters"], [*P, *args, "NUM=2"], outcome="same")


def test_a_read_without_a_sequence(texts):
    compare_bfq(texts["star"], [*S], outcome="fail")
    compare_bfq(texts["star"], [*S, "BASES_TO_WRITE=0"])


@pytest.mark.parametrize("key", ["odd", "unmatched", "unpaired_flag", "same_end", "xt_string",
                                 "xt_float", "bad_base", "no_qual"])
def test_runtime_errors(texts, key):
    for args in (S, P):
        compare_bfq(texts[key], args, outcome="same", label=f"{key} {' '.join(args)}")


def test_failures_are_both_failures(texts):
    for key in ("odd", "unmatched", "unpaired_flag", "xt_string", "bad_base", "no_qual"):
        args = S if key in ("xt_string", "bad_base", "no_qual") else P
        compare_bfq(texts[key], args, outcome="fail", label=key)


def test_a_one_base_read_without_qualities(texts):
    compare_bfq(texts["no_qual_one"], [*S])


def test_negative_bases_to_write_fails(texts):
    compare_bfq(texts["clip"], [*S, "BASES_TO_WRITE=-1"], outcome="fail")


def test_sort_order_check_of_reads_to_align(texts):
    compare_bfq(texts["coordinate"], [*S, "NUM=2"], outcome="fail")


@pytest.mark.parametrize("args", [
    ["PAIRED_RUN=false"], ["F=x"], ["F=x", "OUTPUT_FILE_PREFIX=y", "PE=false"],
    ["L=3", "OUTPUT_FILE_PREFIX=y", "PE=false"], ["F=x", "PE=false", "RB=a", "READ_NAME_PREFIX=b"],
    ["F=x", "PE=false", "COMPRESSION_LEVEL=10"], ["F=x", "PE=false", "COMPRESSION_LEVEL=-1"],
    ["F=x", "PE=false", "L=abc"], ["F=x", "PE=false", "ASSUME_SORTED=true"],
    ["F=x", "PE=false", "O=y"],
])
def test_parser_errors(texts, args):
    compare_bfq(texts["many"], args, outcome="fail")


def test_missing_analysis_directory(texts, tmp_path):
    picard = subprocess.run(["picard", TOOL, f"I={texts['many']}", f"ANALYSIS_DIR={tmp_path}/nope",
                             "F=x", "PE=false", "VERBOSITY=ERROR", "QUIET=true"],
                            env=picard_env(), capture_output=True, text=True)
    ours = subprocess.run([str(BAMMETRICS), TOOL, f"I={texts['many']}",
                           f"ANALYSIS_DIR={tmp_path}/nope", "F=x", "PE=false"],
                          capture_output=True, text=True)
    assert picard.returncode != 0 and ours.returncode != 0
    assert not (tmp_path / "nope").exists()


# The fixture BAMs and the corpora


def test_markdup_single_end(named):
    assert compare_bfq(named["markdup"], [*S]) == ["p.0.1.bfq"]
    compare_bfq(named["markdup"], [*S, "NUM=5"], outcome="fail")
    compare_bfq(named["markdup"], [*P], outcome="fail")


def test_insert_size_pairs(named):
    assert compare_bfq(named["insert_size"], [*P, "CHUNK=5"]) == [
        "p.0.1.bfq", "p.0.2.bfq", "p.1.1.bfq", "p.1.2.bfq"]
    compare_bfq(named["insert_size"], [*P, "CHUNK=3"])
    compare_bfq(named["insert_size"], [*P])
    compare_bfq(named["insert_size"], ["PE=true", "F=i", "L=1", "CLIP_ADAPTERS=false"])


@pytest.mark.parametrize("key", ["foundation", "t1"])
def test_corpora_by_name(named, key):
    if key not in named:
        pytest.skip("no corpus")
    for args in (S, P):
        compare_bfq(named[key], [*args, *SILENT], outcome="same", label=f"{key} {' '.join(args)}")
    compare_bfq(named[key], [*S, *SILENT, "NUM=100", "BASES_TO_WRITE=80"], outcome="same")
    compare_bfq(named[key], [*P, *SILENT, "NUM=50", "CHUNK=20"], outcome="same")


# Bammetrics only


def test_cram_is_read_with_a_reference(tmp_path):
    cram = FIXTURES / "insert_size.cram"
    done = subprocess.run([str(BAMMETRICS), TOOL, f"I={cram}", f"ANALYSIS_DIR={tmp_path}",
                           "PE=true", "F=c", f"R={REF}"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    (tmp_path / "bam").mkdir()
    bam = subprocess.run([str(BAMMETRICS), TOOL, f"I={FIXTURES / 'insert_size.bam'}",
                          f"ANALYSIS_DIR={tmp_path / 'bam'}", "PE=true", "F=c"],
                         capture_output=True, text=True)
    assert bam.returncode == 0, bam.stderr
    for end in (1, 2):
        name = f"c.null.0.{end}.bfq"
        assert inflated(tmp_path / name) == inflated(tmp_path / "bam" / name)


def test_the_verb(tmp_path):
    done = subprocess.run([str(BAMMETRICS), "bam-to-bfq", str(FIXTURES / "insert_size.bam"),
                           "-o", str(tmp_path), "--paired-run", "-F", "v", "--chunk", "2"],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        f"v.null.{i}.{e}.bfq" for i in range(3) for e in (1, 2)]
    again = subprocess.run([str(BAMMETRICS), TOOL, f"I={FIXTURES / 'insert_size.bam'}",
                            f"ANALYSIS_DIR={tmp_path / 'p'}", "PE=true", "F=v", "CHUNK=2"],
                           capture_output=True, text=True)
    assert again.returncode != 0, "ANALYSIS_DIR is not made by the Picard face"


@pytest.mark.parametrize("key", ["odd", "unmatched", "unpaired_flag", "same_end", "xt_string",
                                 "bad_base", "no_qual", "coordinate"])
def test_the_verb_exits_1_on_a_data_error(texts, key, tmp_path):
    paired = key in ("odd", "unmatched", "unpaired_flag", "same_end")
    extra = ["--reads-to-align", "2"] if key == "coordinate" else []
    done = subprocess.run([str(BAMMETRICS), "bam-to-bfq", str(texts[key]), "-o", str(tmp_path),
                           "--paired-run", "true" if paired else "false", "-F", "x", *extra],
                          capture_output=True, text=True)
    assert done.returncode == 1, f"{key}: exit {done.returncode}: {done.stderr}"
    bad = subprocess.run([str(BAMMETRICS), "bam-to-bfq", str(texts[key]), "-o", str(tmp_path),
                          "--paired-run", "false", "-F", "x", "--compression-level", "10"],
                         capture_output=True, text=True)
    assert bad.returncode == 2, f"an option error is a usage error: {bad.stderr}"


def test_a_failed_run_leaves_no_file(texts, tmp_path):
    done = subprocess.run([str(BAMMETRICS), TOOL, f"I={texts['odd']}", f"ANALYSIS_DIR={tmp_path}",
                           "PE=true", "F=x", "CHUNK=1"], capture_output=True, text=True)
    assert done.returncode != 0
    assert list(tmp_path.iterdir()) == []
