"""NormalizeFasta against Picard 3.5.0: the OUTPUT file byte for byte (a .gz inflated), the
warning lines of an empty sequence and error parity (both fail, bammetrics leaves no OUTPUT).

Inputs are hand-written FASTAs: lower case, IUPAC, CRLF and CR line ends, names with
descriptions, tabs and blanks, blank lines, no final newline, empty sequences (first,
middle, last, adjacent), widths 1, 7, 60, 100, 101 and 5000, a sequence of exactly a
multiple of LINE_LENGTH, bytes above 0x7F in a name and in the bases, a NUL byte, duplicate
names, an empty file and a file of newlines, plain gzip and bgzip input, gzip output.
Options: LINE_LENGTH 1, 2, 7, 50, 100, 101, 1000, 2147483647, -5, -2147483648 and 0 (both
tools fail at the second base of a sequence; a file of one-base sequences completes);
TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE with and without a .fai (and a .gzi for bgzip);
a .dict beside the FASTA with a shorter, longer, missing and fewer entries and no @SQ line.

Where bammetrics differs on purpose (KNOWN_DIFFERENCES.md), checked here: a failed run
leaves no OUTPUT (Picard leaves an empty or partial file), a gzip OUTPUT is BGZF (compared
inflated), an OUTPUT that is a hard link of the input is refused by device and inode.
"""
import gzip
import re
import shutil
import subprocess

import pytest

from cases import BAMMETRICS, ROOT
from conftest import RESULTS
from run_picard import picard_env

TOOL = "NormalizeFasta"
DATA = ROOT / "tests" / "data"

SEQ = b"ACGTacgtNNRYKMacgtACGTAC" * 13

FASTAS = {
    "plain": b">chr1 first sequence\nACGTACGTAC\nGGTT\n>chr2\tsecond\nNNNNacgtac\n",
    "iupac_lower": b">a\nacgtnRYKMSWBDHVN-*.acgt\nNNnn\n",
    "crlf": b">a desc\r\nACGTAC\r\nGTAC\r\n>b\r\nTTTT\r\n",
    "cr": b">a desc\rACGTAC\rGTAC\r>b\rTTTT\r",
    "mixed_ends": b">a\r\nACGT\rAC\nGT\n>b\nTT\r\n",
    "blank_lines": b"\n\n>a\n\nACGT\n\n\nAC\n\n>b\n\nGG\n\n",
    "no_final_newline": b">a\nACGTACGT\n>b\nGGGGCC",
    "empty_sequences": b">e1\n>a\nACGT\n>e2\n>e3\n>b\nGG\n>e4\n",
    "only_empty": b">e1\n>e2\n",
    "tabs_blanks": b">  a \t b  \nAC GT\tAC \n GT  \n>   \nAC\n",
    "internal_blanks": b">a\nAC GT AC\n  \nGT\t\tGT\n",
    "gt_in_line": b">a\nAC>GT\nA>\n",
    "multiple_of_line": b">a\n" + b"ACGT" * 25 + b"\n>b\n" + b"ACGT" * 25 + b"A\n>c\n" + b"A" * 200 + b"\n",
    "wrapped_7": b">a\n" + b"\n".join(SEQ[i:i + 7] for i in range(0, len(SEQ), 7)) + b"\n",
    "wrapped_60": b">a\n" + b"\n".join(SEQ[i:i + 60] for i in range(0, len(SEQ), 60)) + b"\n>b\nAC\n",
    "one_line_5000": b">a\n" + (b"ACGTN" * 1000) + b"\n>b\n" + (b"GATTACA" * 715) + b"\n",
    "width_1": b">a\nA\nC\nG\nT\n>b\nN\n",
    "high_bytes": b">n\xe9\xc3\xa9\xff\nA\xe9\x80\xff\xc0\xbfAC\n>\x80\xfe\nGG\xa9\n",
    "nul": b">a\x00b\nAC\x00GT\n",
    "duplicate_names": b">a\nAC\n>a\nGT\n>a\n",
    "name_4095": b">" + b"n" * 4095 + b"\nACGT\n",
    "name_4096": b">" + b"n" * 4096 + b"\nACGT\n",
    "empty_file": b"",
    "newlines_only": b"\n\n\n",
    "one_base_sequences": b">a\nA\n>b\nC\n>c\n>d\nG\n",
}

LINE_LENGTHS = ["1", "2", "7", "50", "100", "101", "1000", "2147483647", "-5", "-2147483648"]


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", TOOL, *args], env=picard_env(), capture_output=True,
                              text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True,
                          cwd=cwd)


def inflated(path):
    data = path.read_bytes()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def warnings(result):
    """The NormalizeFasta log lines of stderr without their timestamp."""
    lines = []
    for line in result.stderr.splitlines():
        if line.startswith("WARNING\t") and "\tNormalizeFasta\t" in line:
            lines.append(re.sub(r"^(\w+)\t[^\t]*\t(NormalizeFasta)\t", r"\1\t\2\t", line)
                         if re.match(r"^\w+\t\d{4}-", line) else line)
    return lines


def compare(fasta, args, tmp_path, label, suffix=".fa"):
    """Both tools on `fasta`: OUTPUT equal after inflation, the same log lines."""
    results, outputs = {}, {}
    for side in ("picard", "ours"):
        out = tmp_path / f"{side}{suffix}"
        out.unlink(missing_ok=True)
        results[side] = run(side, [f"I={fasta}", f"O={out}", *args])
        assert results[side].returncode == 0, f"{side} {label}: {results[side].stderr[-800:]}"
        outputs[side] = inflated(out)
    assert outputs["picard"] == outputs["ours"], f"{label}: {outputs}"
    assert warnings(results["picard"]) == warnings(results["ours"]), label
    RESULTS.append((f"{TOOL} {label}", 1, 1, "file identical"))
    return outputs["ours"]


def both_fail(fasta, args, tmp_path, label):
    ours_out = tmp_path / "ours_fail.fa"
    ours_out.unlink(missing_ok=True)
    picard = run("picard", [f"I={fasta}", f"O={tmp_path / 'picard_fail.fa'}", *args])
    ours = run("ours", [f"I={fasta}", f"O={ours_out}", *args])
    assert picard.returncode != 0, f"Picard {label} passed"
    assert ours.returncode != 0, f"bammetrics {label} passed"
    assert not ours_out.exists(), f"bammetrics {label} left {ours_out}"
    RESULTS.append((f"{TOOL} {label}", 0, 0, "both exit non-zero, no file"))
    return picard, ours


def write(tmp_path, name, data):
    directory = tmp_path / "in"
    directory.mkdir(exist_ok=True)
    path = directory / name
    path.write_bytes(data)
    return path


@pytest.mark.parametrize("name", sorted(FASTAS))
def test_default_line_length(tmp_path, name):
    compare(write(tmp_path, f"{name}.fa", FASTAS[name]), [], tmp_path, name)


@pytest.mark.parametrize("length", LINE_LENGTHS)
@pytest.mark.parametrize("name", ["plain", "multiple_of_line", "wrapped_7", "empty_sequences",
                                  "high_bytes", "one_line_5000", "crlf"])
def test_line_length(tmp_path, name, length):
    out = compare(write(tmp_path, f"{name}.fa", FASTAS[name]), [f"LINE_LENGTH={length}"],
                  tmp_path, f"{name} LINE_LENGTH={length}")
    assert out.endswith(b"\n") or out == b""


def test_line_length_values_differ(tmp_path):
    fasta = write(tmp_path, "w.fa", FASTAS["one_line_5000"])
    seen = {compare(fasta, [f"LINE_LENGTH={n}"], tmp_path, f"distinct {n}")
            for n in ("50", "60", "101")}
    assert len(seen) == 3


def test_line_length_zero(tmp_path):
    both_fail(write(tmp_path, "p.fa", FASTAS["plain"]), ["LINE_LENGTH=0"], tmp_path, "L=0")
    # One-base sequences never reach the division.
    compare(write(tmp_path, "o.fa", FASTAS["one_base_sequences"]), ["LINE_LENGTH=0"], tmp_path,
            "L=0 one-base sequences")
    compare(write(tmp_path, "e.fa", FASTAS["only_empty"]), ["LINE_LENGTH=0"], tmp_path,
            "L=0 empty sequences")


def test_line_length_not_a_number(tmp_path):
    fasta = write(tmp_path, "p.fa", FASTAS["plain"])
    both_fail(fasta, ["LINE_LENGTH=abc"], tmp_path, "L=abc")
    both_fail(fasta, ["LINE_LENGTH=2147483648"], tmp_path, "L=2^31")


def faidx(path):
    subprocess.run(["samtools", "faidx", str(path)], check=True, capture_output=True)


def write_dict(path, lengths, names=None):
    stem = path.name.removesuffix(".gz").rsplit(".", 1)[0]
    lines = ["@HD\tVN:1.6"]
    for index, length in enumerate(lengths):
        name = names[index] if names else f"s{index}"
        lines.append(f"@SQ\tSN:{name}\tLN:{length}")
    (path.parent / f"{stem}.dict").write_text("\n".join(lines) + "\n")


TRUNCATE = ["TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE=true"]
SPACED = b">chr1 first one\nACGTACGTAC\nGGTTAC\n>chr2\tsecond\nNNNNacgtac\nAC\n>chr3  third\nGG\n"


@pytest.mark.parametrize("truncate", [False, True])
@pytest.mark.parametrize("fai", [False, True])
@pytest.mark.parametrize("width", [4, 7, 60])
def test_truncate_with_and_without_fai(tmp_path, truncate, fai, width):
    body = b"".join(b">%s\n%s\n" % (name, b"\n".join(SEQ[i:i + width] for i in range(0, 40, width)))
                    for name in (b"a first", b"b\tsecond", b"c"))
    fasta = write(tmp_path, "t.fa", body)
    if fai:
        faidx(fasta)
    compare(fasta, TRUNCATE if truncate else [], tmp_path,
            f"truncate={truncate} fai={fai} width={width}")


@pytest.mark.parametrize("name", ["plain", "tabs_blanks", "crlf", "high_bytes", "empty_sequences"])
def test_truncate_text_reader(tmp_path, name):
    compare(write(tmp_path, f"{name}.fa", FASTAS[name]), TRUNCATE, tmp_path, f"truncate {name}")


def test_truncate_changes_the_bytes(tmp_path):
    fasta = write(tmp_path, "s.fa", SPACED)
    plain = compare(fasta, [], tmp_path, "spaced plain")
    cut = compare(fasta, TRUNCATE, tmp_path, "spaced truncate")
    assert plain != cut


def test_stale_fai_with_truncate(tmp_path):
    """The indexed reader trusts the .fai: Picard and bammetrics read the same bases."""
    fasta = write(tmp_path, "s.fa", SPACED)
    faidx(fasta)
    compare(fasta, TRUNCATE, tmp_path, "truncate with .fai")
    (tmp_path / "in" / "s.fa.fai").write_text("chr1\t10\t17\t10\t11\n")
    compare(fasta, TRUNCATE, tmp_path, "truncate with a one-contig .fai")


def test_dictionary_beside_the_fasta(tmp_path):
    data = b">a first\nACGTACGTAC\nGGTT\n>b\nTTTTGGGG\n"
    fasta = write(tmp_path, "d.fa", data)
    write_dict(fasta, [14, 8])
    compare(fasta, [], tmp_path, "dict equal")
    write_dict(fasta, [30, 30])
    compare(fasta, [], tmp_path, "dict longer")
    write_dict(fasta, [14, 3])
    compare(fasta, [], tmp_path, "dict shorter last")
    write_dict(fasta, [14])
    both_fail(fasta, [], tmp_path, "dict with fewer entries")
    write_dict(fasta, [])
    compare(fasta, [], tmp_path, "dict with no @SQ line")
    write_dict(fasta, [5, 8])
    both_fail(fasta, [], tmp_path, "dict shorter, the rest is not a header")
    # The extension form: x.fa.dict beside x.fa.
    (tmp_path / "in" / "d.dict").unlink()
    (tmp_path / "in" / "d.fa.dict").write_text("@HD\tVN:1.6\n@SQ\tSN:a\tLN:6\n@SQ\tSN:b\tLN:8\n")
    both_fail(fasta, [], tmp_path, "d.fa.dict shorter")


def test_dictionary_names_are_not_used(tmp_path):
    fasta = write(tmp_path, "n.fa", b">a\nACGT\n>b\nGG\n")
    write_dict(fasta, [4, 2], names=["zz", "yy"])
    compare(fasta, [], tmp_path, "dict with other names")


def test_gzip_input_and_output(tmp_path):
    plain = FASTAS["plain"]
    gz = tmp_path / "in"
    gz.mkdir(exist_ok=True)
    (gz / "p.fa.gz").write_bytes(gzip.compress(plain))
    compare(gz / "p.fa.gz", ["LINE_LENGTH=4"], tmp_path, "gzip input")
    two = gzip.compress(b">a\nACGT\n") + gzip.compress(b">b\nGGGG\n")
    (gz / "t.fa.gz").write_bytes(two)
    compare(gz / "t.fa.gz", [], tmp_path, "gzip two members")
    shutil.copy(gz / "p.fa.gz", gz / "b.fa")
    (gz / "b.fa").write_bytes(plain)
    subprocess.run(["bgzip", "-i", "-f", str(gz / "b.fa")], check=True)
    faidx(gz / "b.fa.gz")
    compare(gz / "b.fa.gz", ["LINE_LENGTH=6"], tmp_path, "bgzip input")
    compare(gz / "b.fa.gz", ["LINE_LENGTH=6", *TRUNCATE], tmp_path, "bgzip input truncate .fai .gzi")
    fasta = write(tmp_path, "p.fa", plain)
    for suffix in (".fa.gz", ".gzip", ".bfq"):
        compare(fasta, ["LINE_LENGTH=5"], tmp_path, f"output {suffix}", suffix=suffix)
    # .bgz is not a gzip name for Picard: the file stays plain text.
    ours = tmp_path / "o.fa.bgz"
    assert run("ours", [f"I={fasta}", f"O={ours}"]).returncode == 0
    assert ours.read_bytes()[:2] != b"\x1f\x8b"


@pytest.mark.parametrize("extension", [".fa", ".fasta", ".fas", ".fna", ".txt"])
def test_extensions(tmp_path, extension):
    compare(write(tmp_path, f"x{extension}", FASTAS["plain"]), [], tmp_path, f"extension {extension}")


@pytest.mark.parametrize("fixture", ["ref_100k.fa"])
def test_fixture_reference(tmp_path, fixture):
    fasta = tmp_path / "in" / fixture
    fasta.parent.mkdir(exist_ok=True)
    shutil.copy(DATA / fixture, fasta)
    shutil.copy(DATA / f"{fixture}.fai", fasta.with_name(f"{fixture}.fai"))
    shutil.copy(DATA / "chr1.dict", fasta.with_suffix(".dict"))
    compare(fasta, [], tmp_path, "ref_100k")
    compare(fasta, ["LINE_LENGTH=60", *TRUNCATE], tmp_path, "ref_100k truncate")


def test_corpus_reference(corpus, tmp_path):
    compare(corpus / "ref.fa", ["LINE_LENGTH=70"], tmp_path, "corpus ref")


def test_errors(tmp_path):
    both_fail(write(tmp_path, "bad.fa", b"ACGT\n>a\nAC\n"), [], tmp_path, "no leading >")
    both_fail(write(tmp_path, "noname.fa", b">\nAC\n"), [], tmp_path, "missing name")
    both_fail(write(tmp_path, "long.fa", b">" + b"n" * 4097 + b"\nAC\n"), [], tmp_path,
              "name of 4097 bytes")
    both_fail(write(tmp_path, "x.xyz", FASTAS["plain"]), [], tmp_path, "extension .xyz")
    both_fail(tmp_path / "missing.fa", [], tmp_path, "missing input")
    both_fail(write(tmp_path, "garbage.fa.gz", b"not gzip\n"), [], tmp_path, "garbage gzip")
    both_fail(write(tmp_path, "x.fa.bgz", FASTAS["plain"]), [], tmp_path, "extension .fa.bgz")
    both_fail(write(tmp_path, "d.fa", b">a\nAC\n"), ["BOGUS=1"], tmp_path, "unknown option")


def test_output_errors(tmp_path):
    fasta = write(tmp_path, "p.fa", FASTAS["plain"])
    for label, out in (("directory", tmp_path), ("missing parent", tmp_path / "no" / "o.fa"),
                       ("same file", fasta)):
        picard = run("picard", [f"I={fasta}", f"O={out}"])
        ours = run("ours", [f"I={fasta}", f"O={out}"])
        assert picard.returncode != 0 and ours.returncode != 0, label
        RESULTS.append((f"{TOOL} output {label}", 0, 0, "both exit non-zero"))
    assert fasta.read_bytes() == FASTAS["plain"]
    # Picard truncates INPUT through a spelling it does not compare; bammetrics refuses
    # a hard link by device and inode.
    link = tmp_path / "in" / "link.fa"
    link.hardlink_to(fasta)
    ours = run("ours", [f"I={fasta}", f"O={link}"])
    assert ours.returncode != 0
    assert fasta.read_bytes() == FASTAS["plain"]


def test_failed_run_keeps_an_earlier_output(tmp_path):
    fasta = write(tmp_path, "p.fa", FASTAS["plain"])
    out = tmp_path / "keep.fa"
    out.write_bytes(b"earlier\n")
    result = run("ours", [f"I={fasta}", f"O={out}", "LINE_LENGTH=0"])
    assert result.returncode != 0
    assert out.read_bytes() == b"earlier\n"


def test_verb_and_picard_syntax(tmp_path):
    fasta = write(tmp_path, "p.fa", FASTAS["plain"])
    picard = tmp_path / "picard.fa"
    assert run("picard", [f"I={fasta}", f"O={picard}", "LINE_LENGTH=4"]).returncode == 0
    for argv in ([str(BAMMETRICS), "normalize-fasta", str(fasta), "-o", str(tmp_path / "v.fa"),
                  "--line-length", "4"],
                 [str(BAMMETRICS), TOOL, "--INPUT", str(fasta), "--OUTPUT", str(tmp_path / "w.fa"),
                  "--LINE_LENGTH", "4"]):
        assert subprocess.run(argv, capture_output=True, text=True).returncode == 0
    assert (tmp_path / "v.fa").read_bytes() == picard.read_bytes()
    assert (tmp_path / "w.fa").read_bytes() == picard.read_bytes()


def test_samtools_reads_the_output_back(tmp_path):
    fasta = write(tmp_path, "m.fa", FASTAS["multiple_of_line"])
    out = tmp_path / "n.fa"
    assert run("ours", [f"I={fasta}", f"O={out}", "LINE_LENGTH=60"]).returncode == 0
    subprocess.run(["samtools", "faidx", str(out)], check=True, capture_output=True)
    for contig in ("a", "b", "c"):
        original = subprocess.run(["samtools", "faidx", str(fasta), contig], check=True,
                                  capture_output=True).stdout.replace(b"\n", b"")
        again = subprocess.run(["samtools", "faidx", str(out), contig], check=True,
                               capture_output=True).stdout.replace(b"\n", b"")
        assert original == again


def test_warning_line_and_verbosity(tmp_path):
    fasta = write(tmp_path, "e.fa", FASTAS["empty_sequences"])
    for extra in ([], ["VERBOSITY=ERROR"], ["QUIET=true"]):
        picard = run("picard", [f"I={fasta}", f"O={tmp_path / 'p.fa'}", *extra])
        ours = run("ours", [f"I={fasta}", f"O={tmp_path / 'o.fa'}", *extra])
        assert picard.returncode == 0 and ours.returncode == 0
        assert warnings(picard) == warnings(ours), extra
        if not extra:
            assert len(warnings(ours)) == 4
