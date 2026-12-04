"""SortGff against Picard 3.5.0: the whole output file, byte for byte (inflated for a .gz
name), or both tools failing with Picard's message in bammetrics' error and no file
left by bammetrics.

Inputs: Picard's own SortGff test files (tests/data/sort_gff, each unsorted file at
nRecordsInMemory=1 as SortGffTest runs it and at the default, and with standard.dict and
reverse.dict); the synthetic GFF3 cases of liftover_inputs.GFF and
make_sort_gff_fixtures.EXTRA (field forms, URL escapes, comments and directives,
sequence regions, CR and CRLF, version lines, keys a spill changes) at the default and at
nRecordsInMemory=1, where Picard writes every feature to a run file and reads it back;
dictionaries of every kind the extractor reads (.dict, FASTA, VCF with and without
##contig lines, a missing file, an unknown type); input and output names; gzip and BGZF
input; nRecordsInMemory 0, -1 and 2; a seeded 20,000-feature GFF3 of gene families at the
default, 1000 and 1; and 20,000 features of one start at runs of 8,000 and 20,000, where
parallelSort moves ties on a host of more than two processors.

bammetrics alone: an OUTPUT that is the INPUT is refused (exit 1 on the Picard face, 2
on the verb; Picard sorts in place), and a
failed run keeps an earlier OUTPUT.
"""
import gzip
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import liftover_inputs
from cases import BAMMETRICS
from conftest import RESULTS
from run_picard import picard_env

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "data"))
import make_sort_gff_fixtures  # noqa: E402

TOOL = "SortGff"
DATA = Path(__file__).resolve().parents[1] / "data" / "sort_gff"
SEEN = {"files": 0, "errors": 0, "lines": 0}


def picard(args):
    return subprocess.run(["picard", TOOL, *args], env=picard_env(), capture_output=True, text=True)


def ours(args, face=TOOL):
    return subprocess.run([str(BAMMETRICS), face, *args], capture_output=True, text=True)


def content(path):
    data = path.read_bytes()
    return gzip.decompress(data) if path.name.endswith(".gz") else data


def exception(stderr):
    """Picard's first exception message without its class."""
    for line in stderr.splitlines():
        if line.startswith("Exception in thread"):
            message = line.split(" ", 4)[-1]
            head, _, rest = message.partition(": ")
            return rest if "Exception" in head else message
    return None


def compare(source, args, tmp_path, label, out_name="out.gff3", outcome="same"):
    """Run both tools on `source`. `outcome` "same": Picard decides; "fail": both must fail."""
    picard_out, ours_out = tmp_path / "picard" / out_name, tmp_path / "ours" / out_name
    picard_out.parent.mkdir(exist_ok=True)
    ours_out.parent.mkdir(exist_ok=True)
    p = picard([f"I={source}", f"O={picard_out}", *args])
    o = ours([f"I={source}", f"O={ours_out}", *args])
    if p.returncode != 0 or outcome == "fail":
        assert p.returncode != 0, f"{label}: Picard succeeded"
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-800:]}"
        assert not ours_out.exists(), f"{label}: bammetrics failed and left {ours_out}"
        said = exception(p.stderr)
        if said is not None:
            said = said.replace(str(picard_out.parent), str(ours_out.parent))
            assert said in o.stderr, f"{label}: Picard said {said!r}, bammetrics {o.stderr!r}"
        SEEN["errors"] += 1
        RESULTS.append((f"{TOOL} {label}", 0, 0, "both fail, same message"))
        return None
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    expected, got = content(picard_out), content(ours_out)
    assert expected == got, f"{label}:\nPicard:\n{expected[:3000]!r}\nbammetrics:\n{got[:3000]!r}"
    lines = expected.count(b"\n")
    SEEN["files"] += 1
    SEEN["lines"] += lines
    RESULTS.append((f"{TOOL} {label}", lines, lines, "identical"))
    return expected


PICARD_FILES = sorted(p.name for p in DATA.glob("*.unsorted*.gff3"))
SYNTHETIC = sorted(make_sort_gff_fixtures.cases())


@pytest.mark.parametrize("name", PICARD_FILES)
@pytest.mark.parametrize("records", [None, "1"])
def test_picard_test_files(tmp_path, name, records):
    args = [] if records is None else [f"nRecordsInMemory={records}"]
    compare(DATA / name, args, tmp_path, f"{name} {records or 'default'}")


@pytest.mark.parametrize("dictionary", ["standard.dict", "reverse.dict"])
def test_picard_dictionaries(tmp_path, dictionary):
    compare(DATA / "basic.unsorted.gff3", [f"SD={DATA / dictionary}", "nRecordsInMemory=1"], tmp_path,
            f"basic {dictionary}")


@pytest.mark.parametrize("name", SYNTHETIC)
@pytest.mark.parametrize("records", [None, "1", "2"])
def test_synthetic(tmp_path, name, records):
    source = tmp_path / name
    source.write_bytes(make_sort_gff_fixtures.cases()[name])
    args = [] if records is None else [f"nRecordsInMemory={records}"]
    compare(source, args, tmp_path, f"{name} {records or 'default'}")


@pytest.fixture(scope="module")
def dictionaries(tmp_path_factory):
    out = tmp_path_factory.mktemp("dicts")
    (out / "dd.gff3").write_bytes(liftover_inputs.GFF["dd.gff3"])
    (out / "dd.dict").write_text(liftover_inputs.DD_DICT)
    (out / "ref.fa").write_text(">c2\nACGT\n>c1\nACGT\n>zz\nAC\n")
    (out / "ref.dict").write_text("@HD\tVN:1.6\n@SQ\tSN:c2\tLN:4\n@SQ\tSN:c1\tLN:4\n@SQ\tSN:zz\tLN:2\n")
    (out / "ref.fa.fai").write_text("c2\t4\t4\t4\t5\nc1\t4\t13\t4\t5\nzz\t2\t22\t2\t3\n")
    head = "##fileformat=VCFv4.2\n"
    tail = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    (out / "contigs.vcf").write_text(head + "##contig=<ID=yy,length=9>\n##contig=<ID=c1,length=9>\n" + tail)
    (out / "nocontigs.vcf").write_text(head + tail)
    (out / "list.interval_list").write_text("@HD\tVN:1.6\n@SQ\tSN:zz\tLN:9\n@SQ\tSN:BB\tLN:9\n")
    return out


@pytest.mark.parametrize("dictionary", ["dd.dict", "ref.fa", "contigs.vcf", "nocontigs.vcf",
                                        "list.interval_list", "missing.dict", "dd.gff3"])
def test_dictionary_kinds(dictionaries, tmp_path, dictionary):
    compare(dictionaries / "dd.gff3", [f"SD={dictionaries / dictionary}"], tmp_path, f"dd SD={dictionary}")


@pytest.mark.parametrize("records", ["0", "-1"])
def test_records_in_memory_refused(tmp_path, records):
    compare(DATA / "h.gff3", [f"nRecordsInMemory={records}"], tmp_path, f"h n={records}", outcome="fail")


@pytest.mark.parametrize("name", ["in.txt", "e2.GFF3"])
def test_input_names_refused(tmp_path, name):
    source = tmp_path / name
    shutil.copy(DATA / "h.gff3", source)
    compare(source, [], tmp_path, f"input {name}", outcome="fail")


@pytest.mark.parametrize("name", ["x.out.txt", "x.out.GFF3", "x.out.gff", "x.out.gff3.gz", "x.out.gff.gz"])
def test_output_names(tmp_path, name):
    compare(DATA / "h.gff3", [], tmp_path, f"output {name}", out_name=name)


@pytest.mark.parametrize("kind", ["gzip", "bgzf"])
def test_compressed_input(tmp_path, kind):
    source = tmp_path / "h.gff3.gz"
    data = (DATA / "h.gff3").read_bytes()
    if kind == "gzip":
        source.write_bytes(gzip.compress(data))
    else:
        subprocess.run(["bgzip", "-c", str(DATA / "h.gff3")], stdout=source.open("wb"), check=True)
    compare(source, ["nRecordsInMemory=2"], tmp_path, f"h.gff3.gz {kind}")


@pytest.fixture(scope="module")
def families(tmp_path_factory):
    path = tmp_path_factory.mktemp("families") / "families.gff3"
    path.write_bytes(liftover_inputs.gff_families(20_000))
    return path


@pytest.mark.parametrize("records", [None, "1000", "1"])
def test_families_at_scale(families, tmp_path, records):
    args = [] if records is None else [f"nRecordsInMemory={records}"]
    compare(families, args, tmp_path, f"families {records or 'default'}")


@pytest.mark.parametrize("records", ["8000", "20000"])
def test_ties_in_runs(tmp_path, records):
    source = tmp_path / "ties.gff3"
    body = "".join(f"c1\tsrc\tgene\t7\t9\t.\t+\t.\tID=f{i}\n" for i in range(20_000))
    source.write_text("##gff-version 3\n" + body)
    compare(source, [f"nRecordsInMemory={records}"], tmp_path, f"ties {records}")


def test_bammetrics_alone(tmp_path):
    inplace = tmp_path / "in.gff3"
    shutil.copy(DATA / "h.gff3", inplace)
    done = ours([f"I={inplace}", f"O={inplace}"])
    assert done.returncode == 1 and "is an input" in done.stderr, done.stderr
    done = ours([str(inplace), "-o", str(inplace)], face="sort-gff")
    assert done.returncode == 2 and "is an input" in done.stderr, done.stderr
    assert inplace.read_bytes() == (DATA / "h.gff3").read_bytes()
    earlier = tmp_path / "out.gff3"
    earlier.write_text("earlier\n")
    done = ours([f"I={DATA / 'ws.gff3'}", f"O={earlier}", "nRecordsInMemory=1"])
    assert done.returncode == 1, done.stderr
    assert earlier.read_text() == "earlier\n"
    done = ours([str(DATA / "h.gff3"), "-o", str(earlier)], face="sort-gff")
    assert done.returncode == 0, done.stderr
    assert earlier.read_bytes() == (DATA / "expected" / "h.gff3").read_bytes()
