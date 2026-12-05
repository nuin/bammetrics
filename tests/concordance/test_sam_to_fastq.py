"""SamToFastq against Picard 3.5.0.

Every case runs both tools into a directory of their own through
`compare.compare_fastq`: the same file names, each plain FASTQ and `.md5`
byte for byte, each gzip FASTQ after inflation (tier B, docs/07 D324). Where
Picard fails, bammetrics must fail and leave no file (Picard leaves the files
it opened; docs/07).

Inputs: the fixture BAMs (`markdup.bam`, `revert.bam`, `mate_filter.bam` and
its queryname form, `oxog.bam`, `artifact.bam`, `duplicate_marking.bam`,
`ubam_tags.bam` of `tests/data/make_ubam_fixtures.py`), SAM text
(`markdup.sam`), a CRAM (`insert_size.cram` with `R=`), the foundation corpus
and t1 (coordinate sorted, mates apart, read at SILENT as Picard needs).
Options: the three single-file shapes, INTERLEAVE, RE_REVERSE, NON_PF and
non-primary records, the clipping actions with CLIPPING_MIN_LENGTH, the
trims, QUALITY and the maxima, gzip names, CREATE_MD5_FILE, COMPRESSION_LEVEL,
OUTPUT_PER_RG by PU and ID with and without gzip. Standard error: the
LENIENT `MATE_NOT_FOUND` line. Error parity: a pair without
SECOND_END_FASTQ, unpaired mates at STRICT, an illegal mate state, a read
group without PU, clip points outside a read, a quality action over 93, a
trim past a read, each validation and parser error.
"""
import subprocess

import pytest

from cases import BAMMETRICS, CORPUS, FIXTURES
from compare import compare_fastq
from run_picard import picard_env

TOOL = "SamToFastq"
REF = FIXTURES / "ref_100k.fa"
PAIRED = (("F", "r1.fastq"), ("F2", "r2.fastq"))
THREE = PAIRED + (("FU", "u.fastq"),)
SILENT = ["VALIDATION_STRINGENCY=SILENT"]
LENIENT = ["VALIDATION_STRINGENCY=LENIENT"]

SOURCES = {
    "markdup": FIXTURES / "markdup.bam",
    "revert": FIXTURES / "revert.bam",
    "mate_filter": FIXTURES / "mate_filter.bam",
    "mate_filter_queryname": FIXTURES / "mate_filter.queryname.bam",
    "oxog": FIXTURES / "oxog.bam",
    "artifact": FIXTURES / "artifact.bam",
    "duplicate_marking": FIXTURES / "duplicate_marking.bam",
    "ubam_tags": FIXTURES / "ubam_tags.bam",
    "markdup_sam": FIXTURES / "markdup.sam",
}


@pytest.mark.parametrize("name", sorted(SOURCES))
def test_three_files(name, tmp_path):
    compare_fastq(TOOL, SOURCES[name], LENIENT, workdir=tmp_path, outputs=THREE)


@pytest.mark.parametrize("name", ["markdup", "revert", "ubam_tags", "oxog"])
def test_unpaired_reads_go_to_fastq(name, tmp_path):
    compare_fastq(TOOL, SOURCES[name], LENIENT, workdir=tmp_path, outputs=PAIRED)


@pytest.mark.parametrize("args", [
    ["INTERLEAVE=true"],
    ["INTERLEAVE=true", "RE_REVERSE=false"],
    ["RE_REVERSE=false"],
    ["INCLUDE_NON_PF_READS=true"],
], ids=lambda a: "_".join(a))
@pytest.mark.parametrize("name", ["markdup", "ubam_tags", "revert"])
def test_modes(name, args, tmp_path):
    outputs = (("F", "r.fastq"),) if "INTERLEAVE=true" in args else THREE
    compare_fastq(TOOL, SOURCES[name], [*args, *LENIENT], workdir=tmp_path, outputs=outputs)


@pytest.mark.parametrize("args", [
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=X"],
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=N"],
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=2"],
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=300"],
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=X", "CLIPPING_MIN_LENGTH=8"],
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=N", "CLIPPING_MIN_LENGTH=25"],
    ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=X", "RE_REVERSE=false"],
    ["CLIPPING_ATTRIBUTE=ZZ", "CLIPPING_ACTION=X"],
    ["READ1_TRIM=3", "READ2_TRIM=5"],
    ["READ1_MAX_BASES_TO_WRITE=7", "READ2_MAX_BASES_TO_WRITE=0"],
    ["READ1_TRIM=2", "READ1_MAX_BASES_TO_WRITE=10", "READ2_TRIM=20"],
    ["QUALITY=20"],
    ["QUALITY=0"],
    ["QUALITY=35", "READ1_TRIM=1", "READ2_MAX_BASES_TO_WRITE=4"],
    ["INCLUDE_NON_PRIMARY_ALIGNMENTS=true", "INCLUDE_NON_PF_READS=true"],
], ids=lambda a: "_".join(a))
@pytest.mark.parametrize("name", ["ubam_tags", "markdup", "revert"])
def test_read_edits(name, args, tmp_path):
    """`ubam_tags` holds a read without qualities, whose `*` a trim past one character cuts
    outside: both fail there."""
    compare_fastq(TOOL, SOURCES[name], [*args, *LENIENT], workdir=tmp_path, outputs=THREE,
                  outcome="same")


@pytest.mark.parametrize("outputs", [
    (("F", "r1.fastq.gz"), ("F2", "r2.fq.gzip"), ("FU", "u.fastq")),
    (("F", "r1.fastq"), ("F2", "r2.fastq"), ("FU", "u.bfq")),
], ids=["gz", "bfq"])
@pytest.mark.parametrize("args", [[], ["CREATE_MD5_FILE=true"], ["COMPRESSION_LEVEL=1"],
                                  ["COMPRESSION_LEVEL=9", "CREATE_MD5_FILE=true"]],
                         ids=lambda a: "_".join(a) or "default")
def test_gzip_names_and_md5(outputs, args, tmp_path):
    compare_fastq(TOOL, SOURCES["markdup"], args, workdir=tmp_path, outputs=outputs)


def test_md5_of_plain_files(tmp_path):
    compare_fastq(TOOL, SOURCES["revert"], ["CREATE_MD5_FILE=true"], workdir=tmp_path,
                  outputs=THREE)


@pytest.mark.parametrize("args", [
    ["RG_TAG=ID"],
    ["RG_TAG=id", "COMPRESS_OUTPUTS_PER_RG=true"],
    ["RG_TAG=ID", "INTERLEAVE=true"],
    ["RG_TAG=PU"],
    [],
], ids=lambda a: "_".join(a) or "default")
@pytest.mark.parametrize("name", ["markdup", "ubam_tags", "revert", "oxog"])
def test_output_per_read_group(name, args, tmp_path):
    """By PU, `ubam_tags` (r3) and `oxog` have a read group without one: both fail."""
    by_pu = not any(a.lower() == "rg_tag=id" for a in args)
    outcome = "same" if by_pu and name in ("ubam_tags", "oxog") else "equal"
    compare_fastq(TOOL, SOURCES[name], ["OUTPUT_PER_RG=true", *args, *LENIENT],
                  workdir=tmp_path, outputs=(("OUTPUT_DIR", ""),), outcome=outcome)


def test_cram(tmp_path):
    compare_fastq(TOOL, FIXTURES / "insert_size.cram", [f"R={REF}", *LENIENT],
                  workdir=tmp_path, outputs=THREE)


@pytest.mark.parametrize("bam", ["foundation/corpus.bam", "t1.bam"])
def test_corpora(bam, tmp_path):
    path = CORPUS / bam
    if not path.exists():
        pytest.skip(f"{path} not generated")
    compare_fastq(TOOL, path, SILENT, workdir=tmp_path, outputs=THREE)
    compare_fastq(TOOL, path, [*SILENT, "OUTPUT_PER_RG=true", "RG_TAG=ID"], workdir=tmp_path,
                  outputs=(("OUTPUT_DIR", ""),))


@pytest.mark.parametrize("name,args,outputs", [
    ("markdup", [], (("F", "r.fastq"),)),
    ("mate_filter", [], THREE),
    ("mate_filter", ["INCLUDE_NON_PRIMARY_ALIGNMENTS=true", *LENIENT], THREE),
    ("ubam_tags", ["OUTPUT_PER_RG=true"], (("OUTPUT_DIR", ""),)),
    ("ubam_tags", ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=100"], THREE),
    ("ubam_tags", ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=-1"], THREE),
    ("ubam_tags", ["CLIPPING_ATTRIBUTE=CR", "CLIPPING_ACTION=X"], THREE),
    ("ubam_tags", ["CLIPPING_ATTRIBUTE=XTX", "CLIPPING_ACTION=X"], THREE),
    ("ubam_tags", ["READ1_TRIM=21"], THREE),
    ("ubam_tags", ["READ2_MAX_BASES_TO_WRITE=-1"], THREE),
    ("ubam_tags", ["INTERLEAVE=true"], THREE),
    ("ubam_tags", ["CLIPPING_ATTRIBUTE=XT"], THREE),
    ("ubam_tags", ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=x"], THREE),
    ("ubam_tags", ["OUTPUT_PER_RG=true", "RG_TAG=SM"], (("OUTPUT_DIR", ""),)),
    ("ubam_tags", ["OUTPUT_PER_RG=true"], (("F", "r.fastq"), ("OUTPUT_DIR", ""))),
    ("ubam_tags", [], (("F2", "r2.fastq"),)),
    ("ubam_tags", ["READ1_TRIM=abc"], THREE),
    ("ubam_tags", ["FOO=1"], THREE),
], ids=lambda v: v if isinstance(v, str) else None)
def test_error_parity(name, args, outputs, tmp_path):
    compare_fastq(TOOL, SOURCES[name], args, workdir=tmp_path, outputs=outputs, outcome="fail")


def run(cmd, env=None):
    return subprocess.run(cmd, capture_output=True, text=True, env=env)


@pytest.mark.parametrize("name,extra,count", [
    ("markdup", ["INCLUDE_NON_PRIMARY_ALIGNMENTS=true"], 2),
    ("mate_filter", [], 1),
])
def test_lenient_unpaired_line(name, extra, count, tmp_path):
    """Both print the `MATE_NOT_FOUND` line under LENIENT and exit 0."""
    lines = {}
    for side, cmd in (("picard", ["picard"]), ("bammetrics", [str(BAMMETRICS)])):
        out = tmp_path / side
        out.mkdir()
        done = run([*cmd, TOOL, f"I={SOURCES[name]}", f"F={out / 'a.fq'}", f"F2={out / 'b.fq'}",
                    *LENIENT, *extra],
                   env=picard_env() if side == "picard" else None)
        assert done.returncode == 0, done.stderr[-2000:]
        lines[side] = [line for line in done.stderr.splitlines() if "MATE_NOT_FOUND" in line]
    expected = f"Ignoring SAM validation error: ERROR::MATE_NOT_FOUND:Found {count} unpaired mates"
    assert lines["picard"] == [expected]
    assert lines["bammetrics"] == [expected]


def test_strict_unpaired_message(tmp_path):
    """Picard fails with its SAMFormatException text; bammetrics prints the same sentence."""
    out = tmp_path / "b"
    out.mkdir()
    done = run([str(BAMMETRICS), TOOL, f"I={SOURCES['mate_filter']}", f"F={out / 'a.fq'}",
                f"F2={out / 'b.fq'}"])
    assert done.returncode == 1
    assert "SAM validation error: ERROR::MATE_NOT_FOUND:Found 1 unpaired mates" in done.stderr
    assert not list(out.iterdir())


def test_read_group_name_collision_refused(tmp_path):
    """Two read groups whose safe names agree: Picard writes one file over the other and exits
    0; bammetrics refuses before the read and writes nothing (docs/07)."""
    sam = tmp_path / "dup.sam"
    sam.write_text("@HD\tVN:1.6\n@RG\tID:a\tSM:s\tPU:x y\n@RG\tID:b\tSM:s\tPU:x/y\n"
                   "r\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:a\n")
    out = tmp_path / "out"
    out.mkdir()
    done = run([str(BAMMETRICS), TOOL, f"I={sam}", "OUTPUT_PER_RG=true", f"OUTPUT_DIR={out}"])
    assert done.returncode != 0
    assert "x_y_1.fastq" in done.stderr
    assert not list(out.iterdir())


def test_verb_equals_picard_face(tmp_path):
    """`bammetrics sam-to-fastq BAM -o r1 --second-end-fastq r2` writes the bytes of the Picard
    face."""
    face, verb = tmp_path / "face", tmp_path / "verb"
    for d in (face, verb):
        d.mkdir()
    bam = SOURCES["revert"]
    assert run([str(BAMMETRICS), TOOL, f"I={bam}", f"F={face / 'r1.fq'}",
                f"F2={face / 'r2.fq'}"]).returncode == 0
    done = run([str(BAMMETRICS), "sam-to-fastq", str(bam), "-o", str(verb / "r1.fq"),
                "--second-end-fastq", str(verb / "r2.fq")])
    assert done.returncode == 0, done.stderr
    for name in ("r1.fq", "r2.fq"):
        assert (face / name).read_bytes() == (verb / name).read_bytes()
