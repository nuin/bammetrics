"""merge_bam_alignment(): Picard's MergeBamAlignment from Python, against the verb on the
committed fixtures. The byte comparisons need target/release/bammetrics."""
import ast
import subprocess
from pathlib import Path

import pysam
import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data" / "merge_alignment"
UBAM = DATA / "ubam.bam"
ALIGNED = DATA / "aligned.bam"
REF = DATA / "ref.fa"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def records(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as reads:
        return [record.to_string() for record in reads]


@needs_cli
def test_function_equals_verb(tmp_path):
    out = tmp_path / "py.bam"
    bm.merge_bam_alignment(UBAM, out, REF, aligned_bam=ALIGNED, sort_order="queryname")
    verb_out = tmp_path / "verb.bam"
    done = subprocess.run(
        [CLI, "merge-bam-alignment", "--unmapped-bam", UBAM, "--aligned-bam", ALIGNED,
         "-R", REF, "-o", verb_out, "--sort-order", "queryname"],
        capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert records(out) == records(verb_out)
    assert records(out)


def test_merge_bam_alignment_takes_unmapped_first():
    stub = ast.parse((ROOT / "bammetrics.pyi").read_text())
    (function,) = [n for n in stub.body
                   if isinstance(n, ast.FunctionDef) and n.name == "merge_bam_alignment"]
    assert [a.arg for a in function.args.args] == ["unmapped_bam", "output", "reference_sequence"]


@needs_cli
def test_positional_arguments_follow_the_stub(tmp_path):
    out = tmp_path / "positional.bam"
    bm.merge_bam_alignment(str(UBAM), str(out), str(REF), aligned_bam=str(ALIGNED))
    assert records(out)


def test_merge_bam_alignment_is_not_a_step():
    with pytest.raises(bm.UsageError, match="unmapped BAM and aligned BAMs together"):
        bm.step("merge_bam_alignment", aligned_bam=str(ALIGNED))
