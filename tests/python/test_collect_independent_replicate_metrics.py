"""collect_independent_replicate_metrics(): Picard's CollectIndependentReplicateMetrics from Python, against
the verb and the Picard face on tests/data/replicates (sets.bam with its index, sets.vcf).
vcf= is required, matrix_output= the optional UMI confusion matrix, output= the metrics file.
The byte comparisons need target/release/bammetrics."""
import subprocess
from pathlib import Path

import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data" / "replicates"
BAM, VCF = DATA / "sets.bam", DATA / "sets.vcf"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def body(path):
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


@needs_cli
def test_function_equals_verb(tmp_path):
    out, matrix = tmp_path / "py.txt", tmp_path / "py.matrix"
    rows = bm.collect_independent_replicate_metrics(BAM, vcf=VCF, output=out, matrix_output=matrix)
    assert rows
    verb_out, verb_matrix = tmp_path / "verb.txt", tmp_path / "verb.matrix"
    done = subprocess.run(
        [CLI, "independent-replicate", BAM, "--vcf", VCF, "-o", verb_out, "--matrix-output", verb_matrix],
        capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert body(out) == body(verb_out)
    assert body(matrix) == body(verb_matrix)
    face_out, face_matrix = tmp_path / "face.txt", tmp_path / "face.matrix"
    subprocess.run([CLI, "CollectIndependentReplicateMetrics", f"I={BAM}", f"V={VCF}", f"O={face_out}",
                    f"MO={face_matrix}"], check=True, capture_output=True)
    assert body(out) == body(face_out)
    assert body(matrix) == body(face_matrix)


@needs_cli
def test_matrix_output_keyword(tmp_path):
    """No matrix file without matrix_output=; the matrix keys read as texts."""
    out = tmp_path / "o.txt"
    bm.collect_independent_replicate_metrics(BAM, vcf=VCF, output=out)
    assert out.exists() and not list(tmp_path.glob("*matrix*"))
    matrix = tmp_path / "o.matrix"
    bm.collect_independent_replicate_metrics(BAM, vcf=VCF, output=out, matrix_output=matrix)
    assert matrix.exists() and "ComparableTuple" in matrix.read_text()


def test_vcf_keyword_required():
    with pytest.raises(bm.UsageError, match="VCF"):
        bm.collect_independent_replicate_metrics(BAM)


@needs_cli
def test_input_without_an_index_is_refused(tmp_path):
    with pytest.raises(Exception, match="INPUT file must have an index"):
        bm.collect_independent_replicate_metrics(DATA / "sets_noindex.bam", vcf=VCF, output=tmp_path / "o.txt")
    assert list(tmp_path.iterdir()) == []
