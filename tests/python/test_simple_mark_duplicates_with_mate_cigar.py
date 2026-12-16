"""simple_mark_duplicates_with_mate_cigar(): Picard's SimpleMarkDuplicatesWithMateCigar from Python, against the verb and the
Picard face on markdup.bam. output= is the BAM, metrics_file= the metrics. The byte
comparisons need target/release/bammetrics."""
import subprocess
from pathlib import Path

import pysam
import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
BAM = ROOT / "tests" / "data" / "markdup.bam"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def records(path):
    with pysam.AlignmentFile(str(path)) as reads:
        return [record.to_string() for record in reads]


def body(path):
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


@needs_cli
def test_function_equals_verb(tmp_path):
    out, metrics = tmp_path / "py.bam", tmp_path / "py.txt"
    rows = bm.simple_mark_duplicates_with_mate_cigar(BAM, output=out, metrics_file=metrics, remove_duplicates=True)
    assert rows is not None
    verb_out, verb_metrics = tmp_path / "verb.bam", tmp_path / "verb.txt"
    done = subprocess.run(
        [CLI, "simple-mark-duplicates-with-mate-cigar", BAM, "-o", verb_out, "--metrics-file", verb_metrics,
         "--remove-duplicates"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert records(out) == records(verb_out)
    assert body(metrics) == body(verb_metrics)
    picard_out, picard_metrics = tmp_path / "face.bam", tmp_path / "face.txt"
    subprocess.run([CLI, "SimpleMarkDuplicatesWithMateCigar", f"I={BAM}", f"O={picard_out}", f"M={picard_metrics}",
                    "REMOVE_DUPLICATES=true"], check=True, capture_output=True)
    assert records(out) == records(picard_out)
    assert body(metrics) == body(picard_metrics)


def test_metrics_file_keyword_required(tmp_path):
    with pytest.raises(bm.UsageError, match="METRICS_FILE"):
        bm.simple_mark_duplicates_with_mate_cigar(BAM, output=tmp_path / "o.bam")
    assert not (tmp_path / "o.bam").exists()
