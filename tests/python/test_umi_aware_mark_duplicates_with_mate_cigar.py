"""umi_aware_mark_duplicates_with_mate_cigar(): Picard's UmiAwareMarkDuplicatesWithMateCigar from Python,
against the verb and the Picard face on umi_aware.bam (an RX on every record). output= is the BAM,
metrics_file= the duplication metrics, umi_metrics_file= the UMI metrics (required, as in Picard).
The byte comparisons need target/release/bammetrics."""
import subprocess
from pathlib import Path

import pysam
import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
BAM = ROOT / "tests" / "data" / "umi_aware.bam"
MARKDUP = ROOT / "tests" / "data" / "markdup.bam"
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
    py = {"output": tmp_path / "py.bam", "metrics_file": tmp_path / "py.txt",
          "umi_metrics_file": tmp_path / "py.umi"}
    rows = bm.umi_aware_mark_duplicates_with_mate_cigar(
        BAM, remove_duplicates=True, max_edit_distance_to_join=2, **py)
    assert rows is not None
    verb = {"o": tmp_path / "verb.bam", "m": tmp_path / "verb.txt", "u": tmp_path / "verb.umi"}
    done = subprocess.run(
        [CLI, "umi-aware-mark-duplicates-with-mate-cigar", BAM, "-o", verb["o"], "--metrics-file", verb["m"],
         "--umi-metrics-file", verb["u"], "--remove-duplicates", "--max-edit-distance-to-join", "2"],
        capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert records(py["output"]) == records(verb["o"])
    assert body(py["metrics_file"]) == body(verb["m"])
    assert body(py["umi_metrics_file"]) == body(verb["u"])
    face = {"o": tmp_path / "face.bam", "m": tmp_path / "face.txt", "u": tmp_path / "face.umi"}
    subprocess.run([CLI, "UmiAwareMarkDuplicatesWithMateCigar", f"I={BAM}", f"O={face['o']}", f"M={face['m']}",
                    f"UMI_METRICS={face['u']}", "REMOVE_DUPLICATES=true", "MAX_EDIT_DISTANCE_TO_JOIN=2"],
                   check=True, capture_output=True)
    assert records(py["output"]) == records(face["o"])
    assert body(py["metrics_file"]) == body(face["m"])
    assert body(py["umi_metrics_file"]) == body(face["u"])


def test_metrics_file_keyword_required(tmp_path):
    with pytest.raises(bm.UsageError, match="METRICS_FILE"):
        bm.umi_aware_mark_duplicates_with_mate_cigar(BAM, output=tmp_path / "o.bam",
                                                     umi_metrics_file=tmp_path / "o.umi")
    assert not (tmp_path / "o.bam").exists()


def test_umi_metrics_file_keyword_required(tmp_path):
    """R14: UMI_METRICS_FILE is required, and a refused call writes no file."""
    with pytest.raises(bm.UsageError, match="UMI_METRICS_FILE"):
        bm.umi_aware_mark_duplicates_with_mate_cigar(BAM, output=tmp_path / "o.bam",
                                                     metrics_file=tmp_path / "o.txt")
    assert not (tmp_path / "o.bam").exists() and not (tmp_path / "o.txt").exists()


@needs_cli
def test_missing_umi_fails_without_a_file(tmp_path):
    """markdup.bam has records with no RX: Picard's UmiGraph fails, and no file is left."""
    with pytest.raises((bm.BammetricsError, OSError, ValueError)):
        bm.umi_aware_mark_duplicates_with_mate_cigar(
            MARKDUP, output=tmp_path / "o.bam", metrics_file=tmp_path / "o.txt",
            umi_metrics_file=tmp_path / "o.umi")
    assert list(tmp_path.iterdir()) == []
