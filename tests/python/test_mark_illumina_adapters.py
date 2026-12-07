"""mark_illumina_adapters(): Picard's MarkIlluminaAdapters from Python, against the
verb on the committed fixtures. The byte comparisons need target/release/bammetrics."""
import subprocess
from pathlib import Path

import pysam
import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data" / "illumina_adapters"
UBAM = DATA / "ubam.bam"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def records(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as reads:
        return [record.to_string() for record in reads]


def body(path):
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


@needs_cli
def test_function_equals_verb(tmp_path):
    out = tmp_path / "py.bam"
    metrics = tmp_path / "py.txt"
    rows = bm.mark_illumina_adapters(UBAM, output=out, metrics=metrics,
                                     adapter_truncation_length=12)
    assert rows is not None
    verb_out = tmp_path / "verb.bam"
    verb_metrics = tmp_path / "verb.txt"
    done = subprocess.run(
        [CLI, "mark-illumina-adapters", UBAM, "-o", verb_out, "--metrics", verb_metrics,
         "--adapter-truncation-length", "12"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert records(out) == records(verb_out)
    assert body(metrics) == body(verb_metrics)
    assert any("XT:i:" in line for line in records(out))


def test_metrics_keyword_required(tmp_path):
    with pytest.raises(bm.UsageError, match="METRICS is required"):
        bm.mark_illumina_adapters(UBAM, output=tmp_path / "o.bam")
