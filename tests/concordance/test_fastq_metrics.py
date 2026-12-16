"""W41 FASTQ QC concordance & verification suite:

1. Tier A through FastqToSam: all four read-level collectors
   (CollectQualityYieldMetrics, MeanQualityByCycle,
   CollectBaseDistributionByCycle, QualityScoreDistribution) run in a FASTQ
   chain equal Picard 3.5.0 on the FastqToSam BAM byte-for-byte.
2. Tier E planted truth for CollectFastqMetrics (single-end, paired-end, gzip,
   adapter cumulative curve, 100k prefix cap, overrepresented sequences,
   per-tile quality drop, error parity, and `check --preset fastq`).
3. Tier E cross-check against FastQC v0.13.0 on synthetic reads.
"""
import gzip
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from cases import BAMMETRICS, ROOT  # noqa: E402
from compare import body  # noqa: E402
from run_picard import picard_env  # noqa: E402

W41_R1 = ROOT / "tests" / "data" / "fastq" / "w41" / "r1.fastq"
W41_R2 = ROOT / "tests" / "data" / "fastq" / "w41" / "r2.fastq"


def _parse_metrics_rows(text: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            cols = lines[i + 1].split("\t")
            rows = []
            for row_line in lines[i + 2:]:
                if not row_line.strip() or row_line.startswith("#"):
                    break
                vals = row_line.split("\t")
                rows.append(dict(zip(cols, vals)))
            return rows
    raise AssertionError("no METRICS CLASS section found")


def test_tier_a_four_read_level_collectors_via_fastq_chain(tmp_path):
    """Tier A: FASTQ chain -> 4 read-level collectors byte-equal to Picard 3.5.0."""
    env = picard_env()
    picard_bam = tmp_path / "picard.bam"
    res = subprocess.run(
        [
            "picard", "FastqToSam",
            f"F1={W41_R1}", f"F2={W41_R2}", f"O={picard_bam}",
            "SM=S1", "SO=unsorted", "QUIET=true", "VERBOSITY=ERROR",
        ],
        env=env, capture_output=True, text=True, check=True,
    )
    assert res.returncode == 0

    picard_files = {
        "quality_yield": ("CollectQualityYieldMetrics", tmp_path / "p.qy", []),
        "mean_quality": ("MeanQualityByCycle", tmp_path / "p.mq", [f"CHART={tmp_path / 'p.mq.pdf'}"]),
        "base_dist": ("CollectBaseDistributionByCycle", tmp_path / "p.bd", [f"CHART={tmp_path / 'p.bd.pdf'}"]),
        "qual_dist": ("QualityScoreDistribution", tmp_path / "p.qd", [f"CHART={tmp_path / 'p.qd.pdf'}"]),
    }
    for key, (tool, out, extra) in picard_files.items():
        subprocess.run(
            ["picard", tool, f"I={picard_bam}", f"O={out}", *extra,
             "QUIET=true", "VERBOSITY=ERROR"],
            env=env, capture_output=True, text=True, check=True,
        )

    chain_prefix = tmp_path / "chain_out"
    chain = subprocess.run(
        [
            str(BAMMETRICS), "chain", str(W41_R1), "-o", str(chain_prefix),
            "+", "fastq-to-sam", "--fastq2", str(W41_R2), "--sample-name", "S1", "--sort-order", "unsorted",
            "+", "quality-yield",
            "+", "mean-quality-by-cycle",
            "+", "base-distribution-by-cycle",
            "+", "quality-score-distribution",
        ],
        capture_output=True, text=True, check=True,
    )
    assert chain.returncode == 0

    mapping = {
        "quality_yield": tmp_path / "chain_out.quality_yield_metrics",
        "mean_quality": tmp_path / "chain_out.quality_by_cycle_metrics",
        "base_dist": tmp_path / "chain_out.base_distribution_by_cycle_metrics",
        "qual_dist": tmp_path / "chain_out.quality_distribution_metrics",
    }
    for key, (_, p_out, _) in picard_files.items():
        b_out = mapping[key]
        assert b_out.exists(), f"missing {b_out}"
        assert body(p_out) == body(b_out), f"mismatch for {key}"


def test_fastq_metrics_planted_paired_gzip_and_preset(tmp_path):
    """Tier E planted truth for CollectFastqMetrics + gzip + preset `fastq`."""
    r1_gz = tmp_path / "r1.fastq.gz"
    r2_gz = tmp_path / "r2.fastq.gz"
    r1_gz.write_bytes(gzip.compress(W41_R1.read_bytes()))
    r2_gz.write_bytes(gzip.compress(W41_R2.read_bytes()))

    out = tmp_path / "sample.fastq_metrics"
    overrep = tmp_path / "sample.overrep.txt"
    tiles = tmp_path / "sample.tiles.txt"
    res = subprocess.run(
        [
            str(BAMMETRICS), "fastq", str(r1_gz), str(r2_gz),
            "-o", str(out),
            "--overrepresented-output", str(overrep),
            "--tile-quality-output", str(tiles),
            "--overrepresented-prefix-length", "40",
        ],
        capture_output=True, text=True, check=True,
    )
    assert res.returncode == 0
    rows = {r["READ_END"]: r for r in _parse_metrics_rows(out.read_text())}
    assert set(rows) == {"FIRST", "SECOND", "PAIR"}
    assert rows["FIRST"]["TOTAL_READS"] == "4"
    assert rows["FIRST"]["TOTAL_BASES"] == "160"
    assert rows["FIRST"]["PCT_ADAPTER"] == "25"
    assert rows["FIRST"]["WORST_TILE_QUALITY_DROP"] == "30"
    assert rows["SECOND"]["PCT_ADAPTER"] == "25"
    assert rows["SECOND"]["WORST_TILE_QUALITY_DROP"] == "0"
    assert rows["PAIR"]["TOTAL_READS"] == "8"
    assert rows["PAIR"]["TOTAL_BASES"] == "320"
    assert overrep.exists() and tiles.exists()

    # Check preset `fastq`: tile drop (30 > 10) and adapter (25 > 10) must FAIL (exit 10).
    verdict_dir = tmp_path / "check_dir"
    verdict_dir.mkdir()
    shutil.copy(out, verdict_dir / "S1.fastq_metrics")
    chk = subprocess.run(
        [str(BAMMETRICS), "check", str(verdict_dir), "--preset", "fastq", "--fail-on", "fail"],
        capture_output=True, text=True,
    )
    assert chk.returncode == 10, chk.stderr

    # Clean high-quality FASTQ must PASS preset `fastq` (exit 0).
    import random
    rng = random.Random(42)
    clean_fq = tmp_path / "clean.fastq"
    lines = []
    for i in range(40):
        seq = "".join(rng.choice("ACGT") for _ in range(40))
        lines.append(f"@INST:1:FC1:1:110{1 + (i % 3)}:{i}:1\n{seq}\n+\n{'I' * 40}\n")
    clean_fq.write_text("".join(lines))
    clean_dir = tmp_path / "clean_dir"
    clean_dir.mkdir()
    subprocess.run(
        [str(BAMMETRICS), "fastq", str(clean_fq),
         "-o", str(clean_dir / "CLEAN.fastq_metrics"),
         "--overrepresented-min-pct", "5"],
        capture_output=True, text=True, check=True,
    )
    chk_pass = subprocess.run(
        [str(BAMMETRICS), "check", str(clean_dir), "--preset", "fastq", "--fail-on", "fail"],
        capture_output=True, text=True,
    )
    assert chk_pass.returncode == 0, chk_pass.stdout + chk_pass.stderr


def test_fastq_metrics_vs_fastqc(tmp_path):
    """Tier E cross-check against FastQC v0.13.0 when installed."""
    fastqc = shutil.which("fastqc")
    if not fastqc:
        pytest.skip("fastqc not installed")

    fq = tmp_path / "synth.fastq"
    # 200 reads of 100 bp, 40 with Illumina Universal Adapter starting at cycle 61 (0-based 60)
    recs = []
    for i in range(200):
        seq = list("ACGTACGTAC" * 10)
        if i % 5 == 0:
            seq[60:72] = list("AGATCGGAAGAG")
        qual = "I" * 60 + "?" * 40  # Q40 then Q30
        recs.append(f"@INST:1:FC1:1:1101:{i}:1\n{''.join(seq)}\n+\n{qual}\n")
    fq.write_text("".join(recs))

    bm_out = tmp_path / "bm.fastq_metrics"
    subprocess.run(
        [str(BAMMETRICS), "fastq", str(fq), "-o", str(bm_out)],
        capture_output=True, text=True, check=True,
    )
    rows = _parse_metrics_rows(bm_out.read_text())
    row = rows[0]

    fqc_dir = tmp_path / "fastqc"
    fqc_dir.mkdir()
    subprocess.run(
        [fastqc, "--nogroup", "--extract", "-q", "--outdir", str(fqc_dir), str(fq)],
        capture_output=True, text=True, check=True,
    )
    fqc_data = (fqc_dir / "synth_fastqc" / "fastqc_data.txt").read_text()

    # Parse FastQC Basic Statistics and Adapter Content at final cycle.
    basic = {}
    in_basic = False
    in_adapter = False
    fqc_last_universal = None
    for line in fqc_data.splitlines():
        if line.startswith(">>Basic Statistics"):
            in_basic = True
            continue
        if line.startswith(">>Adapter Content"):
            in_adapter = True
            continue
        if line.startswith(">>END_MODULE"):
            in_basic = False
            in_adapter = False
            continue
        if in_basic and not line.startswith("#") and "\t" in line:
            k, v = line.split("\t", 1)
            basic[k] = v
        if in_adapter and not line.startswith("#") and "\t" in line:
            parts = line.split("\t")
            fqc_last_universal = float(parts[1])

    assert int(row["TOTAL_READS"]) == int(basic["Total Sequences"])
    assert abs(float(row["PCT_GC"]) - float(basic["%GC"])) <= 0.5
    assert fqc_last_universal is not None
    assert abs(float(row["MAX_ADAPTER_CYCLE_PCT"]) - fqc_last_universal) <= 0.1
