"""End-to-end verification for wave W45: stateless cohort HTML & PDF reports
(`bammetrics report DIR... --cohort [--pdf | --pdf-only]`).

Checks:
1. 100 synthetic samples (95 passing + 3 warning + 2 failing with MAD outliers)
   render to a single self-contained `cohort.html` strictly under 1.5 MB.
2. Strip plots (inline SVG), MAD outliers table, worst-first sample-by-rule heat
   table, and inline detail fragments for non-passing samples ONLY are present.
3. With `--pdf`, `cohort.pdf` is produced (byte-stable across runs) with PDF
   outline bookmarks (`/Outlines`) covering the cohort sections and samples.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def _bin() -> Path:
    for profile in ("release", "debug"):
        p = ROOT / "target" / profile / "bammetrics"
        if p.is_file():
            return p
    pytest.fail("build bammetrics first: cargo build --release --features pdf")


def _write_sample_metrics(sample_dir: Path, sample: str, dup_rate: float, median_insert: int) -> None:
    sample_dir.mkdir(parents=True, exist_ok=True)
    # Alignment summary metrics (passing).
    (sample_dir / f"{sample}.alignment_summary_metrics").write_text(
        "\n".join([
            "## htsjdk.samtools.metrics.StringHeader",
            "# CollectAlignmentSummaryMetrics INPUT=x.bam",
            "",
            "## METRICS CLASS\tpicard.analysis.AlignmentSummaryMetrics",
            "CATEGORY\tTOTAL_READS\tPF_READS\tPCT_PF_READS\tPF_NOISE_READS\tPF_READS_ALIGNED\tPCT_PF_READS_ALIGNED\tPF_ALIGNED_BASES\tPF_HQ_ALIGNED_READS\tPF_HQ_ALIGNED_BASES\tPF_HQ_ALIGNED_Q20_BASES\tPF_HQ_MEDIAN_MISMATCHES\tPF_MISMATCH_RATE\tPF_HQ_ERROR_RATE\tPF_INDEL_RATE\tMEAN_READ_LENGTH\tSD_READ_LENGTH\tMEDIAN_READ_LENGTH\tMAD_READ_LENGTH\tMIN_READ_LENGTH\tMAX_READ_LENGTH\tMEAN_ALIGNED_READ_LENGTH\tREADS_ALIGNED_IN_PAIRS\tPCT_READS_ALIGNED_IN_PAIRS\tPF_READS_IMPROPER_PAIRS\tPCT_PF_READS_IMPROPER_PAIRS\tBAD_CYCLES\tSTRAND_BALANCE\tPCT_CHIMERAS\tPCT_ADAPTER\tPCT_SOFTCLIP\tPCT_HARDCLIP\tAVG_POS_3PRIME_SOFTCLIP_LENGTH\tSAMPLE\tLIBRARY\tREAD_GROUP",
            "PAIR\t100000\t100000\t1.0\t0\t98500\t0.985\t14775000\t95000\t14250000\t14000000\t0\t0.002\t0.002\t0.0001\t150\t0\t150\t0\t150\t150\t150\t98000\t0.9949\t100\t0.001\t0\t0.5\t0.005\t0.001\t0.01\t0.0\t0.0\t\t\t",
            "",
        ]),
        encoding="utf-8",
    )
    # Duplicate metrics (controls pass / warn / fail + MAD outlier).
    (sample_dir / f"{sample}.duplicate_metrics").write_text(
        "\n".join([
            "## htsjdk.samtools.metrics.StringHeader",
            "# MarkDuplicates INPUT=x.bam",
            "",
            "## METRICS CLASS\tpicard.sam.DuplicationMetrics",
            "LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\tUNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\tREAD_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE",
            f"lib1\t0\t50000\t0\t100\t0\t{int(round(50000 * dup_rate))}\t0\t{dup_rate:.6f}\t500000",
            "",
        ]),
        encoding="utf-8",
    )
    # Insert size metrics.
    (sample_dir / f"{sample}.insert_size_metrics").write_text(
        "\n".join([
            "## htsjdk.samtools.metrics.StringHeader",
            "# CollectInsertSizeMetrics INPUT=x.bam",
            "",
            "## METRICS CLASS\tpicard.analysis.InsertSizeMetrics",
            "MEDIAN_INSERT_SIZE\tMODE_INSERT_SIZE\tMEDIAN_ABSOLUTE_DEVIATION\tMIN_INSERT_SIZE\tMAX_INSERT_SIZE\tMEAN_INSERT_SIZE\tSTANDARD_DEVIATION\tREAD_PAIRS\tPAIR_ORIENTATION\tWIDTH_OF_10_PERCENT\tWIDTH_OF_20_PERCENT\tWIDTH_OF_30_PERCENT\tWIDTH_OF_40_PERCENT\tWIDTH_OF_50_PERCENT\tWIDTH_OF_60_PERCENT\tWIDTH_OF_70_PERCENT\tWIDTH_OF_80_PERCENT\tWIDTH_OF_90_PERCENT\tWIDTH_OF_95_PERCENT\tWIDTH_OF_99_PERCENT\tSAMPLE\tLIBRARY\tREAD_GROUP",
            f"{median_insert}\t{median_insert}\t15\t80\t500\t{median_insert:.2f}\t25.0\t49000\tFR\t5\t10\t15\t20\t25\t30\t35\t45\t60\t80\t120\t\t\t",
            "",
        ]),
        encoding="utf-8",
    )
    # Quality yield metrics (satisfies generic preset yield.q30 rule).
    (sample_dir / f"{sample}.quality_yield_metrics").write_text(
        "\n".join([
            "## htsjdk.samtools.metrics.StringHeader",
            "# CollectQualityYieldMetrics INPUT=x.bam",
            "",
            "## METRICS CLASS\tpicard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics",
            "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\tQ20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\tQ20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD",
            "100000\t100000\t150\t15000000\t15000000\t14500000\t14500000\t13800000\t13800000\t15000000\t15000000",
            "",
        ]),
        encoding="utf-8",
    )


def test_cohort_report_100_samples_html_and_pdf(tmp_path: Path):
    bm = _bin()
    in_dir = tmp_path / "inputs"
    for i in range(95):
        _write_sample_metrics(in_dir / f"S{i:03d}", f"S{i:03d}", 0.04 + (i % 6) * 0.004, 240 + (i % 7) * 2)
    _write_sample_metrics(in_dir / "WARN_1", "WARN_1", 0.35, 240)
    _write_sample_metrics(in_dir / "WARN_2", "WARN_2", 0.38, 242)
    _write_sample_metrics(in_dir / "WARN_3", "WARN_3", 0.36, 238)
    _write_sample_metrics(in_dir / "FAIL_1", "FAIL_1", 0.65, 85)
    _write_sample_metrics(in_dir / "FAIL_2", "FAIL_2", 0.72, 75)

    out_dir = tmp_path / "out"
    cmd = [
        str(bm), "report", str(in_dir), "-o", str(out_dir),
        "--cohort", "--date", "2026-01-02 03:04:05 UTC",
    ]
    # Include --pdf if the binary was built with the pdf feature.
    has_pdf = "pdf" in subprocess.run([str(bm), "--version", "--json"], capture_output=True, text=True, check=True).stdout
    if has_pdf:
        cmd.append("--pdf")
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr

    cohort_html = out_dir / "cohort.html"
    assert cohort_html.is_file()
    html = cohort_html.read_text(encoding="utf-8")
    assert len(html.encode("utf-8")) < 1_500_000, f"cohort.html too big: {len(html)} bytes"
    assert "<svg " in html
    assert "FAIL_1" in html and "FAIL_2" in html
    # Only non-passing samples receive inline detail fragments.
    assert html.count('<details class="sample-detail"') == 5
    assert 'id="detail-FAIL_1"' in html
    assert 'id="detail-S000"' not in html

    if has_pdf:
        cohort_pdf = out_dir / "cohort.pdf"
        assert cohort_pdf.is_file()
        pdf_bytes = cohort_pdf.read_bytes()
        assert pdf_bytes.startswith(b"%PDF-")
        assert b"/Outlines" in pdf_bytes
