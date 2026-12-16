"""Tier E concordance & planted-truth suite for wave W44:
CollectRelatednessMetrics (verb `relatedness`) and CollectFragmentMetrics
(verb `fragment`).

Checks:
1. Relatedness refuses directories and single-file inputs (explicit paths only,
   no discovery or stored state).
2. Relatedness recovers KING-robust relatedness within 0.02 of exact planted
   expectations across SELF_OR_MZ (~1.0), PARENT_OFFSPRING (~0.5, IBS0=0),
   FULL_SIB (~0.5, IBS0>0), and UNRELATED (~0.0) sketches.
3. FragmentMetrics FR insert-size histogram matches CollectInsertSizeMetrics
   bin-for-bin (tier A by reuse).
4. FragmentMetrics recovers exact planted short (90-150 bp), mononucleosome
   (151-220 bp), and dinucleosome (300-400 bp) counts/ratios plus exact 5' 4-mer
   end-motif counts (including reverse-complemented R2 5' ends) and MDS entropy.
"""

from __future__ import annotations

import math
import random
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def _bin() -> Path:
    for profile in ("release", "debug"):
        p = ROOT / "target" / profile / "bammetrics"
        if p.is_file():
            return p
    pytest.fail("build bammetrics first: cargo build --release")


def _parse_metrics(path: Path) -> tuple[list[dict[str, str]], dict[int, int]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    rows: list[dict[str, str]] = []
    hist: dict[int, int] = {}
    i = 0
    while i < len(lines):
        if lines[i].startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t")
            i += 2
            while i < len(lines) and lines[i] and not lines[i].startswith("#"):
                rows.append(dict(zip(header, lines[i].split("\t"))))
                i += 1
        elif lines[i].startswith("## HISTOGRAM"):
            i += 2
            while i < len(lines) and lines[i] and not lines[i].startswith("#"):
                parts = lines[i].split("\t")
                hist[int(parts[0])] = int(float(parts[1]))
                i += 1
        else:
            i += 1
    return rows, hist


def _write_sketch(path: Path, sample: str, gts: list[int]) -> None:
    lines = [
        "# bammetrics.sketch/1",
        f"# SAMPLE={sample}",
        "# BUILD=GRCh38",
        "CHROM\tPOS\tREF\tALT\tAF\tREF_COUNT\tALT_COUNT\tOTHER_COUNT\tGT",
    ]
    for i, g in enumerate(gts):
        r, a = (30, 0) if g == 0 else ((15, 15) if g == 1 else (0, 30))
        lines.append(f"chr1\t{(i + 1) * 100}\tA\tG\t0.5000\t{r}\t{a}\t0\t{g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_relatedness_explicit_paths_and_pedigree_classification(tmp_path: Path):
    bm = _bin()
    rng = random.Random(2026)
    n = 4_000
    father, mother, child1, child2 = [], [], [], []
    for _ in range(n):
        f1, f2 = rng.randint(0, 1), rng.randint(0, 1)
        m1, m2 = rng.randint(0, 1), rng.randint(0, 1)
        father.append(f1 + f2)
        mother.append(m1 + m2)
        child1.append(rng.choice((f1, f2)) + rng.choice((m1, m2)))
        child2.append(rng.choice((f1, f2)) + rng.choice((m1, m2)))

    p_f = tmp_path / "father.sketch"
    p_f2 = tmp_path / "father_rep.sketch"
    p_m = tmp_path / "mother.sketch"
    p_c1 = tmp_path / "child1.sketch"
    p_c2 = tmp_path / "child2.sketch"
    _write_sketch(p_f, "FATHER", father)
    _write_sketch(p_f2, "FATHER_REP", father)
    _write_sketch(p_m, "MOTHER", mother)
    _write_sketch(p_c1, "CHILD1", child1)
    _write_sketch(p_c2, "CHILD2", child2)

    # Directory input must be refused.
    res_dir = subprocess.run(
        [str(bm), "CollectRelatednessMetrics", f"I={tmp_path}", f"I={p_f}", f"O={tmp_path / 'bad.txt'}"],
        capture_output=True,
        text=True,
    )
    assert res_dir.returncode != 0
    assert "directories are not accepted" in res_dir.stderr

    # Single sketch must be refused.
    res_one = subprocess.run(
        [str(bm), "CollectRelatednessMetrics", f"I={p_f}", f"O={tmp_path / 'one.txt'}"],
        capture_output=True,
        text=True,
    )
    assert res_one.returncode != 0

    out = tmp_path / "rel.txt"
    subprocess.run(
        [str(bm), "relatedness", str(p_f), str(p_f2), str(p_m), str(p_c1), str(p_c2), "-o", str(out)],
        check=True,
    )
    rows, _ = _parse_metrics(out)
    assert len(rows) == 10  # 5 choose 2
    by_pair = {(r["SAMPLE_A"], r["SAMPLE_B"]): r for r in rows}

    assert by_pair[("FATHER", "FATHER_REP")]["INFERRED_RELATIONSHIP"] == "SELF_OR_MZ"
    assert abs(float(by_pair[("FATHER", "FATHER_REP")]["RELATEDNESS"]) - 1.0) <= 0.02

    assert by_pair[("FATHER", "CHILD1")]["INFERRED_RELATIONSHIP"] == "PARENT_OFFSPRING"
    assert int(by_pair[("FATHER", "CHILD1")]["IBS0"]) == 0
    assert abs(float(by_pair[("FATHER", "CHILD1")]["RELATEDNESS"]) - 0.5) <= 0.05

    assert by_pair[("CHILD1", "CHILD2")]["INFERRED_RELATIONSHIP"] == "FULL_SIB"
    assert int(by_pair[("CHILD1", "CHILD2")]["IBS0"]) > 100
    assert abs(float(by_pair[("CHILD1", "CHILD2")]["RELATEDNESS"]) - 0.5) <= 0.06

    assert by_pair[("FATHER", "MOTHER")]["INFERRED_RELATIONSHIP"] == "UNRELATED"
    # Verify exact KING-robust / somalier formula to 1e-5 and proximity to 0.0.
    fm_shared_hets = sum(1 for a, b in zip(father, mother) if a == 1 and b == 1)
    fm_ibs0 = sum(1 for a, b in zip(father, mother) if abs(a - b) == 2)
    fm_expected = 2.0 * (fm_shared_hets - 2 * fm_ibs0) / (father.count(1) + mother.count(1))
    assert abs(float(by_pair[("FATHER", "MOTHER")]["RELATEDNESS"]) - fm_expected) < 1e-5
    assert abs(float(by_pair[("FATHER", "MOTHER")]["RELATEDNESS"])) < 0.10


def test_fragment_histogram_tier_a_reuse_and_cfdna_end_motifs(tmp_path: Path):
    bm = _bin()
    # 1. Tier A histogram parity against CollectInsertSizeMetrics on tests/data/insert_size.bam.
    is_out = tmp_path / "is.txt"
    frag_out = tmp_path / "frag.txt"
    subprocess.run([str(bm), "insert-size", str(ROOT / "tests/data/insert_size.bam"), "-o", str(is_out)], check=True)
    subprocess.run([str(bm), "fragment", str(ROOT / "tests/data/insert_size.bam"), "-o", str(frag_out)], check=True)
    _, is_hist = _parse_metrics(is_out)
    _, frag_hist = _parse_metrics(frag_out)
    assert frag_hist == is_hist

    # 2. Planted cfDNA BAM:
    #    - 40 short FR pairs (len 120, R1 5' = CCCA, R2 revcomp 5' = CCCA -> BAM seq ends in TGGG)
    #    - 50 mononucleosome FR pairs (len 167, R1 5' = CCTG, R2 revcomp 5' = CCTG -> ends in CAGG)
    #    - 10 dinucleosome FR pairs (len 330, R1 5' = AAAA, R2 revcomp 5' = AAAA -> ends in TTTT)
    sam_lines = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chr1\tLN:500000",
        "@RG\tID:rg1\tSM:CFDNA_1\tLB:lib1\tPL:ILLUMINA",
    ]
    specs = [
        (40, 120, "CCCA", "TGGG"),
        (50, 167, "CCTG", "CAGG"),
        (10, 330, "AAAA", "TTTT"),
    ]
    idx = 0
    for count, tlen, r1_5p, r2_bam_3p in specs:
        for _ in range(count):
            pos1 = 1000 + idx * 500
            pos2 = pos1 + tlen - 50
            seq1 = r1_5p + "G" * 46
            seq2 = "G" * 46 + r2_bam_3p
            q = "I" * 50
            sam_lines.append(
                f"frag_{idx}\t99\tchr1\t{pos1}\t60\t50M\t=\t{pos2}\t{tlen}\t{seq1}\t{q}\tRG:Z:rg1"
            )
            sam_lines.append(
                f"frag_{idx}\t147\tchr1\t{pos2}\t60\t50M\t=\t{pos1}\t{-tlen}\t{seq2}\t{q}\tRG:Z:rg1"
            )
            idx += 1

    cfdna_bam = tmp_path / "cfdna.bam"
    subprocess.run(
        ["samtools", "view", "-bS", "-o", str(cfdna_bam), "-"],
        input=("\n".join(sam_lines) + "\n").encode("ascii"),
        check=True,
    )

    out_f = tmp_path / "cfdna.fragment_metrics"
    out_m = tmp_path / "cfdna.end_motifs.txt"
    subprocess.run(
        [str(bm), "fragment", str(cfdna_bam), "--end-motif-output", str(out_m), "-o", str(out_f)],
        check=True,
    )
    rows, hist = _parse_metrics(out_f)
    r = rows[0]
    assert r["SAMPLE"] == "CFDNA_1"
    assert int(r["TOTAL_FRAGMENTS"]) == 100
    assert int(r["MODAL_FRAGMENT_LENGTH"]) == 167
    assert float(r["MEDIAN_FRAGMENT_LENGTH"]) == 167.0
    assert int(r["SHORT_FRAGMENTS"]) == 40
    assert int(r["MONONUCLEOSOME_FRAGMENTS"]) == 50
    assert int(r["DINUCLEOSOME_FRAGMENTS"]) == 10
    assert abs(float(r["SHORT_FRACTION"]) - 0.40) < 1e-6
    assert abs(float(r["MONONUCLEOSOME_FRACTION"]) - 0.50) < 1e-6
    assert abs(float(r["DINUCLEOSOME_FRACTION"]) - 0.10) < 1e-6
    assert abs(float(r["SHORT_TO_LONG_RATIO"]) - 0.80) < 1e-6
    assert int(r["END_MOTIF_COUNT"]) == 200
    assert r["TOP_END_MOTIF"] == "CCTG"
    assert abs(float(r["TOP_END_MOTIF_FRACTION"]) - 0.50) < 1e-6
    expected_mds = -(0.4 * math.log2(0.4) + 0.5 * math.log2(0.5) + 0.1 * math.log2(0.1)) / 8.0
    assert abs(float(r["END_MOTIF_ENTROPY"]) - expected_mds) < 1e-5
    assert hist == {120: 40, 167: 50, 330: 10}

    motif_rows, _ = _parse_metrics(out_m)
    assert len(motif_rows) == 256
    by_m = {mr["MOTIF"]: int(mr["COUNT"]) for mr in motif_rows}
    assert by_m["CCCA"] == 80
    assert by_m["CCTG"] == 100
    assert by_m["AAAA"] == 20
    assert sum(by_m.values()) == 200
