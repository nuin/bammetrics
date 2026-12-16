"""Tier E concordance & planted-truth suite for wave W43:
CollectIdentityMetrics (verb `identity`) and CollectContaminationMetrics
(verb `contamination`).

Checks:
1. Embedded GRCh37/GRCh38 site sets have >= 5,000 biallelic sites and no sample
   genotypes.
2. SiteCounts sketch (`bammetrics.sketch/1`) round-trips cleanly and separates
   same-individual (IBS0=0, concordance=1.0, positive LOD) from unrelated pairs
   (IBS0>0, negative LOD).
3. Real `samtools view -s` BAM mixtures at 0%, 1%, 2%, 5%, and 10% contamination
   over 5,000 sites at 30x depth recover FREEMIX within <= 0.005 of planted
   alpha with STATUS=OK.
4. Fewer than MIN_SITES (default 5,000) covered sites yields STATUS=INCOMPLETE.
"""

from __future__ import annotations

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


def _parse_metrics(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t")
            rows = []
            for r in lines[i + 2 :]:
                if not r or r.startswith("#"):
                    break
                rows.append(dict(zip(header, r.split("\t"))))
            return rows
    raise AssertionError(f"no METRICS CLASS in {path}")


def _write_bam(sam_lines: list[str], bam_path: Path) -> None:
    p = subprocess.run(
        ["samtools", "view", "-bS", "-o", str(bam_path), "-"],
        input=("\n".join(sam_lines) + "\n").encode("ascii"),
        capture_output=True,
        check=True,
    )
    assert p.returncode == 0
    subprocess.run(["samtools", "index", str(bam_path)], check=True)


def _make_person_bam(
    sites: list[tuple[str, int, str, str, float]],
    gts: list[int],
    sample: str,
    depth: int,
    rng: random.Random,
    bam_path: Path,
    seq_err: float = 0.005,
) -> None:
    """Build a coordinate-sorted BAM covering every site in `sites` at `depth`."""
    header = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chr1\tLN:2000000",
        f"@RG\tID:rg1\tSM:{sample}\tLB:lib1\tPL:ILLUMINA",
    ]
    # Pack 10 consecutive sites (spaced 20 bp apart) into each 220 bp read so
    # 5,000 sites at 30x = only 15,000 reads total (builds in < 1 second!).
    lines = list(header)
    read_id = 0
    for block_start in range(0, len(sites), 10):
        chunk = sites[block_start : block_start + 10]
        chunk_gts = gts[block_start : block_start + 10]
        pos0 = chunk[0][1] - 5
        span = (chunk[-1][1] - pos0) + 10
        for _ in range(depth):
            seq = ["C"] * span
            for (_, pos, ref, alt, _), gt in zip(chunk, chunk_gts):
                if gt == 0:
                    base = alt if rng.random() < seq_err else ref
                elif gt == 2:
                    base = ref if rng.random() < seq_err else alt
                else:
                    base = ref if rng.random() < 0.5 else alt
                seq[pos - pos0] = base
            s = "".join(seq)
            q = "I" * span
            lines.append(
                f"{sample}_{read_id}\t0\tchr1\t{pos0}\t60\t{span}M\t*\t0\t0\t{s}\t{q}\tRG:Z:rg1"
            )
            read_id += 1
    _write_bam(lines, bam_path)


def test_embedded_site_sets_valid():
    for name in ("sites_grch37.tsv", "sites_grch38.tsv"):
        path = ROOT / "crates" / "core" / "data" / name
        lines = [l for l in path.read_text(encoding="utf-8").splitlines() if l and not l.startswith("#")]
        assert lines[0] == "CHROM\tPOS\tREF\tALT\tAF"
        assert len(lines) - 1 >= 5_000, f"{name} has fewer than 5,000 sites"
        for row in lines[1:20]:
            cols = row.split("\t")
            assert len(cols) == 5, f"{name} should have 5 columns only (no genotypes)"
            assert cols[2] in "ACGT" and cols[3] in "ACGT" and cols[2] != cols[3]
            af = float(cols[4])
            assert 0.05 <= af <= 0.95


def test_identity_sketch_roundtrip_and_discrimination(tmp_path: Path):
    bm = _bin()
    rng = random.Random(42)
    sites = [("chr1", 1000 + i * 20, "A", "G", 0.5) for i in range(200)]
    sites_tsv = tmp_path / "sites.tsv"
    sites_tsv.write_text(
        "CHROM\tPOS\tREF\tALT\tAF\n"
        + "\n".join(f"{c}\t{p}\t{r}\t{a}\t{af:.4f}" for c, p, r, a, af in sites)
        + "\n",
        encoding="utf-8",
    )

    gts_a = [rng.choice((0, 1, 2)) for _ in sites]
    gts_b = [rng.choice((0, 1, 2)) for _ in sites]
    bam_a1 = tmp_path / "a1.bam"
    bam_a2 = tmp_path / "a2.bam"
    bam_b = tmp_path / "b.bam"
    _make_person_bam(sites, gts_a, "PERSON_A", 20, rng, bam_a1)
    _make_person_bam(sites, gts_a, "PERSON_A_REP", 20, rng, bam_a2)
    _make_person_bam(sites, gts_b, "PERSON_B", 20, rng, bam_b)

    sketch_a1 = tmp_path / "a1.sketch"
    out_a1 = tmp_path / "a1.identity"
    subprocess.run(
        [str(bm), "identity", str(bam_a1), "--sites", str(sites_tsv),
         "--sketch-output", str(sketch_a1), "-o", str(out_a1)],
        check=True,
    )
    assert sketch_a1.read_text(encoding="utf-8").startswith("# bammetrics.sketch/1\n")

    # Compare replicate of PERSON_A against sketch_a1.
    out_same = tmp_path / "same.identity"
    subprocess.run(
        [str(bm), "identity", str(bam_a2), "--sites", str(sites_tsv),
         "--compare-sketch", str(sketch_a1), "-o", str(out_same)],
        check=True,
    )
    same_row = _parse_metrics(out_same)[0]
    assert same_row["SAMPLE"] == "PERSON_A_REP"
    assert same_row["COMPARE_SAMPLE"] == "PERSON_A"
    assert int(same_row["SHARED_SITES"]) == 200
    assert int(same_row["IBS0"]) == 0
    assert float(same_row["CONCORDANCE_RATE"]) >= 0.99
    assert float(same_row["IDENTITY_LOD"]) > 30.0

    # Compare unrelated PERSON_B against sketch_a1.
    out_diff = tmp_path / "diff.identity"
    subprocess.run(
        [str(bm), "identity", str(bam_b), "--sites", str(sites_tsv),
         "--compare-sketch", str(sketch_a1), "-o", str(out_diff)],
        check=True,
    )
    diff_row = _parse_metrics(out_diff)[0]
    assert int(diff_row["IBS0"]) > 15
    assert float(diff_row["CONCORDANCE_RATE"]) < 0.60
    assert float(diff_row["IDENTITY_LOD"]) < -30.0


def test_contamination_samtools_mixes_and_incomplete_status(tmp_path: Path):
    bm = _bin()
    rng = random.Random(2026)
    n_sites = 5_000
    sites = [("chr1", 1000 + i * 20, "A", "G", round(0.25 + 0.50 * rng.random(), 4)) for i in range(n_sites)]
    sites_tsv = tmp_path / "sites5k.tsv"
    sites_tsv.write_text(
        "CHROM\tPOS\tREF\tALT\tAF\n"
        + "\n".join(f"{c}\t{p}\t{r}\t{a}\t{af:.4f}" for c, p, r, a, af in sites)
        + "\n",
        encoding="utf-8",
    )

    def draw_gt(af: float) -> int:
        u = rng.random()
        if u < (1.0 - af) ** 2:
            return 0
        if u < 1.0 - af ** 2:
            return 1
        return 2

    gts_main = [draw_gt(af) for *_, af in sites]
    gts_contam = [draw_gt(af) for *_, af in sites]

    # Build 60x source BAMs so `samtools view -s` subsamples cleanly to ~30x mixtures.
    bam_main = tmp_path / "main.bam"
    bam_contam = tmp_path / "contam.bam"
    _make_person_bam(sites, gts_main, "MAIN", 60, rng, bam_main, seq_err=0.005)
    _make_person_bam(sites, gts_contam, "CONTAM", 60, rng, bam_contam, seq_err=0.005)

    for idx, alpha in enumerate((0.0, 0.01, 0.02, 0.05, 0.10)):
        if alpha == 0.0:
            mix_bam = tmp_path / "mix_0.bam"
            subprocess.run(
                ["samtools", "view", "-b", "-s", f"{10 + idx}.50", "-o", str(mix_bam), str(bam_main)],
                check=True,
            )
        else:
            part_main = tmp_path / f"part_main_{idx}.bam"
            part_contam = tmp_path / f"part_contam_{idx}.bam"
            mix_bam = tmp_path / f"mix_{idx}.bam"
            f_main = 0.50 * (1.0 - alpha)
            f_contam = 0.50 * alpha
            subprocess.run(
                ["samtools", "view", "-b", "-s", f"{20 + idx}.{int(round(f_main * 10000)):04d}",
                 "-o", str(part_main), str(bam_main)],
                check=True,
            )
            subprocess.run(
                ["samtools", "view", "-b", "-s", f"{40 + idx}.{int(round(f_contam * 10000)):04d}",
                 "-o", str(part_contam), str(bam_contam)],
                check=True,
            )
            subprocess.run(
                ["samtools", "merge", "-f", str(mix_bam), str(part_main), str(part_contam)],
                check=True,
            )

        out = tmp_path / f"contam_{idx}.txt"
        subprocess.run(
            [str(bm), "contamination", str(mix_bam), "--sites", str(sites_tsv), "-o", str(out)],
            check=True,
        )
        row = _parse_metrics(out)[0]
        assert row["STATUS"] == "OK", f"alpha={alpha} row={row}"
        assert int(row["SITES_COVERED"]) == n_sites
        est = float(row["FREEMIX"])
        assert abs(est - alpha) <= 0.005, f"planted={alpha} estimated={est} row={row}"

    # Under 5,000 covered sites -> STATUS=INCOMPLETE.
    out_inc = tmp_path / "contam_incomplete.txt"
    subprocess.run(
        [str(bm), "contamination", str(ROOT / "tests/data/identity/w43/sample_a.bam"),
         "--sites", str(ROOT / "tests/data/identity/w43/sites.tsv"), "-o", str(out_inc)],
        check=True,
    )
    inc_row = _parse_metrics(out_inc)[0]
    assert inc_row["STATUS"] == "INCOMPLETE"
    assert int(inc_row["SITES_COVERED"]) < 5_000
