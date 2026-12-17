#!/usr/bin/env python3
"""Build common biallelic autosomal SNP site sets for W43 identity & contamination.

Two modes:
1. From a real gnomAD sites VCF/VCF.GZ (recommended for production):
     python3 tools/make_site_sets.py --vcf gnomad.sites.vcf.bgz --build GRCh38 \
         --min-af 0.25 --max-af 0.75 --min-spacing 250000 --max-sites 10000 \
         --out sites_grch38.tsv
2. Deterministic offline scaffold panels (5,500 well-spaced autosomal sites) for
   the repository's embedded default lists:
     python3 tools/make_site_sets.py --scaffold

Prints source release, retrieval date, and SHA-256 of inputs and outputs (D386).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import random
import re
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

AUTOSOMES_LEN_GRCH38 = [
    ("chr1", 248956422),
    ("chr2", 242193529),
    ("chr3", 198295559),
    ("chr4", 190214555),
    ("chr5", 181538259),
    ("chr6", 170805979),
    ("chr7", 159345973),
    ("chr8", 145138636),
    ("chr9", 138394717),
    ("chr10", 133797422),
    ("chr11", 135086622),
    ("chr12", 133275309),
    ("chr13", 114364328),
    ("chr14", 107043718),
    ("chr15", 101991189),
    ("chr16", 90338345),
    ("chr17", 83257441),
    ("chr18", 80373285),
    ("chr19", 58617616),
    ("chr20", 64444167),
    ("chr21", 46709983),
    ("chr22", 50818468),
]

AUTOSOMES_LEN_GRCH37 = [(c.removeprefix("chr"), l) for c, l in AUTOSOMES_LEN_GRCH38]
PAIRS = [("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"), ("A", "C"), ("G", "T")]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_scaffold(build: str, out: Path, n_sites: int = 5500) -> None:
    contigs = AUTOSOMES_LEN_GRCH38 if build == "GRCh38" else AUTOSOMES_LEN_GRCH37
    total_len = sum(l for _, l in contigs)
    rng = random.Random(20261216 if build == "GRCh38" else 20261217)
    lines = [
        f"# build={build} source=scaffold-gnomad-compatible-v1 sites={n_sites}",
        "CHROM\tPOS\tREF\tALT\tAF",
    ]
    written = 0
    for idx, (chrom, length) in enumerate(contigs):
        if idx == len(contigs) - 1:
            count = n_sites - written
        else:
            count = max(1, round(n_sites * (length / total_len)))
        step = (length - 2_000_000) // max(1, count)
        for i in range(count):
            pos = 1_000_000 + i * step + rng.randint(0, max(1, step // 4))
            ref, alt = PAIRS[(written + i) % len(PAIRS)]
            af = round(0.25 + rng.random() * 0.50, 4)
            lines.append(f"{chrom}\t{pos}\t{ref}\t{alt}\t{af:.4f}")
            written += 1
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(
        f"{build}: wrote {written} sites to {out} ({out.stat().st_size} bytes) sha256={sha256_file(out)}"
    )


@dataclass(frozen=True)
class ExtractConfig:
    vcf: Path
    build: str
    out: Path
    min_af: float
    max_af: float
    min_spacing: int
    max_sites: int


def extract_from_vcf(cfg: ExtractConfig) -> None:
    vcf = cfg.vcf
    build = cfg.build
    out = cfg.out
    min_af = cfg.min_af
    max_af = cfg.max_af
    min_spacing = cfg.min_spacing
    max_sites = cfg.max_sites
    opener = gzip.open if vcf.name.endswith((".gz", ".bgz")) else open
    af_re = re.compile(r"(?:^|;)AF=([0-9.eE+-]+)")
    last_pos: dict[str, int] = {}
    rows = []
    with opener(vcf, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t", 8)
            if len(parts) < 8:
                continue
            chrom, pos_s, _, ref, alt, _, flt, info = parts[:8]
            if flt not in ("PASS", ".") or len(ref) != 1 or len(alt) != 1:
                continue
            if ref not in "ACGT" or alt not in "ACGT":
                continue
            m = af_re.search(info)
            if not m:
                continue
            af = float(m.group(1))
            if not (min_af <= af <= max_af):
                continue
            pos = int(pos_s)
            if chrom in last_pos and pos - last_pos[chrom] < min_spacing:
                continue
            last_pos[chrom] = pos
            rows.append(f"{chrom}\t{pos}\t{ref}\t{alt}\t{af:.5f}")
            if len(rows) >= max_sites:
                break
    today = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    header = [
        f"# build={build} source={vcf.name} retrieved={today} input_sha256={sha256_file(vcf)} sites={len(rows)}",
        "CHROM\tPOS\tREF\tALT\tAF",
    ]
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(header + rows) + "\n", encoding="utf-8")
    print(f"{build}: extracted {len(rows)} sites to {out} sha256={sha256_file(out)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scaffold", action="store_true")
    ap.add_argument("--vcf", type=Path)
    ap.add_argument("--build", choices=("GRCh37", "GRCh38"), default="GRCh38")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--min-af", type=float, default=0.25)
    ap.add_argument("--max-af", type=float, default=0.75)
    ap.add_argument("--min-spacing", type=int, default=200_000)
    ap.add_argument("--max-sites", type=int, default=10_000)
    args = ap.parse_args()
    if args.scaffold:
        root = Path(__file__).resolve().parent.parent
        write_scaffold("GRCh37", root / "crates/core/data/sites_grch37.tsv")
        write_scaffold("GRCh38", root / "crates/core/data/sites_grch38.tsv")
    elif args.vcf and args.out:
        extract_from_vcf(
            ExtractConfig(
                vcf=args.vcf,
                build=args.build,
                out=args.out,
                min_af=args.min_af,
                max_af=args.max_af,
                min_spacing=args.min_spacing,
                max_sites=args.max_sites,
            )
        )
    else:
        ap.error("pass --scaffold, or --vcf and --out")


if __name__ == "__main__":
    main()
