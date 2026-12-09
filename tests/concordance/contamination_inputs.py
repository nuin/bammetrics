"""Inputs of the W28 tier C concordance (ExtractFingerprint, IdentifyContaminant and
CalculateFingerprintMetrics, plan rulings R25 and R26): 50 mixes at a known contamination rate,
the 250 runs over them, and the draw fixture that pins the LOCUS_MAX_READS sampling. It imports
`fingerprint_inputs` and edits nothing of it, so the W26 and W27 corpora keep their bytes.
Everything is written under `out/contamination/` (and the W26 files it needs under `out/`).
No Picard and no pysam: `samtools`, `bgzip` and `tabix`.

  mix           seed 2801 to 2850: one sample on map_main or map_small, a main person and a
                contaminant, each pair drawn as the contaminant with probability `rate`
                (`RATES`, cycled), 1 to 3 read groups, a depth from `DEPTH_COUNTS`
  runs          five Picard command lines per seed (R25 c), 250 in all
  draw_fixture  the 28-SNP BAM and map of the LOCUS_MAX_READS draw, with the model that
                predicts the AD of each cap (`predict`, `JavaRandom`)
"""
import hashlib
import random
import subprocess
import sys
from bisect import bisect_right
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tests" / "data"))
sys.path.insert(0, str(HERE))

import fingerprint_inputs as fi  # noqa: E402
import make_fingerprint_fixtures as fx  # noqa: E402

DEFAULT_OUT = fi.DEFAULT_OUT
RATES = (0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5)
SEEDS = range(2801, 2851)
# Pairs per locus: 6 seeds at 30, 8 at 60, 12 at 120, 24 at 250, shuffled by seed. 44 seeds
# hold a locus over ExtractFingerprint's cap of 50 and 24 over IdentifyContaminant's 200.
DEPTH_COUNTS = {30: 6, 60: 8, 120: 12, 250: 24}
DEPTH_SEED = 2800
DRAW_CAPS = (0, 1, 7, 10, 50)
DRAW_SEED = fx.SEEDED_SEED
CALCULATE_BY = ("FILE", "SAMPLE", "LIBRARY", "READGROUP")
# A person pair needs distinct haplotypes: P10 and P11 are twins of P00 and P01.
INDIVIDUALS = [f"P{k:02d}" for k in range(10)]


def _depths():
    depths = [d for d, count in DEPTH_COUNTS.items() for _ in range(count)]
    random.Random(DEPTH_SEED).shuffle(depths)
    return dict(zip(SEEDS, depths))


DEPTH_OF = _depths()


@dataclass
class Mix:
    bam: Path
    map: Path
    ref: Path
    main: str
    contaminant: str
    rate: float
    realized: float
    reads_per_snp: dict


@dataclass
class Run:
    name: str
    tool: str
    args: list
    mix: Mix


class Rate:
    """The `pick` of `read_pairs`: the contaminant (index 1) with probability `rate`."""

    def __init__(self, rate):
        self.rate, self.pairs, self.hits = rate, 0, 0

    def __call__(self, rng, indexed):
        hit = rng.random() < self.rate
        self.pairs += 1
        self.hits += hit
        return indexed[1 if hit else 0]

    @property
    def realized(self):
        return self.hits / self.pairs if self.pairs else 0.0


def folder(out):
    return Path(out) / "contamination"


def plan_of(seed):
    """What the seed fixes: rate, depth, map, people and read groups."""
    index = seed - SEEDS.start
    depth = DEPTH_OF[seed]
    rng = random.Random(seed)
    # The deep mixes sit on map_small: 250 pairs at each of map_main's 270 SNPs is 135,000 reads.
    map_name = "map_main" if depth <= 60 else "map_small"
    main, contaminant = rng.sample(INDIVIDUALS, 2)
    return dict(index=index, rate=RATES[index % len(RATES)], depth=depth, map=map_name,
                main=main, contaminant=contaminant, groups=1 + rng.randrange(3))


def reads_per_snp(lines, loci):
    """Reads over each SNP locus, from SAM lines: {"chrom:pos": count}."""
    by_contig = {}
    for chrom, pos in loci:
        by_contig.setdefault(chrom, []).append(pos)
    counts = {f"{c}:{p}": 0 for c, p in loci}
    for line in lines:
        fields = line.split("\t")
        chrom, start, end = fields[2], int(fields[3]), int(fields[3]) + len(fields[9])
        positions = sorted(by_contig.get(chrom, ()))
        lo = bisect_right(positions, start - 1)
        hi = bisect_right(positions, end - 1)
        for pos in positions[lo:hi]:
            counts[f"{chrom}:{pos}"] += 1
    return counts


def mix(out, seed):
    """Mix `seed`: `contamination/mix_<seed>.bam` (+ `.bai`), the main person at 1 - rate and
    the contaminant at `rate`, every pair drawn alone; one `SM` over 1 to 3 read groups."""
    out = Path(out)
    p = plan_of(seed)
    seqs = fi.reference(out)
    map_path = out / f"{p['map']}.haplotype_map.txt"
    if not map_path.exists():
        fi.maps(out)
    blocks, crowd = fi.sample_people(p["map"], seqs)
    loci = [(s.chrom, s.pos) for b in blocks for s in b.snps]
    groups = [f"rg{k}" for k in range(p["groups"])]
    sample = f"M{seed}"
    rg_lines = [f"@RG\tID:{g}\tSM:{sample}\tLB:lib{k % 2}\tPU:FC{seed}.{k + 1}"
                for k, g in enumerate(groups)]
    rng = random.Random(seed)
    pick = Rate(p["rate"])
    alleles = [crowd.alleles[p["main"]], crowd.alleles[p["contaminant"]]]
    lines = fx.read_pairs(rng, seqs, loci, alleles, p["depth"], fi.READ_LENGTH, fi.INSERT, groups,
                          f"m{seed}_", quality="?", low_quality="+", low_rate=0.05,
                          error_rate=0.001, pick=pick)
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(l + "\n" for l in fi.sq_lines(seqs))
    head += "".join(l + "\n" for l in rg_lines)
    folder(out).mkdir(parents=True, exist_ok=True)
    bam = fx.sam_to_bam(head + "".join(l + "\n" for l in lines), folder(out) / f"mix_{seed}.bam")
    return Mix(bam, map_path, out / "ref.fa", p["main"], p["contaminant"], p["rate"],
               pick.realized, reads_per_snp(lines, loci))


def draw_fixture(out):
    """`contamination/draw.bam` and `draw.haplotype_map.txt` on the corpus reference; the paths."""
    out = Path(out)
    fi.reference(out)
    return fx.draw_files(folder(out), out / "ref.fa", random.Random(DRAW_SEED))


def run_args(seed, mix_):
    """The Picard arguments of the five runs of `seed` (no `O=`: the caller names each file)."""
    p = plan_of(seed)
    i = p["index"]
    planted = mix_.rate
    wrong = RATES[(i + 3) % len(RATES)]
    c = wrong if i % 5 == 4 else planted
    cap = (None, 5, 20, 0, 100, 50)[i % 6]
    alias = f"ALIAS{seed}" if i % 6 == 3 else None
    base = [f"I={mix_.bam}", f"H={mix_.map}", f"R={mix_.ref}", f"C={float(c)}"]
    common = base + ([f"LOCUS_MAX_READS={cap}"] if cap is not None else []) \
        + ([f"SAMPLE_ALIAS={alias}"] if alias else [])
    extract = common + (["EXTRACT_NON_REPRESENTATIVES_TOO=true"] if i % 4 == 1 else [])
    by = CALCULATE_BY[i % len(CALCULATE_BY)]
    return [
        ("extract", "picard.fingerprint.ExtractFingerprint", extract),
        ("extract_contamination", "picard.fingerprint.ExtractFingerprint",
         extract + ["EXTRACT_CONTAMINATION=true"]),
        ("identify", "picard.fingerprint.IdentifyContaminant", common),
        ("identify_contaminated", "picard.fingerprint.IdentifyContaminant",
         common + ["EXTRACT_CONTAMINATED=true"]),
        ("metrics", "picard.fingerprint.CalculateFingerprintMetrics",
         [f"I={mix_.bam}", f"H={mix_.map}", f"CALCULATE_BY={by}"]),
    ]


def runs(out):
    """The 250 runs: five per seed."""
    made = []
    for seed in SEEDS:
        m = mix(out, seed)
        for name, tool, args in run_args(seed, m):
            made.append(Run(f"{name}_{seed}", tool, args, m))
    return made


# ---------------------------------------------------------------- the LOCUS_MAX_READS model

class JavaRandom:
    """java.util.Random: the 48-bit linear congruential generator."""

    def __init__(self, seed):
        self.s = (seed ^ 0x5DEECE66D) & ((1 << 48) - 1)

    def next(self, bits):
        self.s = (self.s * 0x5DEECE66D + 0xB) & ((1 << 48) - 1)
        v = self.s >> (48 - bits)
        return v if bits < 32 else (v - (1 << 32) if v >= 1 << 31 else v)

    def next_double(self):
        return ((self.next(26) << 27) + self.next(27)) * (1.0 / (1 << 53))


def sublist(items, n, rnd):
    """MathUtil.randomSublist: one draw per item until `n` are taken."""
    available = len(items)
    if available <= n:
        return items
    needed, taken = n, []
    for item in items:
        if rnd.next_double() < needed / available:
            taken.append(item)
            needed -= 1
        if needed == 0:
            break
        available -= 1
    return taken


def sam_records(bam):
    done = subprocess.run(["samtools", "view", str(bam)], check=True, capture_output=True,
                          text=True)
    return [line.split("\t") for line in done.stdout.splitlines()]


def predict(bam, map_path, cap):
    """{pos: (ref count, alt count)} that `Random(42)` gives for LOCUS_MAX_READS `cap` over the
    primary, non-duplicate reads of `bam` with a base quality of 20 or more at each SNP of the
    map: the loci in map order, one stream, a read name counted once."""
    snps = []
    for line in Path(map_path).read_text().splitlines():
        if line and line[0] not in "@#":
            f = line.split("\t")
            snps.append((f[0], int(f[1]), f[3], f[4]))
    records = sam_records(bam)
    rnd, used, result = JavaRandom(42), set(), {}
    for chrom, pos, major, minor in sorted(snps, key=lambda s: (s[0], s[1])):
        entries = []
        for f in records:
            start = int(f[3])
            if f[2] != chrom or not start <= pos < start + len(f[9]) or int(f[1]) & 0x700:
                continue
            offset = pos - start
            if ord(f[10][offset]) - 33 < 20:
                continue
            entries.append((f[0], f[9][offset]))
        chosen = entries if cap == 0 else sublist(entries, cap, rnd)
        ref = alt = 0
        for name, base in chosen:
            if name in used:
                continue
            used.add(name)
            ref += base == major
            alt += base == minor
        result[pos] = (ref, alt)
    return result


def write_draw_expected(bam, map_path, path):
    """`cap`, `snp` (chrom:pos), `ad_ref`, `ad_alt` for each of `DRAW_CAPS`."""
    lines = ["cap\tsnp\tad_ref\tad_alt\n"]
    for cap in DRAW_CAPS:
        for pos, (ref, alt) in predict(bam, map_path, cap).items():
            lines.append(f"{cap}\tchr1:{pos}\t{ref}\t{alt}\n")
    Path(path).write_text("".join(lines))
    return Path(path)


# ---------------------------------------------------------------- the corpus

def stamp():
    digest = hashlib.sha256()
    for path in (Path(__file__), Path(fi.__file__),
                 ROOT / "tests" / "data" / "make_fingerprint_fixtures.py"):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def corpus(out=DEFAULT_OUT):
    """Every mix and the draw fixture under `out`, rewritten when the generators changed."""
    out = Path(out)
    mark = folder(out) / "stamp"
    if mark.exists() and mark.read_text() == stamp():
        return out
    draw_fixture(out)
    runs(out)
    mark.write_text(stamp())
    return out


if __name__ == "__main__":
    print(corpus(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_OUT))
