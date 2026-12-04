"""The W17 shards of calls3 (wave W17, docs/07 row W17: "calls3.vcf split by contig").

build_shards(out) writes into `out` and returns {name: path}:

  c1.vcf, c2.vcf, c3.vcf               calls3.vcf of variant_vcfs.py cut by contig: 113, 51
                                         and 0 records under calls3's header (S1, S2, S3)
  c1.vcf.gz ... c3.vcf.gz (+ .tbi)     the same, bgzip and tabix (pysam)
  calls3_S1.c1.vcf ... .c3.vcf         the cuts with sample S1 alone (plain, and .vcf.gz
                                         with .tbi)
  big.c1.vcf, big.c2.vcf               200,000 records each on c1 and c2 under calls3's
                                         header, for BGZF files of many blocks (plain, and
                                         .vcf.gz with .tbi)

Run: python tests/concordance/vcf_shards.py OUT
"""
import random
import sys
from pathlib import Path

from variant_vcfs import CONTIGS, calling_records, header, write_vcf

SAMPLES = ["S1", "S2", "S3"]
BIG_RECORDS = 200_000


def calls3_records():
    """The records of calls3.vcf: build_all draws them first from Random(7)."""
    return calling_records(random.Random(7))


def one_sample(line):
    """A record line cut to its first sample."""
    return "\t".join(line.split("\t")[:10])


def big_records(contig, length, seed):
    """BIG_RECORDS biallelic SNPs on `contig`, sorted, several at each position."""
    rng = random.Random(seed)
    per_base = -(-BIG_RECORDS // length)
    calls = ["0/0", "0/1", "1/1", "./."]
    lines = []
    for i in range(BIG_RECORDS):
        pos = 1 + i // per_base
        ref = "ACGT"[pos % 4]
        alt = "ACGT"[(pos + 1 + i % 3) % 4]
        genotypes = []
        for _ in SAMPLES:
            gt = rng.choice(calls)
            dp = rng.randint(5, 60)
            genotypes.append(f"{gt}:{rng.randint(0, 99)}:{dp}" if gt != "./." else "./.")
        lines.append("\t".join([contig, str(pos), ".", ref, alt, str(rng.randint(1, 99)), "PASS",
                                f"DP={rng.randint(10, 200)}", "GT:GQ:DP", *genotypes]))
    return lines


def build_shards(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    calls = calls3_records()
    files = {}
    for contig, _ in CONTIGS:
        cut = [line for line in calls if line.split("\t", 1)[0] == contig]
        for name, lines, samples in [
            (f"{contig}.vcf", cut, SAMPLES),
            (f"calls3_S1.{contig}.vcf", [one_sample(line) for line in cut], SAMPLES[:1]),
        ]:
            write_vcf(out / name, header(samples), lines, index=True)
            files[name] = out / name
            files[name + ".gz"] = out / (name + ".gz")
    lengths = dict(CONTIGS)
    for seed, contig in enumerate(["c1", "c2"], start=17):
        name = f"big.{contig}.vcf"
        write_vcf(out / name, header(SAMPLES), big_records(contig, lengths[contig], seed), index=True)
        files[name] = out / name
        files[name + ".gz"] = out / (name + ".gz")
    return files


if __name__ == "__main__":
    for shard, path in build_shards(sys.argv[1]).items():
        print(shard, path)
