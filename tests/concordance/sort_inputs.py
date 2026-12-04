"""Inputs of wave W18 (docs/07 row W18): a shuffled VCF for SortVcf and the PEDs of
FindMendelianViolations.

build(out, records, seed) writes into `out` and returns {name: path}:

  shuffled.vcf       `records` biallelic SNPs on c1, c2 and c3 (the contigs of
                     vcf_shards.py) in a seeded random order, samples S1, S2, S3; places
                     repeat, so records of one (contig, start) come from far apart in the
                     file. Written a chunk at a time: 10,000,000 records hold no list.
  trio.ped           one family, child rows only (no founder row): Picard's VCF_DIR
                     completes on it
  founders.ped       the same family with the parents on founder rows (`0 0`): Picard
                     3.5.0's VCF_DIR fails on it (docs/07 W18, the VCF_DIR bug)
  families.ped       three families: the trio, two siblings with one pair of parents, and
                     a trio whose samples no VCF holds
  edge.ped           whitespace PED edge lines: CRLF ends, a blank line, a 7-field line, a
                     line with a leading space, a 5-field line, a duplicate id whose later
                     line replaces the earlier, sexes 0, 1, 2, -9 and 3, phenotypes 1, 2,
                     -9 and 1.5
  tab.ped            the trio in tab mode: an id with a space, a line ending in a tab

Run: python tests/concordance/sort_inputs.py OUT [--records N] [--seed S]
"""
import argparse
import random
import sys
from pathlib import Path

from variant_vcfs import CONTIGS, header

SAMPLES = ["S1", "S2", "S3"]
RECORDS = 2_000
CHUNK = 100_000
CALLS = ["0/0", "0/1", "1/1", "./."]


def shuffled_lines(records, seed):
    """`records` record lines in a seeded order; the n-th names itself in its ID."""
    rng = random.Random(seed)
    names = [name for name, _ in CONTIGS]
    weights = [length for _, length in CONTIGS]
    for i in range(records):
        contig = rng.choices(names, weights)[0]
        pos = rng.randint(1, dict(CONTIGS)[contig])
        ref = "ACGT"[pos % 4]
        alt = "ACGT"[(pos + 1 + i % 3) % 4]
        genotypes = []
        for _ in SAMPLES:
            gt = rng.choice(CALLS)
            genotypes.append(f"{gt}:{rng.randint(0, 99)}:{rng.randint(5, 60)}" if gt != "./." else "./.")
        yield "\t".join([contig, str(pos), f"r{i}", ref, alt, str(rng.randint(1, 99)), "PASS",
                         f"DP={rng.randint(10, 200)}", "GT:GQ:DP", *genotypes])


def write_shuffled(path, records, seed):
    with open(path, "w") as out:
        out.write("\n".join(header(SAMPLES)) + "\n")
        chunk = []
        for line in shuffled_lines(records, seed):
            chunk.append(line)
            if len(chunk) == CHUNK:
                out.write("\n".join(chunk) + "\n")
                chunk.clear()
        if chunk:
            out.write("\n".join(chunk) + "\n")
    return path


TRIO = ["F1 kid dad mom 1 2"]
FOUNDERS = ["F1 dad 0 0 1 1", "F1 mom 0 0 2 1", "F1 kid dad mom 1 2"]
FAMILIES = TRIO + [
    "F2 sib1 father2 mother2 2 1",
    "F2 sib2 father2 mother2 1 2",
    "F3 absent_kid absent_dad absent_mom 1 1",
]
EDGE = [
    "F1 kid dad mom 1 2",
    "",
    "F1 x 0 0 1 1 extra",
    " F1 lead 0 0 1 1",
    "F1 short 0 0 1",
    "F2 sib1 father2 mother2 0 -9",
    "F2 sib2 father2 mother2 3 1.5",
    "F2 sib1 father2 mother2 2 1",
    "F4 unreported 0 0 -9 1",
]
TAB = ["F1\tkid one\tdad\tmom\t1\t2", "F1\tdad\t0\t0\t1\t1\t", "F1\tmom\t0\t0\t2\t1"]


def build(out, records=RECORDS, seed=18):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    files = {"shuffled.vcf": write_shuffled(out / "shuffled.vcf", records, seed)}
    for name, lines, end in [
        ("trio.ped", TRIO, "\n"),
        ("founders.ped", FOUNDERS, "\n"),
        ("families.ped", FAMILIES, "\n"),
        ("edge.ped", EDGE, "\r\n"),
        ("tab.ped", TAB, "\n"),
    ]:
        path = out / name
        path.write_bytes((end.join(lines) + end).encode())
        files[name] = path
    return files


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("out")
    parser.add_argument("--records", type=int, default=RECORDS)
    parser.add_argument("--seed", type=int, default=18)
    args = parser.parse_args(argv)
    for name, path in build(args.out, args.records, args.seed).items():
        print(name, path)


if __name__ == "__main__":
    main(sys.argv[1:])
