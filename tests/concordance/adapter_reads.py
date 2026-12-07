"""Plant Illumina adapters in the reads of an unaligned BAM, seeded, for
MarkIlluminaAdapters and MergeBamAlignment (wave W23).

    python3 tests/concordance/adapter_reads.py IN.bam OUT.bam [--seed N] [--rate R]

A template picked for an adapter (30% by default) gets an insert shorter than its
reads: read 1, or a single read, keeps its first `offset` bases and then reads into
its pair's 3' adapter; read 2 reads the reverse complement of that insert and then
the pair's 5' adapter in read order (Picard's `get5PrimeAdapterInReadOrder`). The
pair is any of the nine `IlluminaAdapterPair` values, an `N` of an adapter's index
drawn as a base. Offsets run from 0 to the read length; the adapter part carries 0
to 2 mismatches; 5% of the picked templates hold fewer than 12 adapter bases (under
`MIN_MATCH_BASES`); some reads get an `N` inside the adapter; 10% of the picked
pairs carry the adapter on one end only. Lengths, qualities, flags and tags stay as
read; the records keep their order, so a queryname uBAM stays queryname sorted.
"""
import argparse
import random
import sys

import pysam

# IlluminaAdapterPair of Picard 3.5.0, enum order: (name, 5', 3').
PAIRS = [
    ("PAIRED_END", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
     "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG"),
    ("INDEXED", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
     "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG"),
    ("SINGLE_END", "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
     "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"),
    ("NEXTERA_V1", "AATGATACGGCGACCACCGAGATCTACACGCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG",
     "CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCGNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG"),
    ("NEXTERA_V2", "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
     "CTGTCTCTTATACACATCTCCGAGCCCACGAGACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG"),
    ("DUAL_INDEXED", "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT",
     "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG"),
    ("FLUIDIGM", "AATGATACGGCGACCACCGAGATCTACACTGACGACATGGTTCTACA",
     "AGACCAAGTCTCTGCTACCGTANNNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG"),
    ("TRUSEQ_SMALLRNA", "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC",
     "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG"),
    ("ALTERNATIVE_SINGLE_END", "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACGATC",
     "TCGTATGCCGTCTTCTGCTTG"),
]
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}


def reverse_complement(text):
    return text.translate(COMPLEMENT)[::-1]


def five_prime_read_order(five_prime):
    return reverse_complement(five_prime)


class Planter:
    """Draws one template's adapter plan and writes its bases."""

    def __init__(self, seed, rate):
        self.rng = random.Random(seed)
        self.rate = rate

    def random_bases(self, n):
        return "".join(self.rng.choice("ACGT") for _ in range(n))

    def adapter(self, text, mismatches, with_n):
        """The adapter as sequenced: index `N`s drawn as bases, then mismatches and an `N`."""
        bases = [self.rng.choice("ACGT") if c == "N" else c for c in text]
        for _ in range(mismatches):
            i = self.rng.randrange(len(bases))
            bases[i] = OTHER[bases[i]]
        if with_n:
            bases[self.rng.randrange(len(bases))] = "N"
        return "".join(bases)

    def plan(self, length):
        """None, or (pair, offset, mismatches, `N`, one-sided end or None)."""
        rng = self.rng
        if length == 0 or rng.random() >= self.rate:
            return None
        pair = rng.choice(PAIRS)
        if rng.random() < 0.05:
            offset = length - rng.randint(1, min(11, length))
        else:
            offset = rng.randint(0, length)
        mismatches = rng.choice((0, 0, 1, 2))
        with_n = rng.random() < 0.08
        one_end = rng.choice((1, 2)) if rng.random() < 0.10 else None
        return pair, offset, mismatches, with_n, one_end

    def read(self, insert, adapter_text, length, mismatches, with_n):
        planted = self.adapter(adapter_text, mismatches, with_n)
        tail = insert + planted
        return (tail + self.random_bases(max(0, length - len(tail))))[:length]


def set_bases(record, bases):
    qualities = record.query_qualities
    record.query_sequence = bases
    record.query_qualities = qualities


def plant_single(planter, record):
    seq = record.query_sequence or ""
    plan = planter.plan(len(seq))
    if plan is None:
        return
    (_, _, three), offset, mismatches, with_n, _ = plan
    set_bases(record, planter.read(seq[:offset], three, len(seq), mismatches, with_n))


def plant_pair(planter, first, second):
    s1 = first.query_sequence or ""
    s2 = second.query_sequence or ""
    plan = planter.plan(min(len(s1), len(s2)))
    if plan is None:
        return
    (_, five, three), offset, mismatches, with_n, one_end = plan
    insert = s1[:offset]
    if one_end != 2:
        set_bases(first, planter.read(insert, three, len(s1), mismatches, with_n))
    if one_end != 1:
        set_bases(second, planter.read(reverse_complement(insert), five_prime_read_order(five),
                                       len(s2), mismatches, with_n))


def plant_records(records, seed=23, rate=0.30):
    """Plant adapters in records (pysam `AlignedSegment`s in file order), in place.
    Mates are taken as adjacent records of one name, first then second of pair."""
    planter = Planter(seed, rate)
    i = 0
    while i < len(records):
        record = records[i]
        mate = records[i + 1] if i + 1 < len(records) else None
        if (record.is_paired and mate is not None and mate.query_name == record.query_name
                and record.is_read1 != mate.is_read1):
            first, second = (record, mate) if record.is_read1 else (mate, record)
            plant_pair(planter, first, second)
            i += 2
        else:
            plant_single(planter, record)
            i += 1
    return records


def plant(source, out, seed=23, rate=0.30):
    with pysam.AlignmentFile(str(source), "rb", check_sq=False) as reader:
        header = reader.header
        records = list(reader)
    plant_records(records, seed, rate)
    mode = "w" if str(out).endswith(".sam") else "wb"
    with pysam.AlignmentFile(str(out), mode, header=header) as writer:
        for record in records:
            writer.write(record)
    return out


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source")
    parser.add_argument("out")
    parser.add_argument("--seed", type=int, default=23)
    parser.add_argument("--rate", type=float, default=0.30)
    args = parser.parse_args(argv)
    plant(args.source, args.out, args.seed, args.rate)


if __name__ == "__main__":
    main(sys.argv[1:])
