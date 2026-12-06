"""Write tests/data/illumina_adapters/, the MarkIlluminaAdapters fixtures of wave W23.

    python3 tests/data/make_illumina_adapter_fixtures.py

- `single.sam`: 19 single reads of 50 bases (seed 7, the probe set of the W23 research):
  INDEXED's 3' adapter after an insert of 0, 10, 20, 30, 37, 38, 39, 40 and 45 bases,
  PAIRED_END's after 15, one, three and four mismatches at insert 20, reads of 10 and 12
  adapter bases, a read with `XT:A:U` and one with `XT:i:5` and no adapter, a lower-case
  read and a read with an `N` inside the adapter. Queryname order.
- `paired.sam`: 11 pairs (flags 77 and 141): both ends at 10, 30 and 44, one end at 20,
  38, 39 and 40, the two ends at different inserts (`pe_diff`), read 2 reverse (157)
  at 25, read 2 of 15 bases. Queryname order.
- `prune.sam`: 12 single reads, INDEXED (I) or PAIRED_END (P) after a 20-base insert in
  the order I P I P I P P P P P P P: the pruning cases at
  `PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN` 3, 5, 6 and -1.
- `unsigned.sam`: `prune.sam` with tags on every read, `B:C`, `B:S` and `B:I` arrays
  among them: at APT 6 read `pr05` loses its XT, and htsjdk sets its other tags again.
- `lone_mate.sam`, `renamed_mate.sam`, `both_first.sam`, `coordinate_pairs.sam`: the
  first pair of `paired.sam` alone, with read 2 renamed `zz`, with read 2 flagged 77,
  and every pair under `SO:coordinate`: one record error of MarkIlluminaAdapters each.
- `ubam.bam`: 40 pairs of 100 bases from `ref_100k.fa` (one read group), queryname
  order, adapters planted by `tests/concordance/adapter_reads.py` in half the templates.
"""
import random
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "concordance"))

import adapter_reads  # noqa: E402

DATA = ROOT / "tests" / "data"
OUT = DATA / "illumina_adapters"
L = 50
IDX3 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG".replace("N", "A")
PE3 = "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG"
FIVE = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
HD = "@HD\tVN:1.6\tSO:%s\n@RG\tID:A\tSM:s\n"


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


FIVE_RO = rc(FIVE)


class Probe:
    """The probe inputs of the research (`mia_probe_make.py`), the same random draws."""

    def __init__(self):
        random.seed(7)

    @staticmethod
    def rnd(n):
        return "".join(random.choice("ACGT") for _ in range(n))

    def read(self, insert, adapter, length, mm=()):
        s = list((insert + adapter + self.rnd(200))[:length])
        for p in mm:
            s[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[p]]
        return "".join(s)


def rec(name, flag, seq, tags=""):
    fields = [name, str(flag), "*", "0", "0", "*", "*", "0", "0", seq, "I" * len(seq), "RG:Z:A"]
    return "\t".join(fields + ([tags] if tags else [])) + "\n"


def write(name, so, recs):
    (OUT / name).write_text(HD % so + "".join(recs))


def probe_sets():
    p = Probe()
    rnd, read = p.rnd, p.read
    se = []
    for off in (0, 10, 20, 30, 37, 38, 39, 40, 45):
        se.append(rec(f"se_idx_off{off:02d}", 4, read(rnd(off), IDX3, L)))
    se.append(rec("se_pe_off15", 4, read(rnd(15), PE3, L)))
    se.append(rec("se_mm1_off20", 4, read(rnd(20), IDX3, L, mm=(22,))))
    se.append(rec("se_mm3_off20", 4, read(rnd(20), IDX3, L, mm=(22, 25, 28))))
    se.append(rec("se_mm4_off20", 4, read(rnd(20), IDX3, L, mm=(22, 25, 28, 31))))
    se.append(rec("se_short10", 4, read(rnd(0), IDX3, 10)))
    se.append(rec("se_short12", 4, read(rnd(0), IDX3, 12)))
    se.append(rec("se_none", 4, rnd(L), "XT:A:U"))
    se.append(rec("se_oldxt", 4, rnd(L), "XT:i:5"))
    se.append(rec("se_lower_off20", 4, read(rnd(20), IDX3, L).lower()))
    se.append(rec("se_N_off20", 4, read(rnd(20), IDX3, L)[:21] + "N" + read(rnd(20), IDX3, L)[22:]))
    se.sort(key=lambda r: r.split("\t")[0])
    pe = []

    def pair(name, s1, s2, f2=141):
        pe.append(rec(name, 77, s1))
        pe.append(rec(name, f2, s2))

    for off in (10, 30, 44):
        i = rnd(off)
        pair(f"pe_both_off{off}", read(i, PE3, L), read(rc(i), FIVE_RO, L))
    i = rnd(20)
    pair("pe_one1_off20", read(i, PE3, L), rnd(L))
    i = rnd(20)
    pair("pe_one2_off20", rnd(L), read(rc(i), FIVE_RO, L))
    i = rnd(40)
    pair("pe_one1_off40", read(i, PE3, L), rnd(L))
    i = rnd(38)
    pair("pe_one1_off38", read(i, PE3, L), rnd(L))
    i = rnd(39)
    pair("pe_one1_off39", read(i, PE3, L), rnd(L))
    pair("pe_diff", read(rnd(20), PE3, L), read(rnd(30), FIVE_RO, L))
    i = rnd(25)
    pair("pe_neg2_off25", read(i, PE3, L), rc(read(rc(i), FIVE_RO, L)), f2=141 | 16)
    i = rnd(20)
    pair("pe_short2", read(i, PE3, L), read(rc(i), FIVE_RO, 15))
    pe.sort(key=lambda r: r.split("\t")[0])
    pr = []
    for n in range(12):
        ad = IDX3 if n in (0, 2, 4, 6) else PE3
        pr.append((f"pr{n:02d}", read(rnd(20), ad, L)))
    return se, pe, pr


UNSIGNED_TAGS = ("XC:B:C,1,200,255\tXS:B:S,1,60000\tXU:B:I,7,4000000000\t"
                 "XB:B:c,-1,2\tXZ:Z:text\tXI:i:300\tXF:f:1.5")


def write_ubam():
    """40 pairs from ref_100k.fa, adapters planted in half the templates."""
    import pysam

    rng = random.Random(41)
    with pysam.FastaFile(str(DATA / "ref_100k.fa")) as fasta:
        chrom = fasta.fetch("chr1").upper()
    lines = []
    for n in range(40):
        insert = rng.randint(120, 400)
        start = rng.randint(0, len(chrom) - insert)
        fragment = chrom[start:start + insert]
        r1, r2 = fragment[:100], rc(fragment)[:100]
        q1 = "".join(chr(33 + rng.randint(10, 40)) for _ in range(100))
        q2 = "".join(chr(33 + rng.randint(10, 40)) for _ in range(100))
        lines.append(f"a{n:02d}\t77\t*\t0\t0\t*\t*\t0\t0\t{r1}\t{q1}\tRG:Z:rg1")
        lines.append(f"a{n:02d}\t141\t*\t0\t0\t*\t*\t0\t0\t{r2}\t{q2}\tRG:Z:rg1")
    header = ("@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100000\n"
              "@RG\tID:rg1\tSM:s1\tLB:l1\tPL:ILLUMINA\tPU:fc1.1\n")
    with tempfile.TemporaryDirectory() as tmp:
        sam = Path(tmp) / "ubam.sam"
        sam.write_text(header + "\n".join(lines) + "\n")
        with pysam.AlignmentFile(str(sam), "r", check_sq=False) as reader:
            head = reader.header
            records = list(reader)
        adapter_reads.plant_records(records, seed=5, rate=0.5)
        with pysam.AlignmentFile(str(Path(tmp) / "planted.sam"), "w", header=head) as writer:
            for record in records:
                writer.write(record)
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(OUT / "ubam.bam"),
                        str(Path(tmp) / "planted.sam")], check=True)


def write_errors(pe):
    """The inputs of MarkIlluminaAdapters' record errors, from the first pair."""
    first, second = pe[0], pe[1]
    write("lone_mate.sam", "queryname", [first])
    renamed = "zz" + second[second.index("\t"):]
    write("renamed_mate.sam", "queryname", [first, renamed])
    both_first = second.replace("\t141\t", "\t77\t", 1)
    write("both_first.sam", "queryname", [first, both_first])
    write("coordinate_pairs.sam", "coordinate", pe)


def main():
    OUT.mkdir(exist_ok=True)
    se, pe, pr = probe_sets()
    write("single.sam", "queryname", se)
    write("paired.sam", "queryname", pe)
    write("prune.sam", "queryname", [rec(name, 4, seq) for name, seq in pr])
    write("unsigned.sam", "queryname", [rec(name, 4, seq, UNSIGNED_TAGS) for name, seq in pr])
    write_errors(pe)
    write_ubam()


if __name__ == "__main__":
    main()
