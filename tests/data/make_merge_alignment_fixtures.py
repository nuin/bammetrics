"""Write tests/data/merge_alignment/, the MergeBamAlignment fixtures of wave W23.

    python3 tests/data/make_merge_alignment_fixtures.py      # needs bwa and samtools

- `ref.fa`: 20 kb in two contigs, `m1` (15,000 bases) and `m2` (5,000), seeded, with
  `.fai` and `.dict` (`M5` and `UR:ref.fa`, no path, so no record names the directory).
- `ubam.bam`: queryname order, one read group, 16 pairs `p01` to `p16` and 4 fragments
  `f01` to `f04` of 100 bases. `p03`, `p11` and `p12` have inserts of 70, 60 and 90
  bases: both ends read into the PAIRED_END adapter and carry `XT:i` (6 records).
  `p08` is a 120-base insert whose ends overlap by 80 bases. `p09` carries `OQ`, `U2`,
  `E2` and `SQ` on both ends (its second end aligns to the reverse strand). `p13` runs
  past the end of `m1`. `p14` and `f04` are random bases no aligner places. `p15` is
  flagged QC-failed and duplicate. `f02` is the reverse complement of `m2`.
- `aligned.bam`: `bwa mem -M -t 1 -K 10000000 -p ref.fa` on the uBAM's interleaved FASTQ
  (qualities after `XT` set to 2, as SamToFastq `CLIPPING_ACTION=2` does), as bwa writes it.
- `r1.aligned.bam`, `r2.aligned.bam`: the first and the second ends aligned alone, pairs only.
- Hand-written aligned SAM text, each holding only the names of its case (other uBAM
  names pass unaligned), bwa's `@SQ` lines (`SN`, `LN`) and one bwa `@PG`:
  - `multi_hits.sam`: `p01` two hits per end with `HI:i:1` and `HI:i:2`, MAPQ tied at 0
    (BestMapq draws); `p02` two first-end hits without `HI` and one second-end hit.
  - `primaries.sam`: `p04` two first-end hits both primary; `p16` every hit secondary.
  - `fragments.sam`: `f01` three hits (EarliestFragment: the least 5' clipping), `f02`
    two hits that tie on the 5' end (MAPQ decides), `f03` two hits that tie on both.
  - `chimera.sam`: `p05` first end on `m1` and a secondary on `m1` 3 kb away, second end
    on `m1` and a secondary on `m2`, and a supplementary first-end record on `m2`
    (MostDistant, supplementals).
  - `indels.sam`: `p06` first end `40M3D27M4D33M` (two gap elements), `p10` first end
    `50M2I48M` (one).
  - `contaminants.sam`: `p07` first end `35S25M40S` and `f03` `30S30M40S` (under
    `MIN_UNCLIPPED_BASES` 32 with two soft clips).
  - `overlap.sam`: `p03` forward at `m1:3001` and reverse at `m1:2971`, `100M` each
    (each end reads 30 bases past its mate's 5' end); `p08` forward at `m1:8001` and
    reverse at `m1:8021`, `100M` each (overlap, nothing past the mate).
  - `trimmed.sam`: `p10` first end `95M` from base 6 of the read (`READ1_TRIM=5`), second
    end `97M` (`READ2_TRIM=3`).
  - `dict_mismatch.sam`: the dictionary with another `M5` for `m1`, one pair.
  - `dict_tags.sam`: the dictionary with `AS`, `SP` and another `UR` per contig, one pair.
- `ubam_xb.sam`: the uBAM with `XB:Z` on the first end of `p03` (hard clipping refuses it).
- `ubam_mapped.sam`: the uBAM with the first end of `p02` mapped (flag 73, `m1:2001`, `100M`, mate unmapped).
"""
import hashlib
import random
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tests" / "data" / "merge_alignment"
CONTIGS = (("m1", 15000), ("m2", 5000))
LENGTH = 100
PE3 = "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG"
FIVE_RO = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"
COMP = str.maketrans("ACGTN", "TGCAN")
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}
RG = "@RG\tID:rg1\tSM:s1\tLB:l1\tPL:ILLUMINA\tPU:fc1.1\n"
BWA_PG = "@PG\tID:bwa\tPN:bwa\tVN:0.7.19-r1273\tCL:bwa mem -M -p ref.fa reads.fastq\n"

# name: (contig, 1-based start, insert); None places nothing.
PAIRS = {
    "p01": ("m1", 1001, 300), "p02": ("m1", 2001, 250), "p03": ("m1", 3001, 70),
    "p04": ("m1", 4001, 400), "p05": ("m1", 5001, 300), "p06": ("m1", 6001, 320),
    "p07": ("m1", 7001, 280), "p08": ("m1", 8001, 120), "p09": ("m2", 1001, 260),
    "p10": ("m2", 2001, 300), "p11": ("m1", 9001, 60), "p12": ("m2", 3001, 90),
    "p13": ("m1", 14921, 120), "p14": None, "p15": ("m2", 4001, 310),
    "p16": ("m1", 11001, 350),
}
FRAGMENTS = {"f01": ("m1", 12001, False), "f02": ("m2", 4501, True),
             "f03": ("m1", 13001, False), "f04": None}


def rc(s):
    return s.translate(COMP)[::-1]


class Builder:
    def __init__(self):
        self.rng = random.Random(2312)
        self.ref = {name: "".join(self.rng.choice("ACGT") for _ in range(n)) for name, n in CONTIGS}

    def bases(self, n):
        return "".join(self.rng.choice("ACGT") for _ in range(n))

    def quals(self, n):
        return "".join(chr(33 + self.rng.randint(12, 40)) for _ in range(n))

    def mutate(self, seq, count):
        s = list(seq)
        for _ in range(count):
            i = self.rng.randrange(len(s))
            s[i] = OTHER[s[i]]
        return "".join(s)

    def fragment(self, contig, start, insert):
        seq = self.ref[contig][start - 1:start - 1 + insert]
        return seq + self.bases(insert - len(seq))

    def template(self, place):
        """(read 1, read 2, XT or None) in sequencing order."""
        if place is None:
            return self.bases(LENGTH), self.bases(LENGTH), None
        fragment = self.fragment(*place)
        insert = place[2]
        r1 = (fragment + PE3 + self.bases(LENGTH))[:LENGTH]
        r2 = (rc(fragment) + FIVE_RO + self.bases(LENGTH))[:LENGTH]
        xt = insert + 1 if insert < LENGTH else None
        return self.mutate(r1, 1), self.mutate(r2, 1), xt


def ubam_lines(b):
    lines, reads = [], {}
    for name, place in FRAGMENTS.items():
        if place is None:
            seq = b.bases(LENGTH)
        else:
            contig, start, reverse = place
            seq = b.mutate(b.fragment(contig, start, LENGTH), 2)
            seq = rc(seq) if reverse else seq
        qual = b.quals(LENGTH)
        reads[name] = [(seq, qual, None)]
        lines.append(f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{qual}\tRG:Z:rg1")
    for name, place in PAIRS.items():
        r1, r2, xt = b.template(place)
        reads[name] = []
        for flag, seq in ((77, r1), (141, r2)):
            qual = b.quals(LENGTH)
            if name == "p15":
                flag |= 0x200 | 0x400
            tags = ["RG:Z:rg1"]
            if xt is not None:
                tags.append(f"XT:i:{xt}")
            if name == "p09":
                tags += [f"OQ:Z:{b.quals(LENGTH)}", f"U2:Z:{b.quals(LENGTH)}",
                         f"E2:Z:{b.bases(LENGTH)}", f"SQ:Z:{b.bases(LENGTH)}"]
            reads[name].append((seq, qual, xt))
            lines.append(f"{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{qual}\t" + "\t".join(tags))
    return lines, reads


def dictionary(b, extra=None, m5=None):
    lines = ["@HD\tVN:1.0\tSO:unsorted"]
    for name, n in CONTIGS:
        digest = (m5 or {}).get(name) or hashlib.md5(b.ref[name].encode()).hexdigest()
        tail = (extra or {}).get(name, "\tUR:ref.fa")
        lines.append(f"@SQ\tSN:{name}\tLN:{n}\tM5:{digest}{tail}")
    return "\n".join(lines) + "\n"


def write_reference(b):
    with (OUT / "ref.fa").open("w") as f:
        for name, _ in CONTIGS:
            seq = b.ref[name]
            f.write(f">{name}\n" + "".join(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60)))
    subprocess.run(["samtools", "faidx", str(OUT / "ref.fa")], check=True)
    (OUT / "ref.dict").write_text(dictionary(b))


def fastq(reads, names, ends, path):
    with path.open("w") as f:
        for name in names:
            for end in ends:
                if end >= len(reads[name]):
                    continue
                seq, qual, xt = reads[name][end]
                if xt is not None:
                    qual = qual[:xt - 1] + "#" * (LENGTH - xt + 1)
                f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def align(tmp, fq, out, paired):
    cmd = ["bwa", "mem", "-M", "-t", "1", "-K", "10000000"] + (["-p"] if paired else [])
    cmd += ["ref.fa", fq.name]
    sam = subprocess.run(cmd, check=True, capture_output=True, cwd=tmp).stdout
    subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(out), "-"], input=sam, check=True)


def aligned_bams(reads):
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        (tmp / "ref.fa").write_bytes((OUT / "ref.fa").read_bytes())
        subprocess.run(["bwa", "index", str(tmp / "ref.fa")], check=True, capture_output=True)
        names = sorted(reads)
        pairs = [n for n in names if n.startswith("p")]
        fastq(reads, names, (0, 1), tmp / "reads.fastq")
        align(tmp, tmp / "reads.fastq", OUT / "aligned.bam", True)
        for end in (0, 1):
            fastq(reads, pairs, (end,), tmp / f"r{end + 1}.fastq")
            align(tmp, tmp / f"r{end + 1}.fastq", OUT / f"r{end + 1}.aligned.bam", False)


class Hand:
    """Hand-written aligned records: bases from the uBAM, `*` qualities."""

    def __init__(self, reads):
        self.reads = reads
        self.lines = []

    def add(self, name, end, flag, contig, pos, mapq, cigar, mate=("*", 0), tlen=0, tags=()):
        seq = self.reads[name][end][0]
        seq = rc(seq) if flag & 0x10 else seq
        ops = split(cigar)
        lead = int(ops[0][0]) if ops[0][1] == "H" else 0
        trail = int(ops[-1][0]) if ops[-1][1] == "H" else 0
        seq = seq[lead:len(seq) - trail]
        flag |= 0x40 if end == 0 and name.startswith("p") else 0
        flag |= 0x80 if end == 1 else 0
        flag |= 0x1 if name.startswith("p") else 0
        fields = [name, str(flag), contig, str(pos), str(mapq), cigar, mate[0], str(mate[1]),
                  str(tlen), seq, "*", *tags]
        self.lines.append("\t".join(fields))

    def text(self, header):
        return header + "\n".join(self.lines) + "\n"


def split(cigar):
    out, n = [], ""
    for c in cigar:
        if c.isdigit():
            n += c
        else:
            out.append((n, c))
            n = ""
    return out


def hand_files(b, reads):
    header = ("@HD\tVN:1.5\tSO:unsorted\tGO:query\n"
              + "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in CONTIGS) + BWA_PG)

    def write(name, hand, head=header):
        (OUT / name).write_text(hand.text(head))

    h = Hand(reads)
    h.add("p01", 0, 0, "m1", 1001, 0, "100M", ("=", 1201), 300, ["HI:i:1", "AS:i:95"])
    h.add("p01", 0, 0x100, "m2", 601, 0, "100M", ("m2", 801), 300, ["HI:i:2", "AS:i:95"])
    h.add("p01", 1, 0x10, "m1", 1201, 0, "100M", ("=", 1001), -300, ["HI:i:1", "AS:i:95"])
    h.add("p01", 1, 0x110, "m2", 801, 0, "100M", ("m2", 601), -300, ["HI:i:2", "AS:i:95"])
    h.add("p02", 0, 0, "m1", 2001, 20, "100M", ("=", 2151), 250, ["AS:i:99"])
    h.add("p02", 0, 0x100, "m2", 201, 20, "100M", ("m1", 2151), 0, ["AS:i:99"])
    h.add("p02", 1, 0x10, "m1", 2151, 60, "100M", ("=", 2001), -250, ["AS:i:99"])
    write("multi_hits.sam", h)

    h = Hand(reads)
    h.add("p04", 0, 0, "m1", 4001, 30, "100M", ("=", 4301), 400)
    h.add("p04", 0, 0, "m2", 1501, 30, "100M", ("m1", 4301), 0)
    h.add("p04", 1, 0x10, "m1", 4301, 60, "100M", ("=", 4001), -400)
    h.add("p16", 0, 0x100, "m1", 11001, 10, "100M", ("=", 11251), 350)
    h.add("p16", 0, 0x100, "m2", 2501, 5, "100M", ("m1", 11251), 0)
    h.add("p16", 1, 0x110, "m1", 11251, 10, "100M", ("=", 11001), -350)
    h.add("p16", 1, 0x110, "m2", 2701, 5, "100M", ("m1", 11001), 0)
    write("primaries.sam", h)

    h = Hand(reads)
    h.add("f01", 0, 0, "m1", 12001, 20, "100M")
    h.add("f01", 0, 0x110, "m2", 101, 20, "5S95M")
    h.add("f01", 0, 0x100, "m1", 501, 10, "10S90M")
    h.add("f02", 0, 0x10, "m2", 4501, 15, "100M")
    h.add("f02", 0, 0x100, "m1", 701, 25, "100M")
    h.add("f03", 0, 0, "m1", 13001, 30, "100M")
    h.add("f03", 0, 0x100, "m2", 301, 30, "100M")
    write("fragments.sam", h)

    h = Hand(reads)
    h.add("p05", 0, 0, "m1", 5001, 60, "100M", ("=", 5201), 300, ["SA:Z:m2,3001,+,60S40M,40,0;"])
    h.add("p05", 0, 0x100, "m1", 2001, 10, "100M", ("=", 5201), 3300)
    h.add("p05", 0, 0x800, "m2", 3001, 40, "60H40M", ("m1", 5201), 0, ["SA:Z:m1,5001,+,100M,60,1;"])
    h.add("p05", 1, 0x10, "m1", 5201, 60, "100M", ("=", 5001), -300)
    h.add("p05", 1, 0x110, "m2", 3501, 3, "100M", ("m1", 5001), 0)
    write("chimera.sam", h)

    h = Hand(reads)
    h.add("p06", 0, 0, "m1", 6001, 60, "40M3D27M4D33M", ("=", 6221), 320)
    h.add("p06", 1, 0x10, "m1", 6221, 60, "100M", ("=", 6001), -320)
    h.add("p10", 0, 0, "m2", 2001, 60, "50M2I48M", ("=", 2201), 300)
    h.add("p10", 1, 0x10, "m2", 2201, 60, "100M", ("=", 2001), -300)
    write("indels.sam", h)

    h = Hand(reads)
    h.add("f03", 0, 0, "m1", 13031, 25, "30S30M40S")
    h.add("p07", 0, 0, "m1", 7036, 30, "35S25M40S", ("=", 7181), 245)
    h.add("p07", 1, 0x10, "m1", 7181, 60, "100M", ("=", 7036), -245)
    write("contaminants.sam", h)

    h = Hand(reads)
    h.add("p03", 0, 0, "m1", 3001, 60, "100M", ("=", 2971), 70)
    h.add("p03", 1, 0x10, "m1", 2971, 60, "100M", ("=", 3001), -70)
    h.add("p08", 0, 0, "m1", 8001, 60, "100M", ("=", 8021), 120)
    h.add("p08", 1, 0x10, "m1", 8021, 60, "100M", ("=", 8001), -120)
    write("overlap.sam", h)

    trimmed = dict(reads)
    trimmed["p10"] = [(reads["p10"][0][0][5:], None, None), (reads["p10"][1][0][3:], None, None)]
    h = Hand(trimmed)
    h.add("p10", 0, 0, "m2", 2006, 60, "95M", ("=", 2201), 295)
    h.add("p10", 1, 0x10, "m2", 2201, 60, "97M", ("=", 2006), -295)
    write("trimmed.sam", h)

    h = Hand(reads)
    h.add("p02", 0, 0, "m1", 2001, 60, "100M", ("=", 2151), 250)
    h.add("p02", 1, 0x10, "m1", 2151, 60, "100M", ("=", 2001), -250)
    bad = dictionary(b, m5={"m1": "0" * 32}).replace("VN:1.0\tSO:unsorted", "VN:1.5\tSO:unsorted\tGO:query")
    write("dict_mismatch.sam", h, bad + BWA_PG)
    tags = {"m1": "\tAS:test1\tSP:synthetic\tUR:other.fa", "m2": "\tAS:test1\tSP:synthetic\tUR:other.fa"}
    other = dictionary(b, extra=tags).replace("VN:1.0\tSO:unsorted", "VN:1.5\tSO:unsorted\tGO:query")
    write("dict_tags.sam", h, other + BWA_PG)


def ubam_variants(header, lines):
    xb = []
    for line in lines:
        f = line.split("\t")
        if f[0] == "p03" and f[1] == "77":
            line += "\tXB:Z:ACGT"
        xb.append(line)
    (OUT / "ubam_xb.sam").write_text(header + "\n".join(xb) + "\n")
    mapped = []
    for line in lines:
        f = line.split("\t")
        if f[0] == "p02" and f[1] == "77":
            f[1:9] = ["73", "m1", "2001", "60", "100M", "*", "0", "0"]
            line = "\t".join(f)
        mapped.append(line)
    (OUT / "ubam_mapped.sam").write_text(header + "\n".join(mapped) + "\n")


def main():
    OUT.mkdir(exist_ok=True)
    b = Builder()
    write_reference(b)
    lines, reads = ubam_lines(b)
    order = {name: i for i, name in enumerate(sorted(reads))}
    lines.sort(key=lambda line: order[line.split("\t", 1)[0]])
    header = ("@HD\tVN:1.6\tSO:queryname\n" + "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in CONTIGS)
              + RG + "@PG\tID:ubam\tPN:make_merge_alignment_fixtures\n")
    with tempfile.TemporaryDirectory() as t:
        sam = Path(t) / "ubam.sam"
        sam.write_text(header + "\n".join(lines) + "\n")
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(OUT / "ubam.bam"), str(sam)],
                       check=True)
    ubam_variants(header, lines)
    aligned_bams(reads)
    hand_files(b, reads)


if __name__ == "__main__":
    main()
