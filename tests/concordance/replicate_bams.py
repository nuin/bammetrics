"""Inputs of the independent replicate concordance tests (wave W25), under
`tests/corpus/out/replicates/`.

    python3 tests/concordance/replicate_bams.py

`build_all()` returns name to path:

* `foundation_bam`: the foundation corpus BAM with `MC` (`mate_cigar_bams`),
  an `RX` UMI of six bases on every record (`umi_aware_bams.template_umi`)
  and a `QX` of `IIIIII` (one template in 8 `######`), indexed;
* `foundation_vcf`: 400 het sites of the foundation corpus: the sites where
  `samtools mpileup` counts two or more non-reference letters (indel text
  letters included, as the probe VCF was made), every
  `step`-th one, the most frequent non-reference base as `ALT`, genotype
  `0/1`, every third site phased `1|0`, `GQ` 99, one sample `X`, the
  `##contig` lines of the corpus dictionary;
* `random_11`, `random_23`, `random_37`: seeded replicate sets on the
  fixture reference (`random_sets`), each BAM with its `.bai` and the VCF
  `random_<seed>.bam.vcf`.

The fixtures of `tests/data/replicates/` (`make_replicate_fixtures.py`) hold
the hand-built sets; this module builds the corpus-sized inputs.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mate_cigar_bams  # noqa: E402
import umi_aware_bams  # noqa: E402
from mate_cigar_bams import CORPUS, cached, sha256  # noqa: E402

OUT = CORPUS / "replicates"
FOUNDATION = CORPUS / "foundation"
SITES = 400


def barcode_quality(name):
    d = hashlib.sha256(b"QX" + name.encode()).digest()
    return "######" if d[0] % 8 == 0 else "IIIIII"


def with_barcodes(source, target):
    with pysam.AlignmentFile(str(source), "rb") as reader, \
            pysam.AlignmentFile(str(target), "wb", header=reader.header) as writer:
        for record in reader:
            record.set_tag("RX", umi_aware_bams.template_umi(record.query_name), "Z")
            record.set_tag("QX", barcode_quality(record.query_name), "Z")
            writer.write(record)
    pysam.index(str(target))


def het_sites(reference, bam):
    """(contig, position, ref, alt) of the sites with two or more non-REF bases."""
    pileup = subprocess.run(
        ["samtools", "mpileup", "-f", str(reference), "-Q0", "-q0", "-B", "-a", str(bam)],
        check=True, capture_output=True, text=True).stdout
    sites = []
    for line in pileup.splitlines():
        fields = line.split("\t")
        if len(fields) < 5:
            continue
        text, i, bases = fields[4].upper(), 0, ""
        while i < len(text):
            if text[i] == "^":
                i += 2
                continue
            bases += text[i]
            i += 1
        counts = {b: bases.count(b) for b in "ACGT"}
        ref = fields[2].upper()
        counts[ref] = 0
        if ref in "ACGT" and sum(counts.values()) >= 2:
            alt = max("ACGT", key=lambda b: (counts[b], -"ACGT".index(b)))
            sites.append((fields[0], int(fields[1]), ref, alt))
    return sites


def write_vcf(target, sites, contigs):
    step = max(1, len(sites) // SITES)
    with open(target, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        for name, length in contigs:
            f.write(f"##contig=<ID={name},length={length}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n")
        for i, (contig, pos, ref, alt) in enumerate(sites[::step][:SITES]):
            gt = "1|0" if i % 3 == 1 else "0/1"
            f.write(f"{contig}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ\t{gt}:99\n")


def foundation_vcf(target):
    with pysam.FastaFile(str(FOUNDATION / "ref.fa")) as fasta:
        contigs = list(zip(fasta.references, fasta.lengths))
    sites = het_sites(FOUNDATION / "ref.fa", FOUNDATION / "corpus.bam")
    write_vcf(target, sites, contigs)


RANDOM_SEEDS = (11, 23, 37)
REPLICATES = HERE.parents[1] / "tests" / "data" / "replicates"


def random_sets(target, seed):
    """`target` (a BAM, indexed) and `target`.vcf: seeded replicate sets on
    the fixture reference, 11 het sites 80 bases apart (genotype `0/1` or
    `1|0`), each with 2 to 6 sets of 1 to 5 read pairs; each read carries
    the first allele, the second, or rarely a third base, a base quality of
    10 in one read of 12, a 6-base `RX` from the set's UMI with a base
    changed in one read of 4, a `QX` of `######` in one read of 10, and is
    second of pair in about one read of 3."""
    import random
    rng = random.Random(seed)
    with pysam.FastaFile(str(REPLICATES / "ref.fa")) as fasta:
        ref = fasta.fetch("chr1")
    length = len(ref)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": length}],
              "RG": [{"ID": "rg1", "SM": "S", "LB": "L1"}]}
    records, sites = [], []
    for site in range(100, 901, 80):
        ref_base = ref[site - 1].upper()
        alt_base = [b for b in "ACGT" if b != ref_base][rng.randrange(3)]
        third = [b for b in "ACGT" if b not in (ref_base, alt_base)][0]
        phased = rng.random() < 0.3
        first, second = (alt_base, ref_base) if phased else (ref_base, alt_base)
        sites.append((site, ref_base, alt_base, "1|0" if phased else "0/1"))
        for j in range(rng.randint(2, 6)):
            start = site - 40 + 6 * j
            mate = min(site + 70, length - 60)
            umi = "".join(rng.choice("ACGT") for _ in range(6))
            for k in range(rng.choice([1, 2, 2, 2, 3, 3, 4, 5])):
                name = f"s{site}_{j}_{k}"
                second_of_pair = rng.random() < 0.3
                roll = rng.random()
                base = first if roll < 0.45 else second if roll < 0.95 else third
                seq = list(ref[start - 1:start + 49].upper())
                seq[site - start] = base
                quals = [30] * 50
                if rng.random() < 1 / 12:
                    quals[site - start] = 10
                rx = list(umi)
                if rng.random() < 0.25:
                    i = rng.randrange(6)
                    rx[i] = [b for b in "ACGT" if b != rx[i]][rng.randrange(3)]
                qx = "######" if rng.random() < 0.1 else "IIIIII"
                tlen = mate + 50 - start
                for forward in (True, False):
                    a = pysam.AlignedSegment()
                    a.query_name = name
                    is_first = (not second_of_pair) == forward
                    a.flag = 1 | 2 | (32 if forward else 16) | (64 if is_first else 128)
                    a.reference_id = 0
                    a.reference_start = (start if forward else mate) - 1
                    a.mapping_quality = 60
                    a.cigarstring = "50M"
                    a.next_reference_id = 0
                    a.next_reference_start = (mate if forward else start) - 1
                    a.template_length = tlen if forward else -tlen
                    a.query_sequence = "".join(seq) if forward else ref[mate - 1:mate + 49].upper()
                    a.query_qualities = quals if forward else [30] * 50
                    a.set_tags([("MC", "50M"), ("RG", "rg1"), ("RX", "".join(rx)), ("QX", qx)])
                    records.append(a)
    records.sort(key=lambda r: (r.reference_start, r.query_name, r.flag))
    with pysam.AlignmentFile(str(target), "wb", header=header) as f:
        for r in records:
            f.write(r)
    pysam.index(str(target))
    with open(str(target) + ".vcf", "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##contig=<ID=chr1,length={length}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
        for site, ref_base, alt_base, gt in sites:
            f.write(f"chr1\t{site}\t.\t{ref_base}\t{alt_base}\t50\tPASS\t.\tGT:GQ\t{gt}:99\n")


def build_all():
    built = {}
    bams = mate_cigar_bams.corpus_inputs()
    if "foundation" in bams:
        key = {"source": sha256(bams["foundation"]), "script": sha256(Path(__file__)),
               "umi": sha256(HERE / "umi_aware_bams.py")}
        built["foundation_bam"] = cached(
            OUT / "foundation.bam", key, lambda target: with_barcodes(bams["foundation"], target))
    if (FOUNDATION / "corpus.bam").exists():
        key = {"source": sha256(FOUNDATION / "corpus.bam"), "script": sha256(Path(__file__))}
        built["foundation_vcf"] = cached(OUT / "foundation.vcf", key, foundation_vcf)
    for seed in RANDOM_SEEDS:
        key = {"seed": seed, "script": sha256(Path(__file__)),
               "reference": sha256(REPLICATES / "ref.fa")}
        built[f"random_{seed}"] = cached(OUT / f"random_{seed}.bam", key,
                                         lambda target, seed=seed: random_sets(target, seed))
    return built


if __name__ == "__main__":
    for key, path in build_all().items():
        print(key, path)
