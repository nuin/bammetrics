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
  `##contig` lines of the corpus dictionary.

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
    return built


if __name__ == "__main__":
    for key, path in build_all().items():
        print(key, path)
