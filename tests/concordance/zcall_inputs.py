"""Inputs of the MergePedIntoVcf concordance (wave W18, test_merge_ped_into_vcf.py).

- `build_good(out)`: `good.vcf` and `good.vcf.gz` (an arrays VCF of array_vcfs.py with its
  haploid records dropped, `*` on the reference ALLELE_A, AC, AF and AN declared), the
  `good.ped`, `good.map` and `good.thresholds` of its markers: every PED pair, thresholds
  for half the markers, NA in both for two, a marker whose ID is `.` with its threshold row.
  `clean.vcf` is the same without the zcall header lines and the GTA and GTZ columns.
- `tiny(out, name, records, ...)`: a hand-written one-sample VCF with `*` alleles.
- the parser inputs of PED, MAP and thresholds files, as bytes.
"""
import random
from pathlib import Path

import array_vcfs

CONTIGS = [("1", 40000), ("2", 30000), ("X", 30000)]
COMPLETE_INFO = [
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">',
]
TINY_HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=c1,length=5000>\n##contig=<ID=c2,length=3000>\n"
    '##FILTER=<ID=DUPE,Description="Duplicate assays at position">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=IGC,Number=1,Type=Float,Description="Illumina GenCall Confidence Score">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">\n'
    '##INFO=<ID=ALLELE_A,Number=1,Type=String,Description="A allele">\n'
    '##INFO=<ID=ALLELE_B,Number=1,Type=String,Description="B allele">\n'
    "{extra}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
)


def tiny(out, name, records, extra="", samples="S", header=TINY_HEADER):
    """`out/name.vcf`: `records` are tab-joined lines of the c1 and c2 contigs."""
    path = Path(out) / f"{name}.vcf"
    path.write_text(header.format(extra=extra, samples=samples)
                    + "".join(r + "\n" for r in records))
    return path


def rec(pos, snp="rs1", ref="C", alt="A", info="ALLELE_A=C*;ALLELE_B=A", fmt="GT:IGC",
        sample="0/1:0.9", contig="c1", flt="PASS", qual="."):
    return "\t".join([contig, str(pos), snp, ref, alt, qual, flt, info, fmt, sample])


def tiny_files(out, name, ped, map_="1 rs1 0 10\n", thresholds="rs1\t0.5\t0.25\n"):
    """`out/name.ped`, `.map` and `.thresholds` (text or bytes)."""
    paths = []
    for suffix, content in ((".ped", ped), (".map", map_), (".thresholds", thresholds)):
        path = Path(out) / f"{name}{suffix}"
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
        paths.append(path)
    return paths


def good_records(seed):
    """arrays records with the zCall-ready INFO: no haploid genotype, `*` on the reference
    ALLELE_A, ALLELE_B the first alternate (the reference with `*` when there is none)."""
    out = []
    for line in array_vcfs.records(seed, samples=1, per_contig=30):
        fields = line.split("\t")
        if fields[0] not in {c for c, _ in CONTIGS}:
            continue
        gt = fields[9].split(":")[0]
        if len(gt.replace("|", "/").split("/")) < 2:
            continue
        ref, alts = fields[3], [] if fields[4] == "." else fields[4].split(",")
        b = alts[0] if alts else ref + "*"
        fields[7] = f"ALLELE_A={ref}*;ALLELE_B={b};BEADSET_ID={random.Random(seed).randint(1, 99)}"
        out.append(fields)
    return out


def good_side_files(records, seed):
    """PED, MAP and thresholds text for `records` (field lists): every pair of A, B and 0."""
    rng = random.Random(seed)
    ids = []
    for fields in records:
        if fields[2] not in ids:
            ids.append(fields[2])
    pairs = ["A B", "B B", "A A", "A 0", "0 0", "B A", "0 B", "B 0"]
    ped = "F S 0 0 0 0 " + " ".join(rng.choice(pairs) for _ in ids) + "\n"
    mapping = "".join(f"1 {name} 0 {i + 1}\n" for i, name in enumerate(ids))
    thresholds = ""
    for i, name in enumerate(ids):
        if i % 2 == 0:
            thresholds += f"{name}\t{rng.random():.3f}\t{rng.random():.3f}\n"
        elif i % 9 == 1:
            thresholds += f"{name}\tNA\tNA\n"
    return ped, mapping, thresholds


def build_good(out, seed=5):
    """Write good.* and clean.vcf into `out`; returns the VCF's directory."""
    out = Path(out)
    records = good_records(seed)
    # Three records without an ID, matched by the markers named `.`.
    for fields in records[3:6]:
        fields[2] = "."
    values = array_vcfs.default_values(seed)
    header = array_vcfs.header_lines(values, ["SAMPLE"], contigs=CONTIGS,
                                     controls=array_vcfs.control_lines(seed))
    at = next(i for i, line in enumerate(header) if line.startswith("##INFO"))
    header[at:at] = COMPLETE_INFO
    lines = header + ["\t".join(f) for f in records]
    array_vcfs.write(out / "good.vcf", lines)
    ped, mapping, thresholds = good_side_files(records, seed)
    thresholds += ".\t0.123\t0.456\n"
    (out / "good.ped").write_text(ped)
    (out / "good.map").write_text(mapping)
    (out / "good.thresholds").write_text(thresholds)
    # The clean variant: no zcall header lines, no GTA or GTZ.
    keep = [line for line in header
            if not line.startswith(("##zcall", "##FORMAT=<ID=GTA", "##FORMAT=<ID=GTZ"))]
    clean = []
    for fields in records:
        f = list(fields)
        f[8] = ":".join(f[8].split(":")[:-2])
        f[9] = ":".join(f[9].split(":")[:len(f[8].split(":"))])
        clean.append("\t".join(f))
    array_vcfs.write(out / "clean.vcf", keep + clean)
    return out


# Parser inputs as bytes: (name, bytes) per file kind.
PED_HEAD = b"F S 0 0 0 0 "
PEDS = {
    "tabs": b"F\tS\t0\t0\t0\t0\tA\tB\tB\tB\n",
    "crlf": PED_HEAD + b"A B B B\r\n",
    "no_final_newline": PED_HEAD + b"A B B B",
    "final_blank_line": PED_HEAD + b"A B B B\n\n",
    "double_space": b"F S 0 0 0 0  A B B B\n",
    "extra_alleles": PED_HEAD + b"A B B B A A A A\n",
    "short": PED_HEAD + b"A B B\n",
    "unicode_space": "F S 0 0 0 0 A B B B\n".encode(),
    "empty": b"",
    "two_lines": PED_HEAD + b"A B B B\nF T 0 0 0 0 A B B B\n",
    "leading_space": b" F S 0 0 0 0 A B B B\n",
    "wide_allele": PED_HEAD + b"AB B B B\n",
}
MAPS = {
    "crlf": b"1 rs1 0 10\r\n1 rs2 0 20\r\n",
    "blank_last": b"1 rs1 0 10\n1 rs2 0 20\n\n",
    "one_field": b"1 rs1 0 10\nrs2\n",
    "leading_space": b" rs1 0 10\n1 rs2 0 20\n",
    "repeated_name": b"1 rs1 0 10\n1 rs1 0 20\n",
    "empty": b"",
    "tabs": b"1\trs1\t0\t10\n1\trs2\t0\t20\n",
}
THRESHOLDS = {
    "crlf": b"rs1\t0.5\t0.25\r\nrs2\t0.1\t0.2\r\n",
    "cr": b"rs1\t0.5\t0.25\rrs2\t0.1\t0.2\r",
    "blank_line": b"rs1\t0.5\t0.25\n\nrs2\t0.1\t0.2\n",
    "two_fields": b"rs1\t0.5\n",
    "spaces": b"rs1 0.5 0.25\n",
    "one_na": b"rs1\tNA\t0.25\n",
    "both_na": b"rs1\tNA\tNA\nrs2\t0.1\t0.2\n",
    "empty_value": b"rs1\t\t0.6\nrs2\t0.1\t0.2\n",
    "not_utf8": b"rs1\t0.5\t\xff\n",
    "repeated_key": b"rs1\t0.5\t0.25\nrs1\t0.9\t0.8\n",
    "empty": b"",
    "words": b"rs1\tabc\t1\n",
    "extra_columns": b"rs1\t0.5\t0.25\tzzz\n",
}
