"""Inputs of CombineGenotypingArrayVcfs (wave W18): arrays VCFs of array_vcfs.py with one
site list, cut by sample, and hand-written VCFs for the merge checks.

cohort(out, prefix, seed, groups) writes one VCF per group of sample names, every file
holding the same sites (array_vcfs.records of one seed, its sample columns cut). The kept
header lines (arrayType, clusterFile, zcallThresholds, ...) are the seed's in every file;
the 37 sample-specific lines (sampleAlias, p95Red, the 23 controls, ...) differ per file,
so the output shows they are dropped. AC, AF and AN are declared, as htsjdk requires of a
key it writes.

hand(out) writes the small hand-written inputs named in HAND: genotype shapes, FT
filters, QUAL, FILTER and INFO cases, site mismatches, header merges.
"""
from pathlib import Path

from array_vcfs import CONTIGS, control_lines, default_values, header_lines, records, write

KEPT = {"arrayType", "extendedIlluminaManifestVersion", "clusterFile", "manifestFile",
        "extendedManifestFile", "autocallVersion", "zcallVersion", "zcallThresholds"}
COUNTS = [
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles">',
]


def with_counts(lines):
    """Declare AC, AF and AN after the last ##INFO line."""
    at = max(i for i, line in enumerate(lines) if line.startswith("##INFO="))
    return lines[:at + 1] + COUNTS + lines[at + 1:]


def well_values(seed, well):
    """The header values of chip well `well` of a cohort of `seed`: kept keys the seed's."""
    shared = dict(default_values(seed))
    return [(key, shared[key] if key in KEPT else value)
            for key, value in default_values(seed * 100 + well)]


def cut(lines, columns):
    """Record lines with only the sample columns at `columns` (indexes from 0)."""
    out = []
    for line in lines:
        fields = line.split("\t")
        out.append("\t".join(fields[:9] + [fields[9 + c] for c in columns]))
    return out


def cohort(out, prefix, seed, groups, per_contig=None, sites_only=()):
    """One VCF per group of sample names, `out/<prefix>_<i>.vcf` and `.vcf.gz`; a group
    index in `sites_only` gets no sample columns. Returns the .vcf paths."""
    names = [name for group in groups for name in group]
    lines = records(seed, samples=len(names), per_contig=per_contig)
    paths = []
    at = 0
    for i, group in enumerate(groups):
        columns = list(range(at, at + len(group)))
        at += len(group)
        if i in sites_only:
            body = ["\t".join(line.split("\t")[:8]) for line in lines]
            samples = []
        else:
            body = cut(lines, columns)
            samples = list(group)
        head = header_lines(well_values(seed, i), samples, controls=control_lines(seed * 100 + i))
        if i in sites_only:
            head[-1] = "\t".join(head[-1].split("\t")[:8])
        path = Path(out) / f"{prefix}_{i}.vcf"
        write(path, with_counts(head) + body)
        paths.append(path)
    return paths


HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=DUPE,Description="Duplicate assays at position">
##FILTER=<ID=TRIALLELIC,Description="Tri-allelic assay">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">
##FORMAT=<ID=IGC,Number=1,Type=Float,Description="Illumina GenCall Confidence Score">
##FORMAT=<ID=GTA,Number=1,Type=String,Description="Illumina Autocall Genotype">
##FORMAT=<ID=GTZ,Number=1,Type=String,Description="Illumina zCall Genotype">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=ALLELE_A,Number=1,Type=String,Description="A allele">
##INFO=<ID=SOURCE,Number=1,Type=String,Description="Probe source">
##INFO=<ID=refSNP,Number=1,Type=String,Description="dbSNP id">
##INFO=<ID=devX_AB,Number=1,Type=Float,Description="x">
##INFO=<ID=XK,Number=1,Type=String,Description="extra key">
{extra}##arrayType=GSA-24v3-0_A1
##sampleAlias={well}
##autocallDate={well}
##fileDate={well}
##Restore=Restore|Restoration|{well}|1
##contig=<ID=1,length=40000>
##contig=<ID=2,length=30000>
{contigs}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{columns}
"""


def text(samples, body, well="w", extra="", contigs="", version="4.2"):
    columns = "\tFORMAT\t" + "\t".join(samples) if samples else ""
    head = HEADER.format(extra=extra, well=well, contigs=contigs, columns=columns)
    head = head.replace("VCFv4.2", f"VCFv{version}")
    return head + "".join(line + "\n" for line in body)


# Genotype shapes and counts: AN 2 to 8, AC 0 to 3, haploid, three-allele sites, FT.
SHAPES_A = [
    "1\t100\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT:IGC:GTA:GTZ\t0/1:0.5:0/1:0/1",
    "1\t200\trs2\tG\tT,C\t30\tPASS\tALLELE_A=G\tGT:IGC\t1/2:0.25",
    "1\t300\trs3\tA\tG\t.\tDUPE\tALLELE_A=A;SOURCE=a\tGT:FT\t1/1:lowq",
    "1\t400\t.\tC\t.\t.\t.\t.\tGT\t0/0",
    "2\t10\trs5\tT\tA\t.\tPASS\tALLELE_A=T;AC=9;AF=0.9;AN=9\tGT:GQ:DP:AD:PL\t0|1:30:12:5,7:10,0,20",
    "2\t20\trs6\tC\tG\t.\tPASS\tALLELE_A=C\tGT:IGC:GTA\t./1:0.1:.",
    "2\t30\trs7\tAT\tA\t-10\t.\tALLELE_A=AT\tGT\t1",
]
SHAPES_B = [
    "1\t100\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT:IGC:GTA\t0/0:0.75:./.\t1/1:0.1:1/1",
    "1\t200\trs2\tG\tT,C\t.\tTRIALLELIC\tALLELE_A=G\tGT:IGC\t0/2:0.5\t2/2:0.5",
    "1\t300\trs3\tA\tG\t.\tPASS\tALLELE_A=A;SOURCE=b\tGT:FT\t0/1:PASS\t1/1:.",
    "1\t400\t.\tC\t.\t.\t.\t.\tGT\t0/0\t./.",
    "2\t10\trs5\tT\tA\t.\tPASS\tALLELE_A=T\tGT:GQ:DP:AD:PL\t1|0:99:3:1,2:0,3,30\t./.:.:.:.:.",
    "2\t20\trs6\tC\tG\t20\tPASS\tALLELE_A=C\tGT:IGC:GTA\t0/0:0.2:0/0\t1/1:0.3:.",
    "2\t30\trs7\tAT\tA\t40\tPASS\tALLELE_A=AT\tGT\t0\t.",
]


def frequencies():
    """Sites whose AN is 200 or 2000 over one input of 100 or 1000 samples: AF prints as
    %.3e under 0.01."""
    out = {}
    for n in (100, 1000):
        names = [f"F{i:04d}" for i in range(n)]
        body = []
        for pos, alts in ((10, 0), (20, 1), (30, 2), (40, n * 2)):
            calls = ["1/1"] * (alts // 2) + (["0/1"] if alts % 2 else [])
            calls += ["0/0"] * (n - len(calls))
            body.append(f"1\t{pos}\t.\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join(calls))
        out[f"freq{n}"] = text(names, body, well=f"f{n}")
    return out


def mismatch(line):
    """The second input of a merge check: SHAPES_A's first two records with `line` as the
    first."""
    return text(["M1"], [line, SHAPES_A[1].replace("1/2:0.25", "0/1:0.2")], well="m")


HAND = {
    "shapes_a": text(["A1"], SHAPES_A, well="a"),
    "pair_a": text(["P1"], SHAPES_A[:2], well="p"),
    "shapes_b": text(["S2", "S1"], SHAPES_B, well="b"),
    "names_b1": text(["B1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="b1"),
    "names_a1": text(["A1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t1/1"], well="a1"),
    "names_other": text(["O1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t1/1"], well="o1")
    .replace("GSA-24v3-0_A1", "PsychChip_v1-1_15073391_A1"),
    "names_case": text(["s1", "S1", "é"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t1/1\t0/0\t0/1"],
                       well="c"),
    "sites_a": text([], ["1\t100\trs1\tA\tC\t.\t.\tAC=3;AF=0.3;AN=10",
                         "1\t200\trs2\tG\tT,C\t.\t.\tAC=1,2"], well="s"),
    "sites_b": text([], ["1\t100\trs1\tA\tC\t.\tPASS\tAC=1",
                         "1\t200\trs2\tG\tT,C\t.\t.\t."], well="t"),
    "sites_sampled": text(["Z1"], ["1\t100\trs1\tA\tC\t.\t.\t.\tGT\t0/1",
                                   "1\t200\trs2\tG\tT,C\t.\t.\t.\tGT\t2/2"], well="z"),
    # Merge checks against shapes_a's first record.
    "loci": mismatch("1\t101\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT\t0/1"),
    "contig": mismatch("2\t100\trs1\tA\tC\t.\tPASS\tALLELE_A=A\tGT\t0/1"),
    "id": mismatch("1\t100\trsX\tA\tC\t.\tPASS\tALLELE_A=A\tGT\t0/1"),
    "ref": mismatch("1\t100\trs1\tG\tC\t.\tPASS\tALLELE_A=A\tGT\t0/1"),
    "alt_count": mismatch("1\t100\trs1\tA\tC,T\t.\tPASS\tALLELE_A=A\tGT\t0/1"),
    "alt_value": mismatch("1\t100\trs1\tA\tT\t.\tPASS\tALLELE_A=A\tGT\t0/1"),
    "info_value": mismatch("1\t100\trs1\tA\tC\t.\tPASS\tALLELE_A=C\tGT\t0/1"),
    "info_extra": mismatch("1\t100\trs1\tA\tC\t.\tPASS\tALLELE_A=A;XK=1\tGT\t0/1"),
    "info_fewer": mismatch("1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"),
    "skipped_keys": mismatch("1\t100\trs1\tA\tC\t.\tPASS\tALLELE_A=A;SOURCE=z;refSNP=r;"
                             "devX_AB=0.5;AC=5;AF=0.1;AN=3\tGT\t0/1"),
    "depth": text(["D1"], ["1\t100\trs1\tA\tC\t.\tPASS\tDP=5\tGT\t0/1"], well="d"),
    "depth_zero": text(["D2"], ["1\t100\trs1\tA\tC\t.\tPASS\tDP=0\tGT\t0/1"], well="d2"),
    "depth_zero_b": text(["D3"], ["1\t100\trs1\tA\tC\t.\tPASS\tDP=0\tGT\t0/1"], well="d3"),
    "depth_dot": text(["D4"], ["1\t100\trs1\tA\tC\t.\tPASS\tDP=.\tGT\t0/1"], well="d4"),
    "undeclared_filter": mismatch("1\t100\trs1\tA\tC\t.\tNOPE\tALLELE_A=A\tGT\t0/1"),
    "short": text(["Q1"], [SHAPES_A[0].replace("0/1:0.5:0/1:0/1", "1/1:0.5:1/1:1/1")], well="q"),
    "empty": text(["E1"], [], well="e"),
    "empty_b": text(["E2"], [], well="e2"),
    # Header merges.
    "number_a": text(["N1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="n",
                     extra='##INFO=<ID=NB,Number=A,Type=Integer,Description="n">\n'),
    "number_1": text(["N2"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="n2",
                     extra='##INFO=<ID=NB,Number=1,Type=Integer,Description="n">\n'),
    "type_float": text(["T1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="t1",
                       extra='##INFO=<ID=NB,Number=1,Type=Float,Description="f">\n'),
    "type_string": text(["T2"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="t2",
                        extra='##INFO=<ID=NB,Number=1,Type=String,Description="s">\n'),
    "format_float": text(["T3"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="t3",
                         extra='##FORMAT=<ID=FB,Number=1,Type=Float,Description="f">\n'),
    "format_string": text(["T4"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="t4",
                          extra='##FORMAT=<ID=FB,Number=1,Type=String,Description="s">\n'),
    "filter_text": text(["F1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="f1")
    .replace("Duplicate assays at position", "other words"),
    "extra_contig": text(["C1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="c1",
                         contigs="##contig=<ID=3,length=500>\n"),
    "source_twice": text(["R1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="r1",
                         extra="##source=zeta\n##source=alpha\n"),
    "v43": text(["V1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="v", version="4.3"),
    "nocontigs": text(["K1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="k")
    .replace("##contig=<ID=1,length=40000>\n##contig=<ID=2,length=30000>\n", ""),
    "nocounts": text(["U1"], ["1\t100\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1"], well="u")
    .replace('##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n', ""),
    **frequencies(),
}


def hand(out):
    """Every HAND input as `.vcf` and `.vcf.gz` (with .tbi) under `out`."""
    out = Path(out)
    paths = {}
    for name, body in HAND.items():
        paths[name] = write(out / f"{name}.vcf", body.rstrip("\n").split("\n"))
    return paths


def build(out):
    """Every input under `out`. Returns {name: path of the .vcf}."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    files = {}
    for prefix, seed, groups, sites_only in [
        ("two", 3, [["A1"], ["A2"]], ()),
        ("three", 4, [["P1"], ["P2"], ["P3"]], ()),
        ("five", 5, [[f"Q{i}"] for i in range(1, 6)], ()),
        ("multi", 6, [["M2", "M1"], ["N3", "N1", "N2"]], ()),
        ("mixed", 7, [["G1"], [], ["G2"]], (1,)),
        ("order", 8, [["B1"], ["A1"]], ()),
    ]:
        for i, path in enumerate(cohort(out, prefix, seed, groups, sites_only=sites_only)):
            files[f"{prefix}_{i}"] = path
    hand(out)
    for name in HAND:
        files[name] = out / f"{name}.vcf"
    return files


CONTIG_NAMES = [name for name, _ in CONTIGS]
