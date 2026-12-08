"""Write the CollectIndependentReplicateMetrics fixtures (wave W25).

Usage: make_replicate_fixtures.py [OUTDIR]   (default tests/data/replicates)

Everything sits on `chr1` of 1,000 bases (`ref.fa`, seed 7, with `.fai` and a
`.dict` without `UR`). The hand-built replicate sets are the shapes the
Picard 3.5.0 probes of wave W25 ran on, byte for byte once decoded:

* `sets.bam` (+ `.bai`, `sets_noindex.bam`, `sets.cram` + `.crai`): 36
  templates in nine groups of replicates around four het sites A (200),
  B (500), C (650) and D (800): two copies with equal and unequal UMIs,
  a set of 3 and a set of 5, a barcode with a low `QX`, a third allele, a
  set that never meets a site, a low base quality over a site;
* `order.bam` (+ `.bai`) and `order.vcf`: sets whose duplicate order differs
  from coordinate order (a clipped reverse read starting before the site, a
  site at a read end, two libraries);
* variants of `sets.bam` with one defect each (`rxlen`, `nomc`, `qxint`,
  `noqual`, `nbase`, `norx`, `third_last`, `dictlen`), each with a `.bai`;
* VCFs: `sets.vcf` (eight sites: a hom-var, GQ 89 and 90, a filtered site,
  an indel), `ab.vcf` (sites A and B), `nod.vcf` (no site D), `empty.vcf`,
  `nogq.vcf` (GQ `.`), `two.vcf` (samples S and T), `nocontig.vcf` (no
  `##contig` line).
"""
import hashlib
import random
import subprocess
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
RL = 50
L = 1000


def other(b, k=1):
    return [x for x in "ACGT" if x != b][k - 1]


def make_reference(out):
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(L))
    with open(out / "ref.fa", "w") as f:
        f.write(">chr1\n")
        for i in range(0, L, 60):
            f.write(ref[i:i + 60] + "\n")
    pysam.faidx(str(out / "ref.fa"))
    md5 = hashlib.md5(ref.encode()).hexdigest()
    with open(out / "ref.dict", "w") as f:
        f.write("@HD\tVN:1.6\tSO:unsorted\n")
        f.write(f"@SQ\tSN:chr1\tLN:{L}\tM5:{md5}\n")
    return ref


def sets_bam(out, ref):
    sites = {"A": 200, "B": 500, "C": 650, "D": 800}
    refb = {k: ref[p - 1] for k, p in sites.items()}
    alt = {k: other(refb[k], 1) for k in sites}
    third = {k: other(refb[k], 2) for k in sites}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": L}],
              "RG": [{"ID": "rg1", "SM": "S", "LB": "L1"}]}
    recs = []

    def pair(name, start, mate, site, allele, rx, qx="IIII", second=False, bq_low=False):
        """A forward read at start (first of pair unless second) and its reverse mate."""
        seq = list(ref[start - 1:start - 1 + RL])
        if site is not None:
            p = sites[site]
            if start <= p < start + RL:
                seq[p - start] = {"ref": refb[site], "alt": alt[site], "third": third[site]}[allele]
        quals = [30] * RL
        if bq_low:
            quals[sites[site] - start] = 17
        tlen = mate + RL - start
        a = pysam.AlignedSegment()
        a.query_name = name
        a.flag = 1 | 2 | 32 | (128 if second else 64)
        a.reference_id = 0
        a.reference_start = start - 1
        a.mapping_quality = 60
        a.cigarstring = f"{RL}M"
        a.next_reference_id = 0
        a.next_reference_start = mate - 1
        a.template_length = tlen
        a.query_sequence = "".join(seq)
        a.query_qualities = quals
        a.set_tags([("MC", f"{RL}M"), ("RG", "rg1"), ("RX", rx), ("QX", qx)])
        b = pysam.AlignedSegment()
        b.query_name = name
        b.flag = 1 | 2 | 16 | (64 if second else 128)
        b.reference_id = 0
        b.reference_start = mate - 1
        b.mapping_quality = 60
        b.cigarstring = f"{RL}M"
        b.next_reference_id = 0
        b.next_reference_start = start - 1
        b.template_length = -tlen
        b.query_sequence = ref[mate - 1:mate - 1 + RL]
        b.query_qualities = [30] * RL
        b.set_tags([("MC", f"{RL}M"), ("RG", "rg1"), ("RX", rx), ("QX", "IIII")])
        recs.extend([a, b])

    m = {"A": 300, "B": 560, "C": 860, "D": 900}
    # locus A
    pair("a1_t1", 170, m["A"], "A", "ref", "AAAA")
    pair("a1_t2", 170, m["A"], "A", "ref", "AAAA")
    pair("a2_t1", 171, m["A"], "A", "ref", "AAAA")
    pair("a2_t2", 171, m["A"], "A", "alt", "AAAT")
    pair("a3_t1", 172, m["A"], "A", "alt", "CCCC")
    pair("a3_t2", 172, m["A"], "A", "alt", "CCGG", second=True)
    pair("a4_t1", 173, m["A"], "A", "ref", "AAAA", qx="####")
    pair("a4_t2", 173, m["A"], "A", "ref", "AAAA")
    for i in range(3):
        pair(f"a5_t{i+1}", 174, m["A"], "A", "alt", "GGGG")
    for i, al in enumerate(["ref", "ref", "alt"]):
        pair(f"a6_t{i+1}", 175, m["A"], "A", al, "TTTT")
    pair("a7_t1", 176, m["A"], "A", "ref", "ACGT")
    for i in range(4):
        pair(f"a8_t{i+1}", 177, m["A"], "A", "ref", "ACGT")
    pair("a9_t1", 178, m["A"], "A", "ref", "AAAA", bq_low=True)
    pair("a9_t2", 178, m["A"], "A", "alt", "AAAA")
    # locus B: a third allele, then a set that the walk gives to C
    pair("b1_t1", 470, m["B"], "B", "ref", "AAAA")
    pair("b1_t2", 470, m["B"], "B", "third", "AAAA")
    pair("b2_t1", 471, m["B"], "B", "ref", "AAAA")
    pair("b2_t2", 471, m["B"], "B", "ref", "AAAA")
    # locus C: reference only, dropped for lack of evidence
    pair("c1_t1", 630, m["C"], "C", "ref", "AAAA")
    pair("c1_t2", 630, m["C"], "C", "ref", "AAAA")
    # a set over the excluded sites only
    pair("x1_t1", 700, 960 - RL, None, None, "AAAA")
    pair("x1_t2", 700, 960 - RL, None, None, "AAAA")
    # locus D, the last site, GQ exactly 90
    pair("d1_t1", 780, m["D"] + 10, "D", "ref", "GGGG")
    pair("d1_t2", 780, m["D"] + 10, "D", "alt", "GGGG")

    recs.sort(key=lambda r: (r.reference_start, r.query_name, r.flag))
    path = out / "sets.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as f:
        for r in recs:
            f.write(r)
    pysam.index(str(path))
    return refb, alt


def order_bam(out, ref):
    sites = {"A": 200, "E": 260, "B": 500}
    refb = {k: ref[p - 1] for k, p in sites.items()}
    alt = {k: other(refb[k], 1) for k in sites}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}],
              "RG": [{"ID": "rg1", "SM": "S", "LB": "L1"}, {"ID": "rg2", "SM": "S", "LB": "L2"}]}
    recs = []

    def seg(name, flag, start, cigar, seq, mstart, rg, mc="50M"):
        a = pysam.AlignedSegment()
        a.query_name = name
        a.flag = flag
        a.reference_id = 0
        a.reference_start = start - 1
        a.mapping_quality = 60
        a.cigarstring = cigar
        a.next_reference_id = 0
        a.next_reference_start = mstart - 1
        a.template_length = 0
        a.query_sequence = seq
        a.query_qualities = [30] * len(seq)
        a.set_tags([("MC", mc), ("RG", rg), ("RX", "AAAA"), ("QX", "IIII")])
        recs.append(a)

    def fwd(name, start, site, allele, rg, mate=600):
        s = list(ref[start - 1:start + 49])
        p = sites[site]
        s[p - start] = refb[site] if allele == "ref" else alt[site]
        seg(name, 1 | 2 | 32 | 64, start, "50M", "".join(s), mate, rg)
        seg(name, 1 | 2 | 16 | 128, mate, "50M", ref[mate - 1:mate + 49], start, rg)

    def rev_clipped(name, start, site, allele, rg, mate=100):
        s = list(ref[start - 1:start + 49])
        p = sites[site]
        s[p - start] = refb[site] if allele == "ref" else alt[site]
        seq = "".join(s) + "A" * 70
        seg(name, 1 | 2 | 16 | 128, start, "50M70S", seq, mate, rg)
        seg(name, 1 | 2 | 32 | 64, mate, "50M", ref[mate - 1:mate + 49], start, rg, mc="50M70S")

    fwd("la_1", 170, "A", "ref", "rg1")
    fwd("la_2", 170, "A", "alt", "rg1")
    rev_clipped("lr_1", 151, "A", "ref", "rg1")
    rev_clipped("lr_2", 151, "A", "alt", "rg1")
    fwd("le_1", 250, "E", "ref", "rg1")
    fwd("le_2", 250, "E", "alt", "rg1")
    fwd("ma_1", 175, "A", "ref", "rg2")
    fwd("ma_2", 175, "A", "ref", "rg2")
    fwd("mb_1", 480, "B", "ref", "rg2")
    fwd("mb_2", 480, "B", "alt", "rg2")
    recs.sort(key=lambda r: (r.reference_start, r.query_name, r.flag))
    path = out / "order.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as f:
        for r in recs:
            f.write(r)
    pysam.index(str(path))
    return sites, refb, alt


VCF_HEAD = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
VCF_FORMAT = ('##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
              '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n')


def vcfs(out, ref, refb, alt, order):
    sites, order_ref, order_alt = order

    def row(pos, r, a, gt, gq, filt="PASS", extra=""):
        return f"chr1\t{pos}\t.\t{r}\t{a}\t50\t{filt}\t.\tGT:GQ\t{gt}:{gq}{extra}\n"

    rows = [(200, refb["A"], alt["A"], "0/1", 99, "PASS"),
            (500, refb["B"], alt["B"], "0/1", 99, "PASS"),
            (650, refb["C"], alt["C"], "0/1", 99, "PASS"),
            (720, ref[719], other(ref[719]), "1/1", 99, "PASS"),
            (730, ref[729], other(ref[729]), "0/1", 89, "PASS"),
            (740, ref[739], other(ref[739]), "0/1", 99, "q10"),
            (745, ref[744], ref[744] + "A", "0/1", 99, "PASS"),
            (800, refb["D"], alt["D"], "0/1", 90, "PASS")]

    def write(name, head, columns, chosen, gq=None, second=None):
        with open(out / name, "w") as f:
            f.write(head)
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + columns + "\n")
            for pos, r, a, gt, q, filt in chosen:
                f.write(row(pos, r, a, gt, gq if gq and pos != 730 else q, filt,
                            second or ""))

    head = (VCF_HEAD + '##FILTER=<ID=q10,Description="low">\n' + VCF_FORMAT)
    write("sets.vcf", head, "S", rows)
    write("ab.vcf", head, "S", rows[:2])
    write("nod.vcf", head, "S", rows[:-1])
    write("empty.vcf", head, "S", [])
    write("nogq.vcf", head, "S", rows, gq=".")
    write("two.vcf", head, "S\tT", rows, second="\t0/1:99")
    write("nocontig.vcf", head.replace("##contig=<ID=chr1,length=1000>\n", ""), "S", rows)
    with open(out / "order.vcf", "w") as f:
        f.write(VCF_HEAD + VCF_FORMAT)
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
        for k in ("A", "E", "B"):
            f.write(f"chr1\t{sites[k]}\t.\t{order_ref[k]}\t{order_alt[k]}\t50\tPASS\t.\tGT:GQ\t0/1:99\n")


def variants(out):
    src = out / "sets.bam"

    def rewrite(name, edit, index=True, header=None):
        with pysam.AlignmentFile(str(src)) as f:
            h = header or f.header.to_dict()
            with pysam.AlignmentFile(str(out / f"{name}.bam"), "wb", header=h) as o:
                for r in f:
                    r2 = edit(r)
                    if r2 is not None:
                        o.write(r2)
        if index:
            pysam.index(str(out / f"{name}.bam"))

    def same(r):
        return r

    rewrite("sets_noindex", same, index=False)

    def rxlen(r):
        if r.query_name == "a1_t2":
            r.set_tag("RX", "AAAAA")
        return r

    def nomc(r):
        r.set_tag("MC", None)
        return r

    def qxint(r):
        if r.query_name == "a1_t2":
            r.set_tag("QX", 5, "i")
        return r

    def noqual(r):
        if r.query_name == "a1_t1" and r.flag & 64:
            r.query_qualities = None
        return r

    def nbase(r):
        if r.query_name == "a7_t1" and r.flag & 64:
            s = list(r.query_sequence)
            q = r.query_qualities
            s[200 - 176] = "N"
            r.query_sequence = "".join(s)
            r.query_qualities = q
        return r

    def norx(r):
        r.set_tag("RX", None)
        r.set_tag("QX", None)
        return r

    def third_last(r):
        if r.query_name == "d1_t2" and r.flag & 64:
            s = list(r.query_sequence)
            q = r.query_qualities
            s[800 - 780] = "C"
            r.query_sequence = "".join(s)
            r.query_qualities = q
        return r

    for name, edit in (("rxlen", rxlen), ("nomc", nomc), ("qxint", qxint), ("noqual", noqual),
                       ("nbase", nbase), ("norx", norx), ("third_last", third_last)):
        rewrite(name, edit)
    h = pysam.AlignmentFile(str(src)).header.to_dict()
    h["SQ"] = [{"SN": "chr1", "LN": 1001}]
    rewrite("dictlen", same, header=h)


def cram(out):
    subprocess.run(["samtools", "view", "-C", "--no-PG", "-T", "ref.fa", "-o", "sets.cram",
                    "sets.bam"], cwd=out, check=True)
    # samtools writes the reference's absolute path as @SQ UR; drop it so the file does not
    # depend on the directory that wrote it.
    text = subprocess.run(["samtools", "view", "-H", "--no-PG", "sets.cram"], cwd=out, check=True,
                          capture_output=True, text=True).stdout
    header = "".join("\t".join(f for f in line.split("\t") if not f.startswith("UR:")) + "\n"
                     for line in text.splitlines())
    (out / "sets_header.sam").write_text(header)
    subprocess.run(["samtools", "reheader", "--no-PG", "-i", "sets_header.sam", "sets.cram"],
                   cwd=out, check=True)
    (out / "sets_header.sam").unlink()
    subprocess.run(["samtools", "index", "sets.cram"], cwd=out, check=True)


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "replicates"
    out.mkdir(parents=True, exist_ok=True)
    ref = make_reference(out)
    refb, alt = sets_bam(out, ref)
    order = order_bam(out, ref)
    vcfs(out, ref, refb, alt, order)
    variants(out)
    cram(out)


if __name__ == "__main__":
    main()
