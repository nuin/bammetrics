"""VCF inputs of test_liftover_vcf.py (LiftoverVcf, wave W19), on the references and
chains of liftover_inputs.py.

Each record is built from the target bases, so its lift is known:

  s1:p    p 1..1000 -> t1:p, 1011..2000 -> t1:p-10, 2001..2500 and 2506..3000 -> t1:p-5 (+)
  s1:p    p 3001..4400 and 4501..6000 -> t2:6001-p (-)
  s2:p    p 1..2000 -> t1:p+3000 (+), 501..600 also on chain 5 (two hits: NoTarget)
  s2:p    p 2001..2400 -> t3:2801-p, 3601..4000 -> t3:4001-p (-)
  s3:p    p 1..100 -> t3:p (+); chain_missing.txt: p 301..600 -> t9

- calls.vcf: samples S1 S2 S3 (sorted), every case of spec-LiftoverVcf section 11
  (positive and negative strand SNPs, MNPs and indels, left shifts on the target,
  symbolic records, `*` alleles, swapped REF and ALT with AF, AD and PL, filters,
  records lost to a gap, a straddle or two chains).
- unsorted.vcf: the same records under samples S3 S1 S2 (htsjdk decodes each genotype).
- nosamples.vcf, empty.vcf (header only), v43.vcf, missing.vcf (a record on s3 past 300,
  which chain_missing.txt lifts to t9), zero_block.vcf (a record over chain 7's empty block),
  notarget_filter.vcf (an input `##FILTER=<ID=NoTarget>` of other text), allele_change.vcf,
  bad_af.vcf (an AF that is no number on a swapped SNP), iupac.vcf (left alignment that meets
  an R in tgt_iupac.fa).
- ties.vcf: 20,000 records at one source position after 100 others, for the sort's runs.
- tgt_rep.fa (+ .fai, .dict): tgt.fa with a 24-base ACG repeat planted on t2 at 1001, so a
  negative-strand deletion shifts 21 bases left; tgt_nodict.fa without its .dict;
  tgt_nofai.fa without its .fai.
"""
import gzip
import random
import shutil
import subprocess
from pathlib import Path

import liftover_inputs as L

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
REPEAT_AT = 1001  # t2, 1-based, in tgt_rep.fa
REPEAT = "ACG" * 8


def revcomp(text):
    return text.translate(COMPLEMENT)[::-1]


def targets(repeat=False):
    tgt = dict(L.reference_texts()["tgt"])
    if repeat:
        t2 = tgt["t2"]
        at = REPEAT_AT - 1
        tgt["t2"] = t2[:at] + REPEAT + t2[at + len(REPEAT):]
    return tgt


def target_of(contig, p):
    """(target contig, position, negative) of source contig:p, None when unlifted."""
    if contig == "s1":
        if 1 <= p <= 1000:
            return "t1", p, False
        if 1011 <= p <= 2000:
            return "t1", p - 10, False
        if 2001 <= p <= 2500 or 2506 <= p <= 3000:
            return "t1", p - 5, False
        if 3001 <= p <= 4400 or 4501 <= p <= 6000:
            return "t2", 6001 - p, True
    if contig == "s2":
        if 1 <= p <= 2000:
            return "t1", p + 3000, False
        if 2001 <= p <= 2400:
            return "t3", 2801 - p, True
        if 3601 <= p <= 4000:
            return "t3", 4001 - p, True
    if contig == "s3" and 1 <= p <= 100:
        return "t3", p, False
    return None


HEADER = """##fileformat=VCFv4.{minor}
##contig=<ID=s1,length=6000>
##contig=<ID=s2,length=4000>
##contig=<ID=s3,length=600>
##reference=file:///source/src.fa
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=NON_REF,Description="Any other allele">
##FILTER=<ID=LowQual,Description="Low quality">
{extra}##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AF2,Number=A,Type=Float,Description="Another frequency">
##INFO=<ID=MAX_AF,Number=A,Type=Float,Description="Largest frequency">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=END,Number=1,Type=Integer,Description="End of the record">
##INFO=<ID=NOTE,Number=1,Type=String,Description="A note">
##INFO=<ID=SwappedAlleles,Number=0,Type=Flag,Description="Set before the lift">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"""

GT2 = ("GT:GQ:DP:AD:PL", ("0/1:120:10:5,5:30,0,40", "0|0:20:8:8,0:0,20,200", "./.:.:.:.:."))
GT3 = ("GT:GQ:DP:AD:PL", ("1/2:50:9:1,4,4:90,40,30,40,0,60", "0/1:30:6:3,3,0:10,0,20,30,40,50",
                          "0/0:99:7:7,0,0:0,10,20,30,40,50"))
GT_FT = ("GT:FT:GQ", ("0/1:PASS:15", "1/1:lowDP;lowGQ:200", "0/0:.:5"))
GT_HAPLOID = ("GT:AD:PL", ("1:1,9:90,0", "0:5,0,1:0,10,20", "1|0:4,4,1:1,2,3,4,5,6,7,8,9,10"))


def record(contig, pos, ident, ref, alt, qual="50", filt=".", info=".", gts=GT2):
    fields = [contig, str(pos), ident, ref, alt, qual, filt, info]
    if gts is not None:
        keys, values = gts
        fields += [keys, *values]
    return fields


def base(tgt, contig, p):
    return tgt[contig][p - 1]


def other(b):
    return {"A": "C", "C": "G", "G": "T", "T": "A", "N": "A"}[b.upper()]


def plus_snp(tgt, contig, p):
    t, q, _ = target_of(contig, p)
    return base(tgt, t, q).upper()


def minus_ref(tgt, contig, p, length):
    """The source REF of a record of `length` bases at contig:p on a minus chain, so its
    reverse complement is the target's bases."""
    t, q, neg = target_of(contig, p)
    assert neg
    start = q - length + 1
    return revcomp(tgt[t][start - 1:q]).upper()


def records(tgt):
    out = []
    add = out.append
    # Positive strand, chain 1 (s1 -> t1).
    b = plus_snp(tgt, "s1", 50)
    add(record("s1", 50, "snp_dot", b, other(b), filt=".", info="AF=0.5;DP=10"))
    add(record("s1", 50, "snp_tie", b, other(other(b)), filt="PASS", info="DP=11"))
    b = plus_snp(tgt, "s1", 60)
    add(record("s1", 60, "snp_lowqual", b, other(b), qual="12.345", filt="LowQual", info="DP=3"))
    b = plus_snp(tgt, "s1", 70)
    add(record("s1", 70, "snp_mismatch", other(b), other(other(b)), info="AF=0.2"))
    b = plus_snp(tgt, "s1", 150)  # lower-case target run
    add(record("s1", 150, "snp_lower", b, other(b), qual=".", info="END=150;NOTE=lower"))
    add(record("s1", 160, "mnp", tgt["t1"][159:162].upper(), revcomp(tgt["t1"][159:162].upper()),
               info="AF=0.1"))
    add(record("s1", 300, "del", tgt["t1"][299:303].upper(), tgt["t1"][299].upper(), info="DP=7"))
    add(record("s1", 310, "ins", tgt["t1"][309].upper(), tgt["t1"][309].upper() + "TTG",
               gts=GT_FT))
    add(record("s1", 320, "del_mismatch", "AC" + tgt["t1"][321].upper(), "A"))
    add(record("s1", 400, "sym_del", plus_snp(tgt, "s1", 400), "<DEL>", info="END=410"))
    add(record("s1", 420, "nonref_1", plus_snp(tgt, "s1", 420), "<NON_REF>", info="END=420"))
    add(record("s1", 430, "nonref_5", plus_snp(tgt, "s1", 430), "<NON_REF>", info="END=434"))
    add(record("s1", 440, "span", plus_snp(tgt, "s1", 440), other(plus_snp(tgt, "s1", 440)) + ",*",
               gts=GT3))
    add(record("s1", 450, "multi_snp_swapless", other(plus_snp(tgt, "s1", 450)),
               plus_snp(tgt, "s1", 450) + "," + other(other(plus_snp(tgt, "s1", 450))), gts=GT3))
    add(record("s1", 460, "haploid", plus_snp(tgt, "s1", 460), other(plus_snp(tgt, "s1", 460)),
               gts=GT_HAPLOID))
    # Swapped SNPs: REF is another base, ALT the target's.
    for i, af in enumerate(["0.3", "0.25", "0.995", ".", "1.5"]):
        p = 500 + i
        b = plus_snp(tgt, "s1", p)
        add(record("s1", p, f"swap_af{i}", other(b), b,
                   info=f"AF={af};AF2=0.4;MAX_AF=0.9;DP=12;SwappedAlleles"))
    b = plus_snp(tgt, "s1", 510)
    add(record("s1", 510, "swap_ad3", other(b), b, info="AF=0.1",
               gts=("GT:AD:PL:GQ", ("0/1:3,4,5:1,2,3,4,5,6,7,8,9,10", "1|0:6,7:10,0,20", "./.:.:.:."))))
    add(record("s1", 511, "swap_n", "N", plus_snp(tgt, "s1", 511), info="AF=0.6"))
    add(record("s1", 512, "swap_haploid", other(plus_snp(tgt, "s1", 512)), plus_snp(tgt, "s1", 512),
               info="AF=0.7", gts=GT_HAPLOID))
    # Lost: a source gap (NoTarget, or Straddles under LIFTOVER_MIN_MATCH=0.5), a target gap
    # (Straddles), a gap between chains.
    add(record("s1", 995, "source_gap", "A" * 21, "A", info="DP=1"))
    add(record("s1", 1995, "target_gap", "C" * 11, "C"))
    add(record("s1", 2003, "gap_both", "G" * 4, "G"))
    b = plus_snp(tgt, "s1", 1500)
    add(record("s1", 1500, "after_gap", b, other(b)))
    b = plus_snp(tgt, "s1", 3000)
    add(record("s1", 3000, "chain_end", b, other(b)))
    # Negative strand, chain 2 (s1 -> t2).
    for i, p in enumerate((3101, 3102, 3103, 3104)):
        ref = minus_ref(tgt, "s1", p, 1)
        add(record("s1", p, f"minus_snp{i}", ref, other(ref), info="AF=0.25;DP=4"))
    ref = minus_ref(tgt, "s1", 3110, 1)
    add(record("s1", 3110, "minus_mismatch", other(ref), other(other(ref))))
    ref = minus_ref(tgt, "s1", 3120, 1)
    add(record("s1", 3120, "minus_swap", other(ref), ref, info="AF=0.3;MAX_AF=0.3"))
    add(record("s1", 3130, "minus_mnp", minus_ref(tgt, "s1", 3131, 2), "TT"))
    add(record("s1", 5460, "minus_n", "N", "A", info="DP=2"))  # t2:541, in the N run
    ref = minus_ref(tgt, "s1", 3140, 1)
    add(record("s1", 3140, "minus_ft", ref, other(ref), gts=GT_FT))
    add(record("s1", 3150, "minus_nonref", minus_ref(tgt, "s1", 3150, 1), "<NON_REF>",
               info="END=3150"))
    ref = minus_ref(tgt, "s1", 3160, 1)
    add(record("s1", 3160, "minus_span", ref, other(ref) + ",*", gts=GT3))
    # Indels on chain 2: target runs. A target run of `n` equal bases ending at e: the
    # deletion of one base anchored at e+1 on the target shifts n-1 to the left.
    t2 = tgt["t2"]
    for e, name in ((702, "del_run5"), (793, "del_run4"), (1026, "del_run5b")):
        tref = t2[e - 1:e + 1].upper()  # run end, next base
        p = 6001 - (e + 1)
        add(record("s1", p, f"minus_{name}", revcomp(tref), revcomp(tref[1:]), info="AF=0.5"))
    for e, name in ((241, "ins_run4"), (1184, "ins_run5")):
        nxt = t2[e].upper()  # the base after the run, 1-based e+1
        p = 6001 - (e + 1)
        add(record("s1", p, f"minus_{name}", revcomp(nxt), revcomp(t2[e - 1].upper() + nxt),
                   gts=GT_FT))
    # A deletion of two bases at the start of the plain sequence, and a multi-allelic indel.
    e = 900
    tref = t2[e - 1:e + 2].upper()
    add(record("s1", 6001 - (e + 2), "minus_del2", revcomp(tref), revcomp(tref[2:])))
    tref = t2[1999:2001].upper()
    p = 6001 - 2001
    add(record("s1", p, "minus_multi_indel", revcomp(tref), revcomp(tref[1:]) + "," +
               revcomp("A" + tref), gts=GT3))
    add(record("s1", 3200, "minus_cannot", "ACGTAC", "A"))  # REF not the target's: CannotLiftOver
    # At the contig ends of t2 (source s1:6000 is t2:1, s1:3001 is t2:3000).
    tref = t2[0:2].upper()
    add(record("s1", 5999, "minus_t2_start", revcomp(tref), revcomp(tref[1:])))
    add(record("s1", 6000, "minus_t2_first", minus_ref(tgt, "s1", 6000, 1), "G"))
    tref = t2[2998:3000].upper()
    add(record("s1", 3001, "minus_t2_end", revcomp(tref), revcomp(tref[1:])))
    add(record("s1", 4450, "minus_gap", "A", "C"))
    # Chain 3 and the two-hit region.
    b = plus_snp(tgt, "s2", 100)
    add(record("s2", 100, "s2_snp", b, other(b), info="AF=0.9"))
    add(record("s2", 550, "two_chains", "A", "G"))
    b = plus_snp(tgt, "s2", 1990)
    add(record("s2", 1990, "s2_near_end", b, other(b)))
    # Chain 4 (- to t3): an SNP, a source gap.
    ref = minus_ref(tgt, "s2", 2100, 1)
    add(record("s2", 2100, "t3_minus", ref, other(ref)))
    add(record("s2", 2390, "t3_edge", "A" * 20, "A"))
    add(record("s2", 3000, "t3_gap", "C", "T"))
    ref = minus_ref(tgt, "s2", 3700, 1)
    add(record("s2", 3700, "t3_second", other(ref), ref, info="AF=0.05"))
    # Chain 7 (s3 -> t3 +).
    b = plus_snp(tgt, "s3", 10)
    add(record("s3", 10, "s3_snp", b, other(b)))
    add(record("s3", 120, "s3_gap", "T", "A"))
    return out


def text_of(rows, samples=("S1", "S2", "S3"), minor=2, extra=""):
    head = HEADER.format(minor=minor, extra=extra)
    if samples:
        head += "\tFORMAT\t" + "\t".join(samples)
    lines = [head]
    for row in rows:
        if not samples:
            row = row[:8]
        elif list(samples) != ["S1", "S2", "S3"]:
            order = {"S1": 0, "S2": 1, "S3": 2}
            row = row[:9] + [row[9 + order[s]] for s in samples]
        lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


def write_reference(path, contigs):
    L.write_fasta(path, list(contigs.items()), "tgt")
    return path


def ties(tgt, count=20000):
    rows = []
    b = plus_snp(tgt, "s1", 50)
    for i in range(100):
        p = 3001 + (i * 37) % 2900
        if target_of("s1", p) is None:
            continue
        ref = minus_ref(tgt, "s1", p, 1)
        rows.append(record("s1", p, f"pre{i}", ref, other(ref), gts=None))
    for i in range(count):
        rows.append(record("s1", 50, f"tie{i}", b, other(b), info=f"DP={i % 97}", gts=None))
    return rows


def build_all(out):
    """Write every input into `out` (with the references and chains of liftover_inputs)
    and return `out`."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    L.references(out)
    L.chains(out)
    tgt = targets()
    rows = records(tgt)
    put = lambda name, text: (out / name).write_text(text)
    put("calls.vcf", text_of(rows))
    with open(out / "calls.vcf.gz", "wb") as compressed:
        subprocess.run(["bgzip", "-c", str(out / "calls.vcf")], stdout=compressed, check=True)
    (out / "calls_gzip.vcf.gz").write_bytes(gzip.compress((out / "calls.vcf").read_bytes(), mtime=0))
    put("unsorted.vcf", text_of(rows, samples=("S3", "S1", "S2")))
    put("nosamples.vcf", text_of(rows, samples=()))
    put("empty.vcf", text_of([]))
    put("v43.vcf", text_of(rows[:5], minor=3))
    missing = rows + [record("s3", 400, "to_t9", "A", "C"), record("s3", 20, "after_t9",
                                                                      plus_snp(tgt, "s3", 20), "G")]
    put("missing.vcf", text_of(missing))
    put("zero_block.vcf", text_of(rows[:3] + [record("s3", 140, "spans", "A" * 21, "A")]))
    put("notarget_filter.vcf",
        text_of(rows, extra='##FILTER=<ID=NoTarget,Description="Set by another tool">\n'))
    b = plus_snp(tgt, "s1", 520)
    swap = record("s1", 520, "bad_af", other(b), b, info="AF=x1")
    put("bad_af.vcf", text_of(rows[:3] + [swap]))
    put("ties.vcf", text_of(ties(tgt), samples=()))
    # The reference with a planted repeat, and the deletion that shifts across it.
    rep = targets(repeat=True)
    write_reference(out / "tgt_rep.fa", rep)
    e = REPEAT_AT + len(REPEAT) - 1  # last base of the repeat
    tref = rep["t2"][e - 3:e + 1].upper()  # the last unit and the base after
    nxt = rep["t2"][e].upper()
    p = 6001 - (e + 1)
    rows_rep = [record("s1", p, "minus_repeat_del", revcomp(tref), revcomp(tref[3:])),
                record("s1", p, "minus_repeat_ins", revcomp(nxt), revcomp("ACG" + nxt))]
    put("repeat.vcf", text_of(rows_rep))
    # A target with an IUPAC base where a left shift reads it.
    iupac = targets()
    e = 702
    t2 = iupac["t2"]
    iupac["t2"] = t2[:e - 6] + "R" + t2[e - 5:]  # just before the GGGGG run at 698
    write_reference(out / "tgt_iupac.fa", iupac)
    tref = iupac["t2"][e - 1:e + 1].upper()
    put("iupac.vcf", text_of([record("s1", 6001 - (e + 1), "shift_into_r", revcomp(tref),
                                     revcomp(tref[1:]))]))
    # References with a file missing.
    for name, drop in (("tgt_nodict.fa", ".dict"), ("tgt_nofai.fa", ".fai")):
        write_reference(out / name, tgt)
        gone = out / (name[:-3] + ".dict") if drop == ".dict" else Path(str(out / name) + ".fai")
        gone.unlink()
    return out


if __name__ == "__main__":
    import sys
    build_all(Path(sys.argv[1]))
    print(sys.argv[1])
