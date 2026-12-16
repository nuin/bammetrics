"""Inputs of FindMendelianViolations (docs/07 row W18): a synthetic trio VCF and its PEDs.

build(out, seed) writes into `out` and returns {name: path}:

  trio.vcf, trio.vcf.gz (+ .tbi)
                 samples dad, father2, kid, mom, mother2, sib1, sib2 (the trio and the
                 siblings of sort_inputs.py's PEDs) on contigs 1, X (GRCh37 length, so the
                 pseudo-autosomal regions apply, cut by Picard in two 100 Mb segments), Y, MT,
                 chrX, a contig without a length and one Picard never reads past its end.
                 Hand-written sites first: one per violation type, the twelve cells of
                 (mom, dad, kid) over {0/0, 0/1, 1/1}, phased and reversed calls, a
                 multi-allelic site with the trio on allele 2, filters (set, PASS, .),
                 ALT ., an indel, an MNP, a symbolic and a * allele, no-calls, a missing GT,
                 a trio over three alleles, GQ 29, 30 and 31, DP 19 and 20, missing GQ and
                 DP, PL[0] 29 and 30, het offspring AD 3/7, 2/8, 0/0, absent, . and 1,x, X
                 at the PAR boundaries for the male offspring, haploid calls on X and Y,
                 records past a contig end and on contigs without a usable ##contig line.
                 Then `fill` seeded sites with random genotypes, qualities and depths.
  diploid.vcf.gz the hand-written sites with every one-allele call made diploid, then
                 `fill` random diploid sites: for the options that make X diploid for a male
                 offspring, and offspring of unknown sex
  gl.vcf.gz      the trio with GL and no PL: GL fills PL
  no_pl.vcf.gz   a de novo candidate without PL (Picard's NullPointerException)
  haploid_in_par.vcf.gz
                 a male offspring with a one-allele call inside the PAR (IndexOutOfBounds)
  short_ad.vcf.gz
                 a het offspring on allele 2 with two AD values (ArrayIndexOutOfBounds)
  no_contigs.vcf.gz
                 no ##contig line (Picard's NullPointerException)
  missing_key.vcf.gz
                 a violation whose INFO holds a key the header lacks
  own_mv.vcf.gz  the input already defines INFO MV with another description
  families.ped   F1 trio (male kid), F2 siblings sib1 (female) and sib2 (male) of
                 father2 and mother2, F3 with samples no VCF holds
  present.ped    F1 and F2 only: every sample is in the VCF, no founder row, so Picard's
                 VCF_DIR completes
  founders.ped   F1 with the parents on founder rows (0 0): Picard 3.5.0's VCF_DIR fails
  collide.ped    families "a b" and "a_b", whose VCF_DIR files have one name
  unknown.ped    the F1 trio with sex 0 (Unknown) and the siblings with sexes -9 and 3
  edge.ped       CRLF, a blank line, 5- and 7-field lines, a leading space, a duplicate id
  tab.ped        tab mode: an id with a space, a line ending in a tab
  sex_text.ped   sex M (NumberFormatException)
  mixed.ped      the samples in other roles: three mothers, three fathers, families F4 to F6

Run: python tests/concordance/mendelian_vcfs.py OUT [--seed S] [--fill N]
"""
import argparse
import random
import subprocess
import sys
from pathlib import Path

SAMPLES = ["dad", "father2", "kid", "mom", "mother2", "sib1", "sib2"]
CONTIGS = [("1", 200_000), ("X", 155_270_560), ("Y", 59_373_566), ("MT", 16_569),
           ("chrX", 156_040_895), ("nolength", None), ("short", 1_000)]
FILL = 600

HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">',
    '##FORMAT=<ID=GL,Number=G,Type=Float,Description="Log likelihoods">',
]

HOMREF = "0/0:40:20:10,0:0,30,300"
HET = "0/1:40:20:5,5:40,0,300"
HOMVAR = "1/1:40:20:0,10:300,30,0"
CALLS = {"0/0": HOMREF, "0/1": HET, "1/1": HOMVAR}
HAPLOID_REF = "0:40:20:10:0,300"
HAPLOID_ALT = "1:40:20:0,9:300,0"


def header(contigs=CONTIGS, extra=()):
    lines = list(HEADER) + list(extra)
    for name, length in contigs:
        lines.append(f"##contig=<ID={name}>" if length is None
                     else f"##contig=<ID={name},length={length}>")
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                            "FORMAT", *SAMPLES]))
    return lines


def record(contig, pos, calls, ref="A", alt="C", filt="PASS", info="AC=1;AF=0.07;AN=14",
           fmt="GT:GQ:DP:AD:PL", other=HOMREF, rid="."):
    """A record line; `calls` maps sample to its genotype text, the others get `other`."""
    genotypes = [calls.get(s, other) for s in SAMPLES]
    return "\t".join([contig, str(pos), rid, ref, alt, "50", filt, info, fmt, *genotypes])


def trio(dad, kid, mom):
    return {"dad": dad, "kid": kid, "mom": mom}


def hand_written():
    """(contig, pos, line) of the hand-written sites, in contig then position order."""
    sites = []
    pos = 100

    def add(calls, **kw):
        nonlocal pos
        pos += 10
        sites.append(("1", pos, record("1", pos, calls, **kw)))

    # One per violation type.
    add(trio(HOMREF, HET, HOMREF))
    add(trio(HOMVAR, HET, HOMVAR))
    add(trio(HOMREF, HOMREF, HOMVAR))
    add(trio(HET, HOMREF, HOMVAR))
    add(trio(HOMVAR, HOMREF, HOMVAR))
    # The twelve cells (and the rest of the 27) of (mom, dad, kid).
    for mom in CALLS:
        for dad in CALLS:
            for kid in CALLS:
                add(trio(CALLS[dad], CALLS[kid], CALLS[mom]))
    # Phased and reversed calls.
    add(trio("0|0:40:20:10,0:0,30,300", "1|0:40:20:5,5:40,0,300", "0|0:40:20:10,0:0,30,300"))
    add(trio("1|1:40:20:0,10:300,30,0", "1|0:40:20:5,5:40,0,300", "0|1:40:20:5,5:40,0,300"))
    # Multi-allelic: the trio on allele 2, AD of three values.
    add(trio("0/0:40:20:10,0,0:0,30,300,30,300,300", "0/2:40:20:5,0,5:40,30,300,0,300,300",
             "0/0:40:20:10,0,0:0,30,300,30,300,300"), alt="C,G", info="AC=1,1;AF=0.07,0.07;AN=14")
    # Filters.
    add(trio(HOMREF, HET, HOMREF), filt="LowQual")
    add(trio(HOMREF, HET, HOMREF), filt=".")
    # No alternate, an indel, an MNP, a symbolic and a spanning-deletion allele.
    add(trio("0/0:40:20", "0/0:40:20", "0/0:40:20"), alt=".", fmt="GT:GQ:DP", other="0/0:40:20")
    add(trio(HOMREF, HET, HOMREF), ref="AC", alt="A")
    add(trio(HOMREF, HET, HOMREF), ref="AC", alt="GT")
    add(trio(HOMREF, "0/1:40:20:5,5:40,0,300", HOMREF), alt="<DEL>")
    add(trio(HOMREF, HET, HOMREF), alt="*")
    # No-calls and a missing GT.
    add(trio("./.:40:20:10,0:0,30,300", HET, HOMREF))
    add(trio(HOMREF, "./1:40:20:5,5:40,0,300", HOMREF))
    add(trio(HOMREF, ".:40:20:5,5:40,0,300", HOMREF))
    add(trio("40:20:10,0:0,30,300", "40:20:0,10:300,30,0", "40:20:10,0:0,30,300"),
        fmt="GQ:DP:AD:PL", other="40:20:10,0:0,30,300")
    # Three alleles over the trio.
    add(trio("0/1:40:20:5,5,0:40,0,300,30,300,300", "1/1:40:20:0,10,0:300,30,0,300,30,300",
             "0/2:40:20:5,0,5:40,30,300,0,300,300"), alt="C,G", info="AC=2,1;AF=0.1,0.07;AN=14")
    # GQ at the edge, DP at the edge, missing GQ and DP.
    for gq in (29, 30, 31):
        add(trio(f"0/0:{gq}:20:10,0:0,30,300", HOMVAR, HOMREF))
        add(trio(HOMREF, f"1/1:{gq}:20:0,10:300,30,0", HOMREF.replace("0/0", "0/1")))
    for dp in (19, 20):
        add(trio(f"0/0:40:{dp}:10,0:0,30,300", HET, HOMREF))
    add(trio("0/0:.:20:10,0:0,30,300", HET, HOMREF))
    add(trio("0/0:40:.:10,0:0,30,300", HET, HOMREF))
    add(trio("0/0:40", HET, HOMREF))
    # PL[0] at the edge of MIN_GQ for a de novo candidate.
    for pl in (29, 30):
        add(trio(HOMREF, f"0/1:10:20:5,5:{pl},0,300", HOMREF))
    # Allele balance of a het offspring.
    for ad in ("3,7", "2,8", "0,0", ".", "1,x", "4,6"):
        add(trio(HOMREF, f"0/1:40:20:{ad}:40,0,300", HOMREF))
    add(trio("0/0:40:20:0,30,300", "0/1:40:20:40,0,300", "0/0:40:20:0,30,300"), fmt="GT:GQ:DP:PL",
        other="0/0:40:20:0,30,300")
    # Values past a Java int.
    add(trio(HOMREF, "0/1:40:20:3000000000,5:40,0,300", HOMREF))
    # Records on X around the PAR boundaries, for a male offspring with a haploid call.
    for start in (60000, 60001, 2699520, 2699521, 154931043, 154931044, 155260560, 155260561):
        kid = HAPLOID_ALT if not (60001 <= start <= 2699520 or 154931044 <= start <= 155260560) \
            else HET
        sites.append(("X", start, record("X", start, {"dad": HAPLOID_REF, "kid": kid,
                                                       "mom": HOMREF, "sib2": kid,
                                                       "father2": HAPLOID_REF})))
    # chrX PARs do not apply to X; X calls for the female sibling are diploid.
    sites.append(("X", 3_000_000, record("X", 3_000_000, {"dad": HAPLOID_REF, "kid": HAPLOID_REF,
                                                          "mom": HOMVAR, "sib1": HET,
                                                          "sib2": HAPLOID_ALT})))
    sites.append(("X", 3_000_100, record("X", 3_000_100, {"dad": HAPLOID_REF, "kid": HET,
                                                          "mom": HOMREF})))
    sites.append(("X", 120_000_000, record("X", 120_000_000, {"dad": HAPLOID_REF,
                                                              "kid": HAPLOID_ALT,
                                                              "mom": HOMREF})))
    sites.append(("chrX", 20_000, record("chrX", 20_000, {"dad": HAPLOID_REF, "kid": HET,
                                                          "mom": HOMREF})))
    sites.append(("chrX", 3_000_000, record("chrX", 3_000_000, {"dad": HAPLOID_REF,
                                                                "kid": HAPLOID_ALT,
                                                                "mom": HOMREF})))
    # Y: the male offspring haploid, the female one skipped.
    for start, kid in ((100, HAPLOID_ALT), (200, HAPLOID_REF), (300, HET)):
        sites.append(("Y", start, record("Y", start, {"dad": HAPLOID_REF if start != 200
                                                      else HAPLOID_ALT, "kid": kid,
                                                      "mom": HOMREF, "sib1": HAPLOID_ALT,
                                                      "sib2": kid, "father2": HAPLOID_REF})))
    # MT is skipped by default.
    sites.append(("MT", 100, record("MT", 100, trio(HOMREF, HET, HOMREF))))
    # Never read by Picard: no length, past the end.
    sites.append(("nolength", 100, record("nolength", 100, trio(HOMREF, HET, HOMREF))))
    sites.append(("short", 999, record("short", 999, trio(HOMREF, HET, HOMREF))))
    return sites


def random_call(rng, haploid=False):
    alleles = ["0", "1"] if haploid else ["0/0", "0/1", "1/1", "0/0", "0/1", "./.", "0|1"]
    gt = rng.choice(alleles)
    gq = rng.choice([".", rng.randint(0, 99), rng.randint(25, 60)])
    dp = rng.choice([".", rng.randint(0, 60), rng.randint(15, 40)])
    ref, alt = rng.randint(0, 30), rng.randint(0, 30)
    ad = rng.choice([f"{ref},{alt}", f"{ref},{alt}", "."])
    pl = ",".join(str(rng.randint(0, 99)) for _ in range(2 if haploid else 3))
    return f"{gt}:{gq}:{dp}:{ad}:{pl}"


def filled(rng, count, haploid_calls=True):
    """(contig, pos, line) of `count` random sites on 1, X (both sides of the PAR) and Y."""
    sites = []
    used = set()
    while len(sites) < count:
        contig = rng.choice(["1", "1", "1", "X", "X", "Y"])
        pos = rng.choice([rng.randint(10_000, 199_000), rng.randint(60_001, 2_699_520),
                          rng.randint(3_000_000, 100_000_000)]) if contig != "1" \
            else rng.randint(10_000, 199_000)
        if (contig, pos) in used:
            continue
        used.add((contig, pos))
        # A one-allele call of a male offspring inside the PAR fails the run.
        haploid = haploid_calls and (contig == "Y"
                                     or (contig == "X" and not 60_001 <= pos <= 2_699_520))
        calls = {}
        for sample in SAMPLES:
            male = sample in ("dad", "kid", "father2", "sib2")
            calls[sample] = random_call(rng, haploid and male and rng.random() < 0.8)
        ref = "ACGT"[pos % 4]
        alt = "ACGT"[(pos + 1) % 4]
        filt = rng.choice(["PASS", "PASS", "PASS", ".", "LowQual"])
        sites.append((contig, pos, record(contig, pos, calls, ref=ref, alt=alt, filt=filt,
                                          info=f"AC=1;AF=0.07;AN=14;DP={rng.randint(10, 300)}")))
    return sites


def diploid(sites):
    """`sites` with every one-allele call made diploid: the options that make a region
    diploid for a male offspring (or an offspring of unknown sex) fail on one."""
    swap = {HAPLOID_REF: HOMREF, HAPLOID_ALT: HOMVAR}
    return [(c, p, "\t".join(swap.get(f, f) for f in line.split("\t"))) for c, p, line in sites]


def write_vcf(path, lines, contigs=CONTIGS, extra=()):
    order = {name: i for i, (name, _) in enumerate(contigs)}
    body = sorted(lines, key=lambda site: (order.get(site[0], len(order)), site[1]))
    text = "\n".join(header(contigs, extra) + [line for _, _, line in body]) + "\n"
    path.write_text(text)
    subprocess.run(["bgzip", "-f", "-k", str(path)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{path}.gz"], check=True)
    return path


PEDS = {
    "families.ped": ["F1 kid dad mom 1 2", "F2 sib1 father2 mother2 2 1",
                     "F2 sib2 father2 mother2 1 2", "F3 absent_kid absent_dad absent_mom 1 1"],
    "present.ped": ["F1 kid dad mom 1 2", "F2 sib1 father2 mother2 2 1",
                    "F2 sib2 father2 mother2 1 2"],
    "founders.ped": ["F1 dad 0 0 1 1", "F1 mom 0 0 2 1", "F1 kid dad mom 1 2"],
    "collide.ped": ["a b\tkid\tdad\tmom\t1\t2", "a_b\tsib2\tfather2\tmother2\t1\t2"],
    "unknown.ped": ["F1 kid dad mom 0 2", "F2 sib1 father2 mother2 -9 1",
                    "F2 sib2 father2 mother2 3 1.5"],
    "edge.ped": ["F1 kid dad mom 1 2", "", "F1 x 0 0 1 1 extra", " F1 lead 0 0 1 1",
                 "F1 short 0 0 1", "F2 sib1 father2 mother2 0 -9", "F2 sib1 father2 mother2 2 1",
                 "F2 sib2 father2 mother2 1 2"],
    "tab.ped": ["F1\tkid one\tdad\tmom\t1\t2", "F1\tdad\t0\t0\t1\t1\t", "F2\tsib2\tfather2\tmother2\t1\t2"],
    "sex_text.ped": ["F1 kid dad mom M 2"],
    "mixed.ped": ["F4 kid mom dad 2 1", "F5 sib1 dad mother2 2 1", "F6 sib2 father2 mom 1 2"],
}


def build(out, seed=18, fill=FILL):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    files = {}
    sites = hand_written() + filled(rng, fill)
    files["trio.vcf"] = write_vcf(out / "trio.vcf", sites)
    files["diploid.vcf"] = write_vcf(out / "diploid.vcf",
                                     diploid(hand_written()) + filled(rng, fill, False))
    gl = [("1", 100 + i * 10, record("1", 100 + i * 10, trio(d, k, m), fmt="GT:GQ:DP:AD:GL",
                                      other="0/0:40:20:10,0:0,-3,-30"))
          for i, (d, k, m) in enumerate([
              ("0/0:40:20:10,0:0,-3,-30", "0/1:40:20:5,5:-3.1,0,-30", "0/0:40:20:10,0:0,-3,-30"),
              ("0/0:40:20:10,0:0,-3,-30", "0/1:40:20:5,5:-2.9,0,-30", "0/0:40:20:10,0:0,-3,-30"),
              ("1/1:40:20:0,10:-30,-3,0", "0/1:40:20:5,5:-3,0,-30", "1/1:40:20:0,10:-30,-3,0"),
          ])]
    files["gl.vcf"] = write_vcf(out / "gl.vcf", gl)
    files["no_pl.vcf"] = write_vcf(out / "no_pl.vcf", [
        ("1", 100, record("1", 100, trio("0/0:40:20:10,0", "0/1:40:20:5,5", "0/0:40:20:10,0"),
                          fmt="GT:GQ:DP:AD", other="0/0:40:20:10,0"))])
    files["haploid_in_par.vcf"] = write_vcf(out / "haploid_in_par.vcf", [
        ("X", 100_000, record("X", 100_000, trio(HAPLOID_REF, HAPLOID_ALT, HOMREF)))])
    files["short_ad.vcf"] = write_vcf(out / "short_ad.vcf", [
        ("1", 100, record("1", 100, trio("0/0:40:20:10,0:0,30,300,30,300,300",
                                         "0/2:40:20:5,5:40,30,300,0,300,300",
                                         "0/0:40:20:10,0:0,30,300,30,300,300"),
                          alt="C,G", other="0/0:40:20:10,0:0,30,300,30,300,300"))])
    files["no_contigs.vcf"] = write_vcf(out / "no_contigs.vcf",
                                        [("1", 100, record("1", 100, trio(HOMREF, HET, HOMREF)))],
                                        contigs=[])
    files["missing_key.vcf"] = write_vcf(out / "missing_key.vcf", [
        ("1", 100, record("1", 100, trio(HOMREF, HET, HOMREF), info="AC=1;ZZ=3")),
        ("1", 200, record("1", 200, trio(HOMREF, HET, HOMREF)))])
    files["own_mv.vcf"] = write_vcf(out / "own_mv.vcf", [
        ("1", 100, record("1", 100, trio(HOMREF, HET, HOMREF), info="AC=1;MV=old")),
        ("1", 200, record("1", 200, trio(HOMVAR, HET, HOMVAR), info="AN=14;AF=0.5,0.1"))],
        extra=['##INFO=<ID=MV,Number=1,Type=String,Description="Mine">'])
    for name, lines in PEDS.items():
        end = "\r\n" if name == "edge.ped" else "\n"
        path = out / name
        path.write_bytes((end.join(lines) + end).encode())
        files[name] = path
    return files


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("out")
    parser.add_argument("--seed", type=int, default=18)
    parser.add_argument("--fill", type=int, default=FILL)
    args = parser.parse_args(argv)
    for name, path in build(args.out, args.seed, args.fill).items():
        print(name, path)


if __name__ == "__main__":
    main(sys.argv[1:])
