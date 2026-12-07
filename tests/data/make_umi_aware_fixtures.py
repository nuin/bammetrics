"""Write the UmiAwareMarkDuplicatesWithMateCigar fixtures (wave W25).

Usage: make_umi_aware_fixtures.py [OUTDIR]   (default tests/data/umi_aware)

The probe SAM files a.sam to j.sam are the inputs the Picard 3.5.0 probes of
wave W25 ran on, byte for byte (docs/07 D403 on): `a` families at edit
distance 0, 1 and 2, chains, ties and `N` rules; `b` duplex pairs; `c`, `c2`
and `c3` records without a UMI; `d` and `d2` two and three libraries; `e` no
`RG`; `f1` to `f4` an illegal base, unequal lengths, an integer `RX`; `g1` to
`g3` malformed duplex UMIs; `h` the two scoring strategies; `i` an unsorted
header; `j` a placed unmapped mate, a cross-contig pair and a secondary.
`dash.sam` has a dash inside a simplex UMI. Beside them:

* `many_libraries.sam`: 20 libraries `L00` to `L19`, one duplicate set each,
  `N`-only UMIs, so the UMI metrics file has 20 rows whose order is Java's
  `HashMap` order and no length check can fail;
* `duplex.sam`: the `b` and `j` shapes in one file;
* `missing.sam`: the `c2` shape under other names.

`tests/data/umi_aware.bam` is `tests/data/markdup.bam` with an `RX` of 6 bases
on every record (the two ends of a pair equal, `MC` kept) and both read groups
in library `lib1`: copies of one set carry UMIs at edit distance 0, 1 and 2,
and one template has an `N`. Picard fails a second library whose UMIs hold no
`N`, so the fixture has one.
"""
import sys
from pathlib import Path

SEQ = "ACGTACGTAC"
L = 10
HERE = Path(__file__).resolve().parent


def hdr(rgs=(("rg1", "L1"),)):
    h = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:5000", "@SQ\tSN:chr2\tLN:5000"]
    for rid, lb in rgs:
        h.append(f"@RG\tID:{rid}\tSM:s\t" + (f"LB:{lb}" if lb else "PL:ILLUMINA"))
    return h


def frag(name, pos, umi, q=30, flag=0, rg="rg1", rname="chr1", extra=()):
    tags = []
    if rg:
        tags.append(f"RG:Z:{rg}")
    if umi is not None:
        tags.append(f"RX:Z:{umi}")
    tags += list(extra)
    return [name, flag, rname, pos, 0 if flag & 4 else 60, "*" if flag & 4 else f"{L}M",
            "*", 0, 0, SEQ, chr(33 + q) * L] + tags


def pair(name, p1, s1, p2, s2, umi, q=30, rg="rg1", first_at=1):
    """first_at: 1 if the first-of-pair read is at p1 with strand s1."""
    recs = []
    for (pos, rev, mpos, mrev, first) in ((p1, s1, p2, s2, first_at == 1),
                                          (p2, s2, p1, s1, first_at != 1)):
        flag = 1 | 2 | (16 if rev else 0) | (32 if mrev else 0) | (64 if first else 128)
        tl = (max(p1, p2) + L - min(p1, p2)) * (
            1 if pos == min(p1, p2) and not (p1 == p2 and rev) else -1)
        tags = [f"RG:Z:{rg}", f"MC:Z:{L}M"]
        if umi is not None:
            tags.append(f"RX:Z:{umi}")
        recs.append([name, flag, "chr1", pos, 60, f"{L}M", "=", mpos, tl, SEQ,
                     chr(33 + q) * L] + tags)
    return recs


def write(out, name, header, records):
    records = sorted(records, key=lambda r: (
        {"chr1": 0, "chr2": 1, "*": 9}[r[2]], r[3] if r[2] != "*" else 1 << 30, r[0]))
    with open(out / name, "w") as fh:
        fh.write("\n".join(header) + "\n")
        for r in records:
            fh.write("\t".join(str(x) for x in r) + "\n")


def j_rows():
    q = "?" * 10
    return [
        # placed unmapped R2 with mapped R1 at 300 (forward)
        ["u", 73, "chr1", 300, 60, "10M", "=", 300, 0, SEQ, q, "RG:Z:rg1", "MC:Z:*", "RX:Z:AAA-CCC"],
        ["u", 133, "chr1", 300, 0, "*", "=", 300, 0, SEQ, q, "RG:Z:rg1", "MC:Z:10M", "RX:Z:AAA-CCC"],
        # cross-contig pair and its bottom twin
        ["x", 97, "chr1", 500, 60, "10M", "chr2", 100, 0, SEQ, q, "RG:Z:rg1", "MC:Z:10M", "RX:Z:GGG-TTT"],
        ["y", 177, "chr1", 500, 60, "3S7M", "chr2", 100, 0, SEQ, q, "RG:Z:rg1", "MC:Z:10M", "RX:Z:GGG-TTT"],
        # secondary with UMI
        ["s", 323, "chr1", 700, 60, "10M", "=", 300, 0, SEQ, q, "RG:Z:rg1", "MC:Z:10M", "RX:Z:ACG-TAC"],
        ["x", 145, "chr2", 100, 60, "10M", "chr1", 500, 0, SEQ, q, "RG:Z:rg1", "MC:Z:10M", "RX:Z:GGG-TTT"],
        ["y", 81, "chr2", 100, 60, "10M", "chr1", 500, 0, SEQ, q, "RG:Z:rg1", "MC:Z:3S7M", "RX:Z:GGG-TTT"],
    ]


def b_records():
    b = []
    b += pair("p_top0", 1000, False, 1100, True, "AAA-CCC", q=35)
    b += pair("p_top1", 1000, False, 1100, True, "AAA-CCC", q=30)
    b += pair("p_bot0", 1000, False, 1100, True, "CCC-AAA", q=33, first_at=2)
    b += pair("p_bot1", 1000, False, 1100, True, "CCC-AAT", q=31, first_at=2)
    b += pair("p_oth0", 2000, False, 2100, True, "GGG-TTT", q=31)
    b += pair("p_oth1", 2000, False, 2100, True, "TTT-GGG", q=30)
    return b


def probes(out):
    # A: families at distance 0, 1, 2, chains, ties, N rules (fragments).
    a = []
    for i, u in enumerate(["AAAAAA"] * 3 + ["AAAAAT"]):
        a.append(frag(f"a100_{i}", 100, u, q=30 + i))
    for i, u in enumerate(["AAAAAA", "AAAAAA", "AAAATT", "AAAATT"]):
        a.append(frag(f"a200_{i}", 200, u, q=30 + i))
    for i, u in enumerate(["ATCCAA", "AACCAA", "AACGAA"]):
        a.append(frag(f"a300_{i}", 300, u, q=30 + i))
    # tie: CCCCCA records get the best qualities, names sort after.
    a.append(frag("z400_0", 400, "CCCCCA", q=40))
    a.append(frag("z400_1", 400, "CCCCCA", q=39))
    a.append(frag("a400_2", 400, "CCCCCC", q=20))
    a.append(frag("a400_3", 400, "CCCCCC", q=21))
    # tie the other way round
    a.append(frag("z450_0", 450, "CCCCCC", q=40))
    a.append(frag("z450_1", 450, "CCCCCC", q=39))
    a.append(frag("a450_2", 450, "CCCCCA", q=20))
    a.append(frag("a450_3", 450, "CCCCCA", q=21))
    for i, u in enumerate(["NAAAAA", "NAAAAA", "NAAAAA", "AAAAAA"]):
        a.append(frag(f"a500_{i}", 500, u, q=30 + i))
    a.append(frag("a600_0", 600, "NNAAAA", q=40))
    a.append(frag("a600_1", 600, "NAAAAA", q=20))
    a.append(frag("a650_0", 650, "nAAAAA", q=40))
    a.append(frag("a650_1", 650, "AAAAAA", q=20))
    a.append(frag("a700_r", 700, "GGGGGG", flag=16))
    a.append(frag("a700_s", 700, "GGGGGT", flag=16, q=10))
    a.append(frag("unm_0", 0, "TTTTTT", flag=4, rname="*"))
    a.append(frag("unm_1", 0, "TTTTTA", flag=4, rname="*"))
    write(out, "a.sam", hdr(), a)
    write(out, "dash.sam", hdr(), [frag("x0", 800, "AC-GTA", q=30),
                                   frag("x1", 800, "AC-GTT", q=31),
                                   frag("x2", 900, "AC-GTT", q=31)])
    # B: duplex pairs. top: R1 forward at 1000, R2 reverse at 1100.
    write(out, "b.sam", hdr(), b_records())
    # C: one record without a UMI; C2: every record of a set without one;
    # C3: no UMI anywhere.
    write(out, "c.sam", hdr(), [frag("c0", 100, "AAAAAA"), frag("c1", 100, None),
                                frag("c2", 300, "AAAAAA")])
    c2 = lambda p: [frag(p + "0", 100, None), frag(p + "1", 100, None),
                    frag(p + "2", 300, "AAAAAA"), frag(p + "3", 300, "AAAAAT")]
    write(out, "c2.sam", hdr(), c2("c"))
    write(out, "missing.sam", hdr(), c2("m"))
    write(out, "c3.sam", hdr(), [frag("c0", 100, None), frag("c1", 100, None),
                                 frag("c2", 300, None)])
    # D: two libraries; D2: the second with N UMIs only, a third without LB.
    d = [frag("d0", 100, "AAAAAA", rg="rg1"), frag("d1", 100, "AAAAAA", rg="rg1"),
         frag("d2", 300, "AAAAAA", rg="rg2"), frag("d3", 300, "AAAAAT", rg="rg2")]
    write(out, "d.sam", hdr((("rg1", "L1"), ("rg2", "L2"))), d)
    d2 = [frag("d0", 100, "AAAAAA", rg="rg1"), frag("d1", 100, "AAAAAT", rg="rg1"),
          frag("d2", 300, "NAAAAA", rg="rg2"), frag("d3", 300, "NAAAAA", rg="rg2"),
          frag("d4", 400, "NNNNNN", rg="rg3")]
    write(out, "d2.sam", hdr((("rg1", "L1"), ("rg2", "L2"), ("rg3", None))), d2)
    # E: no RG tag.
    write(out, "e.sam", hdr(), [frag("e0", 100, "AAAAAA", rg=None),
                                frag("e1", 100, "AAAAAA", rg=None)])
    # F: illegal character, lengths differing in a set and across two sets, an integer RX.
    write(out, "f1.sam", hdr(), [frag("f0", 100, "AAXAAA"), frag("f1", 100, "AAAAAA")])
    write(out, "f2.sam", hdr(), [frag("f0", 100, "AAAAA"), frag("f1", 100, "AAAAAA")])
    write(out, "f3.sam", hdr(), [frag("f0", 100, "AAAAA"), frag("f1", 300, "AAAAAA")])
    write(out, "f4.sam", hdr(), [frag("f0", 100, "AAAAAA", extra=()),
                                 frag("f1", 100, None, extra=("RX:i:5",))])
    # G: duplex with a malformed UMI.
    write(out, "g1.sam", hdr(), pair("g0", 1000, False, 1100, True, "AAACCC"))
    write(out, "g2.sam", hdr(), pair("g0", 1000, False, 1100, True, "-AAA"))
    write(out, "g3.sam", hdr(), pair("g0", 1000, False, 1100, True, "AAA-"))
    # H: SUM_OF_BASE_QUALITIES and TOTAL_MAPPED_REFERENCE_LENGTH disagree.
    h = [frag("h_long", 100, "AAAAAA", q=10),
         ["h_short", 0, "chr1", 100, 60, "5M5S", "*", 0, 0, SEQ, "I" * 10,
          "RG:Z:rg1", "RX:Z:AAAAAA"]]
    write(out, "h.sam", hdr(), h)
    # I: header without SO:coordinate.
    with open(out / "i.sam", "w") as fh:
        fh.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:5000\n@RG\tID:rg1\tSM:s\tLB:L1\n")
        fh.write("\t".join(map(str, frag("i0", 100, "AAAAAA"))) + "\n")
    # J: placed unmapped mate, cross-contig pair, secondary.
    with open(out / "j.sam", "w") as fh:
        fh.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:5000\n@SQ\tSN:chr2\tLN:5000\n"
                 "@RG\tID:rg1\tSM:s\tLB:L1\n")
        for r in j_rows():
            fh.write("\t".join(map(str, r)) + "\n")
    # duplex.sam: the b and j shapes in one file.
    write(out, "duplex.sam", hdr(), b_records() + j_rows())
    # many_libraries.sam: 20 libraries, one set of two records each, N-only UMIs.
    rgs = tuple((f"rg{i:02d}", f"L{i:02d}") for i in range(20))
    ml = []
    for i, (rg, _) in enumerate(rgs):
        ml.append(frag(f"ml{i:02d}_0", 100 + 100 * i, "NNNNNN", q=30, rg=rg))
        ml.append(frag(f"ml{i:02d}_1", 100 + 100 * i, "NNNNNN", q=31, rg=rg))
    write(out, "many_libraries.sam", hdr(rgs), ml)


UMI_BASE = ["ACGTAC", "ACGTAA", "ACGTTT", "ACGTAC"]


def template_umis(records):
    """One UMI per template: an `idx`-th template of a set takes one of four
    UMIs at edit distance 0, 1 and 2 of the first, and the second template of
    the set at 5001 an `N`."""
    umis, seen = {}, {}
    for r in records:
        start = min(r.reference_start, r.next_reference_start) \
            if r.is_paired and not r.mate_is_unmapped else r.reference_start
        key = (r.query_name, r.get_tag("RG"), start)
        if key in umis:
            continue
        slot = (r.get_tag("RG"), start)
        idx = seen.get(slot, 0)
        seen[slot] = idx + 1
        rot = (start // 1000) % 6
        umi = UMI_BASE[idx % 4]
        umi = "".join("ACGT"[("ACGT".index(c) + rot) % 4] for c in umi)
        if start == 5000 and idx == 1:
            umi = "N" + umi[1:]
        umis[key] = umi
    return umis


def umi_aware_bam(path):
    import pysam
    with pysam.AlignmentFile(str(HERE / "markdup.bam")) as src:
        records = list(src)
        umis = template_umis(records)
        # One library: Picard fails a second library whose UMIs hold no `N`
        # (`UMIs of differing lengths were found.`), so `rg2` joins `lib1`.
        header = src.header.to_dict()
        for group in header["RG"]:
            group["LB"] = "lib1"
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            for r in records:
                start = min(r.reference_start, r.next_reference_start) \
                    if r.is_paired and not r.mate_is_unmapped else r.reference_start
                key = (r.query_name, r.get_tag("RG"), start)
                r.set_tag("RX", umis[key], "Z")
                out.write(r)


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "umi_aware"
    out.mkdir(parents=True, exist_ok=True)
    probes(out)
    umi_aware_bam(HERE / "umi_aware.bam" if len(sys.argv) < 2 else out.parent / "umi_aware.bam")


if __name__ == "__main__":
    main()
