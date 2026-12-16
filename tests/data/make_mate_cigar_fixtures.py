"""Write the mate-cigar fixtures of tests/data/mate_cigar: hand-made SAM
files for MarkDuplicatesWithMateCigar and SimpleMarkDuplicatesWithMateCigar,
and nomc.bam, tests/data/markdup.bam with every MC tag removed.

Usage: make_mate_cigar_fixtures.py [OUT_DIR]   (default tests/data/mate_cigar)

Every file is on chr1 of ref_100k.fa (100,000 bases); cross.sam adds a
20,000-base chr2. Read bases come from a seeded generator, so a rerun writes
the same bytes. Picard 3.5.0 outcomes (probes of W24):
* cross: pairs chr1:1000 to chr2:5000 (two copies) and two other pairs; the
  copy is marked at both contigs.
* stale, stale2: a fragment at a key a pair polled earlier, other library
  (MarkQueue.poll keeps the library of the first paired end polled).
* nopg: no @PG line; the tool adds none.
* clip: a 5' clip wider than the window ("Please increase the minimum
  distance").
* skip_n: an N operator wider than the window ("at least 247bp").
* unsorted_recs: records out of order under SO:coordinate; the window check
  fires first ("at least 399bp").
* order: records out of order within the window ("Records were not found
  coordinate sort order").
* secondary_no_mc: a secondary with a mapped mate and no MC fails the run.
* win150: a 150-base first read sets MINIMUM_DISTANCE=-1 to 300 ("(was
  300)").
* tail: unmapped records at the end after every mapped record resolved.
* unresolved: one pair written twice (same names), no unmapped tail: one
  end never gets a result.
* bad_mc, int_mc: an MC that is not a CIGAR, an MC that is not a string.
* qc_fail: a QC-failed copy with the longer alignment.
* optical_mix: FR and RF pairs at one key with Illumina names close on one
  tile.
* split (SimpleMarkDuplicatesWithMateCigar): templates A (r1 Q40, r2 Q10)
  and B (r1 Q20, r2 Q25) at one pair position, a secondary E flagged
  duplicate (1280), a pair C whose second end is unmapped and flagged
  duplicate (1157), a fragment D.
"""
import random
import re
import sys
from pathlib import Path

import pysam

SEED = 24
CHR1 = 100000
CHR2 = 20000


class Writer:
    def __init__(self, seed):
        self.rng = random.Random(seed)

    def bases(self, n):
        return "".join(self.rng.choice("ACGT") for _ in range(n))

    def rec(self, name, flag, rname, pos, cigar, rnext, pnext, tlen, rg, mc=None,
            extra=(), qual="I", mapq=60):
        if cigar == "*":
            n = 50
        else:
            n = sum(int(l) for l, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MIS=X")
        fields = [name, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen),
                  self.bases(n), qual * n, "RG:Z:" + rg]
        if mc:
            fields.append("MC:Z:" + mc)
        fields += list(extra)
        return "\t".join(fields)

    def pair(self, name, rg, r1, p1, r2, p2, first_left=True, c1="50M", c2="50M", flags=0):
        same = r1 == r2
        f1 = 1 | 2 | 32 | (64 if first_left else 128) | flags
        f2 = 1 | 2 | 16 | (128 if first_left else 64) | flags
        tlen = p2 + 49 - p1 + 1 if same else 0
        return [(r1, p1, self.rec(name, f1, r1, p1, c1, "=" if same else r2, p2, tlen, rg, c2)),
                (r2, p2, self.rec(name, f2, r2, p2, c2, "=" if same else r1, p1, -tlen, rg, c1))]

    def frag(self, name, rg, pos, cigar="50M", flag=0):
        return ("chr1", pos, self.rec(name, flag, "chr1", pos, cigar, "*", 0, 0, rg))


def head(so="coordinate", pg=True, chr2=False):
    lines = ["@HD\tVN:1.6\tSO:" + so, "@SQ\tSN:chr1\tLN:%d" % CHR1]
    if chr2:
        lines.append("@SQ\tSN:chr2\tLN:%d" % CHR2)
    lines += ["@RG\tID:rg1\tSM:s\tLB:lib1", "@RG\tID:rg2\tSM:s\tLB:lib2"]
    if pg:
        lines.append("@PG\tID:bwa\tPN:bwa")
    return lines


ORDER = {"chr1": 0, "chr2": 1, "*": 2}


def ordered(records):
    return sorted(records, key=lambda t: (ORDER[t[0]], t[1]))


def cases(w):
    out = {}
    out["cross"] = (head(chr2=True), ordered(
        w.pair("x:1:1:1101:1000:1000", "rg1", "chr1", 1000, "chr2", 5000)
        + w.pair("x:1:1:1101:1050:1050", "rg1", "chr1", 1000, "chr2", 5000)
        + w.pair("x:1:1:1101:9000:9000", "rg1", "chr1", 1000, "chr2", 6000)
        + w.pair("y:1:1:1101:1000:1000", "rg1", "chr1", 1000, "chr1", 1300)))
    out["stale"] = (head(), ordered(
        w.pair("a:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
        + w.pair("b:1:1:1101:1:1", "rg2", "chr1", 1000, "chr1", 1300)
        + [w.frag("frag1", "rg1", 1000), w.frag("frag2", "rg2", 1000)]))
    out["stale2"] = (head(), ordered(
        [w.frag("f0", "rg1", 100)]
        + w.pair("b:1:1:1101:1:1", "rg2", "chr1", 200, "chr1", 500)
        + w.pair("c:1:1:1101:1:1", "rg1", "chr1", 1000, "chr1", 1300)
        + [w.frag("frag1", "rg1", 1000), w.frag("frag2", "rg2", 1000)]))
    out["nopg"] = (head(pg=False), ordered(
        w.pair("p:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
        + w.pair("q:1:1:1101:5:5", "rg1", "chr1", 100, "chr1", 400)))
    out["clip"] = (head(), ordered([
        w.frag("w0", "rg1", 900), w.frag("w1", "rg1", 1000, "50M200S", 16),
        w.frag("w2", "rg1", 1001), w.frag("w3", "rg1", 1002)]))
    out["skip_n"] = (head(), ordered([
        w.frag("w0", "rg1", 900), w.frag("w1", "rg1", 1000, "25M200N25M", 16),
        w.frag("w2", "rg1", 1001), w.frag("w3", "rg1", 1002)]))
    # Written as listed: the second record starts 400 bases before the first.
    out["unsorted_recs"] = (head(), [w.frag("u1", "rg1", 500), w.frag("u2", "rg1", 100)])
    out["order"] = (head(), [w.frag("u1", "rg1", 500), w.frag("u2", "rg1", 450)])
    out["win150"] = (head(), [w.frag("u1", "rg1", 500, "150M"), w.frag("u2", "rg1", 100)])
    out["secondary_no_mc"] = (head(), ordered(
        w.pair("p:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
        + [("chr1", 200, w.rec("p:1:1:1101:1:1", 1 | 32 | 64 | 256, "chr1", 200, "50M", "=", 400, 0, "rg1"))]))
    tail = (w.pair("t:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
            + w.pair("t:1:1:1101:9:9", "rg1", "chr1", 100, "chr1", 400)
            + [w.frag("t0", "rg2", 2000)])
    tail += [("*", 0, w.rec("u:1:1:1101:2:2", 77, "*", 0, "*", "*", 0, 0, "rg1", mapq=0)),
             ("*", 0, w.rec("u:1:1:1101:2:2", 141, "*", 0, "*", "*", 0, 0, "rg1", mapq=0)),
             ("*", 0, w.rec("v0", 4, "*", 0, "*", "*", 0, 0, "rg2", mapq=0))]
    out["tail"] = (head(), ordered(tail))
    # Both ends forward at 100: one key (FF). The second copy's ends collide
    # with the first copy's in the other-end set.
    twice = [("chr1", 100, w.rec("d:1:1:1101:1:1", flag, "chr1", 100, "50M", "=", 100, 0, "rg1", "50M"))
             for flag in (65, 129)]
    out["unresolved"] = (head(), ordered(twice + twice + [w.frag("z0", "rg1", 3000)]))
    bad = w.pair("m:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
    bad[0] = (bad[0][0], bad[0][1], bad[0][2].replace("MC:Z:50M", "MC:Z:10Q"))
    out["bad_mc"] = (head(), ordered(bad))
    good = w.pair("n:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
    int_mc = [(r, p, re.sub(r"MC:Z:50M", "MC:i:10", text)) for r, p, text in good]
    out["int_mc"] = (head(), ordered(int_mc))
    out["qc_fail"] = (head(), ordered(
        w.pair("q:1:1:1101:1:1", "rg1", "chr1", 100, "chr1", 400)
        + w.pair("q:1:1:1101:5:5", "rg1", "chr1", 100, "chr1", 400, c1="60M", c2="60M", flags=0x200)
        + [w.frag("qf0", "rg1", 2000), w.frag("qf1", "rg1", 2000, "70M", 0x200)]))
    mix = []
    for i, (first_left, x, y) in enumerate([(True, 1000, 1000), (True, 1010, 1020),
                                            (False, 1030, 1005), (False, 1060, 1040)]):
        mix += w.pair("o:1:1:1101:%d:%d" % (x, y), "rg1", "chr1", 100, "chr1", 400, first_left=first_left)
    out["optical_mix"] = (head(), ordered(mix))
    out["split"] = (head(), [
        ("chr1", 100, w.rec("A", 99, "chr1", 100, "20M", "=", 300, 220, "rg1", "20M", qual="I")),
        ("chr1", 100, w.rec("B", 99, "chr1", 100, "20M", "=", 300, 220, "rg1", "20M", qual="5")),
        ("chr1", 100, w.rec("E", 1280, "chr1", 100, "20M", "*", 0, 0, "rg1", qual="J")),
        ("chr1", 300, w.rec("A", 147, "chr1", 300, "20M", "=", 100, -220, "rg1", "20M", qual="+")),
        ("chr1", 300, w.rec("B", 147, "chr1", 300, "20M", "=", 100, -220, "rg1", "20M", qual=":")),
        ("chr1", 500, w.rec("C", 73, "chr1", 500, "20M", "=", 500, 0, "rg1", qual="?")),
        ("chr1", 500, w.rec("C", 1157, "chr1", 500, "*", "=", 500, 0, "rg1", "20M", qual="?", mapq=0)),
        ("chr1", 500, w.rec("D", 0, "chr1", 500, "20M", "*", 0, 0, "rg1", qual="D")),
    ])
    return out


def fix_unmapped_lengths(text):
    """An unmapped record with CIGAR * gets 50 bases; split's C gets 20."""
    fields = text.split("\t")
    if fields[0] == "C" and fields[5] == "*":
        fields[9], fields[10] = fields[9][:20], fields[10][:20]
    return "\t".join(fields)


def strip_mc(source, target):
    with pysam.AlignmentFile(source, "rb") as reader, \
            pysam.AlignmentFile(target, "wb", header=reader.header) as writer:
        for record in reader:
            if record.has_tag("MC"):
                record.set_tag("MC", None)
            writer.write(record)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    for name, (header, records) in cases(Writer(SEED)).items():
        lines = header + [fix_unmapped_lengths(t[2]) for t in records]
        (out / f"{name}.sam").write_text("\n".join(lines) + "\n")
    strip_mc("tests/data/markdup.bam", str(out / "nomc.bam"))


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "tests/data/mate_cigar"))
