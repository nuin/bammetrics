"""Hand-built flow BAMs of wave W34 (CollectQualityYieldMetricsFlow), the inputs of tier D: no public
Ultima BAM exists, so each case is a small BAM whose records plant one shape and Picard 3.5.0 is
the oracle. Run `python3 flow_bams.py OUT` to write them into OUT (default
tests/corpus/out/flow).

Every BAM has one contig `c1`, `SO:unsorted`, and read groups that name a flow platform: `rg1`
(`PL:ULTIMA`, `FO:TGCA`) and `rg2` (`FO:TACG`, `mc:20`). A record carries `tp` as `B:c` (one
value per base, -1, 0 or 1) and `t0` as text (one character per base) unless a case drops them.
Bases are runs of 1 to 4 letters of the read group's flow order, so the flow key is defined.

  flow          the main case: forward, reverse, hard-clipped, non-PF, secondary, supplementary,
                all-zero-quality, `N`, no `t0`, all-zero `tp` records, both read groups
  hist          80 records of varying length, strand and quality: many keys for the histogram
  noqual, badbase, illumina, ls454, ls454nofo, nofo, norg, notp, shorttp, t0len, tpunsigned
                one record each, the shapes Picard fails on or treats apart (`tpunsigned` holds
                `tp` as `B:C`)

`flow_bams.stamp` holds the SHA-256 of this file's text: a test module rewrites the inputs when it
differs. No corpus file is read."""
import array
import hashlib
import random
import shutil
import sys
import tempfile
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
STAMP = "flow_bams.stamp"
NAMES = ["flow", "hist", "noqual", "badbase", "illumina", "ls454", "ls454nofo", "nofo", "norg",
         "notp", "shorttp", "t0len", "tpunsigned"]
RGS = [{"ID": "rg1", "SM": "s", "PL": "ULTIMA", "FO": "TGCA"},
       {"ID": "rg2", "SM": "s", "PL": "ULTIMA", "FO": "TACG", "mc": "20"}]


def header(rgs):
    return {"HD": {"VN": "1.6", "SO": "unsorted"}, "RG": rgs,
            "SQ": [{"SN": "c1", "LN": 100000}]}


class Builder:
    """Draws the random parts of one BAM from a generator seeded by the BAM's name."""

    def __init__(self, stem):
        self.rnd = random.Random(f"w34-flow-{stem}")

    def seq_from(self, fo, n, with_n=False):
        """Bases drawn from the flow order letters, runs of 1 to 4."""
        s = []
        while len(s) < n:
            s.extend(self.rnd.choice(fo) * self.rnd.randint(1, 4))
        s = s[:n]
        if with_n:
            s[n // 2] = "N"
        return "".join(s)

    def record(self, h, name, seq, rg, flag=4, quals=None, tp=None, t0=True, pos=-1, cigar=None,
               tp_type="b"):
        """One record. `tp=False` drops the tag, `t0=False` drops `t0`, `rg=None` drops `RG`."""
        a = pysam.AlignedSegment(h)
        a.query_name = name
        a.query_sequence = seq
        a.flag = flag
        if flag & 4:
            a.reference_id = -1
            a.reference_start = -1
        else:
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = 60
            a.cigarstring = cigar or f"{len(seq)}M"
        q = quals if quals is not None else [self.rnd.choice([2, 10, 20, 25, 30, 35, 40]) for _ in seq]
        a.query_qualities = pysam.qualitystring_to_array("".join(chr(x + 33) for x in q))
        tags = [("RG", rg)] if rg else []
        if tp is None:
            tp = [self.rnd.choice([-1, 0, 0, 0, 1]) for _ in seq]
        if tp is not False:
            tags.append(("tp", array.array(tp_type, tp)))
        if t0:
            tags.append(("t0", "".join(chr(self.rnd.choice([5, 15, 25, 35]) + 33) for _ in seq)))
        a.set_tags(tags)
        return a


def write(path, hdr, records):
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as f:
        for r in records(f.header):
            f.write(r)


def main_records(b, h):
    out = [b.record(h, f"u{i}", b.seq_from("TGCA", 30 + 7 * i), "rg1") for i in range(6)]
    out += [
        b.record(h, "rev", b.seq_from("TGCA", 50), "rg1", flag=16, pos=100),
        b.record(h, "hclip", b.seq_from("TGCA", 40), "rg1", flag=0, pos=300, cigar="5H40M3H"),
        b.record(h, "nonpf", b.seq_from("TGCA", 33), "rg1", flag=4 | 0x200),
        b.record(h, "sec", b.seq_from("TGCA", 25), "rg1", flag=0x100, pos=500),
        b.record(h, "supp", b.seq_from("TGCA", 26), "rg1", flag=0x800, pos=600),
        b.record(h, "zeroq", b.seq_from("TGCA", 20), "rg1", quals=[0] * 20),
        b.record(h, "withN", b.seq_from("TGCA", 31, with_n=True), "rg1"),
        b.record(h, "not0", b.seq_from("TGCA", 29), "rg1", t0=False),
        b.record(h, "allzero_tp", b.seq_from("TGCA", 22), "rg1", tp=[0] * 22),
    ]
    out += [b.record(h, f"r2_{i}", b.seq_from("TACG", 40 + 3 * i), "rg2") for i in range(4)]
    out.append(b.record(h, "r2rev", b.seq_from("TACG", 45), "rg2", flag=16, pos=900))
    return out


def hist_records(b, h):
    """80 records: lengths 20 to 99, a third reverse, quality values over 0 to 40, both groups."""
    out = []
    for i in range(80):
        rg, fo = ("rg1", "TGCA") if i % 3 else ("rg2", "TACG")
        n = 20 + i
        quals = [b.rnd.randint(0, 40) for _ in range(n)]
        if i % 3 == 2:
            out.append(b.record(h, f"h{i}", b.seq_from(fo, n), rg, flag=16, pos=1000 + 150 * i, quals=quals))
        else:
            out.append(b.record(h, f"h{i}", b.seq_from(fo, n), rg, quals=quals))
    return out


def noqual_record(b, h):
    a = b.record(h, "x", "TTGGCCAATG", "rg1", tp=[0] * 10, t0=False)
    a.query_qualities = None
    return a


def write_all(out):
    """Write every BAM into `out` and the stamp; name -> path."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    ultima = lambda fo: [{"ID": "rg1", "SM": "s", "PL": "ULTIMA", "FO": fo}]  # noqa: E731
    cases = {
        "flow": (header(RGS), lambda h, b: main_records(b, h)),
        "hist": (header(RGS), lambda h, b: hist_records(b, h)),
        "illumina": (header([{"ID": "rg1", "SM": "s", "PL": "ILLUMINA", "FO": "TGCA"}]),
                     lambda h, b: [b.record(h, "x", b.seq_from("TGCA", 20), "rg1")]),
        "nofo": (header([{"ID": "rg1", "SM": "s", "PL": "ULTIMA"}]),
                 lambda h, b: [b.record(h, "x", b.seq_from("TGCA", 20), "rg1")]),
        "norg": (header(RGS), lambda h, b: [b.record(h, "x", b.seq_from("TGCA", 20), None)]),
        "tpunsigned": (header(RGS), lambda h, b: [
            b.record(h, "x", b.seq_from("TGCA", 20), "rg1", tp=[0] * 20, tp_type="B")]),
        "notp": (header(RGS), lambda h, b: [b.record(h, "x", b.seq_from("TGCA", 20), "rg1", tp=False)]),
        "badbase": (header(ultima("TGC")), lambda h, b: [b.record(h, "x", "TTGACC", "rg1")]),
        "shorttp": (header(RGS), lambda h, b: [
            b.record(h, "x", "TTGGCCAATG", "rg1", tp=[0] * 5, t0=False)]),
        "t0len": (header(RGS), lambda h, b: [
            b.record(h, "x", b.seq_from("TGCA", 20), "rg1", tp=[0] * 20, t0=False)]),
        "ls454": (header([{"ID": "rg1", "SM": "s", "PL": "LS454", "FO": "TACG"}]),
                  lambda h, b: [b.record(h, "x", b.seq_from("TACG", 20), "rg1")]),
        "ls454nofo": (header([{"ID": "rg1", "SM": "s", "PL": "LS454"}]),
                      lambda h, b: [b.record(h, "x", b.seq_from("TACG", 20), "rg1")]),
        "noqual": (header(RGS), lambda h, b: [noqual_record(b, h)]),
    }
    assert sorted(cases) == sorted(NAMES)
    files = {}
    for stem, (hdr, make) in cases.items():
        builder = Builder(stem)
        path = out / f"{stem}.bam"
        write(path, hdr, lambda h, make=make, builder=builder: make(h, builder))
        files[stem] = path
    (out / STAMP).write_text(script_stamp() + "\n")
    return files


def write_some(out, stems):
    """Only `stems`, each written exactly as `write_all` writes it (no stamp)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        files = write_all(tmp)
        return {s: Path(shutil.copy(files[s], out / f"{s}.bam")) for s in stems}


def script_stamp(text=None):
    """SHA-256 (hex) of `text`, by default this script's own text."""
    if text is None:
        text = Path(__file__).read_text()
    return hashlib.sha256(text.encode()).hexdigest()


def is_current(out):
    """True when `out` holds a stamp equal to this script's."""
    try:
        return (Path(out) / STAMP).read_text().strip() == script_stamp()
    except OSError:
        return False


def main(argv):
    if len(argv) > 2:
        sys.exit(__doc__.split("\n\n")[0])
    out = Path(argv[1]) if len(argv) > 1 else ROOT / "tests" / "corpus" / "out" / "flow"
    for name, path in sorted(write_all(out).items()):
        print(f"{name}\t{path.stat().st_size}")


if __name__ == "__main__":
    main(sys.argv)
