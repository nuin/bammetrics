"""Write tests/data/ubam_tags.bam, the SamToFastq and SamToFastqWithTags
fixture of wave W22.

    python3 tests/data/make_ubam_fixtures.py

Three read groups: r1 (PU fc1.1) and r2 (PU fc1:2, which a file name makes
fc1_2) with a PU, r3 without one, so OUTPUT_PER_RG with RG_TAG=PU fails as
Picard fails and RG_TAG=ID works. Pairs whose mates lie apart, mapped and
unmapped reverse-strand reads, an unpaired read per group, a QC-failed, a
secondary and a supplementary record, a read without qualities. Each record
carries `XT:i` (a clip point from 1 to the length plus 1), `CR`/`CY` and
`UR`/`UY` (a barcode and a UMI with their qualities) and `CB`, so every tag
group of the golden records and the concordance module has its values.
"""
import subprocess
import tempfile
from pathlib import Path

DATA = Path(__file__).resolve().parent
BAM = DATA / "ubam_tags.bam"
HEADER = (
    "@HD\tVN:1.6\tSO:unsorted\n"
    "@SQ\tSN:chr1\tLN:100000\n"
    "@RG\tID:r1\tSM:s1\tLB:l1\tPU:fc1.1\n"
    "@RG\tID:r2\tSM:s1\tLB:l1\tPU:fc1:2\n"
    "@RG\tID:r3\tSM:s1\tLB:l2\n"
)
BASES = "ACGTTGCAACGGATCCTAGN"
QUALS = "IIIIIHHHGG###%%%5555"


def record(name, flag, rg, xt, cr, ur, *, pos=0, cigar="*", turn=0, quals=None):
    bases = BASES[turn:] + BASES[:turn]
    quals = QUALS[turn:] + QUALS[:turn] if quals is None else quals
    rname = "chr1" if pos else "*"
    mapq = 60 if pos else 0
    rnext = "=" if pos and flag & 1 else "*"
    pnext = pos if rnext == "=" else 0
    tags = (f"RG:Z:{rg}\tXT:i:{xt}\tCR:Z:{cr}\tCY:Z:{'F' * len(cr)}\tUR:Z:{ur}\t"
            f"UY:Z:{'#' * len(ur)}\tCB:Z:{cr}-1")
    return f"{name}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t0\t{bases}\t{quals}\t{tags}\n"


RECORDS = [
    # p1: unmapped pair, adjacent.
    record("p1", 77, "r1", 6, "ACGT", "GG", turn=1),
    record("p1", 141, "r1", 21, "ACGT", "GG", turn=2),
    # p2: mapped pair, the second end on the reverse strand, mates apart.
    record("p2", 97 | 2, "r2", 11, "TTAA", "CC", pos=100, cigar="20M", turn=3),
    record("u1", 0, "r1", 3, "GGCC", "AT", pos=150, cigar="20M", turn=4),
    record("p3", 129 | 16, "r1", 4, "CCGG", "TA", pos=200, cigar="20M", turn=5),
    record("u2", 16, "r2", 9, "AAAA", "TT", pos=300, cigar="20M", turn=6),
    record("p2", 145 | 2, "r2", 15, "TTAA", "CC", pos=400, cigar="20M", turn=7),
    record("u3", 4, "r3", 1, "CATG", "AC", turn=8),
    record("qf", 4 | 512, "r1", 5, "TGCA", "GA", turn=9),
    record("sc", 256, "r1", 5, "TGCA", "GA", pos=500, cigar="20M", turn=10),
    record("sp", 2048, "r2", 5, "TGCA", "GA", pos=600, cigar="20M", turn=11),
    record("p3", 65, "r1", 20, "CCGG", "TA", pos=700, cigar="20M", turn=12),
    record("nq", 4, "r3", 2, "GTAC", "CA", quals="*", turn=13),
    # p4: an unmapped pair of read group r3, the first end on the reverse strand.
    record("p4", 77 | 16, "r3", 8, "AATT", "GC", turn=14),
    record("p4", 141, "r3", 12, "AATT", "GC", turn=15),
]


def main():
    with tempfile.TemporaryDirectory() as tmp:
        sam = Path(tmp) / "ubam_tags.sam"
        sam.write_text(HEADER + "".join(RECORDS))
        subprocess.run(["samtools", "view", "-b", "--no-PG", "-o", str(BAM), str(sam)], check=True)
    print(f"wrote {BAM}")


if __name__ == "__main__":
    main()
