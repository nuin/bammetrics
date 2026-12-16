"""Write tests/data/bait_designer: the committed inputs of BaitDesigner (wave W34).

`ref.fa` (+ `.fai`, `.dict`) has two contigs, c1 of 3,000 and c2 of 1,500 bases from seed 34, with
lower-case runs on both and a run of `N` on c1. `targets.interval_list` holds both strands, a `.`
name, a duplicate and targets that touch a mask, a contig start and a neighbour (they merge);
`reversed.interval_list` lists c2 before c1; `empty.interval_list` holds a header only. The
dictionary has no `UR` field, so the files do not depend on where they were written. Run
`python3 tests/data/make_bait_designer_fixtures.py [OUT]`."""
import random
import sys
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
SEED = 34
CONTIGS = [("c1", 3000), ("c2", 1500)]
LOWER = {"c1": [(381, 440), (611, 640), (1001, 1100)], "c2": [(1201, 1250)]}
NS = {"c1": [(1451, 1455)]}
TARGETS = [
    ("c1", 100, 160, "+", "t1"),
    ("c1", 380, 520, "+", "t2"),
    ("c1", 600, 1400, "-", "t3"),
    ("c1", 1420, 1500, "+", "t4"),
    ("c1", 100, 160, "+", "t1"),
    ("c2", 50, 60, "+", "t5"),
    ("c2", 1180, 1300, "-", "."),
]


def reference():
    rng = random.Random(SEED)
    seqs = {}
    for name, length in CONTIGS:
        s = [rng.choice("ACGT") for _ in range(length)]
        for a, b in LOWER.get(name, []):
            for i in range(a - 1, b):
                s[i] = s[i].lower()
        for a, b in NS.get(name, []):
            for i in range(a - 1, b):
                s[i] = "N"
        seqs[name] = "".join(s)
    return seqs


def header_lines():
    return ["@HD\tVN:1.6"] + [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in CONTIGS]


def interval_list(rows):
    lines = header_lines() + ["\t".join([c, str(a), str(b), s, n]) for c, a, b, s, n in rows]
    return "\n".join(lines) + "\n"


def write(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    seqs = reference()
    fasta = out / "ref.fa"
    with open(fasta, "w") as f:
        for name, _ in CONTIGS:
            f.write(f">{name}\n")
            s = seqs[name]
            f.writelines(s[i:i + 60] + "\n" for i in range(0, len(s), 60))
    pysam.faidx(str(fasta))
    (out / "ref.dict").write_text("\n".join(
        ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in CONTIGS]) + "\n")
    (out / "targets.interval_list").write_text(interval_list(TARGETS))
    (out / "reversed.interval_list").write_text(
        interval_list([("c2", 100, 200, "+", "b"), ("c1", 100, 200, "+", "a")]))
    (out / "empty.interval_list").write_text(interval_list([]))
    return sorted(p for p in out.iterdir() if p.is_file())


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "tests" / "data" / "bait_designer"
    for path in write(out):
        print(f"{path.name}\t{path.stat().st_size}")
