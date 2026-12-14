"""Inputs of wave W34 (BaitDesigner): soft-masked references and target lists for the foundation
corpus and the exome slice. Run `python3 bait_inputs.py [OUT [FOUNDATION [EXOME]]]` (defaults: the
directories of tests/corpus/out, OUT = tests/corpus/out/bait) to write them into OUT.

References (each with `.fai` and `.dict`, `nodict.fa` with `.fai` only):
  masked.fa             the foundation reference with lower-case runs at chr1 400-900, 4600-4650,
                        8100-8160, 10300-10600 and chr2 3300-3330 (1-based, closed)
  foundation_masked.fa  the foundation reference with seeded runs of 90 to 300 bases (`soft_masked`)
  exome_masked.fa       the exome reference, the same
  nodict.fa             `masked.fa` without a dictionary
Target lists, headed by the dictionary of `masked.fa`:
  foundation.interval_list, exome.interval_list   the corpus lists, as written
  edge        a duplicate, an unsorted pair, a `.` name, contig ends, minus strands, close targets
  reversed    chr2 before chr1;   empty    a header only;   none  one target no bait fits
  pad         targets near both ends of chr1;   allmasked  a target inside a masked run
  big         one 15 kb target;   twodict  a header that lacks chrM

`bait_inputs.stamp` holds the SHA-256 of this file's text and of each corpus file it reads: a test
module rewrites the inputs when it differs."""
import hashlib
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "tests" / "corpus" / "out"
STAMP = "bait_inputs.stamp"
SEED = 34
HAND_MASKS = {"chr1": [(400, 900), (4600, 4650), (8100, 8160), (10300, 10600)], "chr2": [(3300, 3330)]}
EDGE = [("chr1", 2000, 2100, "+", "dupA"), ("chr1", 2000, 2100, "+", "dupA"),
        ("chr1", 2150, 2300, "-", "near"), ("chr1", 900, 1000, "-", "back"),
        ("chr1", 5000, 5050, "+", "."), ("chr1", 59950, 60000, "+", "end1"),
        ("chr2", 30, 60, "-", "start2")]
LISTS = {
    "edge": EDGE,
    "reversed": [("chr2", 1000, 1100, "+", "b"), ("chr1", 1000, 1100, "+", "a")],
    "empty": [],
    "none": [("chr1", 500, 700, "+", "none")],
    "pad": [("chr1", 100, 300, "+", "pad"), ("chr1", 59900, 59990, "+", "padend")],
    "allmasked": [("chr1", 400, 900, "+", "allmasked")],
    "big": [("chr1", 1000, 16000, "+", "big")],
}


def read_fasta(path):
    names, seqs = [], {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            names.append(line[1:].split()[0])
            seqs[names[-1]] = []
        else:
            seqs[names[-1]].append(line)
    return names, {n: "".join(s) for n, s in seqs.items()}


def write_fasta(path, names, seqs, width=60):
    with open(path, "w") as out:
        for name in names:
            out.write(f">{name}\n")
            s = seqs[name]
            out.writelines(s[i:i + width] + "\n" for i in range(0, len(s), width))
    pysam.faidx(str(path))


def lower_ranges(seq, ranges):
    s = list(seq)
    for a, b in ranges:
        for i in range(a - 1, min(b, len(s))):
            s[i] = s[i].lower()
    return "".join(s)


def make_dict(fasta):
    subprocess.run(["samtools", "dict", "-o", str(Path(fasta).with_suffix(".dict")), str(fasta)], check=True)


def soft_masked(src, dst, seed):
    """Copy FASTA `src` to `dst` with lower-case runs of 90 to 300 bases separated by 200 to 3,000
    upper-case bases, drawn from `seed`; write `dst.fai` and `dst` with the suffix `.dict`."""
    rng = random.Random(seed)
    names, seqs = read_fasta(src)
    out = {}
    for name in names:
        seq, runs, pos = seqs[name], [], rng.randint(200, 3000)
        while pos < len(seq):
            length = rng.randint(90, 300)
            runs.append((pos + 1, min(pos + length, len(seq))))
            pos += length + rng.randint(200, 3000)
        out[name] = lower_ranges(seq, runs)
    dst = Path(dst)
    write_fasta(dst, names, out)
    make_dict(dst)
    return dst


def hand_masked(src, dst):
    names, seqs = read_fasta(src)
    write_fasta(dst, names, {n: lower_ranges(seqs[n], HAND_MASKS.get(n, [])) for n in names})
    make_dict(dst)
    return Path(dst)


def sq_lines(dictionary, keep=None):
    """The `@SQ` lines of a `.dict`, `UR` dropped, only the contigs in `keep` when given."""
    rows = []
    for line in Path(dictionary).read_text().splitlines():
        if line.startswith("@SQ"):
            fields = [f for f in line.split("\t") if not f.startswith("UR:")]
            if keep is None or fields[1][3:] in keep:
                rows.append("\t".join(fields))
    return rows


def write_list(path, sq, rows):
    lines = ["@HD\tVN:1.6", *sq, *("\t".join([c, str(a), str(b), s, n]) for c, a, b, s, n in rows)]
    Path(path).write_text("\n".join(lines) + "\n")
    return Path(path)


def corpus_files(foundation, exome):
    return [Path(foundation) / "ref.fa", Path(foundation) / "target.interval_list",
            Path(exome) / "ref.fa", Path(exome) / "targets.interval_list"]


def script_stamp(foundation, exome, text=None):
    """SHA-256 (hex) of `text` (by default this script's own text) and of each corpus file read."""
    if text is None:
        text = Path(__file__).read_text()
    h = hashlib.sha256(text.encode())
    for path in corpus_files(foundation, exome):
        h.update(path.name.encode() + b"\0" + hashlib.sha256(path.read_bytes()).digest())
    return h.hexdigest()


def is_current(out, foundation=CORPUS / "foundation", exome=CORPUS / "exome"):
    """True when `out` holds a stamp equal to this script's and the corpus files'."""
    try:
        return (Path(out) / STAMP).read_text().strip() == script_stamp(foundation, exome)
    except OSError:
        return False


def write_all(out, foundation, exome):
    """Write every input into `out` and the stamp; name -> path. `foundation` and `exome` are the
    corpus directories (`ref.fa` and `target.interval_list`, `ref.fa` and `targets.interval_list`)."""
    out, foundation, exome = Path(out), Path(foundation), Path(exome)
    out.mkdir(parents=True, exist_ok=True)
    files = {}

    def keep(path):
        files[Path(path).name] = Path(path)
        return Path(path)

    masked = keep(hand_masked(foundation / "ref.fa", out / "masked.fa"))
    keep(soft_masked(foundation / "ref.fa", out / "foundation_masked.fa", SEED))
    keep(soft_masked(exome / "ref.fa", out / "exome_masked.fa", SEED + 1))
    nodict = keep(shutil.copy(masked, out / "nodict.fa"))
    pysam.faidx(str(nodict))
    keep(shutil.copy(foundation / "target.interval_list", out / "foundation.interval_list"))
    keep(shutil.copy(exome / "targets.interval_list", out / "exome.interval_list"))
    sq = sq_lines(out / "masked.dict")
    for name, rows in LISTS.items():
        keep(write_list(out / f"{name}.interval_list", sq, rows))
    keep(write_list(out / "twodict.interval_list", sq_lines(out / "masked.dict", {"chr1", "chr2"}),
                    [("chr1", 1000, 1100, "+", "x")]))
    (out / STAMP).write_text(script_stamp(foundation, exome) + "\n")
    return files


def main(argv):
    if len(argv) > 4:
        sys.exit(__doc__.split("\n\n")[0])
    out = Path(argv[1]) if len(argv) > 1 else CORPUS / "bait"
    foundation = Path(argv[2]) if len(argv) > 2 else CORPUS / "foundation"
    exome = Path(argv[3]) if len(argv) > 3 else CORPUS / "exome"
    for name, path in sorted(write_all(out, foundation, exome).items()):
        print(f"{name}\t{path.stat().st_size}")


if __name__ == "__main__":
    main(sys.argv)
