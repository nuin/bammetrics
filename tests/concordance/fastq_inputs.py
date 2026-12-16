"""FASTQ inputs of the FastqToSam concordance tests, written into a test's directory.

`from_bam` cuts the primary records of a BAM into FASTQ with samtools (`sort -n`, then
`fastq -N`: `/1` and `/2` on paired names, reverse-strand reads reverse complemented),
as a pair and a file of the unpaired records. `gzip_copy` writes one gzip member and
`bgzip_copy` BGZF blocks of 4096 bytes of text.

`synthetic` writes hand-made files, each a shape of the review focus or of the spec:

lower_dot.fastq      lower-case bases and `.` (`normalizeBases`), comments after a space
names.fastq          `/1/2` and `/2/1/2` suffixes, `/3`, a name ending `/`, a tab after
                     the first space, a name of non-ASCII and malformed UTF-8 bytes, an
                     empty name (`@ x`)
illumina13.fastq     Phred+64 qualities `B` to `h`
sanger_high.fastq    Phred+33 qualities all `I` (Picard reads them as Illumina, Q9)
max_q.fastq          `~` (Q93 as Phred+33)
many.fastq           3,000 records whose names repeat in runs, for MAX_RECORDS_IN_RAM
many_1.fastq, _2     1,500 pairs in random name order
seq_001.fastq.gz,    USE_SEQUENTIAL_FASTQS pieces in gzip, with
seq_002.fastq.gz     seqb_001.fastq.gz and seqb_002.fastq.gz as their mates
seqc_001.fastq       a list of one file, against seq's two (Found 2 files ...)
bad_base.fastq       an `X` base (BAM writer failure)
star.fastq           a `*` sequence
long_name.fastq      a name of 300 bytes
null_name.fastq      a header of `@` alone
tab_name.fastq       a tab before the first space of a name
empty_name_1/_2      a pair whose first name is empty
short_2.fastq        many_2.fastq without its last record
late_bad.fastq       10,001 records, the last with a space in its quality line
"""
import gzip
import random
import subprocess
from pathlib import Path

BASES = "ACGT"


def record(name, bases, quals):
    return f"@{name}\n{bases}\n+\n{quals}\n"


def write(path, records, mode="w"):
    path = Path(path)
    if isinstance(records, bytes):
        path.write_bytes(records)
    else:
        path.write_text("".join(records))
    return path


def from_bam(bam, out, stem):
    """`{stem}_1.fastq`, `{stem}_2.fastq` and `{stem}_0.fastq` (unpaired) of `bam`."""
    out = Path(out)
    sorted_bam = out / f"{stem}.qsort.bam"
    subprocess.run(["samtools", "sort", "-n", "-o", str(sorted_bam), str(bam)], check=True,
                   capture_output=True)
    files = {k: out / f"{stem}_{k}.fastq" for k in ("1", "2", "0")}
    subprocess.run(["samtools", "fastq", "-N", "-1", str(files["1"]), "-2", str(files["2"]),
                    "-0", str(files["0"]), "-s", str(out / f"{stem}_s.fastq"), str(sorted_bam)],
                   check=True, capture_output=True)
    return files


def gzip_copy(path, dest):
    dest = Path(dest)
    dest.write_bytes(gzip.compress(Path(path).read_bytes(), mtime=0))
    return dest


def bgzip_copy(path, dest):
    """BGZF of `path` in blocks of 4096 bytes of text, with the end-of-file block."""
    import zlib
    import struct
    data = Path(path).read_bytes()
    blocks = []
    for at in range(0, len(data), 4096):
        piece = data[at:at + 4096]
        deflater = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = deflater.compress(piece) + deflater.flush()
        size = len(body) + 25
        header = struct.pack("<BBBBIBBHBBHH", 0x1f, 0x8b, 8, 4, 0, 0, 0xff, 6, 66, 67, 2,
                             size)
        blocks.append(header + body + struct.pack("<II", zlib.crc32(piece), len(piece)))
    blocks.append(bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
    dest = Path(dest)
    dest.write_bytes(b"".join(blocks))
    return dest


def random_bases(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def random_quals(rng, n, low=33, high=73):
    return "".join(chr(rng.randint(low, high)) for _ in range(n))


def synthetic(out):
    """Write the hand-made files into `out`; returns `out`."""
    out = Path(out)
    rng = random.Random(22)
    write(out / "lower_dot.fastq", [
        record("a1 comment one", "acgt.NNacgt", "IIIII#IIIII"),
        record("a2", "ACGTacgt..", "5555555555"),
        record("a0 x", "ttttgggg", "????????"),
    ])
    names = ["q/1/2", "q/2/1/2", "r/3", "s/", "t u\tv", "néÿ", "w/1 c/2"]
    lines = [record(n, random_bases(rng, 8), random_quals(rng, 8)) for n in names]
    raw = "".join(lines).encode() + b"@m\xc3(\xff/1\nACGT\n+\nIIII\n" + b"@ x\nACGT\n+\nIIII\n"
    write(out / "names.fastq", raw)
    write(out / "illumina13.fastq",
          [record(f"i{k}", random_bases(rng, 20), random_quals(rng, 20, 66, 104))
           for k in range(30)])
    write(out / "sanger_high.fastq", [record(f"h{k}", "ACGTACGT", "IIIIIIII") for k in range(5)])
    write(out / "max_q.fastq", [record("m1", "ACGT", "~~~~"), record("m0", "ACGT", "!!!!")])
    many = []
    for k in range(3000):
        name = f"n{rng.randint(0, 400):04d}"
        many.append(record(name, random_bases(rng, 12), random_quals(rng, 12)))
    write(out / "many.fastq", many)
    firsts, seconds = [], []
    for k in rng.sample(range(100000), 1500):
        name = f"p{k:06d}"
        firsts.append(record(f"{name}/1", random_bases(rng, 15), random_quals(rng, 15)))
        seconds.append(record(f"{name}/2", random_bases(rng, 15), random_quals(rng, 15)))
    write(out / "many_1.fastq", firsts)
    write(out / "many_2.fastq", seconds)
    write(out / "short_2.fastq", seconds[:-1])
    for stem, end in (("seq", "1"), ("seqb", "2")):
        for part in (1, 2):
            chunk = [record(f"z{part}{k}/{end}", random_bases(rng, 10), random_quals(rng, 10))
                     for k in range(5)]
            (out / f"{stem}_{part:03d}.fastq.gz").write_bytes(
                gzip.compress("".join(chunk).encode(), mtime=0))
    write(out / "seqc_001.fastq", [record("c/2", "ACGT", "IIII")])
    write(out / "bad_base.fastq", [record("a", "AXGT", "IIII")])
    write(out / "star.fastq", [record("a", "*", "I")])
    write(out / "long_name.fastq", [record("x" * 300, "ACGT", "IIII")])
    write(out / "name_254.fastq", [record("y" * 254, "ACGT", "IIII")])
    write(out / "null_name.fastq", [record("", "ACGT", "IIII")])
    write(out / "tab_name.fastq", [record("a\tb c", "ACGT", "IIII")])
    write(out / "empty_name_1.fastq", [record(" x", "ACGT", "IIII")])
    write(out / "empty_name_2.fastq", [record(" y", "ACGT", "IIII")])
    late = [record(f"l{k}", "ACGTA", "5?5?5") for k in range(10000)]
    late.append(record("last", "ACGTA", "5? 55"))
    write(out / "late_bad.fastq", late)
    return out
