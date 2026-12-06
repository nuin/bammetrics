"""Write the FASTQ fixtures of wave W22 into tests/data/fastq.

    python3 tests/data/make_fastq_fixtures.py

Pure Python: the BAMs are read with gzip and struct, the gzip files written with
zlib at mtime 0, so the same script writes the same bytes on every run.

pair_1.fastq, pair_2.fastq   the primary paired records of markdup.bam and
                             oxog.bam as SamToFastq writes them: `/1` and `/2`,
                             a reverse-strand read reverse complemented.
pair_1.fastq.gz              pair_1.fastq as one gzip member.
pair_1.bgz.fastq.gz          pair_1.fastq as BGZF blocks of 512 bytes of text.
pair_1.fastq.txt             pair_1.fastq.gz under a name without .gz (gzip by magic).
single.fastq                 the unpaired primary records of markdup.bam.
illumina18_1.fastq, _2       Illumina 1.8 names (`@M:1:FC:1:1101:x:y 1:N:0:ACGT`).
suffix_1.fastq, _2           names ending `/1` and `/2`.
phred64.fastq                Phred+64 qualities (`@` to `h`).
solexa.fastq                 Solexa qualities, some below 64 (`;` to `?`).
standard_high.fastq          Phred+33 with every quality at 64 or above (Picard
                             takes it for Illumina).
ambiguous.fastq.gz           10,001 Phred+33 records: the first 10,000 with every
                             quality at 64 or above (detection: Illumina or Solexa,
                             so Illumina), the last with `#`, which Illumina makes 227.
all_excluded.fastq           a space in a quality line: every format excluded.
crlf.fastq, cr.fastq         single.fastq with CRLF and CR line ends.
no_final_newline.fastq       single.fastq without the last line end.
blank_lines.fastq            single.fastq with blank lines between records and at the end.
empty.fastq                  no byte.
x_001.fastq, x_002.fastq     USE_SEQUENTIAL_FASTQS pieces of single.fastq;
x_004.fastq                  after a gap, never read.
cut_record.fastq             the last record lacks its quality line.
names_differ_2.fastq         pair_2.fastq with one name changed.
long_quality.fastq           a quality line longer than its bases.
no_plus.fastq                a quality header without `+`.
low_quality.fastq            Phred+33 with `!` (Q0) and `#` (Q2) for MIN_Q.
"""
import gzip
import struct
import zlib
from pathlib import Path

DATA = Path(__file__).resolve().parent
OUT = DATA / "fastq"
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
SEQ_CODES = "=ACMGRSVTWYHKDBN"


def bam_records(path):
    """Yield (name, flag, bases, qualities as text) of each record of a BAM."""
    raw = gzip.decompress(path.read_bytes())
    assert raw[:4] == b"BAM\x01"
    (l_text,) = struct.unpack_from("<i", raw, 4)
    at = 8 + l_text
    (n_ref,) = struct.unpack_from("<i", raw, at)
    at += 4
    for _ in range(n_ref):
        (l_name,) = struct.unpack_from("<i", raw, at)
        at += 4 + l_name + 4
    while at < len(raw):
        (block,) = struct.unpack_from("<i", raw, at)
        body = raw[at + 4:at + 4 + block]
        at += 4 + block
        l_name = body[8]
        n_cigar, flag, l_seq = struct.unpack_from("<HHi", body, 12)
        start = 32
        name = body[start:start + l_name - 1].decode()
        start += l_name + 4 * n_cigar
        packed = body[start:start + (l_seq + 1) // 2]
        start += (l_seq + 1) // 2
        bases = "".join(SEQ_CODES[(packed[i // 2] >> (4 * (1 - i % 2))) & 15] for i in range(l_seq))
        quals = "".join(chr(q + 33) for q in body[start:start + l_seq])
        yield name, flag, bases, quals


def as_read(flag, bases, quals):
    if flag & 16:
        return bases.translate(COMPLEMENT)[::-1], quals[::-1]
    return bases, quals


def cut(bams):
    """The primary records: pairs by name in order of first sight, then the unpaired."""
    pairs, order, single = {}, [], []
    for bam in bams:
        for name, flag, bases, quals in bam_records(DATA / bam):
            if flag & 0x900:
                continue
            read = as_read(flag, bases, quals)
            if not flag & 1:
                single.append((name, *read))
                continue
            key = (bam, name)
            if key not in pairs:
                pairs[key] = [None, None]
                order.append(key)
            pairs[key][0 if flag & 64 else 1] = read
    pairs = [(name, *pairs[(bam, name)]) for bam, name in order
             if None not in pairs[(bam, name)]]
    return pairs, single


def text(records):
    return "".join(f"@{n}\n{b}\n+\n{q}\n" for n, b, q in records)


def gzip_member(data):
    return gzip.compress(data, compresslevel=6, mtime=0)


def bgzf(data):
    out = bytearray()
    for i in range(0, len(data), 512):
        out += bgzf_block(data[i:i + 512])
    return bytes(out + bgzf_block(b""))


def bgzf_block(data):
    deflate = zlib.compressobj(6, zlib.DEFLATED, -15)
    payload = deflate.compress(data) + deflate.flush()
    header = struct.pack("<4BI2BH2BHH", 0x1F, 0x8B, 8, 4, 0, 0, 0xFF, 6, 66, 67, 2,
                         len(payload) + 25)
    return header + payload + struct.pack("<II", zlib.crc32(data), len(data))


def quals_of(values, offset):
    return "".join(chr(v + offset) for v in values)


def numbered(prefix, count, length, quality):
    bases = "ACGTTGCAAC" * ((length + count) // 10 + 1)
    return [(f"{prefix}{i}", bases[i:i + length], quality(i, length)) for i in range(count)]


def write(name, data):
    path = OUT / name
    path.write_bytes(data.encode() if isinstance(data, str) else data)


def main():
    OUT.mkdir(exist_ok=True)
    pairs, single = cut(["markdup.bam", "oxog.bam"])
    one = [(f"{n}/1", b, q) for n, (b, q), _ in pairs]
    two = [(f"{n}/2", b, q) for n, _, (b, q) in pairs]
    write("pair_1.fastq", text(one))
    write("pair_2.fastq", text(two))
    write("pair_1.fastq.gz", gzip_member(text(one).encode()))
    write("pair_1.bgz.fastq.gz", bgzf(text(one).encode()))
    write("pair_1.fastq.txt", gzip_member(text(one).encode()))
    single_text = text(single)
    write("single.fastq", single_text)

    def illumina(n, end):
        lane, tile = 1, 1101
        return f"M00123:7:000000000-ABCDE:{lane}:{tile}:{1000 + n}:{2000 + 3 * n} {end}:N:0:ACGTACGT"
    write("illumina18_1.fastq", text([(illumina(i, 1), b, q) for i, (_, (b, q), _) in enumerate(pairs)]))
    write("illumina18_2.fastq", text([(illumina(i, 2), b, q) for i, (_, _, (b, q)) in enumerate(pairs)]))
    write("suffix_1.fastq", text([(f"s{i}/1", b, q) for i, (_, (b, q), _) in enumerate(pairs)]))
    write("suffix_2.fastq", text([(f"s{i}/2", b, q) for i, (_, _, (b, q)) in enumerate(pairs)]))

    write("phred64.fastq", text(numbered("p", 12, 30,
                                         lambda i, n: quals_of([(i + j) % 41 for j in range(n)], 64))))
    write("solexa.fastq", text(numbered("x", 12, 30,
                                        lambda i, n: quals_of([(i + j) % 46 - 5 for j in range(n)], 64))))
    write("standard_high.fastq", text(numbered("h", 6, 20, lambda i, n: "I" * n)))
    window = [(f"a{i:05d}", "ACGT", quals_of([31 + (i + j) % 10 for j in range(4)], 33)) for i in range(10000)]
    write("ambiguous.fastq.gz", gzip_member(text(window + [("a10000", "ACGT", "II#I")]).encode()))
    write("all_excluded.fastq", text(numbered("e", 3, 10, lambda i, n: "II II II I"[:n].ljust(n, "I"))))

    write("crlf.fastq", single_text.replace("\n", "\r\n"))
    write("cr.fastq", single_text.replace("\n", "\r"))
    write("no_final_newline.fastq", single_text[:-1])
    records = single_text.split("\n")[:-1]
    blank = []
    for i in range(0, len(records), 4):
        blank += records[i:i + 4] + (["", "  "] if i % 8 == 0 else [""])
    write("blank_lines.fastq", "\n".join(blank) + "\n")
    write("empty.fastq", "")
    half = len(single) // 2
    write("x_001.fastq", text(single[:half]))
    write("x_002.fastq", text(single[half:]))
    write("x_004.fastq", text(single[:1]))

    write("cut_record.fastq", "\n".join(records[:-1]) + "\n")
    changed = list(two)
    changed[3] = ("renamed/2", changed[3][1], changed[3][2])
    write("names_differ_2.fastq", text(changed))
    write("long_quality.fastq", text(single[:2]) + "@long\nACGT\n+\nIIIII\n")
    write("no_plus.fastq", text(single[:2]) + "@noplus\nACGT\n-\nIIII\n")
    write("low_quality.fastq", text(numbered("q", 4, 20,
                                             lambda i, n: quals_of([(i * 3 + j) % 41 for j in range(n)], 33))))


if __name__ == "__main__":
    main()
