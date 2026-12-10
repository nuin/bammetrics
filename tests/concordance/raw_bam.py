"""BAM bytes with any field wrong, for the broken-file corpus of ValidateSamFile (wave W29).

`index_bams.py` writes valid BAMs whose records come from one record builder; this
module writes records whose every fixed field is free of the bytes behind it
(`l_read_name`, `n_cigar_op` and `l_seq` need not match the name, the CIGAR words and
the bases that follow, `block_size` takes a delta), and BGZF blocks that fail in a
chosen way (a wrong CRC or ISIZE, a payload that does not inflate, a block cut short).
Python's struct and zlib only. The Rust twin is `validate_sam::testing`
(crates/core/src/validate_sam/testing.rs); a test holds the two to the same bytes.

Positions are SAM positions (1-based, 0 for none): `pos=100` is stored as 99 and
`pos=0` as -1, as in a SAM file. `mpos` likewise.

Run: python3 -c "import raw_bam"  (nothing runs; the generator is
tests/data/make_validate_sam_fixtures.py).
"""
import struct
import zlib

from index_bams import EOF, reg2bin

OPS = "MIDNSHP=X"
NT = "=ACMGRSVTWYHKDBN"
BLOCK = 0xFF00
# The preamble of a BGZF block up to the BSIZE field.
PREAMBLE = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"


def cigar_ops(text):
    """`10M2S` as [(10, 0), (2, 4)]; the empty text as []."""
    ops, num = [], ""
    for ch in text:
        if ch.isdigit():
            num += ch
        else:
            ops.append((int(num), OPS.index(ch)))
            num = ""
    return ops


def tag_z(tag, value):
    return tag.encode() + b"Z" + value.encode() + b"\0"


def tag_c(tag, value):
    return tag.encode() + b"C" + bytes([value])


def tag_i(tag, value):
    return tag.encode() + b"I" + struct.pack("<I", value)


def record(name=b"r1", ref=0, pos=100, mapq=60, flag=0, cigar="10M", seq=None, qual=None,
           mref=-1, mpos=0, tlen=0, tags=b"", rg=True, nm=True, raw_ops=None, bin_=None,
           l_read_name=None, n_cigar_op=None, l_seq=None, block_size_delta=0):
    """One BAM record with its `block_size` prefix.

    `name` is text or bytes without the NUL, or None for no name bytes at all.
    `cigar` is SAM text, `raw_ops` a list of (length, operator code) that wins over it
    (a code above 8 is no operator). `seq` is the bases as text; None takes the bases
    the CIGAR consumes of ACGTACGTAC (all ten for no CIGAR). `qual` is the raw quality
    bytes, None 30 for every base. `tags` follow the RG:Z:rg1 and NM:C:0 the flags
    `rg` and `nm` add (no NM for an unmapped read). `bin_` None is the bin of the
    alignment. `l_read_name`, `n_cigar_op` and `l_seq` replace the value written in
    the fixed fields, never the bytes after them; `block_size_delta` is added to the
    `block_size` the body has.
    """
    ops = raw_ops if raw_ops is not None else cigar_ops(cigar)
    if seq is None:
        seq = "ACGTACGTAC"[: sum(n for n, o in ops if OPS[o % 9] in "MIS=X")] if ops else "ACGTACGTAC"
    lseq = len(seq)
    if qual is None:
        qual = bytes([30]) * lseq
    if bin_ is None:
        reflen = sum(n for n, o in ops if o < 9 and OPS[o] in "MDN=X")
        bin_ = reg2bin(pos - 1, pos - 1 + max(reflen, 1)) if pos > 0 else 4680
    body_tags = b""
    if rg:
        body_tags += tag_z("RG", "rg1")
    if nm and not flag & 4:
        body_tags += tag_c("NM", 0)
    body_tags += tags or b""
    if name is None:
        name_field = b""
    else:
        name_field = (name.encode() if isinstance(name, str) else name) + b"\0"
    body = struct.pack(
        "<iiBBHHHiiii",
        ref,
        pos - 1,
        len(name_field) if l_read_name is None else l_read_name,
        mapq,
        bin_ & 0xFFFF,
        len(ops) if n_cigar_op is None else n_cigar_op,
        flag,
        lseq if l_seq is None else l_seq,
        mref,
        mpos - 1,
        tlen,
    )
    body += name_field + b"".join(struct.pack("<I", n << 4 | o) for n, o in ops)
    packed = bytearray((lseq + 1) // 2)
    for i, base in enumerate(seq):
        packed[i // 2] |= NT.index(base) << (4 if i % 2 == 0 else 0)
    body += bytes(packed) + qual + body_tags
    return struct.pack("<i", len(body) + block_size_delta) + body


def raw_record(body, block_size=None):
    """`body` behind a `block_size` of its own length, or of `block_size`."""
    return struct.pack("<i", len(body) if block_size is None else block_size) + body


def header(text, refs):
    """The BAM header: magic, SAM text, then the binary reference list."""
    raw = text.encode()
    out = b"BAM\x01" + struct.pack("<i", len(raw)) + raw + struct.pack("<i", len(refs))
    for name, length in refs:
        entry = name.encode() + b"\0"
        out += struct.pack("<i", len(entry)) + entry + struct.pack("<i", length)
    return out


def block(data, *, bad_crc=False, bad_isize=False, bad_deflate=False, cut=0, level=6):
    """One BGZF block holding `data` (at most 0xFF00 bytes).

    `bad_crc` writes a CRC of 0, `bad_isize` an ISIZE one too long, `bad_deflate` a
    payload whose first byte is a reserved block type, `cut` drops that many bytes
    from the end of the block (its BSIZE still says the whole block).
    """
    deflater = zlib.compressobj(level, zlib.DEFLATED, -15)
    payload = deflater.compress(data) + deflater.flush()
    if bad_deflate:
        payload = b"\x07" + payload[1:]
    crc = 0 if bad_crc else zlib.crc32(data) & 0xFFFFFFFF
    isize = len(data) + 1 if bad_isize else len(data)
    out = PREAMBLE + struct.pack("<H", len(payload) + 25) + payload + struct.pack("<II", crc, isize)
    return out[:-cut] if cut else out


def chunks_of(data, size=BLOCK):
    """`data` cut into pieces of at most `size` bytes; one empty piece for no byte."""
    return [data[i : i + size] for i in range(0, max(len(data), 1), size)]


def bgzf(data, *, cut=0, bad_crc=False, bad_isize=False, bad_deflate=False, size=BLOCK):
    """`data` as BGZF blocks of at most `size` bytes, no end-of-file block.

    The flags break the last block only.
    """
    pieces = chunks_of(data, size)
    out = b""
    for i, piece in enumerate(pieces):
        last = i == len(pieces) - 1
        out += block(
            piece,
            bad_crc=bad_crc and last,
            bad_isize=bad_isize and last,
            bad_deflate=bad_deflate and last,
            cut=cut if last else 0,
        )
    return out


def blocks(chunks, *, eof=True, breakers=()):
    """Each of `chunks` as its own BGZF block (a chunk over 0xFF00 bytes as several).

    `breakers` are ("crc", i), ("isize", i), ("deflate", i) or ("cut", i, n), i the
    index of the block counted over all the blocks written.
    """
    pieces = [piece for chunk in chunks for piece in chunks_of(chunk)]
    broken = {}
    for item in breakers:
        broken.setdefault(item[1], []).append(item)
    out = b""
    for i, piece in enumerate(pieces):
        flags = {"bad_crc": False, "bad_isize": False, "bad_deflate": False, "cut": 0}
        for item in broken.get(i, []):
            kind = item[0]
            if kind == "crc":
                flags["bad_crc"] = True
            elif kind == "isize":
                flags["bad_isize"] = True
            elif kind == "deflate":
                flags["bad_deflate"] = True
            elif kind == "cut":
                flags["cut"] = item[2]
            else:
                raise ValueError(f"unknown breaker {kind!r}")
        out += block(piece, **flags)
    return out + (EOF if eof else b"")


def bam(header_bytes, records, *, eof=True, block_size=BLOCK, breakers=()):
    """A BAM: the header and the records as one stream cut every `block_size` bytes.

    `records` are the bytes `record` and `raw_record` return, any of them cut short.
    """
    data = header_bytes + b"".join(records)
    return blocks(chunks_of(data, block_size), eof=eof, breakers=breakers)
