"""W31 corpus inputs of ValidateSamFile: the scripts that wrote tests/data/validate_sam/w31.

The committed bytes under w31/ are the bytes of the Picard 3.5.0 probe runs of wave W31
(listed in w31/SHA256SUMS) and are never regenerated: samtools writes other CRAM and index
bytes in other versions, and the expected reports under ../expected hold what Picard printed
for these exact bytes. This module documents how they were made. `make` writes the 80 probe
cases and the two references into a scratch directory (`cases/<case>/x.*`, `ref.fa`,
`ref_other.fa`), `lastgood` the case b_bai_last_good, `new_cases` the two cases W31 added
(c_no_eof_small, c_crai_unmapped). Needs samtools and bgzip on PATH.

    python3 tests/data/make_validate_sam_w31.py SCRATCH_DIR
"""
import random
import shutil
import struct
import subprocess
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent


def make(W):
    """The 79 cases of the first probe scripts (all but b_bai_last_good)."""
    W = Path(W).resolve()
    C = W / "cases"
    if C.exists():
        shutil.rmtree(C)
    C.mkdir(parents=True)
    rng = random.Random(31)


    def sh(*args, **kw):
        subprocess.run([str(a) for a in args], check=True, **kw)


    # references
    def write_fa(path, contigs):
        with open(path, "w") as f:
            for name, seq in contigs:
                f.write(f">{name}\n")
                for i in range(0, len(seq), 60):
                    f.write(seq[i:i + 60] + "\n")
        sh("samtools", "faidx", path)
        d = Path(str(path)[:-3] + ".dict")
        if d.exists():
            d.unlink()
        sh("samtools", "dict", "-o", d, path)


    REF = {n: "".join(rng.choice("ACGT") for _ in range(L)) for n, L in [("chr1", 60000), ("chr2", 60000), ("chr3", 1000)]}
    write_fa(W / "ref.fa", list(REF.items()))
    # same names and lengths, other bases: the slice MD5 fails
    other = {n: "".join(rng.choice("ACGT") for _ in range(len(s))) for n, s in REF.items()}
    write_fa(W / "ref_other.fa", list(other.items()))

    HD = "@HD\tVN:1.6\tSO:coordinate\n"
    RG = "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n"


    def sq(names=("chr1", "chr2")):
        return "".join(f"@SQ\tSN:{n}\tLN:{len(REF[n])}\n" for n in names)


    Q = "?" * 100


    def read(name, ref, pos, flag=0, extra="", nm="NM:i:0", rg="RG:Z:rg1", rnext="*", pnext=0, tlen=0, mapq=60, seq=None, qual=Q):
        s = seq or REF[ref][pos - 1:pos - 1 + 100]
        tags = "\t".join(t for t in (rg, nm, extra) if t)
        return f"{name}\t{flag}\t{ref}\t{pos}\t{mapq}\t100M\t{rnext}\t{pnext}\t{tlen}\t{s}\t{qual}\t{tags}\n"


    def base_records(names=("chr1", "chr2")):
        recs = []
        k = 0
        for n in names:
            for pos in range(1, len(REF[n]) - 100, 100):
                recs.append(read(f"r{k}", n, pos, flag=16 if k % 3 == 0 else 0))
                k += 1
        return recs


    def write_sam(path, header, recs):
        path.write_text(header + "".join(recs))


    def bam(name, header, recs, sub="x.bam"):
        d = C / name
        d.mkdir()
        s = d / "x.sam"
        write_sam(s, header, recs)
        out = d / sub
        sh("samtools", "view", "--no-PG", "-b", "-o", out, s)
        s.unlink()
        return out


    def cram(name, header, recs, opts=(), ref=W / "ref.fa"):
        d = C / name
        d.mkdir()
        s = d / "x.sam"
        write_sam(s, header, recs)
        out = d / "x.cram"
        sh("samtools", "view", "--no-PG", "-C", "-T", ref, *opts, "-o", out, s)
        s.unlink()
        return out


    # ---- BAI editing -------------------------------------------------------
    def parse_bai(b):
        assert b[:4] == b"BAI\1"
        off = 4
        n_ref, = struct.unpack_from("<i", b, off); off += 4
        refs = []
        for _ in range(n_ref):
            bins = []
            n_bin, = struct.unpack_from("<i", b, off); off += 4
            for _ in range(n_bin):
                bin_, n_chunk = struct.unpack_from("<Ii", b, off); off += 8
                chunks = []
                for _ in range(n_chunk):
                    chunks.append(off)  # offset of beg
                    off += 16
                bins.append((bin_, chunks))
            n_intv, = struct.unpack_from("<i", b, off); off += 4
            intv = [off + 8 * i for i in range(n_intv)]
            off += 8 * n_intv
            refs.append((bins, intv))
        return refs


    def first_chunk(refs, ref=0):
        for bin_, chunks in refs[ref][0]:
            if bin_ != 37450 and chunks:
                return chunks[0]
        raise AssertionError


    def edit_u64(path, pos, fn):
        b = bytearray(path.read_bytes())
        v, = struct.unpack_from("<Q", b, pos)
        struct.pack_into("<Q", b, pos, fn(v))
        path.write_bytes(bytes(b))
        return v


    def bgzf_blocks(path):
        data = path.read_bytes()
        offs = []
        p = 0
        while p < len(data):
            offs.append(p)
            bsize, = struct.unpack_from("<H", data, p + 16)
            p += bsize + 1
        return offs, len(data)


    notes = []
    base = HD + sq(("chr1", "chr2", "chr3")) + RG
    recs = base_records()

    # healthy
    b = bam("b_ok", base, recs)
    sh("samtools", "index", b, b.with_suffix(".bai"))
    notes.append(f"b_ok blocks={bgzf_blocks(b)[0][:8]}... size={b.stat().st_size}")
    # no index
    bam("b_noindex", base, recs)
    # CSI
    b = bam("b_csi_ok", base, recs)
    sh("samtools", "index", "-c", b, b.with_suffix(".csi"))
    # x.bam.bai name
    b = bam("b_bambai_ok", base, recs)
    sh("samtools", "index", b, str(b) + ".bai")

    # bad magic
    b = bam("b_bai_magic", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    d = bytearray(bai.read_bytes()); d[:4] = b"XXXX"; bai.write_bytes(bytes(d))
    # truncated bai
    b = bam("b_bai_cut", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    d = bai.read_bytes(); bai.write_bytes(d[:len(d) // 2])
    # empty bai
    b = bam("b_bai_empty", base, recs)
    b.with_suffix(".bai").write_bytes(b"")

    # chunk beg: within-block offset +7 (misaligned record start)
    for name, fn in [
        ("b_bai_chunk_mid", lambda v: v + 7),
        ("b_bai_chunk_past_eof", lambda v: (10_000_000 << 16)),
        ("b_bai_chunk_not_block", lambda v: ((v >> 16) + 3) << 16),
    ]:
        b = bam(name, base, recs)
        bai = b.with_suffix(".bai")
        sh("samtools", "index", b, bai)
        refs = parse_bai(bai.read_bytes())
        old = edit_u64(bai, first_chunk(refs, 0), fn)
        notes.append(f"{name} chunk beg {old:#x}")

    # chunk beg: several within-block offsets, and chunk end before beg
    for k in (1, 2, 3, 4, 5, 6, 8, 12, 20, 33, 50, 100, 151, 300):
        b = bam(f"b_bai_chunk_u{k}", base, recs)
        bai = b.with_suffix(".bai")
        sh("samtools", "index", b, bai)
        edit_u64(bai, first_chunk(parse_bai(bai.read_bytes()), 0), lambda v, k=k: v + k)
    b = bam("b_bai_chunk_end_zero", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    edit_u64(bai, first_chunk(parse_bai(bai.read_bytes()), 0) + 8, lambda v: 0)
    # second block's start as chunk beg for ref 0 (a real record start, later than the true one)
    b = bam("b_bai_chunk_later_record", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    offs, _ = bgzf_blocks(b)
    edit_u64(bai, first_chunk(parse_bai(bai.read_bytes()), 0), lambda v: offs[3] << 16)
    # chunk beg at the EOF block (iterator empty)
    b = bam("b_bai_chunk_at_eof", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    offs, size = bgzf_blocks(b)
    refs = parse_bai(bai.read_bytes())
    edit_u64(bai, first_chunk(refs, 0), lambda v: offs[-1] << 16)
    notes.append(f"b_bai_chunk_at_eof eof block at {offs[-1]}")

    # chunk in second reference damaged
    b = bam("b_bai_chunk_ref2", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    refs = parse_bai(bai.read_bytes())
    edit_u64(bai, first_chunk(refs, 1), lambda v: v + 7)

    # linear index entry damaged (second window of ref 0)
    for name, fn in [("b_bai_linear_mid", lambda v: v + 7), ("b_bai_linear_past_eof", lambda v: 10_000_000 << 16)]:
        b = bam(name, base, recs)
        bai = b.with_suffix(".bai")
        sh("samtools", "index", b, bai)
        refs = parse_bai(bai.read_bytes())
        pos = refs[0][1][1]
        old = edit_u64(bai, pos, fn)
        notes.append(f"{name} linear[1] {old:#x} nintv={len(refs[0][1])}")

    # bai of another BAM (chunks past this file's end): index a BAM 3x longer
    b = bam("b_bai_other", base, recs)
    d = C / "b_bai_other"
    big = d / "big.sam"
    write_sam(big, HD + sq() + RG, [read(f"q{i}", "chr1", 1 + (i * 17) % 59800) for i in range(1)] )
    big.unlink()
    recs3 = sorted(recs * 3, key=lambda r: (r.split("\t")[2], int(r.split("\t")[3])))
    tmpb = bam("tmp_big", base, recs3)
    sh("samtools", "index", tmpb, b.with_suffix(".bai"))
    shutil.rmtree(C / "tmp_big")

    # n_ref in bai larger / smaller than header
    b = bam("b_bai_nref_more", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    raw = bytearray(bai.read_bytes())
    n, = struct.unpack_from("<i", raw, 4)
    # append an empty reference (n_bin 0, n_intv 0) before the trailing n_no_coor
    end_refs = len(raw) - 8  # before the trailing n_no_coor
    struct.pack_into("<i", raw, 4, n + 1)
    raw[end_refs:end_refs] = struct.pack("<ii", 0, 0)
    bai.write_bytes(bytes(raw))
    b = bam("b_bai_nref_fewer", base, recs)
    bai = b.with_suffix(".bai")
    sh("samtools", "index", b, bai)
    raw = bytearray(bai.read_bytes())
    struct.pack_into("<i", raw, 4, 1)
    bai.write_bytes(bytes(raw))

    # a reference with no read (chr3 in the header)
    b = bam("b_empty_ref", HD + sq(("chr1", "chr2", "chr3")) + RG, recs)
    sh("samtools", "index", b, b.with_suffix(".bai"))
    # only unmapped reads after mapped: placed-unmapped and unplaced
    un = [f"u{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{REF['chr1'][i*100:i*100+100]}\t{Q}\tRG:Z:rg1\n" for i in range(5)]
    b = bam("b_unplaced_tail", base, recs + un)
    sh("samtools", "index", b, b.with_suffix(".bai"))

    # csi damaged: chunk beg misaligned
    b = bam("b_csi_chunk_mid", base, recs)
    csi = b.with_suffix(".csi")
    sh("samtools", "index", "-c", b, csi)
    # csi is bgzf-compressed; edit after decompression and write plain bgzip back
    raw = bytearray(subprocess.run(["bgzip", "-dc", csi], capture_output=True, check=True).stdout)
    assert raw[:4] == b"CSI\1"
    min_shift, depth, l_aux = struct.unpack_from("<iii", raw, 4)
    off = 16 + l_aux
    n_ref, = struct.unpack_from("<i", raw, off); off += 4
    n_bin, = struct.unpack_from("<i", raw, off); off += 4
    done = False
    for _ in range(n_bin):
        bin_, loffset, n_chunk = struct.unpack_from("<IQi", raw, off); off += 16
        if bin_ != 37450 and n_chunk and not done:
            v, = struct.unpack_from("<Q", raw, off)
            struct.pack_into("<Q", raw, off, v + 7)
            done = True
        off += 16 * n_chunk
    plain = C / "b_csi_chunk_mid" / "plain.csi"
    plain.write_bytes(bytes(raw))
    sh("bgzip", "-f", plain)
    (C / "b_csi_chunk_mid" / "plain.csi.gz").rename(csi)
    # csi bad magic
    b = bam("b_csi_magic", base, recs)
    csi = b.with_suffix(".csi")
    sh("samtools", "index", "-c", b, csi)
    raw = bytearray(subprocess.run(["bgzip", "-dc", csi], capture_output=True, check=True).stdout)
    raw[:4] = b"XXXX"
    plain = C / "b_csi_magic" / "plain.csi"
    plain.write_bytes(bytes(raw)); sh("bgzip", "-f", plain); (C / "b_csi_magic" / "plain.csi.gz").rename(csi)
    # damaged bai beside a healthy csi: which one is read
    b = bam("b_bai_bad_csi_ok", base, recs)
    sh("samtools", "index", "-c", b, b.with_suffix(".csi"))
    sh("samtools", "index", b, b.with_suffix(".bai"))
    refs = parse_bai(b.with_suffix(".bai").read_bytes())
    edit_u64(b.with_suffix(".bai"), first_chunk(refs, 0), lambda v: v + 7)
    # record error and damaged bai: order of lines, MAX_OUTPUT
    r2 = list(recs); r2[0] = r2[0].replace("\t60\t100M", "\t60\t100M").replace("NM:i:0", "NM:i:0\tE2:Z:ACG")
    b = bam("b_record_err_bad_bai", base, r2)
    sh("samtools", "index", b, b.with_suffix(".bai"))
    refs = parse_bai(b.with_suffix(".bai").read_bytes())
    edit_u64(b.with_suffix(".bai"), first_chunk(refs, 0), lambda v: v + 7)
    # SAM text with a .bai beside it is never index-checked
    d = C / "s_with_bai"; d.mkdir()
    write_sam(d / "x.sam", base, recs)
    shutil.copy(C / "b_bai_chunk_mid" / "x.bai", d / "x.bai")
    shutil.copy(C / "b_bai_chunk_mid" / "x.bai", d / "x.sam.bai")

    # ---- CRAM --------------------------------------------------------------
    cram("c_ok", base, recs)
    c = cram("c_ok_crai_bad", base, recs)
    sh("samtools", "index", c)
    crai = Path(str(c) + ".crai")
    crai.write_bytes(b"garbage\n")
    cram("c_31", base, recs, opts=("--output-fmt-option", "version=3.1"))
    cram("c_21", base, recs, opts=("--output-fmt-option", "version=2.1"))
    r = list(recs); r[0] = r[0].replace("\tNM:i:0", ""); r[1] = r[1].replace("NM:i:0", "NM:i:5")
    cram("c_nm", base, r)
    bam("b_nm", base, r)
    # stored NM kept with store_nm
    cram("c_nm_store", base, r, opts=("--output-fmt-option", "store_nm=1"))
    # unpaired read with RNEXT/PNEXT and mate flags
    r = list(recs)
    r[0] = read("r0", "chr1", 1, flag=0x20 | 0x8, rnext="=", pnext=50)
    cram("c_unpaired_mate", base, r)
    bam("b_unpaired_mate", base, r)
    # pair whose mate start is wrong, and a pair over two slices
    pair = [read("p", "chr1", 1001, flag=0x1 | 0x2 | 0x40 | 0x20, rnext="=", pnext=1300, tlen=400, extra="MC:Z:100M"),
            read("p", "chr1", 1201, flag=0x1 | 0x2 | 0x80 | 0x10, rnext="=", pnext=1001, tlen=-300, extra="MC:Z:100M")]
    r = sorted(recs + pair, key=lambda x: (x.split("\t")[2], int(x.split("\t")[3])))
    cram("c_mate_start", base, r)
    bam("b_mate_start", base, r)
    # consistent pair, TLEN wrong (attached: TLEN recomputed?)
    pair2 = [read("p", "chr1", 1001, flag=0x1 | 0x2 | 0x40 | 0x20, rnext="=", pnext=1201, tlen=999, extra="MC:Z:100M"),
             read("p", "chr1", 1201, flag=0x1 | 0x2 | 0x80 | 0x10, rnext="=", pnext=1001, tlen=-999, extra="MC:Z:100M")]
    r = sorted(recs + pair2, key=lambda x: (x.split("\t")[2], int(x.split("\t")[3])))
    # mates 300 records apart, slices of 100 records: the pair spans slices; mate start wrong
    far = [read("p", "chr1", 1001, flag=0x1 | 0x2 | 0x40 | 0x20, rnext="=", pnext=30500, tlen=29100, extra="MC:Z:100M"),
           read("p", "chr1", 30001, flag=0x1 | 0x2 | 0x80 | 0x10, rnext="=", pnext=1001, tlen=-29100, extra="MC:Z:100M")]
    cram("c_mate_start_detached", base, sorted(recs + far, key=lambda x: (x.split("\t")[2], int(x.split("\t")[3]))),
         opts=("--output-fmt-option", "seqs_per_slice=100"))
    # tags
    r = list(recs); r[0] = r[0].rstrip("\n") + "\tXI:I:3000000000\n"
    cram("c_tag_large", base, r)
    r = list(recs); r[0] = r[0].replace("\tRG:Z:rg1", "")
    cram("c_rg_missing", base, r)
    r = list(recs); r[0] = r[0].replace("RG:Z:rg1", "RG:Z:rgX")
    cram("c_rg_notfound", base, r)
    r = list(recs); r[0] = r[0].rstrip("\n") + "\tE2:Z:ACG\n"
    cram("c_e2_len", base, r)
    r = list(recs); r[0] = r[0].rstrip("\n") + "\tCG:Z:10M\n"
    cram("c_cg", base, r)
    # quality *
    r = list(recs); f = r[0].split("\t"); f[10] = "*"; r[0] = "\t".join(f)
    cram("c_qual_star", base, r)
    # unmapped placed read with MAPQ and CIGAR
    r = list(recs) + [f"u0\t4\tchr2\t59000\t30\t100M\t*\t0\t0\t{REF['chr2'][58999:59099]}\t{Q}\tRG:Z:rg1\n"]
    r = sorted(r, key=lambda x: (x.split("\t")[2], int(x.split("\t")[3])))
    cram("c_unmapped_mapq", base, r)
    bam("b_unmapped_mapq", base, r)
    # out of order under SO:coordinate (with R=: NM walker swallow)
    r = list(recs); r[0], r[700] = r[700], r[0]
    cram("c_order", base, r)
    # header error
    cram("c_header_err", HD + sq() + "@RG\tID:rg1\tSM:s\tPL:FOO\tDT:notadate\n", recs)
    cram("c_no_rg_header", HD + sq(), [x.replace("\tRG:Z:rg1", "") for x in recs])
    # EOF container removed, truncated, flipped byte
    for name, fn in [("c_no_eof", lambda d: d[:-38]), ("c_cut", lambda d: d[: len(d) * 2 // 3]),
                     ("c_flip", lambda d: d[:len(d) // 2] + bytes([d[len(d) // 2] ^ 0xFF]) + d[len(d) // 2 + 1:])]:
        c = cram(name, base, recs)
        c.write_bytes(fn(c.read_bytes()))
    # MD5: decoded against ref_other.fa (the run passes R=ref_other.fa)
    cram("c_md5", base, recs)
    # a CRAM on stdin-like name .bam
    c = cram("c_named_bam", base, recs)
    c.rename(c.with_suffix(".bam"))

    (W / "notes.txt").write_text("\n".join(notes) + "\n")
    print("\n".join(notes))


def lastgood(W):
    """b_bai_last_good: a chunk start whose first record decodes and whose second does not."""
    W = Path(W)
    C = W / "cases"
    src = C / "b_ok"
    blocks = []  # (coffset, data)
    raw = (src / "x.bam").read_bytes(); p = 0
    while p < len(raw):
        bsize, = struct.unpack_from("<H", raw, p + 16)
        data = zlib.decompress(raw[p + 18:p + bsize + 1 - 8], -15)
        blocks.append((p, data)); p += bsize + 1
    stream = b"".join(d for _, d in blocks)
    starts = []; acc = 0
    for c, d in blocks:
        starts.append((acc, c, len(d))); acc += len(d)
    def voff(u):
        for a, c, n in starts:
            if a <= u < a + n: return (c << 16) | (u - a)
    def ok(u):
        if u + 4 > len(stream): return None
        bs, = struct.unpack_from("<i", stream, u)
        if bs < 32 or u + 4 + bs > len(stream): return False
        ref, = struct.unpack_from("<i", stream, u + 4)
        mref, = struct.unpack_from("<i", stream, u + 24)
        if not (-1 <= ref < 3 and -1 <= mref < 3): return False
        return u + 4 + bs
    first = blocks[0][1]; hdr_end = len(first)  # records start at block 1
    found = None
    for u in range(hdr_end + 1, len(stream) - 40):
        nxt = ok(u)
        if nxt and ok(nxt) is False and nxt < len(stream) - 30000:
            found = (u, nxt); break
    print("found", found, voff(found[0]))
    d = C / "b_bai_last_good"; d.mkdir(exist_ok=True)
    shutil.copy(src / "x.bam", d / "x.bam"); shutil.copy(src / "x.bai", d / "x.bai")
    b = bytearray((d / "x.bai").read_bytes())
    # first chunk of ref 0: walk like make.parse_bai
    off = 8; n_bin, = struct.unpack_from("<i", b, off); off += 4
    for _ in range(n_bin):
        bin_, nc = struct.unpack_from("<Ii", b, off); off += 8
        if bin_ != 37450 and nc:
            struct.pack_into("<Q", b, off, voff(found[0])); struct.pack_into("<Q", b, off + 8, voff(found[1] + 20)); print("end", voff(found[1] + 20)); break
        off += 16 * nc
    (d / "x.bai").write_bytes(bytes(b))



def new_cases(work, insert_size_cram=HERE / "insert_size.cram"):
    """c_no_eof_small (insert_size.cram without its two 38-byte EOF containers) and c_crai_unmapped."""
    work = Path(work).resolve()
    cases = work / "cases"
    small = cases / "c_no_eof_small"
    small.mkdir(parents=True, exist_ok=True)
    data = Path(insert_size_cram).read_bytes()
    # insert_size.cram ends in two 38-byte EOF containers: cutting both leaves none
    (small / "x.cram").write_bytes(data[:-76])
    unmapped = cases / "c_crai_unmapped"
    unmapped.mkdir(parents=True, exist_ok=True)
    ref = work / "ref.fa"
    bases = subprocess.run(
        ["samtools", "faidx", str(ref), "chr1:1-2100"], capture_output=True, text=True, check=True
    ).stdout.split("\n", 1)[1].replace("\n", "")
    quality = "?" * 100
    lines = [
        "@HD\tVN:1.6\tSO:coordinate\n",
        "@SQ\tSN:chr1\tLN:60000\n@SQ\tSN:chr2\tLN:60000\n@SQ\tSN:chr3\tLN:1000\n",
        "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n",
    ]
    for k in range(20):
        lines.append(
            f"r{k}\t0\tchr1\t{1 + 100 * k}\t60\t100M\t*\t0\t0\t{bases[100 * k : 100 * k + 100]}\t{quality}\tRG:Z:rg1\tNM:i:0\n"
        )
    for k in range(20):
        lines.append(
            f"u{k}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases[100 * k : 100 * k + 100]}\t{quality}\tRG:Z:rg1\n"
        )
    sam = unmapped / "x.sam"
    sam.write_text("".join(lines))
    cram = unmapped / "x.cram"
    subprocess.run(
        ["samtools", "view", "--no-PG", "-C", "-T", str(ref), "--output-fmt-option", "seqs_per_slice=10", "-o", str(cram), str(sam)],
        check=True,
    )
    sam.unlink()
    subprocess.run(["samtools", "index", str(cram)], check=True)


def main(argv):
    work = Path(argv[0])
    work.mkdir(parents=True, exist_ok=True)
    make(work)
    lastgood(work)
    new_cases(work)


if __name__ == "__main__":
    main(sys.argv[1:])
