"""The inputs of test_gather_vcfs.py (wave W17, GatherVcfs).

build(out) writes into `out` and returns {name: path}:

  c1.vcf ... c3.vcf (+ .vcf.gz)   the calls3 shards of vcf_shards.py (113, 51, 0 records),
  big.c1.vcf, big.c2.vcf (+ .gz)  and the 200,000-record shards of many BGZF blocks
  calls3_S1.c2.vcf                 the c2 shard with sample S1 alone
  gather_a.vcf, gather_b.vcf       calls3 cut in two by record count (the inventory's
                                   inputs, vcf_header_inventory.py): the cut falls in c1
  late_c1.vcf (+ .vcf.gz)          the second half of the c1 shard: its first record is
                                   after c1's first and before c1's last
  plaingz_c2.vcf.gz                c2.vcf as one plain gzip member
  cut_c2.vcf.gz                    c2.vcf.gz less its last 10 bytes (defective)
  noeof_c2.vcf.gz                  c2.vcf.gz without its end-of-file block (valid)
  emptyblock_c2.vcf.gz             the header, an empty BGZF block, the records, the
                                   end-of-file block (blocks written with struct and zlib)
  long_c2.vcf, nolength_c2.vcf     c2 with `length=3001` and with no length for c2
  swapped_c2.vcf                   c2 with its sample columns named S2, S1, S3
  nocontigs_c1.vcf                 c1 without ##contig lines
  unk_c2.vcf                       c2 with its records on contig cX
  extra_c1.vcf, extra_c2.vcf       c1 declaring one more INFO key; c2 declaring it and
                                   using it
  comment_c1.vcf                   c1 whose header holds ##GatherVcfs.comment=old
  ooo_c1.vcf                       the c1 shard with its records in reverse order
  inputs.list                      c1.vcf, a blank line, c2.vcf (absolute paths)
  relative.list                    the same as paths relative to `out`
"""
import gzip
import struct
import zlib
from pathlib import Path

from vcf_shards import build_shards

EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf_block(data, level=5):
    """One BGZF block of `data` (at most 65280 bytes)."""
    deflate = zlib.compressobj(level, zlib.DEFLATED, -15)
    payload = deflate.compress(data) + deflate.flush()
    size = 18 + len(payload) + 8
    head = bytes.fromhex("1f8b08040000000000ff060042430200") + struct.pack("<H", size - 1)
    return head + payload + struct.pack("<II", zlib.crc32(data), len(data))


def split(text):
    lines = text.splitlines(keepends=True)
    return ("".join(l for l in lines if l.startswith("#")),
            [l for l in lines if not l.startswith("#")])


def build(out):
    out = Path(out)
    files = dict(build_shards(out))
    files = {name: path for name, path in files.items() if not name.endswith(".tbi")}
    c1_head, c1 = split((out / "c1.vcf").read_text())
    c2_head, c2 = split((out / "c2.vcf").read_text())

    def write(name, text):
        (out / name).write_text(text)
        files[name] = out / name

    calls = c1 + c2
    half = len(calls) // 2
    write("gather_a.vcf", c1_head + "".join(calls[:half]))
    write("gather_b.vcf", c1_head + "".join(calls[half:]))
    write("late_c1.vcf", c1_head + "".join(c1[len(c1) // 2:]))
    late = (out / "late_c1.vcf").read_text().encode()
    (out / "late_c1.vcf.gz").write_bytes(bgzf_block(c1_head.encode())
                                         + bgzf_block(late[len(c1_head.encode()):])
                                         + EOF_BLOCK)
    files["late_c1.vcf.gz"] = out / "late_c1.vcf.gz"

    (out / "plaingz_c2.vcf.gz").write_bytes(gzip.compress((out / "c2.vcf").read_bytes(), mtime=0))
    files["plaingz_c2.vcf.gz"] = out / "plaingz_c2.vcf.gz"
    c2_gz = (out / "c2.vcf.gz").read_bytes()
    assert c2_gz.endswith(EOF_BLOCK)
    for name, data in (("cut_c2.vcf.gz", c2_gz[:-10]), ("noeof_c2.vcf.gz", c2_gz[:-28])):
        (out / name).write_bytes(data)
        files[name] = out / name
    (out / "emptyblock_c2.vcf.gz").write_bytes(bgzf_block(c2_head.encode()) + EOF_BLOCK
                                               + bgzf_block("".join(c2).encode()) + EOF_BLOCK)
    files["emptyblock_c2.vcf.gz"] = out / "emptyblock_c2.vcf.gz"

    write("long_c2.vcf", c2_head.replace("ID=c2,length=3000", "ID=c2,length=3001") + "".join(c2))
    write("nolength_c2.vcf", c2_head.replace("ID=c2,length=3000", "ID=c2") + "".join(c2))
    write("swapped_c2.vcf", c2_head.replace("\tS1\tS2\tS3", "\tS2\tS1\tS3") + "".join(c2))
    write("nocontigs_c1.vcf", "".join(l for l in c1_head.splitlines(keepends=True)
                                      if not l.startswith("##contig")) + "".join(c1))
    write("unk_c2.vcf", c2_head + "".join("cX" + l[2:] for l in c2))
    xx = '##INFO=<ID=XX,Number=1,Type=Integer,Description="Extra">\n'
    write("extra_c1.vcf", c1_head.replace("#CHROM", xx + "#CHROM") + "".join(c1))
    extra = ["\t".join(f if i != 7 else ("XX=1" if f == "." else f + ";XX=1")
                       for i, f in enumerate(l.split("\t"))) for l in c2]
    write("extra_c2.vcf", c2_head.replace("#CHROM", xx + "#CHROM") + "".join(extra))
    write("comment_c1.vcf", c1_head.replace("#CHROM", "##GatherVcfs.comment=old\n#CHROM")
          + "".join(c1))
    write("ooo_c1.vcf", c1_head + "".join(reversed(c1)))
    write("inputs.list", f"{out / 'c1.vcf'}\n\n  {out / 'c2.vcf'}  \n")
    write("relative.list", "c1.vcf\n\nc2.vcf\n")
    return files
