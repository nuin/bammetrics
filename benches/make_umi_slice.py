"""Write the scale input of the mate-cigar duplicate markers (benches/memgate.toml):
the chr20 to 22 exome slice after `samtools fixmate -m`, without the records
Simple and UmiAware cannot read, and with an `RX` UMI on every record.

Usage: make_umi_slice.py FIXMATE.bam OUT.bam   (needs pysam)

Drops each mapped paired record whose mapped mate left no `MC` tag (its mate lies
off the slice): Simple, UmiAware and `samtools fixmate` leave those records without
a mate CIGAR and the tools fail on them. Each template gets 6 bases from the MD5 of
its name, one base changed in 1 template of 20, so the duplicate sets hold UMIs at
edit distance 0 and 1.
"""
import hashlib
import sys
import time

import pysam


def main():
    src, dst = sys.argv[1], sys.argv[2]
    started = time.time()
    kept = dropped = 0
    with pysam.AlignmentFile(src, threads=4) as reader, \
            pysam.AlignmentFile(dst, "wb", header=reader.header, threads=4) as writer:
        for rec in reader:
            if rec.is_paired and not rec.mate_is_unmapped and not rec.is_unmapped and not rec.has_tag("MC"):
                dropped += 1
                continue
            d = hashlib.md5(rec.query_name.encode()).digest()
            umi = "".join("ACGT"[b & 3] for b in d[:6])
            if d[6] % 20 == 0:
                i = d[7] % 6
                umi = umi[:i] + "ACGT"[d[8] & 3] + umi[i + 1:]
            rec.set_tag("RX", umi, "Z")
            writer.write(rec)
            kept += 1
    print(kept, dropped, round(time.time() - started, 1))


if __name__ == "__main__":
    main()
