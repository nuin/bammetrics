#!/usr/bin/env python3
"""Write the 600,000-read coordinate-sorted SAM of the cancel fixture.

Same records as `big_sam` in crates/embed/tests/common/mod.rs.
Usage: make_big_sam.py PATH [READS]
"""
import sys

path = sys.argv[1]
reads = int(sys.argv[2]) if len(sys.argv) > 2 else 600_000
quality = "I" * 50
with open(path, "w", newline="\n") as out:
    out.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@RG\tID:rg1\tSM:s1\tLB:lib1\tPU:fc1.1\n")
    for i in range(reads):
        position = 1 + i * 49_950 // reads
        bases = "".join("ACGT"[(i + b) % 4] for b in range(50))
        out.write(f"r{i}\t0\tchr1\t{position}\t60\t50M\t*\t0\t0\t{bases}\t{quality}\tRG:Z:rg1\n")
