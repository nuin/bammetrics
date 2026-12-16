"""Write tests/data/vcf_sort: the fixtures of the golden cases and cli tests of SortVcf
(wave W18).

  shuffled.vcf      300 records of tests/concordance/sort_inputs.py (seed 18) on c1, c2
                    and c3, out of order, places repeated; sample columns S3 S2 S1, so the
                    output columns move
  shuffled.vcf.gz   the same, bgzip
  part_a.vcf        the even records of shuffled.vcf
  part_b.vcf        the odd records: with part_a, records of one place in two inputs
  nocontigs.vcf     part_b.vcf without its ##contig lines
  ref.dict          the dictionary of the three contigs, c1 with AS:hg99

Run from the repository root (needs pysam): python3 tests/data/make_vcf_sort_fixtures.py
"""
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
OUT = HERE / "vcf_sort"
sys.path.insert(0, str(HERE.parent / "concordance"))

from sort_inputs import shuffled_lines  # noqa: E402
from variant_vcfs import CONTIGS, header  # noqa: E402

RECORDS = 300
SEED = 18
SAMPLES = ["S3", "S2", "S1"]


def write(name, lines):
    (OUT / name).write_text("\n".join(lines) + "\n")


def main():
    OUT.mkdir(exist_ok=True)
    head = header(SAMPLES)
    records = list(shuffled_lines(RECORDS, SEED))
    write("shuffled.vcf", head + records)
    pysam.tabix_compress(str(OUT / "shuffled.vcf"), str(OUT / "shuffled.vcf.gz"), force=True)
    write("part_a.vcf", head + records[0::2])
    write("part_b.vcf", head + records[1::2])
    write("nocontigs.vcf", [l for l in head if not l.startswith("##contig")] + records[1::2])
    dictionary = ["@HD\tVN:1.6"]
    for name, length in CONTIGS:
        assembly = "\tAS:hg99" if name == "c1" else ""
        dictionary.append(f"@SQ\tSN:{name}\tLN:{length}{assembly}")
    write("ref.dict", dictionary)


if __name__ == "__main__":
    main()
