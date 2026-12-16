"""Write tests/data/vcf_combine: the fixtures of the golden cases of
CombineGenotypingArrayVcfs (wave W18).

  well_0.vcf, well_1.vcf   one arrays site list (array_vcfs.records, seed 11, 4 sites per
                           contig) cut into samples A1 and B2, B1 (each file its own
                           sample-specific header lines)
  well_0.vcf.gz ...        the same, bgzip with a .tbi
  wells.list               well_1.vcf.gz then well_0.vcf.gz, paths from the repository
                           root, a blank line between
  short.vcf                well_0.vcf with its last record cut
  nocontigs.vcf            well_0.vcf without its ##contig lines

Run from the repository root (needs pysam): python3 tests/data/make_combine_arrays_fixtures.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "vcf_combine"
sys.path.insert(0, str(HERE.parent / "concordance"))

from combine_arrays_inputs import cohort  # noqa: E402


def main():
    OUT.mkdir(exist_ok=True)
    paths = cohort(OUT, "well", 11, [["A1"], ["B2", "B1"]], per_contig=4)
    rel = OUT.relative_to(HERE.parent.parent)
    (OUT / "wells.list").write_text(f"{rel}/well_1.vcf.gz\n\n{rel}/well_0.vcf.gz\n")
    lines = paths[0].read_text().splitlines(keepends=True)
    (OUT / "short.vcf").write_text("".join(lines[:-1]))
    (OUT / "nocontigs.vcf").write_text(
        "".join(line for line in lines if not line.startswith("##contig")))


if __name__ == "__main__":
    main()
