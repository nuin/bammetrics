"""Write tests/data/mendelian: the fixtures of the golden cases and the cli tests of
FindMendelianViolations (wave W18), from tests/concordance/mendelian_vcfs.py with 40
random sites.

  trio.vcf, trio.vcf.gz (+ .tbi)   the hand-written sites and 40 random ones
  no_pl.vcf.gz                     a de novo candidate without PL
  families.ped                     F1 trio, F2 siblings, F3 with samples the VCF lacks
  present.ped                      F1 and F2 only
  founders.ped                     F1 with the parents on founder rows

Run from the repository root (needs bgzip and tabix):
python3 tests/data/make_mendelian_fixtures.py
"""
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "mendelian"
sys.path.insert(0, str(HERE.parent / "concordance"))

from mendelian_vcfs import build  # noqa: E402

KEPT = ["trio.vcf", "trio.vcf.gz", "trio.vcf.gz.tbi", "no_pl.vcf.gz", "families.ped",
        "present.ped", "founders.ped"]


def main():
    OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        build(Path(tmp), seed=18, fill=40)
        for name in KEPT:
            shutil.copyfile(Path(tmp) / name, OUT / name)


if __name__ == "__main__":
    main()
