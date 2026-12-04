"""Write the LiftoverVcf fixtures of tests/data/liftover (wave W19), beside the
references and chains of make_liftover_fixtures.py:

  calls.vcf, calls.vcf.gz  every record of tests/concordance/liftover_vcfs.py on s1 to s3:
                           both strands, left shifts, swaps, symbolic records, the four
                           reject reasons; samples S1 S2 S3
  missing.vcf              calls.vcf and a record on s3 past 300, which
                           chain_missing.txt lifts to t9 (no such contig in tgt.dict)

The golden cases (LIFTOVER_VCF_CASES), crates/cli/tests/liftover_vcf.rs and
crates/core/src/liftover_vcf/tests.rs read them.

Run from the repository root: python3 tests/data/make_liftover_vcf_fixtures.py
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "concordance"))

import liftover_vcfs as V  # noqa: E402


def main():
    out = HERE / "liftover"
    tgt = V.targets()
    rows = V.records(tgt)
    (out / "calls.vcf").write_text(V.text_of(rows))
    with open(out / "calls.vcf.gz", "wb") as compressed:
        subprocess.run(["bgzip", "-c", str(out / "calls.vcf")], stdout=compressed, check=True)
    missing = rows + [V.record("s3", 400, "to_t9", "A", "C")]
    (out / "missing.vcf").write_text(V.text_of(missing))


if __name__ == "__main__":
    main()
