"""Write tests/data/flow: the committed flow BAMs of wave W34 (CollectQualityYieldMetricsFlow).

`flow.bam` is the main case, `norg.bam` (a record with no `RG`), `illumina.bam` (a read group that
is not a flow platform) and `tpunsigned.bam` (`tp` as `B:C`, which Picard refuses) the three
errors of the golden suite. The records come from `tests/concordance/flow_bams.py`, which holds
what each record plants. Run `python3 tests/data/make_flow_fixtures.py [OUT]`."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "concordance"))

import flow_bams  # noqa: E402

STEMS = ["flow", "norg", "illumina", "tpunsigned"]


def write(out):
    return flow_bams.write_some(out, STEMS)


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "tests" / "data" / "flow"
    for name, path in sorted(write(out).items()):
        print(f"{name}\t{path.stat().st_size}")
