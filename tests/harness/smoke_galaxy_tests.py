"""Replace the <tests> of three generated Galaxy tools with the smoke cases.

    python3 tests/harness/smoke_galaxy_tests.py TOOLS_DIR

TOOLS_DIR is a copy of integrations/galaxy (links followed). Every output carries a `file=` name
that is the CLI's file name for the same case, so `planemo test --update_test_data` writes the
job's output under that name into test-data/, where scripts/wrapper-validators.sh smoke picks
it up. The generated tools are not edited: only the copy is.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

CASES = {
    "bammetrics_metrics.xml": """    <tests>
        <test expect_num_outputs="1">
            <conditional name="verb_cond">
                <param name="verb" value="insert-size"/>
                <param name="i_input" value="insert_size.bam" ftype="bam"/>
            </conditional>
            <output name="insert_size__insert_size_metrics" file="ins.insert_size_metrics"/>
        </test>
    </tests>
""",
    "bammetrics_sort_and_edit.xml": """    <tests>
        <test expect_num_outputs="1">
            <conditional name="verb_cond">
                <param name="verb" value="sort-sam"/>
                <param name="i_input" value="markdup.bam" ftype="bam"/>
                <param name="o_sort_order" value="coordinate"/>
            </conditional>
            <output name="sort_sam__bam" file="srt.bam" ftype="bam"/>
        </test>
    </tests>
""",
    "bammetrics_chain.xml": """    <tests>
        <test expect_num_outputs="1">
            <conditional name="verb_cond">
                <param name="verb" value="chain"/>
                <param name="i_input" value="insert_size.bam" ftype="bam"/>
                <param name="steps" value="insert-size quality-yield"/>
            </conditional>
            <output_collection name="chain__all" type="list">
                <element name="out.insert_size_metrics" file="chn.insert_size_metrics"/>
                <element name="out.quality_yield_metrics" file="chn.quality_yield_metrics"/>
            </output_collection>
        </test>
    </tests>
""",
}


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    root = Path(argv[1])
    for name, tests in CASES.items():
        path = root / name
        text = path.read_text(encoding="utf-8")
        new, count = re.subn(r"    <tests>.*?</tests>\n", lambda _: tests, text, count=1, flags=re.S)
        if count != 1:
            print(f"{name}: no <tests> block", file=sys.stderr)
            return 1
        path.write_text(new, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
