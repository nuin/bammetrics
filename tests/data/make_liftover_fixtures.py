"""Write tests/data/liftover: the W19 fixtures of the chain reader and GFF3 codec
(crates/core/src/liftover, crates/core/src/gff3) and of the golden cases of
LiftOverIntervalList, LiftoverVcf, ExtractSequences, NormalizeFasta and SortGff.
The inputs come from tests/concordance/liftover_inputs.py (seeded).

  src.fa, tgt.fa (+ .fai, .dict)  the source and target references
  chain.txt, chain.txt.gz, chain_crlf.txt, chain_missing.txt, bad_int.txt
  in.interval_list, zero_block.interval_list
  a.gff3, h.gff3, dd.gff3, dd.dict, ws.gff3, b_fail.gff3

With --picard it also writes, through the Picard queue (run_picard.picard_env),
Picard 3.5.0's LiftOverIntervalList output for in.interval_list:

  picard_lifted.interval_list    OUTPUT (SD=tgt.dict, CHAIN=chain.txt)
  picard_rejected.interval_list  REJECT
  picard_lifted.log              the LiftOver and LiftOverIntervalList lines of
                                 each failed interval, level, class and message
                                 (the timestamp dropped)

crates/core/src/liftover/tests.rs lifts in.interval_list and requires Picard's
three files, log lines in Picard's order.

Run from the repository root: python3 tests/data/make_liftover_fixtures.py [--picard]
"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "liftover"
sys.path.insert(0, str(HERE.parent / "concordance"))

import liftover_inputs  # noqa: E402

CHAINS = ("chain.txt", "chain.txt.gz", "chain_crlf.txt", "chain_missing.txt", "bad_int.txt")
LISTS = ("in.interval_list", "zero_block.interval_list")
GFFS = ("a.gff3", "h.gff3", "dd.gff3", "ws.gff3", "b_fail.gff3")


def write_picard():
    from run_picard import picard_env

    with tempfile.TemporaryDirectory() as tmp:
        lifted, rejected = Path(tmp) / "lifted.interval_list", Path(tmp) / "rejected.interval_list"
        run = subprocess.run(
            ["picard", "LiftOverIntervalList", f"I={OUT / 'in.interval_list'}", f"O={lifted}",
             f"SD={OUT / 'tgt.dict'}", f"CHAIN={OUT / 'chain.txt'}", f"REJECT={rejected}"],
            capture_output=True, text=True, env=picard_env())
        if run.returncode not in (0, 1) or not lifted.exists():
            raise SystemExit(run.stderr)
        (OUT / "picard_lifted.interval_list").write_bytes(lifted.read_bytes())
        (OUT / "picard_rejected.interval_list").write_bytes(rejected.read_bytes())
        kept = []
        for line in run.stderr.splitlines():
            parts = line.split("\t", 3)
            if len(parts) == 4 and parts[0] in ("INFO", "WARNING") and parts[2] in ("LiftOver", "LiftOverIntervalList"):
                message = parts[3]
                if message and not message.startswith(("Lifting over", "Liftover Complete")):
                    kept.append(f"{parts[0]}\t{parts[2]}\t{message}\n")
        (OUT / "picard_lifted.log").write_text("".join(kept))


def main():
    OUT.mkdir(exist_ok=True)
    liftover_inputs.references(OUT)
    with tempfile.TemporaryDirectory() as tmp:
        chains = liftover_inputs.chains(tmp)
        for name in CHAINS:
            (OUT / name).write_bytes(chains[name].read_bytes())
        lists = liftover_inputs.interval_lists(tmp)
        for name in LISTS:
            (OUT / name).write_bytes(lists[name].read_bytes())
    liftover_inputs.gff_files(OUT, names=set(GFFS))
    if "--picard" in sys.argv[1:]:
        write_picard()
    for path in sorted(OUT.iterdir()):
        print(path.relative_to(HERE.parent.parent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
