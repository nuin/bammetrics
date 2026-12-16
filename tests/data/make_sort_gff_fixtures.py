"""Write tests/data/sort_gff: the fixtures of SortGff (crates/core/src/sort_gff).

Picard 3.5.0's own test files (testdata/picard/annotation/SortGff at tag 3.5.0,
MIT licence, copied as they are): basic.*, child.*, parent.*, standard.dict,
reverse.dict. Each `*.unsorted.gff3` sorts to its `*.sorted.gff3`.

The synthetic GFF3 cases of spec-SortGff section 12 come from
tests/concordance/liftover_inputs.py (GFF, seeded) plus the spill-key cases
below; each is written here under its name.

With --picard it also runs Picard 3.5.0 SortGff through the queue
(run_picard.picard_env) on every synthetic case, at the default
nRecordsInMemory and at nRecordsInMemory=1, and writes

  expected/<stem>.gff3      OUTPUT at the default, when Picard succeeds
  expected/<stem>.n1.gff3   OUTPUT at nRecordsInMemory=1, when Picard succeeds
  expected/<stem>.<dictionary>.gff3  OUTPUT with SD= the dictionary
  expected/errors.tsv       case, setting and the first line of each exception,
                            this directory written <dir>

crates/core/src/sort_gff/tests.rs requires the same bytes, or a failure whose
message holds Picard's.

Run from the repository root: python3 tests/data/make_sort_gff_fixtures.py [--picard]
"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "sort_gff"
sys.path.insert(0, str(HERE.parent / "concordance"))

import liftover_inputs  # noqa: E402

V, F = liftover_inputs.V, liftover_inputs.feature

# Keys that decode to `=`, `%`, `%41`, `,` or a tab: written raw by Gff3Writer,
# so a spilled run reads them back changed or fails.
EXTRA = {
    "keys_eq.gff3": V + F(b"c1", 1, 5, b"a%3Db=1") + F(b"c1", 2, 5, b"x=1") + F(b"c1", 3, 5, b"y=1"),
    "keys_pct.gff3": V + F(b"c1", 1, 5, b"a%25=1") + F(b"c1", 2, 5, b"x=1") + F(b"c1", 3, 5, b"y=1"),
    "keys_pct41.gff3": V + F(b"c1", 1, 5, b"a%2541=1") + F(b"c1", 2, 5, b"x=1") + F(b"c1", 3, 5, b"y=1"),
    "keys_comma.gff3": V + F(b"c1", 1, 5, b"a%2Cb=1") + F(b"c1", 2, 5, b"x=1") + F(b"c1", 3, 5, b"y=1"),
    "keys_tab.gff3": V + F(b"c1", 1, 5, b"a%09b=1") + F(b"c1", 2, 5, b"x=1") + F(b"c1", 3, 5, b"y=1"),
    "hi.gff3": V + F(b"c1", 113982, 113990, b"ID=a") + F(b"c1", 5, 9, b"ID=b") + F(b"c1", 7, 9, b"ID=c"),
}

# Inputs sorted with a SEQUENCE_DICTIONARY: expected/<stem>.<dictionary>.gff3.
DICT_CASES = (("dd.gff3", "dd.dict"), ("basic.unsorted.gff3", "standard.dict"), ("basic.unsorted.gff3", "reverse.dict"))

SETTINGS = (("", []), (".n1", ["nRecordsInMemory=1"]))


def cases():
    out = dict(liftover_inputs.GFF)
    out.update(EXTRA)
    return out


def first_exception(stderr):
    for line in stderr.splitlines():
        if line.startswith("Exception in thread"):
            return line.split(" ", 4)[-1]
    return "?"


def write_picard(names):
    from run_picard import picard_env

    expected = OUT / "expected"
    expected.mkdir(exist_ok=True)
    errors = []
    env = picard_env()
    with tempfile.TemporaryDirectory() as tmp:
        for name in names:
            stem = name.removesuffix(".gff3")
            for suffix, args in SETTINGS:
                out = Path(tmp) / f"{stem}{suffix}.gff3"
                run = subprocess.run(["picard", "SortGff", f"I={OUT / name}", f"O={out}", *args],
                                     capture_output=True, text=True, env=env)
                if run.returncode == 0:
                    (expected / out.name).write_bytes(out.read_bytes())
                else:
                    message = first_exception(run.stderr).replace(str(OUT), "<dir>")
                    errors.append(f"{name}\t{suffix or 'default'}\t{message}\n")
        for name, dictionary in DICT_CASES:
            out = Path(tmp) / f"{name.removesuffix('.gff3')}.{dictionary}.gff3"
            run = subprocess.run(["picard", "SortGff", f"I={OUT / name}", f"O={out}", f"SD={OUT / dictionary}"],
                                 capture_output=True, text=True, env=env)
            if run.returncode != 0:
                raise SystemExit(run.stderr)
            (expected / out.name).write_bytes(out.read_bytes())
    (expected / "errors.tsv").write_text("".join(errors))


def main():
    OUT.mkdir(exist_ok=True)
    (OUT / "dd.dict").write_text(liftover_inputs.DD_DICT)
    names = []
    for name, text in cases().items():
        (OUT / name).write_bytes(text)
        names.append(name)
    if "--picard" in sys.argv[1:]:
        write_picard(names)
    for path in sorted(OUT.rglob("*")):
        print(path.relative_to(HERE.parent.parent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
