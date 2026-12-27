"""The program list of the installed Picard against the committed fixture.

`picard -h` prints every program Picard 3.5.0 registers under "Available
Programs", grouped, one per line, in ANSI colour, on standard error, and
exits 1. This script runs it once through the Picard queue (`picard_env`, so
no second JVM runs beside another harness call), drops the colour codes,
takes each program name, and compares the sorted names with
`tests/data/picard_3_5_0_programs.txt`:

    python3 tests/concordance/picard_programs.py           # exit 1 on a difference
    python3 tests/concordance/picard_programs.py --write   # rewrite the fixture

`crates/cli/tests/registration.rs` (`registry_matches_picard_3_5_0_program_list`)
compares the fixture with `TOOLS`, so the registry is held to Picard's own
list, and this script holds the fixture to the installed `picard`.
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path

from run_picard import picard_env

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "tests" / "data" / "picard_3_5_0_programs.txt"
ANSI = re.compile(r"\x1b\[[0-9;]*m")
PROGRAM = re.compile(r"^    ([A-Z][A-Za-z0-9]+)\s")
HEADER = "# Program names of `picard -h` (Picard 3.5.0), sorted; written by tests/concordance/picard_programs.py --write.\n"


def parse(text):
    """The sorted program names of `picard -h` text, colour codes removed."""
    text = ANSI.sub("", text)
    if "Available Programs:" not in text:
        raise ValueError("no 'Available Programs:' line in the picard -h output")
    names = {m.group(1) for line in text.splitlines() if (m := PROGRAM.match(line))}
    return sorted(names)


def listed():
    """The program names `picard -h` prints, through the Picard queue."""
    done = subprocess.run(["picard", "-h"], env=picard_env(), capture_output=True, text=True)
    return parse(done.stdout + done.stderr)


def read_fixture(path=FIXTURE):
    return [line for line in path.read_text().splitlines() if line and not line.startswith("#")]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="rewrite the fixture")
    args = parser.parse_args(argv)
    names = listed()
    if args.write:
        FIXTURE.write_text(HEADER + "".join(name + "\n" for name in names))
        print(f"{FIXTURE.relative_to(ROOT)}: {len(names)} programs")
        return 0
    fixture = read_fixture()
    only_picard = sorted(set(names) - set(fixture))
    only_fixture = sorted(set(fixture) - set(names))
    if only_picard or only_fixture:
        print(f"picard -h lists {len(names)} programs, the fixture {len(fixture)}", file=sys.stderr)
        print(f"only in picard -h: {only_picard}", file=sys.stderr)
        print(f"only in the fixture: {only_fixture}", file=sys.stderr)
        return 1
    print(f"picard -h: {len(names)} programs, equal to {FIXTURE.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
