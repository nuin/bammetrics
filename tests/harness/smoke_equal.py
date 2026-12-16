"""Compare a file the CLI wrote with the file a workflow wrapper wrote for the same input.

compare(cli_file, wrapper_file) returns the differences as a list of strings, empty when the two
are equal. A Picard metrics file is compared from its first `## METRICS CLASS` line to the end,
byte for byte: the lines before it hold the command line with the staged paths and the start
time. A BAM is compared as `samtools view -h` without its @PG lines. Any other file is compared
whole.

    python3 tests/harness/smoke_equal.py CLI_DIR WRAPPER_DIR NAME [NAME ...]

compares NAME in both directories, prints each difference and exits 1 when there is one.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

CLASS_MARK = b"## METRICS CLASS"


def _metrics_body(data: bytes) -> bytes | None:
    start = 0 if data.startswith(CLASS_MARK) else data.find(b"\n" + CLASS_MARK)
    if start < 0:
        return None
    return data[start:] if start == 0 else data[start + 1 :]


def _bam_text(path: Path) -> list[bytes]:
    done = subprocess.run(["samtools", "view", "-h", str(path)], capture_output=True, check=False)
    if done.returncode != 0:
        raise RuntimeError(f"samtools view -h {path}: {done.stderr.decode(errors='replace').strip()}")
    return [ln for ln in done.stdout.split(b"\n") if not ln.startswith(b"@PG")]


def _lines(name: str, left: list[bytes], right: list[bytes], unit: str) -> list[str]:
    found = []
    for number, (a, b) in enumerate(zip(left, right), 1):
        if a != b:
            found.append(f"{name}: differs at {unit} line {number}: {a[:120]!r} against {b[:120]!r}")
            break
    if not found and len(left) != len(right):
        found.append(f"{name}: {len(left)} lines against {len(right)}")
    return found


def compare(cli_file: Path, wrapper_file: Path) -> list[str]:
    cli_file, wrapper_file = Path(cli_file), Path(wrapper_file)
    name = cli_file.name
    for label, path in (("CLI", cli_file), ("wrapper", wrapper_file)):
        if not path.is_file():
            return [f"{name}: {label} file missing ({path})"]
    left, right = cli_file.read_bytes(), wrapper_file.read_bytes()
    if left[:2] == b"\x1f\x8b" and right[:2] == b"\x1f\x8b" and cli_file.suffix == ".bam":
        return _lines(name, _bam_text(cli_file), _bam_text(wrapper_file), "SAM")
    body_left, body_right = _metrics_body(left), _metrics_body(right)
    if body_left is not None or body_right is not None:
        if body_left is None or body_right is None:
            return [f"{name}: one file has no METRICS CLASS line"]
        if body_left == body_right:
            return []
        return _lines(name, body_left.split(b"\n"), body_right.split(b"\n"), "metrics (from the METRICS CLASS line)")
    return [] if left == right else [f"{name}: whole files differ ({len(left)} bytes against {len(right)})"]


def main(argv: list[str]) -> int:
    if len(argv) < 4:
        print(__doc__, file=sys.stderr)
        return 2
    cli_dir, wrapper_dir, names = Path(argv[1]), Path(argv[2]), argv[3:]
    bad = 0
    for name in names:
        found = compare(cli_dir / name, wrapper_dir / name)
        for line in found:
            print("DIFF " + line)
        if not found:
            print(f"equal {name}")
        bad += len(found)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
