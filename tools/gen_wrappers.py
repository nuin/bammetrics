#!/usr/bin/env python3
"""Write the workflow wrappers of BAMmetrics from its tool listing.

Reads integrations/tools.json (the bytes of `bammetrics tools --format json`)
and tools/wrappers/verbs.toml, and writes Nextflow, Snakemake, Galaxy, WDL and
CWL wrappers under integrations/. Each system is a module
tools/wrappers/<system>.py with `generate(model) -> {relative path: text}`.
With --check nothing is written: the output is made in a temporary directory
and compared with the files on disk.
"""

from __future__ import annotations

import argparse
import importlib
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from wrappers import common  # noqa: E402

SYSTEMS = ("nextflow", "snakemake", "galaxy", "wdl", "cwl")


def available(systems: list[str]) -> list[str]:
    """The systems asked for that have a module."""
    return [s for s in systems if (HERE / "wrappers" / f"{s}.py").exists()]


def produce(model: common.Model, systems: list[str]) -> dict[str, str]:
    files: dict[str, str] = {}
    for system in available(systems):
        module = importlib.import_module(f"wrappers.{system}")
        for path, text in module.generate(model).items():
            if path in files:
                raise ValueError(f"two systems write {path}")
            if not path.startswith(f"{system}/"):
                raise ValueError(f"{system} writes {path}, outside {system}/")
            files[path] = text
    return files


def produce_links(model: common.Model, systems: list[str]) -> dict[str, str]:
    """Symbolic links a module asks for through `links(model) -> {path: relative target}`."""
    found: dict[str, str] = {}
    for system in available(systems):
        module = importlib.import_module(f"wrappers.{system}")
        for path, target in getattr(module, "links", lambda model: {})(model).items():
            if not path.startswith(f"{system}/"):
                raise ValueError(f"{system} links {path}, outside {system}/")
            found[path] = target
    return found


def is_generated(path: Path) -> bool:
    if path.is_symlink():
        return False
    try:
        with path.open(encoding="utf-8") as f:
            head = [next(f, "") for _ in range(5)]
    except (OSError, UnicodeDecodeError):
        return False
    return any(common.GENERATED_MARK in line for line in head)


def stale(out: Path, systems: list[str], keep: set[str]) -> list[str]:
    """Generated files under out/<system>/ the generator did not write this time."""
    elsewhere = common.generated_elsewhere(out)
    found = []
    for system in systems:
        base = out / system
        if not base.is_dir():
            continue
        for p in sorted(base.rglob("*")):
            rel = p.relative_to(out).as_posix()
            if (
                p.is_file()
                and not p.is_symlink()
                and rel not in keep
                and rel not in elsewhere
                and is_generated(p)
            ):
                found.append(rel)
    return found


def write_links(out: Path, links: dict[str, str]) -> None:
    for rel, target in links.items():
        path = out / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.is_symlink() and os.readlink(path) == target:
            continue
        if path.is_symlink() or path.exists():
            path.unlink()
        path.symlink_to(target)


def write_all(out: Path, files: dict[str, str]) -> None:
    for rel, text in files.items():
        path = out / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        data = text.encode("utf-8")
        if not path.exists() or path.read_bytes() != data:
            path.write_bytes(data)


def prune(out: Path, paths: list[str]) -> None:
    for rel in paths:
        (out / rel).unlink()
        parent = (out / rel).parent
        while parent != out and parent.is_dir() and not any(parent.iterdir()):
            parent.rmdir()
            parent = parent.parent


def first_difference(
    out: Path,
    files: dict[str, str],
    systems: list[str],
    links: dict[str, str] | None = None,
) -> str | None:
    for rel, target in sorted((links or {}).items()):
        path = out / rel
        if not path.is_symlink() or os.readlink(path) != target:
            return rel
    for rel in sorted(files):
        path = out / rel
        if not path.exists() or path.read_bytes() != files[rel].encode("utf-8"):
            return rel
    extra = stale(out, systems, set(files))
    return extra[0] if extra else None


def same_listing(binary: Path, listing: Path) -> bool:
    """The binary's `tools --format json` equals the committed listing, byte for byte but the
    commit field: the commit that stores the file is always a later one than the build's."""
    made = subprocess.run(
        [str(binary), "tools", "--format", "json"], capture_output=True, check=True
    ).stdout
    blank = lambda b: re.sub(rb'"commit": "[0-9a-f]*"', b'"commit": null', b)  # noqa: E731
    return blank(made) == blank(listing.read_bytes())


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument(
        "--listing", type=Path, default=ROOT / "integrations" / "tools.json"
    )
    ap.add_argument("--table", type=Path, default=HERE / "wrappers" / "verbs.toml")
    ap.add_argument("--out", type=Path, default=ROOT / "integrations")
    ap.add_argument("--system", choices=[*SYSTEMS, "all"], default="all")
    ap.add_argument(
        "--check",
        action="store_true",
        help="regenerate to a temporary directory and compare; exit 1 on a difference",
    )
    ap.add_argument(
        "--check-listing",
        type=Path,
        metavar="BINARY",
        help="compare the listing with BINARY's `tools --format json` (the commit field aside) and exit",
    )
    args = ap.parse_args(argv)
    if args.check_listing:
        if same_listing(args.check_listing, args.listing):
            print("gen_wrappers: the listing matches the binary")
            return 0
        print(
            f"gen_wrappers: {args.listing} differs from `{args.check_listing} tools --format json`",
            file=sys.stderr,
        )
        return 1
    systems = list(SYSTEMS) if args.system == "all" else [args.system]
    try:
        model = common.load(args.listing, args.table)
        files = produce(model, systems)
        links = produce_links(model, systems)
    except (OSError, ValueError, KeyError) as e:
        print(f"gen_wrappers: {e}", file=sys.stderr)
        return 2
    if args.check:
        with tempfile.TemporaryDirectory() as tmp:
            write_all(Path(tmp), files)
            diff = first_difference(args.out, files, systems, links)
        if diff:
            print(
                f"gen_wrappers --check: {diff} differs from a fresh run",
                file=sys.stderr,
            )
            return 1
        print(f"gen_wrappers --check: {len(files)} files and {len(links)} links match")
        return 0
    old = stale(args.out, systems, set(files))
    write_all(args.out, files)
    write_links(args.out, links)
    prune(args.out, old)
    print(
        f"gen_wrappers: wrote {len(files)} files and {len(links)} links, removed {len(old)}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
