#!/usr/bin/env python3
"""Write the bioconda recipe of a release into a directory.

    bioconda_recipe.py VERSION SRC_SHA256 URL OUT_DIR

meta.yaml comes from packaging/bioconda/meta.yaml.in, build.sh is copied beside it.
Exit 2 on a version or sha256 that is malformed.
"""

import re
import shutil
import sys
from pathlib import Path

PACKAGING = Path(__file__).resolve().parent.parent / "packaging" / "bioconda"


def die(message):
    print(f"bioconda_recipe.py: {message}", file=sys.stderr)
    sys.exit(2)


def main(argv):
    if len(argv) != 4:
        die("usage: bioconda_recipe.py VERSION SRC_SHA256 URL OUT_DIR")
    version, sha, url, out = argv
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        die(f"version {version!r} is not MAJOR.MINOR.PATCH")
    if not re.fullmatch(r"[0-9a-f]{64}", sha):
        die(f"sha256 {sha!r} is not 64 lower-case hex digits")
    if not re.fullmatch(r"(https://|file:///)[^\s'\"{}]+", url):
        die(f"url {url!r} is not an https or file URL")
    text = (PACKAGING / "meta.yaml.in").read_text()
    for key, value in (("@VERSION@", version), ("@URL@", url), ("@SHA256@", sha)):
        text = text.replace(key, value)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "meta.yaml").write_text(text)
    shutil.copyfile(PACKAGING / "build.sh", out / "build.sh")
    (out / "build.sh").chmod(0o755)


if __name__ == "__main__":
    main(sys.argv[1:])
