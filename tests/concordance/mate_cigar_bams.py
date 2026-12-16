"""Inputs of the mate-cigar concordance tests (wave W24), under
`tests/corpus/out/mate_cigar/`.

    python3 tests/concordance/mate_cigar_bams.py

`build_all()` returns name to path:

* the `markdup_bams.build_all` BAMs as written, in `markdup/` (every pair
  carries MC; a mate-unmapped pair's unmapped end has none, which
  SKIP_PAIRS_WITH_NO_MATE_CIGAR=false refuses);
* `markdup_no_mate_unmapped`: `markdup` without the templates whose
  primary ends are one mapped and one unmapped, so every record with a
  mapped mate carries MC and SKIP_PAIRS_WITH_NO_MATE_CIGAR=false passes;
* `foundation`, `t1`, `t2`, `t3`, `exome`: the corpus BAMs through
  `samtools sort -n`, `samtools fixmate -m` and `samtools sort`, so every
  record with a mapped mate carries MC.

A file is reused while its `.stamp.json` holds the same key: the SHA-256 of
its source and of the scripts that make it.
"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CORPUS = ROOT / "tests" / "corpus" / "out"
OUT = CORPUS / "mate_cigar"
SOURCES = {
    "foundation": CORPUS / "foundation" / "corpus.bam",
    "t1": CORPUS / "t1.bam",
    "t2": CORPUS / "t2.bam",
    "t3": CORPUS / "t3.bam",
    "exome": CORPUS / "exome" / "exome.bam",
}


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cached(target, key, make):
    """`make(target)` unless `target` and its stamp hold `key`."""
    stamp = target.with_name(target.name + ".stamp.json")
    if target.exists() and stamp.exists() and json.loads(stamp.read_text()) == key:
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    stamp.unlink(missing_ok=True)
    make(target)
    stamp.write_text(json.dumps(key, sort_keys=True))
    return target


def run(cmd):
    subprocess.run([str(c) for c in cmd], check=True)


def fixmate(source, target):
    tmp = target.with_suffix(".byname.bam")
    fixed = target.with_suffix(".fixed.bam")
    run(["samtools", "sort", "-n", "--no-PG", "-o", tmp, source])
    run(["samtools", "fixmate", "-m", "--no-PG", tmp, fixed])
    run(["samtools", "sort", "--no-PG", "-o", target, fixed])
    tmp.unlink()
    fixed.unlink()


def without_mate_unmapped(source, target):
    """Drop every record of a template whose primary ends are one mapped and
    one unmapped."""
    with pysam.AlignmentFile(source, "rb") as reader:
        mixed = set()
        for record in reader:
            if record.is_secondary or record.is_supplementary or not record.is_paired:
                continue
            if record.is_unmapped != record.mate_is_unmapped:
                mixed.add(record.query_name)
    with pysam.AlignmentFile(source, "rb") as reader, \
            pysam.AlignmentFile(str(target), "wb", header=reader.header) as writer:
        for record in reader:
            if record.query_name not in mixed:
                writer.write(record)


def markdup_inputs():
    from markdup_bams import build_all as build_markdup
    scripts = [HERE / "markdup_bams.py", HERE / "asm_bams.py", Path(__file__)]
    key = {"scripts": [sha256(p) for p in scripts]}
    out = OUT / "markdup"
    marker = out / "markdup.bam"
    names = out / "names.json"

    def make(_target):
        bams = build_markdup(out)
        names.write_text(json.dumps({k: str(v) for k, v in bams.items()}, sort_keys=True))

    cached(marker, key, make)
    # names.json holds the paths of the checkout that wrote it; take the file names.
    bams = {k: out / Path(v).name for k, v in json.loads(names.read_text()).items()}
    bams["markdup_no_mate_unmapped"] = cached(
        out / "markdup_no_mate_unmapped.bam",
        {"source": sha256(bams["markdup"]), "script": sha256(Path(__file__))},
        lambda target: without_mate_unmapped(str(bams["markdup"]), target))
    return bams


def corpus_inputs():
    bams = {}
    for name, source in SOURCES.items():
        if not source.exists():
            continue
        key = {"source": sha256(source), "script": sha256(Path(__file__))}
        bams[name] = cached(OUT / f"{name}.bam", key, lambda target, s=source: fixmate(s, target))
    return bams


def build_all():
    return {**markdup_inputs(), **corpus_inputs()}


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    for key, path in build_all().items():
        print(key, path)
