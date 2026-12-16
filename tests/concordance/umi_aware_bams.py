"""Inputs of the UMI-aware duplicate marking concordance tests (wave W25),
under `tests/corpus/out/umi_aware/`.

    python3 tests/concordance/umi_aware_bams.py

`build_all()` returns name to path:

* `umi_main`: the `snvq_umi_bams.umi_main` BAM with the records that lack an
  `RX` tag dropped (the tool fails on a record without a UMI);
* `markdup_*`: the `markdup_bams.build_all` BAMs as `mate_cigar_bams` writes
  them (every record with a mapped mate carries `MC`), each with a template
  UMI on every record;
* `foundation`, `t1`, `t2`, `t3`, `exome`: the `mate_cigar_bams` corpora with
  a template UMI on every record.

The template UMI (`template_umi`) is the rule of the fuzz (docs/07 W25): six
bases from the SHA-256 of the template name, one template in 10 with one base
changed, one in 25 with an `N` in place of one base; both ends of a pair, and
every record of a template, carry the same text.

A file is reused while its `.stamp.json` holds the same key: the SHA-256 of
its source and of the scripts that make it.
"""
import hashlib
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mate_cigar_bams  # noqa: E402
import snvq_umi_bams  # noqa: E402
from mate_cigar_bams import CORPUS, cached, sha256  # noqa: E402

OUT = CORPUS / "umi_aware"


def template_umi(name):
    """The six-base UMI of a template."""
    d = hashlib.sha256(name.encode()).digest()
    umi = [("ACGT"[b & 3]) for b in d[:6]]
    if d[6] % 10 == 0:
        i = d[7] % 6
        umi[i] = "ACGT"[(("ACGT".index(umi[i])) + 1 + d[8] % 3) % 4]
    if d[9] % 25 == 0:
        umi[d[10] % 6] = "N"
    return "".join(umi)


def with_umis(source, target):
    """`source` with `RX` set to `template_umi` on every record."""
    with pysam.AlignmentFile(str(source), "rb") as reader, \
            pysam.AlignmentFile(str(target), "wb", header=reader.header) as writer:
        for record in reader:
            record.set_tag("RX", template_umi(record.query_name), "Z")
            writer.write(record)


def umi_main(target):
    built = snvq_umi_bams.build_all(OUT / "snvq")
    with pysam.AlignmentFile(str(built["umi_main"]), "rb") as reader, \
            pysam.AlignmentFile(str(target), "wb", header=reader.header) as writer:
        for record in reader:
            if record.has_tag("RX"):
                writer.write(record)


def build_all():
    scripts = [Path(__file__), HERE / "snvq_umi_bams.py"]
    built = {"umi_main": cached(
        OUT / "umi_main.bam", {"scripts": [sha256(p) for p in scripts]}, umi_main)}
    sources = {}
    for name, path in mate_cigar_bams.markdup_inputs().items():
        sources[name if name.startswith("markdup") else f"markdup_{name}"] = path
    sources.update(mate_cigar_bams.corpus_inputs())
    for name, source in sources.items():
        key = {"source": sha256(source), "script": sha256(Path(__file__))}
        built[name] = cached(OUT / f"{name}.bam", key,
                             lambda target, s=source: with_umis(s, target))
    return built


if __name__ == "__main__":
    for key, path in build_all().items():
        print(key, path)
