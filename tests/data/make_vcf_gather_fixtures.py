"""Write tests/data/vcf_gather: the fixtures of the golden cases of GatherVcfs (wave W17).

  c1.vcf, c2.vcf, c3.vcf   calls3.vcf of tests/concordance/variant_vcfs.py cut by contig
                           (113, 51 and 0 records; tests/concordance/vcf_shards.py)
  c1.vcf.gz ... c3.vcf.gz  the same, bgzip (header and records in separate blocks)
  shards.list              c2.vcf.gz then c1.vcf.gz, paths from the repository root, a
                           blank line between
  nocontigs.vcf            c1.vcf without its ##contig lines

Run from the repository root (needs pysam): python3 tests/data/make_vcf_gather_fixtures.py
"""
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "vcf_gather"
sys.path.insert(0, str(HERE.parent / "concordance"))

from vcf_shards import build_shards  # noqa: E402


def main():
    OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        shards = build_shards(Path(tmp))
        for contig in ("c1", "c2", "c3"):
            for name in (f"{contig}.vcf", f"{contig}.vcf.gz"):
                (OUT / name).write_bytes(shards[name].read_bytes())
    rel = OUT.relative_to(HERE.parent.parent)
    (OUT / "shards.list").write_text(f"{rel}/c2.vcf.gz\n\n{rel}/c1.vcf.gz\n")
    text = (OUT / "c1.vcf").read_text()
    (OUT / "nocontigs.vcf").write_text(
        "".join(line for line in text.splitlines(keepends=True)
                if not line.startswith("##contig")))


if __name__ == "__main__":
    main()
