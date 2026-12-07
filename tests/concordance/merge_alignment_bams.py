"""The aligned inputs of MarkIlluminaAdapters and MergeBamAlignment (wave W23), one
directory per corpus tier, built by Picard 3.5.0 and bwa.

    python3 tests/concordance/merge_alignment_bams.py [TIER ...]    # t1 t2 t3 by default

`build(tier)` writes `tests/corpus/out/merge_alignment/<tier>/`:

  ubam.bam             Picard RevertSam of `<tier>.bam`, `SORT_ORDER=queryname`, default options.
  adapters.bam         `adapter_reads.plant` of ubam.bam (seed 23, 30% of the templates).
  marked.bam           Picard MarkIlluminaAdapters of adapters.bam (`marked.metrics.txt`).
  reads.fastq          Picard SamToFastq of marked.bam, `CLIPPING_ATTRIBUTE=XT
                       CLIPPING_ACTION=2`, `INTERLEAVE=true` for a paired tier.
  aligned.bam          `bwa mem -M -t 4 -K 10000000 -p` of reads.fastq against the corpus
                       reference, as bwa writes it (unsorted); t3 is single end, so no `-p`.
  r1.aligned.bam,      for a paired tier: SamToFastq's first and second ends aligned alone
  r2.aligned.bam       (`READ1_ALIGNED_BAM`, `READ2_ALIGNED_BAM`).

A directory is reused while `stamp.json` holds the same key: the SHA-256 of the tier
BAM and of this script and `adapter_reads.py`, the bwa version and Picard's version.
Every Picard call goes through the queue (`run_picard.picard_env`).
"""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import adapter_reads
from run_picard import picard_env, picard_version

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CORPUS = ROOT / "tests" / "corpus" / "out"
REFERENCE = CORPUS / "reference.fa"
OUT = CORPUS / "merge_alignment"
TIERS = ("t1", "t2", "t3")
SINGLE_END = {"t3"}
BWA = ["bwa", "mem", "-M", "-t", "4", "-K", "10000000"]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bwa_version():
    text = subprocess.run(["bwa"], capture_output=True, text=True).stderr
    for line in text.splitlines():
        if line.startswith("Version:"):
            return line.split(":", 1)[1].strip()
    raise SystemExit(f"cannot read the bwa version from: {text!r}")


def key(tier, env):
    return {
        "tier_bam": sha256(CORPUS / f"{tier}.bam"),
        "script": sha256(Path(__file__)),
        "adapter_reads": sha256(HERE / "adapter_reads.py"),
        "bwa": bwa_version(),
        "picard": picard_version(env),
    }


def picard(env, tool, *args):
    subprocess.run(["picard", tool, *map(str, args), "VERBOSITY=ERROR", "QUIET=true"],
                   check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def align(fastq, out, paired):
    """bwa's SAM as a BAM in bwa's record order."""
    cmd = BWA + (["-p"] if paired else []) + [str(REFERENCE), str(fastq)]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL) as bwa:
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(out), "-"],
                       stdin=bwa.stdout, check=True)
        bwa.stdout.close()
        if bwa.wait() != 0:
            raise SystemExit(f"bwa failed on {fastq}")


def build(tier, force=False):
    env = picard_env()
    out = OUT / tier
    stamp = out / "stamp.json"
    want = key(tier, env)
    if not force and stamp.exists() and json.loads(stamp.read_text()) == want:
        return out
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    paired = tier not in SINGLE_END
    picard(env, "RevertSam", f"I={CORPUS / f'{tier}.bam'}", f"O={out / 'ubam.bam'}",
           "SORT_ORDER=queryname")
    adapter_reads.plant(out / "ubam.bam", out / "adapters.bam")
    picard(env, "MarkIlluminaAdapters", f"I={out / 'adapters.bam'}", f"O={out / 'marked.bam'}",
           f"M={out / 'marked.metrics.txt'}")
    clip = ["CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=2"]
    picard(env, "SamToFastq", f"I={out / 'marked.bam'}", f"FASTQ={out / 'reads.fastq'}", *clip,
           *(["INTERLEAVE=true"] if paired else []))
    align(out / "reads.fastq", out / "aligned.bam", paired)
    if paired:
        picard(env, "SamToFastq", f"I={out / 'marked.bam'}", f"FASTQ={out / 'r1.fastq'}",
               f"SECOND_END_FASTQ={out / 'r2.fastq'}", *clip)
        align(out / "r1.fastq", out / "r1.aligned.bam", False)
        align(out / "r2.fastq", out / "r2.aligned.bam", False)
    stamp.write_text(json.dumps(want, indent=1) + "\n")
    return out


def main(argv):
    force = "--force" in argv
    tiers = [a for a in argv if a != "--force"] or list(TIERS)
    for tier in tiers:
        print(build(tier, force))


if __name__ == "__main__":
    main(sys.argv[1:])
