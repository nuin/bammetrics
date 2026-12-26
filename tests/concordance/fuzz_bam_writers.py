"""W40 1.0.0 differential fuzz gate on BAM writers (N=500 seeded random BAMs).

Draws N seeded random BAMs from `fuzz.random_spec`, batches all Picard 3.5.0
BAM-writer runs through `PicardBatch.java` under `picard_lock.held` (one JVM),
runs `bammetrics` in parallel, and compares every output BAM decoded record-by-record
via `compare.diff_bam` (plus metrics files where written).

Usage:
    .venv/bin/python tests/concordance/fuzz_bam_writers.py --seed 1 --n 500 --jobs 8
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).parent))

import fuzz  # noqa: E402
from cases import BAMMETRICS, ROOT  # noqa: E402
from compare import diff_bam  # noqa: E402
from run_picard import picard_batch_logs  # noqa: E402

SILENT = "VALIDATION_STRINGENCY=SILENT"

WRITERS = [
    ("MarkDuplicates", "picard.sam.markduplicates.MarkDuplicates", "raw"),
    ("SortSam", "picard.sam.SortSam", "raw"),
    ("CleanSam", "picard.sam.CleanSam", "raw"),
    ("AddOrReplaceReadGroups", "picard.sam.AddOrReplaceReadGroups", "raw"),
    ("FixMateInformation", "picard.sam.FixMateInformation", "raw"),
    ("SetNmMdAndUqTags", "picard.sam.SetNmMdAndUqTags", "raw"),
    ("RevertSam", "picard.sam.RevertSam", "raw"),
    ("MarkDuplicatesWithMateCigar", "picard.sam.markduplicates.MarkDuplicatesWithMateCigar", "mc"),
    ("SimpleMarkDuplicatesWithMateCigar", "picard.sam.markduplicates.SimpleMarkDuplicatesWithMateCigar", "mc"),
    ("UmiAwareMarkDuplicatesWithMateCigar", "picard.sam.markduplicates.UmiAwareMarkDuplicatesWithMateCigar", "umi"),
]


def extra_args(tool: str, fasta: Path, metrics_out: Path, rng: random.Random) -> list[str]:
    if tool == "MarkDuplicates":
        return [f"M={metrics_out}"]
    if tool == "SortSam":
        order = rng.choice(["coordinate", "queryname"])
        return [f"SO={order}"]
    if tool == "CleanSam":
        return []
    if tool == "AddOrReplaceReadGroups":
        return ["RGID=rg1", "RGLB=lib1", "RGPL=ILLUMINA", "RGPU=unit1", "RGSM=sm1"]
    if tool == "FixMateInformation":
        return ["ADD_MATE_CIGAR=true"]
    if tool == "SetNmMdAndUqTags":
        return [f"R={fasta}"]
    if tool == "RevertSam":
        return ["SANITIZE=false", "RESTORE_ORIGINAL_QUALITIES=true"]
    if tool == "MarkDuplicatesWithMateCigar":
        return [f"M={metrics_out}", "MINIMUM_DISTANCE=100"]
    if tool == "SimpleMarkDuplicatesWithMateCigar":
        return [f"M={metrics_out}"]
    if tool == "UmiAwareMarkDuplicatesWithMateCigar":
        return [f"M={metrics_out}", f"UMI_METRICS_FILE={metrics_out}.umi"]
    raise ValueError(tool)


# Why a run failed: the first pattern that matches the run's whole error text
# (Picard's log of the line, bammetrics' standard error; case-insensitive) names
# it. A both-err pair fails for the same reason when both sides get the same
# name; `other` never counts as the same reason. The patterns are the faults the
# seeded inputs reach (seed 1, N=20), each in Picard's words and bammetrics'.
REASONS = [
    ("no read group in the header",
     r'getReadGroup\(\)" is null|has no read group in the header|getLibrary\(\)" because'),
    ("read length differs from quality length",
     r"Mismatch between read length and quals length"),
    ("MINIMUM_DISTANCE too small for a clipped or long record",
     r"minimum distance|samRecordWithOrdinal with sufficiently large (clipping|code length)"),
    ("two first-of-pair records of one name",
     r"Found two records that are paired, not supplementary, and first of the pair"),
    ("UMIs of differing lengths", r"UMIs of differing lengths were found"),
]

JAVA_THROWABLE = re.compile(r"^(?:[\w$]+\.)+[\w$]*(?:Exception|Error)\b")


def error_line(text: str) -> str:
    """The line that says why a run failed: a Java exception line
    (`htsjdk.samtools.SAMFormatException: ...`), else the first `ERROR` line,
    else a `record #` line, else the first line with text."""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    for line in lines:
        if JAVA_THROWABLE.match(line):
            return line
    for line in lines:
        if "ERROR" in line:
            return line
    # A multi-line message Picard prints without its class (MarkDuplicatesWithMateCigar).
    for line in lines:
        if line.startswith("record #"):
            return line
    return lines[0] if lines else ""


def reason(text: str) -> str:
    for name, pattern in REASONS:
        if re.search(pattern, text, re.IGNORECASE):
            return name
    return "other"


def both_err(idx: int, picard_log: str, bammetrics_stderr: str) -> dict:
    """The record of a pair where both tools failed: each side's error line,
    its reason (from the whole error text), and whether the reasons agree."""
    p_reason, b_reason = reason(picard_log), reason(bammetrics_stderr)
    return {"idx": idx, "picard": error_line(picard_log)[:300],
            "bammetrics": error_line(bammetrics_stderr)[:300],
            "picard_reason": p_reason, "bammetrics_reason": b_reason,
            "same_reason": p_reason == b_reason != "other"}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--n", type=int, default=500)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--out", type=Path, default=ROOT / "target" / "fuzz_bam_writers")
    parser.add_argument("--keep", action="store_true", help="keep the run directory of a passing run")
    opts = parser.parse_args()

    out_root = opts.out / f"seed{opts.seed}_n{opts.n}"
    shutil.rmtree(out_root, ignore_errors=True)
    out_root.mkdir(parents=True, exist_ok=True)
    started = time.time()

    # 1. Generate all N random specs and BAM inputs in parallel.
    def gen_one(idx: int):
        rng = random.Random(opts.seed * 1_000_003 + idx)
        spec = fuzz.random_spec(rng)
        mc_spec = fuzz.mate_cigar_spec(spec)
        umi_spec = fuzz.umi_spec(mc_spec)
        ex_dir = out_root / f"{idx:05d}"
        raw_bam, raw_fa = fuzz.write_inputs(spec, ex_dir / "raw")
        mc_bam, mc_fa = fuzz.write_inputs(mc_spec, ex_dir / "mc")
        umi_bam, umi_fa = fuzz.write_inputs(umi_spec, ex_dir / "umi")
        # Ensure .fai exists beside raw_fa for SetNmMdAndUqTags
        subprocess.run(["samtools", "faidx", str(raw_fa)], check=True)
        return idx, len(spec.templates), {
            "raw": (raw_bam, raw_fa),
            "mc": (mc_bam, mc_fa),
            "umi": (umi_bam, umi_fa),
        }

    examples = []
    with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
        for item in pool.map(gen_one, range(opts.n)):
            examples.append(item)
    templates_total = sum(x[1] for x in examples)

    # 2. Build all Picard and bammetrics command invocations.
    tasks = []
    picard_lines = []
    for idx, _, inputs in examples:
        cmd_rng = random.Random(opts.seed * 7_919 + idx)
        ex_dir = out_root / f"{idx:05d}"
        for tool, fqcn, kind in WRITERS:
            bam, fa = inputs[kind]
            p_dir = ex_dir / "picard" / tool
            b_dir = ex_dir / "bammetrics" / tool
            p_dir.mkdir(parents=True, exist_ok=True)
            b_dir.mkdir(parents=True, exist_ok=True)
            p_out = p_dir / "out.bam"
            b_out = b_dir / "out.bam"
            p_met = p_dir / "out.metrics"
            b_met = b_dir / "out.metrics"
            seed_here = cmd_rng.randrange(1 << 30)
            p_extra = extra_args(tool, fa, p_met, random.Random(seed_here))
            b_extra = extra_args(tool, fa, b_met, random.Random(seed_here))
            picard_lines.append([
                fqcn, f"I={bam}", f"O={p_out}", SILENT, "QUIET=true", "VERBOSITY=ERROR", *p_extra
            ])
            bm_cmd = [str(BAMMETRICS), tool, f"I={bam}", f"O={b_out}", SILENT, *b_extra]
            tasks.append((idx, tool, p_out, b_out, p_met, b_met, bm_cmd))

    # 3. Run Picard in chunks via PicardBatch (one JVM per chunk under picard_lock).
    chunk_size = 500
    picard_codes: list[int] = []
    picard_logs: list[str] = []
    for start in range(0, len(picard_lines), chunk_size):
        chunk = picard_lines[start:start + chunk_size]
        batch_dir = out_root / f"batch_{start}"
        batch_dir.mkdir(parents=True, exist_ok=True)
        codes, logs = picard_batch_logs(chunk, batch_dir)
        picard_codes.extend(codes)
        picard_logs.extend(logs)

    # 4. Run bammetrics and compare in parallel.
    def eval_one(item):
        (idx, tool, p_out, b_out, p_met, b_met, bm_cmd), p_code, p_log = item
        res = subprocess.run(bm_cmd, capture_output=True, text=True)
        b_code = res.returncode
        if p_code != 0 and b_code != 0:
            return tool, "both-err", both_err(idx, p_log, res.stderr)
        if p_code != 0:
            return tool, "mismatch", f"idx={idx}: Picard failed ({p_code}), bammetrics succeeded"
        if b_code != 0:
            return tool, "mismatch", f"idx={idx}: bammetrics failed ({b_code}: {res.stderr.strip()[:160]}), Picard succeeded"
        if not p_out.exists() or not b_out.exists():
            return tool, "mismatch", f"idx={idx}: missing output BAM"
        problems = diff_bam(p_out, b_out)
        if problems:
            return tool, "mismatch", f"idx={idx}: {problems[0]}"
        if p_met.exists() != b_met.exists():
            return tool, "mismatch", f"idx={idx}: metrics presence differs"
        if p_met.exists():
            if fuzz.strip_headers(p_met.read_bytes()) != fuzz.strip_headers(b_met.read_bytes()):
                return tool, "mismatch", f"idx={idx}: metrics body differs"
        return tool, "agree", ""

    counts = {tool: {"agree": 0, "both-err": 0, "mismatch": 0, "both-err-same-reason": 0}
              for tool, _, _ in WRITERS}
    mismatches = []
    both_errs = []
    with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
        for tool, outcome, detail in pool.map(eval_one, zip(tasks, picard_codes, picard_logs)):
            counts[tool][outcome] += 1
            if outcome == "mismatch":
                mismatches.append((tool, detail))
            if outcome == "both-err":
                both_errs.append({"tool": tool, **detail})
                counts[tool]["both-err-same-reason"] += detail["same_reason"]

    elapsed = time.time() - started
    total_cmds = len(tasks)
    total_agree = sum(c["agree"] for c in counts.values())
    total_both = sum(c["both-err"] for c in counts.values())
    total_same = sum(c["both-err-same-reason"] for c in counts.values())
    print(f"seed {opts.seed}: {opts.n} examples, {templates_total} templates, "
          f"{total_cmds} commands ({total_agree} agree, {total_both} both-err "
          f"({total_same} for the same reason), {len(mismatches)} mismatch), {elapsed:.1f} s")
    for tool, c in sorted(counts.items()):
        print(f"  {tool}: {c['agree']} agree, {c['both-err']} both-err "
              f"({c['both-err-same-reason']} same reason), {c['mismatch']} mismatch")
    reasons = Counter((e["picard_reason"], e["bammetrics_reason"]) for e in both_errs)
    for (p_reason, b_reason), n in sorted(reasons.items(), key=lambda kv: -kv[1]):
        print(f"  both-err {n}: Picard {p_reason}, bammetrics {b_reason}")
    for tool, detail in mismatches[:20]:
        print(f"MISMATCH {tool}: {detail}")

    # Beside the run directory, so it outlives the removal of a passing run.
    summary = opts.out / f"seed{opts.seed}_n{opts.n}.summary.json"
    summary.write_text(json.dumps({
        "seed": opts.seed, "n": opts.n, "templates": templates_total,
        "seconds": round(elapsed, 1), "mismatches": len(mismatches), "tools": counts,
        "both_err": {"count": total_both, "same_reason": total_same,
                     "reasons": [{"picard": p, "bammetrics": b, "count": n}
                                 for (p, b), n in sorted(reasons.items(), key=lambda kv: -kv[1])],
                     "commands": both_errs},
    }, indent=2, sort_keys=True) + "\n")
    print(f"summary: {summary}")

    if not mismatches and not opts.keep:
        shutil.rmtree(out_root, ignore_errors=True)
    return 1 if mismatches else 0


if __name__ == "__main__":
    sys.exit(main())
