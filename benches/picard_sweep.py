"""Time Picard 3.5.0 and BAMmetrics on the HG002 exome, tool by tool.

Usage:
    uv run --no-project python benches/picard_sweep.py [--data DIR] [--out DIR]
        [--only TOOL,TOOL] [--slow]

Each tool runs once through Picard and once through the BAMmetrics Picard face
with the same arguments, under /usr/bin/time -l (wall seconds, peak RSS). The
Picard run holds the Picard queue lock. Outputs are compared after each pair:
metrics files from their first `## METRICS CLASS` or `## HISTOGRAM` line on,
BAMs as the SHA-256 of `samtools view --no-PG` text (then deleted), other
files and standard output byte for byte, charts skipped. One row is appended
to OUT/results.jsonl per tool, so an interrupted sweep keeps its rows and a
rerun skips the tools already there.

Inputs in DATA (default ~/data/bammetrics-scale/exome): HG002.exome.bam with
its .bai, hs37d5.fa with .fai and .dict. The CollectHsMetrics targets are made
once into OUT/targets.interval_list: GIAB publishes no bait list beside this
BAM, so the targets are the merged runs of depth 20 or more at MAPQ 20.
"""
import argparse
import contextlib
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BAMMETRICS = Path(os.environ.get("BAMMETRICS_BIN") or ROOT / "target" / "release" / "bammetrics")
FAKE_R = ROOT / "target" / "fakeR"

sys.path.insert(0, str(ROOT / "tests" / "concordance"))
import picard_lock  # noqa: E402

CHARTS = (".pdf",)


def tools(bam, ref, targets, tmp):
    """(name, argv after the program name, expected exit code). `{out}` is the
    run's own output directory."""
    r = f"R={ref}"
    i = f"I={bam}"
    t = f"TMP_DIR={tmp}"
    return [
        ("CollectQualityYieldMetrics", [i, "O={out}/x.quality_yield_metrics"], 0),
        ("CollectAlignmentSummaryMetrics", [i, r, "O={out}/x.alignment_summary_metrics"], 0),
        ("CollectInsertSizeMetrics",
         [i, "O={out}/x.insert_size_metrics", "H={out}/x.insert_size.pdf"], 0),
        ("QualityScoreDistribution",
         [i, "O={out}/x.quality_distribution_metrics", "CHART={out}/x.qd.pdf"], 0),
        ("MeanQualityByCycle",
         [i, "O={out}/x.quality_by_cycle_metrics", "CHART={out}/x.qc.pdf"], 0),
        ("CollectBaseDistributionByCycle",
         [i, "O={out}/x.base_distribution_by_cycle_metrics", "CHART={out}/x.bd.pdf"], 0),
        ("CollectGcBiasMetrics",
         [i, r, "O={out}/x.gc_bias.detail_metrics", "S={out}/x.gc_bias.summary_metrics",
          "CHART={out}/x.gc.pdf"], 0),
        ("CollectMultipleMetrics", [i, r, "O={out}/x"], 0),
        ("CollectDuplicateMetrics", [i, "M={out}/x.duplicate_metrics"], 0),
        ("EstimateLibraryComplexity", [i, "O={out}/x.library_complexity_metrics", t], 0),
        ("CollectWgsMetrics", [i, r, "O={out}/x.wgs_metrics"], 0),
        ("CollectRawWgsMetrics", [i, r, "O={out}/x.raw_wgs_metrics"], 0),
        ("CollectHsMetrics",
         [i, r, f"BI={targets}", f"TI={targets}", "O={out}/x.hs_metrics"], 0),
        ("CollectSequencingArtifactMetrics", [i, r, "O={out}/x"], 0),
        ("CollectOxoGMetrics", [i, r, "O={out}/x.oxog_metrics"], 0),
        ("MarkDuplicates", [i, "O={out}/x.bam", "M={out}/x.duplicate_metrics", t], 0),
        ("SortSam", [i, "O={out}/x.bam", "SORT_ORDER=queryname", t], 0),
        ("ValidateSamFile", [i, "MODE=SUMMARY", "O={out}/x.validate.txt"], None),
        ("CheckDuplicateMarking", [i, "O={out}/x.bad_reads.txt", t], None),
        ("BuildBamIndex", [i, "O={out}/x.bai"], 0),
        ("BamIndexStats", [i], 0),
    ]


SLOW = [("CollectSamErrorMetrics", lambda bam, ref: [f"I={bam}", f"R={ref}", "O={out}/x"], 0)]


def env():
    FAKE_R.mkdir(parents=True, exist_ok=True)
    rscript = FAKE_R / "Rscript"
    rscript.write_text("#!/bin/sh\nexit 0\n")
    rscript.chmod(0o755)
    e = dict(os.environ)
    e["PATH"] = f"{FAKE_R}{os.pathsep}{e['PATH']}"
    return e


def timed(cmd, environ, log):
    """Exit code, wall seconds, peak RSS in MiB and standard output of one run."""
    lock = picard_lock.held(cmd) if cmd[0] == "picard" else contextlib.nullcontext()
    with lock:
        out = subprocess.run(["/usr/bin/time", "-l", *cmd], env=environ,
                             capture_output=True)
    err = out.stderr.decode(errors="replace")
    log.write_text(err)
    wall = float(re.search(r"([\d.]+) real", err).group(1))
    rss = int(re.search(r"(\d+)\s+maximum resident set size", err).group(1))
    return out.returncode, wall, rss / 2**20, out.stdout


def metrics_body(data):
    for marker in (b"## METRICS CLASS", b"## HISTOGRAM"):
        at = data.find(marker)
        if at >= 0:
            return data[at:]
    return None


def bam_digest(path):
    view = subprocess.Popen(["samtools", "view", "--no-PG", "-@", "4", str(path)],
                            stdout=subprocess.PIPE)
    h, records = hashlib.sha256(), 0
    for line in view.stdout:
        h.update(line)
        records += 1
    if view.wait():
        raise SystemExit(f"samtools view failed on {path}")
    return f"{records}:{h.hexdigest()}"


def compare(picard_dir, ours_dir):
    """Name of each output file and whether the two sides agree on it."""
    result = {}
    for p in sorted(picard_dir.iterdir()):
        if p.suffix in CHARTS or p.name.endswith(".log"):
            continue
        o = ours_dir / p.name
        if not o.exists():
            result[p.name] = "missing in bammetrics"
            continue
        if p.suffix == ".bam":
            dp, do = bam_digest(p), bam_digest(o)
            result[p.name] = "equal" if dp == do else f"differ {dp} {do}"
            p.unlink()
            o.unlink()
            continue
        a, b = p.read_bytes(), o.read_bytes()
        body_a = metrics_body(a)
        same = (body_a == metrics_body(b)) if body_a is not None else (a == b)
        result[p.name] = "equal" if same else "differ"
    for o in sorted(ours_dir.iterdir()):
        if o.suffix not in CHARTS and not o.name.endswith(".log") \
                and not (picard_dir / o.name).exists() and o.suffix != ".bam":
            result[o.name] = "missing in picard"
    return result


def make_targets(bam, ref, out):
    targets = out / "targets.interval_list"
    if targets.exists():
        return targets
    bed = out / "targets.bed"
    depth = subprocess.Popen(["samtools", "depth", "-Q", "20", str(bam)],
                             stdout=subprocess.PIPE, text=True)
    with bed.open("w") as f:
        contig, start, end = None, None, None
        for line in depth.stdout:
            c, pos, d = line.split("\t")
            pos = int(pos)
            if int(d) < 20:
                continue
            if c == contig and pos == end + 1:
                end = pos
                continue
            if contig is not None and end - start >= 49:
                f.write(f"{contig}\t{start - 1}\t{end}\n")
            contig, start, end = c, pos, pos
        if contig is not None and end - start >= 49:
            f.write(f"{contig}\t{start - 1}\t{end}\n")
    if depth.wait():
        raise SystemExit("samtools depth failed")
    subprocess.run([str(BAMMETRICS), "BedToIntervalList", f"I={bed}", f"O={targets}",
                    f"SD={ref.with_suffix('.dict')}"], check=True)
    return targets


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", type=Path,
                        default=Path.home() / "data" / "bammetrics-scale" / "exome")
    parser.add_argument("--out", type=Path,
                        default=Path.home() / "data" / "bammetrics-scale" / "sweep-1.7.0")
    parser.add_argument("--only", default="")
    parser.add_argument("--slow", action="store_true", help="add CollectSamErrorMetrics")
    args = parser.parse_args()
    bam, ref = args.data / "HG002.exome.bam", args.data / "hs37d5.fa"
    args.out.mkdir(parents=True, exist_ok=True)
    tmp = args.out / "tmp"
    tmp.mkdir(exist_ok=True)
    targets = make_targets(bam, ref, args.out)
    rows = tools(bam, ref, targets, tmp)
    if args.slow:
        rows += [(name, build(bam, ref), code) for name, build, code in SLOW]
    wanted = {n for n in args.only.split(",") if n}
    results = args.out / "results.jsonl"
    done = {json.loads(line)["tool"] for line in results.read_text().splitlines()} \
        if results.exists() else set()
    environ = env()
    for name, argv, expected in rows:
        if (wanted and name not in wanted) or name in done:
            continue
        row = {"tool": name}
        for side, exe in (("picard", "picard"), ("bammetrics", str(BAMMETRICS))):
            d = args.out / name / side
            d.mkdir(parents=True, exist_ok=True)
            for old in d.iterdir():
                old.unlink()
            cmd = [exe, name, *[a.replace("{out}", str(d)) for a in argv]]
            code, wall, rss, stdout = timed(cmd, environ, d / "time.log")
            (d / "stdout.txt").write_bytes(stdout)
            row[side] = {"exit": code, "wall_s": wall, "peak_mib": round(rss, 1)}
            print(f"{name} {side}: exit {code}, {wall:.1f} s, {rss:.0f} MiB", flush=True)
        p, o = args.out / name / "picard", args.out / name / "bammetrics"
        row["exit_equal"] = row["picard"]["exit"] == row["bammetrics"]["exit"]
        row["exit_expected"] = expected is None or row["picard"]["exit"] == expected
        row["files"] = compare(p, o)
        row["speedup"] = round(row["picard"]["wall_s"] / max(row["bammetrics"]["wall_s"], 0.01), 2)
        with results.open("a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"{name}: {row['speedup']}x, files {row['files']}", flush=True)


if __name__ == "__main__":
    main()
