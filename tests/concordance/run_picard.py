"""Write Picard reference metrics for every case in cases.py.

Usage: python tests/concordance/run_picard.py [--force]

Output: tests/corpus/out/picard/<case>.<metric>.txt (and <case>.<metric>.per_base.txt
for PER_BASE_COVERAGE cases), plus manifest.json that
records, per case, the Picard command and whether Picard wrote a file
(CollectInsertSizeMetrics writes none when no orientation is kept). A case
is rerun only when its BAM is newer than the manifest entry or --force is
given. Picard must be the pinned PICARD_VERSION.

CollectInsertSizeMetrics refuses to run without Rscript, so a no-op Rscript
in target/fakeR goes first on PATH; it is never asked to draw anything
useful because H=/dev/null.

Every Picard call of the harness takes its environment from picard_env(),
which also puts the queue shim of picard_lock.py on PATH: one Picard JVM runs
at a time on this machine, and JAVA_OPTS passes through to it.
"""
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

import picard_lock
from cases import CASES, METRICS, PICARD_DIR, PICARD_VERSION, ROOT

FAKE_R = ROOT / "target" / "fakeR"
QUEUE = ROOT / "target" / "picard-queue"
HERE = Path(__file__).parent
PICARD_JAR = os.environ.get("PICARD_JAR",
                            "/opt/homebrew/Cellar/picard-tools/3.5.0/libexec/picard.jar")
JAVA = os.environ.get("JAVA", "/opt/homebrew/opt/openjdk/bin/java")


def picard_env():
    """The environment of a Picard call: `picard` is the queue shim of
    picard_lock.py and `Rscript` a script that does nothing."""
    FAKE_R.mkdir(parents=True, exist_ok=True)
    picard_lock.write_script(FAKE_R / "Rscript", "#!/bin/sh\nexit 0\n")
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([str(picard_lock.shim(QUEUE)), str(FAKE_R), env["PATH"]])
    return env


def batch_command(batch, reset_fingerprint_random=False):
    """The JVM command line of `picard_batch` for the lines file `batch`."""
    opts = shlex.split(os.environ.get("JAVA_OPTS", "-Xmx8g"))
    flag = ["--reset-fingerprint-random"] if reset_fingerprint_random else []
    return [JAVA, *opts, "-cp", PICARD_JAR, str(HERE / "PicardBatch.java"), *flag, str(batch)]


def picard_batch(lines, tmp_path, cwd=None, reset_fingerprint_random=False):
    """Run each Picard command line of `lines` in one JVM under the queue lock
    (`PicardBatch.java`); return the exit codes, one per line. Each line is a
    class, then its arguments: a name with a dot is fully qualified
    (`picard.fingerprint.CheckFingerprint`), one without names a class of
    `picard.sam` (`DownsampleSam`). `cwd` is the directory the JVM runs in (relative
    paths of the lines resolve there). `reset_fingerprint_random` sets the static `Random(42)` of
    `FingerprintChecker` back to its seed before each `picard.fingerprint.` line, so a sampled
    line draws as a single Picard run does (`PicardBatch.java`)."""
    return picard_batch_logs(lines, tmp_path, cwd, reset_fingerprint_random)[0]


BATCH_MARK = "##PicardBatch line "


def picard_batch_logs(lines, tmp_path, cwd=None, reset_fingerprint_random=False):
    """`picard_batch`, returning the exit codes and each line's standard error:
    the text `PicardBatch.java` printed between its `##PicardBatch line N`
    marks, one string per line of `lines`."""
    batch = tmp_path / "batch.txt"
    batch.write_text("".join("\t".join(map(str, line)) + "\n" for line in lines))
    with picard_lock.held(["PicardBatch", str(batch)]):
        done = subprocess.run(batch_command(batch, reset_fingerprint_random),
                              capture_output=True, text=True, cwd=cwd)
    assert done.returncode == 0, done.stderr[-2000:]
    codes = [int(code) for code in done.stdout.split()]
    assert len(codes) == len(lines), done.stderr[-2000:]
    return codes, split_batch_log(done.stderr, len(lines))


def split_batch_log(stderr, count):
    """The standard error of a PicardBatch run cut at its line marks: `count`
    strings, the text after mark N and before mark N + 1 for each N."""
    logs = [[] for _ in range(count)]
    current = None
    for line in stderr.splitlines():
        if line.startswith(BATCH_MARK):
            current = int(line[len(BATCH_MARK):])
            continue
        if current is not None:
            logs[current].append(line)
    return ["\n".join(log) for log in logs]


def picard_version(env):
    out = subprocess.run(["picard", "CollectInsertSizeMetrics", "--version"],
                         capture_output=True, text=True, env=env)
    text = out.stdout + out.stderr
    for line in text.splitlines():
        if line.startswith("Version:"):
            return line.split(":", 1)[1].strip()
    raise SystemExit(f"cannot read the Picard version from: {text!r}")


def main():
    force = "--force" in sys.argv[1:]
    env = picard_env()
    version = picard_version(env)
    if version != PICARD_VERSION:
        raise SystemExit(f"Picard {version} found, the references are pinned to {PICARD_VERSION}")
    PICARD_DIR.mkdir(parents=True, exist_ok=True)
    manifest_path = PICARD_DIR / "manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    for case in CASES:
        metric = METRICS[case.metric]
        cmd = ["picard", metric.picard_tool, f"I={case.bam}", f"O={case.picard_txt}",
               *metric.picard_args, *case.picard_args, "VERBOSITY=ERROR", "QUIET=true"]
        if case.per_base:
            cmd.append(f"PER_BASE_COVERAGE={case.picard_per_base}")
        entry = manifest.get(case.id)
        if (not force and entry and entry["command"] == cmd[1:]
                and entry["bam_mtime"] == case.bam.stat().st_mtime_ns
                and (case.picard_txt.exists() or not entry["written"])
                and (not case.per_base or case.picard_per_base.exists())):
            continue
        case.picard_txt.unlink(missing_ok=True)
        if case.per_base:
            case.picard_per_base.unlink(missing_ok=True)
        subprocess.run(cmd, check=True, env=env, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        manifest[case.id] = {
            "command": cmd[1:],
            "picard_version": version,
            "bam_mtime": case.bam.stat().st_mtime_ns,
            "written": case.picard_txt.exists(),
        }
        print(f"{case.id}: {'written' if case.picard_txt.exists() else 'no file (as Picard does)'}")
        manifest_path.write_text(json.dumps(manifest, indent=2, default=str) + "\n")
    print(f"{len(CASES)} cases, Picard {version}, references in {PICARD_DIR}")


if __name__ == "__main__":
    main()
