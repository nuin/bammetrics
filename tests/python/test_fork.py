"""Fork, spawn and forkserver before and after a call (docs/embedding.md).

Every child runs under a 60 s timeout. The module starts no thread at import,
and each call runs on a thread of its own that is joined before it returns,
so a forked child holds no lock a missing thread owned.
"""

import multiprocessing as mp
import os
import subprocess
import sys
from pathlib import Path

import pytest

import bammetrics as bm

BAM = Path(__file__).resolve().parents[2] / "tests" / "data" / "insert_size.bam"
TIMEOUT = 60
METHODS = ["fork", "spawn", "forkserver"]


def run_chain(out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    bm.chain(str(BAM), [bm.step("insert_size")], output=out / "s")


def read_outputs(out_dir):
    """Every file under out_dir, `# Started on` lines dropped, the directory as OUT."""
    found = {}
    for path in sorted(Path(out_dir).iterdir()):
        lines = path.read_text().replace(str(out_dir), "OUT").splitlines()
        found[path.name] = [l for l in lines if not l.startswith("# Started on")]
    return found


def child(out_dir):
    run_chain(out_dir)


def pool_job(out_dir):
    run_chain(out_dir)
    return str(out_dir)


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    """Made by a fresh interpreter, so the test process has not called the module."""
    out = tmp_path_factory.mktemp("reference")
    code = (
        "import sys\n"
        f"sys.path.insert(0, {str(Path(__file__).parent)!r})\n"
        "import test_fork\n"
        f"test_fork.run_chain({str(out)!r})\n"
    )
    done = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, timeout=TIMEOUT
    )
    assert done.returncode == 0, done.stderr
    return read_outputs(out)


def available(method):
    return method in mp.get_all_start_methods()


def context(method):
    if not available(method):
        pytest.skip(f"{method} is not a start method on this platform")
    return mp.get_context(method)


def run_child(ctx, out_dir):
    proc = ctx.Process(target=child, args=(str(out_dir),))
    proc.start()
    proc.join(TIMEOUT)
    if proc.is_alive():
        proc.kill()
        proc.join()
        pytest.fail(f"child still running after {TIMEOUT} s")
    assert proc.exitcode == 0, f"child exit code {proc.exitcode}"


def thread_count():
    if sys.platform == "linux":
        return len(os.listdir("/proc/self/task"))
    out = subprocess.run(
        ["/bin/ps", "-M", "-p", str(os.getpid())],
        capture_output=True,
        text=True,
        check=True,
        timeout=TIMEOUT,
    ).stdout
    return len(out.strip().splitlines()) - 1


def test_import_starts_no_thread(tmp_path):
    code = (
        "import os, subprocess, sys, tempfile\n"
        "from pathlib import Path\n"
        f"sys.path.insert(0, {str(Path(__file__).parent)!r})\n"
        "import test_fork as t\n"
        "before = t.thread_count()\n"
        "import bammetrics as bm\n"
        "after = t.thread_count()\n"
        "assert before == after, (before, after)\n"
        "for n in (1, 4, 8):\n"
        "    out = Path(tempfile.mkdtemp())\n"
        f"    bm.chain({str(BAM)!r}, [bm.step('insert_size')], output=out / 's', threads=n)\n"
        "    assert t.thread_count() == before, (n, t.thread_count(), before)\n"
    )
    done = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, timeout=TIMEOUT
    )
    assert done.returncode == 0, done.stderr


@pytest.mark.parametrize("method", METHODS)
def test_child_after_import(method, tmp_path, reference):
    ctx = context(method)
    run_child(ctx, tmp_path / "c")
    assert read_outputs(tmp_path / "c") == reference


@pytest.mark.parametrize("method", METHODS)
def test_child_after_use(method, tmp_path, reference):
    ctx = context(method)
    run_chain(tmp_path / "parent")
    for i in range(20 if method == "fork" else 1):
        run_child(ctx, tmp_path / f"c{i}")
        assert read_outputs(tmp_path / f"c{i}") == reference


@pytest.mark.parametrize("method", METHODS)
def test_pool_after_use(method, tmp_path, reference):
    ctx = context(method)
    run_chain(tmp_path / "parent")
    dirs = [tmp_path / f"p{i}" for i in range(4)]
    with ctx.Pool(4) as pool:
        done = pool.map_async(pool_job, [str(d) for d in dirs]).get(TIMEOUT)
    assert done == [str(d) for d in dirs]
    for d in dirs:
        assert read_outputs(d) == reference
