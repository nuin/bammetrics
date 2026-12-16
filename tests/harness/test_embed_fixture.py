"""The language fixture (bindings/fixture/README.md) through ctypes: the
reference every language binding repeats. Skipped without the library."""

import ctypes
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

REPO = Path(os.environ.get("BAMMETRICS_REPO", Path(__file__).resolve().parents[2]))
CLI = Path(os.environ.get("BAMMETRICS_CLI", REPO / "target/release/bammetrics"))
_LIBS = [REPO / "target/release/libbammetrics_embed.dylib", REPO / "target/release/libbammetrics_embed.so"]
LIB = Path(os.environ["BAMMETRICS_LIB"]) if "BAMMETRICS_LIB" in os.environ else next((p for p in _LIBS if p.exists()), _LIBS[0])
GENERATOR = REPO / "bindings/fixture/make_big_sam.py"

pytestmark = pytest.mark.skipif(not (LIB.exists() and CLI.exists()), reason="no release library or CLI")


@pytest.fixture(scope="module")
def lib():
    lib = ctypes.CDLL(str(LIB))
    for name in ("bm_chain", "bm_read_table", "bm_wait", "bm_version"):
        getattr(lib, name).restype = ctypes.c_void_p
    lib.bm_start.restype = ctypes.c_void_p
    lib.bm_start.argtypes = [ctypes.c_char_p]
    lib.bm_wait.argtypes = [ctypes.c_void_p]
    lib.bm_cancel.argtypes = [ctypes.c_void_p]
    lib.bm_job_free.argtypes = [ctypes.c_void_p]
    lib.bm_free.argtypes = [ctypes.c_void_p]
    lib.bm_read_table.argtypes = [ctypes.c_char_p]
    lib.bm_chain.argtypes = [ctypes.c_char_p] * 3
    return lib


def take(lib, pointer):
    text = ctypes.string_at(pointer).decode()
    lib.bm_free(pointer)
    return json.loads(text)


def snapshot(directory):
    """Name to bytes, the `# Started on:` lines dropped."""
    seen = {}
    for path in sorted(directory.iterdir()):
        data = path.read_bytes()
        seen[path.name] = b"\n".join(l for l in data.split(b"\n") if not l.startswith(b"# Started on:"))
    return seen


def clear(directory):
    for path in directory.iterdir():
        path.unlink()


def chain_cli(directory):
    prefix = directory / "s"
    bam = REPO / "tests/data/markdup.bam"
    subprocess.run(
        [str(CLI), "chain", str(bam), "-o", str(prefix), "+", "mark-duplicates", "+", "insert-size",
         "+", "quality-yield", "+", "write", f"{prefix}.marked.bam", "--index"],
        check=True, cwd=REPO, capture_output=True,
    )
    return prefix


def test_chain_equals_cli(lib, tmp_path):
    prefix = chain_cli(tmp_path)
    expected = snapshot(tmp_path)
    assert sorted(expected) == ["s.insert_size_metrics", "s.marked.bai", "s.marked.bam",
                                "s.marked.duplication_metrics", "s.quality_yield_metrics"]
    clear(tmp_path)
    steps = ["mark-duplicates", "insert-size", "quality-yield",
             {"verb": "write", "options": {"output": f"{prefix}.marked.bam", "index": True}}]
    reply = take(lib, lib.bm_chain(str(REPO / "tests/data/markdup.bam").encode(),
                                   json.dumps(steps).encode(), json.dumps({"output": str(prefix)}).encode()))
    assert reply["ok"], reply
    assert snapshot(tmp_path) == expected
    assert len(expected) == 5


def test_read_table_equals_convert(lib, tmp_path):
    prefix = chain_cli(tmp_path)
    metrics = next(p for p in tmp_path.iterdir() if p.name.endswith("insert_size_metrics"))
    reply = take(lib, lib.bm_read_table(str(metrics).encode()))
    assert reply["ok"], reply
    out = subprocess.run([str(CLI), "convert", str(metrics), "--format", "json", "-o", "-"],
                         check=True, cwd=REPO, capture_output=True).stdout
    assert reply["rows"] == json.loads(out)


def test_cancel_from_a_second_thread(lib, tmp_path):
    sam = tmp_path / "big.sam"
    subprocess.run([sys.executable, str(GENERATOR), str(sam)], check=True)
    out = tmp_path / "out"
    out.mkdir()
    call = json.dumps({"call": "chain", "args": [str(sam), ["mark-duplicates", "quality-yield"],
                                                 {"output": str(out / "s")}]})
    job = lib.bm_start(call.encode())
    replies = []
    waiter = threading.Thread(target=lambda: replies.append(lib.bm_wait(job)))
    waiter.start()
    time.sleep(0.1)
    lib.bm_cancel(job)
    waiter.join(30)
    assert not waiter.is_alive()
    first = take(lib, replies[0])
    again = take(lib, lib.bm_wait(job))
    lib.bm_job_free(job)
    assert first["ok"] is False
    assert first["exit_code"] == 130
    assert first["error"]["kind"] == "cancelled"
    assert list(out.iterdir()) == []
    assert again == first
