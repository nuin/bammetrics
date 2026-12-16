# E5 Embedding Rules Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Wave E5 (0.34.5): the Python module survives `fork`, `spawn` and `forkserver` before and after use, a fork test proves it on macOS and Linux, and `docs/embedding.md` states the in-process rules with shell examples that read the JSON outputs.

**Architecture:** One fix in `crates/py` (each call that releases the GIL runs its body on a fresh OS thread joined with `pthread_join`, so the calling thread's parker is never used), one Python test module, one Linux runner script, docs. No change to `crates/core` or `crates/cli` behaviour; golden records change only by the version string.

**Tech Stack:** Rust (PyO3 `detach`), Python `multiprocessing`, pytest, Docker linux/arm64, jq.

**Spec:** `docs/superpowers/specs/2026-11-25-embedding-design.md` section 5.4 and the E5 row of section 6. Research facts: `.superpowers/sdd/2026-12-01-e5-embedding-rules/research.json` (copy of the research run of 2026-12-01).

## Global Constraints

- Version 0.34.5 everywhere the 0.34.4 string is a version (ED11).
- Exit check (spec section 6, E5): "Fork test passes under `fork`, `spawn` and `forkserver`. A `multiprocessing` stand-in for RQ runs a chain."
- ED9: the owner's pipeline stays on the CLI subprocess. The Python module is documented for notebooks and for runners that call it after the fork.
- No new runtime dependency in `crates/py` or the wheel. `psutil` is not a dependency: count threads with `/bin/ps -M -p PID` on macOS and `/proc/self/task` on Linux.
- No GitHub Actions run used as a test loop, no CI job added.
- Docker runs use the pinned digests in `scripts/release.env` (`PYTHON_311_IMAGE`, `PYTHON_314_IMAGE`), linux/arm64 only. No Docker Desktop restart.
- Commit messages carry no AI reference.

## Review Focus

1. A parent that ran a chain, then forks (RQ's work-horse shape): measured 10 to 12 crashes in 16 to 20 runs on macOS before the fix (SIGTRAP, libdispatch "crashed on child side of fork pre-exec" in `std::thread::park`). Expected: 20 of 20 pass after the fix; else the fork row is documented as unsupported on macOS with the cause. Test in Task 2.
2. A `multiprocessing.Pool(4)` under `fork` in a parent that already ran a chain: measured a hang (`TimeoutError` at 60 s). Expected: 4 equal outputs. Test in Task 2.
3. A Rust panic reaching Python: PyO3 raises `pyo3_runtime.PanicException`, a `BaseException`, so `except Exception` misses it. Expected: the docs say so, with the catch line. Task 3.
4. A shell script reading manifest 2 after `--resume`: a skipped step has `status: ok` and `skipped: true`. Expected: the example reads both. Task 3.
5. Ctrl-C during an in-process call: the module installs no signal handler, so registered temp files stay until the call returns. Expected: the docs say so and point long jobs to the CLI. Task 3.

---

### Task 1: Version 0.34.5

**Files:**
- Modify: `Cargo.toml` (workspace version and the internal path dependency versions), `Cargo.lock`, `CHANGELOG.md` (heading `## 0.34.5` with a one-line placeholder Task 3 fills), `tests/harness/test_gen_wrappers.py` (the 0.34.4 strings), `integrations/` (regenerated), `tests/golden` and `tests/report` (regenerated), `CLAUDE.md` and `docs/integrations.md` where 0.34.4 names the current version.

**Interfaces:**
- Produces: version 0.34.5 for Tasks 2 and 3.

- [ ] **Step 1:** Set 0.34.5, `cargo build --release`, `make golden-update`, `UPDATE_REPORT=1 cargo test -p bammetrics-report`, refresh `integrations/tools.json` from the new binary and run `python3 tools/gen_wrappers.py` (its `--check` mode must then pass).
- [ ] **Step 2:** Check `git diff --stat tests/golden tests/report integrations` holds version lines and PDF sizes only (`git diff -U0 | grep '^[-+]' | grep -v 0.34` shows nothing but PDF sizes and diff headers).
- [ ] **Step 3:** Gates: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`, `make harness-test`, `python3 tools/gen_wrappers.py --check`.
- [ ] **Step 4:** Commit `chore: version 0.34.5`.

### Task 2: Fork-safe calls and the fork test

**Files:**
- Create: `crates/py/src/fresh_thread.rs`, `tests/python/test_fork.py`, `scripts/fork-check-linux.sh`
- Modify: `crates/py/src/lib.rs`, `verbs.rs`, `chain.rs`, `doctor.rs` (each `detach` site: 17 listed in research.json), `Makefile` (target `fork-check`)

**Interfaces:**
- Consumes: Task 1 version.
- Produces: `fresh_thread::run<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T` (panics in `f` resume on the caller, so PyO3 still raises `PanicException`); `make fork-check` (macOS run of `test_fork.py`, then `scripts/fork-check-linux.sh`); the test names below, which Task 3 cites in the docs.

- [ ] **Step 1: Write the failing test** `tests/python/test_fork.py`, one helper `run_chain(out_dir)` = `bm.chain("tests/data/insert_size.bam", [bm.step("insert_size")], output=Path(out_dir) / "s")`, outputs compared after dropping `# Started on` lines, every child under a 60 s timeout:
  - `test_import_starts_no_thread`: OS thread count of the process is the same before and after `import bammetrics`, and the same after a chain call at `threads` 1, 4 and 8.
  - `test_child_after_import[fork|spawn|forkserver]`: parent imports only, child runs the chain, output equals a reference run.
  - `test_child_after_use[fork|spawn|forkserver]`: parent runs a chain first, then a child does; `fork` repeats 20 times, every child exits 0.
  - `test_pool_after_use[fork|spawn|forkserver]`: parent runs a chain, then `Pool(4).map` runs 4 chains into 4 directories, all equal, under `get(60)`.
  - `fork` cases are skipped where `multiprocessing.get_all_start_methods()` lacks them. Nothing else is skipped.
- [ ] **Step 2:** Run `make python-test` (or `.venv/bin/pytest tests/python/test_fork.py -q` after `maturin develop --release`). Expected: `test_child_after_use[fork]` and `test_pool_after_use[fork]` fail on macOS (SIGTRAP or timeout).
- [ ] **Step 3: Implement `fresh_thread::run`** with `std::thread::Builder::new().name("bammetrics-call").stack_size(16 << 20).spawn(f)` and `JoinHandle::join` (pthread_join, no park on the caller); `std::panic::resume_unwind` on a panic. Wrap the body of every `detach` closure: `py.detach(|| fresh_thread::run(move || ...))`, moving owned arguments in (clone a borrowed one). A closure that borrows Python-owned data gets the data copied first.
- [ ] **Step 4:** Rerun Step 2. Expected: all pass on macOS. If `test_child_after_use[fork]` still fails in any of 3 full runs, stop the fix there: keep `fresh_thread` only if it lowers the crash count, mark the two macOS `fork`-after-use tests `xfail(strict=True, reason=...)` with the measured count, and report it as DONE_WITH_CONCERNS.
- [ ] **Step 5: Linux.** `scripts/fork-check-linux.sh`: build the aarch64 manylinux wheel with `maturin build --release --zig --target aarch64-unknown-linux-gnu` (the E3 tooling), then in `PYTHON_311_IMAGE` and `PYTHON_314_IMAGE` (`--platform linux/arm64`, repository mounted read-only at its own path, a writable tmp dir) install the wheel with `pytest`, and run `pytest tests/python/test_fork.py -q`. Expected: all pass, no xfail on Linux. Record counts per image in the report.
- [ ] **Step 6:** Gates: `make python-test` (full suite, no new failure), `cargo clippy --workspace --all-targets -- -D warnings`, `make fork-check`, `bash -n scripts/fork-check-linux.sh`.
- [ ] **Step 7:** Commit `fix: run each Python call on its own thread so a forked child can run BAMmetrics` and `test: fork, spawn and forkserver before and after use`.

### Task 3: Embedding rules, shell examples, docs

**Files:**
- Create: `docs/examples/embedding.sh` (every shell example, runnable end to end with `set -euo pipefail` against `BAMMETRICS=${BAMMETRICS:-target/release/bammetrics}` in a temp dir), `tests/harness/test_embedding_examples.py`
- Modify: `docs/embedding.md` (new section "In-process use" replacing the line "The in-process library (E5 to E7) follows."; new section "Shell examples"), `docs/python.md` (fork and panic paragraphs beside "Threads and the GIL"), `docs/superpowers/specs/2026-11-25-embedding-design.md` (row "Fork after use": cause rewritten to the measured libdispatch abort and the fix, one line), `CHANGELOG.md` (0.34.5 entry), `CLAUDE.md` (one sentence on `fresh_thread.rs` and `test_fork.py`), `README.md` only if it states the fork rule.

**Interfaces:**
- Consumes: Task 2 test names and its measured macOS and Linux results (from its report).

- [ ] **Step 1: Write the failing test** `tests/harness/test_embedding_examples.py`: skipped when `target/release/bammetrics` is absent; else runs `bash docs/examples/embedding.sh` and asserts exit 0; and asserts every fenced `sh` block in the "Shell examples" section of `docs/embedding.md` appears verbatim in `docs/examples/embedding.sh` (so the doc cannot drift from what runs).
- [ ] **Step 2:** Run `make harness-test`. Expected: the new test fails (file missing).
- [ ] **Step 3: Examples.** `docs/examples/embedding.sh` holds, each with its expected output in a comment, using only `tests/data/insert_size.bam` (it has no `@RG`, so no `mark-duplicates`):
  - version gate: `"$BAMMETRICS" --version --json | jq -e '.version | split(".") | map(tonumber) >= [0,34,5]'`;
  - tool list and count: `tools --format json | jq -r '.tools[].verb'`, `'.tools | length'` (77), taps by `.chain_role == "tap"`;
  - one verb: `help insert-size --format json | jq -c '{verb,class,chain_role}'`;
  - chain status: `chain BAM -o DIR/c --resume + insert-size + quality-yield` (chain options before the first `+`), then `jq -r '.steps[] | "\(.id)\t\(.status)\t\(.skipped)"' DIR/c.manifest.json`, run twice to show `skipped`;
  - verdict: `qc BAM -o DIR/q --preset generic`, `jq -r .status DIR/q.verdict.json`;
  - metrics JSON: `insert-size BAM -o DIR/m.txt --format picard,json`, `jq -c '{schema, columns: .columns[0:3]}' DIR/m.txt.json`;
  - events: `qc ... --format jsonl | jq -r .event | sort | uniq -c`.
- [ ] **Step 4: Rules.** "In-process use" in `docs/embedding.md`: a table of the five spec rules (Release the GIL, No threads at import, Fork after use, Cancel, Panic), each with the mechanism and the test or measurement that holds it (Task 2 test names, its macOS and Linux counts, the 17 GIL-releasing functions and the 3 that hold it); ED9 in two sentences; `PanicException` derives from `BaseException`, with `except BaseException` (or `pyo3_runtime.PanicException`) as the catch; the module installs no signal handler, so a killed call leaves `.tmp` files and spill directories and long jobs use the CLI; an out-of-memory kill takes the host down. `docs/python.md` gets the same fork and panic facts in short form with a link.
- [ ] **Step 5:** Spec row, CHANGELOG 0.34.5 (fix, test, docs, examples), CLAUDE.md sentence.
- [ ] **Step 6:** Gates: `cargo build --release`, `make harness-test` (new test passes), `bash docs/examples/embedding.sh` exit 0, `make golden`.
- [ ] **Step 7:** Commit `docs: in-process rules and shell examples for embedding`.
