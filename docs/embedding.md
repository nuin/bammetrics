# Embedding BAMmetrics

A workflow engine or wrapper generator reads three things from the binary: a JSON listing of
every tool, an exit code table, and frozen JSON schemas for what the tools write. Layer 1
(this page) ships in 0.34.1. The release binaries, layer 2a, ship in 0.34.2
([release.md](release.md)). The Python wheels, the sdist, the bioconda recipe and the container
image (E3) ship in 0.34.3: they are built and checked locally and not published. The generated
workflow wrappers (layer 3, E4: Nextflow, Snakemake, Galaxy, WDL and CWL) ship in 0.34.4, described in
[integrations.md](integrations.md). The rules for calling the Python module in a process follow in [In-process use](#in-process-use), and shell examples in [Shell examples](#shell-examples).

## What a program reads

| Command | Prints |
|---|---|
| `bammetrics tools --format json` | The listing, schema `bammetrics.tools/1` ([tools-1.json](schema/tools-1.json)) |
| `bammetrics tools --format text` | Plain `tools`, a two-column text table |
| `bammetrics help VERB --format json` | One tool's entry from the listing |
| `bammetrics --version --json` | The `bammetrics` member: name, version, commit, features, schema names |

The listing has six members, in this order: `schema`, `bammetrics`, `exit_codes`, `tools`,
`verbs` and `recipes`. Each entry of `tools` (a registry tool) holds `verb`, `class`,
`summary`, `input`, `reads_stdin`, `files`, `writes`, `extensions`, `chain_role`, `options`
and `verb_options`. `options` is the tool's option table (a rejected option has `flag` and
`short` null; `names` also holds the verb's own spellings of an option). `verb_options` is the
verb's flags with no table row: `-o`, `--format`, `--sample`, `-@`, `-q`, `-v` and the like.
No flag or short is in two entries of one tool. `extensions` are the suffixes, dot
included, that a `files: prefix` verb appends to its `-o` prefix, one per file it writes
(`CollectMultipleMetrics`: those of every program; the program chosen by `PROGRAM` decides
which are written). `chain_role` is `transform`,
`tap`, `split`, `materialize` or `none`. `verbs` lists the 14 verbs with no registry row,
in this order: `qc`, `plan`, `check`, `report`, `convert`, `doctor`, `collect`, `chain`,
`recipes`, `config`, `tools`, `presets`, `help`, `completions`. Each entry has the keys
`name`, `about` and `options`; the options are read from the clap command. `help qc --format json` exits 2 and points to that array.
`recipes` lists the compiled-in recipes (`prep`, `qc-only`, `downsample`) as `name` and
`description`; recipe files in the user's config directory are not listed. Option defaults are
in the help text only.

The features member tells a workflow whether the binary has `pdf` and `parquet`. Plain
`--version` stays `bammetrics X.Y.Z`.

Example, the verbs of every chain tap:

```bash
bammetrics tools --format json | jq '.tools[] | select(.chain_role=="tap") | .verb'
```

## Exit codes

The listing carries the table in `exit_codes`; [docs/cli.md](cli.md) holds the full text.

| Code | Meaning | Nextflow | WDL |
|---|---|---|---|
| 0 | Done | success | success |
| 1 | Input unreadable or tool failed | fail, retry only on out-of-memory codes the engine sets | fail |
| 2 | Usage error, nothing ran | fail, never retry | fail |
| 10 | `--fail-on` reached | wrappers accept it as a result unless a `fail_on` input is set | `returnCodes: [0, 10, 11]` unless gated |
| 11 | Verdict incomplete | same as 10 | same as 10 |
| 100 | `CheckTerminatorBlock` found a `DEFECTIVE` file end | fail | fail |
| 129 | Interrupted by SIGHUP; partial outputs removed | fail, the engine killed the task | fail |
| 130 | Interrupted by SIGINT; partial outputs removed | fail, the engine killed the task | fail |
| 143 | Interrupted by SIGTERM; partial outputs removed | fail, the engine killed the task | fail |

A shell reports a signal as 128 plus its number (129, 130, 143). A parent that reads the raw
wait status, such as Python's `subprocess`, sees the signal itself: -1, -2, -15.

`qc` and `report` exit 0 on any verdict unless `--fail-on` is set, so a default wrapper never
fails a task on a bad sample. That suits a cohort run.

## Frozen schemas

A program may parse these documents. Each has a committed JSON Schema in `docs/schema`
([docs/formats.md](formats.md), "Frozen schemas").

| Schema | Written by |
|---|---|
| `bammetrics.metrics/1` ([metrics-1.json](schema/metrics-1.json)) | `--format json`, `--also json`, `convert` |
| `bammetrics.verdict/1` ([verdict-1.json](schema/verdict-1.json)) | `qc`, `report`, a chain's qc step |
| `bammetrics.manifest/1` ([manifest-1.json](schema/manifest-1.json)) | `qc` |
| `bammetrics.manifest/2` ([manifest-2.json](schema/manifest-2.json)) | `chain` that resumes, keeps a stream or ends in `qc` |
| events, version 1 ([events-1.json](schema/events-1.json)) | `qc --format jsonl`, `check --format jsonl` |
| `bammetrics.tools/1` ([tools-1.json](schema/tools-1.json)) | `tools --format json` |

A chain has no event stream. Per-step status is in manifest 2, one record per step.

## Resume

A chain that ends in `qc`, keeps a stream or runs with `--resume` writes `PREFIX.manifest.json`
(`bammetrics.manifest/2`). A rerun skips each step whose record matches and whose upstream
transforms were skipped. A task retried by the engine therefore redoes only what changed.
Details: [docs/chaining.md](chaining.md) sections 27 to 30.

## Python

`import bammetrics` gives the same tools as functions, `chain` and `step` for chains, and
`qc`, `check` and `report`. See [docs/python.md](python.md). `bammetrics.tools()` lists the
tools to Python callers only; a Nextflow or WDL author uses `tools --format json`.

## In-process use

The Python module is for notebooks and for runners that call it after the fork. A pipeline that must survive a crash, a kill or a timeout uses the CLI as a subprocess (decision ED9: the owner's pipeline stays on the CLI). Five rules hold, each with the test or measurement behind it.

| Rule | Mechanism | Held by |
|---|---|---|
| Release the GIL | 16 call sites release it while they read and write: `qc`, `check`, `report`, `collect` (2 sites), `chain`, `recipe`, `doctor`, the four typed functions, every generated per-tool function (1 site), `read_metrics`, `read_table` and `evaluate`. `step`, `tools` and `presets` hold it (they only build values). | Code audit of `crates/py/src` (16 `detach` sites, 3 functions without) |
| No threads at import | `import bammetrics` starts no thread. Every thread a call makes is joined before the call returns. | `test_import_starts_no_thread`: thread count equal before import, after import and after chains at `threads` 1, 4 and 8 (macOS and Linux) |
| Fork after use | Each GIL-free call runs its body on a new OS thread joined with `pthread_join` (`crates/py/src/fresh_thread.rs`). The calling thread never parks, so libdispatch has no parker to trip over in a forked child. Before the fix a child forked after a chain aborted with SIGTRAP on macOS ("crashed on child side of fork pre-exec"), and a `fork` pool hung. | `tests/python/test_fork.py`, 10 tests: `fork`, `spawn` and `forkserver`, child after import, child after use (20 `fork` children, all exit 0), a pool of 4 after use. macOS: 10 passed in 3 of 3 runs. Linux arm64, Python 3.11 and 3.14: 10 passed each. Before the fix on macOS: 2 failed, 8 passed. `make fork-check` runs the Linux images |
| Cancel | The module installs no signal handler. A Python process killed mid-call leaves its `.NAME.<pid>.<n>.<16 hex digits>.tmp` files and its `bammetrics-<purpose>.<pid>.<16 hex digits>` spill directories. `KeyboardInterrupt` is raised only when the call returns. | `docs/python.md`. Long jobs use the CLI, which removes both on SIGINT, SIGTERM and SIGHUP |
| Panic | PyO3 turns a Rust panic into `pyo3_runtime.PanicException`, which derives from `BaseException`, so `except Exception` does not catch it. Catch `BaseException` (or `pyo3_runtime.PanicException`). An abort (a krilla surface open in `report(pdf=True)`) and an out-of-memory kill end the host process. | PyO3 behaviour; no `catch_unwind` in `crates/py` |

```python
try:
    bammetrics.chain(bam, steps, output="out/s")
except BaseException as error:  # PanicException is not an Exception
    ...
```

A runner that forks a work-horse per job (RQ, `multiprocessing` under `fork`) may import and call the module in the parent. Under `spawn` and `forkserver` the child imports it afresh.

## Shell examples

`docs/examples/embedding.sh` runs every block below against `tests/data/insert_size.bam`, with `set -euo pipefail`, in a temporary directory. `tests/harness/test_embedding_examples.py` runs the script and checks that each block is in it word for word. The blocks use `jq`, `BAMMETRICS` (the binary, default `target/release/bammetrics`), `BAM` and `OUT` (a temporary directory). Expected output is in the comments.

A skipped step in manifest 2 has `status` `ok` and `skipped` `true`, so a script that gates on a rerun reads both fields (the chain block).

### Version gate

```sh
"$BAMMETRICS" --version --json | jq -e '.version | split(".") | map(tonumber) >= [0,34,5]'
# true
```

### Tool list and count

```sh
"$BAMMETRICS" tools --format json | jq -r '.tools[:3][].verb'
"$BAMMETRICS" tools --format json | jq '.tools | length'
"$BAMMETRICS" tools --format json | jq '[.tools[] | select(.chain_role == "tap")] | length'
# insert-size
# alignment-summary
# quality-yield
# 77
# 22
```

### One verb

```sh
"$BAMMETRICS" help insert-size --format json | jq -c '{verb,class,chain_role}'
# {"verb":"insert-size","class":"CollectInsertSizeMetrics","chain_role":"tap"}
```

### Chain status, run twice

```sh
for run in 1 2; do
  "$BAMMETRICS" chain "$BAM" -o "$OUT/c" --resume + insert-size + quality-yield > /dev/null 2>&1
  jq -r '.steps[] | "\(.id)\t\(.status)\t\(.skipped)"' "$OUT/c.manifest.json"
done
# run 1: insert-size@in  ok  false      quality-yield@in  ok  false
# run 2: insert-size@in  ok  true       quality-yield@in  ok  true
```

### Verdict

```sh
"$BAMMETRICS" qc "$BAM" -o "$OUT/q" --preset generic > /dev/null 2>&1
jq -r .status "$OUT/q.verdict.json"
# pass
```

### Metrics as JSON

```sh
"$BAMMETRICS" insert-size "$BAM" -o "$OUT/m.txt" --format picard,json > /dev/null 2>&1
jq -c '{schema, columns: .columns[0:3]}' "$OUT/m.txt.json"
# {"schema":"bammetrics.metrics/1","columns":["MEDIAN_INSERT_SIZE","MODE_INSERT_SIZE","MEDIAN_ABSOLUTE_DEVIATION"]}
```

### Events

```sh
"$BAMMETRICS" qc "$BAM" -o "$OUT/e" --preset generic --format jsonl 2> /dev/null | jq -r .event | sort | uniq -c
# 6 check, 1 done, 6 file, 1 start
```
