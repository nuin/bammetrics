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
| `bammetrics.embed/1` ([embed-1.json](schema/embed-1.json)) | every call of the C library (Native library) |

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

## Native library

`libbammetrics` is the C library of `crates/embed` (0.34.7). It runs the tools, chains, `qc`, `check`, `report` and `read_table` of the command in your process. Every call takes JSON text and returns one JSON text, schema `bammetrics.embed/1` ([embed-1.json](schema/embed-1.json)). A reply is byte-equal to what the command writes: 569 of the 1,136 golden command forms run through the library in `crates/embed/tests/parity.rs`. 566 give the same exit code, standard output and files; the 3 chains that write standard output are refused with exit 2 (Rules for a host). The rest need a working directory, `TZ`, a config file, standard input or the PDF report.

The release tarball `libbammetrics-<version>-<target>.tar.gz` (targets `x86_64-unknown-linux-musl`, `aarch64-unknown-linux-musl`, `universal-apple-darwin`) holds `include/bammetrics.h` (C11, generated by cbindgen 0.29.4), `include/bammetrics.hpp` (C++17, header only), `lib/libbammetrics.a`, on macOS `lib/libbammetrics.dylib` (both slices, install name `@rpath/libbammetrics.dylib`) and `lib/pkgconfig/libbammetrics.pc`. A glibc shared library is not shipped yet. The header's `BM_ABI_VERSION` is 1; a new member in a reply does not change it, a changed signature does.

### Functions

| Function | Input | `rows` of the reply |
|---|---|---|
| `bm_version()` | none | the `--version --json` object |
| `bm_tools()` | none | the `tools-1` listing |
| `bm_run_tool(name, options_json)` | a registry tool by Picard name; an object of Picard keys to a string, number, boolean or array (the key repeated) | an array of `{path, metrics}`, one per file the tool wrote |
| `bm_chain(source, steps_json, options_json)` | as Python `chain`; `source` may be NULL when a plan file names it; a step is a verb or `{"verb": ..., "options": {...}}` | `{sample, prefix, manifest, stages, metrics}` |
| `bm_qc(argv_json)`, `bm_check(argv_json)`, `bm_report(argv_json)` | the verb's arguments as a JSON array of strings | the verdict (`qc`), null |
| `bm_read_table(path)` | a metrics file in Picard text, JSON or Parquet | the `metrics-1` document |
| `bm_start(call_json)` | `{"call": NAME, "args": [...]}` with `version`, `tools`, `run_tool`, `chain`, `qc`, `check`, `report` or `read_table` | a job, never NULL |
| `bm_wait(job)` | a job not yet freed | the reply, a new text on each call; the job stays valid |
| `bm_cancel(job)` | a job not yet freed | returns 0 at once, -1 for NULL; allowed while another thread waits |
| `bm_job_free(job)` | a job, once, with no `bm_wait` or `bm_cancel` on it running | none; a job still running is cancelled and waited for first; NULL is ignored |
| `bm_free(text)` | a reply | none; NULL is ignored |

Every pointer argument is NULL or a NUL-terminated UTF-8 text that lives for the call. A NULL or non-UTF-8 argument is a `usage` reply, not a crash. A call returns a reply of its own thread: it runs on a fresh 16 MiB thread joined before the call returns, so a host that reuses its thread (R, Elixir) sees no state left behind.

### The reply

One line of JSON, members in this order.

| Member | Holds |
|---|---|
| `schema` | `bammetrics.embed/1` |
| `abi` | 1 |
| `ok` | false exactly when `error` is set |
| `exit_code` | the command's exit code for the same call; 130 for a cancel |
| `error` | null, or `{kind, message}`: `usage` (exit 2, nothing ran), `input` (exit 1, a call or a step failed), `internal` (exit 1, a panic), `cancelled` (130) |
| `files` | `{path, kind}` of each file the call wrote |
| `rows` | the call's JSON document (table above), or null |
| `stdout` | the text the command prints on standard output for this call, or null |
| `log` | the note lines the command prints on standard error |

A call whose exit code is an answer keeps `ok: true`: `qc` and a chain's `qc` step exit 10 and 11, `CompareMetrics`, `CompareSAMs` and `CheckDuplicateMarking` exit 1, `CheckTerminatorBlock` exits 100. Progress lines and the command's run summaries are not produced. The library writes nothing to file descriptors 1 and 2, installs no signal handler and holds no lock after a call returns.

### Rules for a host

| Rule (ruling) | What it means for a caller |
|---|---|
| Cancel (ER1) | `bm_cancel` sets a flag. The call reports exit 130 and `cancelled` only if the flag was set and the call had failed with it. A flag set after the call finished changes nothing and the files stay. A cancelled chain writes no metrics file and no manifest, and removes the files its plan listed that did not exist before the call, `.bai`, `.md5`, `.tbi` and `PREFIX.*` companions included. Temporary files go through the same `Drop` as in the command. A cancelled call never touches another call's files |
| Cancel points (ER2) | The flag is read on every inflated input read (BAM, CRAM and SAM text), every 4,096 records in the one-pass reader, every 1,024-record batch of a chain and every batch of a VCF chain. A cancel takes effect at the next of these, about one BGZF block |
| Not cancel points (ER2) | The phases after the last read: the MarkDuplicates mark and write phase, the merge of a sort, the drain of uncovered loci in `CollectWgsMetrics`, the CRAM writer, `GatherBamFiles` block copy, the BAM indexer, the interval tools (no read loop at all) and a collector's finish. A cancel set there is seen after that phase; a call in it ends with its normal reply |
| Output text (ER3) | Notes go to `log`, the standard output text to `stdout` |
| `ok` and `exit_code` (ER4) | Test `ok` for failure and `exit_code` for the answer |
| Process-wide inputs (ER5) | A call reads no config file and ignores `BAMMETRICS_REFERENCE` unless the options hold `"config": true`. Without it the user recipes of the config directory are not found either; the recipes compiled in (`prep`, `qc-only`, `downsample`) are. Relative paths resolve against the process's working directory. A host must not `chdir` or `setenv` during a call. A chain step that writes standard output (`-o -`, `write -`) is refused with exit 2, since the library owns no descriptor 1 |
| Shared code (ER6) | `chain` takes the keywords of the Python `chain` and gives the result Python's `Run` holds |
| Threads outside the call (ER2) | Seven kinds of worker thread do not read the cancel flag of their call: the CRAM dispatcher and decoders, the CRAM writer's encoders, the compression pool of `SplitSamByLibrary` and `SplitSamByNumberOfReads`, the MD5 workers of `doctor -R`, the writer thread of `BedToIntervalList` and the threads of `FifoBuffer`. A cancel during their work takes effect at the next check on the call's own thread. The first four take the call's `log` sink, so a note or a panic message of theirs lands in that call's `log`. The `BedToIntervalList` writer and `FifoBuffer` take neither; neither writes a note except `FifoBuffer`, which the library refuses |
| Header (ER7) | Include `bammetrics.h`; it is committed. Link `libbammetrics` |
| Libraries (ER8) | musl static for x86_64 and aarch64; macOS universal static and dynamic |
| Locks (ER9) | A chain with a manifest takes the prefix lock as the command does, so two calls on one prefix fail with exit 2. Give concurrent calls distinct prefixes in a directory that exists. `crates/embed/tests/concurrent.rs` runs 8 chains and a cancelled ninth together |
| No PDF | The library is built without the `pdf` feature. `qc --report pdf` and `report --pdf` return the `usage` reply of a binary without it |
| Crashes | A panic is `internal` with its message and no line on standard error. An out-of-memory kill or a `SIGKILL` ends the host. Use the command when the job must survive that |

### C

```c
#include <stdio.h>
#include <bammetrics.h>

int main(void) {
  /* Run a chain: insert size on a BAM, files under /tmp/out.* */
  char *reply = bm_chain("in.bam", "[\"insert_size\"]", "{\"output\": \"/tmp/out\"}");
  puts(reply);               /* {"schema":"bammetrics.embed/1","abi":1,"ok":true,"exit_code":0,... */
  bm_free(reply);

  /* The same call as a job, stopped from another thread or here. */
  bm_job *job = bm_start("{\"call\": \"chain\", \"args\": [\"big.bam\", "
                         "[\"mark_duplicates\", \"insert_size\"], {\"output\": \"/tmp/big\"}]}");
  bm_cancel(job);
  reply = bm_wait(job);      /* ..."ok":false,"exit_code":130,"error":{"kind":"cancelled",... */
  puts(reply);
  bm_free(reply);
  bm_job_free(job);          /* after the last bm_wait and bm_cancel, on any thread */
  return 0;
}
```

`crates/embed/tests/c/smoke.c` is the program `make embed-check` compiles and runs.

### C++

`bammetrics.hpp` wraps the C header. `bammetrics::Result` owns a reply (`std::unique_ptr<char, decltype(&bm_free)>`) and gives `c_str()`, `ok()`, `exit_code()` and `error_kind()`; it holds no JSON parser, so read `rows` with your own. The free functions (`version`, `tools`, `run_tool`, `chain`, `qc`, `check`, `report`, `read_table`) throw `bammetrics::Error` when `ok` is false: `kind()` is the `error.kind`, `exit_code()` and `what()` the code and message. `bammetrics::Job` owns a job: `cancel()`, `wait()` (throws like the functions), `wait_reply()` (returns the reply whatever it says); its destructor cancels the call and waits for it.

```cpp
#include <iostream>
#include <bammetrics.hpp>

int main() {
  try {
    auto r = bammetrics::chain("in.bam", "[\"insert_size\"]",
                               "{\"output\": " + bammetrics::quote("/tmp/out") + "}");
    std::cout << r.c_str() << "\n";
  } catch (const bammetrics::Error& e) {
    std::cerr << e.kind() << ": " << e.what() << "\n";   // usage: bammetrics: ...
    return e.exit_code();
  }
  bammetrics::Job job = bammetrics::Job::chain("big.bam", "[\"mark_duplicates\"]", "{\"output\": \"/tmp/big\"}");
  job.cancel();
  auto reply = job.wait_reply();                          // exit_code() == 130
}
```

### Linking

Unpack the tarball under a prefix. `libbammetrics.pc` carries the system libraries of the static library in `Libs.private`, as the build that made the tarball printed them (`rustc --print native-static-libs`).

```sh
# static, any target
cc -std=c11 -I"$P/include" main.c "$P/lib/libbammetrics.a" $(pkg-config --static --libs-only-l --libs-only-other "$P/lib/pkgconfig/libbammetrics.pc") -o main
# the same through pkg-config
PKG_CONFIG_PATH="$P/lib/pkgconfig" cc main.c $(pkg-config --cflags --libs --static libbammetrics) -o main
```

| Target | `Libs.private` |
|---|---|
| `universal-apple-darwin` | `-framework CoreFoundation -liconv -lSystem -lc -lm` |
| `x86_64-unknown-linux-musl`, `aarch64-unknown-linux-musl` | `-lunwind -lc` |

On Linux link with a musl toolchain (Alpine, or `musl-gcc`). `-lunwind` is LLVM's libunwind: Alpine ships it as `llvm-libunwind-static`, and the Rust musl sysroot holds it as `lib/rustlib/<target>/lib/self-contained/libunwind.a`. The release links `smoke.c` in Alpine with `gcc`, `musl-dev` and `llvm-libunwind-static`.

On macOS the dynamic library is found through the rpath: `cc main.c -I"$P/include" -L"$P/lib" -lbammetrics -Wl,-rpath,"$P/lib"`.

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
