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
| 3 | `ValidateSamFile` found errors and no warning | fail | fail |
| 4 | A tile failed (`ExtractIlluminaBarcodes`, `CollectHiSeqXPfFailMetrics`) | fail | fail |
| 10 | `--fail-on` reached | wrappers accept it as a result unless a `fail_on` input is set | `returnCodes: [0, 10, 11]` unless gated |
| 11 | Verdict incomplete | same as 10 | same as 10 |
| 100 | `CheckTerminatorBlock` found a `DEFECTIVE` file end | fail | fail |
| 101 | `LiftOverHaplotypeMap`: a SNP did not lift | fail | fail |
| 129 | Interrupted by SIGHUP; partial outputs removed | fail, the engine killed the task | fail |
| 130 | Interrupted by SIGINT; partial outputs removed | fail, the engine killed the task | fail |
| 143 | Interrupted by SIGTERM; partial outputs removed | fail, the engine killed the task | fail |
| 255 | `ValidateSamFile` ended where Picard throws | fail | fail |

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

`libbammetrics` is the C library of `crates/embed` (0.56.0). It runs the tools, chains, `qc`, `check`, `report` and `read_table` of the command in your process. Every call takes JSON text and returns one JSON text, schema `bammetrics.embed/1` ([embed-1.json](schema/embed-1.json)). A reply is byte-equal to what the command writes: 569 of the 1,136 golden command forms run through the library in `crates/embed/tests/parity.rs`. 566 give the same exit code, standard output and files; the 3 chains that write standard output are refused with exit 2 (Rules for a host). The rest need a working directory, `TZ`, a config file, standard input or the PDF report.

The release tarball `libbammetrics-<version>-<target>.tar.gz` (targets `x86_64-unknown-linux-musl`, `aarch64-unknown-linux-musl`, `universal-apple-darwin`) holds `include/bammetrics.h` (C11, generated by cbindgen 0.29.4), `include/bammetrics.hpp` (C++17, header only), `lib/libbammetrics.a`, on macOS `lib/libbammetrics.dylib` (both slices, install name `@rpath/libbammetrics.dylib`) and `lib/pkgconfig/libbammetrics.pc`. The glibc tarballs (`x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`, E7) hold `lib/libbammetrics.so` (SONAME `libbammetrics.so`, no symbol newer than `GLIBC_2.17`) and `lib/libbammetrics.a` beside the same headers. The header's `BM_ABI_VERSION` is 1; a new member in a reply does not change it, a changed signature does.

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
| Cancel (ER1) | `bm_cancel` sets a flag. The call reports exit 130 and `cancelled` only if the flag was set and the call had failed with it. A flag set after the call finished changes nothing and the files stay. A cancelled chain writes no metrics file and no manifest, and removes the files its plan listed that did not exist before the call, `.bai`, `.md5`, `.tbi` and `PREFIX.*` companions included. A cancelled `qc` does the same, in its shared pass or in the own read of a step such as `CollectWgsMetrics`: no verdict, page or manifest, and the metrics files of steps that finished before the cancel are removed when they did not exist before the call. Temporary files go through the same `Drop` as in the command. A cancelled call never touches another call's files |
| Cancel points (ER2) | The flag is read on every inflated input read (BAM, CRAM and SAM text), every 4,096 records in the one-pass reader, every 1,024-record batch of a chain and every batch of a VCF chain. A cancel takes effect at the next of these, about one BGZF block |
| Not cancel points (ER2) | The phases after the last read: the MarkDuplicates mark and write phase, the merge of a sort, the drain of uncovered loci in `CollectWgsMetrics`, the CRAM writer, `GatherBamFiles` block copy, the BAM indexer, the interval tools (no read loop at all) and a collector's finish. A cancel set there is seen after that phase; a call in it ends with its normal reply |
| Output text (ER3) | Notes go to `log`, the standard output text to `stdout` |
| `ok` and `exit_code` (ER4) | Test `ok` for failure and `exit_code` for the answer. A tool's exit code is its answer, with its files and rows (`CheckFingerprint` 2, `ValidateSamFile` 2, `LiftOverHaplotypeMap` 101); only a usage error the tool reports itself (`SplitSamByLibrary` on a header with no library) is `usage` |
| Process-wide inputs (ER5) | A call reads no config file and ignores `BAMMETRICS_REFERENCE` unless the options hold `"config": true`. `bm_qc`, `bm_check` and `bm_report` take their arguments as an array of strings or as `{"args": [...], "config": true}`. Without it the user recipes of the config directory are not found either; the recipes compiled in (`prep`, `qc-only`, `downsample`) are. Relative paths resolve against the process's working directory. A host must not `chdir` or `setenv` during a call. A chain step that writes standard output (`-o -`, `write -`) is refused with exit 2, since the library owns no descriptor 1 |
| Shared code (ER6) | `chain` takes the keywords of the Python `chain` and gives the result Python's `Run` holds |
| Threads outside the call (ER2) | Seven kinds of worker thread do not read the cancel flag of their call: the CRAM dispatcher and decoders, the CRAM writer's encoders, the compression pool of `SplitSamByLibrary` and `SplitSamByNumberOfReads`, the MD5 workers of `doctor -R`, the writer thread of `BedToIntervalList` and the threads of `FifoBuffer`. A cancel during their work takes effect at the next check on the call's own thread. The first four take the call's `log` sink, so a note or a panic message of theirs lands in that call's `log`. The `BedToIntervalList` writer and `FifoBuffer` take neither; neither writes a note except `FifoBuffer`, which the library refuses |
| Header (ER7) | Include `bammetrics.h`; it is committed. Link `libbammetrics` |
| Libraries (ER8) | musl static for x86_64 and aarch64; macOS universal static and dynamic; glibc 2.17 shared and static for x86_64 and aarch64 (E7, `make embed-gnu`) |
| Locks (ER9) | A chain with a manifest or a file named from its prefix, and `qc`, take the prefix lock as the command does, so two calls on one prefix fail with exit 2. Give concurrent calls distinct prefixes in a directory that exists. `crates/embed/tests/concurrent.rs` runs 8 chains and a cancelled ninth together |
| No PDF | The library is built without the `pdf` feature. `qc --report pdf` and `report --pdf` return the `usage` reply of a binary without it |
| Crashes | A panic of a call is `internal` with its message and no line on standard error. A panic on a thread with no call's `log` sink (a host thread, or a BGZF worker of noodles) goes to the panic hook the host had, which prints it by default. An out-of-memory kill or a `SIGKILL` ends the host. Use the command when the job must survive that |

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

`bammetrics.hpp` wraps the C header. `bammetrics::Result` owns a reply (`std::unique_ptr<char, decltype(&bm_free)>`) and gives `c_str()`, `ok()`, `exit_code()` and `error_kind()`; it holds no JSON parser, so read `rows` with your own. The free functions (`version`, `tools`, `run_tool`, `chain`, `qc`, `check`, `report`, `read_table`) throw `bammetrics::Error` when `ok` is false: `kind()` is the `error.kind`, `exit_code()` and `what()` the code and message. `bammetrics::Job` owns a job: `cancel()`, `wait()` (throws like the functions), `wait_reply()` (returns the reply whatever it says); its destructor cancels the call and waits for it. `cancel()` and `wait()` may run on other threads while one waits. The destructor and a move-assignment over a running job hold a mutex and a waiter count shared with each waiter: they cancel, wait until every thread inside `wait()` has returned, then call `bm_job_free`, as the Go, Java and Nim bindings do.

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
| `x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu` | `-lgcc_s -lutil -lrt -lpthread -lm -ldl -lc` |

On Linux link with a musl toolchain (Alpine, or `musl-gcc`). `-lunwind` is LLVM's libunwind: Alpine ships it as `llvm-libunwind-static`, and the Rust musl sysroot holds it as `lib/rustlib/<target>/lib/self-contained/libunwind.a`. The release links `smoke.c` in Alpine with `gcc`, `musl-dev` and `llvm-libunwind-static`.

On macOS the dynamic library is found through the rpath: `cc main.c -I"$P/include" -L"$P/lib" -lbammetrics -Wl,-rpath,"$P/lib"`.

On glibc Linux link the shared library the same way: `cc main.c -I"$P/include" -L"$P/lib" -lbammetrics -Wl,-rpath,"$P/lib"`. It runs on any glibc from 2.17 on (CentOS 7 and later).

## Language bindings

Five packages under `bindings/` call the same library (wave E7, 0.34.7, design ED10). Go, Java and Nim bind the C header. R and Elixir bind the Rust job API of `crates/embed` (`bammetrics_embed::api`: `Call`, `Job::start`, `cancel`, `wait`, `wait_timeout`, `is_finished`, `release`; `Job` is `Send + Sync`, its `Drop` cancels and joins, `release` cancels and joins on a thread of its own). None is published (EQ9): each is built and tested from a checkout. Each test suite runs the contract of `bindings/fixture/README.md` in the language's own runner: the fixture chain's five files equal the CLI's byte for byte (lines `# Started on:` dropped), `read_table` equals `bammetrics convert FILE --format json -o -`, and a cancel from another thread after 100 ms gives exit 130, kind `cancelled`, an empty directory and the same reply on a second wait. `make embed-langs` runs all five on macOS and on linux/arm64 in Docker (`make embed-go`, `embed-java`, `embed-nim`, `embed-r`, `embed-elixir` one at a time; images pinned in `scripts/release.env`).

| Language | Route | Package | Linux route |
|---|---|---|---|
| Go | cgo, static `.a` | module `github.com/nuin/bammetrics/bindings/go` | musl `.a` in Alpine (`GO_IMAGE`) |
| Java | FFM (Java 25), 13 hand-written downcalls | `io.github.nuin:bammetrics:0.56.0`, natives in the jar | glibc `.so` from the jar (`JAVA_IMAGE`); a musl JVM is not supported |
| Nim | `importc`, static `.a` | nimble `bammetrics` | musl `.a` in Alpine (`RUST_ALPINE_IMAGE`) |
| R | extendr over the Rust job API | source tarball with vendored crates, 17 MB (r-universe only) | built from the tarball offline (`R_IMAGE`) |
| Elixir | Rustler NIF over the Rust job API, plus a `Port` over the CLI | Hex layout (`mix hex.build`), not uploaded | NIF built in `ELIXIR_IMAGE` |

Every binding keeps the job rule of the C library: a job is freed only after every wait and cancel on it has returned. Each language enforces it in its own way (below).

### Go

Build the library, then link the archive through `CGO_LDFLAGS`. cmd/go refuses an archive with `__LLVM,__bitcode` sections in a `#cgo` line, and the fat-LTO archive has them.

```sh
cargo build --release -p bammetrics-embed
export CGO_LDFLAGS=$PWD/target/release/libbammetrics_embed.a
cd bindings/go && go test -race -count=1 .
```

```go
r, err := bammetrics.Chain("/data/in.bam",
	[]any{"mark-duplicates", "insert-size"},
	map[string]any{"output": "/out/s"})
if err != nil { // *bammetrics.Error{Kind, Message, ExitCode}
	return err
}
job := bammetrics.Start("chain", "/data/big.bam", []any{"mark-duplicates"}, map[string]any{"output": "/out/b"})
go func() { time.Sleep(time.Second); job.Cancel() }()
reply := job.Wait() // reply.ExitCode == 130 after the cancel
job.Free()
```

`RunTool(tool, options)` takes a map of Picard keys; `Qc`, `Check` and `Report` take argument lists. Threads: `Cancel` and `Wait` may run on different goroutines. `Free` waits for both, frees the C job once, and a `Wait` after `Free` returns a `usage` reply. No finalizer frees a job. Linux: `scripts/embed-go.sh` links the aarch64 musl `.a` in `golang:1.27-alpine` with `gcc`, `musl-dev` and `llvm-libunwind-static`.

### Java

Java 25 through the Foreign Function and Memory API; no JNI. The jar carries `META-INF/native/macos-aarch64`, `macos-x86_64` (both the universal dylib), `linux-aarch64` and `linux-x86_64` (the glibc `.so`). `Native` extracts the one for the running platform to a temporary directory and loads it with `SymbolLookup.libraryLookup`. Run with `--enable-native-access=ALL-UNNAMED`.

```sh
make embed-gnu                       # target/embed/<triple>/libbammetrics.so
scripts/embed-java.sh --no-docker    # mvn verify on JDK 25, the four-natives jar
```

```java
Reply r = Bammetrics.chain("/data/in.bam", List.of("mark-duplicates", "insert-size"),
                           Map.of("output", "/out/s")).orThrow();
try (Job job = Bammetrics.start("chain", List.of("/data/big.bam", List.of("mark-duplicates"),
                                                 Map.of("output", "/out/b")))) {
    Thread.ofVirtual().start(job::cancel);   // any thread, also during await
    Reply reply = job.await();       // reply.exitCode() == 130 after the cancel
}
```

`Reply` is a record (`json`, `ok`, `exitCode`, `errorKind`, `errorMessage`; `value()` parses, `orThrow()` raises `BammetricsException`). The binding has no runtime dependency. Threads: `await` and `cancel` take a read lock, `close` cancels, takes the write lock (so it waits for every `await` in flight) and frees once; a second `close` does nothing. A job never closed is freed by a `Cleaner` once unreachable, the free on a daemon thread, since `bm_job_free` joins a call still running; `await` and `cancel` end with `Reference.reachabilityFence(this)`, so a job stays reachable until its native call returns, also in `Bammetrics.start(...).await()`. Linux: the glibc `.so` (2.17) loads on any glibc JVM; `scripts/embed-java.sh` runs the tests in `eclipse-temurin:25-jre` on linux/arm64. An Alpine (musl) JVM gets an error naming the missing resource.

### Nim

`importc` over the 13 functions, static archive named by its full path from `BAMMETRICS_LIB` (with `-L` the linker would pick the `.dylib` beside it).

```sh
cargo build --release -p bammetrics-embed
cd bindings/nim && BAMMETRICS_LIB=$PWD/../../target/release/libbammetrics_embed.a nimble test
```

```nim
import std/json, bammetrics
let r = chain("/data/in.bam", %["mark-duplicates", "insert-size"], %*{"output": "/out/s"}).check
let job = start(%*{"call": "chain", "args": ["/data/big.bam", ["mark-duplicates"], {"output": "/out/b"}]})
discard job.cancel()
echo job.wait().exitCode           # 130
job.free()
```

`check` raises `BammetricsError` (`kind`, `exitCode`) unless `ok`. Threads: compile with `--mm:atomicArc` so a `Job` ref crosses threads (`tests/config.nims`). `free` raises while a `wait` runs and on a second call; a job dropped unfreed is freed when its last reference goes. Linux: `scripts/embed-nim.sh` builds the aarch64 musl `.a` and links it in Alpine with Nim 2.2 (`apk add nim nimble gcc musl-dev llvm-libunwind-static pcre`).

### R

An extendr package over the Rust job API. `bm_version`, `bm_tools`, `bm_run_tool`, `bm_chain`, `bm_read_table`, `bm_job_start`, `bm_job_cancel`, `bm_job_wait`, and one function per registry tool (82, snake case of the Picard name, generated into `R/tools.R` by `UPDATE_R=1 cargo test -p bammetrics-core r_functions`).

```sh
scripts/embed-r.sh mac       # R CMD INSTALL bindings/r, testthat
scripts/embed-r.sh tarball   # scripts/r-package.sh: vendored source tarball, offline install, testthat
```

```r
library(bammetrics)
bm_chain("/data/in.bam", c("mark-duplicates", "insert-size"), output = "/out/s")
t <- bm_read_table("/out/s.insert_size_metrics")
t$metrics$MEDIAN_INSERT_SIZE
job <- bm_job_start("chain", "/data/big.bam", "mark-duplicates", list(output = "/out/b"))
bm_job_cancel(job)
bm_job_wait(job)$exit_code      # 130
```

Tables: `bm_read_table` gives `metrics` and `histogram` data.frames typed from metrics-1 `types`: `int` an integer column, widened to double when a value lies outside -(2^31-1)..2^31-1 (R's `NA` is -2^31); `float` double with `?` as `NaN`, `Inf` or `-Inf`; `string` character; an empty cell `NA`. Errors are conditions of class `bammetrics_usage`, `bammetrics_input` or `bammetrics_internal`. Threads: R has one thread. The call runs on a library thread; the R thread waits 50 ms at a time and checks for an interrupt through `R_ToplevelExec`. Ctrl-C cancels the call and signals class `bammetrics_cancelled` and `interrupt`; a call that ended before the cancel took hold returns its reply and keeps its files. A job handle is an external pointer to an `Arc<Job>`, so its finalizer drops one share and the job ends only after the last holder. When the finalizer holds the last share it cancels the call and hands the join to a library thread (`Job::release`), so a collection never waits for a phase with no cancel point. Linux: `scripts/embed-r.sh linux` installs the tarball offline in `r-base:4.6.2` on linux/arm64. The tarball is 17 MB of vendored crates, over CRAN's 5 MB limit: r-universe is the route (EQ9: nothing uploaded). `R CMD check --as-cran` reports 2 warnings (no Rd files; a vendored Makefile) and 6 notes, all from vendored sources but the size.

### Elixir

A Rustler NIF over the Rust job API, and `Bammetrics.Port` over the CLI. Built inside a checkout only: the NIF crate depends on `crates/embed` by path.

```sh
cd bindings/elixir && BAMMETRICS_CLI=$PWD/../../target/release/bammetrics mix test
```

```elixir
{:ok, reply} = Bammetrics.chain("/data/in.bam", ["mark-duplicates", "insert-size"], %{"output" => "/out/s"})
job = Bammetrics.start({:chain, "/data/big.bam", ["mark-duplicates"], %{"output" => "/out/b"}})
:ok = Bammetrics.cancel(job)
{:error, %{kind: "cancelled", exit_code: 130}} = Bammetrics.await(job)
{status, output} = Bammetrics.Port.chain("/data/in.bam", [["mark-duplicates"]], output: "/out/s")
```

Replies are `{:ok, map}` (string keys) or `{:error, %{kind, message, exit_code, reply}}`. Threads: `await/1` runs on a dirty CPU scheduler for the whole call, so more concurrent awaits than cores queue; `cancel/1` and `finished?/1` run on a normal scheduler and return at once. A job is a resource: an await holds it, and when the last holding process exits the resource's destructor cancels the call and hands the join to a library thread (`Job::release`), so the scheduler returns at once. A cancel takes hold only at a read (ER2): a call in the `MarkDuplicates` write, a sort merge or the CRAM encoders runs that phase to its end on the library thread before it stops. A crash or out-of-memory kill in the NIF ends the VM; `Bammetrics.Port` keeps the CLI in its own OS process. Linux: `scripts/embed-elixir.sh --linux` builds the NIF and the CLI in `elixir:1.20.5-otp-29` on linux/arm64. `mix hex.build` lists `lib`, the NIF sources, `mix.exs` and `README.md` only; nothing is uploaded.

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
# 82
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
