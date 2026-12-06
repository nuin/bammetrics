# BAMmetrics for Elixir

BAMmetrics in process through a Rustler NIF over `bammetrics-embed`, or the
CLI in a Port. Version 0.40.0. Built inside a checkout of the repository
only: the NIF crate depends on `crates/embed` by path. Nothing is published
to Hex.

```elixir
{:ok, reply} = Bammetrics.chain("/data/in.bam", ["mark-duplicates", "insert-size"], %{"output" => "/out/s"})
{:ok, %{"rows" => table}} = Bammetrics.read_table("/out/s.insert_size_metrics")

job = Bammetrics.start({:chain, "/data/in.bam", ["mark-duplicates"], %{"output" => "/out/s"}})
:ok = Bammetrics.cancel(job)
{:error, %{kind: "cancelled", exit_code: 130}} = Bammetrics.await(job)

{status, output} = Bammetrics.Port.chain("/data/in.bam", [["mark-duplicates"]], output: "/out/s")
```

- Replies: `{:ok, map}` with the `embed-1` reply (string keys), or
  `{:error, %{kind, message, exit_code, reply}}`. Kinds: `usage` (exit 2),
  `input` and `internal` (exit 1), `cancelled` (exit 130).
- `await/1` blocks a dirty CPU scheduler for the whole call. The VM has one
  dirty CPU scheduler per core, so more concurrent awaits than cores queue.
  `cancel/1` and `finished?/1` run on a normal scheduler and return at once.
- A job whose last holding process exits is cancelled and its thread
  joined; a cancelled call leaves no file. A job is never freed under a
  process that awaits it.
- A crash or OOM kill inside the library ends the VM. `Bammetrics.Port`
  runs the CLI as an OS process for isolation.
- Rustler copies the dependency's 107 MB `bammetrics_embed.so` into
  `priv/native`; `Bammetrics.Native` removes it at compile time, so
  `priv/native` holds only `bammetrics_nif.so`.

Tests: `BAMMETRICS_CLI=PATH mix test` (the CLI of the same commit; the
repository root comes from `BAMMETRICS_REPO`, else `../..`). `python3`
writes the 600,000-read SAM of the cancel test. `scripts/embed-elixir.sh`
runs the tests on macOS and in a linux/arm64 container.
