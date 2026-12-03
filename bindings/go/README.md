# BAMmetrics for Go

Go binding over the C library `bammetrics-embed` (ABI 1, JSON in and out, schema `bammetrics.embed/1`).
Module `github.com/nuin/bammetrics/bindings/go`, no Go dependency. Not published: build and test locally.

```go
r, err := bammetrics.Chain("in.bam",
	[]any{"mark-duplicates", "insert-size"},
	map[string]any{"output": "/out/s"})
// r.Files lists what the call wrote; a failed call returns *bammetrics.Error{Kind, Message, ExitCode}.
```

Functions: `Version`, `Tools`, `RunTool(tool, options)`, `Chain(source, steps, options)`, `Qc`, `Check`,
`Report` (argv lists), `ReadTable(path)`. `Start(call, args...)` returns a `*Job`: `Wait() *Reply`
blocks (a second `Wait` returns the same reply), `Cancel()` may run on another goroutine
(exit 130, kind `cancelled`), `Free()` waits for both and frees the C job once. No finalizer.

## Build and test

`include/bammetrics.h` is a copy of `crates/embed/include/bammetrics.h`; `scripts/embed-go.sh` fails when they differ.
Link the static library through `CGO_LDFLAGS`, not a `#cgo` line (cmd/go refuses an archive with
`__LLVM,__bitcode` sections there):

```sh
cargo build --release -p bammetrics-embed -p bammetrics-cli
export CGO_LDFLAGS=$PWD/target/release/libbammetrics_embed.a
cd bindings/go && go test -race -count=1 .
```

Environment: `BAMMETRICS_REPO` (default two levels above this directory), `BAMMETRICS_CLI`
(default `target/release/bammetrics`). `scripts/embed-go.sh` runs macOS, then linux/arm64 in Alpine with musl.
