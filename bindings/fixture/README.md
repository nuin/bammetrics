# The language fixture

Every language package under `bindings/` repeats this contract in its own test runner.
`tests/harness/test_embed_fixture.py` is the Python `ctypes` reference.

- **Chain:** `tests/data/markdup.bam` (absolute path), steps `mark-duplicates`, `insert-size`, `quality-yield`, `write --index` to `PREFIX.marked.bam`, output prefix `PREFIX` (absolute). The CLI `target/release/bammetrics chain ABS/markdup.bam -o PREFIX + mark-duplicates + insert-size + quality-yield + write PREFIX.marked.bam --index` runs first into an empty directory; the test reads every file, empties the directory, runs the library to the same prefix and compares the file sets and bytes. The only normalization drops lines starting `# Started on:`. Five files: `PREFIX.marked.duplication_metrics`, `.insert_size_metrics`, `.quality_yield_metrics`, `PREFIX.marked.bam`, `PREFIX.marked.bai`. The CLI and library come from one commit (the BAM `@PG` holds the version).
- **read_table:** `bm_read_table` on `PREFIX.insert_size_metrics`; its `rows` equal the output of `bammetrics convert FILE --format json -o -` as parsed JSON (the library prints compact JSON, the CLI pretty JSON).
- **Cancel:** a 600,000-read SAM from `bindings/fixture/make_big_sam.py` (the generator of `crates/embed/tests/common`), chain `mark-duplicates` + `quality-yield`. A job starts, one thread blocks in wait, another thread cancels after 100 ms. Expected: exit 130, `error.kind` `cancelled`, the output directory empty, a second wait returns the same reply, the job freed only after both threads are done.
- Test paths come from `BAMMETRICS_REPO`, `BAMMETRICS_CLI` and `BAMMETRICS_LIB` with defaults derived from the binding's own location in the repo.
