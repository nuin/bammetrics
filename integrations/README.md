# Workflow wrappers

Wrappers for Nextflow, Snakemake, Galaxy, WDL and CWL, written by `tools/gen_wrappers.py`. Do not edit the generated files: every one carries a header line that names the BAMmetrics version and the sha256 of `tools.json`.

| File | Source |
|---|---|
| `tools.json` | `bammetrics tools --format json` of the release binary, committed as written |
| `tools/wrappers/verbs.toml` | what the listing lacks: group, output name, input roles, accepted exit codes, environment |
| `<system>/` | the generated wrappers |
| `GENERATED_ELSEWHERE` | generated files another tool writes (nf-test snapshots) |

## Regenerate

```
cargo build --release
target/release/bammetrics tools --format json > integrations/tools.json
python3 tools/gen_wrappers.py                 # all five systems
python3 tools/gen_wrappers.py --system wdl    # one system
make wrappers-check                           # listing equals the binary's, regeneration gives no diff
```

`tools.json` holds the commit the binary was built from. `make wrappers-check` ignores that one field, since the commit that stores the file is always a later one.

## Validators

`scripts/wrapper-validators.sh install` installs the pinned linters under `target/validators/` (network needed, no global install). `scripts/wrapper-validators.sh run SYSTEM` lints one system. `run wdl` also runs the `insert_size` task through miniwdl with `tools/wrappers/miniwdl_local`, a backend that runs the command on the host (a validator aid, not shipped); `run cwl` runs `insert-size.cwl` and `chain.cwl` with `cwltool --no-container`. Nextflow needs Homebrew `openjdk@21`.

`integrations/galaxy/test-data/` holds symbolic links into `tests/data`. Galaxy serves a test file only when its real path lies inside `test-data`, so `run galaxy` runs `planemo test` on a copy made with `cp -RL`; to test by hand, copy the directory the same way.

Nothing here is submitted upstream or uploaded.

BLOCKED_SYSTEMS: none (see [docs/integrations.md](../docs/integrations.md) for the results).
