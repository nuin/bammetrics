# Workflow wrappers

BAMmetrics 0.54.0 ships generated wrappers for five workflow systems in `integrations/`. 116 of the 124 tools are wrapped, in 12 groups for Nextflow, Snakemake, Galaxy and WDL (`metrics`, `duplicates`, `sort-and-edit`, `split-and-merge`, `intervals`, `vcf`, `formats`, `checks`, `chain`, `doctor`, `qc`, `report`) and one file per verb for CWL (123 files: the tools plus `chain`, `qc`, `plan`, `check`, `report`, `convert`, `doctor` and the other grammar verbs). `fifo-buffer` has no wrapper: it copies standard input to standard output. `illumina-lane`, `check-illumina-directory`, `hi-seq-x-pf-fail`, `extract-illumina-barcodes`, `illumina-basecalling`, `illumina-basecalls-to-fastq` and `illumina-basecalls-to-sam` have none: they read an Illumina run folder, and no generator has a directory input role. Nothing is submitted, uploaded or pushed (decisions ED7 and EQ7).

## Regenerate

```
cargo build --release
target/release/bammetrics tools --format json > integrations/tools.json
python3 tools/gen_wrappers.py                 # all systems; --system NAME for one
make wrappers-check                           # listing equals the binary's, regeneration gives no diff
```

The inputs are `integrations/tools.json` (the listing, committed as written) and `tools/wrappers/verbs.toml` (group, output rule, input roles, accepted exit codes, environment). One module per system in `tools/wrappers/`. Output is deterministic. Every generated file starts with a header naming the version and the listing's sha256. The nf-test snapshots are written by nf-test and listed in `integrations/GENERATED_ELSEWHERE`.

## Use

| System | Files | How |
|---|---|---|
| Nextflow | `integrations/nextflow/modules/bammetrics/bammetrics/GROUP/` | `include { BAMMETRICS_GROUP }`; inputs `tuple val(meta), path(input)`, `val verb`, reference tuple, extra inputs; options through `ext.args`; output prefix `meta.id` |
| Snakemake | `integrations/snakemake/GROUP/wrapper.py` | `wrapper: "file:PATH/GROUP"`; `params.verb`, `params.extra`, optional `params.fail_on` |
| Galaxy | `integrations/galaxy/bammetrics_GROUP.xml` | one tool per group, a `<conditional>` over the verb |
| WDL 1.1 | `integrations/wdl/bammetrics_GROUP.wdl` | one task per verb, no `container` key (add one under `runtime`) |
| CWL v1.2 | `integrations/cwl/VERB.cwl` | `DockerRequirement` only under `hints` |

## Rule readings

- `--threads` is the engine's cpu count. `--no-config` goes on every tool verb, `chain`, `qc` and `plan`.
- `-R` is passed only where `REFERENCE_SEQUENCE` is a value option, and to `chain`, `qc` and `doctor`; `.fai` and `.dict` are staged beside the FASTA. `--tmp-dir` is passed where `TMP_DIR` is a value option, and to `chain` and `qc`.
- Exit codes 10 and 11 are success unless `fail_on` is set, then they fail the task. `compare-metrics`, `compare-s-a-ms` and `check-duplicate-marking` also accept 1, `check-terminator-block` accepts 100. CWL keeps `successCodes` at 0, 10 and 11 and runs a verb with `fail_on` through `sh -c`, which exits 1 on 10 or 11 when `fail_on` is set. Galaxy fails every nonzero code in `<stdio>` and accepts each verb's codes in its command.
- `insert-size` writes no file on a BAM with no pair, and `multiple-metrics` writes only the files of its `--program` values. Those outputs are `File?` in WDL and CWL. Galaxy copies an output only when it exists. A Snakemake rule fails when a file it names is missing, so name only the files the input gives.
- `TZ=UTC` is set for `arrays-variant-calling`, `create-baf-regress-file` and `create-verify-i-d-intensity-contamination-file`.
- A chain wrapper declares `PREFIX.manifest.json` as an output. The Nextflow, WDL and CWL wrappers take an optional manifest, staged as `PREFIX.manifest.json`, that adds `--resume`. A resume skips no step there: each task runs in a new directory, and the manifest names the earlier run's directory and files. Measured: a chain run in directory `a`, its files copied to `b`, `--resume` in `b` reran both steps. Galaxy and Snakemake have no manifest input, and Snakemake deletes a rule's outputs before it reruns the rule.
- WDL, CWL and Galaxy check the chain steps: step words and `+` only, no option, absolute path or `..`. Nextflow and Snakemake pass the steps text as the pipeline names it.
- Nextflow carries the nf-core `container` directive. WDL and CWL carry none, because Sprocket rejects an optional `container`.

## Validators

Pinned in `scripts/wrapper-validators.sh`, installed under `target/validators/` only (no global install; macOS arm64; Nextflow needs Homebrew `openjdk@21`): Nextflow 26.10.7, nf-core tools 4.2.2, nf-test 0.9.5, Snakemake 9.27.2, planemo 0.75.48 (Galaxy `release_25.0`), miniwdl 1.13.1, Sprocket 0.34.1, womtool 92, cwltool 3.1.20260108082145.

```
scripts/wrapper-validators.sh install
scripts/wrapper-validators.sh run all         # or nextflow, snakemake, galaxy, wdl, cwl
scripts/wrapper-validators.sh smoke [SYSTEM]  # each wrapper on a fixture, files compared with the CLI's
```

No GitHub Actions job runs any of it.

## Results (0.34.4, 2026-11-30)

`smoke` runs `insert-size` on `insert_size.bam`, `sort-sam --sort-order coordinate` on `markdup.bam` and `chain insert-size quality-yield` through each wrapper, and `qc` on `insert_size.bam` for Nextflow and WDL. `tests/harness/smoke_equal.py` compares each file with the CLI's: a metrics file from its `## METRICS CLASS` line on, byte for byte; a BAM as `samtools view -h` without `@PG`.

| System | Files | Validator | Result | Smoke files equal |
|---|---|---|---|---|
| Nextflow | 12 modules | nf-test 24 passed; nf-core lint 735 passed, 12 failed (`bioconda_version` only); stub and real pipeline runs | pass | 8 of 8 |
| Snakemake | 12 wrappers | `snakemake --lint` clean and a run per group | pass | 4 of 4 |
| Galaxy | 12 tools | planemo lint 0 warnings; `planemo test` of the metrics group | pass | 4 of 4 |
| WDL | 12 files | miniwdl check 12, Sprocket `check --lint` 12 with 0 warnings, womtool 12 (syntax only, no gate); miniwdl runs of `insert_size`, and of `insert_size` and `multiple_metrics` on `no_reads.bam` | pass | 8 of 8 |
| CWL | 83 tools | `cwltool --validate` 83; runs of `insert-size` (`--sample 'a b'`), `chain`, `qc` with `fail_on` (fails) and behind the exit-11 shim (succeeds), `insert-size` and `multiple-metrics` on `no_reads.bam` | pass | 4 of 4 |

No system is blocked. The default-preset `qc` smoke exits 0, because the CLI exits 10 or 11 only under `--fail-on`. The exit path has its own smoke in Nextflow and WDL, and `run cwl` holds the same two runs for CWL: a shim `bammetrics` that runs the real one and exits 11, with `fail_on` unset, must leave a succeeded task and `qx.verdict.json`; and `--preset wgs --fail-on warn` (the real exit 11) must fail the task.

## What waits for bioconda

- nf-core's `bioconda_version` check fails on 12 modules until the package exists on bioconda.
- The Snakemake `environment.linux-64.pin.txt` needs a published package and is not generated.
- Container defaults (`quay.io/biocontainers/bammetrics:0.54.0--hdfd78af_0`) name an image that does not exist yet. Regenerate after the bioconda merge.
