# E3 Distribution Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `scripts/release.sh` also builds BAMmetrics 0.34.3 Python wheels (abi3, Python 3.11 and up) for four platforms and an sdist, writes a bioconda recipe and a container image from the musl binaries, and each artifact passes its install check. Nothing is uploaded.

**Architecture:** One abi3 wheel per platform from maturin: macOS universal2 natively with the pinned rustup toolchain, manylinux x86_64 and aarch64 with `maturin build --zig`. The PyPI upload is a `--publish` step that only ever runs under `--dry-run` in this wave. The bioconda recipe is generated from a template by a script that reads the release's source tarball checksum; `conda build` runs in a pinned Miniforge container. The image is a `Dockerfile` that copies the E2 musl binary into the pinned Alpine runner image.

**Tech Stack:** bash, maturin 1.15 or later, zig 0.17, PyO3 0.30 (`abi3-py311`), Docker Desktop 29 (`buildx`), Miniforge (`conda-build`), Apptainer (in a container if it runs), Python 3 stdlib, pytest (tests/harness).

**Spec:** `docs/superpowers/specs/2026-11-25-embedding-design.md`, section 5.2 (Python wheels, PyPI upload, bioconda, Apptainer rows), the E3 row of section 6, ED3, ED4, ED5, section 9. Owner answers 2026-11-30: EQ1 build only (upload steps written and tested with `--dry-run`, the recipe built from a local tarball); EQ6 a `Dockerfile` built and tested locally, nothing pushed. ED6 is not adopted, so docs/07 is not edited.

**Base:** branch `e3/distribution` from `e2/release` at 6ff8266 (PR #71, stacked on #70; neither merged). Worktree `/Users/nuin/Projects/bammetrics-e3`.

**Facts checked while writing this plan (2026-11-30):**
- `cargo check -p bammetrics-py --features pyo3/abi3-py311,pdf,parquet` exits 0 on PyO3 0.30. `crates/py` uses no non-abi3 API that the compiler rejects.
- conda-forge `rust` is 1.100.0, so the bioconda recipe keeps feature `pdf` (ED3 exception does not trigger).
- Installed: zig 0.17.1, maturin 1.15.0 in `/Users/nuin/Projects/bammetrics/.venv`, CPython 3.11 to 3.15 from Homebrew. Not installed: `cargo-zigbuild`, conda, apptainer.
- `tests/python` imports `pysam` in 14 modules.

## Global Constraints

- Version 0.34.3 (ED11 patch numbering).
- A1: no change in metric output bytes. Only version lines and PDF sizes may change in `tests/golden` and `tests/report`.
- A3: every artifact comes from one script, one input commit and one sha256. Wheels, sdist and recipe join the E2 `SHA256SUMS`.
- A5: no GitHub Actions job added, no workflow file edited.
- A6: fake data only.
- ED3: features `pdf` and `parquet` in every wheel, the sdist build, the recipe and the image.
- ED4: `abi3-py311`, `requires-python = ">=3.11"`.
- EQ1: nothing uploaded, tagged or pushed. `--publish` gains the PyPI step, tested with `--dry-run` only. No PyPI token is read or printed.
- EQ6: the image is built and run locally. No `docker push`, no registry login.
- Python check matrix: 3.11, 3.12, 3.13, 3.14.
- Wheel platforms: `macosx_11_0_universal2` (or the tag maturin gives for `MACOSX_DEPLOYMENT_TARGET=11.0`), `manylinux_2_17_x86_64`, `manylinux_2_17_aarch64`.
- Every container image pinned as `name:tag@sha256:digest` in `scripts/release.env`.
- A check that fails blocks that artifact only (`BLOCKED_ARTIFACTS` in `scripts/release.env`, beside `BLOCKED_TARGETS`).
- Commit messages carry no AI reference. `sed` in this shell is `sd`; scripts call `/usr/bin/sed` or avoid it.

## Review Focus

1. The wheel carries a stale or foreign `bammetrics.pyi`, or none. Expected: the installed `__init__.pyi` equals the repo's `bammetrics.pyi`. Pinned in Task 6's wheel check (the `cmp` of `make wheel-check`, per wheel).
2. A manylinux wheel links a glibc symbol newer than 2.17 (zig picks the host's). Expected: `auditwheel show` (or maturin's own audit) reports `manylinux_2_17`; the wheel installs in a `python:3.11` container. Pinned in Task 2 and Task 6.
3. An sdist install on a machine whose rustc is older than 1.92. Expected: a build error that names rustc 1.92, and the README says so. Pinned in Task 6 (sdist built with the pinned toolchain; the README line checked in Task 5).
4. A user runs `pip install bammetrics` on Python 3.10. Expected: pip refuses with the `requires-python` message, never a broken import. Pinned in Task 1.
5. The image runs as root and writes root-owned files into a mounted work directory. Expected: Nextflow and Snakemake pass `--user`; the image documents it and runs under `--user $(id -u):$(id -g)`. Pinned in Task 4.

---

### Task 1: abi3 and the Python floor

**Files:**
- Modify: `pyproject.toml` (`requires-python`, `[tool.maturin] features`, classifiers), `Makefile` (`wheel-check` takes `PYTHON`), `docs/python.md` (supported Pythons)
- Test: `tests/harness/test_release.py`

**Interfaces:**
- Produces: `make wheel-check PYTHON=python3.N` builds with that interpreter and runs the existing checks. The wheel's tag is `cp311-abi3-<platform>`.

- [ ] **Step 1: Write the failing harness tests:**
  - `test_pyproject_abi3`: parse `pyproject.toml` with `tomllib`; assert `requires-python == ">=3.11"` and `"pyo3/abi3-py311"` in `tool.maturin.features`, with `pdf` and `parquet` still present.
  - `test_pyproject_classifiers`: the classifiers list holds `Programming Language :: Python :: 3.11` through `3.14` and `Programming Language :: Python :: 3 :: Only`.
- [ ] **Step 2: Run** `make harness-test`. Expected: both fail.
- [ ] **Step 3: Implement** the `pyproject.toml` changes and `PYTHON ?= python3` in the Makefile's `wheel-check` (the `maturin build -i $(PYTHON)` and the `venv` interpreter).
- [ ] **Step 4: Run** `make harness-test`, then `make wheel-check PYTHON=python3.11` and `make wheel-check PYTHON=python3.14`. Expected: pass; the wheel file name contains `cp311-abi3`. Then install the 3.11-built wheel into a fresh `python3.13` venv and run `python -c "import bammetrics; print(len(bammetrics.tools()))"`. Expected: `77`.
- [ ] **Step 5: Refusal check.** If `python3.10` exists (`uv python install 3.10` if not), `pip install` the wheel into a 3.10 venv. Expected: pip refuses, naming `requires-python`. Record the line in the commit body.
- [ ] **Step 6: Commit** `feat: abi3 wheel, Python 3.11 floor`.

### Task 2: Wheels and the sdist in `release.sh`

**Files:**
- Modify: `scripts/release.sh`, `scripts/release.env`, `docs/release.md` (Artifacts)
- Test: `tests/harness/test_release.py`

**Interfaces:**
- Consumes: Task 1's pyproject. E2's `release.sh` structure: refusals before the first `run`, `dist/<version>-<shortsha>/`, the planned-files list that `SHA256SUMS` covers, the leak check, `--dry-run` printing one line per command.
- Produces: in the output directory, `bammetrics-<ver>-cp311-abi3-macosx_*_universal2.whl`, `bammetrics-<ver>-cp311-abi3-manylinux_2_17_x86_64*.whl`, `bammetrics-<ver>-cp311-abi3-manylinux_2_17_aarch64*.whl`, `bammetrics-<ver>.tar.gz` (sdist), all in `SHA256SUMS` and under the leak check. `release.env` gains `MATURIN_VERSION` (pinned, installed into a venv under `target/release-venv` by the script), and `BLOCKED_ARTIFACTS=""` with names `wheel-macos`, `wheel-linux-x86_64`, `wheel-linux-aarch64`, `sdist`, `recipe`, `image`.

- [ ] **Step 1: Write the failing harness tests** with the stand-ins E2's tests use (docker, lipo, git) plus a stand-in `maturin` that logs its argv:
  - `test_dry_run_plans_wheels`: `--snapshot --dry-run` output contains, in this order after the SBOM line, `maturin build --release --target universal2-apple-darwin`, `maturin build --release --zig --target x86_64-unknown-linux-gnu --compatibility manylinux2014`, the same for `aarch64-unknown-linux-gnu`, and `maturin sdist`; then `SHA256SUMS`.
  - `test_blocked_artifact_skips_wheel`: `BLOCKED_ARTIFACTS=wheel-linux-aarch64` removes that line only.
  - `test_unknown_blocked_artifact_refused`: `BLOCKED_ARTIFACTS=wheel-windows` exits 2 naming it.
  - `test_sha256sums_lists_wheels`: a stand-in run writes the four files and `SHA256SUMS` names exactly the planned set.
- [ ] **Step 2: Run** `make harness-test`. Expected: the four fail.
- [ ] **Step 3: Implement** the wheel step: a venv with the pinned maturin, rustup targets `x86_64-unknown-linux-gnu` and `aarch64-unknown-linux-gnu` added to the pinned toolchain (refused before any build when missing, as E2 refuses missing darwin targets), `PATH` and `RUSTC` from the pinned toolchain, `MACOSX_DEPLOYMENT_TARGET` from `release.env`, `SOURCE_DATE_EPOCH` as E2 sets it, outputs into `.work` then moved. Each wheel gets a self-check: unzip lists `bammetrics/__init__.pyi` and the shared library; for the Linux wheels, maturin's audit (or `auditwheel show` in the pinned Python image) reports `manylinux_2_17`. If `--zig` fails for a target with zig 0.17, rule it in the report and fall back to `maturin build` inside the pinned `ghcr.io/pyo3/maturin` image (add it to `release.env` with its digest); the dry-run test then names that command instead.
- [ ] **Step 4: Run** `make harness-test`, then `scripts/release.sh --snapshot --dry-run`. Expected: pass; the plan lists the four wheel commands.
- [ ] **Step 5: Commit** `feat: release wheels and sdist`.

### Task 3: PyPI upload under `--publish`

**Files:**
- Modify: `scripts/release.sh`, `docs/release.md` (Cutting a release)
- Test: `tests/harness/test_release.py`

**Interfaces:**
- Consumes: Task 2's wheel and sdist names.
- Produces: under `--tag --publish`, after the GitHub release step, `maturin upload --non-interactive <wheels> <sdist>` with `--repository testpypi` when `--testpypi` is given. The token is read only from `MATURIN_PYPI_TOKEN`; its absence is refused (exit 2) before any build. `--dry-run` prints the command with the token never shown.

- [ ] **Step 1: Write the failing harness tests:**
  - `test_publish_dry_run_plans_upload`: `--tag --publish --dry-run` with a stand-in tag at HEAD (and the stand-in `git ls-remote` E2 uses) and `MATURIN_PYPI_TOKEN=pypi-secret-123`. Assert one line starts `maturin upload --non-interactive`, lists the three wheels and the sdist, and the output nowhere contains `pypi-secret-123`.
  - `test_publish_testpypi`: adding `--testpypi` puts `--repository testpypi` on that line.
  - `test_publish_needs_token`: no `MATURIN_PYPI_TOKEN` exits 2 naming the variable, with no docker or maturin call logged.
  - `test_testpypi_needs_publish`: `--testpypi` without `--publish` exits 2.
  - `test_blocked_wheel_not_uploaded`: `BLOCKED_ARTIFACTS=wheel-macos` drops that wheel from the upload line.
- [ ] **Step 2: Run** `make harness-test`. Expected: the five fail.
- [ ] **Step 3: Implement.** The upload runs after `gh release edit --draft=false`, so a failed GitHub step uploads nothing. Document in `docs/release.md` that a PyPI upload cannot be undone and that a re-upload of the same version is refused by PyPI.
- [ ] **Step 4: Run** `make harness-test`. Expected: pass. Never run `--publish` without `--dry-run`.
- [ ] **Step 5: Commit** `feat: PyPI upload step, dry run only`.

### Task 4: Container image and the Apptainer note

**Files:**
- Create: `Dockerfile`, `scripts/build-image.sh`
- Modify: `scripts/release.env` (`IMAGE_BASE`), `docs/release.md` (Image), `.dockerignore`
- Test: `tests/harness/test_release.py`

**Interfaces:**
- Consumes: the musl tarballs `bammetrics-<ver>-x86_64-unknown-linux-musl.tar.gz` and `...-aarch64-unknown-linux-musl.tar.gz` of a release output directory.
- Produces: `scripts/build-image.sh DIST_DIR` builds `bammetrics:<ver>` for `linux/arm64` and `linux/amd64` (one `docker buildx build --load` per platform, tags `bammetrics:<ver>-arm64` and `bammetrics:<ver>-amd64`), never pushes. `Dockerfile` takes build arg `TARBALL` and is `FROM ${IMAGE_BASE}` (the pinned `alpine:3.22` digest), installs `bash`, `procps` and `tzdata` from apk, copies the binary to `/usr/local/bin/bammetrics`, sets no `ENTRYPOINT`, `CMD ["bammetrics", "--help"]`, and the OCI labels `org.opencontainers.image.version`, `.revision`, `.licenses="MIT OR Apache-2.0"`, `.source`.

- [ ] **Step 1: Write the failing harness tests** with a stand-in `docker`:
  - `test_build_image_never_pushes`: run `scripts/build-image.sh` on a stand-in dist dir; the logged argv holds two `buildx build` calls with `--platform linux/arm64` and `linux/amd64`, `--load`, and no `push`, `--push` or `login`.
  - `test_build_image_needs_tarballs`: a dist dir without the aarch64 tarball exits 2 naming the file.
  - `test_dockerfile_pins_base`: the `Dockerfile`'s `FROM` uses the `IMAGE_BASE` build arg and `release.env` gives it a `@sha256:` digest; no `ENTRYPOINT` line.
- [ ] **Step 2: Run** `make harness-test`. Expected: the three fail.
- [ ] **Step 3: Implement.** `build-image.sh` extracts each tarball into a build context under `target/image-build/<arch>`, so the repository is never the context.
- [ ] **Step 4: Run** `make harness-test`, then the real script on the E2 snapshot `dist/0.34.2-0e9d9b3`. Then, per platform: `docker run --rm --user $(id -u):$(id -g) -v $PWD/tests/data:/data:ro -v <tmp>:/out bammetrics:<tag> bammetrics insert-size /data/insert_size.bam -o /out/is.txt`; the file is owned by the user and its body after the `Started on` line equals the macOS binary's. `docker run --rm bammetrics:<tag> bammetrics --version --json` exits 0.
- [ ] **Step 5: Apptainer.** Try `apptainer build bammetrics.sif docker-archive://<docker save tar>` inside a pinned Apptainer container (`--privileged` if it needs it), then `apptainer exec bammetrics.sif bammetrics --version --json`. Record the command and its result in `docs/release.md` (Image) whether it runs or not. The doc gives the `apptainer build ... docker-daemon://bammetrics:<ver>-amd64` line for an HPC user.
- [ ] **Step 6: Commit** `feat: container image from the musl binaries`.

### Task 5: bioconda recipe

**Files:**
- Create: `packaging/bioconda/meta.yaml.in`, `packaging/bioconda/build.sh`, `scripts/bioconda_recipe.py`, `scripts/conda-build.sh`
- Modify: `scripts/release.sh` (writes `bioconda/meta.yaml` and `build.sh` into the output directory and a source tarball `bammetrics-<ver>-src.tar.gz` from `git archive`), `scripts/release.env` (`MINIFORGE_IMAGE`)
- Test: `tests/harness/test_release.py`

**Interfaces:**
- Consumes: E2's release output directory; the leak check and `SHA256SUMS`.
- Produces: `scripts/bioconda_recipe.py VERSION SRC_SHA256 URL OUT_DIR` writes `meta.yaml` and copies `build.sh`. `URL` is `https://github.com/nuin/bammetrics/archive/refs/tags/v<ver>.tar.gz` for the bioconda PR; `scripts/conda-build.sh DIST_DIR` rewrites it to the local `file://` source tarball and runs `conda build` in `MINIFORGE_IMAGE` on `linux/arm64`, then on `linux/amd64` in the background.

- [ ] **Step 1: Write the failing harness tests:**
  - `test_recipe_fields`: run the generator with version `0.34.3`, a 64-hex sha and the GitHub URL; the `meta.yaml` text holds `name: bammetrics`, `version: "0.34.3"`, the url and sha, `{{ compiler('rust') }}`, `{{ compiler('c') }}`, `{{ stdlib('c') }}`, `cargo-bundle-licenses`, `license: MIT OR Apache-2.0`, both licence files under `license_file`, `run_exports` with `pin_subpackage`, tests `bammetrics --version --json` and `bammetrics tools --format json`, and `extra: additional-platforms:` with `linux-aarch64` and `osx-arm64`.
  - `test_recipe_refuses_bad_sha`: a sha of 63 characters exits 2.
  - `test_build_sh_features`: `build.sh` runs `cargo-bundle-licenses` into `THIRDPARTY.yml` and `cargo install --locked --no-track --root "$PREFIX" --path crates/cli --features pdf`.
  - `test_dry_run_plans_recipe`: the release dry-run lists `git archive` for the source tarball and the generator, both before `SHA256SUMS`.
- [ ] **Step 2: Run** `make harness-test`. Expected: the four fail.
- [ ] **Step 3: Implement.** The source tarball comes from `git archive --prefix=bammetrics-<ver>/ HEAD` with gzip `-n`, so its sha256 is stable. `release.sh` passes the GitHub tag URL to the generator; only `conda-build.sh` points at the local file.
- [ ] **Step 4: Run** `make harness-test`, then `scripts/conda-build.sh` on a snapshot directory made by `scripts/release.sh --snapshot`. Expected: `conda build` exits 0 on linux/arm64, with the recipe's tests passing. Record the amd64 result, and any failure with its first error lines, in the report. A failure that the recipe causes is fixed; one the environment causes is recorded and blocks `recipe` only.
- [ ] **Step 5: Commit** `feat: bioconda recipe from the release source tarball`.

### Task 6: Version 0.34.3, docs and the artifact checks

**Files:**
- Modify: `Cargo.toml` (workspace version), `Cargo.lock`, `CHANGELOG.md`, `README.md` (install: wheel file, sdist needs rustc 1.92, conda recipe, image), `docs/release.md` (Results: Wheels, sdist, Recipe, Image tables), `docs/python.md`, `docs/embedding.md`, `CLAUDE.md` (one paragraph on the E3 artifacts), `tests/golden`, `tests/report` (regenerated), `scripts/release.env` (`BLOCKED_ARTIFACTS` only on a failure)
- Create: `scripts/wheel-check.sh`

**Interfaces:**
- Consumes: Tasks 1 to 5.
- Produces: `scripts/wheel-check.sh WHEEL PYTHON` makes a fresh venv with `PYTHON`, installs the wheel with `pytest` and `pysam`, runs `python -c "import bammetrics; assert len(bammetrics.tools()) == 77"`, `cmp` of the installed `__init__.pyi` against the repo's `bammetrics.pyi`, and `pytest -q tests/python`; it exits non-zero on the first failure.

- [ ] **Step 1: Version.** Set 0.34.3, `cargo build`, `make golden-update`, `UPDATE_REPORT=1 cargo test -p bammetrics-report`. Check the diff of `tests/golden` and `tests/report` holds version lines and PDF sizes only. Gate: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`, `make golden`, `make harness-test`.
- [ ] **Step 2: Docs.** README install section, CHANGELOG 0.34.3 entry, `docs/python.md` (3.11 floor, abi3), `docs/embedding.md` (wheels, recipe, image built, not published). Commit `chore: version 0.34.3, distribution docs`.
- [ ] **Step 3: Snapshot.** `scripts/release.sh --snapshot --clean` at HEAD. Expected: exit 0, seven planned artifacts plus the E2 ones in `SHA256SUMS`, the leak check clean.
- [ ] **Step 4: Wheel checks.** macOS wheel: `scripts/wheel-check.sh` with `python3.11`, `python3.12`, `python3.13`, `python3.14`, and once under Rosetta (`arch -x86_64` with a Python that has an x86_64 slice, if one is installed; else record that none is). Linux wheels: the same script inside pinned `python:3.N-slim` images (digests in `release.env`), linux/arm64 for the aarch64 wheel, linux/amd64 (emulated, in the background) for the x86_64 wheel, Pythons 3.11 and 3.14, with the repository mounted read-only at its own path.
- [ ] **Step 5: sdist.** In a fresh `python3.12` venv with the pinned toolchain's `cargo` and `rustc` first on `PATH`, `pip install bammetrics-0.34.3.tar.gz`, then the import and tools-count check. Then once with Homebrew's `rustc` first on `PATH` and record its version and result.
- [ ] **Step 6: Recipe and image.** Rerun `scripts/conda-build.sh` and `scripts/build-image.sh` on the Step 3 directory and the Task 4 run checks.
- [ ] **Step 7: Record.** Results tables in `docs/release.md`: one row per wheel and Python (pass and fail counts of `tests/python`), sdist with each rustc, recipe per platform, image per platform, Apptainer. A failing artifact goes into `BLOCKED_ARTIFACTS` with the first failing line in the table. Run `make harness-test` and `scripts/release.sh --snapshot --dry-run` again.
- [ ] **Step 8: Commit** `docs: E3 artifact results`.
