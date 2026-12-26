# Releasing BAMmetrics

One script, `scripts/release.sh`, builds every release artifact from one commit. Nothing in
this wave tags, pushes or uploads: `--publish` is written and tested with `--dry-run` only.

## Artifacts

Output goes to `dist/<version>-<shortsha>/` for a snapshot and `dist/v<version>/` for a tag.

| File | Holds |
|---|---|
| `bammetrics-<ver>-x86_64-unknown-linux-musl.tar.gz` | static ELF, Alpine musl build in Docker |
| `bammetrics-<ver>-aarch64-unknown-linux-musl.tar.gz` | static ELF, the same build on linux/arm64 |
| `bammetrics-<ver>-universal-apple-darwin.tar.gz` | arm64 and x86_64 slices joined by `lipo`, deployment target 11.0 |
| `libbammetrics-<ver>-<target>.tar.gz` | the C library of `bammetrics-embed` for each of the three targets (E6): `include/bammetrics.h`, `include/bammetrics.hpp`, `lib/libbammetrics.a`, on macOS `lib/libbammetrics.dylib` (both slices, install name `@rpath/libbammetrics.dylib`, ad-hoc signed again after `install_name_tool`), `lib/pkgconfig/libbammetrics.pc` (`Libs.private` from `cargo rustc -p bammetrics-embed --release --lib -- --print native-static-libs` of that build), the README, CHANGELOG and licence files. Linux: `cargo rustc --crate-type staticlib` in the container of the binary build, since a musl cdylib cannot be linked statically |
| `libbammetrics-<ver>-x86_64-unknown-linux-gnu.tar.gz`, `libbammetrics-<ver>-aarch64-unknown-linux-gnu.tar.gz` | the C library for glibc Linux (E7): `include/bammetrics.h`, `include/bammetrics.hpp`, `lib/libbammetrics.so` (SONAME `libbammetrics.so`, symbols up to glibc 2.17), `lib/libbammetrics.a`, `lib/pkgconfig/libbammetrics.pc` with `Libs.private: -lgcc_s -lutil -lrt -lpthread -lm -ldl -lc`, the README, CHANGELOG and licence files. `scripts/embed-gnu.sh` builds both files per architecture with `cargo rustc --crate-type cdylib` and `staticlib` of the pinned toolchain, linked by `zig cc -target <arch>-linux-gnu.2.17` (the wrapper drops `--target=*` and `-Wl,--fix-cortex-a53-843419`, which zig refuses); `make embed-gnu` writes `target/embed/<triple>/`. The Java jar takes the two `.so` files |
| `bammetrics-<ver>-cp311-abi3-macosx_11_0_arm64.macosx_11_0_universal2.macosx_11_0_x86_64.whl` | arm64 and x86_64 library in one wheel, maturin `universal2-apple-darwin` (maturin writes three platform tags), deployment target 11.0 |
| `bammetrics-<ver>-cp311-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl` | glibc 2.17 wheel for x86_64, `maturin build --zig`, linked by zig |
| `bammetrics-<ver>-cp311-abi3-manylinux2014_aarch64.manylinux_2_17_aarch64.whl` | the same for aarch64 |
| `bammetrics-<ver>.tar.gz` | sdist from `maturin sdist`, with `vendor/` (the patched `noodles-cram`) and `Cargo.lock` |
| `bammetrics-<ver>.cdx.json` | SBOM, CycloneDX 1.5, from `cargo cyclonedx` with feature `pdf` |
| `bammetrics-<ver>-src.tar.gz` | `git archive` of the commit; the bioconda recipe's source |
| `bioconda-meta.yaml`, `bioconda-build.sh` | flat copies of `bioconda/meta.yaml` and `build.sh` (the `bioconda/` directory stays for `scripts/conda-build.sh`) |
| `SHA256SUMS` | one line per tarball, wheel, the sdist, the SBOM, the source tarball and the two recipe copies; every name is a plain file name, and every one is a release asset |
| `BUILDINFO` | commit, `SOURCE_DATE_EPOCH`, image digests, toolchain, `cargo-auditable` and `cargo-cyclonedx` versions, `musl-dev` version, rustc per target |
| `bammetrics.rb` | Homebrew formula with the three tarball urls and sums |

Each `libbammetrics-<ver>-<target>.tar.gz` is checked after its build: the macOS libraries hold both slices and the dylib has its install name; `crates/embed/tests/c/smoke.c` is linked against the unpacked `libbammetrics.a` with the `Libs.private` libraries and run on the fixture (in a container of the target's architecture for the musl targets, with Alpine's `llvm-libunwind-static` for `-lunwind`; natively and as x86_64 for macOS). docs/embedding.md "Native library" says how to use the tarball.
Each glibc tarball is checked in `RUST_GLIBC_IMAGE` of its architecture (`scripts/embed-gnu.sh --check`): the `.so` has SONAME `libbammetrics.so`, no symbol newer than `GLIBC_2.17` and 13 `bm_` exports, and `smoke.c` is linked against the `.so` and against the `.a` with `Libs.private` and run on the fixture (`abi=1`, `chain=0 ok=1`, `usage=2`). A target listed in `BLOCKED_TARGETS` (`x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`) skips its glibc build and tarball. These builds need zig `ZIG_VERSION` and the gnu rustup targets, as the Linux wheels do.
The `apk` packages the musl self-check installs (`gcc`, `musl-dev`, `llvm-libunwind-static`) are not pinned to a version; they only build and run the smoke program, and nothing from them goes into a tarball.

The container image is not a file of the output directory. `scripts/build-image.sh DIST_DIR` builds it locally from the two musl tarballs (see Image).

Each tarball unpacks to `bammetrics-<ver>-<target>/` with `bammetrics`, `README.md`,
`CHANGELOG.md`, `LICENSE-MIT` and `LICENSE-APACHE`. The formula declares
`license any_of: ["MIT", "Apache-2.0"]`. Every binary is built with features `pdf` and the default `parquet`, with
`cargo auditable` for the Linux ones, `--locked`, and paths remapped to `/build` and `/cargo`.

The SBOM is made reproducible after `cargo cyclonedx` writes it: `scripts/sbom_pin.py` sets
`metadata.timestamp` to `SOURCE_DATE_EPOCH` in UTC and `serialNumber` to a UUID v5 of the
commit URL. One commit gives one SBOM, byte for byte. The SBOM container mounts the repository
at `/build`, so no bom-ref holds the host path.

Before `SHA256SUMS`, the script searches every tarball (extracted), the SBOM, `BUILDINFO` and
the formula for the repository path and `$HOME`. A hit exits 1 and names the file.

## Cutting a release

```bash
scripts/release.sh --snapshot --dry-run   # one line per command, nothing run
scripts/release.sh --snapshot             # any commit, dist/<version>-<shortsha>/
git tag v0.34.2                           # by hand, after review
scripts/release.sh --tag                  # HEAD must carry the tag
scripts/release.sh --tag --publish        # gh release create, then the PyPI upload, after the owner agrees
scripts/release.sh --tag --publish --testpypi   # the same, uploading to TestPyPI
```

Options: `--snapshot` (default), `--tag`, `--dry-run`, `--publish` (needs `--tag`), `--testpypi` (needs `--publish`), `--allow-blocked` (needs `--publish`), `--clean`. `--publish` refuses before any build while `BLOCKED_TARGETS` or `BLOCKED_ARTIFACTS` names anything, since the release would lack those files; `--allow-blocked` publishes it anyway
(drops the build volumes and `target/release-mac`). Exit 2 means a refusal before any build:
tracked files differ from `HEAD`, untracked files under `.cargo`, `crates` or `vendor`, a tool
is missing, the tag does not point at `HEAD`, or with `--publish` empty release notes (no
`## <version>` heading in `CHANGELOG.md`) and a tag on origin that is not the full commit
(`git ls-remote --tags origin`). Exit 1
means a build or a self-check failed. After each build the script runs `--version --json` on
the binary and compares version and commit, checks the ELF is static and the `lipo` archs
are `x86_64 arm64`, then runs the x86_64 slice under Rosetta.

### Prerequisites

- Docker Desktop (linux/arm64 native, linux/amd64 emulated).
- rustup, keg-only from Homebrew (`/opt/homebrew/opt/rustup/bin`), with toolchain
  `1.100.0` and targets `aarch64-apple-darwin` and `x86_64-apple-darwin`.
- `lipo`, `shasum`, `python3`, `file`, `arch`. `gh` only for `--publish`.
- A macOS host. `release.sh` runs on macOS only: it needs `lipo`, Rosetta and the Homebrew rustup.
- `cargo-auditable` and `cargo-cyclonedx` install on first use into the docker volume
  `bammetrics-cargo-tools`, at the versions `CARGO_AUDITABLE_VERSION` (0.7.8) and
  `CARGO_CYCLONEDX_VERSION` (0.5.10) of `scripts/release.env`. A different installed version is
  replaced by `cargo install --locked NAME@X.Y.Z`; a mismatch after that exits 1.

The pinned inputs (four image digests, `MAC_TOOLCHAIN`, `MACOSX_DEPLOYMENT_TARGET`,
`BLOCKED_TARGETS`, `MATURIN_VERSION`, `BLOCKED_ARTIFACTS`) live in `scripts/release.env`.

`--publish` creates the release as a draft with `--verify-tag`, uploads the files, then runs
`gh release edit --draft=false`. A failed upload leaves a draft, never a public release with
missing files. Before a rerun, delete that draft with `gh release delete v<version>`;
a second `gh release create` fails on the existing tag.

After `gh release edit --draft=false`, `--publish` runs
`maturin upload --non-interactive` on the wheels and the sdist that the run built and checked
(blocked artifacts are left out), with `--repository testpypi` under `--testpypi`. A failed
GitHub step uploads nothing. The token comes only from `MATURIN_PYPI_TOKEN` in the
environment. The script copies it to a shell variable at startup and unsets it, so no
`cargo`, `build.rs`, `maturin build` or `maturin sdist` sees it; only the `maturin upload`
command gets it, as a variable assignment in front of the command (never in an argument list `ps` shows). A dry run prints `MATURIN_PYPI_TOKEN=<token>`. A missing token
exits 2 before any build. `--publish` also runs `gh auth status` before any build and exits 2
when gh is not signed in. A PyPI upload cannot be undone: PyPI refuses a second
upload of the same file name even after a delete, so a bad version needs a new version number.
Try `--testpypi` first.

`gh release create` uploads every file `SHA256SUMS` lists plus `SHA256SUMS` and `BUILDINFO`, so
downloading all assets of the release into one directory and running `shasum -a 256 -c SHA256SUMS`
passes. The recipe files go up flat (`bioconda-meta.yaml`, `bioconda-build.sh`), the same names
as in `SHA256SUMS`.

`--publish --dry-run` also needs `MATURIN_PYPI_TOKEN` set. Any dummy value works for a dry run.

If the PyPI upload fails, whole or partway, the GitHub release is already public and stays so.
A rerun of the script stops at `gh release create` on the existing tag. Redo the upload by hand
with the token in the environment:

```bash
MATURIN_PYPI_TOKEN=... target/release-venv/bin/maturin upload --non-interactive \
  [--repository testpypi] --skip-existing dist/v<version>/bammetrics-<version>*.whl dist/v<version>/bammetrics-<version>.tar.gz
```

PyPI refuses a file it already holds. `--skip-existing` (in maturin 1.16.0) continues past
those. Without it, pass only the files PyPI lacks. The files in `dist/v<version>/` are the ones `SHA256SUMS` lists.

A run removes `SHA256SUMS` and `BUILDINFO` with the stale tarballs at its start.

### Wheels and the sdist

`MATURIN_VERSION` in `scripts/release.env` (1.16.0) is installed into `target/release-venv` on
the first run with `pip install --require-hashes -r scripts/maturin-requirements.txt` (the sha256
of every wheel PyPI lists for that version) and reused while `maturin --version` matches. A new
version needs new hashes in that file. The three wheels are one
`cp311-abi3` file per platform (Python 3.11 and later; features `pdf` and `parquet` from
`pyproject.toml`). Wheels and the sdist are built into `.work`, checked, then moved into the
output directory. The check lists `bammetrics/__init__.pyi` and the shared library, the
`lipo` archs of the macOS library (`x86_64 arm64`), the ELF architecture of each Linux
library and the `manylinux_2_17` tag that maturin's own audit gives; for the sdist
`pyproject.toml`, `Cargo.lock` and `vendor/noodles-cram/Cargo.toml`. The wheels and the sdist go through the leak check
(wheels are unzipped) and into `SHA256SUMS`.

The Linux wheels need zig on `PATH` and the targets `x86_64-unknown-linux-gnu` and
`aarch64-unknown-linux-gnu` on toolchain `1.100.0`:

```bash
rustup target add --toolchain 1.100.0 x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu
```

The script exits 2 before any build when one is missing and its wheel is not blocked. It also
exits 2 when `zig version` differs from `ZIG_VERSION` in `scripts/release.env` (0.17.1).

### Bioconda recipe

`release.sh` writes `bioconda/meta.yaml` and `build.sh` beside the artifacts (and flat copies, see
Artifacts), with the sha256 of `bammetrics-<ver>-src.tar.gz` (`git archive`, `gzip -n`). The recipe's
URL is that file as a release asset,
`https://github.com/nuin/bammetrics/releases/download/v<ver>/bammetrics-<ver>-src.tar.gz`, so the
hash in the recipe is the hash of the uploaded file, unchanged by tagging.
`scripts/conda-build.sh` points a copy of the recipe at the local file. The conda tools are pinned in `release.env`
(`CONDA_BUILD_VERSION`, `CONDA_FORGE_PINNING_VERSION`).

### Blocked artifacts

`BLOCKED_ARTIFACTS` in `scripts/release.env` (or the environment, space separated; `scripts/build-image.sh` exits 2 when it holds `image`) skips an
artifact and leaves it out of `SHA256SUMS`: `wheel-macos`, `wheel-linux-x86_64`,
`wheel-linux-aarch64`, `sdist`, `recipe`, `image`. Another name exits 2.

### Blocked targets

A target whose gate fails goes into `BLOCKED_TARGETS` in `scripts/release.env` (or the
environment, space separated). The script skips it, leaves it out of `SHA256SUMS` and the
formula, and builds the others.

### Shims and `BAMMETRICS_BIN`

To run the test harnesses against a release binary instead of `target/release/bammetrics`,
set `BAMMETRICS_BIN`. `crates/cli/tests/golden.rs`, `tests/concordance/cases.py` and
`benches/bench.py` read it.

| Shim | Runs the binary in | Variables |
|---|---|---|
| `scripts/linux-bammetrics` | a Docker container of the pinned runner image | `BM_LINUX_ARCH` (`amd64` or `arm64`), `BM_LINUX_BIN` (path of the Linux binary) |
| `scripts/rosetta-bammetrics` | the x86_64 slice, through `arch -x86_64` | `BM_MAC_BIN` (path of the universal binary) |

```bash
# release.sh removes dist/<dir>/.work at the end, so take the binary from the tarball
tar -xzf dist/v0.34.2/bammetrics-0.34.2-aarch64-unknown-linux-musl.tar.gz -C /tmp/bm
BM_LINUX_ARCH=arm64 BM_LINUX_BIN=/tmp/bm/bammetrics-0.34.2-aarch64-unknown-linux-musl/bammetrics \
  BAMMETRICS_BIN=$PWD/scripts/linux-bammetrics make golden
```

## Checks

- Unit: `make harness-test` covers the shims, the refusals, the dry run, the formula, the
  SBOM pin and `scripts/build-image.sh` (a stand-in `docker`).
- Gates: the golden suite and the concordance cases run against each binary through its shim.
- Manual, not run by `release.sh`: `cargo deny check` (in `RUST_ALPINE_IMAGE` with
  `cargo-deny` installed into the `bammetrics-cargo-tools` volume, `-w` at the repository),
  and `brew style bammetrics.rb` and `brew audit --strict bammetrics.rb` on the formula.

## Results

Filled from the runs of 0.34.2 at commit 0f5019e (`scripts/release.sh --snapshot --clean`, 17 min 29 s).
`BLOCKED_TARGETS` stays empty: no gate showed a difference in output bytes.

The spec's E2 row asks for libm results. The hs, wgs and gc_bias concordance modules write floating-point output, and they are equal on both musl binaries (669 of 669 each, Task 6).

Speed of the musl binaries against glibc, and the mimalloc decision: docs/benchmarks.md, section "musl against glibc (wave E2)".

### Gates

Golden is `cargo test --release -p bammetrics-cli --features pdf --test golden` with `BAMMETRICS_BIN` set to the tarball binary: 33 tests. Concordance is `tests/concordance/test_hs_metrics.py`, `test_wgs_metrics.py`, `test_gc_bias.py` and `test_variant_tools.py` through the shim of the target. Workspace is `cargo test --release --locked --workspace --exclude bammetrics-py` with the features of the PDF report, run in `RUST_ALPINE_IMAGE` on the platform of the target.

| Target | Golden | Concordance | Workspace tests | Result |
|---|---|---|---|---|
| `universal-apple-darwin`, arm64 half | 33 passed, 0 failed | 669 passed, 0 failed (82 min 41 s) | not run | pass |
| `universal-apple-darwin`, x86_64 half under Rosetta (`scripts/rosetta-bammetrics`) | 33 passed, 0 failed | not run | not run | pass |
| `aarch64-unknown-linux-musl` | 33 passed, 0 failed | 669 passed, 0 failed (2 h 09 min) | 1,646 passed, 1 failed (see notes) | pass |
| `x86_64-unknown-linux-musl` | 33 passed, 0 failed | 669 passed, 0 failed (2 h 11 min) | 1,647 passed, 0 failed | pass |

Notes on the runs, none of which changes a binary:

- The golden record `qc_report_html_pdf` holds a page count that depends on the length of the output path in the run provenance. Linux containers use `/tmp`, which is shorter than the macOS temporary directory, so the report is 6 pages and the record says 7. Run the container with `TMPDIR` set to a path as long as the macOS one (49 characters) and the record matches. The same binary gives 6 pages on macOS when the path is short.
- `a_materialized_tool_spills_under_the_chains_tmp_dir` and `an_unwritable_prefix_directory_fails_before_the_read` fail as root, which ignores a mode 0500 directory. Both pass as a non-root user in the same container.
- `cleanup::tests::forgetting_many_paths_oldest_first_is_not_quadratic` and `vcf::site_header::tests::many_distinct_keys_parse_in_linear_time` have a 2 s limit and failed once each on a loaded machine with the test profile at `lto=false`. Both pass on a rerun.
- `standard_input_is_indexed_and_needs_an_output_name` failed on arm64 in two runs and passed on amd64. The test writes a BAM into the standard input of `build-bam-index -`, which exits 2 at once without reading it, so the write gets a broken pipe when the child exits first. The tarball binary gives the expected message and exit code 2, and five pipes with `-o` give the same index. This is a race in the test, left for the owner.
- The workspace tests built with `CARGO_PROFILE_RELEASE_LTO=false` and 16 code generation units, because two fat-LTO test builds exceeded the 15.6 GiB of the Docker VM. Only the golden suite reads `BAMMETRICS_BIN`; the other tests run the binary their own build made.

### E3 artifacts (0.34.3)

Filled from `scripts/release.sh --snapshot --clean` at commit 82f8178 (`dist/0.34.3-82f8178`, exit 0, leak check clean). `SHA256SUMS` listed 11 files: the 3 tarballs, the 3 wheels, the sdist, `bammetrics-0.34.3-src.tar.gz`, `bioconda/meta.yaml`, `bioconda/build.sh` and the SBOM (the recipe files are flat copies, `bioconda-meta.yaml` and `bioconda-build.sh`, from the next run on). Wave E3 built and checked these locally; nothing was tagged, pushed or uploaded. `BLOCKED_ARTIFACTS` stays empty. The sdist and the source tarball were also searched for the builder's home directory path: 0 hits in 670 and 2,063 files.

`scripts/wheel-check.sh WHEEL PYTHON` ran each wheel: fresh venv, `pip install pytest pysam WHEEL`, 77 tools, `cmp` of the installed `__init__.pyi` against `bammetrics.pyi`, `pytest -q tests/python` from the repository. The corpus under `tests/corpus/out` (ignored by git) was copied in from the main checkout, because the tests build it with bwa, samtools and Picard otherwise.

#### Wheels

| Wheel | Python | Where | tests/python | Result |
|---|---|---|---|---|
| macOS universal2 | 3.11, 3.12, 3.13, 3.14 | macOS arm64, Homebrew Pythons | 501 passed, 6 skipped each | pass |
| macOS universal2, x86_64 half | none | Rosetta (`arch -x86_64`) | not run: no installed Python has an x86_64 slice and 3.11 or later (`lipo -archs`: Homebrew and uv Pythons arm64 only, `/usr/bin/python3` is 3.9.6) | none installed |
| manylinux2014 aarch64 | 3.11, 3.14 | `python:3.N-slim`, linux/arm64 | 492 passed, 15 skipped each | pass |
| manylinux2014 x86_64 | 3.11, 3.14 | `python:3.N-slim`, linux/amd64, emulated | 492 passed, 15 skipped each | pass |

Notes:

- The Linux containers mount the repository read-only at its own path, set `PYTHONDONTWRITEBYTECODE=1` and mount the musl `bammetrics` of the same release (`aarch64` or `x86_64` tarball) over `target/release/bammetrics`, which 17 tests of `tests/python` run as the command. Without that mount the macOS binary there fails with `Exec format error` (19 failures in the first x86_64 run, none in the wheel).
- 15 skips on Linux against 6 on macOS: tests that need tools the slim images lack.
- `tests/python/test_chain.py` fails about once in three full runs on any Python and any wheel: the JSON form of a run holds `Started on` with second resolution and the test masks only the Picard text form, so a run that crosses a second boundary differs in one digit. The first macOS runs on 3.11 and 3.13 each had one such failure; the reruns passed. The tests are not changed in this wave.

#### sdist

`pip install bammetrics-0.34.3.tar.gz` in a fresh Python 3.12 venv, then the import and the 77-tool check:

| Toolchain first on `PATH` | Version | Result |
|---|---|---|
| rustup `1.100.0` (the pinned toolchain) | rustc 1.100.0 (0ef1bc386 2026-11-09) | pass, 191 s |
| Homebrew | rustc 1.100.1 (20ddd0171 2026-11-25) | pass, 163 s |

The sdist holds `vendor/` and `Cargo.lock` but not `tests/data/doctor/ref.cram` (`.gitattributes` export-ignores it, it holds a home path). The wheel checks run `tests/python` from the repository, so the sdist build never needs the file. The README states the floor, rustc 1.92. The floor was tried in pinned images on linux/arm64, `apt-get install python3-venv python3-pip`, a venv on the image's Python 3.13, `pip install bammetrics-0.34.3.tar.gz` (sdist of `dist/0.34.3-82f8178`):

| Image | rustc | Result |
|---|---|---|
| `rust:1.91-trixie@sha256:867f1d1162913c401378a8504fb17fe2032c760dc316448766f150a130204aad` | 1.91.1 | fails: `rustc 1.91.1 is not supported by the following packages: krilla@0.8.2 requires rustc 1.92, krilla-svg@0.8.1 requires rustc 1.92` (the `pdf` feature); pip exit 1 |
| `rust:1.92-trixie@sha256:f58923369ba295ae1f60bc49d03f2c955a5c93a0b7d49acfb2b2a65bebaf350d` | 1.92 | pass: `Successfully installed bammetrics-0.34.3`, pip exit 0 |

#### Recipe

`scripts/conda-build.sh --wait dist/0.34.3-82f8178` in `MINIFORGE_IMAGE` with conda-build 26.9.1 and conda-forge-pinning 2026.11.30.12.03.06, against the local source tarball. The recipe's own test section ran in each build.

| Platform | Package | Size | Build time | Result |
|---|---|---|---|---|
| linux/arm64 | `bammetrics-0.34.3-h7f76633_0.conda` | 6,188,418 bytes | 321 s | pass, tests passed |
| linux/amd64 (emulated) | `bammetrics-0.34.3-h8569b68_0.conda` | 6,399,948 bytes | 622 s | pass, tests passed |

#### Image and Apptainer

See Image above: both images pass the three run checks; the arm64 image builds an SIF (13,434,880 bytes) with Apptainer 1.5.5 unprivileged, `exec` needs `--privileged` inside the Docker VM and prints the version with it. The amd64 image was not run under Apptainer.

### Time zones

Run at 0.34.2.

The two `case_utc!` cases (`picard_collect_arrays_variant_calling_metrics` and `verb_arrays_variant_calling`) pass in every golden run above. The table is the verb form of `verb_arrays_variant_calling` with `TZ=America/Toronto`, compared with the macOS output after the output path and the `Started on` line.

| Target | TZ | Result |
|---|---|---|
| `universal-apple-darwin` | America/Toronto | reference: `AUTOCALL_DATE` 2013-04-13T03:03:00-0400, `IMAGING_DATE` 2013-04-04T04:03:21-0400 |
| `aarch64-unknown-linux-musl` in `RUNNER_IMAGE` with `apk add tzdata` | America/Toronto | equal in all three files |
| `aarch64-unknown-linux-musl` in `RUNNER_IMAGE` without tzdata | America/Toronto | detail file differs: `2013-04-13T03:03:00+0000` and `2013-04-04T08:03:21+0000` for the two dates; summary and control code files equal |

Without tzdata the container cannot resolve the zone and prints the dates in UTC. A user who sets `TZ` in a bare Alpine image gets UTC offsets.

### Image

`scripts/build-image.sh DIST_DIR` runs one `docker buildx build --load` per platform and tags `bammetrics:<ver>-arm64` and `bammetrics:<ver>-amd64`. It never pushes, logs in or tags with a registry host. The version comes from the tarball names and the revision from `BUILDINFO`. The build context is the unpacked tarball under `target/image-build/<arch>`, so the repository is never sent to Docker. `IMAGE_BASE` in `scripts/release.env` is the pinned `alpine:3.22@sha256:...` (equal to `RUNNER_IMAGE`). The `Dockerfile` installs `bash`, `procps-ng` and `tzdata` at the versions of `IMAGE_PACKAGES` in `scripts/release.env` (`bash=5.2.37-r0 procps-ng=4.0.4-r3 tzdata=2026f-r0`, from `apk policy` in `IMAGE_BASE` on arm64 and amd64); Alpine keeps one version per branch, so an update there fails the build until the pins are raised. It copies the binary to `/usr/local/bin/bammetrics`, sets no `ENTRYPOINT` and `CMD ["bammetrics", "--help"]`, and carries the OCI labels `version`, `revision`, `licenses` and `source`. `docker buildx` warns `InvalidDefaultArgInFrom` because `ARG IMAGE_BASE` has no default; the script always passes it.

Run it as the calling user, so files written to a mount belong to that user:

```bash
docker run --rm --user $(id -u):$(id -g) -v $PWD:/data bammetrics:0.34.3-amd64 \
  bammetrics insert-size /data/in.bam -o /data/is.txt
```

Local run of the 0.34.3 snapshot (`dist/0.34.3-82f8178`, commit 82f8178). Size is the `DISK USAGE` column of `docker images` (the content size column reads 14 MB and 13.8 MB):

| Image | ID | Size | Result |
|---|---|---|---|
| `bammetrics:0.34.3-arm64` | `7410124580f0` | 49.8 MB | `insert-size tests/data/insert_size.bam`: the 10 lines from `## METRICS CLASS` on equal the universal macOS binary's; output owned by the calling user (uid 501, gid 20); `--version --json` exit 0 (version 0.34.3, commit 82f8178, features `parquet`, `pdf`); labels `version` 0.34.3 and `revision` the full commit; no entrypoint, `CMD ["bammetrics", "--help"]` |
| `bammetrics:0.34.3-amd64` (emulated) | `2baf97721fa5` | 48.6 MB | same checks, same result |

Apptainer 1.5.5, run in Docker on arm64 from the pinned image `ghcr.io/apptainer/apptainer@sha256:bf62d7cae28fe1ec3a728d64975fa738bc89bb073a1f085531e7a64ac959b1bc`:

```bash
APPTAINER=ghcr.io/apptainer/apptainer@sha256:bf62d7cae28fe1ec3a728d64975fa738bc89bb073a1f085531e7a64ac959b1bc
docker save bammetrics:0.34.3-arm64 -o bm.tar
docker run --rm -v $PWD:/w -w /w $APPTAINER apptainer build bammetrics.sif docker-archive:///w/bm.tar
docker run --rm --privileged -v $PWD:/w -w /w $APPTAINER apptainer exec bammetrics.sif bammetrics --version --json
```

`build` ran without privileges and made a 13.4 MB SIF (13,434,880 bytes) from the 0.34.3 arm64 image. `exec` without `--privileged` fails (`Failed to create user namespace`, the Docker VM sets `unprivileged_userns_clone` to 0) and with `--privileged` prints the version, exit 0. Only Apptainer inside the Docker VM needed `--privileged`: an HPC host with Apptainer installed runs `apptainer exec bammetrics.sif bammetrics --version` as an ordinary user. This tested the arm64 image only; the amd64 image was not run under Apptainer.

For an HPC user with Docker on the build host: `apptainer build bammetrics.sif docker-daemon://bammetrics:0.34.3-amd64`. Without Docker, an image pushed to a registry later can be pulled with `apptainer pull docker://...`; nothing is pushed in this wave.

### Old glibc

Run at 0.34.2.

| Image | Binary | Result |
|---|---|---|
| `CENTOS_IMAGE` (CentOS 7.9, glibc 2.17, amd64) | `x86_64-unknown-linux-musl` tarball binary | `--version --json` exits 0 with version 0.34.2; `insert-size tests/data/insert_size.bam` gives the macOS bytes after the `Started on` line |
| `CENTOS_IMAGE` | `scripts/build-linux.sh` fallback | builds in 5 min 17 s (static-pie, features `parquet` only, no `pdf`, commit not recorded); `--version --json` exits 0 with version 0.34.2 |

### Reproducibility

Run at 0.34.2.

Two runs of `scripts/release.sh --snapshot --clean` at commit 0f5019e. The second ran after dropping the build volumes and `target/release-mac`. These hashes predate the licence files in the tarballs (27e0aaa), so a build of a later commit gives other hashes.

| Target | Run 1 sha256 | Run 2 sha256 | Result |
|---|---|---|---|
| `aarch64-unknown-linux-musl` | `6463577d2b9d5fc83689b6ebefc17b15d89621f79cf9b500298c49e0abdb1fb7` | same | equal |
| `x86_64-unknown-linux-musl` | `58130cad96eb42ad015e7b0bafa552c3593bec831180d9b08ecc880244573cdc` | same | equal |
| `universal-apple-darwin` | `e0515bfca92b56c0342674bd9c6a9074bb6baf37b55bfa16efbb7eafa8b07542` | same | equal |
| SBOM (`bammetrics-0.34.2.cdx.json`) | `db4e22406bdbe30806df1cafe3aff2fbee75c940d8120e1ffcc5a103e0102f3d` | same | equal |

`SHA256SUMS`, `BUILDINFO` and `bammetrics.rb` are also byte-identical between the two runs.

`scripts/build-linux.sh` (the fallback for old glibc hosts) uses the unpinned `rust:1-alpine` image, so its output is not reproducible.

### SBOM and formula

| Check | Result |
|---|---|
| SBOM components | 194 (6 of them workspace crates), CycloneDX 1.5 |
| `cargo deny` licenses, sources | ok |
| `cargo deny` advisories | failed: RUSTSEC-2026-0206, rustybuzz unmaintained; pinned at krilla's version for feature `pdf`; left for the owner |
| `cargo deny` bans | failed: two versions of `syn`; left for the owner |
| `brew style` | no offenses |
| `brew audit --strict` | 1 problem: `version` is redundant with the url; the formula keeps the line |
