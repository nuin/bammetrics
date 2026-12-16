#!/usr/bin/env bash
# The R package (bindings/r) built and tested on macOS and on linux/arm64.
#
#   scripts/embed-r.sh [mac|tarball|check|linux ...]   default: all four, in that order
#
# mac      R CMD INSTALL bindings/r into target/rlib, then testthat (tests/testthat).
# tarball  scripts/r-package.sh: the vendored source tarball, installed offline, testthat.
# check    R CMD check --no-manual --as-cran on that tarball, offline; the log in
#          target/r-package/check.log, its NOTE, WARNING and ERROR lines printed.
# linux    in R_IMAGE (scripts/release.env) on linux/arm64: rustup with MAC_TOOLCHAIN,
#          the CLI of this tree built (no LTO), the tarball installed offline, testthat.
#
# Environment: BAMMETRICS_CLI (the macOS CLI, default target/release/bammetrics),
# BAMMETRICS_REPO (default this tree). target/rlib must hold testthat; without it the
# script installs testthat there from CRAN. Docker volumes: bammetrics-r-rustup,
# bammetrics-r-cargo, bammetrics-r-target.
# Exit 1: a step failed. Exit 2: an unknown step.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=release.env
. "$repo/scripts/release.env"

fail() { echo "embed-r.sh: $*" >&2; exit 1; }

steps=("$@")
[ "${#steps[@]}" -gt 0 ] || steps=(mac tarball check linux)
for s in "${steps[@]}"; do
  case "$s" in mac|tarball|check|linux) ;; *) echo "embed-r.sh: unknown step $s" >&2; exit 2 ;; esac
done

rlib="$repo/target/rlib"
cli="${BAMMETRICS_CLI:-$repo/target/release/bammetrics}"
export BAMMETRICS_REPO="${BAMMETRICS_REPO:-$repo}"
version="$(/usr/bin/sed -n 's/^Version: //p' "$repo/bindings/r/DESCRIPTION")"
tarball="$repo/target/r-package/bammetrics_${version}.tar.gz"

testthat_lib() {
  mkdir -p "$rlib"
  if ! R_LIBS="$rlib" Rscript -e 'quit(status = !requireNamespace("testthat", quietly = TRUE))' 2>/dev/null; then
    Rscript -e "install.packages('testthat', lib = '$rlib', repos = 'https://cloud.r-project.org')"
  fi
}

run_tests() { # DIR LIB
  (cd "$1" && R_LIBS="$2:$rlib" BAMMETRICS_CLI="$cli" Rscript -e \
    'library(testthat); library(bammetrics); test_dir(".", package = "bammetrics", load_package = "installed", reporter = "summary", stop_on_failure = TRUE)')
}

step_mac() {
  [ -x "$cli" ] || fail "no CLI at $cli (BAMMETRICS_CLI)"
  testthat_lib
  BM_KEEP_TARGET=1 R CMD INSTALL --library="$rlib" --no-docs "$repo/bindings/r" > "$repo/target/r-install.log" 2>&1 \
    || { tail -40 "$repo/target/r-install.log" >&2; fail "R CMD INSTALL bindings/r failed"; }
  run_tests "$repo/bindings/r/tests/testthat" "$rlib" || fail "testthat failed on macOS"
  echo "embed-r.sh: mac: testthat passed"
}

step_tarball() {
  testthat_lib
  BAMMETRICS_CLI="$cli" R_LIBS_TEST="$rlib" "$repo/scripts/r-package.sh" || fail "the tarball route failed"
}

step_check() {
  [ -f "$tarball" ] || fail "no $tarball (step tarball)"
  testthat_lib
  local dir="$repo/target/r-package/check" home
  rm -rf "$dir"
  mkdir -p "$dir"
  home="$(mktemp -d)"
  local status=0
  (cd "$dir" && CARGO_HOME="$home" CARGO_NET_OFFLINE=true R_LIBS="$rlib" BAMMETRICS_CLI="$cli" \
    _R_CHECK_CRAN_INCOMING_REMOTE_=false R CMD check --no-manual --as-cran "$tarball") \
    > "$repo/target/r-package/check.log" 2>&1 || status=$?
  rm -rf "$home"
  grep -E '(NOTE|WARNING|ERROR)$|^Status:' "$repo/target/r-package/check.log" || true
  [ "$status" = 0 ] || fail "R CMD check exited $status (target/r-package/check.log)"
}

step_linux() {
  [ -f "$tarball" ] || fail "no $tarball (step tarball)"
  [ -n "${R_IMAGE:-}" ] || fail "release.env has no R_IMAGE"
  docker run --rm --platform linux/arm64 \
    -v "$repo:/repo:ro" -v "$tarball:/pkg/bammetrics.tar.gz:ro" \
    -v bammetrics-r-rustup:/opt/rustup -v bammetrics-r-cargo:/opt/cargo -v bammetrics-r-target:/target \
    -e RUSTUP_HOME=/opt/rustup -e CARGO_HOME=/opt/cargo -e TOOLCHAIN="$MAC_TOOLCHAIN" \
    "$R_IMAGE" bash -euo pipefail -c '
      export DEBIAN_FRONTEND=noninteractive
      apt-get update -qq >/dev/null
      apt-get install -y -qq --no-install-recommends r-cran-testthat python3 curl ca-certificates >/dev/null
      if [ ! -x /opt/cargo/bin/rustup ]; then
        curl -sSf https://sh.rustup.rs | sh -s -- -y --no-modify-path --profile minimal --default-toolchain "$TOOLCHAIN" >/dev/null
      fi
      export PATH=/opt/cargo/bin:$PATH
      rustup toolchain install "$TOOLCHAIN" --profile minimal >/dev/null 2>&1
      rustup default "$TOOLCHAIN" >/dev/null
      echo "embed-r.sh: linux: $(R --version | head -n 1); $(cargo --version)"
      # The CLI of this tree, for the byte comparison (LTO off: same output, shorter build).
      CARGO_TARGET_DIR=/target CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 \
        cargo build --release --locked -q -p bammetrics-cli --manifest-path /repo/Cargo.toml
      lib=$(mktemp -d)
      home=$(mktemp -d)
      CARGO_HOME=$home CARGO_NET_OFFLINE=true R CMD INSTALL --library="$lib" /pkg/bammetrics.tar.gz > /tmp/install.log 2>&1 \
        || { tail -40 /tmp/install.log; exit 1; }
      echo "embed-r.sh: linux: installed offline, bammetrics.so $(du -h "$lib/bammetrics/libs/bammetrics.so" | cut -f1)"
      work=$(mktemp -d)
      tar -xzf /pkg/bammetrics.tar.gz -C "$work" bammetrics/tests
      cd "$work/bammetrics/tests/testthat"
      R_LIBS=$lib BAMMETRICS_REPO=/repo BAMMETRICS_CLI=/target/release/bammetrics Rscript -e \
        "library(testthat); library(bammetrics); test_dir(\".\", package = \"bammetrics\", load_package = \"installed\", reporter = \"summary\", stop_on_failure = TRUE)"
    ' || fail "the linux/arm64 run failed"
  echo "embed-r.sh: linux: testthat passed"
}

for s in "${steps[@]}"; do
  "step_$s"
done
