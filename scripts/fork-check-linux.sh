#!/bin/bash
# scripts/fork-check-linux.sh: tests/python/test_fork.py on Linux, linux/arm64 only.
# Builds the aarch64 manylinux2014 wheel with maturin and zig (the pins of release.env, the
# toolchain MAC_TOOLCHAIN), then installs it with pytest in PYTHON_311_IMAGE and PYTHON_314_IMAGE
# and runs the test inside each. The repository is mounted read-only at its own path; pytest
# writes to a tmp dir. Needs docker running, zig at ZIG_VERSION and .venv/bin/maturin at
# MATURIN_VERSION (make python-test makes the venv). Exit 2: a tool is missing or has the wrong
# version; any other non-zero exit: the build or a test failed.
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=release.env
. "$here/scripts/release.env"
cd "$here"
need() { command -v "$1" >/dev/null || { echo "fork-check-linux: $1 not found" >&2; exit 2; }; }
need docker; need zig; need rustup
[ "$(zig version)" = "$ZIG_VERSION" ] || { echo "fork-check-linux: zig is $(zig version), release.env pins $ZIG_VERSION" >&2; exit 2; }
maturin="$here/.venv/bin/maturin"
[ "$("$maturin" --version 2>/dev/null || true)" = "maturin $MATURIN_VERSION" ] \
  || { echo "fork-check-linux: $maturin is not maturin $MATURIN_VERSION (make python-test)" >&2; exit 2; }
docker info >/dev/null 2>&1 || { echo "fork-check-linux: docker is not running" >&2; exit 2; }
sysroot=$(rustup run "$MAC_TOOLCHAIN" rustc --print sysroot)
dist="$here/target/fork-check/dist"
rm -rf "$dist"
mkdir -p "$dist"
env PATH="$sysroot/bin:$PATH" RUSTC="$sysroot/bin/rustc" CARGO_TARGET_DIR="$here/target/fork-check/build" \
  "$maturin" build --release --locked --zig --target aarch64-unknown-linux-gnu \
  --compatibility manylinux2014 --out "$dist"
wheel=$(ls "$dist"/bammetrics-*-manylinux*_aarch64.whl)
for image in "$PYTHON_311_IMAGE" "$PYTHON_314_IMAGE"; do
  echo "fork-check-linux: $image"
  docker run --rm --platform linux/arm64 \
    -v "$here":"$here":ro -v "$dist":/dist:ro -w "$here" \
    "$image" sh -euc '
      python -m venv /tmp/venv
      /tmp/venv/bin/pip install -q pytest /dist/*.whl
      /tmp/venv/bin/python -m pytest tests/python/test_fork.py -q -p no:cacheprovider --basetemp=/tmp/pt
    '
done
