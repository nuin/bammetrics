#!/usr/bin/env bash
# The Nim binding (bindings/nim): macOS nimble test, then linux/arm64 in the pinned Alpine image.
#
#   scripts/embed-nim.sh [--mac-only | --linux-only]
#
# Environment: BAMMETRICS_CLI and BAMMETRICS_LIB (the release CLI and libbammetrics_embed.a of
# this commit; default target/release of this tree). Linux builds the musl archive and the CLI
# with cargo in RUST_ALPINE_IMAGE into target/embed-nim-linux (cached), then runs nimble test
# with apk's Nim. No package is published.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=release.env
. "$repo/scripts/release.env"
mode="${1-all}"

mac() {
  local cli="${BAMMETRICS_CLI:-$repo/target/release/bammetrics}"
  local lib="${BAMMETRICS_LIB:-$repo/target/release/libbammetrics_embed.a}"
  (cd "$repo/bindings/nim" && BAMMETRICS_REPO="$repo" BAMMETRICS_CLI="$cli" BAMMETRICS_LIB="$lib" nimble test -y)
  # The test binary links the archive: no libbammetrics dylib in its load commands.
  local bin
  bin="$(mktemp -d)/test_bammetrics"
  (cd "$repo/bindings/nim" && BAMMETRICS_LIB="$lib" nim c --hints:off -o:"$bin" tests/test_bammetrics.nim)
  if otool -L "$bin" | grep -q libbammetrics; then
    echo "embed-nim.sh: the test binary links a libbammetrics dylib" >&2
    exit 1
  fi
  otool -L "$bin"
}

linux() {
  local out="$repo/target/embed-nim-linux"
  mkdir -p "$out"
  docker run --rm --platform linux/arm64 \
    -v "$repo:/repo:ro" -v "$out:/out" \
    -e CARGO_TARGET_DIR=/out/target -e CARGO_HOME=/out/cargo \
    "$RUST_ALPINE_IMAGE" sh -ec '
      apk add --no-cache nim nimble pcre gcc musl-dev llvm-libunwind-static git python3 >/dev/null
      nim --version | head -1
      cd /repo
      cargo build --release --locked -p bammetrics-embed -p bammetrics-cli
      rm -rf /out/pkg && cp -r /repo/bindings/nim /out/pkg && cd /out/pkg
      BAMMETRICS_REPO=/repo BAMMETRICS_CLI=/out/target/release/bammetrics \
        BAMMETRICS_LIB=/out/target/release/libbammetrics_embed.a nimble test -y
    '
}

case "$mode" in
  --mac-only) mac ;;
  --linux-only) linux ;;
  all) mac; linux ;;
  *) echo "usage: embed-nim.sh [--mac-only | --linux-only]" >&2; exit 2 ;;
esac
