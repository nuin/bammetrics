#!/usr/bin/env bash
# The Go binding (bindings/go): build the library, run its tests on macOS, then on linux/arm64.
#
#   scripts/embed-go.sh [--mac | --linux]       default both
#
# macOS: the release CLI and libbammetrics_embed.a of this commit (cargo build --release), go vet,
# go test -race. Linux: in RUST_ALPINE_IMAGE the same commit's CLI and a musl staticlib, then in
# GO_IMAGE (release.env) with gcc, musl-dev and llvm-libunwind-static, go test -race. The archive
# goes in CGO_LDFLAGS: cmd/go refuses it in a #cgo line (fat LTO objects carry __LLVM,__bitcode).
# Environment: BAMMETRICS_TARGET_DIR replaces the macOS cargo target dir (default target); BAMMETRICS_PREBUILT=1
# skips the cargo build and uses the CLI and library already in that dir (built from this commit).
# Exit 2: refused before any build. Exit 1: a build or a test failed.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=release.env
. "$repo/scripts/release.env"
cd "$repo"

die() { echo "embed-go.sh: $*" >&2; exit 2; }
fail() { echo "embed-go.sh: $*" >&2; exit 1; }

mode="${1:-all}"
case "$mode" in all|--mac|--linux) ;; *) die "usage: embed-go.sh [--mac | --linux]" ;; esac

/usr/bin/diff -q crates/embed/include/bammetrics.h bindings/go/include/bammetrics.h >/dev/null \
  || die "bindings/go/include/bammetrics.h differs from crates/embed/include/bammetrics.h"
command -v go >/dev/null || die "go is not on PATH"

mac() {
  local target="${BAMMETRICS_TARGET_DIR:-$repo/target}"
  [ "${BAMMETRICS_PREBUILT:-0}" = 1 ] || CARGO_TARGET_DIR="$target" cargo build --release --locked -p bammetrics-cli -p bammetrics-embed \
    || fail "cargo build"
  (
    cd bindings/go
    export CGO_LDFLAGS="$target/release/libbammetrics_embed.a"
    export BAMMETRICS_REPO="$repo" BAMMETRICS_CLI="$target/release/bammetrics"
    go vet . || exit 1
    go test -race -count=1 -v . || exit 1
  ) || fail "go test on macOS"
}

linux() {
  command -v docker >/dev/null || die "docker is not on PATH"
  local work="$repo/target/embed-go-linux"
  mkdir -p "$work/bin" "$work/lib"
  local target=aarch64-unknown-linux-musl
  docker run --rm --platform linux/arm64 \
    -v "$repo:$repo" -w "$repo" \
    -v "$(cd "$repo" && cd "$(git rev-parse --git-common-dir)" && pwd):$(cd "$repo" && cd "$(git rev-parse --git-common-dir)" && pwd):ro" \
    -v bammetrics-cargo-registry:/usr/local/cargo/registry \
    -v bammetrics-go-target-arm64:/target \
    -e CARGO_TARGET_DIR=/target \
    "$RUST_ALPINE_IMAGE" sh -euc "
      apk add --no-cache musl-dev git >/dev/null
      git config --global --add safe.directory '*'
      cargo build --release --locked -p bammetrics-cli --target $target
      cargo rustc --release --locked -p bammetrics-embed --lib --crate-type staticlib --target $target
      cp /target/$target/release/bammetrics $work/bin/bammetrics
      cp /target/$target/release/libbammetrics_embed.a $work/lib/libbammetrics.a
      chown -R $(id -u):$(id -g) $work
    " || fail "linux build"
  docker run --rm --platform linux/arm64 \
    -v "$repo:/repo" -v "$work:/linux:ro" \
    "$GO_IMAGE" sh -euc '
      apk add --no-cache gcc musl-dev llvm-libunwind-static >/dev/null
      mkdir /build && cp -r /repo/bindings/go/. /build && cd /build
      export CGO_LDFLAGS=/linux/lib/libbammetrics.a BAMMETRICS_REPO=/repo BAMMETRICS_CLI=/linux/bin/bammetrics
      go version
      go vet .
      go test -race -count=1 -v .
    ' || fail "go test on linux/arm64"
}

[ "$mode" = --linux ] || mac
[ "$mode" = --mac ] || linux
echo "embed-go.sh: ok"
