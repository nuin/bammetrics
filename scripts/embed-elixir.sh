#!/usr/bin/env bash
# The Elixir binding (bindings/elixir): ExUnit on this host, the Hex file list, then ExUnit
# on linux/arm64.
#
#   scripts/embed-elixir.sh            all three
#   scripts/embed-elixir.sh --mac      ExUnit and the Hex file list on this host only
#   scripts/embed-elixir.sh --linux    the linux/arm64 run only
#
# Host: `mix test` builds the NIF crate (native/bammetrics_nif, crates/embed by path) and
# compares it with the CLI of BAMMETRICS_CLI (default target/release/bammetrics, built by
# `cargo build --release -p bammetrics-cli` when absent). `mix hex.build --unpack` must list
# lib, the NIF sources, mix.exs and README.md only, and priv/native only bammetrics_nif.so.
# Linux: ELIXIR_IMAGE (Elixir 1.20 on OTP 29, Debian) with the Rust toolchain of
# RUST_GLIBC_IMAGE copied into the volume bammetrics-elixir-rust. The container copies the
# repository to /build, builds the CLI and the NIF into the volume
# bammetrics-elixir-target-arm64 and runs `mix test`. Exit 1: a step failed.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=release.env
. "$repo/scripts/release.env"
project="$repo/bindings/elixir"

fail() { echo "embed-elixir.sh: $*" >&2; exit 1; }

mac() {
  local cli="${BAMMETRICS_CLI:-$repo/target/release/bammetrics}"
  if [ ! -x "$cli" ]; then
    (cd "$repo" && cargo build --release --locked -p bammetrics-cli)
  fi
  cd "$project"
  mix deps.get
  BAMMETRICS_CLI="$cli" BAMMETRICS_REPO="$repo" mix test
  local natives
  natives="$(/bin/ls _build/test/lib/bammetrics/priv/native)"
  [ "$natives" = bammetrics_nif.so ] || fail "priv/native holds: $natives"
  local unpacked
  unpacked="$(mktemp -d)"
  trap 'rm -rf "$unpacked"' RETURN
  mix hex.build --unpack -o "$unpacked/pkg" >/dev/null
  local files want
  files="$(cd "$unpacked/pkg" && find . -type f ! -name hex_metadata.config | LC_ALL=C sort | tr '\n' ' ')"
  want="./README.md ./lib/bammetrics.ex ./lib/bammetrics/native.ex ./lib/bammetrics/port.ex ./mix.exs ./native/bammetrics_nif/Cargo.lock ./native/bammetrics_nif/Cargo.toml ./native/bammetrics_nif/src/lib.rs "
  [ "$files" = "$want" ] || fail "mix hex.build lists: $files"
  echo "embed-elixir.sh: hex package files: $files"
}

linux() {
  docker volume create bammetrics-elixir-rust >/dev/null
  docker volume create bammetrics-elixir-target-arm64 >/dev/null
  docker run --rm --platform linux/arm64 -v bammetrics-elixir-rust:/opt/rust "$RUST_GLIBC_IMAGE" \
    sh -c 'test -x /opt/rust/cargo/bin/cargo || cp -a /usr/local/cargo /usr/local/rustup /opt/rust/'
  docker run --rm --platform linux/arm64 \
    -v "$repo:/repo:ro" \
    -v bammetrics-elixir-rust:/opt/rust \
    -v bammetrics-elixir-target-arm64:/target \
    -e RUSTUP_HOME=/opt/rust/rustup -e CARGO_HOME=/opt/rust/cargo \
    -e LANG=C.UTF-8 -e MIX_ENV=test \
    "$ELIXIR_IMAGE" bash -euo pipefail -c '
      export PATH=/opt/rust/cargo/bin:$PATH
      rustc --version
      mkdir -p /build
      tar -C /repo -cf - Cargo.toml Cargo.lock crates vendor tests/data docs/cli.md bindings/fixture \
          --exclude=bindings/elixir/_build --exclude=bindings/elixir/deps \
          --exclude=bindings/elixir/priv --exclude=bindings/elixir/native/bammetrics_nif/target \
          bindings/elixir | tar -C /build -xf -
      cd /build
      CARGO_TARGET_DIR=/target/cli cargo build --release --locked -p bammetrics-cli
      cd bindings/elixir
      mix local.hex --force >/dev/null
      mix deps.get
      CARGO_TARGET_DIR=/target/nif BAMMETRICS_CLI=/target/cli/release/bammetrics BAMMETRICS_REPO=/build mix test
      natives="$(ls _build/test/lib/bammetrics/priv/native)"
      [ "$natives" = bammetrics_nif.so ] || { echo "priv/native holds: $natives" >&2; exit 1; }
    '
}

case "${1-}" in
  --mac) mac ;;
  --linux) linux ;;
  "") mac; linux ;;
  *) echo "usage: embed-elixir.sh [--mac | --linux]" >&2; exit 2 ;;
esac
