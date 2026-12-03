#!/usr/bin/env bash
# The C library of bammetrics-embed for glibc Linux (docs/embedding.md, docs/release.md).
#
#   scripts/embed-gnu.sh [TRIPLE ...]       build, default both gnu triples
#   scripts/embed-gnu.sh --check DIR LIBS   check DIR/libbammetrics.so and .a (run in the glibc image)
#
# Build: for each triple, `cargo rustc` of the pinned toolchain (release.env MAC_TOOLCHAIN)
# makes a cdylib and a staticlib. zig is the linker (`zig cc -target <arch>-linux-gnu.2.17`), so
# the .so needs no symbol newer than glibc 2.17. Output: target/embed/<triple>/libbammetrics.so
# (SONAME libbammetrics.so) and libbammetrics.a. Environment: RUSTFLAGS and SOURCE_DATE_EPOCH
# pass through, EMBED_OUT replaces target/embed.
# Exit 2: refused before any build (unknown triple, zig other than ZIG_VERSION, missing rustup
# target). Exit 1: a build or a check failed.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=release.env
. "$repo/scripts/release.env"

die() { echo "embed-gnu.sh: $*" >&2; exit 2; }
fail() { echo "embed-gnu.sh: $*" >&2; exit 1; }

if [ "${1-}" = "--check" ]; then
  [ "$#" = 3 ] || die "usage: embed-gnu.sh --check DIR LIBS"
  dir="$2" libs="$3"
  so="$dir/libbammetrics.so"
  objdump -p "$so" | grep -Eq 'SONAME +libbammetrics\.so$' || fail "$so has no SONAME libbammetrics.so"
  top="$(objdump -T "$so" | grep -o 'GLIBC_[0-9.]*' | sort -Vu | tail -n 1)"
  [ "$(printf '%s\nGLIBC_2.17\n' "$top" | sort -V | tail -n 1)" = GLIBC_2.17 ] \
    || fail "$so needs $top, newer than GLIBC_2.17"
  exports="$(objdump -T "$so" | grep -c ' bm_[a-z_]*$' || true)"
  [ "$exports" = 13 ] || fail "$so exports $exports bm_ symbols, expected 13"
  tmp="$(mktemp -d)"
  trap 'rm -rf "$tmp"' EXIT
  smoke="crates/embed/tests/c/smoke.c"
  cc -std=c11 -I crates/embed/include "$smoke" -L"$dir" -lbammetrics -Wl,-rpath,"$dir" -o "$tmp/smoke-so"
  # shellcheck disable=SC2086
  cc -std=c11 -I crates/embed/include "$smoke" "$dir/libbammetrics.a" $libs -o "$tmp/smoke-a"
  for kind in so a; do
    got="$("$tmp/smoke-$kind" "$tmp/out-$kind" | tr '\n' ' ')"
    for want in 'abi=1 ' 'chain=0 ok=1 ' 'usage=2 '; do
      case "$got" in *"$want"*) ;; *) fail "smoke.c against libbammetrics.$kind printed '$got', missing '$want'" ;; esac
    done
  done
  exit 0
fi

triples=("$@")
[ "${#triples[@]}" -gt 0 ] || triples=(x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu)
for t in "${triples[@]}"; do
  case "$t" in
    x86_64-unknown-linux-gnu|aarch64-unknown-linux-gnu) ;;
    *) die "unknown target $t (x86_64-unknown-linux-gnu, aarch64-unknown-linux-gnu)" ;;
  esac
done
found="$(zig version 2>/dev/null || true)"
[ "$found" = "$ZIG_VERSION" ] || die "zig is '${found:-missing}', release.env pins ZIG_VERSION=$ZIG_VERSION"
rustup="$(command -v rustup || true)"
if [ -z "$rustup" ] && command -v brew >/dev/null 2>&1; then
  candidate="$(brew --prefix rustup 2>/dev/null)/bin/rustup"
  [ -x "$candidate" ] && rustup="$candidate"
fi
[ -n "$rustup" ] || die "missing tool: rustup"
installed="$("$rustup" target list --toolchain "$MAC_TOOLCHAIN" --installed 2>/dev/null || true)"
for t in "${triples[@]}"; do
  echo "$installed" | grep -qx "$t" \
    || die "rustup toolchain $MAC_TOOLCHAIN lacks target $t (rustup target add --toolchain $MAC_TOOLCHAIN $t)"
done
sysroot="$("$rustup" run "$MAC_TOOLCHAIN" rustc --print sysroot)"

# zig takes `-target`; cargo and cc add `--target=<triple>` and the cortex-a53 erratum flag,
# which zig refuses, so the wrapper drops both. ZCC_TARGET names the zig target.
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cat > "$tmp/zcc" <<'WRAP'
#!/bin/sh
for a; do
  case "$a" in
    --target=*|-Wl,--fix-cortex-a53-843419) ;;
    *) set -- "$@" "$a" ;;
  esac
  shift
done
exec zig cc -target "$ZCC_TARGET" "$@"
WRAP
chmod 755 "$tmp/zcc"

out="${EMBED_OUT:-$repo/target/embed}"
build_dir="$repo/target/embed-gnu"
for t in "${triples[@]}"; do
  upper="$(echo "$t" | tr 'a-z-' 'A-Z_')"
  lower="${t//-/_}"
  export ZCC_TARGET="${t%%-*}-linux-gnu.2.17"
  export "CC_$lower=$tmp/zcc" "CARGO_TARGET_${upper}_LINKER=$tmp/zcc"
  # cdylib then staticlib; the shared dependencies compile once.
  for kind in cdylib staticlib; do
    extra=()
    [ "$kind" = cdylib ] && extra=(-- -C link-arg=-Wl,-soname,libbammetrics.so)
    ( cd "$repo" && env PATH="$sysroot/bin:$PATH" RUSTC="$sysroot/bin/rustc" CARGO_TARGET_DIR="$build_dir" \
        "$rustup" run "$MAC_TOOLCHAIN" cargo rustc --release --locked -p bammetrics-embed --lib \
        --crate-type "$kind" --target "$t" ${extra[@]+"${extra[@]}"} ) || fail "$kind build for $t failed"
  done
  mkdir -p "$out/$t"
  cp "$build_dir/$t/release/libbammetrics_embed.so" "$out/$t/libbammetrics.so"
  cp "$build_dir/$t/release/libbammetrics_embed.a" "$out/$t/libbammetrics.a"
  echo "embed-gnu.sh: $out/$t/libbammetrics.so and libbammetrics.a" >&2
done
