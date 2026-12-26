#!/usr/bin/env bash
# Build the BAMmetrics release artifacts from one commit: two static musl
# Linux binaries (Docker, pinned images), the macOS universal binary (rustup
# toolchain pinned in release.env), one tarball each, the C library of
# bammetrics-embed per target (libbammetrics-<version>-<target>.tar.gz: the
# headers, the static library, on macOS the universal dylib, a pkg-config file),
# glibc libraries per Linux architecture (libbammetrics-<version>-<arch>-unknown-linux-gnu.tar.gz:
# libbammetrics.so and .a built by scripts/embed-gnu.sh with zig, symbols up to glibc 2.17),
# three cp311-abi3 wheels
# (macOS universal2, manylinux2014 x86_64 and aarch64 through zig) and the sdist
# (maturin pinned in release.env, in target/release-venv), the source tarball
# (git archive) with the bioconda recipe, SHA256SUMS, BUILDINFO.
#
#   scripts/release.sh [--snapshot | --tag] [--dry-run] [--publish [--testpypi] [--allow-blocked]] [--clean]
#
# --snapshot (default)  dist/<version>-<shortsha>/, any commit
# --tag                 dist/v<version>/, HEAD must carry the tag v<version>
# --dry-run             print one line per command, run none
# --publish             gh release create as a draft, then published, then maturin
#                       upload of the wheels and sdist (needs --tag, MATURIN_PYPI_TOKEN and a signed-in gh)
# --testpypi            upload to TestPyPI instead of PyPI (needs --publish)
# --allow-blocked       let --publish go on with BLOCKED_TARGETS or BLOCKED_ARTIFACTS set
#                       (a release missing those files); without it --publish refuses
# --clean               drop the build volumes and target/release-mac first
#
# Exit 2: refused before any build. Exit 1: a build or a self-check failed.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
cd "$repo"
blocked_from_env="${BLOCKED_TARGETS-}"
blocked_artifacts_from_env="${BLOCKED_ARTIFACTS-}"
# shellcheck source=release.env
. "$repo/scripts/release.env"
BLOCKED_TARGETS="${BLOCKED_TARGETS-} $blocked_from_env"
BLOCKED_ARTIFACTS="${BLOCKED_ARTIFACTS-} $blocked_artifacts_from_env"

mode=snapshot dry=0 publish=0 testpypi=0 clean=0 allow_blocked=0
die() { echo "release.sh: $*" >&2; exit 2; }
for arg in "$@"; do
  case "$arg" in
    --snapshot) mode=snapshot ;;
    --tag) mode=tag ;;
    --dry-run) dry=1 ;;
    --publish) publish=1 ;;
    --testpypi) testpypi=1 ;;
    --allow-blocked) allow_blocked=1 ;;
    --clean) clean=1 ;;
    *) die "unknown option $arg (--snapshot, --tag, --dry-run, --publish, --testpypi, --allow-blocked, --clean)" ;;
  esac
done
[ "$publish" = 0 ] || [ "$mode" = tag ] || die "--publish needs --tag"
[ "$testpypi" = 0 ] || [ "$publish" = 1 ] || die "--testpypi needs --publish"
[ "$allow_blocked" = 0 ] || [ "$publish" = 1 ] || die "--allow-blocked needs --publish"
# The token is held in a shell variable and removed from the environment, so no
# build (cargo, build.rs, maturin build and sdist) inherits it. Only the upload
# command gets it back, and a dry run prints a mask.
pypi_token="${MATURIN_PYPI_TOKEN-}"
unset MATURIN_PYPI_TOKEN
[ "$publish" = 0 ] || [ -n "$pypi_token" ] || die "--publish needs MATURIN_PYPI_TOKEN in the environment (the PyPI API token)"

# --- refusals, before any build -------------------------------------------
dirty="$( { git diff --name-only HEAD; git diff --cached --name-only; } | sort -u)"
[ -z "$dirty" ] || die "tracked files differ from HEAD: $(echo "$dirty" | tr '\n' ' ')"

untracked="$(git ls-files --others --exclude-standard -- .cargo crates vendor)"
[ -z "$untracked" ] || die "untracked files under .cargo, crates or vendor: $(echo "$untracked" | tr '\n' ' ')"

# The sdist ships vendor/ whole (pyproject include), so ignored files there count too.
vendor_extra="$(git ls-files --others -- vendor)"
[ -z "$vendor_extra" ] || die "untracked or ignored files under vendor: $(echo "$vendor_extra" | tr '\n' ' ')"

version="$(grep -m1 '^version *= *"' Cargo.toml | cut -d'"' -f2)"
[ -n "$version" ] || die "no version in Cargo.toml"
commit="$(git rev-parse --short HEAD)"
full_commit="$(git rev-parse HEAD)"
if [ "$mode" = tag ]; then
  tag_commit="$(git rev-parse -q --verify "refs/tags/v$version^{commit}" || true)"
  [ "$tag_commit" = "$full_commit" ] || die "tag v$version does not point at HEAD ($commit)"
  out="dist/v$version"
else
  out="dist/$version-$commit"
fi

notes_text=""
if [ "$publish" = 1 ]; then
  notes_text="$(awk -v h="## $version" '$0 == h {on=1; next} /^## / {on=0} on' CHANGELOG.md)"
  [ -n "$(printf '%s' "$notes_text" | tr -d '[:space:]')" ] \
    || die "CHANGELOG.md has no notes under '## $version'"
  # The tag on origin must be the commit being released, or gh would tag another one.
  if [ "$dry" = 1 ]; then
    echo "+ git ls-remote --tags origin refs/tags/v$version (must resolve to $full_commit)"
  else
    remote_tag="$(git ls-remote --tags origin "refs/tags/v$version" "refs/tags/v$version^{}" | awk '{print $1}' | tail -n 1)"
    [ "$remote_tag" = "$full_commit" ] \
      || die "tag v$version on origin is '${remote_tag:-missing}', not $full_commit"
  fi
fi

known_artifacts="wheel-macos wheel-linux-x86_64 wheel-linux-aarch64 sdist recipe image"
for a in $BLOCKED_ARTIFACTS; do
  case " $known_artifacts " in
    *" $a "*) ;;
    *) die "unknown artifact in BLOCKED_ARTIFACTS: $a (known: $known_artifacts)" ;;
  esac
done
# A published release with a target or artifact left out is missing files a
# user expects; publishing one takes --allow-blocked.
# shellcheck disable=SC2086 # split to drop the spaces of an empty list
blocked_list="$(echo $BLOCKED_TARGETS $BLOCKED_ARTIFACTS)"
if [ "$publish" = 1 ] && [ -n "$blocked_list" ] && [ "$allow_blocked" = 0 ]; then
  die "--publish with blocked targets or artifacts ($blocked_list) publishes an incomplete release; --allow-blocked publishes it anyway"
fi
blocked_artifact() { case " $BLOCKED_ARTIFACTS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
blocked() { case " $BLOCKED_TARGETS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
# The glibc libraries of bammetrics-embed (no CLI binary comes with them), built with zig.
gnu_targets=()
for t in x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu; do
  if blocked "$t"; then
    echo "release.sh: skipping libbammetrics $t (blocked in release.env)" >&2
  else
    gnu_targets+=("$t")
  fi
done

need() { command -v "$1" >/dev/null 2>&1 || die "missing tool: $1"; }
for tool in docker lipo install_name_tool codesign shasum python3 file arch; do need "$tool"; done
if ! blocked_artifact wheel-linux-x86_64 || ! blocked_artifact wheel-linux-aarch64 || [ "${#gnu_targets[@]}" -gt 0 ]; then
  need zig
  zig_found="$(zig version 2>/dev/null || true)"
  [ "$zig_found" = "$ZIG_VERSION" ] || die "zig is '${zig_found:-unknown}', release.env pins ZIG_VERSION=$ZIG_VERSION"
fi
if [ "$publish" = 1 ]; then
  need gh
  gh auth status >/dev/null 2>&1 || die "gh auth status failed (gh auth login); --publish needs a signed-in gh"
fi
rustup="$(command -v rustup || true)"
if [ -z "$rustup" ] && command -v brew >/dev/null 2>&1; then
  candidate="$(brew --prefix rustup 2>/dev/null)/bin/rustup"
  [ -x "$candidate" ] && rustup="$candidate"
fi
[ -n "$rustup" ] || die "missing tool: rustup"
installed="$("$rustup" target list --toolchain "$MAC_TOOLCHAIN" --installed 2>/dev/null || true)"
for t in aarch64-apple-darwin x86_64-apple-darwin; do
  echo "$installed" | grep -qx "$t" || die "rustup toolchain $MAC_TOOLCHAIN lacks target $t"
done
# The Linux wheels and the glibc libraries link with zig against glibc targets of the same pinned toolchain.
for t in x86_64 aarch64; do
  if blocked_artifact "wheel-linux-$t" && blocked "$t-unknown-linux-gnu"; then continue; fi
  echo "$installed" | grep -qx "$t-unknown-linux-gnu" \
    || die "rustup toolchain $MAC_TOOLCHAIN lacks target $t-unknown-linux-gnu (rustup target add --toolchain $MAC_TOOLCHAIN $t-unknown-linux-gnu)"
done

# --- maturin, before any build -----------------------------------------------
# Pinned in release.env, installed into a venv of its own; a pip failure or a
# version mismatch is a refusal, not a failure after the builds.
venv="${RELEASE_VENV:-$repo/target/release-venv}"
maturin="$venv/bin/maturin"
py_artifacts=()
for a in wheel-macos wheel-linux-x86_64 wheel-linux-aarch64 sdist; do
  if blocked_artifact "$a"; then
    echo "release.sh: skipping $a (blocked in release.env)" >&2
  else
    py_artifacts+=("$a")
  fi
done

maturin_venv() {
  if [ "$dry" = 1 ]; then
    echo "+ python3 -m venv $venv"
    echo "+ $venv/bin/pip install --require-hashes -r scripts/maturin-requirements.txt"
    return
  fi
  if [ "$("$maturin" --version 2>/dev/null || true)" != "maturin $MATURIN_VERSION" ]; then
    python3 -m venv "$venv" || die "cannot create $venv"
    "$venv/bin/pip" install --quiet --require-hashes -r "$repo/scripts/maturin-requirements.txt" || die "pip could not install maturin==$MATURIN_VERSION"
  fi
  [ "$("$maturin" --version)" = "maturin $MATURIN_VERSION" ] || die "$maturin is not maturin $MATURIN_VERSION"
}

if [ "${#py_artifacts[@]}" -gt 0 ]; then maturin_venv; fi

# --- helpers ----------------------------------------------------------------
SOURCE_DATE_EPOCH="$(git log -1 --format=%ct)"
export SOURCE_DATE_EPOCH
cargo_home="${CARGO_HOME:-$HOME/.cargo}"
mac_rustflags="--remap-path-prefix=$repo=/build --remap-path-prefix=$cargo_home=/cargo"
linux_rustflags="--remap-path-prefix=$repo=/build --remap-path-prefix=/usr/local/cargo=/cargo --remap-path-prefix=/target=/build/target"
git_common="$(cd "$repo" && cd "$(git rev-parse --git-common-dir)" && pwd)"
work="$out/.work"

run() {
  if [ "$dry" = 1 ]; then printf '+'; printf ' %s' "$@"; echo; else "$@"; fi
}
# Shell text for a container script: install NAME@VERSION unless that version is
# in the tools volume, then fail when it still is not.
pin_tool() {
  printf "grep -q '^\"%s %s (' /tools/.crates.toml 2>/dev/null || cargo install --locked %s@%s; grep -q '^\"%s %s (' /tools/.crates.toml || { echo 'tool %s %s is not installed' >&2; exit 1; }" \
    "$1" "$2" "$1" "$2" "$1" "$2" "$1" "$2"
}
fail() { echo "release.sh: self-check failed: $*" >&2; exit 1; }

targets=()
for t in x86_64-unknown-linux-musl aarch64-unknown-linux-musl universal-apple-darwin; do
  if blocked "$t"; then
    echo "release.sh: skipping $t (blocked in release.env)" >&2
  else
    targets+=("$t")
  fi
done
has() { local t; for t in "${targets[@]}"; do [ "$t" = "$1" ] && return 0; done; return 1; }
arch_of() { case "$1" in x86_64-*) echo amd64 ;; *) echo arm64 ;; esac; }
name_of() { echo "bammetrics-$version-$1"; }
lib_name_of() { echo "libbammetrics-$version-$1"; }
# Libs.private of the glibc libraries: what `rustc --print native-static-libs` names for a gnu staticlib.
GNU_LIBS="-lgcc_s -lutil -lrt -lpthread -lm -ldl -lc"
lib_targets=("${targets[@]}")
for t in ${gnu_targets[@]+"${gnu_targets[@]}"}; do lib_targets+=("$t"); done

# --- builds ----------------------------------------------------------------
if [ "$clean" = 1 ]; then
  for t in x86_64-unknown-linux-musl aarch64-unknown-linux-musl; do
    run docker volume rm -f "bammetrics-release-target-$(arch_of "$t")"
  done
  run rm -rf "$repo/target/release-mac" "$repo/$out"
fi
# Files left by an earlier run in this directory are not part of this run, and a
# run that fails must not leave old sums beside new files.
if [ "$dry" = 1 ]; then
  echo "+ rm -rf $out/bioconda"
  echo "+ rm -f $out/*.tar.gz $out/*.whl $out/*.cdx.json $out/bioconda-* $out/bammetrics.rb $out/SHA256SUMS $out/BUILDINFO"
else
  mkdir -p "$out"
  rm -rf "$out/bioconda"
  rm -f "$out"/*.tar.gz "$out"/*.whl "$out"/*.cdx.json "$out"/bioconda-* "$out"/bammetrics.rb "$out"/SHA256SUMS "$out"/BUILDINFO
fi
[ "$dry" = 1 ] || mkdir -p "$work"

# The C library of bammetrics-embed (docs/embedding.md). For a Linux target this is
# the container script text appended to linux_build: a musl staticlib (a cdylib
# cannot be linked statically on musl, so --crate-type staticlib), the system
# libraries `rustc --print native-static-libs` names kept for libbammetrics.pc.
# For an Apple target it runs the build on the host, one library per architecture,
# with the flags of the binary so the dependencies come from the same build.
embed_build() {
  local target="$1" libs dest script
  libs="$repo/$work/native-libs-$target.txt"
  dest="$repo/$work/embed-$target"
  case "$target" in
    *-linux-musl)
      script="; cargo rustc --release --locked -p bammetrics-embed --lib --crate-type staticlib --target $target -- --print native-static-libs 2> $libs || { cat $libs >&2; exit 1; }"
      script+="; mkdir -p $dest; cp /target/$target/release/libbammetrics_embed.a $dest/libbammetrics.a"
      printf '%s' "$script"
      ;;
    *)
      local sysroot="<sysroot>"
      [ "$dry" = 1 ] || sysroot="$("$rustup" run "$MAC_TOOLCHAIN" rustc --print sysroot)"
      run_logged "$libs" env PATH="$sysroot/bin:$PATH" RUSTC="$sysroot/bin/rustc" CARGO_TARGET_DIR="$repo/target/release-mac" \
        MACOSX_DEPLOYMENT_TARGET="$MACOSX_DEPLOYMENT_TARGET" \
        SOURCE_DATE_EPOCH="$SOURCE_DATE_EPOCH" RUSTFLAGS="$mac_rustflags" \
        "$rustup" run "$MAC_TOOLCHAIN" cargo rustc --release --locked -p bammetrics-embed --lib --target "$target" -- --print native-static-libs
      ;;
  esac
}

# run, with standard error kept in FILE (the build's notes name the system libraries).
run_logged() {
  local file="$1"; shift
  if [ "$dry" = 1 ]; then printf '+'; printf ' %s' "$@"; echo " 2> $file"; return; fi
  "$@" 2> "$file" || { cat "$file" >&2; return 1; }
}

linux_build() {
  local target="$1" arch bin_dir script
  arch="$(arch_of "$target")"
  bin_dir="$repo/$work/$(name_of "$target")"
  script="apk add --no-cache musl-dev git >/dev/null; git config --global --add safe.directory '*'"
  script+="; $(pin_tool cargo-auditable "$CARGO_AUDITABLE_VERSION")"
  script+="; apk list -I musl-dev | cut -d\" \" -f1 > $repo/$work/musl-dev.txt"
  script+="; export PATH=/tools/bin:\$PATH"
  script+="; cargo auditable build --release --locked -p bammetrics-cli --features pdf --target $target"
  script+="; rustc --version > $repo/$work/rustc-$target.txt"
  script+="; mkdir -p $bin_dir; cp /target/$target/release/bammetrics $bin_dir/bammetrics"
  script+="$(embed_build "$target")"
  script+="; chown -R $(id -u):$(id -g) $repo/$work"
  run docker run --rm --platform "linux/$arch" \
    -v "$repo:$repo" -w "$repo" \
    -v "$git_common:$git_common:ro" \
    -v bammetrics-cargo-registry:/usr/local/cargo/registry \
    -v bammetrics-cargo-tools:/tools \
    -v "bammetrics-release-target-$arch:/target" \
    -e CARGO_TARGET_DIR=/target -e CARGO_INSTALL_ROOT=/tools \
    -e SOURCE_DATE_EPOCH="$SOURCE_DATE_EPOCH" -e RUSTFLAGS="$linux_rustflags" \
    "$RUST_ALPINE_IMAGE" sh -euc "$script"
}

linux_check() {
  local target="$1" arch bin got
  arch="$(arch_of "$target")"
  bin="$repo/$work/$(name_of "$target")/bammetrics"
  if [ "$dry" = 1 ]; then
    echo "+ self-check $target: --version --json, file"
    return
  fi
  got="$(BM_LINUX_BIN="$bin" BM_LINUX_ARCH="$arch" "$repo/scripts/linux-bammetrics" --version --json)" \
    || fail "$target does not run"
  version_check "$target" "$got"
  file "$bin" | grep -Eq 'ELF 64-bit.*(statically linked|static-pie linked)' \
    || fail "$target is not a static ELF: $(file "$bin")"
  file "$bin" | grep -q "$([ "$arch" = amd64 ] && echo x86-64 || echo aarch64)" \
    || fail "$target has the wrong architecture: $(file "$bin")"
  echo "self-check $target: $got"
}

version_check() {
  python3 -c '
import json, sys
d = json.loads(sys.argv[3])
ok = d.get("version") == sys.argv[1] and d.get("commit") == sys.argv[2]
sys.exit(0 if ok else 1)' "$version" "$commit" "$2" \
    || fail "$1 reports $2, expected version $version commit $commit"
}

mac_build() {
  local target="$1" sysroot="<sysroot>"
  # Homebrew's cargo can come first on PATH even under `rustup run`; put the
  # pinned toolchain's bin in front so its rustc, with both Apple targets, builds.
  [ "$dry" = 1 ] || sysroot="$("$rustup" run "$MAC_TOOLCHAIN" rustc --print sysroot)"
  run env PATH="$sysroot/bin:$PATH" RUSTC="$sysroot/bin/rustc" CARGO_TARGET_DIR="$repo/target/release-mac" \
    MACOSX_DEPLOYMENT_TARGET="$MACOSX_DEPLOYMENT_TARGET" \
    SOURCE_DATE_EPOCH="$SOURCE_DATE_EPOCH" RUSTFLAGS="$mac_rustflags" \
    "$rustup" run "$MAC_TOOLCHAIN" cargo build --release --locked -p bammetrics-cli --features pdf --target "$target"
}

mac_universal() {
  local dest="$repo/$work/$(name_of universal-apple-darwin)"
  [ "$dry" = 1 ] || mkdir -p "$dest"
  run lipo -create -output "$dest/bammetrics" \
    "$repo/target/release-mac/aarch64-apple-darwin/release/bammetrics" \
    "$repo/target/release-mac/x86_64-apple-darwin/release/bammetrics"
}

# The universal static library and dylib: the install name the loader finds through
# the host's rpath, and an ad-hoc signature again because the edit voids it.
embed_universal() {
  local dest="$repo/$work/embed-universal-apple-darwin" ext
  [ "$dry" = 1 ] || mkdir -p "$dest"
  for ext in a dylib; do
    run lipo -create -output "$dest/libbammetrics.$ext" \
      "$repo/target/release-mac/aarch64-apple-darwin/release/libbammetrics_embed.$ext" \
      "$repo/target/release-mac/x86_64-apple-darwin/release/libbammetrics_embed.$ext"
  done
  run install_name_tool -id @rpath/libbammetrics.dylib "$dest/libbammetrics.dylib"
  run codesign --force --sign - "$dest/libbammetrics.dylib"
  # The libraries of the two architectures must agree, as one pkg-config file serves both.
  if [ "$dry" = 0 ]; then
    [ "$(embed_libs aarch64-apple-darwin)" = "$(embed_libs x86_64-apple-darwin)" ] \
      || fail "the two macOS slices name different system libraries"
    cp "$work/native-libs-aarch64-apple-darwin.txt" "$work/native-libs-universal-apple-darwin.txt"
  fi
}

# The `Libs.private` line of a target: what rustc printed for the static library.
embed_libs() {
  local libs
  case "$1" in *-linux-gnu) printf '%s\n' "$GNU_LIBS"; return ;; esac
  libs="$(grep -h 'native-static-libs:' "$work/native-libs-$1.txt" | head -n 1 | /usr/bin/sed 's/.*native-static-libs: *//')"
  [ -n "$libs" ] || fail "no native-static-libs in $work/native-libs-$1.txt"
  printf '%s\n' "$libs"
}

# The glibc libraries: scripts/embed-gnu.sh builds both files with zig, then the same script
# inside the glibc image of the architecture checks the SONAME, the glibc symbol versions and
# the 13 exports and runs smoke.c against the .so and the .a.
embed_build_gnu() {
  local target="$1" dest="$repo/$work/embed-$1"
  run env RUSTFLAGS="$mac_rustflags" SOURCE_DATE_EPOCH="$SOURCE_DATE_EPOCH" scripts/embed-gnu.sh "$target"
  if [ "$dry" = 0 ]; then
    mkdir -p "$dest"
    cp "$repo/target/embed/$target/libbammetrics.so" "$repo/target/embed/$target/libbammetrics.a" "$dest/"
  fi
}

embed_check_gnu() {
  local target="$1" dir="$repo/$work/embed-$1"
  [ "$dry" = 0 ] || echo "+ self-check libbammetrics $target: libbammetrics.so (SONAME, glibc 2.17, 13 exports) and libbammetrics.a, smoke.c linked and run"
  run docker run --rm --platform "linux/$(arch_of "$target")" -v "$repo:$repo" -w "$repo" "$RUST_GLIBC_IMAGE" \
    bash scripts/embed-gnu.sh --check "$dir" "$GNU_LIBS" \
    || fail "libbammetrics $target: the glibc check failed"
  [ "$dry" = 1 ] || echo "self-check libbammetrics $target: libbammetrics.so and libbammetrics.a link and run; libs: $GNU_LIBS"
}

# macOS: both slices, the install name, a program linked against the static library and run
# natively and as x86_64; Linux: a C program linked against the unpacked static library in
# a container of the target's architecture, run on the fixture.
embed_check() {
  local target="$1" dir libs got archs script
  dir="$repo/$work/embed-$target"
  if [ "$dry" = 1 ]; then
    echo "+ self-check libbammetrics $target: archs, install name, smoke.c linked against libbammetrics.a and run"
    return
  fi
  libs="$(embed_libs "$target")"
  case "$target" in
    universal-apple-darwin)
      for f in libbammetrics.a libbammetrics.dylib; do
        archs="$(lipo -archs "$dir/$f")"
        [ "$archs" = "x86_64 arm64" ] || fail "libbammetrics $f has archs '$archs', expected 'x86_64 arm64'"
      done
      [ "$(otool -D "$dir/libbammetrics.dylib" | tail -n 1)" = "@rpath/libbammetrics.dylib" ] \
        || fail "libbammetrics.dylib has the install name '$(otool -D "$dir/libbammetrics.dylib" | tail -n 1)'"
      /usr/bin/cc -std=c11 -I crates/embed/include crates/embed/tests/c/smoke.c "$dir/libbammetrics.a" $libs \
        -o "$work/smoke-universal" 2>/dev/null || fail "smoke.c does not link against the universal libbammetrics.a"
      got="$("$work/smoke-universal" "$work/smoke-universal-out" | grep -c '^chain=0 ok=1$')" || true
      [ "$got" = 1 ] || fail "smoke.c against the universal libbammetrics.a did not run the chain"
      rm -f "$work"/smoke-universal-out*
      /usr/bin/cc -std=c11 -arch x86_64 -I crates/embed/include crates/embed/tests/c/smoke.c "$dir/libbammetrics.a" $libs \
        -o "$work/smoke-x86" 2>/dev/null || fail "smoke.c does not link against the x86_64 slice"
      got="$(arch -x86_64 "$work/smoke-x86" "$work/smoke-x86-out" | grep -c '^chain=0 ok=1$')" || true
      [ "$got" = 1 ] || fail "smoke.c against the x86_64 slice did not run the chain"
      rm -f "$work"/smoke-x86-out*
      ;;
    *)
      # rustc names -lunwind for a musl staticlib: LLVM's libunwind, which the
      # Rust image keeps only inside its sysroot, so the link takes Alpine's.
      script="apk add --no-cache gcc musl-dev llvm-libunwind-static >/dev/null; cd $repo"
      script+="; cc -std=c11 -I crates/embed/include crates/embed/tests/c/smoke.c $dir/libbammetrics.a $libs -o $work/smoke-$target"
      script+="; $work/smoke-$target $work/smoke-$target-out | grep -qx 'chain=0 ok=1'; rm -f $work/smoke-$target $work/smoke-$target-out*"
      docker run --rm --platform "linux/$(arch_of "$target")" -v "$repo:$repo" "$RUST_ALPINE_IMAGE" sh -euc "$script" \
        || fail "smoke.c against libbammetrics.a of $target did not link or run"
      ;;
  esac
  echo "self-check libbammetrics $target: static library links and runs; libs: $libs"
}

mac_check() {
  local bin="$repo/$work/$(name_of universal-apple-darwin)/bammetrics" got archs
  if [ "$dry" = 1 ]; then
    echo "+ self-check universal-apple-darwin: lipo -archs, --version --json native and arch -x86_64"
    return
  fi
  archs="$(lipo -archs "$bin")"
  [ "$archs" = "x86_64 arm64" ] || fail "universal-apple-darwin has archs '$archs', expected 'x86_64 arm64'"
  got="$("$bin" --version --json)" || fail "universal-apple-darwin arm64 slice does not run"
  version_check "universal-apple-darwin (arm64)" "$got"
  echo "self-check universal-apple-darwin arm64: $got"
  got="$(arch -x86_64 "$bin" --version --json)" || fail "universal-apple-darwin x86_64 slice does not run"
  version_check "universal-apple-darwin (x86_64)" "$got"
  echo "self-check universal-apple-darwin x86_64: $got"
}

for t in x86_64-unknown-linux-musl aarch64-unknown-linux-musl; do
  if has "$t"; then
    start=$SECONDS
    linux_build "$t"
    linux_check "$t"
    embed_check "$t"
    echo "release.sh: $t built in $((SECONDS - start)) s" >&2
  fi
done
if has universal-apple-darwin; then
  start=$SECONDS
  mac_build aarch64-apple-darwin
  mac_build x86_64-apple-darwin
  embed_build aarch64-apple-darwin
  embed_build x86_64-apple-darwin
  mac_universal
  embed_universal
  mac_check
  embed_check universal-apple-darwin
  echo "release.sh: universal-apple-darwin built in $((SECONDS - start)) s" >&2
fi
for t in ${gnu_targets[@]+"${gnu_targets[@]}"}; do
  start=$SECONDS
  embed_build_gnu "$t"
  embed_check_gnu "$t"
  echo "release.sh: libbammetrics $t built in $((SECONDS - start)) s" >&2
done

# --- tarballs, SBOM, sums, formula, build info ------------------------------
tarball() {
  local target="$1" name tar_script
  name="$(name_of "$target")"
  if [ "$dry" = 0 ]; then
    cp README.md CHANGELOG.md LICENSE-MIT LICENSE-APACHE "$work/$name/"
    chmod 755 "$work/$name/bammetrics"
    chmod 644 "$work/$name/README.md" "$work/$name/CHANGELOG.md" "$work/$name/LICENSE-MIT" "$work/$name/LICENSE-APACHE"
  fi
  tar_script="apk add --no-cache tar >/dev/null; cd /out"
  tar_script+="; tar --sort=name --mtime=@$SOURCE_DATE_EPOCH --owner=0 --group=0 --numeric-owner -cf - -C .work $name | gzip -n > $name.tar.gz"
  tar_script+="; chown $(id -u):$(id -g) $name.tar.gz"
  run docker run --rm -v "$repo/$out:/out" "$RUNNER_IMAGE" sh -euc "$tar_script"
}
for t in "${targets[@]}"; do tarball "$t"; done

# libbammetrics-<version>-<target>.tar.gz: include/, lib/ (libbammetrics.a, on macOS the
# dylib) and lib/pkgconfig/libbammetrics.pc, whose Libs.private is what the build printed.
embed_tarball() {
  local target="$1" name dir libs tar_script src
  name="$(lib_name_of "$target")"
  dir="$work/$name"
  src="embed-$target"
  case "$target" in *-linux-gnu) [ "$dry" = 0 ] || echo "+ write $work/$name/lib/pkgconfig/libbammetrics.pc (Libs.private: $GNU_LIBS)" ;; esac
  if [ "$dry" = 0 ]; then
    mkdir -p "$dir/include" "$dir/lib/pkgconfig"
    cp crates/embed/include/bammetrics.h crates/embed/include/bammetrics.hpp "$dir/include/"
    cp "$work/$src"/libbammetrics.* "$dir/lib/"
    libs="$(embed_libs "$target")"
    /usr/bin/sed -e 's|@PREFIX@|${pcfiledir}/../..|' -e "s|@VERSION@|$version|" -e "s|@LIBS_PRIVATE@|$libs|" \
      packaging/libbammetrics.pc.in > "$dir/lib/pkgconfig/libbammetrics.pc"
    cp README.md CHANGELOG.md LICENSE-MIT LICENSE-APACHE "$dir/"
    chmod 644 "$dir"/include/* "$dir"/lib/libbammetrics.* "$dir/lib/pkgconfig/libbammetrics.pc" "$dir"/README.md "$dir"/CHANGELOG.md "$dir"/LICENSE-*
  fi
  tar_script="apk add --no-cache tar >/dev/null; cd /out"
  tar_script+="; tar --sort=name --mtime=@$SOURCE_DATE_EPOCH --owner=0 --group=0 --numeric-owner -cf - -C .work $name | gzip -n > $name.tar.gz"
  tar_script+="; chown $(id -u):$(id -g) $name.tar.gz"
  run docker run --rm -v "$repo/$out:/out" "$RUNNER_IMAGE" sh -euc "$tar_script"
}
for t in "${lib_targets[@]}"; do embed_tarball "$t"; done

sbom="bammetrics-$version.cdx.json"
sbom_build() {
  local script
  script="apk add --no-cache musl-dev git >/dev/null; git config --global --add safe.directory '*'"
  script+="; $(pin_tool cargo-cyclonedx "$CARGO_CYCLONEDX_VERSION")"
  script+="; export PATH=/tools/bin:\$PATH"
  script+="; cargo cyclonedx --manifest-path crates/cli/Cargo.toml --format json --spec-version 1.5 --features pdf --override-filename bammetrics-$version"
  script+="; mv crates/cli/bammetrics-$version.json $out/$sbom"
  script+="; rm -f crates/*/bammetrics-$version.json"
  script+="; chown $(id -u):$(id -g) $out/$sbom"
  run docker run --rm \
    -v "$repo:/build" -w /build \
    -v "$git_common:$git_common:ro" \
    -v bammetrics-cargo-registry:/usr/local/cargo/registry \
    -v bammetrics-cargo-tools:/tools \
    -e CARGO_INSTALL_ROOT=/tools -e CARGO_TARGET_DIR=/target \
    "$RUST_ALPINE_IMAGE" sh -euc "$script"
}
sbom_build
# cargo cyclonedx stamps the run's clock and a random serial number; pin both to the commit.
run python3 "$repo/scripts/sbom_pin.py" "$out/$sbom" "$full_commit" "$SOURCE_DATE_EPOCH"

# --- wheels and sdist --------------------------------------------------------
# maturin is pinned in release.env and installed into a venv of its own. Wheels
# and the sdist are built into .work, self-checked, then moved to the output.
wheel_dir="$work/wheels"
wheel_names=()

# The pinned toolchain first on PATH, as for the macOS binary; paths remapped.
wheel_env() {
  local sysroot="<sysroot>" path
  [ "$dry" = 1 ] || sysroot="$("$rustup" run "$MAC_TOOLCHAIN" rustc --print sysroot)"
  if [ "$dry" = 1 ]; then path="$sysroot/bin:\$PATH"; else path="$sysroot/bin:$PATH"; fi
  printf '%s\n' "PATH=$path" "RUSTC=$sysroot/bin/rustc" \
    "CARGO_TARGET_DIR=$repo/target/release-wheel" "MACOSX_DEPLOYMENT_TARGET=$MACOSX_DEPLOYMENT_TARGET" \
    "SOURCE_DATE_EPOCH=$SOURCE_DATE_EPOCH" "RUSTFLAGS=$mac_rustflags --remap-path-prefix=$sysroot=/rustc-sysroot -C link-arg=-Wl,-S"
}

wheel_build() {
  local envs=() line
  while IFS= read -r line; do envs+=("$line"); done < <(wheel_env)
  run env "${envs[@]}" "$maturin" build --release "$@" --locked --out "$wheel_dir"
}

# One wheel built, tagged and shaped as the brief says; $2 is the platform glob.
wheel_check() {
  local label="$1" platform="$2" names so unpack arch want
  local found=("$wheel_dir"/bammetrics-"$version"-cp311-abi3-$platform.whl)
  if [ "$dry" = 1 ]; then
    echo "+ self-check $label: wheel tags, bammetrics/__init__.pyi, the shared library, its architectures"
    return
  fi
  [ "${#found[@]}" = 1 ] && [ -f "${found[0]}" ] || fail "$label: expected one wheel matching $platform in $wheel_dir, found ${found[*]}"
  names="$(python3 -c 'import sys, zipfile; print("\n".join(zipfile.ZipFile(sys.argv[1]).namelist()))' "${found[0]}")"
  echo "$names" | grep -qx 'bammetrics/__init__.pyi' || fail "$label: no bammetrics/__init__.pyi in ${found[0]##*/}"
  so="$(echo "$names" | grep -E '^bammetrics/.*\.so$' | head -n 1 || true)"
  [ -n "$so" ] || fail "$label: no shared library in ${found[0]##*/}"
  unpack="$work/check-$label"
  rm -rf "$unpack"; mkdir -p "$unpack"
  python3 -c 'import sys, zipfile; zipfile.ZipFile(sys.argv[1]).extract(sys.argv[2], sys.argv[3])' "${found[0]}" "$so" "$unpack"
  case "$label" in
    wheel-macos)
      [ "$(lipo -archs "$unpack/$so")" = "x86_64 arm64" ] || fail "$label: library archs are '$(lipo -archs "$unpack/$so")', expected 'x86_64 arm64'"
      ;;
    wheel-linux-*)
      arch="${label#wheel-linux-}"
      if [ "$arch" = x86_64 ]; then want=x86-64; else want=aarch64; fi
      file "$unpack/$so" | grep -q "ELF 64-bit.*$want" || fail "$label: library is not a $arch ELF: $(file "$unpack/$so")"
      # maturin audits the library while it builds; the wheel tag is its verdict.
      case "${found[0]##*/}" in
        *manylinux_2_17_"$arch"*) ;;
        *) fail "$label: ${found[0]##*/} is not tagged manylinux_2_17_$arch" ;;
      esac
      ;;
  esac
  rm -rf "$unpack"
  echo "self-check $label: ${found[0]##*/}"
  wheel_names+=("${found[0]##*/}")
}

sdist_check() {
  local sd="$wheel_dir/bammetrics-$version.tar.gz" names item
  if [ "$dry" = 1 ]; then
    echo "+ self-check sdist: pyproject.toml, Cargo.lock, vendor/noodles-cram, the workspace crates"
    return
  fi
  [ -f "$sd" ] || fail "sdist: $sd not built"
  names="$(tar -tzf "$sd")"
  for item in PKG-INFO pyproject.toml Cargo.lock Cargo.toml LICENSE-MIT LICENSE-APACHE README.md \
    crates/core/Cargo.toml crates/verdict/Cargo.toml crates/report/Cargo.toml crates/formats/Cargo.toml \
    crates/pdf/Cargo.toml crates/cli/Cargo.toml crates/py/Cargo.toml vendor/noodles-cram/Cargo.toml; do
    echo "$names" | grep -qx "bammetrics-$version/$item" || fail "sdist lacks $item"
  done
  # Only tracked vendor files may ship: every vendor entry of the sdist is in git.
  extra="$(echo "$names" | grep "^bammetrics-$version/vendor/" | grep -v '/$' | /usr/bin/sed "s|^bammetrics-$version/||" \
    | LC_ALL=C sort | LC_ALL=C comm -23 - <(git ls-files vendor | LC_ALL=C sort) || true)"
  [ -z "$extra" ] || fail "sdist ships untracked vendor files: $(echo "$extra" | tr '\n' ' ')"
  echo "self-check sdist: bammetrics-$version.tar.gz"
  wheel_names+=("bammetrics-$version.tar.gz")
}

if [ "${#py_artifacts[@]}" -gt 0 ] && [ "$dry" = 0 ]; then mkdir -p "$wheel_dir"; fi
if ! blocked_artifact wheel-macos; then
  start=$SECONDS
  wheel_build --target universal2-apple-darwin
  wheel_check wheel-macos 'macosx_*universal2*'
  echo "release.sh: wheel-macos built in $((SECONDS - start)) s" >&2
fi
for arch in x86_64 aarch64; do
  blocked_artifact "wheel-linux-$arch" && continue
  start=$SECONDS
  wheel_build --zig --target "$arch-unknown-linux-gnu" --compatibility manylinux2014
  wheel_check "wheel-linux-$arch" "manylinux*_$arch*"
  echo "release.sh: wheel-linux-$arch built in $((SECONDS - start)) s" >&2
done
if ! blocked_artifact sdist; then
  sdist_envs=()
  while IFS= read -r line; do sdist_envs+=("$line"); done < <(wheel_env)
  run env "${sdist_envs[@]}" "$maturin" sdist --out "$wheel_dir"
  sdist_check
fi
# Checked, so moved: nothing unchecked reaches the output directory.
if [ "$dry" = 0 ] && [ "${#wheel_names[@]}" -gt 0 ]; then
  for f in "${wheel_names[@]}"; do mv "$wheel_dir/$f" "$out/$f"; done
fi

# --- source tarball and bioconda recipe -------------------------------------
# git archive with gzip -n is stable for one commit, so its sha256 is too. The
# recipe names the release asset of that file, so its sha256 is the one in SHA256SUMS;
# scripts/conda-build.sh points a copy at the local file. The recipe files also go to
# the output directory flat (bioconda-meta.yaml, bioconda-build.sh): SHA256SUMS and the
# release assets then name the same plain files.
recipe_files=()
if ! blocked_artifact recipe; then
  src_name="bammetrics-$version-src.tar.gz"
  if [ "$dry" = 1 ]; then
    echo "+ git archive --prefix=bammetrics-$version/ HEAD | gzip -n > $out/$src_name"
    src_sha="<sha256 of $src_name>"
  else
    git archive --prefix="bammetrics-$version/" HEAD | gzip -n > "$out/$src_name"
    src_sha="$(shasum -a 256 "$out/$src_name" | cut -d' ' -f1)"
  fi
  run python3 "$repo/scripts/bioconda_recipe.py" "$version" "$src_sha" \
    "https://github.com/nuin/bammetrics/releases/download/v$version/$src_name" "$out/bioconda"
  run cp "$out/bioconda/meta.yaml" "$out/bioconda-meta.yaml"
  run cp "$out/bioconda/build.sh" "$out/bioconda-build.sh"
  recipe_files=("$src_name" bioconda-meta.yaml bioconda-build.sh)
fi

if [ "$dry" = 1 ]; then
  blocked_artifact wheel-macos || wheel_names+=("bammetrics-$version-cp311-abi3-macosx_*universal2*.whl")
  for arch in x86_64 aarch64; do
    blocked_artifact "wheel-linux-$arch" || wheel_names+=("bammetrics-$version-cp311-abi3-manylinux*_$arch*.whl")
  done
  blocked_artifact sdist || wheel_names+=("bammetrics-$version.tar.gz")
fi

if [ "$dry" = 1 ]; then
  echo "+ write $out/BUILDINFO"
else
  {
    echo "commit $full_commit"
    echo "source_date_epoch $SOURCE_DATE_EPOCH"
    echo "rust_alpine_image $RUST_ALPINE_IMAGE"
    echo "runner_image $RUNNER_IMAGE"
    echo "mac_toolchain $MAC_TOOLCHAIN"
    echo "cargo_auditable $CARGO_AUDITABLE_VERSION"
    echo "cargo_cyclonedx $CARGO_CYCLONEDX_VERSION"
    [ -f "$work/musl-dev.txt" ] && echo "apk $(cat "$work/musl-dev.txt")"
    echo "macosx_deployment_target $MACOSX_DEPLOYMENT_TARGET"
    [ "${#py_artifacts[@]}" -gt 0 ] && echo "maturin $MATURIN_VERSION"
    if ! blocked_artifact wheel-linux-x86_64 || ! blocked_artifact wheel-linux-aarch64 || [ "${#gnu_targets[@]}" -gt 0 ]; then echo "zig $(zig version)"; fi
    for t in x86_64-unknown-linux-musl aarch64-unknown-linux-musl; do
      has "$t" && echo "rustc $t $(cat "$work/rustc-$t.txt")"
    done
    has universal-apple-darwin \
      && echo "rustc universal-apple-darwin $("$rustup" run "$MAC_TOOLCHAIN" rustc --version)"
  } > "$out/BUILDINFO"
fi

# No artifact may name the build host: the repository path or $HOME.
leak_check() {
  local scan="$work/scan" needle hit f
  if [ "$dry" = 1 ]; then
    echo "+ leak check: $* for the repository path and \$HOME"
    return
  fi
  rm -rf "$scan"; mkdir -p "$scan"
  for f in "$@"; do
    case "$f" in
      *.tar.gz) mkdir -p "$scan/$(basename "$f")"; tar -xzf "$f" -C "$scan/$(basename "$f")" ;;
      *.whl) mkdir -p "$scan/$(basename "$f")"
        python3 -c 'import sys, zipfile; zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])' "$f" "$scan/$(basename "$f")" ;;
      *) cp "$f" "$scan/" ;;
    esac
  done
  for needle in "$repo" "${HOME:-}"; do
    case "$needle" in ""|/) continue ;; esac
    hit="$(grep -rlaF -- "$needle" "$scan" | head -n 1 || true)"
    [ -z "$hit" ] || fail "$needle found in ${hit#"$scan"/}"
  done
  rm -rf "$scan"
}

artifacts=()
for t in "${targets[@]}"; do artifacts+=("$out/$(name_of "$t").tar.gz"); done
for t in "${lib_targets[@]}"; do artifacts+=("$out/$(lib_name_of "$t").tar.gz"); done
for f in ${wheel_names[@]+"${wheel_names[@]}"}; do artifacts+=("$out/$f"); done
for f in ${recipe_files[@]+"${recipe_files[@]}"}; do artifacts+=("$out/$f"); done
artifacts+=("$out/$sbom" "$out/BUILDINFO")
leak_check ${artifacts[@]+"${artifacts[@]}"}

# SHA256SUMS lists what this run made: the tarballs of the unblocked targets, the SBOM,
# the wheels, the sdist, the source tarball and the recipe files.
listed=()
for t in "${targets[@]}"; do listed+=("$(name_of "$t").tar.gz"); done
for t in "${lib_targets[@]}"; do listed+=("$(lib_name_of "$t").tar.gz"); done
listed+=("$sbom")
for f in ${recipe_files[@]+"${recipe_files[@]}"}; do listed+=("$f"); done
for f in ${wheel_names[@]+"${wheel_names[@]}"}; do listed+=("$f"); done
if [ "$dry" = 1 ]; then
  echo "+ (cd $out && shasum -a 256 ${listed[*]} > SHA256SUMS)"
else
  (
    cd "$out"
    # shellcheck disable=SC2046
    shasum -a 256 $(printf '%s\n' "${listed[@]}" | LC_ALL=C sort) > SHA256SUMS
  )
  (cd "$out" && shasum -a 256 -c SHA256SUMS >/dev/null) || fail "SHA256SUMS does not verify"
fi

skip_args=()
for t in x86_64-unknown-linux-musl aarch64-unknown-linux-musl universal-apple-darwin; do
  has "$t" || skip_args+=(--skip "$t")
done
if [ "${#targets[@]}" -gt 0 ]; then
  run python3 "$repo/scripts/brew_formula.py" "$version" "$out/SHA256SUMS" "$out/bammetrics.rb" ${skip_args[@]+"${skip_args[@]}"}
fi

if [ -f "$out/bammetrics.rb" ]; then leak_check "$out/bammetrics.rb"; fi

# --- publish ----------------------------------------------------------------
if [ "$publish" = 1 ]; then
  notes="$work/notes.md"
  if [ "$dry" = 0 ]; then printf '%s\n' "$notes_text" > "$notes"; fi
  files=()
  for t in "${targets[@]}"; do files+=("$out/$(name_of "$t").tar.gz"); done
  for t in "${lib_targets[@]}"; do files+=("$out/$(lib_name_of "$t").tar.gz"); done
  files+=("$out/$sbom")
  for f in ${wheel_names[@]+"${wheel_names[@]}"}; do files+=("$out/$f"); done
  for f in ${recipe_files[@]+"${recipe_files[@]}"}; do files+=("$out/$f"); done
  # A draft first: a failed upload leaves no public release with missing files.
  run gh release create "v$version" --draft --verify-tag --title "BAMmetrics $version" \
    --notes-file "$notes" "${files[@]}" "$out/SHA256SUMS" "$out/BUILDINFO"
  run gh release edit "v$version" --draft=false
  # After the GitHub release, so a failed GitHub step uploads nothing. PyPI refuses
  # a second upload of one version and a release cannot be deleted for reuse.
  upload=()
  for f in ${wheel_names[@]+"${wheel_names[@]}"}; do upload+=("$out/$f"); done
  if [ "${#upload[@]}" = 0 ]; then
    echo "release.sh: no wheel or sdist to upload to PyPI" >&2
  else
    repo_args=()
    [ "$testpypi" = 0 ] || repo_args=(--repository testpypi)
    if [ "$dry" = 1 ]; then
      printf '+ MATURIN_PYPI_TOKEN=<token>'; printf ' %s' "$maturin" upload --non-interactive ${repo_args[@]+"${repo_args[@]}"} "${upload[@]}"; echo
    else
      MATURIN_PYPI_TOKEN="$pypi_token" "$maturin" upload --non-interactive ${repo_args[@]+"${repo_args[@]}"} "${upload[@]}"
    fi
  fi
fi

[ "$dry" = 1 ] || rm -rf "$work"
echo "release.sh: done, $out" >&2
