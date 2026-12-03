#!/usr/bin/env bash
# The source tarball of the R package (bindings/r), built for an offline install.
#
#   scripts/r-package.sh [--no-test]
#
# Stages bindings/r in target/r-package/bammetrics, copies into src/rust/bm the
# workspace crates the R crate builds (core, verdict, report, formats, pdf,
# cli, embed), vendor/noodles-cram and the root Cargo.toml (members cut to
# those crates), points src/rust/Cargo.toml at them, runs `cargo vendor` into
# src/rust/vendor and sets Makevars to build offline from it. Then `R CMD
# build` writes target/r-package/bammetrics_<version>.tar.gz, and unless
# --no-test, the tarball is installed into a fresh library with CARGO_HOME an
# empty directory and CARGO_NET_OFFLINE=true, and the testthat suite runs on
# the installed package.
#
# Environment: R_LIBS_TEST (the library holding testthat, default
# target/rlib), BAMMETRICS_CLI and BAMMETRICS_REPO for the tests, R (default R).
# Exit 1: a step failed.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
out="$repo/target/r-package"
stage="$out/bammetrics"
r="${R:-R}"
test=1
[ "${1-}" = "--no-test" ] && test=0

fail() { echo "r-package.sh: $*" >&2; exit 1; }

rm -rf "$stage"
mkdir -p "$stage"
/usr/bin/rsync -a --exclude 'src/rust/target' --exclude 'src/rust/vendor' --exclude 'src/rust/bm' \
  --exclude 'src/*.o' --exclude 'src/*.so' --exclude '.gitignore' "$repo/bindings/r/" "$stage/"

bm="$stage/src/rust/bm"
mkdir -p "$bm/crates" "$bm/vendor"
crates=(core verdict report formats pdf cli embed)
for c in "${crates[@]}"; do
  /usr/bin/rsync -a --exclude target "$repo/crates/$c" "$bm/crates/"
done
/usr/bin/rsync -a --exclude target "$repo/vendor/noodles-cram" "$bm/vendor/"
members="$(printf '"crates/%s", ' "${crates[@]}")"
/usr/bin/sed -e "s|^members = .*|members = [${members%, }]|" "$repo/Cargo.toml" > "$bm/Cargo.toml"
grep -q '"crates/py"' "$bm/Cargo.toml" && fail "the staged workspace still lists crates/py"
/bin/cp "$repo/Cargo.lock" "$bm/Cargo.lock"

manifest="$stage/src/rust/Cargo.toml"
/usr/bin/sed -i.orig -e 's|"\.\./\.\./\.\./\.\./crates/|"bm/crates/|g' -e 's|"\.\./\.\./\.\./\.\./vendor/|"bm/vendor/|g' "$manifest"
rm -f "$manifest.orig"
grep -q '\.\./\.\./\.\./\.\./' "$manifest" && fail "a path of $manifest still leaves the package"

# The third-party crates, so the build needs no network.
(cd "$stage/src/rust" && cargo vendor --locked --versioned-dirs vendor > "$out/vendor.log" 2>&1)
# R CMD build drops hidden files (.gitmodules, .cargo_vcs_info.json), so each
# crate's checksum lists no file; the package checksum stays.
python3 - "$stage/src/rust/vendor" <<'PY'
import json, pathlib, sys
for path in pathlib.Path(sys.argv[1]).glob("*/.cargo-checksum.json"):
    data = json.loads(path.read_text())
    data["files"] = {}
    path.write_text(json.dumps(data))
PY
# The source replacement as --config values: Makevars runs cargo in src, where
# no .cargo directory of src/rust is read.
cat >> "$stage/src/Makevars" <<'EOF'

# Source tarball (scripts/r-package.sh): the crates come from rust/vendor.
BM_CARGO_FLAGS = --offline --config 'source.crates-io.replace-with="vendored-sources"' --config 'source.vendored-sources.directory="$(CURDIR)/rust/vendor"'
EOF

version="$(/usr/bin/sed -n 's/^Version: //p' "$stage/DESCRIPTION")"
(cd "$out" && "$r" CMD build --no-build-vignettes bammetrics > "$out/build.log" 2>&1) \
  || { cat "$out/build.log" >&2; fail "R CMD build failed"; }
tarball="$out/bammetrics_${version}.tar.gz"
[ -f "$tarball" ] || fail "no $tarball"
echo "r-package.sh: $tarball $(/usr/bin/du -h "$tarball" | cut -f1)"

[ "$test" = 1 ] || exit 0

lib="$out/lib"
cargo_home="$out/cargo-home"
rm -rf "$lib" "$cargo_home"
mkdir -p "$lib" "$cargo_home"
CARGO_HOME="$cargo_home" CARGO_NET_OFFLINE=true "$r" CMD INSTALL --library="$lib" "$tarball" > "$out/install.log" 2>&1 \
  || { tail -40 "$out/install.log" >&2; fail "R CMD INSTALL of the tarball failed"; }
echo "r-package.sh: installed offline into $lib"
testlib="${R_LIBS_TEST:-$repo/target/rlib}"
cli="${BAMMETRICS_CLI:-$repo/target/release/bammetrics}"
[ -x "$cli" ] || fail "no CLI at $cli (BAMMETRICS_CLI): the fixture tests would skip"
(cd "$stage/tests/testthat" && R_LIBS="$lib:$testlib" BAMMETRICS_REPO="${BAMMETRICS_REPO:-$repo}" \
  BAMMETRICS_CLI="$cli" \
  Rscript -e 'library(testthat); library(bammetrics); r <- test_dir(".", package = "bammetrics", load_package = "installed", reporter = "summary", stop_on_failure = TRUE)') \
  || fail "testthat failed on the installed tarball"
echo "r-package.sh: testthat passed on the installed tarball"
