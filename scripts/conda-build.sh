#!/bin/bash
# scripts/conda-build.sh [--wait] DIST_DIR: conda build of the bioconda recipe from the
# release source tarball, in MINIFORGE_IMAGE. linux/arm64 runs first, in the foreground;
# linux/amd64 (emulated) then runs in the background under a 3 hour cap, its log and
# result in target/conda-build/amd64. --wait waits for it. Local only: nothing is pushed.
# Output goes to target/conda-build/<arch> (CONDA_BUILD_OUT replaces target/conda-build).
# CONDA_BUILD_ARM64_ONLY=1 skips the amd64 build.
# Exit 2: refused. Exit 1: the arm64 build failed (or, with --wait, the amd64 one).
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
. "$here/scripts/release.env"
wait=0
if [ "${1-}" = --wait ]; then wait=1; shift; fi
[ $# -eq 1 ] || { echo "usage: conda-build.sh [--wait] DIST_DIR" >&2; exit 2; }
dist=$(cd "$1" && pwd)
set -- "$dist"/bammetrics-*-src.tar.gz
[ -f "$1" ] || { echo "conda-build: missing $dist/bammetrics-*-src.tar.gz" >&2; exit 2; }
src=$1
name=$(basename "$src")
version=${name#bammetrics-}
version=${version%-src.tar.gz}
sha=$(shasum -a 256 "$src" | cut -d' ' -f1)
root=${CONDA_BUILD_OUT:-$here/target/conda-build}
cap=${CONDA_BUILD_CAP:-10800}

# The recipe copy names the local tarball; the one for the bioconda PR names the GitHub tag.
prepare() {
  local arch=$1
  rm -rf "${root:?}/$arch"
  mkdir -p "$root/$arch/pkgs"
  python3 "$here/scripts/bioconda_recipe.py" "$version" "$sha" "file://$src" "$root/$arch/recipe"
}

build() {
  local arch=$1 container=$2
  docker run --rm --platform "linux/$arch" --name "$container" \
    -v "$dist:$dist:ro" -v "$root/$arch/recipe:$root/$arch/recipe:ro" -v "$root/$arch/pkgs:$root/$arch/pkgs" \
    "$MINIFORGE_IMAGE" bash -euc "
      trap 'chown -R $(id -u):$(id -g) $root/$arch/pkgs' EXIT
      conda install -y -q -c conda-forge conda-build==$CONDA_BUILD_VERSION conda-forge-pinning==$CONDA_FORGE_PINNING_VERSION
      conda build $root/$arch/recipe -m /opt/conda/conda_build_config.yaml -c conda-forge -c bioconda --output-folder $root/$arch/pkgs"
}

# Run build under a wall-clock cap; record the result and the seconds in $root/<arch>/result.
capped() {
  local arch=$1 container="bammetrics-conda-$1" start=$SECONDS pid status
  build "$arch" "$container" > "$root/$arch/build.log" 2>&1 &
  pid=$!
  while kill -0 "$pid" 2>/dev/null; do
    if [ $((SECONDS - start)) -ge "$cap" ]; then
      docker kill "$container" >/dev/null 2>&1 || true
      kill "$pid" 2>/dev/null || true
      echo "timeout after $((SECONDS - start)) s (cap $cap s)" > "$root/$arch/result"
      return 1
    fi
    sleep 5
  done
  status=0
  wait "$pid" || status=$?
  echo "exit $status after $((SECONDS - start)) s" > "$root/$arch/result"
  return "$status"
}

prepare arm64
echo "conda-build: linux/arm64, log $root/arm64/build.log" >&2
status=0
capped arm64 || status=$?
echo "conda-build: arm64 $(cat "$root/arm64/result")" >&2
if [ "${CONDA_BUILD_ARM64_ONLY:-0}" = 1 ]; then exit "$status"; fi
prepare amd64
echo "conda-build: linux/amd64 in the background, log $root/amd64/build.log" >&2
( capped amd64 || true ) &
amd64=$!
if [ "$wait" = 1 ]; then
  wait "$amd64" || true
  echo "conda-build: amd64 $(cat "$root/amd64/result")" >&2
  grep -q '^exit 0 ' "$root/amd64/result" || status=1
fi
exit "$status"
