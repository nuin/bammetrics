#!/bin/bash
# scripts/build-image.sh DIST_DIR: bammetrics:<ver>-arm64 and bammetrics:<ver>-amd64
# from the musl tarballs of a release output directory. Local only: `buildx build
# --load`, never a push. The build context is target/image-build/<arch>.
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
. "$here/scripts/release.env"
[ $# -eq 1 ] || { echo "usage: build-image.sh DIST_DIR" >&2; exit 2; }
dist=$1
for arch in x86_64 aarch64; do
  set -- "$dist"/bammetrics-*-"$arch"-unknown-linux-musl.tar.gz
  [ -f "$1" ] || { echo "build-image: missing $dist/bammetrics-*-$arch-unknown-linux-musl.tar.gz" >&2; exit 2; }
done
first=$(basename "$(ls "$dist"/bammetrics-*-x86_64-unknown-linux-musl.tar.gz)")
version=${first#bammetrics-}
version=${version%-x86_64-unknown-linux-musl.tar.gz}
revision=$(awk '$1 == "commit" {print $2}' "$dist/BUILDINFO" 2>/dev/null || true)
revision=${revision:-unknown}
for pair in arm64:aarch64 amd64:x86_64; do
  docker_arch=${pair%%:*}
  target_arch=${pair##*:}
  name=bammetrics-$version-$target_arch-unknown-linux-musl
  ctx=$here/target/image-build/$docker_arch
  rm -rf "$ctx"
  mkdir -p "$ctx"
  tar -xzf "$dist/$name.tar.gz" -C "$ctx"
  docker buildx build --load --platform "linux/$docker_arch" \
    --build-arg "IMAGE_BASE=$IMAGE_BASE" --build-arg "TARBALL=$name" \
    --build-arg "VERSION=$version" --build-arg "REVISION=$revision" \
    -f "$here/Dockerfile" -t "bammetrics:$version-$docker_arch" "$ctx"
done
