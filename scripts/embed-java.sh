#!/usr/bin/env bash
# Build and test the Java binding (bindings/java, docs/embedding.md).
#
#   scripts/embed-java.sh            macOS tests, the four-natives jar, then the linux/arm64 Docker run
#   scripts/embed-java.sh --no-docker   macOS part only
#
# Environment: BAMMETRICS_CLI and BAMMETRICS_LIB (the release CLI and libbammetrics_embed.dylib of
# this commit; default target/release), EMBED_GNU_DIR (target/embed: <triple>/libbammetrics.so from
# scripts/embed-gnu.sh), JAVA_HOME (default the Homebrew JDK 25), BAMMETRICS_LINUX_CLI (a glibc CLI
# of this commit; built in RUST_GLIBC_IMAGE into target/java-linux when absent).
# Nothing is published (EQ9). Exit 1: a build, test or check failed.
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
# shellcheck source=release.env
. "$repo/scripts/release.env"
java_dir="$repo/bindings/java"
native="$java_dir/src/main/resources/META-INF/native"
cli="${BAMMETRICS_CLI:-$repo/target/release/bammetrics}"
dylib="${BAMMETRICS_LIB:-$repo/target/release/libbammetrics_embed.dylib}"
gnu="${EMBED_GNU_DIR:-$repo/target/embed}"
export JAVA_HOME="${JAVA_HOME:-/opt/homebrew/opt/openjdk@25/libexec/openjdk.jdk/Contents/Home}"
export BAMMETRICS_REPO="$repo" BAMMETRICS_CLI="$cli"

fail() { echo "embed-java.sh: $*" >&2; exit 1; }
[ -x "$cli" ] || fail "no CLI at $cli"
[ -f "$dylib" ] || fail "no library at $dylib"

# The natives of the jar: the dylib for macOS (one file; a universal one serves both macOS dirs),
# the glibc .so for each Linux architecture.
# A dylib with no x86_64 slice gets one built here (MAC_TOOLCHAIN, both Apple targets) and joined
# with lipo, so Intel macOS has a native; a failed build fails the script.
universal="$dylib"
if ! lipo -archs "$dylib" | grep -q x86_64; then
  sysroot="$(rustup run "$MAC_TOOLCHAIN" rustc --print sysroot)"
  xdir="$repo/target/java-x86"
  env PATH="$sysroot/bin:$PATH" RUSTC="$sysroot/bin/rustc" CARGO_TARGET_DIR="$xdir" \
    MACOSX_DEPLOYMENT_TARGET="$MACOSX_DEPLOYMENT_TARGET" \
    rustup run "$MAC_TOOLCHAIN" cargo build --release --locked -p bammetrics-embed --lib --target x86_64-apple-darwin \
    || fail "x86_64-apple-darwin build of bammetrics-embed failed"
  universal="$xdir/libbammetrics.dylib"
  lipo -create -output "$universal" "$dylib" "$xdir/x86_64-apple-darwin/release/libbammetrics_embed.dylib"
  install_name_tool -id @rpath/libbammetrics.dylib "$universal"
  codesign --force --sign - "$universal"
fi
lipo -archs "$universal" | grep -q x86_64 || fail "$universal has no x86_64 slice"

rm -rf "$native"
mkdir -p "$native/macos-aarch64" "$native/macos-x86_64"
/bin/cp "$universal" "$native/macos-aarch64/libbammetrics.dylib"
/bin/cp "$universal" "$native/macos-x86_64/libbammetrics.dylib"
for pair in aarch64:linux-aarch64 x86_64:linux-x86_64; do
  so="$gnu/${pair%%:*}-unknown-linux-gnu/libbammetrics.so"
  [ -f "$so" ] || fail "no $so (scripts/embed-gnu.sh)"
  mkdir -p "$native/${pair##*:}"
  /bin/cp "$so" "$native/${pair##*:}/libbammetrics.so"
done

cd "$java_dir"
mvn -q -B verify
jar_file="target/bammetrics-0.49.0.jar"
listing="$(jar tf "$jar_file")"
want="macos-aarch64/libbammetrics.dylib macos-x86_64/libbammetrics.dylib linux-aarch64/libbammetrics.so linux-x86_64/libbammetrics.so"
for entry in $want; do
  echo "$listing" | grep -qx "META-INF/native/$entry" || fail "$jar_file lacks META-INF/native/$entry"
done
echo "embed-java.sh: macOS tests passed; $jar_file holds: $want"

[ "${1-}" = "--no-docker" ] && exit 0

# The Linux run: the JUnit launcher on the compiled classes, in the pinned JRE image on linux/arm64.
linux="$repo/target/java-linux"
mkdir -p "$linux"
linux_cli="${BAMMETRICS_LINUX_CLI:-$linux/bammetrics}"
if [ ! -x "$linux_cli" ]; then
  docker run --rm --platform linux/arm64 -v "$repo":/src:ro -v bammetrics-java-cargo:/usr/local/cargo/registry \
    -v bammetrics-java-target:/target -v "$linux":/out -e CARGO_TARGET_DIR=/target -w /src "$RUST_GLIBC_IMAGE" \
    sh -c 'cargo build --release --locked -p bammetrics-cli && cp /target/release/bammetrics /out/bammetrics'
  linux_cli="$linux/bammetrics"
fi
python3 "$repo/bindings/fixture/make_big_sam.py" "$linux/big.sam"
mvn -q -B dependency:copy-dependencies -DincludeScope=test -DoutputDirectory=target/test-libs
docker run --rm --platform linux/arm64 \
  -v "$repo":/repo:ro -v "$java_dir/target":/work:ro -v "$linux_cli":/cli/bammetrics:ro -v "$linux/big.sam":/data/big.sam:ro \
  -e BAMMETRICS_REPO=/repo -e BAMMETRICS_CLI=/cli/bammetrics -e BAMMETRICS_BIG_SAM=/data/big.sam \
  "$JAVA_IMAGE" java --enable-native-access=ALL-UNNAMED -Drepo.root=/repo \
  -cp "/work/classes:/work/test-classes:/work/test-libs/*" \
  org.junit.platform.console.ConsoleLauncher execute --scan-classpath /work/test-classes --details=tree --disable-banner
