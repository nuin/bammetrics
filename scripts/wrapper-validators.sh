#!/usr/bin/env bash
# Validators of the workflow wrappers (integrations/, tools/gen_wrappers.py).
#
#   scripts/wrapper-validators.sh install        install the pinned validators
#   scripts/wrapper-validators.sh versions       print the installed versions, exit 1 off a pin
#   scripts/wrapper-validators.sh run SYSTEM     lint one system: nextflow, snakemake, galaxy, wdl or cwl
#
# Everything goes under target/validators/ (venv-nfcore, venv-snakemake, venv-planemo,
# venv-miniwdl, venv-cwltool, bin, and the unpacked downloads). No global install and no
# sudo. install needs the network (uv and `gh release download`), and so does the nf-core
# lint, which asks the anaconda API about a package. Nextflow 26 runs on Java 17 to 26 only,
# so JAVA_HOME is Homebrew's openjdk@21, and a missing one exits 2. macOS arm64 only: the
# Sprocket pin is that release's sha256.
#
# The pins come from the research run of 2026-11-30 (docs/superpowers/plans/2026-11-30-e4-wrappers.md).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
V="$ROOT/target/validators"

NEXTFLOW=26.10.7
NEXTFLOW_SHA=c54cd4b7be058e8954180b378a8efa6d61085bc433d7d9b06ec2cad2ad6580a6
NFTEST=0.9.5
NFTEST_SHA=b7679eb90cdc9642bfa89e9634db02ce6e699de53ad35ef0e2f4847634fc1641
WOMTOOL=92
WOMTOOL_SHA=99cd3675c48696470f4d4e8b397fc613d7b342eb2ef2fa96f86db114bd9ed5f8
SPROCKET=0.34.1
SPROCKET_SHA=993c4e79512dad77fb7ce609406ae9995dedb291db21db1018c79129ae94ba23
NFCORE=4.2.2
SNAKEMAKE=9.27.2
PLANEMO=0.75.48
MINIWDL=1.13.1
CWLTOOL=3.1.20260108082145

die() { echo "wrapper-validators: $1" >&2; exit "${2:-1}"; }

java_home() {
  local home
  home="$(brew --prefix openjdk@21 2>/dev/null || true)"
  [ -n "$home" ] && [ -x "$home/bin/java" ] || die "Homebrew openjdk@21 is missing (brew install openjdk@21); Nextflow 26 refuses Java 27" 2
  echo "$home"
}

fetch() { # fetch REPO TAG FILE SHA: gh release download into dl/, checked
  local repo="$1" tag="$2" file="$3" sha="$4" got
  mkdir -p "$V/dl"
  if [ ! -f "$V/dl/$file" ]; then
    gh release download "$tag" -R "$repo" -p "$file" -D "$V/dl"
  fi
  got="$(shasum -a 256 "$V/dl/$file" | cut -d' ' -f1)"
  if [ "$got" != "$sha" ]; then
    rm -f "$V/dl/$file"
    die "$file: sha256 $got, expected $sha"
  fi
}

venv() { # venv NAME PACKAGE VERSION
  local dir="$V/venv-$1"
  if [ ! -x "$dir/bin/python" ]; then
    uv venv --python 3.12 "$dir" >/dev/null 2>&1
  fi
  uv pip install --quiet --python "$dir/bin/python" "$2==$3"
}

install() {
  [ "$(uname -s)-$(uname -m)" = "Darwin-arm64" ] || die "install is pinned for macOS arm64 (the Sprocket release)" 2
  command -v gh >/dev/null || die "gh is required" 2
  command -v uv >/dev/null || die "uv is required" 2
  java_home >/dev/null
  mkdir -p "$V/bin"

  fetch nextflow-io/nextflow "v$NEXTFLOW" "nextflow-$NEXTFLOW-dist" "$NEXTFLOW_SHA"
  cp "$V/dl/nextflow-$NEXTFLOW-dist" "$V/bin/nextflow"
  chmod +x "$V/bin/nextflow"

  fetch askimed/nf-test "v$NFTEST" "nf-test-$NFTEST.tar.gz" "$NFTEST_SHA"
  rm -rf "$V/nftest" && mkdir -p "$V/nftest"
  tar -xzf "$V/dl/nf-test-$NFTEST.tar.gz" -C "$V/nftest"
  printf '#!/usr/bin/env bash\nexec "%s/nftest/nf-test" "$@"\n' "$V" > "$V/bin/nf-test"
  chmod +x "$V/bin/nf-test"

  fetch broadinstitute/cromwell "$WOMTOOL" "womtool-$WOMTOOL.jar" "$WOMTOOL_SHA"
  cp "$V/dl/womtool-$WOMTOOL.jar" "$V/bin/womtool-$WOMTOOL.jar"

  fetch stjude-rust-labs/sprocket "v$SPROCKET" "sprocket-v$SPROCKET-aarch64-apple-darwin.tar.gz" "$SPROCKET_SHA"
  rm -rf "$V/sprocket" && mkdir -p "$V/sprocket"
  tar -xzf "$V/dl/sprocket-v$SPROCKET-aarch64-apple-darwin.tar.gz" -C "$V/sprocket"
  ln -sf "$V/sprocket/sprocket" "$V/bin/sprocket"

  venv nfcore nf-core "$NFCORE"
  venv snakemake snakemake "$SNAKEMAKE"
  venv planemo planemo "$PLANEMO"
  venv miniwdl miniwdl "$MINIWDL"
  # The local backend of tools/wrappers/miniwdl_local: miniwdl runs a task on the host, no container.
  uv pip install --quiet --python "$V/venv-miniwdl/bin/python" --reinstall-package miniwdl-local "$ROOT/tools/wrappers/miniwdl_local"
  venv cwltool cwltool "$CWLTOOL"
  versions
}

pip_version() { "$V/venv-$1/bin/python" -c "import importlib.metadata as m; print(m.version('$2'))"; }

check() { # check NAME WANT GOT
  if [ "$2" = "$3" ]; then echo "ok   $1 $3"; else echo "FAIL $1 $3 (pinned $2)"; bad=1; fi
}

versions() {
  local bad=0 jh
  jh="$(java_home)"
  export JAVA_HOME="$jh"
  check nextflow "$NEXTFLOW" "$("$V/bin/nextflow" -version 2>/dev/null | sed -n 's/.*version \([0-9][0-9.]*\).*/\1/p' | head -1)"
  check nf-test "$NFTEST" "$(cd "$V" && "$V/bin/nf-test" version 2>/dev/null | sed -n 's/.*nf-test \([0-9][0-9.]*\).*/\1/p' | head -1)"
  check womtool "$WOMTOOL" "$("$jh/bin/java" -jar "$V/bin/womtool-$WOMTOOL.jar" --version 2>/dev/null | sed -n 's/^womtool \([0-9.]*\).*/\1/p')"
  check sprocket "$SPROCKET" "$("$V/bin/sprocket" --version | sed -n 's/^sprocket v\([0-9.]*\).*/\1/p')"
  check nf-core "$NFCORE" "$(pip_version nfcore nf-core)"
  check snakemake "$SNAKEMAKE" "$(pip_version snakemake snakemake)"
  check planemo "$PLANEMO" "$(pip_version planemo planemo)"
  check miniwdl "$MINIWDL" "$(pip_version miniwdl miniwdl)"
  check cwltool "$CWLTOOL" "$(pip_version cwltool cwltool)"
  return "$bad"
}

run_nextflow() {
  # A copy of integrations/nextflow (a git repo, one commit) is where nf-test, the lint and the
  # pipeline runs happen, so the checked-in tree gets no .nf-test directory and no work dir.
  # Four steps: nf-test snapshots, nf-core lint of every module (only bioconda_version may
  # fail: the package is not on bioconda until the recipe merges), a stub run and a real run
  # of tests/pipeline/main.nf. The snapshots are copied back into integrations/nextflow.
  local src="$ROOT/integrations/nextflow" work="$V/nfwork" repo="$V/nfwork/repo" mods
  local passed=0 failed=0 other=0 n p f g out
  export JAVA_HOME
  JAVA_HOME="$(java_home)/libexec/openjdk.jdk/Contents/Home"
  export PATH="$JAVA_HOME/bin:$V/bin:$V/venv-nfcore/bin:$ROOT/target/release:$PATH"
  export NXF_HOME="$V/nxfhome" NXF_ANSI_LOG=false BAMMETRICS_TEST_DATA="$ROOT/tests/data"
  [ -x "$ROOT/target/release/bammetrics" ] || die "target/release/bammetrics is missing (cargo build --release)" 2
  [ -x "$V/bin/nf-test" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  rm -rf "$repo"
  mkdir -p "$work"
  cp -R "$src" "$repo"
  (cd "$repo" && git init -q && git add -A && git -c user.name=wrappers -c user.email=wrappers@localhost commit -qm generated)
  mods="$(cd "$repo/modules/bammetrics/bammetrics" && ls | sort)"

  echo "== nf-test: every module, snapshots updated once"
  (cd "$repo" && nf-test test modules --profile "" --update-snapshot) || die "nf-test failed"
  (cd "$repo" && git add -A && git -c user.name=wrappers -c user.email=wrappers@localhost commit -qm snapshots)

  echo "== nf-core modules lint"
  for g in $mods; do
    out="$(cd "$repo" && nf-core modules lint "bammetrics/$g" -d . --plain-text 2>&1 || true)"
    p="$(printf '%s\n' "$out" | sed -n 's/^\[✔\] *\([0-9]*\) Tests* Passed.*/\1/p' | tail -1)"
    f="$(printf '%s\n' "$out" | sed -n 's/^\[✗\] *\([0-9]*\) Tests* Failed.*/\1/p' | tail -1)"
    n="$(printf '%s\n' "$out" | grep -E "^bammetrics/$g [a-z_]+$" | grep -vc 'bioconda_version' || true)"
    echo "lint $g: passed ${p:-0} failed ${f:-0} (other than bioconda_version: $n)"
    passed=$((passed + ${p:-0})); failed=$((failed + ${f:-0})); other=$((other + n))
    if [ "$n" != 0 ]; then printf '%s\n' "$out" | grep -E "^bammetrics/$g " >&2; fi
  done
  echo "lint total: $(echo "$mods" | wc -l | tr -d ' ') modules, passed $passed, failed $failed"
  [ "$other" = 0 ] || die "nf-core lint failed on a test other than bioconda_version"

  echo "== nextflow: stub run of every module"
  (cd "$repo/tests/pipeline" && nextflow run main.nf -c nextflow.config -stub -work-dir "$work/work-stub" -ansi-log false) || die "stub pipeline failed"
  echo "== nextflow: real run of every group's first verb"
  (cd "$repo/tests/pipeline" && nextflow run main.nf -c nextflow.config -work-dir "$work/work-real" -ansi-log false) || die "real pipeline failed"

  for f in $(cd "$repo" && git ls-files 'modules/*/tests/main.nf.test.snap'); do
    cp "$repo/$f" "$src/$f"
  done
  echo "nextflow: ok"
}

run_snakemake() {
  # snakemake --lint on the test Snakefile of every group, then one real run of each with the
  # release binary on PATH and no conda. Work happens under target/validators/smkwork.
  local work="$V/smkwork" f g out n=0
  export PATH="$V/venv-snakemake/bin:$ROOT/target/release:$PATH"
  [ -x "$ROOT/target/release/bammetrics" ] || die "target/release/bammetrics is missing (cargo build --release)" 2
  [ -x "$V/venv-snakemake/bin/snakemake" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  rm -rf "$work" && mkdir -p "$work"
  for f in "$ROOT"/integrations/snakemake/*/test/Snakefile; do
    g="$(basename "$(dirname "$(dirname "$f")")")"
    out="$(snakemake -s "$f" -d "$work/lint" --lint 2>&1 || true)"
    printf '%s\n' "$out" | grep -q "your workflow is in a good condition" || { printf '%s\n' "$out" >&2; die "snakemake --lint failed on $g"; }
    snakemake -s "$f" -d "$work/$g" --cores 2 >"$work/$g.log" 2>&1 || { cat "$work/$g.log" >&2; die "snakemake run failed on $g"; }
    echo "snakemake $g: lint clean, run ok"
    n=$((n + 1))
  done
  [ "$n" = 12 ] || die "expected 12 groups, found $n"
  echo "snakemake: ok ($n groups)"
}

run_galaxy() {
  # planemo lint (no warning) on every tool, then planemo test of the metrics group against a
  # fresh Galaxy release_25.0 with no conda. HOME is target/validators/home, where planemo and
  # Galaxy keep their files. The first run installs Galaxy and takes 5 to 6 minutes.
  local planemo="$V/venv-planemo/bin/planemo" home="$V/home" work="$V/galaxywork" f out n=0
  [ -x "$ROOT/target/release/bammetrics" ] || die "target/release/bammetrics is missing (cargo build --release)" 2
  [ -x "$planemo" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  mkdir -p "$home" "$work/bin"
  ln -sf "$ROOT/target/release/bammetrics" "$work/bin/bammetrics"
  for f in "$ROOT"/integrations/galaxy/bammetrics_*.xml; do
    out="$(HOME="$home" "$planemo" lint --fail_level warn "$f" 2>&1)" || { printf '%s\n' "$out" >&2; die "planemo lint failed on $(basename "$f")"; }
    if printf '%s\n' "$out" | grep -qE '^\.\. (WARNING|ERROR)'; then printf '%s\n' "$out" >&2; die "planemo lint warns on $(basename "$f")"; fi
    n=$((n + 1))
  done
  echo "planemo lint: $n tools, 0 warnings, 0 errors"
  [ "$n" = 12 ] || die "expected 12 tools, found $n"
  # Galaxy serves a test file only when its real path lies inside the tool's test-data directory,
  # so the links of test-data/ (they point into tests/data) are followed in a copy of the tools.
  rm -r "$work/tools" 2>/dev/null || true
  mkdir -p "$work/tools"
  cp -RL "$ROOT/integrations/galaxy/." "$work/tools/"
  (cd "$work/tools" && HOME="$home" PATH="$work/bin:$PATH" "$planemo" test \
    --install_galaxy --galaxy_branch release_25.0 --galaxy_python_version 3.12 --no_dependency_resolution \
    --test_output_json "$work/metrics.json" bammetrics_metrics.xml) || die "planemo test failed on the metrics group"
  echo "galaxy: ok"
}

run_wdl() {
  # miniwdl check and sprocket check -l on every file (each must exit 0; Sprocket warnings are
  # listed), womtool validate as a syntax check that is recorded and gates nothing, then one real
  # run of the insert_size task through miniwdl with the local backend (no container).
  local miniwdl="$V/venv-miniwdl/bin/miniwdl" work="$V/wdlwork" f out n=0 warned=0 wom=0 jh
  [ -x "$ROOT/target/release/bammetrics" ] || die "target/release/bammetrics is missing (cargo build --release)" 2
  [ -x "$miniwdl" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  "$V/venv-miniwdl/bin/python" -c "import miniwdl_local" 2>/dev/null || die "the miniwdl local backend is missing (scripts/wrapper-validators.sh install)" 2
  jh="$(java_home)"
  for f in "$ROOT"/integrations/wdl/*.wdl; do
    "$miniwdl" check "$f" >/dev/null 2>&1 || { "$miniwdl" check "$f" >&2 || true; die "miniwdl check failed on $(basename "$f")"; }
    out="$("$V/bin/sprocket" check --lint --skip-config-search "$f" 2>&1)" || { printf '%s\n' "$out" >&2; die "sprocket check failed on $(basename "$f")"; }
    if printf '%s\n' "$out" | grep -q '^warning'; then
      warned=$((warned + 1))
      printf '%s\n' "$out" | grep '^warning' | sed "s|^|$(basename "$f"): |"
    fi
    "$jh/bin/java" -jar "$V/bin/womtool-$WOMTOOL.jar" validate "$f" >/dev/null 2>&1 || wom=$((wom + 1))
    n=$((n + 1))
  done
  [ "$n" = 12 ] || die "expected 12 files, found $n"
  echo "miniwdl check: $n files ok; sprocket check --lint: $n files exit 0, $warned with warnings; womtool validate (no gate): $((n - wom)) ok, $wom failed"
  rm -rf "$work" && mkdir -p "$work"
  printf '[scheduler]\ncontainer_backend = local\n[task_runtime]\ndefaults = {"docker": "local"}\n' > "$work/miniwdl.cfg"
  (cd "$work" && PATH="$ROOT/target/release:$PATH" "$miniwdl" run "$ROOT/integrations/wdl/bammetrics_metrics.wdl" --cfg "$work/miniwdl.cfg" \
    --task insert_size --dir "$work/runs" bam_input="$ROOT/tests/data/insert_size.bam" prefix=smoke sample='a b' format=json >"$work/run.json" 2>"$work/run.log") \
    || { tail -20 "$work/run.log" >&2; die "miniwdl run failed"; }
  grep -q '"insert_size.insert_size_metrics"' "$work/run.json" || die "miniwdl run: no insert_size_metrics output"
  grep -q '"sample": "a b"' "$work"/runs/*/out/insert_size_metrics/smoke.insert_size_metrics || die "miniwdl run: the sample name did not arrive unchanged"
  echo "wdl: ok"
}

run_cwl() {
  # cwltool --validate on every tool, then two runs on the host (--no-container): insert-size with
  # --sample 'a b' (the value must arrive unchanged) and chain with two steps.
  local cwltool="$V/venv-cwltool/bin/cwltool" work="$V/cwlwork" f n=0 data="$ROOT/tests/data"
  [ -x "$ROOT/target/release/bammetrics" ] || die "target/release/bammetrics is missing (cargo build --release)" 2
  [ -x "$cwltool" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  for f in "$ROOT"/integrations/cwl/*.cwl; do
    "$cwltool" --validate "$f" >/dev/null 2>&1 || { "$cwltool" --validate "$f" >&2 || true; die "cwltool --validate failed on $(basename "$f")"; }
    n=$((n + 1))
  done
  [ "$n" = 83 ] || die "expected 83 tools, found $n"
  echo "cwltool --validate: $n tools ok"
  rm -rf "$work" && mkdir -p "$work"
  export PATH="$ROOT/target/release:$PATH"
  (cd "$work" && "$cwltool" --no-container --outdir "$work/insert" "$ROOT/integrations/cwl/insert-size.cwl" \
    --input "$data/insert_size.bam" --prefix smoke --sample 'a b' --format json >"$work/insert.log" 2>&1) \
    || { tail -20 "$work/insert.log" >&2; die "cwltool run of insert-size failed"; }
  grep -q '"sample": "a b"' "$work/insert/smoke.insert_size_metrics" || die "cwltool run: the sample name did not arrive unchanged"
  (cd "$work" && "$cwltool" --no-container --outdir "$work/chain" "$ROOT/integrations/cwl/chain.cwl" \
    --input "$data/insert_size.bam" --prefix smoke --steps "insert-size quality-yield" >"$work/chain.log" 2>&1) \
    || { tail -20 "$work/chain.log" >&2; die "cwltool run of chain failed"; }
  [ -s "$work/chain/smoke.insert_size_metrics" ] && [ -s "$work/chain/smoke.quality_yield_metrics" ] || die "cwltool run of chain: a metrics file is missing"
  echo "cwl: ok"
}

run() {
  case "${1:-}" in
    nextflow) run_nextflow ;;
    snakemake) run_snakemake ;;
    galaxy) run_galaxy ;;
    wdl) run_wdl ;;
    cwl) run_cwl ;;
    *) die "usage: run nextflow|snakemake|galaxy|wdl|cwl" 2 ;;
  esac
}

case "${1:-}" in
  install) install ;;
  versions) versions ;;
  run) shift; run "$@" ;;
  *) die "usage: $0 install | versions | run SYSTEM" 2 ;;
esac
