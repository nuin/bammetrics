#!/usr/bin/env bash
# Validators of the workflow wrappers (integrations/, tools/gen_wrappers.py).
#
#   scripts/wrapper-validators.sh install        install the pinned validators
#   scripts/wrapper-validators.sh versions       print the installed versions, exit 1 off a pin
#   scripts/wrapper-validators.sh run SYSTEM     lint one system: nextflow, snakemake, galaxy, wdl or cwl (or all)
#   scripts/wrapper-validators.sh smoke [SYSTEM] run each wrapper on a fixture and compare its files with the CLI's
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
  # A BAM with no pair: insert-size exits 0 and writes no file, so the output must be optional.
  (cd "$work" && PATH="$ROOT/target/release:$PATH" "$miniwdl" run "$ROOT/integrations/wdl/bammetrics_metrics.wdl" --cfg "$work/miniwdl.cfg" \
    --task insert_size --dir "$work/runs-empty" bam_input="$ROOT/tests/data/no_reads.bam" prefix=empty >"$work/empty.json" 2>"$work/empty.log") \
    || { tail -20 "$work/empty.log" >&2; die "miniwdl run of insert_size on a BAM with no pair failed"; }
  (cd "$work" && PATH="$ROOT/target/release:$PATH" "$miniwdl" run "$ROOT/integrations/wdl/bammetrics_metrics.wdl" --cfg "$work/miniwdl.cfg" \
    --task multiple_metrics --dir "$work/runs-empty" bam_input="$ROOT/tests/data/no_reads.bam" prefix=empty >"$work/empty-multiple.json" 2>"$work/empty-multiple.log") \
    || { tail -20 "$work/empty-multiple.log" >&2; die "miniwdl run of multiple_metrics on a BAM with no pair failed"; }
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
  # fail_on: qc exits 11 on the wgs preset with --fail-on warn, and the step must then fail;
  # behind the shim that exits 11 with fail_on unset, the step must succeed.
  if (cd "$work" && "$cwltool" --no-container --outdir "$work/gate" "$ROOT/integrations/cwl/qc.cwl" \
    --input "$data/insert_size.bam" --prefix gate --preset wgs --fail_on warn >"$work/gate.log" 2>&1); then
    die "cwltool run of qc: --fail_on warn on the wgs preset (exit 11) must fail the step"
  fi
  grep -q "permanentFail" "$work/gate.log" || { tail -20 "$work/gate.log" >&2; die "cwltool run of qc with fail_on: the step did not fail on its exit code"; }
  (cd "$work" && PATH="$(smoke_qc_shim):$PATH" "$cwltool" --no-container --outdir "$work/qx" "$ROOT/integrations/cwl/qc.cwl" \
    --input "$data/insert_size.bam" --prefix qx >"$work/qx.log" 2>&1) \
    || { tail -20 "$work/qx.log" >&2; die "cwltool run of qc: exit 11 without fail_on must succeed"; }
  [ -s "$work/qx/qx.verdict.json" ] || die "cwltool run of qc: qx.verdict.json is missing after exit 11"
  # A BAM with no pair: insert-size exits 0 and writes no file, so the output must be optional.
  for f in insert-size multiple-metrics; do
    (cd "$work" && "$cwltool" --no-container --outdir "$work/empty-$f" "$ROOT/integrations/cwl/$f.cwl" \
      --input "$data/no_reads.bam" --prefix empty >"$work/empty-$f.log" 2>&1) \
      || { tail -20 "$work/empty-$f.log" >&2; die "cwltool run of $f on a BAM with no pair failed"; }
  done
  echo "cwl: ok"
}

run() {
  local s bad=0
  case "${1:-}" in
    nextflow) run_nextflow ;;
    snakemake) run_snakemake ;;
    galaxy) run_galaxy ;;
    wdl) run_wdl ;;
    cwl) run_cwl ;;
    all)
      for s in nextflow snakemake galaxy wdl cwl; do
        ( run "$s" ) || { echo "run $s: FAILED" >&2; bad=1; }
      done
      return "$bad" ;;
    *) die "usage: run nextflow|snakemake|galaxy|wdl|cwl|all" 2 ;;
  esac
}

# ---- smoke: the wrapper's bytes against the CLI's ------------------------------------------
# One case per file kind, the same prefix in every system (a prefix names the case):
#   ins  insert-size on insert_size.bam             (a metrics file)
#   srt  sort-sam --sort-order coordinate on markdup.bam   (a BAM writer)
#   chn  chain insert-size quality-yield on insert_size.bam (two metrics files)
#   qc   qc on insert_size.bam, default preset      (exit 0, 10 or 11 is success; Nextflow and WDL only)
#   qx   qc behind a shim that exits 11 after the real run, fail_on unset: the task must succeed and
#        qx.verdict.json must exist; and qc --preset wgs --fail-on warn (the real exit 11) must fail the
#        task (Nextflow and WDL only; smoke_qc_exit_*)
# The CLI writes its files into target/validators/smoke/cli, each system into smoke/SYSTEM, and
# tests/harness/smoke_equal.py compares the two: a metrics file from its METRICS CLASS line on,
# a BAM as samtools view -h without @PG.
SM="$V/smoke"
SMOKE_INS="ins.insert_size_metrics"
SMOKE_SRT="srt.bam"
SMOKE_CHN="chn.insert_size_metrics chn.quality_yield_metrics"
SMOKE_QC="qc.alignment_summary_metrics qc.duplicate_metrics qc.insert_size_metrics qc.quality_yield_metrics"

smoke_need() {
  [ -x "$ROOT/target/release/bammetrics" ] || die "target/release/bammetrics is missing (cargo build --release)" 2
  command -v samtools >/dev/null || die "samtools is required to compare BAM files" 2
}

smoke_cli() {
  local d="$ROOT/tests/data" b="$ROOT/target/release/bammetrics" rc
  rm -rf "$SM/cli" && mkdir -p "$SM/cli"
  (cd "$SM/cli" \
    && "$b" insert-size "$d/insert_size.bam" --no-config -o ins.insert_size_metrics \
    && "$b" sort-sam "$d/markdup.bam" --no-config --sort-order coordinate -o srt.bam \
    && "$b" chain "$d/insert_size.bam" insert-size quality-yield --no-config -o chn >/dev/null) || die "the CLI reference runs failed"
  rc=0
  (cd "$SM/cli" && "$b" qc "$d/insert_size.bam" --no-config -o qc >/dev/null) || rc=$?
  case "$rc" in 0|10|11) ;; *) die "the CLI qc run exited $rc" ;; esac
}

smoke_nextflow() {
  local w="$SM/nextflow" d="$ROOT/tests/data" m="$ROOT/integrations/nextflow/modules/bammetrics/bammetrics"
  export JAVA_HOME
  JAVA_HOME="$(java_home)/libexec/openjdk.jdk/Contents/Home"
  export PATH="$JAVA_HOME/bin:$V/bin:$ROOT/target/release:$PATH" NXF_HOME="$V/nxfhome" NXF_ANSI_LOG=false
  rm -rf "$w" && mkdir -p "$w"
  cat > "$w/main.nf" <<NF
include { BAMMETRICS_METRICS } from '$m/metrics/main.nf'
include { BAMMETRICS_SORTANDEDIT } from '$m/sortandedit/main.nf'
include { BAMMETRICS_CHAIN } from '$m/chain/main.nf'
include { BAMMETRICS_QC } from '$m/qc/main.nf'
workflow {
    BAMMETRICS_METRICS(channel.of([ [ id:'ins' ], file('$d/insert_size.bam', checkIfExists: true) ]), 'insert-size', [[], [], [], []], [])
    BAMMETRICS_SORTANDEDIT(channel.of([ [ id:'srt' ], file('$d/markdup.bam', checkIfExists: true) ]), 'sort-sam', [[], [], [], []], [])
    BAMMETRICS_CHAIN(channel.of([ [ id:'chn' ], file('$d/insert_size.bam', checkIfExists: true) ]), 'chain', 'insert-size quality-yield', [[], [], [], []], [], [])
    BAMMETRICS_QC(channel.of([ [ id:'qc' ], file('$d/insert_size.bam', checkIfExists: true) ]), 'qc', [[], [], [], []], [])
}
NF
  cat > "$w/nextflow.config" <<NF
process {
    publishDir = [ path: "$w/out", mode: 'copy' ]
    withName: 'BAMMETRICS_SORTANDEDIT' { ext.args = '--sort-order coordinate' }
}
NF
  (cd "$w" && nextflow run main.nf -c nextflow.config -work-dir "$w/work" -ansi-log false >"$w/run.log" 2>&1) \
    || { tail -30 "$w/run.log" >&2; die "nextflow smoke run failed"; }
}

smoke_snakemake() {
  local w="$SM/snakemake" d="$ROOT/tests/data" s="file:$ROOT/integrations/snakemake"
  export PATH="$V/venv-snakemake/bin:$ROOT/target/release:$PATH"
  rm -rf "$w" && mkdir -p "$w"
  cat > "$w/Snakefile" <<SK
D = "$d"
rule all:
    input: "ins.insert_size_metrics", "srt.bam", "chn.insert_size_metrics", "chn.quality_yield_metrics", "qc.verdict.json"
rule ins:
    input: input=f"{D}/insert_size.bam"
    output: main="ins.insert_size_metrics"
    log: "logs/ins.log"
    params: verb="insert-size", extra=""
    threads: 2
    wrapper: "$s/metrics"
rule srt:
    input: input=f"{D}/markdup.bam"
    output: main="srt.bam"
    log: "logs/srt.log"
    params: verb="sort-sam", extra="--sort-order coordinate"
    threads: 2
    wrapper: "$s/sort-and-edit"
rule chn:
    input: input=f"{D}/insert_size.bam"
    output: results="chn.insert_size_metrics", second="chn.quality_yield_metrics"
    log: "logs/chn.log"
    params: verb="chain", extra="", steps="insert-size quality-yield", suffix=".insert_size_metrics"
    threads: 2
    wrapper: "$s/chain"
rule qc:
    input: input=f"{D}/insert_size.bam"
    output: verdict="qc.verdict.json", manifest="qc.manifest.json"
    log: "logs/qc.log"
    params: verb="qc", extra=""
    threads: 2
    wrapper: "$s/qc"
SK
  (cd "$w" && snakemake -s Snakefile -d "$w" --cores 2 >"$w/run.log" 2>&1) || { tail -30 "$w/run.log" >&2; die "snakemake smoke run failed"; }
}

smoke_galaxy() {
  # planemo test on a copy of the tools whose <tests> are replaced by the smoke cases
  # (tests/harness/smoke_galaxy_tests.py). Each output names the CLI's file as its `file=`, and
  # --update_test_data writes the job's output there, in the copy's test-data/.
  local w="$SM/galaxy" home="$V/home" planemo="$V/venv-planemo/bin/planemo" t
  [ -x "$planemo" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  rm -rf "$w" && mkdir -p "$w/bin" "$w/tools"
  ln -sf "$ROOT/target/release/bammetrics" "$w/bin/bammetrics"
  cp -RL "$ROOT/integrations/galaxy/." "$w/tools/"
  python3 "$ROOT/tests/harness/smoke_galaxy_tests.py" "$w/tools" || die "could not write the Galaxy smoke tests"
  for t in metrics sort_and_edit chain; do
    (cd "$w/tools" && HOME="$home" PATH="$w/bin:$PATH" "$planemo" test --update_test_data \
      --galaxy_branch release_25.0 --galaxy_python_version 3.12 --no_dependency_resolution \
      --test_output_json "$w/$t.json" "bammetrics_$t.xml" >"$w/$t.log" 2>&1) \
      || { tail -20 "$w/$t.log" >&2; die "planemo smoke test failed on $t"; }
  done
}

smoke_wdl() {
  local miniwdl="$V/venv-miniwdl/bin/miniwdl" w="$SM/wdl" d="$ROOT/tests/data" wdl="$ROOT/integrations/wdl" run
  [ -x "$miniwdl" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  rm -rf "$w" && mkdir -p "$w/files"
  printf '[scheduler]\ncontainer_backend = local\n[task_runtime]\ndefaults = {"docker": "local"}\n' > "$w/miniwdl.cfg"
  export PATH="$ROOT/target/release:$PATH"
  run() { # run FILE TASK key=value...
    local file="$1" task="$2"
    shift 2
    (cd "$w" && "$miniwdl" run "$wdl/$file" --cfg "$w/miniwdl.cfg" --task "$task" --dir "$w/runs" "$@" >"$w/$task.json" 2>"$w/$task.log") \
      || { tail -20 "$w/$task.log" >&2; die "miniwdl smoke run of $task failed"; }
  }
  run bammetrics_metrics.wdl insert_size bam_input="$d/insert_size.bam" prefix=ins
  run bammetrics_sort_and_edit.wdl sort_sam bam_input="$d/markdup.bam" prefix=srt sort_order=coordinate
  run bammetrics_chain.wdl chain bam_input="$d/insert_size.bam" prefix=chn steps="insert-size quality-yield"
  run bammetrics_qc.wdl qc bam_input="$d/insert_size.bam" prefix=qc
  find "$w"/runs -path '*/out/*' \( -type f -o -type l \) -exec cp -L {} "$w/files/" \;
}

smoke_cwl() {
  local cwltool="$V/venv-cwltool/bin/cwltool" w="$SM/cwl" d="$ROOT/tests/data" c="$ROOT/integrations/cwl"
  [ -x "$cwltool" ] || die "validators are not installed (scripts/wrapper-validators.sh install)" 2
  rm -rf "$w" && mkdir -p "$w"
  export PATH="$ROOT/target/release:$PATH"
  (cd "$w" && "$cwltool" --no-container --outdir "$w" "$c/insert-size.cwl" --input "$d/insert_size.bam" --prefix ins >"$w/ins.log" 2>&1) || { tail -20 "$w/ins.log" >&2; die "cwltool smoke run of insert-size failed"; }
  (cd "$w" && "$cwltool" --no-container --outdir "$w" "$c/sort-sam.cwl" --input "$d/markdup.bam" --prefix srt --sort_order coordinate >"$w/srt.log" 2>&1) || { tail -20 "$w/srt.log" >&2; die "cwltool smoke run of sort-sam failed"; }
  (cd "$w" && "$cwltool" --no-container --outdir "$w" "$c/chain.cwl" --input "$d/insert_size.bam" --prefix chn --steps "insert-size quality-yield" >"$w/chn.log" 2>&1) || { tail -20 "$w/chn.log" >&2; die "cwltool smoke run of chain failed"; }
}

# The exit-10 and exit-11 path of the qc wrappers. Without --fail-on the CLI exits 0 on any
# verdict, so the tolerance of 10 and 11 is run behind a shim: a bammetrics that runs the real one
# and then exits 11. The task must succeed and leave its verdict. The gate is the other half:
# the real CLI exits 11 on the wgs preset with --fail-on warn, and the task must then fail.
smoke_qc_shim() {
  local s="$SM/shim"
  rm -rf "$s" && mkdir -p "$s"
  printf '#!/usr/bin/env bash\n"%s/target/release/bammetrics" "$@"\nrc=$?\n[ "$rc" -eq 0 ] && exit 11\nexit "$rc"\n' "$ROOT" > "$s/bammetrics"
  chmod +x "$s/bammetrics"
  echo "$s"
}

smoke_qc_exit_nextflow() {
  local w="$SM/nextflow-qc" d="$ROOT/tests/data" m="$ROOT/integrations/nextflow/modules/bammetrics/bammetrics" shim x
  shim="$(smoke_qc_shim)"
  rm -rf "$w" && mkdir -p "$w"
  for x in qx gate; do
    cat > "$w/$x.nf" <<NF
include { BAMMETRICS_QC } from '$m/qc/main.nf'
workflow {
    BAMMETRICS_QC(channel.of([ [ id:'$x' ], file('$d/insert_size.bam', checkIfExists: true) ]), 'qc', [[], [], [], []], [])
}
NF
  done
  printf "process { publishDir = [ path: \"%s/out\", mode: 'copy' ] }\n" "$w" > "$w/qx.config"
  printf "process {\n    publishDir = [ path: \"%s/out\", mode: 'copy' ]\n    withName: 'BAMMETRICS_QC' { ext.args = '--preset wgs --fail-on warn' }\n}\n" "$w" > "$w/gate.config"
  (cd "$w" && PATH="$shim:$PATH" nextflow run qx.nf -c qx.config -work-dir "$w/work-qx" -ansi-log false >"$w/qx.log" 2>&1) \
    || { tail -30 "$w/qx.log" >&2; die "nextflow qc smoke: a task that exits 11 without --fail-on must succeed"; }
  [ -s "$w/out/qx.verdict.json" ] || die "nextflow qc smoke: qx.verdict.json is missing after exit 11"
  if (cd "$w" && nextflow run gate.nf -c gate.config -work-dir "$w/work-gate" -ansi-log false >"$w/gate.log" 2>&1); then
    die "nextflow qc smoke: --fail-on warn on the wgs preset (exit 11) must fail the task"
  fi
  echo "smoke nextflow qc exit: exit 11 tolerated without fail_on, gated with it"
}

smoke_qc_exit_wdl() {
  local miniwdl="$V/venv-miniwdl/bin/miniwdl" w="$SM/wdl-qc" d="$ROOT/tests/data" wdl="$ROOT/integrations/wdl" shim
  shim="$(smoke_qc_shim)"
  rm -rf "$w" && mkdir -p "$w"
  printf '[scheduler]\ncontainer_backend = local\n[task_runtime]\ndefaults = {"docker": "local"}\n' > "$w/miniwdl.cfg"
  (cd "$w" && PATH="$shim:$PATH" "$miniwdl" run "$wdl/bammetrics_qc.wdl" --cfg "$w/miniwdl.cfg" --task qc --dir "$w/runs-qx" \
    bam_input="$d/insert_size.bam" prefix=qx >"$w/qx.json" 2>"$w/qx.log") \
    || { tail -20 "$w/qx.log" >&2; die "wdl qc smoke: a task that exits 11 without fail_on must succeed"; }
  [ -s "$(ls "$w"/runs-qx/*/out/verdict/qx.verdict.json 2>/dev/null | head -1)" ] || die "wdl qc smoke: qx.verdict.json is missing after exit 11"
  if (cd "$w" && PATH="$ROOT/target/release:$PATH" "$miniwdl" run "$wdl/bammetrics_qc.wdl" --cfg "$w/miniwdl.cfg" --task qc --dir "$w/runs-gate" \
    bam_input="$d/insert_size.bam" prefix=gate preset=wgs fail_on=warn >"$w/gate.json" 2>"$w/gate.log"); then
    die "wdl qc smoke: fail_on=warn on the wgs preset (exit 11) must fail the task"
  fi
  echo "smoke wdl qc exit: exit 11 tolerated without fail_on, gated with it"
}

smoke_one() { # smoke_one SYSTEM: runs the system, then compares; a result line goes to standard output
  local s="$1" dir names
  case "$s" in
    nextflow) smoke_nextflow; smoke_qc_exit_nextflow; dir=nextflow/out; names="$SMOKE_INS $SMOKE_SRT $SMOKE_CHN $SMOKE_QC" ;;
    snakemake) smoke_snakemake; dir=snakemake; names="$SMOKE_INS $SMOKE_SRT $SMOKE_CHN" ;;
    galaxy) smoke_galaxy; dir=galaxy/tools/test-data; names="$SMOKE_INS $SMOKE_SRT $SMOKE_CHN" ;;
    wdl) smoke_wdl; smoke_qc_exit_wdl; dir=wdl/files; names="$SMOKE_INS $SMOKE_SRT $SMOKE_CHN $SMOKE_QC" ;;
    cwl) smoke_cwl; dir=cwl; names="$SMOKE_INS $SMOKE_SRT $SMOKE_CHN" ;;
    *) die "usage: smoke nextflow|snakemake|galaxy|wdl|cwl|all" 2 ;;
  esac
  python3 "$ROOT/tests/harness/smoke_equal.py" "$SM/cli" "$SM/$dir" $names || die "$s: a wrapper file differs from the CLI's"
  echo "smoke $s: $(echo $names | wc -w | tr -d ' ') files equal"
}

smoke() {
  local s bad=0
  smoke_need
  smoke_cli
  if [ "${1:-all}" = all ]; then
    for s in nextflow snakemake galaxy wdl cwl; do
      ( smoke_one "$s" ) || { echo "smoke $s: FAILED" >&2; bad=1; }
    done
    return "$bad"
  fi
  smoke_one "$1"
}

case "${1:-}" in
  install) install ;;
  versions) versions ;;
  run) shift; run "$@" ;;
  smoke) shift; smoke "$@" ;;
  *) die "usage: $0 install | versions | run SYSTEM | smoke [SYSTEM]" 2 ;;
esac
