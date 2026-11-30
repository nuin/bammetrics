#!/bin/bash
# scripts/wheel-check.sh WHEEL PYTHON: install one wheel into a fresh venv and check it.
# Runs from the repository root. Steps, each fatal: venv, pip install of the wheel with
# pytest and pysam, import and tool count (77), cmp of the installed stub against
# bammetrics.pyi, pytest -q tests/python. The venv lives under WHEEL_CHECK_DIR (default
# target/wheel-check-venv) and is removed first. The tests need tests/corpus/out (git-ignored;
# make it with `make corpus`, or `make concordance`) and
# target/release/bammetrics (`cargo build --release`). Exit 2: usage, or either one missing.
set -euo pipefail
[ $# -eq 2 ] || { echo "usage: wheel-check.sh WHEEL PYTHON" >&2; exit 2; }
wheel=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
python=$2
here=$(cd "$(dirname "$0")/.." && pwd)
venv=${WHEEL_CHECK_DIR:-$here/target/wheel-check-venv}/venv
[ -f "$wheel" ] || { echo "wheel-check: no such wheel: $wheel" >&2; exit 2; }
[ -d "$here/tests/corpus/out" ] && [ -x "$here/target/release/bammetrics" ] \
  || { echo "wheel-check: needs tests/corpus/out (git-ignored; make corpus) and target/release/bammetrics (cargo build --release)" >&2; exit 2; }
rm -rf "$venv"
"$python" -m venv "$venv"
"$venv/bin/pip" install -q pytest pysam "$wheel"
"$venv/bin/python" -c "import bammetrics; assert len(bammetrics.tools()) == 77, len(bammetrics.tools())"
cmp "$here/bammetrics.pyi" "$("$venv/bin/python" -c "import bammetrics, os; print(os.path.join(os.path.dirname(bammetrics.__file__), '__init__.pyi'))")"
cd "$here"
"$venv/bin/python" -m pytest -q -p no:cacheprovider tests/python
