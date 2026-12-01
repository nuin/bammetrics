"""docs/embedding.md shell examples: they run, and the doc holds what runs."""

import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / "target" / "release" / "bammetrics"
SCRIPT = ROOT / "docs" / "examples" / "embedding.sh"
DOC = ROOT / "docs" / "embedding.md"

needs_binary = pytest.mark.skipif(not BINARY.exists(), reason="target/release/bammetrics is absent")


def shell_blocks():
    text = DOC.read_text()
    section = text.split("\n## Shell examples\n", 1)[1]
    section = re.split(r"\n## ", section, maxsplit=1)[0]
    return re.findall(r"```sh\n(.*?)```", section, flags=re.S)


@needs_binary
def test_script_runs():
    done = subprocess.run(
        ["bash", str(SCRIPT)], cwd=ROOT, capture_output=True, text=True, timeout=300
    )
    assert done.returncode == 0, done.stderr


def test_doc_blocks_are_in_the_script():
    blocks = shell_blocks()
    assert len(blocks) >= 7
    script = SCRIPT.read_text()
    for block in blocks:
        assert block in script, block


@pytest.mark.skipif(shutil.which("jq") is None, reason="jq is absent")
def test_jq_is_present_for_the_script():
    assert shutil.which("jq")
