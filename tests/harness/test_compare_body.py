"""compare.body: the StringHeader lines are dropped only after their shape is
checked, so the `# Started on:` line both tools must print is checked too."""
import pytest

from compare import body

HEADER = (b"## htsjdk.samtools.metrics.StringHeader\n# CollectX INPUT=in.bam\n"
          b"## htsjdk.samtools.metrics.StringHeader\n# Started on: Sat Dec 26 01:00:00 UTC 2026\n\n")
REST = b"## METRICS CLASS\tpicard.analysis.X\nA\n1\n"


def test_the_header_lines_are_dropped(tmp_path):
    path = tmp_path / "m.txt"
    path.write_bytes(HEADER + REST)
    assert body(path) == b"\n" + REST


def test_a_file_without_string_headers_is_whole(tmp_path):
    path = tmp_path / "list.txt"
    path.write_bytes(b"@HD\tVN:1.6\nchr1\t1\t2\t+\tx\n")
    assert body(path) == path.read_bytes()


def test_a_missing_started_on_line_fails(tmp_path):
    path = tmp_path / "m.txt"
    path.write_bytes(HEADER.replace(b"# Started on: ", b"# Begun: ") + REST)
    with pytest.raises(AssertionError, match="Started on"):
        body(path)


def test_a_string_header_followed_by_a_data_line_fails(tmp_path):
    path = tmp_path / "m.txt"
    path.write_bytes(b"## htsjdk.samtools.metrics.StringHeader\nA\t1\n" + REST)
    with pytest.raises(AssertionError, match="not followed by a `# ` line"):
        body(path)
