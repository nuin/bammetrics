"""validate_sam_file(): Picard's ValidateSamFile as rows (type, severity, count) and
the report text, on the fixtures of tests/data/validate_sam. Picard's own bytes for
these files are in tests/concordance. Run: pytest tests/python after maturin develop."""
from pathlib import Path

import pytest

import bammetrics

DATA = Path(__file__).resolve().parents[2] / "tests" / "data" / "validate_sam"
CLEAN = str(DATA / "clean_unpaired.bam")
ERROR = str(DATA / "flag_proper_pair_unpaired.bam")
CRASH = str(DATA / "cigar_bad_op_code_with_seq.bam")
INDEXED = str(DATA / "w31" / "b_bai_chunk_mid" / "x.bam")
VERBOSE_LINE = ("ERROR::INVALID_FLAG_PROPER_PAIR:Record 1, Read name r1, Proper pair flag "
                "should not be set for unpaired read.\n")


@pytest.mark.parametrize("mode", ["VERBOSE", "SUMMARY"])
def test_rows_are_the_summary_counts_in_every_mode(mode):
    rows = bammetrics.validate_sam_file(ERROR, mode=mode)
    assert list(rows) == [{"type": "INVALID_FLAG_PROPER_PAIR", "severity": "ERROR", "count": 1}]
    assert rows.exit_code == 3


def test_a_clean_file_has_no_row_and_exit_0():
    rows = bammetrics.validate_sam_file(CLEAN)
    assert list(rows) == [] and rows.exit_code == 0


def test_the_report_goes_to_output(tmp_path):
    out = tmp_path / "report.txt"
    bammetrics.validate_sam_file(ERROR, output=str(out))
    assert out.read_text() == VERBOSE_LINE
    summary = tmp_path / "summary.txt"
    bammetrics.validate_sam_file(ERROR, output=str(summary), mode="SUMMARY")
    assert summary.read_text().endswith("Error Type\tCount\nERROR:INVALID_FLAG_PROPER_PAIR\t1\n\n")


def test_the_index_is_checked_by_default_and_not_when_disabled():
    rows = bammetrics.validate_sam_file(INDEXED)
    assert [r["type"] for r in rows] == ["INVALID_INDEX_FILE_POINTER"]
    assert rows.exit_code == 3
    off = bammetrics.validate_sam_file(INDEXED, validate_index=False,
                                       index_validation_stringency="NONE")
    assert list(off) == [] and off.exit_code == 0


def test_inconsistent_index_options_are_a_usage_error():
    with pytest.raises(ValueError, match="must be consistent"):
        bammetrics.validate_sam_file(INDEXED, validate_index=False)


def test_an_exception_raises_and_writes_no_file(tmp_path):
    out = tmp_path / "report.txt"
    with pytest.raises(Exception) as info:
        bammetrics.validate_sam_file(CRASH, output=str(out))
    assert not isinstance(info.value, ValueError)
    assert not out.exists()


def test_it_is_registered_as_tool_114():
    assert "ValidateSamFile" in [str(t) for t in bammetrics.tools()]
