"""tests/concordance/picard_programs.py on the `picard -h` text Picard 3.5.0
printed (data/picard_h.txt, colour codes included) and through a stand-in
`picard`."""
from pathlib import Path

import pytest

import picard_programs

PICARD_H = Path(__file__).parent / "data" / "picard_h.txt"


def test_the_saved_list_gives_the_fixture():
    names = picard_programs.parse(PICARD_H.read_text())
    assert len(names) == 121
    assert names == picard_programs.read_fixture()
    assert "CollectIndependentReplicateMetrics" in names  # an EXPERIMENTAL line
    assert "CrosscheckReadGroupFingerprints" in names  # a DEPRECATED line


def test_a_text_without_the_list_is_refused():
    with pytest.raises(ValueError, match="Available Programs"):
        picard_programs.parse("Exception in thread main\n")


def test_a_program_missing_from_picard_fails(monkeypatch, capsys):
    names = picard_programs.read_fixture()
    monkeypatch.setattr(picard_programs, "listed", lambda: names[1:] + ["NewTool"])
    assert picard_programs.main([]) == 1
    err = capsys.readouterr().err
    assert "only in picard -h: ['NewTool']" in err
    assert f"only in the fixture: ['{names[0]}']" in err


def test_the_same_list_passes(monkeypatch):
    monkeypatch.setattr(picard_programs, "listed", picard_programs.read_fixture)
    assert picard_programs.main([]) == 0
