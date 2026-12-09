"""check_fingerprint(): Picard's CheckFingerprint from Python, against the verb and the
Picard face on tests/data/fingerprint (p0.bam with two read groups, p1.bam with one,
people.vcf with P0, P1 and P2, map.haplotype_map.txt). The function returns one entry per
file written (`file`, `rows`), no entry when the expected sample is not in GENOTYPES, and
raises nothing for an exit status: the returned Rows carries it in .exit_code, the code
the command line exits with: 1 (expected sample not found, no file) or 2 (no valid check,
both files written). The byte comparisons need target/release/bammetrics."""
import pickle
import subprocess
from pathlib import Path

import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
FP = ROOT / "tests" / "data" / "fingerprint"
BAM, VCF, MAP = FP / "p1.bam", FP / "people.vcf", FP / "map.haplotype_map.txt"
CLI = ROOT / "target" / "release" / "bammetrics"
SUMMARY, DETAIL = ".fingerprinting_summary_metrics", ".fingerprinting_detail_metrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def body(path):
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


@needs_cli
def test_function_equals_verb(tmp_path):
    rows = bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP, output=tmp_path / "py")
    assert rows and isinstance(rows, bm.Rows) and rows.exit_code == 0
    verb = subprocess.run([CLI, "check-fingerprint", BAM, "-G", VCF, "-H", MAP,
                           "-o", tmp_path / "verb"], capture_output=True, text=True)
    assert verb.returncode == 0, verb.stderr
    face = subprocess.run([CLI, "CheckFingerprint", f"I={BAM}", f"G={VCF}", f"H={MAP}",
                           f"O={tmp_path / 'face'}"], capture_output=True, text=True)
    assert face.returncode == 0, face.stderr
    for suffix in (SUMMARY, DETAIL):
        assert body(tmp_path / f"py{suffix}") == body(tmp_path / f"verb{suffix}")
        assert body(tmp_path / f"py{suffix}") == body(tmp_path / f"face{suffix}")


@needs_cli
def test_check_fingerprint_rows_and_files(tmp_path):
    """One entry per file: the summary rows (one per read group) then the detail rows;
    SUMMARY_OUTPUT and DETAIL_OUTPUT name the two files in place of the prefix."""
    rows = bm.check_fingerprint(FP / "p0.bam", genotypes=VCF, haplotype_map=MAP,
                                output=tmp_path / "fp")
    assert [Path(r["file"]).name for r in rows] == [f"fp{SUMMARY}", f"fp{DETAIL}"]
    summary, detail = rows[0]["rows"], rows[1]["rows"]
    assert sorted(r["READ_GROUP"] for r in summary) == ["FC1.1.ACGT", "FC1.2"]
    assert {r["SAMPLE"] for r in summary} == {"P0"}
    assert all(r["LOD_EXPECTED_SAMPLE"] > 0 for r in summary)
    assert {r["SNP"] for r in detail} and all(r["SAMPLE"] == "P0" for r in detail)
    assert (tmp_path / f"fp{SUMMARY}").exists() and (tmp_path / f"fp{DETAIL}").exists()
    named = bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP,
                                 summary_output=tmp_path / "s.txt", detail_output=tmp_path / "d.txt")
    assert [Path(r["file"]).name for r in named] == ["s.txt", "d.txt"]
    assert body(tmp_path / "s.txt") and body(tmp_path / "d.txt")


@needs_cli
def test_not_found_returns_no_rows(tmp_path):
    """An expected sample that GENOTYPES lacks: no file, no row, no exception; .exit_code
    is EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND, 1 by default, as the command line exits."""
    rows = bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP, output=tmp_path / "nf",
                                expected_sample_alias="NOBODY")
    assert rows == [] and rows.exit_code == 1
    custom = bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP, output=tmp_path / "nf",
                                  expected_sample_alias="NOBODY",
                                  exit_code_when_expected_sample_not_found=7)
    assert custom == [] and custom.exit_code == 7
    assert list(tmp_path.iterdir()) == []
    done = subprocess.run([CLI, "check-fingerprint", BAM, "-G", VCF, "-H", MAP, "-o", tmp_path / "nf",
                           "--expected-sample-alias", "NOBODY",
                           "--exit-code-when-expected-sample-not-found", "7"],
                          capture_output=True, text=True)
    assert done.returncode == 7 and list(tmp_path.iterdir()) == []


@needs_cli
def test_no_valid_checks_writes_both_files_and_raises_nothing(tmp_path):
    """A one-person BAM against a GENOTYPES file of several people, the expected sample
    the other person: Picard's empty fingerprint of an unread sample ranks first, every
    LOD is 0 and the command line exits 2 after both files. Python returns the rows with
    .exit_code 2, or 0 under EXIT_CODE_WHEN_NO_VALID_CHECKS=0."""
    done = subprocess.run([CLI, "check-fingerprint", BAM, "-G", VCF, "-H", MAP, "-o", tmp_path / "cli",
                           "--expected-sample-alias", "P0"], capture_output=True, text=True)
    rows = bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP, output=tmp_path / "py",
                                expected_sample_alias="P0")
    assert done.returncode == 2 and rows.exit_code == 2
    assert [r["LOD_EXPECTED_SAMPLE"] for r in rows[0]["rows"]] == [0]
    zero = bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP, output=tmp_path / "zero",
                                expected_sample_alias="P0", exit_code_when_no_valid_checks=0)
    assert zero.exit_code == 0 and [e["rows"] for e in zero] == [e["rows"] for e in rows]
    copied = pickle.loads(pickle.dumps(rows))
    assert isinstance(copied, bm.Rows) and copied == rows and copied.exit_code == 2
    assert rows[1]["rows"] == []
    assert (tmp_path / f"py{SUMMARY}").exists() and (tmp_path / f"py{DETAIL}").exists()
    assert body(tmp_path / f"py{SUMMARY}") == body(tmp_path / f"cli{SUMMARY}")


def test_keywords_are_checked(tmp_path):
    """No GENOTYPES or HAPLOTYPE_MAP is a failed read of the file `null`, as on the Picard
    face (the verb says `missing --genotypes`); no OUTPUT names its sentence; no file is made."""
    with pytest.raises(bm.InputError, match="non-existent file"):
        bm.check_fingerprint(BAM, haplotype_map=MAP, output=tmp_path / "x")
    with pytest.raises(bm.InputError, match="non-existent file"):
        bm.check_fingerprint(BAM, genotypes=VCF, output=tmp_path / "x")
    with pytest.raises(bm.UsageError, match="OUTPUT"):
        bm.check_fingerprint(BAM, genotypes=VCF, haplotype_map=MAP)
    assert list(tmp_path.iterdir()) == []
