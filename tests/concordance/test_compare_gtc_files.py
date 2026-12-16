"""CompareGtcFiles against Picard 3.5.0: exit code 0/1 parity across identical
files, ignored variable metadata, 3-decimal float truncation, NaNs, scalar and
array differences, and missing-field version mismatch warnings.
"""
import math
import subprocess
from pathlib import Path

from array_fixtures import write_bpm, write_gtc
from cases import BAMMETRICS
from run_picard import picard_env

TOOL = "CompareGtcFiles"


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Xmx1g -Duser.language=en -Duser.country=US"
    return out


def make_bpm(tmp_path: Path) -> Path:
    return write_bpm(
        tmp_path / "chip.bpm",
        [
            {"name": "snp1", "chrom": "1", "map_info": 100, "norm_id": 2, "assay_type": 0},
            {"name": "snp2", "chrom": "1", "map_info": 200, "norm_id": 2, "assay_type": 0},
            {"name": "snp3", "chrom": "2", "map_info": 300, "norm_id": 2, "assay_type": 0},
        ],
    )


def run_pair(g1: Path, g2: Path, bpm: Path):
    args = [f"INPUT={g1}", f"INPUT={g2}", f"BPM_FILE={bpm}"]
    p = subprocess.run(["picard", TOOL, *args], capture_output=True, text=True, env=env())
    b = subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True, env=env())
    return p, b


def test_identical_and_ignored_metadata_match(tmp_path: Path):
    bpm = make_bpm(tmp_path)
    g1 = write_gtc(tmp_path / "a.gtc")
    g2 = write_gtc(
        tmp_path / "b.gtc",
        sample_name="DIFFERENT_SAMPLE",
        sample_plate="OTHER_PLATE",
        sample_well="H12",
        imaging_date="2025-12-31",
        autocall_date="2026-01-01",
        file_version=4,
    )
    p, b = run_pair(g1, g2, bpm)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr


def test_float_3dp_truncation_and_nan_parity(tmp_path: Path):
    bpm = make_bpm(tmp_path)
    # Within 3 decimal places after ROUND_DOWN truncation -> equal (exit 0).
    g1 = write_gtc(tmp_path / "f1.gtc", genotype_scores=[0.9121, 0.8569, float("nan")])
    g2 = write_gtc(tmp_path / "f2.gtc", genotype_scores=[0.9128, 0.8561, float("nan")])
    p, b = run_pair(g1, g2, bpm)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr

    # Beyond 3 decimal places -> differ (exit 1).
    g3 = write_gtc(tmp_path / "f3.gtc", genotype_scores=[0.9131, 0.8561, float("nan")])
    p2, b2 = run_pair(g1, g3, bpm)
    assert p2.returncode == 1
    assert b2.returncode == 1

    # NaN vs finite -> differ (exit 1).
    g4 = write_gtc(tmp_path / "f4.gtc", genotype_scores=[0.9121, 0.8569, 0.5])
    p3, b3 = run_pair(g1, g4, bpm)
    assert p3.returncode == 1
    assert b3.returncode == 1


def test_scalar_and_array_differences_exit_1(tmp_path: Path):
    bpm = make_bpm(tmp_path)
    base = write_gtc(tmp_path / "base.gtc")

    cases = [
        ("gender", {"gender": "M"}),
        ("raw_x", {"raw_x": [1000, 2001, 3000]}),
        ("genotypes", {"genotypes": [1, 1, 3]}),
        ("base_calls", {"base_calls": [b"AA", b"GG", b"GG"]}),
        ("cluster_file", {"cluster_file": "Other.egt"}),
        ("xform", {"transformations": [(1, 100.0, 100.0, 500.0, 1000.0, 0.01, 0.02, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)]}),
    ]
    for label, kw in cases:
        other = write_gtc(tmp_path / f"{label}.gtc", **kw)
        p, b = run_pair(base, other, bpm)
        assert p.returncode == 1, f"{label}: expected picard 1, got {p.returncode}"
        assert b.returncode == 1, f"{label}: expected bammetrics 1, got {b.returncode}"


def test_missing_optional_tag_warns_only(tmp_path: Path):
    bpm = make_bpm(tmp_path)
    g1 = write_gtc(tmp_path / "full.gtc")
    g2 = write_gtc(tmp_path / "partial.gtc", omit_tags={1016, 1012})
    p, b = run_pair(g1, g2, bpm)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr


def test_verb_face_exits_0_and_1(tmp_path: Path):
    bpm = make_bpm(tmp_path)
    g1 = write_gtc(tmp_path / "a.gtc")
    g2 = write_gtc(tmp_path / "b.gtc")
    g3 = write_gtc(tmp_path / "c.gtc", gender="M")

    v0 = subprocess.run(
        [str(BAMMETRICS), "compare-gtc-files", str(g1), str(g2), "--bpm-file", str(bpm)],
        capture_output=True,
        text=True,
    )
    assert v0.returncode == 0, v0.stderr

    v1 = subprocess.run(
        [str(BAMMETRICS), "compare-gtc-files", str(g1), str(g3), "--bpm-file", str(bpm)],
        capture_output=True,
        text=True,
    )
    assert v1.returncode == 1, v1.stderr
    assert "getGender" in v1.stdout
