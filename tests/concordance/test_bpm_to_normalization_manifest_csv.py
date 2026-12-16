"""BpmToNormalizationManifestCsv against Picard 3.5.0: byte-for-byte bpm.csv
output across locus versions 6/7/8, assay types 0/1/2, GenTrain half-even
rounding, reordered locus indices, and error parity on malformed files.
"""
import subprocess
from pathlib import Path

from array_fixtures import write_bpm, write_egt
from cases import BAMMETRICS
from run_picard import picard_env

TOOL = "BpmToNormalizationManifestCsv"


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Xmx1g -Duser.language=en -Duser.country=US"
    return out


def run_pair(tmp_path: Path, bpm: Path, egt: Path):
    p_out = tmp_path / "picard.bpm.csv"
    b_out = tmp_path / "bammetrics.bpm.csv"
    p = subprocess.run(
        ["picard", TOOL, f"INPUT={bpm}", f"CLUSTER_FILE={egt}", f"OUTPUT={p_out}"],
        capture_output=True,
        text=True,
        env=env(),
    )
    b = subprocess.run(
        [str(BAMMETRICS), TOOL, f"INPUT={bpm}", f"CLUSTER_FILE={egt}", f"OUTPUT={b_out}"],
        capture_output=True,
        text=True,
        env=env(),
    )
    return p, b, p_out, b_out


def test_mixed_versions_assay_types_and_rounding(tmp_path: Path):
    loci = [
        {
            "name": "rs1000026",
            "chrom": "21",
            "map_info": 38934599,
            "snp": "[A/G]",
            "ilmn_strand": "TOP",
            "customer_strand": "TOP",
            "norm_id": 2,
            "assay_type": 0,
            "locus_version": 8,
            "ref_strand": "-",
        },
        {
            "name": "rs4129148",
            "chrom": "XY",
            "map_info": 990180,
            "snp": "[C/G]",
            "ilmn_strand": "TOP",
            "customer_strand": "TOP",
            "norm_id": 2,
            "assay_type": 2,
            "locus_version": 7,
        },
        {
            "name": "exm-IND1",
            "chrom": "1",
            "map_info": 203186865,
            "snp": "[D/I]",
            "ilmn_strand": "MINUS",
            "customer_strand": "PLUS",
            "norm_id": 1,
            "assay_type": 1,
            "locus_version": 6,
        },
        {
            "name": "Dummy",
            "chrom": "0",
            "map_info": 0,
            "snp": "[T/C]",
            "ilmn_strand": "",
            "customer_strand": "BOT",
            "norm_id": 0,
            "assay_type": 0,
            "locus_version": 8,
            "ref_strand": "",
        },
    ]
    egt_entries = [
        {"name": "rs1000026", "total_score": 0.8951},
        {"name": "rs4129148", "total_score": 0.12345},
        {"name": "exm-IND1", "total_score": 0.0},
        {"name": "Dummy", "total_score": 0.74},
    ]
    # Write locus entries out of index order to verify index-based reassembly.
    bpm = write_bpm(tmp_path / "chip.bpm", loci, write_order=[2, 0, 3, 1])
    egt = write_egt(tmp_path / "chip.egt", egt_entries)

    p, b, p_out, b_out = run_pair(tmp_path, bpm, egt)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert b_out.read_bytes() == p_out.read_bytes()


def test_verb_face_matches_picard(tmp_path: Path):
    loci = [
        {
            "name": "snp1",
            "chrom": "10",
            "map_info": 129652787,
            "snp": "[A/G]",
            "ilmn_strand": "TOP",
            "customer_strand": "BOT",
            "norm_id": 2,
            "assay_type": 0,
        }
    ]
    bpm = write_bpm(tmp_path / "chip.bpm", loci)
    egt = write_egt(tmp_path / "chip.egt", [{"name": "snp1", "total_score": 0.8902}])

    p, _, p_out, _ = run_pair(tmp_path, bpm, egt)
    assert p.returncode == 0, p.stderr

    v_out = tmp_path / "verb.bpm.csv"
    v = subprocess.run(
        [
            str(BAMMETRICS),
            "bpm-to-normalization-manifest-csv",
            str(bpm),
            "--cluster-file",
            str(egt),
            "-o",
            str(v_out),
        ],
        capture_output=True,
        text=True,
    )
    assert v.returncode == 0, v.stderr
    assert v_out.read_bytes() == p_out.read_bytes()


def test_bad_magic_and_invalid_egt_version_fail(tmp_path: Path):
    bad_bpm = tmp_path / "bad.bpm"
    bad_bpm.write_bytes(b"XXX\x01\x04\x00\x00\x00")
    good_egt = write_egt(tmp_path / "ok.egt", [{"name": "a", "total_score": 0.5}])

    p, b, _, b_out = run_pair(tmp_path, bad_bpm, good_egt)
    assert p.returncode != 0
    assert b.returncode != 0
    assert not b_out.exists()

    good_bpm = write_bpm(tmp_path / "ok.bpm", [{"name": "a"}])
    bad_egt = write_egt(tmp_path / "v2.egt", [{"name": "a"}], file_version=2)
    p2, b2, _, b_out2 = run_pair(tmp_path, good_bpm, bad_egt)
    assert p2.returncode != 0
    assert b2.returncode != 0
    assert not b_out2.exists()
