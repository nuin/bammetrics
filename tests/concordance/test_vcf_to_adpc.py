"""VcfToAdpc against Picard 3.5.0 and Picard's committed TestAdpc*.adpc.bin
fixtures: byte-for-byte .adpc.bin, .samples.txt, and .num_markers.txt across
single-sample, multi-sample, multi-VCF, missing NORMX/NORMY (NaN), >65535
intensity clamping, and error parity.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from run_picard import picard_env

TOOL = "VcfToAdpc"
PICARD_ARRAYS = (
    Path.home()
    / ".cache"
    / "bammetrics"
    / "picard-testdata"
    / "testdata"
    / "picard"
    / "arrays"
    / "illumina"
)


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Xmx1g -Duser.language=en -Duser.country=US"
    return out


def run_pair(tmp_path: Path, vcfs: list[Path]):
    p_dir = tmp_path / "picard"
    b_dir = tmp_path / "bammetrics"
    p_dir.mkdir(parents=True, exist_ok=True)
    b_dir.mkdir(parents=True, exist_ok=True)

    def build(d: Path):
        args = [f"VCF={v}" for v in vcfs]
        args.extend(
            [
                f"OUTPUT={d / 'out.adpc.bin'}",
                f"SAMPLES_FILE={d / 'out.samples.txt'}",
                f"NUM_MARKERS_FILE={d / 'out.num_markers.txt'}",
            ]
        )
        return args

    p = subprocess.run(["picard", TOOL, *build(p_dir)], capture_output=True, text=True, env=env())
    b = subprocess.run(
        [str(BAMMETRICS), TOOL, *build(b_dir)], capture_output=True, text=True, env=env()
    )
    return p, b, p_dir, b_dir


@pytest.mark.skipif(not PICARD_ARRAYS.exists(), reason="Picard arrays testdata not cached")
@pytest.mark.parametrize(
    ("vcfs", "expected_prefix"),
    [
        (["TestVcfToAdpc.vcf"], "TestVcfToAdpc"),
        (["TestAdpc1.vcf"], "TestAdpc1"),
        (["TestAdpc23.vcf"], "TestAdpc23"),
        (["TestAdpc1.vcf", "TestAdpc23.vcf"], "TestAdpc1_23"),
        (["TestAdpc23.vcf", "TestAdpc1.vcf"], "TestAdpc23_1"),
    ],
)
def test_picard_testdata_fixtures_byte_equal(tmp_path: Path, vcfs: list[str], expected_prefix: str):
    vcf_paths = [PICARD_ARRAYS / name for name in vcfs]
    p, b, p_dir, b_dir = run_pair(tmp_path, vcf_paths)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr

    # Exact byte-for-byte match against live Picard 3.5.0
    assert (b_dir / "out.adpc.bin").read_bytes() == (p_dir / "out.adpc.bin").read_bytes()
    assert (b_dir / "out.samples.txt").read_bytes() == (p_dir / "out.samples.txt").read_bytes()
    assert (b_dir / "out.num_markers.txt").read_bytes() == (
        p_dir / "out.num_markers.txt"
    ).read_bytes()

    # Exact byte-for-byte match against Picard's committed expected binary fixtures
    exp_adpc = PICARD_ARRAYS / f"{expected_prefix}.adpc.bin"
    exp_samples = PICARD_ARRAYS / f"{expected_prefix}.samples.txt"
    assert (b_dir / "out.adpc.bin").read_bytes() == exp_adpc.read_bytes()
    assert (b_dir / "out.samples.txt").read_bytes() == exp_samples.read_bytes()


def test_clamping_nan_verb_face_and_errors(tmp_path: Path):
    vcf = tmp_path / "clamp.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##INFO=<ID=ALLELE_A,Number=1,Type=String,Description=\"A\">\n"
        "##INFO=<ID=ALLELE_B,Number=1,Type=String,Description=\"B\">\n"
        "##INFO=<ID=GC_SCORE,Number=1,Type=Float,Description=\"GC\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=X,Number=1,Type=Integer,Description=\"X\">\n"
        "##FORMAT=<ID=Y,Number=1,Type=Integer,Description=\"Y\">\n"
        "##FORMAT=<ID=NORMX,Number=1,Type=Float,Description=\"NX\">\n"
        "##FORMAT=<ID=NORMY,Number=1,Type=Float,Description=\"NY\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t100\ts1\tA\tG\t.\t.\tALLELE_A=A*;ALLELE_B=G;GC_SCORE=0.9\tGT:X:Y:NORMX:NORMY\t0/1:70000:500:.:.\n"
    )
    p, b, p_dir, b_dir = run_pair(tmp_path, [vcf])
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert (b_dir / "out.adpc.bin").read_bytes() == (p_dir / "out.adpc.bin").read_bytes()
    assert (b_dir / "out.samples.txt").read_bytes() == (p_dir / "out.samples.txt").read_bytes()
    assert (b_dir / "out.num_markers.txt").read_bytes() == (
        p_dir / "out.num_markers.txt"
    ).read_bytes()

    # Verb face
    v_dir = tmp_path / "verb"
    v_dir.mkdir()
    v = subprocess.run(
        [
            str(BAMMETRICS),
            "vcf-to-adpc",
            str(vcf),
            "-o",
            str(v_dir / "out.adpc.bin"),
            "--samples-file",
            str(v_dir / "out.samples.txt"),
            "--num-markers-file",
            str(v_dir / "out.num_markers.txt"),
        ],
        capture_output=True,
        text=True,
    )
    assert v.returncode == 0, v.stderr
    assert (v_dir / "out.adpc.bin").read_bytes() == (p_dir / "out.adpc.bin").read_bytes()

    # Differing locus count -> fails and writes no partial files
    vcf2 = tmp_path / "two.vcf"
    vcf2.write_text(
        vcf.read_text()
        + "1\t200\ts2\tC\tT\t.\t.\tALLELE_A=C*;ALLELE_B=T;GC_SCORE=0.8\tGT:X:Y:NORMX:NORMY\t0/0:100:200:0.5:0.5\n"
    )
    p2, b2, _, b_dir2 = run_pair(tmp_path / "diff_loci", [vcf, vcf2])
    assert p2.returncode != 0
    assert b2.returncode != 0
    assert not (b_dir2 / "out.adpc.bin").exists()
