"""convert_haplotype_database_to_vcf() and lift_over_haplotype_map(): the two haplotype map
tools from Python, against the verb and the Picard face on tests/data/fingerprint. Both
return no rows and write one file: the VCF (with its index) or the lifted map. The command
line of LiftOverHaplotypeMap exits 101 when a SNP did not lift, after writing the map;
Python raises nothing for it and returns it as .exit_code of the Rows. The byte comparisons need target/release/bammetrics."""
import gzip
import subprocess
from pathlib import Path

import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
FP = ROOT / "tests" / "data" / "fingerprint"
MAP, REF = FP / "map.haplotype_map.txt", FP / "ref.fa"
DICT, CHAIN, CHAIN_ALL = FP / "lift_target.dict", FP / "lift.chain", FP / "lift_all.chain"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def lines(path, skip=("##fileDate", "##commandLine", "##source")):
    data = Path(path).read_bytes()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return [line for line in data.decode().splitlines() if not line.startswith(skip)]


@needs_cli
def test_convert_function_equals_verb(tmp_path):
    rows = bm.convert_haplotype_database_to_vcf(MAP, output=tmp_path / "py.vcf", reference_sequence=REF)
    assert rows == []
    done = subprocess.run([CLI, "convert-haplotype-database-to-vcf", MAP, "-R", REF,
                           "-o", tmp_path / "verb.vcf"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    face = subprocess.run([CLI, "ConvertHaplotypeDatabaseToVcf", f"I={MAP}", f"R={REF}",
                           f"O={tmp_path / 'face.vcf'}"], capture_output=True, text=True)
    assert face.returncode == 0, face.stderr
    assert lines(tmp_path / "py.vcf") == lines(tmp_path / "verb.vcf") == lines(tmp_path / "face.vcf")
    assert (tmp_path / "py.vcf.idx").exists()
    records = [line for line in lines(tmp_path / "py.vcf") if not line.startswith("#")]
    assert len(records) == 25


@needs_cli
def test_lift_over_function_equals_verb(tmp_path):
    rows = bm.lift_over_haplotype_map(MAP, output=tmp_path / "py.txt", sequence_dictionary=DICT,
                                      chain=CHAIN_ALL)
    assert rows == []
    done = subprocess.run([CLI, "lift-over-haplotype-map", MAP, "--sequence-dictionary", DICT,
                           "--chain", CHAIN_ALL, "-o", tmp_path / "verb.txt"],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    face = subprocess.run([CLI, "LiftOverHaplotypeMap", f"I={MAP}", f"SD={DICT}", f"CHAIN={CHAIN_ALL}",
                           f"O={tmp_path / 'face.txt'}"], capture_output=True, text=True)
    assert face.returncode == 0, face.stderr
    assert lines(tmp_path / "py.txt") == lines(tmp_path / "verb.txt") == lines(tmp_path / "face.txt")


@needs_cli
def test_lift_over_status_101_writes_file(tmp_path):
    """Some SNP of the map falls in a gap of lift.chain: the command line exits 101 after
    OUTPUT is written, and the function writes the same file, raises nothing and returns
    .exit_code 101; a complete lift returns 0."""
    done = subprocess.run([CLI, "lift-over-haplotype-map", MAP, "--sequence-dictionary", DICT,
                           "--chain", CHAIN, "-o", tmp_path / "verb.txt"],
                          capture_output=True, text=True)
    assert done.returncode == 101, done.stderr
    assert (tmp_path / "verb.txt").exists()
    lifted = bm.lift_over_haplotype_map(MAP, output=tmp_path / "py.txt", sequence_dictionary=DICT,
                                        chain=CHAIN)
    assert lifted == [] and lifted.exit_code == 101
    assert lines(tmp_path / "py.txt") == lines(tmp_path / "verb.txt")
    complete = subprocess.run([CLI, "lift-over-haplotype-map", MAP, "--sequence-dictionary", DICT,
                               "--chain", CHAIN_ALL, "-o", tmp_path / "all.txt"], capture_output=True)
    assert complete.returncode == 0
    assert bm.lift_over_haplotype_map(MAP, output=tmp_path / "py_all.txt", sequence_dictionary=DICT,
                                      chain=CHAIN_ALL).exit_code == 0
    assert len(lines(tmp_path / "py.txt")) < len(lines(tmp_path / "all.txt"))


def test_required_keywords():
    with pytest.raises(bm.UsageError, match="REFERENCE_SEQUENCE"):
        bm.convert_haplotype_database_to_vcf(MAP, output="x.vcf")
    with pytest.raises(bm.UsageError, match="CHAIN"):
        bm.lift_over_haplotype_map(MAP, output="x.txt", sequence_dictionary=DICT)
