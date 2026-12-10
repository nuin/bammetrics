"""extract_fingerprint(), identify_contaminant() and calculate_fingerprint_metrics(): Picard's
three seeded fingerprint tools from Python, against the verb and the Picard face on
tests/data/fingerprint (p0.bam, mix_rate.bam, rg20.bam, deep.bam, people.vcf, p0.cram,
map.haplotype_map.txt, ref.fa with its .fai and .dict).

The two VCF tools write OUTPUT and return no rows; calculate_fingerprint_metrics returns one
row per fingerprint and takes a path, a list of paths, or a str or Path of each. The byte
comparisons need target/release/bammetrics."""
import subprocess
from pathlib import Path

import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
FP = ROOT / "tests" / "data" / "fingerprint"
MAP = FP / "map.haplotype_map.txt"
REF = FP / "ref.fa"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def run(*args):
    return subprocess.run([str(a) for a in (CLI, *args)], capture_output=True, text=True)


def lines(path):
    """The VCF text without its date line: the one line that differs between runs."""
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("##fileDate=")]


def body(path):
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


@needs_cli
def test_function_equals_verb(tmp_path):
    """Each function writes the file the verb and the Picard face write."""

    def records(name):
        return [l for l in lines(tmp_path / name) if not l.startswith("##")]

    rows = bm.extract_fingerprint(FP / "deep.bam", output=tmp_path / "py_e.vcf", haplotype_map=MAP,
                                  reference_sequence=REF, contamination=0.1, locus_max_reads=20)
    verb = run("extract-fingerprint", FP / "deep.bam", "-H", MAP, "-R", REF, "-C", "0.1",
               "--locus-max-reads", "20", "-o", tmp_path / "verb_e.vcf")
    face = run("ExtractFingerprint", f"I={FP / 'deep.bam'}", f"H={MAP}", f"R={REF}", "C=0.1",
               "LOCUS_MAX_READS=20", f"O={tmp_path / 'face_e.vcf'}")
    assert verb.returncode == 0 and face.returncode == 0, (verb.stderr, face.stderr)
    assert isinstance(rows, bm.Rows) and len(rows) == 0
    assert lines(tmp_path / "py_e.vcf")[0] == "##fileformat=VCFv4.2"
    assert len(records("py_e.vcf")) == 13  # #CHROM and the 12 blocks of the map

    # ##source names the input, the file date differs: the record lines are the comparison.
    assert records("py_e.vcf") == records("verb_e.vcf") == records("face_e.vcf")

    bm.identify_contaminant(FP / "mix_rate.bam", output=tmp_path / "py_i.vcf", haplotype_map=MAP,
                            reference_sequence=REF, contamination=0.2)
    verb = run("identify-contaminant", FP / "mix_rate.bam", "-H", MAP, "-R", REF, "-C", "0.2",
               "-o", tmp_path / "verb_i.vcf")
    face = run("IdentifyContaminant", f"I={FP / 'mix_rate.bam'}", f"H={MAP}", f"R={REF}", "C=0.2",
               f"O={tmp_path / 'face_i.vcf'}")
    assert verb.returncode == 0 and face.returncode == 0, (verb.stderr, face.stderr)
    assert records("py_i.vcf") == records("verb_i.vcf") == records("face_i.vcf")
    assert any(l.startswith("##source=") and "0.2" in l for l in lines(tmp_path / "py_i.vcf"))

    metrics = bm.calculate_fingerprint_metrics(FP / "rg20.bam", haplotype_map=MAP,
                                               output=tmp_path / "py_m.txt")
    verb = run("calculate-fingerprint", FP / "rg20.bam", "-H", MAP, "-o", tmp_path / "verb_m.txt")
    face = run("CalculateFingerprintMetrics", f"I={FP / 'rg20.bam'}", f"H={MAP}",
               f"O={tmp_path / 'face_m.txt'}")
    assert verb.returncode == 0 and face.returncode == 0, (verb.stderr, face.stderr)
    assert body(tmp_path / "py_m.txt") == body(tmp_path / "verb_m.txt") == body(
        tmp_path / "face_m.txt")
    assert len(metrics) == 20 and metrics[0]["HAPLOTYPES"] == 12
    assert {"SAMPLE_ALIAS", "CHI_SQUARED_PVALUE", "DISCRIMINATORY_POWER"} <= set(metrics[0])


@needs_cli
def test_list_input(tmp_path):
    """calculate_fingerprint_metrics takes a list of str or Path inputs: two BAMs under
    CALCULATE_BY=FILE give one row each, as the verb with two -i."""
    listed = bm.calculate_fingerprint_metrics([str(FP / "p0.bam"), str(FP / "p1.bam")],
                                              haplotype_map=MAP, calculate_by="FILE",
                                              output=tmp_path / "list.txt")
    paths = bm.calculate_fingerprint_metrics([FP / "p0.bam", FP / "p1.bam"], haplotype_map=MAP,
                                             calculate_by="FILE", output=tmp_path / "paths.txt")
    verb = run("calculate-fingerprint", "-i", FP / "p0.bam", "-i", FP / "p1.bam", "-H", MAP,
               "--calculate-by", "FILE", "-o", tmp_path / "verb.txt")
    assert verb.returncode == 0, verb.stderr
    assert len(listed) == len(paths) == 2
    assert body(tmp_path / "list.txt") == body(tmp_path / "paths.txt") == body(tmp_path / "verb.txt")
    single = bm.calculate_fingerprint_metrics(FP / "people.vcf", haplotype_map=MAP,
                                              calculate_by="SAMPLE",
                                              output=tmp_path / "people.txt")
    assert len(single) == 3


@needs_cli
def test_vcf_written(tmp_path):
    """The two VCF tools return no rows and write the VCF with its index: `.idx` beside a
    `.vcf`, `.tbi` beside a `.vcf.gz`. An empty list of rows is the result, not a failure."""
    out = tmp_path / "e.vcf"
    rows = bm.extract_fingerprint(FP / "p0.bam", output=out, haplotype_map=MAP,
                                  reference_sequence=REF)
    assert list(rows) == [] and out.is_file() and (tmp_path / "e.vcf.idx").is_file()
    gz = tmp_path / "i.vcf.gz"
    rows = bm.identify_contaminant(FP / "p0.bam", output=gz, haplotype_map=MAP,
                                   reference_sequence=REF)
    assert list(rows) == [] and gz.is_file() and (tmp_path / "i.vcf.gz.tbi").is_file()
    text = lines(out)
    assert text[0] == "##fileformat=VCFv4.2"
    header = next(l for l in text if l.startswith("#CHROM"))
    assert header.split("\t")[-1] == "P0"
    ic = bm.extract_fingerprint(FP / "p0.bam", output=tmp_path / "c.vcf", haplotype_map=MAP,
                                reference_sequence=REF, extract_contamination=True)
    assert list(ic) == []
    assert next(l for l in lines(tmp_path / "c.vcf") if l.startswith("#CHROM")).endswith(
        "P0-contaminant")
    with pytest.raises(bm.UsageError, match="OUTPUT|output"):
        bm.extract_fingerprint(FP / "p0.bam", haplotype_map=MAP, reference_sequence=REF)


@needs_cli
def test_identify_cram_raises(tmp_path):
    """IdentifyContaminant reads no CRAM (Picard never passes REFERENCE_SEQUENCE to its
    reader): the call raises with the sentence, and no file is left."""
    out = tmp_path / "i.vcf"
    with pytest.raises((bm.InputError, bm.UsageError), match="IdentifyContaminant reads no CRAM"):
        bm.identify_contaminant(FP / "p0.cram", output=out, haplotype_map=MAP,
                                reference_sequence=REF)
    assert not out.exists() and not (tmp_path / "i.vcf.idx").exists()
    cli = run("identify-contaminant", FP / "p0.cram", "-H", MAP, "-R", REF, "-o", out)
    assert cli.returncode == 1 and "IdentifyContaminant reads no CRAM" in cli.stderr
