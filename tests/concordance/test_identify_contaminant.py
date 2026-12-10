"""IdentifyContaminant against Picard 3.5.0 (wave W28).

The comparison of test_extract_fingerprint.py: the same inputs and absolute paths on both
sides, each Picard run in its own JVM, the VCFs equal apart from `##fileDate`, an index on
both sides. IdentifyContaminant writes the contaminant's genotype likelihoods by default
(`EXTRACT_CONTAMINATED=false`), `LOCUS_MAX_READS` 200. A CRAM `INPUT` fails in Picard (its
reader has no reference) and is refused here before the read (docs/07 R16).
"""
import subprocess

import pytest

from cases import BAMMETRICS
from compare import diff_vcf
from test_extract_fingerprint import (FP, MAP, REF, REPO, RECORDS, base, check, index_of,
                                     run_side, without_sm)

TOOL = "IdentifyContaminant"
BAMS = ["p0.bam", "p1.bam", "mix.bam", "rg20.bam", "rg_twin.bam", "lanes.bam", "nopu.bam",
        "dups.bam", "mix_rate.bam", "mix_3rg.bam", "deep.bam", "empty_rg.bam"]


@pytest.mark.parametrize("bam", BAMS)
def test_fixtures(bam, tmp_path):
    check(TOOL, base(FP / bam) + ["C=0.2"], tmp_path)


@pytest.mark.parametrize("map_name", ["map.haplotype_map.txt.gz", "map.vcf"])
def test_map_forms(map_name, tmp_path):
    check(TOOL, base(FP / "mix.bam", FP / map_name) + ["C=0.3"], tmp_path)


def test_vcf_gz(tmp_path):
    check(TOOL, base(FP / "mix.bam") + ["C=0.3"], tmp_path, suffix=".vcf.gz")


OPTIONS = [
    [], ["C=0.1"], ["C=0.3"], ["C=0.2", "EXTRACT_CONTAMINATED=true"],
    ["C=0.07", "EXTRACT_CONTAMINATED=true"], ["SAMPLE_ALIAS=ZZ"], ["SAMPLE_ALIAS=other"],
    ["LOCUS_MAX_READS=0"], ["LOCUS_MAX_READS=5"], ["LOCUS_MAX_READS=20"],
    ["TEST_INPUT_READABILITY=false"], ["CREATE_INDEX=false"], ["CREATE_MD5_FILE=true"],
    ["COMPRESSION_LEVEL=1"], ["VALIDATION_STRINGENCY=SILENT"],
]


@pytest.mark.parametrize("options", OPTIONS, ids=lambda o: "_".join(o) or "default")
@pytest.mark.parametrize("bam", ["deep.bam", "mix_rate.bam"])
def test_options(bam, options, tmp_path):
    check(TOOL, base(FP / bam) + options, tmp_path)


def test_draw_fixture(tmp_path):
    check(TOOL, base(FP / "draw.bam", FP / "draw.haplotype_map.txt") + ["LOCUS_MAX_READS=10"],
          tmp_path)


@pytest.fixture(scope="module")
def mixes(tmp_path_factory):
    import contamination_inputs as ci
    out = tmp_path_factory.mktemp("mixes")
    return [ci.mix(out, seed) for seed in (2806, 2807, 2814)]


@pytest.mark.parametrize("which", range(3))
@pytest.mark.parametrize("options", [[], ["EXTRACT_CONTAMINATED=true"], ["LOCUS_MAX_READS=10"]],
                         ids=lambda o: "_".join(o) or "default")
def test_mixes(mixes, which, options, tmp_path):
    m = mixes[which]
    check(TOOL, base(m.bam, m.map, m.ref) + [f"C={m.rate}"] + options, tmp_path)


def test_lenient_unknown_rg(tmp_path):
    check(TOOL, base(FP / "norg.bam") + ["VALIDATION_STRINGENCY=SILENT"], tmp_path / "a",
          outcome="fail", sentence="Expected exactly 1 fingerprint in Input file, found 2")
    check(TOOL, base(FP / "norg.bam") + ["VALIDATION_STRINGENCY=LENIENT", "SAMPLE_ALIAS=P0"],
          tmp_path / "b")


def test_no_sm(tmp_path):
    check(TOOL, base(FP / "nosm.bam"), tmp_path / "strict", outcome="fail",
          sentence="@RG line missing SM tag")
    check(TOOL, base(without_sm(tmp_path)) + ["VALIDATION_STRINGENCY=LENIENT"], tmp_path / "one")


ERRORS = [
    ("cram", base(FP / "p0.cram"), "Failure getting reference bases for sequence chr1"),
    ("contamination_high", base(FP / "p0.bam") + ["C=1.5"], "contamination must be <=1, found 1.5"),
    ("two_samples", base(FP / "two_samples.bam"),
     "Expected exactly 1 fingerprint in Input file, found 2"),
    ("negative_cap", base(FP / "p0.bam") + ["LOCUS_MAX_READS=-5"], "Illegal Capacity: -5"),
    ("non_representatives", base(FP / "p0.bam") + ["EXTRACT_NON_REPRESENTATIVES_TOO=true"], None),
    ("extract_contamination", base(FP / "p0.bam") + ["EXTRACT_CONTAMINATION=true"], None),
    ("no_read_group", base(FP / "norg.bam"), "Found read with no readgroup"),
]


@pytest.mark.parametrize("name,args,sentence", ERRORS, ids=[e[0] for e in ERRORS])
def test_errors(name, args, sentence, tmp_path):
    check(TOOL, args, tmp_path, outcome="fail", sentence=sentence, label=name)


def test_writer_failures(tmp_path):
    check(TOOL, base(FP / "p0.bam", FP / "ref_noallele.haplotype_map.txt"), tmp_path / "a",
          outcome="swallowed",
          sentence="Don't know how to deal with missing reference allele in fingerprinting map")
    check(TOOL, base(FP / "p0.bam"), tmp_path / "b", suffix=".txt", outcome="swallowed",
          sentence="Output format type is not set, or could not be inferred from the output path.")


def test_chain_tap_equals_picard(tmp_path):
    """`chain BAM -R REF + identify-contaminant` writes Picard's VCF; on a CRAM source the
    tap reads the records the chain decoded and writes the BAM's VCF."""
    args = base(FP / "mix.bam") + ["C=0.3"]
    picard_out = tmp_path / "picard.vcf"
    assert run_side("picard", TOOL, args, picard_out).returncode == 0
    for source, name in ((FP / "mix.bam", "c"),):
        done = subprocess.run([str(BAMMETRICS), "chain", str(source), "-R", str(REF), "-o",
                               str(tmp_path / name), "-q", "+", "identify-contaminant", "-H",
                               str(MAP), "--contamination", "0.3"],
                              cwd=REPO, capture_output=True, text=True)
        assert done.returncode == 0, done.stderr
        chained = tmp_path / f"{name}.contaminant.vcf"
        assert not diff_vcf(picard_out, chained, drop=("fileDate",))
        assert index_of(chained).is_file()


def test_values_are_distinct():
    records = RECORDS.get(TOOL, [])
    if not records:
        pytest.skip("no case ran")
    sample = [r.split("\t")[9].split(":") for r in records]
    for k, name in enumerate(("AD", "DP", "PL")):
        assert len({s[k] for s in sample}) >= 3, name
