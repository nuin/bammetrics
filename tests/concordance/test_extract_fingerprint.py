"""ExtractFingerprint against Picard 3.5.0 (wave W28).

Truth is Picard's own run of the same command: both sides get the same absolute INPUT and
REFERENCE_SEQUENCE, so `##source` and `##reference` agree, and `##fileDate` (the time) is the
one header line left out. Each Picard run is its own JVM through the queue (`picard_env()`):
`FingerprintChecker.random` is a static `Random(42)` that runs on across the lines of one
JVM, so a sampled case equals a fresh run only (the batch reset is a tier C gate, task 5).

Inputs: the fixtures of tests/data/fingerprint (make_fingerprint_fixtures.py: p0, p1, mix,
rg20, rg_twin, lanes, nopu, dups, the W28 draw, mix_rate, mix_3rg, deep and two_samples
BAMs, p0.cram, the text, gzip and VCF maps, the writer-failure maps) and three mixes of
contamination_inputs.py at a known rate.

- Both succeed: exit 0, the VCFs equal apart from `##fileDate`, an index (`.idx` beside a
  `.vcf`, `.tbi` beside a `.vcf.gz`) on both sides.
- Picard fails: bammetrics fails with the sentence named per case and leaves no file.
- The five writer failures Picard logs and exits 0 on (docs/07 R15): bammetrics exits 1 with
  Picard's message and no file.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import diff_vcf, vcf_lines, vcf_records
from run_picard import picard_env

REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
MAP = FP / "map.haplotype_map.txt"
REF = FP / "ref.fa"
SWALLOWED = ": Picard 3.5.0 logs this and exits 0"

RECORDS = {}


def index_of(vcf):
    return vcf.with_name(vcf.name + (".tbi" if vcf.name.endswith((".gz", ".bgz")) else ".idx"))


def run_side(side, tool, args, out):
    if side == "picard":
        cmd = ["picard", tool, *args, f"O={out}", "VERBOSITY=ERROR", "QUIET=true"]
        env = picard_env()
    else:
        cmd = [str(BAMMETRICS), tool, *args, f"O={out}"]
        env = None
    return subprocess.run(cmd, cwd=REPO, env=env, capture_output=True, text=True)


def check(tool, args, tmp, suffix=".vcf", outcome="equal", sentence=None, label=""):
    """Both sides on `args`. `outcome`: "equal", "fail" (both fail; `sentence` in both
    error texts when given) or "swallowed" (Picard exits 0 after logging, bammetrics exits
    1 with `sentence` and no file). Returns Picard's record lines for "equal"."""
    tmp.mkdir(parents=True, exist_ok=True)
    picard_out, ours_out = tmp / f"picard{suffix}", tmp / f"ours{suffix}"
    picard = run_side("picard", tool, args, picard_out)
    ours = run_side("ours", tool, args, ours_out)
    what = f"{tool} {label or ' '.join(map(str, args))}"
    if outcome == "equal":
        assert picard.returncode == 0, f"{what}: Picard failed:\n{picard.stderr[-2000:]}"
        assert ours.returncode == 0, f"{what}: bammetrics failed: {ours.stderr}"
        problems = diff_vcf(picard_out, ours_out, drop=("fileDate",))
        assert not problems, f"{what}:\n  " + "\n  ".join(problems[:20])
        for out in (picard_out, ours_out):
            assert index_of(out).is_file(), f"{what}: no {index_of(out).name}"
            assert not out.with_name(out.name + ".md5").exists(), f"{what}: an .md5"
        records = vcf_records(vcf_lines(picard_out))
        RECORDS.setdefault(tool, []).extend(records)
        return records
    assert ours.returncode != 0, f"{what}: bammetrics exits 0:\n{ours.stderr}"
    assert not ours_out.exists() and not index_of(ours_out).exists(), (
        f"{what}: bammetrics failed and left a file")
    if outcome == "swallowed":
        assert picard.returncode == 0, f"{what}: Picard exits {picard.returncode}"
        assert sentence in picard.stderr, f"{what}: Picard says:\n{picard.stderr[-2000:]}"
        assert sentence in ours.stderr and SWALLOWED in ours.stderr, (
            f"{what}: bammetrics says {ours.stderr}")
        return []
    assert picard.returncode != 0, f"{what}: Picard succeeded"
    if sentence:
        assert sentence in picard.stderr, f"{what}: Picard says:\n{picard.stderr[-2000:]}"
        assert sentence in ours.stderr, f"{what}: bammetrics says {ours.stderr}"
    return []


def base(bam, map_path=MAP, ref=REF):
    return [f"I={bam}", f"H={map_path}", f"R={ref}"]


TOOL = "ExtractFingerprint"
BAMS = ["p0.bam", "p1.bam", "mix.bam", "rg20.bam", "rg_twin.bam", "lanes.bam", "nopu.bam",
        "dups.bam", "mix_rate.bam", "mix_3rg.bam", "deep.bam", "empty_rg.bam", "p0_noidx.bam"]


@pytest.mark.parametrize("bam", BAMS)
def test_fixtures(bam, tmp_path):
    check(TOOL, base(FP / bam), tmp_path)


@pytest.mark.parametrize("map_name", ["map.haplotype_map.txt", "map.haplotype_map.txt.gz",
                                      "map.vcf"])
def test_map_forms(map_name, tmp_path):
    check(TOOL, base(FP / "p0.bam", FP / map_name), tmp_path)


def test_cram(tmp_path):
    check(TOOL, base(FP / "p0.cram"), tmp_path)


def test_vcf_gz(tmp_path):
    check(TOOL, base(FP / "mix.bam"), tmp_path, suffix=".vcf.gz")


OPTIONS = [
    ["C=0.1"], ["C=0.3"], ["C=0.07"], ["C=0.2", "EXTRACT_CONTAMINATION=true"],
    ["C=0", "EXTRACT_CONTAMINATION=true"], ["SAMPLE_ALIAS=ZZ"], ["SAMPLE_ALIAS=other"],
    ["LOCUS_MAX_READS=0"], ["LOCUS_MAX_READS=5"], ["LOCUS_MAX_READS=20"],
    ["EXTRACT_NON_REPRESENTATIVES_TOO=true"], ["EXTRACT_NON_REPRESENTATIVES_TOO=false"],
    ["TEST_INPUT_READABILITY=false"], ["CREATE_INDEX=false"], ["CREATE_MD5_FILE=true"],
    ["COMPRESSION_LEVEL=1"], ["VALIDATION_STRINGENCY=LENIENT"],
]


@pytest.mark.parametrize("options", OPTIONS, ids=lambda o: "_".join(o))
@pytest.mark.parametrize("bam", ["deep.bam", "mix_rate.bam"])
def test_options(bam, options, tmp_path):
    check(TOOL, base(FP / bam) + options, tmp_path)


@pytest.mark.parametrize("cap", [0, 1, 7, 10, 50])
def test_draw_fixture(cap, tmp_path):
    check(TOOL, base(FP / "draw.bam", FP / "draw.haplotype_map.txt")
          + [f"LOCUS_MAX_READS={cap}"], tmp_path)


@pytest.fixture(scope="module")
def mixes(tmp_path_factory):
    import contamination_inputs as ci
    out = tmp_path_factory.mktemp("mixes")
    return [ci.mix(out, seed) for seed in (2806, 2807, 2814)]


@pytest.mark.parametrize("which", range(3))
@pytest.mark.parametrize("options", [[], ["EXTRACT_CONTAMINATION=true"], ["LOCUS_MAX_READS=10"]],
                         ids=lambda o: "_".join(o) or "default")
def test_mixes(mixes, which, options, tmp_path):
    m = mixes[which]
    check(TOOL, base(m.bam, m.map, m.ref) + [f"C={m.rate}"] + options, tmp_path)


def test_lenient_unknown_rg(tmp_path):
    """norg.bam: reads without RG beside a read group of SM P0. The <UNKNOWN> read group is a
    second sample unless SAMPLE_ALIAS names P0 (defaultSampleID), which merges the two."""
    check(TOOL, base(FP / "norg.bam") + ["VALIDATION_STRINGENCY=LENIENT"], tmp_path / "a",
          outcome="fail", sentence="Expected exactly 1 fingerprint in Input file, found 2")
    check(TOOL, base(FP / "norg.bam") + ["VALIDATION_STRINGENCY=SILENT", "SAMPLE_ALIAS=P0"],
          tmp_path / "b")


def without_sm(tmp_path):
    """p1.bam (one read group) with its @RG line stripped of SM."""
    header = subprocess.run(["samtools", "view", "-H", str(FP / "p1.bam")], capture_output=True,
                            text=True, check=True).stdout
    lines = ["\t".join(f for f in line.split("\t") if not f.startswith("SM:"))
             if line.startswith("@RG") else line for line in header.splitlines()]
    (tmp_path / "h.sam").write_text("\n".join(lines) + "\n")
    bam = tmp_path / "nosm1.bam"
    with open(bam, "wb") as out:
        subprocess.run(["samtools", "reheader", str(tmp_path / "h.sam"), str(FP / "p1.bam")],
                       stdout=out, check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return bam


def test_no_sm(tmp_path):
    """STRICT: htsjdk's header sentence. LENIENT: one read group without SM writes sample
    `null`; two of them fail in Picard's toMap (Duplicate key null)."""
    check(TOOL, base(FP / "nosm.bam"), tmp_path / "strict", outcome="fail",
          sentence="@RG line missing SM tag")
    check(TOOL, base(FP / "nosm.bam") + ["VALIDATION_STRINGENCY=LENIENT"], tmp_path / "two",
          outcome="fail", sentence="Duplicate key null")
    records = check(TOOL, base(without_sm(tmp_path)) + ["VALIDATION_STRINGENCY=LENIENT"],
                    tmp_path / "one")
    assert records


ERRORS = [
    ("no_reference", [f"I={FP / 'p0.bam'}", f"H={MAP}"], None),
    ("missing_input", base(FP / "missing.bam"), "Cannot read non-existent file"),
    ("missing_map", base(FP / "p0.bam", FP / "missing.txt"), "Cannot read non-existent file"),
    ("contamination_high", base(FP / "p0.bam") + ["C=1.5"], "contamination must be >=0, found -0.5"),
    ("contamination_low", base(FP / "p0.bam") + ["C=-0.1"], "contamination must be <=1, found 1.1"),
    ("two_samples", base(FP / "two_samples.bam"),
     "Expected exactly 1 fingerprint in Input file, found 2"),
    ("no_read_group", base(FP / "norg.bam"), "Found read with no readgroup"),
    ("negative_cap", base(FP / "p0.bam") + ["LOCUS_MAX_READS=-5"], "Illegal Capacity: -5"),
    ("queryname", base(FP / "queryname.bam"),
     "SamLocusIterator cannot operate on a SAM file that is not coordinate sorted."),
    ("dictionary", base(FP / "p0.bam", FP / "probe" / "map.txt"),
     "Dictionary on fingerprinted file smaller than that on Haplotype Database!"),
    ("lenient_stringency_case", base(FP / "p0.bam") + ["VALIDATION_STRINGENCY=lenient"], None),
]


@pytest.mark.parametrize("name,args,sentence", ERRORS, ids=[e[0] for e in ERRORS])
def test_errors(name, args, sentence, tmp_path):
    check(TOOL, args, tmp_path, outcome="fail", sentence=sentence, label=name)


def test_output_directory_missing(tmp_path):
    out = tmp_path / "no" / "such" / "dir.vcf"
    for side in ("picard", "ours"):
        done = run_side(side, TOOL, base(FP / "p0.bam"), out)
        assert done.returncode != 0
        assert "Neither file nor parent directory exist" in done.stderr, done.stderr
    assert not out.exists()


SWALLOWED_CASES = [
    ("missing_ref_allele", base(FP / "p0.bam", FP / "ref_noallele.haplotype_map.txt"), ".vcf",
     "Don't know how to deal with missing reference allele in fingerprinting map"),
    ("dup_snp_name", base(FP / "p0.bam", FP / "dup_name.haplotype_map.txt"), ".vcf",
     "Found same SNP name twice (dn1) in fingerprint. Cannot create a VCF."),
    ("bad_extension", base(FP / "p0.bam"), ".txt",
     "Output format type is not set, or could not be inferred from the output path."),
]


@pytest.mark.parametrize("name,args,suffix,sentence", SWALLOWED_CASES,
                         ids=[c[0] for c in SWALLOWED_CASES])
def test_writer_failures(name, args, suffix, sentence, tmp_path):
    check(TOOL, args, tmp_path, suffix=suffix, outcome="swallowed", sentence=sentence, label=name)


def test_writer_failures_of_the_reference(tmp_path):
    """No `.fai` and no `.dict` beside the reference: Picard logs and exits 0."""
    nofai, nodict = tmp_path / "nofai", tmp_path / "nodict"
    for folder, files in ((nofai, ("ref.fa", "ref.dict")), (nodict, ("ref.fa", "ref.fa.fai"))):
        folder.mkdir()
        for name in files:
            (folder / name).write_bytes((FP / name).read_bytes())
    check(TOOL, base(FP / "p0.bam", MAP, nofai / "ref.fa"), tmp_path / "a", outcome="swallowed",
          sentence=f"Index does not appear to exist for {nofai / 'ref.fa'}", label="no .fai")
    check(TOOL, base(FP / "p0.bam", MAP, nodict / "ref.fa"), tmp_path / "b",
          outcome="swallowed", label="no .dict",
          sentence="A reference dictionary is required for creating Tribble indices on the fly")


def test_chain_tap_equals_picard(tmp_path):
    """`chain BAM -R REF + extract-fingerprint` writes Picard's VCF."""
    args = base(FP / "mix_rate.bam") + ["C=0.2"]
    picard_out = tmp_path / "picard.vcf"
    assert run_side("picard", TOOL, args, picard_out).returncode == 0
    done = subprocess.run([str(BAMMETRICS), "chain", str(FP / "mix_rate.bam"), "-R", str(REF),
                           "-o", str(tmp_path / "c"), "-q", "+", "extract-fingerprint", "-H",
                           str(MAP), "--contamination", "0.2"],
                          cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    chained = tmp_path / "c.fingerprint.vcf"
    assert not diff_vcf(picard_out, chained, drop=("fileDate",))
    assert index_of(chained).is_file()


def test_values_are_distinct():
    """Three distinct AD, DP and PL values over the records compared above."""
    records = RECORDS.get(TOOL, [])
    if not records:
        pytest.skip("no case ran")
    sample = [r.split("\t")[9].split(":") for r in records]
    for k, name in enumerate(("AD", "DP", "PL")):
        assert len({s[k] for s in sample}) >= 3, name
