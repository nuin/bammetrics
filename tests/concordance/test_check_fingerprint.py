"""CheckFingerprint against Picard 3.5.0 (wave W26).

Truth is Picard's own run of the same command in the same directory: the read-group
rows are ordered by a hash of the input's absolute path, so both sides read one path.
Inputs: the fixtures of tests/data/fingerprint (make_fingerprint_fixtures.py: p0, p1,
mix, rg20, rg_twin, norg and queryname BAMs, p0.cram, people.vcf with GT, people_pl.vcf.gz
with PL and one GL-only record, the text and VCF maps) and the probe inputs of
tests/data/fingerprint/probe (two contigs, chr2 and chr10; swapped, duplicated and
mismatched genotypes; maps and VCFs with another dictionary).

- Both succeed (exit 0, or EXIT_CODE_WHEN_NO_VALID_CHECKS after both files): the exit
  codes equal and both files equal cell by cell and byte for byte after the header lines.
- Expected sample not in GENOTYPES: both exit EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND
  and neither writes a file.
- Picard fails: bammetrics fails, writes no file, and Picard's output holds its sentence
  (a bammetrics sentence for a Picard NullPointerException, docs/07; an out-of-order
  record under an unsorted header fails here where Picard loses reads, ruling R21).
"""
import shutil
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import compare_written
from run_picard import picard_env

TOOL = "CheckFingerprint"
REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
PROBE = FP / "probe"
REF = REPO / "tests" / "data" / "ref_100k.fa"
MAP = FP / "map.haplotype_map.txt"
PEOPLE = FP / "people.vcf"
PEOPLE_PL = FP / "people_pl.vcf.gz"

SEEN = []


def run_side(side, args, prefix, cwd, outputs=None):
    """One side with `O=prefix`, or the `outputs` given in its place."""
    outs = outputs(prefix.name) if outputs else [f"O={prefix}"]
    if side == "picard":
        cmd = ["picard", TOOL, *args, *outs, "VERBOSITY=ERROR", "QUIET=true"]
        env = picard_env()
    else:
        cmd = [str(BAMMETRICS), TOOL, *args, *outs]
        env = None
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)


def our_sentence(done):
    line = done.stderr.strip().splitlines()[0]
    return line.split(": ", 1)[1] if line.startswith("bammetrics") else line


def written(tmp, side):
    return sorted(p.name for p in tmp.glob(f"{side}*"))


def check(args, tmp, cwd=REPO, label="", sentence=True, outputs=None):
    """Both sides on `args` with outputs under `tmp`: "equal", "absent" (both exit
    with no file) or "fail". `sentence` False skips the comparison of the error text
    (a Picard exception that has no sentence)."""
    tmp.mkdir(parents=True, exist_ok=True)
    picard = run_side("picard", args, tmp / "picard", cwd, outputs)
    ours = run_side("ours", args, tmp / "bammetrics", cwd, outputs)
    label = label or " ".join(str(a) for a in args)
    picard_files, our_files = written(tmp, "picard"), written(tmp, "bammetrics")
    if picard.returncode != 0 and not picard_files:
        assert ours.returncode != 0, f"{label}: Picard exits {picard.returncode}, bammetrics 0"
        assert not our_files, f"{label}: bammetrics left {our_files}"
        if picard.returncode == ours.returncode and not ours.stderr.strip():
            return "absent"
        if sentence:
            text = our_sentence(ours).split(": Sequences at index")[0]
            assert text in picard.stderr, (
                f"{label}: bammetrics says {text!r}; Picard:\n{picard.stderr[-2000:]}")
        return "fail"
    assert picard.returncode == ours.returncode, (
        f"{label}: Picard exits {picard.returncode}, bammetrics {ours.returncode}:\n"
        f"{ours.stderr}")
    compare_written(TOOL, tmp, label, SEEN)
    return "equal"


def common(input_, genotypes=PEOPLE, hmap=MAP):
    return [f"I={input_}", f"G={genotypes}", f"H={hmap}"]


BAMS = ["p0.bam", "p1.bam", "mix.bam", "rg20.bam", "rg_twin.bam"]


@pytest.mark.parametrize("genotypes", [PEOPLE, PEOPLE_PL], ids=["gt", "pl"])
@pytest.mark.parametrize("bam", BAMS)
def test_fixtures(bam, genotypes, tmp_path):
    assert check(common(FP / bam, genotypes), tmp_path) == "equal"


@pytest.mark.parametrize("sample", ["P0", "P1", "P2"])
@pytest.mark.parametrize("genotypes", [PEOPLE, PEOPLE_PL], ids=["gt", "pl"])
def test_vcf_input(sample, genotypes, tmp_path):
    args = common(PEOPLE_PL if genotypes == PEOPLE else PEOPLE, genotypes)
    args.append(f"OBSERVED_SAMPLE_ALIAS={sample}")
    assert check(args, tmp_path) == "equal"


PROBE_CASES = {
    "c1": [],
    "c2": ["EXPECTED_SAMPLE_ALIAS=S2"],
    "c3": ["G=swap.vcf"],
    "c4": ["IGNORE_READ_GROUPS=true"],
    "lod20": ["LOD=20"],
    "lod0": ["LOD=0"],
    "dup": ["G=dup.vcf"],
    "v1": ["I=genotypes.vcf", "OBSERVED_SAMPLE_ALIAS=S1"],
    "v3": ["I=genotypes.vcf", "OBSERVED_SAMPLE_ALIAS=S1", "G=swap.vcf"],
}


@pytest.mark.parametrize("case", sorted(PROBE_CASES))
def test_probe_cases(case, tmp_path):
    """The probes of spec-CheckFingerprint section 10 on the committed probe inputs,
    run in tests/data/fingerprint/probe as the probes ran in theirs."""
    args = {"I": "in.sam", "G": "genotypes.vcf", "H": "map.txt"}
    for extra in PROBE_CASES[case]:
        key, value = extra.split("=", 1)
        args[key] = value
    argv = [f"{k}={v}" for k, v in args.items()]
    assert check(argv, tmp_path, cwd=PROBE, label=case) == "equal"


@pytest.mark.parametrize("extra", [
    ["LOD=0"], ["LOD=3"], ["LOD=5"], ["LOD=20"], ["IGNORE_READ_GROUPS=true"],
    ["EXPECTED_SAMPLE_ALIAS=P0"], ["EXPECTED_SAMPLE_ALIAS=P1"], ["SAMPLE_ALIAS=P2"],
    ["EXPECTED_SAMPLE_ALIAS=P1", "EXIT_CODE_WHEN_NO_VALID_CHECKS=5"],
    ["EXPECTED_SAMPLE_ALIAS=S9", "EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND=7"],
], ids=lambda e: " ".join(e))
def test_options(extra, tmp_path):
    outcome = check(common(FP / "p0.bam") + extra, tmp_path)
    assert outcome == ("absent" if "S9" in " ".join(extra) else "equal")


def test_observed_alias_on_vcf(tmp_path):
    for sample in ("P0", "P2"):
        args = common(PEOPLE) + [f"OBSERVED_SAMPLE_ALIAS={sample}", "EXPECTED_SAMPLE_ALIAS=P1"]
        assert check(args, tmp_path / sample) == "equal"


def test_vcf_map(tmp_path):
    assert check(common(FP / "p0.bam", hmap=FP / "map.vcf"), tmp_path) == "equal"


def test_gz_map(tmp_path):
    assert check(common(FP / "p0.bam", hmap=FP / "map.haplotype_map.txt.gz"), tmp_path) == "equal"


def test_summary_and_detail(tmp_path):
    def outputs(side):
        return [f"S={tmp_path / side}.s", f"D={tmp_path / side}.d"]
    assert check(common(FP / "p0.bam"), tmp_path, outputs=outputs) == "equal"


def test_relative_input_path(tmp_path):
    """`sub/../p0.bam`: Picard's file URI keeps the `..`, which moves the rows."""
    work = tmp_path / "work"
    (work / "sub").mkdir(parents=True)
    shutil.copy(FP / "p0.bam", work / "p0.bam")
    for name in ("sub/../p0.bam", "p0.bam", "./p0.bam"):
        args = [f"I={name}", f"G={PEOPLE}", f"H={MAP}"]
        out = tmp_path / name.replace("/", "_")
        assert check(args, out, cwd=work) == "equal"


def test_cram(tmp_path):
    assert check(common(FP / "p0.cram") + [f"R={REF}"], tmp_path) == "equal"


def one_sample(tmp, sample):
    """people.vcf cut to `sample`: a negative LOD then prints (no empty other sample)."""
    lines = PEOPLE.read_text().splitlines()
    header = next(line for line in lines if line.startswith("#CHROM")).split("\t")
    keep = list(range(9)) + [header.index(sample)]
    out = []
    for line in lines:
        if line.startswith("##"):
            out.append(line)
        else:
            fields = line.split("\t")
            out.append("\t".join(fields[i] for i in keep))
    path = tmp / f"{sample}.vcf"
    path.write_text("\n".join(out) + "\n")
    return path


@pytest.mark.parametrize("lod", ["0", "1", "2", "3"])
@pytest.mark.parametrize("sample", ["P0", "P1"])
def test_swaps(sample, lod, tmp_path):
    """Reads of one person against one person's genotypes alone: the hom and het
    disagreements count (rg20.bam, P0's reads, against P1 gives two blocks of
    HOM_AS_OTHER_HOM in some read groups)."""
    genotypes = one_sample(tmp_path, sample)
    for bam in ("p0.bam", "p1.bam", "mix.bam", "rg20.bam"):
        args = common(FP / bam, genotypes) + [f"SAMPLE_ALIAS={sample}", f"LOD={lod}"]
        assert check(args, tmp_path / bam) == "equal"


def test_chain_tap_equals_picard(tmp_path):
    """The tap in a chain beside insert-size writes Picard's files."""
    p0 = FP / "p0.bam"
    picard = run_side("picard", common(p0), tmp_path / "picard", REPO)
    assert picard.returncode == 0, picard.stderr
    ours = subprocess.run(
        [str(BAMMETRICS), "chain", str(p0), "-o", str(tmp_path / "bammetrics"), "+",
         "check-fingerprint", "--genotypes", str(PEOPLE), "-H", str(MAP), "+", "insert-size"],
        cwd=REPO, capture_output=True, text=True)
    assert ours.returncode == 0, ours.stderr
    (tmp_path / "bammetrics.insert_size_metrics").unlink()
    compare_written(TOOL, tmp_path, "chain", SEEN)


ERRORS = {
    "norg": (common(FP / "norg.bam"), True),
    "queryname": (common(FP / "queryname.bam"), True),
    "missing_input": (common(FP / "nope.bam"), True),
    "dictionary_genotypes": (common(PROBE / "in.sam", PROBE / "badg.vcf", PROBE / "map.txt"), True),
    "dictionary_map": (common(PROBE / "in.sam", PROBE / "genotypes.vcf", PROBE / "badmap.txt"),
                       True),
    "nocontig": (common(PROBE / "in.sam", PROBE / "nocontig.vcf", PROBE / "map.txt"), False),
    "vcf_several_samples": (common(PEOPLE), True),
    "vcf_alias_missing": (common(PEOPLE) + ["OBSERVED_SAMPLE_ALIAS=Q"], True),
    "observed_with_bam": (common(FP / "p0.bam") + ["OBSERVED_SAMPLE_ALIAS=P0"], True),
    "ignore_rg_with_vcf": (common(PEOPLE) + ["OBSERVED_SAMPLE_ALIAS=P0",
                                             "IGNORE_READ_GROUPS=true"], True),
    "cram_without_reference": (common(FP / "p0.cram"), True),
    "not_found": (common(FP / "p0.bam") + ["EXPECTED_SAMPLE_ALIAS=S9"], True),
}


@pytest.mark.parametrize("name", sorted(ERRORS))
def test_errors(name, tmp_path):
    args, sentence = ERRORS[name]
    assert check(args, tmp_path, label=name, sentence=sentence) in ("fail", "absent")


@pytest.mark.parametrize("outs", [["O=P", "S=S"], [], ["S=S"]], ids=["o_and_s", "none", "s_only"])
def test_barclay_errors(outs, tmp_path):
    def outputs(side):
        return [o.replace("=", f"={tmp_path / side}.", 1) for o in outs]
    assert check(common(FP / "p0.bam"), tmp_path, outputs=outputs) == "fail"


def test_unsorted_records_fail_here(tmp_path):
    """Ruling R21: an unsorted header with records out of order. Picard runs and loses
    reads; bammetrics fails naming the record and writes nothing."""
    picard = run_side("picard", ["I=us.sam", "G=genotypes.vcf", "H=map.txt"],
                      tmp_path / "picard", PROBE)
    assert picard.returncode == 0, picard.stderr
    ours = run_side("ours", ["I=us.sam", "G=genotypes.vcf", "H=map.txt"],
                    tmp_path / "bammetrics", PROBE)
    assert ours.returncode == 1
    assert "is out of order: the input must be coordinate sorted" in ours.stderr
    assert not written(tmp_path, "bammetrics")


def test_values_are_distinct():
    """Three distinct values per column of both classes over the cases above (runs
    last: pytest keeps file order)."""
    if not SEEN:
        pytest.skip("no case ran")
    values = {}
    for _, parsed in SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                values.setdefault((parsed.metrics_class, column), set()).add(value)
    classes = {parsed.metrics_class for _, parsed in SEEN} - {None}
    assert classes == {"picard.analysis.FingerprintingSummaryMetrics",
                       "picard.analysis.FingerprintingDetailMetrics"}
    few = {key: sorted(v) for key, v in values.items() if len(v) < 3}
    assert not few, f"columns with fewer than 3 values: {few}"
