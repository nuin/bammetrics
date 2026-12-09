"""CrosscheckFingerprints against Picard 3.5.0 (wave W27).

Truth is Picard's own run of the same command in the same directory: the rows are
ordered by a hash of each input's file URI, and print it, so both sides read one path.
Inputs: the fixtures of tests/data/fingerprint (make_fingerprint_fixtures.py: p0, p1,
mix, rg20, lanes, nopu, empty_rg, dups, nosm, norg and the unindexed p0 copy, people.vcf
and people_pl.vcf.gz, the two-column maps and inputs.list) and the W26 tier C corpus
(fingerprint_inputs.py under target/fingerprint-corpus) for the probes of the W27
research (cases of map_main, the people VCFs of map_main).

- Both write (exit 0, or EXIT_CODE_WHEN_MISMATCH after the files): the exit codes equal,
  the metrics file cell by cell and byte for byte after the header lines, the matrix
  byte for byte.
- Every LOD 0: both exit EXIT_CODE_WHEN_NO_VALID_CHECKS and neither writes a file.
- Picard fails: bammetrics fails, writes no file, and Picard's output holds its sentence
  (a bammetrics sentence where Picard throws a Java exception, docs/07).
"""
import subprocess
from pathlib import Path

import pytest

import fingerprint_inputs as fi
from cases import BAMMETRICS
from compare import compare_written
from run_picard import picard_env

TOOL = "CrosscheckFingerprints"
REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
REF = REPO / "tests" / "data" / "ref_100k.fa"
MAP = FP / "map.haplotype_map.txt"
PEOPLE = FP / "people.vcf"
PEOPLE_PL = FP / "people_pl.vcf.gz"

SEEN = []


def run_side(side, args, tmp, cwd, matrix):
    outs = [f"O={tmp / side}.txt"] + ([f"MO={tmp / side}.matrix"] if matrix else [])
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


def check(args, tmp, cwd=REPO, label="", sentence=True, matrix=None):
    """Both sides on `args` with outputs under `tmp`: "equal", "absent" (both exit with
    no file) or "fail". `matrix` None adds MATRIX_OUTPUT unless SECOND_INPUT is given.
    `sentence` False skips the error text (a Picard exception with no sentence)."""
    tmp.mkdir(parents=True, exist_ok=True)
    if matrix is None:
        matrix = not any(str(a).startswith("SI=") for a in args)
    picard = run_side("picard", args, tmp, cwd, matrix)
    ours = run_side("bammetrics", args, tmp, cwd, matrix)
    label = label or " ".join(str(a) for a in args)
    picard_files, our_files = written(tmp, "picard"), written(tmp, "bammetrics")
    if not picard_files:
        assert picard.returncode != 0, f"{label}: Picard wrote nothing and exits 0"
        assert ours.returncode != 0, f"{label}: Picard exits {picard.returncode}, bammetrics 0"
        assert not our_files, f"{label}: bammetrics left {our_files}"
        if picard.returncode == ours.returncode and not ours.stderr.strip():
            return "absent"
        if sentence:
            text = our_sentence(ours)
            assert text in picard.stderr, (
                f"{label}: bammetrics says {text!r}; Picard:\n{picard.stderr[-2000:]}")
        return "fail"
    assert picard.returncode == ours.returncode, (
        f"{label}: Picard exits {picard.returncode}, bammetrics {ours.returncode}:\n"
        f"{ours.stderr}")
    compare_written(TOOL, tmp, label, SEEN)
    return "equal"


def common(*inputs, hmap=MAP):
    return [f"I={i}" for i in inputs] + [f"H={hmap}"]


BYS = ["READGROUP", "LIBRARY", "SAMPLE", "FILE"]
SETS = {
    "p0": ["p0.bam"],
    "p0_p1": ["p0.bam", "p1.bam"],
    "p0_p1_mix": ["p0.bam", "p1.bam", "mix.bam"],
    "rg20": ["rg20.bam"],
    "lanes": ["lanes.bam"],
    "nopu": ["nopu.bam", "p1.bam"],
    "people": ["people.vcf"],
    "vcfs": ["people.vcf", "people_pl.vcf.gz"],
    "mixed": ["p0.bam", "people.vcf", "mix.bam"],
    "empty": ["empty_rg.bam", "p0.bam"],
    "list": ["inputs.list"],
}


@pytest.mark.parametrize("by", BYS)
@pytest.mark.parametrize("name", sorted(SETS))
def test_fixtures(name, by, tmp_path):
    args = common(*(FP / f for f in SETS[name])) + [f"CROSSCHECK_BY={by}"]
    assert check(args, tmp_path, label=f"{name} {by}") == "equal"


# The probes of the W27 research on the tier C corpus (cases of map_main): sets of 1, 2
# and 3 libraries per file, the values, the bands and the VCF and SECOND_INPUT forms.
PROBES = {
    **{f"{s}_{by}": (seeds, [f"CROSSCHECK_BY={by}"])
       for s, seeds in {"L1": [1, 8, 34], "L2": [7, 11, 17], "L3": [3, 14, 20, 54]}.items()
       for by in BYS},
    "neg_effect": ([1, 7], ["CROSSCHECK_BY=SAMPLE", "MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK=-1"]),
    "loh0": ([1, 7], ["CROSSCHECK_BY=SAMPLE", "LOSS_OF_HET_RATE=0"]),
    "loh1": ([1, 7], ["CROSSCHECK_BY=SAMPLE", "LOSS_OF_HET_RATE=1"]),
    "ger": ([1, 7], ["GENOTYPING_ERROR_RATE=0.4"]),
    "notumor": ([3], ["CALCULATE_TUMOR_AWARE_RESULTS=false"]),
    "bigeffect": ([1, 14], ["CROSSCHECK_BY=SAMPLE", "MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK=40"]),
    "expect_all": ([1, 7], ["CROSSCHECK_BY=SAMPLE", "EXPECT_ALL_GROUPS_TO_MATCH=true",
                            "EXIT_CODE_WHEN_MISMATCH=7"]),
    "errors_only": ([1, 7, 20], ["CROSSCHECK_BY=SAMPLE", "OUTPUT_ERRORS_ONLY=true",
                                 "EXPECT_ALL_GROUPS_TO_MATCH=true"]),
    "inconclusive": ([36, 40], ["CROSSCHECK_BY=SAMPLE", "LOD_THRESHOLD=-50"]),
    "lod_pos": ([1, 20], ["CROSSCHECK_BY=SAMPLE", "LOD_THRESHOLD=5"]),
    "matrix_errors_only": ([1, 7], ["CROSSCHECK_BY=SAMPLE", "OUTPUT_ERRORS_ONLY=true"]),
    "threads_4": ([1, 7, 3, 14, 20], ["CROSSCHECK_BY=LIBRARY", "NUM_THREADS=4"]),
}
VCF_PROBES = {
    "vcf_SAMPLE": (["multi.vcf.gz"], ["CROSSCHECK_BY=SAMPLE"]),
    "vcf_RG": (["multi.pl.vcf.gz"], []),
    "vcf_LIB": (["P00.vcf.gz", "P01.pl.vcf.gz"], ["CROSSCHECK_BY=LIBRARY"]),
    "vcf_FILE": (["P00.vcf.gz", "P10.vcf.gz", "multi.vcf.gz"], ["CROSSCHECK_BY=FILE"]),
}
SI_PROBES = {
    "si_same": ([1, 7, 3], ["multi.vcf.gz"], []),
    "si_same_missing": ([1, 7], ["P02.vcf.gz"], []),
    "si_all": ([1, 7], ["P02.vcf.gz", "P05.pl.vcf.gz"],
               ["CROSSCHECK_MODE=CHECK_ALL_OTHERS", "CROSSCHECK_BY=LIBRARY"]),
    "si_all_rg": ([3], ["P03.vcf.gz"], ["CROSSCHECK_MODE=CHECK_ALL_OTHERS"]),
    "si_errors_only": ([1, 7], ["P02.vcf.gz"], ["OUTPUT_ERRORS_ONLY=true"]),
}


@pytest.fixture(scope="module")
def corpus():
    return fi.corpus()


def corpus_map(corpus):
    return corpus / "map_main.haplotype_map.txt"


@pytest.mark.parametrize("name", sorted(PROBES))
def test_probe_cases(name, corpus, tmp_path):
    seeds, extra = PROBES[name]
    args = common(*(corpus / "cases" / f"case_{s}.bam" for s in seeds),
                  hmap=corpus_map(corpus)) + extra
    assert check(args, tmp_path, label=name) in ("equal", "absent")


@pytest.mark.parametrize("name", sorted(VCF_PROBES))
def test_vcf_probe_cases(name, corpus, tmp_path):
    files, extra = VCF_PROBES[name]
    people = corpus / "people" / "map_main"
    args = common(*(people / f for f in files), hmap=corpus_map(corpus)) + extra
    assert check(args, tmp_path, label=name) == "equal"


@pytest.mark.parametrize("name", sorted(SI_PROBES))
def test_second_input(name, corpus, tmp_path):
    seeds, seconds, extra = SI_PROBES[name]
    people = corpus / "people" / "map_main"
    args = (common(*(corpus / "cases" / f"case_{s}.bam" for s in seeds),
                   hmap=corpus_map(corpus))
            + [f"SI={people / f}" for f in seconds] + extra)
    assert check(args, tmp_path, label=name) in ("equal", "absent")


def test_second_input_maps_and_header_only(tmp_path):
    """SECOND_INPUT_SAMPLE_MAP renames the second side; a header-only VCF as SECOND_INPUT
    in both modes."""
    smap = tmp_path / "sism.tsv"
    smap.write_text("P0\tQ0\n")
    args = common(FP / "p0.bam", FP / "p1.bam") + [f"SI={PEOPLE}",
                                                   f"SECOND_INPUT_SAMPLE_MAP={smap}"]
    assert check(args, tmp_path / "sism") == "equal"
    header_only = tmp_path / "header_only.vcf"
    header_only.write_text("".join(
        line for line in PEOPLE.read_text().splitlines(keepends=True) if line.startswith("#")))
    for mode in ("CHECK_SAME_SAMPLE", "CHECK_ALL_OTHERS"):
        args = common(FP / "p0.bam") + [f"SI={header_only}", f"CROSSCHECK_MODE={mode}"]
        assert check(args, tmp_path / mode, label=f"header-only SI {mode}") in ("equal", "absent")


OPTIONS = [
    ["LOD_THRESHOLD=-5"], ["LOD_THRESHOLD=2.5"],
    ["LOSS_OF_HET_RATE=0.1"], ["LOSS_OF_HET_RATE=0.9"],
    ["MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK=1"], ["MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK=10"],
    ["CALCULATE_TUMOR_AWARE_RESULTS=false"], ["CALCULATE_TUMOR_AWARE_RESULTS=true"],
    ["ALLOW_DUPLICATE_READS=true"], ["ALLOW_DUPLICATE_READS=false"],
    ["OUTPUT_ERRORS_ONLY=true", "EXPECT_ALL_GROUPS_TO_MATCH=true"], ["OUTPUT_ERRORS_ONLY=false"],
    ["EXPECT_ALL_GROUPS_TO_MATCH=true"], ["EXPECT_ALL_GROUPS_TO_MATCH=false"],
    ["EXIT_CODE_WHEN_MISMATCH=3", "EXPECT_ALL_GROUPS_TO_MATCH=true"],
    ["EXIT_CODE_WHEN_MISMATCH=300", "EXPECT_ALL_GROUPS_TO_MATCH=true"],
    ["NUM_THREADS=1"], ["NUM_THREADS=3"],
    ["GENOTYPING_ERROR_RATE=0.2"], ["TEST_INPUT_READABILITY=false"],
    ["REQUIRE_INDEX_FILES=true"], ["REQUIRE_INDEX_FILES=false"],
    [f"INPUT_SAMPLE_MAP={FP / 'sample_map.tsv'}"],
    [f"SAMPLE_INDIVIDUAL_MAP={FP / 'individual_map.tsv'}"],
    ["VALIDATION_STRINGENCY=LENIENT"], ["VALIDATION_STRINGENCY=SILENT"],
]


@pytest.mark.parametrize("extra", OPTIONS, ids=lambda e: "+".join(e).rsplit("/", 1)[-1][:60])
def test_options(extra, tmp_path):
    args = common(FP / "p0.bam", FP / "p1.bam", FP / "mix.bam") + extra
    assert check(args, tmp_path) == "equal"


def test_input_sample_file_map(tmp_path):
    fmap = tmp_path / "isfm.tsv"
    fmap.write_text(f"PX\t{FP / 'p1.bam'}\n")
    args = common(FP / "p0.bam", FP / "p1.bam") + [f"SI={PEOPLE}",
                                                   f"INPUT_SAMPLE_FILE_MAP={fmap}"]
    assert check(args, tmp_path) == "equal"


def test_lenient_unknown_rg(tmp_path):
    for stringency in ("LENIENT", "SILENT"):
        args = common(FP / "norg.bam", FP / "p1.bam") + [f"VALIDATION_STRINGENCY={stringency}"]
        assert check(args, tmp_path / stringency) == "equal"
    assert check(common(FP / "norg.bam"), tmp_path / "strict") == "fail"


def test_allow_duplicates(tmp_path):
    for allow in ("true", "false"):
        args = common(FP / "dups.bam", FP / "p1.bam") + [f"ALLOW_DUPLICATE_READS={allow}"]
        assert check(args, tmp_path / allow) in ("equal", "absent")


def test_cram(tmp_path):
    args = common(FP / "p0.cram", FP / "p1.bam") + [f"R={REF}", "CROSSCHECK_BY=SAMPLE"]
    assert check(args, tmp_path) == "equal"


def test_index_map(tmp_path):
    """The map's first column names the input as given (a relative path from the
    repository root); an absolute INPUT is another Path, so its entry is not found."""
    relative = "tests/data/fingerprint/p0_noidx.bam"
    args = common(relative) + ["REQUIRE_INDEX_FILES=true",
                               f"INPUT_INDEX_MAP={FP / 'index_map.tsv'}"]
    assert check(args, tmp_path / "relative") == "equal"
    args = common(FP / "p0_noidx.bam") + ["REQUIRE_INDEX_FILES=true",
                                           f"INPUT_INDEX_MAP={FP / 'index_map.tsv'}"]
    assert check(args, tmp_path / "absolute") == "fail"


def test_test_input_readability_false(tmp_path):
    """Ruling R21: a missing input with TEST_INPUT_READABILITY=false fails at its open.
    Picard prints the JDK's FileNotFoundException; bammetrics htsjdk's sentence."""
    args = common(FP / "p0.bam", tmp_path / "nope.bam") + ["TEST_INPUT_READABILITY=false"]
    assert check(args, tmp_path / "out", sentence=False) == "fail"


ERRORS = {
    "missing_input": (common(FP / "nope.bam"), True),
    "missing_map": (common(FP / "p0.bam", hmap=FP / "nope.txt"), True),
    "cram_without_reference": (common(FP / "p0.cram"), True),
    "bad_by": (common(FP / "p0.bam") + ["CROSSCHECK_BY=PU"], True),
    "bad_mode": (common(FP / "p0.bam") + ["CROSSCHECK_MODE=BOGUS"], True),
    "mo_with_si": (common(FP / "p0.bam") + [f"SI={PEOPLE}"], True),
    "map_mutex": (common(FP / "p0.bam") + [f"INPUT_SAMPLE_MAP={FP / 'sample_map.tsv'}",
                                           f"INPUT_SAMPLE_FILE_MAP={FP / 'sample_file_map.tsv'}"],
                  True),
    "threads_zero": (common(FP / "p0.bam") + ["NUM_THREADS=0"], False),
    "threads_negative": (common(FP / "p0.bam") + ["NUM_THREADS=-2"], False),
    "sample_map_short": (common(FP / "p0.bam")
                         + [f"INPUT_SAMPLE_MAP={FP / 'sample_map_short.tsv'}"], True),
    "sample_map_dup": (common(FP / "p0.bam")
                       + [f"INPUT_SAMPLE_MAP={FP / 'sample_map_dup.tsv'}"], True),
    "sample_map_collide": (common(FP / "p0.bam", FP / "p1.bam")
                           + [f"INPUT_SAMPLE_MAP={FP / 'sample_map_collide.tsv'}"], True),
    "require_index": (common(FP / "p0_noidx.bam") + ["REQUIRE_INDEX_FILES=true"], True),
    "require_index_vcf": (common(PEOPLE) + ["REQUIRE_INDEX_FILES=true"], True),
    "no_sm": (common(FP / "nosm.bam"), True),
    "no_sm_lenient": (common(FP / "nosm.bam") + ["VALIDATION_STRINGENCY=LENIENT"], False),
    "no_read_group": (common(FP / "norg.bam"), True),
    "queryname": (common(FP / "queryname.bam"), True),
    "no_valid_checks": (common(FP / "empty_rg.bam") + ["EXIT_CODE_WHEN_NO_VALID_CHECKS=9"],
                        True),
}


@pytest.mark.parametrize("name", sorted(ERRORS))
def test_errors(name, tmp_path):
    args, sentence = ERRORS[name]
    matrix = True if name == "mo_with_si" else None
    assert check(args, tmp_path, label=name, sentence=sentence,
                 matrix=matrix) in ("fail", "absent")


def test_chain_tap_equals_picard(tmp_path):
    """The tap in a chain beside insert-size writes Picard's files."""
    p0 = FP / "p0.bam"
    picard = run_side("picard", common(p0), tmp_path, REPO, True)
    assert picard.returncode == 0, picard.stderr
    ours = subprocess.run(
        [str(BAMMETRICS), "chain", str(p0), "-o", str(tmp_path / "c"), "+",
         "crosscheck-fingerprints", "-H", str(MAP), "--matrix-output",
         str(tmp_path / "bammetrics.matrix"), "+", "insert-size"],
        cwd=REPO, capture_output=True, text=True)
    assert ours.returncode == 0, ours.stderr
    (tmp_path / "c.crosscheck_metrics").rename(tmp_path / "bammetrics.txt")
    (tmp_path / "c.insert_size_metrics").unlink()
    compare_written(TOOL, tmp_path, "chain", SEEN)


def test_values_are_distinct():
    """Three distinct values per column of CrosscheckMetric over the cases above (runs
    last: pytest keeps file order)."""
    if not SEEN:
        pytest.skip("no case ran")
    values = {}
    for _, parsed in SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                values.setdefault((parsed.metrics_class, column), set()).add(value)
    few = {key: sorted(v) for key, v in values.items()
           if key[0] == "picard.fingerprint.CrosscheckMetric" and len(v) < 3}
    assert not few, f"columns with fewer than 3 values: {few}"
