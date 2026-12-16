"""CalculateFingerprintMetrics against Picard 3.5.0 (wave W28).

Truth is Picard's own run of the same command in the same directory: the rows are
ordered by a hash of each input's file URI, which `SOURCE` prints, so both sides read one
path. Each Picard run is its own JVM through the queue (`picard_env()`); the tool keeps no
state across runs (a fresh `MersenneTwister(42)` per row).

Inputs: the fixtures of tests/data/fingerprint (make_fingerprint_fixtures.py), the W26
tier C corpus (fingerprint_inputs.py under target/fingerprint-corpus: cases 1, 2, 4, 7,
10, 18, 46, 47, 60, 64 and 68 and the people VCFs of map_main), and the known-rate mixes
of the W28 research (`mix` below: P02 with P05 at 10 percent and 0 percent on map_main).

- Both write: the exit codes equal, the metrics file cell by cell and byte for byte after
  the header lines.
- Picard fails: bammetrics fails, writes no file, and Picard's output holds its sentence
  (a bammetrics sentence where Picard throws a Java exception without one, docs/07).
"""
import random
import subprocess
import sys
from pathlib import Path

import pytest

import fingerprint_inputs as fi
from cases import BAMMETRICS
from compare import compare_written
from run_picard import picard_env

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "data"))
import make_fingerprint_fixtures as fx  # noqa: E402

TOOL = "CalculateFingerprintMetrics"
REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
MAP = FP / "map.haplotype_map.txt"
REF = FP / "ref.fa"
CRAM_REFUSAL = ("CalculateFingerprintMetrics reads no CRAM: Picard 3.5.0 never passes "
                "REFERENCE_SEQUENCE to its reader and fails with Failure getting reference "
                "bases for sequence")
EMPTY_COUNT = "has an expected count of 0 in a chi-squared test"

SEEN = []


def run_side(side, args, tmp, cwd=REPO):
    out = f"O={tmp / side}.txt"
    if side == "picard":
        cmd = ["picard", TOOL, *map(str, args), out, "VERBOSITY=ERROR", "QUIET=true"]
        env = picard_env()
    else:
        cmd = [str(BAMMETRICS), TOOL, *map(str, args), out]
        env = None
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)


def our_sentence(done):
    line = done.stderr.strip().splitlines()[0]
    return line.split(": ", 1)[1] if line.startswith("bammetrics") else line


def written(tmp, side):
    return sorted(p.name for p in tmp.glob(f"{side}*"))


def check(args, tmp, label="", sentence=None):
    """Both sides on `args` with outputs under `tmp`: "equal" or "fail". On a failure
    `sentence` (when given) is in bammetrics' error; without it bammetrics' first error
    line is in Picard's output."""
    tmp.mkdir(parents=True, exist_ok=True)
    picard = run_side("picard", args, tmp)
    ours = run_side("bammetrics", args, tmp)
    label = label or " ".join(str(a) for a in args)
    picard_files, our_files = written(tmp, "picard"), written(tmp, "bammetrics")
    assert picard.returncode == ours.returncode, (
        f"{label}: Picard exits {picard.returncode}, bammetrics {ours.returncode}:\n"
        f"{ours.stderr}\n{picard.stderr[-1500:]}")
    if picard.returncode != 0:
        assert not picard_files, f"{label}: Picard failed and wrote {picard_files}"
        assert not our_files, f"{label}: bammetrics failed and left {our_files}"
        text = our_sentence(ours)
        if sentence:
            assert sentence in text, f"{label}: bammetrics says {text!r}"
        else:
            assert text in picard.stderr, (
                f"{label}: bammetrics says {text!r}; Picard:\n{picard.stderr[-2000:]}")
        return "fail"
    compare_written(TOOL, tmp, label, SEEN)
    return "equal"


def common(*inputs, hmap=MAP):
    return [f"I={i}" for i in inputs] + [f"H={hmap}"]


BYS = ["READGROUP", "LIBRARY", "SAMPLE", "FILE"]
SETS = {
    "p0": ["p0.bam"],
    "p0_p1": ["p0.bam", "p1.bam"],
    "mix": ["mix.bam"],
    "mix_rate": ["mix_rate.bam"],
    "mix_3rg": ["mix_3rg.bam"],
    "two_samples": ["two_samples.bam"],
    "rg20": ["rg20.bam"],
    "rg_twin": ["rg_twin.bam"],
    "lanes": ["lanes.bam"],
    "nopu": ["nopu.bam"],
    "dups": ["dups.bam"],
    "deep": ["deep.bam"],
    "draw": ["draw.bam"],
    "empty_rg": ["empty_rg.bam"],
    "people": ["people.vcf"],
    "people_pl": ["people_pl.vcf.gz"],
    "bam_vcf": ["p0.bam", "people.vcf", "mix.bam"],
}
DRAW_MAP = FP / "draw.haplotype_map.txt"


@pytest.mark.parametrize("by", BYS)
@pytest.mark.parametrize("name", sorted(SETS))
def test_fixtures(name, by, tmp_path):
    hmap = DRAW_MAP if name == "draw" else MAP
    args = common(*(FP / f for f in SETS[name]), hmap=hmap) + [f"CALCULATE_BY={by}"]
    outcome = check(args, tmp_path, label=f"{name} {by}")
    # A read group's evidence and a VCF sample's genotypes merge only by sample name.
    assert outcome == ("fail" if (name, by) == ("bam_vcf", "SAMPLE") else "equal")


@pytest.fixture(scope="module")
def corpus():
    return fi.corpus()


def corpus_map(corpus, name="map_main"):
    return corpus / f"{name}.haplotype_map.txt"


def mix(out, seed, rate, a="P02", b="P05", groups=2):
    """The known-rate mix of the W28 research (`probes/metrics/probe/mix.py`): person `a`
    with `b` in `rate` of the pairs, depth 30 on map_main, `groups` read groups of sample
    MIX."""
    out = Path(out)
    seqs = fi.reference(out)
    blocks, crowd = fi.sample_people("map_main", seqs)
    rng = random.Random(seed)
    k = round(rate * 100)
    alleles = [crowd.alleles[a]] * (100 - k) + [crowd.alleles[b]] * k
    names = [f"rg{i}" for i in range(groups)]
    rgl = [f"@RG\tID:rg{i}\tSM:MIX\tLB:lib{i % 2}\tPU:pu{i}" for i in range(groups)]
    loci = [(s.chrom, s.pos) for bl in blocks for s in bl.snps]
    lines = fx.read_pairs(rng, seqs, loci, alleles, 30, fi.READ_LENGTH, fi.INSERT, names,
                          f"m{seed}_", quality="?", low_quality="+", low_rate=0.05,
                          error_rate=0.001)
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(line + "\n" for line in fi.sq_lines(seqs))
    head += "".join(line + "\n" for line in rgl)
    (out / "mix").mkdir(exist_ok=True)
    return fx.sam_to_bam(head + "".join(line + "\n" for line in lines),
                         out / "mix" / f"mix_{seed}_{k}.bam")


@pytest.fixture(scope="module")
def mixes(corpus, tmp_path_factory):
    out = tmp_path_factory.mktemp("mixes")
    fi.reference(out)
    return {seed: mix(out, seed, 0.10 if seed < 4 else 0.0) for seed in (1, 2, 3, 4)}


# The probes of the W28 research that the generators rebuild: the known-rate mixes under
# each CALCULATE_BY, the ignored options, two files merged, the people VCFs of map_main.
MIX_PROBES = {
    **{f"mix{s}": ([s], []) for s in (1, 2, 3, 4)},
    **{f"mix1_{by}": ([1], [f"CALCULATE_BY={by}"]) for by in ("SAMPLE", "FILE", "LIBRARY")},
    **{f"mix1_ns{n}": ([1], [f"NUMBER_OF_SAMPLING={n}"]) for n in ("0", "1", "5", "-3")},
    "mix1_lod0": ([1], ["GENOTYPE_LOD_THRESHOLD=0"]),
    "mix1_lod100": ([1], ["GENOTYPE_LOD_THRESHOLD=100"]),
    "mix1_tir_false": ([1], ["TEST_INPUT_READABILITY=false"]),
    "two_sample": ([1, 2], ["CALCULATE_BY=SAMPLE"]),
    "two_rg": ([1, 2], []),
}
VCF_PROBES = {
    "vcf_gt": (["P00.vcf.gz"], []),
    "vcf_pl": (["P00.pl.vcf.gz"], []),
    **{f"vcf_multi_{by}": (["multi.vcf.gz"], [f"CALCULATE_BY={by}"]) for by in BYS},
}


@pytest.mark.parametrize("name", sorted(MIX_PROBES))
def test_probe_cases(name, corpus, mixes, tmp_path):
    seeds, extra = MIX_PROBES[name]
    args = common(*(mixes[s] for s in seeds), hmap=corpus_map(corpus)) + extra
    assert check(args, tmp_path, label=name) == "equal"


@pytest.mark.parametrize("name", sorted(VCF_PROBES))
def test_vcf_probe_cases(name, corpus, tmp_path):
    files, extra = VCF_PROBES[name]
    people = corpus / "people" / "map_main"
    args = common(*(people / f for f in files), hmap=corpus_map(corpus)) + extra
    assert check(args, tmp_path, label=name) == "equal"


def one_record_vcfs(corpus, out):
    """The one- and two-record VCFs of the research probes, on the first two SNPs of
    map_main (REF the reference base): a het, a hom and both."""
    seqs = fi.reference(corpus)
    blocks, _ = fi.sample_people("map_main", seqs)
    order = {name: i for i, (name, _) in enumerate(fi.CONTIGS)}
    snps = sorted((s for b in blocks for s in b.snps), key=lambda s: (order[s.chrom], s.pos))[:2]
    head = ("##fileformat=VCFv4.2\n"
            + "".join(f"##contig=<ID={name},length={length}>\n" for name, length in fi.CONTIGS)
            + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            + '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n'
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP00\n")

    def line(snp, gt, pl):
        ref = seqs[snp.chrom][snp.pos - 1].upper()
        alt = snp.allele2 if snp.allele1 == ref else snp.allele1
        return f"{snp.chrom}\t{snp.pos}\t{snp.name}\t{ref}\t{alt}\t50\tPASS\t.\tGT:PL\t{gt}:{pl}\n"
    files = {
        "one_het.vcf": head + line(snps[0], "0/1", "30,0,30"),
        "one_hom.vcf": head + line(snps[1], "1/1", "40,20,0"),
        "two.vcf": head + line(snps[0], "0/1", "30,0,30") + line(snps[1], "1/1", "50,10,0"),
    }
    out.mkdir(parents=True, exist_ok=True)
    for name, text in files.items():
        (out / name).write_text(text)
    return [out / name for name in files]


def test_one_record_vcfs(corpus, tmp_path):
    """The NaN branch (`?` for the hom p-value of one het), `-0` cross entropies."""
    for vcf in one_record_vcfs(corpus, tmp_path / "in"):
        args = common(vcf, hmap=corpus_map(corpus))
        assert check(args, tmp_path / vcf.stem, label=vcf.name) == "equal"


TIER_C = (1, 2, 4, 7, 10, 18, 46, 47, 60, 64, 68)


@pytest.mark.parametrize("seed", TIER_C)
def test_tier_c_cases(seed, corpus, tmp_path):
    """The W26 tier C cases (same, other, twin and 50/50 mixes; p of 0 and log10 down to
    -13 among them), each under the four CALCULATE_BY."""
    bam = corpus / "cases" / f"case_{seed}.bam"
    hmap = corpus_map(corpus, fi.plan(seed).map)
    for by in BYS:
        args = common(bam, hmap=hmap) + [f"CALCULATE_BY={by}"]
        assert check(args, tmp_path / by, label=f"case {seed} {by}") == "equal"


OPTIONS = [
    ["NUMBER_OF_SAMPLING=0"], ["NUMBER_OF_SAMPLING=1"], ["NUMBER_OF_SAMPLING=+5"],
    ["NUMBER_OF_SAMPLING=-3"], ["GENOTYPE_LOD_THRESHOLD=0"], ["GENOTYPE_LOD_THRESHOLD=1d"],
    ["GENOTYPE_LOD_THRESHOLD=Infinity"], ["TEST_INPUT_READABILITY=false"],
    ["TEST_INPUT_READABILITY=true"], ["VALIDATION_STRINGENCY=LENIENT"],
    ["VALIDATION_STRINGENCY=SILENT"],
]


@pytest.mark.parametrize("extra", OPTIONS, ids=lambda e: "+".join(e)[:60])
def test_options(extra, tmp_path):
    args = common(FP / "p0.bam", FP / "p1.bam", FP / "mix_3rg.bam") + extra
    assert check(args, tmp_path) == "equal"


def test_lenient_read_group_without_sm(tmp_path):
    """Under LENIENT and SILENT a read group without SM gets a row with an empty sample,
    as in Picard; STRICT fails with htsjdk's sentence."""
    for stringency in ("LENIENT", "SILENT"):
        for by in ("READGROUP", "SAMPLE"):
            args = common(FP / "nosm.bam") + [f"VALIDATION_STRINGENCY={stringency}",
                                              f"CALCULATE_BY={by}"]
            assert check(args, tmp_path / f"{stringency}_{by}") == "equal"
    assert check(common(FP / "nosm.bam"), tmp_path / "strict",
                 sentence="Error parsing SAM header. @RG line missing SM tag.") == "fail"


def maf0_all(tmp):
    path = tmp / "maf0_all.haplotype_map.txt"
    if not tmp.is_dir():
        return path
    path.write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\tM5:45cf6d7380b910e1541ebad795fe3e49\n"
        "#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\n"
        "chr1\t2427\tmf0\tT\tA\t0.0\nchr1\t10529\tmf1\tA\tC\t0.0\n")
    return path


def errors(tmp):
    return {
        "missing_input": (common(FP / "nope.bam"), None),
        "missing_map": (common(FP / "p0.bam", hmap=FP / "nope.txt"), None),
        "bad_by": (common(FP / "p0.bam") + ["CALCULATE_BY=sample"], None),
        "bad_by_first": (common(FP / "p0.bam") + ["CALCULATE_BY=PU", "NUMBER_OF_SAMPLING=x"],
                         None),
        "bad_number": (common(FP / "p0.bam") + ["NUMBER_OF_SAMPLING=abc"], None),
        "bad_number_big": (common(FP / "p0.bam") + ["NUMBER_OF_SAMPLING=99999999999"], None),
        "bad_lod": (common(FP / "p0.bam") + ["GENOTYPE_LOD_THRESHOLD=x",
                                             "NUMBER_OF_SAMPLING=abc"], None),
        "empty_sample": (common(FP / "empty_people.vcf"), EMPTY_COUNT),
        "maf0_all": (common(FP / "p0.bam", hmap=maf0_all(tmp)), EMPTY_COUNT),
        "mixed_kinds": (common(FP / "p0.bam", FP / "people.vcf") + ["CALCULATE_BY=SAMPLE"],
                        "Can only merge HaplotypeProbabilities of same class."),
        "cram": (common(FP / "p0.cram") + [f"R={REF}"], CRAM_REFUSAL),
        "cram_no_reference": (common(FP / "p0.cram"), CRAM_REFUSAL),
        "no_read_group": (common(FP / "norg.bam"), None),
        "no_read_group_lenient": (common(FP / "norg.bam") + ["VALIDATION_STRINGENCY=LENIENT"],
                                  None),
        "queryname": (common(FP / "queryname.bam"), None),
        "list_file": (common(FP / "inputs.list"), "inputs.list"),
        # Picard's parser sets a primitive field to null: the reflection error.
        "null_number": (common(FP / "p0.bam") + ["NUMBER_OF_SAMPLING=null"], None),
        "null_lod": (common(FP / "p0.bam") + ["GENOTYPE_LOD_THRESHOLD=null"], None),
        "null_readability": (common(FP / "p0.bam") + ["TEST_INPUT_READABILITY=null"], None),
        # Picard takes a null CALCULATE_BY and fails with a NullPointerException.
        "null_by": (common(FP / "p0.bam") + ["CALCULATE_BY=null"], "CALCULATE_BY=null"),
    }


ERROR_NAMES = sorted(errors(Path("/nonexistent")))


@pytest.mark.parametrize("name", ERROR_NAMES)
def test_errors(name, tmp_path):
    args, sentence = errors(tmp_path)[name]
    assert check(args, tmp_path / "out", label=name, sentence=sentence) == "fail"


def test_no_input(tmp_path):
    """`INPUT=null` clears the list: both write the header lines and three line ends."""
    args = ["INPUT=null", f"H={MAP}"]
    tmp_path.mkdir(exist_ok=True)
    picard = run_side("picard", args, tmp_path)
    ours = run_side("bammetrics", args, tmp_path)
    assert picard.returncode == ours.returncode == 0, ours.stderr
    tail = [(tmp_path / f"{side}.txt").read_text().split("# Started on")[1].split("\n", 1)[1]
            for side in ("picard", "bammetrics")]
    assert tail[0] == tail[1] == "\n\n\n"


def test_chain_tap_equals_picard(tmp_path):
    """The tap in a chain beside insert-size writes Picard's rows; SOURCE names the chain
    source, which both read at one path."""
    p0 = FP / "mix_3rg.bam"
    for by in ("READGROUP", "SAMPLE"):
        tmp = tmp_path / by
        tmp.mkdir()
        picard = run_side("picard", common(p0) + [f"CALCULATE_BY={by}"], tmp)
        assert picard.returncode == 0, picard.stderr
        ours = subprocess.run(
            [str(BAMMETRICS), "chain", str(p0), "-o", str(tmp / "c"), "+",
             "calculate-fingerprint", "-H", str(MAP), "--calculate-by", by, "+",
             "insert-size"], cwd=REPO, capture_output=True, text=True)
        assert ours.returncode == 0, ours.stderr
        (tmp / "c.fingerprint_metrics").rename(tmp / "bammetrics.txt")
        (tmp / "c.insert_size_metrics").unlink()
        compare_written(TOOL, tmp, f"chain {by}", SEEN)


def test_values_are_distinct():
    """Three distinct values per numeric column of FingerprintMetrics over the cases
    above (runs last: pytest keeps file order)."""
    if not SEEN:
        pytest.skip("no case ran")
    values = {}
    for _, parsed in SEEN:
        for row in parsed.rows:
            for column, value in row.items():
                values.setdefault((parsed.metrics_class, column), set()).add(value)
    few = {key: sorted(v) for key, v in values.items()
           if key[0] == "picard.fingerprint.FingerprintMetrics"
           and key[1] not in ("SAMPLE_ALIAS", "SOURCE", "INFO") and len(v) < 3}
    assert not few, f"columns with fewer than 3 values: {few}"
