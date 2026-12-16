"""ExtractFingerprint, IdentifyContaminant and CalculateFingerprintMetrics against Picard 3.5.0,
oracle tier C (wave W28, ruling R25): the exit criterion of docs/07 row W28.

Inputs are contamination_inputs.py: 50 mixes (seeds 2801 to 2850) of a main person and a
contaminant at a known rate (0 to 0.5), 1 to 3 read groups of one sample, 30 to 250 pairs per
locus, five runs per seed (250 in all, `ci.run_args`): ExtractFingerprint at the planted C,
ExtractFingerprint with EXTRACT_CONTAMINATION, IdentifyContaminant, IdentifyContaminant with
EXTRACT_CONTAMINATED and CalculateFingerprintMetrics under a CALCULATE_BY cycled by seed;
LOCUS_MAX_READS, SAMPLE_ALIAS, a wrong C and EXTRACT_NON_REPRESENTATIVES_TOO vary by seed.

`FingerprintChecker.random` is one `Random(42)` per JVM, so each batch is run with
`--reset-fingerprint-random` (`PicardBatch.java`): a line draws its sublists as a single
Picard run does, which bammetrics reproduces. `test_batch_reset` proves that first.

Gates (R25):
- a. `test_draw_fixture`: the 28-SNP `draw.bam` at LOCUS_MAX_READS 0, 1, 7, 10 and 50
  (ExtractFingerprint) and 10 (IdentifyContaminant), every record equal;
- b. `test_batch_reset`: two identical sampled lines of one batch give equal VCFs, both equal
  to a single run;
- c. `test_mixes_50_seeds`: exit codes equal in all 250 runs, every VCF equal apart from
  `##fileDate`, every metrics cell and row equal as printed, an index beside each VCF;
- d. `test_draws_happened`: 40 of 50 seeds hold a locus above ExtractFingerprint's cap and 20
  above IdentifyContaminant's, counted from the generator's reads per locus;
- e. `test_contaminant_recovered`: planted truth, no Picard;
- f. `test_metrics_branches`: the rescale, plain, NaN and zero p-value branches of the
  chi-squared test are all reached.
"""
import subprocess
from collections import Counter
from pathlib import Path

import pytest

import contamination_inputs as ci
import fingerprint_inputs as fi
from cases import BAMMETRICS
from compare import (compare_fingerprint_vcf, diff_metrics, lowest_pl_genotypes, vcf_lines,
                     vcf_records)
from conftest import RESULTS
from picard_metrics import parse_picard_metrics
from run_picard import picard_batch, picard_env

REPO = Path(__file__).resolve().parents[2]
FP = REPO / "tests" / "data" / "fingerprint"
EXTRACT = "picard.fingerprint.ExtractFingerprint"
IDENTIFY = "picard.fingerprint.IdentifyContaminant"
METRICS = "picard.fingerprint.CalculateFingerprintMetrics"
DEFAULT_CAP = {EXTRACT: 50, IDENTIFY: 200}
SEEDS_ABOVE_EXTRACT_CAP = 40
SEEDS_ABOVE_IDENTIFY_CAP = 20
CONTAMINANT_AT_LEAST = 0.75
MAIN_AT_LEAST = 0.95
RECOVERY_RATES = (0.2, 0.3)
QUIET = ["VERBOSITY=ERROR", "QUIET=true"]


def short(tool):
    return tool.rsplit(".", 1)[1]


def suffix_of(tool):
    return ".txt" if tool == METRICS else ".vcf"


def index_of(vcf):
    return vcf.with_name(vcf.name + (".tbi" if vcf.name.endswith((".gz", ".bgz")) else ".idx"))


def run_mixes(runs, tmp_path):
    """Every run through Picard (one JVM, the sampling `Random` reset before each line) and
    through bammetrics. Returns a list of dicts: `run`, `picard` and `ours` output paths,
    both exit codes, bammetrics' stderr."""
    (tmp_path / "picard").mkdir()
    (tmp_path / "ours").mkdir()
    paths = [(tmp_path / "picard" / f"{r.name}{suffix_of(r.tool)}",
              tmp_path / "ours" / f"{r.name}{suffix_of(r.tool)}") for r in runs]
    lines = [[r.tool, *r.args, f"O={p}", *QUIET] for r, (p, _) in zip(runs, paths)]
    codes = picard_batch(lines, tmp_path, reset_fingerprint_random=True)
    done = []
    for r, (p, o), code in zip(runs, paths, codes):
        ours = subprocess.run([str(BAMMETRICS), short(r.tool), *r.args, f"O={o}"],
                              capture_output=True, text=True)
        done.append({"run": r, "picard": p, "ours": o, "picard_code": code,
                     "ours_code": ours.returncode, "stderr": ours.stderr})
    return done


def judge(result):
    """Problems of one run: exit codes, files and cells."""
    name, p, o = result["run"].name, result["picard"], result["ours"]
    if result["picard_code"] != result["ours_code"]:
        return [f"{name}: exit Picard {result['picard_code']}, bammetrics "
                f"{result['ours_code']}: {result['stderr'][-200:]}"]
    if result["picard_code"] != 0:
        return [f"{name}: bammetrics left {f.name} after a failure"
                for f in (o, index_of(o)) if f.exists()]
    if p.exists() != o.exists():
        return [f"{name}: file on one side only (Picard {p.exists()}, bammetrics {o.exists()})"]
    if result["run"].tool == METRICS:
        return [f"{name}: {line}"
                for line in diff_metrics(parse_picard_metrics(p), parse_picard_metrics(o))]
    problems = []
    try:
        compare_fingerprint_vcf(p, o)
    except AssertionError as e:
        problems.append(f"{name}: {e}")
    for f in (p, o):
        if not index_of(f).is_file():
            problems.append(f"{name}: no {index_of(f).name} beside {f.parent.name}/{f.name}")
    return problems


@pytest.fixture(scope="module")
def corpus():
    return ci.corpus()


@pytest.fixture(scope="module")
def runs(corpus):
    made = ci.runs(corpus)
    assert len(made) == 250
    return made


@pytest.fixture(scope="module")
def results(runs, tmp_path_factory):
    return run_mixes(runs, tmp_path_factory.mktemp("mixes"))


@pytest.fixture(scope="module")
def mixes(runs):
    return {r.mix.bam: r.mix for r in runs}


def draw_line(tool, cap, out):
    return [tool, f"I={FP / 'draw.bam'}", f"H={FP / 'draw.haplotype_map.txt'}",
            f"R={FP / 'ref.fa'}", f"LOCUS_MAX_READS={cap}", f"O={out}", *QUIET]


def ours_line(tool, cap, out):
    return [str(BAMMETRICS), short(tool), *draw_line(tool, cap, out)[1:-2]]


def test_batch_reset(tmp_path):
    """R25 b: two identical sampled lines in one batch give equal VCFs, and both equal a
    single run through `picard_env()` (a fresh JVM). Without the reset the second line would
    continue the first's `Random` stream. The gate of the 50 seeds cannot hold otherwise."""
    outs = [tmp_path / f"batch{k}.vcf" for k in (0, 1)]
    codes = picard_batch([draw_line(EXTRACT, 10, o) for o in outs], tmp_path,
                         reset_fingerprint_random=True)
    assert codes == [0, 0]
    single = tmp_path / "single.vcf"
    done = subprocess.run(["picard", *short(EXTRACT).split(), *draw_line(EXTRACT, 10, single)[1:]],
                          env=picard_env(), cwd=REPO, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-1000:]
    compare_fingerprint_vcf(outs[0], outs[1])
    compare_fingerprint_vcf(single, outs[0])
    compare_fingerprint_vcf(single, outs[1])
    RESULTS.append(("Seeded fingerprint batch reset", 3, 3, "two lines of one JVM equal a "
                    "single run"))


@pytest.mark.parametrize("tool,cap", [(EXTRACT, c) for c in ci.DRAW_CAPS] + [(IDENTIFY, 10)])
def test_draw_fixture(tool, cap, tmp_path):
    """R25 a: each cap of the 28-SNP draw fixture, one JVM line and one bammetrics run."""
    picard_out, ours_out = tmp_path / "picard.vcf", tmp_path / "ours.vcf"
    assert picard_batch([draw_line(tool, cap, picard_out)], tmp_path,
                        reset_fingerprint_random=True) == [0]
    done = subprocess.run(ours_line(tool, cap, ours_out), capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-1000:]
    compare_fingerprint_vcf(picard_out, ours_out)
    assert index_of(ours_out).is_file() and index_of(picard_out).is_file()
    assert len(vcf_records(vcf_lines(ours_out))) == 28


def test_mixes_50_seeds(results):
    """R25 c: 250 runs, exit codes equal, VCFs equal apart from `##fileDate`, metrics equal
    as printed."""
    assert len(results) == 250
    problems = [p for r in results for p in judge(r)]
    assert not problems, f"{len(problems)} differences:\n  " + "\n  ".join(problems[:30])
    codes = Counter((short(r["run"].tool), r["picard_code"]) for r in results)
    written = sum(r["picard"].exists() for r in results)
    RESULTS.append(("Seeded fingerprint tier C", 250, 250,
                    f"{written} files written, exit codes {dict(codes)}"))


def cap_of(run):
    """The LOCUS_MAX_READS of a run: its argument, else the tool's default."""
    for a in run.args:
        if a.startswith("LOCUS_MAX_READS="):
            return int(a.split("=")[1])
    return DEFAULT_CAP[run.tool]


def test_draws_happened(results):
    """R25 d: the sublist draw ran. A seed counts when one of its loci holds more reads than
    the run's cap (cap 0 draws nothing). Printed for the PR body."""
    seeds = {EXTRACT: set(), IDENTIFY: set()}
    loci = Counter()
    for r in results:
        run = r["run"]
        if run.tool not in seeds or run.name.startswith(("extract_contamination",
                                                       "identify_contaminated")):
            continue
        cap = cap_of(run)
        over = sum(n > cap for n in run.mix.reads_per_snp.values()) if cap else 0
        if over:
            seeds[run.tool].add(run.name.rsplit("_", 1)[1])
            loci[run.tool] += over
    extract, identify = len(seeds[EXTRACT]), len(seeds[IDENTIFY])
    print(f"seeds with a sampled locus: ExtractFingerprint {extract} of 50 "
          f"({loci[EXTRACT]} loci), IdentifyContaminant {identify} of 50 ({loci[IDENTIFY]} loci)")
    RESULTS.append(("Seeded fingerprint draws", extract + identify, 100,
                    f"Extract {extract}/50 seeds {loci[EXTRACT]} loci, Identify {identify}/50 "
                    f"seeds {loci[IDENTIFY]} loci"))
    assert extract >= SEEDS_ABOVE_EXTRACT_CAP, f"Extract: {extract} seeds"
    assert identify >= SEEDS_ABOVE_IDENTIFY_CAP, f"Identify: {identify} seeds"


def alt_counts(vcf):
    """{(contig, pos): (REF, ALT)} of the records of a fingerprint VCF."""
    found = {}
    for line in vcf_records(vcf_lines(vcf)):
        f = line.split("\t")
        found[(f[0], int(f[1]))] = (f[3], f[4])
    return found


def recovered(vcf, truth, person):
    """(sites agreeing, sites judged): the lowest-PL genotype against the planted person's
    count of ALT alleles at each covered site."""
    sites, pairs = lowest_pl_genotypes(vcf), alt_counts(vcf)
    agree = judged = 0
    for locus, called in sites.items():
        ref, alt = pairs[locus]
        alleles = truth.alleles[person].get(locus)
        if alleles is None or not set(alleles) <= {ref, alt}:
            continue
        judged += 1
        agree += called == sum(a == alt for a in alleles)
    return agree, judged


def test_contaminant_recovered(corpus, mixes, tmp_path):
    """R25 e, planted truth, no Picard: over the mixes at rate 0.2 or 0.3, the lowest-PL
    genotype of the contaminant runs (IdentifyContaminant default, ExtractFingerprint
    EXTRACT_CONTAMINATION=true) is the planted contaminant's at 75 percent of covered sites
    or more, and that of the main-person runs (ExtractFingerprint default, IdentifyContaminant
    EXTRACT_CONTAMINATED=true) the planted main person's at 95 percent or more. The runs use
    the planted C and the tools' default LOCUS_MAX_READS."""
    seqs = fi.reference(corpus)
    people = {name: fi.sample_people(name, seqs)[1] for name in ("map_main", "map_small")}
    runs = {"contaminant": [("ExtractFingerprint", ["EXTRACT_CONTAMINATION=true"]),
                            ("IdentifyContaminant", [])],
            "main": [("ExtractFingerprint", []),
                     ("IdentifyContaminant", ["EXTRACT_CONTAMINATED=true"])]}
    tally = {kind: [0, 0] for kind in runs}
    chosen = [m for m in mixes.values() if m.rate in RECOVERY_RATES]
    assert len(chosen) >= 8
    for m in chosen:
        crowd = people[m.map.name.split(".")[0]]
        for kind, forms in runs.items():
            for tool, extra in forms:
                out = tmp_path / f"{kind}_{tool}_{m.bam.stem}.vcf"
                done = subprocess.run(
                    [str(BAMMETRICS), tool, f"I={m.bam}", f"H={m.map}", f"R={m.ref}",
                     f"C={m.rate}", f"O={out}", *extra], capture_output=True, text=True)
                assert done.returncode == 0, f"{tool} {m.bam.name}: {done.stderr[-300:]}"
                person = m.contaminant if kind == "contaminant" else m.main
                agree, judged = recovered(out, crowd, person)
                tally[kind][0] += agree
                tally[kind][1] += judged
    for kind, floor in (("contaminant", CONTAMINANT_AT_LEAST), ("main", MAIN_AT_LEAST)):
        agree, judged = tally[kind]
        print(f"{kind}: {agree} of {judged} covered sites ({agree / judged:.3f}) over "
              f"{len(chosen)} mixes")
        assert judged and agree / judged >= floor, f"{kind}: {agree} of {judged}"
    RESULTS.append(("Seeded fingerprint recovery", sum(a for a, _ in tally.values()),
                    sum(j for _, j in tally.values()),
                    f"contaminant {tally['contaminant']}, main {tally['main']}"))


def one_record_vcfs(tmp_path):
    """Plain VCFs of one sample and one or two records of tests/data/fingerprint/people.vcf's
    map: a het, a hom, and both."""
    head = "".join(l + "\n" for l in (FP / "people.vcf").read_text().splitlines()
                   if l.startswith("##"))
    column = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    rows = {"het": ["chr1\t2427\trs1\tT\tA\t50\tPASS\t.\tGT\t0/1"],
            "hom": ["chr1\t2427\trs1\tT\tA\t50\tPASS\t.\tGT\t1/1"],
            "two": ["chr1\t2427\trs1\tT\tA\t50\tPASS\t.\tGT\t0/1",
                    "chr1\t10529\trs2\tA\tG\t50\tPASS\t.\tGT\t1/1"]}
    paths = {}
    for name, records in rows.items():
        paths[name] = tmp_path / f"one_{name}.vcf"
        paths[name].write_text(head + column + "".join(r + "\n" for r in records))
    return paths


def branches(row):
    """The branches of the chi-squared tests that a metrics row reaches, from its printed
    cells: `rescale` when the expected counts of the 3-way test do not sum to the observed
    ones, `plain` when they do, `nan` for a `?` p-value, `zero` for a p-value of 0."""
    reached = set()
    expected = sum(float(row[c]) for c in ("EXPECTED_HOM_ALLELE1", "EXPECTED_HET",
                                           "EXPECTED_HOM_ALLELE2"))
    observed = sum(int(row[c]) for c in ("NUM_HOM_ALLELE1", "NUM_HET", "NUM_HOM_ALLELE2"))
    gap = abs(expected - observed)
    if gap > 1e-3:
        reached.add("rescale")
    elif gap < 5e-6:
        reached.add("plain")
    for column in ("CHI_SQUARED_PVALUE", "HET_CHI_SQUARED_PVALUE", "HOM_CHI_SQUARED_PVALUE"):
        if row[column] == "?":
            reached.add("nan")
        elif float(row[column]) == 0:
            reached.add("zero")
    return reached


def extra(path):
    return ["CALCULATE_BY=READGROUP"] if path.suffix == ".bam" else []


def test_metrics_branches(results, tmp_path):
    """R25 f: the 50 CalculateFingerprintMetrics runs, three one-record VCFs and two fixture BAMs reach the
    rescale, plain, NaN and zero p-value branches; the VCF runs also equal Picard."""
    reached = Counter()
    for r in results:
        if r["run"].tool == METRICS and r["picard"].exists():
            for row in parse_picard_metrics(r["picard"]).rows:
                reached.update(branches(row))
    from_seeds = set(reached)
    # The seeds' rounded counts sum to the expected total (30 of 30), so the rescale branch is
    # reached by the low-coverage read groups of rg20.bam and mix.bam as well.
    vcfs = {**one_record_vcfs(tmp_path), "rg20": FP / "rg20.bam", "mix": FP / "mix.bam"}
    (tmp_path / "picard").mkdir()
    (tmp_path / "ours").mkdir()
    lines = [[METRICS, f"I={v}", f"H={FP / 'map.haplotype_map.txt'}",
              f"O={tmp_path / 'picard' / (k + '.txt')}", *extra(v), *QUIET]
             for k, v in vcfs.items()]
    codes = picard_batch(lines, tmp_path, reset_fingerprint_random=True)
    for (k, v), code in zip(vcfs.items(), codes):
        ours = tmp_path / "ours" / f"{k}.txt"
        done = subprocess.run([str(BAMMETRICS), "CalculateFingerprintMetrics", f"I={v}",
                               f"H={FP / 'map.haplotype_map.txt'}", f"O={ours}", *extra(v)],
                              capture_output=True, text=True)
        assert done.returncode == code, f"{k}: Picard {code}, bammetrics {done.stderr[-300:]}"
        if code == 0:
            picard = tmp_path / "picard" / f"{k}.txt"
            problems = diff_metrics(parse_picard_metrics(picard), parse_picard_metrics(ours))
            assert not problems, f"{k}: " + "\n  ".join(problems[:10])
            for row in parse_picard_metrics(ours).rows:
                reached.update(branches(row))
    print(f"branches from the 50 seeds {sorted(from_seeds)}, with the VCFs {dict(reached)}")
    RESULTS.append(("Seeded fingerprint branches", len(reached), 4, f"{dict(reached)}"))
    assert {"rescale", "plain", "nan", "zero"} <= set(reached), dict(reached)
