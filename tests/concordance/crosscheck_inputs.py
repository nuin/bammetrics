"""Inputs of the W27 tier C concordance (CrosscheckFingerprints, CrosscheckReadGroupFingerprints
and ClusterCrosscheckMetrics, plan rulings R27 and R28): sets of the W26 corpus by library
count, wide BAMs that cross HashMap's resize, VCF sets, the 60 configurations of
`test_cases_threads_1` and `test_cases_threads_4`, and the synthetic graphs of
`test_cluster_tier_c`. It imports `fingerprint_inputs` and edits nothing of it, so the W26
corpus keeps its bytes. Everything is written under `out/crosscheck/` (and the W26 files it
needs under `out/`), `corpus(out)` writes it all, again only when this file, the W26
generators or `tests/data/make_fingerprint_fixtures.py` changed (`out/crosscheck/stamp`).
No Picard and no pysam: `samtools`, `bgzip` and `tabix`.

  library_sets  L1 (cases 1, 8, 34: one library per BAM), L2 (7, 11, 17), L3 (3, 14, 20, 54),
                every case on map_main
  wide          13, 20 and 40 read groups over 3 libraries, one person (P00), on map_main
  vcf_sets      `people` (P00 to P03), `multi` (all 12) and `header_only` (no record)
  configs       60 runs: the sets under each CROSSCHECK_BY, the two modes, SECOND_INPUT,
                every value option, maps small and edge, and empty read groups
  cluster_cases the graphs of spec-Cluster (random, sparse, wrap, chain3, ties, names, empty
                and zero-byte files) plus `big_10000`, 100 samples with every pair
"""
import hashlib
import random
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tests" / "data"))
sys.path.insert(0, str(HERE))

import fingerprint_inputs as fi  # noqa: E402
import make_fingerprint_fixtures as fx  # noqa: E402

DEFAULT_OUT = fi.DEFAULT_OUT
WIDE_SEED = 2730
WIDE_SIZES = (13, 20, 40)
BIG_SEED = 2728
LIBRARY_SEEDS = {"L1": (1, 8, 34), "L2": (7, 11, 17), "L3": (3, 14, 20, 54)}
# Cases on the other two maps: (seeds with one read group, with two).
EDGE_SEEDS = (4, 9, 19)
SMALL_SEEDS = (2, 10, 66)

# What crosscheck_fixtures adds to tests/data/fingerprint, with the indexes.
NEW_FIXTURES = (
    *(f"{name}.bam{suffix}" for name in ("empty_rg", "nopu", "nosm", "lanes", "dups")
      for suffix in ("", ".bai")),
    "p0_noidx.bam", "inputs.list", "sample_map.tsv", "sample_map_short.tsv",
    "sample_map_dup.tsv", "sample_map_collide.tsv", "sample_file_map.tsv", "individual_map.tsv",
    "index_map.tsv", "cluster_chain3.txt", "cluster_ties.txt", "cluster_names.txt",
    "cluster_wrap5.txt", "cluster_null_lod.txt", "cluster_other_class.txt",
    "cluster_other_empty.txt", "cluster_unknown_column.txt", "cluster_clustered_in.txt")


def folder(out):
    path = Path(out) / "crosscheck"
    path.mkdir(parents=True, exist_ok=True)
    return path


# ---------------------------------------------------------------- BAM sets

def library_sets(out):
    """{"L1": [BAM, ...], "L2": ..., "L3": ...}: the W26 case BAMs, each on map_main with
    as many read groups (one library each) as the set's number."""
    sets = {}
    for name, seeds in LIBRARY_SEEDS.items():
        paths = []
        for seed in seeds:
            plan = fi.plan(seed)
            assert plan.map == "map_main" and plan.read_groups == int(name[1]), (name, seed)
            paths.append(fi.case(out, seed).bam)
        sets[name] = paths
    return sets


def wide(out, n):
    """`out/crosscheck/wide_<n>.bam`: person P00 on map_main in `n` read groups, three libraries
    (group k in lib k mod 3), each group with its own PU, `n` pairs over every map SNP."""
    out = Path(out)
    sequences = fi.reference(out)
    blocks, crowd = fi.sample_people("map_main", sequences)
    person = fi.PEOPLE[0]
    groups = [f"rg{k}" for k in range(n)]
    rg_lines = [f"@RG\tID:rg{k}\tSM:{person}\tLB:lib{k % 3}\tPU:FCW.{k + 1}" for k in range(n)]
    loci = [(s.chrom, s.pos) for b in blocks for s in b.snps]
    rng = random.Random(WIDE_SEED + n)
    lines = fx.read_pairs(rng, sequences, loci, [crowd.alleles[person]], n, fi.READ_LENGTH,
                          fi.INSERT, groups, f"w{n}_", quality="?", low_quality="+",
                          low_rate=0.05, error_rate=0.001, flags=fi.case_flags)
    return fx.sam_to_bam(header_text(sequences, rg_lines) + "".join(line + "\n" for line in lines),
                         folder(out) / f"wide_{n}.bam")


def header_text(sequences, rg_lines):
    return ("@HD\tVN:1.6\tSO:coordinate\n" + "".join(line + "\n" for line in fi.sq_lines(sequences))
            + "".join(line + "\n" for line in rg_lines))


def with_empty_groups(out, seed, count):
    """Case `seed` with `count` more read groups, same sample, that no record names:
    `out/crosscheck/empty_<seed>_<count>.bam`."""
    src = fi.case(out, seed).bam
    done = subprocess.run(["samtools", "view", "-h", "--no-PG", str(src)], check=True,
                          capture_output=True, text=True)
    lines = done.stdout.splitlines(keepends=True)
    sample = next(f[3:] for line in lines if line.startswith("@RG")
                  for f in line.rstrip("\n").split("\t") if f.startswith("SM:"))
    last = max(i for i, line in enumerate(lines) if line.startswith("@RG"))
    extra = [f"@RG\tID:empty{k}\tSM:{sample}\tLB:libE{k}\tPU:puE{k}\n" for k in range(count)]
    lines[last + 1:last + 1] = extra
    return fx.sam_to_bam("".join(lines), folder(out) / f"empty_{seed}_{count}.bam")


def header_only_bam(out):
    """`out/crosscheck/empty_header.bam`: one read group, no record, on the corpus reference."""
    sequences = fi.reference(out)
    text = header_text(sequences, ["@RG\tID:rgH\tSM:PH\tLB:libH\tPU:puH"])
    return fx.sam_to_bam(text, folder(out) / "empty_header.bam")


# ---------------------------------------------------------------- VCF sets

def vcf_sets(out):
    """{"people": [P00..P03 .vcf.gz], "multi": [multi.vcf.gz], "header_only": [...]}: the W26
    people files of map_main and a VCF with a sample and no record."""
    out = Path(out)
    where = out / "people" / "map_main"
    if not (where / "multi.vcf.gz").exists():
        fi.people(out, "map_main")
    sequences = fi.reference(out)
    empty = folder(out) / "header_only.vcf.gz"
    if not empty.exists():
        text = fx.genotype_vcf(fi.CONTIGS, sequences, [], {"PH": {}})
        fx.bgzip_tabix(text, empty)
    return {"people": [where / f"P{k:02d}.vcf.gz" for k in range(4)],
            "multi": [where / "multi.vcf.gz"], "header_only": [empty]}


# ---------------------------------------------------------------- configurations

@dataclass
class Config:
    name: str
    inputs: list
    second_inputs: list
    args: list
    map: Path


BY = ("FILE", "SAMPLE", "LIBRARY", "READGROUP")


def configs(out):
    """The 60 runs of R27 b and c: (name, INPUT, SECOND_INPUT, KEY=VALUE arguments, map)."""
    out = Path(out)
    maps = {name: m.path for name, m in fi.maps(out).items()}
    main = maps["map_main"]
    lib = library_sets(out)
    wides = {n: wide(out, n) for n in WIDE_SIZES}
    vcf = vcf_sets(out)
    empty_one = with_empty_groups(out, 1, 1)
    empty_two = with_empty_groups(out, 7, 2)
    empty_three = with_empty_groups(out, 3, 2)
    empty_head = header_only_bam(out)
    edge = [fi.case(out, s).bam for s in EDGE_SEEDS]
    small = [fi.case(out, s).bam for s in SMALL_SEEDS]
    made = []

    def add(name, inputs, args=(), second=(), map=main):
        made.append(Config(name, list(inputs), list(second), list(args), Path(map)))

    # Each set under each CROSSCHECK_BY at the default options (CHECK_SAME_SAMPLE).
    for by in BY:
        for set_name, inputs in (("l1", lib["L1"]), ("l2", lib["L2"]), ("l3", lib["L3"]),
                                 ("w13", [wides[13]]), ("w20", [wides[20]]),
                                 ("w40", [wides[40]])):
            add(f"{set_name}_{by.lower()}", inputs, [f"CROSSCHECK_BY={by}"])
    mode = "CROSSCHECK_MODE=CHECK_ALL_OTHERS"
    add("l2_others_sample", lib["L2"], [mode, "CROSSCHECK_BY=SAMPLE"])
    add("l3_others_library", lib["L3"], [mode, "CROSSCHECK_BY=LIBRARY"])
    add("l2_others_readgroup", lib["L2"], [mode, "CROSSCHECK_BY=READGROUP"])
    add("l1_others_file", lib["L1"], [mode, "CROSSCHECK_BY=FILE"])
    add("l1_vs_l2_file", lib["L1"], [mode, "CROSSCHECK_BY=FILE"], second=lib["L2"])
    add("l2_vs_l3_library", lib["L2"], [mode, "CROSSCHECK_BY=LIBRARY"], second=lib["L3"])
    add("l3_vs_l2_same_sample", lib["L3"], ["CROSSCHECK_MODE=CHECK_SAME_SAMPLE"],
        second=lib["L2"])
    add("w13_vs_l1_readgroup", [wides[13]], [mode, "CROSSCHECK_BY=READGROUP"], second=lib["L1"])
    add("vcf_people_sample", vcf["people"], ["CROSSCHECK_BY=SAMPLE"])
    add("vcf_multi_sample", vcf["multi"], ["CROSSCHECK_BY=SAMPLE"])
    add("bam_and_vcf_sample", [*lib["L1"], *vcf["people"]], ["CROSSCHECK_BY=SAMPLE"])
    add("vcf_header_only_people", [*vcf["header_only"], *vcf["people"]],
        ["CROSSCHECK_BY=SAMPLE"])
    add("vcf_people_others_file", vcf["people"], [mode, "CROSSCHECK_BY=FILE"])
    add("l2_vcf_multi_others", [*lib["L2"], *vcf["multi"]], [mode, "CROSSCHECK_BY=SAMPLE"])
    # Value options on sets whose rows differ between runs.
    for value in ("3", "-5", "1.5"):
        add(f"l2_lod_{value}", lib["L2"], ["CROSSCHECK_BY=SAMPLE", f"LOD_THRESHOLD={value}"])
    add("l3_lod_8_library", lib["L3"], ["CROSSCHECK_BY=LIBRARY", "LOD_THRESHOLD=8"])
    for value in ("0.2", "0.9"):
        add(f"l2_loss_{value}", lib["L2"], ["CROSSCHECK_BY=SAMPLE", f"LOSS_OF_HET_RATE={value}"])
    add("empty3_others_readgroup", [empty_three], [mode, "CROSSCHECK_BY=READGROUP"])
    for value, set_name, by in (("1.0", "l3", "LIBRARY"), ("0.5", "l2", "READGROUP"),
                                ("10", "l2", "SAMPLE"), ("-1.0", "l1", "SAMPLE")):
        add(f"{set_name}_maxeffect_{value}", lib[set_name.upper()],
            [f"CROSSCHECK_BY={by}", f"MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK={value}"])
    add("l2_no_tumor_sample", lib["L2"], ["CROSSCHECK_BY=SAMPLE",
                                           "CALCULATE_TUMOR_AWARE_RESULTS=false"])
    add("l3_no_tumor_library", lib["L3"], ["CROSSCHECK_BY=LIBRARY",
                                            "CALCULATE_TUMOR_AWARE_RESULTS=false"])
    add("l3_duplicates_readgroup", lib["L3"], ["CROSSCHECK_BY=READGROUP",
                                                "ALLOW_DUPLICATE_READS=true"])
    add("w13_duplicates_library", [wides[13]], ["CROSSCHECK_BY=LIBRARY",
                                                 "ALLOW_DUPLICATE_READS=true"])
    add("l3_errors_only_sample", lib["L3"], ["CROSSCHECK_BY=SAMPLE", "OUTPUT_ERRORS_ONLY=true"])
    add("w20_errors_only_readgroup", [wides[20]], ["CROSSCHECK_BY=READGROUP",
                                                    "OUTPUT_ERRORS_ONLY=true"])
    # Other maps, empty read groups.
    add("edge_sample", edge, ["CROSSCHECK_BY=SAMPLE"], map=maps["map_edge"])
    add("small_library", small, ["CROSSCHECK_BY=LIBRARY"], map=maps["map_small"])
    add("empty1_readgroup", [empty_one], ["CROSSCHECK_BY=READGROUP"])
    add("empty2_library", [empty_two], ["CROSSCHECK_BY=LIBRARY"])
    add("empty_header_with_l2", [empty_head, *lib["L2"]], ["CROSSCHECK_BY=SAMPLE"])
    return made


# ---------------------------------------------------------------- cluster graphs

def random_graph(n, edge_rate, kind, seed):
    """The `rand_*` and `sparse_*` rows of spec-Cluster: n names, every pair (all of them, or one
    in twenty for `sparse`), a self row at 3, -1 or `?`, an edge at 4.5 with probability
    edge_rate / n, else a LOD from -50 to -0.5, then shuffled."""
    rng = random.Random(n * 100 + seed)
    names = [f"G{rng.randrange(10**6):06d}" for _ in range(n)]
    rows = []
    for a in names:
        for b in names:
            if kind == "sparse" and a != b and rng.random() > 0.05:
                continue
            if a == b:
                lod = rng.choice(["3", "-1"]) if rng.random() < 0.8 else "?"
            else:
                lod = "4.5" if rng.random() < edge_rate / n else str(round(rng.uniform(-50, -0.5), 6))
            rows.append(fx.cluster_row(a, b, lod, "EXPECTED_MATCH" if a == b else "EXPECTED_MISMATCH"))
    rng.shuffle(rows)
    return rows


def big_rows(count=100):
    """`count` squared rows: samples in groups of ten, a LOD from 4 to 60 inside a group, from
    -60 to -0.5 between groups, self rows from 20 to 70."""
    rng = random.Random(BIG_SEED)
    names = [f"S{k:03d}" for k in range(count)]
    rows = []
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if i == j:
                lod, result = f"{rng.uniform(20, 70):.6f}", "EXPECTED_MATCH"
            elif i // 10 == j // 10:
                lod, result = f"{rng.uniform(4, 60):.6f}", "UNEXPECTED_MATCH"
            else:
                lod, result = f"{rng.uniform(-60, -0.5):.6f}", "EXPECTED_MISMATCH"
            rows.append(fx.cluster_row(a, b, lod, result))
    return rows


def cluster_cases(out):
    """{name: Path}: the 27 graphs Picard clustered in spec-Cluster (`chain3` rebuilt from
    `fx.chain3_rows`), and `big_10000`, under `out/crosscheck/cluster/`."""
    where = folder(out) / "cluster"
    where.mkdir(exist_ok=True)
    cases = {"chain3": fx.chain3_rows(), "ties": fx.tie_rows(), "names": fx.name_rows(),
             "empty_rows": []}
    for n in (5, 6, 9, 16):
        cases[f"wrap_{n}"] = fx.wrap_rows(n)
    for n, rate, kind in ((5, 1.5, "rand"), (30, 1.5, "rand"), (120, 1.5, "rand"),
                          (40, 0.4, "sparse"), (200, 0.4, "sparse"), (600, 0.3, "sparse")):
        for seed in (1, 2, 3):
            cases[f"{kind}_{n}_{seed}"] = random_graph(n, rate, kind, seed)
    cases["big_10000"] = big_rows()
    paths = {}
    for name, rows in cases.items():
        paths[name] = fx.write_bytes(where / f"{name}.txt", fx.metrics_text(rows))
    paths["zero_bytes"] = fx.write_bytes(where / "zero_bytes.txt", b"")
    return paths


# ---------------------------------------------------------------- the corpus

def stamp():
    digest = hashlib.sha256()
    for path in (Path(__file__), Path(fi.__file__), ROOT / "tests" / "data" /
                 "make_fingerprint_fixtures.py"):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def corpus(out=DEFAULT_OUT):
    """Everything above under `out`, rewritten when the generators changed."""
    out = Path(out)
    mark = folder(out) / "stamp"
    if mark.exists() and mark.read_text() == stamp():
        return out
    configs(out)
    cluster_cases(out)
    mark.write_text(stamp())
    return out


if __name__ == "__main__":
    print(corpus(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_OUT))
