"""Inputs of the W26 tier C concordance (CheckFingerprint and the two map tools):
synthetic haplotype maps on the foundation corpus reference, synthetic people
sampled from them to VCF and BAM, and 100 seeded cases (spec-HaplotypeMap
section 7). Every writer takes an output directory; `corpus(out)` writes it
all under `target/fingerprint-corpus/` (a real directory of this checkout: `tests/corpus/out` may be a symlink into another checkout), again only when this file or
`tests/data/make_fingerprint_fixtures.py` changed (the SHA-256 of both in
`out/stamp`). No Picard and no pysam: the BAMs and indexes come from the
`samtools`, `bgzip` and `tabix` commands.

  ref.fa      the foundation reference (`make_corpus.py`, seed 20260101: chr1
              60,000, chr2 40,000, chrM 12,000) with `.fai` and a `.dict` with
              M5; `ref_masked.fa` the same with lower-case runs over a tenth
              of map_edge's SNPs; `ref_hg19.fa` links to `ref.fa`
  maps        seeds 2601 to 2603: `map_small` 30 blocks, `map_main` 120,
              `map_edge` 40 (a comment and a blank line, CRLF line ends,
              trailing tabs, a `.txt.gz` copy and the VCF form
              `map_edge.vcf.gz` + `.tbi`); SNPs on chr1 and chr2
  people      seed 2610: P00 to P11 per map, two haplotype draws per block
              (minor with probability the block maf), P10 and P11 copies of
              P00 and P01; `people/<map>/P<k>.vcf.gz` (GT) and
              `P<k>.pl.vcf.gz` (GT:PL), each with a `.tbi`, and `multi.vcf.gz` and
              `multi.pl.vcf.gz` (all 12 people, the GENOTYPES of 40% of the cases)
  cases       seeds 1 to 100: 50 with the observed person sequenced, 10 a
              twin, 30 another person, 10 a 50/50 mix; maps 20 small, 60
              main, 20 edge; `cases/case_<s>.bam` + `.bai`
  lift        seed 2620: `lift_map.haplotype_map.txt` on `liftover_inputs`'s
              `src.fa`, its chains and target dictionary forms, the split-block
              and duplicate-locus maps
  errors      the 25 text maps and 9 VCF maps of `err/` and `verr/` on chr1
              and chr2

Deviation from spec-HaplotypeMap section 7: map_main's 120 blocks cannot sit
1,500 bases apart on 100 kb, so its blocks are at least 400 bases apart, more
than the 350-base insert, so no pair covers two blocks.
"""
import gzip
import hashlib
import os
import random
import sys
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tests" / "data"))
sys.path.insert(0, str(HERE))

import liftover_inputs  # noqa: E402
import make_fingerprint_fixtures as fx  # noqa: E402

DEFAULT_OUT = ROOT / "target" / "fingerprint-corpus"
FOUNDATION_SEED = 20260101
CONTIGS = [("chr1", 60000), ("chr2", 40000), ("chrM", 12000)]
SNP_CONTIGS = CONTIGS[:2]
MAP_SEEDS = (2601, 2602, 2603)
MAPS = {"map_small": (2601, 30, 1500), "map_main": (2602, 120, 400), "map_edge": (2603, 40, 1500)}
PEOPLE_SEED = 2610
PEOPLE = [f"P{k:02d}" for k in range(12)]
TWINS = {"P10": "P00", "P11": "P01"}
CASE_SEEDS = range(1, 101)
LIFT_SEED = 2620
DEPTHS = (1, 3, 5, 10, 30)
READ_LENGTH = 100
INSERT = (250, 350)


def _shuffled(items, seed):
    items = list(items)
    random.Random(seed).shuffle(items)
    return items


# Case seed s takes element s - 1 of each list: exact counts over seeds 1 to 100.
KIND_ORDER = _shuffled(["same"] * 50 + ["twin"] * 10 + ["other"] * 30 + ["mix"] * 10, 2604)
MAP_ORDER = _shuffled(["map_small"] * 20 + ["map_main"] * 60 + ["map_edge"] * 20, 2605)


# ---------------------------------------------------------------- reference

def reference_sequences():
    """The foundation corpus contigs, drawn as make_corpus.py draws them."""
    rng = random.Random(FOUNDATION_SEED)
    return {name: "".join(rng.choice("ACGT") for _ in range(length)) for name, length in CONTIGS}


def dict_text(sequences):
    lines = ["@HD\tVN:1.6"]
    for name, seq in sequences.items():
        md5 = hashlib.md5(seq.upper().encode()).hexdigest()
        lines.append(f"@SQ\tSN:{name}\tLN:{len(seq)}\tM5:{md5}")
    return "".join(line + "\n" for line in lines)


def write_fasta(path, sequences):
    text = ""
    for name, seq in sequences.items():
        text += f">{name}\n" + "".join(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))
    fx.write_bytes(path, text)
    fx.run(["samtools", "faidx", path])
    fx.write_bytes(Path(path).with_suffix(".dict"), dict_text(sequences))
    return Path(path)


def reference(out):
    """`out/ref.fa` (+ `.fai`, `.dict`) once; the sequences."""
    out = Path(out)
    sequences = reference_sequences()
    if not (out / "ref.dict").exists():
        write_fasta(out / "ref.fa", sequences)
    return sequences


def sq_lines(sequences):
    return [line for line in dict_text(sequences).splitlines() if line.startswith("@SQ")]


# ---------------------------------------------------------------- maps

def block_sizes(rng, count):
    sizes = []
    for _ in range(count):
        draw = rng.random()
        sizes.append(1 if draw < 0.40 else 2 if draw < 0.65 else 3 if draw < 0.85 else
                     rng.randint(4, 6))
    return sizes


def map_blocks(name, sequences):
    """The blocks of map `name`, recomputed from its seed."""
    seed, count, gap = MAPS[name]
    rng = random.Random(seed)
    sizes = block_sizes(rng, count)
    lengths = [(c, len(sequences[c])) for c, _ in SNP_CONTIGS]
    placed = fx.layout(rng, lengths, sizes, gap=gap)
    blocks = fx.make_blocks(rng, sequences, placed, f"{name[4]}s")
    fx.decorate(rng, blocks)
    return blocks, rng


@dataclass
class Map:
    name: str
    path: Path
    blocks: list


def write_map(out, name, sequences):
    blocks, rng = map_blocks(name, sequences)
    header = ["@HD\tVN:1.6", *sq_lines(sequences)]
    extras = None
    if name == "map_edge":
        rows = [s for b in blocks for s in b.snps]
        for snp in rng.sample(rows, len(rows) // 5):
            snp.trailing = "\t" * rng.randint(1, 3)
        extras = {3: "# a comment among the records\n", len(rows) // 2: "\n"}
    text = fx.map_text(header, blocks, rng, extras=extras)
    if name == "map_edge":
        text = text.replace("\n", "\r\n")
    path = fx.write_bytes(out / f"{name}.haplotype_map.txt", text)
    if name == "map_edge":
        fx.write_bytes(out / f"{name}.haplotype_map.txt.gz", gzip.compress(text.encode(), mtime=0))
        fx.bgzip_tabix(fx.vcf_map_text(SNP_CONTIGS, blocks), out / f"{name}.vcf.gz")
        masked = dict(sequences)
        snps = [s for b in blocks for s in b.snps]
        for snp in rng.sample(snps, max(1, len(snps) // 10)):
            seq = masked[snp.chrom]
            lo, hi = max(0, snp.pos - 11), min(len(seq), snp.pos + 10)
            masked[snp.chrom] = seq[:lo] + seq[lo:hi].lower() + seq[hi:]
        write_fasta(out / "ref_masked.fa", masked)
    return Map(name, path, blocks)


def maps(out):
    """The three maps; {name: Map}."""
    out = Path(out)
    sequences = reference(out)
    return {name: write_map(out, name, sequences) for name in MAPS}


# ---------------------------------------------------------------- people

@dataclass
class People:
    draws: dict
    alleles: dict
    missing: set
    dropped: set
    paths: dict = field(default_factory=dict)


def sample_people(name, sequences):
    """Haplotype draws of P00 to P11 on map `name`, the sites written `./.`
    (5%) and the hom-ref sites left out (10%) per person."""
    blocks, _ = map_blocks(name, sequences)
    rng = random.Random(PEOPLE_SEED * 10 + list(MAPS).index(name))
    draws, alleles, missing, dropped = {}, {}, set(), set()
    snps = [s for b in blocks for s in b.snps]
    for person in PEOPLE:
        if person in TWINS:
            twin = TWINS[person]
            draws[person] = draws[twin]
            alleles[person] = alleles[twin]
            missing |= {(person, locus) for p, locus in missing if p == twin}
            dropped |= {(person, locus) for p, locus in dropped if p == twin}
            continue
        draws[person] = fx.draw_haplotypes(rng, blocks)
        alleles[person] = fx.alleles_of(blocks, draws[person])
        for snp in snps:
            locus = (snp.chrom, snp.pos)
            ref = sequences[snp.chrom][snp.pos - 1].upper()
            if rng.random() < 0.05:
                missing.add((person, locus))
            elif alleles[person][locus] == (ref, ref) and rng.random() < 0.10:
                dropped.add((person, locus))
    return blocks, People(draws, alleles, missing, dropped)


def people(out, map_name):
    """`people/<map>/P<k>.vcf.gz` and `P<k>.pl.vcf.gz` with their `.tbi`, and
    `multi.vcf.gz` and `multi.pl.vcf.gz` with all 12 people as samples."""
    out = Path(out)
    sequences = reference(out)
    blocks, crowd = sample_people(map_name, sequences)
    snps = [s for b in blocks for s in b.snps]
    folder = out / "people" / map_name
    folder.mkdir(parents=True, exist_ok=True)
    for person in PEOPLE:
        one = {person: crowd.alleles[person]}
        for pl, suffix in ((False, ".vcf.gz"), (True, ".pl.vcf.gz")):
            text = fx.genotype_vcf(CONTIGS, sequences, snps, one, crowd.missing, crowd.dropped,
                                   pl=pl)
            crowd.paths[(person, pl)] = fx.bgzip_tabix(text, folder / f"{person}{suffix}")
    everyone = {person: crowd.alleles[person] for person in PEOPLE}
    for pl, suffix in ((False, ".vcf.gz"), (True, ".pl.vcf.gz")):
        text = fx.genotype_vcf(CONTIGS, sequences, snps, everyone, crowd.missing, crowd.dropped,
                               pl=pl)
        crowd.paths[("multi", pl)] = fx.bgzip_tabix(text, folder / f"multi{suffix}")
    return crowd


# ---------------------------------------------------------------- cases

@dataclass
class CasePlan:
    seed: int
    kind: str
    map: str
    expected_person: str
    sequenced: tuple
    depth: int
    read_groups: int
    with_pl: bool
    args: list
    multi: bool = False


def plan(seed):
    """What case `seed` holds, without writing anything."""
    kind, map_name = KIND_ORDER[seed - 1], MAP_ORDER[seed - 1]
    rng = random.Random(seed)
    base = [p for p in PEOPLE if p not in TWINS]
    if kind == "twin":
        a = rng.choice(["P00", "P01", "P10", "P11"])
        b = TWINS.get(a) or {v: k for k, v in TWINS.items()}[a]
        sequenced = (b,)
    else:
        a = rng.choice(base)
        others = [p for p in base if p != a]
        if kind == "same":
            sequenced = (a,)
        elif kind == "other":
            sequenced = (rng.choice(others),)
        else:
            sequenced = (a, rng.choice(others))
    depth = rng.choice(DEPTHS)
    groups = rng.randint(1, 3)
    with_pl = rng.random() < 0.3
    args = []
    if not (kind == "same" and rng.random() < 0.5):
        args.append(f"EXPECTED_SAMPLE_ALIAS={a}")
    lod = rng.choice([None, "3.0", "1.0"])
    if lod:
        args.append(f"GENOTYPE_LOD_THRESHOLD={lod}")
    if rng.random() < 0.3:
        args.append("IGNORE_READ_GROUPS=true")
    # Drawn last, so every earlier draw of a case stays: GENOTYPES holds all 12 people
    # (`multi.vcf.gz`), so a sequenced person that is not the expected one leaves
    # Picard's empty other-sample fingerprint as `first()` and the run exits 2.
    multi = rng.random() < 0.4
    return CasePlan(seed, kind, map_name, a, sequenced, depth, groups, with_pl, args, multi)


@dataclass
class Case:
    seed: int
    map: Path
    bam: Path
    genotypes: Path
    args: list
    expected_person: str
    sequenced: tuple


def case_flags(rng):
    draw = rng.random()
    if draw < 0.03:
        return 0, 10
    if draw < 0.05:
        return 0x400, 60
    if draw < 0.06:
        return 0x100, 60
    return 0, 60


def case(out, seed):
    """Case `seed`: its BAM (+ `.bai`) under `out/cases`, and the paths and
    arguments of its CheckFingerprint run."""
    out = Path(out)
    p = plan(seed)
    sequences = reference(out)
    map_path = out / f"{p.map}.haplotype_map.txt"
    if not map_path.exists():
        write_map(out, p.map, sequences)
    blocks, crowd = sample_people(p.map, sequences)
    suffix = ".pl.vcf.gz" if p.with_pl else ".vcf.gz"
    stem = "multi" if p.multi else p.expected_person
    genotypes = out / "people" / p.map / f"{stem}{suffix}"
    if not genotypes.exists():
        people(out, p.map)
    rng = random.Random(1_000_000 + seed)
    sample = p.sequenced[0] if len(p.sequenced) == 1 else "MIX_" + "_".join(p.sequenced)
    groups = [f"rg{k}" for k in range(p.read_groups)]
    rg_lines = [f"@RG\tID:rg{k}\tSM:{sample}\tLB:lib{k}\tPU:pu{k}" for k in range(p.read_groups)]
    alleles = [crowd.alleles[person] for person in p.sequenced]
    loci = [(s.chrom, s.pos) for b in blocks for s in b.snps]
    lines = fx.read_pairs(rng, sequences, loci, alleles, p.depth, READ_LENGTH, INSERT, groups,
                          f"c{seed}_", quality="?", low_quality="+", low_rate=0.05,
                          error_rate=0.001, flags=case_flags)
    background = []
    for contig, length in SNP_CONTIGS:
        for _ in range(length // 2000):
            background.append((contig, rng.randint(1000, length - 1000)))
    lines += fx.read_pairs(rng, sequences, background, alleles, 1, READ_LENGTH, INSERT, groups,
                           f"c{seed}_bg", quality="?", low_quality="+", low_rate=0.05,
                           error_rate=0.001, flags=case_flags)
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(line + "\n" for line in sq_lines(sequences))
    head += "".join(line + "\n" for line in rg_lines)
    (out / "cases").mkdir(parents=True, exist_ok=True)
    bam = fx.sam_to_bam(head + "".join(line + "\n" for line in lines),
                        out / "cases" / f"case_{seed}.bam")
    return Case(seed, map_path, bam, genotypes, p.args, p.expected_person, p.sequenced)


# ---------------------------------------------------------------- map tools

@dataclass
class MapToolCase:
    name: str
    tool: str
    args: list
    output: str
    cwd: Path


# Source regions of the lift map: (contig, first, last, blocks), one per chain case of
# liftover_inputs.CHAIN.
LIFT_REGIONS = [
    ("s1", 100, 990, 3),    # chain 1, plus strand
    ("s1", 1003, 1008, 1),  # the 10-base source gap of chain 1: fails
    ("s1", 1100, 2900, 3),  # chain 1 after the gap
    ("s1", 3100, 5900, 3),  # chain 2, minus strand
    ("s2", 100, 450, 2),    # chain 3
    ("s2", 510, 590, 1),    # chains 3 and 5 overlap: fails
    ("s2", 2050, 2350, 1),  # chain 4, minus strand
    ("s2", 2450, 3550, 1),  # the source gap of chain 4: fails
    ("s3", 10, 90, 1),      # chain 7
    ("s3", 210, 290, 1),    # chain 7 after its gap
]


def lift_blocks(rng, sequences, regions, prefix="ls"):
    placed = []
    for contig, first, last, count in regions:
        width = (last - first + 1) // count
        for k in range(count):
            lo = first + k * width
            size = rng.randint(1, 3) if width > 60 else 1
            positions = sorted(rng.sample(range(lo, lo + width), size))
            placed.append((contig, positions))
    blocks = fx.make_blocks(rng, sequences, placed, prefix)
    fx.decorate(rng, blocks)
    return blocks


def write_lift_inputs(out):
    """The lift map on src.fa, the chains and target dictionaries, and the
    split-block and duplicate-locus maps; {name: path}."""
    folder = Path(out) / "lift"
    folder.mkdir(parents=True, exist_ok=True)
    liftover_inputs.references(folder)
    chains = liftover_inputs.chains(folder)
    texts = liftover_inputs.reference_texts()
    src = dict(texts["src"])
    header = ["@HD\tVN:1.6"] + [f"@SQ\tSN:{name}\tLN:{len(seq)}" for name, seq in texts["src"]]
    rng = random.Random(LIFT_SEED)
    paths = {"chain": chains["chain.txt"], "chain_gz": chains["chain.txt.gz"],
             "chain_missing": chains["chain_missing.txt"], "tgt_dict": folder / "tgt.dict",
             "tgt_fa": folder / "tgt.fa"}
    blocks = lift_blocks(rng, src, LIFT_REGIONS)
    paths["lift_map"] = fx.write_bytes(folder / "lift_map.haplotype_map.txt",
                                       fx.map_text(header, blocks, rng))
    # One block whose SNPs lift to t1 (chain 1) and to t2 (chain 2).
    split = [fx.Block(0.3, [fx.Snp("s1", pos, f"sp{pos}", src["s1"][pos - 1].upper(), "N", 0.3)
                            for pos in (2960, 3040)])]
    paths["split_map"] = fx.write_bytes(folder / "split_map.haplotype_map.txt",
                                        fx.map_text(header, split, rng))
    # Two blocks whose SNPs lift to one target locus through the two chains of dup.chain.
    dup = [fx.Block(0.3, [fx.Snp("s3", 20, "d1", src["s3"][19].upper(), "N", 0.3)]),
           fx.Block(0.2, [fx.Snp("s3", 120, "d2", src["s3"][119].upper(), "N", 0.2)])]
    for snp in [s for block in split + dup for s in block.snps]:
        snp.allele2 = fx.other_base(snp.allele1, rng)
    split[0].snps[1].anchor = split[0].snps[0].name
    paths["dup_map"] = fx.write_bytes(folder / "dup_map.haplotype_map.txt",
                                      fx.map_text(header, dup, rng, shuffle=False))
    paths["dup_chain"] = fx.write_bytes(
        folder / "dup.chain", "chain 10 s3 600 + 0 100 t3 800 + 0 100 1\n100\n\n"
        "chain 9 s3 600 + 100 200 t3 800 + 0 100 2\n100\n\n")
    contigs = "".join(f"##contig=<ID={n},length={len(s)}>\n" for n, s in texts["tgt"])
    paths["tgt_vcf"] = fx.write_bytes(folder / "tgt_contigs.vcf", "##fileformat=VCFv4.2\n"
                                      + contigs + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    return paths


def map_tool_cases(out):
    """The ConvertHaplotypeDatabaseToVcf and LiftOverHaplotypeMap cases: each
    with its arguments but `OUTPUT`, the file name `OUTPUT` takes, and the
    directory to run in (`R` relative there in one case)."""
    out = Path(out)
    written = maps(out)
    for suffix in (".fa", ".fa.fai", ".dict"):
        link = out / f"ref_hg19{suffix}"
        if not link.is_symlink():
            link.symlink_to(f"ref{suffix}")
    (out / "sub").mkdir(exist_ok=True)
    ref = out / "ref.fa"
    cases = []
    convert = "ConvertHaplotypeDatabaseToVcf"
    for name, m in written.items():
        r = out / "ref_masked.fa" if name == "map_edge" else ref
        for ext in (".vcf", ".vcf.gz"):
            cases.append(MapToolCase(f"convert_{name}{ext}", convert,
                                     [f"I={m.path}", f"R={r}"], f"convert_{name}{ext}", out))
    edge = written["map_edge"].path
    cases += [
        MapToolCase("convert_edge_gz", convert, [f"I={edge}.gz", f"R={out / 'ref_masked.fa'}"],
                    "convert_edge_gz.vcf", out),
        MapToolCase("convert_edge_vcf_form", convert,
                    [f"I={out / 'map_edge.vcf.gz'}", f"R={out / 'ref_masked.fa'}"],
                    "convert_edge_vcf_form.vcf", out),
        MapToolCase("convert_hg19", convert,
                    [f"I={written['map_small'].path}", f"R={out / 'ref_hg19.fa'}"],
                    "convert_hg19.vcf", out),
        MapToolCase("convert_relative_r", convert,
                    ["I=map_small.haplotype_map.txt", "R=sub/../ref.fa"],
                    "convert_relative_r.vcf", out),
    ]
    lift = write_lift_inputs(out)
    tool = "LiftOverHaplotypeMap"
    base = [f"I={lift['lift_map']}", f"CHAIN={lift['chain']}"]
    for sd, label in ((lift["tgt_dict"], "dict"), (lift["tgt_fa"], "fasta"),
                      (lift["tgt_vcf"], "vcf")):
        cases.append(MapToolCase(f"lift_sd_{label}", tool, [*base, f"SD={sd}"],
                                 f"lift_sd_{label}.txt", out))
    sd = f"SD={lift['tgt_dict']}"
    cases += [
        MapToolCase("lift_gz", tool, [*base, sd], "lift_gz.txt.gz", out),
        MapToolCase("lift_chain_gz", tool, [f"I={lift['lift_map']}",
                                            f"CHAIN={lift['chain_gz']}", sd], "lift_chain_gz.txt",
                    out),
        MapToolCase("lift_missing_target", tool, [f"I={lift['lift_map']}",
                                                  f"CHAIN={lift['chain_missing']}", sd],
                    "lift_missing_target.txt", out),
        MapToolCase("lift_split_block", tool, [f"I={lift['split_map']}",
                                               f"CHAIN={lift['chain']}", sd],
                    "lift_split_block.txt", out),
        MapToolCase("lift_dup_locus", tool, [f"I={lift['dup_map']}",
                                             f"CHAIN={lift['dup_chain']}", sd],
                    "lift_dup_locus.txt", out),
    ]
    return cases


def error_maps(out):
    """The 25 text and 9 VCF maps of spec-HaplotypeMap sections 1 and 2 on
    chr1 and chr2 of the foundation reference, positions moved to where chr1
    has the probe reference's base; the paths."""
    out = Path(out)
    sequences = reference(out)
    positions = {}
    for p, base in fx.PROBE_BASES.items():
        q = 1000 + 10 * p
        while sequences["chr1"][q - 1] != base:
            q += 1
        positions[p] = q
    return fx.error_maps(out, a=("chr1", 60000), b=("chr2", 40000), positions=positions)


# ---------------------------------------------------------------- the corpus

def stamp():
    digest = hashlib.sha256()
    for path in (Path(__file__), ROOT / "tests" / "data" / "make_fingerprint_fixtures.py"):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def corpus(out=DEFAULT_OUT):
    """Everything above under `out`, rewritten when the generators changed."""
    out = Path(out)
    mark = out / "stamp"
    if mark.exists() and mark.read_text() == stamp():
        return out
    out.mkdir(parents=True, exist_ok=True)
    maps(out)
    for name in MAPS:
        people(out, name)
    for seed in CASE_SEEDS:
        case(out, seed)
    map_tool_cases(out)
    error_maps(out)
    mark.write_text(stamp())
    return out


if __name__ == "__main__":
    print(corpus(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_OUT))
    sys.exit(os.EX_OK)
