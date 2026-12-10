"""Differential fuzzer: seeded random BAMs through Picard 3.5.0 and bammetrics
(parity plan section 5.4), with a shrinker for the failures.

    python tests/concordance/fuzz.py --seed 1 --n 200 [--jobs 8] [--out target/fuzz]

One example is a BamSpec drawn from `random.Random(seed * 1_000_003 + index)`:
1 to 3 contigs of 1 to 5 kb with N runs, lower-case and IUPAC bases; 0 to 3
read groups with or without SM, LB and PU; up to 40 templates, paired or
single, with read lengths from {1, 36, 100, 150, 1000}, CIGARs over
M I D S H N = X P, MAPQ from {0, 1, 19, 20, 21, 60, 255}, base qualities from
{0, 2, 19, 20, 21, 40, 93}, flag combinations, tags MC (right, wrong or
missing), MQ, SA, XN, OQ, RG, NM, MD, BC and BX, Illumina-style or plain
read names with clustered tile coordinates, duplicate sets with copies of
the sequence, unmapped mates and templates, and empty files.

Each example runs seven commands on both tools, with options drawn from a
small menu: CollectMultipleMetrics with every program (seven files),
CollectDuplicateMetrics, EstimateLibraryComplexity, MarkDuplicatesWithMateCigar
and SimpleMarkDuplicatesWithMateCigar (the last two also write a BAM, compared
as `samtools view` text), UmiAwareMarkDuplicatesWithMateCigar (the same, plus
its UMI metrics file; `umi_spec` puts an `RX` on every record) and
CollectIndependentReplicateMetrics (a VCF of het sites from `replicate_vcf`,
`MATRIX_OUTPUT` as a second file). The two mate-cigar tools read the example with
every `MC` tag right (`mate_cigar_spec`: the mate's CIGAR on each record
whose mate is mapped, none elsewhere), as `samtools fixmate -m` leaves a
coordinate-sorted BAM; the other three read the example as drawn. Picard output is
cached by the sha256 of the BAM bytes and the arguments under
`<out>/cache`. A mismatch is any file present on one side only, any file
differing after the header lines, or one tool failing where the other
succeeds; a case where both fail is counted apart (BOTH-ERR), never as
agreement.

A failing example is shrunk with ddmin over its templates (mates stay
together, the header stays) to the fewest templates that still fail, and
written to tests/concordance/regressions/<sha8>.sam with <sha8>.fa (the
reference), <sha8>.args (the failing command) and <sha8>.picard.txt
(Picard's files). test_regressions.py replays every case in that folder.
"""
import argparse
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from cases import BAMMETRICS, ROOT  # noqa: E402
from compare import body, diff_bam  # noqa: E402
from run_picard import picard_env  # noqa: E402

REGRESSIONS = Path(__file__).parent / "regressions"
# Tools that write a BAM: `O=` is added beside the metrics file, and the BAMs
# are compared as `samtools view` text.
BAM_TOOLS = {"MarkDuplicatesWithMateCigar", "SimpleMarkDuplicatesWithMateCigar",
             "UmiAwareMarkDuplicatesWithMateCigar"}
UMI_TOOL = "UmiAwareMarkDuplicatesWithMateCigar"
REPLICATE_TOOL = "CollectIndependentReplicateMetrics"
FINGERPRINT_TOOL = "CheckFingerprint"
CROSSCHECK_TOOLS = ("CrosscheckFingerprints", "CrosscheckReadGroupFingerprints")
CLUSTER_TOOL = "ClusterCrosscheckMetrics"
# Tools that read the fingerprint example (`fingerprint_spec`) and exit with a status after
# writing their files: 2 for CheckFingerprint (no valid check), 1 for the crosscheck tools
# (a mismatch).
# The W28 seeded tools (ruling R28): two write a VCF (`out.vcf` and its `.idx`, compared as
# record lines), one a metrics file. They read the example's reference, map and `fingerprint_spec`
# BAM, and Picard exits 0 after five writer failures that bammetrics refuses with exit 1.
SEEDED_VCF_TOOLS = ("ExtractFingerprint", "IdentifyContaminant")
SEEDED_METRICS_TOOL = "CalculateFingerprintMetrics"
SEEDED_TOOLS = (*SEEDED_VCF_TOOLS, SEEDED_METRICS_TOOL)
SWALLOWED = ": Picard 3.5.0 logs this and exits 0"
FINGERPRINT_TOOLS = (FINGERPRINT_TOOL, *CROSSCHECK_TOOLS, *SEEDED_TOOLS)
STATUS_AFTER_FILES = {FINGERPRINT_TOOL: 2, **{tool: 1 for tool in CROSSCHECK_TOOLS}}
SEEDED_CAPS = (0, 1, 5, 20, 50, 200)
FINGERPRINT_BLOCK = 1500
PAIRED, PROPER, UNMAPPED, MATE_UNMAPPED, REVERSE, MATE_REVERSE = 0x1, 0x2, 0x4, 0x8, 0x10, 0x20
FIRST, SECOND, SECONDARY, QCFAIL, DUPLICATE, SUPPLEMENTARY = 0x40, 0x80, 0x100, 0x200, 0x400, 0x800
READ_LENGTHS = (1, 36, 100, 150, 1000)
MAPQS = (0, 1, 19, 20, 21, 60, 255)
QUALITIES = (0, 2, 19, 20, 21, 40, 93)
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
SILENT = "VALIDATION_STRINGENCY=SILENT"


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


# --- the spec ------------------------------------------------------------------------

class Template:
    def __init__(self, name, records):
        self.name = name
        self.records = records  # SAM lines without the name


class BamSpec:
    def __init__(self, contigs, groups, templates, sort_order="coordinate"):
        self.contigs = contigs        # [(name, sequence)]
        self.groups = groups          # [(id, {field: value})]
        self.templates = templates
        self.sort_order = sort_order

    def header(self):
        lines = [f"@HD\tVN:1.6\tSO:{self.sort_order}"]
        lines += [f"@SQ\tSN:{name}\tLN:{len(seq)}" for name, seq in self.contigs]
        for rg_id, fields in self.groups:
            lines.append("@RG\tID:" + rg_id + "".join(f"\t{k}:{v}" for k, v in fields.items()))
        return "\n".join(lines) + "\n"

    def sam_text(self):
        text = self.header()
        for template in self.templates:
            for record in template.records:
                text += template.name + "\t" + record + "\n"
        return text

    def subset(self, templates):
        return BamSpec(self.contigs, self.groups, templates, self.sort_order)


def random_sequence(rng, length):
    bases = [rng.choice("ACGT") for _ in range(length)]
    for _ in range(rng.choice((0, 0, 1, 2))):
        start = rng.randrange(length)
        for i in range(start, min(length, start + rng.randint(1, 40))):
            bases[i] = "N"
    for _ in range(rng.choice((0, 0, 3))):
        i = rng.randrange(length)
        bases[i] = rng.choice("RYKMSWBDHVrykmswbdhv")
    if rng.random() < 0.3:
        start = rng.randrange(length)
        for i in range(start, min(length, start + rng.randint(1, 200))):
            bases[i] = bases[i].lower()
    return "".join(bases)


def random_cigar(rng, read_length, max_span):
    """A CIGAR consuming `read_length` query bases, spanning at most
    `max_span` reference bases. Returns (cigar, reference span)."""
    if read_length == 0:
        return "*", 0
    ops = []
    remaining = read_length
    left_hard = rng.choice((0, 0, 0, 3))
    right_hard = rng.choice((0, 0, 0, 5))
    left_soft = rng.choice((0, 0, 0, 1, 10)) if remaining > 1 else 0
    left_soft = min(left_soft, remaining - 1)
    remaining -= left_soft
    right_soft = rng.choice((0, 0, 0, 2, 7)) if remaining > 1 else 0
    right_soft = min(right_soft, remaining - 1)
    remaining -= right_soft
    middle = []
    span = 0
    first = True
    while remaining > 0:
        kind = rng.choice("MMMMM=XIDNP") if not first else rng.choice("MMM=X")
        first = False
        if kind in "M=X":
            n = rng.randint(1, remaining)
            middle.append((n, kind))
            remaining -= n
            span += n
        elif kind == "I":
            n = rng.randint(1, remaining)
            middle.append((n, "I"))
            remaining -= n
        elif kind == "D":
            middle.append((rng.randint(1, 5), "D"))
            span += middle[-1][0]
        elif kind == "N":
            middle.append((rng.randint(1, 300), "N"))
            span += middle[-1][0]
        else:
            middle.append((rng.randint(1, 3), "P"))
    while middle and middle[-1][1] in "IDNP":
        last = middle.pop()
        if last[1] == "I":
            remaining += last[0]
        elif last[1] in "DN":
            span -= last[0]
    if remaining:
        middle.append((remaining, "M"))
        span += remaining
    if span > max_span:
        return None, None
    if left_hard:
        ops.append((left_hard, "H"))
    if left_soft:
        ops.append((left_soft, "S"))
    ops += middle
    if right_soft:
        ops.append((right_soft, "S"))
    if right_hard:
        ops.append((right_hard, "H"))
    merged = []
    for n, kind in ops:
        if merged and merged[-1][1] == kind:
            merged[-1] = (merged[-1][0] + n, kind)
        else:
            merged.append((n, kind))
    return "".join(f"{n}{k}" for n, k in merged), span


def read_name(rng, index, cluster):
    tile, x, y = cluster
    form = rng.choice(("7", "7", "5", "plain", "6"))
    x += rng.choice((0, 0, 1, 50, 99, 100, 101, 2500, 10_000))
    y += rng.choice((0, 0, 1, 100, 3000))
    if form == "7":
        return f"M{index % 2}:1:FC0:{1 + index % 2}:{tile}:{x}:{y}"
    if form == "5":
        return f"M0:1:{tile}:{x}:{y}"
    if form == "6":
        return f"M0:1:FC0:{tile}:{x}:{y}"
    return f"r{index}"


def random_quals(rng, length):
    kind = rng.random()
    if kind < 0.2:
        q = rng.choice(QUALITIES)
        return "".join(chr(33 + q) for _ in range(length))
    return "".join(chr(33 + rng.choice(QUALITIES)) for _ in range(length))


def random_tags(rng, mapped, mate_cigar, mate_mapq, rg, seq):
    tags = []
    if rg is not None:
        tags.append(f"RG:Z:{rg}")
    if mate_cigar is not None:
        choice = rng.choice(("right", "right", "missing", "wrong"))
        if choice == "right":
            tags.append(f"MC:Z:{mate_cigar}")
        elif choice == "wrong":
            tags.append(f"MC:Z:{rng.randint(1, 50)}M")
    if mate_mapq is not None and rng.random() < 0.7:
        tags.append(f"MQ:i:{mate_mapq}")
    if mapped and rng.random() < 0.15:
        tags.append("SA:Z:c1,100,+,10M,60,0;")
    if rng.random() < 0.1:
        tags.append(f"XN:i:{rng.choice((1, 2))}")
    # An OQ shorter than the read makes Picard's QualityScoreDistribution
    # throw (a both-fail case the read-level tests cover), so OQ is as long
    # as the read or one base longer.
    if rng.random() < 0.3:
        tags.append("OQ:Z:" + random_quals(rng, len(seq) + rng.choice((0, 0, 0, 1))))
    if mapped and rng.random() < 0.3:
        tags.append(f"NM:i:{rng.randint(0, 5)}")
    if rng.random() < 0.2:
        tags.append(f"BC:Z:{rng.choice(('ACGT', 'TTTT'))}")
    if rng.random() < 0.2:
        tags.append(f"BX:Z:{rng.choice(('AAAA', 'CCCC'))}")
    return tags


def mate_cigar_spec(spec):
    """The spec with every `MC` tag right: each paired primary record whose
    mate is mapped carries the mate's CIGAR, every other record none. The
    random draws of `random_tags` (a wrong or missing `MC`) are undone, so the
    mate-cigar tools read what `samtools fixmate -m` writes. Draws nothing."""
    templates = []
    for template in spec.templates:
        fields = [record.split("\t") for record in template.records]
        primary = [f for f in fields
                   if int(f[0]) & PAIRED and not int(f[0]) & (SECONDARY | SUPPLEMENTARY)]
        records = []
        for f in fields:
            kept = [t for t in f[10:] if not t.startswith("MC:")]
            flag = int(f[0])
            mates = [m for m in primary if m is not f
                     and (int(m[0]) & (FIRST | SECOND)) != (flag & (FIRST | SECOND))]
            if (any(f is m for m in primary) and len(primary) == 2 and mates and not flag & MATE_UNMAPPED
                    and mates[0][4] != "*"):
                kept.append(f"MC:Z:{mates[0][4]}")
            records.append("\t".join(f[:10] + kept))
        templates.append(Template(template.name, records))
    return spec.subset(templates)


# Four base UMIs: the templates of a duplicate set then share UMIs or sit one
# base apart, so the families of UmiAware are not all singletons.
UMI_POOL = ("ACGTAC", "ACGTTC", "TTGACA", "GGCATT")


def template_umi(name):
    """The 6-base UMI of a template: one of `UMI_POOL` chosen by the SHA-256 of
    its name, in 1 template of 10 with one base changed, in 1 of 25 with an `N`."""
    d = hashlib.sha256(name.encode()).digest()
    umi = list(UMI_POOL[d[0] % len(UMI_POOL)])
    if d[1] % 10 == 0:
        i = d[2] % 6
        umi[i] = "ACGT"[(("ACGT".index(umi[i]) + 1 + d[3] % 3) % 4)]
    if d[4] % 25 == 0:
        umi[d[5] % 6] = "N"
    return "".join(umi)


def template_barcode_quality(name):
    """`QX` of a template: `IIIIII`, in 1 template of 8 `######`."""
    d = hashlib.sha256(b"qx" + name.encode()).digest()
    return "######" if d[0] % 8 == 0 else "IIIIII"


def known_groups(spec):
    """True for 3 specs in 4 (by the SHA-256 of the header): every record of
    the spec then names the first read group of its header, one library. UmiAware
    fails on a record with no read group and, as Picard's metrics loop keeps
    one UMI length for the whole run, on a second library whose UMIs have no
    `N`; the other specs keep the drawn groups and fail both tools alike."""
    return bool(spec.groups) and hashlib.sha256(spec.header().encode()).digest()[0] % 4 != 0


def umi_spec(spec, with_quality=False):
    """The spec with an `RX` UMI (and `QX` when asked) on every record of each
    template, mates equal, any earlier `RX` or `QX` replaced; in 3 specs of 4
    every record gets the first read group (`known_groups`). Draws nothing."""
    templates = []
    fix = known_groups(spec)
    for template in spec.templates:
        tags = [f"RX:Z:{template_umi(template.name)}"]
        if with_quality:
            tags.append(f"QX:Z:{template_barcode_quality(template.name)}")
        records = []
        for record in template.records:
            f = record.split("\t")
            kept = [t for t in f[10:] if not t.startswith(("RX:", "QX:"))]
            if fix:
                kept = [t for t in kept if not t.startswith("RG:")] + [f"RG:Z:{spec.groups[0][0]}"]
            records.append("\t".join(f[:10] + kept + tags))
        templates.append(Template(template.name, records))
    return spec.subset(templates)


def replicate_vcf_text(spec):
    """VCF of het sites over the spec's contigs: one sample `S`, a site where
    the hash of (contig, position) mod 40 is 0 and the reference base is
    upper-case ACGT; `0/1`, one in 5 `1|0`; GQ 99, one in 10 GQ 80; ALT the next
    base of `ACGT` after REF. Draws nothing."""
    lines = ["##fileformat=VCFv4.2",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">']
    lines += [f"##contig=<ID={name},length={len(seq)}>" for name, seq in spec.contigs]
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS")
    for name, seq in spec.contigs:
        for pos in range(1, len(seq) + 1):
            d = hashlib.sha256(f"{name}:{pos}".encode()).digest()
            if int.from_bytes(d[:4], "big") % 40 != 0 or seq[pos - 1] not in "ACGT":
                continue
            ref = seq[pos - 1]
            alt = "ACGT"[("ACGT".index(ref) + 1) % 4]
            gt = "1|0" if d[4] % 5 == 0 else "0/1"
            gq = 80 if d[5] % 10 == 0 else 99
            lines.append(f"{name}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ\t{gt}:{gq}")
    return "\n".join(lines) + "\n"


def replicate_vcf(spec, fasta):
    """Write `example.vcf` beside `fasta`; returns its path."""
    path = fasta.with_name("example.vcf")
    path.write_text(replicate_vcf_text(spec))
    return path


def fingerprint_hash(*parts):
    return hashlib.sha256(":".join(map(str, parts)).encode()).digest()


def fingerprint_blocks(spec):
    """The haplotype blocks of the fuzz example: per contig one block for each 1,500
    bases (at least one), each of one to three SNPs. SNP positions, maf, alleles and the
    genotype of sample `S` come from the SHA-256 of (contig, block, k): allele1 is the
    reference base half the time, allele2 another base. A block is
    `(maf_text, [(contig, pos, name, allele1, allele2, genotype)])`, genotype 0/0, 0/1,
    1/1 or ./. Draws nothing from any rng."""
    blocks = []
    for contig, seq in spec.contigs:
        count = max(1, len(seq) // FINGERPRINT_BLOCK)
        for b in range(count):
            lo, hi = b * len(seq) // count + 1, (b + 1) * len(seq) // count
            head = fingerprint_hash(contig, b)
            maf = f"{0.05 + (head[0] % 46) / 100:.2f}"
            snps, seen = [], set()
            for k in range(1 + head[1] % 3):
                d = fingerprint_hash(contig, b, k)
                pos = lo + int.from_bytes(d[:4], "big") % (hi - lo + 1)
                if pos in seen:
                    continue
                seen.add(pos)
                ref = seq[pos - 1].upper()
                ref = ref if ref in "ACGT" else "ACGT"[d[4] % 4]
                others = [c for c in "ACGT" if c != ref]
                other = others[d[5] % 3]
                allele1, allele2 = (ref, other) if d[6] % 2 == 0 else (other, ref)
                genotype = "./." if d[7] % 12 == 0 else ("0/0", "0/1", "1/1")[d[8] % 3]
                snps.append((contig, pos, f"fp_{contig}_{b}_{k}", allele1, allele2, genotype))
            blocks.append((maf, snps))
    return blocks


def fingerprint_map(spec, fasta):
    """Write `example.haplotype_map.txt` beside `fasta` (the text map of
    `fingerprint_blocks`, the dictionary of the spec's contigs); returns its path."""
    lines = ["@HD\tVN:1.6"] + [f"@SQ\tSN:{n}\tLN:{len(s)}" for n, s in spec.contigs]
    lines.append("#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP")
    for maf, snps in fingerprint_blocks(spec):
        for at, (contig, pos, name, a1, a2, _) in enumerate(snps):
            row = [contig, str(pos), name, a1, a2, maf]
            if at:
                row.append(snps[0][2])
            lines.append("\t".join(row))
    path = fasta.with_name("example.haplotype_map.txt")
    path.write_text("\n".join(lines) + "\n")
    return path


def fingerprint_vcf(spec, fasta):
    """Write `example_genotypes.vcf` beside `fasta`: one record per SNP of
    `fingerprint_blocks`, sample `S`, REF the major allele when it is the reference base
    and else the other allele; returns its path."""
    lines = ["##fileformat=VCFv4.2",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    lines += [f"##contig=<ID={n},length={len(s)}>" for n, s in spec.contigs]
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS")
    order = {name: i for i, (name, _) in enumerate(spec.contigs)}
    records = []
    for _, snps in fingerprint_blocks(spec):
        for contig, pos, name, a1, a2, genotype in snps:
            real = dict(spec.contigs)[contig][pos - 1].upper()
            ref, alt = (real, a2 if real == a1 else a1) if real in (a1, a2) else (a1, a2)
            records.append((order[contig], pos, "\t".join(
                [contig, str(pos), name, ref, alt, "50", "PASS", ".", "GT", genotype])))
    lines += [r[2] for r in sorted(records)]
    path = fasta.with_name("example_genotypes.vcf")
    path.write_text("\n".join(lines) + "\n")
    return path


def fingerprint_spec(spec):
    """The spec CheckFingerprint reads. In 3 specs of 4 (the SHA-256 of the header, as
    `known_groups`; the spec needs a read group) every read group is of one sample `S`
    and each record names one of the groups, chosen by the SHA-256 of its template name
    (mates alike), so the tool does not stop at a second sample or a record with no
    read group; the other specs keep what was drawn and fail both tools alike.
    Draws nothing."""
    if not known_groups(spec):
        return spec
    groups = [(g, {**fields, "SM": "S"}) for g, fields in spec.groups]
    templates = []
    for template in spec.templates:
        d = hashlib.sha256(b"fp" + template.name.encode()).digest()
        group = groups[d[0] % len(groups)][0]
        records = []
        for record in template.records:
            f = record.split("\t")
            kept = [t for t in f[10:] if not t.startswith("RG:")] + [f"RG:Z:{group}"]
            records.append("\t".join(f[:10] + kept))
        templates.append(Template(template.name, records))
    return BamSpec(spec.contigs, groups, templates, spec.sort_order)


def input_spec(tool, spec):
    """The spec a tool reads: the mate-cigar tools get every `MC` right (R9),
    UmiAware an `RX` on every record too, the replicate tool `RX` and `QX` (its
    duplicate sets need `MC` as Simple's do), CheckFingerprint known read groups of
    one sample (`fingerprint_spec`)."""
    if tool in FINGERPRINT_TOOLS:
        return fingerprint_spec(spec)
    if tool == UMI_TOOL:
        return umi_spec(mate_cigar_spec(spec))
    if tool == REPLICATE_TOOL:
        return umi_spec(mate_cigar_spec(spec), with_quality=True)
    return mate_cigar_spec(spec) if tool in BAM_TOOLS else spec


def rebind(args, fasta):
    """`args` with the `R=`, `V=`, `G=` and `H=` paths of an example's inputs."""
    named = {"R=": fasta, "V=": fasta.with_name("example.vcf"),
             "G=": fasta.with_name("example_genotypes.vcf"),
             "H=": fasta.with_name("example.haplotype_map.txt")}
    return [next((f"{key}{path}" for key, path in named.items() if a.startswith(key)), a)
            for a in args]


def random_spec(rng):
    contigs = [(f"c{i + 1}", random_sequence(rng, rng.choice((1000, 1500, 2000, 5000))))
               for i in range(rng.choice((1, 1, 2, 3)))]
    groups = []
    for i in range(rng.choice((0, 1, 1, 2, 3))):
        fields = {}
        if rng.random() < 0.85:
            fields["SM"] = rng.choice(("S1", "S2"))
        if rng.random() < 0.8:
            fields["LB"] = rng.choice(("L1", "L2", "L3"))
        if rng.random() < 0.8:
            fields["PU"] = rng.choice(("P1", "P2", "P3"))
        groups.append((f"rg{i}", fields))
    group_ids = [g for g, _ in groups] + [None] + (["ghost"] if rng.random() < 0.3 else [])
    templates = []
    count = rng.choice((0, 1, 2, 5, 10, 20, 40))
    clusters = [(rng.choice((1101, 1102)), rng.randint(1000, 10_000), rng.randint(1000, 10_000))
                for _ in range(max(1, count // 3))]
    sequences = {}
    index = 0
    for _ in range(count):
        index += 1
        copies = rng.choice((1, 1, 1, 2, 3))
        contig, seq = rng.choice(contigs)
        length1 = rng.choice([n for n in READ_LENGTHS if n <= len(seq) - 10])
        length2 = rng.choice([n for n in READ_LENGTHS if n <= len(seq) - 10])
        pos1 = rng.randint(1, max(1, len(seq) - length1 - 400))
        pos2 = min(len(seq) - length2, pos1 + rng.choice((0, 1, 50, 200, 300, 350)))
        paired = rng.random() < 0.75
        key = (contig, pos1, pos2)
        if key not in sequences:
            s1 = seq[pos1 - 1:pos1 - 1 + length1].upper().replace("N", rng.choice("ACGT"))
            s2 = seq[pos2 - 1:pos2 - 1 + length2].upper().replace("N", rng.choice("ACGT"))
            sequences[key] = (s1, s2)
        s1, s2 = sequences[key]
        for copy in range(copies):
            index += 1
            name = read_name(rng, index, rng.choice(clusters))
            rg = rng.choice(group_ids)
            mutated1 = list(s1)
            for _ in range(rng.choice((0, 0, 1, 3))):
                k = rng.randrange(len(mutated1))
                mutated1[k] = rng.choice("ACGTN")
            mutated1 = "".join(mutated1)
            dup = DUPLICATE if copy > 0 and rng.random() < 0.5 else 0
            qcfail = QCFAIL if rng.random() < 0.1 else 0
            if not paired:
                flag = rng.choice((0, REVERSE)) | dup | qcfail
                if rng.random() < 0.1:
                    flag |= UNMAPPED
                flag |= rng.choice((0, 0, 0, 0, SECONDARY, SUPPLEMENTARY))
                if rng.random() < 0.05:
                    flag |= SECOND
                templates.append(Template(name, [single_record(rng, flag, contig, pos1, mutated1, rg,
                                                               len(seq))]))
                continue
            reverse1 = rng.random() < 0.5
            reverse2 = not reverse1 if rng.random() < 0.8 else reverse1
            unmapped = rng.choice((None, None, None, None, 1, 2, "both"))
            records = pair_records(rng, contig, pos1, pos2, mutated1, s2, reverse1, reverse2, rg,
                                   unmapped, dup | qcfail, len(seq))
            templates.append(Template(name, records))
    return BamSpec(contigs, groups, templates)


def single_record(rng, flag, contig, pos, seq, rg, contig_length):
    seq_text = revcomp(seq) if flag & REVERSE else seq
    if flag & UNMAPPED:
        tags = random_tags(rng, False, None, None, rg, seq_text)
        return "\t".join([str(flag), "*", "0", "0", "*", "*", "0", "0", seq_text,
                          random_quals(rng, len(seq_text)), *tags])
    cigar, _ = random_cigar(rng, len(seq), contig_length - pos + 1)
    if cigar is None:
        cigar = f"{len(seq)}M" if pos + len(seq) - 1 <= contig_length else "*"
        if cigar == "*":
            flag |= UNMAPPED
            return single_record(rng, flag, contig, pos, seq, rg, contig_length)
    tags = random_tags(rng, True, None, None, rg, seq_text)
    if flag & SUPPLEMENTARY and rng.random() < 0.5:
        half = max(1, len(seq_text) // 2)
        seq_text = seq_text[:half]
        cigar = f"{len(seq) - half}H{half}M"
        if pos + half - 1 > contig_length:
            cigar = f"{len(seq) - half}H{contig_length - pos + 1}M{half - (contig_length - pos + 1)}S"
    return "\t".join([str(flag), contig, str(pos), str(rng.choice(MAPQS)), cigar, "*", "0", "0",
                      seq_text, random_quals(rng, len(seq_text)), *tags])


def pair_records(rng, contig, pos1, pos2, s1, s2, reverse1, reverse2, rg, unmapped, extra_flag,
                 contig_length):
    ends = []
    for i, (pos, seq, reverse) in enumerate(((pos1, s1, reverse1), (pos2, s2, reverse2))):
        mapped = unmapped not in ("both", i + 1)
        cigar, span = (random_cigar(rng, len(seq), contig_length - pos + 1) if mapped else ("*", 0))
        if mapped and cigar is None:
            mapped = False
            cigar, span = "*", 0
        ends.append({"pos": pos, "seq": seq, "reverse": reverse, "mapped": mapped, "cigar": cigar,
                     "span": span, "mapq": rng.choice(MAPQS)})
    records = []
    both_mapped = ends[0]["mapped"] and ends[1]["mapped"]
    if both_mapped:
        left = min(ends[0]["pos"], ends[1]["pos"])
        right = max(ends[0]["pos"] + ends[0]["span"], ends[1]["pos"] + ends[1]["span"])
        tlen = right - left
    for i, end in enumerate(ends):
        mate = ends[1 - i]
        flag = PAIRED | (FIRST if i == 0 else SECOND) | extra_flag
        if both_mapped and rng.random() < 0.8:
            flag |= PROPER
        if not end["mapped"]:
            flag |= UNMAPPED
        if not mate["mapped"]:
            flag |= MATE_UNMAPPED
        if end["reverse"]:
            flag |= REVERSE
        if mate["reverse"]:
            flag |= MATE_REVERSE
        seq_text = revcomp(end["seq"]) if end["reverse"] else end["seq"]
        if end["mapped"]:
            rname, pos, mapq, cigar = contig, end["pos"], end["mapq"], end["cigar"]
        elif mate["mapped"]:
            rname, pos, mapq, cigar = contig, mate["pos"], 0, "*"
        else:
            rname, pos, mapq, cigar = "*", 0, 0, "*"
        if mate["mapped"]:
            rnext, pnext = "=" if rname == contig else contig, mate["pos"]
        elif end["mapped"]:
            rnext, pnext = "=", end["pos"]
        else:
            rnext, pnext = "*", 0
        if both_mapped:
            this_tlen = tlen if end["pos"] <= mate["pos"] else -tlen
            if end["pos"] == mate["pos"]:
                this_tlen = tlen if i == 0 else -tlen
            if rng.random() < 0.05:
                this_tlen = 0
        else:
            this_tlen = 0
        tags = random_tags(rng, end["mapped"], mate["cigar"] if mate["mapped"] else None,
                           mate["mapq"] if mate["mapped"] else None, rg, seq_text)
        records.append("\t".join([str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext),
                                  str(this_tlen), seq_text, random_quals(rng, len(seq_text)), *tags]))
    return records


# --- running --------------------------------------------------------------------------

def write_inputs(spec, directory):
    """ref.fa (+ .fai, .dict) and example.bam (+ .bai) in `directory`."""
    directory.mkdir(parents=True, exist_ok=True)
    fasta = directory / "ref.fa"
    with open(fasta, "w") as out:
        for name, seq in spec.contigs:
            out.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True, capture_output=True)
    with open(directory / "ref.dict", "w") as out:
        out.write("@HD\tVN:1.6\n")
        for name, seq in spec.contigs:
            out.write(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
    sam = directory / "example.sam"
    sam.write_text(spec.sam_text())
    bam = directory / "example.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True, capture_output=True)
    subprocess.run(["samtools", "index", str(bam)], check=True, capture_output=True)
    replicate_vcf(spec, fasta)
    fingerprint_map(spec, fasta)
    fingerprint_vcf(spec, fasta)
    return bam, fasta


def random_commands(rng, bam, fasta):
    """Three (tool, arguments) sets for one example; `O` or `M` is added at run time."""
    multiple = [f"R={fasta}", "PROGRAM=CollectGcBiasMetrics", "PROGRAM=CollectQualityYieldMetrics"]
    for level in rng.sample(("SAMPLE", "LIBRARY", "READ_GROUP"), rng.choice((0, 0, 1, 2, 3))):
        multiple.append(f"LEVEL={level}")
    extras = [
        "EXTRA_ARGUMENT=CollectInsertSizeMetrics::MINIMUM_PCT=0",
        "EXTRA_ARGUMENT=CollectInsertSizeMetrics::HISTOGRAM_WIDTH=300",
        "EXTRA_ARGUMENT=CollectInsertSizeMetrics::INCLUDE_DUPLICATES=true",
        "EXTRA_ARGUMENT=CollectGcBiasMetrics::SCAN_WINDOW_SIZE=50",
        "EXTRA_ARGUMENT=CollectGcBiasMetrics::ALSO_IGNORE_DUPLICATES=true",
        "EXTRA_ARGUMENT=CollectGcBiasMetrics::IS_BISULFITE_SEQUENCED=true",
        "EXTRA_ARGUMENT=CollectAlignmentSummaryMetrics::MAX_INSERT_SIZE=300",
        "EXTRA_ARGUMENT=CollectAlignmentSummaryMetrics::IS_BISULFITE_SEQUENCED=true",
        "EXTRA_ARGUMENT=QualityScoreDistribution::INCLUDE_NO_CALLS=true",
        "EXTRA_ARGUMENT=MeanQualityByCycle::ALIGNED_READS_ONLY=true",
        "EXTRA_ARGUMENT=CollectBaseDistributionByCycle::PF_READS_ONLY=true",
        "EXTRA_ARGUMENT=CollectQualityYieldMetrics::OQ=false",
    ]
    multiple += rng.sample(extras, rng.choice((0, 1, 2, 3)))
    if rng.random() < 0.1:
        multiple.append(f"STOP_AFTER={rng.choice((1, 3, 17))}")
    duplicate = []
    complexity = []
    if rng.random() < 0.5:
        complexity.append(f"MIN_IDENTICAL_BASES={rng.choice((3, 5, 8))}")
    if rng.random() < 0.5:
        complexity.append(f"MAX_DIFF_RATE={rng.choice((0, 0.03, 0.1))}")
    if rng.random() < 0.5:
        complexity.append(f"MIN_MEAN_QUALITY={rng.choice((0, 20, 30))}")
    if rng.random() < 0.5:
        complexity.append(f"OPTICAL_DUPLICATE_PIXEL_DISTANCE={rng.choice((10, 100, 2500))}")
    if rng.random() < 0.3:
        complexity.append(f"MIN_GROUP_COUNT={rng.choice((1, 2))}")
    if rng.random() < 0.2:
        complexity.append("READ_NAME_REGEX=null")
    if rng.random() < 0.2:
        complexity.append(f"MAX_READ_LENGTH={rng.choice((20, 50))}")
    if rng.random() < 0.2:
        complexity.append(f"{rng.choice(('BARCODE_TAG=BC', 'READ_ONE_BARCODE_TAG=BX'))}")
    # Drawn after the three old commands, so their arguments and cache keys stay.
    mate_cigar = {"MarkDuplicatesWithMateCigar": [], "SimpleMarkDuplicatesWithMateCigar": []}
    for tool, args in mate_cigar.items():
        simple = tool.startswith("Simple")
        # Simple extends MarkDuplicates: Picard has neither option there.
        if not simple and rng.random() < 0.5:
            args.append(f"MINIMUM_DISTANCE={rng.choice((-1, 50, 300, 2000))}")
        if not simple and rng.random() < 0.3:
            args.append("SKIP_PAIRS_WITH_NO_MATE_CIGAR=false")
        if rng.random() < 0.3:
            args.append("REMOVE_DUPLICATES=true")
        if rng.random() < 0.5:
            strategies = ["TOTAL_MAPPED_REFERENCE_LENGTH", "RANDOM"]
            if simple:
                strategies.append("SUM_OF_BASE_QUALITIES")
            args.append(f"DUPLICATE_SCORING_STRATEGY={rng.choice(strategies)}")
        if rng.random() < 0.2:
            args.append("READ_NAME_REGEX=null")
        if rng.random() < 0.4:
            args.append(f"OPTICAL_DUPLICATE_PIXEL_DISTANCE={rng.choice((10, 100, 2500))}")
        if rng.random() < 0.2:
            args.append("PROGRAM_RECORD_ID=null")
        if rng.random() < 0.4:
            args.append("MAX_RECORDS_IN_RAM=7" if simple else "BLOCK_SIZE=2")
            if not simple:
                args.append("MAX_RECORDS_IN_RAM=3")
    # Drawn after the mate-cigar commands, so their arguments and cache keys stay.
    umi = []
    if rng.random() < 0.7:
        umi.append(f"MAX_EDIT_DISTANCE_TO_JOIN={rng.choice((0, 1, 2, 3))}")
    if rng.random() < 0.15:
        umi.append("DUPLEX_UMI=true")
    if rng.random() < 0.3:
        umi.append("MOLECULAR_IDENTIFIER_TAG=MI")
    if rng.random() < 0.5:
        umi.append("DUPLICATE_SCORING_STRATEGY="
                   + rng.choice(("SUM_OF_BASE_QUALITIES", "TOTAL_MAPPED_REFERENCE_LENGTH", "RANDOM")))
    if rng.random() < 0.3:
        umi.append("REMOVE_DUPLICATES=true")
    if rng.random() < 0.4:
        umi.append("MAX_RECORDS_IN_RAM=7")
    replicate = [f"V={fasta.with_name('example.vcf')}"]
    if rng.random() < 0.5:
        replicate.append(f"MINIMUM_MQ={rng.choice((0, 40))}")
    if rng.random() < 0.5:
        replicate.append(f"MINIMUM_BQ={rng.choice((0, 17))}")
    if rng.random() < 0.5:
        replicate.append(f"MINIMUM_BARCODE_BQ={rng.choice((0, 30))}")
    if rng.random() < 0.3:
        replicate.append("FILTER_UNPAIRED_READS=false")
    if rng.random() < 0.2:
        replicate.append("STOP_AFTER=3")
    # Drawn after the replicate command, so earlier arguments and cache keys stay.
    fingerprint = [f"G={fasta.with_name('example_genotypes.vcf')}",
                   f"H={fasta.with_name('example.haplotype_map.txt')}"]
    if rng.random() < 0.7:
        fingerprint.append(f"LOD={rng.choice((0, 3, 5))}")
    if rng.random() < 0.3:
        fingerprint.append("IGNORE_READ_GROUPS=true")
    return [("CollectMultipleMetrics", "O", multiple), ("CollectDuplicateMetrics", "M", duplicate),
            ("EstimateLibraryComplexity", "O", complexity),
            *[(tool, "M", args) for tool, args in mate_cigar.items()],
            (UMI_TOOL, "M", umi), (REPLICATE_TOOL, "O", replicate),
            (FINGERPRINT_TOOL, "O", fingerprint),
            *crosscheck_commands(rng, bam, fasta),
            *seeded_fingerprint_commands(rng, bam, fasta)]


def seeded_fingerprint_commands(rng, bam, fasta):
    """The three W28 tools on the example (ruling R28). C, LOCUS_MAX_READS, the extract flag
    and CALCULATE_BY come from the SHA-256 of the BAM's bytes (of its name when the file is not
    there), so the commands draw nothing from `rng` and earlier commands and cache keys stay.
    C runs 0.00 to 0.50, LOCUS_MAX_READS over 0, 1, 5, 20, 50 and 200."""
    path = Path(bam)
    digest = hashlib.sha256((path.read_bytes() if path.exists() else path.name.encode())
                            + b"seeded").digest()
    map_arg = f"H={fasta.with_name('example.haplotype_map.txt')}"
    c = f"C={digest[0] % 51 / 100:.2f}"
    cap = f"LOCUS_MAX_READS={SEEDED_CAPS[digest[1] % len(SEEDED_CAPS)]}"
    extract = [f"R={fasta}", map_arg, c, cap] + (["EXTRACT_CONTAMINATION=true"] if digest[2] % 2 else [])
    identify = [f"R={fasta}", map_arg, c, cap] + (["EXTRACT_CONTAMINATED=true"] if digest[3] % 2 else [])
    metrics = [map_arg, f"CALCULATE_BY={CROSSCHECK_BY[digest[4] % 4]}"]
    return [(SEEDED_VCF_TOOLS[0], "O", extract), (SEEDED_VCF_TOOLS[1], "O", identify),
            (SEEDED_METRICS_TOOL, "O", metrics)]


CROSSCHECK_BY = ("FILE", "SAMPLE", "LIBRARY", "READGROUP")


def crosscheck_commands(rng, bam, fasta):
    """The two crosscheck tools on the example (ruling R29). CROSSCHECK_BY of the first and
    the mode of the alias come from the SHA-256 of the BAM's bytes (of its name when the file
    is not there), one byte for each, so the commands draw nothing from `rng` (the argument says so: its state is the
    same after the call) and earlier commands and cache keys stay. Every read group is of
    sample `S` (`fingerprint_spec`), so a pair is an expected match; a mismatch exit comes
    from low depth."""
    path = Path(bam)
    digest = hashlib.sha256(path.read_bytes() if path.exists() else path.name.encode()).digest()
    map_arg = f"H={fasta.with_name('example.haplotype_map.txt')}"
    by = f"CROSSCHECK_BY={CROSSCHECK_BY[digest[0] % 4]}"
    # The alias refuses CROSSCHECK_BY: its own modes are read group, libraries and samples.
    mode = [[], ["CROSSCHECK_LIBRARIES=true"], ["CROSSCHECK_SAMPLES=true"]][digest[1] % 3]
    return [(CROSSCHECK_TOOLS[0], "O", [map_arg, by]), (CROSSCHECK_TOOLS[1], "O", [map_arg, *mode])]


def cache_key(bam, tool, args):
    digest = hashlib.sha256(bam.read_bytes())
    digest.update(json.dumps([tool, args]).encode())
    digest.update(b"picard-3.5.0")
    return digest.hexdigest()


def extra_outputs(tool, work):
    """The output arguments a tool takes beside its main file: the BAM of the
    BAM tools, the UMI metrics of UmiAware, the matrix of the replicate tool."""
    out = [f"O={work / 'out.bam'}"] if tool in BAM_TOOLS else []
    if tool == CROSSCHECK_TOOLS[0]:
        out.append(f"MATRIX_OUTPUT={work / 'out.matrix'}")
    if tool == UMI_TOOL:
        out.append(f"UMI_METRICS_FILE={work / 'out.umi_metrics'}")
    if tool == REPLICATE_TOOL:
        out.append(f"MATRIX_OUTPUT={work / 'out.matrix'}")
    return out


def out_name(tool):
    """The output file name: a VCF tool needs a VCF extension (Picard writes `.idx` beside)."""
    return "out.vcf" if tool in SEEDED_VCF_TOOLS else "out"


def wrote_with_status(tool, code, files):
    """CheckFingerprint exits 2 after writing both files when no check was valid, the
    crosscheck tools exit 1 after writing their files on an unexpected result: a run with
    that status and files is a result (its exit code is compared as `.exit`)."""
    return STATUS_AFTER_FILES.get(tool) == code and bool(files)


def run_picard(tool, bam, key, args, out_dir, cache):
    """Picard's files for one command, from the cache when seen before.
    Returns {suffix: bytes} or None when Picard failed."""
    entry = cache / cache_key(bam, tool, args)
    if not (entry / "status.json").exists() or (
            json.loads((entry / "status.json").read_text())["exit"] != 0
            and not (entry / "stderr.txt").exists()):
        work = out_dir / "picard_work"
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        bam_out = extra_outputs(tool, work)
        result = subprocess.run(["picard", tool, f"I={bam}", f"{key}={work / out_name(tool)}", *bam_out, SILENT, *args,
                                 "QUIET=true", "VERBOSITY=ERROR"], env=picard_env(),
                                stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        entry.mkdir(parents=True, exist_ok=True)
        (entry / "stderr.txt").write_bytes(result.stderr)
        for path in work.glob("out*"):
            shutil.copy(path, entry / path.name)
        (entry / "status.json").write_text(json.dumps({"exit": result.returncode}))
    status = json.loads((entry / "status.json").read_text())
    if status["exit"] != 0 and not wrote_with_status(tool, status["exit"], list(entry.glob("out*"))):
        return None
    files = {p.name[3:]: p.read_bytes() for p in entry.glob("out*")}
    if tool in FINGERPRINT_TOOLS:
        files[".exit"] = str(status["exit"]).encode()
    return files


def run_bammetrics(tool, bam, key, args, out_dir):
    work = out_dir / "bammetrics_work"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    bam_out = extra_outputs(tool, work)
    # Picard runs with SILENT (`run_picard`): the crosscheck tools read a record with no
    # read group as `<UNKNOWN>` under it, and fail at the default STRICT.
    silent = [SILENT] if tool in (*CROSSCHECK_TOOLS, *SEEDED_TOOLS) else []
    result = subprocess.run([str(BAMMETRICS), tool, f"I={bam}", f"{key}={work / out_name(tool)}",
                             *bam_out,
                             *silent, *args],
                            capture_output=True, text=True)
    (work / "stderr.txt").write_text(result.stderr)
    if result.returncode != 0 and not wrote_with_status(tool, result.returncode,
                                                         list(work.glob("out*"))):
        return None, result.stderr
    files = {p.name[3:]: p.read_bytes() for p in work.glob("out*")}
    if tool in FINGERPRINT_TOOLS:
        files[".exit"] = str(result.returncode).encode()
    return files, ""


def compare_command(tool, key, args, bam, out_dir, cache, extra=None):
    """None when the two tools agree, 'both-err' when both failed, else a
    description of the mismatch."""
    picard = run_picard(tool, bam, key, args, out_dir, cache)
    ours, stderr = run_bammetrics(tool, bam, key, args, out_dir)
    if picard is None and ours is None:
        return "both-err"
    if (ours is None and picard is not None and tool in SEEDED_VCF_TOOLS
            and SWALLOWED in stderr and not vcf_records_only(picard.get(".vcf", b""))):
        # Picard logged a writer failure and exited 0 with a header-only VCF or none: the
        # owner question of docs/07 R15, bammetrics exits 1 with no file.
        return "both-err"
    if picard is None:
        return f"{tool}: Picard failed, bammetrics wrote {sorted(ours)}"
    if ours is None:
        return f"{tool}: bammetrics failed ({stderr.strip()[:200]}), Picard wrote {sorted(picard)}"
    if set(picard) != set(ours):
        return f"{tool}: files Picard {sorted(picard)} bammetrics {sorted(ours)}"
    for suffix in sorted(picard):
        if suffix == ".bam":
            problems = diff_bam_bytes_as_text(picard[suffix], ours[suffix], out_dir)
            if problems:
                return f"{tool}: {problems[0]}"
        elif suffix == ".vcf":
            if vcf_record_lines(picard[suffix]) != vcf_record_lines(ours[suffix]):
                return f"{tool}: file {suffix!r} differs"
        elif suffix == ".vcf.idx":
            continue
        elif strip_headers(picard[suffix]) != strip_headers(ours[suffix]):
            return f"{tool}: file {suffix!r} differs"
    if tool in CROSSCHECK_TOOLS and "" in picard:
        return cluster_outcome(tool, picard[""], out_dir, cache, extra)
    return None


def cluster_outcome(tool, crosscheck_file, out_dir, cache, extra):
    """ClusterCrosscheckMetrics on the crosscheck metrics file Picard wrote, through both
    tools (ruling R29): None when they agree. `extra` (a list or None) receives the
    (tool, outcome, error) of the cluster run, so the counts are per tool."""
    work = out_dir / "cluster_work"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    source = work / "in.txt"
    source.write_bytes(crosscheck_file)
    entry = cache / hashlib.sha256(crosscheck_file + b"cluster picard-3.5.0").hexdigest()
    if not (entry / "status.json").exists():
        run = subprocess.run(["picard", CLUSTER_TOOL, f"INPUT={source}", f"OUTPUT={work / 'out'}",
                              "QUIET=true", "VERBOSITY=ERROR"], env=picard_env(),
                             stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        entry.mkdir(parents=True, exist_ok=True)
        (entry / "stderr.txt").write_bytes(run.stderr)
        for path in work.glob("out*"):
            shutil.copy(path, entry / path.name)
        (entry / "status.json").write_text(json.dumps({"exit": run.returncode}))
    picard_ok = json.loads((entry / "status.json").read_text())["exit"] == 0
    ours = subprocess.run([str(BAMMETRICS), CLUSTER_TOOL, f"INPUT={source}",
                           f"OUTPUT={work / 'ours'}"], capture_output=True, text=True)
    ours_ok = ours.returncode == 0
    if not picard_ok and not ours_ok:
        outcome = "both-err"
    elif picard_ok != ours_ok:
        outcome = f"{CLUSTER_TOOL} after {tool}: Picard ok {picard_ok}, bammetrics ok {ours_ok}"
    elif strip_headers((entry / "out").read_bytes()) != strip_headers((work / "ours").read_bytes()):
        outcome = f"{CLUSTER_TOOL} after {tool}: the clustered files differ"
    else:
        outcome = None
    if extra is not None:
        extra.append((CLUSTER_TOOL, "agree" if outcome is None else
                      ("both-err" if outcome == "both-err" else "mismatch"),
                      ours.stderr.strip()[:160]))
    return None if outcome in (None, "both-err") else outcome


def diff_bam_bytes_as_text(picard_bytes, ours_bytes, out_dir):
    """compare.diff_bam on two BAMs held as bytes."""
    work = out_dir / "bam_diff"
    work.mkdir(parents=True, exist_ok=True)
    (work / "picard.bam").write_bytes(picard_bytes)
    (work / "ours.bam").write_bytes(ours_bytes)
    return diff_bam(work / "picard.bam", work / "ours.bam")


def vcf_record_lines(data):
    """The lines of a VCF's text without its `##` lines (the date, the paths of the reference
    and the input differ between the two runs); the `#CHROM` line stays."""
    return [l for l in data.split(b"\n") if l and not l.startswith(b"##")]


def vcf_records_only(data):
    """The record lines of a VCF (no `#` line)."""
    return [l for l in vcf_record_lines(data) if not l.startswith(b"#")]


def strip_headers(data):
    lines = data.split(b"\n")
    kept, skip = [], False
    for line in lines:
        if skip:
            skip = False
            continue
        if line == b"## htsjdk.samtools.metrics.StringHeader":
            skip = True
            continue
        kept.append(line)
    return b"\n".join(kept)


def run_example(spec, commands_seed, out_dir, cache):
    """Every command of one example. Returns (mismatches, outcomes): outcomes
    holds (tool, 'agree' | 'both-err' | 'mismatch', bammetrics's error line)."""
    bam, fasta = write_inputs(spec, out_dir)
    inputs = {}
    for tool in (*BAM_TOOLS, REPLICATE_TOOL, *FINGERPRINT_TOOLS):
        # Tools that read the example as drawn are not in this table.
        kind = {UMI_TOOL: "umi", REPLICATE_TOOL: "replicate",
                **{t: "fingerprint" for t in FINGERPRINT_TOOLS}}.get(tool, "mate_cigar")
        if kind not in inputs:
            inputs[kind] = write_inputs(input_spec(tool, spec), out_dir / kind)
        inputs[tool] = inputs[kind]
    rng = random.Random(commands_seed)
    mismatches, outcomes = [], []
    for tool, key, args in random_commands(rng, bam, fasta):
        tool_bam, tool_fasta = inputs.get(tool, (bam, fasta))
        args = rebind(args, tool_fasta)
        outcome = compare_command(tool, key, args, tool_bam, out_dir, cache, outcomes)
        if outcome == "both-err":
            picard = picard_error(cache / cache_key(tool_bam, tool, args))
            ours = last_error(out_dir)
            same = "same message" if same_message(ours, picard) else f"Picard: {picard}"
            outcomes.append((tool, "both-err", f"{ours} | {same}"))
        elif outcome is not None:
            mismatches.append((tool, key, args, outcome))
            outcomes.append((tool, "mismatch", outcome))
        else:
            outcomes.append((tool, "agree", ""))
    return mismatches, outcomes


def picard_error(entry):
    """The message of Picard's exception in a cache entry's standard error,
    else its first `ERROR` line."""
    path = entry / "stderr.txt"
    lines = path.read_text(errors="replace").splitlines() if path.exists() else []
    for line in lines:
        if "Exception: " in line or "Exception in thread" in line:
            return line.split("Exception: ", 1)[-1].strip()[:160]
    for line in lines:
        if "ERROR" in line:
            return line.strip()[:160]
    return ""


def same_message(ours, picard):
    """True when bammetrics's error line holds Picard's message (its first 40
    characters, as a Java message runs on past one line)."""
    return bool(picard) and picard[:40] in ours


def last_error(out_dir):
    """The first line bammetrics wrote on standard error in `out_dir`."""
    path = out_dir / "bammetrics_work" / "stderr.txt"
    lines = path.read_text().strip().splitlines() if path.exists() else []
    return lines[0][:160] if lines else ""


# --- shrinking ------------------------------------------------------------------------

def shrink(spec, failing, out_dir, cache):
    """ddmin over the templates: the smallest subset for which `failing`
    still reports a mismatch (any mismatch of the same tool and arguments)."""
    tool, key, args, _ = failing

    def fails(templates):
        reduced = input_spec(tool, spec.subset(templates))
        bam, fasta = write_inputs(reduced, out_dir / "shrink")
        args_here = rebind(args, fasta)
        outcome = compare_command(tool, key, args_here, bam, out_dir / "shrink", cache)
        return outcome not in (None, "both-err")

    templates = list(spec.templates)
    n = 2
    while len(templates) >= 2:
        chunk = max(1, len(templates) // n)
        subsets = [templates[i:i + chunk] for i in range(0, len(templates), chunk)]
        reduced = False
        for subset in subsets:
            complement = [t for t in templates if t not in subset]
            if complement and fails(complement):
                templates, n, reduced = complement, max(n - 1, 2), True
                break
        if not reduced:
            if n >= len(templates):
                break
            n = min(n * 2, len(templates))
    return spec.subset(templates)


def bam_text(data):
    """`samtools view -h` text of BAM bytes."""
    done = subprocess.run(["samtools", "view", "-h", "--no-PG", "-"], input=data,
                          capture_output=True, check=True)
    return done.stdout.decode(errors="replace")


def save_regression(spec, failing, picard_files):
    REGRESSIONS.mkdir(exist_ok=True)
    text = spec.sam_text()
    sha8 = hashlib.sha256(text.encode()).hexdigest()[:8]
    (REGRESSIONS / f"{sha8}.sam").write_text(text)
    with open(REGRESSIONS / f"{sha8}.fa", "w") as out:
        for name, seq in spec.contigs:
            out.write(f">{name}\n{seq}\n")
    tool, key, args, outcome = failing
    (REGRESSIONS / f"{sha8}.args").write_text(json.dumps(
        {"tool": tool, "output_key": key, "args": args, "outcome": outcome,
         "reference": [[name, len(seq)] for name, seq in spec.contigs]}, indent=2) + "\n")
    with open(REGRESSIONS / f"{sha8}.picard.txt", "w") as out:
        for suffix, data in sorted((picard_files or {}).items()):
            out.write(f"### {suffix}\n")
            if suffix == ".bam":
                out.write(bam_text(data))
            else:
                out.write(data.decode(errors="replace"))
    return sha8


# --- main -----------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--n", type=int, default=200)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--out", type=Path, default=ROOT / "target" / "fuzz")
    parser.add_argument("--no-shrink", action="store_true")
    options = parser.parse_args()
    cache = options.out / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    started = time.time()
    failures = []
    both_err_total = 0
    templates_total = 0

    def one(index):
        rng = random.Random(options.seed * 1_000_003 + index)
        spec = random_spec(rng)
        out_dir = options.out / f"seed{options.seed}" / f"{index:05d}"
        mismatches, outcomes = run_example(spec, options.seed * 7_919 + index, out_dir, cache)
        if not mismatches:
            shutil.rmtree(out_dir, ignore_errors=True)
        return index, spec, mismatches, outcomes

    per_tool = {}
    with ThreadPoolExecutor(max_workers=options.jobs) as pool:
        for index, spec, mismatches, outcomes in pool.map(one, range(options.n)):
            for tool, outcome, error in outcomes:
                counts = per_tool.setdefault(tool, {"agree": 0, "both-err": 0, "mismatch": 0,
                                                    "both_err_reasons": {}})
                counts[outcome] += 1
                if outcome == "both-err":
                    reasons = counts["both_err_reasons"]
                    reasons[error] = reasons.get(error, 0) + 1
            both_err_total += sum(1 for _, outcome, _ in outcomes if outcome == "both-err")
            templates_total += len(spec.templates)
            if mismatches:
                failures.append((index, spec, mismatches))
                print(f"example {index}: {mismatches[0][3]}", flush=True)
    for index, spec, mismatches in failures:
        failing = mismatches[0]
        out_dir = options.out / f"seed{options.seed}" / f"{index:05d}"
        reduced = spec if options.no_shrink else shrink(spec, failing, out_dir, cache)
        tool, key, args, _ = failing
        bam, fasta = write_inputs(input_spec(tool, reduced), out_dir / "final")
        args = rebind(args, fasta)
        picard_files = run_picard(tool, bam, key, args, out_dir / "final", cache)
        sha8 = save_regression(input_spec(tool, reduced), failing, picard_files)
        print(f"example {index}: shrunk {len(spec.templates)} -> {len(reduced.templates)} templates, "
              f"saved tests/concordance/regressions/{sha8}.sam")
    elapsed = time.time() - started
    print(f"seed {options.seed}: {options.n} examples, {templates_total} templates, "
          f"{len(failures)} failures, {both_err_total} both-err commands, {elapsed:.0f} s")
    for tool, counts in sorted(per_tool.items()):
        print(f"  {tool}: {counts['agree']} agree, {counts['both-err']} both-err, "
              f"{counts['mismatch']} mismatch")
        for reason, n in sorted(counts["both_err_reasons"].items(), key=lambda item: -item[1])[:3]:
            print(f"    {n} x {reason}")
    summary = options.out / f"summary_seed{options.seed}_n{options.n}.json"
    summary.write_text(json.dumps({"seed": options.seed, "n": options.n, "failures": len(failures),
                                   "templates": templates_total, "seconds": round(elapsed),
                                   "tools": per_tool}, indent=2, sort_keys=True) + "\n")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
