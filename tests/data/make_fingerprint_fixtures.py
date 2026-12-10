"""Write the fingerprint fixtures of wave W26 (seed 2626).

Usage:
  make_fingerprint_fixtures.py [OUTDIR]          default tests/data/fingerprint
  make_fingerprint_fixtures.py --probes DIR      the Picard probe inputs, DIR/fp and DIR/map
  make_fingerprint_fixtures.py --map-only N OUT  an N-SNP map on ref_100k.fa in directory OUT

Normal mode writes `tests/data/fingerprint/` on `tests/data/ref_100k.fa` (chr1
of 100,000 bases); the maps carry the `@SQ` line of `tests/data/chr1.dict`:

* `map.haplotype_map.txt`: 12 blocks, 25 SNPs. Anchors written empty, as the
  SNP's own name and as another SNP's name (an anchored row before its
  anchor), panels unsorted, one CRLF line, one comment line, a blank line and
  rows with trailing tabs. `map.haplotype_map.txt.gz` is its gzip.
* `ref.fa`, `ref.fa.fai`, `ref.dict`: links to `ref_100k.fa`, its `.fai` and
  `chr1.dict`, a reference with its dictionary beside it.
* `map.vcf`: the same map in Picard's VCF form (one sample, `AF`, blocks of two
  or more as phased hets with `PS`, singletons as `0/1` without `PS`).
* `people.vcf` (P0, P1, P2, `GT`), `people_pl.vcf.gz` + `.tbi` (`GT:PL`, one
  `GL`-only record): genotypes drawn per block from two haplotypes.
* `p0.bam` + `.bai` (P0; read groups `rg0` and `rg1` with `PU` `FC1.1.ACGT`
  and `FC1.2`), `p1.bam` + `.bai` (P1, one read group), `mix.bam` (P0 and P1
  at 50/50 in one read group), `norg.bam` (one read over a SNP without `RG`),
  `queryname.bam`, `p0.cram` + `.crai`, `rg20.bam` (20 read groups, P0),
  `rg_twin.bam` + `.bai` (P0; `t0` and `t1` equal in `PU`, `LB` and `SM`, and
  `t2`).
* `lift.chain` and `lift_target.dict`: chr1 to chr1 with a 10-base gap over
  one SNP, and the rest of chr1 to `chrB` on the minus strand; `lift_all.chain`
  the same two chains without the gap; `lift_split.haplotype_map.txt` one block
  of two SNPs, one on each chain.
* `err/`: the 25 text maps Picard refuses or reads oddly, `verr/`: the 9 VCF
  maps, both on chr1 (probe shapes of spec-HaplotypeMap sections 1 and 2).
* `probe/`: the CheckFingerprint probe inputs (`--probes DIR` writes them as
  `DIR/fp/`), which the unit tests of `crates/core/src/fingerprint` read.
* W27, from their own `Random(2727)` after every writer above, so each file above stays
  equal: `empty_rg.bam` (header only, PU `pzz`, SM `PE`), `nopu.bam`, `nosm.bam` (an `@RG` with
  no `SM`), `lanes.bam` (PUs `FC1.1.AAA`, `FC2.1`, `FC3.2.CCC`, two libraries), `dups.bam` (every
  read flagged duplicate, one supplementary record over a SNP), `p0_noidx.bam` (`p0.bam`, no
  index), `inputs.list`, the TSV maps of `INPUT_SAMPLE_MAP` and its kin (`sample_map*.tsv`,
  `sample_file_map.tsv`, `individual_map.tsv`, `index_map.tsv`) and the nine
  `cluster_*.txt` inputs of ClusterCrosscheckMetrics.

* W28, from their own `Random(2828)` after every writer above (so each file above stays
  equal; `tests/harness/test_contamination_inputs.py` checks it): `draw.bam` + `.bai` and
  `draw.haplotype_map.txt` (28 single-SNP blocks for the LOCUS_MAX_READS draw), `draw_expected.tsv`
  (`CAP`, `SNP`, `AD_REF`, `AD_ALT` that the `java.util.Random(42)` model of
  `tests/concordance/contamination_inputs.py` predicts per cap), `mix_rate.bam` (P0 with P1 at 0.2,
  60 pairs per locus), `mix_3rg.bam`, `two_samples.bam`, `deep.bam`,
  `ref_noallele.haplotype_map.txt`, `dup_name.haplotype_map.txt`, `maf0.haplotype_map.txt` and
  `empty_people.vcf`.

`--probes DIR` writes the inputs the Picard probes of wave W26 ran on:
`DIR/fp/` (`ref.fa`, `in.sam`, `norg.sam`, `qn.sam`, `us.sam`, `map.txt`,
`genotypes.vcf`, `swap.vcf`, `dup.vcf`, `nocontig.vcf`, `badmap.txt`,
`badg.vcf`) and `DIR/map/` (`good.txt`, `err/*.txt`, `verr/*.vcf`,
`splitblock.txt`, `split.chain`, `both.chain`, `idA.chain`, `xchrom.chain`,
`chain.txt`), byte for byte the probe copies.

`--map-only N OUT` writes `OUT/map_N.haplotype_map.txt` (N SNPs, at most
100,000, one per base of chr1 in blocks of one to four) and
`OUT/people_N.vcf` (P0 over every SNP), for the memory gate.

BAMs, the CRAM and the VCF indexes are written by the `samtools`, `bgzip`
and `tabix` commands with `--no-PG`; `tests/concordance/fingerprint_inputs.py`
imports the writers of this module.
"""
import argparse
import bisect
import gzip
import hashlib
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 2626
COLUMNS = "#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS"
CHR1_SQ = "@SQ\tSN:chr1\tLN:100000\tM5:45cf6d7380b910e1541ebad795fe3e49\tUR:ref_100k.fa"
BASES = "ACGT"


# ---------------------------------------------------------------- shared writers

def read_fasta(path):
    """{contig: bases} of a FASTA, case kept."""
    contigs, name, parts = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                contigs[name] = "".join(parts)
            name, parts = line[1:].split()[0], []
        else:
            parts.append(line.strip())
    if name is not None:
        contigs[name] = "".join(parts)
    return contigs


def write_bytes(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data if isinstance(data, bytes) else data.encode())
    return path


def run(cmd, cwd=None, stdin=None):
    subprocess.run([str(c) for c in cmd], check=True, cwd=cwd, input=stdin,
                   stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def sam_to_bam(sam_text, bam, order="coordinate", index=True):
    """SAM text to a BAM through `samtools sort` (coordinate or name order) or
    `samtools view` (`order=None`, records as given), with a `.bai`."""
    bam = Path(bam)
    sam = bam.with_suffix(".tmp.sam")
    sam.write_text(sam_text)
    try:
        if order == "coordinate":
            run(["samtools", "sort", "--no-PG", "-o", bam, sam])
        elif order == "queryname":
            run(["samtools", "sort", "-n", "--no-PG", "-o", bam, sam])
        else:
            run(["samtools", "view", "--no-PG", "-b", "-o", bam, sam])
    finally:
        sam.unlink()
    if index and order == "coordinate":
        run(["samtools", "index", bam])
    return bam


def bam_to_cram(bam, cram, *sequences):
    """A CRAM of `bam` with its `.crai`. The reference reaches samtools through
    an MD5 cache (REF_PATH), so the CRAM's @SQ lines get no UR naming this
    machine's path and the bytes do not depend on where they are written."""
    with tempfile.TemporaryDirectory() as cache:
        for seq in sequences:
            upper = seq.upper().encode()
            (Path(cache) / hashlib.md5(upper).hexdigest()).write_bytes(upper)
        env = dict(os.environ, REF_PATH=f"{cache}/%s", REF_CACHE=f"{cache}/%s")
        subprocess.run(["samtools", "view", "-C", "--no-PG", "-o", cram.name, str(bam)],
                       cwd=cram.parent, env=env, check=True, capture_output=True)
    run(["samtools", "index", cram])
    return cram


def bgzip_tabix(text, path):
    """`text` as a BGZF VCF at `path` with its `.tbi`."""
    path = Path(path)
    plain = path.with_suffix("")
    plain.write_text(text)
    with open(path, "wb") as out:
        subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=out)
    plain.unlink()
    run(["tabix", "-f", "-p", "vcf", path])
    return path


def other_base(base, rng):
    return rng.choice([b for b in BASES if b != base.upper()])


class Snp:
    """One map row: the SNP and how its row is written."""

    def __init__(self, chrom, pos, name, allele1, allele2, maf):
        self.chrom, self.pos, self.name = chrom, pos, name
        self.allele1, self.allele2, self.maf = allele1, allele2, maf
        self.maf_text = repr(maf)
        self.anchor = ""
        self.panels = ""
        self.trailing = ""

    def row(self):
        fields = [self.chrom, str(self.pos), self.name, self.allele1, self.allele2, self.maf_text]
        if self.anchor or self.panels:
            fields.append(self.anchor)
        if self.panels:
            fields.append(self.panels)
        return "\t".join(fields) + self.trailing


class Block:
    def __init__(self, maf, snps):
        self.maf = maf
        self.snps = snps

    @property
    def anchor(self):
        return min(self.snps, key=lambda s: s.pos)


def layout(rng, contigs, sizes, gap, edge=500, spacing=(40, 400)):
    """Blocks of the given SNP counts laid out on `contigs` [(name, length)]
    in order: SNPs of a block `spacing` bases apart, blocks at least `gap`
    apart and `edge` bases from each contig end, the room left spread at
    random. Returns [(contig, [positions])]."""
    spans = [[rng.randint(*spacing) for _ in range(size - 1)] for size in sizes]
    widths = [sum(s) + 1 for s in spans]
    total = sum(length - 2 * edge for _, length in contigs)
    shares = [round(len(sizes) * (length - 2 * edge) / total) for _, length in contigs]
    shares[-1] = len(sizes) - sum(shares[:-1])
    placed, at = [], 0
    for (contig, length), count in zip(contigs, shares):
        mine = list(range(at, at + count))
        at += count
        room = length - 2 * edge - sum(widths[i] for i in mine) - gap * max(count - 1, 0)
        if room < 0:
            raise SystemExit(f"{count} blocks do not fit on {contig} with gaps of {gap}")
        cuts = sorted(rng.randint(0, room) for _ in range(count))
        cursor, used = edge + 1, 0
        for k, i in enumerate(mine):
            cursor += cuts[k] - used
            used = cuts[k]
            positions = [cursor]
            for step in spans[i]:
                positions.append(positions[-1] + step)
            placed.append((contig, positions))
            cursor = positions[-1] + gap
    return placed


def make_blocks(rng, reference, placed, prefix, maf_range=(0.02, 0.5), soft_masked=()):
    """Blocks of SNPs at the placed positions: one allele the reference base
    upper-cased, the other a different base, allele1 the reference allele
    half the time; block maf uniform in `maf_range` to 4 decimals."""
    blocks, n = [], 0
    for contig, positions in placed:
        maf = round(rng.uniform(*maf_range), 4)
        snps = []
        for pos in positions:
            n += 1
            ref = reference[contig][pos - 1].upper()
            alt = other_base(ref, rng)
            a1, a2 = (ref, alt) if rng.random() < 0.5 else (alt, ref)
            snps.append(Snp(contig, pos, f"{prefix}{n}", a1, a2, maf))
        blocks.append(Block(maf, snps))
    return blocks


def decorate(rng, blocks, panel_rate=0.3, maf_jitter=0.2, long_digits=0.1):
    """Anchor fields, panels and per-SNP maf as spec-HaplotypeMap section 7
    describes: the anchor row empty or self-named, the others naming it."""
    for block in blocks:
        anchor = block.anchor
        for snp in block.snps:
            if snp is anchor:
                snp.anchor = anchor.name if rng.random() < 0.5 else ""
            else:
                snp.anchor = anchor.name
                draw = rng.random()
                if draw < maf_jitter:
                    snp.maf = round(min(0.5, max(0.001, block.maf + rng.uniform(-0.05, 0.05))), 4)
                    snp.maf_text = repr(snp.maf)
                elif draw < maf_jitter + long_digits:
                    snp.maf = block.maf + rng.uniform(-1e-3, 1e-3)
                    snp.maf_text = repr(snp.maf)
            if rng.random() < panel_rate:
                names = rng.sample(["p1", "p2", "p3", "p4"], rng.randint(2, 3))
                names.sort(reverse=True)
                snp.panels = ",".join(names)


def map_text(header_lines, blocks, rng, shuffle=True, extras=None):
    """The text map: header lines, the column line, the rows (shuffled, so an
    anchored row may come before its anchor). `extras` maps a row index to
    text written before that row (a comment or a blank line)."""
    rows = [snp for block in blocks for snp in block.snps]
    if shuffle:
        rng.shuffle(rows)
    lines = list(header_lines) + [COLUMNS]
    out = "".join(line + "\n" for line in lines)
    for i, snp in enumerate(rows):
        if extras and i in extras:
            out += extras[i]
        out += snp.row() + ("\r\n" if getattr(snp, "crlf", False) else "\n")
    return out


def vcf_map_text(contigs, blocks, sample="HetGenotypeForPhasing"):
    """The VCF form of a map as `HaplotypeMap.fromVcf` reads it: REF the
    major allele, ALT the minor, AF the maf; a block of two or more SNPs
    phased `0|1` with `PS` the anchor position, a singleton `0/1`."""
    lines = ["##fileformat=VCFv4.2",
             '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">']
    lines += [f"##contig=<ID={name},length={length}>" for name, length in contigs]
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                            "FORMAT", sample]))
    order = {name: i for i, (name, _) in enumerate(contigs)}
    records = []
    for block in blocks:
        anchor = block.anchor
        for snp in block.snps:
            if len(block.snps) > 1:
                fmt, gt = "GT:PS", f"0|1:{anchor.pos}"
            else:
                fmt, gt = "GT", "0/1"
            records.append((order[snp.chrom], snp.pos, "\t".join(
                [snp.chrom, str(snp.pos), snp.name, snp.allele1, snp.allele2, ".", ".",
                 f"AF={snp.maf_text}", fmt, gt])))
    records.sort()
    return "".join(line + "\n" for line in lines + [r[2] for r in records])


def draw_haplotypes(rng, blocks):
    """Two haplotype draws per block, each the minor haplotype (1) with
    probability the block maf."""
    return [(int(rng.random() < b.maf), int(rng.random() < b.maf)) for b in blocks]


def alleles_of(blocks, draws):
    """{(chrom, pos): (allele, allele)} that the draws give: haplotype 0
    carries allele1, haplotype 1 allele2, at every SNP of the block."""
    out = {}
    for block, (h1, h2) in zip(blocks, draws):
        for snp in block.snps:
            pick = (snp.allele1, snp.allele2)
            out[(snp.chrom, snp.pos)] = (pick[h1], pick[h2])
    return out


def genotype_vcf(contigs, reference, snps, people, missing=None, dropped=None, pl=False,
                 gl_only=()):
    """A VCF of the people {name: {(chrom, pos): (a, b)}} at every SNP: REF the
    reference base, ALT the other allele, `GT` (and `PL` 0/30/60 around the
    call). `missing` and `dropped` are sets of (person, locus) written `./.`
    or, when every person drops it, a site left out. A locus in `gl_only`
    carries `GL` alone."""
    missing, dropped = missing or set(), dropped or set()
    names = list(people)
    lines = ["##fileformat=VCFv4.2"]
    lines += [f"##contig=<ID={name},length={length}>" for name, length in contigs]
    lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    if pl or gl_only:
        lines.append('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">')
        lines.append('##FORMAT=<ID=GL,Number=G,Type=Float,Description="Log10 likelihoods">')
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                            "FORMAT", *names]))
    order = {name: i for i, (name, _) in enumerate(contigs)}
    for snp in sorted(snps, key=lambda s: (order[s.chrom], s.pos)):
        locus = (snp.chrom, snp.pos)
        if all((n, locus) in dropped for n in names):
            continue
        ref = reference[snp.chrom][snp.pos - 1].upper()
        alt = snp.allele2 if snp.allele1 == ref else snp.allele1
        cells = []
        for n in names:
            a, b = people[n][locus]
            count = (a == alt) + (b == alt)
            if (n, locus) in missing or (n, locus) in dropped:
                gt, pls, gls = "./.", ".", "."
            else:
                gt = ("0/0", "0/1", "1/1")[count]
                pls = ",".join(str(abs(i - count) * 30) for i in range(3))
                gls = ",".join(f"{-abs(i - count) * 3.0 - 0.01:.2f}" for i in range(3))
            if locus in gl_only:
                cells.append(gls)
            elif pl:
                cells.append(f"{gt}:{pls}")
            else:
                cells.append(gt)
        fmt = "GL" if locus in gl_only else ("GT:PL" if pl else "GT")
        lines.append("\t".join([snp.chrom, str(snp.pos), snp.name, ref, alt, "50", "PASS", ".",
                                fmt, *cells]))
    return "".join(line + "\n" for line in lines)


def index_alleles(alleles):
    """{chrom: (sorted positions, allele pairs)} of an allele map."""
    by_contig = {}
    for (chrom, pos), pair in sorted(alleles.items()):
        positions, pairs = by_contig.setdefault(chrom, ([], []))
        positions.append(pos)
        pairs.append(pair)
    return by_contig


def read_pairs(rng, reference, sites, people_alleles, depth, read_length, insert,
               groups, prefix, quality="I", low_quality="+", low_rate=0.05, error_rate=0.0,
               flags=None, pick=None):
    """SAM lines of read pairs over each SNP locus in `sites`: `depth` pairs
    per locus, the start uniform so the SNP falls in either read, each pair
    from one haplotype of one person (`people_alleles` a list of allele maps,
    one drawn per pair), every map SNP the pair covers given that
    haplotype's allele. `groups` the read group IDs, one drawn per pair.
    `flags(rng)` returns (extra flag, MAPQ) per pair. `pick(rng, indexed)` (wave W28)
    returns the allele map of a pair in place of `rng.choice(indexed)`: a mix at a
    known rate draws it from the rate; without it the draws of W26 and W27 are
    unchanged."""
    lines = []
    k = 0
    indexed = [index_alleles(alleles) for alleles in people_alleles]
    for chrom, pos in sites:
        seq_ref = reference[chrom]
        for _ in range(depth):
            k += 1
            size = rng.randint(*insert)
            first_covers = rng.random() < 0.5
            if first_covers:
                start = pos - rng.randint(0, read_length - 1)
            else:
                start = pos - size + rng.randint(1, read_length)
            start = max(1, min(start, len(seq_ref) - size + 1))
            mate = start + size - read_length
            alleles = pick(rng, indexed) if pick else rng.choice(indexed)
            hap = rng.randint(0, 1)
            group = rng.choice(groups)
            extra, mapq = flags(rng) if flags else (0, 60)
            name = f"{prefix}{k}"
            for first, at in ((True, start), (False, mate)):
                bases = list(seq_ref[at - 1:at - 1 + read_length].upper())
                positions, pairs = alleles.get(chrom, ([], []))
                for i in range(bisect.bisect_left(positions, at),
                               bisect.bisect_left(positions, at + read_length)):
                    bases[positions[i] - at] = pairs[i][hap]
                quals = []
                for i in range(read_length):
                    if rng.random() < low_rate:
                        quals.append(low_quality)
                    else:
                        quals.append(quality)
                    if error_rate and rng.random() < error_rate:
                        bases[i] = other_base(bases[i], rng)
                if first:
                    flag, tlen = 0x1 | 0x2 | 0x20 | 0x40, size
                else:
                    flag, tlen = 0x1 | 0x2 | 0x10 | 0x80, -size
                flag |= extra
                mate_at = mate if first else start
                tags = f"\tRG:Z:{group}" if group else ""
                lines.append("\t".join([name, str(flag), chrom, str(at), str(mapq),
                                        f"{read_length}M", "=", str(mate_at), str(tlen),
                                        "".join(bases), "".join(quals)]) + tags)
    return lines


# ---------------------------------------------------------------- probe inputs

def probe_fp(out):
    """The inputs of probes/fp/scripts/make.py and the files written from them by hand."""
    out.mkdir(parents=True, exist_ok=True)
    rnd = random.Random(7)
    length = 1000
    contigs = ["chr2", "chr10"]
    ref = {c: [rnd.choice("ACGT") for _ in range(length)] for c in contigs}
    snps = [("chr2", 100, "rs1", "G", "A", 0.3, "rs1"), ("chr2", 150, "rs2", "C", "T", 0.3, "rs1"),
            ("chr10", 200, "rs3", "A", "C", 0.2, ""), ("chr10", 400, "rs4", "T", "G", 0.45, ""),
            ("chr2", 600, "rs5", "A", "G", 0.1, "")]
    for c, p, n, a, b, m, an in snps:
        ref[c][p - 1] = a
    fasta = ""
    for c in contigs:
        s = "".join(ref[c])
        fasta += f">{c}\n" + "".join(s[i:i + 60] + "\n" for i in range(0, length, 60))
    write_bytes(out / "ref.fa", fasta)
    hdr = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{c}\tLN:{length}\n" for c in contigs)
    rows = "".join(f"{c}\t{p}\t{n}\t{a}\t{b}\t{m}\t{an}\t\n" for c, p, n, a, b, m, an in snps)
    write_bytes(out / "map.txt", hdr + COLUMNS + "\n" + rows)
    write_bytes(out / "badmap.txt", hdr.replace(f"LN:{length}", "LN:999") + COLUMNS + "\n" + rows)

    def vcf_head(n, contig_lines=True):
        text = "##fileformat=VCFv4.2\n"
        if contig_lines:
            text += "".join(f"##contig=<ID={c},length={n}>\n" for c in contigs)
        return text + ('##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                       '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="p">\n'
                       '##FORMAT=<ID=GL,Number=G,Type=Float,Description="l">\n'
                       '##FILTER=<ID=LowQual,Description="x">\n')

    vrows = [("chr2", 100, "G", "A", "PASS", "GT", "0/1", "1/1"),
             ("chr2", 150, "C", "T", "PASS", "GT:PL", "0/1:30,0,40", "1/1:."),
             ("chr2", 600, "A", "G", "PASS", "GT", "./.", "0/0"),
             ("chr10", 200, "A", "C", "PASS", "GL", "-3.04,-0.01,-2.56", "-0.02,-2,-5"),
             ("chr10", 400, "T", "G", "LowQual", "GT", "1/1", "0/0")]
    order = {c: i for i, c in enumerate(contigs)}
    vrows.sort(key=lambda r: (order[r[0]], r[1]))
    two = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"

    def line(c, p, r, a, fl, fm, *gts):
        return f"{c}\t{p}\t.\t{r}\t{a}\t50\t{fl}\t.\t{fm}\t" + "\t".join(gts) + "\n"

    body = "".join(line(*r) for r in vrows)
    write_bytes(out / "genotypes.vcf", vcf_head(length) + two + body)
    write_bytes(out / "nocontig.vcf", vcf_head(length, False) + two + body)
    write_bytes(out / "badg.vcf", vcf_head(999) + two + body)
    swapped = "".join(line(c, p, r, a, fl, fm, g2) for c, p, r, a, fl, fm, g1, g2 in vrows)
    write_bytes(out / "swap.vcf", vcf_head(length) + two.replace("\tS1\tS2", "\tS1") + swapped)
    dup = ""
    for r in vrows:
        dup += line(*r)
        if r[1] == 150:
            dup += line("chr2", 150, "C", "T", "PASS", "GT:PL", "0/0:0,30,300", "1/1:.")
    write_bytes(out / "dup.vcf", vcf_head(length) + two + dup)

    truth = {"rs1": "GA", "rs2": "CT", "rs3": "AC", "rs4": "GG", "rs5": "AA"}
    recs = []
    k = 0

    def read(c, p, base, rg, flag=0, mapq=60, q="I", name=None, start=None):
        nonlocal k
        k += 1
        st = start if start else p - 10
        seq = ref[c][st - 1:st - 1 + 30]
        seq[p - st] = base
        qual = ["I"] * 30
        qual[p - st] = q
        nm = name or f"r{k}"
        tags = f"\tRG:Z:{rg}" if rg else ""
        recs.append((order[c], st, f"{nm}\t{flag}\t{c}\t{st}\t{mapq}\t30M\t*\t0\t0\t"
                     f"{''.join(seq)}\t{''.join(qual)}{tags}"))

    for c, p, n, a, b, m, an in snps:
        gt = truth[n]
        for i in range(12):
            read(c, p, gt[i % 2], "r1" if i % 3 else "r2")
        read(c, p, "T" if a != "T" else "C", "r1")
        read(c, p, gt[0], "r1", flag=1024)
        read(c, p, gt[0], "r1", mapq=5)
        read(c, p, gt[0], "r1", q="5")
        read(c, p, gt[0], "r1", flag=256)
    read("chr2", 150, "T", "r1", name="shared", start=125)
    read("chr2", 100, "A", "r1", name="shared", start=95)
    recs.sort(key=lambda r: (r[0], r[1]))
    rgs = "@RG\tID:r1\tPU:FC1.1.ACGT\tLB:L1\tSM:S1\n@RG\tID:r2\tPU:FC1.2\tLB:L1\tSM:S1\n"
    lines = [r[2] + "\n" for r in recs]
    write_bytes(out / "in.sam", hdr + rgs + "".join(lines))
    norg = [(line.rsplit("\tRG:Z:", 1)[0] + "\n") if i == 3 else line
            for i, line in enumerate(lines)]
    write_bytes(out / "norg.sam", hdr + rgs + "".join(norg))
    # qn.sam and us.sam: the header samtools printed for in.bam with SO changed or dropped.
    pg = ("@PG\tID:samtools\tPN:samtools\tVN:1.25\tCL:samtools view -b -o in.bam in.sam\n"
          "@PG\tID:samtools.1\tPN:samtools\tPP:samtools\tVN:1.25\tCL:samtools view -H in.bam\n")
    sq = "".join(f"@SQ\tSN:{c}\tLN:{length}\n" for c in contigs)
    write_bytes(out / "qn.sam", "@HD\tVN:1.6\tSO:queryname\n" + sq + rgs + pg + "".join(lines))
    write_bytes(out / "us.sam", "@HD\tVN:1.6\n" + sq + rgs + pg + "".join(sorted(lines)))


GOOD = ("@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n"
        "@CO\tsynthetic map\n" + COLUMNS + "\n"
        "chrA\t30\trs2\tA\tG\t0.3\trs1\tp2,p1\nchrA\t10\trs1\tA\tT\t0.3\trs1\n"
        "chrA\t20\trs3\tT\tc\t0.25\trs1\tp1\n\nchrA\t50\trs4\tG\tA\t0.1\n"
        "chrB\t5\trs5\tC\tT\t0.45\t\t\nchrB\t45\trs6\tA\tG\t0.005\trs6\tp3\n"
        "chrB\t70\trs7\tA\tG\t0.123456789\trs6\nchrA\t100\trs9\tG\tC\t0.0000123\n")

# The text maps of spec-HaplotypeMap section 1, on contigs A (200 bases) and
# B (100): name -> (header kind, rows). `{A}` and `{B}` are the contig names;
# `{a<p>}` a position on A, chosen in normal mode where the reference has the
# base the probe reference has at p.
ERROR_TEXT = {
    "anchorlater": "{A}\t{a10}\trs1\tA\tT\t0.3\trs3\n{A}\t{a20}\trs3\tT\tC\t0.25\trs3\n",
    "badheader": "{B}\t5\trs5\tC\tT\t0.3\n",
    "badmaf": "{A}\t{a10}\trs1\tA\tT\tabc\n",
    "badpos": "{A}\t1x\trs1\tA\tT\t0.3\n",
    "bb": "{A}\t{a10}\trs1\tB\tB\t0.3\n",
    "commentmid": "# comment\n{A}\t{a10}\trs1\tA\tT\t0.3\n   \n{A}\t{a20}\trs3\tT\tC\t0.25\n",
    "crlf": "{A}\t{a10}\trs1\tA\tT\t0.3\n",
    "crosschrom": "{A}\t{a10}\trs1\tA\tT\t0.3\n{B}\t5\trs5\tC\tT\t0.3\trs1\n",
    "duplocus": "{A}\t{a10}\trs1\tA\tT\t0.3\n{A}\t{a10}\trs2\tA\tT\t0.3\n",
    "dupname": "{A}\t{a10}\trs1\tA\tT\t0.3\n{A}\t{a20}\trs1\tC\tT\t0.3\n",
    "dupname_block": ("{A}\t{a10}\trs1\tA\tT\t0.3\n{A}\t{a20}\trs3\tC\tT\t0.3\trs1\n"
                      "{A}\t{a30}\trs3\tA\tG\t0.3\trs1\n"),
    "emptyallele": "{A}\t{a10}\trs1\t\tT\t0.3\n",
    "five": "{A}\t{a10}\trs1\tA\tT\n",
    "headeronly": "",
    "longallele": "{A}\t{a10}\trs1\tAG\tTC\t0.3\n",
    "nine": "{A}\t{a10}\trs1\tA\tT\t0.3\trs1\tp\tx\n",
    "nn": "{A}\t{a10}\trs1\tN\tN\t0.3\n",
    "noanchor": "{A}\t{a10}\trs1\tA\tT\t0.3\trsX\n",
    "nocontig": "chrZ\t{a10}\trs1\tA\tT\t0.3\n",
    "noheader": None,
    "postab": "{A}\t {a10}\trs1\tA\tT\t0.3\n",
    "qmaf": ("{A}\t{a10}\trs1\tA\tT\t?\n{A}\t{a20}\trs3\tT\tC\t1e-25\n{A}\t{a30}\trs2\tA\tG\t-0.5\n"
             "{A}\t{a50}\trs4\tG\tA\tInfinity\n"),
    "refmismatch": "{A}\t{a10}\trs1\tC\tG\t0.3\n",
    "spaces": "{A} \t{a10}\trs1\tA\tT\t0.3\n",
    "trailingtabs": "{A}\t{a10}\trs1\tA\tT\t0.3\t\t\t\n",
}

VCF_HEAD = ('##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description="x">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
            '##FORMAT=<ID=PS,Number=1,Type=String,Description="p">\n')
VCF_COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
# The VCF maps of spec-HaplotypeMap section 2: name -> (contig lines, columns, records).
ERROR_VCF = {
    "indel": (True, VCF_COLUMNS, "{A}\t{a10}\trs1\tA\tAT\t.\t.\tAF=0.3\tGT\t0/1\n"),
    "multi": (True, VCF_COLUMNS, "{A}\t{a10}\trs1\tA\tT,G\t.\t.\tAF=0.3,0.1\tGT\t0/1\n"),
    "noaf": (True, VCF_COLUMNS, "{A}\t{a10}\trs1\tA\tT\t.\t.\t.\tGT\t0/1\n"),
    "nocontig": (False, VCF_COLUMNS, "{A}\t{a10}\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0/1\n"),
    "phasedhom": (True, VCF_COLUMNS, "{A}\t{a10}\trs1\tA\tT\t.\t.\tAF=0.3\tGT:PS\t1|1:{a10}\n"),
    "phasednops": (True, VCF_COLUMNS, "{A}\t{a10}\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0|1\n"),
    "psblocks": (True, VCF_COLUMNS,
                 "{A}\t{a10}\trs1\tA\tT\t.\t.\tAF=0.3\tGT:PS\t1|0:7\n"
                 "{A}\t{a20}\trs3\tC\tT\t.\t.\tAF=0.25\tGT:PS\t0|1:7\n"
                 "{A}\t{a30}\t.\tA\tG\t.\t.\tAF=0.3\tGT\t0/1\n"),
    "sitesonly": (True, VCF_COLUMNS.replace("\tFORMAT\tS1", ""),
                  "{A}\t{a10}\trs1\tA\tT\t.\t.\tAF=0.3\n{A}\t{a20}\trs3\tC\tT\t.\t.\tAF=0.25\n"),
    "twosamples": (True, VCF_COLUMNS.replace("\tS1", "\tS1\tS2"),
                   "{A}\t{a10}\trs1\tA\tT\t.\t.\tAF=0.3\tGT\t0/1\t0/1\n"),
}

# The probe reference bases of contig A at the positions the error maps use.
PROBE_BASES = {10: "A", 20: "C", 30: "A", 50: "A"}


def error_maps(out, a=("chrA", 200), b=("chrB", 100), positions=None):
    """The 25 text maps under out/err and the 9 VCF maps under out/verr.
    `positions` maps a probe position on A to the position written (the
    identity in probe mode)."""
    positions = positions or {p: p for p in PROBE_BASES}
    fill = {"A": a[0], "B": b[0], **{f"a{p}": q for p, q in positions.items()}}
    header = f"@HD\tVN:1.6\n@SQ\tSN:{a[0]}\tLN:{a[1]}\n@SQ\tSN:{b[0]}\tLN:{b[1]}\n"
    written = []
    for name, rows in ERROR_TEXT.items():
        if rows is None:
            text = ERROR_TEXT["badmaf"].replace("abc", "0.3").format(**fill)
        else:
            head = header.replace(f"LN:{a[1]}", "LN:abc") if name == "badheader" else header
            text = head + rows.format(**fill)
        if name == "crlf":
            text = text.replace("\n", "\r\n")
        written.append(write_bytes(out / "err" / f"{name}.txt", text))
    contig_lines = f"##contig=<ID={a[0]},length={a[1]}>\n##contig=<ID={b[0]},length={b[1]}>\n"
    for name, (contigs, columns, records) in ERROR_VCF.items():
        text = VCF_HEAD + (contig_lines if contigs else "") + columns + records.format(**fill)
        written.append(write_bytes(out / "verr" / f"{name}.vcf", text))
    return written


SPLIT_BLOCK = ("@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n"
               "chrA\t10\trsA\tA\tT\t0.3\nchrA\t150\trsB\tA\tT\t0.3\trsA\n"
               "chrA\t160\trsC\tA\tT\t0.3\trsA\n")
CHAINS = {
    "idA.chain": "chain 1 chrA 200 + 0 200 chrA 200 + 0 200 1\n200\n\n",
    "chain.txt": ("chain 1000 chrA 200 + 0 200 chrA 200 + 0 200 1\n45\t10\t10\n145\n\n"
                  "chain 900 chrB 100 + 0 100 chrC 150 - 0 100 2\n100\n\n"),
    "split.chain": ("chain 1 chrA 200 + 0 100 chrB 100 + 0 100 1\n100\n\n"
                    "chain 1 chrA 200 + 100 200 chrC 150 + 0 100 2\n100\n\n"
                    "chain 1 chrB 100 + 0 100 chrB 100 + 0 100 3\n100\n\n"),
    "xchrom.chain": ("chain 1 chrA 200 + 0 200 chrB 100 + 0 100 1\n100\n\n"
                     "chain 1 chrB 100 + 0 100 chrA 200 + 100 200 2\n100\n\n"),
}
CHAINS["both.chain"] = CHAINS["idA.chain"] + CHAINS["chain.txt"]


def probe_map(out):
    write_bytes(out / "good.txt", GOOD)
    write_bytes(out / "splitblock.txt", SPLIT_BLOCK)
    for name, text in CHAINS.items():
        write_bytes(out / name, text)
    error_maps(out)


# ---------------------------------------------------------------- fixtures

FIXTURE_SIZES = [1, 2, 3, 1, 4, 2, 1, 3, 2, 1, 3, 2]
CHR1 = ("chr1", 100_000)


def fixture_map(rng, reference):
    """The 12 blocks of the committed map, laid out on chr1."""
    placed = layout(rng, [CHR1], FIXTURE_SIZES, gap=4000, edge=1500)
    blocks = make_blocks(rng, reference, placed, "rs", maf_range=(0.1, 0.5))
    decorate(rng, blocks)
    rows = [s for b in blocks for s in b.snps]
    rows[3].maf, rows[3].maf_text = 0.123456789, "0.123456789"
    rows[5].panels = "p2,p1"
    for snp in rows[7:10]:
        snp.trailing = "\t\t"
    rows[8].crlf = True
    return blocks


def covers_snp(line, loci):
    """True for a SAM line of a primary, non-duplicate read with MAPQ 60 over a locus."""
    fields = line.split("\t")
    flag, chrom, pos, mapq = int(fields[1]), fields[2], int(fields[3]), int(fields[4])
    if flag & 0x500 or mapq < 60:
        return False
    return any(c == chrom and pos <= p < pos + len(fields[9]) for c, p in loci)


def mutation_flags(rng):
    draw = rng.random()
    if draw < 0.04:
        return 0x400, 60
    if draw < 0.08:
        return 0, 5
    if draw < 0.10:
        return 0x100, 60
    return 0, 60


def fixtures(out):
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    reference = read_fasta(HERE / "ref_100k.fa")
    blocks = fixture_map(rng, reference)
    header = ["@HD\tVN:1.6", CHR1_SQ]
    text = map_text(header, blocks, rng, extras={4: "# a comment between records\n", 11: "\n"})
    write_bytes(out / "map.haplotype_map.txt", text)
    write_bytes(out / "map.haplotype_map.txt.gz", gzip.compress(text.encode(), mtime=0))
    write_bytes(out / "map.vcf", vcf_map_text([CHR1], blocks))

    snps = [s for b in blocks for s in b.snps]
    people = {f"P{k}": alleles_of(blocks, draw_haplotypes(rng, blocks)) for k in range(3)}
    loci = [(s.chrom, s.pos) for s in snps]
    missing = {("P2", loci[1]), ("P1", loci[6])}
    write_bytes(out / "people.vcf", genotype_vcf([CHR1], reference, snps, people, missing))
    gl = {loci[4]}
    bgzip_tabix(genotype_vcf([CHR1], reference, snps, people, missing, pl=True, gl_only=gl),
                out / "people_pl.vcf.gz")

    sq = CHR1_SQ.replace("\tUR:ref_100k.fa", "")

    def bam(name, groups, rg_lines, alleles, depth=8, order="coordinate", strip=None):
        lines = read_pairs(rng, reference, loci, alleles, depth, 50, (120, 220), groups,
                           f"{name}_", flags=mutation_flags)
        if strip:
            at = next(i for i, line in enumerate(lines) if covers_snp(line, loci))
            lines[at] = lines[at].rsplit("\tRG:Z:", 1)[0]
        so = {"coordinate": "coordinate", "queryname": "queryname"}[order]
        head = f"@HD\tVN:1.6\tSO:{so}\n{sq}\n" + "".join(line + "\n" for line in rg_lines)
        return sam_to_bam(head + "".join(line + "\n" for line in lines), out / f"{name}.bam",
                          order=order)

    p0_rgs = ["@RG\tID:rg0\tSM:P0\tLB:lib0\tPU:FC1.1.ACGT", "@RG\tID:rg1\tSM:P0\tLB:lib0\tPU:FC1.2"]
    bam("p0", ["rg0", "rg1"], p0_rgs, [people["P0"]])
    bam("p1", ["rg0"], ["@RG\tID:rg0\tSM:P1\tLB:lib1\tPU:FC2.1"], [people["P1"]])
    bam("mix", ["mix"], ["@RG\tID:mix\tSM:P0\tLB:libmix\tPU:FC3.1"], [people["P0"], people["P1"]])
    bam("norg", ["rg0", "rg1"], p0_rgs, [people["P0"]], strip=True)
    bam("queryname", ["rg0", "rg1"], p0_rgs, [people["P0"]], order="queryname")
    rg20 = [f"rg{k}" for k in range(20)]
    bam("rg20", rg20, [f"@RG\tID:rg{k}\tSM:P0\tLB:lib{k % 4}\tPU:FC4.{k + 1}" for k in range(20)],
        [people["P0"]], depth=10)
    # Two @RG lines equal in PU, LB and SM: Picard keys both on one
    # FingerprintIdDetails, so they share one row (ruling R32).
    bam("rg_twin", ["t0", "t1", "t2"],
        ["@RG\tID:t0\tSM:P0\tLB:lib0\tPU:FC5.1", "@RG\tID:t1\tSM:P0\tLB:lib0\tPU:FC5.1",
         "@RG\tID:t2\tSM:P0\tLB:lib0\tPU:FC5.2"], [people["P0"]])
    bam_to_cram(out / "p0.bam", out / "p0.cram", reference["chr1"])
    for name in ("norg", "queryname"):
        bai = out / f"{name}.bam.bai"
        if bai.exists():
            bai.unlink()

    # chr1 to chr1 with a 10-base gap over the first SNP of block 4, the rest to chrB on -.
    gap_snp = blocks[3].snps[0].pos
    ends = [(max(s.pos for s in b.snps), min(s.pos for s in b.snps)) for b in blocks]
    boundary = (ends[7][0] + ends[8][1]) // 2
    before = gap_snp - 5
    write_bytes(out / "lift.chain",
                f"chain 1000 chr1 100000 + 0 {boundary} chr1 100000 + 0 {boundary} 1\n"
                f"{before}\t10\t10\n{boundary - before - 10}\n\n"
                f"chain 900 chr1 100000 + {boundary} 100000 chrB {100000 - boundary} - 0 "
                f"{100000 - boundary} 2\n{100000 - boundary}\n\n")
    # The same two chains without the gap: every SNP lifts.
    write_bytes(out / "lift_all.chain",
                f"chain 1000 chr1 100000 + 0 {boundary} chr1 100000 + 0 {boundary} 1\n"
                f"{boundary}\n\n"
                f"chain 900 chr1 100000 + {boundary} 100000 chrB {100000 - boundary} - 0 "
                f"{100000 - boundary} 2\n{100000 - boundary}\n\n")
    # One block over the boundary: its SNPs lift to chr1 and to chrB.
    write_bytes(out / "lift_split.haplotype_map.txt",
                f"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n"
                f"chr1\t{boundary - 100}\tsplitA\tA\tG\t0.3\n"
                f"chr1\t{boundary + 100}\tsplitB\tC\tT\t0.3\tsplitA\n")
    write_bytes(out / "lift_target.dict",
                f"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chrB\tLN:{100000 - boundary}\n")

    # ref_100k.fa with a .dict beside it (links), for ConvertHaplotypeDatabaseToVcf's
    # plain .vcf, whose .idx takes the reference's dictionary.
    for name, target in (("ref.fa", "../ref_100k.fa"), ("ref.fa.fai", "../ref_100k.fa.fai"),
                         ("ref.dict", "../chr1.dict")):
        link = out / name
        if link.is_symlink() or link.exists():
            link.unlink()
        os.symlink(target, link)

    positions = {}
    for p, base in PROBE_BASES.items():
        q = 1000 + 10 * p
        while reference["chr1"][q - 1].upper() != base:
            q += 1
        positions[p] = q
    error_maps(out, a=("chr1", 100_000), b=("chr2", 100), positions=positions)
    probe_fp(out / "probe")
    crosscheck_fixtures(out, reference, loci, people["P0"])
    seeded_fixtures(out, reference, loci, people)


def map_only(count, out):
    """An N-SNP map on chr1 of ref_100k.fa, one SNP per base from 1 in blocks
    of one to four, and P0's genotypes over every SNP."""
    if not 1 <= count <= CHR1[1]:
        raise SystemExit(f"--map-only takes 1 to {CHR1[1]} SNPs")
    rng = random.Random(SEED + count)
    reference = read_fasta(HERE / "ref_100k.fa")
    placed, pos = [], 1
    while pos <= count:
        size = min(rng.randint(1, 4), count - pos + 1)
        placed.append(("chr1", list(range(pos, pos + size))))
        pos += size
    blocks = make_blocks(rng, reference, placed, "m")
    for block in blocks:
        for snp in block.snps:
            snp.anchor = block.anchor.name if snp is not block.anchor else ""
    out.mkdir(parents=True, exist_ok=True)
    text = map_text(["@HD\tVN:1.6", CHR1_SQ], blocks, rng, shuffle=False)
    path = write_bytes(out / f"map_{count}.haplotype_map.txt", text)
    snps = [s for b in blocks for s in b.snps]
    people = {"P0": alleles_of(blocks, draw_haplotypes(rng, blocks))}
    write_bytes(out / f"people_{count}.vcf", genotype_vcf([CHR1], reference, snps, people))
    print(path)


# ---------------------------------------------------------------- crosscheck fixtures (W27)

CROSSCHECK_SEED = 2727
CLUSTER_COLUMNS = [
    "LEFT_GROUP_VALUE", "RIGHT_GROUP_VALUE", "RESULT", "DATA_TYPE", "LOD_SCORE",
    "LOD_SCORE_TUMOR_NORMAL", "LOD_SCORE_NORMAL_TUMOR", "LEFT_RUN_BARCODE", "LEFT_LANE",
    "LEFT_MOLECULAR_BARCODE_SEQUENCE", "LEFT_LIBRARY", "LEFT_SAMPLE", "LEFT_FILE",
    "RIGHT_RUN_BARCODE", "RIGHT_LANE", "RIGHT_MOLECULAR_BARCODE_SEQUENCE", "RIGHT_LIBRARY",
    "RIGHT_SAMPLE", "RIGHT_FILE"]
CROSSCHECK_CLASS = "picard.fingerprint.CrosscheckMetric"
CLUSTERED_CLASS = "picard.fingerprint.ClusteredCrosscheckMetric"
CLUSTER_HEADER = (
    "## htsjdk.samtools.metrics.StringHeader\n"
    "# CrosscheckFingerprints INPUT=[people.vcf.gz] OUTPUT=crosscheck.txt "
    "HAPLOTYPE_MAP=map.haplotype_map.txt CROSSCHECK_BY=SAMPLE LOD_THRESHOLD=0.0\n"
    "## htsjdk.samtools.metrics.StringHeader\n# Started on: Wed Dec 09 09:24:42 MST 2026\n\n")
WRAP_EDGES = {
    5: (
        "N47-N22 N44-N47 N41-N33 N1-N29 N15-N41 N3-N10 N7-N23 N30-N15 N24-N34 N6-N36 N15-N0 "
        "N46-N13 N26-N17 N11-N24 N10-N48 N4-N8 N39-N39 N28-N8 N8-N0 N0-N13 N13-N10 N10-N18 "
        "N20-N12 N34-N43 N40-N13 N11-N44 N12-N24 N19-N1 N23-N26 N10-N9 N16-N4 N21-N19 N38-N37 "
        "N0-N38 N43-N45 N21-N4 N19-N22"
    ),
    6: (
        "N31-N16 N2-N0 N9-N42 N37-N30 N23-N20 N1-N17 N31-N12 N26-N34 N34-N43 N6-N12 N36-N35 "
        "N44-N16 N42-N39 N43-N5 N27-N21"
    ),
    9: (
        "N17-N8 N11-N0 N21-N32 N29-N38 N5-N21 N35-N2 N24-N10 N28-N27 N10-N10 N15-N3 N7-N8 "
        "N32-N37 N4-N24 N6-N18 N13-N14 N26-N5 N17-N13 N25-N17 N21-N2 N12-N0 N26-N3 N24-N31 "
        "N8-N1 N15-N27 N7-N38 N0-N7 N37-N12 N12-N21 N0-N5 N8-N34 N1-N32 N5-N36 N31-N34 "
        "N12-N26 N4-N25 N12-N5 N37-N9 N11-N38 N2-N3 N17-N35 N38-N9 N17-N36 N2-N7 N25-N15 "
        "N10-N32 N2-N23 N33-N37 N36-N5 N22-N7 N37-N23 N28-N13 N25-N12"
    ),
    16: (
        "N30-N18 N26-N14 N28-N0 N26-N16 N15-N14 N0-N18 N19-N21 N9-N19 N1-N14 N16-N1 N9-N1 "
        "N29-N29 N18-N14 N19-N23 N16-N26 N5-N22 N31-N27 N11-N18 N2-N18 N5-N0 N23-N15 N31-N9 "
        "N19-N19 N20-N29 N29-N4 N10-N30 N0-N28 N31-N0 N30-N7 N29-N5 N31-N1 N9-N14 N25-N23 "
        "N2-N2 N25-N20 N30-N32 N4-N14 N20-N6 N5-N7 N15-N0 N25-N2 N7-N3 N25-N9 N16-N15 N11-N0 "
        "N15-N15 N7-N6 N9-N17 N24-N26 N2-N25 N29-N29 N29-N16 N2-N3 N1-N12 N27-N16 N32-N24 "
        "N6-N13 N7-N26 N6-N18 N7-N29 N27-N9 N25-N15 N8-N8 N25-N27 N32-N14"
    ),
}


def metrics_text(rows, cls=CROSSCHECK_CLASS, columns=None, header=CLUSTER_HEADER):
    """A metrics file of `cls` with `columns` (the CrosscheckMetric ones by default) and `rows`
    (each a list of cells), headers as Picard writes them, then the blank line."""
    columns = CLUSTER_COLUMNS if columns is None else columns
    text = header + f"## METRICS CLASS\t{cls}\n" + "\t".join(columns) + "\n"
    return text + "".join("\t".join(row) + "\n" for row in rows) + "\n"


def cluster_row(left, right, lod, result="INCONCLUSIVE", full=True):
    """A CrosscheckMetric row of 19 cells: groups, result, SAMPLE and LOD, then (`full`) the
    tumor LODs 1.5 and -2 and the left and right sample equal to the group; the other cells
    are empty."""
    cells = [""] * len(CLUSTER_COLUMNS)
    cells[0], cells[1], cells[2], cells[3], cells[4] = left, right, result, "SAMPLE", lod
    if full:
        cells[5], cells[6], cells[11], cells[17] = "1.5", "-2", left, right
    return cells


def wrap_rows(n):
    """The non-ascending-order graphs of spec-Cluster: edges `a-b`, LOD 1, as Picard clustered them."""
    return [cluster_row(*pair.split("-"), "1", full=False) for pair in WRAP_EDGES[n].split()]


def chain3_rows():
    """Ten samples, every pair: P02-P03 at 5 and P04-P03 at 7.25 join three into one cluster
    that is not transitive, P05's own row at -1 isolates it."""
    names = [f"P{k:02d}" for k in range(10)]
    special = {("P02", "P03"): "5", ("P04", "P03"): "7.25", ("P05", "P05"): "-1"}
    rows = []
    for a in names:
        for b in names:
            lod = special.get((a, b)) or (str(30 + int(a[1:]) * 3) if a == b
                                          else str(-50 - int(a[1:]) - int(b[1:]) / 4))
            result = ("EXPECTED_MATCH" if a == b else "UNEXPECTED_MATCH" if (a, b) in special
                      else "EXPECTED_MISMATCH")
            rows.append(cluster_row(a, b, lod, result))
    return rows


def tie_rows():
    """Exact copies, a row at the threshold, NaN and infinities, numbers in other spellings."""
    pairs = [("A", "A", "3"), ("A", "A", "3"), ("A", "B", "0"), ("B", "B", "?"),
             ("C", "C", "Infinity"), ("D", "D", "-Infinity"), ("D", "E", "1.0000000"),
             ("E", "F", "1e2"), ("F", "F", "0.0000004"), ("G", "G", "2.0000005"),
             ("G", "G", "2.000000500001")]
    return [cluster_row(*pair) for pair in pairs]


def name_rows():
    """Group values beyond ASCII and empty ones."""
    pairs = [("\u00c4", "\u00c4", "2"), ("\u00e9", "\u00c4", "-3"), ("", "", "4"),
             ("", "x", "5"), ("x", "x", "-1")]
    return [cluster_row(*pair) for pair in pairs]


def cluster_error_text(name):
    """The Picard-shaped inputs ClusterCrosscheckMetrics cannot read or cluster as given."""
    good = cluster_row("P00", "P00", "30", "EXPECTED_MATCH")
    if name == "null_lod":
        empty = list(good)
        empty[4] = ""
        return metrics_text([good, cluster_row("P01", "P01", "31", "EXPECTED_MATCH"), empty])
    if name == "unknown_column":
        return metrics_text([good + ["x"]], columns=[*CLUSTER_COLUMNS, "FOO"])
    other = ["MEDIAN_INSERT_SIZE", "READ_PAIRS"]
    if name == "other_class":
        return metrics_text([["310", "100"]], "picard.analysis.InsertSizeMetrics", other)
    if name == "other_empty":
        return metrics_text([], "picard.analysis.InsertSizeMetrics", other)
    if name == "clustered_in":
        rows = [["0", "2", *cluster_row("P00", "P00", "30", "EXPECTED_MATCH")],
                ["0", "2", *cluster_row("P00", "P01", "4.5", "UNEXPECTED_MATCH")],
                ["3", "1", *cluster_row("P03", "P03", "28", "EXPECTED_MATCH")]]
        return metrics_text(rows, CLUSTERED_CLASS, ["CLUSTER", "CLUSTER_SIZE", *CLUSTER_COLUMNS])
    raise KeyError(name)


def crosscheck_fixtures(out, reference, loci, p0):
    """The W27 inputs of tests/data/fingerprint, from their own Random(2727) after every W26
    writer: BAMs of P0 on chr1 of ref_100k.fa (depth 6), the list and map files the crosscheck
    options read, and the cluster inputs."""
    rng = random.Random(CROSSCHECK_SEED)
    sq = CHR1_SQ.replace("\tUR:ref_100k.fa", "")

    def bam(name, rg_lines, groups, alleles, flags=None, depth=6, extra=None):
        lines = read_pairs(rng, reference, loci, alleles, depth, 50, (120, 220), groups,
                           f"{name}_", flags=flags) if groups else []
        lines += extra(lines) if extra else []
        head = f"@HD\tVN:1.6\tSO:coordinate\n{sq}\n" + "".join(line + "\n" for line in rg_lines)
        return sam_to_bam(head + "".join(line + "\n" for line in lines), out / f"{name}.bam")

    # A header and no record: PU pzz, SM PE (the probe `empty2`).
    bam("empty_rg", ["@RG\tID:rg0\tSM:PE\tLB:lib0\tPU:pzz"], [], [])
    bam("nopu", ["@RG\tID:rg0\tSM:P0\tLB:lib0", "@RG\tID:rg1\tSM:P0\tLB:lib1"],
        ["rg0", "rg1"], [p0])
    bam("nosm", ["@RG\tID:rg0\tLB:lib0\tPU:pu0", "@RG\tID:rg1\tLB:lib1\tPU:pu1"],
        ["rg0", "rg1"], [p0])
    bam("lanes", ["@RG\tID:rg0\tSM:P0\tLB:lib0\tPU:FC1.1.AAA",
                  "@RG\tID:rg1\tSM:P0\tLB:lib1\tPU:FC2.1",
                  "@RG\tID:rg2\tSM:P0\tLB:lib1\tPU:FC3.2.CCC"], ["rg0", "rg1", "rg2"], [p0])

    def over_a_locus(line):
        fields = line.split("\t")
        chrom, pos = fields[2], int(fields[3])
        return any(c == chrom and pos <= p < pos + len(fields[9]) for c, p in loci)

    def supplementary(lines):
        at = next(i for i, line in enumerate(lines) if over_a_locus(line))
        fields = lines[at].split("\t")
        fields[0] += "_supp"
        fields[1] = str((int(fields[1]) & ~0x400) | 0x800)
        return ["\t".join(fields)]

    def all_duplicates(rng_):
        return 0x400, 60

    bam("dups", ["@RG\tID:rg0\tSM:P0\tLB:lib0\tPU:pu0"], ["rg0"], [p0], flags=all_duplicates,
        extra=supplementary)
    # p0.bam copied without its index: the input of REQUIRE_INDEX_FILES.
    write_bytes(out / "p0_noidx.bam", (out / "p0.bam").read_bytes())
    write_bytes(out / "inputs.list",
                "tests/data/fingerprint/p0.bam\n\ntests/data/fingerprint/p1.bam\n")
    write_bytes(out / "sample_map.tsv", "P0\tPX\n")
    write_bytes(out / "sample_map_short.tsv", "P0\n")
    write_bytes(out / "sample_map_dup.tsv", "P0\tA\nP0\tB\n")
    write_bytes(out / "sample_map_collide.tsv", "P0\tP1\n")
    write_bytes(out / "sample_file_map.tsv", "PX\ttests/data/fingerprint/p0.bam\n")
    write_bytes(out / "individual_map.tsv", "P0\tIND1\nP1\tIND1\n")
    write_bytes(out / "index_map.tsv",
                "tests/data/fingerprint/p0_noidx.bam\ttests/data/fingerprint/p0.bam.bai\n")
    for name, rows in (("chain3", chain3_rows()), ("ties", tie_rows()), ("names", name_rows()),
                       ("wrap5", wrap_rows(5))):
        write_bytes(out / f"cluster_{name}.txt", metrics_text(rows))
    for name in ("null_lod", "other_class", "other_empty", "unknown_column", "clustered_in"):
        write_bytes(out / f"cluster_{name}.txt", cluster_error_text(name))


SEEDED_SEED = 2828
DRAW_PLAN = [("big", 30), ("exact", 10), ("empty", 0), ("lowq", 25), ("spanA", 20), ("spanB", 0),
             ("after", 40), ("dups", 20)]


def minor_base(base):
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[base]


def draw_files(out, fasta, rng):
    """`draw.bam` (+ `.bai`) and `draw.haplotype_map.txt` in `out`: 28 single-SNP blocks on chr1
    of `fasta` (with its `.fai`), the loci of the LOCUS_MAX_READS draw tests: a 30-read locus,
    a 10-read locus, an uncovered one, low-quality bases, 20 reads over two SNPs, duplicates,
    and 20 loci of 5 to 60 reads. The major allele is the reference base, the minor the next of
    ACGT. Reads are written in coordinate order (the pileup order of the draw)."""
    out, fasta = Path(out), Path(fasta)
    chr1 = read_fasta(fasta)["chr1"].upper()
    plan = list(DRAW_PLAN) + [(f"r{k}", rng.randint(5, 60)) for k in range(20)]
    snps, records, pos, prev = [], [], 1000, 0
    for label, count in plan:
        if label == "spanB":
            snps.append((prev + 40, label))
            continue
        prev = pos
        snps.append((pos, label))
        for j in range(count):
            alt = rng.random() < 0.45
            lowq = label == "lowq" and j % 5 == 2
            dup = label == "dups" and j % 4 == 1
            records.append((pos - 20, f"{label}_{j}", alt, lowq, dup))
        pos += 1000
    snp_at = {p: (chr1[p - 1], minor_base(chr1[p - 1])) for p, _ in snps}
    fai = [line.split("\t") for line in (fasta.parent / (fasta.name + ".fai")).read_text()
           .splitlines()]
    sq = "".join(f"@SQ\tSN:{name}\tLN:{length}\n" for name, length, *_ in fai)
    rows = "".join(f"chr1\t{p}\ts{k}_{label}\t{snp_at[p][0]}\t{snp_at[p][1]}\t0.3\t\t\n"
                   for k, (p, label) in enumerate(snps))
    write_bytes(out / "draw.haplotype_map.txt", "@HD\tVN:1.6\n" + sq + COLUMNS + "\n" + rows)
    length = 100
    sam = "@HD\tVN:1.6\tSO:coordinate\n" + sq + "@RG\tID:g\tSM:S1\tLB:l\tPU:u\n"
    for start, name, alt, lowq, dup in records:
        bases, quals = list(chr1[start - 1:start - 1 + length]), ["I"] * length
        for p, (_, minor) in snp_at.items():
            if start <= p < start + length:
                if alt:
                    bases[p - start] = minor
                if lowq:
                    quals[p - start] = "+"
        sam += "\t".join([name, "1024" if dup else "0", "chr1", str(start), "60", f"{length}M",
                          "*", "0", "0", "".join(bases), "".join(quals), "RG:Z:g"]) + "\n"
    bam = sam_to_bam(sam, out / "draw.bam", order=None, index=False)
    run(["samtools", "index", bam])
    return bam, out / "draw.haplotype_map.txt"


def seeded_fixtures(out, reference, loci, people):
    """The W28 inputs of tests/data/fingerprint, from their own Random(2828) after every W26
    and W27 writer: the draw BAM and map, three mixes and two-sample BAMs of P0 and P1 on chr1
    of ref_100k.fa, a deep BAM (loci of 60 to 250 reads), and the maps and VCF the writer and
    model checks read."""
    rng = random.Random(SEEDED_SEED)
    draw_files(out, HERE / "ref_100k.fa", rng)
    sq = CHR1_SQ.replace("\tUR:ref_100k.fa", "")
    p0, p1 = people["P0"], people["P1"]

    def bam(name, rg_lines, lines):
        head = f"@HD\tVN:1.6\tSO:coordinate\n{sq}\n" + "".join(line + "\n" for line in rg_lines)
        return sam_to_bam(head + "".join(line + "\n" for line in lines), out / f"{name}.bam")

    def pairs(prefix, alleles, depth, groups, sites=loci, **kwargs):
        return read_pairs(rng, reference, sites, alleles, depth, 50, (120, 220), groups, prefix,
                          **kwargs)

    def at_rate(rate):
        def pick(rng_, indexed):
            return indexed[1] if rng_.random() < rate else indexed[0]
        return pick

    rg = "@RG\tID:{id}\tSM:{sm}\tLB:{lb}\tPU:{pu}"
    # P0 with P1 at 0.2, 60 pairs at each of the first 10 loci, one sample.
    bam("mix_rate", [rg.format(id="rg0", sm="P0", lb="lib0", pu="FC6.1")],
        pairs("mr_", [p0, p1], 60, ["rg0"], loci[:10], pick=at_rate(0.2), low_rate=0.0))
    # Three read groups of one sample (two libraries) over every locus.
    groups = ["rg0", "rg1", "rg2"]
    bam("mix_3rg", [rg.format(id=g, sm="P0", lb=f"lib{k % 2}", pu=f"FC7.{k + 1}")
                    for k, g in enumerate(groups)],
        pairs("m3_", [p0, p1], 12, groups, pick=at_rate(0.1)))
    # Two samples in one file.
    bam("two_samples", [rg.format(id="rg0", sm="P0", lb="lib0", pu="FC8.1"),
                        rg.format(id="rg1", sm="P1", lb="lib1", pu="FC8.2")],
        pairs("t0_", [p0], 6, ["rg0"]) + pairs("t1_", [p1], 6, ["rg1"]))
    # Loci of 60 to 250 reads: above the cap of both tools at its default (50 and 200).
    lines = []
    for k, depth in enumerate((60, 120, 250, 60, 120, 250, 150, 200)):
        lines += pairs(f"d{k}_", [p0], depth, ["rg0"], [loci[k]], low_rate=0.0)
    bam("deep", [rg.format(id="rg0", sm="P0", lb="lib0", pu="FC9.1")], lines)

    # Maps over chr1: a SNP whose alleles both differ from the reference base, a name twice,
    # and a MAF of 0.
    head = "@HD\tVN:1.6\n" + sq + "\n" + COLUMNS + "\n"
    sites = [pos for _, pos in loci[:3]]
    base = reference["chr1"][sites[0] - 1].upper()
    alleles = [b for b in BASES if b != base][:2]
    write_bytes(out / "ref_noallele.haplotype_map.txt",
                head + f"chr1\t{sites[0]}\tna1\t{alleles[0]}\t{alleles[1]}\t0.3\n"
                f"chr1\t{sites[1]}\tna2\t{reference['chr1'][sites[1] - 1].upper()}\t"
                f"{minor_base(reference['chr1'][sites[1] - 1].upper())}\t0.3\n")
    # Two blocks (anchors da and db) whose first SNP is named dn1: Picard keeps both, and
    # its VCF writer finds the name twice. Rows without an anchor would share one block.
    rows = ""
    fourth = loci[3][1]
    for name, pos, anchor in (("dn1", sites[0], "da"), ("da", sites[1], ""),
                              ("dn1", sites[2], "db"), ("db", fourth, "")):
        ref = reference["chr1"][pos - 1].upper()
        rows += f"chr1\t{pos}\t{name}\t{ref}\t{minor_base(ref)}\t0.3\t{anchor}\n"
    write_bytes(out / "dup_name.haplotype_map.txt", head + rows)
    rows = ""
    for name, pos, maf in (("mf0", sites[0], "0.0"), ("mf1", sites[1], "0.3"),
                           ("mf2", sites[2], "0.4")):
        ref = reference["chr1"][pos - 1].upper()
        rows += f"chr1\t{pos}\t{name}\t{ref}\t{minor_base(ref)}\t{maf}\n"
    write_bytes(out / "maf0.haplotype_map.txt", head + rows)
    # A sample in the header and no record.
    write_bytes(out / "empty_people.vcf", genotype_vcf([CHR1], reference, [], {"P0": {}}))
    # The AD the java.util.Random(42) model predicts per cap (imported late: that module
    # imports this one).
    sys.path.insert(0, str(HERE.parent / "concordance"))
    import contamination_inputs
    contamination_inputs.write_draw_expected(out / "draw.bam", out / "draw.haplotype_map.txt",
                                             out / "draw_expected.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("out", nargs="?", type=Path, default=HERE / "fingerprint")
    parser.add_argument("--probes", type=Path, metavar="DIR")
    parser.add_argument("--map-only", nargs=2, metavar=("N", "OUT"))
    args = parser.parse_args()
    if args.probes:
        probe_fp(args.probes / "fp")
        probe_map(args.probes / "map")
    elif args.map_only:
        map_only(int(args.map_only[0]), Path(args.map_only[1]))
    else:
        fixtures(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
