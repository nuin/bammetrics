"""Inputs of wave W32 (CollectSamErrorMetrics 1): sites VCFs, interval lists, a reference with N and
lower-case runs, a CRAM, a planted 2-contig reference and the planted BAMs whose reads each name
what they plant. Run `python3 sam_error_inputs.py OUT [CORPUS] [T1] [EXOME]` (defaults: the
directories of tests/corpus/out) to write them into OUT.

Every coordinate below is 1-based, as in a VCF or a SAM line. Every BAM is coordinate sorted and
indexed except `unsorted.bam`. The planted reads carry the bases of `planted.fa` except where a
name says they differ: a read named `ov_three_way` is the pair of the three-way disagreement."""
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).parent))

import variant_vcfs as vv  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / "tests" / "corpus" / "out"
SEED = 32
PLANTED_CONTIGS = [("p1", 5000), ("p2", 5000)]
NEXT = {"A": "C", "C": "G", "G": "T", "T": "A"}
OTHER = {"A": "G", "C": "T", "G": "A", "T": "C"}
# The foundation sites of probe w32 (docs/07 W32), as the probe wrote them.
FOUNDATION_SITES = [
    ("chr1", 1000, "A", ["G"], "PASS", "."),
    ("chr1", 1001, "C", ["T"], ".", "."),
    ("chr1", 1002, "G", ["A"], "LowQual", "."),
    ("chr1", 1477, "C", ["T"], "PASS", "."),
    ("chr1", 2000, "AAGT", ["A"], "PASS", "."),
    ("chr1", 4846, "A", [], "PASS", "."),
    ("chr2", 900, "G", ["T"], "PASS", "."),
]


def fai(path):
    """[(name, length)] of an indexed FASTA, from its .fai."""
    rows = [line.split("\t") for line in Path(str(path) + ".fai").read_text().splitlines()]
    return [(r[0], int(r[1])) for r in rows]


def vcf_header(contigs):
    lines = vv.header([], contigs=False)
    lines[1:1] = [f"##contig=<ID={name},length={length}>" for name, length in contigs]
    return lines


def sites(out, name, contigs, records):
    """A sites VCF `out/name` over `contigs` [(name, length)] from `records`
    [(contig, pos, ref, alts, filter, info)] in file order. A `name` ending `.vcf.gz` is bgzip
    with a tabix index (the plain file is removed); any other name is written plain, no index."""
    out = Path(out)
    lines = [vv.record(c, pos, ref, alts, [], filt=filt, info=info) for c, pos, ref, alts, filt, info in records]
    if name.endswith(".vcf.gz"):
        plain = out / name[:-3]
        gz = vv.write_vcf(plain, vcf_header(contigs), lines, index=True)
        plain.unlink()
        return gz
    return vv.write_vcf(out / name, vcf_header(contigs), lines)


def read_fasta(path):
    names, seqs = [], {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            names.append(line[1:].split()[0])
            seqs[names[-1]] = []
        else:
            seqs[names[-1]].append(line)
    return names, {n: "".join(s) for n, s in seqs.items()}


def write_fasta(path, names, seqs, width=60):
    with open(path, "w") as out:
        for name in names:
            out.write(f">{name}\n")
            seq = seqs[name]
            out.writelines(seq[i:i + width] + "\n" for i in range(0, len(seq), width))
    pysam.faidx(str(path))


def dict_for(fasta, dictionary):
    subprocess.run(["samtools", "dict", "-o", str(dictionary), str(fasta)], check=True)


# ---- planted reference and BAMs ----------------------------------------------------------

def planted_reference(out):
    """planted.fa (+ .fai, .dict): p1 and p2 of 5,000 upper-case bases from seed 32."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    seqs = {n: "".join(rng.choice("ACGT") for _ in range(length)) for n, length in PLANTED_CONTIGS}
    fasta = out / "planted.fa"
    write_fasta(fasta, [n for n, _ in PLANTED_CONTIGS], seqs)
    dict_for(fasta, out / "planted.dict")
    return fasta


class Planter:
    """Builds reads on the planted reference; each read is named after what it plants."""

    def __init__(self, ref):
        self.ref = pysam.FastaFile(str(ref))
        self.header = pysam.AlignmentHeader.from_dict({
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": n, "LN": ln} for n, ln in PLANTED_CONTIGS],
            "RG": [{"ID": "rg1", "SM": "sample", "LB": "lib", "PL": "ILLUMINA"}]})
        self.reads = []

    def read(self, name, contig, start, cigar, flag=0, mapq=60, edits=None, quals=None, qual=30,
             mate=None, tlen=0, order=None):
        """One read at 1-based `start`. `edits` maps a query offset to a base, `quals` a query
        offset to a quality; the rest copies the reference (inserted bases cycle `ACGT`)."""
        tid = [n for n, _ in PLANTED_CONTIGS].index(contig)
        ops = parse_cigar(cigar)
        bases, refpos = [], start - 1
        for op, n in ops:
            if op == "M":
                bases += list(self.ref.fetch(contig, refpos, refpos + n))
                refpos += n
            elif op == "D":
                refpos += n
            elif op == "I":
                bases += ["ACGT"[i % 4] for i in range(n)]
            elif op == "S":
                bases += ["T"] * n
        for offset, base in (edits or {}).items():
            bases[offset] = base
        qualities = [qual] * len(bases)
        for offset, q in (quals or {}).items():
            qualities[offset] = q
        r = pysam.AlignedSegment(self.header)
        r.query_name = name
        r.flag = flag
        r.reference_id = tid
        r.reference_start = start - 1
        r.mapping_quality = mapq
        r.cigarstring = cigar
        r.query_sequence = "".join(bases)
        r.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + q) for q in qualities)) \
            if qualities else None
        r.set_tag("RG", "rg1")
        if mate is not None:
            r.next_reference_id = tid
            r.next_reference_start = mate - 1
            r.template_length = tlen
        self.reads.append(r)
        return r

    def pair(self, name, contig, s1, s2, length=40, edits1=None, edits2=None, quals1=None,
             quals2=None):
        """An FR pair: read 1 forward at s1, read 2 reverse at s2, `length`M each."""
        tlen = s2 + length - s1
        cigar = f"{length}M"
        self.read(name, contig, s1, cigar, flag=1 | 2 | 32 | 64, edits=edits1, quals=quals1,
                  mate=s2, tlen=tlen)
        self.read(name, contig, s2, cigar, flag=1 | 2 | 16 | 128, edits=edits2, quals=quals2,
                  mate=s1, tlen=-tlen)

    def ref_base(self, contig, pos):
        return self.ref.fetch(contig, pos - 1, pos).upper()

    def write(self, path, sort=True, so="coordinate", index=True):
        reads = list(self.reads)
        if sort:
            reads.sort(key=lambda r: (r.reference_id if r.reference_id >= 0 else 1 << 30, r.reference_start))
        header = self.header.to_dict()
        header["HD"] = {"VN": "1.6", "SO": so}
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            for r in reads:
                out.write(r)
        if index:
            pysam.index(str(path))
        return Path(path)


def parse_cigar(text):
    ops, number = [], ""
    for ch in text:
        if ch.isdigit():
            number += ch
        else:
            ops.append((ch, int(number)))
            number = ""
    return ops


def overlap_bam(out, ref):
    """Pairs on p1 over 40M reads whose overlap (10 bases from the second start) shows each
    kind. The shared locus of a pair is its second start + 10 (1-based)."""
    pl = Planter(ref)
    p = pl.ref_base

    # ov_agree: both reads equal the reference over the overlap.
    pl.pair("ov_agree", "p1", 100, 110)
    # ov_ref_only: both reads carry the same base that is not the reference at 320.
    base = NEXT[p("p1", 320)]
    pl.pair("ov_ref_only", "p1", 300, 310, edits1={320 - 300: base}, edits2={320 - 310: base})
    # ov_ref_and_mate: read 1 differs at 520, the mate equals the reference.
    pl.pair("ov_ref_and_mate", "p1", 500, 510, edits1={520 - 500: NEXT[p("p1", 520)]})
    # ov_three_way: read 1, the mate and the reference at 720 are three different bases.
    ref720 = p("p1", 720)
    pl.pair("ov_three_way", "p1", 700, 710, edits1={720 - 700: NEXT[ref720]}, edits2={720 - 710: OTHER[ref720]})
    # ov_n_base: read 1 has an N at 920, a no-call.
    pl.pair("ov_n_base", "p1", 900, 910, edits1={920 - 900: "N"})
    # ov_low_mate_q: the mate's base at 1120 is under Q20; read 1 differs from the reference.
    pl.pair("ov_low_mate_q", "p1", 1100, 1110, edits1={1120 - 1100: NEXT[p("p1", 1120)]},
            quals2={1120 - 1110: 5})
    # ov_reverse_ref_only: the three kinds again on p2, so the reverse-strand complement and a
    # second contig both appear.
    ref_p2 = p("p2", 220)
    pl.pair("ov_p2_three_way", "p2", 200, 210, edits1={220 - 200: NEXT[ref_p2]}, edits2={220 - 210: OTHER[ref_p2]})
    # ov_unpaired: no mate, so no overlap; one mismatch at 1320.
    pl.read("ov_unpaired", "p1", 1300, "40M", edits={20: NEXT[p("p1", 1320)]})
    return pl.write(Path(out) / "overlap.bam")


def indels_bam(out, ref):
    pl = Planter(ref)
    p = pl.ref_base
    # lead_ins: starts with I at position 1, so position 0 is a locus (reference `-`).
    pl.read("lead_ins", "p1", 1, "5I45M")
    # ins_then_del: I directly followed by D.
    pl.read("ins_then_del", "p1", 200, "20M2I3D25M")
    # did: D, I, D with 2M between, so the second D is over one base from the first.
    pl.read("did", "p1", 400, "10M1D2I2M3D20M")
    # del_site_3: a 3-base D at 1030-1032 over the site planted_sites.vcf.gz holds at 1031.
    pl.read("del_site_3", "p1", 1000, "30M3D30M")
    # ins_lowq: an insertion whose first base is under Q20.
    pl.read("ins_lowq", "p1", 1500, "20M2I20M", quals={20: 10})
    # twin_del: two byte-identical records with a D (one deletion entry, as htsjdk's map keeps).
    pl.read("twin_del", "p1", 1800, "20M2D20M")
    pl.read("twin_del", "p1", 1800, "20M2D20M")
    # del_both_contigs: a deletion at the same position number on each contig.
    pl.read("del_both_contigs", "p1", 2000, "20M2D20M")
    pl.read("del_both_contigs", "p2", 2000, "20M2D20M")
    # rev_ins, rev_del: reverse strand, for CYCLE and REFERENCE_BASE under indels.
    pl.read("rev_ins", "p1", 2300, "25M2I25M", flag=16)
    pl.read("rev_del", "p1", 2500, "25M2D25M", flag=16)
    # qual_ramp: one read of 94 bases whose qualities run 0 to 93.
    pl.read("qual_ramp", "p2", 3000, "94M", qual=0, quals={i: i for i in range(94)},
            edits={10: NEXT[p("p2", 3010)], 70: NEXT[p("p2", 3070)]})
    # long_del: a 12-base deletion, and a mismatch two bases after an insertion.
    pl.read("long_del", "p2", 3300, "20M12D20M")
    pl.read("ins_mismatch", "p2", 3600, "20M3I23M", edits={25: NEXT[p("p2", 3622)]})
    return pl.write(Path(out) / "indels.bam")


def adjacent_bam(out, ref):
    """D I D with no M between: Picard flags ADJACENT_INDEL_IN_CIGAR, so runs use SILENT."""
    pl = Planter(ref)
    pl.read("did_adjacent", "p1", 400, "10M1D2I3D20M")
    pl.read("did_adjacent_rev", "p2", 800, "10M2D3I1D20M", flag=16)
    return pl.write(Path(out) / "adjacent.bam")


def flags_bam(out, ref):
    pl = Planter(ref)
    p = pl.ref_base
    flagged = [("fl_plain", 0, 60), ("fl_dup", 1024, 60), ("fl_secondary", 256, 60),
               ("fl_supplementary", 2048, 60), ("fl_qcfail", 512, 60), ("fl_mapq19", 0, 19),
               ("fl_mapq20", 0, 20)]
    for i, (name, flag, mapq) in enumerate(flagged):
        start = 100 + 100 * i
        pl.read(name, "p1", start, "40M", flag=flag, mapq=mapq, edits={20: NEXT[p("p1", start + 20)]})
    # fl_unmapped_placed: unmapped with a reference and a position, and a mapped mate flag set.
    r = pl.read("fl_unmapped_placed", "p1", 1000, "40M", flag=4)
    r.cigartuples = None
    r.mapping_quality = 0
    return pl.write(Path(out) / "flags.bam")


def lead_del_bam(out, ref):
    pl = Planter(ref)
    # A D before any read base: the deletion's offset is -1, which BASE_QUALITY cannot index
    # (Picard: ArrayIndexOutOfBoundsException). With a clip in front the offset is the clip's.
    pl.read("lead_del", "p1", 100, "3D20M")
    return pl.write(Path(out) / "lead_del.bam")


def noqual_bam(out, ref):
    pl = Planter(ref)
    r = pl.read("noqual", "p1", 100, "20M")
    r.query_qualities = None
    return pl.write(Path(out) / "noqual.bam")


def unsorted_bam(out, ref):
    pl = Planter(ref)
    pl.read("unsorted_b", "p1", 500, "20M")
    pl.read("unsorted_a", "p1", 100, "20M")
    return pl.write(Path(out) / "unsorted.bam", sort=False, so="unsorted", index=False)


def planted_bams(out, ref):
    """name -> path of the six planted BAMs, written into `out`."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    return {"overlap": overlap_bam(out, ref), "indels": indels_bam(out, ref), "adjacent": adjacent_bam(out, ref),
            "flags": flags_bam(out, ref), "lead_del": lead_del_bam(out, ref),
            "noqual": noqual_bam(out, ref), "unsorted": unsorted_bam(out, ref)}


def planted_sites(out, ref):
    contigs = PLANTED_CONTIGS
    fa = pysam.FastaFile(str(ref))

    def base(c, pos):
        return fa.fetch(c, pos - 1, pos).upper()

    records = [
        ("p1", 321, base("p1", 321), [NEXT[base("p1", 321)]], "PASS", "."),
        ("p1", 1000, base("p1", 1000), [NEXT[base("p1", 1000)]], "LowQual", "."),
        ("p1", 1031, base("p1", 1031), [NEXT[base("p1", 1031)]], "PASS", "."),
        ("p1", 1850, base("p1", 1850), [], "PASS", "END=1855"),
        ("p2", 2005, base("p2", 2005), [NEXT[base("p2", 2005)]], ".", "."),
    ]
    return sites(out, "planted_sites.vcf.gz", contigs, records)


# ---- sites on a corpus reference ----------------------------------------------------------

def covered_sites(bam, ref):
    """Records at covered loci of `bam`: per contig a SNP, a 3-base deletion, an MNP, a filtered
    site and an END record, each on a read of a single M operation, in increasing position."""
    fa = pysam.FastaFile(str(ref))
    out = []
    with pysam.AlignmentFile(str(bam), "rb") as handle:
        for contig, _ in fai(ref):
            simple = [r for r in handle.fetch(contig) if r.cigarstring and r.cigarstring.endswith("M")
                      and r.cigarstring[:-1].isdigit() and int(r.cigarstring[:-1]) >= 40
                      and not r.is_unmapped]
            picks = simple[5::25][:5]
            rows = []
            for kind, read in zip(["snp", "del", "mnp", "filtered", "end"], picks):
                pos = read.reference_start + 11  # 1-based, inside the read
                if kind == "snp":
                    b = fa.fetch(contig, pos - 1, pos).upper()
                    rows.append((contig, pos, b, [NEXT[b]], "PASS", "."))
                elif kind == "del":
                    seq = fa.fetch(contig, pos - 1, pos + 3).upper()
                    rows.append((contig, pos, seq, [seq[0]], "PASS", "."))
                elif kind == "mnp":
                    seq = fa.fetch(contig, pos - 1, pos + 1).upper()
                    rows.append((contig, pos, seq, ["".join(NEXT[c] for c in seq)], "PASS", "."))
                elif kind == "filtered":
                    b = fa.fetch(contig, pos - 1, pos).upper()
                    rows.append((contig, pos, b, [NEXT[b]], "LowQual", "."))
                else:
                    b = fa.fetch(contig, pos - 1, pos).upper()
                    rows.append((contig, pos, b, [], "PASS", f"END={pos + 10}"))
            rows.sort(key=lambda r: r[1])
            out += rows
    return out


def foundation_sites(ref):
    fa = pysam.FastaFile(str(ref))
    rows = list(FOUNDATION_SITES)
    b = fa.fetch("chr2", 1199, 1200).upper()
    rows.append(("chr2", 1200, b, [], "PASS", "END=1260"))
    # A record on a contig the reference lacks goes first, in a header with no such contig.
    return [("chrZ", 500, "A", ["C"], "PASS", ".")] + rows


def interval_lists(out, ref):
    contigs = fai(ref)
    (c1, _), (c2, _) = contigs[0], contigs[1]
    l1 = [(c1, 1000, 20000, "a"), (c2, 5000, 30000, "b")]
    l2 = [(c1, 10000, 30000, "c"), (c2, 1, 15000, "d")]
    return (vv.interval_list(Path(out) / "l1.interval_list", l1, contigs),
            vv.interval_list(Path(out) / "l2.interval_list", l2, contigs))


def reference_with_n(out, ref):
    names, seqs = read_fasta(ref)
    chr1 = list(seqs["chr1"])
    chr1[1002:1004] = ["N", "N"]  # chr1:1003-1004
    chr1[1099:1102] = [c.lower() for c in chr1[1099:1102]]  # chr1:1100-1102
    seqs["chr1"] = "".join(chr1)
    fasta = Path(out) / "ref_n.fa"
    write_fasta(fasta, names, seqs)
    dict_for(fasta, Path(out) / "ref_n.dict")
    return fasta


def write_all(out, corpus, t1, exome):
    """Write every W32 input into `out`; name -> path. `corpus` and `exome` are directories
    (ref.fa, corpus.bam or exome.bam), `t1` is t1.bam with reference.fa beside it."""
    out, corpus, t1, exome = Path(out), Path(corpus), Path(t1), Path(exome)
    out.mkdir(parents=True, exist_ok=True)
    files = {}

    def keep(path):
        files[Path(path).name] = Path(path)
        return Path(path)

    ref = corpus / "ref.fa"
    fcontigs = fai(ref)
    keep(sites(out, "sites_foundation.vcf.gz", fcontigs, foundation_sites(ref)))
    keep(sites(out, "sites_t1.vcf.gz", fai(t1.parent / "reference.fa"),
               covered_sites(t1, t1.parent / "reference.fa")))
    keep(sites(out, "sites_exome.vcf.gz", fai(exome / "ref.fa"),
               covered_sites(exome / "exome.bam", exome / "ref.fa")))
    plain_rows = [r for r in foundation_sites(ref) if r[0] != "chrZ"]
    keep(sites(out, "sites_plain.vcf", fcontigs, plain_rows))
    by_contig = sorted(plain_rows, key=lambda r: (r[0] != "chr2", r[1]))  # chr2 records first
    keep(sites(out, "sites_out_of_order.vcf.gz", fcontigs, by_contig))
    for path in interval_lists(out, ref):
        keep(path)
    keep(reference_with_n(out, ref))
    cram = out / "corpus.cram"
    subprocess.run(["samtools", "view", "-C", "--output-fmt-option", "version=3.0", "-T", str(ref),
                    "-o", str(cram), str(corpus / "corpus.bam")], check=True)
    keep(cram)
    planted = keep(planted_reference(out))
    nodict = out / "planted_nodict.fa"
    shutil.copy(planted, nodict)
    pysam.faidx(str(nodict))
    keep(nodict)
    keep(planted_sites(out, planted))
    for stem, path in planted_bams(out, planted).items():
        keep(path)
    return files


def main(argv):
    if not 2 <= len(argv) <= 5:
        sys.exit(__doc__.split("\n\n")[0])
    out = Path(argv[1])
    corpus = Path(argv[2]) if len(argv) > 2 else CORPUS / "foundation"
    t1 = Path(argv[3]) if len(argv) > 3 else CORPUS / "t1.bam"
    exome = Path(argv[4]) if len(argv) > 4 else CORPUS / "exome"
    for name, path in sorted(write_all(out, corpus, t1, exome).items()):
        print(f"{name}\t{path.stat().st_size}")


if __name__ == "__main__":
    main(sys.argv)
