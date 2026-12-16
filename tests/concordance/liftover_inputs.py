"""Inputs of the W19 concordance modules (LiftOverIntervalList, LiftoverVcf,
ExtractSequences, NormalizeFasta, SortGff): two references, a UCSC chain with
strand flips between them, interval lists on the source, and the synthetic GFF3
files of spec-SortGff section 12. Seeded; every writer takes an output
directory and returns the paths it wrote.

  src.fa   s1 6000, s2 4000, s3 600 bases (+ .fai, .dict with M5, AS, SP, UR)
  tgt.fa   t1 5000, t2 3000, t3 800 bases, a lower-case run on t1 and an N run
           on t2 (+ .fai, .dict)
  chain.txt
    1  s1:0-3000    -> t1:0-2995  +  four blocks: a source-only gap of 10 at
                                     1000, a target-only gap of 5 at 2000, a gap
                                     of 5 on both sides at 2500
    2  s1:3000-6000 -> t2:0-3000  -  two blocks, a gap of 100 on both sides
    3  s2:0-2000    -> t1:3000-5000 +
    4  s2:2000-4000 -> t3:0-800   -  a source-only gap of 1200
    5  s2:500-600   -> t2:2900-3000 + (s2:501-600 lifts on chains 3 and 5)
    7  s3:0-300     -> t3:0-300   +  a block of no base at 150
  chain_missing.txt  chain.txt and chain 6, s3:300-600 -> t9, a contig tgt.dict
           lacks

Interval lists hold the source dictionary; zero_length.interval_list and
zero_block.interval_list each make Picard throw.

Used by tests/data/make_liftover_fixtures.py for tests/data/liftover.
"""
import gzip
import hashlib
import random
from pathlib import Path

SEED = 19
LINE = 60

SOURCE = (("s1", 6000), ("s2", 4000), ("s3", 600))
TARGET = (("t1", 5000), ("t2", 3000), ("t3", 800))

CHAIN = """\
chain 5000 s1 6000 + 0 3000 t1 5000 + 0 2995 1
1000 10 0
990 0 5
500 5 5
495

chain 4000 s1 6000 + 3000 6000 t2 3000 - 0 3000 2
1400 100 100
1500

chain 3000 s2 4000 + 0 2000 t1 5000 + 3000 5000 3
2000

chain 100 s2 4000 + 2000 4000 t3 800 - 0 800 4
400 1200 0
400

chain 50 s2 4000 + 500 600 t2 3000 + 2900 3000 5
100

chain 10 s3 600 + 0 300 t3 800 + 0 300 7
100 50 50
0 50 50
100
"""

MISSING = "\nchain 10 s3 600 + 300 600 t9 600 + 0 300 6\n300\n"

# Chain files htsjdk refuses: name -> text.
BAD_CHAINS = {
    "bad_fields.txt": "chain 5000 s1 6000 + 0 3000 t1 5000 + 0 2995\n3000\n",
    "bad_terminal.txt": "chain 3000 s2 4000 + 0 2000 t1 5000 + 3000 5000 3\n2000 0 0\n",
    "bad_int.txt": "chain 3000 s2 4000 + 0 2000 t1 5000 + 3000 5000 3\n1000 x 0\n1000\n",
    "bad_name.txt": "chain 3000  4000 + 0 2000 t1 5000 + 3000 5000 3\n2000\n",
    "bad_blank.txt": "chain 3000 s2 4000 + 0 2000 t1 5000 + 3000 5000 3\n2000\n\n\n",
    "bad_header_int.txt": "chain 3000 s2 4000 + 0 2x00 t1 5000 + 3000 5000 3\n2000\n",
    "bad_validate.txt": "chain 3000 s2 4000 + 0 2000 t1 5000 + 3000 5000 3\n1500\n",
}

# s1 to t1: interval -> the lift on chain 1 (1-based, closed), for reading the cases.
INTERVALS = [
    ("s1", 101, 200, "+", "inside"),
    ("s1", 101, 200, "-", "inside_minus"),
    ("s1", 101, 200, "+", "inside"),  # a duplicate line
    ("s1", 995, 1015, "+", "source_gap"),  # 11 of 21 bases: rejected
    ("s1", 981, 1001, "+", "gap_20_of_21"),
    ("s1", 982, 1001, "+", "gap_19_of_20"),  # exactly at 0.95
    ("s1", 983, 1002, "+", "gap_18_of_20"),
    ("s1", 1991, 2010, "+", "target_gap"),  # lifted span 25 bases long
    ("s1", 1, 10, "+", "contig_start"),
    ("s1", 500, 500, "+", "one_base"),
    ("s1", 3101, 3200, "+", "minus_chain"),
    ("s1", 3101, 3200, "-", "minus_chain_minus"),
    ("s1", 5991, 6000, "+", "contig_end"),
    ("s1", 4351, 4450, "+", "minus_gap"),  # chain 2's gap of 100
    ("s2", 101, 200, "+", "."),
    ("s2", 521, 580, "+", "two_chains"),
    ("s2", 2501, 2600, "+", "in_gap"),
    ("s2", 3991, 4000, "-", "edge_minus"),
    ("s2", 2301, 2700, "+", "below"),  # 100 of 400 on chain 4
    ("zz", 1, 10, "+", "unknown_contig"),  # dropped by the reader
    ("s1", 50, 60, "+", "unsorted"),
]


def bases(length, rng):
    return "".join(rng.choice("ACGT") for _ in range(length))


def reference_texts():
    """The two references as {name: [(contig, bases)]}."""
    rng = random.Random(SEED)
    src = [(name, bases(length, rng)) for name, length in SOURCE]
    tgt = [(name, bases(length, rng)) for name, length in TARGET]
    t1 = tgt[0][1]
    tgt[0] = ("t1", t1[:100] + t1[100:200].lower() + t1[200:])
    t2 = tgt[1][1]
    tgt[1] = ("t2", t2[:500] + "N" * 60 + t2[560:])
    return {"src": src, "tgt": tgt}


def write_fasta(path, contigs, assembly):
    """FASTA wrapped at LINE, its .fai and a .dict with M5, AS, SP and UR."""
    path = Path(path)
    out, fai, offset = [], [], 0
    for name, seq in contigs:
        header = f">{name}\n"
        offset += len(header)
        fai.append(f"{name}\t{len(seq)}\t{offset}\t{LINE}\t{LINE + 1}\n")
        lines = [seq[i:i + LINE] + "\n" for i in range(0, len(seq), LINE)]
        out.append(header + "".join(lines))
        offset += sum(len(line) for line in lines)
    path.write_text("".join(out))
    Path(str(path) + ".fai").write_text("".join(fai))
    dictionary = path.with_suffix(".dict")
    dictionary.write_text(dict_text(contigs, assembly, path.name))
    return [path, Path(str(path) + ".fai"), dictionary]


def dict_text(contigs, assembly, uri):
    lines = ["@HD\tVN:1.6\n"]
    for name, seq in contigs:
        md5 = hashlib.md5(seq.upper().encode()).hexdigest()
        lines.append(f"@SQ\tSN:{name}\tLN:{len(seq)}\tM5:{md5}\tAS:{assembly}\tSP:synthetic\tUR:{uri}\n")
    return "".join(lines)


def references(out):
    out = Path(out)
    texts = reference_texts()
    return write_fasta(out / "src.fa", texts["src"], "src") + write_fasta(out / "tgt.fa", texts["tgt"], "tgt")


def chains(out):
    """chain.txt and its variants: gzip, CRLF, comments, a repeated chain, a
    repeated id, other scores; chain_missing.txt; the refused files."""
    out = Path(out)
    written = {}

    def put(name, text):
        path = out / name
        if name.endswith(".gz"):
            path.write_bytes(gzip.compress(text.encode(), mtime=0))
        else:
            path.write_bytes(text.encode())
        written[name] = path

    put("chain.txt", CHAIN)
    put("chain.txt.gz", CHAIN)
    put("chain_crlf.txt", CHAIN.replace("\n", "\r\n"))
    put("chain_comments.txt", "#score: from to\n" + CHAIN.replace("\n\nchain 3000", "\n\n# chain three\n#\nchain 3000"))
    third = "chain 3000 s2 4000 + 0 2000 t1 5000 + 3000 5000 3\n2000\n"
    put("chain_repeated.txt", CHAIN + "\n" + third)  # equal chains: one hit
    put("chain_dup_id.txt", CHAIN + "\n" + third.replace("chain 3000", "chain 2999"))
    scores = CHAIN.replace("chain 5000 ", "chain 0 ").replace("chain 4000 ", "chain 1e3 ").replace("chain 100 ", "chain NaN ")
    put("chain_scores.txt", scores)
    put("chain_missing.txt", CHAIN + MISSING)
    for name, text in BAD_CHAINS.items():
        put(name, text)
    return written


def interval_header(extra=""):
    contigs = reference_texts()["src"]
    return dict_text(contigs, "src", "src.fa").replace("@HD\tVN:1.6\n", "@HD\tVN:1.6" + extra + "\n")


def interval_lists(out):
    out = Path(out)
    body = "".join(f"{c}\t{s}\t{e}\t{st}\t{n}\n" for c, s, e, st, n in INTERVALS)
    written = {}

    def put(name, text):
        written[name] = out / name
        written[name].write_text(text)

    put("in.interval_list", interval_header() + body)
    rich = (interval_header("\tSO:coordinate") + "@RG\tID:rg1\tSM:s\n@PG\tID:pg\tPN:make\n@CO\tlifted\n")
    put("rich.interval_list", rich + body)
    put("empty.interval_list", interval_header())
    put("zero_length.interval_list", interval_header() + "s1\t101\t200\t+\tok\ns1\t11\t10\t+\tzero\n")
    put("zero_block.interval_list", interval_header() + "s3\t1\t100\t+\tfine\ns3\t140\t160\t+\tspans\n")
    put("unnamed_input.interval_list", interval_header() + "s1\t101\t200\t+\t\n")
    return written


# GFF3 cases of spec-SortGff section 12: name -> bytes. A name ending
# `_fail` makes Picard throw.
V = b"##gff-version 3\n"


def feature(contig, start, end, attributes, kind=b"gene", score=b".", strand=b"+", phase=b"."):
    return b"\t".join([contig, b"src", kind, str(start).encode(), str(end).encode(), score, strand, phase, attributes]) + b"\n"


GFF = {
    "a.gff3": V
    + b"chrB\tsrc~x\tgene\t10\t100\t-3\t?\t-1\tID=g1;Note=a%2Cb,c%3Bd;Alias=%C3%A9+x\n"
    + b"chrB\tsrc\tmRNA\t10\t90\t1e1\t+\t0\tID=m1;Parent=g1;Z=1;A=2;Z=3\n"
    + b"chrA\tsrc\texon\t5\t20\tNaN\t-\t2\tID=e1;Parent=a,b\n"
    + b"chrA\tsrc\tCDS\t5\t20\t0.50\t.\t.\tParent=e1\n",
    "b_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a") + feature(b"c1", 2, 5, b"ID=b;"),
    "m1_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a,b"),
    "m2_fail.gff3": V + feature(b"c1", 1, 5, b"Name=a,b"),
    "m3_fail.gff3": V + feature(b"c1", 1, 5, b"a=b=c"),
    "m6_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a%2Cb,c"),
    "m8_fail.gff3": V + feature(b"c1", 1, 5, b"k"),
    "m4.gff3": V + feature(b"c1", 1, 5, b"=x;k=;ID="),
    "m5.gff3": V + feature(b"c1", 1, 5, b"Parent=;ID=q"),
    "m7.gff3": V + feature(b"c1", 1, 5, b" ID = a ; Note = b "),
    "m9.gff3": V + feature(b"c1", 1, 5, b"Parent=p1,p2;Alias=x,y"),
    "c_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a") + b"\n" + feature(b"c1", 2, 5, b"ID=b"),
    "d_fail.gff3": feature(b"c1", 1, 5, b"ID=a"),
    "l1_fail.gff3": V + b"c1\tsrc\tgene\t1\t5\t.\t+\t.\n",
    "l2_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a") + b"c1\tsrc\tgene\tx\t5\t.\t+\t.\tID=b\n",
    "l3_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a", phase=b"x"),
    "l4_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a", score=b".f"),
    "l5.gff3": V + b"c1\tsrc\tgene\t+7\t9\t .5f \t+\t.\tID=a\n",
    "e_fail.gff3": V + feature(b"c1", 1, 5, b"ID=b%zz"),
    "e2_fail.gff3": V + feature(b"c1", 1, 5, b"ID=b%2"),
    "url_2z_fail.gff3": V + feature(b"c1", 1, 5, b"ID=%2z"),
    "url_z2_fail.gff3": V + feature(b"c1", 1, 5, b"ID=%z2"),
    "url_plus1_fail.gff3": V + feature(b"c1", 1, 5, b"ID=%+1"),
    "url_minus1_fail.gff3": V + feature(b"c1", 1, 5, b"ID=%-1"),
    "url_pct_fail.gff3": V + feature(b"c1", 1, 5, b"ID=%"),
    "url_pctpct_fail.gff3": V + feature(b"c1", 1, 5, b"ID=%%41"),
    "url_contig_fail.gff3": V + feature(b"c%zz", 1, 5, b"ID=a"),
    "url_c3.gff3": V + feature(b"c1", 1, 5, b"ID=b%C3x%A9;Note=%E2%82"),
    "url_supp.gff3": V + feature(b"c1", 1, 5, b"ID=x%F0%9F%98%80y;Note=%00"),
    "f.gff3": V
    + b"# first\n##foo bar\n##\n#\n" + feature(b"c1", 5, 9, b"ID=a")
    + b"##gff-version 3\n#mid\n" + feature(b"c1", 1, 3, b"ID=b")
    + b"##FASTA\n>seq\nACGT\n# after fasta\ngarbage\n",
    "f2_fail.gff3": V + b"##sequence-region c1 1 10\n" + feature(b"c1", 5, 20, b"ID=a"),
    "g1_fail.gff3": V + b"##sequence-region c1 1 10\n##sequence-region c1 1 20\n" + feature(b"c1", 2, 5, b"ID=a"),
    "g2.gff3": V + feature(b"c1", 5, 20, b"ID=a") + b"##sequence-region c1 1 10\n",
    "g4.gff3": V + b"##sequence-region c1 1 10\n"
    + feature(b"c1", 1, 10, b"ID=r;Is_circular=true", kind=b"region") + feature(b"c1", 8, 20, b"ID=a"),
    "g5_fail.gff3": V + feature(b"c1", 1, 5, b"ID=a") + b"##sequence-region c1 1 99999999999\n",
    "g6_fail.gff3": V + b"##sequence-region my contig 1 10\n" + feature(b"c1", 1, 5, b"ID=a"),
    "g7.gff3": V + b"##sequence-region c1 1 10 \n##sequence-region  c2 01 010\n" + feature(b"c2", 2, 5, b"ID=a"),
    "h.gff3": V
    + feature(b"c1", 7, 30, b"ID=g7")
    + feature(b"c1", 3, 12, b"ID=g3")
    + feature(b"c1", 3, 8, b"ID=m3;Parent=g3", kind=b"mRNA")
    + feature(b"c1", 9, 11, b"ID=e9;Parent=m3", kind=b"exon")
    + feature(b"c1", 1, 2, b"ID=g1")
    + feature(b"c1", 5, 6, b"Parent=g7", kind=b"exon")
    + feature(b"c1", 3, 4, b".", kind=b"exon")
    + feature(b"c1", 2, 40, b"ID=g2;Parent=g1"),
    "ws.gff3": V + feature(b"c1", 1, 5, b"ID=%20a") + feature(b"c1", 2, 5, b"ID=b+"),
    "spill_keys.gff3": V + feature(b"c1", 1, 5, b"a%3Db=1") + feature(b"c1", 2, 5, b"a%25=1") + feature(b"c1", 3, 5, b"a%2Cb=1"),
    "dd.gff3": V
    + feature(b"c2", 4, 9, b"ID=a") + feature(b"zz", 5, 9, b"ID=b") + feature(b"c1", 2, 9, b"ID=c")
    + feature(b"BB", 1, 9, b"ID=d") + feature(b"yy", 3, 9, b"ID=e") + feature(b"c1", 1, 9, b"ID=f"),
    "u.gff3": (V + b"#caf\xc3\xa9 \n#bad \xff byte\n" + feature(b"c1", 1, 5, b"ID=a;Note=\xff;Alias=caf\xc3\xa9")).replace(b"\n", b"\r\n"),
    "cr.gff3": (V + feature(b"c1", 2, 5, b"ID=a") + feature(b"c1", 1, 5, b"ID=b")).replace(b"\n", b"\r").rstrip(b"\r"),
    "v1.gff3": b"##gff-version 3.\n" + feature(b"c1", 1, 5, b"ID=a"),
    "v2.gff3": b"##gff-version  3.1.2\n" + feature(b"c1", 1, 5, b"ID=a"),
    "v3_fail.gff3": b"##gff-version 3 \n" + feature(b"c1", 1, 5, b"ID=a"),
    "v4_fail.gff3": b"\n" + V + feature(b"c1", 1, 5, b"ID=a"),
    "v5.gff3": V + b"###\n##FASTA\n" + feature(b"c1", 1, 5, b"ID=a"),
    "empty_fail.gff3": b"",
    "ho_fail.gff3": V,
    "hc_fail.gff3": V + b"# a\n# b\n",
    "fa_fail.gff3": V + b"##FASTA\n>s\nACGT\n",
    "sc2.gff3": V
    + feature(b"c1", 1, 5, b"ID=a", score=b"100000000000", phase=b"3")
    + feature(b"c1", 2, 5, b"ID=b", score=b"1e-5")
    + feature(b"c1", 3, 5, b"ID=c", score=b"0x1p3")
    + feature(b"c1", 4, 5, b"ID=d", score=b"-0.0")
    + feature(b"c1", 5, 5, b"ID=e", score=b"Infinity")
    + feature(b"c1", 6, 7, b"ID=f", score=b"1.5d"),
}

DD_DICT = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n"


def gff_files(out, names=None):
    out = Path(out)
    written = {}
    for name, text in GFF.items():
        if names is None or name in names:
            written[name] = out / name
            written[name].write_bytes(text)
    (out / "dd.dict").write_text(DD_DICT)
    written["dd.dict"] = out / "dd.dict"
    return written


def gff_families(count, seed=SEED):
    """`count` features on three contigs in gene, mRNA, exon and CDS families:
    co-features (one ID on two lines), exons with two parents, a child before
    its parent, comments and three regions, a FASTA tail; lines shuffled."""
    rng = random.Random(seed)
    lines = []
    n = 0
    while len(lines) < count:
        contig = rng.choice([b"chr1", b"chr2", b"chrX"])
        start = rng.randrange(1, 900_000)
        gene = f"g{n}".encode()
        lines.append(feature(contig, start, start + 5000, b"ID=" + gene))
        for m in range(rng.randrange(1, 3)):
            mrna = gene + f".m{m}".encode()
            lines.append(feature(contig, start, start + 4000, b"ID=" + mrna + b";Parent=" + gene, kind=b"mRNA"))
            for e in range(rng.randrange(1, 4)):
                es = start + 1000 * e
                parents = mrna if rng.random() < 0.8 else mrna + b"," + gene + b".m0"
                lines.append(feature(contig, es, es + 300, b"ID=" + mrna + f".e{e}".encode() + b";Parent=" + parents, kind=b"exon"))
                cds = b"ID=" + mrna + b".cds;Parent=" + mrna
                lines.append(feature(contig, es + 10, es + 290, cds, kind=b"CDS", phase=b"0"))
        n += 1
    lines = lines[:count]
    rng.shuffle(lines)
    head = V + b"##sequence-region chr1 1 1000000\n##sequence-region chr2 1 1000000\n##sequence-region chrX 1 1000000\n# generated\n"
    return head + b"".join(lines) + b"##FASTA\n>chr1\nACGT\n"
