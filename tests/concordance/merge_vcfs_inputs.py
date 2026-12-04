"""The inputs of test_merge_vcfs.py (wave W18, MergeVcfs).

build(out) writes into `out` and returns {name: path}. The calls3 shards of vcf_shards.py
(c1, c2, c3 and their .gz, 113, 51 and 0 records, samples S1 S2 S3) plus hand-written files
on the contigs c1 (5000), c2 (3000) and c3 (1000):

  tie_1.vcf ... tie_5.vcf      records at c1:10, c1:20 and c2:5 in every file, another ALT and
                                ID each (the heap decides the order of equal places)
  odd.vcf, even.vcf            interleaved positions on c1 and c2
  empty.vcf                    a header and no record
  hdr_<case>_a.vcf, _b.vcf     two headers that disagree on one line (see CASES below)
  src_one.vcf, src_two.vcf     three ##source lines in one, two in the other
  s_unsorted.vcf               samples S3 S1 S2; s_sorted.vcf samples S1 S2 S3
  s_other.vcf, s_subset.vcf    samples S1 S4; S1 S2
  s_none.vcf                   no sample column
  nc_a.vcf, nc_b.vcf           no ##contig lines
  sub_c1.vcf                   ##contig for c1 only; extra_c4.vcf adds c4; order_c2c1.vcf
                                lists c2, c1, c3
  v40.vcf ... v43.vcf          header versions 4.0, 4.1, 4.2, 4.3
  gl.vcf                       a FORMAT GL line and no PL
  ooo.vcf                      records out of order on c1
  unk.vcf                      one record on contig cX
  ref.dict, rev.dict, as.dict  dictionaries: c1 c2 c3; c3 c2 c1; c1 c2 c3 with AS:hg19
  empty.dict, ref.sam          a dictionary with no @SQ line; the c1 c2 c3 @SQ lines as SAM
  inputs.list, nested.list     paths (absolute), a list that names a list
"""
from pathlib import Path

from vcf_shards import build_shards

CONTIGS = [("c1", 5000), ("c2", 3000), ("c3", 1000)]
KEYS = [
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
]


def vcf(contigs=CONTIGS, extra=(), samples=("S1",), records=(), version="4.2", keys=KEYS,
        contig_text=None):
    lines = [f"##fileformat=VCFv{version}"]
    if contig_text is not None:
        lines += contig_text
    else:
        lines += [f"##contig=<ID={c},length={n}>" for c, n in contigs]
    lines += list(keys) + list(extra)
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        columns += ["FORMAT", *samples]
    return "\n".join(lines + ["\t".join(columns)] + list(records)) + "\n"


def rec(contig, pos, ref="A", alt="C", ident=".", info="DP=3", gts=("0/1",)):
    fields = [contig, str(pos), ident, ref, alt, "30", "PASS", info]
    if gts:
        fields += ["GT", *gts]
    return "\t".join(fields)


# (case name) -> (extra header lines of a, extra header lines of b)
def info(id_, number, type_, description="d"):
    return f'##INFO=<ID={id_},Number={number},Type={type_},Description="{description}">'


def fmt(id_, number, type_, description="d"):
    return f'##FORMAT=<ID={id_},Number={number},Type={type_},Description="{description}">'


CASES = {
    "num": ([info("XX", 1, "Integer")], [info("XX", 2, "Integer")]),
    "numA": ([info("XX", "A", "Integer")], [info("XX", 1, "Integer")]),
    "int_float": ([info("XX", 1, "Integer")], [info("XX", 1, "Float")]),
    "float_int": ([info("XX", 1, "Float")], [info("XX", 1, "Integer")]),
    "int_str": ([info("XX", 1, "Integer")], [info("XX", 1, "String")]),
    "fnum": ([fmt("XF", 1, "Integer")], [fmt("XF", "G", "Integer")]),
    "fint_float": ([fmt("XF", 1, "Integer")], [fmt("XF", 1, "Float")]),
    "ffloat_int": ([fmt("XF", 1, "Float")], [fmt("XF", 1, "Integer")]),
    "fint_str": ([fmt("XF", 1, "Integer")], [fmt("XF", 1, "String")]),
    "desc": ([info("XX", 1, "Integer", "first")], [info("XX", 1, "Integer", "second")]),
    "filter": (['##FILTER=<ID=q10,Description="first">'], ['##FILTER=<ID=q10,Description="second">']),
    "only_b": ([], [info("YY", 1, "Integer"), '##FILTER=<ID=lo,Description="low">',
                    "##ALT=<ID=DEL,Description=\"deleted\">"]),
    "source": (["##source=first"], ["##source=second", "##reference=file:///b.fa"]),
    "plain_a": (["##reference=file:///a.fa", "##commandline=a"], ["##commandline=b"]),
    "dup_info": ([info("XX", 1, "Integer"), info("XX", 2, "Integer")], []),
    "source_ver": (['##INFO=<ID=XX,Number=1,Type=Integer,Description="d",Source="s1",Version="1">'],
                   ['##INFO=<ID=XX,Number=1,Type=Integer,Description="d",Source="s2",Version="2">']),
}


def build(out):
    out = Path(out)
    files = dict(build_shards(out))
    files = {name: path for name, path in files.items() if not name.endswith(".tbi")}

    def write(name, text):
        (out / name).write_text(text)
        files[name] = out / name

    for i in range(1, 6):
        write(f"tie_{i}.vcf", vcf(samples=(), records=[
            rec("c1", 10, alt="CGT"[i % 3], ident=f"t{i}a", gts=()),
            rec("c1", 20, ref="G", alt="AT"[i % 2], ident=f"t{i}b", gts=()),
            rec("c2", 5, ref="T", alt="ACG"[i % 3], ident=f"t{i}c", gts=())]))
    write("odd.vcf", vcf(records=[rec("c1", p, ident=f"o{p}") for p in (1, 3, 5, 7)]
                         + [rec("c2", p, ident=f"o2{p}") for p in (1, 3)]))
    write("even.vcf", vcf(records=[rec("c1", p, ident=f"e{p}") for p in (2, 4, 6)]
                          + [rec("c2", p, ident=f"e2{p}") for p in (2, 4)]))
    write("empty.vcf", vcf())
    for name, (a, b) in CASES.items():
        write(f"hdr_{name}_a.vcf", vcf(extra=a, records=[rec("c1", 10), rec("c2", 10)]))
        write(f"hdr_{name}_b.vcf", vcf(extra=b, records=[rec("c1", 11), rec("c2", 11)]))
    write("src_one.vcf", vcf(extra=["##source=z", "##source=a", "##source=m"],
                             records=[rec("c1", 10)]))
    write("src_two.vcf", vcf(extra=["##source=b", "##source=q"], records=[rec("c1", 11)]))

    def samples(name, names, order=None):
        gts = {"S1": "0/1", "S2": "1/1", "S3": "0/0", "S4": "1/2"}
        cols = order or names
        write(name, vcf(samples=cols, records=[rec("c1", 10 + len(name), gts=[gts[s] for s in cols]),
                                               rec("c2", 7, gts=[gts[s] for s in cols])]))
    samples("s_unsorted.vcf", ["S3", "S1", "S2"])
    samples("s_sorted.vcf", ["S1", "S2", "S3"])
    samples("s_other.vcf", ["S1", "S4"])
    samples("s_subset.vcf", ["S1", "S2"])
    write("s_none.vcf", vcf(samples=(), records=[rec("c1", 31, gts=()), rec("c2", 9, gts=())]))
    write("nc_a.vcf", vcf(contig_text=[], records=[rec("c1", 5), rec("c2", 5)]))
    write("nc_b.vcf", vcf(contig_text=[], records=[rec("c1", 6), rec("c3", 6)]))
    write("sub_c1.vcf", vcf(contigs=CONTIGS[:1], records=[rec("c1", 8)]))
    write("extra_c4.vcf", vcf(contigs=CONTIGS + [("c4", 100)], records=[rec("c1", 9)]))
    write("order_c2c1.vcf", vcf(contigs=[CONTIGS[1], CONTIGS[0], CONTIGS[2]],
                                records=[rec("c2", 9), rec("c1", 9)]))
    write("len_c1.vcf", vcf(contigs=[("c1", 4999), *CONTIGS[1:]], records=[rec("c1", 12)]))
    for v in ("4.0", "4.1", "4.2", "4.3"):
        write(f"v{v.replace('.', '')}.vcf", vcf(version=v, records=[rec("c1", 40 + int(v[2]))]))
    write("gl.vcf", vcf(keys=[KEYS[0], KEYS[1], fmt("GL", "G", "Float", "likelihoods")],
                        records=[rec("c1", 50)]))
    write("ooo.vcf", vcf(records=[rec("c1", 20), rec("c1", 10), rec("c1", 30)]))
    write("ooo_two.vcf", vcf(records=[rec("c1", 15), rec("c1", 25), rec("c1", 35)]))
    write("unk.vcf", vcf(records=[rec("cX", 10)]))
    write("single_unk.vcf", vcf(records=[rec("cX", 10)]))
    sq = "".join(f"@SQ\tSN:{c}\tLN:{n}\n" for c, n in CONTIGS)
    write("ref.dict", "@HD\tVN:1.6\n" + sq)
    write("rev.dict", "@HD\tVN:1.6\n" + "".join(f"@SQ\tSN:{c}\tLN:{n}\n" for c, n in reversed(CONTIGS)))
    write("as.dict", "@HD\tVN:1.6\n" + "".join(f"@SQ\tSN:{c}\tLN:{n}\tAS:hg19\n" for c, n in CONTIGS))
    write("empty.dict", "@HD\tVN:1.6\n")
    write("ref.sam", "@HD\tVN:1.6\tSO:coordinate\n" + sq)
    write("inputs.list", f"{out / 'c1.vcf'}\n\n  {out / 'c2.vcf'}  \n")
    write("nested.list", f"{out / 'inputs.list'}\n{out / 'c3.vcf'}\n")
    write("empty.list", "\n\n")
    return files
