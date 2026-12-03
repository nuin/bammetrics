"""The FilterVcf inputs of wave W17 beside variant_vcfs.py (test_filter_vcf.py).

build(out) writes into `out` and returns the directory:

  filter_edges.vcf(.gz)   tests/data/vcf_tools/filter_edges.vcf (make_vcf_tools_fixtures.py):
                          samples B and A, FS, QD, a flag, every genotype shape
  ft_line.vcf             filter_edges.vcf with ##FORMAT FT Number=1 (repaired at read)
  mine_ab.vcf             filter_edges.vcf with its own AlleleBalance line ("mine")
  so.vcf(.gz)             sites only (no samples)
  nc.vcf(.gz)             filter_edges.vcf without ##contig lines (a .vcf output fails)
  badc.vcf(.gz)           a contig named "c 2" (a .vcf output fails the name check)
  v43.vcf                 ##fileformat=VCFv4.3 (both fail at the header)
  ps.vcf                  a FORMAT key PS the header lacks (STRICT fails, SILENT writes it)
  fs_dot.vcf, fs_list.vcf, fs_empty.vcf, qd_abc.vcf, short_ad.vcf
                          one bad record each: the run fails in both tools
  c2_first.vcf            a c2 record before the c1 records: with no dictionary the .tbi
                          lists c2 then c1, in both tools
  unsorted.vcf            c1:50 after c1:320: a .vcf.gz with its .tbi fails in both
"""
import sys
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
EDGES = ROOT / "tests" / "data" / "vcf_tools" / "filter_edges.vcf"

BAD_RECORDS = {
    "fs_dot.vcf": "c1\t400\t.\tA\tC\t50\tPASS\tFS=.\tGT:GQ:DP\t0/1:30:20\t0/0:30:20",
    "fs_list.vcf": "c1\t400\t.\tA\tC\t50\tPASS\tFS=1,2\tGT:GQ:DP\t0/1:30:20\t0/0:30:20",
    "fs_empty.vcf": "c1\t400\t.\tA\tC\t50\tPASS\tFS=\tGT:GQ:DP\t0/1:30:20\t0/0:30:20",
    "qd_abc.vcf": "c1\t400\t.\tA\tC\t50\tPASS\tQD=abc\tGT:GQ:DP\t0/1:30:20\t0/0:30:20",
    "short_ad.vcf": "c1\t400\t.\tA\tC\t50\tPASS\t.\tGT:AD:GQ:DP\t0/1:5:30:20\t0/0:5:30:20",
}


def compress(path):
    gz = str(path) + ".gz"
    pysam.tabix_compress(str(path), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)


def build(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    edges = EDGES.read_text()
    lines = edges.splitlines(keepends=True)
    header = [l for l in lines if l.startswith("#")]
    records = [l for l in lines if not l.startswith("#")]

    def write(name, text, gz=False):
        (out / name).write_text(text)
        if gz:
            compress(out / name)

    write("filter_edges.vcf", edges, gz=True)
    ft = '##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">\n'
    write("ft_line.vcf", "".join(header[:-1]) + ft + header[-1] + "".join(records))
    mine = '##FILTER=<ID=AlleleBalance,Description="mine">\n'
    write("mine_ab.vcf", "".join(header[:-1]) + mine + header[-1] + "".join(records))
    sites = "".join(header[:-1]) + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(
        "\t".join(r.split("\t")[:8]) + "\n" for r in records)
    write("so.vcf", sites, gz=True)
    write("nc.vcf", "".join(l for l in lines if not l.startswith("##contig")), gz=True)
    write("badc.vcf", edges.replace("##contig=<ID=c2,", "##contig=<ID=c 2,"), gz=True)
    write("v43.vcf", edges.replace("VCFv4.2", "VCFv4.3", 1))
    write("ps.vcf", edges.replace(
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n', ""))
    for name, record in BAD_RECORDS.items():
        write(name, edges + record + "\n")
    c2 = "c2\t50\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:20\t0/0:30:20\n"
    write("c2_first.vcf", "".join(header) + c2 + "".join(records))
    back = "c1\t50\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:20\t0/0:30:20\n"
    write("unsorted.vcf", "".join(header) + "".join(records) + back)
    return out


if __name__ == "__main__":
    print(build(sys.argv[1]))
