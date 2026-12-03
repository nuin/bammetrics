"""Write tests/data/vcf_tools: the VCF fixtures of the golden cases of SplitVcfs,
MakeSitesOnlyVcf and MakeVcfSampleNameMap (wave W16).

  types.vcf   one record of each VariantContext type (SNP, MNP, INDEL, MIXED, SYMBOLIC,
              NO_VARIATION, `*` alleles, lower-case bases), samples S2 and S1
              (tests/concordance/vcf_tool_cases.py TYPES)
  u.vcf       tests/data/vcf_writer/truth.vcf with its one sample named U
  fix_header.vcf  records with keys their header lacks (a FILTER, INFO keys, a bare
              flag, an empty entry, a FORMAT key), samples S2 and S1, for the golden
              cases of FixVcfHeader (wave W17)

With --idx it also writes tests/data/vcf_tools/idx (wave W17, docs/07 D238): each VCF
below as Picard VcfFormatConverter CREATE_INDEX=true writes it, with Picard's tribble
.idx beside it (the unit tests of crates/core/src/vcf_writer/tribble mask its URI,
size and time). Picard runs through the queue (tests/concordance/run_picard.py).

  calls.vcf   tests/data/vcf_writer/calls.vcf (calls3: c1, c2, interval tree)
  empty.vcf   the header of calls.vcf and no record (interval tree, no contig)
  sparse.vcf  a record every 97 bases on c1 and every 400 on c2, one deletion of
              2500 bases (linear index, bins merged on c1)
  dense.vcf   400 records at c1:1 to c1:400 (interval tree of 6 intervals)
  ooo.vcf     records out of order and c1 again after c2 (linear, c1 replaced)

Run from the repository root: python3 tests/data/make_vcf_tools_fixtures.py [--idx]
"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "vcf_tools"

TYPES_START = '"""##fileformat=VCFv4.2'


def types_text():
    """TYPES of vcf_tool_cases.py, read as text so no concordance import runs."""
    source = (HERE.parent / "concordance" / "vcf_tool_cases.py").read_text()
    start = source.index(TYPES_START) + 3
    end = source.index('"""', start)
    return source[start:end].replace("\\t", "\t")


SITES_HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=c1,length=5000>\n"
                "##contig=<ID=c2,length=3000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")


def site(contig, pos, ref="A", alt="G"):
    return f"{contig}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n"


def idx_inputs():
    """{name: text} of the inputs Picard converts."""
    calls = (HERE / "vcf_writer" / "calls.vcf").read_text()
    header = "".join(line for line in calls.splitlines(keepends=True) if line.startswith("#"))
    sparse = [site("c1", pos) for pos in range(100, 5000, 97)]
    sparse.insert(5, site("c1", 600, "A" * 2500, "A"))
    sparse += [site("c2", pos) for pos in range(10, 3000, 400)]
    dense = [site("c1", pos) for pos in range(1, 401)]
    ooo = [site(c, p) for c, p in [("c1", 500), ("c1", 100), ("c2", 50), ("c1", 4000), ("c1", 20)]]
    return {
        "calls.vcf": calls,
        "empty.vcf": header,
        "sparse.vcf": SITES_HEADER + "".join(sparse),
        "dense.vcf": SITES_HEADER + "".join(dense),
        "ooo.vcf": SITES_HEADER + "".join(ooo),
    }


def write_idx_fixtures():
    sys.path.insert(0, str(HERE.parent / "concordance"))
    from run_picard import picard_env

    out = OUT / "idx"
    out.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in idx_inputs().items():
            source = Path(tmp) / name
            source.write_text(text)
            subprocess.run(["picard", "VcfFormatConverter", f"I={source}", f"O={out / name}",
                            "CREATE_INDEX=true", "REQUIRE_INDEX=false", "QUIET=true"],
                           env=picard_env(), check=True, capture_output=True)


FIX_HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=c1,length=5000>\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS1\n"
    "c1\t100\t.\tA\tC\t30\tf1;f2;f1\tDP=10;NEWK=3;FLG\tGT:GQ:PS:PQ\t0/1:20:7:.\t1/1:30\n"
    "c1\t200\t.\tA\tG\t.\tPASS\tA=0;;B=\tGT:GQ\t./.:.\t0/0:5\n"
)


def main():
    OUT.mkdir(exist_ok=True)
    if "--idx" in sys.argv[1:]:
        write_idx_fixtures()
    (OUT / "types.vcf").write_text(types_text())
    truth = (HERE / "vcf_writer" / "truth.vcf").read_text()
    (OUT / "u.vcf").write_text(truth.replace("\tFORMAT\tT\n", "\tFORMAT\tU\n", 1))
    (OUT / "fix_header.vcf").write_text(FIX_HEADER)
    for path in sorted(OUT.iterdir()):
        print(path.relative_to(HERE.parent.parent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
