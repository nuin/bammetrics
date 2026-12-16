"""Write tests/data/zcall: the fixtures of the MergePedIntoVcf golden cases (wave W18).

  sample.vcf, sample.vcf.gz  one sample, six markers on c1 and c2 as an arrays VCF holds
                             them: `*` on the reference ALLELE_A, a multiallelic site, a
                             site with no alternate, a no-call, GTA on one record, a
                             marker whose ID is `.`; AC, AF and AN declared, no zcall
                             line and no GTA or GTZ header line
  z.ped, z.map               the zCall alleles of the six markers (one PED line)
  z.thresholds               the thresholds of three of them (NA in both for one)
  bad.ped                    z.ped with a lower-case allele (Illegal allele)
  two_samples.vcf            two sample columns (the single-sample check)

Run from the repository root: python3 tests/data/make_zcall_fixtures.py
"""
import subprocess
from pathlib import Path

OUT = Path(__file__).resolve().parent / "zcall"

HEADER = """##fileformat=VCFv4.2
##contig=<ID=c1,length=5000>
##contig=<ID=c2,length=3000>
##FILTER=<ID=DUPE,Description="Duplicate assays at position">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=IGC,Number=1,Type=Float,Description="Illumina GenCall Confidence Score">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">
##INFO=<ID=ALLELE_A,Number=1,Type=String,Description="A allele">
##INFO=<ID=ALLELE_B,Number=1,Type=String,Description="B allele">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}
"""

RECORDS = [
    "c1\t100\trs1\tC\tA\t.\tPASS\tALLELE_A=C*;ALLELE_B=A\tGT:IGC\t0/1:0.9",
    "c1\t200\trs2\tG\tT\t.\tDUPE\tALLELE_A=G*;ALLELE_B=T\tGT:IGC\t1/1:0.8",
    "c1\t300\trs3\tA\tC,G\t.\t.\tALLELE_A=A*;ALLELE_B=G\tGT:IGC:GTA\t1/2:0.7:1/2",
    "c1\t400\trs4\tT\t.\t.\t.\tALLELE_A=T*;ALLELE_B=T*\tGT:IGC\t0/0:0.6",
    "c2\t50\trs5\tAC\tA\t.\tPASS\tALLELE_A=AC*;ALLELE_B=A\tGT:IGC\t./.:0.1",
    "c2\t60\t.\tG\tT\t.\tPASS\tALLELE_A=G*;ALLELE_B=T\tGT:IGC\t0|1:0.5",
]
MARKERS = ["rs1", "rs2", "rs3", "rs4", "rs5", "."]
ALLELES = "A B  B B  A B  A A  0 B  A A".split("  ")


def main():
    OUT.mkdir(exist_ok=True)
    body = "".join(r + "\n" for r in RECORDS)
    (OUT / "sample.vcf").write_text(HEADER.format(samples="S") + body)
    two = HEADER.format(samples="S\tT") + "".join(r + "\t0/1:0.5\n" for r in RECORDS)
    (OUT / "two_samples.vcf").write_text(two)
    gz = OUT / "sample.vcf.gz"
    with open(gz, "wb") as compressed:
        subprocess.run(["bgzip", "-c", str(OUT / "sample.vcf")], stdout=compressed, check=True)
    ped = "F1 S 0 0 0 0 " + " ".join(" ".join(pair.split()) for pair in ALLELES) + "\n"
    (OUT / "z.ped").write_text(ped)
    (OUT / "bad.ped").write_text(ped.replace("0 B", "0 b", 1))
    (OUT / "z.map").write_text("".join(
        f"{'1' if i < 4 else '2'} {name} 0 {100 * (i + 1)}\n" for i, name in enumerate(MARKERS)))
    (OUT / "z.thresholds").write_text("rs1\t0.5\t0.25\nrs3\tNA\tNA\n.\t0.1\t0.2\n")


if __name__ == "__main__":
    main()
