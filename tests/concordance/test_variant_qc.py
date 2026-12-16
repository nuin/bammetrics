"""W42 Tier E concordance for CollectVariantQcMetrics against `bcftools stats` 1.25."""
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from cases import BAMMETRICS  # noqa: E402


def _parse_metrics(text: str):
    lines = text.splitlines()
    rows = []
    hist = {}
    i = 0
    while i < len(lines):
        if lines[i].startswith("## METRICS CLASS"):
            cols = lines[i + 1].split("\t")
            i += 2
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                rows.append(dict(zip(cols, lines[i].split("\t"))))
                i += 1
        elif lines[i].startswith("## HISTOGRAM"):
            i += 2
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                k, v = lines[i].split("\t")[:2]
                hist[int(k)] = int(float(v))
                i += 1
        else:
            i += 1
    return rows, hist


def test_variant_qc_exact_against_bcftools_stats(tmp_path):
    bcftools = shutil.which("bcftools")
    if not bcftools:
        pytest.skip("bcftools not installed")

    vcf = tmp_path / "cohort.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=10000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:20:40\t1/1:30:50\n"
        "chr1\t20\t.\tC\tA\t50\tPASS\t.\tGT:DP:GQ\t0/0:25:60\t0/1:15:30\n"
        "chr1\t30\t.\tAC\tGT\t50\tPASS\t.\tGT:DP:GQ\t0/1:20:40\t./.:10:0\n"
        "chr1\t40\t.\tA\tAT\t50\tPASS\t.\tGT:DP:GQ\t1/1:20:40\t0/0:20:40\n"
        "chr1\t50\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:20:40\t0/1:20:40\n"
        "chr1\t60\t.\tA\tG,T\t50\tPASS\t.\tGT:DP:GQ\t1/2:20:40\t0/1:20:40\n"
        "chr1\t70\t.\tA\tG,AT\t50\tPASS\t.\tGT:DP:GQ\t0/2:20:40\t0/0:20:40\n"
        "chr1\t80\t.\tA\t.\t50\tPASS\t.\tGT:DP:GQ\t0/0:20:40\t0/0:20:40\n"
    )

    bcf_out = subprocess.check_output([bcftools, "stats", "-s", "-", str(vcf)], text=True)
    sn = {}
    tstv = None
    idd = {}
    psc = {}
    for line in bcf_out.splitlines():
        parts = line.split("\t")
        if parts[0] == "SN":
            sn[parts[2].rstrip(":")] = int(parts[3])
        elif parts[0] == "TSTV":
            tstv = (int(parts[2]), int(parts[3]))
        elif parts[0] == "IDD":
            idd[int(parts[2])] = int(parts[3])
        elif parts[0] == "PSC":
            psc[parts[2]] = {
                "nRefHom": int(parts[3]),
                "nNonRefHom": int(parts[4]),
                "nHets": int(parts[5]),
                "nTransitions": int(parts[6]),
                "nTransversions": int(parts[7]),
                "nIndels": int(parts[8]),
                "avgDepth": float(parts[9]),
                "nMissing": int(parts[13]),
            }

    bm_out = tmp_path / "bm.variant_qc"
    subprocess.run(
        [str(BAMMETRICS), "variant-qc", str(vcf), "-o", str(bm_out)],
        check=True, capture_output=True, text=True,
    )
    rows, hist = _parse_metrics(bm_out.read_text())
    by_sample = {r["SAMPLE"]: r for r in rows}

    site = by_sample["ALL_SITES"]
    assert int(site["TOTAL_RECORDS"]) == sn["number of records"]
    assert int(site["NO_ALTS"]) == sn["number of no-ALTs"]
    assert int(site["SNPS"]) == sn["number of SNPs"]
    assert int(site["MNPS"]) == sn["number of MNPs"]
    assert int(site["INDELS"]) == sn["number of indels"]
    assert int(site["OTHERS"]) == sn["number of others"]
    assert int(site["MULTIALLELIC_SITES"]) == sn["number of multiallelic sites"]
    assert int(site["MULTIALLELIC_SNP_SITES"]) == sn["number of multiallelic SNP sites"]
    assert (int(site["TRANSITIONS"]), int(site["TRANSVERSIONS"])) == tstv
    assert hist == idd

    for sm, expected in psc.items():
        got = by_sample[sm]
        assert int(got["N_REF_HOM"]) == expected["nRefHom"], sm
        assert int(got["N_NON_REF_HOM"]) == expected["nNonRefHom"], sm
        assert int(got["N_HETS"]) == expected["nHets"], sm
        assert int(got["TRANSITIONS"]) == expected["nTransitions"], sm
        assert int(got["TRANSVERSIONS"]) == expected["nTransversions"], sm
        assert int(got["INDELS"]) == expected["nIndels"], sm
        assert int(got["N_MISSING"]) == expected["nMissing"], sm
        assert abs(float(got["MEAN_DP"]) - expected["avgDepth"]) <= 0.1, sm
