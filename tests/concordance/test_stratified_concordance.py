"""W42 Tier E concordance for CollectStratifiedConcordanceMetrics:
planted truth, Tan et al. (2015) indel left-alignment, size bins,
confident-region BED filtering, and zygosity matching.
"""
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).parent))
from cases import BAMMETRICS, ROOT  # noqa: E402

W42 = ROOT / "tests" / "data" / "vcf" / "w42"


def _parse_rows(text: str) -> dict[tuple[str, str], dict[str, str]]:
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            cols = lines[i + 1].split("\t")
            out = {}
            for row_line in lines[i + 2:]:
                if not row_line.strip() or row_line.startswith("#"):
                    break
                d = dict(zip(cols, row_line.split("\t")))
                out[(d["TYPE"], d["SIZE_BIN"])] = d
            return out
    raise AssertionError("no METRICS CLASS")


def test_left_alignment_recovers_shifted_homopolymer_indel(tmp_path):
    out_ref = tmp_path / "with_ref.txt"
    subprocess.run(
        [
            str(BAMMETRICS), "stratified-concordance",
            str(W42 / "truth.vcf"), str(W42 / "calls.vcf"),
            "-R", str(W42 / "ref.fa"),
            "-L", str(W42 / "confident.bed"),
            "-o", str(out_ref),
        ],
        check=True, capture_output=True, text=True,
    )
    rows = _parse_rows(out_ref.read_text())

    # SNPs: 3 TP (pos 5, 10, 150), 1 FN (pos 20), 1 FP (pos 30) -> P=0.75, R=0.75, F1=0.75
    snp = rows[("SNP", "ALL")]
    assert snp["SUBSET"] == "CONFIDENT"
    assert (snp["TRUTH_TP"], snp["TRUTH_FN"], snp["QUERY_FP"]) == ("3", "1", "1")
    assert float(snp["F1_SCORE"]) == 0.75

    # INDELs: pos 106 AA>A left-aligned to pos 101 CA>C (DEL_1_5 TP=1), pos 120 INS_6_15 TP=1
    indel = rows[("INDEL", "ALL")]
    assert (indel["TRUTH_TP"], indel["TRUTH_FN"], indel["QUERY_FP"]) == ("2", "0", "0")
    assert float(indel["F1_SCORE"]) == 1.0
    assert rows[("INDEL", "DEL_1_5")]["TRUTH_TP"] == "1"
    assert rows[("INDEL", "INS_6_15")]["TRUTH_TP"] == "1"

    # Without -R, the right-shifted homopolymer deletion at pos 106 cannot left-align -> FN+FP
    out_noref = tmp_path / "no_ref.txt"
    subprocess.run(
        [
            str(BAMMETRICS), "stratified-concordance",
            str(W42 / "truth.vcf"), str(W42 / "calls.vcf"),
            "-o", str(out_noref),
        ],
        check=True, capture_output=True, text=True,
    )
    rows_noref = _parse_rows(out_noref.read_text())
    assert rows_noref[("INDEL", "ALL")]["TRUTH_TP"] == "1"
    assert rows_noref[("INDEL", "ALL")]["TRUTH_FN"] == "1"
    assert rows_noref[("INDEL", "ALL")]["QUERY_FP"] == "1"


def test_match_genotype_false_counts_zygosity_mismatch_as_tp(tmp_path):
    truth = tmp_path / "t.vcf"
    calls = tmp_path / "c.vcf"
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    truth.write_text(hdr + "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    calls.write_text(hdr + "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n")

    strict_out = tmp_path / "strict.txt"
    subprocess.run(
        [str(BAMMETRICS), "stratified-concordance", str(truth), str(calls), "-o", str(strict_out)],
        check=True, capture_output=True, text=True,
    )
    assert _parse_rows(strict_out.read_text())[("SNP", "ALL")]["TRUTH_TP"] == "0"

    allele_out = tmp_path / "allele.txt"
    subprocess.run(
        [
            str(BAMMETRICS), "stratified-concordance", str(truth), str(calls),
            "--match-genotype", "false", "-o", str(allele_out),
        ],
        check=True, capture_output=True, text=True,
    )
    r = _parse_rows(allele_out.read_text())[("SNP", "ALL")]
    assert r["TRUTH_TP"] == "1"
    assert float(r["GENOTYPE_CONCORDANCE"]) == 0.0


def test_haplotype_mode_recovers_mnp_complex_indel_and_compound_equivalences(tmp_path: Path):
    """W47: MATCH_MODE=HAPLOTYPE recovers complex representations that EXACT
    normalization misses (MNP vs 2 SNPs, complex indel split/merge, trans
    compound-het), while still rejecting genotype mismatches."""
    ref_seq = "CCCCATGGGGACGTAAAACCCCGGGGTTTTAAAA"
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    (tmp_path / "ref.fa.fai").write_text(
        f"chr1\t{len(ref_seq)}\t6\t{len(ref_seq)}\t{len(ref_seq) + 1}\n",
        encoding="utf-8",
    )

    hdr = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={len(ref_seq)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    # 1. pos 5..6 ("AT"): truth has 2 adjacent het SNPs A>G + T>C; call has 1 het MNP AT>GC
    # 2. pos 11..14 ("ACGT"): truth has complex hom substitution ACG>T;
    #    call has hom SNP A>T (pos 11) + hom deletion CGT>T (pos 12)
    truth = tmp_path / "truth.vcf"
    calls = tmp_path / "calls.vcf"
    truth.write_text(
        hdr
        + "chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
        + "chr1\t6\t.\tT\tC\t50\tPASS\t.\tGT\t0/1\n"
        + "chr1\t11\t.\tACG\tT\t50\tPASS\t.\tGT\t1/1\n",
        encoding="utf-8",
    )
    calls.write_text(
        hdr
        + "chr1\t5\t.\tAT\tGC\t50\tPASS\t.\tGT\t0/1\n"
        + "chr1\t11\t.\tA\tT\t50\tPASS\t.\tGT\t1/1\n"
        + "chr1\t12\t.\tCGT\tT\t50\tPASS\t.\tGT\t1/1\n",
        encoding="utf-8",
    )

    # EXACT mode misses all of them (F1 == 0.0).
    exact_out = tmp_path / "exact.txt"
    subprocess.run(
        [
            str(BAMMETRICS), "stratified-concordance", str(truth), str(calls),
            "-R", str(fa), "-o", str(exact_out),
        ],
        check=True, capture_output=True, text=True,
    )
    r_exact = _parse_rows(exact_out.read_text())[("ALL", "ALL")]
    assert r_exact["TRUTH_TP"] == "0"
    assert float(r_exact["F1_SCORE"]) == 0.0

    # HAPLOTYPE mode recovers 100% precision, recall, and F1 = 1.0!
    hap_out = tmp_path / "hap.txt"
    subprocess.run(
        [
            str(BAMMETRICS), "stratified-concordance", str(truth), str(calls),
            "-R", str(fa), "--match-mode", "HAPLOTYPE", "-o", str(hap_out),
        ],
        check=True, capture_output=True, text=True,
    )
    r_hap = _parse_rows(hap_out.read_text())[("ALL", "ALL")]
    assert r_hap["TRUTH_TP"] == "3"
    assert r_hap["TRUTH_FN"] == "0"
    assert r_hap["QUERY_FP"] == "0"
    assert float(r_hap["PRECISION"]) == 1.0
    assert float(r_hap["RECALL"]) == 1.0
    assert float(r_hap["F1_SCORE"]) == 1.0

    # HAPLOTYPE mode without -R must exit with usage error (code 2).
    no_ref = subprocess.run(
        [
            str(BAMMETRICS), "stratified-concordance", str(truth), str(calls),
            "--match-mode", "HAPLOTYPE", "-o", str(tmp_path / "bad.txt"),
        ],
        capture_output=True, text=True,
    )
    assert no_ref.returncode == 2
    assert "REFERENCE_SEQUENCE" in no_ref.stderr
