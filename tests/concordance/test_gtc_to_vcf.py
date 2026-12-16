"""GtcToVcf against Picard 3.5.0: VCF records, INFO/FORMAT fields, polar-to-
Euclidean cluster statistics, filters (DUPE, TRIALLELIC, ZEROED_OUT_ASSAY),
optional headers (GENDER_GTC, FP_VCF, EXPECTED_GENDER, PIPELINE_VERSION,
ANALYSIS_VERSION_NUMBER), .vcf.gz + .tbi, error parity, and round-trip
GtcToVcf -> VcfToAdpc.
"""
import gzip
import subprocess
from pathlib import Path

from array_fixtures import write_bpm, write_egt, write_gtc
from cases import BAMMETRICS
from run_picard import picard_env

TOOL = "GtcToVcf"


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Xmx1g -Duser.language=en -Duser.country=US"
    return out


def make_grch37_ref(path: Path, assembly: str = "GRCh37") -> Path:
    seq1 = "A" * 500
    seq2 = "C" * 500
    path.write_text(f">1\n{seq1}\n>2\n{seq2}\n")
    subprocess.run(["samtools", "faidx", str(path)], check=True)
    as_tag = f"\tAS:{assembly}" if assembly else ""
    path.with_suffix(".dict").write_text(
        f"@HD\tVN:1.6\n@SQ\tSN:1\tLN:{len(seq1)}{as_tag}\n@SQ\tSN:2\tLN:{len(seq2)}{as_tag}\n"
    )
    return path


def normalize_vcf_header(lines: list[str]) -> tuple[list[str], list[str]]:
    """Return (header_lines_without_volatile, variant_lines).

    Excludes fileDate and picardVersion which differ by wall clock and tool version.
    """
    hdr = []
    body = []
    for line in lines:
        if line.startswith("##"):
            if line.startswith("##fileDate=") or line.startswith("##picardVersion="):
                continue
            hdr.append(line)
        else:
            body.append(line)
    return sorted(hdr), body


def read_vcf_lines(path: Path) -> list[str]:
    if path.name.endswith(".gz"):
        return gzip.decompress(path.read_bytes()).decode("latin1").splitlines()
    return path.read_bytes().decode("latin1").splitlines()


def build_chip_bundle(tmp_path: Path):
    """Build a 5-assay chip exercising:
    0: chr2:200 passing SNP (out of genomic order -> tests sorting!)
    1: chr1:50 passing SNP (AB call, ref=A, alleles A/G)
    2: chr1:100 DUPE SNP (BB call, with PROBE_B)
    3: chr1:150 TRIALLELIC SNP (ref=C, alleles A/G, AA call)
    4: chr1:250 ZEROED_OUT_ASSAY (totalScore=0.0, no-call)
    """
    loci = [
        {"name": "s_chr2", "chrom": "2", "map_info": 200, "norm_id": 2, "assay_type": 0},
        {"name": "s_ab", "chrom": "1", "map_info": 50, "norm_id": 2, "assay_type": 0},
        {"name": "s_dupe", "chrom": "1", "map_info": 100, "norm_id": 2, "assay_type": 0},
        {"name": "s_tri", "chrom": "1", "map_info": 150, "norm_id": 2, "assay_type": 0},
        {"name": "s_zero", "chrom": "1", "map_info": 250, "norm_id": 2, "assay_type": 0},
    ]
    bpm = write_bpm(tmp_path / "TestChip.bpm", loci, manifest_name="TestChip.bpm")
    egt = write_egt(
        tmp_path / "TestChip.egt",
        [
            {"name": "s_chr2", "total_score": 0.91},
            {"name": "s_ab", "total_score": 0.85},
            {"name": "s_dupe", "total_score": 0.72},
            {"name": "s_tri", "total_score": 0.88},
            {"name": "s_zero", "total_score": 0.0},
        ],
        manifest_name="TestChip.bpm",
    )
    ctrl_x = [100 + i * 10 for i in range(46)]
    ctrl_y = [200 + i * 10 for i in range(46)]
    gtc = write_gtc(
        tmp_path / "1234567890_R01C01.gtc",
        num_snps=5,
        snp_manifest="TestChip.bpm",
        raw_x=[1000, 2000, 3000, 4000, 500],
        raw_y=[3000, 2000, 1000, 1500, 500],
        genotypes=[1, 2, 3, 1, 0],
        base_calls=[b"AA", b"AG", b"GG", b"AA", b"--"],
        genotype_scores=[0.912, 0.856, 0.777, 0.834, 0.0],
        b_allele_freqs=[0.01, 0.50, 0.99, 0.02, float("nan")],
        log_r_ratios=[0.05, -0.02, 0.01, -0.04, float("nan")],
        raw_control_x=ctrl_x,
        raw_control_y=ctrl_y,
        num_calls=4,
        num_no_calls=1,
    )
    manifest = tmp_path / "TestChip.2.0.extended.csv"
    manifest.write_text(
        "Illumina, Inc.\n"
        "[Heading],\n"
        "Descriptor File Name,TestChip.bpm\n"
        "Assay Format,Infinium HD Ultra\n"
        "Date Manufactured,4/23/2012\n"
        "CreateExtendedIlluminaManifest.version,2.0\n"
        "Loci Count ,5\n"
        "[Assay],\n"
        "IlmnID,Name,IlmnStrand,SNP,AddressA_ID,AlleleA_ProbeSeq,AddressB_ID,AlleleB_ProbeSeq,"
        "GenomeBuild,Chr,MapInfo,Ploidy,Species,Source,SourceVersion,SourceStrand,SourceSeq,"
        "TopGenomicSeq,BeadSetID,Exp_Clusters,RefStrand,"
        "build37Chr,build37Pos,build37RefAllele,build37AlleleA,build37AlleleB,build37Rsid,build37Flag\n"
        "id0,s_chr2,TOP,[A/G],1,ACGTACGTAC,,,37.1,2,200,diploid,Homo sapiens,dbSNP;1kg,138,TOP,A[A/G]T,A[A/G]T,10,3,+,2,200,A,A,G,rs200,PASS\n"
        "id1,s_ab,TOP,[A/G],2,TGCATGCATG,,,37.1,1,50,diploid,Homo sapiens,dbSNP,138,TOP,A[A/G]T,A[A/G]T,11,3,+,1,50,A,A,G,rs50,PASS\n"
        "id2,s_dupe,BOT,[A/G],3,GGCCAATTGG,4,GGCCAATTGA,37.1,1,100,diploid,Homo sapiens,Exome SNPs,138,BOT,A[A/G]T,A[A/G]T,12,3,+,1,100,A,A,G,,DUPE\n"
        "id3,s_tri,TOP,[A/G],5,CCGGTTAACC,,,37.1,1,150,diploid,Homo sapiens,dbSNP,138,TOP,A[A/G]T,A[A/G]T,13,3,+,1,150,C,A,G,rs150,PASS\n"
        "id4,s_zero,TOP,[A/G],6,ATCGATCGAT,,,37.1,1,250,diploid,Homo sapiens,dbSNP,138,TOP,A[A/G]T,A[A/G]T,14,3,+,1,250,A,A,G,rs250,PASS\n"
    )
    return bpm, egt, gtc, manifest


def run_pair(tmp_path: Path, gtc: Path, manifest: Path, egt: Path, bpm: Path, ref: Path, out_name: str, extra: list[str] = ()):
    p_dir = tmp_path / "picard"
    b_dir = tmp_path / "bammetrics"
    p_dir.mkdir(parents=True, exist_ok=True)
    b_dir.mkdir(parents=True, exist_ok=True)

    def build(d: Path):
        return [
            f"INPUT={gtc}",
            f"OUTPUT={d / out_name}",
            f"EXTENDED_ILLUMINA_MANIFEST={manifest}",
            f"CLUSTER_FILE={egt}",
            f"ILLUMINA_BEAD_POOL_MANIFEST_FILE={bpm}",
            f"REFERENCE_SEQUENCE={ref}",
            "SAMPLE_ALIAS=NA12878",
            *extra,
        ]

    p = subprocess.run(["picard", TOOL, *build(p_dir)], capture_output=True, text=True, env=env())
    b = subprocess.run(
        [str(BAMMETRICS), TOOL, *build(b_dir)], capture_output=True, text=True, env=env()
    )
    return p, b, p_dir, b_dir


def test_gtc_to_vcf_matches_picard_and_roundtrips_to_adpc(tmp_path: Path):
    ref = make_grch37_ref(tmp_path / "b37.fa")
    bpm, egt, gtc, manifest = build_chip_bundle(tmp_path)
    fp_vcf = tmp_path / "fp.vcf"
    fp_vcf.write_text(
        "##fileformat=VCFv4.2\n##gender=Female\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    gender_gtc = write_gtc(
        tmp_path / "gender.gtc",
        num_snps=5,
        snp_manifest="TestChip.bpm",
        raw_x=[1000] * 5,
        raw_y=[1000] * 5,
        genotypes=[1] * 5,
        base_calls=[b"AA"] * 5,
        genotype_scores=[0.9] * 5,
        b_allele_freqs=[0.0] * 5,
        log_r_ratios=[0.0] * 5,
        gender="M",
    )

    extra = [
        "EXPECTED_GENDER=F",
        "PIPELINE_VERSION=v1.0",
        "ANALYSIS_VERSION_NUMBER=3",
        f"FINGERPRINT_GENOTYPES_VCF_FILE={fp_vcf}",
        f"GENDER_GTC={gender_gtc}",
    ]
    p, b, p_dir, b_dir = run_pair(tmp_path, gtc, manifest, egt, bpm, ref, "out.vcf", extra)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr

    p_hdr, p_body = normalize_vcf_header(read_vcf_lines(p_dir / "out.vcf"))
    b_hdr, b_body = normalize_vcf_header(read_vcf_lines(b_dir / "out.vcf"))
    assert b_hdr == p_hdr
    assert b_body == p_body
    assert (b_dir / "out.vcf.idx").exists()

    # BGZF .vcf.gz + .tbi
    p_gz, b_gz, p_gz_dir, b_gz_dir = run_pair(
        tmp_path / "gz", gtc, manifest, egt, bpm, ref, "out.vcf.gz"
    )
    assert p_gz.returncode == 0, p_gz.stderr
    assert b_gz.returncode == 0, b_gz.stderr
    assert normalize_vcf_header(read_vcf_lines(b_gz_dir / "out.vcf.gz")) == normalize_vcf_header(
        read_vcf_lines(p_gz_dir / "out.vcf.gz")
    )
    assert (b_gz_dir / "out.vcf.gz.tbi").exists()

    # Round-trip GtcToVcf -> VcfToAdpc matches Picard byte-for-byte
    adpc_p = tmp_path / "adpc_p"
    adpc_b = tmp_path / "adpc_b"
    adpc_p.mkdir()
    adpc_b.mkdir()
    rp = subprocess.run(
        [
            "picard",
            "VcfToAdpc",
            f"VCF={p_dir / 'out.vcf'}",
            f"OUTPUT={adpc_p / 'x.adpc.bin'}",
            f"SAMPLES_FILE={adpc_p / 'x.samples.txt'}",
            f"NUM_MARKERS_FILE={adpc_p / 'x.num_markers.txt'}",
        ],
        capture_output=True,
        text=True,
        env=env(),
    )
    rb = subprocess.run(
        [
            str(BAMMETRICS),
            "VcfToAdpc",
            f"VCF={b_dir / 'out.vcf'}",
            f"OUTPUT={adpc_b / 'x.adpc.bin'}",
            f"SAMPLES_FILE={adpc_b / 'x.samples.txt'}",
            f"NUM_MARKERS_FILE={adpc_b / 'x.num_markers.txt'}",
        ],
        capture_output=True,
        text=True,
        env=env(),
    )
    assert rp.returncode == 0, rp.stderr
    assert rb.returncode == 0, rb.stderr
    assert (adpc_b / "x.adpc.bin").read_bytes() == (adpc_p / "x.adpc.bin").read_bytes()


def test_gtc_to_vcf_errors(tmp_path: Path):
    bpm, egt, gtc, manifest = build_chip_bundle(tmp_path)

    # Non-GRCh37 reference rejected
    ref38 = make_grch37_ref(tmp_path / "b38.fa", assembly="GRCh38")
    p, b, _, b_dir = run_pair(tmp_path / "err38", gtc, manifest, egt, bpm, ref38, "out.vcf")
    assert p.returncode != 0
    assert b.returncode != 0
    assert not (b_dir / "out.vcf").exists()

    # Call on zeroed-out assay with DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS=true -> fails
    ref37 = make_grch37_ref(tmp_path / "b37.fa")
    gtc_called_zero = write_gtc(
        tmp_path / "called_zero.gtc",
        num_snps=5,
        snp_manifest="TestChip.bpm",
        raw_x=[1000] * 5,
        raw_y=[1000] * 5,
        genotypes=[1, 2, 3, 1, 1],
        base_calls=[b"AA"] * 5,
        genotype_scores=[0.9] * 5,
        b_allele_freqs=[0.0] * 5,
        log_r_ratios=[0.0] * 5,
    )
    p2, b2, _, b_dir2 = run_pair(
        tmp_path / "err_zero",
        gtc_called_zero,
        manifest,
        egt,
        bpm,
        ref37,
        "out.vcf",
        ["DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS=true"],
    )
    assert p2.returncode != 0
    assert b2.returncode != 0
    assert not (b_dir2 / "out.vcf").exists()
