"""CreateExtendedIlluminaManifest against Picard 3.5.0: byte-for-byte extended
manifest CSV, BAD_ASSAYS_FILE, and REPORT_FILE (excluding timestamp line)
across SNPs (+/- strand, ambiguous, missing AlleleB_ProbeSeq, inferred
RefStrand), indels (insertion, deletion, homopolymer left-shift, not found),
duplicate flagging via EGT, dbSNP rsID lookup, and Build 36 -> 37 liftover.
"""
import subprocess
from pathlib import Path

from array_fixtures import write_egt
from cases import BAMMETRICS
from run_picard import picard_env

TOOL = "CreateExtendedIlluminaManifest"


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Xmx1g -Duser.language=en -Duser.country=US"
    return out


def write_ref(path: Path, contigs: list[tuple[str, str]]) -> Path:
    fasta_lines = []
    dict_lines = ["@HD\tVN:1.6"]
    for name, seq in contigs:
        fasta_lines.append(f">{name}")
        for i in range(0, len(seq), 60):
            fasta_lines.append(seq[i : i + 60])
        dict_lines.append(f"@SQ\tSN:{name}\tLN:{len(seq)}")
    path.write_text("\n".join(fasta_lines) + "\n")
    subprocess.run(["samtools", "faidx", str(path)], check=True)
    path.with_suffix(".dict").write_text("\n".join(dict_lines) + "\n")
    return path


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def strip_report_date(text: str) -> str:
    return "\n".join(
        line for line in text.splitlines() if not line.startswith("Generated on:")
    )


def run_pair(tmp_path: Path, manifest: Path, ref: Path, extra_args: list[str]):
    p_dir = tmp_path / "picard"
    b_dir = tmp_path / "bammetrics"
    p_dir.mkdir(parents=True, exist_ok=True)
    b_dir.mkdir(parents=True, exist_ok=True)

    def build(d: Path):
        return [
            f"INPUT={manifest}",
            f"OUTPUT={d / 'out.extended.csv'}",
            f"REPORT_FILE={d / 'out.report.txt'}",
            f"BAD_ASSAYS_FILE={d / 'out.bad.csv'}",
            f"REFERENCE_SEQUENCE={ref}",
            *extra_args,
        ]

    p = subprocess.run(["picard", TOOL, *build(p_dir)], capture_output=True, text=True, env=env())
    b = subprocess.run(
        [str(BAMMETRICS), TOOL, *build(b_dir)], capture_output=True, text=True, env=env()
    )
    return p, b, p_dir, b_dir


def test_snps_indels_dupes_and_dbsnp(tmp_path: Path):
    # Construct a 300-bp contig "1" with known motifs:
    # - pos 51: 'G' (SNP [A/G] on + strand)
    # - pos 101: 'C' (SNP [A/G] on - strand -> alleles T/C)
    # - pos 131: 'A' (ambiguous [A/T] on + strand with probeB and without probeB)
    # - pos 171..174: 'ACTC' (deletion [-/ACTC] on + strand -> VCF pos 170, ref TACTC)
    # - pos 220: insertion point for [-/GGA] (not in ref -> VCF pos 220, ref C, alt CGGA)
    # - pos 260: indel not found in ref
    seq = list("A" * 300)
    # Distinct 20-bp flanks around each locus
    f1 = "ACGTACGTACGTTTGCAACC"  # len 20
    f2 = "TTGGAACCGGTTACGTACGT"
    seq[30:50] = list(f1)
    seq[50] = "G"  # 1-based pos 51
    seq[51:71] = list(f2)

    f3 = "CCGGTTAACCGGTTAACCGG"
    f4 = "GGCCAATTGGCCAATTGGCC"
    seq[80:100] = list(f3)
    seq[100] = "C"  # 1-based pos 101
    seq[101:121] = list(f4)

    seq[120:130] = list("GCTAGCTAGC")
    seq[130] = "A"  # 1-based pos 131
    seq[131:141] = list("TGCATGCATG")

    # Deletion at 1-based pos 171..174 ("ACTC"), anchor base at 170 = 'T'
    del_5 = "CGATCGATCGATCGATCGA" + "T"  # len 20, ends at 170
    del_3 = "GCTAGCTAGCTAGCTAGCTA"  # len 20, starts at 175
    seq[150:170] = list(del_5)
    seq[170:174] = list("ACTC")
    seq[174:194] = list(del_3)

    # Insertion after 1-based pos 220 ('C'): ref has ins_5 (201..220) + ins_3 (221..240)
    ins_5 = "TACGTACGTACGTACGTAC" + "C"  # len 20, ends at 220
    ins_3 = "ATGCGATCGATGCGATCGAT"  # len 20, starts at 221
    seq[200:220] = list(ins_5)
    seq[220:240] = list(ins_3)

    ref = write_ref(tmp_path / "b37.fa", [("1", "".join(seq))])

    # Indexed dbSNP VCF covering pos 51 (SNP) and pos 170..174 (indel)
    dbsnp = tmp_path / "dbsnp.vcf"
    dbsnp.write_text(
        "##fileformat=VCFv4.1\n"
        "##contig=<ID=1,length=300>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t51\trs1001\tG\tA\t.\t.\t.\n"
        "1\t170\trs2002\tTACTC\tT\t.\t.\t.\n"
    )
    dbsnp_gz = tmp_path / "dbsnp.vcf.gz"
    subprocess.run(["bgzip", "-c", str(dbsnp)], stdout=dbsnp_gz.open("wb"), check=True)
    subprocess.run(["tabix", "-p", "vcf", str(dbsnp_gz)], check=True)

    header = (
        "Illumina, Inc.\n"
        "[Heading]\n"
        "Descriptor File Name,test.bpm\n"
        "Assay Format,Infinium HD Ultra\n"
        "Date Manufactured,4/23/2012\n"
        "Loci Count ,10\n"
        "[Assay]\n"
        "IlmnID,Name,IlmnStrand,SNP,AddressA_ID,AlleleA_ProbeSeq,AddressB_ID,AlleleB_ProbeSeq,"
        "GenomeBuild,Chr,MapInfo,Ploidy,Species,Source,SourceVersion,SourceStrand,SourceSeq,"
        "TopGenomicSeq,BeadSetID,Exp_Clusters,RefStrand\n"
    )
    rows = [
        # 0: passing SNP at 51, higher GenTrain score
        f"id0,snp_hi,TOP,[A/G],1,{f1},,,37.1,1,51,diploid,Homo sapiens,dbSNP,138,TOP,{f1}[A/G]{f2},{f1}[A/G]{f2},1,3,+",
        # 1: duplicate SNP at 51, lower GenTrain score -> DUPE
        f"id1,snp_lo,TOP,[A/G],2,{f1},,,37.1,1,51,diploid,Homo sapiens,dbSNP,138,TOP,{f1}[A/G]{f2},{f1}[A/G]{f2},1,3,+",
        # 2: passing SNP at 101 on - strand
        f"id2,snp_neg,TOP,[A/G],3,{f3},,,37.1,1,101,diploid,Homo sapiens,dbSNP,138,TOP,{f3}[A/G]{f4},{f3}[A/G]{f4},1,3,-",
        # 3: ambiguous SNP at 131 with AlleleB_ProbeSeq (swapped probe alleles)
        f"id3,amb_ok,TOP,[A/T],4,GCTAGCTAGCT,5,GCTAGCTAGCA,37.1,1,131,diploid,Homo sapiens,dbSNP,138,TOP,GCTAGCTAGC[A/T]TGCATGCATG,GCTAGCTAGC[A/T]TGCATGCATG,1,3,+",
        # 4: ambiguous SNP at 131 missing AlleleB_ProbeSeq -> MISSING_ALLELE_B_PROBESEQ
        f"id4,amb_nob,TOP,[A/T],6,GCTAGCTAGCA,,,37.1,1,131,diploid,Homo sapiens,dbSNP,138,TOP,GCTAGCTAGC[A/T]TGCATGCATG,GCTAGCTAGC[A/T]TGCATGCATG,1,3,+",
        # 5: deletion at 171 (anchor 170)
        f"id5,del1,PLUS,[D/I],7,{del_5},,,37.1,1,171,diploid,Homo sapiens,1000g,0,PLUS,{del_5}[-/ACTC]{del_3},{del_5}[-/ACTC]{del_3},1,3,+",
        # 6: insertion at 220
        f"id6,ins1,PLUS,[I/D],8,{ins_5},,,37.1,1,220,diploid,Homo sapiens,1000g,0,PLUS,{ins_5}[-/GGA]{ins_3},{ins_5}[-/GGA]{ins_3},1,3,+",
        # 7: indel not found
        f"id7,ind_nf,PLUS,[D/I],9,{ins_5},,,37.1,1,260,diploid,Homo sapiens,1000g,0,PLUS,CCCCCCCCCCCCCCCCCCCC[-/GGA]GGGGGGGGGGGGGGGGGGGG,CCCCCCCCCCCCCCCCCCCC[-/GGA]GGGGGGGGGGGGGGGGGGGG,1,3,+",
        # 8: ILLUMINA_FLAGGED
        f"id8,bad_chr,TOP,[A/G],10,{f1},,,37.1,0,0,diploid,Homo sapiens,dbSNP,138,TOP,{f1}[A/G]{f2},{f1}[A/G]{f2},1,3,+",
        # 9: UNSUPPORTED_GENOME_BUILD
        f"id9,old_bld,TOP,[A/G],11,{f1},,,35,1,51,diploid,Homo sapiens,dbSNP,138,TOP,{f1}[A/G]{f2},{f1}[A/G]{f2},1,3,+",
    ]
    manifest = tmp_path / "in.csv"
    manifest.write_text(header + "\n".join(rows) + "\n")

    egt = write_egt(
        tmp_path / "chip.egt",
        [
            {"name": "snp_hi", "total_score": 0.95},
            {"name": "snp_lo", "total_score": 0.70},
            {"name": "snp_neg", "total_score": 0.90},
            {"name": "amb_ok", "total_score": 0.88},
            {"name": "amb_nob", "total_score": 0.80},
            {"name": "del1", "total_score": 0.91},
            {"name": "ins1", "total_score": 0.89},
            {"name": "ind_nf", "total_score": 0.50},
            {"name": "bad_chr", "total_score": 0.10},
            {"name": "old_bld", "total_score": 0.20},
        ],
    )

    p, b, p_dir, b_dir = run_pair(
        tmp_path,
        manifest,
        ref,
        [f"CLUSTER_FILE={egt}", f"DBSNP_FILE={dbsnp_gz}", "FLAG_DUPLICATES=true"],
    )
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert (b_dir / "out.extended.csv").read_text() == (p_dir / "out.extended.csv").read_text()
    assert (b_dir / "out.bad.csv").read_text() == (p_dir / "out.bad.csv").read_text()
    assert strip_report_date((b_dir / "out.report.txt").read_text()) == strip_report_date(
        (p_dir / "out.report.txt").read_text()
    )


def test_inferred_ref_strand_and_liftover(tmp_path: Path):
    # Target build 37 has 100 bp; source build 36 is shifted by +10 bp
    flank_l = "ACGTACGTACGTTTGCAACC"  # 20 bp
    flank_r = "TTGGAACCGGTTACGTACGT"  # 20 bp
    b37_seq = "A" * 20 + flank_l + "G" + flank_r + "C" * 39  # len 100; G at 1-based 41
    # Build 36: G at 1-based 31 (maps 36:1..50 -> 37:11..60); base at 36:5 is 'T' vs 37:15 'A' (ref mismatch -> LIFTOVER_FAILED)
    b36_seq = "TTTTT" + "A" * 5 + flank_l + "G" + flank_r + "C" * 49  # len 100
    ref37 = write_ref(tmp_path / "b37.fa", [("1", b37_seq)])
    ref36 = write_ref(tmp_path / "b36.fa", [("1", b36_seq)])
    chain = tmp_path / "b36_to_b37.chain"
    # Chain: map 36:0..60 -> 37:10..70 (single block of 60)
    chain.write_text("chain 1000 1 100 + 0 60 1 100 + 10 70 1\n60\n\n")

    # Manifest WITHOUT RefStrand column to test strand inference (+, -, mismatch) + liftover
    header = (
        "Illumina, Inc.\n"
        "[Heading]\n"
        "Descriptor File Name,nostrand.bpm\n"
        "Assay Format,Infinium HD Ultra\n"
        "Date Manufactured,4/23/2012\n"
        "Loci Count ,5\n"
        "[Assay]\n"
        "IlmnID,Name,IlmnStrand,SNP,AddressA_ID,AlleleA_ProbeSeq,AddressB_ID,AlleleB_ProbeSeq,"
        "GenomeBuild,Chr,MapInfo,Ploidy,Species,Source,SourceVersion,SourceStrand,SourceSeq,"
        "TopGenomicSeq,BeadSetID,Exp_Clusters\n"
    )
    rows = [
        # + strand inferred from flank_l
        f"i1,n1,TOP,[A/G],1,{flank_l},,,37,1,41,diploid,Homo sapiens,dbSNP,138,TOP,{flank_l}[A/G]{flank_r},{flank_l}[A/G]{flank_r},1,3",
        # - strand inferred from revcomp(flank_r)
        f"i2,n2,TOP,[A/G],2,{revcomp(flank_r)},,,37,1,41,diploid,Homo sapiens,dbSNP,138,TOP,{flank_l}[A/G]{flank_r},{flank_l}[A/G]{flank_r},1,3",
        # probe mismatch -> PROBE_SEQUENCE_MISMATCH
        f"i3,n3,TOP,[A/G],3,GGGGGGGGGGGGGGGGGGGG,,,37,1,41,diploid,Homo sapiens,dbSNP,138,TOP,{flank_l}[A/G]{flank_r},{flank_l}[A/G]{flank_r},1,3",
        # liftover from build 36 pos 31 -> build 37 pos 41 (ref G == G -> PASS)
        f"i4,n4,TOP,[A/G],4,{flank_l},,,36.1,1,31,diploid,Homo sapiens,dbSNP,138,TOP,{flank_l}[A/G]{flank_r},{flank_l}[A/G]{flank_r},1,3",
        # liftover from build 36 pos 5 -> build 37 pos 15 (ref T != A -> LIFTOVER_FAILED)
        f"i5,n5,TOP,[A/G],5,{flank_l},,,36.1,1,5,diploid,Homo sapiens,dbSNP,138,TOP,{flank_l}[A/G]{flank_r},{flank_l}[A/G]{flank_r},1,3",
    ]
    manifest = tmp_path / "nostrand.csv"
    manifest.write_text(header + "\n".join(rows) + "\n")

    p, b, p_dir, b_dir = run_pair(
        tmp_path,
        manifest,
        ref37,
        [
            "FLAG_DUPLICATES=false",
            "SUPPORTED_BUILD=36",
            f"SUPPORTED_REFERENCE_FILE={ref36}",
            f"SUPPORTED_CHAIN_FILE={chain}",
        ],
    )
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert (b_dir / "out.extended.csv").read_text() == (p_dir / "out.extended.csv").read_text()
    assert (b_dir / "out.bad.csv").read_text() == (p_dir / "out.bad.csv").read_text()
    assert strip_report_date((b_dir / "out.report.txt").read_text()) == strip_report_date(
        (p_dir / "out.report.txt").read_text()
    )


def test_validation_errors(tmp_path: Path):
    ref = write_ref(tmp_path / "r.fa", [("1", "A" * 50)])
    manifest = tmp_path / "m.csv"
    manifest.write_text("Illumina, Inc.\n[Heading]\nLoci Count ,0\n[Assay]\nIlmnID,Name\n")

    # FLAG_DUPLICATES=true without CLUSTER_FILE -> fails
    p, b, _, b_dir = run_pair(tmp_path, manifest, ref, ["FLAG_DUPLICATES=true"])
    assert p.returncode != 0
    assert b.returncode != 0
    assert not (b_dir / "out.extended.csv").exists()

    # TARGET_BUILD=38 -> fails
    p2, b2, _, _ = run_pair(
        tmp_path / "tb38", manifest, ref, ["FLAG_DUPLICATES=false", "TARGET_BUILD=38"]
    )
    assert p2.returncode != 0
    assert b2.returncode != 0
