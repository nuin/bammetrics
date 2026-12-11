"""tests/concordance/sam_error_inputs.py, the inputs of wave W32 (CollectSamErrorMetrics 1): every
file of R21 exists, the planted BAMs hold the reads each case needs, the VCFs carry a tabix
index and the plain VCF no `.idx`, `ref_n.fa` has its N and lower-case runs, `planted_nodict.fa`
has no `.dict`. Stand-in corpora keep the test small. Needs samtools and pysam; no Picard and no
release binary."""
import subprocess
from pathlib import Path

import pysam
import pytest

import sam_error_inputs as sei

NAMES = [
    "sites_foundation.vcf.gz", "sites_t1.vcf.gz", "sites_exome.vcf.gz",
    "sites_out_of_order.vcf.gz", "sites_plain.vcf", "l1.interval_list", "l2.interval_list",
    "ref_n.fa", "corpus.cram", "planted.fa", "planted_nodict.fa", "planted_sites.vcf.gz",
    "overlap.bam", "indels.bam", "flags.bam", "lead_del.bam", "noqual.bam", "unsorted.bam",
]
PLANTED_BAMS = ["overlap", "indels", "adjacent", "flags", "lead_del", "noqual", "unsorted"]


def stand_in(directory, bam_name, fasta_name, seed):
    """A 2-contig reference (chr1 5000, chr2 3000) and 300 sorted 50M reads on it."""
    import random
    rng = random.Random(seed)
    directory.mkdir(parents=True, exist_ok=True)
    contigs = [("chr1", 5000), ("chr2", 3000)]
    fasta = directory / fasta_name
    with open(fasta, "w") as out:
        for name, length in contigs:
            seq = "".join(rng.choice("ACGT") for _ in range(length))
            out.write(f">{name}\n")
            out.writelines(seq[i:i + 60] + "\n" for i in range(0, length, 60))
    pysam.faidx(str(fasta))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    ref = pysam.FastaFile(str(fasta))
    bam = directory / bam_name
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for tid, (name, length) in enumerate(contigs):
            for i in range(150):
                start = 10 + i * (length - 80) // 150
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"{name}_{i}"
                read.flag = 0
                read.reference_id = tid
                read.reference_start = start
                read.mapping_quality = 60
                read.cigarstring = "50M"
                read.query_sequence = ref.fetch(name, start, start + 50).upper()
                read.query_qualities = pysam.qualitystring_to_array("I" * 50)
                out.write(read)
    pysam.index(str(bam))
    subprocess.run(["samtools", "dict", "-o", str(fasta.with_suffix(".dict")), str(fasta)], check=True)
    return bam


@pytest.fixture(scope="module")
def written(tmp_path_factory):
    base = tmp_path_factory.mktemp("sam_error")
    corpus = base / "foundation"
    stand_in(corpus, "corpus.bam", "ref.fa", 1)
    t1 = stand_in(base / "t1dir", "t1.bam", "reference.fa", 2)
    exome = base / "exome"
    stand_in(exome, "exome.bam", "ref.fa", 3)
    out = base / "out"
    files = sei.write_all(out, corpus, t1, exome)
    return out, files


def records(path):
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as bam:
        return list(bam.fetch(until_eof=True))


def named(path, name):
    return [r for r in records(path) if r.query_name == name]


def test_every_file_exists(written):
    out, files = written
    for name in NAMES:
        assert (out / name).is_file(), name
        assert files[name] == out / name


def test_vcfs_have_a_tabix_index_and_the_plain_vcf_no_idx(written):
    out, _ = written
    for name in NAMES:
        if name.endswith(".vcf.gz"):
            assert (out / (name + ".tbi")).is_file(), name
            assert pysam.TabixFile(str(out / name)).contigs, name
    assert not (out / "sites_plain.vcf.idx").exists()
    assert not (out / "sites_plain.vcf.gz").exists()
    assert not (out / "sites_plain.vcf.gz.tbi").exists()
    assert not (out / "sites_foundation.vcf").exists()


def test_planted_bams_are_coordinate_sorted_and_indexed(written):
    out, _ = written
    for stem in PLANTED_BAMS:
        path = out / f"{stem}.bam"
        so = pysam.AlignmentFile(str(path), "rb", check_sq=False).header.to_dict()["HD"]["SO"]
        if stem == "unsorted":
            assert so == "unsorted"
            assert not (out / "unsorted.bam.bai").exists()
            continue
        assert so == "coordinate", stem
        assert (out / f"{stem}.bam.bai").is_file(), stem
        keys = [(r.reference_id, r.reference_start) for r in records(path)
                if not r.is_unmapped or r.reference_id >= 0]
        assert keys == sorted(keys), stem


def test_planted_reference_is_two_contigs_of_5000_upper_case(written):
    out, _ = written
    ref = pysam.FastaFile(str(out / "planted.fa"))
    assert ref.nreferences == 2
    assert sorted(ref.lengths) == [5000, 5000]
    for name in ref.references:
        assert set(ref.fetch(name)) <= set("ACGT")
    assert (out / "planted.fa.fai").is_file()
    assert (out / "planted.dict").is_file()
    assert not (out / "planted_nodict.dict").exists()
    assert not (out / "planted_nodict.fa.dict").exists()
    nodict = pysam.FastaFile(str(out / "planted_nodict.fa"))
    assert nodict.fetch(nodict.references[0]) == ref.fetch(ref.references[0])


def test_indels_bam_plants_each_case(written):
    out, _ = written
    path = out / "indels.bam"
    lead = named(path, "lead_ins")[0]
    assert lead.reference_start == 0
    assert lead.cigartuples[0][0] == 1  # leading I at position 1
    did = named(path, "did")[0]
    assert [op for op, _ in did.cigartuples if op in (1, 2)] == [2, 1, 2]
    twins = named(path, "twin_del")
    assert len(twins) == 2
    assert twins[0].to_string() == twins[1].to_string()
    assert any(op == 2 for op, _ in twins[0].cigartuples)
    three = named(path, "del_site_3")[0]
    deleted = [n for op, n in three.cigartuples if op == 2]
    assert deleted == [3]
    sites = pysam.VariantFile(str(out / "planted_sites.vcf.gz"))
    first_deleted = three.reference_start + sum(
        n for op, n in three.cigartuples[:1] if op == 0)  # 0-based first deleted base
    positions = {(r.contig, r.pos) for r in sites}
    assert (pysam.AlignmentFile(str(path)).get_reference_name(three.reference_id),
            first_deleted + 2) in positions  # the middle deleted base, 1-based
    low = named(path, "ins_lowq")[0]
    inserted_at = low.cigartuples[0][1]
    assert low.query_qualities[inserted_at] < 20
    assert named(path, "qual_ramp")[0].query_qualities.tolist() == list(range(94))
    contigs = {r.reference_id for r in named(path, "del_both_contigs")}
    assert len(contigs) == 2
    positions = {r.reference_start for r in named(path, "del_both_contigs")}
    assert len(positions) == 1


def test_overlap_bam_plants_the_three_disagreements(written):
    out, _ = written
    path = out / "overlap.bam"
    ref = pysam.FastaFile(str(out / "planted.fa"))
    bam = pysam.AlignmentFile(str(path))

    def base_at(read, refpos0):
        pairs = dict((r, q) for q, r in read.get_aligned_pairs() if q is not None and r is not None)
        return read.query_sequence[pairs[refpos0]]

    def locus(name):
        first, second = sorted(named(path, name), key=lambda r: r.is_read2)
        # the shared locus the plan names: the first overlapped base of the pair
        pos0 = max(first.reference_start, second.reference_start) + 10
        contig = bam.get_reference_name(first.reference_id)
        return base_at(first, pos0), base_at(second, pos0), ref.fetch(contig, pos0, pos0 + 1)

    r, m, f = locus("ov_agree")
    assert r == m == f
    r, m, f = locus("ov_ref_only")
    assert r == m != f
    r, m, f = locus("ov_ref_and_mate")
    assert r != f and m == f
    r, m, f = locus("ov_three_way")
    assert len({r, m, f}) == 3
    r, m, f = locus("ov_n_base")
    assert "N" in (r, m)
    low = sorted(named(path, "ov_low_mate_q"), key=lambda r: r.is_read2)
    assert min(low[1].query_qualities) < 20
    assert named(path, "ov_unpaired")[0].is_paired is False


def test_flags_bam_has_each_flag(written):
    out, _ = written
    seen = {r.query_name: r for r in records(out / "flags.bam")}
    assert seen["fl_dup"].is_duplicate
    assert seen["fl_secondary"].is_secondary
    assert seen["fl_supplementary"].is_supplementary
    assert seen["fl_qcfail"].is_qcfail
    assert seen["fl_mapq19"].mapping_quality == 19
    assert seen["fl_mapq20"].mapping_quality == 20
    assert seen["fl_unmapped_placed"].is_unmapped
    assert seen["fl_unmapped_placed"].reference_id >= 0
    assert seen["fl_plain"].flag == 0


def test_error_inputs(written):
    out, _ = written
    lead = records(out / "lead_del.bam")[0]
    assert lead.cigartuples[0][0] == 2
    assert records(out / "noqual.bam")[0].query_qualities is None
    assert len(records(out / "unsorted.bam")) >= 2


def test_ref_n_has_n_and_lower_case_runs(written):
    out, _ = written
    ref = pysam.FastaFile(str(out / "ref_n.fa"))
    orig = pysam.FastaFile(str(out / ".." / "foundation" / "ref.fa"))
    assert ref.fetch("chr1", 1002, 1004) == "NN"  # chr1:1003-1004
    assert ref.fetch("chr1", 1099, 1102) == orig.fetch("chr1", 1099, 1102).lower()  # 1100-1102
    assert orig.fetch("chr1", 1002, 1004) != "NN"
    assert ref.fetch("chr2") == orig.fetch("chr2")
    assert (out / "ref_n.fa.fai").is_file() and (out / "ref_n.dict").is_file()


def test_sites_land_on_covered_loci_and_cover_each_kind(written):
    out, _ = written
    for name in ("sites_t1.vcf.gz", "sites_exome.vcf.gz"):
        rows = list(pysam.VariantFile(str(out / name)))
        assert any(len(r.ref) == 4 for r in rows), name  # a deletion
        assert any(r.filter.keys() and "PASS" not in r.filter.keys() for r in rows), name
        assert any(len(r.ref) == 2 and len(r.alts[0]) == 2 for r in rows), name  # an MNP
    foundation = list(pysam.VariantFile(str(out / "sites_foundation.vcf.gz")))
    assert any(r.stop > r.start + len(r.ref) for r in foundation)  # an INFO/END record
    assert any(r.contig == "chrZ" for r in foundation)
    ooo = [r.contig for r in pysam.VariantFile(str(out / "sites_out_of_order.vcf.gz"))]
    assert ooo.index("chr2") < ooo.index("chr1")


def test_interval_lists_intersect(written):
    out, _ = written
    def read(name):
        return [l.split("\t")[:3] for l in (out / name).read_text().splitlines() if not l.startswith("@")]
    l1, l2 = read("l1.interval_list"), read("l2.interval_list")
    assert l1 and l2 and l1 != l2


def test_cram_is_version_3_0(written):
    out, _ = written
    assert (out / "corpus.cram").read_bytes()[:6] == b"CRAM\x03\x00"
    assert not (out / "corpus.cram.crai").exists()


def test_the_same_run_twice_writes_the_same_bytes(written, tmp_path):
    out, files = written
    again = sei.planted_reference(tmp_path)
    assert again.read_bytes() == (out / "planted.fa").read_bytes()
    bams = sei.planted_bams(tmp_path, again)
    assert set(bams) == set(PLANTED_BAMS)
    for stem in PLANTED_BAMS:
        assert [r.to_string() for r in records(bams[stem])] == [r.to_string() for r in records(out / f"{stem}.bam")]


# ---- wave W33 inputs (R11) --------------------------------------------------------------------

W33_SUCCESS = ["strata", "pairs", "fwd_lead_del", "ins_nm"]
W33_FAILING = {
    # name: (flag, cigar, tag text of the one record)
    "rev_lead_del": (16, "3D20M", [("RG", "rgA")]),
    "lead_del_nm": (0, "3D20M", [("RG", "rgA"), ("NM", 3)]),
    "hard_lead_del": (0, "5H3D20M", [("RG", "rgA")]),
    "no_rg": (0, "20M", []),
    "rg_unknown": (0, "20M", [("RG", "zzz")]),
    "nm_string": (0, "20M", [("RG", "rgA"), ("NM", "3")]),
    "cd_string": (0, "20M", [("RG", "rgA"), ("cD", "3")]),
}


def w33_path(out, stem):
    return out / f"{stem}.bam"


def header_rg_ids(path):
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as bam:
        return {rg["ID"] for rg in bam.header.to_dict().get("RG", [])}


def test_every_w33_file_exists_sorted_with_a_bai(written):
    out, files = written
    for stem in W33_SUCCESS + list(W33_FAILING):
        path = w33_path(out, stem)
        assert path.is_file(), stem
        assert files[path.name] == path
        assert (out / f"{stem}.bam.bai").is_file(), stem
        with pysam.AlignmentFile(str(path), "rb", check_sq=False) as bam:
            assert bam.header.to_dict()["HD"]["SO"] == "coordinate", stem
        keys = [(r.reference_id, r.reference_start) for r in records(path)]
        assert keys == sorted(keys), stem


def test_strata_holds_42_records_of_every_name_shape(written):
    out, _ = written
    recs = records(w33_path(out, "strata"))
    assert len(recs) == 42
    assert {len(r.query_name.split(":")) for r in recs} >= {7, 5, 4, 3}
    five = [r.query_name.split(":") for r in recs if len(r.query_name.split(":")) == 5]
    assert any(f[2].lstrip("-").isdigit() and int(f[2]) > 32767 for f in five)
    assert any(r.mapping_quality == 255 for r in recs)
    assert any(r.template_length == -2147483648 for r in recs)
    assert any(r.has_tag("SA") for r in recs)
    assert any(r.has_tag("SA") and r.cigartuples[0][0] == 4 for r in recs)  # soft clip
    assert any(r.has_tag("SA") and r.cigartuples[0][0] == 5 for r in recs)  # hard clip
    assert any(r.is_reverse for r in recs) and any(not r.is_reverse for r in recs)


def test_strata_plants_every_consensus_shape_by_its_tags(written):
    out, _ = written
    shapes = {}
    for r in records(w33_path(out, "strata")):
        if r.query_name.startswith("cons_"):
            shapes[r.query_name] = tuple(t for t in ("aD", "bD", "cD") if r.has_tag(t))
    assert shapes["cons_simplex_single"] == ("cD",)
    assert shapes["cons_simplex_cons"] == ("aD", "bD", "cD")
    assert shapes["cons_duplex_single"] == ("aD", "bD", "cD")
    assert shapes["cons_duplex_cons"] == ("aD", "bD", "cD")
    assert shapes["cons_a_only"] == ("aD",)
    assert len(shapes) == 7
    values = {n: [r.get_tag(t) for t in ("aD", "bD", "cD") if r.has_tag(t)]
              for n in shapes for r in records(w33_path(out, "strata")) if r.query_name == n}
    assert values["cons_simplex_single"] == [1]
    assert values["cons_duplex_cons"] == [3, 4, 7]


def test_strata_has_an_rg_id_with_the_bytes_c3_84(written):
    import gzip
    out, _ = written
    path = w33_path(out, "strata")
    assert b"ID:rg\xc3\x84" in gzip.open(path, "rb").read()
    assert "rgÄ" in header_rg_ids(path)
    assert any(r.get_tag("RG") == "rgÄ" for r in records(path))


def test_pairs_holds_each_proper_paired_kind_and_each_orientation(written):
    out, _ = written
    recs = records(w33_path(out, "pairs"))
    paired = [r for r in recs if r.is_paired]
    assert len(paired) == 12 and len(recs) == 13  # pr_chimeric_hard is unpaired, hard clipped, with SA
    assert [r.query_name for r in recs if not r.is_paired] == ["pr_chimeric_hard"]
    assert any(r.is_proper_pair and not r.mate_is_unmapped for r in paired)
    assert any(not r.is_proper_pair and not r.mate_is_unmapped and not r.has_tag("SA")
               and r.reference_id == r.next_reference_id for r in paired)  # improper
    assert any(r.has_tag("SA") and r.is_proper_pair for r in paired)  # chimeric
    assert any(not r.mate_is_unmapped and r.reference_id != r.next_reference_id for r in paired)  # discordant
    assert any(r.mate_is_unmapped for r in paired)  # unknown
    names = {r.query_name for r in recs}
    assert {"pr_f1r2", "pr_f2r1", "pr_f1f2", "pr_r1r2"} <= names
    for name in ("pr_f1r2", "pr_f2r1", "pr_f1f2", "pr_r1r2"):
        pair = [r for r in recs if r.query_name == name]
        assert len(pair) == 2
        assert {r.is_read1 for r in pair} == {True, False}


def test_every_success_record_carries_a_header_rg(written):
    out, _ = written
    for stem in W33_SUCCESS:
        path = w33_path(out, stem)
        ids = header_rg_ids(path)
        recs = records(path)
        assert recs, stem
        for r in recs:
            assert r.has_tag("RG") and r.get_tag("RG") in ids, (stem, r.query_name)


def test_each_failing_bam_holds_its_one_record(written):
    out, _ = written
    for stem, (flag, cigar, tags) in W33_FAILING.items():
        recs = records(w33_path(out, stem))
        assert len(recs) == 1, stem
        r = recs[0]
        assert r.flag == flag and r.cigarstring == cigar, stem
        got = r.get_tags()
        assert got == tags, (stem, got)
    assert records(w33_path(out, "fwd_lead_del"))[0].cigarstring == "3D20M"
    ins = records(w33_path(out, "ins_nm"))[0]
    assert ins.cigarstring == "10M2I10M" and ins.get_tag("NM") == 2


def test_the_stamp_is_the_script_hash_and_changes_with_the_text(written):
    out, _ = written
    assert sei.STAMP == "sam_error_inputs.stamp"
    assert (out / sei.STAMP).read_text().strip() == sei.script_stamp()
    assert sei.is_current(out)
    assert sei.script_stamp("a") != sei.script_stamp("b")
    assert sei.script_stamp("a") == sei.script_stamp("a")
    (out / sei.STAMP).write_text("stale\n")
    try:
        assert not sei.is_current(out)
    finally:
        (out / sei.STAMP).write_text(sei.script_stamp() + "\n")
    assert not sei.is_current(out / "nowhere")


def test_w33_bams_rewrite_the_same_records(written, tmp_path):
    out, _ = written
    ref = sei.planted_reference(tmp_path)
    for stem, maker in (("strata", sei.strata_bam), ("pairs", sei.pairs_bam)):
        path = maker(tmp_path, ref)
        assert path.name == f"{stem}.bam"
        assert [r.to_string() for r in records(path)] == [r.to_string() for r in records(w33_path(out, stem))]
    more = sei.w33_bams(tmp_path, ref)
    assert set(more) == {"fwd_lead_del", "ins_nm", "rev_lead_del", "lead_del_nm", "hard_lead_del",
                         "no_rg", "rg_unknown", "nm_string", "cd_string"}
    for stem, path in more.items():
        assert [r.to_string() for r in records(path)] == [r.to_string() for r in records(w33_path(out, stem))]
