"""The inputs of wave W34: tests/data/{bait_designer,flow} regenerate from their scripts,
tests/concordance/{bait_inputs,flow_bams}.py write every file they name, and each stamp follows the
script and the corpus files it reads. Needs samtools and pysam; no Picard and no release binary."""
import gzip
import random
import sys
from pathlib import Path

import pysam
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "data"))

import bait_inputs  # noqa: E402
import flow_bams  # noqa: E402
import make_bait_designer_fixtures as mbd  # noqa: E402
import make_flow_fixtures as mff  # noqa: E402

BAIT_DATA = ROOT / "tests" / "data" / "bait_designer"
FLOW_DATA = ROOT / "tests" / "data" / "flow"
BAIT_NAMES = ["masked.fa", "foundation_masked.fa", "exome_masked.fa", "nodict.fa",
              "foundation.interval_list", "exome.interval_list", "edge.interval_list",
              "reversed.interval_list", "empty.interval_list", "none.interval_list",
              "pad.interval_list", "allmasked.interval_list", "big.interval_list",
              "twodict.interval_list"]


def stand_in(directory, seed):
    """A 3-contig reference as the foundation corpus has (chr1 70000, chr2 40000, chrM 12000)
    and 3 targets."""
    rng = random.Random(seed)
    directory.mkdir(parents=True, exist_ok=True)
    contigs = [("chr1", 70000), ("chr2", 40000), ("chrM", 12000)]
    fasta = directory / "ref.fa"
    with open(fasta, "w") as out:
        for name, length in contigs:
            seq = "".join(rng.choice("ACGT") for _ in range(length))
            out.write(f">{name}\n")
            out.writelines(seq[i:i + 60] + "\n" for i in range(0, length, 60))
    pysam.faidx(str(fasta))
    lines = ["@HD\tVN:1.6"] + [f"@SQ\tSN:{n}\tLN:{ln}" for n, ln in contigs]
    lines += ["chr1\t500\t832\t+\ttarget_0", "chr1\t2000\t2300\t-\ttarget_1", "chr2\t900\t1100\t+\ttarget_2"]
    for name in ("target.interval_list", "targets.interval_list"):
        (directory / name).write_text("\n".join(lines) + "\n")
    return directory


@pytest.fixture(scope="module")
def corpus(tmp_path_factory):
    base = tmp_path_factory.mktemp("w34")
    return stand_in(base / "foundation", 1), stand_in(base / "exome", 2)


@pytest.fixture(scope="module")
def bait(corpus, tmp_path_factory):
    out = tmp_path_factory.mktemp("bait")
    return out, bait_inputs.write_all(out, *corpus)


@pytest.fixture(scope="module")
def flow(tmp_path_factory):
    out = tmp_path_factory.mktemp("flow")
    return out, flow_bams.write_all(out)


def inflated(path):
    with gzip.open(path, "rb") as f:
        return f.read()


def records(path):
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as bam:
        return list(bam.fetch(until_eof=True))


def read_groups(path):
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as bam:
        return {rg["ID"]: rg for rg in bam.header.to_dict()["RG"]}


def list_rows(path):
    return [l.split("\t") for l in Path(path).read_text().splitlines() if not l.startswith("@")]


def list_sq(path):
    return [l.split("\t")[1] for l in Path(path).read_text().splitlines() if l.startswith("@SQ")]


# ---- committed fixtures -------------------------------------------------------------------

def test_bait_fixtures_regenerate_byte_for_byte(tmp_path):
    written = mbd.write(tmp_path)
    assert {p.name for p in written} == {p.name for p in BAIT_DATA.iterdir()}
    for path in written:
        assert path.read_bytes() == (BAIT_DATA / path.name).read_bytes(), path.name


def test_bait_fixtures_stay_under_100_kb():
    assert sum(p.stat().st_size for p in BAIT_DATA.iterdir()) < 100_000


def test_flow_fixtures_regenerate_to_the_same_bytes_once_inflated(tmp_path):
    written = mff.write(tmp_path)
    assert sorted(written) == sorted(mff.STEMS)
    assert {p.name for p in FLOW_DATA.iterdir() if p.is_file()} == {f"{s}.bam" for s in mff.STEMS}
    for stem, path in written.items():
        assert inflated(path) == inflated(FLOW_DATA / f"{stem}.bam"), stem


def test_flow_fixtures_are_the_concordance_inputs(tmp_path):
    files = flow_bams.write_all(tmp_path)
    for stem in mff.STEMS:
        assert inflated(files[stem]) == inflated(FLOW_DATA / f"{stem}.bam"), stem


def test_reference_has_lower_case_runs_on_every_contig_and_a_dict():
    ref = pysam.FastaFile(str(BAIT_DATA / "ref.fa"))
    assert list(ref.references) == ["c1", "c2"]
    for name in ref.references:
        seq = ref.fetch(name)
        assert any(c.islower() for c in seq), name
        assert any(c.isupper() for c in seq), name
    assert "N" in ref.fetch("c1")
    assert (BAIT_DATA / "ref.fa.fai").is_file()
    assert list_sq(BAIT_DATA / "ref.dict") == ["SN:c1", "SN:c2"]


def test_targets_hold_both_strands_a_dot_name_and_a_duplicate():
    rows = list_rows(BAIT_DATA / "targets.interval_list")
    assert {r[3] for r in rows} == {"+", "-"}
    assert "." in [r[4] for r in rows]
    assert len(rows) > len({tuple(r) for r in rows})
    assert list_rows(BAIT_DATA / "reversed.interval_list")[0][0] == "c2"
    assert list_rows(BAIT_DATA / "empty.interval_list") == []
    assert (BAIT_DATA / "empty.interval_list").read_text().startswith("@HD\tVN:1.6\n@SQ")


def test_flow_bam_records_carry_rg_and_tp_as_signed_bytes_of_read_length():
    groups = read_groups(FLOW_DATA / "flow.bam")
    recs = records(FLOW_DATA / "flow.bam")
    assert len(recs) >= 20
    for r in recs:
        assert r.get_tag("RG") in groups, r.query_name
        tp = r.get_tag("tp")
        assert tp.typecode == "b", r.query_name
        assert len(tp) == r.query_length, r.query_name
        allowed = set(groups[r.get_tag("RG")]["FO"]) | {"N"}
        assert set(r.query_sequence) <= allowed, r.query_name
    assert any("N" in r.query_sequence for r in recs)


def test_tpunsigned_holds_tp_as_unsigned_bytes():
    (r,) = records(FLOW_DATA / "tpunsigned.bam")
    assert r.get_tag("tp").typecode == "B"
    assert b"tpBC" in inflated(FLOW_DATA / "tpunsigned.bam")


def test_norg_has_no_rg_and_illumina_names_another_platform():
    (r,) = records(FLOW_DATA / "norg.bam")
    assert not r.has_tag("RG")
    (r,) = records(FLOW_DATA / "illumina.bam")
    assert read_groups(FLOW_DATA / "illumina.bam")[r.get_tag("RG")]["PL"] == "ILLUMINA"


# ---- bait_inputs.py -----------------------------------------------------------------------

def test_every_bait_file_exists(bait):
    out, files = bait
    for name in BAIT_NAMES:
        assert (out / name).is_file(), name
        assert files[name] == out / name


def test_soft_masked_runs_are_lower_case_runs_of_90_to_300(corpus, tmp_path):
    src = corpus[0] / "ref.fa"
    dst = bait_inputs.soft_masked(src, tmp_path / "m.fa", 5)
    assert (tmp_path / "m.fa.fai").is_file() and (tmp_path / "m.dict").is_file()
    orig = pysam.FastaFile(str(src))
    masked = pysam.FastaFile(str(dst))
    for name in orig.references:
        a, b = orig.fetch(name), masked.fetch(name)
        assert a == b.upper()
        runs, i = [], 0
        while i < len(b):
            if b[i].islower():
                j = i
                while j < len(b) and b[j].islower():
                    j += 1
                runs.append(j - i)
                i = j
            else:
                i += 1
        assert runs, name
        assert all(90 <= n <= 300 for n in runs[:-1]), (name, runs)
        assert 1 <= runs[-1] <= 300
    again = bait_inputs.soft_masked(src, tmp_path / "again.fa", 5)
    assert again.read_bytes() == dst.read_bytes()
    assert bait_inputs.soft_masked(src, tmp_path / "other.fa", 6).read_bytes() != dst.read_bytes()


def test_hand_masked_reference_and_nodict(bait):
    out, _ = bait
    ref = pysam.FastaFile(str(out / "masked.fa"))
    assert ref.fetch("chr1", 399, 900).islower()
    assert ref.fetch("chr1", 0, 399).isupper()
    assert ref.fetch("chr2", 3299, 3330).islower()
    assert (out / "masked.dict").is_file()
    assert (out / "nodict.fa.fai").is_file()
    assert not (out / "nodict.dict").exists()
    assert pysam.FastaFile(str(out / "nodict.fa")).fetch("chr1") == ref.fetch("chr1")


def test_lists_carry_the_dictionary_of_the_reference_but_twodict(bait):
    out, _ = bait
    for name in ("edge", "reversed", "empty", "none", "pad", "allmasked", "big"):
        assert list_sq(out / f"{name}.interval_list") == ["SN:chr1", "SN:chr2", "SN:chrM"], name
    assert list_sq(out / "twodict.interval_list") == ["SN:chr1", "SN:chr2"]
    rows = list_rows(out / "edge.interval_list")
    assert rows[0] == rows[1] and rows[4][4] == "." and {r[3] for r in rows} == {"+", "-"}
    assert [r[0] for r in list_rows(out / "reversed.interval_list")] == ["chr2", "chr1"]
    assert list_rows(out / "empty.interval_list") == []


# ---- flow_bams.py -------------------------------------------------------------------------

def test_every_flow_bam_exists(flow):
    out, files = flow
    assert sorted(files) == sorted(flow_bams.NAMES)
    for stem, path in files.items():
        assert path == out / f"{stem}.bam" and path.is_file()
        assert records(path), stem


def test_flow_plants_each_record_shape(flow):
    _, files = flow
    by = {r.query_name: r for r in records(files["flow"])}
    assert by["rev"].is_reverse and by["hclip"].cigarstring == "5H40M3H"
    assert by["nonpf"].is_qcfail and by["sec"].is_secondary and by["supp"].is_supplementary
    assert set(by["zeroq"].query_qualities) == {0}
    assert "N" in by["withN"].query_sequence and not by["not0"].has_tag("t0")
    assert set(by["allzero_tp"].get_tag("tp")) == {0}
    assert read_groups(files["flow"])["rg2"]["mc"] == "20"
    assert all(len(r.get_tag("t0")) == r.query_length for n, r in by.items() if n != "not0")


def test_hist_has_many_keys_and_both_strands(flow):
    _, files = flow
    recs = records(files["hist"])
    assert len(recs) == 80
    assert len({q for r in recs for q in r.query_qualities}) > 30
    assert {r.is_reverse for r in recs} == {True, False}
    assert max(r.query_length for r in recs) - min(r.query_length for r in recs) > 50


def test_error_shapes(flow):
    _, files = flow
    assert not records(files["norg"])[0].has_tag("RG")
    assert not records(files["notp"])[0].has_tag("tp")
    assert len(records(files["shorttp"])[0].get_tag("tp")) == 5
    t0 = records(files["t0len"])[0]
    assert not t0.has_tag("t0") and len(t0.get_tag("tp")) == t0.query_length
    assert records(files["noqual"])[0].query_qualities is None
    assert records(files["tpunsigned"])[0].get_tag("tp").typecode == "B"
    assert "FO" not in read_groups(files["nofo"])["rg1"]
    assert read_groups(files["ls454"])["rg1"]["PL"] == "LS454"
    assert "FO" not in read_groups(files["ls454nofo"])["rg1"]
    assert read_groups(files["illumina"])["rg1"]["PL"] == "ILLUMINA"
    assert read_groups(files["badbase"])["rg1"]["FO"] == "TGC"


def test_flow_bams_rewrite_the_same_records(flow, tmp_path):
    _, files = flow
    again = flow_bams.write_all(tmp_path)
    for stem in flow_bams.NAMES:
        assert inflated(again[stem]) == inflated(files[stem]), stem


# ---- stamps -------------------------------------------------------------------------------

def test_flow_stamp_follows_the_script(flow):
    out, _ = flow
    assert flow_bams.STAMP == "flow_bams.stamp"
    assert (out / flow_bams.STAMP).read_text().strip() == flow_bams.script_stamp()
    assert flow_bams.is_current(out)
    assert flow_bams.script_stamp("a") != flow_bams.script_stamp("b")
    assert flow_bams.script_stamp("a") == flow_bams.script_stamp("a")
    (out / flow_bams.STAMP).write_text("stale\n")
    try:
        assert not flow_bams.is_current(out)
    finally:
        (out / flow_bams.STAMP).write_text(flow_bams.script_stamp() + "\n")
    assert not flow_bams.is_current(out / "nowhere")


def test_bait_stamp_follows_the_script_and_each_corpus_file(bait, corpus):
    out, _ = bait
    foundation, exome = corpus
    assert bait_inputs.STAMP == "bait_inputs.stamp"
    stamp = bait_inputs.script_stamp(foundation, exome)
    assert (out / bait_inputs.STAMP).read_text().strip() == stamp
    assert bait_inputs.is_current(out, foundation, exome)
    assert bait_inputs.script_stamp(foundation, exome, "a") != bait_inputs.script_stamp(foundation, exome, "b")
    assert bait_inputs.script_stamp(foundation, exome, "a") == bait_inputs.script_stamp(foundation, exome, "a")
    for path in bait_inputs.corpus_files(foundation, exome):
        saved = path.read_bytes()
        path.write_bytes(saved + b"\n")
        try:
            assert bait_inputs.script_stamp(foundation, exome) != stamp, path.name
            assert not bait_inputs.is_current(out, foundation, exome), path.name
        finally:
            path.write_bytes(saved)
    assert bait_inputs.is_current(out, foundation, exome)
    assert not bait_inputs.is_current(out / "nowhere", foundation, exome)
