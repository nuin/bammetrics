"""The VCF tools of waves W16, W17 and W18 from Python: the registry functions, their rows,
and the steps of a variant chain."""
from pathlib import Path

import pytest

import bammetrics as bm

DATA = Path(__file__).resolve().parents[2] / "tests" / "data"
CALLS = DATA / "vcf_writer" / "calls.vcf"
TYPES = DATA / "vcf_tools" / "types.vcf"


def records(path):
    import gzip
    data = Path(path).read_bytes()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return [line for line in data.decode().splitlines() if not line.startswith("#")]


def test_split_vcfs_returns_its_counts(tmp_path):
    rows = bm.split_vcfs(TYPES, snp_output=tmp_path / "s.vcf.gz",
                         indel_output=tmp_path / "i.vcf.gz", strict=False)
    # A `*` alternate has the reference's length: htsjdk types it SNP.
    assert rows == [{"snp_records": 5, "indel_records": 3, "other_records": 4}]
    assert len(records(tmp_path / "s.vcf.gz")) == rows[0]["snp_records"]
    assert (tmp_path / "i.vcf.gz.tbi").exists()
    with pytest.raises(bm.BammetricsError, match="Found a record with type"):
        bm.split_vcfs(TYPES, snp_output=tmp_path / "a.vcf.gz", indel_output=tmp_path / "b.vcf.gz")
    assert not (tmp_path / "a.vcf.gz").exists()


def test_make_sites_only_vcf_keeps_the_samples_asked_for(tmp_path):
    rows = bm.make_sites_only_vcf(CALLS, output=tmp_path / "s.vcf", sample=["S2"],
                                  create_index=False)
    assert rows == [{"records": len(records(CALLS))}]
    header = [line for line in (tmp_path / "s.vcf").read_text().splitlines()
              if line.startswith("#CHROM")][0]
    assert header.endswith("\tFORMAT\tS2")


def test_make_vcf_sample_name_map_rows_are_its_lines(tmp_path):
    truth, other = DATA / "vcf_writer" / "truth.vcf", DATA / "vcf_tools" / "u.vcf"
    rows = bm.make_vcf_sample_name_map([str(truth), str(other)], output=tmp_path / "m.tsv")
    text = (tmp_path / "m.tsv").read_text()
    assert text == "".join(f"{r['input']}\t{r['sample']}\n" for r in rows)
    assert sorted(r["sample"] for r in rows) == ["T", "U"]
    with pytest.raises(bm.BammetricsError, match="single sample"):
        bm.make_vcf_sample_name_map([str(DATA / "vcf_writer" / "call.vcf")],
                                    output=tmp_path / "x.tsv")


def test_the_steps_of_a_variant_chain(tmp_path):
    run = bm.chain(CALLS, [bm.step("make_sites_only_vcf", sample=["S1"]),
                           bm.step("split_vcfs", strict=False)],
                   output=tmp_path / "r")
    assert [(s.verb, s.role, s.status) for s in run.stages] == [
        ("make-sites-only-vcf", "transform", "ok"), ("split-vcfs", "split", "ok")]
    assert [Path(f).name for f in run.stages[1].files] == [
        "r.snp.vcf.gz", "r.snp.vcf.gz.tbi", "r.indel.vcf.gz", "r.indel.vcf.gz.tbi"]
    with pytest.raises(bm.UsageError, match="sample map"):
        bm.chain(CALLS, ["make_vcf_sample_name_map"], output=tmp_path / "x")


def test_rename_sample_in_vcf_returns_its_count_and_renames(tmp_path):
    truth = DATA / "vcf_writer" / "truth.vcf"
    rows = bm.rename_sample_in_vcf(truth, output=tmp_path / "r.vcf", new_sample_name="X",
                                   old_sample_name="T")
    assert rows == [{"records": len(records(truth))}]
    header = [line for line in (tmp_path / "r.vcf").read_text().splitlines()
              if line.startswith("#CHROM")][0]
    assert header.endswith("\tFORMAT\tX")
    assert not (tmp_path / "r.vcf.idx").exists()
    with pytest.raises(bm.BammetricsError, match="single-sample"):
        bm.rename_sample_in_vcf(CALLS, output=tmp_path / "b.vcf", new_sample_name="X")
    assert not (tmp_path / "b.vcf").exists()


def test_rename_is_a_transform_of_a_variant_chain(tmp_path):
    truth = DATA / "vcf_writer" / "truth.vcf"
    run = bm.chain(truth, [bm.step("rename_sample_in_vcf", new_sample_name="X")],
                   output=tmp_path / "r.vcf")
    assert [(s.verb, s.role, s.status) for s in run.stages][0] == (
        "rename-sample-in-vcf", "transform", "ok")
    assert (tmp_path / "r.vcf").read_text().count("\tX\n") == 1


def test_update_vcf_sequence_dictionary_takes_the_dictionary_lines(tmp_path):
    rows = bm.update_vcf_sequence_dictionary(
        CALLS, output=tmp_path / "u.vcf", sequence_dictionary=DATA / "vcf_tools" / "updated.dict")
    assert rows == [{"records": len(records(CALLS))}]
    contigs = [line for line in (tmp_path / "u.vcf").read_text().splitlines()
               if line.startswith("##contig")]
    assert [c.split(",")[0] for c in contigs] == [
        "##contig=<ID=c1", "##contig=<ID=c2", "##contig=<ID=c3", "##contig=<ID=c4"]
    assert "length=6000" in contigs[0]
    assert not (tmp_path / "u.vcf.idx").exists()


def test_filter_vcf_sets_filters_and_writes_an_index(tmp_path):
    edges = DATA / "vcf_tools" / "filter_edges.vcf"
    rows = bm.filter_vcf(edges, output=tmp_path / "f.vcf.gz", min_gq=10)
    assert rows == [{"records": len(records(edges))}]
    filters = {line.split("\t")[6] for line in records(tmp_path / "f.vcf.gz")}
    assert "AllGtsFiltered" in filters
    assert (tmp_path / "f.vcf.gz.tbi").exists()
    # JAVASCRIPT_FILE is rejected (D16): no JavaScript filter runs.
    with pytest.raises(bm.UsageError, match="JAVASCRIPT_FILE"):
        bm.filter_vcf(edges, output=tmp_path / "j.vcf", javascript_file="x.js")


def test_fix_vcf_header_adds_the_missing_lines(tmp_path):
    fix = DATA / "vcf_tools" / "fix_header.vcf"
    rows = bm.fix_vcf_header(fix, output=tmp_path / "x.vcf")
    assert rows == [{"records": len(records(fix))}]
    text = (tmp_path / "x.vcf").read_text()
    assert "##INFO=<ID=NEWK," in text and "added by Picard's FixVCFHeader" in text
    assert (tmp_path / "x.vcf.idx").exists()


def test_gather_vcfs_writes_every_input_in_order(tmp_path):
    shards = [DATA / "vcf_gather" / name for name in ("c1.vcf", "c2.vcf")]
    rows = bm.gather_vcfs([str(s) for s in shards], output=tmp_path / "g.vcf")
    assert rows == []
    assert records(tmp_path / "g.vcf") == records(shards[0]) + records(shards[1])
    assert (tmp_path / "g.vcf.idx").exists()
    with pytest.raises(bm.UsageError, match="several VCFs"):
        bm.chain(shards[0], ["gather_vcfs"], output=tmp_path / "x")


def positions(path):
    return [(line.split("\t")[0], int(line.split("\t")[1])) for line in records(path)]


def test_sort_vcf_sorts_and_is_a_transform_of_a_variant_chain(tmp_path):
    shuffled = DATA / "vcf_sort" / "shuffled.vcf"
    rows = bm.sort_vcf([str(shuffled)], output=tmp_path / "s.vcf.gz")
    assert rows == []
    got = positions(tmp_path / "s.vcf.gz")
    assert len(got) == len(records(shuffled)) == 300
    contigs = [c for c, _ in got]
    order = list(dict.fromkeys(contigs))
    assert got == sorted(got, key=lambda p: (order.index(p[0]), p[1]))
    assert (tmp_path / "s.vcf.gz.tbi").exists()
    run = bm.chain(shuffled, [bm.step("sort_vcf"), bm.step("write", output=str(tmp_path / "c.vcf.gz"))],
                   output=tmp_path / "r")
    assert [(s.verb, s.role, s.status) for s in run.stages][0] == ("sort-vcf", "transform", "ok")
    assert records(tmp_path / "c.vcf.gz") == records(tmp_path / "s.vcf.gz")


def test_merge_vcfs_merges_by_place_and_is_no_step(tmp_path):
    shards = [DATA / "vcf_gather" / name for name in ("c2.vcf", "c1.vcf")]
    rows = bm.merge_vcfs([str(s) for s in shards], output=tmp_path / "m.vcf")
    assert rows == []
    assert records(tmp_path / "m.vcf") == records(shards[1]) + records(shards[0])
    assert (tmp_path / "m.vcf.idx").exists()
    with pytest.raises(bm.UsageError, match="several VCFs"):
        bm.chain(shards[0], ["merge_vcfs"], output=tmp_path / "x")


def test_find_mendelian_violations_rows_and_tap(tmp_path):
    trio = DATA / "mendelian" / "trio.vcf.gz"
    ped = DATA / "mendelian" / "present.ped"
    rows = bm.find_mendelian_violations(trio, trios=ped, output=tmp_path / "mv.txt")
    assert [(r["FAMILY_ID"], r["OFFSPRING"], r["TOTAL_MENDELIAN_VIOLATIONS"]) for r in rows] == [
        ("F2", "sib1", 1), ("F1", "kid", 46), ("F2", "sib2", 11)]
    run = bm.chain(trio, [bm.step("find_mendelian_violations", trios=str(ped))],
                   output=tmp_path / "r")
    assert [(s.verb, s.role, s.status) for s in run.stages] == [
        ("find-mendelian-violations", "tap", "ok")]
    with pytest.raises(bm.UsageError, match="VCF_DIR|vcf-dir"):
        bm.chain(trio, [bm.step("find_mendelian_violations", trios=str(ped),
                                vcf_dir=str(tmp_path))], output=tmp_path / "y")


def test_combine_genotyping_array_vcfs_pools_the_samples(tmp_path):
    wells = [DATA / "vcf_combine" / name for name in ("well_0.vcf.gz", "well_1.vcf.gz")]
    rows = bm.combine_genotyping_array_vcfs([str(w) for w in wells], output=tmp_path / "c.vcf.gz")
    assert rows == []
    assert len(records(tmp_path / "c.vcf.gz")) == len(records(wells[0]))
    assert (tmp_path / "c.vcf.gz.tbi").exists()
    with pytest.raises(bm.UsageError):
        bm.chain(wells[0], ["combine_genotyping_array_vcfs"], output=tmp_path / "x")


def test_merge_ped_into_vcf_sets_the_zcall_genotypes(tmp_path):
    z = DATA / "zcall"
    rows = bm.merge_ped_into_vcf(z / "sample.vcf", z / "z.ped", z / "z.map", z / "z.thresholds",
                                 "1.0", tmp_path / "z.vcf.gz")
    text = records(tmp_path / "z.vcf.gz")
    assert rows == [{"records": len(text)}] and len(text) == len(records(z / "sample.vcf"))
    assert all("GTA" in line.split("\t")[8] for line in text)
    with pytest.raises(bm.BammetricsError, match="IllegalArgument|allele"):
        bm.merge_ped_into_vcf(z / "sample.vcf", z / "bad.ped", z / "z.map", z / "z.thresholds",
                              "1.0", tmp_path / "bad.vcf")
    assert not (tmp_path / "bad.vcf").exists()
