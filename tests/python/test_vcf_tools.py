"""The VCF tools of waves W16 and W17 from Python: the registry functions, their rows,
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
