"""BCF input for every VCF tool (wave W20), against Picard 3.5.0 (htsjdk 5.0.0).

Each tool of the W20 inventory reads a BCF Picard VcfFormatConverter wrote: the
committed fixtures of tests/data/bcf, or a BCF converted here from the tool's own
inputs. Both tools run with the same arguments into a directory each, and every file
Picard writes is compared with bammetrics' file of the same name:

- a VCF (`.vcf`, `.vcf.gz`): compare_vcf's rule with the header rule of vcf_headers.json;
- a BCF: the header text by the same rule, the record bytes after the header equal;
- a tribble `.idx`: compare_idx (URI, size and time masked); a `.tbi` only exists;
- an interval list: every byte;
- anything else: a metrics file, compared as compare_metrics compares it.

Where Picard fails, bammetrics fails and leaves no file. Every writing tool also writes
one `.bcf` OUTPUT from a BCF. MakeVcfSampleNameMap fails on a BCF in both (Picard reads
its inputs with VCFCodec). FilterVcf `MIN_QD=2` on `qd.bcf` sees the stored float
1.99999988, not the printed `2.00` (trap 3).
"""
import os
import re
import shutil
import struct
import subprocess
from pathlib import Path

import pytest

import mendelian_vcfs
import zcall_inputs
from cases import BAMMETRICS
from combine_arrays_inputs import build as build_arrays
from compare import compare_bam, compare_idx, compare_metrics, diff_metrics_files
from conftest import RESULTS
from liftover_vcfs import build_all as build_liftover
from run_picard import picard_env
from test_oxog_metrics import write_dbsnp
from test_vcf_writer import header_rule
from vcf_tool_cases import compare_files

REPO = Path(__file__).resolve().parents[2]
TRACE = re.compile(r"^([A-Za-z_][\w.]*(?:Exception|Error)(?:\$\w+)?)(?:: (.*))?$", re.M)
# Picard reads the AM and PM markers of the arrays header dates in an en_US JVM.
US = "-Duser.language=en -Duser.country=US"
# Picard's default stringency refuses the foundation corpus.
SILENT = "VALIDATION_STRINGENCY=SILENT"
# Genotype qualities over 99: the BCF stores them, its printed line caps them at 99.
HIGH_GQ = """##fileformat=VCFv4.2
##contig=<ID=c1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
c1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:150:30
c1\t20\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:110:30
c1\t30\t.\tA\tT\t50\tPASS\t.\tGT:GQ:DP\t1/1:99:30
c1\t40\t.\tA\tT\t50\tPASS\t.\tGT:GQ:DP\t1/1:2000:30
"""


@pytest.fixture(autouse=True)
def us_locale(monkeypatch):
    opts = os.environ.get("JAVA_OPTS", "-Xmx8g")
    monkeypatch.setenv("JAVA_OPTS", f"{opts} {US}")
FIXTURES = REPO / "tests" / "data" / "bcf"


def picard_bcf(vcf, bcf, index=True):
    """Picard VcfFormatConverter of `vcf` into `bcf` (with its `.bcf.idx` when `index`
    and the VCF has contig lines). Returns `bcf`."""
    for create in ((True, False) if index else (False,)):
        done = subprocess.run(["picard", "VcfFormatConverter", f"I={vcf}", f"O={bcf}",
                               "REQUIRE_INDEX=false", f"CREATE_INDEX={str(create).lower()}",
                               "QUIET=true", "VERBOSITY=ERROR"],
                              env=picard_env(), capture_output=True, text=True)
        if done.returncode == 0:
            return bcf
    raise AssertionError(f"Picard could not convert {vcf}:\n{done.stderr[-1500:]}")


def without_info_on_no_alt(vcf, out):
    """`vcf` with the INFO of each record without an alternate allele dropped: htsjdk's
    BCF writer refuses an `A` field there (`Discordant field size`)."""
    lines = []
    for line in Path(vcf).read_text().splitlines():
        fields = line.split("\t")
        if not line.startswith("#") and fields[4] == ".":
            fields[7] = "."
        lines.append("\t".join(fields))
    Path(out).write_text("\n".join(lines) + "\n")
    return Path(out)


class Inputs(dict):
    """{name: path}; a `NAME.bcf` that is missing is converted by Picard on first use from
    the VCF `SOURCES` names."""

    def __init__(self, root, sources):
        super().__init__()
        self.root, self.sources = root, sources

    def __missing__(self, key):
        source = self.sources.get(key)
        if source is None:
            raise KeyError(key)
        name = key.replace("_bcf", ".bcf")
        self[key] = picard_bcf(source, self.root / name)
        return self[key]


def key_of(name):
    return name.replace(".", "_").replace("-", "_")


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """The fixture BCFs and the VCFs that become BCFs on first use."""
    root = tmp_path_factory.mktemp("bcf_inputs")
    sources = {}
    mendel = Path(mendelian_vcfs.build(root / "mendel")["trio.vcf"]).parent
    sources["trio_bcf"] = without_info_on_no_alt(mendel / "trio.vcf", root / "trio_clean.vcf")
    arrays = build_arrays(root / "arrays")
    for name in ("two_0", "two_1"):
        sources[f"{name}_bcf"] = arrays[name]
    (root / "ped").mkdir()
    ped = Path(zcall_inputs.build_good(root / "ped"))
    sources["good_bcf"] = ped / "good.vcf"
    lift = build_liftover(root / "lift")
    for name in ("nosamples", "unsorted"):
        sources[f"lift_{name}_bcf"] = lift / f"{name}.vcf"
    # Frequencies whose `1 - x` prints otherwise from the stored float than from the
    # printed one (TAGS_TO_REVERSE on a swapped record).
    af = (lift / "nosamples.vcf").read_text().replace("AF=0.2", "AF=0.0005").replace(
        "AF=0.5", "AF=0.12345").replace("AF=0.1", "AF=0.99951")
    (root / "lift_af.vcf").write_text(af)
    sources["lift_af_bcf"] = root / "lift_af.vcf"
    for name in ("three_0", "three_1", "three_2"):
        sources[f"{name}_bcf"] = arrays[name]
    # The SNPs of the combine fixtures: FORMAT floats of four digits (BAF 0.0419 prints
    # 0.042) and AF thirds, which a BCF holds as floats the printed text does not give.
    for name in ("well_0", "well_1"):
        text = (REPO / "tests" / "data" / "vcf_combine" / f"{name}.vcf").read_text()
        kept = [l for l in text.splitlines() if l.startswith("#")
                or (len(l.split("\t")[3]) == 1 and len(l.split("\t")[4]) == 1)]
        (root / f"{name}_snps.vcf").write_text("\n".join(kept) + "\n")
        sources[f"{name}_snps_bcf"] = root / f"{name}_snps.vcf"
    (root / "high_gq.vcf").write_text(HIGH_GQ)
    sources["high_gq_bcf"] = root / "high_gq.vcf"
    files = Inputs(root, sources)
    files.update({key_of(p.name): p for p in FIXTURES.glob("*.bcf")})
    files["families_ped"] = mendel / "families.ped"
    for name in ("good.ped", "good.map", "good.thresholds"):
        files[key_of(name)] = ped / name
    for name in ("tgt.fa", "chain.txt"):
        files[key_of(name)] = lift / name
    # IntervalListTools reads a file named exactly `.bcf` as a VCF.
    named = root / "named"
    named.mkdir()
    shutil.copy(FIXTURES / "calls.bcf", named / ".bcf")
    files["dot_bcf"] = named / ".bcf"
    return files


def bcf_parts(path):
    """The header text of a raw BCF 2.1 and the bytes of its records."""
    data = Path(path).read_bytes()
    assert data[:5] == b"BCF\x02\x01", f"{path}: no BCF 2.1 magic"
    (length,) = struct.unpack_from("<I", data, 5)
    text = data[9:9 + length].rstrip(b"\0").decode("latin-1")
    return text.split("\n"), data[9 + length:]


def diff_file(picard, ours):
    """The differences between two files of one name, by the rule of the module doc."""
    name = picard.name
    if name.endswith((".vcf", ".vcf.gz", ".vcf.bgz")):
        return compare_files([(picard, ours)])
    if name.endswith(".bcf"):
        (p_head, p_body), (o_head, o_body) = bcf_parts(picard), bcf_parts(ours)
        problems = []
        if header_rule(p_head) != header_rule(o_head):
            problems.append(f"{name}: BCF header lines differ")
        if p_body != o_body:
            at = next((i for i, (a, b) in enumerate(zip(p_body, o_body)) if a != b),
                      min(len(p_body), len(o_body)))
            problems.append(f"{name}: BCF records differ at byte {at} "
                            f"({len(p_body)} and {len(o_body)} bytes)")
        return problems
    if name.endswith(".idx"):
        return compare_idx(picard, ours)
    if name.endswith((".tbi", ".md5")):
        return []
    if name.endswith(".interval_list"):
        # The `@PG` line holds each side's command line.
        lines = [[l for l in f.read_text().splitlines() if not l.startswith("@PG")]
                 for f in (picard, ours)]
        return [] if lines[0] == lines[1] else [f"{name}: lines differ"]
    _, problems, _ = diff_metrics_files(picard, ours)
    return [f"{name}: {p}" for p in problems]


def run_both(tool, args, tmp, data):
    """Run `tool` with `args` (`{out}` the side's directory, `{NAME}` a file of `data`)
    on both faces. Returns {side: (process, directory)}."""
    sides = {}
    for side in ("picard", "ours"):
        out = tmp / side
        out.mkdir(parents=True)
        given = [re.sub(r"\{(\w+)\}",
                        lambda m: str(out if m.group(1) == "out" else data[m.group(1)]), a)
                 for a in args]
        if side == "picard":
            done = subprocess.run(["picard", tool, *given, "QUIET=true", "VERBOSITY=ERROR"],
                                  env=picard_env(), capture_output=True, text=True)
        else:
            done = subprocess.run([str(BAMMETRICS), tool, *given], capture_output=True,
                                  text=True)
        sides[side] = (done, out)
    return sides


def compare_dirs(tool, args, tmp, data, label):
    sides = run_both(tool, args, tmp, data)
    (p, pdir), (o, odir) = sides["picard"], sides["ours"]
    # A tool that catches its exception (MergePedIntoVcf) prints the trace and exits 0.
    trace = TRACE.search(p.stderr)
    if p.returncode != 0 or trace:
        if trace:
            said = trace.group(0).split(": ", 1)[-1]
            assert said in o.stderr, f"{label}: {trace.group(0)!r} not in {o.stderr[-600:]!r}"
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-1500:]}"
        left = sorted(f.name for f in odir.iterdir())
        assert not left, f"{label}: bammetrics failed and left {left}"
        RESULTS.append((f"{tool} BCF {label}", 0, 0, "both fail"))
        return []
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr[-1500:]}"
    picard_files = sorted(f.name for f in pdir.iterdir())
    ours_files = sorted(f.name for f in odir.iterdir())
    assert picard_files == ours_files, f"{label}: Picard wrote {picard_files}, bammetrics {ours_files}"
    problems = []
    for name in picard_files:
        problems += diff_file(pdir / name, odir / name)
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    RESULTS.append((f"{tool} BCF {label}", len(picard_files), len(picard_files),
                    "every file equal"))
    return picard_files


# (tool, arguments): each case reads a BCF; the `_bcf` cases also write one.
CASES = {
    "split_types": ("SplitVcfs", ["I={types_bcf}", "SNP_OUTPUT={out}/snp.vcf",
                                  "INDEL_OUTPUT={out}/indel.vcf", "STRICT=false"]),
    "split_calls_bcf": ("SplitVcfs", ["I={calls_bcf}", "SNP_OUTPUT={out}/snp.bcf",
                                      "INDEL_OUTPUT={out}/indel.bcf", "STRICT=false"]),
    "sites_calls": ("MakeSitesOnlyVcf", ["I={calls_bcf}", "O={out}/s.vcf"]),
    "sites_u_gz": ("MakeSitesOnlyVcf", ["I={u_bcf}", "O={out}/s.vcf.gz"]),
    "sites_call_bcf": ("MakeSitesOnlyVcf", ["I={call_bcf}", "O={out}/s.bcf"]),
    "sites_ifloat_bcf": ("MakeSitesOnlyVcf", ["I={ifloat_bcf}", "O={out}/s.bcf"]),
    "rename_truth": ("RenameSampleInVcf", ["I={truth_bcf}", "NEW_SAMPLE_NAME=X",
                                           "O={out}/r.vcf"]),
    "rename_truth_bcf": ("RenameSampleInVcf", ["I={truth_bcf}", "NEW_SAMPLE_NAME=X",
                                               "O={out}/r.bcf"]),
    "update_sd_bcf": ("UpdateVcfSequenceDictionary", ["I={calls_bcf}", "SD={truth_bcf}",
                                                      "O={out}/u.vcf"]),
    "update_sd_bcf_out": ("UpdateVcfSequenceDictionary", ["I={calls_bcf}", "SD={truth_bcf}",
                                                          "O={out}/u.bcf"]),
    "filter_call": ("FilterVcf", ["I={call_bcf}", "O={out}/f.vcf"]),
    "filter_call_gq": ("FilterVcf", ["I={call_bcf}", "MIN_GQ=30", "MIN_DP=5",
                                     "O={out}/f.vcf"]),
    "filter_qd": ("FilterVcf", ["I={qd_bcf}", "MIN_QD=2", "O={out}/f.vcf"]),
    "filter_qd_fs": ("FilterVcf", ["I={qd_bcf}", "MIN_QD=2", "MAX_FS=1.5", "O={out}/f.vcf"]),
    "filter_call_bcf": ("FilterVcf", ["I={call_bcf}", "O={out}/f.bcf"]),
    "fix_header": ("FixVcfHeader", ["I={calls_bcf}", "O={out}/h.vcf"]),
    "fix_header_header": ("FixVcfHeader", ["I={calls_bcf}", "HEADER={calls_bcf}",
                                           "O={out}/h.vcf"]),
    "fix_header_bcf": ("FixVcfHeader", ["I={calls_bcf}", "O={out}/h.bcf"]),
    "gather": ("GatherVcfs", ["I={calls_bcf}", "O={out}/g.vcf"]),
    "gather_bcf": ("GatherVcfs", ["I={calls_bcf}", "O={out}/g.bcf"]),
    "sort_ooo": ("SortVcf", ["I={ooo_bcf}", "O={out}/s.vcf"]),
    "sort_ooo_bcf": ("SortVcf", ["I={ooo_bcf}", "O={out}/s.bcf"]),
    # Floats the printed line does not give back (QD 1.99999988 prints 2.00): Picard's
    # VariantContext keeps them to the BCF writer, unless its sort spills them as text.
    "sort_qd_bcf": ("SortVcf", ["I={qd_bcf}", "O={out}/s.bcf"]),
    "sort_qd_spilled_bcf": ("SortVcf", ["I={qd_bcf}", "MAX_RECORDS_IN_RAM=1",
                                        "O={out}/s.bcf"]),
    "merge_qd_bcf": ("MergeVcfs", ["I={qd_bcf}", "O={out}/m.bcf"]),
    "liftover_af_bcf": ("LiftoverVcf", ["I={lift_af_bcf}", "O={out}/l.bcf",
                                        "REJECT={out}/r.bcf", "C={chain_txt}",
                                        "R={tgt_fa}"]),
    "liftover_af_unsorted_bcf": ("LiftoverVcf", ["I={lift_af_bcf}", "O={out}/l.bcf",
                                                 "REJECT={out}/r.bcf", "C={chain_txt}",
                                                 "R={tgt_fa}", "DISABLE_SORT=true",
                                                 "CREATE_INDEX=false"]),
    "combine_floats_bcf": ("CombineGenotypingArrayVcfs", ["I={well_0_snps_bcf}",
                                                          "I={well_1_snps_bcf}",
                                                          "O={out}/c.bcf"]),
    "merge": ("MergeVcfs", ["I={calls_bcf}", "O={out}/m.vcf"]),
    "merge_bcf": ("MergeVcfs", ["I={calls_bcf}", "O={out}/m.bcf"]),
    "liftover_nosamples": ("LiftoverVcf", ["I={lift_nosamples_bcf}", "O={out}/l.vcf",
                                           "REJECT={out}/r.vcf", "C={chain_txt}",
                                           "R={tgt_fa}"]),
    "liftover_unsorted": ("LiftoverVcf", ["I={lift_unsorted_bcf}", "O={out}/l.vcf",
                                          "REJECT={out}/r.vcf", "C={chain_txt}",
                                          "R={tgt_fa}"]),
    "liftover_af": ("LiftoverVcf", ["I={lift_af_bcf}", "O={out}/l.vcf", "REJECT={out}/r.vcf",
                                    "C={chain_txt}", "R={tgt_fa}",
                                    "RECOVER_SWAPPED_REF_ALT=true"]),
    "liftover_bcf": ("LiftoverVcf", ["I={lift_unsorted_bcf}", "O={out}/l.bcf",
                                     "REJECT={out}/r.bcf", "C={chain_txt}", "R={tgt_fa}"]),
    "mendelian": ("FindMendelianViolations", ["I={trio_bcf}", "TRIOS={families_ped}",
                                              "O={out}/metrics.txt"]),
    "combine": ("CombineGenotypingArrayVcfs", ["I={two_0_bcf}", "I={two_1_bcf}",
                                               "O={out}/c.vcf"]),
    "combine_bcf": ("CombineGenotypingArrayVcfs", ["I={three_0_bcf}", "I={three_1_bcf}",
                                                   "I={three_2_bcf}", "O={out}/c.bcf"]),
    "ped": ("MergePedIntoVcf", ["ORIGINAL_VCF={good_bcf}", "PED_FILE={good_ped}",
                                "MAP_FILE={good_map}", "ZCALL_THRESHOLDS_FILE={good_thresholds}",
                                "ZCALL_VERSION=1.0", "O={out}/p.vcf"]),
    "ped_bcf": ("MergePedIntoVcf", ["ORIGINAL_VCF={good_bcf}", "PED_FILE={good_ped}",
                                    "MAP_FILE={good_map}",
                                    "ZCALL_THRESHOLDS_FILE={good_thresholds}",
                                    "ZCALL_VERSION=1.0", "O={out}/p.bcf"]),
    "calling_metrics": ("CollectVariantCallingMetrics", ["I={calls_bcf}", "DBSNP={dbsnp_bcf}",
                                                         "O={out}/m"]),
    "concordance": ("GenotypeConcordance", ["TRUTH_VCF={truth_bcf}", "CALL_VCF={call_bcf}",
                                            "CALL_SAMPLE=C", "O={out}/gc"]),
    "concordance_gq": ("GenotypeConcordance", ["TRUTH_VCF={truth_bcf}", "CALL_VCF={call_bcf}",
                                               "CALL_SAMPLE=C", "MIN_GQ=40", "O={out}/gc"]),
    "concordance_high_gq": ("GenotypeConcordance", ["TRUTH_VCF={high_gq_bcf}",
                                                    "CALL_VCF={high_gq_bcf}", "MIN_GQ=120",
                                                    "O={out}/gc"]),
    "filter_high_gq": ("FilterVcf", ["I={high_gq_bcf}", "MIN_GQ=120", "O={out}/f.vcf"]),
    "filter_high_gq_bcf": ("FilterVcf", ["I={high_gq_bcf}", "MIN_GQ=120", "O={out}/f.bcf"]),
    "arrays_metrics": ("CollectArraysVariantCallingMetrics", ["I={arrays_bcf}",
                                                              "DBSNP={arrays_dbsnp_bcf}",
                                                              "O={out}/a"]),
    "vcf_to_interval_list": ("VcfToIntervalList", ["I={calls_bcf}", "O={out}/v.interval_list"]),
    "interval_list_tools": ("IntervalListTools", ["I={dot_bcf}", "O={out}/i.interval_list"]),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_tool_reads_a_bcf(data, tmp_path, case):
    tool, args = CASES[case]
    compare_dirs(tool, args, tmp_path, data, case)


def test_combine_two_into_a_bcf(data, tmp_path):
    """Picard's BCF writer cannot place a later input's genotype allele of more than one
    base in a biallelic record (`Couldn't find allele offset`): both fail."""
    compare_dirs("CombineGenotypingArrayVcfs", ["I={two_0_bcf}", "I={two_1_bcf}",
                                                "O={out}/c.bcf"], tmp_path, data, "two to bcf")


def test_filter_qd_sees_the_stored_float(data, tmp_path):
    """`QD=1.9999999` stored as f32 1.99999988 is under `MIN_QD=2` in both tools: the
    record is `LowQD`, where the printed `QD=2.00` would pass."""
    compare_dirs("FilterVcf", ["I={qd_bcf}", "MIN_QD=2", "O={out}/f.vcf"], tmp_path, data,
                 "qd trap 3")
    lines = [l for l in (tmp_path / "ours" / "f.vcf").read_text().splitlines()
             if not l.startswith("#")]
    assert any("LowQD" in l.split("\t")[6] for l in lines), lines


def test_make_vcf_sample_name_map_fails_on_a_bcf(data, tmp_path):
    """Picard reads every input with VCFCodec: a BCF has no `#CHROM` line to it."""
    sides = run_both("MakeVcfSampleNameMap", ["INPUT={truth_bcf}", "OUTPUT={out}/map.txt"],
                     tmp_path, data)
    (p, _), (o, odir) = sides["picard"], sides["ours"]
    assert p.returncode == 1 and o.returncode == 1, (p.returncode, o.stderr)
    said = "We never saw the required CHROM header line (starting with one #)"
    assert said in p.stderr and said in o.stderr, o.stderr
    assert "Failed to create reader from file://" in o.stderr, o.stderr
    assert not list(odir.iterdir())


def test_reorder_sam_takes_a_bcf_dictionary(corpus, data, tmp_path):
    """ReorderSam `SEQUENCE_DICTIONARY` as a BCF: its `##contig` lines, reversed."""
    contigs = []
    for line in (corpus / "ref.fa.fai").read_text().splitlines():
        name, length = line.split("\t")[:2]
        contigs.append((name, length))
    vcf = tmp_path / "kinds.vcf"
    vcf.write_text("\n".join(["##fileformat=VCFv4.2",
                              *(f"##contig=<ID={n},length={ln}>" for n, ln in contigs[::-1]),
                              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]) + "\n")
    bcf = picard_bcf(vcf, tmp_path / "kinds.bcf", index=False)
    compare_bam("ReorderSam", corpus / "corpus.bam", [SILENT, f"SD={bcf}"], workdir=tmp_path,
                label="SD as BCF")


def test_oxog_takes_a_bcf_db_snp(corpus, tmp_path):
    """CollectOxoGMetrics `DB_SNP` as a BCF."""
    vcf = write_dbsnp(corpus / "ref.fa", tmp_path / "dbsnp.vcf")
    bcf = picard_bcf(vcf, tmp_path / "dbsnp.bcf")
    compare_metrics("CollectOxoGMetrics", corpus / "corpus.bam",
                    [SILENT, f"R={corpus / 'ref.fa'}", f"DB_SNP={bcf}"], workdir=tmp_path,
                    expect_file=True)
