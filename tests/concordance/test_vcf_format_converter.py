"""VcfFormatConverter against Picard 3.5.0 (htsjdk 5.0.0), wave W20.

Truth is Picard's own run of the same command on the same input. Outputs by name:

- `.bcf`: every byte equal (BCF 2.1 is uncompressed and deterministic); its `.bcf.idx` by
  compare_idx (URI, size and time masked).
- `.vcf`: compare_vcf's rule with the header rule of vcf_headers.json, every record line;
  its `.vcf.idx` by compare_idx.
- `.vcf.gz`, `.bcf.gz` (both BGZF VCF text, as htsjdk names them): the inflated text by the
  same rule; the `.tbi` exists and answers every tabix query as Picard's does.

Inputs: every VCF of variant_vcfs.py and the corner file (plain and gzip), and every BCF
of tests/data/bcf (Picard's own files, the byte edits and the files it refuses). Where
Picard fails, bammetrics fails and leaves no file. Departure (docs/07 R2): a file named
`.bcf` that holds VCF text is read as text by bammetrics, which Picard's BCF2Codec fails on;
it is not run here.
"""
import shutil
from pathlib import Path

import pytest

from compare import compare_idx, vcf_lines
from conftest import RESULTS
from test_vcf_writer import contigs_of, tabix_regions
from vcf_tool_cases import INPUTS, compare_files, corpus, ours, picard

TOOL = "VcfFormatConverter"
REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "data" / "bcf"
BCFS = sorted(p.name for p in FIXTURES.glob("*.bcf"))


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return corpus(tmp_path_factory.mktemp("vcf_format_converter"))


def run(source, tmp, suffix, *args):
    """Both faces on `source` into `picard<suffix>` and `ours<suffix>`."""
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp / f"{side}{suffix}"
        sides[side] = (tool(TOOL, f"I={source}", f"O={out}", *args), out)
    return sides


def same_index(label, picard_out, our_out):
    """The index each side wrote beside its output: a `.tbi` that answers every tabix
    query alike, or a tribble `.idx` equal with its URI, size and time masked."""
    suffix = ".tbi" if str(our_out).endswith(".gz") else ".idx"
    p, o = Path(f"{picard_out}{suffix}"), Path(f"{our_out}{suffix}")
    assert p.exists() == o.exists(), f"{label}: index files differ: {p.exists()} / {o.exists()}"
    if not p.exists():
        return
    if suffix == ".idx":
        problems = compare_idx(p, o)
        assert not problems, f"{label}: {problems}"
    elif shutil.which("tabix"):
        contigs = contigs_of(vcf_lines(our_out))
        assert tabix_regions(picard_out, contigs) == tabix_regions(our_out, contigs), label


def assert_equal(sides, label):
    """Both fail (bammetrics leaving no file) or both write the same file and index.
    Returns the bytes written, 0 when both fail."""
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-600:]}"
        assert not oout.exists(), f"{label}: bammetrics left {oout.name}"
        assert not list(oout.parent.glob(f"{oout.name}.*")), f"{label}: bammetrics left an index"
        return 0
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    name = str(oout)
    if name.endswith(".bcf"):
        a, b = pout.read_bytes(), oout.read_bytes()
        at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        assert a == b, f"{label}: BCF bytes differ at {at} (Picard {len(a)}, ours {len(b)})"
    else:
        problems = compare_files([(pout, oout)])
        assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    same_index(label, pout, oout)
    assert not list(oout.parent.glob("*.md5")), f"{label}: no .md5"
    return oout.stat().st_size


def record(label, size):
    RESULTS.append((f"{TOOL} {label}", size, size, "every byte or line equal" if size else "both fail"))


@pytest.mark.parametrize("name", INPUTS)
def test_vcf_to_bcf(data, tmp_path, name):
    source = data / name
    has_contigs = any(l.startswith("##contig") for l in vcf_lines(source))
    args = ["REQUIRE_INDEX=false"] + ([] if has_contigs else ["CREATE_INDEX=false"])
    size = assert_equal(run(source, tmp_path, ".bcf", *args), f"{name} -> bcf")
    record(f"{name} -> .bcf", size)


# Picard's BCF writer stores an AD column one value wide for the ragged AD of the liftover
# fixtures, which its own decoder then cannot read. BCF to BCF Picard copies the genotype block
# undecoded (htsjdk's genotypes are lazy) and succeeds; bammetrics decodes each record's
# genotypes as it reads it and fails with htsjdk's decoder sentence, as Picard does for text
# output (docs/07 deviation of W20 task 4).
LAZY_GENOTYPES = ["liftover_calls.bcf", "liftover_missing.bcf"]


@pytest.mark.parametrize("name", [n for n in BCFS if n not in LAZY_GENOTYPES])
def test_bcf_to_bcf(tmp_path, name):
    size = assert_equal(run(FIXTURES / name, tmp_path, ".bcf", "REQUIRE_INDEX=false"),
                        f"{name} -> bcf")
    record(f"{name} -> .bcf", size)


@pytest.mark.parametrize("name", BCFS)
def test_bcf_to_vcf(tmp_path, name):
    size = assert_equal(run(FIXTURES / name, tmp_path, ".vcf", "REQUIRE_INDEX=false"),
                        f"{name} -> vcf")
    record(f"{name} -> .vcf", size)


@pytest.mark.parametrize("suffix", [".vcf.gz", ".bcf.gz"])
@pytest.mark.parametrize("name", ["calls.bcf", "types.bcf", "many_samples.bcf", "qd.bcf",
                                  "calls.vcf", "types.vcf"])
def test_block_compressed_outputs(tmp_path, name, suffix):
    """`x.bcf.gz` is BGZF VCF text, as htsjdk names the output by its block-compressed
    suffix before it looks for `.bcf`."""
    size = assert_equal(run(FIXTURES / name, tmp_path, suffix, "REQUIRE_INDEX=false"),
                        f"{name} -> {suffix}")
    assert size, f"{name}: Picard failed"
    record(f"{name} -> {suffix}", size)


@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz", ".bcf"])
@pytest.mark.parametrize("args", [
    ["CREATE_INDEX=false"], ["CREATE_MD5_FILE=true"], ["COMPRESSION_LEVEL=0"],
    ["COMPRESSION_LEVEL=9"], ["VALIDATION_STRINGENCY=SILENT"], ["MAX_RECORDS_IN_RAM=5"],
], ids=lambda a: a[0])
def test_options(tmp_path, suffix, args):
    """CREATE_INDEX=false writes none; CREATE_MD5_FILE writes no .md5 (htsjdk's builder takes
    Defaults.CREATE_MD5); the level changes the BGZF blocks only."""
    sides = run(FIXTURES / "calls.bcf", tmp_path, suffix, "REQUIRE_INDEX=false", *args)
    size = assert_equal(sides, f"{' '.join(args)} {suffix}")
    assert size
    if args == ["CREATE_INDEX=false"]:
        assert not list(tmp_path.glob("ours*.idx")) and not list(tmp_path.glob("ours*.tbi"))
    record(f"{' '.join(args)} -> {suffix}", size)


@pytest.mark.parametrize("name", ["calls", "truth", "types", "dense", "many_samples"])
@pytest.mark.parametrize("suffix", [".vcf", ".vcf.gz", ".bcf"])
def test_require_index_with_an_index(tmp_path, name, suffix):
    """REQUIRE_INDEX left at its default on a BCF with its `.bcf.idx` beside it."""
    for part in (".bcf", ".bcf.idx"):
        shutil.copy(FIXTURES / f"{name}{part}", tmp_path / f"{name}{part}")
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = tmp_path / f"{side}{suffix}"
        sides[side] = (tool(TOOL, f"I={tmp_path / (name + '.bcf')}", f"O={out}"), out)
    size = assert_equal(sides, f"{name} default index {suffix}")
    assert size, f"{name}: Picard failed"
    record(f"{name}.bcf with its index -> {suffix}", size)


def indexed_copies(data, tmp_path):
    """One input per index rule in `tmp_path`: a VCF with only an `.idx`, a bgzip VCF with only
    a `.tbi`, only an `.idx`, a BCF with an `.idx`, with only a `.tbi`, and with none."""
    source = data / "calls3.vcf"
    gz = data / "calls3.vcf.gz"
    cases = {}
    cases["vcf_idx"] = tmp_path / "vcf_idx.vcf"
    shutil.copy(source, cases["vcf_idx"])
    shutil.copy(REPO / "tests/data/vcf_tools/idx/calls.vcf.idx", f"{cases['vcf_idx']}.idx")
    cases["vcf_none"] = tmp_path / "vcf_none.vcf"
    shutil.copy(source, cases["vcf_none"])
    cases["vcf_tbi_only"] = tmp_path / "vcf_tbi_only.vcf"
    shutil.copy(source, cases["vcf_tbi_only"])
    shutil.copy(f"{gz}.tbi", f"{cases['vcf_tbi_only']}.tbi")
    cases["gz_tbi"] = tmp_path / "gz_tbi.vcf.gz"
    shutil.copy(gz, cases["gz_tbi"])
    shutil.copy(f"{gz}.tbi", f"{cases['gz_tbi']}.tbi")
    cases["gz_none"] = tmp_path / "gz_none.vcf.gz"
    shutil.copy(gz, cases["gz_none"])
    cases["gz_idx_only"] = tmp_path / "gz_idx_only.vcf.gz"
    shutil.copy(gz, cases["gz_idx_only"])
    shutil.copy(REPO / "tests/data/vcf_tools/idx/calls.vcf.idx", f"{cases['gz_idx_only']}.idx")
    cases["bcf_none"] = tmp_path / "bcf_none.bcf"
    shutil.copy(FIXTURES / "truth.bcf", cases["bcf_none"])
    cases["bcf_tbi_only"] = tmp_path / "bcf_tbi_only.bcf"
    shutil.copy(FIXTURES / "truth.bcf", cases["bcf_tbi_only"])
    shutil.copy(f"{gz}.tbi", f"{cases['bcf_tbi_only']}.tbi")
    cases["bcf_idx"] = tmp_path / "bcf_idx.bcf"
    shutil.copy(FIXTURES / "truth.bcf", cases["bcf_idx"])
    shutil.copy(FIXTURES / "truth.bcf.idx", f"{cases['bcf_idx']}.idx")
    return cases


@pytest.mark.parametrize("case", ["vcf_idx", "vcf_none", "vcf_tbi_only", "gz_tbi", "gz_none",
                                  "gz_idx_only", "bcf_none", "bcf_tbi_only", "bcf_idx"])
def test_require_index_by_file_name(data, tmp_path, case):
    """REQUIRE_INDEX (default true) is the existence of `X.idx`, or of `X.tbi` beside a
    block-compressed name: the same inputs pass and fail in both tools. The index is not
    read."""
    source = indexed_copies(data, tmp_path)[case]
    work = tmp_path / "out"
    work.mkdir()
    sides = {}
    for side, tool in (("picard", picard), ("ours", ours)):
        out = work / f"{side}.vcf"
        sides[side] = (tool(TOOL, f"I={source}", f"O={out}", "CREATE_INDEX=false"), out)
    p, o = sides["picard"][0], sides["ours"][0]
    assert (p.returncode == 0) == (o.returncode == 0), (
        f"{case}: Picard {p.returncode}, ours {o.returncode}:\n{o.stderr}")
    if p.returncode != 0:
        assert "An index is required, but none found with file ending .idx" in o.stderr
        assert not sides["ours"][1].exists()
    else:
        assert_equal(sides, case)
    record(f"REQUIRE_INDEX {case}", 1)


ERRORS = {
    "bad_name_txt": (".txt", "calls.bcf", []),
    "bad_name_upper": (".VCF", "calls.bcf", []),
    "bad_name_tbi": (".vcf.gz.tbi", "calls.bcf", []),
    "bad_name_bare": ("", "calls.bcf", []),
    "missing_input": (".bcf", "no_such.bcf", []),
    "no_contigs_vcf": (".bcf", "calls.vcf", []),
    "no_contigs_gz": (".vcf.gz", "calls.vcf", []),
    "index_required_input": (".bcf", "calls.vcf", ["__index__"]),
}


@pytest.mark.parametrize("case", list(ERRORS))
def test_error_parity(data, tmp_path, case):
    suffix, name, flags = ERRORS[case]
    source = FIXTURES / name
    if case.startswith("no_contigs"):
        source = tmp_path / "nocontigs.vcf"
        body = (data / "calls3.vcf").read_text().splitlines()
        source.write_text("\n".join(l for l in body if not l.startswith("##contig")) + "\n")
    args = [] if "__index__" in flags else ["REQUIRE_INDEX=false"]
    sides = run(source, tmp_path, suffix, *args)
    assert sides["picard"][0].returncode != 0, f"{case}: Picard succeeded"
    assert assert_equal(sides, case) == 0
    record(f"error {case}", 0)


def test_the_input_is_not_the_output(tmp_path):
    """Bammetrics alone refuses an output that names its input and leaves the input whole."""
    work = tmp_path / "x.bcf"
    shutil.copy(FIXTURES / "calls.bcf", work)
    before = work.read_bytes()
    done = ours(TOOL, f"I={work}", f"O={work}", "REQUIRE_INDEX=false")
    assert done.returncode != 0
    assert work.read_bytes() == before


def test_a_failed_run_keeps_an_earlier_output(tmp_path):
    """A run that fails leaves an earlier OUTPUT whole (Picard leaves a partial file)."""
    out = tmp_path / "keep.bcf"
    out.write_bytes(b"earlier")
    done = ours(TOOL, f"I={FIXTURES / 'ploidy0.bcf'}", f"O={tmp_path / 'p.vcf'}",
                "REQUIRE_INDEX=false")
    assert done.returncode != 0 and not (tmp_path / "p.vcf").exists()
    bad = ours(TOOL, f"I={FIXTURES / 'cut_site.bcf'}", f"O={out}", "REQUIRE_INDEX=false")
    assert bad.returncode != 0
    assert out.read_bytes() == b"earlier"


@pytest.mark.parametrize("name", LAZY_GENOTYPES)
def test_lazy_genotypes_are_decoded_here(tmp_path, name):
    """Pins the deviation: Picard copies the file, bammetrics fails as Picard's text output
    does and leaves no file."""
    sides = run(FIXTURES / name, tmp_path, ".bcf", "REQUIRE_INDEX=false")
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    assert p.returncode == 0 and pout.read_bytes() == (FIXTURES / name).read_bytes()
    assert o.returncode != 0 and not oout.exists()
    assert "BCF2Decoder.decodeTypedValue()" in o.stderr
    text = run(FIXTURES / name, tmp_path, ".vcf", "REQUIRE_INDEX=false")
    assert text["picard"][0].returncode != 0 and text["ours"][0].returncode != 0
