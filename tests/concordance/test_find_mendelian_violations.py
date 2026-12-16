"""FindMendelianViolations against Picard 3.5.0.

Truth: the metrics file after the StringHeader lines, byte for byte, on the inputs of
mendelian_vcfs.py with every option; the VCF_DIR files with compare_vcf's rule and the
header rule of vcf_headers.json on PEDs whose every row has its three samples in the VCF
(Picard completes there). Error parity: both fail and bammetrics leaves no file.

Recorded differences (docs/07, W18 rows):
  - Picard needs an index of INPUT; bammetrics reads the file whole, so a plain VCF
    without .idx fails in Picard and gives bammetrics the rows of the indexed run.
  - VCF_DIR: Picard 3.5.0 builds a family file for every PED row and fails on a founder
    row (`BUG: VCF header has duplicate sample names`) after writing the metrics file,
    leaving an empty family file; it also writes a header-only file for a row whose
    samples the VCF lacks. bammetrics writes a file only for rows whose three samples are
    in the VCF and differ, every byte computed before the first file is written.
  - A violation with an INFO key the header lacks fails Picard's VCF_DIR writer after the
    metrics file is written; bammetrics fails before any file.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import diff_metrics_files
from conftest import RESULTS
from run_picard import picard_env
from test_vcf_writer import diff_vcf_rule
import mendelian_vcfs

TOOL = "FindMendelianViolations"
MV_TYPES = {"Diploid_Denovo", "HomVar_HomVar_Het", "HomRef_HomVar_Hom", "Hom_Het_Hom",
            "Haploid_Denovo", "Haploid_Other", "Other"}
NUMERIC = ["NUM_VARIANT_SITES", "NUM_DIPLOID_DENOVO", "NUM_HOMVAR_HOMVAR_HET",
           "NUM_HOMREF_HOMVAR_HOM", "NUM_HOM_HET_HOM", "NUM_HAPLOID_DENOVO",
           "NUM_HAPLOID_OTHER", "NUM_OTHER", "TOTAL_MENDELIAN_VIOLATIONS"]

# Picard's rows of every run both tools completed, for the distinct-value gate.
SEEN = []
# The MV values of every family VCF Picard wrote.
MV_SEEN = set()


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return Path(mendelian_vcfs.build(tmp_path_factory.mktemp("mendelian"))["trio.vcf"]).parent


def resolve(data, args):
    """`KEY=name` with `name` a file of the inputs directory becomes its path."""
    out = []
    for arg in args:
        key, _, value = arg.partition("=")
        out.append(f"{key}={data / value}" if (data / value).exists() and value else arg)
    return out


def run(side, data, out, args):
    out.mkdir(parents=True, exist_ok=True)
    full = [*resolve(data, args), f"O={out / 'metrics.txt'}"]
    if side == "picard":
        return subprocess.run(["picard", TOOL, *full, "QUIET=true"], env=picard_env(),
                              capture_output=True, text=True)
    return subprocess.run([str(BAMMETRICS), TOOL, *full], capture_output=True, text=True)


def vcf_dir(args):
    return any(a.startswith("VCF_DIR=") for a in args)


def both(data, tmp, args, vcf_dirs=False):
    """Run both tools, each with its own VCF_DIR when `vcf_dirs`."""
    sides = {}
    for side in ("picard", "ours"):
        out = tmp / side
        extra = []
        if vcf_dirs:
            (out / "families").mkdir(parents=True, exist_ok=True)
            extra = [f"VCF_DIR={out / 'families'}"]
        sides[side] = (run(side, data, out, [*args, *extra]), out)
    return sides


def assert_metrics_equal(sides, label):
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    assert p.returncode == 0, f"{label}: Picard failed:\n{p.stderr[-2000:]}"
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr}"
    picard, problems, cells = diff_metrics_files(pout / "metrics.txt", oout / "metrics.txt")
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    SEEN.extend(picard.rows)
    return cells


def assert_families_equal(sides, label):
    """Every family VCF of both sides, by name and by the inventory's rule."""
    pdir, odir = sides["picard"][1] / "families", sides["ours"][1] / "families"
    names = sorted(p.name for p in pdir.iterdir())
    assert names == sorted(p.name for p in odir.iterdir()), label
    lines = 0
    for name in names:
        problems = diff_vcf_rule(pdir / name, odir / name)
        assert not problems, f"{label} {name}:\n  " + "\n  ".join(problems[:20])
        for line in (pdir / name).read_text().splitlines():
            if not line.startswith("#"):
                lines += 1
                MV_SEEN.update(f.split("=", 1)[1] for f in line.split("\t")[7].split(";")
                               if f.startswith("MV="))
    return names, lines


OPTIONS = [
    ["I=trio.vcf.gz", "TRIOS=families.ped"],
    ["I=trio.vcf.gz", "TRIOS=present.ped"],
    # Offspring of unknown sex are diploid on X, where a one-allele call fails.
    ["I=diploid.vcf.gz", "TRIOS=unknown.ped", "SKIP_CHROMS=MT"],
    ["I=trio.vcf.gz", "TRIOS=edge.ped"],
    ["I=trio.vcf.gz", "TRIOS=founders.ped"],
    ["I=trio.vcf.gz", "TRIOS=tab.ped", "TAB_MODE=true"],
    ["I=trio.vcf.gz", "TRIOS=collide.ped", "TAB_MODE=true"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_GQ=0"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_GQ=20"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_GQ=31"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "GQ=-1"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_DP=19"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_DP=20"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "DP=-1"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_HET_FRACTION=0"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_HET_FRACTION=0.5"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MINHET=0.31"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "SKIP_CHROMS=null"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "SKIP_CHROMS=1"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "SKIP_CHROMS=null", "SKIP_CHROMS=X"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped", "MALE_CHROMS=null"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped", "FEMALE_CHROMS=null"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped", "FEMALE_CHROMS=null", "MALE_CHROMS=X"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "PAR=null"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped", "PSEUDO_AUTOSOMAL_REGIONS=null",
     "PSEUDO_AUTOSOMAL_REGIONS=X:1-3000050"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped", "PAR=chrX:1-5000000"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "THREAD_COUNT=2"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "THREAD_COUNT=3"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "THREAD_COUNT=8"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_GQ=10", "MIN_DP=5", "MIN_HET_FRACTION=0.2"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "MIN_GQ=45", "MIN_DP=30"],
    ["I=gl.vcf.gz", "TRIOS=families.ped"],
    ["I=own_mv.vcf.gz", "TRIOS=families.ped"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped"],
    ["I=diploid.vcf.gz", "TRIOS=mixed.ped"],
    ["I=diploid.vcf.gz", "TRIOS=families.ped", "SKIP_CHROMS=null", "MIN_GQ=0", "MIN_DP=0"],
    ["I=trio.vcf.gz", "TRIOS=families.ped", "VALIDATION_STRINGENCY=LENIENT"],
]


@pytest.mark.parametrize("args", OPTIONS, ids=lambda a: " ".join(a[1:]))
def test_metrics(data, tmp_path, args):
    cells = assert_metrics_equal(both(data, tmp_path, args), " ".join(args))
    RESULTS.append((f"{TOOL} {' '.join(args)}", cells, cells, "every cell equal"))


FAMILY_OPTIONS = [
    ["I=trio.vcf.gz", "TRIOS=present.ped"],
    ["I=trio.vcf.gz", "TRIOS=present.ped", "MIN_GQ=0", "MIN_DP=0", "MIN_HET_FRACTION=0"],
    ["I=trio.vcf.gz", "TRIOS=present.ped", "SKIP_CHROMS=null", "PAR=null"],
    ["I=trio.vcf.gz", "TRIOS=collide.ped", "TAB_MODE=true"],
    ["I=diploid.vcf.gz", "TRIOS=unknown.ped", "SKIP_CHROMS=MT"],
    ["I=own_mv.vcf.gz", "TRIOS=present.ped"],
    ["I=gl.vcf.gz", "TRIOS=present.ped"],
    ["I=diploid.vcf.gz", "TRIOS=mixed.ped", "MIN_GQ=0"],
    ["I=missing_key.vcf.gz", "TRIOS=present.ped", "VALIDATION_STRINGENCY=LENIENT"],
]


@pytest.mark.parametrize("args", FAMILY_OPTIONS, ids=lambda a: " ".join(a))
def test_family_vcfs(data, tmp_path, args):
    sides = both(data, tmp_path, args, vcf_dirs=True)
    cells = assert_metrics_equal(sides, " ".join(args))
    names, lines = assert_families_equal(sides, " ".join(args))
    RESULTS.append((f"{TOOL} VCF_DIR {' '.join(args)}", cells + lines, cells + lines,
                    f"metrics and {len(names)} family VCFs equal"))


def test_row_without_samples_gets_no_family_file(data, tmp_path):
    """Picard writes a header-only F3.vcf for a trio the VCF lacks; bammetrics none."""
    sides = both(data, tmp_path, ["I=trio.vcf.gz", "TRIOS=families.ped"], vcf_dirs=True)
    assert_metrics_equal(sides, "families.ped VCF_DIR")
    pdir, odir = sides["picard"][1] / "families", sides["ours"][1] / "families"
    assert sorted(p.name for p in pdir.iterdir()) == ["F1.vcf", "F2.vcf", "F3.vcf"]
    assert sorted(p.name for p in odir.iterdir()) == ["F1.vcf", "F2.vcf"]
    for name in ("F1.vcf", "F2.vcf"):
        assert not diff_vcf_rule(pdir / name, odir / name), name
    assert not [l for l in (pdir / "F3.vcf").read_text().splitlines() if not l.startswith("#")]
    RESULTS.append((f"{TOOL} VCF_DIR with a trio the VCF lacks", 2, 2,
                    "recorded: Picard writes F3.vcf header only, bammetrics none"))


def test_founder_rows_fail_picard_vcf_dir(data, tmp_path):
    """The 3.5.0 bug of docs/04: Picard writes the metrics file, then fails on the founder
    row with an empty family file; bammetrics completes with the same metrics."""
    sides = both(data, tmp_path, ["I=trio.vcf.gz", "TRIOS=founders.ped"], vcf_dirs=True)
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    assert p.returncode != 0
    assert "duplicate sample names" in p.stderr
    assert (pout / "families" / "F1.vcf").stat().st_size == 0
    assert o.returncode == 0, o.stderr
    _, problems, cells = diff_metrics_files(pout / "metrics.txt", oout / "metrics.txt")
    assert not problems, problems
    records = [l for l in (oout / "families" / "F1.vcf").read_text().splitlines()
               if not l.startswith("#")]
    assert records, "bammetrics writes the trio's violations"
    RESULTS.append((f"{TOOL} VCF_DIR founders.ped", cells, cells,
                    "recorded: Picard fails after the metrics, bammetrics writes F1.vcf"))


def test_missing_info_key_fails_before_any_file(data, tmp_path):
    sides = both(data, tmp_path, ["I=missing_key.vcf.gz", "TRIOS=present.ped"], vcf_dirs=True)
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    assert p.returncode != 0 and "isn't defined in the VCFHeader" in p.stderr
    assert (pout / "metrics.txt").exists()
    assert o.returncode != 0
    assert "isn't defined in the VCFHeader" in o.stderr, o.stderr
    assert not (oout / "metrics.txt").exists()
    assert not list((oout / "families").iterdir())
    RESULTS.append((f"{TOOL} VCF_DIR INFO key the header lacks", 1, 1,
                    "recorded: both fail, Picard after its metrics file"))


def test_unindexed_input(data, tmp_path):
    """Picard needs an index; bammetrics reads the plain file whole and writes the rows
    of the indexed run."""
    plain = both(data, tmp_path / "plain", ["I=trio.vcf", "TRIOS=families.ped"])
    assert plain["picard"][0].returncode != 0
    assert "index" in plain["picard"][0].stderr.lower()
    indexed = both(data, tmp_path / "indexed", ["I=trio.vcf.gz", "TRIOS=families.ped"])
    _, problems, cells = diff_metrics_files(indexed["picard"][1] / "metrics.txt",
                                            plain["ours"][1] / "metrics.txt")
    assert plain["ours"][0].returncode == 0 and not problems, problems
    RESULTS.append((f"{TOOL} plain VCF without an index", cells, cells,
                    "recorded: Picard needs an index, bammetrics equals the indexed run"))


ERRORS = [
    (["I=trio.vcf.gz", "TRIOS=families.ped", "MALE_CHROMS=X"], "both male and female"),
    (["I=trio.vcf.gz", "TRIOS=families.ped", "THREAD_COUNT=0"], "must exceed 0"),
    (["I=trio.vcf.gz", "TRIOS=families.ped", "PAR=X"], "Index 1 out of bounds"),
    (["I=trio.vcf.gz", "TRIOS=families.ped", "PAR=X:5"], "Index 1 out of bounds"),
    (["I=trio.vcf.gz", "TRIOS=families.ped", "PAR=X:a-b"], 'For input string: "a"'),
    (["I=trio.vcf.gz", "TRIOS=sex_text.ped"], 'For input string: "M"'),
    (["I=trio.vcf.gz", "TRIOS=unknown.ped"], "Index 1 out of bounds for length 1"),
    (["I=no_pl.vcf.gz", "TRIOS=families.ped"], None),
    (["I=haploid_in_par.vcf.gz", "TRIOS=families.ped"], "Index 1 out of bounds for length 1"),
    (["I=short_ad.vcf.gz", "TRIOS=families.ped"], "Index 2 out of bounds for length 2"),
    (["I=no_contigs.vcf.gz", "TRIOS=families.ped"], None),
    (["I=absent.vcf.gz", "TRIOS=families.ped"], None),
    (["I=trio.vcf.gz", "TRIOS=absent.ped"], None),
    (["I=trio.vcf.gz", "TRIOS=families.ped", "VCF_DIR=absent_dir"], None),
    (["I=trio.vcf.gz", "TRIOS=families.ped", "VCF_DIR=present.ped"], None),
]


@pytest.mark.parametrize("args,message", ERRORS, ids=lambda a: " ".join(a) if isinstance(a, list) else "")
def test_error_parity(data, tmp_path, args, message):
    sides = both(data, tmp_path, args)
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    assert p.returncode != 0, f"Picard succeeded on {args}"
    assert o.returncode != 0, f"bammetrics succeeded on {args}"
    assert not (oout / "metrics.txt").exists(), "bammetrics left a metrics file"
    if message:
        assert message in p.stderr, p.stderr[-2000:]
        assert message in o.stderr, o.stderr
    RESULTS.append((f"{TOOL} error {' '.join(args)}", 1, 1, "both fail"))


def test_bammetrics_refusals(data, tmp_path):
    """No Picard: a BCF 2.2 is refused (htsjdk reads 2.1 only), an OUTPUT that is the input is refused, and a failed
    run keeps an earlier OUTPUT."""
    bcf = tmp_path / "calls.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    done = run("ours", data, tmp_path / "bcf", [f"I={bcf}", "TRIOS=families.ped"])
    assert done.returncode != 0 and "BCF" in done.stderr
    copy = tmp_path / "copy.vcf"
    copy.write_bytes((data / "trio.vcf").read_bytes())
    same = subprocess.run([str(BAMMETRICS), TOOL, f"I={copy}", f"TRIOS={data / 'families.ped'}",
                           f"O={copy}"], capture_output=True, text=True)
    assert same.returncode != 0 and "is an input" in same.stderr, same.stderr
    assert copy.read_bytes() == (data / "trio.vcf").read_bytes()
    out = tmp_path / "kept.txt"
    out.write_text("earlier\n")
    failed = subprocess.run([str(BAMMETRICS), TOOL, f"I={data / 'no_pl.vcf.gz'}",
                             f"TRIOS={data / 'families.ped'}", f"O={out}"],
                            capture_output=True, text=True)
    assert failed.returncode != 0 and out.read_text() == "earlier\n"
    families = tmp_path / "families"
    families.mkdir()
    (families / "F1.vcf").write_text("earlier\n")
    failed = subprocess.run([str(BAMMETRICS), TOOL, f"I={data / 'missing_key.vcf.gz'}",
                             f"TRIOS={data / 'present.ped'}", f"O={out}",
                             f"VCF_DIR={families}"], capture_output=True, text=True)
    assert failed.returncode != 0
    assert (families / "F1.vcf").read_text() == "earlier\n"
    assert sorted(p.name for p in families.iterdir()) == ["F1.vcf"]
    RESULTS.append((f"{TOOL} refusals", 4, 4, "bammetrics only"))


def test_values_are_distinct():
    """Three distinct values other than 0 per count column, three per text column, over
    Picard's rows; every MV type in Picard's family files."""
    assert SEEN, "run the module whole"
    for column in ["FAMILY_ID", "MOTHER", "FATHER", "OFFSPRING", "OFFSPRING_SEX"]:
        values = {row[column] for row in SEEN}
        assert len(values) >= 3, f"{column}: {values}"
    for column in NUMERIC:
        values = {row[column] for row in SEEN} - {"0"}
        assert len(values) >= 3, f"{column}: {values}"
    assert MV_TYPES <= MV_SEEN, MV_TYPES - MV_SEEN
