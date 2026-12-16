"""ConvertHaplotypeDatabaseToVcf against Picard 3.5.0 (wave W26, tier C inputs).

Truth is Picard's own run of the same command. Inputs from fingerprint_inputs.py (seeded,
under target/fingerprint-corpus): the three synthetic maps on the foundation reference (text,
`.txt.gz` and the VCF form of map_edge, map_edge against a soft-masked copy), the reference
under names that carry an assembly, a relative `R` with `..`, an `R` whose path holds a
space, and the 25 text and 9 VCF error maps; plus the committed fixture map.

- Both succeed: every header line and record line equal (compare_vcf; the `##reference`
  line too, which both print as `file://` and the path given made absolute), and the index
  beside each output: the `.idx` by compare_idx (URI, size and time masked), the `.tbi`
  by existence.
- Picard fails: bammetrics fails and leaves no file; its sentence is in Picard's output,
  except where docs/07 R13 and R14 give bammetrics a sentence of its own (an empty allele,
  Picard's StringIndexOutOfBoundsException; a VCF-form message that Picard ends with the
  record's toString, which ends here with CONTIG:POS after Picard's text up to its colon).
"""
import os
import shutil
import subprocess
from pathlib import Path

import pytest

import fingerprint_inputs as fi
from cases import BAMMETRICS
from compare import compare_idx, diff_vcf
from run_picard import picard_env

TOOL = "ConvertHaplotypeDatabaseToVcf"
REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "data" / "fingerprint"


@pytest.fixture(scope="module")
def corpus():
    out = fi.corpus()
    cases = fi.map_tool_cases(out)
    return out, cases


def run_side(side, args, out, cwd):
    """One side of the tool with `O=out` in `cwd`."""
    if side == "picard":
        cmd = ["picard", TOOL, *args, f"O={out}", "VERBOSITY=ERROR", "QUIET=true"]
        env = picard_env()
    else:
        cmd = [str(BAMMETRICS), TOOL, *args, f"O={out}"]
        env = None
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)


def index_of(path):
    return Path(f"{path}.tbi" if str(path).endswith(".gz") else f"{path}.idx")


def our_sentence(done):
    """The first line of bammetrics' error, without the `bammetrics: ` in front."""
    line = done.stderr.strip().splitlines()[0]
    return line.split(": ", 1)[1] if line.startswith("bammetrics") else line


def picard_shares(picard_err, ours):
    """Picard's output holds bammetrics' sentence, or, for a docs/07 R13 or R14
    sentence, Picard's text up to its colon (or up to `(PS)` and `HET`)."""
    if ours in picard_err:
        return True
    if ours.startswith("Haplotype map record has an empty allele field"):
        return "StringIndexOutOfBoundsException" in picard_err
    for cut in (": ", " (PS) at ", " HET at "):
        if cut in ours:
            head = ours.split(cut, 1)[0]
            head += {": ": ":", " (PS) at ": " (PS)", " HET at ": " HET"}[cut]
            return head in picard_err
    return False


def check(label, args, name, cwd, tmp):
    """Both sides on `args` into `tmp/<side>/name`; equal files or both failing."""
    sides = {}
    for side in ("picard", "ours"):
        directory = tmp / side
        directory.mkdir(parents=True, exist_ok=True)
        out = directory / name
        sides[side] = (run_side(side, args, out, cwd), out)
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode != 0:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-800:]}"
        assert not any(oout.parent.iterdir()), f"{label}: bammetrics left {list(oout.parent.iterdir())}"
        sentence = our_sentence(o)
        assert picard_shares(p.stderr, sentence), (
            f"{label}: bammetrics says {sentence!r}; Picard:\n{p.stderr[-1500:]}")
        return "fail"
    assert o.returncode == 0, f"{label}: bammetrics failed: {o.stderr}"
    problems = diff_vcf(pout, oout)
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    pidx, oidx = index_of(pout), index_of(oout)
    assert pidx.exists() and oidx.exists(), f"{label}: index {pidx.exists()} / {oidx.exists()}"
    if oidx.suffix == ".idx":
        problems = compare_idx(pidx, oidx)
        assert not problems, f"{label}: {problems}"
    assert not Path(f"{oout}.md5").exists()
    return "equal"


def test_fixture_map(tmp_path):
    for name in ("map.haplotype_map.txt", "map.haplotype_map.txt.gz", "map.vcf"):
        for ext in (".vcf", ".vcf.gz"):
            args = [f"I={FIXTURES / name}", f"R={FIXTURES / 'ref.fa'}"]
            assert check(f"{name}{ext}", args, f"o{ext}", REPO, tmp_path / f"{name}{ext}") == "equal"


def test_generated_maps(corpus, tmp_path):
    _, cases = corpus
    convert = [c for c in cases if c.tool == TOOL and c.name.startswith("convert_map")]
    assert len(convert) == 6
    for case in convert:
        assert check(case.name, case.args, case.output, case.cwd, tmp_path / case.name) == "equal"


def test_soft_masked(corpus, tmp_path):
    _, cases = corpus
    for case in cases:
        if case.tool == TOOL and "ref_masked" in " ".join(case.args):
            assert check(case.name, case.args, case.output, case.cwd, tmp_path / case.name) == "equal"


def test_edge_gz_and_vcf_form(corpus, tmp_path):
    _, cases = corpus
    named = {c.name: c for c in cases}
    for name in ("convert_edge_gz", "convert_edge_vcf_form"):
        case = named[name]
        assert check(name, case.args, case.output, case.cwd, tmp_path / name) == "equal"


def test_assembly_names(corpus, tmp_path):
    out, cases = corpus
    case = next(c for c in cases if c.name == "convert_hg19")
    assert check(case.name, case.args, case.output, case.cwd, tmp_path / case.name) == "equal"
    small = next(c for c in cases if c.name == "convert_map_small.vcf").args[0]
    for stem in ("hs37d5_b37", "ncbi_b36", "hg18_x", "GRCh38_hg38", "v37ref"):
        for suffix in (".fa", ".fa.fai", ".dict"):
            link = out / f"{stem}{suffix}"
            if not link.is_symlink():
                link.symlink_to(f"ref{suffix}")
        args = [small, f"R={out / (stem + '.fa')}"]
        assert check(stem, args, "o.vcf", out, tmp_path / stem) == "equal"


def test_relative_reference(corpus, tmp_path):
    _, cases = corpus
    case = next(c for c in cases if c.name == "convert_relative_r")
    assert check(case.name, case.args, case.output, case.cwd, tmp_path / case.name) == "equal"


def test_reference_with_space(corpus, tmp_path):
    out, cases = corpus
    spaced = tmp_path / "with space"
    spaced.mkdir()
    for suffix in (".fa", ".fa.fai", ".dict"):
        (spaced / f"ref{suffix}").symlink_to(out / f"ref{suffix}")
    small = next(c for c in cases if c.name == "convert_map_small.vcf").args[0]
    args = [small, f"R={spaced / 'ref.fa'}"]
    assert check("space", args, "o.vcf", out, tmp_path / "run") == "equal"


def test_errors(corpus, tmp_path):
    out, _ = corpus
    paths = fi.error_maps(out)
    assert len(paths) == 34
    outcomes = {}
    for path in paths:
        label = f"{path.parent.name}/{path.name}"
        args = [f"I={path}", f"R={out / 'ref.fa'}"]
        outcomes[label] = check(label, args, "o.vcf", out, tmp_path / label.replace("/", "_"))
    failed = [k for k, v in outcomes.items() if v == "fail"]
    assert len(failed) >= 20, outcomes
    # Refusals of bammetrics alone, before any file: a .bcf name.
    small = fi.maps(out)["map_small"].path
    bcf = tmp_path / "bcf"
    bcf.mkdir()
    done = run_side("ours", [f"I={small}", f"R={out / 'ref.fa'}"], bcf / "o.bcf", out)
    assert done.returncode != 0 and "which BCF cannot hold" in done.stderr
    assert not any(bcf.iterdir())


def test_index_files(corpus, tmp_path):
    out, _ = corpus
    small = fi.maps(out)["map_small"].path
    for ext in (".vcf", ".vcf.gz"):
        label = f"index{ext}"
        args = [f"I={small}", f"R={out / 'ref.fa'}", "CREATE_INDEX=false", "CREATE_MD5_FILE=true"]
        assert check(label, args, f"o{ext}", out, tmp_path / label) == "equal"
    # No .dict beside R: a plain VCF fails in both, a .vcf.gz is written by both.
    nodict = tmp_path / "nodict"
    nodict.mkdir()
    for suffix in (".fa", ".fa.fai"):
        (nodict / f"ref{suffix}").symlink_to(out / f"ref{suffix}")
    args = [f"I={small}", f"R={nodict / 'ref.fa'}"]
    assert check("nodict.vcf", args, "o.vcf", out, tmp_path / "nodict_vcf") == "fail"
    assert check("nodict.vcf.gz", args, "o.vcf.gz", out, tmp_path / "nodict_gz") == "equal"
