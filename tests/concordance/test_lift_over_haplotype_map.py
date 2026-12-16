"""LiftOverHaplotypeMap against Picard 3.5.0 (wave W26, tier C inputs).

Truth is Picard's own run of the same command. Inputs: the probe maps and chains of
spec-HaplotypeMap section 5 (written by make_fingerprint_fixtures.probe_map), the lift map
of fingerprint_inputs.py (seed 2620, on liftover_inputs' src.fa: identity, a source gap,
minus-strand chains, the two-chain overlap at s2:501-600, a chain to t9 that tgt.dict
lacks), its VCF form, and the committed fixture map with lift.chain and lift_all.chain.

- Both succeed (exit 0, or 101 when a SNP did not lift): the exit codes equal and OUTPUT
  equal byte for byte, a `.gz` OUTPUT compared inflated (Picard writes gzip, bammetrics
  BGZF).
- Picard fails: bammetrics fails and leaves no file, and Picard's output holds its
  sentence (a VCF SEQUENCE_DICTIONARY without `##contig` lines is not run: Picard's
  NullPointerException has no sentence, docs/07).
"""
import gzip
import subprocess
from pathlib import Path

import pytest

import fingerprint_inputs as fi
import make_fingerprint_fixtures as fx
from cases import BAMMETRICS
from run_picard import picard_env

TOOL = "LiftOverHaplotypeMap"
REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "data" / "fingerprint"
NEW_DICT = "@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:200\n@SQ\tSN:chrB\tLN:100\n@SQ\tSN:chrC\tLN:150\n"


@pytest.fixture(scope="module")
def corpus():
    out = fi.corpus()
    cases = {c.name: c for c in fi.map_tool_cases(out) if c.tool == TOOL}
    return out, cases


@pytest.fixture(scope="module")
def probes(tmp_path_factory):
    out = tmp_path_factory.mktemp("probe_map")
    fx.probe_map(out)
    (out / "new.dict").write_text(NEW_DICT)
    return out


def run_side(side, args, out, cwd):
    """One side of the tool with `O=out` in `cwd`."""
    if side == "picard":
        cmd = ["picard", TOOL, *args, f"O={out}", "VERBOSITY=ERROR", "QUIET=true"]
        env = picard_env()
    else:
        cmd = [str(BAMMETRICS), TOOL, *args, f"O={out}"]
        env = None
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)


def text_of(path):
    data = Path(path).read_bytes()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def our_sentence(done):
    line = done.stderr.strip().splitlines()[0]
    return line.split(": ", 1)[1] if line.startswith("bammetrics") else line


def check(label, args, name, cwd, tmp):
    """Both sides on `args` into `tmp/<side>/name`: the same exit code and the same
    OUTPUT, or both failing. "equal", "partial" (exit 101) or "fail"."""
    sides = {}
    for side in ("picard", "ours"):
        directory = tmp / side
        directory.mkdir(parents=True, exist_ok=True)
        out = directory / name
        sides[side] = (run_side(side, args, out, cwd), out)
    (p, pout), (o, oout) = sides["picard"], sides["ours"]
    if p.returncode not in (0, 101):
        assert o.returncode not in (0, 101), (
            f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-800:]}")
        assert not any(oout.parent.iterdir()), f"{label}: bammetrics left {list(oout.parent.iterdir())}"
        sentence = our_sentence(o)
        assert sentence in p.stderr, f"{label}: bammetrics says {sentence!r}; Picard:\n{p.stderr[-1500:]}"
        return "fail"
    assert o.returncode == p.returncode, f"{label}: exit {o.returncode}, Picard {p.returncode}: {o.stderr}"
    assert o.stderr == "", f"{label}: {o.stderr}"
    if name.endswith(".gz"):
        assert oout.read_bytes()[12:14] == b"BC", f"{label}: not BGZF"
    ours, picard = text_of(oout), text_of(pout)
    assert ours == picard, f"{label}:\n--- Picard\n{picard.decode()}\n--- bammetrics\n{ours.decode()}"
    assert sorted(x.name for x in oout.parent.iterdir()) == [name]
    return "partial" if p.returncode == 101 else "equal"


def test_probe_chains(probes, tmp_path):
    outcomes = {}
    for map_name in ("good.txt", "splitblock.txt"):
        for chain in sorted(fx.CHAINS):
            label = f"{map_name}+{chain}"
            args = [f"I={probes / map_name}", f"CHAIN={probes / chain}", f"SD={probes / 'new.dict'}"]
            outcomes[label] = check(label, args, "o.txt", probes, tmp_path / label)
    # good.txt through chain.txt is the probe lifted.txt: rs4 in the gap, exit 101.
    assert outcomes["good.txt+chain.txt"] == "partial"
    assert outcomes["splitblock.txt+split.chain"] == "fail"
    assert outcomes["good.txt+xchrom.chain"] == "fail"
    assert {"partial", "fail", "equal"} == set(outcomes.values()), outcomes


def test_lift_map(corpus, tmp_path):
    _, cases = corpus
    outcomes = {}
    for name in ("lift_sd_dict", "lift_chain_gz", "lift_missing_target"):
        case = cases[name]
        outcomes[name] = check(name, case.args, case.output, case.cwd, tmp_path / name)
    # The source gaps and the two-chain overlap leave SNPs out; chain 6's t9 is missing.
    assert outcomes == {"lift_sd_dict": "partial", "lift_chain_gz": "partial",
                        "lift_missing_target": "fail"}
    lifted = text_of(tmp_path / "lift_sd_dict" / "ours" / "lift_sd_dict.txt").decode()
    contigs = {line.split("\t")[0] for line in lifted.splitlines() if not line[:1] in "@#"}
    assert contigs == {"t1", "t2", "t3"}, contigs


def test_sd_forms(corpus, tmp_path):
    _, cases = corpus
    texts = []
    for label in ("dict", "fasta", "vcf"):
        case = cases[f"lift_sd_{label}"]
        assert check(case.name, case.args, case.output, case.cwd, tmp_path / label) == "partial"
        texts.append(text_of(tmp_path / label / "ours" / case.output))
    # The .dict and the FASTA give the same @SQ fields; the VCF names and lengths only.
    assert texts[0] == texts[1]
    assert texts[0] != texts[2]


def test_gz_output(corpus, tmp_path):
    _, cases = corpus
    case = cases["lift_gz"]
    assert check(case.name, case.args, case.output, case.cwd, tmp_path / "gz") == "partial"


def test_vcf_map(corpus, tmp_path):
    out, cases = corpus
    lift_map = Path(cases["lift_sd_dict"].args[0].split("=", 1)[1])
    src = lift_map.parent / "src.fa"
    vcf = tmp_path / "lift_map.vcf.gz"
    done = subprocess.run([str(BAMMETRICS), "ConvertHaplotypeDatabaseToVcf", f"I={lift_map}",
                           f"R={src}", f"O={vcf}"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    args = [f"I={vcf}", *cases["lift_sd_dict"].args[1:]]
    assert check("vcf_map", args, "o.txt", out, tmp_path / "vcf_map") == "partial"


def test_fixtures(tmp_path):
    outcomes = {}
    for map_name in ("map.haplotype_map.txt", "map.haplotype_map.txt.gz", "map.vcf",
                     "lift_split.haplotype_map.txt"):
        for chain, out in (("lift.chain", "o.txt"), ("lift_all.chain", "o.txt.gz")):
            label = f"{map_name}+{chain}"
            args = [f"I={FIXTURES / map_name}", f"CHAIN={FIXTURES / chain}",
                    f"SD={FIXTURES / 'lift_target.dict'}"]
            outcomes[label] = check(label, args, out, REPO, tmp_path / label.replace("/", "_"))
    assert outcomes["map.haplotype_map.txt+lift.chain"] == "partial"
    assert outcomes["map.haplotype_map.txt+lift_all.chain"] == "equal"
    assert outcomes["lift_split.haplotype_map.txt+lift_all.chain"] == "fail"


def test_errors(corpus, probes, tmp_path):
    _, cases = corpus
    outcomes = {}
    for name in ("lift_split_block", "lift_dup_locus", "lift_missing_target"):
        case = cases[name]
        outcomes[name] = check(name, case.args, case.output, case.cwd, tmp_path / name)
    args = [f"I={probes / 'good.txt'}", f"CHAIN={probes / 'xchrom.chain'}",
            f"SD={probes / 'new.dict'}"]
    outcomes["bad_chain"] = check("bad_chain", args, "o.txt", probes, tmp_path / "bad_chain")
    args = [f"I={FIXTURES / 'map.haplotype_map.txt'}", f"CHAIN={FIXTURES / 'lift.chain'}",
            f"SD={FIXTURES / 'ref.dict'}"]
    outcomes["fixture_missing_target"] = check("fixture_missing_target", args, "o.txt", REPO,
                                               tmp_path / "fixture_missing_target")
    assert set(outcomes.values()) == {"fail"}, outcomes
