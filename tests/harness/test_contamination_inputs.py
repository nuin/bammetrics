"""tests/concordance/contamination_inputs.py, the tier C mixes of wave W28 (ExtractFingerprint,
IdentifyContaminant, CalculateFingerprintMetrics): the same seed writes the same bytes, every
rate of RATES is planted and realized near its plant, each mix holds one sample, loci reach
60 to 250 reads, the 250 runs vary every option of R25 c, the W26 and W27 generators keep their
bytes and the batch flag reaches the JVM command line. Needs samtools, bgzip and tabix; no
Picard and no release binary."""
import gzip
import hashlib
import subprocess
from pathlib import Path

import pytest

import contamination_inputs as ci
import crosscheck_inputs
import fingerprint_inputs as fi
import make_fingerprint_fixtures as fx
import run_picard

ROOT = Path(__file__).resolve().parents[2]
# sha256 of the two generators W28 must not edit: fingerprint_inputs.py at 0.43.0 (commit
# 7c045135) and crosscheck_inputs.py at 0.44.0. Their stamps hash make_fingerprint_fixtures.py
# too, which gained seeded_fixtures, so each stamp moved once at 0.45.0; what they write is
# held by test_earlier_fixtures_unchanged.
FINGERPRINT_INPUTS_SHA256 = "0bc51154098133da72edbedd5e65f9a71a5702c4ef13cc34bf20e470cc763629"
CROSSCHECK_INPUTS_SHA256 = "76b24e108cec44b95b5f4617ffa4cd0eacc67b785dcbc277f504c4941fea2650"


@pytest.fixture(scope="module")
def corpus(tmp_path_factory):
    return tmp_path_factory.mktemp("contamination")


@pytest.fixture(scope="module")
def runs(corpus):
    return ci.runs(corpus)


@pytest.fixture(scope="module")
def mixes(runs):
    return list({r.mix.bam: r.mix for r in runs}.values())


def sample_names(bam):
    done = subprocess.run(["samtools", "view", "-H", str(bam)], check=True, capture_output=True,
                          text=True)
    lines = [line for line in done.stdout.splitlines() if line.startswith("@RG")]
    return [next(f[3:] for f in line.split("\t") if f.startswith("SM:")) for line in lines]


def test_same_seed_same_bytes(tmp_path):
    one, two = ci.mix(tmp_path / "a", 2801), ci.mix(tmp_path / "b", 2801)
    assert one.bam.read_bytes() == two.bam.read_bytes() and one.bam.stat().st_size > 10_000
    assert (one.rate, one.realized, one.main, one.contaminant, one.reads_per_snp) == \
        (two.rate, two.realized, two.main, two.contaminant, two.reads_per_snp)


def test_rates_cycle(mixes):
    assert len(mixes) == 50
    assert {m.rate for m in mixes} == set(ci.RATES)
    assert [m.rate for m in sorted(mixes, key=lambda m: m.bam.name)][:8] == list(ci.RATES)
    assert {m.main != m.contaminant for m in mixes} == {True}


def test_realized_rate_near_planted(mixes):
    deep = [m for m in mixes if max(m.reads_per_snp.values()) >= 60]
    assert len(deep) >= 40
    for m in deep:
        assert abs(m.realized - m.rate) <= 0.05, (m.bam.name, m.rate, m.realized)
    assert any(m.realized > 0 for m in mixes if m.rate > 0)
    assert {m.realized for m in mixes if m.rate == 0} == {0.0}


def test_one_sample_per_mix(mixes):
    counts = set()
    for m in mixes:
        names = sample_names(m.bam)
        assert len(set(names)) == 1, m.bam.name
        counts.add(len(names))
    assert counts == {1, 2, 3}


def test_deep_loci_present(mixes):
    deepest = [max(m.reads_per_snp.values()) for m in mixes]
    assert sum(n > 50 for n in deepest) >= 40
    assert sum(n > 200 for n in deepest) >= 20


def test_runs_cover_options(runs):
    assert len(runs) == 250
    assert len({r.name for r in runs}) == 250
    by_tool = {}
    for r in runs:
        by_tool.setdefault(r.tool.rsplit(".", 1)[1], []).append(r)
    assert {k: len(v) for k, v in by_tool.items()} == {
        "ExtractFingerprint": 100, "IdentifyContaminant": 100, "CalculateFingerprintMetrics": 50}

    def values(rs, key):
        return {a.split("=", 1)[1] for r in rs for a in r.args if a.startswith(key + "=")}

    for tool in ("ExtractFingerprint", "IdentifyContaminant"):
        rs = by_tool[tool]
        assert values(rs, "LOCUS_MAX_READS") == {"5", "20", "0", "100", "50"}
        assert len(values(rs, "SAMPLE_ALIAS")) >= 5
        assert len(values(rs, "C")) >= 6
        assert any(f"C={float(r.mix.rate)}" not in r.args for r in rs)
        assert any(f"C={float(r.mix.rate)}" in r.args for r in rs)
    assert values(by_tool["ExtractFingerprint"], "EXTRACT_NON_REPRESENTATIVES_TOO") == {"true"}
    assert values(by_tool["ExtractFingerprint"], "EXTRACT_CONTAMINATION") == {"true"}
    assert values(by_tool["IdentifyContaminant"], "EXTRACT_CONTAMINATED") == {"true"}
    assert values(by_tool["CalculateFingerprintMetrics"], "CALCULATE_BY") == set(ci.CALCULATE_BY)
    for r in runs:
        assert f"I={r.mix.bam}" in r.args and f"H={r.mix.map}" in r.args


def test_draw_fixture(tmp_path):
    bam, map_path = ci.draw_fixture(tmp_path)
    assert bam.exists() and Path(str(bam) + ".bai").exists()
    snps = [line for line in map_path.read_text().splitlines() if line.startswith("chr1")]
    assert len(snps) == 28
    full = ci.predict(bam, map_path, 0)
    capped = ci.predict(bam, map_path, 10)
    assert sum(sum(v) for v in full.values()) > sum(sum(v) for v in capped.values())
    assert max(sum(v) for v in capped.values()) <= 10


def test_earlier_generators_unedited():
    assert hashlib.sha256(Path(fi.__file__).read_bytes()).hexdigest() == FINGERPRINT_INPUTS_SHA256
    assert hashlib.sha256(Path(crosscheck_inputs.__file__).read_bytes()).hexdigest() == \
        CROSSCHECK_INPUTS_SHA256


NEW_FILES = {"draw.bam", "draw.bam.bai", "draw.haplotype_map.txt", "draw_expected.tsv",
             "mix_rate.bam", "mix_rate.bam.bai", "mix_3rg.bam", "mix_3rg.bam.bai",
             "two_samples.bam", "two_samples.bam.bai", "deep.bam", "deep.bam.bai",
             "ref_noallele.haplotype_map.txt", "dup_name.haplotype_map.txt",
             "maf0.haplotype_map.txt", "empty_people.vcf"}


def test_earlier_fixtures_unchanged(tmp_path):
    """Regenerating tests/data/fingerprint writes every file of 0.44.0 as committed."""
    committed = ROOT / "tests" / "data" / "fingerprint"
    fx.fixtures(tmp_path)
    made = {p.relative_to(tmp_path) for p in tmp_path.rglob("*") if not p.is_dir()}
    files = {p.relative_to(committed) for p in committed.rglob("*") if not p.is_dir()}
    kept = {p for p in files if str(p) not in NEW_FILES}
    assert files - made == set()
    assert {str(p) for p in made - kept} == NEW_FILES
    for rel in sorted(kept):
        old, new = committed / rel, tmp_path / rel
        if old.is_symlink() or new.is_symlink():
            assert old.readlink() == new.readlink(), rel
        elif rel.suffix == ".gz":
            # gzip.compress(mtime=0) sets the XFL byte by Python version (D454).
            assert gzip.decompress(old.read_bytes()) == gzip.decompress(new.read_bytes()), rel
        else:
            assert old.read_bytes() == new.read_bytes(), rel


def test_new_fixture_sizes():
    committed = ROOT / "tests" / "data" / "fingerprint"
    for name in NEW_FILES:
        if name.endswith(".bam"):
            limit = 512 * 1024 if name == "deep.bam" else 64 * 1024
            assert (committed / name).stat().st_size < limit, name


def test_draw_expected_holds_each_cap():
    rows = (ROOT / "tests" / "data" / "fingerprint" / "draw_expected.tsv").read_text().splitlines()
    assert rows[0] == "cap\tsnp\tad_ref\tad_alt"
    assert {int(r.split("\t")[0]) for r in rows[1:]} == set(ci.DRAW_CAPS)
    assert len(rows) == 1 + 28 * len(ci.DRAW_CAPS)


def test_batch_flag_passed(tmp_path):
    plain = run_picard.batch_command(tmp_path / "lines.txt")
    flagged = run_picard.batch_command(tmp_path / "lines.txt", reset_fingerprint_random=True)
    assert "--reset-fingerprint-random" not in plain
    assert flagged[-2:] == ["--reset-fingerprint-random", str(tmp_path / "lines.txt")]
    assert flagged[:-2] == plain[:-1]
    java = (ROOT / "tests" / "concordance" / "PicardBatch.java").read_text()
    assert '"--reset-fingerprint-random"' in java and 'getDeclaredField("random")' in java
    assert "setSeed(42)" in java and 'startsWith("picard.fingerprint.")' in java
