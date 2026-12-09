"""tests/concordance/crosscheck_inputs.py, the tier C sets of wave W27 (the crosscheck family):
the same seed writes the same bytes, L1, L2 and L3 hold one, two and three libraries per
BAM, the wide BAMs cross HashMap's resize, the 60 configurations reach every option value
and an empty read group, and the synthetic cluster graphs give the cluster counts Picard
printed. Needs samtools, bgzip and tabix; no Picard and no release binary."""
import hashlib
import subprocess
from pathlib import Path

import pytest

import cluster_model as cm
import crosscheck_inputs as ci
import fingerprint_inputs as fi

ROOT = Path(__file__).resolve().parents[2]
# sha256 of tests/concordance/fingerprint_inputs.py at 0.43.0 (commit 7c045135).
FINGERPRINT_INPUTS_SHA256 = "0bc51154098133da72edbedd5e65f9a71a5702c4ef13cc34bf20e470cc763629"
# Clusters at LOD_THRESHOLD 0 that Picard 3.5.0 printed for each synthetic graph.
PICARD_CLUSTERS = {
    "empty_rows": 0, "names": 2, "ties": 4, "zero_bytes": 0, "chain3": 7,
    "rand_5_1": 1, "rand_5_2": 1, "rand_5_3": 1, "rand_30_1": 3, "rand_30_2": 2,
    "rand_30_3": 3, "rand_120_1": 5, "rand_120_2": 4, "rand_120_3": 3,
    "sparse_40_1": 15, "sparse_40_2": 15, "sparse_40_3": 18,
    "sparse_200_1": 85, "sparse_200_2": 78, "sparse_200_3": 74,
    "sparse_600_1": 211, "sparse_600_2": 244, "sparse_600_3": 212,
    "wrap_5": 4, "wrap_6": 9, "wrap_9": 2, "wrap_16": 2,
}
# The first cluster ids Picard printed for the wrap graphs: not ascending.
PICARD_WRAP_ORDER = {"wrap_5": ["26", "10", "29", "15"], "wrap_9": ["20", "13"],
                     "wrap_16": ["32", "8"], "wrap_6": ["0", "17", "2", "4", "22", "6", "8", "10"]}


@pytest.fixture(scope="module")
def corpus(tmp_path_factory):
    return tmp_path_factory.mktemp("crosscheck")


def header_lines(bam, prefix):
    done = subprocess.run(["samtools", "view", "-H", str(bam)], check=True, capture_output=True,
                          text=True)
    return [line for line in done.stdout.splitlines() if line.startswith(prefix)]


def read_groups(bam):
    return [dict(f.split(":", 1) for f in line.split("\t")[1:]) for line in header_lines(bam, "@RG")]


def test_same_seed_same_bytes(tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    one, two = ci.wide(first, 13), ci.wide(second, 13)
    assert one.relative_to(first) == two.relative_to(second)
    assert one.read_bytes() == two.read_bytes() and one.stat().st_size > 10_000


def test_library_counts(corpus):
    sets = ci.library_sets(corpus)
    assert list(sets) == ["L1", "L2", "L3"]
    assert [len(sets[k]) for k in sets] == [3, 3, 4]
    for name, count in (("L1", 1), ("L2", 2), ("L3", 3)):
        for bam in sets[name]:
            libraries = {rg["LB"] for rg in read_groups(bam)}
            assert len(libraries) == count, (name, bam)
            assert bam.parent == corpus / "cases"
    again = ci.library_sets(corpus)
    assert again == sets


@pytest.mark.parametrize("n", (13, 20, 40))
def test_wide_crosses_resize(corpus, n):
    bam = ci.wide(corpus, n)
    groups = read_groups(bam)
    assert len(groups) == n
    assert len({rg["LB"] for rg in groups}) == 3 and len({rg["SM"] for rg in groups}) == 1
    assert len({rg["ID"] for rg in groups}) == n and len({rg["PU"] for rg in groups}) == n
    used = subprocess.run(["samtools", "view", str(bam)], check=True, capture_output=True,
                          text=True).stdout
    ids = {f[len("RG:Z:"):] for line in used.splitlines()
           for f in line.split("\t")[11:] if f.startswith("RG:Z:")}
    assert len(ids) == n


def keyed(args):
    out = {}
    for arg in args:
        key, value = arg.split("=", 1)
        out.setdefault(key, set()).add(value)
    return out


def test_configs_cover_options(corpus):
    configs = ci.configs(corpus)
    assert len(configs) == 60 and len({c.name for c in configs}) == 60
    seen = {}
    for config in configs:
        assert config.inputs and all(Path(p).is_file() for p in config.inputs + config.second_inputs)
        assert Path(config.map).is_file()
        for key, values in keyed(config.args).items():
            seen.setdefault(key, set()).update(values)
    assert seen["CROSSCHECK_BY"] == {"FILE", "SAMPLE", "LIBRARY", "READGROUP"}
    assert seen["CROSSCHECK_MODE"] == {"CHECK_SAME_SAMPLE", "CHECK_ALL_OTHERS"}
    assert len(seen["LOD_THRESHOLD"]) >= 4 and any(float(v) < 0 for v in seen["LOD_THRESHOLD"])
    assert len(seen["LOSS_OF_HET_RATE"]) >= 2 and len(seen["MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK"]) >= 3
    assert any(float(v) < 0 for v in seen["MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK"])
    assert seen["CALCULATE_TUMOR_AWARE_RESULTS"] == {"false"}
    assert seen["ALLOW_DUPLICATE_READS"] == {"true"} and seen["OUTPUT_ERRORS_ONLY"] == {"true"}
    assert any(c.second_inputs for c in configs)
    assert {c.map.name for c in configs} == {f"{m}.haplotype_map.txt" for m in fi.MAPS}
    assert any(p.suffix == ".gz" for c in configs for p in c.inputs)
    assert sum(any("empty" in p.name for p in c.inputs + c.second_inputs) for c in configs) >= 4
    for config in configs:
        assert not any(a.split("=")[0] in ("I", "INPUT", "H", "O", "SI", "HAPLOTYPE_MAP")
                       for a in config.args), config.name


def test_configs_inputs_share_one_map(corpus):
    """Every BAM of a configuration carries the reference dictionary Picard compares to the map."""
    reference = fi.sq_lines(fi.reference_sequences())
    for config in ci.configs(corpus):
        for path in config.inputs + config.second_inputs:
            if path.suffix == ".bam":
                assert header_lines(path, "@SQ") == reference, (config.name, path.name)


def test_vcf_sets(corpus):
    sets = ci.vcf_sets(corpus)
    assert list(sets) == ["people", "multi", "header_only"]
    assert all(p.parent == corpus / "people" / "map_main" for p in sets["people"])
    assert [p.name for p in sets["multi"]] == ["multi.vcf.gz"]
    header = sets["header_only"][0]
    assert header.is_file() and Path(str(header) + ".tbi").is_file()


def cluster_ids(rows):
    seen = []
    for row in rows:
        if row[0] not in seen:
            seen.append(row[0])
    return seen


def test_cluster_cases_match_model(corpus):
    cases = ci.cluster_cases(corpus)
    assert set(PICARD_CLUSTERS) | {"big_10000"} == set(cases)
    for name, want in PICARD_CLUSTERS.items():
        rows = cm.cluster(cm.read_rows(cases[name]), 0.0)
        ids = cluster_ids(rows)
        assert len(ids) == want, name
        if name in PICARD_WRAP_ORDER:
            assert ids[:len(PICARD_WRAP_ORDER[name])] == PICARD_WRAP_ORDER[name], name
    assert cases["zero_bytes"].read_bytes() == b""
    big = cm.read_rows(cases["big_10000"])
    assert len(big) == 10_000 and cm.cluster(big, 0.0)


def test_cluster_cases_error_inputs():
    """Rows Picard cannot cluster: a null LOD_SCORE, another class with and without rows."""
    text = ci.fx.cluster_error_text
    assert "LOD_SCORE" in text("null_lod") and "FOO" in text("unknown_column")
    assert "picard.analysis.InsertSizeMetrics" in text("other_class")


def test_fingerprint_inputs_untouched():
    """W26's tier C corpus keeps its writers: fingerprint_inputs.py is the 0.43.0 file. Its stamp
    also hashes make_fingerprint_fixtures.py, which gained crosscheck_fixtures, so the corpus is
    rewritten once, with the same bytes (committed_fixtures_regenerate_equal)."""
    path = Path(fi.__file__)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == FINGERPRINT_INPUTS_SHA256
    digest = hashlib.sha256()
    for part in (path, ROOT / "tests" / "data" / "make_fingerprint_fixtures.py"):
        digest.update(part.read_bytes())
    assert fi.stamp() == digest.hexdigest()
    assert ci.stamp() != fi.stamp()


def test_committed_fixtures_regenerate_equal(tmp_path):
    """crosscheck_fixtures follows the W26 writers: every 0.43.0 file regenerates equal (the
    gzip header of the map's .gz aside, D454) and the new files are the committed ones."""
    out = tmp_path / "fingerprint"
    ci.fx.fixtures(out)
    base = ROOT / "tests" / "data" / "fingerprint"
    tracked = subprocess.run(["git", "ls-files", "--", "tests/data/fingerprint"], cwd=ROOT,
                             check=True, capture_output=True, text=True).stdout.split()
    new = {f"tests/data/fingerprint/{name}" for name in ci.NEW_FIXTURES}
    listed = [name for name in tracked if name not in new]
    assert len(listed) > 60 and len(new) >= 25
    import gzip
    for name in listed:
        rel = Path(name).relative_to("tests/data/fingerprint")
        mine, theirs = out / rel, base / rel
        if theirs.is_symlink():
            assert mine.is_symlink()
        elif rel.suffix == ".gz" and rel.name.endswith(".txt.gz"):
            assert gzip.decompress(mine.read_bytes()) == gzip.decompress(theirs.read_bytes()), rel
        else:
            assert mine.read_bytes() == theirs.read_bytes(), rel
    for name in ci.NEW_FIXTURES:
        assert (out / name).read_bytes() == (base / name).read_bytes(), name
        if name.endswith(".bam"):
            assert (base / name).stat().st_size < 64 * 1024, name


def test_new_fixture_shapes():
    base = ROOT / "tests" / "data" / "fingerprint"
    assert read_groups(base / "empty_rg.bam") == [
        {"ID": "rg0", "SM": "PE", "LB": "lib0", "PU": "pzz"}]
    assert subprocess.run(["samtools", "view", "-c", str(base / "empty_rg.bam")], check=True,
                          capture_output=True, text=True).stdout.strip() == "0"
    assert all("PU" not in rg for rg in read_groups(base / "nopu.bam"))
    assert any("SM" not in rg for rg in read_groups(base / "nosm.bam"))
    lanes = read_groups(base / "lanes.bam")
    assert [rg["PU"] for rg in lanes] == ["FC1.1.AAA", "FC2.1", "FC3.2.CCC"]
    assert len({rg["LB"] for rg in lanes}) == 2
    flags = subprocess.run(["samtools", "view", str(base / "dups.bam")], check=True,
                           capture_output=True, text=True).stdout.splitlines()
    marks = [int(line.split("\t")[1]) for line in flags]
    assert sum(not f & 0x400 for f in marks) == 1 and sum(bool(f & 0x800) for f in marks) == 1
    assert not (base / "p0_noidx.bam.bai").exists()
    assert (base / "p0_noidx.bam").read_bytes() == (base / "p0.bam").read_bytes()
    assert (base / "inputs.list").read_text().splitlines() == [
        "tests/data/fingerprint/p0.bam", "", "tests/data/fingerprint/p1.bam"]
