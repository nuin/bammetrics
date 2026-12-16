"""crosscheck_fingerprints(), crosscheck_read_group_fingerprints() and
cluster_crosscheck_metrics(): Picard's three crosscheck tools from Python, against the verb
and the Picard face on tests/data/fingerprint (p0.bam with two read groups, p1.bam with one,
rg20.bam with 20 read groups in 4 libraries, inputs.list, map.haplotype_map.txt).

A crosscheck function returns one row per pair of groups (CrosscheckMetric), and raises
nothing for an exit status: the returned Rows carries it in .exit_code, the code the command
line exits with (D460): EXIT_CODE_WHEN_MISMATCH after the files when a pair did not relate as
expected, EXIT_CODE_WHEN_NO_VALID_CHECKS with no file when every LOD is 0. The byte
comparisons need target/release/bammetrics."""
import pickle
import subprocess
from pathlib import Path

import pytest

import bammetrics as bm

ROOT = Path(__file__).resolve().parents[2]
FP = ROOT / "tests" / "data" / "fingerprint"
MAP = FP / "map.haplotype_map.txt"
P0, P1, RG20, LIST, EMPTY_RG = (FP / n for n in ("p0.bam", "p1.bam", "rg20.bam", "inputs.list",
                                                  "empty_rg.bam"))
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")


def body(path):
    return [line for line in Path(path).read_text().splitlines()
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


def run(*args):
    return subprocess.run([str(a) for a in (CLI, *args)], capture_output=True, text=True)


@needs_cli
def test_function_equals_verb(tmp_path):
    """The three functions write the file the verb and the Picard face write."""
    rows = bm.crosscheck_fingerprints(P0, haplotype_map=MAP, output=tmp_path / "py.txt",
                                      matrix_output=tmp_path / "py.matrix")
    assert isinstance(rows, bm.Rows) and len(rows) == 4 and rows.exit_code == 0
    verb = run("crosscheck-fingerprints", P0, "-H", MAP, "-o", tmp_path / "verb.txt",
               "--matrix-output", tmp_path / "verb.matrix")
    face = run("CrosscheckFingerprints", f"I={P0}", f"H={MAP}", f"O={tmp_path / 'face.txt'}",
               f"MO={tmp_path / 'face.matrix'}")
    assert verb.returncode == 0 and face.returncode == 0, (verb.stderr, face.stderr)
    for other in ("verb", "face"):
        assert body(tmp_path / "py.txt") == body(tmp_path / f"{other}.txt")
        assert (tmp_path / "py.matrix").read_text() == (tmp_path / f"{other}.matrix").read_text()
    assert rows[0]["LEFT_GROUP_VALUE"] == rows[0]["RIGHT_GROUP_VALUE"]
    assert rows[0]["RESULT"] == "EXPECTED_MATCH" and rows[0]["LOD_SCORE"] > 0

    alias = bm.crosscheck_read_group_fingerprints(P0, haplotype_map=MAP, output=tmp_path / "a.txt")
    verb = run("crosscheck-read-group-fingerprints", P0, "-H", MAP, "-o", tmp_path / "av.txt")
    face = run("CrosscheckReadGroupFingerprints", f"I={P0}", f"H={MAP}",
               f"O={tmp_path / 'af.txt'}")
    assert verb.returncode == 0 and face.returncode == 0, (verb.stderr, face.stderr)
    assert len(alias) == 4 and alias.exit_code == 0
    assert body(tmp_path / "a.txt") == body(tmp_path / "av.txt") == body(tmp_path / "af.txt")
    assert body(tmp_path / "a.txt") == body(tmp_path / "py.txt")

    clustered = bm.cluster_crosscheck_metrics(tmp_path / "py.txt", output=tmp_path / "c.txt")
    verb = run("cluster-crosscheck", tmp_path / "py.txt", "-o", tmp_path / "cv.txt")
    face = run("ClusterCrosscheckMetrics", f"I={tmp_path / 'py.txt'}", f"O={tmp_path / 'cf.txt'}")
    assert verb.returncode == 0 and face.returncode == 0, (verb.stderr, face.stderr)
    assert body(tmp_path / "c.txt") == body(tmp_path / "cv.txt") == body(tmp_path / "cf.txt")
    assert len(clustered) == 4 and clustered.exit_code == 0
    copied = pickle.loads(pickle.dumps(rows))
    assert isinstance(copied, bm.Rows) and copied == rows and copied.exit_code == 0


@needs_cli
def test_list_input(tmp_path):
    """INPUT is a list of paths, or a file that lists them, one per line: p0 (two read
    groups) and p1 (one) give three groups and nine pairs."""
    listed = bm.crosscheck_fingerprints([str(P0), str(P1)], haplotype_map=MAP,
                                        output=tmp_path / "list.txt")
    from_file = bm.crosscheck_fingerprints(LIST, haplotype_map=MAP, output=tmp_path / "file.txt")
    assert len(listed) == len(from_file) == 9
    assert body(tmp_path / "list.txt") == body(tmp_path / "file.txt")
    verb = run("crosscheck-fingerprints", "-i", P0, "-i", P1, "-H", MAP, "-o", tmp_path / "verb.txt")
    assert verb.returncode == 0, verb.stderr
    assert body(tmp_path / "list.txt") == body(tmp_path / "verb.txt")
    as_paths = bm.crosscheck_fingerprints([Path(P0), Path(P1)], haplotype_map=MAP,
                                          output=tmp_path / "paths.txt")
    assert len(as_paths) == 9
    assert body(tmp_path / "list.txt") == body(tmp_path / "paths.txt")
    groups = {r["LEFT_GROUP_VALUE"] for r in listed}
    assert len(groups) == 3
    by_file = bm.crosscheck_fingerprints([str(P0), str(P1)], haplotype_map=MAP,
                                         crosscheck_by="FILE", output=tmp_path / "by_file.txt")
    assert len(by_file) == 4


@needs_cli
def test_mismatch_exit_code_in_rows(tmp_path):
    """rg20.bam is read shallowly: 62 of 400 pairs are UNEXPECTED_MISMATCH. The file is written
    and the Rows carries EXIT_CODE_WHEN_MISMATCH (1), which the verb exits with (D460)."""
    rows = bm.crosscheck_fingerprints(RG20, haplotype_map=MAP, output=tmp_path / "py.txt")
    assert len(rows) == 400 and rows.exit_code == 1
    assert sum(r["RESULT"] == "UNEXPECTED_MISMATCH" for r in rows) == 62
    assert (tmp_path / "py.txt").exists()
    verb = run("crosscheck-fingerprints", RG20, "-H", MAP, "-o", tmp_path / "verb.txt")
    assert verb.returncode == 1 and body(tmp_path / "py.txt") == body(tmp_path / "verb.txt")
    custom = bm.crosscheck_fingerprints(RG20, haplotype_map=MAP, output=tmp_path / "c.txt",
                                        exit_code_when_mismatch=7)
    assert custom.exit_code == 7 and len(custom) == 400
    quiet = bm.crosscheck_fingerprints(RG20, haplotype_map=MAP, output=tmp_path / "q.txt",
                                       exit_code_when_mismatch=0)
    assert quiet.exit_code == 0
    errors = bm.crosscheck_fingerprints(RG20, haplotype_map=MAP, output=tmp_path / "e.txt",
                                        output_errors_only=True)
    assert {r["RESULT"] for r in errors} == {"UNEXPECTED_MISMATCH"} and len(errors) == 62
    alias = bm.crosscheck_read_group_fingerprints(RG20, haplotype_map=MAP,
                                                  output=tmp_path / "a.txt")
    assert alias.exit_code == 1 and len(alias) == 400


@needs_cli
def test_no_valid_checks_returns_no_rows(tmp_path):
    """Every LOD 0 (a BAM whose read group has no read): no file, no row, no exception; the
    Rows carries EXIT_CODE_WHEN_NO_VALID_CHECKS (1, or the given value), as the command line
    exits."""
    rows = bm.crosscheck_fingerprints(EMPTY_RG, haplotype_map=MAP, output=tmp_path / "none.txt")
    assert rows == [] and rows.exit_code == 1 and not (tmp_path / "none.txt").exists()
    custom = bm.crosscheck_fingerprints(EMPTY_RG, haplotype_map=MAP, output=tmp_path / "none.txt",
                                        exit_code_when_no_valid_checks=9)
    assert custom == [] and custom.exit_code == 9
    verb = run("crosscheck-fingerprints", EMPTY_RG, "-H", MAP, "-o", tmp_path / "none.txt",
               "--exit-code-when-no-valid-checks", "9")
    assert verb.returncode == 9 and list(tmp_path.iterdir()) == []


@needs_cli
def test_rg_samples_matrix(tmp_path):
    """CROSSCHECK_SAMPLES (and CROSSCHECK_LIBRARIES) write the matrix as OUTPUT and no metrics
    file: no rows, exit 0, the text the verb writes."""
    rows = bm.crosscheck_read_group_fingerprints(RG20, haplotype_map=MAP, crosscheck_samples=True,
                                                 output=tmp_path / "samples.matrix")
    assert rows == [] and rows.exit_code == 0
    lines = (tmp_path / "samples.matrix").read_text().splitlines()
    assert lines[0] == "SAMPLE\tP0" and lines[1].startswith("P0\t")
    verb = run("crosscheck-read-group-fingerprints", RG20, "-H", MAP, "--crosscheck-samples",
               "-o", tmp_path / "verb.matrix")
    assert verb.returncode == 0, verb.stderr
    assert (tmp_path / "samples.matrix").read_text() == (tmp_path / "verb.matrix").read_text()
    libraries = bm.crosscheck_read_group_fingerprints(RG20, haplotype_map=MAP,
                                                      crosscheck_libraries=True,
                                                      output=tmp_path / "libs.matrix")
    assert libraries == []
    header = (tmp_path / "libs.matrix").read_text().splitlines()[0].split("\t")
    assert header[0] == "LIBRARY" and len(header) == 5


@needs_cli
def test_cluster_rows(tmp_path):
    """Every 20 read groups of rg20.bam relate (one person): one cluster of size 20 on all 400
    rows. A LOD_THRESHOLD above every LOD gives no row. CLUSTER and CLUSTER_SIZE lead each row."""
    crosscheck = tmp_path / "cc.txt"
    bm.crosscheck_fingerprints(RG20, haplotype_map=MAP, output=crosscheck)
    rows = bm.cluster_crosscheck_metrics(crosscheck, output=tmp_path / "c.txt")
    assert len(rows) == 400 and rows.exit_code == 0
    assert list(rows[0])[:4] == ["CLUSTER", "CLUSTER_SIZE", "LEFT_GROUP_VALUE", "RIGHT_GROUP_VALUE"]
    assert {r["CLUSTER"] for r in rows} == {0} and {r["CLUSTER_SIZE"] for r in rows} == {20}
    assert (tmp_path / "c.txt").exists()
    none = bm.cluster_crosscheck_metrics(crosscheck, output=tmp_path / "n.txt", lod_threshold=1000)
    assert none == []
    with pytest.raises(bm.UsageError, match="OUTPUT"):
        bm.cluster_crosscheck_metrics(crosscheck)
    with pytest.raises(bm.InputError):
        bm.cluster_crosscheck_metrics(tmp_path / "missing.txt", output=tmp_path / "x.txt")


def test_mark_duplicates_path_list(tmp_path):
    """A list of pathlib.Path is several INPUTs, as a list of str is."""
    out = tmp_path / "md.bam"
    metrics = bm.mark_duplicates([Path(P0), Path(P1)], output=out, metrics_file=tmp_path / "m.txt")
    assert out.exists() and metrics is not None
