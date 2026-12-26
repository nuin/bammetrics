"""benches/memgate.py on stand-in commands: the table reader, the two `time` report
formats, a row within its limits, a row over each limit, a failing command, a missing
input in each tier, and that a row's directory is gone after the measurement. No
release binary and no real data."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "benches"))

import memgate  # noqa: E402

MACOS = """        1.25 real         0.90 user         0.10 sys
            52428800  maximum resident set size
                   0  average shared memory size
"""
GNU = """\tCommand being timed: "x"
\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02.50
\tMaximum resident set size (kbytes): 51200
"""
# A command that holds `mib` MiB, optionally writes `spill` MiB into `{out}/tmp`.
HOLD = ("import sys, os, time; mib, spill, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; "
        "held = b'x' * (mib << 20); "
        "os.makedirs(out + '/tmp', exist_ok=True); "
        "open(out + '/tmp/run', 'wb').write(b'x' * (spill << 20)); "
        "time.sleep(0.5 if spill else 0); "
        "open(out + '/product', 'w').write('done')")


def row(name="hold", mib=1, spill=0, **keys):
    argv = [sys.executable, "-c", HOLD, str(mib), str(spill), "{out}"]
    return memgate.Row(name=name, argv=argv, **{"max_rss_mib": 200, **keys})


def test_both_time_reports_are_read():
    assert memgate.parse_time(MACOS, 1) == (1.25, 52428800)
    assert memgate.parse_time(GNU, 1024) == (62.5, 51200 * 1024)
    with pytest.raises(ValueError):
        memgate.parse_time("no report here", 1)


# The recipe of `make memgate`: the commands it runs before benches/memgate.py.
MEMGATE_RECIPE = (ROOT / "Makefile").read_text().split("\nmemgate:", 1)[1].split("\n\n", 1)[0]


def test_the_committed_table_parses_and_names_both_tiers():
    rows = memgate.parse_table(memgate.TABLE.read_text())
    assert {r.tier for r in rows} == {"fixture", "scale"}
    fixture = [r.name for r in rows if r.tier == "fixture"]
    assert fixture == ["build-bam-index", "mark-duplicates", "chain write --index", "view-sam",
                       "sort-sam", "chain sort-sam + mark-duplicates + sort-sam + write --index",
                       "add-comments-to-bam", "replace-sam-header", "add-o-a-tag", "clean-sam",
                       "set-nm-md-and-uq-tags", "set-nm-and-uq-tags",
                       "chain four edits + write --index", "add-or-replace-read-groups",
                       "add-or-replace-read-groups sorted",
                       "revert-original-base-qualities-and-add-mate-cigar",
                       "chain read groups sorted + revert + write", "split-sam-by-library",
                       "split-sam-by-number-of-reads",
                       "chain mark-duplicates + split-sam-by-library",
                       "split-sam-by-library 1000 libraries",
                       "split-sam-by-number-of-reads 1000 files", "gather-bam-files",
                       "gather-bam-files sam", "calculate-read-group-checksum",
                       "gather-bam-files forged reference list", "gather-bam-files long list",
                       "quality-yield-s-n-v-q", "umi-prevalence",
                       "umi-prevalence 400,000 records", "rrbs", "create-baf-regress-file",
                       "create-verify-i-d-intensity-contamination-file",
                       "arrays-variant-calling", "arrays-variant-calling at the sample cap",
                       "arrays-variant-calling far dbSNP sites",
                       "create-baf-regress-file at the line cap",
                       "interval-list-tools scatter", "interval-list-to-bed fixture",
                       "vcf-to-interval-list fixture",
                       "interval-list-to-bed past the sort spill",
                       "vcf-to-interval-list 200,000 alleles in one record",
                       "scatter-intervals-by-ns", "non-n-fasta-size",
                       "scatter-intervals-by-ns long contig", "non-n-fasta-size long contig",
                       "merge-sam-files", "merge-sam-files queryname", "reorder-sam",
                       "fix-mate-information", "filter-sam-reads",
                       "chain fix-mate-information + filter-sam-reads + write",
                       "downsample-sam HighAccuracy",
                       "chain downsample-sam + mark-duplicates + write",
                       "position-based-downsample-sam",
                       "chain short form reorder-sam insert-size -o r.bam", "recipe prep",
                       "chain materialize taps", "chain materialize merge",
                       "chain keep + qc", "chain short form resumed from r.bam",
                       "recipe prep qc", "chain qc wgs materialized", "sort-sam cram",
                       "clean-sam cram long reads", "sam-format-converter",
                       "sam-format-converter cram", "compare-s-a-ms",
                       "compare-s-a-ms lenient", "check-terminator-block", "chain vcf copy",
                       "chain vcf genotype-concordance",
                       "chain vcf 200,000 records", "gather-vcfs 2 x 200,000 records", "merge-vcfs 2 x 200,000 records",
                       "chain vcf wide lines",
                       "chain vcf 100,000 contig lines", "split-vcfs",
                       "make-sites-only-vcf", "make-vcf-sample-name-map",
                       "chain vcf sites split 200,000 records",
                       "make-sites-only-vcf wide samples",
                       "make-sites-only-vcf at the header cap",
                       "make-sites-only-vcf 200,000 format keys",
                       "split-vcfs dictionary at the cap",
                       "extract-sequences negative interval", "bam-to-bfq fixture",
                           "fastq-to-sam fixture", "sam-to-fastq fixture",
                           "sam-to-fastq-with-tags fixture", "revert-sam fixture",
                           "chain fastq four read-level collectors fixture",
                           "mark-illumina-adapters fixture",
                           "chain mark-illumina-adapters insert-size fixture",
                           "merge-bam-alignment fixture",
                           "merge-bam-alignment queryname fixture",
                           "mark-duplicates-with-mate-cigar fixture",
                           "mark-duplicates-with-mate-cigar spill fixture",
                           "simple-mark-duplicates-with-mate-cigar fixture",
                           "chain mark-duplicates-with-mate-cigar insert-size fixture",
                           "umi-aware-mark-duplicates-with-mate-cigar fixture",
                           "umi-aware-mark-duplicates-with-mate-cigar spill fixture",
                           "umi-aware-mark-duplicates-with-mate-cigar 40,000 records",
                           "chain umi-aware-mark-duplicates-with-mate-cigar insert-size fixture",
                           "independent-replicate fixture",
                           "check-fingerprint fixture", "check-fingerprint vcf fixture",
                           "chain check-fingerprint insert-size fixture",
                           "convert-haplotype-database-to-vcf fixture",
                           "lift-over-haplotype-map fixture",
                           "check-fingerprint map 100k fixture",
                           "crosscheck-fingerprints rg20 fixture",
                           "crosscheck-fingerprints libraries threads fixture",
                           "crosscheck-fingerprints map 100k fixture",
                           "crosscheck-read-group-fingerprints rg20 fixture",
                           "cluster-crosscheck 10000 rows fixture",
                           "chain crosscheck-fingerprints insert-size fixture",
                           "extract-fingerprint p0 fixture", "extract-fingerprint deep fixture",
                           "extract-fingerprint map 100k fixture",
                           "identify-contaminant mix_rate fixture",
                           "calculate-fingerprint rg20 fixture",
                           "calculate-fingerprint people vcf fixture",
                           "calculate-fingerprint map 100k fixture",
                           "chain extract-fingerprint insert-size fixture",
                           "validate-sam example many unsorted fixture",
                           "validate-sam example many coordinate fixture",
                           "validate-sam example many sam text fixture",
                           "validate-sam example many coordinate indexed fixture",
                           "sam-error defaults fixture",
                           "bait-designer fixture", "quality-yield-flow fixture",
                           "illumina-lane fixture", "check-illumina-directory fixture",
                           "hi-seq-x-pf-fail fixture", "extract-illumina-barcodes fixture",
                           "illumina-basecalling fixture",
                           "illumina-basecalls-to-fastq fixture",
                           "illumina-basecalls-to-sam fixture",
                           "bpm-to-normalization-manifest-csv fixture",
                           "compare-gtc-files fixture",
                           "create-extended-illumina-manifest fixture",
                           "gtc-to-vcf fixture",
                           "vcf-to-adpc fixture",
                           "fastq fixture",
                           "variant-qc fixture",
                           "stratified-concordance fixture",
                           "identity fixture",
                           "contamination fixture",
                           "relatedness fixture",
                           "fragment fixture"]
    for r in rows:
        # A row whose input a script writes first runs both in one `sh -c`.
        shell = r.argv[0] in ("sh", "/bin/sh") and r.argv[1:2] == ["-c"] and "{bin}" in r.argv[2]
        assert (r.argv[0] == "{bin}" or shell) and r.max_rss_mib > 0, r.name
        if r.tier == "fixture":
            # A need under target/ is a build output, absent from a fresh
            # checkout: `make memgate` builds it before the run, so its
            # recipe must name it. Every other need is a committed file.
            built = [need for need in r.needs if need.startswith("target/")]
            assert all(f"--example {Path(need).name}" in MEMGATE_RECIPE for need in built), r.name
            assert all((ROOT / need).is_file() for need in r.needs if need not in built), r.name
        else:
            assert r.needs and all(need.startswith("~/data/") for need in r.needs), r.name


@pytest.mark.parametrize("text, message", [
    ("", "no [[command]]"),
    ("[[command]]\nargv = ['x']\nmax_rss_mib = 1\n", "no name"),
    ("[[command]]\nname = 'a'\nargv = ['x']\n", "a: max_rss_mib must be a number above 0"),
    ("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 0\n", "max_rss_mib must be a number above 0"),
    ("[[command]]\nname = 'a'\nargv = []\nmax_rss_mib = 1\n", "a: argv must be a list of strings"),
    ("[[command]]\nname = 'a'\nargv = 'x'\nmax_rss_mib = 1\n", "a: argv must be a list of strings"),
    ("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 1\nrss = 2\n", "a: unknown key 'rss'"),
    ("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 1\ntier = 'big'\n", "a: tier must be one of"),
    ("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 1\nmax_spill_mib = 1\n", "needs spill_dir"),
    ("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 1\nmax_seconds = 0.001\n",
     "a: max_seconds must be at least 0.05"),
    ("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 1\n" * 2, "a: the name is used twice"),
    ("[[commands]]\nname = 'a'\n", "unknown table 'commands'"),
    ("name = ", "not TOML"),
])
def test_a_bad_table_is_refused_with_the_row_and_the_key(text, message):
    with pytest.raises(memgate.TableError, match=message.replace("[", r"\[")):
        memgate.parse_table(text)


def test_a_row_within_its_limits_passes_and_leaves_no_file(tmp_path):
    measured = memgate.measure(row(mib=20, max_seconds=60), Path("unused"), tmp_path)
    assert measured.status == "ok", measured.note
    assert 20 <= measured.rss_mib < 200 and 0 <= measured.seconds < 60
    assert measured.spill_mib is None
    assert list(tmp_path.iterdir()) == []


def test_a_row_over_its_rss_limit_fails(tmp_path):
    measured = memgate.measure(row(mib=120, max_rss_mib=60), Path("unused"), tmp_path)
    assert measured.status == "over" and "MiB over 60" in measured.note
    assert measured.rss_mib >= 120
    assert list(tmp_path.iterdir()) == []


def test_a_row_over_its_time_or_spill_limit_fails(tmp_path):
    slow = memgate.measure(row(spill=1, max_seconds=0.1, spill_dir="{out}/tmp"), Path("unused"), tmp_path)
    assert slow.status == "over" and "s over 0" in slow.note
    spilled = memgate.measure(row(spill=8, spill_dir="{out}/tmp", max_spill_mib=4), Path("unused"), tmp_path)
    assert spilled.status == "over" and "spill 8 MiB over 4" in spilled.note
    within = memgate.measure(row(spill=8, spill_dir="{out}/tmp", max_spill_mib=16), Path("unused"), tmp_path)
    assert within.status == "ok" and 8 <= within.spill_mib < 16


def test_a_failing_command_fails_the_row_with_its_first_line(tmp_path):
    bad = memgate.Row(name="bad", argv=[sys.executable, "-c", "import sys; sys.exit('went wrong')"],
                      max_rss_mib=100)
    measured = memgate.measure(bad, Path("unused"), tmp_path)
    assert measured.status == "failed" and "exit 1: went wrong" in measured.note


def test_a_missing_input_fails_a_fixture_row_and_skips_a_scale_row(tmp_path):
    missing = str(tmp_path / "none.bam")
    assert memgate.measure(row(needs=[missing]), Path("unused"), tmp_path).status == "failed"
    scale = row(needs=[missing], tier="scale")
    skipped = memgate.measure(scale, Path("unused"), tmp_path)
    assert skipped.status == "skipped" and "missing" in skipped.note
    assert memgate.measure(scale, Path("unused"), tmp_path, strict=True).status == "failed"


def test_the_report_names_each_row_its_numbers_and_its_verdict(tmp_path):
    results = [memgate.measure(row(mib=10, max_seconds=60), Path("unused"), tmp_path),
               memgate.measure(row(name="big", mib=120, max_rss_mib=60), Path("unused"), tmp_path)]
    text = memgate.render(results)
    lines = text.splitlines()
    assert lines[0].split()[:2] == ["command", "tier"]
    assert lines[1].startswith("hold") and lines[1].rstrip().endswith("ok")
    assert "over: RSS" in lines[2]
    markdown = memgate.render(results, markdown=True)
    assert markdown.splitlines()[1].startswith("|---|") and "| big | fixture |" in markdown


def test_main_lists_filters_and_reports_usage_errors(tmp_path, capsys):
    table = tmp_path / "table.toml"
    table.write_text("[[command]]\nname = 'a'\nargv = ['x']\nmax_rss_mib = 1\n"
                     "[[command]]\nname = 'b'\ntier = 'scale'\nargv = ['y']\nmax_rss_mib = 2\n")
    assert memgate.main(["--table", str(table), "--list"]) == 0
    assert capsys.readouterr().out == "a\tfixture\t1 MiB\tx\n"
    assert memgate.main(["--table", str(table), "--list", "--tier", "all"]) == 0
    assert capsys.readouterr().out.count("\n") == 2
    assert memgate.main(["--table", str(table), "--list", "--only", "b"]) == 0
    assert capsys.readouterr().out.startswith("b\tscale")
    assert memgate.main(["--table", str(table), "--only", "c"]) == 2
    assert "no row named 'c'" in capsys.readouterr().err
    assert memgate.main(["--table", str(tmp_path / "none.toml")]) == 2
    table.write_text("[[command]]\nname = 'a'\n")
    assert memgate.main(["--table", str(table)]) == 2
    assert "a: argv must be a list of strings" in capsys.readouterr().err
