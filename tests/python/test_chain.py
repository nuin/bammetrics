"""chain and step from Python (docs/python.md, docs/chaining.md) on the
committed fixtures: chained equals staged, the plan file equals the inline
steps, the bytes the command writes, Run.stages and Run.metrics, one error
per misuse, pickling and the GIL release. The byte comparisons with the
command need target/release/bammetrics (`cargo build --release`)."""
import ast
import concurrent.futures
import copy
import pickle
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

import bammetrics as bm
from test_mirror import ticks_during

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data"
MARKDUP = DATA / "markdup.bam"
BAM = DATA / "insert_size.bam"
QUERYNAME = DATA / "duplicate_marking.bam"
ARTIFACT = DATA / "artifact.bam"
REFERENCE = DATA / "ref_100k.fa"
STUB = ROOT / "bammetrics.pyi"
CLI = ROOT / "target" / "release" / "bammetrics"

needs_cli = pytest.mark.skipif(not CLI.exists(), reason="needs `cargo build --release`")

# The four collectors of both documented examples, as chain steps and as
# the extension qc gives each file.
# The materialized steps that hand a BAM on: like a transform, no output.
LEAVES = ('merge_sam_files', 'gather_bam_files', 'position_based_downsample_sam')

TAPS = {
    "alignment_summary": ".alignment_summary_metrics",
    "insert_size": ".insert_size_metrics",
    "quality_yield": ".quality_yield_metrics",
    "duplicate_metrics": ".duplicate_metrics",
}


def body(path):
    """A metrics file without its StringHeader lines (command line, clock)."""
    lines = Path(path).read_text().splitlines()
    return [line for line in lines
            if not line.startswith("# ") and line != "## htsjdk.samtools.metrics.StringHeader"]


def masked(path):
    """A written file with the Started on line (the run's clock) masked, in the
    Picard text form and among the `headers` of the JSON form."""
    lines = Path(path).read_bytes().split(b"\n")
    return b"\n".join(b"# Started on: <time>" if line.startswith(b"# Started on:")
                      else b'"Started on: <time>"' if line.lstrip().startswith(b'"Started on:')
                      else line
                      for line in lines)


def bam(path):
    """The header lines of a BAM without the CL field of each @PG line, and
    every record as SAM text."""
    with pysam.AlignmentFile(str(path)) as reads:
        lines = [
            "\t".join(f for f in line.split("\t")
                      if not (line.startswith("@PG") and f.startswith("CL:")))
            for line in str(reads.header).splitlines()
        ]
        return lines, [record.to_string() for record in reads]


def names(directory):
    return sorted(p.name for p in Path(directory).iterdir())


def markdup_steps():
    """The first documented example: mark-duplicates, four collectors on the
    marked records, the marked BAM with its index."""
    return [bm.step("mark_duplicates"), *TAPS, bm.step("write", index=True)]


def taps_steps():
    """The second documented example: four collectors with options."""
    return [
        bm.step("quality_yield", use_original_qualities=False),
        bm.step("alignment_summary", metric_accumulation_level=["SAMPLE", "LIBRARY"],
                stop_after=8),
        bm.step("insert_size", minimum_pct=0.1),
        "duplicate_metrics",
    ]


def test_chained_equals_staged(tmp_path):
    staged = tmp_path / "staged.marked.bam"
    rows = bm.mark_duplicates(MARKDUP, output=staged,
                              metrics_file=tmp_path / "staged.marked.duplication_metrics")
    bm.collect_alignment_summary_metrics(staged, reference_sequence=REFERENCE,
                                         output=tmp_path / "staged.alignment_summary_metrics")
    bm.collect_insert_size_metrics(staged, output=tmp_path / "staged.insert_size_metrics")
    bm.collect_quality_yield_metrics(staged, output=tmp_path / "staged.quality_yield_metrics")
    bm.collect_duplicate_metrics(staged, output=tmp_path / "staged.duplicate_metrics")
    bm.collect_gc_bias_metrics(staged, reference_sequence=REFERENCE,
                               output=tmp_path / "staged.gc_bias.detail_metrics",
                               summary_output=tmp_path / "staged.gc_bias.summary_metrics")

    steps = [bm.step("mark_duplicates"), *TAPS, "gc_bias", "write"]
    run = bm.chain(MARKDUP, steps, reference=REFERENCE, output=tmp_path / "chain")
    assert isinstance(run, bm.Run) and run.exit_code == 0 and run.errors == {}
    staged_metrics = [n for n in names(tmp_path) if n.startswith("staged.") and "metrics" in n]
    assert len(staged_metrics) == 7
    for name in staged_metrics:
        chained = tmp_path / name.replace("staged.", "chain.", 1)
        assert body(chained) == body(tmp_path / name), name
    chain_header, chain_records = bam(tmp_path / "chain.marked.bam")
    staged_header, staged_records = bam(staged)
    assert chain_header == staged_header
    assert chain_records == staged_records and len(chain_records) == 36
    # The rows the staged function returned are the rows of the chain's file.
    marked = run.metrics["mark-duplicates"]["classes"][0]["rows"]
    assert [r["LIBRARY"] for r in marked] == [r["LIBRARY"] for r in rows]
    assert [r["READ_PAIR_DUPLICATES"] for r in marked] == [r["READ_PAIR_DUPLICATES"] for r in rows]
    assert run.metrics["insert-size"] == bm.read_metrics(tmp_path / "chain.insert_size_metrics")


def test_a_chain_without_a_transform_writes_the_files_of_qc(tmp_path):
    run = bm.chain(BAM, ["quality_yield", "alignment_summary", "insert_size",
                         "duplicate_metrics"], output=tmp_path / "c" / "s")
    bm.qc(BAM, output=tmp_path / "q" / "s", report=False)
    assert sorted(Path(f).name for f in run.files) == sorted("s" + ext for ext in TAPS.values())
    for extension in TAPS.values():
        chained = masked(tmp_path / "c" / ("s" + extension))
        assert chained.replace(b"/c/s.", b"/q/s.") == masked(tmp_path / "q" / ("s" + extension))
    assert set(run.metrics) == {"quality-yield", "alignment-summary", "insert-size",
                                "duplicate-metrics"}
    assert run.verdict is None and run.manifest is None and run._repr_html_() is None
    assert [s.status for s in run.stages] == ["ok"] * 4
    assert all(s.records_in is None and s.segment == 1 for s in run.stages)


@needs_cli
def test_chain_writes_the_bytes_the_command_writes(tmp_path, monkeypatch):
    a, b = tmp_path / "cli", tmp_path / "py"
    a.mkdir()
    b.mkdir()
    done = subprocess.run(
        [str(CLI), "chain", str(MARKDUP), "-R", str(REFERENCE), "-o", "s", "--also", "json",
         "+", "quality-yield", "+", "mark-duplicates", "--remove-duplicates",
         "+", "insert-size", "--minimum-pct", "0.1", "--level", "SAMPLE", "--level", "LIBRARY",
         "+", "write", "--index", "--md5"],
        cwd=a, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    monkeypatch.chdir(b)
    run = bm.chain(MARKDUP, [
        "quality_yield",
        bm.step("mark_duplicates", remove_duplicates=True),
        bm.step("insert_size", minimum_pct=0.1,
                metric_accumulation_level=["SAMPLE", "LIBRARY"]),
        bm.step("write", index=True, md5=True),
    ], reference=REFERENCE, output="s", also="json")
    assert names(a) == names(b) == sorted(Path(f).name for f in run.files)
    assert "s.marked.bam.md5" in names(a) and "s.in.quality_yield_metrics.json" in names(a)
    for name in names(a):
        assert masked(a / name) == masked(b / name), name
    assert run.prefix == "s"


@pytest.mark.parametrize("plan, steps, keywords", [
    ("chain_markdup.toml", markdup_steps,
     {"source": "tests/data/markdup.bam", "reference": "tests/data/ref_100k.fa"}),
    ("chain_taps.toml", taps_steps,
     {"source": "tests/data/insert_size.bam", "format": ["picard", "json"], "sample": "S1"}),
])
def test_the_plan_file_equals_the_inline_steps(tmp_path, monkeypatch, plan, steps, keywords):
    # The plan files name their inputs from the repository root.
    monkeypatch.chdir(ROOT)
    a, b = tmp_path / "plan", tmp_path / "inline"
    from_plan = bm.chain(plan=DATA / plan, output=a / "s")
    inline = bm.chain(steps=steps(), output=b / "s", **keywords)
    assert names(a) == names(b) and len(names(a)) == len(from_plan.files)
    for name in names(a):
        if name.endswith(".bam"):
            # The @PG CL names the metrics file under each prefix.
            assert bam(a / name) == bam(b / name)
        elif not name.endswith(".bai"):
            assert masked(a / name).replace(b"/plan/s.", b"/inline/s.") == masked(b / name), name
    assert [(s.verb, s.role, s.status, s.reads, s.leaves, s.segment, s.records_in,
             s.records_out, s.changed) for s in from_plan.stages] == [
        (s.verb, s.role, s.status, s.reads, s.leaves, s.segment, s.records_in,
         s.records_out, s.changed) for s in inline.stages]
    assert list(from_plan.metrics) == list(inline.metrics)
    assert from_plan.sample == inline.sample
    text = bm.chain(plan=DATA / plan, output=a / "s", dry_run=True)
    assert text.replace("/plan/s", "/inline/s") == bm.chain(
        steps=steps(), output=b / "s", dry_run=True, **keywords)


def test_a_keyword_replaces_the_plan_files_value(tmp_path, monkeypatch):
    monkeypatch.chdir(ROOT)
    run = bm.chain(QUERYNAME, plan=DATA / "chain_markdup.toml", output=tmp_path / "s",
                   reference=None)
    assert run.stages[0].records_in == 13
    with pysam.AlignmentFile(str(tmp_path / "s.marked.bam")) as marked:
        assert marked.header["HD"]["SO"] == "queryname"
    with pytest.raises(bm.UsageError, match="--plan gives the steps"):
        bm.chain(plan=DATA / "chain_markdup.toml", steps=["insert_size"], output=tmp_path / "t")
    with pytest.raises(bm.InputError, match=r"nope.toml: .* \(from --plan\)"):
        bm.chain(plan=tmp_path / "nope.toml")
    bad = tmp_path / "bad.toml"
    bad.write_text('[chain]\nsorce = "x.bam"\n')
    with pytest.raises(bm.UsageError, match=r"bad.toml:2: \[chain\]: unknown key sorce\n"
                                            "  did you mean source"):
        bm.chain(plan=bad)
    # write --index writes no .bai of a stream that is not coordinate sorted.
    assert names(tmp_path) == ["bad.toml", "s.alignment_summary_metrics", "s.duplicate_metrics",
                               "s.insert_size_metrics", "s.marked.bam",
                               "s.marked.duplication_metrics", "s.quality_yield_metrics"]


def test_no_step_writes_the_plan_file(tmp_path):
    """The chain reads its plan file, so a step that names it as its output
    (by its name or through a link) is a UsageError and the plan stays whole;
    a plan that is not text is one too."""
    plan = tmp_path / "plan.toml"
    link = tmp_path / "link.toml"
    link.symlink_to(plan)
    for output in (plan, link):
        text = (f'[chain]\nsource = "{BAM}"\noutput-prefix = "{tmp_path / "s"}"\n'
                f'[[step]]\nverb = "quality-yield"\n[[step]]\nverb = "insert-size"\n'
                f'output = "{output}"\n')
        plan.write_text(text)
        for given in (plan, link):
            with pytest.raises(bm.UsageError, match=r"step 2 \(insert-size\): .*\.toml is an "
                                                    "input; writing it would destroy it"):
                bm.chain(plan=given)
            assert plan.read_text() == text
    binary = tmp_path / "binary.toml"
    binary.write_bytes(b"\xff\xfe\x00")
    with pytest.raises(bm.UsageError, match=r"binary.toml: not a plan file: it is not UTF-8 "
                                            r"text \(from --plan\)"):
        bm.chain(plan=binary)
    assert names(tmp_path) == ["binary.toml", "link.toml", "plan.toml"]


def test_panel_names_the_baits_and_the_targets_of_hs_metrics(tmp_path):
    """The command's error for missing intervals names --panel, so a step
    takes panel= too: one file as BAIT_INTERVALS and TARGET_INTERVALS."""
    targets = DATA / "targets.interval_list"
    with pytest.raises(bm.UsageError, match="Use --panel FILE when baits and targets are the "
                                            "same file"):
        bm.chain(BAM, ["hs_metrics"], output=tmp_path / "none")
    step = bm.step("hs_metrics", panel=targets, sample_size=1000)
    assert step.args == [f"--panel={targets}", "--sample-size=1000"]
    one = bm.chain(BAM, [step], reference=REFERENCE, output=tmp_path / "one")
    bm.chain(BAM, [bm.step("hs_metrics", bait_intervals=targets, target_intervals=targets,
                           sample_size=1000)],
             reference=REFERENCE, output=tmp_path / "two")
    assert list(one.metrics) == ["hs-metrics"]
    assert body(tmp_path / "one.hs_metrics") == body(tmp_path / "two.hs_metrics")
    assert all(copied == step for copied in round_trips(step))


def test_a_materialized_step_equals_its_tool_on_the_staged_file(tmp_path):
    """merge_sam_files and calculate_read_group_checksum have neither a stage
    nor a collector: each runs on a file of the stream at its position
    (docs/chaining.md, "Materialize"). wgs is a tap since 1.6.0 and equals
    its tool on the same file."""
    staged = tmp_path / "staged.bam"
    bm.chain(MARKDUP, [bm.step("add_comments_to_bam", comment=["c"]),
                       bm.step("write", output=staged)])
    bm.collect_wgs_metrics(staged, reference_sequence=REFERENCE,
                           output=tmp_path / "staged.wgs_metrics")
    run = bm.chain(MARKDUP, [bm.step("add_comments_to_bam", comment=["c"]),
                             bm.step("wgs", reference_sequence=REFERENCE),
                             bm.step("calculate_read_group_checksum",
                                     output=tmp_path / "chain.md5"),
                             bm.step("merge_sam_files", input=[MARKDUP]),
                             "insert_size"],
                   output=tmp_path / "chain")
    assert run.exit_code == 0, run.errors
    assert [(s.verb, s.role, s.leaves) for s in run.stages] == [
        ("add-comments-to-bam", "transform", "commented"),
        ("wgs", "tap", None),
        ("calculate-read-group-checksum", "materialize", None),
        ("merge-sam-files", "materialize", "merged"),
        ("insert-size", "tap", None),
    ]
    assert body(tmp_path / "chain.commented.wgs_metrics") == body(
        tmp_path / "staged.wgs_metrics")
    assert (tmp_path / "chain.md5").read_text() == bm.calculate_read_group_checksum(
        staged, output=tmp_path / "staged.md5")[0]["checksum"]
    inserts = bm.read_metrics(tmp_path / "chain.insert_size_metrics")
    pairs = inserts["classes"][0]["rows"][0]["READ_PAIRS"]
    staged_pairs = bm.collect_insert_size_metrics(MARKDUP)[0]["READ_PAIRS"]
    assert pairs == 2 * staged_pairs


def test_stages_hold_each_steps_status_files_and_record_counts(tmp_path):
    run = bm.chain(MARKDUP, ["quality_yield", bm.step("mark_duplicates", as_="dedup",
                                                      remove_duplicates=True),
                             "insert_size", bm.step("write", index=True)],
                   output=tmp_path / "s")
    assert [(s.number, s.verb, s.role, s.reads, s.leaves, s.segment) for s in run.stages] == [
        (1, "quality-yield", "tap", "in", None, 1),
        (2, "mark-duplicates", "transform", "in", "dedup", 1),
        (3, "insert-size", "tap", "dedup", None, 2),
        (4, "write", "write", "dedup", None, 2),
    ]
    assert all(s.status == "ok" and s.error is None for s in run.stages)
    marked = run.stages[1]
    assert (marked.records_in, marked.records_out, marked.changed) == (36, 19, 16)
    with pysam.AlignmentFile(str(tmp_path / "s.dedup.bam")) as written:
        assert sum(1 for _ in written) == marked.records_out
    assert [s.records_in for s in run.stages if s.role != "transform"] == [None] * 3
    assert [[Path(f).name for f in s.files] for s in run.stages] == [
        ["s.in.quality_yield_metrics"], ["s.dedup.duplication_metrics"],
        ["s.insert_size_metrics"], ["s.dedup.bam", "s.dedup.bai"]]
    assert run.files == [f for s in run.stages for f in s.files]
    assert repr(marked) == ('Stage(number=2, verb="mark-duplicates", role="transform", '
                            'status="ok", records_in=36, records_out=19, changed=16)')
    # A qc or collect run has no stage.
    assert bm.collect(BAM, metrics=["insert-size"], output=tmp_path / "c").stages == []


def test_metrics_are_keyed_by_verb_stream_and_file(tmp_path):
    run = bm.chain(MARKDUP, ["quality_yield", "mark_duplicates", "quality_yield", "gc_bias"],
                   reference=REFERENCE, output=tmp_path / "s")
    assert list(run.metrics) == ["in.quality-yield", "mark-duplicates", "quality-yield",
                                 "gc-bias", "gc-bias.summary"]
    for key, name in [("in.quality-yield", "s.in.quality_yield_metrics"),
                      ("mark-duplicates", "s.marked.duplication_metrics"),
                      ("gc-bias.summary", "s.gc_bias.summary_metrics")]:
        assert repr(run.metrics[key]) == repr(bm.read_metrics(tmp_path / name)), key
    # A tool that names its files when it finishes, and two taps of one tool
    # on one stream: no file is lost.
    run = bm.chain(ARTIFACT, [
        "sequencing_artifact", "quality_yield",
        bm.step("quality_yield", output=tmp_path / "second.txt", use_original_qualities=False),
    ], reference=REFERENCE, output=tmp_path / "a")
    assert list(run.metrics) == [
        "sequencing-artifact.pre_adapter_detail_metrics",
        "sequencing-artifact.pre_adapter_summary_metrics",
        "sequencing-artifact.bait_bias_detail_metrics",
        "sequencing-artifact.bait_bias_summary_metrics",
        "sequencing-artifact.error_summary_metrics",
        "quality-yield", "quality-yield#3"]
    assert run.metrics["quality-yield#3"] == bm.read_metrics(tmp_path / "second.txt")


def test_formats_and_also_add_files_beside_each_metrics_file(tmp_path):
    run = bm.chain(BAM, ["insert_size"], output=tmp_path / "s", format=["picard", "json"],
                   also=["tsv", "markdown"], sample="S1")
    assert [Path(f).name for f in run.files] == [
        "s.insert_size_metrics", "s.insert_size_metrics.json", "s.insert_size_metrics.tsv",
        "s.report.md"]
    assert run.sample == "S1" and list(run.metrics) == ["insert-size"]
    assert bm.read_table(tmp_path / "s.insert_size_metrics.json").sample == "S1"
    both = bm.chain(BAM, ["quality_yield", bm.step("insert_size", format="picard,csv")],
                    output=tmp_path / "t", format="picard")
    assert [Path(f).name for f in both.files] == [
        "t.quality_yield_metrics", "t.insert_size_metrics", "t.insert_size_metrics.csv"]


def test_dry_run_returns_the_plan_and_runs_nothing(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    text = bm.chain(MARKDUP, markdup_steps(), reference=REFERENCE, output="s", dry_run=True)
    assert isinstance(text, str)
    assert text.startswith(f"chain plan for {MARKDUP}\n")
    assert "segment 2  a second read of" in text and "s.marked.bam, s.marked.bai" in text
    assert text.endswith("nothing ran: this is a plan\n")
    assert names(tmp_path) == []
    if CLI.exists():
        done = subprocess.run(
            [str(CLI), "chain", str(MARKDUP), "-R", str(REFERENCE), "-o", "s", "--dry-run",
             "+", "mark-duplicates", "+", "alignment-summary", "+", "insert-size",
             "+", "quality-yield", "+", "duplicate-metrics", "+", "write", "--index"],
            cwd=tmp_path, capture_output=True, text=True)
        assert (done.returncode, done.stdout) == (0, text)


def test_a_step_is_checked_when_it_is_made():
    step = bm.step("mark_duplicates", remove_duplicates=True, comment=["a b", "c"], as_="dedup",
                   barcode_tag=None)
    assert isinstance(step, bm.Step)
    assert (step.verb, step.role) == ("mark-duplicates", "transform")
    assert step.options == {"remove_duplicates": True, "comment": ("a b", "c"), "as_": "dedup"}
    assert step.args == ["--remove-duplicates=true", "--comment=a b", "--comment=c",
                         "--as=dedup"]
    assert repr(step) == ("Step(\"mark-duplicates\", remove_duplicates=True, "
                          "comment=('a b', 'c'), as_='dedup')")
    # A verb reads in snake or kebab case, as its Picard class and as the name of
    # its function; the class and the function are other names of one step.
    forms = ["insert_size", "insert-size", "CollectInsertSizeMetrics",
             "collect_insert_size_metrics"]
    assert {bm.step(name, minimum_pct=0.1) for name in forms} == {bm.Step("insert_size",
                                                                           minimum_pct=0.1)}
    assert bm.step("insert_size") != bm.step("insert_size", minimum_pct=0.1)
    assert not bm.step("insert_size", minimum_pct=0.1) != bm.step("insert-size", minimum_pct=0.1)
    assert bm.step("insert_size") != "insert_size"
    write = bm.step("write", output=Path("out") / "x.bam", index=True, compression_level=9)
    assert (write.role, write.args) == ("write", ["--output=out/x.bam", "--index=true",
                                                  "--compression-level=9"])
    assert bm.step("quality_yield", use_original_qualities=False).args == [
        "--use-original-qualities=false"]


@pytest.mark.parametrize("call, error, message", [
    (lambda: bm.step("inser_size"), bm.UsageError,
     r'chain: unknown step "inser_size"\n  did you mean insert_size\?\n  steps: insert_size, '),
    (lambda: bm.step("inser-size"), bm.UsageError, r"did you mean insert-size\?"),
    (lambda: bm.Step("mark_duplicats"), bm.UsageError, r"did you mean mark_duplicates\?"),
    (lambda: bm.step("non_n_fasta_size"), bm.UsageError,
     "step non-n-fasta-size: NonNFastaSize reads a FASTA file and no BAM"),
    # FifoBuffer buffers a pipe, and a chain has none: its own reason, in every spelling.
    (lambda: bm.step("fifo_buffer"), bm.UsageError,
     "step fifo-buffer: FifoBuffer buffers the pipe between two commands and a chain has no "
     r"pipe: it cannot be a step\n  leave the step out, or put the buffer on a pipe outside"),
    (lambda: bm.step("FifoBuffer", buffer_size=1024), bm.UsageError, "a chain has no pipe"),
    (lambda: bm.chain(MARKDUP, ["mark_duplicates", "fifo-buffer", "write"]), bm.UsageError,
     r"fifo-buffer\)?: FifoBuffer buffers the pipe"),
    (lambda: bm.step("insert_size", minmum_pct=0.1), bm.UsageError,
     r'step insert-size: unknown keyword "minmum_pct"\n  did you mean minimum_pct\?\n'
     "  keywords: deviations, "),
    (lambda: bm.step("write", indx=True), bm.UsageError, r"did you mean index\?"),
    (lambda: bm.step("insert_size", input="x.bam"), bm.UsageError,
     "input is not a keyword of a step: the chain's source feeds every step"),
    (lambda: bm.step("mark_duplicates", output="x.bam"), bm.UsageError,
     r'mark-duplicates writes no BAM in a chain, add step\("write", output=...\) after it'),
    (lambda: bm.step("insert_size", as_="x"), bm.UsageError, 'unknown keyword "as_"'),
    (lambda: bm.step("insert_size", minimum_pct="0.1"), bm.UsageError,
     "step insert-size: minimum_pct takes a number, not str"),
    (lambda: bm.step("insert_size", histogram_width=1.5), bm.UsageError,
     "histogram_width takes an int, not float"),
    (lambda: bm.step("insert_size", include_duplicates=1), bm.UsageError,
     "include_duplicates takes True or False, not int"),
    (lambda: bm.step("insert_size", deviations=[1, 2]), bm.UsageError,
     "deviations takes one value, not a list"),
    (lambda: bm.step("insert_size", output=3), TypeError,
     "step insert-size: output takes a str or os.PathLike, not int"),
    (lambda: bm.step("mark_duplicates", comment="a\0b"), bm.UsageError,
     "comment cannot hold a NUL byte"),
    # A float no option can hold, and a list of texts with another type in it:
    # found here, not when the tap is built.
    (lambda: bm.step("insert_size", minimum_pct=float("nan")), bm.UsageError,
     "step insert-size: minimum_pct takes a finite number, not nan"),
    (lambda: bm.step("insert_size", minimum_pct=float("-inf")), bm.UsageError,
     "minimum_pct takes a finite number, not -inf"),
    (lambda: bm.step("mark_duplicates", program_record_id=float("inf")), bm.UsageError,
     "program_record_id takes a finite number, not inf"),
    (lambda: bm.step("insert_size", metric_accumulation_level=["SAMPLE", 1]), bm.UsageError,
     "step insert-size: metric_accumulation_level takes a list of str, not one holding int"),
    (lambda: bm.step("mark_duplicates", comment=("a", 2.5)), bm.UsageError,
     "comment takes a list of str, not one holding float"),
    (lambda: bm.step("insert_size", panel="targets.interval_list"), bm.UsageError,
     'step insert-size: unknown keyword "panel"'),
    (lambda: bm.step(3), TypeError, "verb"),
])
def test_a_misused_step_raises_when_it_is_made(call, error, message):
    with pytest.raises(error, match=message):
        call()


def stub_function(name):
    tree = ast.parse(STUB.read_text())
    return next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)


def test_a_step_takes_the_keywords_of_its_tools_function():
    """Every keyword the generated registry stub gives a tool's function is a
    keyword of its step, apart from the BAM a transform leaves to write and the
    stringency of the source, which belongs to the chain."""
    steps = {tool.verb.replace("-", "_"): tool for tool in bm.tools()}
    checked = 0
    for verb in steps:
        try:
            role = bm.step(verb).role
        except bm.UsageError:
            continue
        function = stub_function("".join(
            "_" + c.lower() if c.isupper() else c for c in steps[verb]).lstrip("_"))
        for keyword in (a.arg for a in function.args.kwonlyargs):
            if keyword == "output" and (role == "transform" or verb in LEAVES):
                with pytest.raises(bm.UsageError, match="writes no BAM in a chain"):
                    bm.step(verb, output=None)
            elif keyword == "validation_stringency":
                with pytest.raises(bm.UsageError, match="the chain reads the source"):
                    bm.step(verb, validation_stringency=None)
            else:
                assert bm.step(verb, **{keyword: None}).args == []
            checked += 1
    assert checked > 150


@pytest.mark.parametrize("call, error, message", [
    (lambda out: bm.chain(BAM, ["insert_size"], outptu=out), bm.UsageError,
     r'chain: unknown keyword "outptu"\n  did you mean output\?'),
    (lambda out: bm.chain(BAM, output=out), bm.UsageError, "no step: a chain needs at least one"),
    (lambda out: bm.chain(steps=["insert_size"], output=out), bm.UsageError, "missing BAM"),
    (lambda out: bm.chain(out + ".nope.bam", ["insert_size"], output=out), bm.InputError,
     r"nope.bam not found \(from BAM\)"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, reference=out + ".fa"),
     bm.InputError, r"\.fa not found \(from -R\)"),
    (lambda out: bm.chain(BAM, ["inser_size"], output=out), bm.UsageError,
     "did you mean insert_size"),
    (lambda out: bm.chain(BAM, [3], output=out), TypeError,
     r"steps takes verb names and step\(...\) objects, not int"),
    (lambda out: bm.chain(5, ["insert_size"], output=out), TypeError,
     "chain: source takes a str or os.PathLike, not int"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, threads="2"), bm.UsageError,
     "chain: threads takes an int, not str"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, dry_run="yes"), bm.UsageError,
     "dry_run takes True or False, not str"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, also="junit"), bm.UsageError,
     "--also junit prints a verdict, and a chain has none"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, format="json"), bm.UsageError,
     "--format json starts with json: a chain names Picard files"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, sample="a\0b"), bm.UsageError,
     "sample cannot hold a NUL byte"),
    (lambda out: bm.chain(MARKDUP, ["mark_duplicates", bm.step("mark_duplicates", as_="marked")],
                          output=out),
     bm.UsageError, r"step 2 \(mark-duplicates\): the stream name marked is taken"),
    (lambda out: bm.chain(MARKDUP, ["insert_size", "insert_size"], output=out), bm.UsageError,
     "insert_size_metrics"),
    (lambda out: bm.chain(MARKDUP, [bm.step("write", output=out + ".cram")]), bm.UsageError,
     "a CRAM is written against the reference: give the chain -R FASTA"),
    (lambda out: bm.chain(MARKDUP, [bm.step("write", output=out + ".cram", index=True)],
                          reference=str(REFERENCE)),
     bm.UsageError, "no index is written beside a CRAM"),
    (lambda out: bm.chain(MARKDUP, [bm.step("write", output=out + ".sam", index=True)]),
     bm.UsageError, "an index needs a BAM: SAM text has none"),
    (lambda out: bm.chain(MARKDUP, [bm.step("write", output=out + ".bam", output_format="fastq")]),
     bm.UsageError, "expected bam, sam or cram"),
    (lambda out: bm.chain(MARKDUP, [bm.step("write", output=MARKDUP)]), bm.UsageError,
     "is an input; writing it would destroy it"),
    (lambda out: bm.chain(MARKDUP, ["hs_metrics"], output=out), bm.UsageError,
     r"step 1 \(hs-metrics\): missing --target-intervals \(Picard: TARGET_INTERVALS\)"),
    (lambda out: bm.chain(MARKDUP, ["insert_size", "gc_bias"], output=out), bm.UsageError,
     r"step 2 \(gc-bias\): missing --reference-sequence"),
    (lambda out: bm.chain(MARKDUP, [bm.step("mark_duplicates",
                                            duplicate_scoring_strategy="NOPE")], output=out),
     bm.UsageError, r"step 1 \(mark-duplicates\): DUPLICATE_SCORING_STRATEGY=NOPE: expected "),
    (lambda out: bm.chain(MARKDUP, [bm.step("mark_duplicates", as_="in")], output=out),
     bm.UsageError, "the stream name in is taken: it names the source"),
    (lambda out: bm.chain(MARKDUP, [bm.step("write", compression_level=11)], output=out),
     bm.UsageError, r'step 1 \(write\): expected 0 to 9, got "11"'),
    (lambda out: bm.chain(MARKDUP, [bm.step("insert_size", output="-"),
                                    bm.step("write", output="-")], output=out),
     bm.UsageError, "both write standard output; it takes one file"),
    (lambda out: bm.chain(DATA / "insert_size.cram", ["insert_size"], output=out), bm.UsageError,
     "is a CRAM: give the reference"),
    # An empty prefix would name hidden files (.insert_size_metrics) in the
    # working directory; an empty file name names no file.
    (lambda out: bm.chain(BAM, ["insert_size"], output=""), bm.UsageError,
     r"chain: the output prefix is empty \(from -o\)"),
    (lambda out: bm.chain(BAM, [bm.step("insert_size", output="")], output=out), bm.UsageError,
     r"step 1 \(insert-size\): --output names no file: its value is empty"),
    (lambda out: bm.chain(BAM, [bm.step("write", output="")], output=out), bm.UsageError,
     r"step 1 \(write\): --output names no file: its value is empty"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, also=["json", 1]), bm.UsageError,
     "chain: also takes a list of str, not one holding int"),
    (lambda out: bm.chain(BAM, ["insert_size"], output=out, sample=float("nan")),
     bm.UsageError, "chain: sample takes a finite number, not nan"),
])
def test_a_misused_chain_raises_before_anything_runs(tmp_path, call, error, message):
    with pytest.raises(error, match=message) as caught:
        call(str(tmp_path / "s"))
    assert names(tmp_path) == []
    assert getattr(caught.value, "run", None) is None


def test_a_failing_tap_fails_alone(tmp_path):
    with pytest.raises(bm.InputError, match=r"chain: 1 step\(s\) failed: step 1 "
                                            r"\(quality-yield\): .* should be coordinate "
                                            "sorted") as caught:
        bm.chain(QUERYNAME, [bm.step("quality_yield", assume_sorted=False), "mark_duplicates",
                             "insert_size", "write"], output=tmp_path / "s")
    run = caught.value.run
    assert isinstance(run, bm.Run) and run.exit_code == 1
    assert [s.status for s in run.stages] == ["failed", "ok", "ok", "ok"]
    assert list(run.errors) == ["step 1 (quality-yield)"]
    assert run.errors["step 1 (quality-yield)"] == run.stages[0].error
    assert run.stages[0].files == [] and list(run.metrics) == ["mark-duplicates", "insert-size"]
    assert names(tmp_path) == ["s.insert_size_metrics", "s.marked.bam",
                               "s.marked.duplication_metrics"]
    assert sorted(Path(f).name for f in run.files) == names(tmp_path)


def test_a_failing_transform_stops_its_segment(tmp_path):
    # insert_size.bam has no read group, which MarkDuplicates needs.
    with pytest.raises(OSError, match=r"chain: 1 step\(s\) failed: step 2 \(mark-duplicates\): "
                                      r".*; 1 stopped; 2 not run$") as caught:
        bm.chain(BAM, ["quality_yield", "mark_duplicates", "insert_size", "write"],
                 output=tmp_path / "s")
    run = caught.value.run
    assert [s.status for s in run.stages] == ["stopped", "failed", "not_run", "not_run"]
    assert run.stages[0].error.startswith("stopped: step 2 (mark-duplicates) failed: ")
    assert run.stages[2].error.startswith("not run: step 2 (mark-duplicates) failed: ")
    assert len(run.errors) == 4 and run.files == [] and run.metrics == {}
    assert names(tmp_path) == []


def round_trips(value):
    """copy, deepcopy and pickle of `value`. The pickled bytes are made here,
    from objects this test built: nothing untrusted is loaded."""
    return [copy.copy(value), copy.deepcopy(value), pickle.loads(pickle.dumps(value))]


STAGE_FIELDS = ("number", "verb", "role", "status", "error", "reads", "leaves", "segment",
                "files", "records_in", "records_out", "changed")


def test_steps_stages_and_chain_runs_copy_and_pickle(tmp_path):
    step = bm.step("mark_duplicates", remove_duplicates=True, comment=["a", "b"],
                   metrics_file=tmp_path / "m.txt")
    for other in round_trips(step):
        assert isinstance(other, bm.Step) and other == step and hash(other) == hash(step)
        assert (other.verb, other.role, other.args, other.options) == (
            step.verb, step.role, step.args, step.options)
    run = bm.chain(MARKDUP, ["quality_yield", step, "insert_size", "write"],
                   output=tmp_path / "s")
    for other in round_trips(run):
        assert isinstance(other, bm.Run)
        assert (other.sample, other.prefix, other.files, other.manifest, other.exit_code,
                other.errors, other.verdict) == (run.sample, run.prefix, run.files, None, 0,
                                                 {}, None)
        assert repr(other.metrics) == repr(run.metrics)  # NaN cells: repr, not ==
        assert [[getattr(s, f) for f in STAGE_FIELDS] for s in other.stages] == [
            [getattr(s, f) for f in STAGE_FIELDS] for s in run.stages]
    # A qc run keeps pickling, with no stage.
    qc = bm.qc(BAM, output=tmp_path / "q")
    assert pickle.loads(pickle.dumps(qc)).stages == []


def test_a_failed_chain_pickles_with_its_run(tmp_path):
    with pytest.raises(bm.InputError) as caught:
        bm.chain(BAM, ["mark_duplicates", "write"], output=tmp_path / "s")
    run = pickle.loads(pickle.dumps(caught.value.run))
    assert [s.status for s in run.stages] == ["failed", "not_run"]
    assert run.errors == caught.value.run.errors


def test_steps_and_a_chain_run_cross_a_process_pool(tmp_path):
    steps = [bm.step("mark_duplicates", remove_duplicates=True),
             bm.step("insert_size", minimum_pct=0.1), "write"]
    with concurrent.futures.ProcessPoolExecutor(1) as pool:
        run = pool.submit(bm.chain, MARKDUP, steps, output=tmp_path / "s").result()
    assert run.stages[0].records_out == 19
    assert (tmp_path / "s.marked.bam").exists()


def test_chain_releases_the_gil(tmp_path):
    runs = iter(range(5))
    inside = ticks_during(lambda: bm.chain(MARKDUP, markdup_steps(), reference=REFERENCE,
                                           output=tmp_path / f"s{next(runs)}", threads=1), 5)
    assert inside > 10, f"{inside} ticks while chain ran"


def test_chain_reads_standard_input_and_a_cram(tmp_path):
    cram = bm.chain(DATA / "insert_size.cram", ["insert_size"], reference=REFERENCE,
                    output=tmp_path / "c")
    plain = bm.chain(BAM, ["insert_size"], output=tmp_path / "b")
    assert cram.metrics["insert-size"]["classes"] == plain.metrics["insert-size"]["classes"]
    # `-` is the standard input of the process, as on the command line.
    code = ("import sys, bammetrics as bm\n"
            "run = bm.chain('-', ['mark_duplicates', 'insert_size', 'write'], output=sys.argv[1])\n"
            "print(run.sample, run.stages[0].records_in)\n")
    with open(MARKDUP, "rb") as source:
        done = subprocess.run([sys.executable, "-c", code, str(tmp_path / "p")], stdin=source,
                              capture_output=True, text=True)
    assert (done.returncode, done.stdout) == (0, "stdin 36\n"), done.stderr
    piped = bam(tmp_path / "p.marked.bam")
    bm.chain(MARKDUP, ["mark_duplicates", "write"], output=tmp_path / "f")
    assert piped[1] == bam(tmp_path / "f.marked.bam")[1]


def test_output_naming_a_bam_writes_it_indexed_and_names_the_metrics(tmp_path, monkeypatch):
    # The -o rule of the command: a chain with a transform and no write
    # step writes OUTPUT with its index, the metrics files named from it.
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    run = bm.chain(MARKDUP, ["mark_duplicates", "insert_size"], output=tmp_path / "r.bam",
                   config=False)
    assert sorted(Path(f).name for f in run.files) == [
        "r.bai", "r.bam", "r.insert_size_metrics", "r.marked.duplication_metrics"]
    assert run.stages[-1].verb == "write"
    with pytest.raises(bm.UsageError, match="no step of this chain changes the records"):
        bm.chain(BAM, ["insert_size"], output=tmp_path / "t.bam")
    with pytest.raises(bm.UsageError, match="config takes True or False"):
        bm.chain(BAM, ["insert_size"], output=tmp_path / "t", config="no")


def test_the_config_reference_is_used_unless_config_is_false(tmp_path, monkeypatch):
    config = tmp_path / "config" / "bammetrics"
    config.mkdir(parents=True)
    (config / "config.toml").write_text(f'reference = "{REFERENCE}"\n')
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    monkeypatch.delenv("BAMMETRICS_REFERENCE", raising=False)
    plan = bm.chain(BAM, ["reorder_sam", "insert_size"], output=tmp_path / "r.bam", dry_run=True)
    assert str(REFERENCE) in plan
    with pytest.raises(bm.UsageError, match="missing --sequence-dictionary"):
        bm.chain(BAM, ["reorder_sam"], output=tmp_path / "r.bam", config=False)


def test_a_recipe_runs_its_chain(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    run = bm.recipe("qc-only", BAM, output=tmp_path / "s")
    assert sorted(Path(f).name for f in run.files) == sorted(f"s{e}" for e in TAPS.values())
    bm.chain(BAM, ["quality_yield", "alignment_summary", "insert_size", "duplicate_metrics"],
             output=tmp_path / "h")
    for extension in TAPS.values():
        assert body(tmp_path / f"s{extension}") == body(tmp_path / f"h{extension}")
    down = bm.recipe("downsample", DATA / "oxog.bam", output=tmp_path / "d.bam",
                     set={"downsample-sam.probability": 0.5})
    assert down.stages[0].records_out == 60
    with pytest.raises(bm.UsageError, match="needs downsample-sam.probability=VALUE"):
        bm.recipe("downsample", DATA / "oxog.bam", output=tmp_path / "e.bam")
    with pytest.raises(bm.UsageError, match="no recipe \"prp\""):
        bm.recipe("prp", BAM, output=tmp_path / "x.bam")
    assert "quality-yield" in bm.recipe("qc-only", BAM, output=tmp_path / "p", dry_run=True)


def test_an_unknown_step_in_set_and_an_upper_case_sam_are_usage_errors(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    with pytest.raises(bm.UsageError, match="recipe prep has no step mark-dups"):
        bm.recipe("prep", DATA / "oxog.bam", output=tmp_path / "x.bam",
                  set={"mark-dups.remove-duplicates": True})
    with pytest.raises(bm.UsageError, match="writes SAM text only for a name ending in .sam"):
        bm.chain(MARKDUP, ["mark_duplicates"], output=tmp_path / "x.SAM")
    assert not (tmp_path / "x.SAM").exists()


def test_resume_skips_what_the_manifest_proves_done(tmp_path):
    """W14: resume=True skips each step its record in PREFIX.manifest.json
    proves done; keep=True writes a transform's stream for a later read."""
    steps = ["quality_yield", bm.step("mark_duplicates", keep=True), "insert_size"]
    first = bm.chain(MARKDUP, steps, output=tmp_path / "s", resume=True)
    assert [s.status for s in first.stages] == ["ok"] * 3
    assert (tmp_path / "s.marked.bam").exists()
    assert (tmp_path / "s.manifest.json").exists()
    again = bm.chain(MARKDUP, steps, output=tmp_path / "s", resume=True)
    assert [s.status for s in again.stages] == ["skipped"] * 3
    assert list(again.metrics) == list(first.metrics)
    changed = [steps[0], steps[1], bm.step("insert_size", minimum_pct=0.1)]
    plan = bm.chain(MARKDUP, changed, output=tmp_path / "s", resume=True, dry_run=True)
    assert "resume     step 3 insert-size: runs: its options changed" in plan
    run = bm.chain(MARKDUP, changed, output=tmp_path / "s", resume=True)
    assert [s.status for s in run.stages] == ["skipped", "skipped", "ok"]


def test_qc_is_the_last_step(tmp_path):
    """W14: a qc step writes the verdict the qc verb writes for the same taps."""
    date = "2026-01-02 03:04:05 UTC"
    run = bm.chain(BAM, ["insert_size", bm.step("qc", date=date, also="junit")],
                   output=tmp_path / "s")
    assert [s.role for s in run.stages] == ["tap", "qc", "tap", "tap", "tap"]
    assert [Path(f).name for f in run.stages[1].files] == [
        "s.verdict.json", "s.report.html", "s.junit.xml"]
    verdict = bm.qc(BAM, output=tmp_path / "q" / "s", date=date).verdict
    written = (tmp_path / "s.verdict.json").read_text()
    assert written.replace(str(tmp_path / "s."), str(tmp_path / "q" / "s.")) == \
        (tmp_path / "q" / "s.verdict.json").read_text()
    assert verdict.status == "pass"
    with pytest.raises(bm.UsageError, match="panel="):
        bm.step("qc", hs=["a", "b"])


def test_a_qc_step_gate_is_the_exit_code_not_an_error(tmp_path):
    """The qc step's fail_on code (10, 11) is Run.exit_code: no step failed."""
    run = bm.chain(MARKDUP, ["mark_duplicates", bm.step("qc", fail_on="warn")],
                   output=tmp_path / "s")
    assert run.exit_code == 10
    assert all(s.status == "ok" for s in run.stages)
    assert run.manifest == str(tmp_path / "s.manifest.json")


def test_a_recipe_takes_a_last_qc_step_and_resumes(tmp_path, monkeypatch):
    """0.32.0: recipe(qc=...) adds qc as the last step, output names the BAM
    in front of it, and resume=True reads that BAM for the step that changed."""
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    date = "2026-01-02 03:04:05 UTC"
    oxog = DATA / "oxog.bam"
    qc = bm.step("qc", date=date, fail_on="fail")
    first = bm.recipe("prep", oxog, output=tmp_path / "p.bam", qc=qc, resume=True)
    assert [s.verb for s in first.stages] == [
        "fix-mate-information", "mark-duplicates", "sort-sam", "quality-yield",
        "alignment-summary", "insert-size", "duplicate-metrics", "write", "qc"]
    assert first.exit_code == 0 and first.manifest == str(tmp_path / "p.manifest.json")
    assert (tmp_path / "p.bam").exists() and (tmp_path / "p.verdict.json").exists()
    again = bm.recipe("prep", oxog, output=tmp_path / "p.bam", qc=qc, resume=True,
                      set={"insert-size.minimum-pct": 0.2})
    assert [s.status for s in again.stages] == ["skipped"] * 5 + ["ok", "skipped", "skipped", "ok"]
    # qc=True is the qc step with its defaults; chain(recipe=..., steps=["qc"]) is the same call.
    plain = bm.recipe("prep", oxog, output=tmp_path / "q.bam", qc=True)
    assert plain.stages[-1].role == "qc"
    listed = bm.chain(oxog, ["qc"], recipe="prep", output=tmp_path / "r.bam")
    assert [s.verb for s in listed.stages] == [s.verb for s in plain.stages]
    with pytest.raises(bm.UsageError, match="qc takes the qc step, not insert-size"):
        bm.recipe("prep", oxog, output=tmp_path / "x.bam", qc=bm.step("insert_size"))
    with pytest.raises(TypeError, match="qc takes True or step"):
        bm.recipe("prep", oxog, output=tmp_path / "x.bam", qc="generic")
    with pytest.raises(bm.UsageError, match="a step on the command line cannot be added"):
        bm.chain(oxog, ["insert_size"], recipe="prep", output=tmp_path / "x.bam")
    assert not (tmp_path / "x.bam").exists()


def test_the_short_output_rule_resumes_from_the_bam_it_wrote(tmp_path, monkeypatch):
    """0.32.0: output="r.bam" with resume=True; a changed tap reads r.bam."""
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))

    def run(pct, **more):
        steps = ["reorder_sam", bm.step("insert_size", minimum_pct=pct)]
        return bm.chain(BAM, steps, output=tmp_path / "r.bam", reference=REFERENCE,
                        resume=True, **more)

    assert [s.status for s in run(0.05).stages] == ["ok"] * 3
    assert [s.status for s in run(0.05).stages] == ["skipped"] * 3
    plan = run(0.2, dry_run=True)
    assert "skipped; the BAM a write step wrote of its stream" in plan
    assert [s.status for s in run(0.2).stages] == ["skipped", "ok", "skipped"]


def test_a_materialized_step_takes_keep_and_feeds_qc(tmp_path, monkeypatch):
    """0.32.0: keep=True on merge_sam_files, and a wgs step the qc step reads."""
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "config"))
    merged = bm.chain(MARKDUP, [bm.step("merge_sam_files", input=[DATA / "oxog.bam"], keep=True),
                                "insert_size"], output=tmp_path / "m", resume=True)
    assert (tmp_path / "m.merged.bam").exists()
    assert [s.role for s in merged.stages] == ["materialize", "tap"]
    run = bm.chain(MARKDUP, ["mark_duplicates", bm.step("wgs", coverage_cap=10),
                             bm.step("qc", preset="wgs")],
                   output=tmp_path / "w", reference=REFERENCE)
    assert [s.verb for s in run.stages].count("wgs") == 1
    assert "WgsMetrics" in (tmp_path / "w.verdict.json").read_text()


def test_a_vcf_source_carries_vcf_records(tmp_path):
    """Wave W16 (docs/chaining.md section 33): the variant stream, its write and its tap."""
    calls = DATA / "vcf_writer" / "calls.vcf"
    run = bm.chain(calls, [bm.step("variant_calling", dbsnp=DATA / "vcf_writer" / "dbsnp.vcf"),
                           bm.step("write", output=str(tmp_path / "r.vcf.gz"), index=True)],
                   output=tmp_path / "r")
    assert [(s.verb, s.role, s.status) for s in run.stages] == [
        ("variant-calling", "tap", "ok"), ("write", "write", "ok")]
    assert [Path(f).name for f in run.stages[1].files] == ["r.vcf.gz", "r.vcf.gz.tbi"]
    assert sorted(run.metrics) == ["variant-calling.variant_calling_detail_metrics",
                                   "variant-calling.variant_calling_summary_metrics"]
    # The fixture's GQ values hold decimals, which htslib's record parser refuses:
    # the index is read through tabix.
    with pysam.TabixFile(str(tmp_path / "r.vcf.gz")) as written:
        assert sum(1 for _ in written.fetch("c1")) > 0
    with pytest.raises(bm.UsageError, match="this chain's stream holds VCF records"):
        bm.chain(calls, ["insert_size"], output=tmp_path / "x")


def test_step_mark_illumina_adapters_equals_staged(tmp_path):
    ubam = DATA / "illumina_adapters" / "ubam.bam"
    staged = tmp_path / "staged.bam"
    bm.mark_illumina_adapters(ubam, output=staged, metrics=tmp_path / "staged.txt")
    step = bm.step("mark_illumina_adapters", metrics=tmp_path / "chain.txt")
    assert step.verb == "mark-illumina-adapters"
    run = bm.chain(ubam, [step, "quality_yield", bm.step("write")],
                   output=tmp_path / "chain")
    assert run.exit_code == 0 and run.errors == {}
    chained = tmp_path / "chain.adapters.bam"
    if not chained.exists():
        chained = next(tmp_path.glob("chain*.bam"))
    assert bam(chained)[1] == bam(staged)[1]
    assert body(tmp_path / "chain.txt") == body(tmp_path / "staged.txt")


def check_mate_cigar_step(tmp_path, name):
    staged = tmp_path / "staged.bam"
    getattr(bm, name)(MARKDUP, output=staged, metrics_file=tmp_path / "staged.txt")
    step = bm.step(name, metrics_file=tmp_path / "chain.txt")
    assert step.verb == name.replace("_", "-")
    run = bm.chain(MARKDUP, [step, "quality_yield", bm.step("write")], output=tmp_path / "chain")
    assert run.exit_code == 0 and run.errors == {}
    chained = next(tmp_path.glob("chain*.bam"))
    assert bam(chained)[1] == bam(staged)[1]
    assert body(tmp_path / "chain.txt") == body(tmp_path / "staged.txt")


@needs_cli
def test_step_mark_duplicates_with_mate_cigar_equals_staged(tmp_path):
    check_mate_cigar_step(tmp_path, "mark_duplicates_with_mate_cigar")


@needs_cli
def test_step_simple_mark_duplicates_with_mate_cigar_equals_staged(tmp_path):
    check_mate_cigar_step(tmp_path, "simple_mark_duplicates_with_mate_cigar")


UMI_AWARE = DATA / "umi_aware.bam"
REPLICATES = DATA / "replicates"


@needs_cli
def test_step_umi_aware_equals_staged(tmp_path):
    staged = tmp_path / "staged.bam"
    bm.umi_aware_mark_duplicates_with_mate_cigar(
        UMI_AWARE, output=staged, metrics_file=tmp_path / "staged.txt", umi_metrics_file=tmp_path / "staged.umi")
    step = bm.step("umi_aware_mark_duplicates_with_mate_cigar", metrics_file=tmp_path / "chain.txt",
                   umi_metrics_file=tmp_path / "chain.umi")
    assert step.verb == "umi-aware-mark-duplicates-with-mate-cigar" and step.role == "transform"
    run = bm.chain(UMI_AWARE, [step, "quality_yield", bm.step("write")], output=tmp_path / "chain")
    assert run.exit_code == 0 and run.errors == {}
    chained = next(tmp_path.glob("chain*.bam"))
    assert bam(chained)[1] == bam(staged)[1]
    assert body(tmp_path / "chain.txt") == body(tmp_path / "staged.txt")
    assert body(tmp_path / "chain.umi") == body(tmp_path / "staged.umi")


@needs_cli
def test_step_independent_replicate_equals_staged(tmp_path):
    vcf = REPLICATES / "sets.vcf"
    bam_in = REPLICATES / "sets.bam"
    bm.collect_independent_replicate_metrics(bam_in, vcf=vcf, output=tmp_path / "staged.txt",
                                             matrix_output=tmp_path / "staged.matrix")
    step = bm.step("independent_replicate", vcf=vcf, matrix_output=tmp_path / "chain.matrix")
    assert step.verb == "independent-replicate" and step.role == "tap"
    run = bm.chain(bam_in, [step], output=tmp_path / "chain")
    assert run.exit_code == 0 and run.errors == {}
    chained = next(tmp_path.glob("chain.independent_replicate*metrics"))
    assert body(chained) == body(tmp_path / "staged.txt")
    assert body(tmp_path / "chain.matrix") == body(tmp_path / "staged.matrix")


FINGERPRINT = DATA / "fingerprint"


@needs_cli
def test_step_check_fingerprint_equals_staged(tmp_path):
    """A tap: the two files of the stand-alone run, and the chain's exit code is the tap's
    status (the expected sample P0 against a BAM of P1: every LOD 0, exit 2, both files
    written)."""
    genotypes, hmap = FINGERPRINT / "people.vcf", FINGERPRINT / "map.haplotype_map.txt"
    source = FINGERPRINT / "p1.bam"
    bm.check_fingerprint(source, genotypes=genotypes, haplotype_map=hmap, output=tmp_path / "staged")
    step = bm.step("check_fingerprint", genotypes=genotypes, haplotype_map=hmap)
    assert step.verb == "check-fingerprint" and step.role == "tap"
    run = bm.chain(source, [step], output=tmp_path / "chain")
    assert run.exit_code == 0 and run.errors == {}
    for suffix in (".fingerprinting_summary_metrics", ".fingerprinting_detail_metrics"):
        assert body(tmp_path / f"chain{suffix}") == body(tmp_path / f"staged{suffix}")
    status = bm.chain(source, [bm.step("check_fingerprint", genotypes=genotypes, haplotype_map=hmap,
                                       expected_sample_alias="P0"), "insert_size"],
                      output=tmp_path / "status")
    assert status.errors == {} and [s.status for s in status.stages] == ["ok", "ok"]
    assert status.exit_code == 2


@needs_cli
def test_step_crosscheck_equals_staged(tmp_path):
    """Both crosscheck tools are taps on a one-BAM stream: the chain's file is the stand-alone
    run's, and the chain's exit code is the tap's status (rg20.bam by read group: 62 pairs
    unexpected, exit 1 after the file)."""
    hmap = FINGERPRINT / "map.haplotype_map.txt"
    source = FINGERPRINT / "rg20.bam"
    for name, verb in (("crosscheck_fingerprints", "crosscheck-fingerprints"),
                       ("crosscheck_read_group_fingerprints", "crosscheck-read-group-fingerprints")):
        staged = getattr(bm, name)(source, haplotype_map=hmap, output=tmp_path / f"{name}.txt")
        step = bm.step(name, haplotype_map=hmap)
        assert step.verb == verb and step.role == "tap"
        run = bm.chain(source, [step, "insert_size"], output=tmp_path / name)
        assert run.errors == {} and [s.status for s in run.stages] == ["ok", "ok"]
        assert run.exit_code == staged.exit_code == 1
        assert body(tmp_path / f"{name}.crosscheck_metrics") == body(tmp_path / f"{name}.txt")
    library = bm.chain(source, [bm.step("crosscheck_fingerprints", haplotype_map=hmap,
                                        crosscheck_by="LIBRARY",
                                        matrix_output=tmp_path / "lib.matrix")],
                       output=tmp_path / "lib")
    assert library.exit_code == 0 and (tmp_path / "lib.matrix").exists()
    assert len((tmp_path / "lib.matrix").read_text().splitlines()) == 5


@needs_cli
def test_step_extract_fingerprint_equals_staged(tmp_path):
    """ExtractFingerprint and IdentifyContaminant are taps on a one-BAM stream: the chain's
    VCF and index are the stand-alone run's records, and a step needs the chain's -R (it writes
    REF from the reference). A further `--haplotype-map` keyword reaches the tool."""
    hmap, ref = FINGERPRINT / "map.haplotype_map.txt", FINGERPRINT / "ref.fa"
    source = FINGERPRINT / "deep.bam"

    def records(path):
        return [l for l in Path(path).read_text().splitlines() if not l.startswith("##")]

    for name, verb, suffix, extra in (
            ("extract_fingerprint", "extract-fingerprint", ".fingerprint.vcf",
             {"locus_max_reads": 10, "contamination": 0.1}),
            ("identify_contaminant", "identify-contaminant", ".contaminant.vcf",
             {"locus_max_reads": 10, "contamination": 0.1})):
        getattr(bm, name)(source, output=tmp_path / f"{name}.vcf", haplotype_map=hmap,
                          reference_sequence=ref, **extra)
        step = bm.step(name, haplotype_map=hmap, **extra)
        assert step.verb == verb and step.role == "tap"
        run = bm.chain(source, [step, "insert_size"], reference=ref, output=tmp_path / name)
        assert run.errors == {} and [s.status for s in run.stages] == ["ok", "ok"], run.errors
        assert run.exit_code == 0
        assert records(tmp_path / f"{name}{suffix}") == records(tmp_path / f"{name}.vcf")
        assert (tmp_path / f"{name}{suffix}.idx").is_file()
    with pytest.raises(bm.UsageError, match="needs the chain's -R"):
        bm.chain(source, [bm.step("extract_fingerprint", haplotype_map=hmap)],
                 output=tmp_path / "no_ref")
    named = tmp_path / "named.vcf"
    run = bm.chain(source, [bm.step("identify_contaminant", haplotype_map=hmap, output=named)],
                   reference=ref, output=tmp_path / "own")
    assert run.errors == {} and named.is_file() and (tmp_path / "named.vcf.idx").is_file()


@needs_cli
def test_step_calculate_fingerprint_equals_staged(tmp_path):
    """CalculateFingerprintMetrics is a tap on a one-BAM stream: the chain's file is the
    stand-alone run's rows. A further INPUT is not a step keyword: the chain's source feeds
    every step."""
    hmap = FINGERPRINT / "map.haplotype_map.txt"
    source = FINGERPRINT / "rg20.bam"
    staged = bm.calculate_fingerprint_metrics(source, haplotype_map=hmap, calculate_by="LIBRARY",
                                              output=tmp_path / "staged.txt")
    step = bm.step("calculate_fingerprint_metrics", haplotype_map=hmap, calculate_by="LIBRARY")
    assert step.verb == "calculate-fingerprint" and step.role == "tap"
    run = bm.chain(source, [step, "insert_size"], output=tmp_path / "chain")
    assert run.errors == {} and [s.status for s in run.stages] == ["ok", "ok"]
    chained = body(tmp_path / "chain.fingerprint_metrics")
    assert chained == body(tmp_path / "staged.txt") and len(staged) == 4
    with pytest.raises(bm.UsageError, match="input is not a keyword of a step"):
        bm.chain(source, [bm.step("calculate_fingerprint_metrics", haplotype_map=hmap,
                                  input=FINGERPRINT / "p0.bam")], output=tmp_path / "further")


def test_cluster_refused_as_step():
    with pytest.raises(bm.UsageError, match="cluster-crosscheck.*reads no BAM"):
        bm.step("cluster_crosscheck_metrics")
    with pytest.raises(bm.UsageError, match="SECOND_INPUT|second-input|further"):
        bm.chain(FINGERPRINT / "p0.bam",
                 [bm.step("crosscheck_fingerprints", haplotype_map=FINGERPRINT / "map.haplotype_map.txt",
                          second_input=FINGERPRINT / "p1.bam")], output="/nonexistent/x")


def test_map_tools_refused_as_steps():
    for name, verb in (("convert_haplotype_database_to_vcf", "convert-haplotype-database-to-vcf"),
                       ("lift_over_haplotype_map", "lift-over-haplotype-map")):
        with pytest.raises(bm.UsageError, match=f"{verb}.*reads a MAP file"):
            bm.step(name)
