"""FastqToSam against Picard 3.5.0.

Every case goes through `compare.compare_bam` with `record_bytes=True` (tier B: the header
lines, every record as samtools prints it, then every record as bytes after inflation),
`FASTQ=` the input and the other options as given. Picard runs under `TZ=UTC`, the zone
bammetrics writes `RUN_DATE` in, and `same_header` compares the whole `@RG` line, `DT`
included.

Inputs: the fixtures of `tests/data/fastq` (pair, single, Illumina 1.8 names, `/1` `/2`
suffixes, gzip and bgzip, Phred+64, Solexa, Phred+33 that reads as Illumina, CRLF, CR, no
last line end, blank lines, an empty file, sequential pieces), the FASTQ cut from the
foundation corpus, t1, t2 and the exome slice by samtools, and the hand-made files of
`fastq_inputs.synthetic`. Options: every `@RG` field, `RUN_DATE` in several forms,
`COMMENT`, every `SORT_ORDER`, `MIN_Q`, `MAX_Q`, `MAX_RECORDS_IN_RAM=7`, `QUALITY_FORMAT`,
`ALLOW_AND_IGNORE_EMPTY_LINES`, `ALLOW_EMPTY_FASTQ`, `USE_SEQUENTIAL_FASTQS`,
`COMPRESSION_LEVEL`, `CREATE_INDEX`, `CREATE_MD5_FILE`, SAM text and CRAM output.

Error parity: every reader failure, mismatched pair names, files of different lengths,
detection that excludes every format, a quality Illumina makes 227 past the detection
window, MIN_Q and MAX_Q out of range, a quality outside them, an empty FASTQ, a bad
`QUALITY_FORMAT`, `PREDICTED_INSERT_SIZE` and `RUN_DATE`, `SORT_ORDER=unknown`, a base a
BAM cannot hold, a `*` sequence, a name over 254 bytes, a header of `@` alone, an empty name
in a pair, sequential lists of different lengths, a missing input. The departures of
docs/07 (a gzip FASTQ under a plain name read by its magic, a tab in a name refused, SAM
text with a base a BAM cannot hold refused) are checked against bammetrics alone.
"""
import subprocess

import pytest

import fastq_inputs
from cases import BAMMETRICS, FIXTURES, ROOT
from compare import compare_bam
from conftest import RESULTS
from run_picard import picard_env

TOOL = "FastqToSam"
FQ = FIXTURES / "fastq"
SM = ["SAMPLE_NAME=s1"]
CORPUS = ROOT / "tests" / "corpus" / "out"

# (input label, SORT_ORDER) of every case that compared equal: the gate's input.
SEEN = []


@pytest.fixture(autouse=True)
def utc(monkeypatch):
    """Picard writes `RUN_DATE` in the JVM's time zone; bammetrics writes UTC."""
    monkeypatch.setenv("TZ", "UTC")


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    return fastq_inputs.synthetic(tmp_path_factory.mktemp("fastq"))


def compare(first, args=(), label=None, outcome="equal", suffix=".bam", second=None):
    picard = [*([f"FASTQ2={second}"] if second else []), *args]
    written = compare_bam(TOOL, [first], picard, input_key="FASTQ", outcome=outcome,
                          suffix=suffix, label=label, record_bytes=suffix == ".bam")
    if written.outcome == "equal":
        order = next((a.split("=", 1)[1] for a in args if a.startswith("SORT_ORDER=")),
                     "queryname")
        SEEN.append((label or first.name, order))
        RESULTS.append((f"{TOOL} {label or first.name}", len(written.records),
                        len(written.records), order))
    return written


def run(side, args, cwd=None):
    cmd = ["picard"] if side == "picard" else [str(BAMMETRICS)]
    quiet = ["VERBOSITY=ERROR", "QUIET=true"] if side == "picard" else []
    return subprocess.run([*cmd, TOOL, *args, *quiet], capture_output=True, text=True,
                          env=picard_env() if side == "picard" else None, cwd=cwd)


ORDERS = ["unsorted", "queryname", "coordinate", "duplicate"]


@pytest.mark.parametrize("order", ORDERS)
def test_a_pair_in_every_order(order):
    compare(FQ / "pair_1.fastq", [*SM, f"SORT_ORDER={order}"], f"pair {order}",
            second=FQ / "pair_2.fastq")


@pytest.mark.parametrize("order", ORDERS)
def test_one_file_in_every_order(order):
    compare(FQ / "single.fastq", [*SM, f"SORT_ORDER={order}"], f"single {order}")


@pytest.mark.parametrize("first,second", [
    ("illumina18_1.fastq", "illumina18_2.fastq"),
    ("suffix_1.fastq", "suffix_2.fastq"),
    ("pair_1.fastq.gz", "pair_2.fastq"),
    ("pair_1.bgz.fastq.gz", "pair_2.fastq"),
])
def test_the_fixture_pairs(first, second):
    compare(FQ / first, SM, first, second=FQ / second)


@pytest.mark.parametrize("name,args", [
    ("phred64.fastq", []),
    ("phred64.fastq", ["QUALITY_FORMAT=Illumina"]),
    ("phred64.fastq", ["QUALITY_FORMAT=Standard"]),
    ("solexa.fastq", []),
    ("solexa.fastq", ["QUALITY_FORMAT=Solexa"]),
    ("standard_high.fastq", []),
    ("standard_high.fastq", ["QUALITY_FORMAT=Standard"]),
    ("single.fastq", ["QUALITY_FORMAT=Standard"]),
    ("crlf.fastq", []),
    ("cr.fastq", []),
    ("no_final_newline.fastq", []),
    ("blank_lines.fastq", ["ALLOW_AND_IGNORE_EMPTY_LINES=true"]),
    ("empty.fastq", ["ALLOW_EMPTY_FASTQ=true"]),
    ("x_001.fastq", ["USE_SEQUENTIAL_FASTQS=true"]),
    ("low_quality.fastq", ["MIN_Q=0"]),
    ("single.fastq", ["MIN_Q=25", "MAX_Q=35"]),
])
def test_the_fixture_files(name, args):
    compare(FQ / name, [*SM, *args], f"{name} {' '.join(args)}")


@pytest.mark.parametrize("name,args", [
    ("all_excluded.fastq", []),
    ("ambiguous.fastq.gz", []),
    ("cut_record.fastq", []),
    ("long_quality.fastq", []),
    ("no_plus.fastq", []),
    ("blank_lines.fastq", []),
    ("empty.fastq", []),
    ("low_quality.fastq", ["MIN_Q=3"]),
    ("single.fastq", ["MAX_Q=30"]),
    ("single.fastq", ["MIN_Q=-1"]),
    ("single.fastq", ["MAX_Q=94"]),
    ("single.fastq", ["QUALITY_FORMAT=Illumina"]),
    ("single.fastq", ["QUALITY_FORMAT=standard"]),
    ("single.fastq", ["SORT_ORDER=unknown"]),
    ("single.fastq", ["SORT_ORDER=bogus"]),
    ("single.fastq", ["PREDICTED_INSERT_SIZE=abc"]),
    ("single.fastq", ["RUN_DATE=junk"]),
    ("missing.fastq", []),
    ("single.fastq", ["USE_SEQUENTIAL_FASTQS=true"]),
])
def test_the_failures_of_one_file(name, args):
    compare(FQ / name, [*SM, *args], f"{name} {' '.join(args)}", outcome="fail")


def test_without_a_sample_name():
    compare(FQ / "single.fastq", [], "no SAMPLE_NAME", outcome="fail")


@pytest.mark.parametrize("first,second", [
    ("pair_1.fastq", "names_differ_2.fastq"),
    ("pair_1.fastq", "single.fastq"),
    ("single.fastq", "pair_1.fastq"),
    ("empty.fastq", "single.fastq"),
])
def test_the_failures_of_a_pair(first, second):
    args = [*SM, *(["ALLOW_EMPTY_FASTQ=true"] if first == "empty.fastq" else [])]
    compare(FQ / first, args, f"{first} {second}", outcome="fail", second=FQ / second)


FIELDS = [
    ["READ_GROUP_NAME=rg7", "LIBRARY_NAME=lib", "PLATFORM=ILLUMINA", "PLATFORM_UNIT=pu",
     "SEQUENCING_CENTER=bi", "PREDICTED_INSERT_SIZE=300", "DESCRIPTION=desc",
     "RUN_DATE=2024-01-02", "PLATFORM_MODEL=nova", "PROGRAM_GROUP=pg"],
    ["RUN_DATE=2024-01-02T03:04:05"],
    ["RUN_DATE=2024-01-02T03:04:05Z"],
    ["RUN_DATE=2024-01-02T03:04:05+0200"],
    ["PREDICTED_INSERT_SIZE=+5"],
    ["COMMENT=first", "COMMENT=second line, with commas"],
    ["READ_GROUP_NAME=two words", "PLATFORM=solid"],
    ["LIBRARY_NAME=null", "STRIP_UNPAIRED_MATE_NUMBER=true"],
]


@pytest.mark.parametrize("fields", FIELDS, ids=[" ".join(f) for f in FIELDS])
def test_every_read_group_field(fields):
    written = compare(FQ / "single.fastq", [*SM, *fields], " ".join(fields))
    rg = [line for line in written.header if line.startswith("@RG")]
    assert len(rg) == 1, written.header


@pytest.mark.parametrize("args", [
    ["COMPRESSION_LEVEL=1"],
    ["COMPRESSION_LEVEL=9", "SORT_ORDER=unsorted"],
    ["MAX_RECORDS_IN_RAM=7"],
])
def test_writer_options(args):
    compare(FQ / "pair_1.fastq", [*SM, *args], " ".join(args), second=FQ / "pair_2.fastq")


def test_sam_text_and_cram():
    compare(FQ / "pair_1.fastq", SM, "pair into SAM text", suffix=".sam",
            second=FQ / "pair_2.fastq")
    compare(FQ / "single.fastq", SM, "single into a CRAM", suffix=".cram")


def test_the_index_and_md5(tmp_path):
    """`CREATE_INDEX` writes `out.bai` for `SORT_ORDER=coordinate` only; both files equal."""
    for order in ("coordinate", "queryname"):
        files = {}
        for side in ("picard", "bammetrics"):
            out = tmp_path / f"{side}_{order}.bam"
            done = run(side, [f"FASTQ={FQ / 'single.fastq'}", f"OUTPUT={out}", *SM,
                              f"SORT_ORDER={order}", "CREATE_INDEX=true",
                              "CREATE_MD5_FILE=true"])
            assert done.returncode == 0, done.stderr
            index = tmp_path / f"{side}_{order}.bai"
            files[side] = (index.read_bytes() if index.exists() else None,
                           (tmp_path / f"{side}_{order}.bam.md5").exists())
        assert files["picard"][0] == files["bammetrics"][0], order
        assert files["picard"][1] and files["bammetrics"][1], order


@pytest.mark.parametrize("name", ["foundation", "t1", "t2", "exome"])
def test_the_corpus_cut_into_fastq(tmp_path, name):
    bam = {"foundation": CORPUS / "foundation" / "corpus.bam",
           "exome": CORPUS / "exome" / "exome.bam"}.get(name, CORPUS / f"{name}.bam")
    if not bam.exists():
        pytest.skip(f"{bam} absent")
    files = fastq_inputs.from_bam(bam, tmp_path, name)
    compare(files["1"], SM, f"{name} pair", second=files["2"], suffix=".bam")
    if files["0"].stat().st_size:
        compare(files["0"], SM, f"{name} unpaired")
    gz = fastq_inputs.gzip_copy(files["1"], tmp_path / f"{name}_1.fastq.gz")
    bgz = fastq_inputs.bgzip_copy(files["2"], tmp_path / f"{name}_2.fastq.gz")
    compare(gz, [*SM, "SORT_ORDER=coordinate"], f"{name} gzip and bgzip", second=bgz)


@pytest.mark.parametrize("name,args", [
    ("lower_dot.fastq", []),
    ("names.fastq", ["SORT_ORDER=unsorted"]),
    ("names.fastq", []),
    ("illumina13.fastq", []),
    ("sanger_high.fastq", []),
    ("max_q.fastq", []),
    ("many.fastq", ["MAX_RECORDS_IN_RAM=7"]),
    ("many.fastq", ["MAX_RECORDS_IN_RAM=7", "SORT_ORDER=coordinate"]),
    ("many.fastq", ["SORT_ORDER=duplicate"]),
    ("name_254.fastq", []),
])
def test_the_hand_made_files(made, name, args):
    compare(made / name, [*SM, *args], f"{name} {' '.join(args)}")


def test_many_pairs_and_sequential_gzip(made):
    compare(made / "many_1.fastq", [*SM, "MAX_RECORDS_IN_RAM=11"], "many pairs",
            second=made / "many_2.fastq")
    compare(made / "seq_001.fastq.gz", [*SM, "USE_SEQUENTIAL_FASTQS=true"],
            "sequential gzip pair", second=made / "seqb_001.fastq.gz")


@pytest.mark.parametrize("name,args,second", [
    ("bad_base.fastq", [], None),
    ("star.fastq", [], None),
    ("long_name.fastq", [], None),
    ("null_name.fastq", [], None),
    ("null_name.fastq", [], "null_name.fastq"),
    ("empty_name_1.fastq", [], "empty_name_2.fastq"),
    ("many_1.fastq", [], "short_2.fastq"),
    ("late_bad.fastq", [], None),
    ("seq_001.fastq.gz", ["USE_SEQUENTIAL_FASTQS=true"], "seqc_001.fastq"),
])
def test_the_hand_made_failures(made, name, args, second):
    compare(made / name, [*SM, *args], f"{name} {second}", outcome="fail",
            second=made / second if second else None)


def bammetrics_only(args):
    return subprocess.run([str(BAMMETRICS), TOOL, *args], capture_output=True, text=True)


def test_departures_against_bammetrics_alone(made, tmp_path):
    """docs/07: a gzip FASTQ under a plain name reads by its magic (Picard reads it as text
    and fails); a tab in a name and a base a BAM cannot hold in SAM text are refused (Picard
    writes a broken or a non-BAM line). No file is left by a refusal."""
    out = tmp_path / "magic.bam"
    done = bammetrics_only([f"FASTQ={FQ / 'pair_1.fastq.txt'}", f"FASTQ2={FQ / 'pair_2.fastq'}",
                            f"OUTPUT={out}", *SM])
    assert done.returncode == 0, done.stderr
    plain = tmp_path / "plain.bam"
    bammetrics_only([f"FASTQ={FQ / 'pair_1.fastq'}", f"FASTQ2={FQ / 'pair_2.fastq'}",
                     f"OUTPUT={plain}", *SM])
    view = lambda p: subprocess.run(["samtools", "view", str(p)], capture_output=True,
                                    text=True).stdout
    assert view(out) == view(plain)
    for name, needle in (("tab_name.fastq", "tab"), ("bad_base.fastq", "Bad base")):
        sam = tmp_path / f"{name}.sam"
        done = bammetrics_only([f"FASTQ={made / name}", f"OUTPUT={sam}", *SM])
        assert done.returncode != 0 and needle in done.stderr, done.stderr
        assert not sam.exists()


def test_values_are_distinct():
    """The gate: 3 or more inputs equal in each order."""
    for order in ORDERS:
        labels = {label for label, seen in SEEN if seen == order}
        assert len(labels) >= 3 or len(SEEN) < 20, (order, labels)


# --- the collector gate: a FASTQ chain against FastqToSam then each Picard tool ----------

# The four read-level tools and the extension a chain names each file with.
READ_LEVEL = [
    ("CollectQualityYieldMetrics", "quality-yield", ".quality_yield_metrics"),
    ("MeanQualityByCycle", "mean-quality-by-cycle", ".quality_by_cycle_metrics"),
    ("CollectBaseDistributionByCycle", "base-distribution-by-cycle",
     ".base_distribution_by_cycle_metrics"),
    ("QualityScoreDistribution", "quality-score-distribution", ".quality_distribution_metrics"),
]
GATE_SEEN = []


def chain_against_picard(tmp_path, first, second=None, options=(), label=None):
    """`bammetrics chain FIRST fastq-to-sam [--fastq2 SECOND] --sample-name S [OPTIONS] +` the
    four taps, against Picard FastqToSam then each Picard tool on its BAM: every cell and the
    file after the StringHeader lines equal."""
    from compare import body, diff_metrics, first_difference
    from picard_metrics import parse_picard_metrics
    label = label or first.name
    unaligned = tmp_path / "picard.bam"
    done = run("picard", [f"FASTQ={first}", *([f"FASTQ2={second}"] if second else []),
                          f"OUTPUT={unaligned}", "SAMPLE_NAME=S", *options])
    assert done.returncode == 0, done.stderr
    prefix = tmp_path / "chain" / "q"
    argv = [str(BAMMETRICS), "chain", str(first), "-o", str(prefix), "-q", "fastq-to-sam",
            "--sample-name", "S", *([f"--fastq2={second}"] if second else []),
            *[f"{a}" for a in options]]
    for _, verb, _ in READ_LEVEL:
        argv += ["+", verb]
    done = subprocess.run(argv, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    for tool, _, extension in READ_LEVEL:
        theirs = tmp_path / f"{tool}.txt"
        subprocess.run(["picard", tool, f"I={unaligned}", f"O={theirs}", "VERBOSITY=ERROR",
                        "QUIET=true"], check=True, env=picard_env(), capture_output=True)
        ours = prefix.with_name(prefix.name + extension)
        picard, mine = parse_picard_metrics(theirs), parse_picard_metrics(ours)
        problems = diff_metrics(picard, mine)
        if not problems and body(theirs) != body(ours):
            problems.append(first_difference(body(theirs), body(ours)))
        assert not problems, f"{tool} on {label}:\n  " + "\n  ".join(problems[:20])
        cells = len(picard.rows) * len(picard.columns) + len(picard.histogram)
        RESULTS.append((f"chain {label} {tool}", cells, cells, "every cell"))
    GATE_SEEN.append(label)


@pytest.mark.parametrize("first,second,options", [
    ("pair_1.fastq", "pair_2.fastq", []),
    ("pair_1.fastq.gz", "pair_2.fastq", ["SORT_ORDER=unsorted"]),
    ("pair_1.bgz.fastq.gz", "pair_2.fastq", ["SORT_ORDER=coordinate"]),
    ("illumina18_1.fastq", "illumina18_2.fastq", []),
    ("single.fastq", None, []),
    ("phred64.fastq", None, []),
    ("solexa.fastq", None, []),
    ("crlf.fastq", None, []),
    ("blank_lines.fastq", None, ["ALLOW_AND_IGNORE_EMPTY_LINES=true"]),
])
def test_the_four_read_level_tools_on_a_fastq_chain(tmp_path, first, second, options):
    chain_against_picard(tmp_path, FQ / first, FQ / second if second else None, options,
                         f"{first} {' '.join(options)}")


@pytest.mark.parametrize("name", ["foundation", "t1", "t2"])
def test_the_four_read_level_tools_on_the_corpus_cut_into_fastq(tmp_path, name):
    bam = {"foundation": CORPUS / "foundation" / "corpus.bam"}.get(name, CORPUS / f"{name}.bam")
    if not bam.exists():
        pytest.skip(f"{bam} absent")
    files = fastq_inputs.from_bam(bam, tmp_path, name)
    chain_against_picard(tmp_path, files["1"], files["2"], [], f"{name} pair")


def test_the_collector_gate_covers_three_inputs():
    """The gate: three inputs or more compared equal for all four tools."""
    if not GATE_SEEN:
        pytest.skip("the gate cases did not run in this session")
    assert len(set(GATE_SEEN)) >= 3, GATE_SEEN
