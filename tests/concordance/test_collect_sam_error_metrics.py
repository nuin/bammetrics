"""CollectSamErrorMetrics part 1 (wave W32) against Picard 3.5.0, tier A.

The core example `sam_error_metrics` (library `bammetrics_core::sam_error_metrics`) writes the
18 files of the W32 directive set: the calculators `ERROR`, `OVERLAPPING_ERROR` and
`INDEL_ERROR`, each by ALL, READ_ORDINALITY, CYCLE, BASE_QUALITY, REFERENCE_BASE and
READ_ORDINALITY:CYCLE. Each case runs Picard once (`ERROR_METRICS=null` first, then the 18
directives) and the example once; `compare_written` holds every file equal after the
`StringHeader` lines. Picard's log lines are not compared. The tool is registered in W33, so
the binary has no verb for it yet.

Inputs: the foundation corpus, t1, the exome slice, `variant_vcfs.py`'s `call.vcf.gz`, and the
files `sam_error_inputs.py` writes into `tests/corpus/out/sam_error/`.
"""
import subprocess
from collections import namedtuple

import pytest

import sam_error_inputs
import variant_vcfs
from cases import CORPUS, ROOT
from compare import compare_written
from conftest import RESULTS
from run_picard import picard_env

EXAMPLE = ROOT / "target" / "release" / "examples" / "sam_error_metrics"
SAM_ERROR = CORPUS / "sam_error"
TOOL = "CollectSamErrorMetrics"

CALCULATORS = ("ERROR", "OVERLAPPING_ERROR", "INDEL_ERROR")
STRATA = ("", ":READ_ORDINALITY", ":CYCLE", ":BASE_QUALITY", ":REFERENCE_BASE",
          ":READ_ORDINALITY:CYCLE")
DIRECTIVES = [calculator + strata for calculator in CALCULATORS for strata in STRATA]

SUFFIXES = {
    "": "all", ":READ_ORDINALITY": "read_ordinality", ":CYCLE": "cycle",
    ":BASE_QUALITY": "base_quality", ":REFERENCE_BASE": "ref_base",
    ":READ_ORDINALITY:CYCLE": "read_ordinality_and_cycle",
}
HEADS = {"ERROR": "error", "OVERLAPPING_ERROR": "overlapping_error", "INDEL_ERROR": "indel_error"}
FILES = {f".{HEADS[c]}_by_{SUFFIXES[s]}" for c in CALCULATORS for s in STRATA}
assert len(DIRECTIVES) == 18 and len(FILES) == 18

Case = namedtuple("Case", "name bam reference args text", defaults=((), None))
# `args` may name inputs as `{se}` (tests/corpus/out/sam_error), `{fc}` (foundation), `{ex}`
# (exome), `{out}` (tests/corpus/out) and `{call}` (variant_vcfs.py's call.vcf.gz).
FC_BAM, FC_REF = "{fc}/corpus.bam", "{fc}/ref.fa"
PL_REF = "{se}/planted.fa"

CASES = [
    Case("foundation", FC_BAM, FC_REF),
    Case("foundation_vcf", FC_BAM, FC_REF, ["VCF={se}/sites_foundation.vcf.gz"]),
    Case("foundation_vcf_intervals", FC_BAM, FC_REF,
         ["VCF={se}/sites_foundation.vcf.gz", "INTERVAL_ITERATOR=true"]),
    Case("foundation_vcf_out_of_order", FC_BAM, FC_REF, ["VCF={se}/sites_out_of_order.vcf.gz"]),
    Case("foundation_vcf_out_of_order_intervals", FC_BAM, FC_REF,
         ["VCF={se}/sites_out_of_order.vcf.gz", "INTERVAL_ITERATOR=true"]),
    Case("foundation_call_vcf", FC_BAM, FC_REF, ["VCF={call}"]),
    Case("foundation_probability_max_loci", FC_BAM, FC_REF, ["PROBABILITY=0.5", "MAX_LOCI=3000"]),
    Case("foundation_min_q_0", FC_BAM, FC_REF, ["MIN_BASE_Q=0", "MIN_MAPPING_Q=0"]),
    Case("foundation_prior_q_0", FC_BAM, FC_REF, ["PRIOR_Q=0"]),
    Case("foundation_prior_q_100", FC_BAM, FC_REF, ["PRIOR_Q=100"]),
    Case("foundation_intervals", FC_BAM, FC_REF,
         ["INTERVALS={se}/l1.interval_list", "INTERVALS={se}/l2.interval_list"]),
    Case("foundation_mapq_1000_empty", FC_BAM, FC_REF, ["MIN_MAPPING_Q=1000"]),
    Case("foundation_ref_n", FC_BAM, "{se}/ref_n.fa"),
    Case("foundation_cram", "{se}/corpus.cram", FC_REF),
    Case("t1_vcf", "{out}/t1.bam", "{out}/reference.fa", ["VCF={se}/sites_t1.vcf.gz"]),
    Case("exome_vcf", "{ex}/exome.bam", "{ex}/ref.fa", ["VCF={se}/sites_exome.vcf.gz"]),
    Case("planted_overlap", "{se}/overlap.bam", PL_REF),
    Case("planted_indels", "{se}/indels.bam", PL_REF),
    Case("planted_indels_vcf", "{se}/indels.bam", PL_REF, ["VCF={se}/planted_sites.vcf.gz"]),
    Case("planted_indels_vcf_intervals", "{se}/indels.bam", PL_REF,
         ["VCF={se}/planted_sites.vcf.gz", "INTERVAL_ITERATOR=true"]),
    Case("planted_adjacent_indels", "{se}/adjacent.bam", PL_REF, ["VALIDATION_STRINGENCY=SILENT"]),
    Case("planted_adjacent_indels_vcf", "{se}/adjacent.bam", PL_REF,
         ["VALIDATION_STRINGENCY=SILENT", "VCF={se}/planted_sites.vcf.gz"]),
    Case("planted_flags", "{se}/flags.bam", PL_REF),
    Case("planted_flags_min_q_0", "{se}/flags.bam", PL_REF, ["MIN_BASE_Q=0", "MIN_MAPPING_Q=0"]),
]

# (name, bam, reference, args, text): `directives` False leaves the 18 directives and the
# leading `null` out. `text` is Picard's message where it prints one.
ErrorCase = namedtuple("ErrorCase", "name bam reference args text directives",
                       defaults=(True,))
ERROR_CASES = [
    ErrorCase("duplicated_suffix", FC_BAM, FC_REF, ["ERROR_METRICS=ERROR"],
              "Duplicated suffix (error_by_all) found in aggregator class "
              "picard.sam.SamErrorMetric.BaseErrorAggregation.", False),
    ErrorCase("unknown_stratifier", FC_BAM, FC_REF, ["ERROR_METRICS=null", "ERROR_METRICS=ERROR:FOO"],
              "No enum constant picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.FOO",
              False),
    ErrorCase("unknown_error_type", FC_BAM, FC_REF, ["ERROR_METRICS=null", "ERROR_METRICS=FOO"],
              "No enum constant picard.sam.SamErrorMetric.ErrorType.FOO", False),
    ErrorCase("min_mapping_q_negative", FC_BAM, FC_REF, ["MIN_MAPPING_Q=-1"],
              "MIN_MAPPING_Q must be non-negative. found value: -1"),
    ErrorCase("min_base_q_negative", FC_BAM, FC_REF, ["MIN_BASE_Q=-1"],
              "MIN_BASE_Q must be non-negative. found value: -1"),
    ErrorCase("prior_q_negative", FC_BAM, FC_REF, ["PRIOR_Q=-1"],
              "PRIOR_Q must be 2 or more. found value: -1"),
    ErrorCase("max_loci_negative", FC_BAM, FC_REF, ["MAX_LOCI=-1"],
              "MAX_LOCI must be non-negative. found value: -1"),
    ErrorCase("long_homopolymer_negative", FC_BAM, FC_REF, ["LONG_HOMOPOLYMER=-1"],
              "LONG_HOMOPOLYMER must be non-negative. found value: -1"),
    ErrorCase("probability_above_one", FC_BAM, FC_REF, ["PROBABILITY=1.5"],
              "PROBABILITY must be between 0 and 1. found value: 1.5"),
    ErrorCase("error_value_fake", FC_BAM, FC_REF, ["ERROR_VALUE=ERROR"],
              "ERROR_VALUE is a fake argument that is only there to show what are the different "
              "Error aggregation options. Please use it within the ERROR_METRICS argument."),
    ErrorCase("stratifier_value_fake", FC_BAM, FC_REF, ["STRATIFIER_VALUE=ALL"],
              "STRATIFIER_VALUE is a fake argument that is only there to show what are the "
              "different Stratification options. Please use it within the STRATIFIER_VALUE "
              "argument."),
    ErrorCase("prior_q_101", FC_BAM, FC_REF, ["PRIOR_Q=101"], None),
    ErrorCase("unsorted_input", "{se}/unsorted.bam", PL_REF, [], "Input BAM must be sorted by coordinate"),
    ErrorCase("reference_without_dict", "{se}/overlap.bam", "{se}/planted_nodict.fa", [],
              "java.lang.NullPointerException: Cannot invoke "
              "\"htsjdk.samtools.SAMSequenceDictionary.assertSameDictionary("
              "htsjdk.samtools.SAMSequenceDictionary)\" because \"this.sequenceDictionary\" is null"),
    ErrorCase("vcf_without_index", FC_BAM, FC_REF, ["VCF={se}/sites_plain.vcf"],
              "An index is required, but none found with file ending .idx, "
              "for input source: file://{se}/sites_plain.vcf"),
    ErrorCase("vcf_without_index_intervals", FC_BAM, FC_REF,
              ["VCF={se}/sites_plain.vcf", "INTERVAL_ITERATOR=true"],
              "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFFileReader.close()\" "
              "because \"this.vcfFileReader\" is null"),
    ErrorCase("leading_deletion_base_quality", "{se}/lead_del.bam", PL_REF, [], None),
    ErrorCase("no_qualities", "{se}/noqual.bam", PL_REF, [], None),
    ErrorCase("missing_vcf", FC_BAM, FC_REF, ["VCF={se}/absent.vcf.gz"], None),
    ErrorCase("missing_intervals", FC_BAM, FC_REF, ["INTERVALS={se}/absent.interval_list"],
              "Cannot read non-existent file: file://{se}/absent.interval_list"),
]
# `lead_del.bam` fails under BASE_QUALITY alone; every other input fails whatever the directives.
LEADING_DELETION_ARGS = ["ERROR_METRICS=null", "ERROR_METRICS=ERROR:BASE_QUALITY"]

# Cell totals seen per file suffix, for test_inputs_reach_every_counter.
SEEN = {"cases": 0, "picard_runs": 0, "files": 0, "error_runs": 0}
REACHED = {}


@pytest.fixture(scope="session")
def example():
    subprocess.run(["nice", "-n", "15", "cargo", "build", "--release", "-p", "bammetrics-core",
                    "--example", "sam_error_metrics"], cwd=ROOT, check=True, capture_output=True)
    assert EXAMPLE.exists(), EXAMPLE
    return EXAMPLE


@pytest.fixture(scope="session")
def inputs(corpus, exome, tmp_path_factory):
    """The placeholder directories of the cases; writes `sam_error/` when its stamp (the SHA-256
    of sam_error_inputs.py) is absent or differs."""
    if not sam_error_inputs.is_current(SAM_ERROR):
        sam_error_inputs.write_all(SAM_ERROR, corpus, CORPUS / "t1.bam", exome)
    calls = variant_vcfs.build_all(tmp_path_factory.mktemp("variants"))
    return {"se": str(SAM_ERROR), "fc": str(corpus), "ex": str(exome), "out": str(CORPUS),
            "call": str(calls["call.vcf.gz"])}


def resolve(text, inputs):
    return text.format(**inputs)


def command(bam, reference, args, directives, with_directives=True):
    """The shared arguments: input, reference, then the directives and the case's options."""
    shared = [f"I={bam}", f"R={reference}"]
    if with_directives:
        shared += ["ERROR_METRICS=null"] + [f"ERROR_METRICS={d}" for d in directives]
    return shared + list(args)


def run_picard(shared, prefix):
    return subprocess.run(["picard", TOOL, *shared, f"O={prefix}", "VERBOSITY=ERROR", "QUIET=true"],
                          env=picard_env(), capture_output=True, text=True)


def run_example(shared, prefix):
    return subprocess.run([str(EXAMPLE), *shared, f"O={prefix}"], capture_output=True, text=True)


def run_pair(case, tmp, inputs):
    """Picard to `tmp/picard.*`, the example to `tmp/bammetrics.*`, `compare_written`."""
    bam = resolve(case.bam, inputs)
    reference = resolve(case.reference, inputs)
    args = [resolve(a, inputs) for a in case.args]
    shared = command(bam, reference, args, DIRECTIVES)
    picard = run_picard(shared, tmp / "picard")
    assert picard.returncode == 0, f"Picard failed on {case.name}: {picard.stderr[-800:]}"
    ours = run_example(shared, tmp / "bammetrics")
    assert ours.returncode == 0, f"example failed on {case.name}: {ours.stderr[-800:]}"
    for side in ("picard", "bammetrics"):
        written = {p.name[len(side):] for p in tmp.glob(side + "*")}
        assert written == FILES, f"{side} wrote {sorted(written ^ FILES)} off the 18 files"
    seen = []
    cells = compare_written(TOOL, tmp, case.name, seen)
    SEEN["cases"] += 1
    SEEN["picard_runs"] += 1
    SEEN["files"] += len(seen)
    for suffix, parsed in seen:
        REACHED.setdefault(case.name, {})[suffix] = parsed.rows
    return cells, len(seen)


@pytest.mark.parametrize("case", CASES, ids=[c.name for c in CASES])
def test_case(case, example, inputs, tmp_path):
    cells, files = run_pair(case, tmp_path, inputs)
    RESULTS.append((f"sam_error_metrics/{case.name}", cells, cells, f"{files} files"))


@pytest.mark.parametrize("case", ERROR_CASES, ids=[c.name for c in ERROR_CASES])
def test_error_parity(case, example, inputs, tmp_path):
    """Both tools fail; the example writes no file and prints Picard's text where Picard has one."""
    bam = resolve(case.bam, inputs)
    reference = resolve(case.reference, inputs)
    args = [resolve(a, inputs) for a in case.args]
    if case.name == "leading_deletion_base_quality":
        args = LEADING_DELETION_ARGS
        shared = command(bam, reference, args, [], with_directives=False)
    else:
        shared = command(bam, reference, args, DIRECTIVES, with_directives=case.directives)
    picard = run_picard(shared, tmp_path / "picard")
    ours = run_example(shared, tmp_path / "bammetrics")
    SEEN["picard_runs"] += 1
    SEEN["error_runs"] += 1
    assert picard.returncode != 0, f"Picard accepted {case.name}"
    assert ours.returncode != 0, f"the example accepted {case.name}: {ours.stdout[-300:]}"
    assert not list(tmp_path.glob("bammetrics*")), "the example left a file after a failure"
    if case.text:
        text = resolve(case.text, inputs)
        assert text in picard.stderr, f"Picard text not found: {picard.stderr[-600:]}"
        assert text in ours.stderr, f"Picard's text is missing from: {ours.stderr[-600:]}"
    RESULTS.append((f"sam_error_metrics/error/{case.name}", 1, 1, f"exit {ours.returncode}"))


# Refused by bammetrics alone: stratifiers of W33 and a file extension.
REFUSED = [
    ("w33_stratifier", ["ERROR_METRICS=null", "ERROR_METRICS=ERROR:READ_BASE"]),
    ("w33_stratifier_in_fold", ["ERROR_METRICS=null", "ERROR_METRICS=ERROR:CYCLE:GC_CONTENT"]),
    ("file_extension", ["ERROR_METRICS=null", "ERROR_METRICS=ERROR", "FILE_EXTENSION=txt"]),
]


@pytest.mark.parametrize("name,args", REFUSED, ids=[r[0] for r in REFUSED])
def test_refused_before_the_read(name, args, example, inputs, tmp_path):
    shared = command(resolve(FC_BAM, inputs), resolve(FC_REF, inputs), args, [], with_directives=False)
    ours = run_example(shared, tmp_path / "bammetrics")
    assert ours.returncode != 0
    assert not list(tmp_path.glob("bammetrics*"))
    assert "W33" in ours.stderr, ours.stderr[-400:]


def test_inputs_reach_every_counter():
    """The planted inputs make the rare counters nonzero, so equal files mean something."""
    if not REACHED:
        pytest.skip("no case ran")

    def total(case, suffix, column):
        return sum(int(row[column]) for row in REACHED.get(case, {}).get(suffix, []))

    checks = [
        ("planted_overlap", ".overlapping_error_by_all", "NUM_BASES_WITH_OVERLAPPING_READS"),
        ("planted_overlap", ".overlapping_error_by_all", "NUM_DISAGREES_WITH_REFERENCE_ONLY"),
        ("planted_overlap", ".overlapping_error_by_all", "NUM_DISAGREES_WITH_REF_AND_MATE"),
        ("planted_overlap", ".overlapping_error_by_all", "NUM_THREE_WAYS_DISAGREEMENT"),
        ("planted_indels", ".indel_error_by_all", "NUM_INSERTIONS"),
        ("planted_indels", ".indel_error_by_all", "NUM_DELETIONS"),
        ("planted_adjacent_indels", ".indel_error_by_all", "NUM_DELETIONS"),
        ("foundation", ".error_by_all", "ERROR_BASES"),
        ("foundation_ref_n", ".error_by_ref_base", "TOTAL_BASES"),
    ]
    for case, suffix, column in checks:
        if case in REACHED:
            assert total(case, suffix, column) > 0, f"{case} {suffix} {column} is 0"
    print(SEEN)
