"""CollectSamErrorMetrics (waves W32 and W33, registry tool 115) against Picard 3.5.0, tier A.

The core example `sam_error_metrics` (library `bammetrics_core::sam_error_metrics`, the code the
registry tool runs) writes the files. Each case runs Picard once and the example once with the
same arguments; `compare_written` holds every file equal after the `StringHeader` lines.
Picard's log lines are not compared.

The W33 set holds 82 directives: `ERROR` and `INDEL_ERROR` alone and under each of the 31
stratifiers, `OVERLAPPING_ERROR` under 10, and 8 folds. It holds the 18 W32 directives and the
26 defaults. A BAM with an unpaired read that Picard does not call chimeric runs 80: both
`PAIR_PROPERNESS` directives throw there. A case may pass its own directives, or none (Picard's
26 defaults).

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
DIRECTIVES_W32 = [calculator + strata for calculator in CALCULATORS for strata in STRATA]

# Picard's 31 stratifiers besides ALL, in ReadBaseStratification.Stratifier order.
STRATIFIERS = [
    "GC_CONTENT", "READ_ORDINALITY", "READ_BASE", "READ_DIRECTION", "PAIR_ORIENTATION",
    "PAIR_PROPERNESS", "REFERENCE_BASE", "PRE_DINUC", "POST_DINUC", "HOMOPOLYMER_LENGTH",
    "HOMOPOLYMER", "BINNED_HOMOPOLYMER", "FLOWCELL_TILE", "FLOWCELL_Y", "FLOWCELL_X",
    "READ_GROUP", "CYCLE", "BINNED_CYCLE", "SOFT_CLIPS", "INSERT_LENGTH", "BASE_QUALITY",
    "MAPPING_QUALITY", "MISMATCHES_IN_READ", "ONE_BASE_PADDED_CONTEXT",
    "TWO_BASE_PADDED_CONTEXT", "CONSENSUS", "NS_IN_READ", "INSERTIONS_IN_READ",
    "DELETIONS_IN_READ", "INDELS_IN_READ", "INDEL_LENGTH",
]
DIRECTIVES_W33 = (
    ["ERROR"] + ["ERROR:" + s for s in STRATIFIERS]
    + ["INDEL_ERROR"] + ["INDEL_ERROR:" + s for s in STRATIFIERS]
    + ["OVERLAPPING_ERROR" + t for t in (
        "", ":READ_ORDINALITY", ":CYCLE", ":BASE_QUALITY", ":REFERENCE_BASE",
        ":READ_ORDINALITY:CYCLE", ":INSERT_LENGTH", ":READ_ORDINALITY:HOMOPOLYMER",
        ":READ_ORDINALITY:GC_CONTENT", ":PAIR_ORIENTATION")]
    + ["ERROR:READ_ORDINALITY:CYCLE", "ERROR:READ_ORDINALITY:HOMOPOLYMER",
       "ERROR:READ_ORDINALITY:GC_CONTENT", "ERROR:READ_ORDINALITY:PRE_DINUC",
       "ERROR:HOMOPOLYMER:READ_DIRECTION", "ERROR:READ_DIRECTION:HOMOPOLYMER",
       "ERROR:READ_GROUP:GC_CONTENT:BINNED_CYCLE", "INDEL_ERROR:READ_ORDINALITY:CYCLE"]
)
PAIR_PROPERNESS = {"ERROR:PAIR_PROPERNESS", "INDEL_ERROR:PAIR_PROPERNESS"}
DIRECTIVES_UNPAIRED = [d for d in DIRECTIVES_W33 if d not in PAIR_PROPERNESS]
# Picard 3.5.0's ERROR_METRICS default, in list order.
DEFAULTS = [
    "ERROR", "ERROR:BASE_QUALITY", "ERROR:INSERT_LENGTH", "ERROR:GC_CONTENT",
    "ERROR:READ_DIRECTION", "ERROR:PAIR_ORIENTATION", "ERROR:HOMOPOLYMER",
    "ERROR:BINNED_HOMOPOLYMER", "ERROR:CYCLE", "ERROR:READ_ORDINALITY",
    "ERROR:READ_ORDINALITY:CYCLE", "ERROR:READ_ORDINALITY:HOMOPOLYMER",
    "ERROR:READ_ORDINALITY:GC_CONTENT", "ERROR:READ_ORDINALITY:PRE_DINUC",
    "ERROR:MAPPING_QUALITY", "ERROR:READ_GROUP", "ERROR:MISMATCHES_IN_READ",
    "ERROR:ONE_BASE_PADDED_CONTEXT", "OVERLAPPING_ERROR", "OVERLAPPING_ERROR:BASE_QUALITY",
    "OVERLAPPING_ERROR:INSERT_LENGTH", "OVERLAPPING_ERROR:READ_ORDINALITY",
    "OVERLAPPING_ERROR:READ_ORDINALITY:CYCLE", "OVERLAPPING_ERROR:READ_ORDINALITY:HOMOPOLYMER",
    "OVERLAPPING_ERROR:READ_ORDINALITY:GC_CONTENT", "INDEL_ERROR",
]
assert len(STRATIFIERS) == 31 and len(set(DIRECTIVES_W33)) == len(DIRECTIVES_W33) == 82
assert len(DIRECTIVES_UNPAIRED) == 80 and len(DIRECTIVES_W32) == 18 and len(DEFAULTS) == 26
assert set(DIRECTIVES_W32) <= set(DIRECTIVES_W33) and set(DEFAULTS) <= set(DIRECTIVES_W33)

# The W33 set for `fwd_lead_del.bam` (68): no BASE_QUALITY, no OVERLAPPING_ERROR.
LEADING_DELETION_SET = [d for d in DIRECTIVES_UNPAIRED
                        if not d.endswith(":BASE_QUALITY") and not d.startswith("OVERLAPPING")]
assert len(LEADING_DELETION_SET) == 68

# BAM stems with an unpaired read Picard does not call chimeric: the 80-directive set.
UNPAIRED = frozenset({"strata", "indels", "adjacent", "overlap", "fwd_lead_del", "ins_nm", "flags"})
# `directives` of a case that passes no ERROR_METRICS: Picard's 26 defaults run.
PICARD_DEFAULTS = "defaults"
SILENT = "VALIDATION_STRINGENCY=SILENT"

# `directives`: None for the W33 set (82, or 80 for a BAM in UNPAIRED), a list of its own, or
# PICARD_DEFAULTS for no ERROR_METRICS at all.
Case = namedtuple("Case", "name bam reference args directives", defaults=((), None))
# `args` may name inputs as `{se}` (tests/corpus/out/sam_error), `{fc}` (foundation), `{ex}`
# (exome), `{out}` (tests/corpus/out) and `{call}` (variant_vcfs.py's call.vcf.gz).
FC_BAM, FC_REF = "{fc}/corpus.bam", "{fc}/ref.fa"
PL_REF = "{se}/planted.fa"
STRATA_BAM = "{se}/strata.bam"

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
    # Wave W33.
    Case("foundation_defaults", FC_BAM, FC_REF, directives=PICARD_DEFAULTS),
    Case("strata_defaults", STRATA_BAM, PL_REF, [SILENT], PICARD_DEFAULTS),
    Case("strata", STRATA_BAM, PL_REF, [SILENT]),
    Case("strata_lh2_lbs7", STRATA_BAM, PL_REF,
         [SILENT, "LONG_HOMOPOLYMER=2", "LOCATION_BIN_SIZE=7"]),
    Case("strata_lh0_lbs_negative", STRATA_BAM, PL_REF,
         [SILENT, "LONG_HOMOPOLYMER=0", "LOCATION_BIN_SIZE=-1000"]),
    # The full set would divide by zero; FLOWCELL_TILE never divides.
    Case("strata_lbs0_unused", STRATA_BAM, PL_REF, [SILENT, "LOCATION_BIN_SIZE=0"],
         ["ERROR:FLOWCELL_TILE"]),
    Case("pairs", "{se}/pairs.bam", PL_REF, [SILENT]),
    # `0 3D20M`: BASE_QUALITY and the overlapping calculator read offset -1 and throw in both
    # tools (leading_deletion_base_quality, leading_deletion_overlapping), so they are left out.
    Case("fwd_lead_del", "{se}/fwd_lead_del.bam", PL_REF, directives=LEADING_DELETION_SET),
    Case("ins_nm", "{se}/ins_nm.bam", PL_REF),
    Case("foundation_ext_txt", FC_BAM, FC_REF, ["FILE_EXTENSION=.txt"]),
    Case("foundation_ext_bare", FC_BAM, FC_REF, ["EXT=txt"]),
    Case("foundation_ext_dot", FC_BAM, FC_REF, ["FILE_EXTENSION=."]),
    # Picard trims each term; the full set would collide with ERROR:CYCLE's file.
    Case("foundation_spaces", FC_BAM, FC_REF, directives=[" ERROR : CYCLE "]),
]

NPE_READ_GROUP = ("java.lang.NullPointerException: Cannot invoke "
                  "\"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" because the return "
                  "value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null")
# (name, bam, reference, args, text, directives): `directives` "w32" runs the 18 W32
# directives, a list runs those, None passes no ERROR_METRICS but the case's own. `text` is
# Picard's message; None where the two tools name different paths (R16) or Picard has none.
ErrorCase = namedtuple("ErrorCase", "name bam reference args text directives",
                       defaults=("w32",))
ERROR_CASES = [
    ErrorCase("duplicated_suffix", FC_BAM, FC_REF, ["ERROR_METRICS=ERROR"],
              "Duplicated suffix (error_by_all) found in aggregator class "
              "picard.sam.SamErrorMetric.BaseErrorAggregation.", None),
    ErrorCase("unknown_stratifier", FC_BAM, FC_REF, ["ERROR_METRICS=null", "ERROR_METRICS=ERROR:FOO"],
              "No enum constant picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.FOO",
              None),
    ErrorCase("unknown_error_type", FC_BAM, FC_REF, ["ERROR_METRICS=null", "ERROR_METRICS=FOO"],
              "No enum constant picard.sam.SamErrorMetric.ErrorType.FOO", None),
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
    # Fails under BASE_QUALITY alone.
    ErrorCase("leading_deletion_base_quality", "{se}/lead_del.bam", PL_REF, [],
              "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 20",
              ["ERROR:BASE_QUALITY"]),
    ErrorCase("no_qualities", "{se}/noqual.bam", PL_REF, [],
              "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"),
    ErrorCase("missing_vcf", FC_BAM, FC_REF, ["VCF={se}/absent.vcf.gz"],
              "Cannot read non-existent file: file://{se}/absent.vcf.gz"),
    ErrorCase("missing_intervals", FC_BAM, FC_REF, ["INTERVALS={se}/absent.interval_list"],
              "Cannot read non-existent file: file://{se}/absent.interval_list"),
    # Wave W33: the throwing stratifiers, the TagInt errors, FILE_EXTENSION, the parser.
    ErrorCase("leading_deletion_overlapping", "{se}/fwd_lead_del.bam", PL_REF, [],
              "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 20",
              ["OVERLAPPING_ERROR"]),
    ErrorCase("pair_properness_unpaired", STRATA_BAM, PL_REF, [SILENT],
              "java.lang.IllegalStateException: Inappropriate call if not paired read",
              ["ERROR:PAIR_PROPERNESS"]),
    ErrorCase("fold_right_part_throws", STRATA_BAM, PL_REF, [SILENT],
              "java.lang.IllegalStateException: Inappropriate call if not paired read",
              ["ERROR:READ_ORDINALITY:PAIR_PROPERNESS"]),
    ErrorCase("read_group_missing", "{se}/no_rg.bam", PL_REF, [], NPE_READ_GROUP,
              ["ERROR:READ_GROUP"]),
    ErrorCase("read_group_unknown", "{se}/rg_unknown.bam", PL_REF, [SILENT], NPE_READ_GROUP,
              ["ERROR:READ_GROUP"]),
    ErrorCase("mismatches_leading_deletion", "{se}/lead_del_nm.bam", PL_REF, [],
              "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 20",
              ["ERROR:MISMATCHES_IN_READ"]),
    ErrorCase("binned_cycle_reverse_leading_deletion", "{se}/rev_lead_del.bam", PL_REF, [],
              "java.lang.IllegalArgumentException: Value for CycleBin must be between 0 and 1 "
              "(inclusive), found: 1.05000", ["ERROR:BINNED_CYCLE"]),
    ErrorCase("indel_length_hard_clip", "{se}/hard_lead_del.bam", PL_REF, [],
              "java.lang.IllegalStateException: Wrong CIGAR operator for the given position.",
              ["ERROR:INDEL_LENGTH"]),
    ErrorCase("nm_string", "{se}/nm_string.bam", PL_REF, [],
              "java.lang.RuntimeException: Value for tag NM is not Number: class java.lang.String",
              ["ERROR:MISMATCHES_IN_READ"]),
    ErrorCase("cd_string", "{se}/cd_string.bam", PL_REF, [],
              "java.lang.RuntimeException: Value for tag cD is not Number: class java.lang.String",
              ["ERROR:CONSENSUS"]),
    ErrorCase("location_bin_size_zero", STRATA_BAM, PL_REF, [SILENT, "LOCATION_BIN_SIZE=0"],
              "java.lang.ArithmeticException: / by zero", ["ERROR:FLOWCELL_X"]),
    # Picard checks OUTPUT + suffix + FILE_EXTENSION without the dot, so the paths differ.
    ErrorCase("ext_slash", FC_BAM, FC_REF, ["EXT=/x"], None, ["ERROR"]),
    ErrorCase("lower_case_stratifier", FC_BAM, FC_REF, [],
              "java.lang.IllegalArgumentException: No enum constant "
              "picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.cycle",
              ["ERROR:cycle"]),
    ErrorCase("empty_term", FC_BAM, FC_REF, [],
              "java.lang.IllegalArgumentException: No enum constant "
              "picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.\n",
              ["ERROR::CYCLE"]),
]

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


def directive_set(case):
    """The directives a case passes (None for none), and the number of files it writes."""
    if case.directives == PICARD_DEFAULTS:
        return None, len(DEFAULTS)
    if case.directives is not None:
        return list(case.directives), len(case.directives)
    stem = case.bam.rsplit("/", 1)[-1].removesuffix(".bam")
    directives = DIRECTIVES_UNPAIRED if stem in UNPAIRED else DIRECTIVES_W33
    return directives, len(directives)


def command(bam, reference, args, directives):
    """The shared arguments: input, reference, then `null` and the directives when there are
    any, then the case's options."""
    shared = [f"I={bam}", f"R={reference}"]
    if directives is not None:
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
    directives, expected = directive_set(case)
    shared = command(bam, reference, args, directives)
    picard = run_picard(shared, tmp / "picard")
    assert picard.returncode == 0, f"Picard failed on {case.name}: {picard.stderr[-800:]}"
    ours = run_example(shared, tmp / "bammetrics")
    assert ours.returncode == 0, f"example failed on {case.name}: {ours.stderr[-800:]}"
    for side in ("picard", "bammetrics"):
        written = list(tmp.glob(side + "*"))
        assert len(written) == expected, f"{side} wrote {len(written)} files, not {expected}"
    seen = []
    cells = compare_written(TOOL, tmp, case.name, seen)
    SEEN["cases"] += 1
    SEEN["picard_runs"] += 1
    SEEN["files"] += len(seen)
    for suffix, parsed in seen:
        REACHED.setdefault(case.name, {})[suffix] = parsed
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
    directives = DIRECTIVES_W32 if case.directives == "w32" else case.directives
    shared = command(bam, reference, args, directives)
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
        assert text in ours.stderr + "\n", f"Picard's text is missing from: {ours.stderr[-600:]}"
    RESULTS.append((f"sam_error_metrics/error/{case.name}", 1, 1, f"exit {ours.returncode}"))


def test_inputs_reach_every_counter():
    """The planted inputs make the rare counters nonzero and reach the rare keys, so equal files
    mean something. Fails when no case ran, so a filtered run cannot pass it silently."""
    def rows(case, suffix):
        parsed = REACHED.get(case, {}).get(suffix)
        return [] if parsed is None else parsed.rows

    def total(case, suffix, column):
        return sum(int(row[column]) for row in rows(case, suffix))

    def covariates(case, suffix):
        return [row["COVARIATE"] for row in rows(case, suffix)]

    counters = [
        ("planted_overlap", ".overlapping_error_by_all", "NUM_BASES_WITH_OVERLAPPING_READS"),
        ("planted_overlap", ".overlapping_error_by_all", "NUM_DISAGREES_WITH_REFERENCE_ONLY"),
        ("planted_overlap", ".overlapping_error_by_all", "NUM_DISAGREES_WITH_REF_AND_MATE"),
        ("planted_overlap", ".overlapping_error_by_all", "NUM_THREE_WAYS_DISAGREEMENT"),
        ("planted_indels", ".indel_error_by_all", "NUM_INSERTIONS"),
        ("planted_indels", ".indel_error_by_all", "NUM_DELETIONS"),
        ("planted_adjacent_indels", ".indel_error_by_all", "NUM_DELETIONS"),
        ("foundation", ".error_by_all", "ERROR_BASES"),
        ("foundation_ref_n", ".error_by_ref_base", "TOTAL_BASES"),
        ("ins_nm", ".error_by_mismatches_in_read", "TOTAL_BASES"),
    ]
    # Keys Picard printed in probes strata_all_s and pairs_prop (R19).
    keys = [
        ("strata", ".error_by_consensus", ["SIMPLEX_SINGLETON", "SIMPLEX_CONSENSUS",
                                           "DUPLEX_SINGLETON", "DUPLEX_CONSENSUS", "UNKNOWN"]),
        ("strata", ".error_by_tile", ["-3", "-1", "1101", "2202", "4464"]),
        ("strata", ".error_by_insert_length", ["-2147483648", "0", "90", "140", "180", "400"]),
        ("strata", ".error_by_mapping_quality", ["25", "60", "255"]),
        ("strata", ".error_by_read_direction", ["+", "-"]),
        ("pairs", ".error_by_pair_proper", ["PROPER", "IMPROPER", "CHIMERIC", "DISCORDANT",
                                            "UNKNOWN"]),
        ("pairs", ".error_by_pair_orientation", ["F1R2", "F2R1", "F1F2", "R1R2"]),
    ]
    checked = 0
    for case, suffix, column in counters:
        if case in REACHED:
            assert total(case, suffix, column) > 0, f"{case} {suffix} {column} is 0"
            checked += 1
    for case, suffix, expected in keys:
        if case in REACHED:
            assert covariates(case, suffix) == expected, (case, suffix, covariates(case, suffix))
            checked += 1
    print(SEEN, f"{checked} reach checks")
    assert checked > 0, "no case ran: the reach checks checked nothing"
