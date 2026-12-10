"""ValidateSamFile part 1 (wave W29) against Picard 3.5.0, tier A.

The core example `validate_sam` (library `bammetrics_core::validate_sam`) runs the record,
flag, CIGAR, mate and quality rules of ValidateSamFile on a BAM. Every BAM of
`tests/data/validate_sam/` tagged `wave = 29` in `cases.tsv` runs once per mode under Picard
(`picard_batch`: one JVM per mode, `O=` a file per case) and once per mode through the
example; the example's standard output must equal Picard's `OUTPUT` file byte for byte and
its exit status Picard's `doWork` return (-1 is 255). Picard's INFO and WARN log lines go to
standard error and are not compared.

`SITES` lists the 61 message sites of the wave (38 types) with the fixture that reaches each;
the 12 sites with no BAM fixture are in `UNREACHABLE` with the reason.
"""
import collections
import re
import subprocess
from collections import namedtuple

import pytest

from cases import ROOT
from run_picard import picard_batch, picard_env

DATA = ROOT / "tests" / "data" / "validate_sam"
EXPECTED = DATA / "expected"
EXAMPLE = ROOT / "target" / "release" / "examples" / "validate_sam"
MODES = ("VERBOSE", "SUMMARY")

Site = namedtuple("Site", "type severity site message fixtures")


def site(kind, severity, where, message, *fixtures):
    return Site(kind, severity, where, message, fixtures)


E, W = "ERROR", "WARNING"
UNPAIRED = "Mate unmapped flag should not be set for unpaired read."

# One row per message site of the wave: type, severity, htsjdk site, message (`<x>` is a
# placeholder; a trailing space is part of the message), the fixtures that print it.
SITES = [
    # SAMRecord.isValid, unpaired
    site("INVALID_FLAG_PROPER_PAIR", E, "SAMRecord 1977",
         "Proper pair flag should not be set for unpaired read.", "flag_proper_pair_unpaired"),
    site("INVALID_FLAG_MATE_UNMAPPED", E, "SAMRecord 1985", UNPAIRED,
         "flag_mate_unmapped_unpaired"),
    site("INVALID_FLAG_MATE_NEG_STRAND", E, "SAMRecord 1993",
         "Mate negative strand flag should not be set for unpaired read.",
         "flag_mate_neg_strand_unpaired"),
    site("INVALID_FLAG_FIRST_OF_PAIR", E, "SAMRecord 2001",
         "First of pair flag should not be set for unpaired read.",
         "flag_first_of_pair_unpaired"),
    site("INVALID_FLAG_SECOND_OF_PAIR", E, "SAMRecord 2009",
         "Second of pair flag should not be set for unpaired read.",
         "flag_second_of_pair_unpaired"),
    site("INVALID_MATE_REF_INDEX", E, "SAMRecord 2017",
         "MRNM should not be set for unpaired read.", "mate_ref_index_unpaired"),
    site("INVALID_UNPAIRED_MATE_REFERENCE", E, "SAMRecord 2025",
         "Unpaired read mate reference is <name> not * for unpaired read",
         "mate_ref_index_unpaired_with_pos"),
    # SAMRecord.isValid, paired
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2293 mate",
         "Mate Alignment start should be 0 because reference name = *.",
         "mate_start_nonzero_mate_ref_star"),
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2302 mate",
         "Mate Alignment start should != 0 because reference name != *.",
         "mate_start_zero_mate_ref_set"),
    site("INVALID_REFERENCE_INDEX", E, "SAMRecord 2314 mate",
         "Mate Reference sequence not found in sequence dictionary."),
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2322 mate",
         "Mate Alignment start (<pos>) must be <= reference sequence length (<len>) "
         "on reference <name>", "mate_start_past_mate_ref_end"),
    site("INVALID_FLAG_MATE_UNMAPPED", E, "SAMRecord 2042",
         "Mapped mate should have mate reference name", "mapped_mate_without_mate_ref"),
    site("PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND", W, "SAMRecord 2050",
         "Paired read should be marked as first of pair or second of pair.",
         "paired_not_first_or_second"),
    # SAMRecord.isValid, every record
    site("INVALID_INSERT_SIZE", E, "SAMRecord 2068", "Insert size out of range",
         "insert_size_min_int"),
    site("INVALID_FLAG_NOT_PRIM_ALIGNMENT", E, "SAMRecord 2075",
         "Secondary alignment flag should not be set for unmapped read.",
         "unmapped_secondary"),
    site("INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT", E, "SAMRecord 2083",
         "Supplementary alignment flag should not be set for unmapped read.",
         "unmapped_supplementary"),
    site("INVALID_MAPPING_QUALITY", E, "SAMRecord 2091",
         "MAPQ should be 0 for unmapped read.", "unmapped_mapq"),
    site("INVALID_MAPPING_QUALITY", E, "SAMRecord 2109", "MAPQ should be < 256."),
    site("INVALID_CIGAR", E, "SAMRecord 2115",
         "CIGAR should have > zero elements for mapped read.", "mapped_no_cigar"),
    site("INVALID_FLAG_READ_UNMAPPED", E, "SAMRecord 2136",
         "Mapped read should have valid reference name", "mapped_no_ref"),
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2293",
         "Alignment start should be 0 because reference name = *.",
         "unmapped_start_without_ref"),
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2302",
         "Alignment start should != 0 because reference name != *.", "mapped_pos_zero"),
    site("INVALID_REFERENCE_INDEX", E, "SAMRecord 2314",
         "Reference sequence not found in sequence dictionary."),
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2322",
         "Alignment start (<pos>) must be <= reference sequence length (<len>) "
         "on reference <name>", "unmapped_placed_past_end"),
    site("MISMATCH_READ_LENGTH_AND_QUALS_LENGTH", E, "SAMRecord 2212",
         "Read length does not match quals length"),
    site("INVALID_UNALIGNED_MATE_START", E, "SAMRecord 2222",
         "The unaligned mate start position is <pos>, should be 0",
         "unaligned_mate_start_unpaired"),
    site("MISMATCH_CIGAR_SEQ_LENGTH", E, "SAMRecord 2234",
         "CIGAR covers <n> bases but the sequence is <m> read bases ", "cigar_seq_length"),
    site("MISMATCH_SEQ_QUAL_LENGTH", E, "SAMRecord 2244",
         "Read length is  <m> bases but have <q> qualities "),
    # Cigar.isValid and SAMUtils.validateCigar
    site("INVALID_CIGAR", E, "Cigar 154", "CIGAR element with zero length",
         "cigar_zero_length"),
    site("INVALID_CIGAR", E, "Cigar 166",
         "Hard clipping operator not at start or end of CIGAR", "cigar_hard_clip_middle"),
    site("INVALID_CIGAR", E, "Cigar 182",
         "Soft clipping CIGAR operator can only be inside of hard clipping operator",
         "cigar_soft_clip_second"),
    site("INVALID_CIGAR", E, "Cigar 191",
         "Soft clipping CIGAR operator can only be inside of hard clipping operator",
         "cigar_soft_clip_second_last"),
    site("INVALID_CIGAR", E, "Cigar 199",
         "Soft clipping CIGAR operator can at start or end of read, or be inside of "
         "hard clipping operator", "cigar_soft_clip_middle"),
    site("ADJACENT_INDEL_IN_CIGAR", W, "Cigar 220",
         "No M or N operator between pair of <I or D> operators in CIGAR",
         "cigar_adjacent_insertions", "cigar_adjacent_deletions", "cigar_three_insertions"),
    site("INVALID_CIGAR", E, "Cigar 237", "Padding operator not valid at end of CIGAR",
         "cigar_pad_end"),
    site("INVALID_CIGAR", E, "Cigar 245",
         "Padding operator not between real operators in CIGAR", "cigar_pad_not_between_real"),
    site("INVALID_CIGAR", E, "Cigar 255", "No real operator (M|I|D|N) in CIGAR",
         "cigar_no_real_operator"),
    site("INVALID_CIGAR", E, "SAMRecord 1878", "Unrecognized CigarOperator: <code>",
         "cigar_bad_op_code_empty_seq"),
    site("CIGAR_MAPS_OFF_REFERENCE", E, "SAMUtils 952 read",
         "Read CIGAR M operator maps off end of reference", "cigar_maps_off_reference",
         "mate_cigar_off_reference"),
    # SAMUtils.validateMateCigar
    site("INVALID_CIGAR", E, "Cigar 154 to 255 on MC",
         "(?:Hard clipping operator not at start or end of CIGAR"
         "|No real operator \\(M\\|I\\|D\\|N\\) in CIGAR)",
         "mate_cigar_invalid_ops", "x_mate_cigar_no_real_op"),
    site("CIGAR_MAPS_OFF_REFERENCE", E, "SAMUtils 952 mate",
         "Mate CIGAR M operator maps off end of reference",
         "x_mate_cigar_off_reference_lone"),
    site("MATE_CIGAR_STRING_INVALID_PRESENCE", E, "SAMUtils 1002",
         "Mate CIGAR String (MC Attribute) present for a read whose mate is unmapped",
         "mate_cigar_mate_unmapped"),
    site("MATE_CIGAR_STRING_INVALID_PRESENCE", E, "SAMUtils 994",
         "Mate CIGAR String (MC Attribute) present for an unpaired read"),
    # PairEndInfo.validateMates and the end sweep
    site("MISMATCH_MATE_ALIGNMENT_START", E, "SamFileValidator 840",
         "Mate alignment does not match alignment start of mate", "mismatch_mate_start"),
    site("MISMATCH_FLAG_MATE_NEG_STRAND", E, "SamFileValidator 847",
         "Mate negative strand flag does not match read negative strand flag of mate",
         "mismatch_mate_neg_strand"),
    site("MISMATCH_MATE_REF_INDEX", E, "SamFileValidator 854",
         "Mate reference index (MRNM) does not match reference index of mate",
         "mismatch_mate_ref_index", "mismatch_mate_ref_index_coord"),
    site("MISMATCH_FLAG_MATE_UNMAPPED", E, "SamFileValidator 861",
         "Mate unmapped flag does not match read unmapped flag of mate",
         "mismatch_mate_unmapped"),
    site("MISMATCH_MATE_CIGAR_STRING", E, "SamFileValidator 868",
         "Mate CIGAR string does not match CIGAR string of mate", "mismatch_mate_cigar"),
    site("MATES_ARE_SAME_END", E, "SamFileValidator 825 first",
         "Both mates are marked as first of pair", "mates_both_first"),
    site("MATES_ARE_SAME_END", E, "SamFileValidator 825 second",
         "Both mates are marked as second of pair", "mates_both_second"),
    site("MATE_NOT_FOUND", E, "SamFileValidator 291", "Mate not found for paired read",
         "mate_not_found", "mate_not_found_order", "mate_not_found_coord"),
    # Quality
    site("QUALITY_NOT_STORED", W, "SamFileValidator 347",
         "QUAL field is set to * (unspecified quality scores), this is allowed by the "
         "SAM specification but many tools expect reads to include qualities ",
         "qual_missing", "qual_first_ff_only", "quality_not_stored_cap"),
    site("INVALID_QUALITY_FORMAT", W, "SamFileValidator 363",
         "Detected <format> quality score encoding, but expected Standard."),
    site("INVALID_QUALITY_FORMAT", W, "SamFileValidator 371", "<SAMException message>"),
    # File level
    site("BAM_FILE_MISSING_TERMINATOR_BLOCK", W, "SamFileValidator 226",
         "Read name <uri>, Older BAM file -- does not have terminator block", "no_eof_block"),
    site("TRUNCATED_FILE", E, "SamFileValidator 221",
         "Read name <uri>, BAM file has defective last gzip block", "x_truncated_last_block"),
    site("TRUNCATED_FILE", E, "SamFileValidator 380", "File is truncated",
         "x_truncated_last_block"),
    # Types htsjdk 5.0.0 declares and never raises on a record the reader hands out
    site("MISSING_HEADER", E, "SAMUtils 941", "Header is missing"),
    site("MATE_FIELD_MISMATCH", E, "declared", "Mate field mismatch"),
    site("INVALID_INDEXING_BIN", E, "SAMRecord 2145", "Indexing bin mismatch"),
    site("EMPTY_READ", E, "SAMRecord 2186 and 2200", "Empty read"),
]

SAM_TEXT = "sam text only: W30 (htsjdk reads a reference name or a length from SAM text only)"
UNREACHABLE = {
    "INVALID_REFERENCE_INDEX SAMRecord 2314 mate":
        SAM_TEXT + "; a BAM with a mate reference id past the dictionary throws in BAMRecord",
    "INVALID_MAPPING_QUALITY SAMRecord 2109":
        SAM_TEXT + "; the BAM MAPQ is one byte",
    "INVALID_REFERENCE_INDEX SAMRecord 2314":
        SAM_TEXT + "; a BAM with a reference id past the dictionary throws in BAMRecord",
    "MISMATCH_READ_LENGTH_AND_QUALS_LENGTH SAMRecord 2212":
        SAM_TEXT + "; a BAM holds l_seq quality bytes",
    "MISMATCH_SEQ_QUAL_LENGTH SAMRecord 2244":
        SAM_TEXT + "; a BAM holds l_seq quality bytes",
    "MATE_CIGAR_STRING_INVALID_PRESENCE SAMUtils 994":
        "validateMateFields returns first for an unpaired record",
    "INVALID_QUALITY_FORMAT SamFileValidator 363":
        "the detector expects Standard and phred 0 to 93 maps into 33 to 126",
    "INVALID_QUALITY_FORMAT SamFileValidator 371":
        "phred 94 and up throws Cannot encode phred score first (a crash, exit 255)",
    "MISSING_HEADER SAMUtils 941": "every record from a reader has a header",
    "MATE_FIELD_MISMATCH declared": "declared, raised nowhere in htsjdk 5.0.0",
    "INVALID_INDEXING_BIN SAMRecord 2145":
        "SAMRecord 2145 is commented out; a wrong bin passes (x_wrong_bin)",
    "EMPTY_READ SAMRecord 2186 and 2200": "SAMRecord 2186 and 2200 are commented out",
}


def key(row):
    return f"{row.type} {row.site}"


def template(message):
    """The regex of a message: `<x>` matches anything, the rest is literal."""
    if message.startswith("(?:"):
        return message
    return ".*".join(re.escape(part) for part in re.split(r"<[^>]*>", message))


Row = collections.namedtuple("Row", "case wave input args rules note")


def rows():
    """The rows of cases.tsv (case, wave, input, args, rules, note); `args` is a list."""
    lines = (DATA / "cases.tsv").read_text().splitlines()
    assert lines[0] == "case\twave\tinput\targs\trules\tnote"
    out = []
    for line in lines[1:]:
        case, wave, input, args, rules, note = line.split("\t")
        out.append(Row(case, int(wave), input, args.split(), rules, note))
    return out


def cases(wave=None):
    """The names of the rows of cases.tsv, optionally one wave."""
    return [row.case for row in rows() if wave is None or row.wave == wave]


# The five wave 30 cases W29 wrote: their reports hold a rule of W30. The Picard runs
# of this module cover them with the wave 29 cases until Task 5 of W30 rewires it.
W29_BUILT_30 = ["empty_dictionary_mapped", "no_hd_no_rg", "x_many_in_one_record", "y_no_nm",
                "y_no_nm_bad_cigar"]
CASES_29 = cases(29)
CASES_ALL = CASES_29 + W29_BUILT_30


def bam(case):
    return DATA / f"{case}.bam"


def example(case, mode, *extra, input=None):
    """The core example on a case: (exit status, standard output, standard error)."""
    done = subprocess.run(
        [str(EXAMPLE), f"I={input or bam(case)}", f"MODE={mode}", *extra],
        capture_output=True)
    return done.returncode, done.stdout, done.stderr


def picard_runs(names, mode, tmp_path, extra=None):
    """One `picard_batch` JVM for `names` in `mode`, `O=` a file per case: {case: (code, bytes)}
    with Picard's -1 as 255. `extra` maps a case to its further arguments."""
    extra = extra or {}
    lines, outs = [], {}
    for name in names:
        out = tmp_path / f"{name}.{mode}.txt"
        outs[name] = out
        lines.append(["ValidateSamFile", f"I={bam(name)}", f"O={out}", f"MODE={mode}",
                      *extra.get(name, [])])
    codes = picard_batch(lines, tmp_path)
    return {name: (255 if code == -1 else code,
                   outs[name].read_bytes() if outs[name].exists() else b"")
            for name, code in zip(names, codes)}


@pytest.fixture(scope="session")
def built():
    assert EXAMPLE.exists(), f"build it: cargo build --release -p bammetrics-core --example validate_sam ({EXAMPLE})"


@pytest.fixture(scope="session")
def picard(tmp_path_factory):
    """Picard's runs of every case, per mode, in one JVM each."""
    runs = {}
    for mode in MODES:
        runs[mode] = picard_runs(CASES_ALL, mode, tmp_path_factory.mktemp(f"picard_{mode}"))
    return runs


def first_difference(want, got):
    want, got = want.split(b"\n"), got.split(b"\n")
    for index in range(max(len(want), len(got))):
        a = want[index] if index < len(want) else None
        b = got[index] if index < len(got) else None
        if a != b:
            return f"line {index + 1}: picard {a!r} example {b!r}"
    return "equal"


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("case", CASES_29)
def test_fixture(case, mode, picard, built):
    """The example's standard output and exit status equal Picard's file and return."""
    code, want = picard[mode][case]
    status, out, _ = example(case, mode)
    assert (status, out) == (code, want), (
        f"{case} {mode}: status picard {code} example {status}; {first_difference(want, out)}")


@pytest.mark.parametrize("mode", MODES)
def test_expected_files_are_picards(mode, picard):
    """`expected/` holds Picard's bytes, the file URI written as `<uri>`, and its codes."""
    codes = dict(line.split("\t") for line in (EXPECTED / "codes.tsv").read_text().splitlines())
    for case in CASES_ALL:
        code, got = picard[mode][case]
        uri = bam(case).as_uri().encode()
        assert got.replace(uri, b"<uri>") == (EXPECTED / f"{case}.{mode}.txt").read_bytes(), case
        listed = int(codes[f"{case}.{mode}"])
        assert code == (255 if listed == -1 else listed), case


def summary_types(text):
    return set(re.findall(rb"^(?:ERROR|WARNING):(\w+)\t\d+$", text, re.M))


def test_only_w29_types(picard):
    """Picard prints no type of W30 or W31 on a case tagged wave 29."""
    known = {row.type.encode() for row in SITES}
    for case in CASES_29:
        extra = summary_types(picard["SUMMARY"][case][1]) - known
        assert not extra, f"{case}: {sorted(extra)}"


def line_pattern(row):
    return re.compile(f"^{row.severity}::{row.type}:(?:.*, )?{template(row.message)}$")


def test_rules_are_covered(picard):
    """Every site has a fixture that makes Picard print it, or a reason it cannot."""
    assert len(SITES) == 61 and len({row.type for row in SITES}) == 38
    assert len({key(row) for row in SITES}) == 61
    with_fixture = [row for row in SITES if row.fixtures]
    without = [row for row in SITES if not row.fixtures]
    assert len(with_fixture) == 49 and len(without) == 12
    assert {key(row) for row in without} == set(UNREACHABLE)
    wave_29 = set(CASES_29)
    for row in with_fixture:
        pattern = line_pattern(row)
        for fixture in row.fixtures:
            assert fixture in wave_29, f"{key(row)}: {fixture} is not a wave 29 case"
            verbose = picard["VERBOSE"][fixture][1].decode("latin-1").split("\n")
            assert any(pattern.match(line) for line in verbose), (
                f"{key(row)}: Picard prints no such line on {fixture}")
            histogram = f"{row.severity}:{row.type}".encode()
            assert re.search(rb"^" + re.escape(histogram) + rb"\t\d+$",
                             picard["SUMMARY"][fixture][1], re.M), f"{key(row)} on {fixture}"


def test_output_file(picard, built, tmp_path):
    """`O=` holds the bytes standard output holds; an exit 255 leaves no file and keeps an old one."""
    for case in ("mismatch_mate_start", "x_max_output_with_mates", "clean_pair"):
        out = tmp_path / f"{case}.txt"
        status, stdout, _ = example(case, "VERBOSE", f"O={out}")
        want_code, want = picard["VERBOSE"][case]
        assert (status, stdout, out.read_bytes()) == (want_code, b"", want), case
    assert picard["VERBOSE"]["ref_id_out_of_range"][0] == 255
    fresh = tmp_path / "crash.txt"
    status, stdout, _ = example("ref_id_out_of_range", "VERBOSE", f"O={fresh}")
    assert status == 255 and not fresh.exists()
    old = tmp_path / "old.txt"
    old.write_bytes(b"earlier report\n")
    status, _, _ = example("ref_id_out_of_range", "VERBOSE", f"O={old}")
    assert status == 255 and old.read_bytes() == b"earlier report\n"
    assert not [p for p in tmp_path.iterdir() if p.name not in
                {"mismatch_mate_start.txt", "x_max_output_with_mates.txt", "clean_pair.txt",
                 "old.txt"}]


# (label, case, mode, arguments): every option of the example, each as one Picard line.
OPTION_RUNS = (
    [(f"mo{n}_{case}", case, "VERBOSE", [f"MAX_OUTPUT={n}"])
     for case in ("max_output_reached", "x_max_output_with_mates") for n in (0, 1, 2, 150)]
    + [("mo1_summary", "x_max_output_with_mates", "SUMMARY", ["MAX_OUTPUT=1"]),
       ("mo1_no_eof", "no_eof_block", "VERBOSE", ["MAX_OUTPUT=1"]),
       ("mo0_truncated", "x_truncated_last_block", "VERBOSE", ["MAX_OUTPUT=0"]),
       ("ignore_one", "max_output_reached", "VERBOSE", ["IGNORE=INVALID_FLAG_PROPER_PAIR"]),
       ("ignore_two", "x_max_output_with_mates", "VERBOSE",
        ["IGNORE=INVALID_FLAG_PROPER_PAIR", "IGNORE=MATE_NOT_FOUND"]),
       ("ignore_summary", "x_max_output_with_mates", "SUMMARY", ["IGNORE=MATE_NOT_FOUND"]),
       ("ignore_w30_type", "mismatch_mate_start", "VERBOSE", ["IGNORE=MISSING_TAG_NM"]),
       ("iw_adjacent", "cigar_adjacent_insertions", "VERBOSE", ["IGNORE_WARNINGS=true"]),
       ("iw_no_eof", "no_eof_block", "VERBOSE", ["IGNORE_WARNINGS=true"]),
       ("iw_qual", "qual_missing", "SUMMARY", ["IGNORE_WARNINGS=true"]),
       ("iw_mixed", "paired_not_first_or_second", "VERBOSE", ["IGNORE_WARNINGS=true"]),
       ("smv_start", "mismatch_mate_start", "VERBOSE", ["SKIP_MATE_VALIDATION=true"]),
       ("smv_not_found", "mate_not_found", "VERBOSE", ["SKIP_MATE_VALIDATION=true"]),
       ("smv_mate_cigar", "mate_cigar_invalid_ops", "VERBOSE", ["SKIP_MATE_VALIDATION=true"]),
       ("smv_short", "mismatch_mate_cigar", "SUMMARY", ["SMV=true"]),
       ("accepted", "mismatch_mate_start", "VERBOSE",
        ["MAX_OPEN_TEMP_FILES=100", "VALIDATION_STRINGENCY=SILENT"]),
       ("short_names", "max_output_reached", "VERBOSE", ["MO=2", "M=VERBOSE"]),
       ("bad_mode", "clean_pair", "TERSE", []),
       ("bad_ignore", "clean_pair", "VERBOSE", ["IGNORE=NOPE"]),
       ("bad_max_output", "clean_pair", "VERBOSE", ["MAX_OUTPUT=many"])])


def test_options(tmp_path, built):
    """Every option on its case: exit status and standard output equal Picard's (a usage
    error is exit 1 with an empty standard output: Picard's usage text is on standard error)."""
    lines, outs = [], {}
    for label, case, mode, extra in OPTION_RUNS:
        out = tmp_path / f"{label}.txt"
        outs[label] = out
        lines.append(["ValidateSamFile", f"I={bam(case)}", f"O={out}", f"MODE={mode}", *extra])
    codes = picard_batch(lines, tmp_path)
    for (label, case, mode, extra), code in zip(OPTION_RUNS, codes):
        want = outs[label].read_bytes() if outs[label].exists() else b""
        status, out, _ = example(case, mode, *extra)
        assert (status, out) == (255 if code == -1 else code, want), (
            f"{label}: status picard {code} example {status}; {first_difference(want, out)}")


@pytest.mark.parametrize("argument,wave", [
    ("R=/nonexistent.fa", "W30"), ("IS_BISULFITE_SEQUENCED=true", "W30"),
    ("VALIDATE_INDEX=true", "W31"), ("INDEX_VALIDATION_STRINGENCY=SILENT", "W31")])
def test_refused_keys(argument, wave, built):
    """Keys that take effect in a later wave are refused, naming the wave."""
    status, out, err = example("clean_pair", "VERBOSE", argument)
    assert (status, out) == (1, b"") and wave.encode() in err, err


def test_sam_text_and_cram_are_refused(built, tmp_path):
    """The example reads a BAM; SAM text and CRAM exit 1 naming the wave."""
    sam = tmp_path / "in.sam"
    sam.write_text("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n")
    status, out, err = example("clean_pair", "VERBOSE", input=sam)
    assert (status, out) == (1, b"") and b"W30" in err, err


def test_direct_exit_255(built):
    """One direct Picard process, not the batch, ends with 255 where the example does."""
    done = subprocess.run(
        ["picard", "ValidateSamFile", f"I={bam('ref_id_out_of_range')}", "MODE=VERBOSE"],
        capture_output=True, env=picard_env())
    assert done.returncode == 255
    assert example("ref_id_out_of_range", "VERBOSE")[0] == 255
