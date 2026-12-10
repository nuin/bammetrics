"""Write tests/data/validate_sam: the broken BAMs of ValidateSamFile (wave W29).

One file per rule of the record, flag, CIGAR, mate and quality rules, each the smallest
BAM that makes Picard 3.5.0 print that rule's line and no other; then the files Picard
dies on (`crash` in the notes), the clean files, and the files whose Picard output holds
a rule of wave W30 (`wave = 30`, skipped by the W29 gate). Every file is written with
raw bytes (tests/concordance/raw_bam.py), so any field may be wrong.

Base record: header `@HD VN:1.6 SO:unsorted`, `@SQ SN:chr1 LN:1000`, `@RG ID:rg1 SM:s
PL:ILLUMINA`; `RG:Z:rg1` on every record, `NM:C:0` on a mapped one, 10 bases, quality 30,
the bin of the alignment, an end-of-file block. A case lists the types its Picard output
holds in `rules` and says what else it is in `note` (cases.tsv: case, wave, rules, note).

  tests/data/validate_sam/<case>.bam   the fixtures (126 including the 5 W30 ones)
  tests/data/validate_sam/cases.tsv    one row per fixture
  tests/data/validate_sam/expected/    Picard's report per case and mode, and codes.tsv
                                       (`--import-expected DIR`; the file URI is `<uri>`)

`--many N OUT` writes `many_unsorted.bam` and `many_coordinate.bam` (N records each) for
the memory gate: errors of several kinds, half the records paired reads whose mates
never come, so the pending-mate map grows; the coordinate file puts the mates on other
references, so the spill path runs. Names are `u<h>` (pending), `e<h>` (error, unpaired)
and `m<h>` (matched pair), <h> eight hex digits of k times 2654435761; a test models Java's HashMap over them and refuses a table
with a bin of 8.

Run from the repository root: python3 tests/data/make_validate_sam_fixtures.py [OUT]
"""
import re
import struct
import sys
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "concordance"))

from raw_bam import (  # noqa: E402
    bam,
    blocks,
    header,
    raw_record,
    record as rec,
    tag_z,
)

OUT = HERE / "validate_sam"

HD = "@HD\tVN:1.6\tSO:unsorted\n"
HD_COORD = "@HD\tVN:1.6\tSO:coordinate\n"
RG = "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\n"
REFS1 = [("chr1", 1000)]
REFS2 = [("chr1", 1000), ("chr2", 1000)]

P1 = 0x1 | 0x2 | 0x20 | 0x40  # 99
P2 = 0x1 | 0x2 | 0x10 | 0x80  # 147


def head(refs=REFS1, hd=HD, rg=RG, sq=True):
    """The BAM header bytes for these references and header lines."""
    text = hd + ("".join(f"@SQ\tSN:{n}\tLN:{l}\n" for n, l in refs) if sq else "") + rg
    return header(text, refs)


def std(records, refs=REFS1, eof=True, **header_keys):
    return bam(head(refs, **header_keys), records, eof=eof)


def pair(a=None, b=None):
    a = dict(name="p", ref=0, pos=100, flag=P1, mref=0, mpos=200, tlen=110) | (a or {})
    b = dict(name="p", ref=0, pos=200, flag=P2, mref=0, mpos=100, tlen=-110) | (b or {})
    return [rec(**a), rec(**b)]


FF = b"\xff" * 10


@dataclass(frozen=True)
class Case:
    build: object  # () -> bytes
    wave: int
    rules: str  # the types of Picard's report, comma separated, or ""
    note: str  # clean, crash, unreachable: reason, or ""


CASES: dict = {}


def add(name, build, rules="", note="", wave=29):
    assert name not in CASES, name
    CASES[name] = Case(build, wave, rules, note)


def single(name, records, rules="", note="", wave=29, **kw):
    add(name, lambda: std(records, **kw), rules, note, wave)


# --- baselines
single("clean_unpaired", [rec()], note="clean")
single("clean_unmapped", [rec(flag=4, ref=-1, pos=0, mapq=0, cigar="")], note="clean")
single("clean_pair", pair(), note="clean")

# --- isValid, unpaired flag rules
single("flag_proper_pair_unpaired", [rec(flag=0x2)], "INVALID_FLAG_PROPER_PAIR")
single("flag_mate_unmapped_unpaired", [rec(flag=0x8)], "INVALID_FLAG_MATE_UNMAPPED")
single("flag_mate_neg_strand_unpaired", [rec(flag=0x20)], "INVALID_FLAG_MATE_NEG_STRAND")
single("flag_first_of_pair_unpaired", [rec(flag=0x40)], "INVALID_FLAG_FIRST_OF_PAIR")
single("flag_second_of_pair_unpaired", [rec(flag=0x80)], "INVALID_FLAG_SECOND_OF_PAIR")
single(
    "flag_all_unpaired_bits",
    [rec(flag=0x2 | 0x8 | 0x20 | 0x40 | 0x80)],
    "INVALID_FLAG_FIRST_OF_PAIR,INVALID_FLAG_MATE_NEG_STRAND,INVALID_FLAG_MATE_UNMAPPED,"
    "INVALID_FLAG_PROPER_PAIR,INVALID_FLAG_SECOND_OF_PAIR",
)
single(
    "mate_ref_index_unpaired",
    [rec(mref=0, mpos=0)],
    "INVALID_MATE_REF_INDEX,INVALID_UNPAIRED_MATE_REFERENCE",
)
single(
    "mate_ref_index_unpaired_with_pos",
    [rec(mref=0, mpos=50)],
    "INVALID_MATE_REF_INDEX,INVALID_UNPAIRED_MATE_REFERENCE",
)
single("unaligned_mate_start_unpaired", [rec(mpos=5)], "INVALID_UNALIGNED_MATE_START")

# --- paired-only isValid rules
single(
    "mapped_mate_without_mate_ref",
    [rec(flag=0x1 | 0x40, mref=-1, mpos=0)],
    "INVALID_FLAG_MATE_UNMAPPED,MATE_NOT_FOUND",
)
single(
    "paired_not_first_or_second",
    pair({"flag": 0x1 | 0x2 | 0x20}, {"flag": 0x1 | 0x2 | 0x10}),
    "MATES_ARE_SAME_END,PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND",
)
single(
    "mate_start_nonzero_mate_ref_star",
    [rec(flag=0x1 | 0x8 | 0x40, mref=-1, mpos=5)],
    "INVALID_ALIGNMENT_START,INVALID_UNALIGNED_MATE_START,MATE_NOT_FOUND",
)
single(
    "mate_start_zero_mate_ref_set",
    [rec(flag=0x1 | 0x40, mref=0, mpos=0)],
    "INVALID_ALIGNMENT_START,MATE_NOT_FOUND",
)
single(
    "mate_start_past_mate_ref_end",
    [rec(flag=0x1 | 0x40, mref=0, mpos=1001)],
    "INVALID_ALIGNMENT_START,MATE_NOT_FOUND",
)

# --- insert size
single("insert_size_min_int", [rec(tlen=-(1 << 31))], "INVALID_INSERT_SIZE")

# --- unmapped rules
UNMAPPED = dict(ref=-1, pos=0, mapq=0, cigar="")
single(
    "unmapped_secondary",
    [rec(flag=4 | 0x100, **UNMAPPED)],
    "INVALID_FLAG_NOT_PRIM_ALIGNMENT",
)
single(
    "unmapped_supplementary",
    [rec(flag=4 | 0x800, **UNMAPPED)],
    "INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT",
)
single(
    "unmapped_mapq",
    [rec(flag=4, ref=-1, pos=0, mapq=7, cigar="")],
    "INVALID_MAPPING_QUALITY",
)
single(
    "unmapped_all_three",
    [rec(flag=4 | 0x100 | 0x800, ref=-1, pos=0, mapq=7, cigar="")],
    "INVALID_FLAG_NOT_PRIM_ALIGNMENT,INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT,INVALID_MAPPING_QUALITY",
)
single(
    "unmapped_start_without_ref",
    [rec(flag=4, ref=-1, pos=5, mapq=0, cigar="")],
    "INVALID_ALIGNMENT_START",
)
single(
    "unmapped_placed_past_end",
    [rec(flag=4, ref=0, pos=1001, mapq=0, cigar="")],
    "INVALID_ALIGNMENT_START",
)
single(
    "unmapped_with_cigar",
    [rec(flag=4, ref=-1, pos=0, mapq=0, cigar="10M")],
    note="clean: an unmapped read skips validateCigar",
)

# --- mapped rules
single("mapped_no_cigar", [rec(cigar="", seq="ACGTACGTAC")], "INVALID_CIGAR")
single("mapped_no_ref", [rec(ref=-1, pos=0)], "INVALID_FLAG_READ_UNMAPPED")
single(
    "mapped_no_ref_with_pos",
    [rec(ref=-1, pos=100)],
    "INVALID_ALIGNMENT_START,INVALID_FLAG_READ_UNMAPPED",
)
single("mapped_pos_zero", [rec(pos=0)], "INVALID_ALIGNMENT_START")
single(
    "mapped_past_end",
    [rec(pos=1001)],
    "CIGAR_MAPS_OFF_REFERENCE,INVALID_ALIGNMENT_START",
)
single("mapq_255", [rec(mapq=255)], note="clean")

# --- lengths
single("cigar_seq_length", [rec(cigar="10M", seq="ACGTACGT")], "MISMATCH_CIGAR_SEQ_LENGTH")
single("qual_missing", [rec(qual=FF)], "QUALITY_NOT_STORED")
single("qual_first_ff_only", [rec(qual=b"\xff" + bytes([30]) * 9)], "QUALITY_NOT_STORED")
single("empty_read_mapped", [rec(cigar="10M", seq="")], "QUALITY_NOT_STORED")
single(
    "empty_read_unmapped",
    [rec(flag=4, ref=-1, pos=0, mapq=0, cigar="", seq="")],
    "QUALITY_NOT_STORED",
)

# --- CIGAR rules (Cigar.isValid)
single("cigar_zero_length", [rec(cigar="0M10M")], "INVALID_CIGAR")
single("cigar_hard_clip_middle", [rec(cigar="5M2H5M")], "INVALID_CIGAR")
single("cigar_soft_clip_second", [rec(cigar="2M3S5M")], "INVALID_CIGAR")
single("cigar_soft_clip_second_last", [rec(cigar="5M1M2S2M")], "INVALID_CIGAR")
single("cigar_soft_clip_middle", [rec(cigar="2M2M2S2M2M")], "INVALID_CIGAR")
single("cigar_soft_clip_inside_hard_ok", [rec(cigar="2H3S7M")], note="clean")
single("cigar_soft_one_from_both_ends_ok", [rec(cigar="3M3S2H")], note="clean")
single("cigar_pad_end", [rec(cigar="10M1P")], "INVALID_CIGAR")
single("cigar_pad_not_between_real", [rec(cigar="1S1P9M")], "INVALID_CIGAR")
single("cigar_no_real_operator", [rec(cigar="10S")], "INVALID_CIGAR")
single("cigar_adjacent_insertions", [rec(cigar="4M1I1I4M")], "ADJACENT_INDEL_IN_CIGAR")
single("cigar_adjacent_deletions", [rec(cigar="5M1D1D5M")], "ADJACENT_INDEL_IN_CIGAR")
single("cigar_three_insertions", [rec(cigar="3M1I1I1I4M")], "ADJACENT_INDEL_IN_CIGAR")
single("cigar_insertion_then_deletion", [rec(cigar="5M1I1D4M")], note="clean")
single("cigar_maps_off_reference", [rec(pos=995)], "CIGAR_MAPS_OFF_REFERENCE")
single(
    "cigar_bad_op_code_empty_seq",
    [rec(raw_ops=[(10, 9)], seq="")],
    "INVALID_CIGAR,QUALITY_NOT_STORED",
)
single("cigar_bad_op_code_with_seq", [rec(raw_ops=[(10, 9)], seq="ACGTACGTAC")], note="crash")
single("cigar_two_errors", [rec(cigar="0M5M2H5M")], "INVALID_CIGAR")

# --- mate rules (pairs)
single("mismatch_mate_start", pair({"mpos": 201}), "MISMATCH_MATE_ALIGNMENT_START")
single("mismatch_mate_neg_strand", pair({"flag": P1 & ~0x20}), "MISMATCH_FLAG_MATE_NEG_STRAND")
single("mismatch_mate_unmapped", pair({"flag": P1 | 0x8}), "MISMATCH_FLAG_MATE_UNMAPPED")
single("mismatch_mate_cigar", pair({"tags": tag_z("MC", "5M5S")}), "MISMATCH_MATE_CIGAR_STRING")
single(
    "mate_cigar_matches",
    pair({"tags": tag_z("MC", "10M")}, {"tags": tag_z("MC", "10M")}),
    note="clean",
)
single(
    "mate_cigar_mate_unmapped",
    [
        rec(name="p", flag=0x1 | 0x8 | 0x40, mref=0, mpos=100, tags=tag_z("MC", "10M")),
        rec(name="p", flag=0x1 | 0x4 | 0x80, ref=0, pos=100, mapq=0, cigar="10M", mref=0, mpos=100),
    ],
    "MATE_CIGAR_STRING_INVALID_PRESENCE",
)
single(
    "mate_cigar_unpaired",
    [rec(tags=tag_z("MC", "10M"))],
    note="clean: validateMateFields returns first for an unpaired read, site 994 unreachable",
)
single(
    "mate_cigar_invalid_ops",
    pair({"tags": tag_z("MC", "5M2H5M")}),
    "INVALID_CIGAR,MISMATCH_MATE_CIGAR_STRING",
)
single(
    "mate_cigar_off_reference",
    pair({"mpos": 995, "tlen": 0}, {"pos": 995, "tlen": 0}),
    "CIGAR_MAPS_OFF_REFERENCE",
)
single("mate_cigar_unparsable", pair({"tags": tag_z("MC", "abc")}), note="crash")
single("mates_both_first", pair({}, {"flag": (P2 & ~0x80) | 0x40}), "MATES_ARE_SAME_END")
single("mates_both_second", pair({"flag": (P1 & ~0x40) | 0x80}), "MATES_ARE_SAME_END")
single(
    "mate_not_found",
    [rec(name="lonely", flag=P1, mref=0, mpos=200, tlen=110)],
    "MATE_NOT_FOUND",
)
single(
    "mate_not_found_order",
    [
        rec(name=n, flag=P1, mref=0, mpos=200, tlen=110)
        for n in ["zeta", "alpha", "r1", "r10", "r2", "Aa", "BB", "read:1:2"]
    ],
    "MATE_NOT_FOUND",
)
single(
    "mate_three_records",
    pair() + [rec(name="p", flag=P1, mref=0, mpos=200, tlen=110)],
    "MATE_NOT_FOUND",
)
single("mate_secondary_skipped", [rec(name="s", flag=P1 | 0x100, mref=0, mpos=200)], note="clean")
single(
    "mate_neg_and_start",
    pair({"mpos": 201, "flag": P1 & ~0x20}),
    "MISMATCH_FLAG_MATE_NEG_STRAND,MISMATCH_MATE_ALIGNMENT_START",
)
single(
    "record_numbers",
    [rec(name="a"), rec(name="b", flag=0x2), rec(name="c"), rec(name="d", flag=0x40)],
    "INVALID_FLAG_FIRST_OF_PAIR,INVALID_FLAG_PROPER_PAIR",
)

# --- reader and file
single("ref_id_out_of_range", [rec(ref=5)], note="crash")
single("ref_id_out_of_range_second", [rec(name="a", flag=0x2), rec(name="b", ref=5)], note="crash")
single("mate_ref_id_out_of_range", [rec(mref=5, mpos=10)], note="crash")
add("block_size_too_small", lambda: std([raw_record(b"\0" * 20)]), note="crash")
single(
    "quality_format_high",
    [rec(qual=bytes([70]) * 10)],
    note="clean: INVALID_QUALITY_FORMAT unreachable, the detector expects Standard",
)
single(
    "quality_not_stored_cap",
    [rec(name=f"q{i}", qual=FF) for i in range(105)],
    "QUALITY_NOT_STORED",
)
single(
    "max_output_reached",
    [rec(name=f"m{i}", flag=0x2) for i in range(105)],
    "INVALID_FLAG_PROPER_PAIR",
)

# two references and a coordinate header
add(
    "mismatch_mate_ref_index",
    lambda: std(pair({"mref": 1}), refs=REFS2),
    "MISMATCH_MATE_REF_INDEX",
)
add(
    "mismatch_mate_ref_index_coord",
    lambda: std(pair({"mref": 1}), refs=REFS2, hd=HD_COORD),
    "MISMATCH_MATE_REF_INDEX",
)
add(
    "mate_not_found_coord",
    lambda: std(
        [rec(name=n, flag=P1, mref=0, mpos=200, tlen=110) for n in ["zeta", "alpha", "r1"]],
        hd=HD_COORD,
    ),
    "MATE_NOT_FOUND",
)

# file level
add("no_eof_block", lambda: std([rec()], eof=False), "BAM_FILE_MISSING_TERMINATOR_BLOCK")
add(
    "truncated_block",
    lambda: bam(
        head(), [rec(name=f"t{i}") for i in range(2)], eof=False, breakers=[("cut", 0, 10)]
    ),
    note="crash",
)
add(
    "truncated_record",
    lambda: bam(head(), [rec()[:-5]]),
    note="crash",
)

# W30 territory, probed for the record path
add(
    "empty_dictionary_mapped",
    lambda: std([rec(ref=-1, pos=0)], refs=[], sq=False),
    "INVALID_FLAG_READ_UNMAPPED,MISSING_SEQUENCE_DICTIONARY",
    wave=30,
)
add(
    "no_hd_no_rg",
    lambda: std([rec(rg=False)], hd="", rg=""),
    "MISSING_READ_GROUP,RECORD_MISSING_READ_GROUP",
    wave=30,
)

# --- the cases of make_cases2: block breakers and raw records
H = head()
GOOD = b"".join(rec(name=f"g{i}") for i in range(3))
TWO = rec(name="t1") + rec(name="t2")
BAD20 = raw_record(b"\0" * 20)

add(
    "x_truncated_last_block",
    lambda: blocks([H, GOOD, TWO], eof=False, breakers=[("cut", 2, 12)]),
    "TRUNCATED_FILE",
)
add(
    "x_truncated_middle_block",
    lambda: blocks([H, GOOD, TWO], breakers=[("cut", 2, 12)]),
    note="crash",
)
add("x_bad_crc", lambda: blocks([H, GOOD, rec(name="c1")], breakers=[("crc", 2)]), note="crash")
single(
    "x_block_size_after_one",
    [rec(name="a", flag=0x2), BAD20],
    note="crash",
)
single(
    "x_block_size_after_three",
    [rec(name="a"), rec(name="b"), rec(name="c", flag=0x2), BAD20],
    note="crash",
)
add(
    "x_cut_record_after_one",
    lambda: blocks([H + rec(name="a") + rec(name="b")[:-5]]),
    note="crash",
)
for q in (93, 94, 100, 200):
    single(
        f"x_quality_{q}",
        [rec(qual=bytes([q]) * 10)],
        note="clean" if q == 93 else "crash",
    )
single("x_quality_mixed_low", [rec(qual=bytes(range(10)))], note="clean")
single(
    "x_mate_cigar_off_reference",
    pair({"mpos": 995, "tlen": 0, "tags": tag_z("MC", "10M")}, {"pos": 995, "tlen": 0}),
    "CIGAR_MAPS_OFF_REFERENCE",
)
single(
    "x_mate_cigar_off_reference_lone",
    [rec(name="p", flag=P1, mref=0, mpos=995, tags=tag_z("MC", "10M"))],
    "CIGAR_MAPS_OFF_REFERENCE,MATE_NOT_FOUND",
)
single(
    "x_mate_cigar_no_real_op",
    pair({"tags": tag_z("MC", "10S")}),
    "INVALID_CIGAR,MISMATCH_MATE_CIGAR_STRING",
)
single("x_mate_cigar_star", pair({"tags": tag_z("MC", "*")}), "MISMATCH_MATE_CIGAR_STRING")
single(
    "x_many_in_one_record",
    [rec(flag=0x2, cigar="5M2H5M", rg=False, qual=FF)],
    "INVALID_CIGAR,INVALID_FLAG_PROPER_PAIR,QUALITY_NOT_STORED,RECORD_MISSING_READ_GROUP",
    wave=30,
)
single(
    "x_many_in_one_unmapped",
    [rec(flag=4 | 0x2 | 0x100, ref=-1, pos=5, mapq=3, cigar="", tlen=-(1 << 31), mpos=7)],
    "INVALID_ALIGNMENT_START,INVALID_FLAG_NOT_PRIM_ALIGNMENT,INVALID_FLAG_PROPER_PAIR,"
    "INVALID_INSERT_SIZE,INVALID_MAPPING_QUALITY,INVALID_UNALIGNED_MATE_START",
)
single(
    "x_wrong_bin",
    [rec(bin_=0)],
    note="clean: the INVALID_INDEXING_BIN check is commented out in htsjdk 5.0.0",
)
single("x_empty_name", [rec(name="", flag=0x2)], "INVALID_FLAG_PROPER_PAIR")
single("x_star_name", [rec(name="*", flag=0x2)], "INVALID_FLAG_PROPER_PAIR")
single(
    "x_paired_unmapped_both_unplaced",
    [
        rec(name="u", flag=0x1 | 0x4 | 0x8 | 0x40, ref=-1, pos=0, mapq=0, cigar=""),
        rec(name="u", flag=0x1 | 0x4 | 0x8 | 0x80, ref=-1, pos=0, mapq=0, cigar=""),
    ],
    note="clean",
)
single(
    "x_mate_unmapped_pair_ok",
    [
        rec(name="p", flag=0x1 | 0x8 | 0x40, mref=0, mpos=100),
        rec(name="p", flag=0x1 | 0x4 | 0x80, ref=0, pos=100, mapq=0, cigar="", mref=0, mpos=100),
    ],
    note="clean",
)
single("x_insert_size_max_int", [rec(tlen=(1 << 31) - 1)], note="clean")
single(
    "x_max_output_with_mates",
    [rec(name=f"m{i}", flag=P1, mref=0, mpos=200) for i in range(99)] + [rec(name="z", flag=0x2)],
    "INVALID_FLAG_PROPER_PAIR,MATE_NOT_FOUND",
)

# --- the cases of make_cases3
single(
    "y_qns_after_100_clean",
    [rec(name=f"c{i}") for i in range(100)] + [rec(name="m", qual=FF)],
    note="clean: QUALITY_NOT_STORED counts records 1 to 100",
)
single(
    "y_qns_after_99_clean",
    [rec(name=f"c{i}") for i in range(99)] + [rec(name="m", qual=FF)],
    "QUALITY_NOT_STORED",
)
single("y_qual_0x80", [rec(qual=bytes([30, 0x80] + [30] * 8))], note="crash")
single("y_qual_ff_second", [rec(qual=bytes([30, 0xFF] + [30] * 8))], note="crash")
single(
    "y_unmapped_bad_cigar_seq_len",
    [rec(flag=4, ref=-1, pos=0, mapq=0, cigar="5M2H5M", seq="ACGTACGT")],
    "MISMATCH_CIGAR_SEQ_LENGTH",
)
single("y_negative_pos", [rec(pos=-5)], note="clean")
single(
    "y_negative_pos_unmapped",
    [rec(flag=4, ref=-1, pos=-5, mapq=0, cigar="")],
    "INVALID_ALIGNMENT_START",
)
single("y_no_nm", [rec(nm=False)], "MISSING_TAG_NM", wave=30)
single("y_no_nm_bad_cigar", [rec(nm=False, cigar="5M2H5M")], "INVALID_CIGAR", wave=30)
single("y_negative_mate_pos", [rec(flag=P1, mref=0, mpos=-5)], "MATE_NOT_FOUND")

# --- the eight cases of wave W29 that the probes did not run
single(
    "crash_flag_then_bad_op",
    [rec(flag=0x2, raw_ops=[(10, 9)])],
    note="crash: a throw inside isValid loses the record's isValid errors",
)
single(
    "crash_quality_94_second",
    [rec(name="a", flag=0x2), rec(name="b", qual=bytes([94]) * 10)],
    "INVALID_FLAG_PROPER_PAIR",
    note="crash: the detector throws on record 2",
)
single(
    "crash_cspi_put_twice",
    [
        rec(name="p", ref=0, pos=100, flag=0x1 | 0x40, mref=0, mpos=200),
        rec(name="p", ref=1, pos=100, flag=0x1 | 0x40, mref=0, mpos=200),
    ],
    note="crash: CoordinateSortedPairInfoMap",
    refs=REFS2,
    hd=HD_COORD,
)
single(
    "crash_tag_type",
    [rec(name="a"), rec(name="b"), rec(name="c", tags=b"XYq\x00")],
    note="crash: an unknown tag type decodes inside SAMRecord.isValid (getAttribute RG)",
)
add(
    "flag_bad_then_short",
    lambda: std([rec(name="a", flag=0x2), rec(name="b", block_size_delta=40)]),
    note="crash: record 2 fails to decode before record 1 is validated",
)
single(
    "mate_not_found_unmatched3",
    [rec(name=n, flag=P1, mref=0, mpos=200, tlen=110) for n in ["zeta", "alpha", "m"]],
    "MATE_NOT_FOUND",
)
single(
    "name_length_zero_tag_after",
    [rec(name=None, flag=4, ref=-1, pos=0, mapq=0, cigar="", seq="")],
    note="crash: l_read_name 0 (R23), only tag bytes after the fixed fields; Range [0, 0 + -1) out of bounds",
)
single(
    "name_length_zero_cigar_after",
    [rec(name=None)],
    note="crash: l_read_name 0 (R23), the CIGAR right after the fixed fields; Range [0, 0 + -1) out of bounds",
)


def tsv():
    lines = ["case\twave\trules\tnote"]
    for name, case in CASES.items():
        lines.append(f"{name}\t{case.wave}\t{case.rules}\t{case.note}")
    return "\n".join(lines) + "\n"


def write_all(out):
    """Write every fixture and cases.tsv into `out`."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name, case in CASES.items():
        (out / f"{name}.bam").write_bytes(case.build())
    (out / "cases.tsv").write_text(tsv())


def import_expected(probe_out, out):
    """Copy Picard's reports from `probe_out` (NAME.MODE.txt and codes.txt) to `out/expected`.

    Only the cases of CASES; the file URI of the two termination types becomes `<uri>`.
    """
    probe_out, expected = Path(probe_out), Path(out) / "expected"
    expected.mkdir(parents=True, exist_ok=True)
    codes = dict(
        line.split("\t") for line in (probe_out / "codes.txt").read_text().splitlines() if line
    )
    rows = []
    for name in CASES:
        for mode in ("VERBOSE", "SUMMARY"):
            source = probe_out / f"{name}.{mode}.txt"
            if not source.exists():
                continue
            text = source.read_bytes()
            text = re.sub(rb"file://[^,\n]*\.bam", b"<uri>", text)
            (expected / f"{name}.{mode}.txt").write_bytes(text)
            rows.append(f"{name}.{mode}\t{codes[f'{name}.{mode}']}")
    (expected / "codes.tsv").write_text("\n".join(rows) + "\n")


# --- the memory-gate files

def scramble(k):
    """k as eight hex digits of a multiplicative hash: names whose hash codes do not run in a line."""
    return f"{(k * 2654435761) & 0xFFFFFFFF:08x}"


# The length of the one reference of the many files, and of each of the three of the
# coordinate file.
MANY_LENGTH = 1_000_000
ERROR_KINDS = 5


def error_record(k, ref, pos):
    """One unpaired record with one error, kind k % 5, named e<k>, as (sort reference, record)."""
    kind = k % ERROR_KINDS
    name = f"e{scramble(k)}"
    if kind == 0:
        return ref, rec(name=name, ref=ref, pos=pos, flag=0x2)
    if kind == 1:
        return ref, rec(name=name, ref=ref, pos=pos, cigar="4M1I1I4M")
    if kind == 2:
        return ref, rec(name=name, ref=ref, pos=MANY_LENGTH - 5)
    if kind == 3:
        return 3, rec(name=name, flag=4, ref=-1, pos=0, mapq=7, cigar="")
    return ref, rec(name=name, ref=ref, pos=pos, flag=0x40)


def many_unsorted(n):
    """`n` records, SO:unsorted: a block of 20 is 10 pending mates, 8 errors, 1 matched pair."""
    records = []
    k = 0
    while len(records) < n:
        for j in range(20):
            if len(records) >= n:
                break
            k += 1
            if j < 10:
                records.append(
                    rec(name=f"u{scramble(k)}", flag=0x1 | 0x40, pos=100 + k % 5000, mref=0, mpos=200, tlen=110)
                )
            elif j == 18 and len(records) + 2 <= n:
                records.append(rec(name=f"m{scramble(k)}", flag=P1, pos=100, mref=0, mpos=200, tlen=110))
                records.append(rec(name=f"m{scramble(k)}", flag=P2, pos=200, mref=0, mpos=100, tlen=-110))
            elif j < 19:
                records.append(error_record(k, 0, 100 + k % 1000)[1])
    return bam(head([("chr1", MANY_LENGTH)]), records[:n])


def many_coordinate(n):
    """`n` records, SO:coordinate over three references of one million bases.

    Half the records are first reads of pairs whose mates never come, their mate on
    another reference; one in 20 starts a matched pair across two references; the rest
    are errors. Sorted by reference and position, unplaced reads last.
    """
    refs = [("chr1", MANY_LENGTH), ("chr2", MANY_LENGTH), ("chr3", MANY_LENGTH)]
    keyed = []
    k = 0
    while len(keyed) < n:
        for j in range(20):
            if len(keyed) >= n:
                break
            k += 1
            ref = k % 3
            pos = 100 + (k * 7) % 900_000
            if j < 10:
                keyed.append(
                    (
                        ref,
                        pos,
                        rec(name=f"u{scramble(k)}", ref=ref, pos=pos, flag=0x1 | 0x40, mref=(ref + 1) % 3, mpos=200),
                    )
                )
            elif j == 18 and len(keyed) + 2 <= n:
                a = k % 2
                first = rec(name=f"m{scramble(k)}", ref=a, pos=pos, flag=0x1 | 0x40, mref=a + 1, mpos=pos)
                second = rec(name=f"m{scramble(k)}", ref=a + 1, pos=pos, flag=0x1 | 0x80, mref=a, mpos=pos)
                keyed.append((a, pos, first))
                keyed.append((a + 1, pos, second))
            elif j < 19:
                key, record = error_record(k, ref, pos)
                keyed.append((key, pos, record))
    keyed.sort(key=lambda item: (item[0], item[1]))
    return bam(head(refs, hd=HD_COORD), [item[2] for item in keyed[:n]])


def write_many(out, n):
    """Write many_unsorted.bam and many_coordinate.bam of `n` records into `out`."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    unsorted_path, coordinate_path = out / "many_unsorted.bam", out / "many_coordinate.bam"
    unsorted_path.write_bytes(many_unsorted(n))
    coordinate_path.write_bytes(many_coordinate(n))
    return unsorted_path, coordinate_path


def main(argv):
    if argv[:1] == ["--many"]:
        write_many(argv[2], int(argv[1]))
    elif argv[:1] == ["--import-expected"]:
        import_expected(argv[1], argv[2] if len(argv) > 2 else OUT)
    else:
        write_all(argv[0] if argv else OUT)


if __name__ == "__main__":
    main(sys.argv[1:])
