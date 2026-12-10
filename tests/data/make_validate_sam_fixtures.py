"""Write tests/data/validate_sam: the broken BAMs and SAM texts of ValidateSamFile (waves W29 to W31).

Wave W29: one file per rule of the record, flag, CIGAR, mate and quality rules, each the
smallest BAM that makes Picard 3.5.0 print that rule's line and no other; then the files
Picard dies on (`crash` in the notes), the clean files, and the files whose Picard output
holds a rule of wave W30 (`wave = 30`). Wave W30: the header, read-group, program-record,
sort-order and tag cases, SAM text, and the runs under a reference (`x@ref`: the file `x`
under `R=ref.fa`). Every file is written with raw bytes (tests/concordance/raw_bam.py), so
any field may be wrong.

Base record: header `@HD VN:1.6 SO:unsorted`, `@SQ SN:chr1 LN:1000`, `@RG ID:rg1 SM:s
PL:ILLUMINA`; `RG:Z:rg1` on every record, `NM:C:0` on a mapped one, 10 bases, quality 30,
the bin of the alignment, an end-of-file block. A case lists the types its Picard output
holds in `rules` and says what else it is in `note` (cases.tsv: case, wave, input, args,
rules, note; `input` is the file, `args` the further Picard arguments).

  tests/data/validate_sam/<file>       the fixtures: 215 BAMs, 30 SAM texts, 3 gzip SAM texts
  tests/data/validate_sam/ref*.fa      four references with `.fai` and `.dict` (not ref_nodict)
  tests/data/validate_sam/cases.tsv    370 rows (124 at wave 29, 146 at wave 30, 100 at wave 31)
  tests/data/validate_sam/w31/         the wave 31 inputs, one directory per case (not written
                                       by this module: make_validate_sam_w31.py, w31/SHA256SUMS)
  tests/data/validate_sam/departures.tsv  runs where bammetrics differs from Picard on purpose
  tests/data/validate_sam/expected/    Picard's report per case and mode, and codes.tsv
                                       (`--import-expected OUT DIR...`: the file path is
                                       `<path>`, the file URI `<uri>`, an array hash `[I@<hash>`)

`--many N OUT` writes `many_unsorted.bam`, `many_unsorted.sam` (the same records) and
`many_coordinate.bam` with its `many_coordinate.bam.bai` (N records each) for the memory gate: errors of several kinds, half
the records paired reads whose mates never come, so the pending-mate map grows; the
coordinate file puts the mates on other references, so the spill path runs. Names are
`u<h>` (pending), `e<h>` (error, unpaired) and `m<h>` (matched pair), <h> eight hex digits
of k times 2654435761; a test models Java's HashMap over them and refuses a table with a
bin of 8.

Run from the repository root: python3 tests/data/make_validate_sam_fixtures.py [OUT]
"""
import gzip
import random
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
    chunks_of,
    raw_record,
    record as rec,
    tag_c,
    tag_i,
    tag_z,
)
from raw_bam import blocks as bgzf_blocks  # noqa: E402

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
    """One row of cases.tsv: a Picard run of `input` under `args`."""

    wave: int
    rules: str  # the types of Picard's report, comma separated, or ""
    note: str  # clean, crash, unreachable: reason, or ""
    input: str  # the file of the corpus the run reads
    args: tuple = ()  # further Picard arguments; a file name is a file of the corpus


CASES: dict = {}
FILES: dict = {}  # file name -> () -> bytes


def file(name, build):
    """Register the corpus file `name`, written by `build()`."""
    assert name not in FILES, name
    FILES[name] = build


def row(name, wave, rules, note, input, args=()):
    assert name not in CASES, name
    assert input in FILES, f"{name}: no file {input}"
    CASES[name] = Case(wave, rules, note, input, tuple(args))


def add(name, build, rules="", note="", wave=29, input=None, args=()):
    """A case with its own BAM `name.bam`, or (`build` None) a run of another file."""
    if build is not None:
        file(f"{name}.bam", build)
    row(name, wave, rules, note, input or f"{name}.bam", args)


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

META30 = {
    'h_clean': ('', 'clean'),
    'h_clean@ref': ('', 'clean'),
    'h_clean@ref_long': ('MISMATCH_FILE_SEQ_DICT', ''),
    'h_colon_in_value': ('', 'clean'),
    'h_dt_bad': ('INVALID_DATE_STRING', ''),
    'h_dt_good': ('', 'clean'),
    'h_dup_pg': ('', 'crash'),
    'h_dup_pg_two_rgs': ('DUPLICATE_READ_GROUP_ID,INVALID_PLATFORM_VALUE,MISSING_PLATFORM_VALUE', ''),
    'h_dup_rg': ('DUPLICATE_READ_GROUP_ID', ''),
    'h_dup_rg_three': ('DUPLICATE_READ_GROUP_ID', ''),
    'h_go_bad': ('HEADER_TAG_NON_CONFORMING_VALUE', ''),
    'h_hd_missing_vn': ('HEADER_RECORD_MISSING_REQUIRED_TAG', ''),
    'h_hd_vn_bad': ('INVALID_VERSION_NUMBER', ''),
    'h_hd_vn_empty': ('HEADER_RECORD_MISSING_REQUIRED_TAG,POORLY_FORMATTED_HEADER_TAG', ''),
    'h_invalid_key': ('HEADER_TAG_INVALID_KEY', ''),
    'h_line_three_errors': ('HEADER_TAG_INVALID_KEY,HEADER_TAG_MULTIPLY_DEFINED,POORLY_FORMATTED_HEADER_TAG', ''),
    'h_long_ref': ('REF_SEQ_TOO_LONG_FOR_BAI', ''),
    'h_long_ref_edge': ('', 'clean'),
    'h_long_ref_two': ('REF_SEQ_TOO_LONG_FOR_BAI', ''),
    'h_many': ('DUPLICATE_READ_GROUP_ID,HEADER_RECORD_MISSING_REQUIRED_TAG,HEADER_TAG_NON_CONFORMING_VALUE,INVALID_DATE_STRING,INVALID_PLATFORM_VALUE,INVALID_PREDICTED_MEDIAN_INSERT_SIZE,INVALID_VERSION_NUMBER,MISSING_PLATFORM_VALUE,REF_SEQ_TOO_LONG_FOR_BAI,UNRECOGNIZED_HEADER_TYPE', ''),
    'h_many@mo2': ('HEADER_TAG_NON_CONFORMING_VALUE,UNRECOGNIZED_HEADER_TYPE', ''),
    'h_multiply_defined': ('HEADER_TAG_MULTIPLY_DEFINED', ''),
    'h_no_eof_and_header': ('BAM_FILE_MISSING_TERMINATOR_BLOCK,HEADER_TAG_NON_CONFORMING_VALUE', ''),
    'h_no_hd': ('', 'clean'),
    'h_no_rg': ('MISSING_READ_GROUP', ''),
    'h_one_char_key': ('HEADER_TAG_INVALID_KEY', ''),
    'h_pg_missing_id': ('HEADER_RECORD_MISSING_REQUIRED_TAG', ''),
    'h_pi_bad': ('INVALID_PREDICTED_MEDIAN_INSERT_SIZE', ''),
    'h_poorly_formatted': ('POORLY_FORMATTED_HEADER_TAG', ''),
    'h_rg_missing_id': ('HEADER_RECORD_MISSING_REQUIRED_TAG,MISSING_READ_GROUP', ''),
    'h_rg_missing_sm': ('HEADER_RECORD_MISSING_REQUIRED_TAG', ''),
    'h_rg_no_pl': ('MISSING_PLATFORM_VALUE', ''),
    'h_rg_pl_bad': ('INVALID_PLATFORM_VALUE', ''),
    'h_rg_pl_empty': ('MISSING_PLATFORM_VALUE,POORLY_FORMATTED_HEADER_TAG', ''),
    'h_rg_pl_lower': ('', 'clean'),
    'h_same_value_twice': ('', 'clean'),
    'h_so_bad': ('', 'clean'),
    'h_sq_ln_negative': ('', 'clean'),
    'h_sq_ln_text': ('', 'crash'),
    'h_sq_missing_ln': ('HEADER_RECORD_MISSING_REQUIRED_TAG', ''),
    'h_sq_missing_sn': ('HEADER_RECORD_MISSING_REQUIRED_TAG', ''),
    'h_text_binary_name_differs': ('', 'crash'),
    'h_text_dict_empty_binary_one': ('', 'clean'),
    'h_then_record': ('HEADER_TAG_NON_CONFORMING_VALUE,INVALID_FLAG_PROPER_PAIR', ''),
    'h_trailing_tab': ('', 'clean'),
    'h_unrecognized_lower': ('UNRECOGNIZED_HEADER_TYPE', ''),
    'h_unrecognized_type': ('UNRECOGNIZED_HEADER_TYPE', ''),
    'r_all_steps': ('CG_TAG_FOUND_IN_ATTRIBUTES,MISSING_TAG_NM,READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP,RECORD_OUT_OF_ORDER,TAG_VALUE_TOO_LARGE', ''),
    'r_all_steps@ref': ('CG_TAG_FOUND_IN_ATTRIBUTES,INVALID_TAG_NM,MISSING_TAG_NM,READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP,RECORD_OUT_OF_ORDER,TAG_VALUE_TOO_LARGE', ''),
    'r_cg_b': ('CG_TAG_FOUND_IN_ATTRIBUTES', ''),
    'r_cg_z': ('CG_TAG_FOUND_IN_ATTRIBUTES', ''),
    'r_dup_rg_tag': ('READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP', ''),
    'r_dup_tag': ('', 'clean'),
    'r_dup_tag_three': ('', 'clean'),
    'r_e2_equal': ('', 'clean'),
    'r_e2_len': ('', 'clean'),
    'r_e2_lower': ('', 'clean'),
    'r_e2_no_call': ('', 'clean'),
    'r_e2_short_equal': ('', 'clean'),
    'r_nm_bisulfite': ('', 'clean'),
    'r_nm_bisulfite@ref': ('INVALID_TAG_NM', ''),
    'r_nm_bisulfite@ref_bis': ('', 'clean'),
    'r_nm_bisulfite_rev': ('', 'clean'),
    'r_nm_bisulfite_rev@ref': ('INVALID_TAG_NM', ''),
    'r_nm_bisulfite_rev@ref_bis': ('', 'clean'),
    'r_nm_float': ('', 'clean'),
    'r_nm_float@ref': ('INVALID_TAG_NM', ''),
    'r_nm_mismatch_base': ('', 'clean'),
    'r_nm_mismatch_base@ref': ('INVALID_TAG_NM', ''),
    'r_nm_mismatch_base@ref_bis': ('INVALID_TAG_NM', ''),
    'r_nm_too_large': ('', 'crash'),
    'r_nm_type_z': ('', 'crash'),
    'r_nm_type_z@ref': ('', 'crash'),
    'r_nm_type_z_out_of_order': ('RECORD_OUT_OF_ORDER', 'crash'),
    'r_nm_type_z_out_of_order@ref': ('INVALID_TAG_NM,MISMATCH_FILE_SEQ_DICT,RECORD_OUT_OF_ORDER', 'crash'),
    'r_nm_unmapped_none': ('', 'clean'),
    'r_nm_walker_back': ('', 'clean'),
    'r_nm_walker_back@ref': ('INVALID_TAG_NM', 'crash'),
    'r_nm_walker_back_coord': ('RECORD_OUT_OF_ORDER', ''),
    'r_nm_walker_back_coord@ref': ('INVALID_TAG_NM,RECORD_OUT_OF_ORDER', ''),
    'r_nm_with_indel': ('', 'clean'),
    'r_nm_with_indel@ref': ('INVALID_TAG_NM', ''),
    'r_nm_wrong': ('', 'clean'),
    'r_nm_wrong@ref': ('INVALID_TAG_NM', ''),
    'r_nm_wrong@ref_long': ('INVALID_TAG_NM,MISMATCH_FILE_SEQ_DICT', ''),
    'r_nm_wrong@ref_nodict': ('INVALID_TAG_NM', ''),
    'r_order_coord': ('RECORD_OUT_OF_ORDER', ''),
    'r_order_coord_three': ('RECORD_OUT_OF_ORDER', ''),
    'r_order_coord_unmapped_first': ('RECORD_OUT_OF_ORDER', ''),
    'r_order_duplicate': ('RECORD_OUT_OF_ORDER', ''),
    'r_order_qname': ('RECORD_OUT_OF_ORDER', ''),
    'r_order_qname_natural': ('', 'clean'),
    'r_order_so_bogus': ('', 'clean'),
    'r_order_unknown': ('', 'clean'),
    'r_rg_int': ('', 'crash'),
    'r_rg_missing': ('RECORD_MISSING_READ_GROUP', ''),
    'r_rg_missing_unmapped': ('RECORD_MISSING_READ_GROUP', ''),
    'r_rg_no_header_rgs': ('MISSING_READ_GROUP,READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP', ''),
    'r_rg_not_found': ('READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP', ''),
    'r_tag_max_int': ('', 'clean'),
    'r_tag_too_large': ('TAG_VALUE_TOO_LARGE', ''),
    'r_u2_len': ('', 'clean'),
    's_bad_flag': ('', 'clean'),
    's_bad_pos': ('', 'crash'),
    's_bad_tag': ('', 'clean'),
    's_cg_b': ('CG_TAG_FOUND_IN_ATTRIBUTES', ''),
    's_cg_z': ('CG_TAG_FOUND_IN_ATTRIBUTES', ''),
    's_clean': ('', 'clean'),
    's_clean@ref': ('', 'clean'),
    's_crlf': ('', 'clean'),
    's_dup_pg': ('', 'crash'),
    's_dup_tag': ('', 'clean'),
    's_e2_u2': ('', 'clean'),
    's_empty_dict_mapped': ('MISSING_SEQUENCE_DICTIONARY', ''),
    's_header_after_co_errors': ('INVALID_PLATFORM_VALUE,INVALID_PREDICTED_MEDIAN_INSERT_SIZE', ''),
    's_header_errors': ('HEADER_TAG_NON_CONFORMING_VALUE,INVALID_PREDICTED_MEDIAN_INSERT_SIZE', ''),
    's_header_line_numbers': ('UNRECOGNIZED_HEADER_TYPE', ''),
    's_header_only': ('', 'clean'),
    's_mapq_300': ('INVALID_MAPPING_QUALITY', ''),
    's_nm_float': ('', 'clean'),
    's_nm_float@ref': ('INVALID_TAG_NM', ''),
    's_no_nm': ('MISSING_TAG_NM', ''),
    's_no_nm@ref': ('MISSING_TAG_NM', ''),
    's_not_enough_fields_first': ('', 'crash'),
    's_not_enough_fields_third': ('INVALID_REFERENCE_INDEX', 'crash'),
    's_order_coord': ('RECORD_OUT_OF_ORDER', ''),
    's_order_coord2': ('INVALID_REFERENCE_INDEX', ''),
    's_order_qname': ('RECORD_OUT_OF_ORDER', ''),
    's_qual_short': ('MISMATCH_READ_LENGTH_AND_QUALS_LENGTH,MISMATCH_SEQ_QUAL_LENGTH', ''),
    's_rg_not_found': ('READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP', ''),
    's_tag_too_large': ('TAG_VALUE_TOO_LARGE', ''),
    's_tag_too_small': ('', 'clean'),
    's_unknown_mate_rname': ('INVALID_REFERENCE_INDEX,MATE_NOT_FOUND,PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND', ''),
    's_unknown_rname': ('INVALID_REFERENCE_INDEX', ''),
    's_unknown_rname_second': ('INVALID_REFERENCE_INDEX', ''),
}

# --- wave W30: the header, read-group, sort-order, tag and SAM text cases (R26)
#
# The run names are the probe names of the plan (`probes/`); `x@v` is the file `x` under
# the arguments of variant `v` (`VARIANTS`; the three walker runs read `ref2.fa`, which has
# two contigs). `META30` holds the types and the outcome of each run as Picard 3.5.0
# printed them (rules, note), measured when the reports were imported.
HD_SO = "@HD\tVN:1.6\tSO:{}\n"
SQ1 = "@SQ\tSN:chr1\tLN:1000\n"
SQ2 = "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n"
VARIANTS = {
    "ref": ("R=ref.fa",),
    "ref_bis": ("R=ref.fa", "IS_BISULFITE_SEQUENCED=true"),
    "ref_long": ("R=ref_long.fa",),
    "ref_nodict": ("R=ref_nodict.fa",),
    "mo2": ("MAX_OUTPUT=2",),
}
SH = HD + SQ1 + RG
LINE = "r1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:rg1\tNM:i:0\n"


def meta(name):
    return META30[name]


def bam30(name, text, records=(), refs=REFS1, eof=True, rules=None, note=None):
    """A W30 BAM `name.bam` with header `text` and no or the given records."""
    file(f"{name}.bam", lambda: bam(header(text, refs), list(records), eof=eof))
    r, n = (rules, note) if rules is not None else meta(name)
    row(name, 30, r, n, f"{name}.bam")


def sam30(name, text, rules=None, note=None, ext="sam", data=None):
    """A W30 SAM text case `name.<ext>`; `data` replaces the text's bytes (gzip, BGZF)."""
    file(f"{name}.{ext}", lambda: data if data is not None else text.encode())
    r, n = (rules, note) if rules is not None else meta(name)
    row(name, 30, r, n, f"{name}.{ext}")


def variant(name, base, ext="bam", args=None, rules=None, note=None):
    """Run `base.<ext>` under the arguments of the variant after `@` in `name`."""
    r, n = (rules, note) if rules is not None else meta(name)
    row(name, 30, r, n, f"{base}.{ext}", args or VARIANTS[name.split("@")[1]])


def unmapped(**kw):
    return rec(**(dict(ref=-1, pos=0, mapq=0, flag=4, cigar="") | kw))


def hd(order):
    return HD_SO.format(order)


# header, BAM, no record
bam30("h_clean", HD + SQ1 + RG)
bam30("h_unrecognized_type", HD + SQ1 + RG + "@XY\tAB:cd\n")
bam30("h_unrecognized_lower", "@hd\tVN:1.6\n" + SQ1 + RG)
bam30("h_poorly_formatted", HD + "@SQ\tSN:chr1\tLN:1000\tXY\n" + RG)
bam30("h_trailing_tab", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\t\n")
bam30("h_multiply_defined", HD + SQ1 + "@RG\tID:rg1\tSM:s\tSM:t\tPL:ILLUMINA\n")
bam30("h_same_value_twice", HD + SQ1 + "@RG\tID:rg1\tSM:s\tSM:s\tPL:ILLUMINA\n")
bam30("h_invalid_key", HD + "@SQ\tSN:chr1\tLN:1000\tXYZ:1\n" + RG)
bam30("h_one_char_key", HD + "@SQ\tSN:chr1\tLN:1000\tX:1\n" + RG)
bam30("h_colon_in_value", HD + "@SQ\tSN:chr1\tLN:1000\tUR:file:/x\n" + RG)
bam30("h_sq_missing_ln", HD + "@SQ\tSN:chr1\n" + RG)
bam30("h_sq_missing_sn", HD + "@SQ\tLN:1000\n" + RG)
bam30("h_rg_missing_id", HD + SQ1 + "@RG\tSM:s\tPL:ILLUMINA\n")
bam30("h_rg_missing_sm", HD + SQ1 + "@RG\tID:rg1\tPL:ILLUMINA\n")
bam30("h_pg_missing_id", HD + SQ1 + RG + "@PG\tPN:x\n")
bam30("h_hd_missing_vn", "@HD\tSO:unsorted\n" + SQ1 + RG)
bam30("h_hd_vn_bad", "@HD\tVN:2.0\tSO:unsorted\n" + SQ1 + RG)
bam30("h_hd_vn_empty", "@HD\tVN:\tSO:unsorted\n" + SQ1 + RG)
bam30("h_no_hd", SQ1 + RG)
bam30("h_so_bad", "@HD\tVN:1.6\tSO:bogus\n" + SQ1 + RG)
bam30("h_go_bad", "@HD\tVN:1.6\tGO:bogus\n" + SQ1 + RG)
bam30("h_pi_bad", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tPI:abc\n")
bam30("h_dt_bad", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tDT:notadate\n")
bam30("h_dt_good", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tDT:2020-01-01\n")
bam30("h_long_ref", HD + "@SQ\tSN:chr1\tLN:536870913\n" + RG, refs=[("chr1", 536870913)])
bam30("h_long_ref_edge", HD + "@SQ\tSN:chr1\tLN:536870912\n" + RG, refs=[("chr1", 536870912)])
bam30(
    "h_long_ref_two",
    HD + "@SQ\tSN:chr1\tLN:536870913\tAS:b37\n@SQ\tSN:chr2\tLN:10\n@SQ\tSN:chr3\tLN:600000000\tAN:x,y\n" + RG,
    refs=[("chr1", 536870913), ("chr2", 10), ("chr3", 600000000)],
)
bam30("h_no_rg", HD + SQ1)
bam30("h_dup_rg", HD + SQ1 + RG + RG)
bam30("h_dup_rg_three", HD + SQ1 + RG + RG + RG)
bam30("h_rg_no_pl", HD + SQ1 + "@RG\tID:rg1\tSM:s\n")
bam30("h_rg_pl_empty", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:\n")
bam30("h_rg_pl_bad", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:FOO\n")
bam30("h_rg_pl_lower", HD + SQ1 + "@RG\tID:rg1\tSM:s\tPL:illumina\n")
bam30("h_dup_pg", HD + SQ1 + RG + "@PG\tID:p\tPN:a\n@PG\tID:p\tPN:b\n")
bam30("h_dup_pg_two_rgs", HD + SQ1 + "@RG\tID:b\tSM:s\n@RG\tID:a\tSM:s\tPL:FOO\n@RG\tID:b\tSM:s\tPL:x\n")
bam30(
    "h_many",
    "@HD\tVN:2.0\tGO:bogus\n@SQ\tSN:chr1\tLN:536870913\n@XY\tAB:cd\n"
    "@RG\tID:rg1\tSM:s\tPI:abc\tDT:notadate\n@RG\tID:rg1\tSM:s\tPL:FOO\n@PG\tPN:x\n@CO\tfree text\n",
    refs=[("chr1", 536870913)],
)
bam30("h_then_record", "@HD\tVN:1.6\tGO:bogus\n" + SQ1 + RG, [rec(flag=0x2)])
bam30("h_text_dict_empty_binary_one", HD + RG, [rec()])
bam30("h_line_three_errors", HD + "@SQ\tSN:chr1\tLN:1000\tXY\tXYZ:1\tSN:chr2\n" + RG)
bam30("h_sq_ln_text", HD + "@SQ\tSN:chr1\tLN:abc\n" + RG)
bam30("h_sq_ln_negative", HD + "@SQ\tSN:chr1\tLN:-5\n" + RG, refs=[("chr1", -5)])
bam30("h_text_binary_name_differs", HD + SQ1 + RG, refs=[("chrZ", 1000)])
bam30("h_no_eof_and_header", "@HD\tVN:1.6\tGO:bogus\n" + SQ1 + RG, eof=False)
# the new case of R17: alternate names in a file order a HashSet would change, one repeated;
# htsjdk keeps a LinkedHashSet, so Picard prints zz, a, mm
bam30(
    "h_long_ref_alt_order",
    HD + "@SQ\tSN:chr1\tLN:536870913\tAN:zz,a,mm,a\n" + RG,
    refs=[("chr1", 536870913)],
    rules="REF_SEQ_TOO_LONG_FOR_BAI",
    note="alternate names in file order, a repeated name once (LinkedHashSet)",
)
# records, BAM
bam30("r_rg_not_found", HD + SQ1 + RG, [rec(rg=False, tags=tag_z("RG", "rgX"))])
bam30("r_rg_missing", HD + SQ1 + RG, [rec(rg=False)])
bam30("r_rg_missing_unmapped", HD + SQ1 + RG, [unmapped(rg=False)])
bam30("r_rg_int", HD + SQ1 + RG, [rec(rg=False, tags=tag_c("RG", 1))])
bam30("r_order_coord", hd("coordinate") + SQ1 + RG, [rec(name="a", pos=200), rec(name="b", pos=100)])
bam30("r_order_coord_unmapped_first", hd("coordinate") + SQ1 + RG, [unmapped(name="u"), rec(name="b", pos=100)])
bam30(
    "r_order_coord_three",
    hd("coordinate") + SQ1 + RG,
    [rec(name="a", pos=300), rec(name="b", pos=100), rec(name="c", pos=200)],
)
bam30("r_order_qname", hd("queryname") + SQ1 + RG, [rec(name="b"), rec(name="a")])
bam30("r_order_qname_natural", hd("queryname") + SQ1 + RG, [rec(name="r10"), rec(name="r9")])
bam30("r_order_unknown", hd("unknown") + SQ1 + RG, [rec(name="a", pos=200), rec(name="b", pos=100)])
bam30("r_order_so_bogus", hd("bogus") + SQ1 + RG, [rec(name="a", pos=200), rec(name="b", pos=100)])
bam30("r_order_duplicate", hd("duplicate") + SQ1 + RG, [rec(name="a", pos=200), rec(name="b", pos=100)])
# the new case of R19: two unmapped first reads with a mapped mate and no MC tie in the file
# order. Picard 3.5.0 prints MATE_NOT_FOUND twice and exits 3: fileOrderCompare scores nothing,
# so no key is scored and nothing crashes
bam30(
    "r_order_duplicate_unscored",
    hd("duplicate") + SQ1 + RG,
    [
        unmapped(name="a", ref=0, pos=100, flag=0x1 | 0x40 | 0x4, mref=0, mpos=100, seq="ACGTACGTAC"),
        unmapped(name="b", ref=0, pos=100, flag=0x1 | 0x40 | 0x4, mref=0, mpos=100, seq="ACGTACGTAC"),
    ],
    rules="MATE_NOT_FOUND",
    note="fileOrderCompare scores nothing: no crash",
)
bam30("r_nm_wrong", HD + SQ1 + RG, [rec(nm=False, tags=tag_c("NM", 1))])
bam30("r_nm_mismatch_base", HD + SQ1 + RG, [rec(seq="ACGTACGTAA")])
bam30("r_nm_bisulfite", HD + SQ1 + RG, [rec(seq="ACGTACGTAT")])
bam30("r_nm_bisulfite_rev", HD + SQ1 + RG, [rec(seq="ACGTACATAC", flag=16)])
bam30("r_nm_type_z", HD + SQ1 + RG, [rec(nm=False, tags=tag_z("NM", "0"))])
bam30("r_nm_unmapped_none", HD + SQ1 + RG, [unmapped()])
bam30("r_nm_with_indel", HD + SQ1 + RG, [rec(cigar="4M1I5M", nm=False, tags=tag_c("NM", 0))])
bam30("r_e2_len", HD + SQ1 + RG, [rec(tags=tag_z("E2", "ACG"))])
bam30("r_e2_equal", HD + SQ1 + RG, [rec(tags=tag_z("E2", "CAGAAAAAAA"))])
bam30("r_e2_no_call", HD + SQ1 + RG, [rec(tags=tag_z("E2", "NNNNNNNNNN"))])
bam30("r_e2_lower", HD + SQ1 + RG, [rec(tags=tag_z("E2", "agcaaaaaaa"))])
bam30("r_e2_short_equal", HD + SQ1 + RG, [rec(tags=tag_z("E2", "ACG"))])
bam30("r_u2_len", HD + SQ1 + RG, [rec(tags=tag_z("U2", "###"))])
bam30("r_tag_too_large", HD + SQ1 + RG, [rec(tags=tag_i("XI", 3000000000))])
bam30("r_tag_max_int", HD + SQ1 + RG, [rec(tags=tag_i("XI", 2147483647))])
bam30("r_dup_tag", HD + SQ1 + RG, [rec(tags=tag_z("XA", "a") + tag_z("XA", "b"))])
bam30(
    "r_dup_tag_three",
    HD + SQ1 + RG,
    [rec(tags=tag_z("XA", "a") + tag_z("XB", "b") + tag_z("XA", "c") + tag_z("XA", "d"))],
)
bam30("r_dup_rg_tag", HD + SQ1 + RG, [rec(tags=tag_z("RG", "rgX"))])
bam30("r_cg_z", HD + SQ1 + RG, [rec(tags=tag_z("CG", "10M"))])
bam30("r_cg_b", HD + SQ1 + RG, [rec(tags=b"CGBI" + struct.pack("<iI", 1, 10 << 4))])
bam30(
    "r_all_steps",
    hd("coordinate") + SQ1 + RG,
    [
        rec(name="a", pos=200),
        rec(
            name="b",
            pos=100,
            rg=False,
            nm=False,
            tags=tag_z("RG", "rgX")
            + tag_z("E2", "ACG")
            + tag_z("U2", "#")
            + tag_i("XI", 3000000000)
            + tag_z("XA", "a")
            + tag_z("XA", "b")
            + tag_z("CG", "10M"),
        ),
    ],
)
bam30(
    "r_nm_type_z_out_of_order",
    hd("coordinate") + SQ1 + RG,
    [rec(name="a", pos=200), rec(name="b", pos=100, nm=False, tags=tag_z("NM", "0"))],
)
bam30("r_nm_walker_back", HD + SQ2 + RG, [rec(name="a", ref=1), rec(name="b", ref=0)], refs=REFS2)
bam30(
    "r_nm_walker_back_coord", hd("coordinate") + SQ2 + RG, [rec(name="a", ref=1), rec(name="b", ref=0)], refs=REFS2
)
bam30("r_rg_no_header_rgs", HD + SQ1, [rec()])
bam30("r_nm_too_large", HD + SQ1 + RG, [rec(nm=False, tags=tag_i("NM", 3000000000))])
bam30("r_nm_float", HD + SQ1 + RG, [rec(nm=False, tags=b"NMf" + struct.pack("<f", 1.9))])
# the new case of R23: a mapped record on the unplaced reference
file("r_nm_mapped_star.bam", lambda: std([rec(ref=-1, pos=0, flag=0, cigar="10M")]))
variant(
    "r_nm_mapped_star@ref",
    "r_nm_mapped_star",
    rules="INVALID_FLAG_READ_UNMAPPED",
    note="crash: the walker holds no contig -1",
)

# SAM text
sam30("s_clean", SH + LINE)
sam30(
    "s_header_errors",
    "@HD\tVN:1.6\tGO:bogus\n" + SQ1 + "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tPI:abc\n" + LINE,
)
sam30("s_header_line_numbers", HD + SQ1 + "@CO\tx\n@CO\ty\n@XY\tAB:cd\n" + RG + LINE)
sam30("s_mapq_300", SH + LINE.replace("\t60\t", "\t300\t"))
sam30("s_unknown_rname", SH + LINE.replace("\tchr1\t", "\tchrX\t"))
sam30(
    "s_unknown_mate_rname",
    SH + "r1\t1\tchr1\t100\t60\t10M\tchrX\t50\t0\tACGTACGTAC\t??????????\tRG:Z:rg1\tNM:i:0\n",
)
sam30("s_qual_short", SH + LINE.replace("??????????", "????????"))
sam30("s_not_enough_fields_first", SH + "r1\t0\tchr1\t100\n")
sam30("s_not_enough_fields_third", SH + LINE + LINE.replace("r1", "r2") + "r3\t0\tchr1\t100\n")
sam30("s_bad_pos", SH + LINE + LINE.replace("\t100\t", "\tabc\t"))
sam30("s_bad_flag", SH + LINE + LINE.replace("r1\t0\t", "r1\tx\t"))
sam30("s_dup_tag", SH + LINE.replace("NM:i:0\n", "NM:i:0\tXA:Z:a\tXA:Z:b\n"))
sam30("s_tag_too_large", SH + LINE.replace("NM:i:0\n", "NM:i:0\tXI:i:3000000000\n"))
sam30("s_cg_z", SH + LINE.replace("NM:i:0\n", "NM:i:0\tCG:Z:10M\n"))
sam30("s_cg_b", SH + LINE.replace("NM:i:0\n", "NM:i:0\tCG:B:I,160\n"))
sam30("s_bad_tag", SH + LINE.replace("NM:i:0\n", "NM:i:0\tXA:q:1\n"))
sam30("s_rg_not_found", SH + LINE.replace("RG:Z:rg1", "RG:Z:rgX"))
# `r1` also matches inside `chr1`: the second record is on chr2, a reference the header lacks
sam30(
    "s_unknown_rname_second",
    hd("coordinate") + SQ1 + RG + LINE.replace("\t100\t", "\t200\t") + LINE.replace("r1", "r2"),
)
sam30("s_no_nm", SH + LINE.replace("\tNM:i:0", ""))
sam30("s_crlf", (SH + LINE).replace("\n", "\r\n"))
sam30("s_header_only", SH)
sam30("s_dup_pg", SH + "@PG\tID:p\n@PG\tID:p\n")
sam30("s_order_coord2", hd("coordinate") + SQ1 + RG + LINE.replace("\t100\t", "\t200\t") + LINE.replace("r1\t", "r2\t"))
sam30("s_empty_dict_mapped", HD + RG + LINE)
sam30("s_tag_too_small", SH + LINE.replace("NM:i:0\n", "NM:i:0\tXI:i:-3000000000\n"))
sam30("s_header_after_co_errors", SH + "@CO\tc\n@RG\tID:rg2\tSM:s\tPL:x\tPI:z\n" + LINE)


def text_line(name, pos, tags="RG:Z:rg1\tNM:i:0"):
    return f"{name}\t0\tchr1\t{pos}\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\t{tags}\n"


sam30("s_order_coord", hd("coordinate") + SQ1 + RG + text_line("a", 200) + text_line("b", 100))
sam30("s_order_qname", hd("queryname") + SQ1 + RG + text_line("b", 100) + text_line("a", 100))
sam30("s_e2_u2", SH + text_line("a", 100, "RG:Z:rg1\tNM:i:0\tE2:Z:ACG\tU2:Z:#"))
sam30("s_nm_float", SH + text_line("a", 100, "RG:Z:rg1\tNM:f:1.9"))
# the three new cases of R24: the s_header_errors text gzipped, in BGZF blocks, and a gzip cut
# inside its last member
HEADER_ERRORS = ("@HD\tVN:1.6\tGO:bogus\n" + SQ1 + "@RG\tID:rg1\tSM:s\tPL:ILLUMINA\tPI:abc\n" + LINE).encode()
GZ_RULES = "HEADER_TAG_NON_CONFORMING_VALUE,INVALID_PREDICTED_MEDIAN_INSERT_SIZE"
sam30(
    "s_gz_header_errors", "", ext="sam.gz", data=gzip.compress(HEADER_ERRORS, mtime=0), rules=GZ_RULES, note="the s_header_errors report from gzip"
)
sam30(
    "s_bgzf_header_errors",
    "",
    ext="sam.gz",
    data=bgzf_blocks(chunks_of(HEADER_ERRORS)),
    rules=GZ_RULES,
    note="the s_header_errors report from BGZF",
)


# Every record after the first is on an unknown reference: replace("r1", ...) also turns chr1
# into chr<k> (the slip of s_order_coord, R26). Picard prints 46 INVALID_REFERENCE_INDEX lines
# (records 2 to 47) and exits 255 where the cut member fails.
def truncated_gzip():
    lines = [LINE] + [LINE.replace("r1", f"r{k}") for k in range(2, 52)]
    parts = [SH + "".join(lines[:20]), "".join(lines[20:40]), "".join(lines[40:])]
    data = b"".join(gzip.compress(part.encode(), mtime=0) for part in parts)
    return data[:-20]


sam30("s_gz_truncated", "", ext="sam.gz", data=truncated_gzip(), rules="INVALID_REFERENCE_INDEX",
      note="crash: a cut gzip member ends with no line")

# the variants: the references and options (22 runs)
REF2 = ("R=ref2.fa",)
for _base, _ext, _names in [
    ("h_clean", "bam", ["ref", "ref_long"]),
    ("r_nm_wrong", "bam", ["ref", "ref_long", "ref_nodict"]),
    ("r_nm_mismatch_base", "bam", ["ref", "ref_bis"]),
    ("r_nm_bisulfite", "bam", ["ref", "ref_bis"]),
    ("r_nm_bisulfite_rev", "bam", ["ref", "ref_bis"]),
    ("r_nm_type_z", "bam", ["ref"]),
    ("r_nm_with_indel", "bam", ["ref"]),
    ("r_all_steps", "bam", ["ref"]),
    ("s_clean", "sam", ["ref"]),
    ("s_no_nm", "sam", ["ref"]),
    ("s_nm_float", "sam", ["ref"]),
    ("r_nm_float", "bam", ["ref"]),
    ("h_many", "bam", ["mo2"]),
]:
    for _name in _names:
        variant(f"{_base}@{_name}", _base, _ext)
for _base in ("r_nm_walker_back", "r_nm_walker_back_coord", "r_nm_type_z_out_of_order"):
    variant(f"{_base}@ref", _base, args=REF2)


# --- wave 31: CRAM input, the index check, the remaining options (ValidateSamFile part 3).
# The inputs are tests/data/validate_sam/w31/<case>/x.* , the bytes of the Picard probe runs
# (see make_validate_sam_w31.py: never regenerated, listed in w31/SHA256SUMS). One row per
# Picard run: (name, input, args, rules, note); `x@v` is the file `x` under the options `v`.
# Rules with a digit in the type (E2, U2) are not listed, as for wave 30.
W31_RUNS = [
    ("b_bai_bad_csi_ok", "w31/b_bai_bad_csi_ok/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_at_eof", "w31/b_bai_chunk_at_eof/x.bam", "", "", "clean"),
    ("b_bai_chunk_end_zero", "w31/b_bai_chunk_end_zero/x.bam", "", "", "clean"),
    ("b_bai_chunk_later_record", "w31/b_bai_chunk_later_record/x.bam", "", "", "clean"),
    ("b_bai_chunk_mid", "w31/b_bai_chunk_mid/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_not_block", "w31/b_bai_chunk_not_block/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_past_eof", "w31/b_bai_chunk_past_eof/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_ref2", "w31/b_bai_chunk_ref2/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u1", "w31/b_bai_chunk_u1/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u100", "w31/b_bai_chunk_u100/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u12", "w31/b_bai_chunk_u12/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u151", "w31/b_bai_chunk_u151/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u2", "w31/b_bai_chunk_u2/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u20", "w31/b_bai_chunk_u20/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u3", "w31/b_bai_chunk_u3/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u300", "w31/b_bai_chunk_u300/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u33", "w31/b_bai_chunk_u33/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u4", "w31/b_bai_chunk_u4/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u5", "w31/b_bai_chunk_u5/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u50", "w31/b_bai_chunk_u50/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u6", "w31/b_bai_chunk_u6/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_u8", "w31/b_bai_chunk_u8/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_cut", "w31/b_bai_cut/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_empty", "w31/b_bai_empty/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_last_good", "w31/b_bai_last_good/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_linear_mid", "w31/b_bai_linear_mid/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_linear_past_eof", "w31/b_bai_linear_past_eof/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_magic", "w31/b_bai_magic/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_nref_fewer", "w31/b_bai_nref_fewer/x.bam", "", "", "clean"),
    ("b_bai_nref_more", "w31/b_bai_nref_more/x.bam", "", "", "clean"),
    ("b_bai_other", "w31/b_bai_other/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bambai_ok", "w31/b_bambai_ok/x.bam", "", "", "clean"),
    ("b_csi_chunk_mid", "w31/b_csi_chunk_mid/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_csi_magic", "w31/b_csi_magic/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_csi_ok", "w31/b_csi_ok/x.bam", "", "", "clean"),
    ("b_empty_ref", "w31/b_empty_ref/x.bam", "", "", "clean"),
    ("b_mate_start", "w31/b_mate_start/x.bam", "", "MISMATCH_MATE_ALIGNMENT_START", ""),
    ("b_nm", "w31/b_nm/x.bam", "", "MISSING_TAG_NM", ""),
    ("b_noindex", "w31/b_noindex/x.bam", "", "", "clean"),
    ("b_ok", "w31/b_ok/x.bam", "", "", "clean"),
    ("b_record_err_bad_bai", "w31/b_record_err_bad_bai/x.bam", "", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_unmapped_mapq", "w31/b_unmapped_mapq/x.bam", "", "INVALID_MAPPING_QUALITY", ""),
    ("b_unpaired_mate", "w31/b_unpaired_mate/x.bam", "", "INVALID_FLAG_MATE_NEG_STRAND,INVALID_FLAG_MATE_UNMAPPED,INVALID_MATE_REF_INDEX,INVALID_UNPAIRED_MATE_REFERENCE", ""),
    ("b_unplaced_tail", "w31/b_unplaced_tail/x.bam", "", "", "clean"),
    ("c_21", "w31/c_21/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_31", "w31/c_31/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_bai_beside", "w31/c_bai_beside/x.cram", "R=w31/ref.fa", "", "crash"),
    ("c_cg", "w31/c_cg/x.cram", "R=w31/ref.fa", "CG_TAG_FOUND_IN_ATTRIBUTES", ""),
    ("c_crai_cut", "w31/c_crai_cut/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_crai_gz_garbage", "w31/c_crai_gz_garbage/x.cram", "R=w31/ref.fa", "", "crash"),
    ("c_crai_ok", "w31/c_crai_ok/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_cut", "w31/c_cut/x.cram", "R=w31/ref.fa", "", "crash"),
    ("c_e2_len", "w31/c_e2_len/x.cram", "R=w31/ref.fa", "", "types with a digit are not listed in rules (as for wave 30)"),
    ("c_flip", "w31/c_flip/x.cram", "R=w31/ref.fa", "", "crash"),
    ("c_header_err", "w31/c_header_err/x.cram", "R=w31/ref.fa", "INVALID_DATE_STRING,INVALID_PLATFORM_VALUE,MISMATCH_FILE_SEQ_DICT", ""),
    ("c_mate_start", "w31/c_mate_start/x.cram", "R=w31/ref.fa", "MISMATCH_MATE_ALIGNMENT_START", ""),
    ("c_mate_start_detached", "w31/c_mate_start_detached/x.cram", "R=w31/ref.fa", "MISMATCH_MATE_ALIGNMENT_START", ""),
    ("c_md5", "w31/c_md5/x.cram", "R=w31/ref_other.fa", "MISMATCH_FILE_SEQ_DICT", "crash"),
    ("c_named_bam", "w31/c_named_bam/x.bam", "R=w31/ref.fa", "", "clean"),
    ("c_nm", "w31/c_nm/x.cram", "R=w31/ref.fa", "INVALID_TAG_NM", ""),
    ("c_nm_embed_ref", "w31/c_nm_embed_ref/x.cram", "R=w31/ref.fa", "INVALID_TAG_NM", ""),
    ("c_nm_no_ref", "w31/c_nm_no_ref/x.cram", "R=w31/ref.fa", "INVALID_TAG_NM,MISSING_TAG_NM", ""),
    ("c_nm_store", "w31/c_nm_store/x.cram", "R=w31/ref.fa", "INVALID_TAG_NM", ""),
    ("c_no_eof", "w31/c_no_eof/x.cram", "R=w31/ref.fa", "", "crash"),
    ("c_no_rg_header", "w31/c_no_rg_header/x.cram", "R=w31/ref.fa", "MISMATCH_FILE_SEQ_DICT,MISSING_READ_GROUP,RECORD_MISSING_READ_GROUP", ""),
    ("c_ok", "w31/c_ok/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_ok_crai_bad", "w31/c_ok_crai_bad/x.cram", "R=w31/ref.fa", "", "crash"),
    ("c_order", "w31/c_order/x.cram", "R=w31/ref.fa", "RECORD_OUT_OF_ORDER", "crash"),
    ("c_qual_star", "w31/c_qual_star/x.cram", "R=w31/ref.fa", "QUALITY_NOT_STORED", ""),
    ("c_rg_missing", "w31/c_rg_missing/x.cram", "R=w31/ref.fa", "RECORD_MISSING_READ_GROUP", ""),
    ("c_rg_notfound", "w31/c_rg_notfound/x.cram", "R=w31/ref.fa", "READ_GROUP_NOT_FOUND,RECORD_MISSING_READ_GROUP", ""),
    ("c_tag_large", "w31/c_tag_large/x.cram", "R=w31/ref.fa", "TAG_VALUE_TOO_LARGE", ""),
    ("c_unmapped_mapq", "w31/c_unmapped_mapq/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_unpaired_mate", "w31/c_unpaired_mate/x.cram", "R=w31/ref.fa", "", "clean"),
    ("c_xcrai_bad", "w31/c_xcrai_bad/x.cram", "R=w31/ref.fa", "", "crash"),
    ("s_sambai", "w31/s_sambai/x.sam", "", "", "crash"),
    ("s_samcsi", "w31/s_samcsi/x.sam", "", "", "crash"),
    ("s_with_bai", "w31/s_with_bai/x.sam", "", "", "crash"),
    ("s_xbai", "w31/s_xbai/x.sam", "", "", "clean"),
    ("b_bai_chunk_mid@vi_false", "w31/b_bai_chunk_mid/x.bam", "VALIDATE_INDEX=false INDEX_VALIDATION_STRINGENCY=NONE", "", "clean"),
    ("b_bai_chunk_mid@less", "w31/b_bai_chunk_mid/x.bam", "INDEX_VALIDATION_STRINGENCY=LESS_EXHAUSTIVE", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_mid@vi_false_only", "w31/b_bai_chunk_mid/x.bam", "VALIDATE_INDEX=false", "", "usage error"),
    ("b_bai_chunk_mid@ivs_none_only", "w31/b_bai_chunk_mid/x.bam", "INDEX_VALIDATION_STRINGENCY=NONE", "", "usage error"),
    ("b_bai_chunk_mid@ignore", "w31/b_bai_chunk_mid/x.bam", "IGNORE=INVALID_INDEX_FILE_POINTER", "", "clean"),
    ("b_bai_chunk_mid@ignore_warnings", "w31/b_bai_chunk_mid/x.bam", "IGNORE_WARNINGS=true", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_bai_chunk_mid@vi_true_exh", "w31/b_bai_chunk_mid/x.bam", "VALIDATE_INDEX=true INDEX_VALIDATION_STRINGENCY=EXHAUSTIVE", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_empty_ref@less", "w31/b_empty_ref/x.bam", "INDEX_VALIDATION_STRINGENCY=LESS_EXHAUSTIVE", "", "clean"),
    ("b_record_err_bad_bai@mo1", "w31/b_record_err_bad_bai/x.bam", "MAX_OUTPUT=1", "", "types with a digit are not listed in rules (as for wave 30)"),
    ("b_nm@ref", "w31/b_nm/x.bam", "R=w31/ref.fa", "INVALID_TAG_NM,MISSING_TAG_NM", ""),
    ("c_ok@noref", "w31/c_ok/x.cram", "", "", "crash"),
    ("c_nm@bis", "w31/c_nm/x.cram", "R=w31/ref.fa IS_BISULFITE_SEQUENCED=true", "INVALID_TAG_NM", ""),
    ("c_ok@vi_false", "w31/c_ok/x.cram", "R=w31/ref.fa VALIDATE_INDEX=false INDEX_VALIDATION_STRINGENCY=NONE", "", "clean"),
    ("b_bai_magic_vf@vi_false", "w31/b_bai_magic_vf/x.bam", "VALIDATE_INDEX=false INDEX_VALIDATION_STRINGENCY=NONE", "", "clean"),
    ("c_nm_no_ref@noref", "w31/c_nm_no_ref/x.cram", "", "MISSING_TAG_NM", ""),
    ("c_nm_embed_ref@noref", "w31/c_nm_embed_ref/x.cram", "", "", "clean"),
    ("b_record_err_bad_bai@mo3", "w31/b_record_err_bad_bai/x.bam", "MAX_OUTPUT=3", "INVALID_INDEX_FILE_POINTER", ""),
    ("b_record_err_bad_bai@mo2", "w31/b_record_err_bad_bai/x.bam", "MAX_OUTPUT=2", "", "types with a digit are not listed in rules (as for wave 30)"),
    ("c_order@smv", "w31/c_order/x.cram", "R=w31/ref.fa SKIP_MATE_VALIDATION=true", "RECORD_OUT_OF_ORDER", "crash"),
    ("c_no_eof_small", "w31/c_no_eof_small/x.cram", "R=w31/ref_100k.fa", "", "clean"),
    ("c_crai_unmapped", "w31/c_crai_unmapped/x.cram", "R=w31/ref.fa", "", "Picard run in Task 5"),
]


for _name, _input, _args, _rules, _note in W31_RUNS:
    assert _name not in CASES, _name
    CASES[_name] = Case(31, _rules, _note, _input, tuple(_args.split()))

# Where bammetrics prints something other than Picard on purpose: (case, mode, exit, reason).
# The Rust gate and the Python module expect this exit status and an empty standard output.
DEPARTURES = (
    ("c_21", "VERBOSE", 1, "CRAM 2.1 refused (R39)"),
    ("c_21", "SUMMARY", 1, "CRAM 2.1 refused (R39)"),
)

# The two W31 cases with no Picard run yet (Task 5 adds their reports).
NEW_31 = ("c_no_eof_small", "c_crai_unmapped")


def tsv():
    lines = ["case\twave\tinput\targs\trules\tnote"]
    for name, case in CASES.items():
        lines.append(f"{name}\t{case.wave}\t{case.input}\t{' '.join(case.args)}\t{case.rules}\t{case.note}")
    return "\n".join(lines) + "\n"


def departures_tsv():
    lines = ["case\tmode\texit\treason"]
    lines += [f"{case}\t{mode}\t{code}\t{reason}" for case, mode, code, reason in DEPARTURES]
    return "\n".join(lines) + "\n"


def references(out):
    """ref, ref_long, ref_nodict (one contig, 60 bases a line) and ref2 (two contigs), seed 7."""
    out = Path(out)
    rnd = random.Random(7)
    seq = "".join(rnd.choice("ACGT") for _ in range(1000))
    seq = seq[:99] + "ACGTACGTAC" + seq[109:]

    def ref(name, s, with_dict=True):
        lines = [s[i : i + 60] for i in range(0, len(s), 60)]
        (out / f"{name}.fa").write_text(">chr1\n" + "\n".join(lines) + "\n")
        (out / f"{name}.fa.fai").write_text(f"chr1\t{len(s)}\t6\t60\t61\n")
        if with_dict:
            (out / f"{name}.dict").write_text(f"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{len(s)}\n")

    ref("ref", seq)
    ref("ref_long", seq + "A" * 200)
    ref("ref_nodict", seq, with_dict=False)
    rnd = random.Random(7)
    s1 = "".join(rnd.choice("ACGT") for _ in range(1000))
    s1 = s1[:99] + "ACGTACGTAC" + s1[109:]
    s2 = "".join(rnd.choice("ACGT") for _ in range(1000))
    (out / "ref2.fa").write_text(">chr1\n" + s1 + "\n>chr2\n" + s2 + "\n")
    (out / "ref2.fa.fai").write_text(f"chr1\t1000\t6\t1000\t1001\nchr2\t1000\t{6 + 1001 + 6}\t1000\t1001\n")
    (out / "ref2.dict").write_text("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n")


def write_all(out):
    """Write every fixture, the references and cases.tsv into `out`."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name, build in FILES.items():
        (out / name).write_bytes(build())
    references(out)
    (out / "cases.tsv").write_text(tsv())
    (out / "departures.tsv").write_text(departures_tsv())


# The run `s_order_coord` of the first probe batch is the file the corpus calls
# s_unknown_rname_second (R26).
RENAMED = {("out", "s_order_coord"): "s_unknown_rname_second"}
SKIPPED_RUNS = {"dot", "dotdot", "slash", "batch"}


def mask(text):
    """Picard's report with the paths of the probe machine as placeholders."""
    text = re.sub(rb"File [^,\n]*, ", b"File <path>, ", text)
    text = re.sub(rb"/[^\s,;]*/cases/[^/\s]+/x\.(?:bam|cram|sam)", b"<path>", text)  # W31 index and decode lines
    text = re.sub(rb"file://[^,\n]*\.(?:bam|cram|sam\.gz|sam)", b"<uri>", text)
    return re.sub(rb"\[I@[0-9a-f]+", b"[I@<hash>", text)


def import_expected(probe_dirs, out):
    """Copy Picard's reports of the probe runs of `probe_dirs` to `out/expected`.

    Each directory holds NAME.MODE.txt and codes.txt. The file path becomes `<path>`, the
    file URI `<uri>`, an array hash `[I@<hash>`; the codes join `codes.tsv`. A directory
    named later wins over an earlier one for the same run (W31: out7 over out). A run Picard
    wrote no report for (a usage error, exit 1) gets an empty file.
    """
    expected = Path(out) / "expected"
    expected.mkdir(parents=True, exist_ok=True)
    rows = {}
    if (expected / "codes.tsv").exists():
        for line in (expected / "codes.tsv").read_text().splitlines():
            if line:
                key, code = line.split("\t")
                rows[key] = code
    for probe in map(Path, probe_dirs):
        codes = dict(
            line.split("\t") for line in (probe / "codes.txt").read_text().splitlines() if line
        )
        for key, code in codes.items():
            name, mode = key.rsplit(".", 1)
            if name in SKIPPED_RUNS:
                continue
            name = RENAMED.get((probe.name, name), name)
            source = probe / f"{key.rsplit('.', 1)[0]}.{mode}.txt"
            data = source.read_bytes() if source.exists() else b""
            (expected / f"{name}.{mode}.txt").write_bytes(mask(data))
            if f"{name}.{mode}" not in rows or probe.name == "out7":
                rows[f"{name}.{mode}"] = code
    (expected / "codes.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in rows.items()))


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


def many_unsorted_records(n):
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
    return records[:n]


def many_coordinate(n):
    """`n` records, SO:coordinate over three references of one million bases.

    Half the records are first reads of pairs whose mates never come, their mate on
    another reference; one in 20 starts a matched pair across two references; the rest
    are errors. Sorted by reference and position, unplaced reads last; samtools indexes it.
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
                # sorted by the record's own start (kind 2 sits 5 bases from the end), so the
                # file can be indexed (samtools index refuses a position out of order)
                keyed.append((key, MANY_LENGTH - 5 if k % ERROR_KINDS == 2 else pos, record))
    keyed.sort(key=lambda item: (item[0], item[1]))
    return bam(head(refs, hd=HD_COORD), [item[2] for item in keyed[:n]])


def sam_text(header_text, records):
    """SAM text of BAM `records` made by raw_bam.record (RG and NM tags only), chr1 and chr2."""
    names = ["chr1", "chr2", "chr3"]
    lines = [header_text.rstrip("\n")]
    for raw in records:
        body = raw[4:]
        ref, pos, l_name, mapq, _bin, n_cigar, flag, l_seq, mref, mpos, tlen = struct.unpack("<iiBBHHHiiii", body[:32])
        at = 32
        name = body[at : at + l_name - 1].decode()
        at += l_name
        cigar = ""
        for k in range(n_cigar):
            (op,) = struct.unpack("<I", body[at + 4 * k : at + 4 * k + 4])
            cigar += f"{op >> 4}{'MIDNSHP=X'[op & 15]}"
        at += 4 * n_cigar
        seq = "".join("=ACMGRSVTWYHKDBN"[(body[at + i // 2] >> (4 if i % 2 == 0 else 0)) & 15] for i in range(l_seq))
        at += (l_seq + 1) // 2
        qual = "".join(chr(33 + q) for q in body[at : at + l_seq])
        at += l_seq
        tags = []
        while at < len(body):
            tag, kind = body[at : at + 2].decode(), chr(body[at + 2])
            at += 3
            if kind == "Z":
                end = body.index(b"\0", at)
                tags.append(f"{tag}:Z:{body[at:end].decode()}")
                at = end + 1
            else:
                assert kind == "C", kind
                tags.append(f"{tag}:i:{body[at]}")
                at += 1
        rname = names[ref] if ref >= 0 else "*"
        rnext = "*" if mref < 0 else "=" if mref == ref else names[mref]
        fields = [name, str(flag), rname, str(pos + 1), str(mapq), cigar or "*", rnext, str(mpos + 1), str(tlen), seq, qual]
        lines.append("\t".join(fields + tags))
    return "\n".join(lines) + "\n"


def write_many(out, n):
    """Write many_unsorted.bam, many_unsorted.sam (the same records) and many_coordinate.bam."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    unsorted_path, coordinate_path = out / "many_unsorted.bam", out / "many_coordinate.bam"
    records = many_unsorted_records(n)
    unsorted_path.write_bytes(bam(head([("chr1", MANY_LENGTH)]), records))
    text = HD + f"@SQ\tSN:chr1\tLN:{MANY_LENGTH}\n" + RG
    (out / "many_unsorted.sam").write_text(sam_text(text, records))
    coordinate_path.write_bytes(many_coordinate(n))
    import pysam  # the index the W31 memgate row reads beside many_coordinate.bam

    pysam.index(str(coordinate_path))
    return unsorted_path, coordinate_path


def main(argv):
    if argv[:1] == ["--many"]:
        write_many(argv[2], int(argv[1]))
    elif argv[:1] == ["--import-expected"]:
        import_expected(argv[2:], argv[1])
    else:
        write_all(argv[0] if argv else OUT)


if __name__ == "__main__":
    main(sys.argv[1:])
