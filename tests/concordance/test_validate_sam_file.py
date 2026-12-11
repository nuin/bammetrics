"""ValidateSamFile parts 1 and 2 (waves W29 and W30) against Picard 3.5.0, tier A.

The core example `validate_sam` (library `bammetrics_core::validate_sam`) runs the record,
flag, CIGAR, mate, quality, header, read-group, sort-order and tag rules of ValidateSamFile
on a BAM or SAM text, with `R=` and `IS_BISULFITE_SEQUENCED`. Every row of
`tests/data/validate_sam/cases.tsv` (its input and its args) runs once per mode under Picard
(`picard_batch`: one JVM per mode, `O=` a file per case) and once per mode through the
example; the example's standard output must equal Picard's `OUTPUT` file byte for byte and
its exit status Picard's `doWork` return (-1 is 255). Both sides are normalized: the file path
is `<path>`, its URI `<uri>`, an array hash `[I@<hash>`. Picard's INFO and WARN log lines go
to standard error and are not compared.

`SITES` lists the 61 message sites of W29 (38 types) and `SITES30` the sites of W30 with the
fixture that reaches each; the sites with no fixture are in `UNREACHABLE` and `UNREACHABLE30`
with the reason.
"""
import collections
import os
import re
import subprocess
from collections import namedtuple

import pytest

from cases import ROOT
from run_picard import picard_batch, picard_env

DATA = ROOT / "tests" / "data" / "validate_sam"
EXPECTED = DATA / "expected"
EXAMPLE = ROOT / "target" / "release" / "examples" / "validate_sam"
BINARY = ROOT / "target" / "release" / "bammetrics"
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
         "Mate Reference sequence not found in sequence dictionary.", "s_unknown_mate_rname"),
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
    site("INVALID_MAPPING_QUALITY", E, "SAMRecord 2109", "MAPQ should be < 256.", "s_mapq_300"),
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
         "Reference sequence not found in sequence dictionary.", "s_unknown_rname",
         "s_unknown_rname_second", "s_order_coord2", "s_not_enough_fields_third"),
    site("INVALID_ALIGNMENT_START", E, "SAMRecord 2322",
         "Alignment start (<pos>) must be <= reference sequence length (<len>) "
         "on reference <name>", "unmapped_placed_past_end"),
    site("MISMATCH_READ_LENGTH_AND_QUALS_LENGTH", E, "SAMRecord 2212",
         "Read length does not match quals length", "s_qual_short"),
    site("INVALID_UNALIGNED_MATE_START", E, "SAMRecord 2222",
         "The unaligned mate start position is <pos>, should be 0",
         "unaligned_mate_start_unpaired"),
    site("MISMATCH_CIGAR_SEQ_LENGTH", E, "SAMRecord 2234",
         "CIGAR covers <n> bases but the sequence is <m> read bases ", "cigar_seq_length"),
    site("MISMATCH_SEQ_QUAL_LENGTH", E, "SAMRecord 2244",
         "Read length is  <m> bases but have <q> qualities ", "s_qual_short"),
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

UNREACHABLE = {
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


CODEC = "Error parsing SAM header. "
# W30: the header codec, the validator's header rules and the record rules of the tag and
# sort checks. A codec line ends `. Line:` and the header line follows on the next line.
SITES30 = [
    # SAMTextHeaderCodec
    site("UNRECOGNIZED_HEADER_TYPE", E, "codec 305",
         CODEC + "Unrecognized header record type. Line:", "h_unrecognized_type",
         "h_unrecognized_lower"),
    site("POORLY_FORMATTED_HEADER_TAG", E, "codec 322",
         CODEC + "Problem parsing @<t> key:value pair. Line:", "h_poorly_formatted",
         "h_hd_vn_empty", "h_rg_pl_empty"),
    site("HEADER_TAG_MULTIPLY_DEFINED", E, "codec 330",
         CODEC + "Problem parsing @<t> key:value pair <a> clashes with <b>. Line:",
         "h_multiply_defined"),
    site("HEADER_TAG_INVALID_KEY", E, "codec 339",
         CODEC + "Problem parsing @<t> key:value pair <kv> key is not two characters. Line:",
         "h_invalid_key", "h_one_char_key", "h_line_three_errors"),
    site("HEADER_RECORD_MISSING_REQUIRED_TAG", E, "codec 384",
         CODEC + "@<t> line missing <tag> tag. Line:", "h_sq_missing_ln", "h_sq_missing_sn",
         "h_rg_missing_sm", "h_pg_missing_id", "h_hd_missing_vn", "h_rg_missing_id"),
    site("HEADER_TAG_NON_CONFORMING_VALUE", E, "codec 244 (GO)",
         CODEC + "@HD line has non-conforming GO tag value: <v>. Line:", "h_go_bad"),
    site("INVALID_PREDICTED_MEDIAN_INSERT_SIZE", E, "codec 179",
         CODEC + "PI is not numeric: <v>. Line:", "h_pi_bad"),
    site("INVALID_DATE_STRING", W, "codec 197",
         CODEC + "DT tag value '<v>' is not parseable as a date. Line:", "h_dt_bad"),
    # SamFileValidator.validateHeader
    site("INVALID_VERSION_NUMBER", E, "SamFileValidator 593",
         "Header version: <v> does not match any of the acceptable versions: "
         "1.0, 1.3, 1.4, 1.5, 1.6", "h_hd_vn_bad"),
    site("MISMATCH_FILE_SEQ_DICT", E, "SamFileValidator 605",
         "Mismatch between file and sequence dictionary", "h_clean@ref_long",
         "r_nm_type_z_out_of_order@ref"),
    site("REF_SEQ_TOO_LONG_FOR_BAI", W, "SamFileValidator 617",
         "Reference sequences are too long for BAI indexing: SAMSequenceRecord(name=<n>,"
         "length=<l>,dict_index=<i>,assembly=null,alternate_names=<a>)", "h_long_ref",
         "h_long_ref_two", "h_long_ref_alt_order"),
    site("MISSING_READ_GROUP", E, "SamFileValidator 621", "Read groups is empty", "h_no_rg",
         "h_rg_missing_id", "no_hd_no_rg"),
    site("DUPLICATE_READ_GROUP_ID", E, "SamFileValidator 641", "Duplicate read group id: <id>",
         "h_dup_rg", "h_dup_rg_three", "h_dup_pg_two_rgs"),
    site("MISSING_PLATFORM_VALUE", E, "SamFileValidator 650",
         "A platform (PL) attribute was not found for read group ", "h_rg_no_pl",
         "h_rg_pl_empty"),
    site("INVALID_PLATFORM_VALUE", E, "SamFileValidator 659",
         "The platform (PL) attribute (<v>) + was not one of the valid values for read group ",
         "h_rg_pl_bad", "h_dup_pg_two_rgs"),
    # sort order and read groups of a record
    site("RECORD_OUT_OF_ORDER", E, "SamFileValidator 506",
         "The record is out of [<order>] order, prior read name [<name>], prior coodinates "
         "[<c>]", "r_order_coord", "r_order_coord_unmapped_first", "r_order_coord_three",
         "r_order_qname", "r_order_duplicate", "s_order_coord",
         "s_order_qname"),
    site("RECORD_MISSING_READ_GROUP", W, "SamFileValidator 390",
         "A record is missing a read group", "r_rg_missing", "r_rg_missing_unmapped",
         "r_rg_not_found"),
    site("READ_GROUP_NOT_FOUND", E, "SAMRecord 2157",
         "RG ID on SAMRecord not found in header: <id>", "r_rg_not_found", "r_dup_rg_tag",
         "r_rg_no_header_rgs", "s_rg_not_found"),
    site("MISSING_SEQUENCE_DICTIONARY", E, "SAMRecord 2128", "Empty sequence dictionary.",
         "empty_dictionary_mapped", "s_empty_dict_mapped"),
    site("MISSING_SEQUENCE_DICTIONARY", E, "SamFileValidator 340",
         "Sequence dictionary is empty", "empty_dictionary_mapped", "s_empty_dict_mapped"),
    # tags
    site("MISSING_TAG_NM", W, "SamFileValidator 542",
         "NM tag (nucleotide differences) is missing", "y_no_nm", "s_no_nm", "s_no_nm@ref"),
    site("INVALID_TAG_NM", E, "SamFileValidator 553",
         "NM tag (nucleotide differences) in file [<a>] does not match reality [<b>]",
         "r_nm_wrong@ref", "r_nm_mismatch_base@ref", "r_nm_with_indel@ref", "r_nm_float@ref",
         "s_nm_float@ref", "r_nm_bisulfite@ref", "r_nm_bisulfite_rev@ref",
         "r_nm_wrong@ref_nodict", "r_all_steps@ref"),
    site("MISMATCH_READ_LENGTH_AND_E2_LENGTH", E, "SamFileValidator 443",
         "E2 tag length (<a>) != read length (<b>)", "r_e2_len", "s_e2_u2"),
    site("E2_BASE_EQUALS_PRIMARY_BASE", W, "SamFileValidator 456",
         "Secondary base call  (<b>) == primary base call (<b>)", "r_e2_equal", "r_e2_lower",
         "r_e2_len", "r_e2_short_equal"),
    site("MISMATCH_READ_LENGTH_AND_U2_LENGTH", E, "SamFileValidator 469",
         "U2 tag length (<a>) != read length (<b>)", "r_u2_len", "s_e2_u2"),
    site("TAG_VALUE_TOO_LARGE", E, "SamFileValidator 412",
         "Numeric value too large for tag <t>", "r_tag_too_large", "s_tag_too_large"),
    site("CG_TAG_FOUND_IN_ATTRIBUTES", E, "SamFileValidator 429",
         "The CG Tag should only be used in BAM format to hold a large cigar. It was found "
         "containing the value: <v>", "r_cg_z", "s_cg_z", "r_cg_b", "s_cg_b"),
    # no fixture: see UNREACHABLE30
    site("MISSING_VERSION_NUMBER", E, "SamFileValidator 591", "Header version is missing"),
    site("DUPLICATE_PROGRAM_GROUP_ID", E, "SamFileValidator 628",
         "Duplicate program group id: <id>"),
    site("DUPLICATE_SAM_TAG", E, "SamFileValidator 420", "Duplicate SAM tag"),
    site("HEADER_TAG_NON_CONFORMING_VALUE", E, "codec 236 (SO)",
         CODEC + "@HD line has non-conforming SO tag value: <v>. Line:"),
    site("READ_GROUP_NOT_FOUND", E, "SamFileValidator 393",
         "RG ID on SAMRecord not found in header: <id>"),
]

UNREACHABLE30 = {
    "MISSING_VERSION_NUMBER SamFileValidator 591":
        "new SAMFileHeader() sets VN 1.6; an empty VN is POORLY_FORMATTED and dropped "
        "(h_no_hd, h_hd_missing_vn, h_hd_vn_empty)",
    "DUPLICATE_PROGRAM_GROUP_ID SamFileValidator 628":
        "addProgramRecord throws at open: exit 255, no line (h_dup_pg, s_dup_pg)",
    "DUPLICATE_SAM_TAG SamFileValidator 420":
        "the tag list keeps one value per tag, the last (r_dup_tag, r_dup_tag_three, s_dup_tag)",
    "HEADER_TAG_NON_CONFORMING_VALUE codec 236 (SO)":
        "validateSortOrderValue rewrites a bad SO to unknown first (h_so_bad)",
    "READ_GROUP_NOT_FOUND SamFileValidator 393":
        "getReadGroup() is null for an unknown ID, so 390 fires (r_rg_not_found)",
}


# W31: the index check (INVALID_INDEX_FILE_POINTER, ValidateSamFile 249, ten message forms)
# and the rules that CRAM input reaches. CRAM sites are keyed by the site "CRAM".
BAI = "b_bai_chunk_"
SITES31 = [
    site("INVALID_INDEX_FILE_POINTER", E, "AbstractBAMFileIndex 393",
         "Invalid file header in BAM index x.bai: XXXX", "b_bai_magic"),
    site("INVALID_INDEX_FILE_POINTER", E, "CSIIndex 306",
         "Invalid file header in BAM CSI index x.csi: XXXX", "b_csi_magic"),
    site("INVALID_INDEX_FILE_POINTER", E, "index buffer read past the end", "null",
         "b_bai_cut", "b_bai_empty"),
    site("INVALID_INDEX_FILE_POINTER", E, "BAMRecordCodec 269", "Invalid record length: 0",
         BAI + "u1", BAI + "u2", BAI + "u3", BAI + "u4", BAI + "u5", BAI + "u6", BAI + "u8",
         BAI + "mid", BAI + "ref2", "b_csi_chunk_mid", "b_bai_bad_csi_ok",
         "b_record_err_bad_bai"),
    site("INVALID_INDEX_FILE_POINTER", E, "BinaryCodec readBytes",
         "Premature EOF. Expected <n> but only received <m>; BinaryCodec in readmode; file: <path>",
         BAI + "u12", BAI + "u33", BAI + "u50", BAI + "u100", BAI + "u151", BAI + "u300"),
    site("INVALID_INDEX_FILE_POINTER", E, "BAMRecord 112",
         "Reference name for '<n>' not found in sequence dictionary.", BAI + "u20"),
    site("INVALID_INDEX_FILE_POINTER", E, "BlockCompressedInputStream 61",
         "Invalid file pointer: <n> for <path>", BAI + "past_eof"),
    site("INVALID_INDEX_FILE_POINTER", E, "BlockCompressedInputStream 553",
         "<path> has invalid uncompressedLength: <n>", BAI + "not_block"),
    site("INVALID_INDEX_FILE_POINTER", E, "BamIndexValidator 67",
         "Exception in BamIndexValidator. Last good record null in chunk <c> chunkCount=<n>",
         "b_bai_last_good"),
    site("INVALID_INDEX_FILE_POINTER", E, "BamIndexValidator 90",
         "Exception in BamIndexValidator. Linear index access failure <l> indexCount=<n>",
         "b_bai_linear_mid", "b_bai_linear_past_eof", "b_bai_other"),
    # CRAM input, CRAM 3.0 written by samtools, R=w31/ref.fa
    site("READ_GROUP_NOT_FOUND", E, "CRAM", "RG ID on SAMRecord not found in header: <id>",
         "c_rg_notfound"),
    site("RECORD_MISSING_READ_GROUP", W, "CRAM", "A record is missing a read group",
         "c_rg_notfound", "c_rg_missing"),
    site("MISSING_READ_GROUP", E, "CRAM", "Read groups is empty", "c_no_rg_header"),
    site("TAG_VALUE_TOO_LARGE", E, "CRAM", "Numeric value too large for tag <t>", "c_tag_large"),
    site("CG_TAG_FOUND_IN_ATTRIBUTES", E, "CRAM",
         "The CG Tag should only be used in BAM format to hold a large cigar. It was found "
         "containing the value: <v>", "c_cg"),
    site("MISMATCH_READ_LENGTH_AND_E2_LENGTH", E, "CRAM",
         "E2 tag length (<a>) != read length (<b>)", "c_e2_len"),
    site("E2_BASE_EQUALS_PRIMARY_BASE", W, "CRAM",
         "Secondary base call  (<b>) == primary base call (<b>)", "c_e2_len"),
    site("QUALITY_NOT_STORED", W, "CRAM",
         "QUAL field is set to * (unspecified quality scores), this is allowed by the "
         "SAM specification but many tools expect reads to include qualities ", "c_qual_star"),
    site("MISMATCH_MATE_ALIGNMENT_START", E, "CRAM",
         "Mate alignment does not match alignment start of mate", "c_mate_start",
         "c_mate_start_detached"),
    site("INVALID_TAG_NM", E, "CRAM",
         "NM tag (nucleotide differences) in file [<a>] does not match reality [<b>]", "c_nm",
         "c_nm_store", "c_nm@bis", "c_nm_embed_ref"),
    site("MISSING_TAG_NM", W, "CRAM", "NM tag (nucleotide differences) is missing",
         "c_nm_no_ref", "c_nm_no_ref@noref"),
    site("INVALID_DATE_STRING", W, "CRAM codec, no File slot",
         CODEC + "DT tag value '<v>' is not parseable as a date. Line:", "c_header_err"),
    site("MISMATCH_FILE_SEQ_DICT", E, "CRAM", "Mismatch between file and sequence dictionary",
         "c_md5", "c_no_rg_header"),
    site("RECORD_OUT_OF_ORDER", E, "CRAM",
         "The record is out of [<order>] order, prior read name [<name>], prior coodinates [<c>]",
         "c_order", "c_order@smv"),
    # no fixture: see UNREACHABLE31
    site("INVALID_INDEX_FILE_POINTER", E, "BamIndexValidator 170 and 222",
         "Exception querying chunk <n> from reference index <i>"),
    site("INVALID_INDEX_FILE_POINTER", E, "CRAM or SAM text (ValidateSamFile 238)", "<index>"),
    site("TAG_VALUE_TOO_LARGE", E, "ReadTag 435", "<value>"),
    site("TRUNCATED_FILE", E, "CRAM", "<truncated>"),
    site("BAM_FILE_MISSING_TERMINATOR_BLOCK", W, "CRAM", "<terminator>"),
    site("INVALID_FLAG_MATE_UNMAPPED", E, "CRAM unpaired", UNPAIRED),
    site("INVALID_FLAG_MATE_NEG_STRAND", E, "CRAM unpaired", "<flag>"),
    site("INVALID_MATE_REF_INDEX", E, "CRAM unpaired", "<mrnm>"),
    site("INVALID_UNPAIRED_MATE_REFERENCE", E, "CRAM unpaired", "<mate reference>"),
    site("INVALID_CIGAR", E, "CRAM unmapped record", "<cigar>"),
    site("MISMATCH_READ_LENGTH_AND_QUALS_LENGTH", E, "CRAM", "<length>"),
    site("MISMATCH_SEQ_QUAL_LENGTH", E, "CRAM", "<length>"),
    site("MISSING_TAG_NM", W, "CRAM with reference bases", "<nm>"),
]

UNREACHABLE31 = {
    "INVALID_INDEX_FILE_POINTER BamIndexValidator 170 and 222":
        "lessExhaustivelyTestIndex (BamIndexValidator 140 to 231) never runs: ValidateSamFile "
        "255 passes EXHAUSTIVE whenever VALIDATE_INDEX is true",
    "INVALID_INDEX_FILE_POINTER CRAM or SAM text (ValidateSamFile 238)":
        "ValidateSamFile 238 sets VALIDATE_INDEX=false for CRAM and SAM text",
    "TAG_VALUE_TOO_LARGE ReadTag 435":
        "every 32-bit unsigned value passes isValidUnsignedIntegerAttribute",
    "TRUNCATED_FILE CRAM": "isBlockCompressed is false for CRAM; damage crashes (c_cut)",
    "BAM_FILE_MISSING_TERMINATOR_BLOCK CRAM":
        "isBlockCompressed is false for CRAM; a missing EOF container crashes (c_no_eof)",
    "INVALID_FLAG_MATE_UNMAPPED CRAM unpaired":
        "toSAMRecord writes the mate fields of an unpaired read (c_unpaired_mate)",
    "INVALID_FLAG_MATE_NEG_STRAND CRAM unpaired": "as above (c_unpaired_mate)",
    "INVALID_MATE_REF_INDEX CRAM unpaired": "as above (c_unpaired_mate)",
    "INVALID_UNPAIRED_MATE_REFERENCE CRAM unpaired": "as above (c_unpaired_mate)",
    "INVALID_CIGAR CRAM unmapped record": "the CIGAR of an unmapped record decodes as * (c_unmapped_mapq)",
    "MISMATCH_READ_LENGTH_AND_QUALS_LENGTH CRAM": "qualities are read length or * after decode",
    "MISMATCH_SEQ_QUAL_LENGTH CRAM": "qualities are read length or * after decode",
    "MISSING_TAG_NM CRAM with reference bases": "NM is rebuilt at decode (c_nm)",
}

# W31 runs that end in an exit 255 at open or in the loop, with no report line of their own.
OPEN_CRASHES = ("c_ok@noref", "c_cut", "c_flip", "c_no_eof", "c_ok_crai_bad", "c_xcrai_bad",
                "c_bai_beside", "c_crai_gz_garbage", "s_sambai", "s_samcsi", "s_with_bai")
# The 8 types no input reaches in Picard 3.5.0 (W29 to W31).
UNREACHABLE_TYPES = {
    "INVALID_QUALITY_FORMAT", "MATE_FIELD_MISMATCH", "MISSING_HEADER", "INVALID_INDEXING_BIN",
    "EMPTY_READ", "MISSING_VERSION_NUMBER", "DUPLICATE_PROGRAM_GROUP_ID", "DUPLICATE_SAM_TAG"}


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


def departures():
    """departures.tsv: {(case, mode): (exit status, reason)} where bammetrics differs from Picard on purpose."""
    lines = (DATA / "departures.tsv").read_text().splitlines()
    assert lines[0] == "case\tmode\texit\treason"
    out = {}
    for line in lines[1:]:
        case, mode, status, reason = line.split("\t")
        out[(case, mode)] = (int(status), reason)
    return out


ROWS = {row.case: row for row in rows()}
DEPARTURES = departures()
CASES_29 = cases(29)
CASES_30 = cases(30)
CASES_31 = cases(31)  # inputs in w31/<case>/
CASES_ALL = CASES_29 + CASES_30 + CASES_31
# Picard's exit status (VERBOSE, SUMMARY) of the two cases W31 added after its probe runs.
NEW_31_OUTCOMES = {"c_no_eof_small": [255, 255], "c_crai_unmapped": [0, 0]}
# The six cases W30 added before their Picard run: `expected/` holds their reports.
NEW_30 = ["h_long_ref_alt_order", "r_order_duplicate_unscored", "r_nm_mapped_star@ref",
          "s_gz_header_errors", "s_bgzf_header_errors", "s_gz_truncated"]


def bam(case):
    """The input file of a case (a BAM, SAM text or gzip SAM text)."""
    return DATA / ROWS[case].input


def case_args(case):
    """The further arguments of a case: the value of `KEY=file` naming a corpus file is its path."""
    out = []
    for arg in ROWS[case].args:
        name, _, value = arg.partition("=")
        out.append(f"{name}={DATA / value}" if value and (DATA / value).is_file() else arg)
    return out


def normalized(text, case):
    """A report with the file path as `<path>`, its URI as `<uri>` and `[I@<hex>` as `[I@<hash>`."""
    source = bam(case)
    text = text.replace(source.as_uri().encode(), b"<uri>").replace(str(source).encode(), b"<path>")
    return re.sub(rb"\[I@[0-9a-f]+", b"[I@<hash>", text)


def example(case, mode, *extra, input=None):
    """The core example on a case: (exit status, standard output, standard error)."""
    done = subprocess.run(
        [str(EXAMPLE), f"I={input or bam(case)}", f"MODE={mode}", *case_args(case), *extra],
        capture_output=True)
    return done.returncode, done.stdout, done.stderr


def picard_runs(names, mode, tmp_path):
    """One `picard_batch` JVM for `names` in `mode`, `O=` a file per case: {case: (code, bytes)}
    with Picard's -1 as 255. Each case runs on its input under its args."""
    lines, outs = [], {}
    for name in names:
        out = tmp_path / f"{name}.{mode}.txt"
        outs[name] = out
        lines.append(["ValidateSamFile", f"I={bam(name)}", f"O={out}", f"MODE={mode}",
                      *case_args(name)])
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
@pytest.mark.parametrize("case", CASES_ALL)
def test_fixture(case, mode, picard, built):
    """The example's standard output and exit status equal Picard's file and return."""
    code, want = picard[mode][case]
    status, out, _ = example(case, mode)
    want, out = normalized(want, case), normalized(out, case)
    if (case, mode) in DEPARTURES:
        code, want = DEPARTURES[(case, mode)][0], b""
    assert (status, out) == (code, want), (
        f"{case} {mode}: status picard {code} example {status}; {first_difference(want, out)}")


@pytest.mark.parametrize("mode", MODES)
def test_expected_files_are_picards(mode, picard):
    """`expected/` holds Picard's bytes, normalized, and its codes."""
    codes = dict(line.split("\t") for line in (EXPECTED / "codes.tsv").read_text().splitlines())
    for case in CASES_ALL:
        code, got = picard[mode][case]
        assert normalized(got, case) == (EXPECTED / f"{case}.{mode}.txt").read_bytes(), case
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


def check_sites(sites, unreachable, picard):
    """Every site with a fixture: Picard prints its line and its summary row on each fixture."""
    assert {key(row) for row in sites if not row.fixtures} == set(unreachable)
    for row in sites:
        pattern = line_pattern(row)
        for fixture in row.fixtures:
            assert fixture in ROWS, f"{key(row)}: {fixture} is not a case"
            verbose = picard["VERBOSE"][fixture][1].decode("utf-8", "replace").split("\n")
            assert any(pattern.match(line) for line in verbose), (
                f"{key(row)}: Picard prints no such line on {fixture}")
            histogram = f"{row.severity}:{row.type}".encode()
            if b"## HISTOGRAM" not in picard["SUMMARY"][fixture][1]:
                continue  # a crash in the loop prints its exception line and no histogram
            assert re.search(rb"^" + re.escape(histogram) + rb"\t\d+$",
                             picard["SUMMARY"][fixture][1], re.M), f"{key(row)} on {fixture}"


def test_rules_are_covered(picard):
    """Every site of W29 has a fixture that makes Picard print it, or a reason it cannot."""
    assert len(SITES) == 61 and len({row.type for row in SITES}) == 38
    assert len({key(row) for row in SITES}) == 61
    assert len([row for row in SITES if row.fixtures]) == 54
    assert len(UNREACHABLE) == 7
    check_sites(SITES, UNREACHABLE, picard)


def test_w30_rules_are_covered(picard):
    """Every site of W30 (29 types) has a fixture that makes Picard print it, or a reason."""
    assert len({row.type for row in SITES30}) == 29
    assert len({key(row) for row in SITES30}) == len(SITES30) == 32
    assert len(UNREACHABLE30) == 5
    check_sites(SITES30, UNREACHABLE30, picard)


@pytest.mark.parametrize("kind,cases_", [
    ("MISSING_VERSION_NUMBER", ["h_no_hd", "h_hd_missing_vn", "h_hd_vn_empty"]),
    ("DUPLICATE_PROGRAM_GROUP_ID", ["h_dup_pg", "s_dup_pg"]),
    ("DUPLICATE_SAM_TAG", ["r_dup_tag", "r_dup_tag_three", "s_dup_tag"])])
def test_unreachable_types_are_never_printed(kind, cases_, picard):
    """Picard prints none of the three types no fixture can reach, on the probe fixtures."""
    for case in cases_:
        assert kind.encode() not in picard["SUMMARY"][case][1], case


def test_file_slot_is_for_bam_only(picard):
    """A codec line of a BAM header names the file; a SAM text one does not."""
    for case in ("h_unrecognized_type", "h_sq_missing_ln"):
        assert b"File " + str(bam(case)).encode() + b", Error parsing" in picard["VERBOSE"][case][1]
    for case in ("s_header_errors", "s_gz_header_errors", "s_bgzf_header_errors"):
        text = picard["VERBOSE"][case][1]
        assert b"Error parsing SAM header" in text and b"File " not in text, case


def test_new_cases_outcomes(picard):
    """The six cases W30 added: the outcome Picard gives is the one recorded."""
    want = {"h_long_ref_alt_order": 1, "r_order_duplicate_unscored": 3,
            "r_nm_mapped_star@ref": 255, "s_gz_header_errors": 3, "s_bgzf_header_errors": 3,
            "s_gz_truncated": 255}
    for case, code in want.items():
        assert [picard[mode][case][0] for mode in MODES] == [code, code], case
    assert (picard["VERBOSE"]["s_gz_header_errors"][1]
            == picard["VERBOSE"]["s_bgzf_header_errors"][1])
    assert b"alternate_names=[zz, a, mm]" in picard["VERBOSE"]["h_long_ref_alt_order"][1]
    assert b"SAMFormatException" not in picard["VERBOSE"]["s_gz_truncated"][1]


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


@pytest.mark.parametrize(
    "argument, sentence",
    [
        ("INDEX_VALIDATION_STRINGENCY=SILENT",
         b"'SILENT' is not a valid value for IndexValidationStringency."),
        ("VALIDATE_INDEX=false",
         b"VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: VALIDATE_INDEX "
         b"is false and INDEX_VALIDATION_STRINGENCY is EXHAUSTIVE"),
    ],
)
def test_refused_index_keys(argument, sentence, built):
    """An index stringency Barclay does not parse and an inconsistent pair exit 1."""
    status, out, err = example("clean_pair", "VERBOSE", argument)
    assert (status, out) == (1, b"") and sentence in err, err


def test_w31_rules_are_covered(picard):
    """Every site of W31 (one type, ten index forms, the CRAM rules) has a fixture that makes
    Picard print it, or a reason; the 68 types split into 60 with a fixture and 8 without."""
    assert len({key(row) for row in SITES31}) == len(SITES31) == 37
    forms = [row for row in SITES31 if row.type == "INVALID_INDEX_FILE_POINTER" and row.fixtures]
    assert len(forms) == 10
    assert len(UNREACHABLE31) == 13
    check_sites(SITES31, UNREACHABLE31, picard)
    every = SITES + SITES30 + SITES31
    types = {row.type for row in every}
    fixtured = {row.type for row in every if row.fixtures}
    assert len(types) == 68 and len(fixtured) == 60
    assert types - fixtured == UNREACHABLE_TYPES


def test_open_crashes(picard):
    """The runs that end in exit 255 with no report line of their own: Picard exits 255 in
    both modes (a crash after the lines of the run keeps them; the example holds the same)."""
    for case in OPEN_CRASHES:
        assert [picard[mode][case][0] for mode in MODES] == [255, 255], case


def test_w31_outcomes(picard):
    """The two cases added in Task 5. A small CRAM with every EOF container cut (insert_size.cram ends in two,
    both removed) crashes after its last record as c_no_eof does (c_no_eof_small; the infra
    probe `cram_cut` cut one of the two and printed a clean report); a .crai samtools wrote for
    unmapped reads is never read (c_crai_unmapped: `No errors found`, R42)."""
    for case in ("c_no_eof_small", "c_crai_unmapped"):
        codes = [picard[mode][case][0] for mode in MODES]
        assert codes == NEW_31_OUTCOMES[case], (case, codes)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("case", CASES_31)
def test_picard_face(case, mode, picard):
    """The release binary's Picard face (`bammetrics ValidateSamFile`) prints Picard's bytes
    and exits with Picard's status on every W31 case (a departure: its own row)."""
    assert BINARY.exists(), f"build it: cargo build --release -p bammetrics-cli ({BINARY})"
    done = subprocess.run(
        [str(BINARY), "ValidateSamFile", f"I={bam(case)}", f"MODE={mode}", *case_args(case)],
        capture_output=True, env={**os.environ, "XDG_CONFIG_HOME": str(ROOT / "target")})
    code, want = picard[mode][case]
    if (case, mode) in DEPARTURES:
        code, want = DEPARTURES[(case, mode)][0], b""
    want, out = normalized(want, case), normalized(done.stdout, case)
    assert (done.returncode, out) == (code, want), (
        f"{case} {mode}: status picard {code} face {done.returncode}; {first_difference(want, out)}")


def test_cram_21_refused(built, tmp_path):
    """CRAM 2.1 exits 1 naming the version (R39); a CRAM cut in its header exits 255."""
    cram = DATA / "w31" / "c_21" / "x.cram"
    status, out, err = example("clean_pair", "VERBOSE", input=cram)
    assert (status, out) == (1, b"") and b"is CRAM 2.1" in err, err
    cut = tmp_path / "in.cram"
    cut.write_bytes(b"CRAM\x03\x00" + bytes(20) + b"\x00" * 4096)
    status, out, err = example("clean_pair", "VERBOSE", input=cut)
    assert (status, out) == (255, b""), err


def test_direct_exit_255(built):
    """One direct Picard process, not the batch, ends with 255 where the example does."""
    done = subprocess.run(
        ["picard", "ValidateSamFile", f"I={bam('ref_id_out_of_range')}", "MODE=VERBOSE"],
        capture_output=True, env=picard_env())
    assert done.returncode == 255
    assert example("ref_id_out_of_range", "VERBOSE")[0] == 255
