"""SamToFastqWithTags against Picard 3.5.0.

As test_sam_to_fastq.py: each case runs both tools into a directory of their
own through `compare.compare_fastq`, every file compared (the main FASTQ
files and one per SEQUENCE_TAG_GROUP), and where Picard fails bammetrics
fails and leaves no file.

Inputs: `ubam_tags.bam` (`CR`, `CY`, `UR`, `UY`, `CB` on every record, three
read groups), its records as SAM text, `markdup.bam` (no tag, so a group
fails). Options: one and several groups, QUALITY_TAG_GROUP, separators,
COMPRESS_OUTPUTS_PER_TAG_GROUP, a group with spaces and a trailing comma,
OUTPUT_PER_RG by ID, INTERLEAVE, the read edits of the main files (which the
tag files ignore). Error parity: a tag the read lacks, a tag of three
characters, an empty tag between commas, a tag that is not text, the counts
of QUALITY_TAG_GROUP and TAG_GROUP_SEPERATOR, no SEQUENCE_TAG_GROUP.
"""
import subprocess

import pytest

from cases import FIXTURES
from compare import compare_fastq

TOOL = "SamToFastqWithTags"
UBAM = FIXTURES / "ubam_tags.bam"
THREE = (("F", "r1.fastq"), ("F2", "r2.fastq"), ("FU", "u.fastq"))
LENIENT = ["VALIDATION_STRINGENCY=LENIENT"]


@pytest.fixture(scope="module")
def ubam_sam(tmp_path_factory):
    """`ubam_tags.bam` as SAM text."""
    sam = tmp_path_factory.mktemp("ubam") / "ubam_tags.sam"
    sam.write_text(subprocess.run(["samtools", "view", "-h", "--no-PG", str(UBAM)],
                                  capture_output=True, text=True, check=True).stdout)
    return sam


@pytest.mark.parametrize("args", [
    ["STG=CR"],
    ["STG=CR", "QTG=CY"],
    ["STG=CR,UR", "QTG=CY,UY", "SEP=AA"],
    ["STG=CR,UR", "STG=CB"],
    ["STG=CR,UR", "STG=UR", "QTG=CY,UY", "QTG=UY", "SEP=TT", "SEP=GGG"],
    ["STG= UR ", "COMPRESS_OUTPUTS_PER_TAG_GROUP=true"],
    ["STG=CR,UR,", "SEP=-"],
    ["STG=CR", "INTERLEAVE=true"],
    ["STG=CR", "CLIPPING_ATTRIBUTE=XT", "CLIPPING_ACTION=N", "READ2_TRIM=2", "QUALITY=30"],
    ["STG=CR", "INCLUDE_NON_PF_READS=true", "INCLUDE_NON_PRIMARY_ALIGNMENTS=true"],
    ["STG=CR", "CREATE_MD5_FILE=true", "COMPRESS_OUTPUTS_PER_TAG_GROUP=true"],
], ids=lambda a: "_".join(a))
def test_tag_groups(args, tmp_path):
    outputs = (("F", "r.fastq"),) if "INTERLEAVE=true" in args else THREE
    compare_fastq(TOOL, UBAM, [*args, *LENIENT], workdir=tmp_path, outputs=outputs)


def test_sam_text(ubam_sam, tmp_path):
    compare_fastq(TOOL, ubam_sam, ["STG=CR,UR", "QTG=CY,UY", *LENIENT], workdir=tmp_path,
                  outputs=THREE)


@pytest.mark.parametrize("args", [
    ["RG_TAG=ID", "STG=CR"],
    ["RG_TAG=ID", "STG=CR,UR", "QTG=CY,UY", "COMPRESS_OUTPUTS_PER_RG=true"],
    ["RG_TAG=ID", "STG=CB", "INTERLEAVE=true"],
], ids=lambda a: "_".join(a))
def test_output_per_read_group(args, tmp_path):
    compare_fastq(TOOL, UBAM, ["OUTPUT_PER_RG=true", *args, *LENIENT], workdir=tmp_path,
                  outputs=(("OUTPUT_DIR", ""),))


@pytest.mark.parametrize("source,args", [
    (UBAM, ["STG=CR,XX"]),
    (UBAM, ["STG=CRX"]),
    (UBAM, ["STG=CR,,UR"]),
    (UBAM, ["STG=XT"]),
    (UBAM, ["STG=CR", "QTG=XT"]),
    (UBAM, ["STG=CR", "QTG="]),
    (UBAM, ["STG=CR", "STG=UR", "QTG=CY"]),
    (UBAM, ["STG=CR", "STG=UR", "SEP=A"]),
    (UBAM, []),
    (UBAM, ["STG=CR", "OUTPUT_PER_RG=true"]),
    (FIXTURES / "markdup.bam", ["STG=CR"]),
], ids=lambda v: "_".join(v) if isinstance(v, list) else v.name)
def test_error_parity(source, args, tmp_path):
    outputs = (("OUTPUT_DIR", ""),) if "OUTPUT_PER_RG=true" in args else THREE
    compare_fastq(TOOL, source, [*args, *LENIENT], workdir=tmp_path, outputs=outputs,
                  outcome="fail")
