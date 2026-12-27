"""compare_metrics: run Picard and bammetrics on one input and diff the metrics files.

    compare_metrics("CollectInsertSizeMetrics", bam, ["H=/dev/null", "M=0.1"])

Both tools get the same `KEY=VALUE` arguments plus I= and O=, unless `bam_args`
gives bammetrics its own list. The StringHeader lines (command line, date)
are skipped. Everything from `## METRICS CLASS` on must agree:

  * the class name and the column list, in order;
  * the same number of rows, and every cell of every row as the same string.
    Picard prints doubles rounded to 6 places, so the printed text is what
    is compared, with no tolerance;
  * the `## HISTOGRAM` section: its class, its columns and every cell.

  * the whole file after the StringHeader lines, byte for byte. This is what
    checks a file without a METRICS CLASS block (QualityScoreDistribution,
    MeanQualityByCycle): its blank lines, the histogram key class and the
    trailing newlines.

A failure lists each differing column with the row index, the row's key
columns and both values. When Picard writes no file (CollectInsertSizeMetrics
with every orientation under MINIMUM_PCT), bammetrics must write none either.
`output_key` is the option naming the metrics file (`M` for
CollectDuplicateMetrics, which takes no `O`).

`compare_outputs` does the same for a tool that writes several files
(CollectGcBiasMetrics with `S=`, CollectMultipleMetrics with `O=` as a
prefix): every file either side wrote under the work directory must have its
counterpart, and each pair is compared as above.

`compare_bam` is for a tool that writes reads (tier B, "BAM bytes" in
docs/concordance.md): both outputs are read back with `samtools view` and
compared as text. The header lines other than `@PG` must be equal, the `DT`
field of an `@RG` line aside (htsjdk rewrites it in the JVM's time zone). The
`@PG` lines must carry the same `ID` and `PP` in the same order; their `VN`
and `CL` name the program that wrote them. Every record must be equal as
`samtools view` prints it, every field and tag, in file order. The first
differing header line or record is reported with its index. With
`metrics_key` the metrics file is compared as `compare_metrics` compares it.
BAM bytes are never compared: the deflaters differ (docs/concordance.md).
`record_bytes=True` adds the records as bytes after BGZF inflation, which
holds what `samtools view` does not print: the `bin` field and the width of
an integer tag.

`compare_vcf` is the same for a tool that writes a VCF, plain or gzip: the
header lines other than the date and command lines (`VCF_VOLATILE`, plus the
keys in `drop`), in order, and every record line.

Both split text at `\n` only (`text_lines`), and both require the 28-byte
end-of-file block of a BGZF file, a BAM or a bgzip VCF (`missing_bgzf_eof`).

`compare_fastq` is for a tool that writes FASTQ files (SamToFastq,
SamToFastqWithTags, BamToBfq): each side writes into a directory of its own
and every file either side wrote there is compared by its path under that
directory. A file one side wrote and the other did not is a difference. A
name ending `.gz`, `.gzip` or `.bfq` is inflated first (every gzip member),
since zlib-rs deflates other bytes than Java's zlib (tier B); every other
file is compared byte for byte (tier A). The `.md5` of a gzip file holds the
MD5 of the text it inflates to (htsjdk digests above the gzip stream), so it
is compared byte for byte too.
"""
import gzip
import os
import re
import struct
import subprocess
import tempfile
import zlib
from dataclasses import dataclass, field
from pathlib import Path

from cases import BAMMETRICS
from picard_metrics import parse_picard_metrics
from run_picard import picard_env

# Columns that name a row in failure messages when the file has them.
KEY_COLUMNS = ("CATEGORY", "PAIR_ORIENTATION", "SAMPLE", "LIBRARY", "READ_GROUP", "COVARIATE")


def run_picard_tool(tool, bam, out, args, output_key="O"):
    cmd = ["picard", tool, f"I={bam}", f"{output_key}={out}", *args, "VERBOSITY=ERROR", "QUIET=true"]
    subprocess.run(cmd, check=True, env=picard_env(),
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def run_bammetrics_tool(tool, bam, out, args, output_key="O"):
    cmd = [str(BAMMETRICS), tool, f"I={bam}", f"{output_key}={out}", *args]
    subprocess.run(cmd, check=True, capture_output=True, text=True)


STRING_HEADER = b"## htsjdk.samtools.metrics.StringHeader"
STARTED_ON = b"# Started on: "

# (tool, arguments) of each compare_metrics call where neither tool wrote a
# file; conftest prints the count and the list at the end of the session.
NOTHING_WRITTEN = []


def body(path):
    """The file without its StringHeader lines (each `## htsjdk...StringHeader`
    line and the `# ` line after it), as bytes. The dropped lines are checked:
    each starts with `# `, and the last one starts with `# Started on: `, the
    prefix KNOWN_DIFFERENCES.md says both tools print. A file with no
    StringHeader line is returned whole."""
    lines = Path(path).read_bytes().split(b"\n")
    kept, dropped, skip = [], [], False
    for line in lines:
        if skip:
            skip = False
            dropped.append(line)
            continue
        if line == STRING_HEADER:
            skip = True
            continue
        kept.append(line)
    if dropped:
        assert all(line.startswith(b"# ") for line in dropped), (
            f"{path}: a StringHeader line is not followed by a `# ` line: {dropped}")
        assert dropped[-1].startswith(STARTED_ON), (
            f"{path}: the last StringHeader line is {dropped[-1]!r}, not `# Started on: ...`")
    return b"\n".join(kept)


def first_difference(picard, ours):
    """Line number and both lines of the first differing line of two bodies."""
    p, o = picard.split(b"\n"), ours.split(b"\n")
    for i, (a, b) in enumerate(zip(p, o)):
        if a != b:
            return f"line {i + 1}: Picard {a!r}, bammetrics {b!r}"
    return f"line counts: Picard {len(p)}, bammetrics {len(o)}"


def diff_metrics(picard, ours):
    """Parsed Picard and bammetrics files -> list of difference lines (empty when equal)."""
    problems = []
    if picard.metrics_class != ours.metrics_class:
        problems.append(f"class: Picard {picard.metrics_class!r}, bammetrics {ours.metrics_class!r}")
    if picard.columns != ours.columns:
        problems.append(f"columns: Picard {picard.columns}, bammetrics {ours.columns}")
        return problems
    if len(picard.rows) != len(ours.rows):
        problems.append(f"row count: Picard {len(picard.rows)}, bammetrics {len(ours.rows)}")
    for index, (p, o) in enumerate(zip(picard.rows, ours.rows)):
        key = [p.get(c, "") for c in KEY_COLUMNS if c in p]
        for column in picard.columns:
            if p[column] != o[column]:
                problems.append(f"row {index} {key} {column}: Picard {p[column]!r}, bammetrics {o[column]!r}")
    if picard.histogram_class != ours.histogram_class:
        problems.append(f"histogram class: Picard {picard.histogram_class!r}, "
                        f"bammetrics {ours.histogram_class!r}")
    if picard.histogram_columns != ours.histogram_columns:
        problems.append(f"histogram columns: Picard {picard.histogram_columns}, "
                        f"bammetrics {ours.histogram_columns}")
        return problems
    for key in picard.histogram.keys() | ours.histogram.keys():
        p, o = picard.histogram.get(key), ours.histogram.get(key)
        if p is None or o is None:
            problems.append(f"histogram key {key}: only in {'bammetrics' if p is None else 'Picard'}")
            continue
        for column in picard.histogram_columns[1:]:
            if p[column] != o[column]:
                problems.append(f"histogram key {key} {column}: Picard {p[column]!r}, "
                                f"bammetrics {o[column]!r}")
    return problems


def compare_metrics(tool, bam, picard_args=(), bam_args=None, workdir=None, expect_file=False,
                    seen=None, output_key="O"):
    """Run both tools on `bam` and assert the metrics files agree. Returns the
    number of cells compared (metrics cells plus histogram cells). With
    `expect_file`, both tools writing no file is a failure, so a case that
    should compare cells cannot pass with nothing compared. Without it, such a
    case returns 0 and is added to `NOTHING_WRITTEN`, which the session
    summary counts and lists. A `seen` list receives the parsed Picard file."""
    bam_args = picard_args if bam_args is None else bam_args
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        picard_out, ours_out = Path(tmp, "picard.txt"), Path(tmp, "bammetrics.txt")
        run_picard_tool(tool, bam, picard_out, list(picard_args), output_key)
        run_bammetrics_tool(tool, bam, ours_out, list(bam_args), output_key)
        assert picard_out.exists() == ours_out.exists(), (
            f"{tool}: Picard {'wrote' if picard_out.exists() else 'wrote no'} file, "
            f"bammetrics {'wrote' if ours_out.exists() else 'wrote no'} file")
        if not picard_out.exists():
            assert not expect_file, f"{tool}: neither tool wrote a file, nothing was compared"
            NOTHING_WRITTEN.append((tool, " ".join(map(str, picard_args))))
            return 0
        picard, ours = parse_picard_metrics(picard_out), parse_picard_metrics(ours_out)
        picard_body, ours_body = body(picard_out), body(ours_out)
    problems = diff_metrics(picard, ours)
    if not problems and picard_body != ours_body:
        problems.append("file after the header lines differs: "
                        + first_difference(picard_body, ours_body))
    assert not problems, f"{tool} {' '.join(picard_args)}:\n  " + "\n  ".join(problems[:40])
    if seen is not None:
        seen.append(picard)
    return (len(picard.rows) * len(picard.columns)
            + len(picard.histogram) * len(picard.histogram_columns))


def compare_prefixed(tool, picard_args, bam_args=None, workdir=None, seen=None):
    """Run both tools with the given arguments plus `O=<dir>/picard` or `O=<dir>/bammetrics`,
    a prefix the tool extends with its own file names (CollectVariantCallingMetrics,
    GenotypeConcordance, AccumulateVariantCallingMetrics), and compare every file written
    as compare_outputs does. The arguments name the inputs themselves (`I=`, `TV=`),
    because these tools do not all take `INPUT`. Returns the cells compared; `seen`
    receives `(suffix, parsed)` per Picard file."""
    bam_args = picard_args if bam_args is None else bam_args
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        tmp = Path(tmp)
        subprocess.run(["picard", tool, *picard_args, f"O={tmp / 'picard'}", "VERBOSITY=ERROR",
                        "QUIET=true"], check=True, env=picard_env(),
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run([str(BAMMETRICS), tool, *bam_args, f"O={tmp / 'bammetrics'}"],
                       check=True, capture_output=True, text=True)
        return compare_written(tool, tmp, " ".join(picard_args), seen)


def compare_written(tool, tmp, label, seen=None):
    """Compare every `picard*` file under `tmp` with its `bammetrics*` counterpart."""
    picard_files = {p.name[len("picard"):]: p for p in tmp.glob("picard*")}
    ours_files = {p.name[len("bammetrics"):]: p for p in tmp.glob("bammetrics*")}
    assert set(picard_files) == set(ours_files), (
        f"{tool}: Picard wrote {sorted(picard_files)}, bammetrics {sorted(ours_files)}")
    assert picard_files, f"{tool}: neither tool wrote a file"
    cells = 0
    for suffix in sorted(picard_files):
        picard = parse_picard_metrics(picard_files[suffix])
        ours = parse_picard_metrics(ours_files[suffix])
        problems = diff_metrics(picard, ours)
        picard_body, ours_body = body(picard_files[suffix]), body(ours_files[suffix])
        if not problems and picard_body != ours_body:
            problems.append("file after the header lines differs: "
                            + first_difference(picard_body, ours_body))
        assert not problems, (f"{tool} {label} file {suffix!r}:\n  " + "\n  ".join(problems[:40]))
        if seen is not None:
            seen.append((suffix, picard))
        cells += (len(picard.rows) * len(picard.columns)
                  + len(picard.histogram) * len(picard.histogram_columns))
    return cells


def compare_outputs(tool, bam, picard_args=(), outputs=(("O", ""),), workdir=None, seen=None,
                    bam_args=None):
    """Run both tools with each `(option, suffix)` of `outputs` set to
    `<side><suffix>` in a fresh directory (`("O", "")` makes `O=<dir>/picard`,
    which CollectMultipleMetrics takes as a prefix), then compare every file
    Picard wrote with bammetrics' file of the same suffix. Returns the cells
    compared over every file. A file on one side only is a failure, as is
    nothing written by either side. A `seen` list receives `(suffix, parsed)`
    per Picard file."""
    bam_args = picard_args if bam_args is None else bam_args
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        tmp = Path(tmp)
        picard_cmd = [f"{option}={tmp / ('picard' + suffix)}" for option, suffix in outputs]
        ours_cmd = [f"{option}={tmp / ('bammetrics' + suffix)}" for option, suffix in outputs]
        subprocess.run(["picard", tool, f"I={bam}", *picard_cmd, *picard_args, "VERBOSITY=ERROR",
                        "QUIET=true"], check=True, env=picard_env(),
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run([str(BAMMETRICS), tool, f"I={bam}", *ours_cmd, *bam_args],
                       check=True, capture_output=True, text=True)
        return compare_written(tool, tmp, " ".join(picard_args), seen)


# --- tools that write reads or variants --------------------------------------------

@dataclass
class Written:
    """What Picard wrote in one `compare_bam` or `compare_vcf` case. `outcome`
    is "equal", or "fail" when both tools failed. `header` and `records` are
    Picard's lines, `metrics` its parsed metrics file (None without one) and
    `cells` the metrics cells compared."""
    outcome: str
    header: list
    records: list
    metrics: object = None
    cells: int = 0


def text_lines(data):
    """The lines of `data`, one character per byte, split at `\n` only.
    `str.splitlines` also splits at `\r`, `\x0b`, `\x0c`, `\x1c` to `\x1e` and
    `\x85`, which a tag value or an INFO field may hold: it would cut one
    record in two and drop the byte, so two files differing in that byte
    would compare equal."""
    lines = data.decode("latin-1").split("\n")
    return lines[:-1] if lines[-1] == "" else lines


# The empty BGZF block that ends a BAM or a bgzip file (SAM specification 4.1.2).
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def missing_bgzf_eof(who, path):
    """One problem line when the BGZF file at `path` does not end with the
    end-of-file block, empty otherwise and for a file that is not BGZF (SAM,
    CRAM, plain VCF, plain gzip). `samtools view` exits 0 without the block
    and `gzip.decompress` does not look for it, so a file cut at a block
    boundary, or one whose writer never finished, reads as whole."""
    with open(path, "rb") as handle:
        head = handle.read(14)
        if head[:4] != BGZF_EOF[:4] or head[12:14] != b"BC":
            return []
        size = handle.seek(0, os.SEEK_END)
        handle.seek(max(0, size - len(BGZF_EOF)))
        if handle.read() == BGZF_EOF:
            return []
    return [f"{who} {Path(path).suffix or 'file'}: no BGZF end-of-file block (a cut file, or a "
            "writer that never finished)"]


def missing_eofs(picard_path, ours_path):
    return missing_bgzf_eof("Picard", picard_path) + missing_bgzf_eof("bammetrics", ours_path)


def sam_view(path, header=False, reference=None):
    """`samtools view` lines of a BAM, SAM or CRAM, one character per byte
    (htsjdk writes text from the command line one byte per character, so it
    need not be UTF-8)."""
    args = ["samtools", "view", "--no-PG", *(["-H"] if header else []),
            *(["-T", str(reference)] if reference else []), str(path)]
    return text_lines(subprocess.run(args, check=True, capture_output=True).stdout)


def bam_header_lines(lines):
    """The header lines other than @PG, the DT field cut from @RG lines."""
    kept = []
    for line in lines:
        if line.startswith("@PG"):
            continue
        if line.startswith("@RG"):
            line = "\t".join(f for f in line.split("\t") if not f.startswith("DT:"))
        kept.append(line)
    return kept


def bam_programs(lines):
    """The ID and PP of each @PG line."""
    out = []
    for line in lines:
        if line.startswith("@PG"):
            fields = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
            out.append((fields.get("ID"), fields.get("PP")))
    return out


def first_line_difference(what, picard, ours):
    """One problem line naming the first differing line of two line lists by
    its index (from 0), or the two counts when one list is a prefix of the
    other. Empty when the lists are equal."""
    if picard == ours:
        return []
    for index, (p, o) in enumerate(zip(picard, ours)):
        if p != o:
            return [f"{what} {index}:\n    Picard     {p}\n    bammetrics {o}"]
    return [f"{what} counts: Picard {len(picard)}, bammetrics {len(ours)}"]


def diff_sam_lines(picard_header, picard_records, ours_header, ours_records):
    """Difference lines between two files as `samtools view` printed them."""
    problems = first_line_difference("header line (@PG lines and @RG DT aside)",
                                     bam_header_lines(picard_header), bam_header_lines(ours_header))
    if bam_programs(picard_header) != bam_programs(ours_header):
        problems.append(f"@PG IDs and PP: Picard {bam_programs(picard_header)}, "
                        f"bammetrics {bam_programs(ours_header)}")
    return problems + first_line_difference("record", picard_records, ours_records)


def diff_bam(picard_bam, ours_bam, reference=None):
    """Difference lines between two BAM, SAM or CRAM files, empty when they
    hold the same header (by the rules of the module doc) and records, and
    each BAM ends with the BGZF end-of-file block."""
    return missing_eofs(picard_bam, ours_bam) + diff_sam_lines(
        sam_view(picard_bam, True, reference), sam_view(picard_bam, False, reference),
        sam_view(ours_bam, True, reference), sam_view(ours_bam, False, reference))


# Where each fixed field of a BAM record starts, to name a differing byte.
BAM_FIELDS = ((0, "refID"), (4, "pos"), (8, "l_read_name"), (9, "mapq"), (10, "bin"),
              (12, "n_cigar_op"), (14, "flag"), (16, "l_seq"), (20, "next_refID"),
              (24, "next_pos"), (28, "tlen"), (32, "read name, CIGAR, bases, qualities or tags"))


def bam_records(path):
    """The records of a BAM as bytes after BGZF inflation, in file order,
    each without its `block_size`."""
    data = gzip.decompress(Path(path).read_bytes())
    if data[:4] != b"BAM\x01":
        raise ValueError(f"{path}: not a BAM")
    at = 8 + struct.unpack_from("<i", data, 4)[0]
    references = struct.unpack_from("<i", data, at)[0]
    at += 4
    for _ in range(references):
        at += 8 + struct.unpack_from("<i", data, at)[0]
    records = []
    while at < len(data):
        size = struct.unpack_from("<i", data, at)[0]
        records.append(data[at + 4:at + 4 + size])
        at += 4 + size
    return records


def diff_bam_bytes(picard_bam, ours_bam):
    """One difference line for the first record whose bytes differ after
    BGZF inflation, naming the field of the first differing byte. Empty when
    every record is byte for byte the same and both files end with the BGZF
    end-of-file block."""
    problems = missing_eofs(picard_bam, ours_bam)
    if problems:
        return problems
    picard, ours = bam_records(picard_bam), bam_records(ours_bam)
    for index, (p, o) in enumerate(zip(picard, ours)):
        if p != o:
            offset = next((i for i, (a, b) in enumerate(zip(p, o)) if a != b), min(len(p), len(o)))
            name = [n for start, n in BAM_FIELDS if start <= offset][-1]
            return [f"record {index}: bytes differ at offset {offset} ({name}): "
                    f"Picard {p[offset:offset + 4].hex()}, bammetrics {o[offset:offset + 4].hex()}"]
    if len(picard) != len(ours):
        return [f"record counts: Picard {len(picard)}, bammetrics {len(ours)}"]
    return []


# A VCF header line whose key says when or how the file was written:
# `##fileDate=`, `##GATKCommandLine=`, `##bcftools_viewCommand=`.
VCF_VOLATILE = re.compile(r"##(fileDate|[^=]*command(line)?)=", re.IGNORECASE)


def vcf_lines(path):
    """The lines of a VCF, plain, gzip or bgzip (by the gzip magic)."""
    data = Path(path).read_bytes()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return text_lines(data)


def vcf_header_lines(lines, drop=()):
    """The `#` lines other than the date and command lines and the lines
    whose key (the text between `##` and `=`) is in `drop`."""
    dropped = tuple(f"##{key}=" for key in drop)
    return [line for line in lines if line.startswith("#")
            and not VCF_VOLATILE.match(line) and not line.startswith(dropped)]


def vcf_records(lines):
    return [line for line in lines if not line.startswith("#")]


def diff_vcf(picard_vcf, ours_vcf, drop=()):
    """Difference lines between two VCFs, empty when the compared header
    lines and every record line are equal, in file order, and each bgzip
    file ends with the BGZF end-of-file block."""
    picard, ours = vcf_lines(picard_vcf), vcf_lines(ours_vcf)
    problems = missing_eofs(picard_vcf, ours_vcf)
    problems += first_line_difference("header line (date and command lines aside)",
                                      vcf_header_lines(picard, drop), vcf_header_lines(ours, drop))
    return problems + first_line_difference("record", vcf_records(picard), vcf_records(ours))


def run_both(tool, inputs, picard_args, bam_args, tmp, suffix, input_key, output_key, metrics_key):
    """Run Picard and bammetrics into `tmp`. Returns, per side, the finished
    process, the output path and the metrics path (None without
    `metrics_key`)."""
    sides = {}
    for side, cmd, args, quiet in (("picard", ["picard"], picard_args, ["VERBOSITY=ERROR", "QUIET=true"]),
                                   ("bammetrics", [str(BAMMETRICS)], bam_args, [])):
        out = tmp / f"{side}{suffix}"
        metrics = tmp / f"{side}.txt" if metrics_key else None
        files = [f"{output_key}={out}", *([f"{metrics_key}={metrics}"] if metrics_key else [])]
        done = subprocess.run([*cmd, tool, *(f"{input_key}={i}" for i in inputs), *files, *args, *quiet],
                              env=picard_env() if side == "picard" else None,
                              capture_output=True, text=True)
        sides[side] = (done, out, metrics)
    return sides


def both_failed(what, picard, ours, outcome):
    """True when the case ends as "both fail": Picard failed and `outcome`
    allows it ("fail", or "same", where Picard decides). Asserts bammetrics
    failed too and left no output, and that neither wrote a metrics file."""
    (picard_done, _, picard_metrics), (ours_done, ours_out, ours_metrics) = picard, ours
    picard_failed = picard_done.returncode != 0
    if outcome == "fail" or (outcome == "same" and picard_failed):
        assert picard_failed, f"{what}: Picard succeeded"
        assert ours_done.returncode != 0, f"{what}: Picard failed, bammetrics succeeded"
        assert not ours_out.exists(), f"{what}: bammetrics failed and left {ours_out.name}"
        assert not any(m is not None and m.exists() for m in (picard_metrics, ours_metrics)), (
            f"{what}: metrics written")
        return True
    assert not picard_failed, f"{what}: Picard failed:\n{picard_done.stderr[-2000:]}"
    assert ours_done.returncode == 0, f"{what}: bammetrics failed: {ours_done.stderr}"
    return False


def diff_metrics_files(picard_txt, ours_txt):
    """The parsed Picard file, the difference lines and the cells compared."""
    picard, ours = parse_picard_metrics(picard_txt), parse_picard_metrics(ours_txt)
    problems = diff_metrics(picard, ours)
    picard_body, ours_body = body(picard_txt), body(ours_txt)
    if not problems and picard_body != ours_body:
        problems.append("metrics file after the header lines differs: "
                        + first_difference(picard_body, ours_body))
    cells = (len(picard.rows) * len(picard.columns)
             + len(picard.histogram) * len(picard.histogram_columns))
    return picard, problems, cells


def as_list(inputs):
    return [inputs] if isinstance(inputs, (str, Path)) else list(inputs)


def compare_bam(tool, inputs, picard_args=(), bam_args=None, workdir=None, outcome="equal",
                input_key="I", output_key="O", metrics_key=None, suffix=".bam", reference=None,
                label=None, record_bytes=False):
    """Run both tools on `inputs` (one path or several, each as `I=`) with
    `O=<dir>/<side><suffix>` and assert the files hold the same reads.

    `outcome` "equal": both succeed and the outputs agree by the rules of the
    module doc; "fail": both fail, bammetrics leaves no output and neither
    writes a metrics file; "same": either of the two, decided by Picard.
    `metrics_key` names a metrics file option (`M` for MarkDuplicates),
    compared as `compare_metrics` compares it. `suffix` picks the format
    (`.bam`, `.sam`, `.cram`), and `reference` is the FASTA `samtools view`
    needs to read a CRAM back. `record_bytes` also requires every record of a
    BAM output to be equal as bytes after inflation. Returns a `Written`."""
    inputs, picard_args = as_list(inputs), list(picard_args)
    bam_args = picard_args if bam_args is None else list(bam_args)
    what = f"{tool} {label if label is not None else ' '.join(picard_args)}"
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        sides = run_both(tool, inputs, picard_args, bam_args, Path(tmp), suffix, input_key,
                         output_key, metrics_key)
        if both_failed(what, sides["picard"], sides["bammetrics"], outcome):
            return Written("fail", [], [])
        (_, picard_out, picard_txt), (_, ours_out, ours_txt) = sides["picard"], sides["bammetrics"]
        metrics, problems, cells = (diff_metrics_files(picard_txt, ours_txt) if metrics_key
                                    else (None, [], 0))
        header, records = sam_view(picard_out, True, reference), sam_view(picard_out, False, reference)
        problems += missing_eofs(picard_out, ours_out)
        problems += diff_sam_lines(header, records, sam_view(ours_out, True, reference),
                                   sam_view(ours_out, False, reference))
        if record_bytes and not problems:
            problems += diff_bam_bytes(picard_out, ours_out)
    assert not problems, f"{what}:\n  " + "\n  ".join(problems[:20])
    return Written("equal", header, records, metrics, cells)


def compare_vcf(tool, inputs, picard_args=(), bam_args=None, workdir=None, outcome="equal",
                input_key="I", output_key="O", suffix=".vcf", drop=(), label=None):
    """Run both tools on `inputs` with `O=<dir>/<side><suffix>` and assert the
    VCFs agree: the header lines other than the date and command lines and
    the lines keyed by `drop` (the lines a Picard writer adds that name the
    run, per tool), then every record line. `outcome` as in `compare_bam`.
    Returns a `Written` with Picard's header and record lines."""
    inputs, picard_args = as_list(inputs), list(picard_args)
    bam_args = picard_args if bam_args is None else list(bam_args)
    what = f"{tool} {label if label is not None else ' '.join(picard_args)}"
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        sides = run_both(tool, inputs, picard_args, bam_args, Path(tmp), suffix, input_key,
                         output_key, None)
        if both_failed(what, sides["picard"], sides["bammetrics"], outcome):
            return Written("fail", [], [])
        picard_out, ours_out = sides["picard"][1], sides["bammetrics"][1]
        problems = diff_vcf(picard_out, ours_out, drop)
        lines = vcf_lines(picard_out)
    assert not problems, f"{what}:\n  " + "\n  ".join(problems[:20])
    return Written("equal", vcf_header_lines(lines, drop), vcf_records(lines))


FASTQ_GZIP_SUFFIXES = (".gz", ".gzip", ".bfq")


def fastq_bytes(path):
    """The bytes of a FASTQ output as compared: inflated for a gzip name."""
    data = path.read_bytes()
    if path.name.endswith(FASTQ_GZIP_SUFFIXES):
        return gzip.decompress(data)
    return data


def written_files(directory):
    """The files under `directory`, by their path relative to it."""
    return {p.relative_to(directory).as_posix(): p for p in sorted(directory.rglob("*")) if p.is_file()}


def diff_fastq_dirs(picard_dir, ours_dir):
    """The differences between the files two tools wrote into their directories."""
    picard, ours = written_files(picard_dir), written_files(ours_dir)
    problems = [f"{name}: written by {who} only"
                for who, mine, theirs in (("Picard", picard, ours), ("bammetrics", ours, picard))
                for name in mine if name not in theirs]
    for name in sorted(set(picard) & set(ours)):
        try:
            a, b = fastq_bytes(picard[name]), fastq_bytes(ours[name])
        except (OSError, EOFError, zlib.error) as error:
            problems.append(f"{name}: not gzip as its name says: {error}")
            continue
        if a != b:
            problems.append(f"{name}: " + first_difference(a, b))
    return problems


def compare_fastq(tool, inputs, picard_args=(), bam_args=None, workdir=None, outcome="equal",
                  outputs=(("F", "r.fastq"),), input_key="I", label=None):
    """Run both tools on `inputs` (each as `I=`) with each `(KEY, NAME)` of
    `outputs` as `KEY=<dir>/<side>/NAME` (an empty NAME is the directory
    itself, for `OUTPUT_DIR` or `ANALYSIS_DIR`), then compare every file each
    side wrote there as the module doc says. `outcome` as in `compare_bam`;
    for "fail" bammetrics must leave its directory empty. Returns a `Written`
    whose `records` are the names of the files Picard wrote."""
    inputs, picard_args = as_list(inputs), list(picard_args)
    bam_args = picard_args if bam_args is None else list(bam_args)
    what = f"{tool} {label if label is not None else ' '.join(picard_args)}"
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        dirs, done = {}, {}
        for side, cmd, args, quiet in (("picard", ["picard"], picard_args, ["VERBOSITY=ERROR", "QUIET=true"]),
                                       ("bammetrics", [str(BAMMETRICS)], bam_args, [])):
            dirs[side] = Path(tmp) / side
            dirs[side].mkdir()
            files = [f"{key}={dirs[side] / name}" if name else f"{key}={dirs[side]}"
                     for key, name in outputs]
            done[side] = subprocess.run([*cmd, tool, *(f"{input_key}={i}" for i in inputs), *files,
                                         *args, *quiet],
                                        env=picard_env() if side == "picard" else None,
                                        capture_output=True, text=True)
        picard_failed = done["picard"].returncode != 0
        if outcome == "fail" or (outcome == "same" and picard_failed):
            assert picard_failed, f"{what}: Picard succeeded"
            assert done["bammetrics"].returncode != 0, f"{what}: Picard failed, bammetrics succeeded"
            left = sorted(written_files(dirs["bammetrics"]))
            assert not left, f"{what}: bammetrics failed and left {left}"
            return Written("fail", [], [])
        assert not picard_failed, f"{what}: Picard failed:\n{done['picard'].stderr[-2000:]}"
        assert done["bammetrics"].returncode == 0, f"{what}: bammetrics failed: {done['bammetrics'].stderr}"
        problems = diff_fastq_dirs(dirs["picard"], dirs["bammetrics"])
        names = sorted(written_files(dirs["picard"]))
    assert not problems, f"{what}:\n  " + "\n  ".join(problems[:20])
    return Written("equal", [], names)


def idx_header(data):
    """The fields of a tribble .idx header (htsjdk AbstractIndex.writeHeader) and the
    offset where the URI, size and time end: magic, type, version, URI, size, time."""
    if data[:4] != b"TIDX":
        raise ValueError("not a tribble index: no TIDX magic")
    end = data.index(b"\0", 12)
    size, time = struct.unpack_from("<qq", data, end + 1)
    kind, version = struct.unpack_from("<ii", data, 4)
    return {"type": kind, "version": version, "uri": data[12:end].decode("latin-1"),
            "size": size, "time": time, "rest": end + 17}


def compare_idx(picard_idx, ours_idx):
    """The tribble .idx of each side with its URI, file size and time masked (they name
    each side's own file), every other byte equal. Returns the problems, and checks the
    size and URI ours names are its own VCF's."""
    picard_bytes, ours_bytes = Path(picard_idx).read_bytes(), Path(ours_idx).read_bytes()
    problems = []
    try:
        p, o = idx_header(picard_bytes), idx_header(ours_bytes)
    except ValueError as error:
        return [f"{ours_idx}: {error}"]
    vcf = Path(str(ours_idx)[:-len(".idx")])
    if o["size"] != vcf.stat().st_size:
        problems.append(f"size {o['size']} is not the VCF's {vcf.stat().st_size}")
    if o["uri"] != vcf.resolve().as_uri() and o["uri"] != vcf.absolute().as_uri():
        problems.append(f"URI {o['uri']} is not the VCF's")
    if (p["type"], p["version"]) != (o["type"], o["version"]):
        problems.append(f"type and version {o['type']}, {o['version']}: Picard's are "
                        f"{p['type']}, {p['version']}")
    if picard_bytes[p["rest"]:] != ours_bytes[o["rest"]:]:
        a, b = picard_bytes[p["rest"]:], ours_bytes[o["rest"]:]
        at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        problems.append(f"the index differs after the header at byte {at} "
                        f"(Picard {len(a)} bytes, ours {len(b)})")
    return problems


# --- tier C: numeric columns equal at the 6th digit --------------------------------

@dataclass
class TierC:
    """Cell counts of `compare_metrics_tier_c`: cells equal as printed, Doubles one
    unit apart in the last printed digit (`near_cells`: row key, column, Picard's text,
    bammetrics' text), and cells that differ more (`bad_cells`, same shape; an empty
    list is a pass). `problems` holds structure differences (class, columns, row
    counts, row order)."""
    exact_cells: int = 0
    near_cells: list = field(default_factory=list)
    bad_cells: list = field(default_factory=list)
    problems: list = field(default_factory=list)


_DOUBLE_TEXT = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?")
_INTEGER_TEXT = re.compile(r"-?\d+")


def tier_c_cell(picard, ours):
    """"exact", "near" or "bad" for one printed cell. Strings, integers and `?` must
    be equal. A Double (a printed fraction on either side) is "near" when the two
    values are one unit of the 6th fraction digit apart, the last digit Picard prints."""
    if picard == ours:
        return "exact"
    if _INTEGER_TEXT.fullmatch(picard) and _INTEGER_TEXT.fullmatch(ours):
        return "bad"
    if not ((_DOUBLE_TEXT.fullmatch(picard) or _INTEGER_TEXT.fullmatch(picard))
            and (_DOUBLE_TEXT.fullmatch(ours) or _INTEGER_TEXT.fullmatch(ours))):
        return "bad"
    return "near" if abs(float(picard) - float(ours)) <= 1.5e-6 else "bad"


def compare_metrics_tier_c(picard_path, ours_path, key_columns):
    """Two Picard-format metrics files cell by cell under the tier C rule (R24): class,
    columns, row count and row order equal; strings and integers equal; Doubles equal as
    printed or one unit apart in the last printed digit. Rows are named by the values of
    `key_columns`. Returns `TierC`."""
    picard, ours = parse_picard_metrics(picard_path), parse_picard_metrics(ours_path)
    result = TierC()
    if picard.metrics_class != ours.metrics_class:
        result.problems.append(f"class: Picard {picard.metrics_class!r}, "
                               f"bammetrics {ours.metrics_class!r}")
    if picard.columns != ours.columns:
        result.problems.append(f"columns: Picard {picard.columns}, bammetrics {ours.columns}")
        return result
    if len(picard.rows) != len(ours.rows):
        result.problems.append(f"row count: Picard {len(picard.rows)}, "
                               f"bammetrics {len(ours.rows)}")
        return result
    for p, o in zip(picard.rows, ours.rows):
        key = tuple(p.get(c, "") for c in key_columns)
        if key != tuple(o.get(c, "") for c in key_columns):
            result.problems.append(f"row order: Picard row {key}, "
                                   f"bammetrics row {tuple(o.get(c, '') for c in key_columns)}")
            continue
        for column in picard.columns:
            verdict = tier_c_cell(p[column], o[column])
            if verdict == "exact":
                result.exact_cells += 1
            elif verdict == "near":
                result.near_cells.append((key, column, p[column], o[column]))
            else:
                result.bad_cells.append((key, column, p[column], o[column]))
    return result


# --- tier C of the crosscheck family (wave W27): NUM_THREADS above 1 --------------------

def tier_c_cell_relative(picard, ours, rel=1e-5, floor=1.5e-6):
    """"exact", "near" or "differ" for one printed cell under the R27 rule for
    `NUM_THREADS` above 1: strings, enums, integers and `?` must be equal; two numbers
    are "near" within `rel` of the larger, or within `floor` (one unit of the 6th printed
    digit, which a LOD near 0 needs, since a relative bound there is printing noise)."""
    if picard == ours:
        return "exact"
    if _INTEGER_TEXT.fullmatch(picard) and _INTEGER_TEXT.fullmatch(ours):
        return "differ"
    numeric = [t for t in (picard, ours)
               if _DOUBLE_TEXT.fullmatch(t) or _INTEGER_TEXT.fullmatch(t)]
    if len(numeric) < 2:
        return "differ"
    a, b = float(picard), float(ours)
    return "near" if abs(a - b) <= max(rel * max(abs(a), abs(b)), floor) else "differ"


def matrix_rule(picard, ours):
    """`tier_c_cell_relative` for a matrix cell, printed with 4 fraction digits: the floor is
    one unit of the 4th digit."""
    return tier_c_cell_relative(picard, ours, floor=1.5e-4)


def _tier_c_rows(result, key, p, o, columns, rule):
    for column in columns:
        verdict = rule(p[column], o[column])
        if verdict == "exact":
            result.exact_cells += 1
        elif verdict == "near":
            result.near_cells.append((key, column, p[column], o[column]))
        else:
            result.bad_cells.append((key, column, p[column], o[column]))


def compare_crosscheck_tier_c(picard_path, ours_path, by_key, rule):
    """Two crosscheck metrics files cell by cell under `rule` (`tier_c_cell` or
    `tier_c_cell_relative`): class, columns and row count equal. `by_key` False: the rows
    are in the same order (NUM_THREADS 1); True: rows are matched on
    (LEFT_GROUP_VALUE, RIGHT_GROUP_VALUE), the order of rows being Picard's thread timing.
    Returns `TierC`."""
    picard, ours = parse_picard_metrics(picard_path), parse_picard_metrics(ours_path)
    result = TierC()
    if picard.metrics_class != ours.metrics_class:
        result.problems.append(f"class: Picard {picard.metrics_class!r}, "
                               f"bammetrics {ours.metrics_class!r}")
    if picard.columns != ours.columns:
        result.problems.append(f"columns: Picard {picard.columns}, bammetrics {ours.columns}")
        return result
    if len(picard.rows) != len(ours.rows):
        result.problems.append(f"row count: Picard {len(picard.rows)}, "
                               f"bammetrics {len(ours.rows)}")
        return result
    keys = ("LEFT_GROUP_VALUE", "RIGHT_GROUP_VALUE")
    key_of = lambda row: tuple(row.get(c, "") for c in keys)  # noqa: E731
    if not by_key:
        for p, o in zip(picard.rows, ours.rows):
            if key_of(p) != key_of(o):
                result.problems.append(f"row order: Picard row {key_of(p)}, "
                                       f"bammetrics row {key_of(o)}")
                continue
            _tier_c_rows(result, key_of(p), p, o, picard.columns, rule)
        return result
    waiting = {}
    for o in ours.rows:
        waiting.setdefault(key_of(o), []).append(o)
    for p in picard.rows:
        found = waiting.get(key_of(p))
        if not found:
            result.problems.append(f"row {key_of(p)} is in Picard's file only")
            continue
        _tier_c_rows(result, key_of(p), p, found.pop(0), picard.columns, rule)
    for key, left in waiting.items():
        if left:
            result.problems.append(f"row {key} is in bammetrics' file only")
    return result


def compare_matrix(picard_path, ours_path, rule, ordered=True):
    """Two `MATRIX_OUTPUT` files (a header row of group names, then one row per group)
    cell by cell under `rule`. `ordered` False matches rows and columns by their names."""
    def read(path):
        lines = [l.split("\t") for l in Path(path).read_text().splitlines() if l]
        return lines[0] if lines else [], lines[1:]
    result = TierC()
    (ph, pr), (oh, orows) = read(picard_path), read(ours_path)
    if ordered and (ph != oh or [r[0] for r in pr] != [r[0] for r in orows]):
        result.problems.append(f"row order: Picard columns {ph[1:4]}..., bammetrics {oh[1:4]}...")
        return result
    if sorted(ph) != sorted(oh) or sorted(r[0] for r in pr) != sorted(r[0] for r in orows):
        result.problems.append(f"groups: Picard {len(pr)} rows, bammetrics {len(orows)}")
        return result
    ours_cell = {(r[0], c): v for r in orows for c, v in zip(oh[1:], r[1:])}
    for r in pr:
        for c, v in zip(ph[1:], r[1:]):
            mine = ours_cell[(r[0], c)]
            verdict = rule(v, mine)
            if verdict == "exact":
                result.exact_cells += 1
            elif verdict == "near":
                result.near_cells.append(((r[0], c), "matrix", v, mine))
            else:
                result.bad_cells.append(((r[0], c), "matrix", v, mine))
    return result


def compare_fingerprint_vcf(picard_path, ours_path, drop=("fileDate",)):
    """Assert two fingerprint VCFs (ExtractFingerprint, IdentifyContaminant) are equal: every
    header line but the date and command lines and the keys in `drop`, and every record line
    (docs/07 W28: `##fileDate` is the one header line that differs)."""
    problems = diff_vcf(picard_path, ours_path, drop=drop)
    assert not problems, "\n  ".join(problems[:20])


def lowest_pl_genotypes(vcf_path):
    """{(contig, position): alternate-allele count} of the lowest `PL` of the one sample of a
    fingerprint VCF, over the records that hold a read (`DP` over 0). The `PL` order is the
    VCF's (REF/REF, REF/ALT, ALT/ALT), so the index is the count of ALT alleles; the first
    lowest value wins a tie."""
    found = {}
    for line in vcf_records(vcf_lines(vcf_path)):
        fields = line.split("\t")
        keys, values = fields[8].split(":"), fields[9].split(":")
        cell = dict(zip(keys, values))
        if int(cell.get("DP", "0")) <= 0:
            continue
        pls = [int(p) for p in cell["PL"].split(",")]
        found[(fields[0], int(fields[1]))] = pls.index(min(pls))
    return found
