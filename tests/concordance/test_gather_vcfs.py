"""GatherVcfs against Picard 3.5.0 (tier B).

Inputs: gather_vcfs_inputs.py (calls3 cut by contig, the 200,000-record shards, damaged
and edited shards, list files) and two shards Picard writes (header and records in one
BGZF block).

- Equal: compare_vcf's rule with the header rule of vcf_headers.json on every output (a
  .vcf.gz inflated). A block copy keeps every BGZF block of Picard's file but the one per
  later input that htsjdk deflates again: that block holds zlib-rs bytes and inflates to
  Picard's. A plain output's .idx equals Picard's with its URI, size and time masked; a
  .vcf.gz output's .tbi answers every tabix query as Picard's does.
- Fail: both tools fail, and bammetrics leaves no output and no index.
- bammetrics alone: the block-copy note, an earlier OUTPUT kept on a failure, an OUTPUT
  that is an input refused, a BCF 2.2 refused with htsjdk's sentence.
"""
import shutil
import subprocess
import zlib
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import compare_idx, vcf_lines
from conftest import RESULTS
from gather_vcfs_inputs import EOF_BLOCK, build
from run_picard import picard_env
from test_vcf_writer import contigs_of, tabix_regions
from vcf_tool_cases import compare_files


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    root = tmp_path_factory.mktemp("gather_vcfs")
    files = build(root)
    # Shards as Picard writes them: header and records in one block.
    for contig in ("c1", "c2"):
        out = root / f"pw_{contig}.vcf.gz"
        done = run("picard", [f"I={root / f'{contig}.vcf'}", f"O={out}", "CREATE_INDEX=false"])
        assert done.returncode == 0, done.stderr[-800:]
        files[out.name] = out
    return root


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", "GatherVcfs", *args, "QUIET=true", "VERBOSITY=ERROR"],
                              env=picard_env(), capture_output=True, text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), "GatherVcfs", *args], capture_output=True, text=True,
                          cwd=cwd)


def blocks(path):
    """The raw BGZF blocks of `path`."""
    data = Path(path).read_bytes()
    out, at = [], 0
    while at < len(data):
        size = int.from_bytes(data[at + 16:at + 18], "little") + 1
        out.append(data[at:at + size])
        at += size
    return out


def inflate(block):
    return zlib.decompress(block[18:-8], -15)


def block_problems(picard_out, ours_out):
    """A block copy: the same block count, each block equal or (a block deflated again)
    the same inflated bytes."""
    a, b = blocks(picard_out), blocks(ours_out)
    if len(a) != len(b):
        return [f"{len(b)} BGZF blocks, Picard {len(a)}"], 0
    problems = []
    redeflated = 0
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            redeflated += 1
            if inflate(x) != inflate(y):
                problems.append(f"block {i} inflates to other bytes")
    return problems, redeflated


def gather(tmp, inputs, args=(), suffix=".vcf", outcome="equal", cwd=None, ours_args=None):
    """Run both tools; compare as the module doc says. Returns the outputs."""
    outs = {}
    done = {}
    for side in ("picard", "ours"):
        out = tmp / f"{side}{suffix}"
        given = list(args) if side == "picard" or ours_args is None else list(ours_args)
        done[side] = run(side, [*(f"I={i}" for i in inputs), f"O={out}", *given], cwd=cwd)
        outs[side] = out
    label = f"{[Path(str(i)).name for i in inputs]} {list(args)} {suffix}"
    p, o = done["picard"], done["ours"]
    if outcome == "fail":
        assert p.returncode != 0, f"{label}: Picard did not fail"
        assert o.returncode != 0, f"{label}: bammetrics did not fail"
        left = [f.name for f in tmp.iterdir() if f.name.startswith("ours")]
        assert not left, f"{label}: bammetrics left {left}"
        RESULTS.append((f"GatherVcfs fail {label}", 1, 1, "both fail"))
        return outs
    assert p.returncode == 0, f"{label}: Picard failed:\n{p.stderr[-800:]}"
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr[-800:]}"
    problems = compare_files([(outs["picard"], outs["ours"])])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    for index in (".idx", ".tbi"):
        picard_index = Path(str(outs["picard"]) + index)
        ours_index = Path(str(outs["ours"]) + index)
        assert picard_index.exists() == ours_index.exists(), f"{label}: {index}"
        if not picard_index.exists():
            continue
        if index == ".idx":
            assert not compare_idx(picard_index, ours_index), label
        else:
            contigs = contigs_of(vcf_lines(outs["picard"]))
            assert tabix_regions(outs["picard"], contigs) == tabix_regions(outs["ours"], contigs)
    records = sum(1 for line in vcf_lines(outs["picard"]) if not line.startswith("#"))
    RESULTS.append((f"GatherVcfs {label}", records, records, "records equal"))
    return outs


def paths(data, *names):
    return [data / name for name in names]


EQUAL = {
    "plain": (["c1.vcf", "c2.vcf"], [], ".vcf"),
    "plain_to_gz": (["c1.vcf", "c2.vcf"], [], ".vcf.gz"),
    "gz_to_plain": (["c1.vcf.gz", "c2.vcf.gz"], [], ".vcf"),
    "mixed": (["c1.vcf", "c2.vcf.gz"], [], ".vcf.gz"),
    "empty_first": (["c3.vcf", "c1.vcf", "c2.vcf"], [], ".vcf"),
    "reorder": (["c2.vcf", "c1.vcf"], ["RI=true"], ".vcf"),
    "reorder_empty": (["c3.vcf", "c2.vcf", "c1.vcf"], ["RI=true"], ".vcf"),
    "comments": (["c1.vcf", "c2.vcf"], ["COMMENT=b", "COMMENT=a", "COMMENT=c"], ".vcf"),
    "comment_held": (["comment_c1.vcf", "c2.vcf"], ["COMMENT=new"], ".vcf"),
    "comment_null": (["c1.vcf"], ["COMMENT=x", "COMMENT=null"], ".vcf"),
    "no_index_plain": (["c1.vcf", "c2.vcf"], ["CREATE_INDEX=false"], ".vcf"),
    "no_index_gz": (["c1.vcf", "c2.vcf"], ["CREATE_INDEX=false"], ".vcf.gz"),
    "level_0_gz": (["c1.vcf", "c2.vcf"], ["COMPRESSION_LEVEL=0"], ".vcf.gz"),
    "level_9_gz": (["c1.vcf", "c2.vcf"], ["COMPRESSION_LEVEL=9"], ".vcf.gz"),
    "fewer_keys_later": (["extra_c1.vcf", "c2.vcf"], [], ".vcf"),
    "no_length": (["c1.vcf", "nolength_c2.vcf"], [], ".vcf"),
    "plain_gzip_input": (["c1.vcf", "plaingz_c2.vcf.gz"], [], ".vcf"),
    "halves": (["gather_a.vcf", "gather_b.vcf"], [], ".vcf"),
    "halves_comment": (["gather_a.vcf"], ["COMMENT=inventory comment"], ".vcf"),
    "unknown_contig_alone": (["unk_c2.vcf"], ["CREATE_INDEX=false"], ".vcf"),
    "big_plain": (["big.c1.vcf", "big.c2.vcf"], [], ".vcf.gz"),
    # Records out of order in a file: tribble's .idx takes them, as Picard's does.
    "unsorted_idx": (["ooo_c1.vcf", "c2.vcf"], [], ".vcf"),
}

BLOCKS = {
    "two": (["c1.vcf.gz", "c2.vcf.gz"], []),
    "empty_first": (["c3.vcf.gz", "c1.vcf.gz", "c2.vcf.gz"], []),
    "empty_middle": (["c1.vcf.gz", "c3.vcf.gz", "c2.vcf.gz"], []),
    "empty_last": (["c1.vcf.gz", "c2.vcf.gz", "c3.vcf.gz"], []),
    "picard_written": (["pw_c1.vcf.gz", "pw_c2.vcf.gz"], []),
    "reorder": (["c2.vcf.gz", "c1.vcf.gz"], ["RI=true"]),
    "comment_ignored": (["c1.vcf.gz", "c2.vcf.gz"], ["COMMENT=zzz"]),
    "no_index": (["c1.vcf.gz", "c2.vcf.gz"], ["CREATE_INDEX=false"]),
    "level_0": (["c1.vcf.gz", "c2.vcf.gz"], ["COMPRESSION_LEVEL=0"]),
    "level_1": (["c1.vcf.gz", "c2.vcf.gz"], ["COMPRESSION_LEVEL=1"]),
    "level_9": (["c1.vcf.gz", "c2.vcf.gz"], ["COMPRESSION_LEVEL=9"]),
    "overlap_unchecked": (["c1.vcf.gz", "late_c1.vcf.gz"], []),
    "no_terminator": (["c1.vcf.gz", "noeof_c2.vcf.gz"], []),
    "empty_block": (["c1.vcf.gz", "emptyblock_c2.vcf.gz"], []),
    "big": (["big.c1.vcf.gz", "big.c2.vcf.gz"], []),
}

FAIL = {
    "reversed": (["c2.vcf", "c1.vcf"], [], ".vcf"),
    "reversed_blocks": (["c2.vcf.gz", "c1.vcf.gz"], [], ".vcf.gz"),
    "twice": (["c1.vcf", "c1.vcf"], [], ".vcf"),
    "twice_blocks": (["c1.vcf.gz", "c1.vcf.gz"], [], ".vcf.gz"),
    "overlap": (["c1.vcf", "late_c1.vcf"], [], ".vcf"),
    "samples_reordered": (["c1.vcf", "swapped_c2.vcf"], [], ".vcf"),
    "samples_differ": (["c1.vcf", "calls3_S1.c2.vcf"], [], ".vcf"),
    "length_differs": (["c1.vcf", "long_c2.vcf"], [], ".vcf"),
    "no_contigs": (["nocontigs_c1.vcf", "c2.vcf"], [], ".vcf"),
    "no_contigs_no_index": (["nocontigs_c1.vcf", "c2.vcf"], ["CREATE_INDEX=false"], ".vcf"),
    "unknown_contig": (["c1.vcf", "unk_c2.vcf"], [], ".vcf"),
    "txt_output": (["c1.vcf", "c2.vcf"], [], ".txt"),
    "upper_output": (["c1.vcf", "c2.vcf"], [], ".VCF"),
    "missing_input": (["c1.vcf", "absent.vcf"], [], ".vcf"),
    "plain_gzip_block": (["c1.vcf.gz", "plaingz_c2.vcf.gz"], [], ".vcf.gz"),
    "cut": (["c1.vcf.gz", "cut_c2.vcf.gz"], [], ".vcf.gz"),
    "extra_key_later": (["c1.vcf", "extra_c2.vcf"], [], ".vcf"),
    "missing_list": (["c1.vcf", "absent.list"], [], ".vcf"),
    # Records out of order in a file: the .tbi fails (Features added out of order).
    "unsorted_tbi": (["ooo_c1.vcf", "c2.vcf"], [], ".vcf.gz"),
}


@pytest.mark.parametrize("case", sorted(EQUAL))
def test_conventional(data, tmp_path, case):
    names, args, suffix = EQUAL[case]
    gather(tmp_path, paths(data, *names), args, suffix)


@pytest.mark.parametrize("case", sorted(BLOCKS))
def test_block_copy(data, tmp_path, case):
    names, args = BLOCKS[case]
    outs = gather(tmp_path, paths(data, *names), args, ".vcf.gz")
    problems, redeflated = block_problems(outs["picard"], outs["ours"])
    assert not problems, f"{case}: {problems}"
    later = sum(1 for name in names[1:] if "c3" not in name)
    assert redeflated <= later, f"{case}: {redeflated} blocks differ, {later} later inputs"
    if "RI=true" not in args:
        head = (data / names[0]).read_bytes()
        head = head[:-len(EOF_BLOCK)] if head.endswith(EOF_BLOCK) else head
        assert outs["ours"].read_bytes().startswith(head), f"{case}: first file not copied whole"


def test_block_copy_of_bgz_output(data, tmp_path):
    gather(tmp_path, paths(data, "c1.vcf.gz", "c2.vcf.gz"), [], ".vcf.bgz")


@pytest.mark.parametrize("case", sorted(FAIL))
def test_both_fail(data, tmp_path, case):
    names, args, suffix = FAIL[case]
    gather(tmp_path, paths(data, *names), args, suffix, outcome="fail")


def test_list_files(data, tmp_path):
    gather(tmp_path, [data / "inputs.list"], [], ".vcf")
    relative = tmp_path / "relative"
    relative.mkdir()
    gather(relative, ["relative.list"], [], ".vcf", cwd=data)


def test_file_uri_input(data, tmp_path):
    gather(tmp_path, [(data / "c1.vcf").as_uri(), data / "c2.vcf"], [], ".vcf")


def ours(*args):
    return subprocess.run([str(BAMMETRICS), "GatherVcfs", *map(str, args)], capture_output=True,
                          text=True)


def test_bammetrics_alone(data, tmp_path):
    # The block copy says it writes no index; the verb's -q drops the note.
    out = tmp_path / "blocks.vcf.gz"
    done = ours(f"I={data / 'c1.vcf.gz'}", f"I={data / 'c2.vcf.gz'}", f"O={out}")
    assert done.returncode == 0, done.stderr
    assert "Index creation not currently supported" in done.stderr
    done = subprocess.run([str(BAMMETRICS), "gather-vcfs", str(data / "c1.vcf.gz"), "-o",
                           str(out), "-q"], capture_output=True, text=True)
    assert done.returncode == 0 and "Index creation" not in done.stderr, done.stderr
    # A failed run keeps an earlier OUTPUT.
    earlier = tmp_path / "earlier.vcf"
    earlier.write_text("earlier")
    done = ours(f"I={data / 'c2.vcf'}", f"I={data / 'c1.vcf'}", f"O={earlier}")
    assert done.returncode == 1, done.stderr
    assert earlier.read_text() == "earlier"
    assert not Path(str(earlier) + ".idx").exists()
    # An OUTPUT that is an input is refused before it is touched.
    copy = tmp_path / "c1.vcf"
    shutil.copy(data / "c1.vcf", copy)
    before = copy.read_bytes()
    done = ours(f"I={copy}", f"O={copy}")
    assert done.returncode != 0 and "is an input" in done.stderr, done.stderr
    assert copy.read_bytes() == before
    # A BCF 2.2 fails with htsjdk's version sentence.
    bcf = tmp_path / "x.bcf"
    bcf.write_bytes(b"BCF\x02\x02")
    done = ours(f"I={data / 'c1.vcf'}", f"I={bcf}", f"O={tmp_path / 'b.vcf'}")
    assert done.returncode != 0 and "BCF2Codec can only process BCF2 files with minor version = 1" in done.stderr, done.stderr
    RESULTS.append(("GatherVcfs bammetrics alone", 4, 4, "notes and refusals"))
