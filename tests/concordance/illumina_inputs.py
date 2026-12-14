"""Tier D inputs of waves W35 and W36: synthetic Illumina run folders that Picard 3.5.0 reads as the oracle.

    python3 tests/concordance/illumina_inputs.py [OUT]

writes one folder per name of NAMES into OUT (default tests/corpus/out/illumina) and a stamp file.
Every folder is made by run_folder.py (public sources only, R26). The stamp is the SHA-256 of this
script and run_folder.py, so a test run rewrites the folders when either changes.

Each name below is a run root; the BaseCalls directory of a data folder is
`<root>/Data/Intensities/BaseCalls`, and a lane-metrics folder holds `RunInfo.xml` and `InterOp`.

  cbcl_multilane      two lanes of CBCL, two surfaces
  cbcl_empty_block    a CBCL cycle file whose block for tile 1101 is empty
  cbcl_tiles          four CBCL tiles, two on each of two surfaces
  cbcl_asymmetric     five CBCL tiles, three and two on the surfaces (the two files then have headers of
                      different sizes, and Picard sizes both with the last header it read: it fails)
  lanes_4_20          lane metrics for lanes 4 and 20 whose "lane:tile" keys collide in a Java HashMap
  three_reads         lane metrics for a run of three template reads (Picard fails: it takes two)
  v3_phasing_gap      lane metrics where one tile is missing from one phasing file (Picard: no linear fit)
  v3_tile_no_phasing  lane metrics where one tile is in no phasing file (Picard: a NullPointerException)
  tile_metrics_v4     lane metrics whose TileMetricsOut version byte is 4
  filter_0x80         a filter file with the byte 0x80
  locs_version2       a locs file whose version float is 2.0
  cbcl_short_header   a CBCL file cut after 3 bytes
  bcl_mixed           `.bcl` and `.bcl.gz` cycle files in one lane
  gz_short_cycle      a gzip cycle holding fewer clusters than the first
  hiseqx_clocs        a HiSeq X style folder (gzip cycles), two lanes, clocs positions
  hiseqx_locs         the same with per-tile locs positions

Wave W36 (the barcode tools; the B cycles hold planted barcodes, see run_folder.barcode_calls):

  bc_two_lanes        BCL folder, 4T8B4T, lane 1 with tiles 1101 and 1102 and lane 2 with 1101, each lane
                      its own seed, so a lane counted twice shows in the totals
  bc_m_segments       4T2M8B4T: M cycles that ExtractIlluminaBarcodes reads as skipped
  bc_read2            6T6T8B: the barcode in the third segment
  bc_three_b          4T4B4B4B4T: three barcode reads
  bc_cbcl_tile        CBCL lane of 4T8B4T with PF clusters only, tiles 1101 and 1102; a `_barcode.txt`
                      for tile 1101 and none for 1102
  bc_bz2              filter, clocs and a bzip2 barcode file (the name ends .bz2)
  bc_txt_short        filter, clocs and a `_barcode.txt` with fewer lines than the tile has clusters
  bc_txt_long         the same with more lines
"""
import hashlib
import random
import struct
import sys
from pathlib import Path

import run_folder

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "tests" / "corpus" / "out" / "illumina"
STAMP_FILE = "illumina_inputs.stamp"
NAMES = ["cbcl_multilane", "cbcl_empty_block", "cbcl_tiles", "cbcl_asymmetric", "lanes_4_20", "three_reads", "v3_phasing_gap", "v3_tile_no_phasing",
         "tile_metrics_v4", "filter_0x80", "locs_version2", "cbcl_short_header", "bcl_mixed", "gz_short_cycle",
         "hiseqx_clocs", "hiseqx_locs",
         "bc_two_lanes", "bc_m_segments", "bc_read2", "bc_three_b", "bc_cbcl_tile", "bc_bz2", "bc_txt_short",
         "bc_txt_long"]
CBCL_RS = "12T2B10T"
SMALL_RS = "4T2B4T"
LANE_READS = [(1, 6, False), (2, 4, True), (3, 6, False)]


def java_string_hash(text):
    """`String.hashCode` as a signed 32-bit int (UTF-16 units; the keys here are ASCII)."""
    h = 0
    for unit in text.encode("utf-16-be")[1::2]:
        h = (31 * h + unit) & 0xFFFFFFFF
    return h - (1 << 32) if h >= 1 << 31 else h


def java_bucket(text, table=16):
    """The bucket of a `HashMap<String, ...>` key in a table of `table` slots."""
    h = java_string_hash(text) & 0xFFFFFFFF
    return (h ^ (h >> 16)) & (table - 1)


def colliding_tile():
    """The first tile of lane 20 whose key shares a 64-slot bucket with "4:1101"."""
    want = java_bucket("4:1101", 64)
    return next(t for t in range(1101, 2000) if java_bucket(f"20:{t}", 64) == want)


COLLIDING = (1101, colliding_tile())


def script_stamp(run_folder_text=None, inputs_text=None):
    if run_folder_text is None:
        run_folder_text = (HERE / "run_folder.py").read_text()
    if inputs_text is None:
        inputs_text = Path(__file__).read_text()
    h = hashlib.sha256()
    for text in (run_folder_text, inputs_text):
        h.update(hashlib.sha256(text.encode()).digest())
    return h.hexdigest()


STAMP = script_stamp()


def is_current(out):
    try:
        return (Path(out) / STAMP_FILE).read_text().strip() == STAMP
    except OSError:
        return False


def patch(path, fn):
    path = Path(path)
    path.write_bytes(fn(path.read_bytes()))


def lane_folder(root, seed, reads=LANE_READS, lanes=(1,), tiles=(1101, 1102), phasing=(1, 6, 11, 16)):
    """A lane-metrics folder; Picard fits a line through the phasing of at least two cycles of each
    template read, so `phasing` holds two or more cycles per template read."""
    return run_folder.lane_v3_folder(root, reads, list(lanes), tiles if isinstance(tiles, dict) else list(tiles),
                                     seed=seed, cycles_with_tiles=[1, sum(n for _, n, _ in reads)],
                                     phasing_cycles=list(phasing))


SINGLE_BARCODES = ["ACGTACGT", "TTGGCCAA", "GATTACAA", "CCATGGTT"]
TRIPLE_BARCODES = ["ACGTACGTACGT", "TTGGCCAATTGG", "GATTACAAGATT", "CCATGGTTCCAT"]
SINGLE_PLAN = ["exact", "mm1", "nocall1", "random", "exact", "mm2", "lowq"]


def planted_folder(root, rs, lanes, barcodes, seed, clusters=30, plan=SINGLE_PLAN, positions="clocs"):
    """A BCL folder under `root` whose B cycles hold `barcodes` (run_folder.barcode_calls). Each lane
    is written on its own with its own seed, so two lanes never hold the same reads. Returns the
    BaseCalls directory and the hook of the last lane."""
    hook = None
    for lane in sorted(lanes):
        hook = run_folder.barcode_calls(barcodes, plan, seed + lane, rs)
        base = run_folder.hiseq_folder(root, rs, {lane: lanes[lane]}, clusters, positions=positions,
                                       seed=seed + 100 * lane, calls=hook, metrics=False)
    return base, hook


def tile_text_lines(planted, clusters):
    """`_barcode.txt` lines for `planted` reads (B bases as text): the PF flag `Y` on every third read,
    the read itself as the barcode."""
    return [(bases, "Y" if i % 3 == 0 else "N", bases, 0, 5) for i, bases in enumerate(planted[:clusters])]


def write_all(out):
    """Write every folder into `out` and the stamp; name -> run root."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    roots = {name: out / name for name in NAMES}

    run_folder.cbcl_folder(roots["cbcl_multilane"], CBCL_RS, 1, [1101, 2101], 2, 20, seed=21)
    run_folder.cbcl_folder(roots["cbcl_multilane"], CBCL_RS, 2, [1101, 2101], 2, 20, seed=22)
    run_folder.cbcl_folder(roots["cbcl_empty_block"], CBCL_RS, 1, [1101, 2101], 2, 20, seed=23, empty=(1101, 3))
    run_folder.cbcl_folder(roots["cbcl_tiles"], CBCL_RS, 1, [1101, 1102, 2101, 2102], 2, 24, seed=24)
    run_folder.cbcl_folder(roots["cbcl_asymmetric"], CBCL_RS, 1, [1101, 1102, 1103, 2101, 2102], 2, 24, seed=36)

    lane4, lane20 = COLLIDING
    lane_folder(roots["lanes_4_20"], 25, lanes=(4, 20),
                tiles={4: [lane4, 1102, 1103, 1104], 20: [lane20, 1102, 1103]})
    lane_folder(roots["three_reads"], 26, reads=[(1, 6, False), (2, 6, False), (3, 6, False)],
                phasing=(1, 6, 7, 12, 13, 18))

    gap = lane_folder(roots["v3_phasing_gap"], 27, phasing=(1, 3, 6, 11, 13, 16))
    phasing = gap / "InterOp" / "C13.1" / "EmpiricalPhasingMetricsOut.bin"
    patch(phasing, lambda data: data[:-16])  # the last record: lane 1, tile 1102

    none = lane_folder(roots["v3_tile_no_phasing"], 37, phasing=(1, 3, 6, 11, 13, 16))
    for cycle in (1, 3, 6, 11, 13, 16):
        patch(none / "InterOp" / f"C{cycle}.1" / "EmpiricalPhasingMetricsOut.bin", lambda data: data[:-16])

    v4 = lane_folder(roots["tile_metrics_v4"], 28)
    patch(v4 / "InterOp" / "C1.1" / "TileMetricsOut.bin", lambda data: b"\x04" + data[1:])

    base = run_folder.hiseq_folder(roots["filter_0x80"], SMALL_RS, {1: [1101]}, 20, seed=29)
    patch(base / "L001" / "s_1_1101.filter", lambda data: data[:15] + b"\x80" + data[16:])

    base = run_folder.hiseq_folder(roots["locs_version2"], SMALL_RS, {1: [1101]}, 20, positions="locs", seed=30)
    patch(roots["locs_version2"] / "Data" / "Intensities" / "L001" / "s_1_1101.locs",
          lambda data: data[:4] + struct.pack("<f", 2.0) + data[8:])

    base = run_folder.cbcl_folder(roots["cbcl_short_header"], CBCL_RS, 1, [1101, 2101], 2, 20, seed=31)
    patch(base / "L001" / "C1.1" / "L001_1.cbcl", lambda data: data[:3])

    base = run_folder.hiseq_folder(roots["bcl_mixed"], SMALL_RS, {1: [1101]}, 20, seed=32)
    plain = base / "L001" / "C2.1" / "s_1_1101.bcl"
    calls = run_folder.bcl_decode(plain.read_bytes())
    plain.unlink()
    run_folder.bcl(base / "L001" / "C2.1" / "s_1_1101.bcl.gz", calls, gz=True)

    base = run_folder.hiseq_folder(roots["gz_short_cycle"], "24T", {1: [1101]}, 20, gz=True, seed=33)
    short = base / "L001" / "C3.1" / "s_1_1101.bcl.gz"
    import gzip
    kept = run_folder.bcl_decode(gzip.decompress(short.read_bytes()))[:15]
    run_folder.bcl(short, kept, gz=True)

    run_folder.hiseq_folder(roots["hiseqx_clocs"], "24T", {1: [1101, 1102], 2: [1101]}, 30, gz=True,
                            positions="clocs", seed=34)
    run_folder.hiseq_folder(roots["hiseqx_locs"], "24T", {1: [1101, 1102], 2: [1101]}, 30, gz=True,
                            positions="locs", seed=35)
    write_barcode_folders(roots)
    (out / STAMP_FILE).write_text(STAMP + "\n")
    return roots


def write_barcode_folders(roots):
    """The W36 folders (see the docstring)."""
    planted_folder(roots["bc_two_lanes"], "4T8B4T", {1: [1101, 1102], 2: [1101]}, SINGLE_BARCODES, seed=40)
    planted_folder(roots["bc_m_segments"], "4T2M8B4T", {1: [1101]}, SINGLE_BARCODES, seed=41)
    planted_folder(roots["bc_read2"], "6T6T8B", {1: [1101]}, SINGLE_BARCODES, seed=42, positions=None)
    planted_folder(roots["bc_three_b"], "4T4B4B4B4T", {1: [1101]}, TRIPLE_BARCODES, seed=43)

    rs = "4T8B4T"
    hook = run_folder.barcode_calls(SINGLE_BARCODES, SINGLE_PLAN, 44, rs)
    cbcl = run_folder.cbcl_folder(roots["bc_cbcl_tile"], rs, 1, [1101, 1102], 1, 24, seed=44, pf_excluded=True,
                                  calls=hook)
    flags = [bool(int(b)) for b in (cbcl / "L001" / "s_1_1101.filter").read_bytes()[12:]]
    reads = [bases for bases, keep in zip(hook.planted(1101, 24), flags) if keep]
    run_folder.barcode_txt(cbcl / "s_1_1101_barcode.txt", tile_text_lines(reads, len(reads)))

    for name, count in (("bc_bz2", 20), ("bc_txt_short", 15), ("bc_txt_long", 25)):
        base = roots[name] / "Data" / "Intensities"
        rng = random.Random(45)
        run_folder.filter_file(base / "BaseCalls" / "L001" / "s_1_1101.filter", [rng.random() < 0.7 for _ in range(20)])
        run_folder.clocs(base / "L001" / "s_1_1101.clocs", run_folder.random_xy(rng, 20))
        lines = tile_text_lines([SINGLE_BARCODES[i % 4] for i in range(count)], count)
        if name == "bc_bz2":
            run_folder.barcode_bz2(base / "BaseCalls" / "s_1_1101_barcode.txt.bz2", lines)
        else:
            run_folder.barcode_txt(base / "BaseCalls" / "s_1_1101_barcode.txt", lines)


def main(argv):
    if len(argv) > 2:
        sys.exit(__doc__.split("\n\n")[0])
    out = Path(argv[1]) if len(argv) > 1 else OUT
    for name, path in write_all(out).items():
        print(f"{name}\t{sum(p.stat().st_size for p in path.rglob('*') if p.is_file())}")


if __name__ == "__main__":
    main(sys.argv)
