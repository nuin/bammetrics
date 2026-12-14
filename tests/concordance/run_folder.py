"""Synthetic Illumina run folders for the W35 tools (CheckIlluminaDirectory,
CollectIlluminaLaneMetrics, CollectHiSeqXPfFailMetrics), written from public sources only.

Independence rule (docs/superpowers/plans/2026-12-13-w35-bcl-run-folder.md, R4 and R26): this
module reads no bammetrics reader. Each writer function names its source in a comment:

  interop   github.com/Illumina/interop, src/interop/model/metrics/tile_metric.cpp (the byte
            layouts of TileMetricsOut v2 and v3) and docs/src/binary_formats.md.
  faker     Picard 3.5.0 src/main/java/picard/illumina/parser/fakers/*.java, the writers
            Picard's own tests use.
  reader    Picard 3.5.0 src/main/java/picard/illumina/parser/readers/*.java (Picard is the
            oracle, so its reader cannot tailor a folder to a bammetrics bug; there is no CBCL
            faker, so the CBCL writer follows CbclReader.java).
  fixture   the bytes of the Picard 3.5.0 test data, which the harness test compares.
  barcode   Picard 3.5.0 ExtractIlluminaBarcodesTest.java and CollectIlluminaBasecallingMetricsTest.java
            (what a run folder for the two barcode tools holds) and the barcode file text of
            ExtractIlluminaBarcodes (spec-rules.md "Barcode file"); no bammetrics reader (wave W36).

All integers are little endian. Every writer is deterministic: the same arguments and seed give
the same bytes (gzip members carry no time stamp).
"""
import bz2
import random
import re
import struct
import zlib
from dataclasses import dataclass, field
from pathlib import Path

BASES = "ACGT"
CBCL_BINS = [(0, 0), (1, 12), (2, 23), (3, 37)]  # fixture: readerTests/cbcls/C1.1/L001_1.cbcl
CLOCS_BLOCK = 25                                  # reader: ClocsFileReader.BLOCK_SIZE
CLOCS_ROW_BINS = 82                               # reader: ceil(IMAGE_WIDTH 2048 / BLOCK_SIZE 25)


def _write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def _gzip(data):
    """A gzip member of stored deflate blocks, no name and time stamp 0: the same bytes under any
    zlib (a compressed member differs between zlib and zlib-ng)."""
    packer = zlib.compressobj(0, zlib.DEFLATED, -15)
    body = packer.compress(data) + packer.flush()
    return (b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff" + body
            + struct.pack("<II", zlib.crc32(data), len(data) & 0xFFFFFFFF))


# interop: tile_metric.cpp, "Tile Metric Record Layout Version 2".
def tile_metrics_v2(path, records):
    """TileMetricsOut.bin version 2: header `02 0a`, then per record u16 lane, u16 tile,
    u16 code, f32 value (10 bytes). `records` is (lane, tile, code, value)."""
    out = bytearray(b"\x02\x0a")
    for lane, tile, code, value in records:
        out += struct.pack("<HHHf", lane, tile, code, value)
    _write(path, bytes(out))


# interop: tile_metric.cpp, "Tile Metric Record Layout Version 3".
def tile_metrics_v3(path, density, records):
    """TileMetricsOut.bin version 3: header `03 0f` and an f32 density, then per record u16 lane,
    u32 tile, a code byte, and eight bytes: code `t` f32 cluster count and f32 PF cluster count,
    code `r` u32 read number and f32 percent aligned (15 bytes). `records` is
    (lane, tile, code, first, second)."""
    out = bytearray(struct.pack("<BBf", 3, 15, density))
    for lane, tile, code, first, second in records:
        out += struct.pack("<HIB", lane, tile, ord(code))
        out += struct.pack("<If", int(first), second) if code == "r" else struct.pack("<ff", first, second)
    _write(path, bytes(out))


# reader: EmpiricalPhasingMetricsOutReader.java (header 2 bytes, record 16 bytes).
def empirical_phasing(path, records):
    """EmpiricalPhasingMetricsOut.bin: header `02 10`, then per record u16 lane, u32 tile,
    u16 cycle, f32 phasing weight, f32 prephasing weight. `records` is
    (lane, tile, cycle, phasing, prephasing)."""
    out = bytearray(b"\x02\x10")
    for lane, tile, cycle, phasing, prephasing in records:
        out += struct.pack("<HIHff", lane, tile, cycle, phasing, prephasing)
    _write(path, bytes(out))


# fixture: IlluminaLaneMetricsCollectorTest/tileRuns/A67HY/RunInfo.xml.
def run_info(path, reads, **attrs):
    """RunInfo.xml with one `Read` element per `(number, cycles, is_index)`; `attrs` become
    attributes of the `Run` element."""
    extra = "".join(f' {key}="{value}"' for key, value in attrs.items())
    lines = ['<?xml version="1.0"?>',
             '<RunInfo xmlns:xsd="http://www.w3.org/2001/XMLSchema" '
             'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" Version="4">',
             f"  <Run{extra}>", "    <Reads>"]
    for number, cycles, is_index in reads:
        lines.append(f'      <Read Number="{number}" NumCycles="{cycles}" '
                     f'IsIndexedRead="{"Y" if is_index else "N"}" />')
    lines += ["    </Reads>", "  </Run>", "</RunInfo>", ""]
    _write(path, "\n".join(lines).encode())


# faker: BclFileFaker (u32 count, one byte per cluster); reader: BaseBclReader.BCL_*_LOOKUP
# (byte 0 is a no call, else base = byte & 3 and quality = byte >> 2). Quality 0 is a byte of 1 to 3
# (base C, G or T), quality 1 a byte of 4 to 7: ExtractIlluminaBarcodesTest plants those to reach the
# "fell beneath minimum threshold" failure. An `A` of quality 0 would be byte 0, the no call.
def bcl_byte(base, quality):
    """The BCL byte of one call: 0 for `N`, else `quality << 2 | index of the base`. A base `A`
    with quality 0 is refused: its byte is the no-call byte."""
    if base == "N":
        return 0
    if not 0 <= quality <= 63:
        raise ValueError(f"a quality of 0 to 63 is needed, not {quality}")
    if quality == 0 and base == "A":
        raise ValueError("an A of quality 0 is the byte 0, which reads as a no call")
    return quality << 2 | BASES.index(base)


def bcl(path, calls, gz=False):
    """A `.bcl` (or `.bcl.gz`) cycle file: u32 cluster count, then one byte per cluster.
    `calls` is (base, quality) per cluster."""
    data = struct.pack("<I", len(calls)) + bytes(bcl_byte(base, q) for base, q in calls)
    _write(path, _gzip(data) if gz else data)


def bcl_decode(data):
    """The (base, quality) calls of the bytes of a plain `.bcl`, for the fixture self-test."""
    return [("N", 0) if b == 0 else (BASES[b & 3], b >> 2) for b in data[4:]]


# faker: FilterFileFaker (u32 0, u32 version 3, u32 count, one byte per cluster, 1 = PF).
def filter_file(path, pf):
    _write(path, struct.pack("<III", 0, 3, len(pf)) + bytes(1 if p else 0 for p in pf))


# faker: LocsFileFaker (i32 1, f32 1.0, u32 count, then f32 x and f32 y per cluster).
def locs(path, xy):
    out = bytearray(struct.pack("<IfI", 1, 1.0, len(xy)))
    for x, y in xy:
        out += struct.pack("<ff", x, y)
    _write(path, bytes(out))


# reader: ClocsFileReader.java. A bin is a 25 by 25 block, 82 bins to a row; a byte pair is
# tenths of a pixel inside the block.
def clocs_bin(x, y):
    return int(y // CLOCS_BLOCK) * CLOCS_ROW_BINS + int(x // CLOCS_BLOCK)


def clocs(path, xy, num_bins=None):
    """A `.clocs` file: version byte 1, u32 bin count, then per bin a count byte and its clusters
    as byte pairs. Clusters come back in bin order, so `xy` is grouped by bin here; a bin holds at
    most 255. `num_bins` defaults to the last non-empty bin plus one."""
    bins = {}
    for x, y in xy:
        bins.setdefault(clocs_bin(x, y), []).append((x, y))
    last = (max(bins) + 1) if bins else 0
    num_bins = last if num_bins is None else num_bins
    assert num_bins >= last
    out = bytearray(struct.pack("<BI", 1, num_bins))
    for index in range(num_bins):
        members = bins.get(index, [])
        assert len(members) <= 255
        out.append(len(members))
        x0 = (index % CLOCS_ROW_BINS) * CLOCS_BLOCK
        y0 = (index // CLOCS_ROW_BINS) * CLOCS_BLOCK
        for x, y in members:
            out += bytes([round((x - x0) * 10), round((y - y0) * 10)])
    _write(path, bytes(out))


def clocs_decode(data):
    """The (x, y) of every cluster of a `.clocs`, in file order, for the fixture self-test."""
    num_bins = struct.unpack_from("<I", data, 1)[0]
    pos, out = 5, []
    for index in range(num_bins):
        count = data[pos]
        pos += 1
        x0 = (index % CLOCS_ROW_BINS) * CLOCS_BLOCK
        y0 = (index // CLOCS_ROW_BINS) * CLOCS_BLOCK
        for _ in range(count):
            out.append((data[pos] / 10 + x0, data[pos + 1] / 10 + y0))
            pos += 2
    return num_bins, out


# fixture: readerTests/s_1_1101_pos.txt (`x y` with two decimals, a space, a line feed).
def pos_txt(path, xy):
    _write(path, "".join(f"{x:.2f} {y:.2f}\n" for x, y in xy).encode())


@dataclass
class CbclTile:
    """One tile of a CBCL cycle file: the tile number and one nibble per stored cluster
    (`bin index << 2 | base index`, 0 a no call). With `pf_excluded` the nibbles are the PF
    clusters only."""
    tile: int
    nibbles: list = field(default_factory=list)


# reader: CbclReader.readHeader (header fields in order, `headerSize` counts the whole header,
# `promoteNibblesToBytes` takes the low nibble of a byte first); fixture: readerTests/cbcls.
def cbcl_header(tiles, bins, pf_excluded, blocks):
    body = struct.pack("<BBI", 2, 2, len(bins))
    for low, high in bins:
        body += struct.pack("<II", low, high)
    body += struct.pack("<I", len(tiles))
    for tile, block in zip(tiles, blocks):
        body += struct.pack("<IIII", tile.tile, len(tile.nibbles), (len(tile.nibbles) + 1) // 2, len(block))
    body += bytes([1 if pf_excluded else 0])
    return struct.pack("<HI", 1, 6 + len(body)) + body


def cbcl(path, tiles, bins=None, pf_excluded=False):
    """A `.cbcl` cycle file: header, then one gzip member per tile. A tile with no nibbles gets
    no bytes and sizes 0 and 0."""
    bins = CBCL_BINS if bins is None else bins
    blocks = []
    for tile in tiles:
        nibbles = tile.nibbles
        if not nibbles:
            blocks.append(b"")
            continue
        packed = bytearray((len(nibbles) + 1) // 2)
        for index, nibble in enumerate(nibbles):
            packed[index // 2] |= nibble << (4 * (index % 2))
        blocks.append(_gzip(bytes(packed)))
    _write(path, cbcl_header(tiles, bins, pf_excluded, blocks) + b"".join(blocks))


def read_structure(rs):
    """`25T8B25T` as [(25, 'T'), (8, 'B'), (25, 'T')]; the total is the cycle count. `M` (a molecular
    barcode segment, read as skipped by ExtractIlluminaBarcodes) and `S` are segments too."""
    parts = re.findall(r"(\d+)([TBMS])", rs)
    assert "".join(f"{n}{k}" for n, k in parts) == rs, f"not a read structure: {rs}"
    return [(int(n), k) for n, k in parts]


def total_cycles(rs):
    return sum(n for n, _ in read_structure(rs))


def random_calls(rng, count, no_call=0.02):
    """`count` (base, quality) calls from `rng`: qualities 2 to 40, about 2% no calls."""
    return [("N", 0) if rng.random() < no_call else (rng.choice(BASES), rng.randint(2, 40))
            for _ in range(count)]


def eamss_calls(rng, count, cycle):
    """Calls of one cycle for the quality-revision cases of CollectHiSeqXPfFailMetrics: cluster
    `i` follows the profile `i % 5`, the same in every cycle, so one read holds G runs with
    qualities above 30, qualities below 15, no calls in the middle and mixed qualities."""
    out = []
    for i in range(count):
        kind = i % 5
        if kind == 0:
            out.append(("G", 36))
        elif kind == 1:
            out.append((rng.choice(BASES), rng.randint(2, 14)))
        elif kind == 2:
            out.append(("N", 0) if 10 <= cycle <= 14 else (rng.choice(BASES), rng.randint(20, 40)))
        elif kind == 3:
            out.append(("G", rng.randint(31, 40)) if cycle <= 6 else (rng.choice(BASES), rng.randint(31, 40)))
        else:
            out.append((rng.choice(BASES), rng.randint(15, 30)))
    return out


def random_xy(rng, count, width=2000.0, height=2000.0):
    return [(round(rng.uniform(0, width), 2), round(rng.uniform(0, height), 2)) for _ in range(count)]


def placeholder_tile_metrics(path, lanes):
    """A TileMetricsOut.bin that names every tile of `lanes` ({lane: [tile, ...]}) with code 0 and
    value 0: enough for CheckIlluminaDirectory to take its expected tiles from the file."""
    tile_metrics_v2(path, [(lane, tile, 0, 0.0) for lane in sorted(lanes) for tile in lanes[lane]])


def hiseq_folder(root, rs, lanes, clusters, *, gz=False, positions="clocs", seed=1, calls=None,
                 metrics=True):
    """A HiSeq-style run folder under `root`: per lane and tile one filter file, one cycle file per
    cycle of `rs` and a position file; returns `root/Data/Intensities/BaseCalls`.

    `lanes` is {lane: [tile, ...]}. `positions` is `clocs` or `locs` (one file per tile under
    `Data/Intensities/L00N`), `pos` (`s_N_T_pos.txt`), `run_locs` (one `Data/Intensities/s.locs`
    for the run, as a HiSeq X writes) or None (no position file: ExtractIlluminaBarcodes asks for
    none). `calls(rng, cluster_count, cycle)` replaces the random calls of one cycle; a hook with
    the attribute `tiled` (barcode_calls) is called as `calls(tile, cycle, cluster_count)`. With `metrics` an `InterOp/TileMetricsOut.bin` names every tile
    (placeholder_tile_metrics). Layout: fixture 25T8B25T, 25T8B8B25T, 25T8B8B25T_hiseqx."""
    root = Path(root)
    rng = random.Random(seed)
    intensities = root / "Data" / "Intensities"
    base_calls = intensities / "BaseCalls"
    cycles = total_cycles(rs)
    suffix = ".bcl.gz" if gz else ".bcl"
    run_xy = random_xy(rng, clusters) if positions == "run_locs" else None
    tiled = getattr(calls, "tiled", False)
    if run_xy is not None:
        locs(intensities / "s.locs", run_xy)
    for lane in sorted(lanes):
        for tile in lanes[lane]:
            name = f"s_{lane}_{tile}"
            lane_dir = f"L{lane:03d}"
            filter_file(base_calls / lane_dir / f"{name}.filter", [rng.random() < 0.7 for _ in range(clusters)])
            for cycle in range(1, cycles + 1):
                if not calls:
                    made = random_calls(rng, clusters)
                elif tiled:
                    made = calls(tile, cycle, clusters)
                else:
                    made = calls(rng, clusters, cycle)
                bcl(base_calls / lane_dir / f"C{cycle}.1" / f"{name}{suffix}", made, gz=gz)
            if run_xy is None and positions is not None:
                xy = random_xy(rng, clusters)
                if positions == "locs":
                    locs(intensities / lane_dir / f"{name}.locs", xy)
                elif positions == "clocs":
                    clocs(intensities / lane_dir / f"{name}.clocs", xy)
                elif positions == "pos":
                    pos_txt(intensities / lane_dir / f"{name}_pos.txt", xy)
                else:
                    raise ValueError(f"unknown positions: {positions}")
    if metrics:
        placeholder_tile_metrics(root / "InterOp" / "TileMetricsOut.bin", lanes)
    return base_calls


def cbcl_nibble(base, quality):
    """The CBCL nibble of one call under CBCL_BINS: 0 for `N`, else `bin << 2 | base index`, the bin
    the largest whose quality is at most `quality` (bin 0 is quality 0, which an `A` cannot take: that
    nibble is the no call, so it falls to bin 1)."""
    if base == "N":
        return 0
    index = BASES.index(base)
    chosen = max(i for i, (_, to) in enumerate(CBCL_BINS) if to <= quality)
    return (chosen if chosen or index else 1) << 2 | index


def cbcl_folder(root, rs, lane, tiles, surfaces, clusters, *, pf_excluded=False, seed=1, pf=None,
                bad_size=False, empty=None, calls=None):
    """A NovaSeq-style run folder under `root` for one lane: `BaseCalls/L00N/C<c>.1/L00N_<s>.cbcl`
    per cycle and surface (a tile belongs to the surface of its first digit), one filter file per
    tile and the run's `Data/Intensities/s.locs`; returns `root/Data/Intensities/BaseCalls`.

    `pf` ({tile: [bool, ...]}) replaces the random filters. `calls(tile, cycle, cluster_count)`
    returns the (base, quality) of every cluster of a tile in one cycle (barcode_calls), stored in the
    bin of cbcl_nibble; the random nibbles are used without it. With `pf_excluded` each CBCL stores the
    PF clusters only. `bad_size` appends one byte to the surface 1 file of cycle 1, so its size
    disagrees with its header. `empty` is (tile, cycle): that cycle file holds no clusters of that
    tile (sizes 0 and 0). Layout: fixture 151T8B8B151T_cbcl."""
    root = Path(root)
    rng = random.Random(seed)
    intensities = root / "Data" / "Intensities"
    base_calls = intensities / "BaseCalls"
    lane_dir = f"L{lane:03d}"
    cycles = total_cycles(rs)
    locs(intensities / "s.locs", random_xy(rng, clusters))
    flags = {}
    for tile in tiles:
        assert 1 <= tile // 1000 <= surfaces, f"tile {tile} is on no surface of {surfaces}"
        flags[tile] = (pf or {}).get(tile) or [rng.random() < 0.7 for _ in range(clusters)]
        assert len(flags[tile]) == clusters
        filter_file(base_calls / lane_dir / f"s_{lane}_{tile}.filter", flags[tile])
    for cycle in range(1, cycles + 1):
        for surface in range(1, surfaces + 1):
            members = []
            for tile in tiles:
                if tile // 1000 != surface:
                    continue
                kept = [i for i in range(clusters) if flags[tile][i]] if pf_excluded else range(clusters)
                if empty == (tile, cycle):
                    kept = []
                nibbles = []
                planted = calls(tile, cycle, clusters) if calls else None
                for index in kept:
                    if planted is not None:
                        nibbles.append(cbcl_nibble(*planted[index]))
                    elif rng.random() < 0.02:
                        nibbles.append(0)
                    else:
                        nibbles.append(rng.randint(1, 3) << 2 | rng.randint(0, 3))
                members.append(CbclTile(tile, nibbles))
            path = base_calls / lane_dir / f"C{cycle}.1" / f"{lane_dir}_{surface}.cbcl"
            cbcl(path, members, pf_excluded=pf_excluded)
            if bad_size and cycle == 1 and surface == 1:
                path.write_bytes(path.read_bytes() + b"\x00")
    return base_calls


# barcode: ExtractIlluminaBarcodesTest plants barcodes, one and two mismatches, no calls and ties in
# the B cycles of the fake BCLs it writes (`ExtractIlluminaBarcodesTest.writeBcls`); this is the same
# idea with a plan per cluster.
PLAN_ITEMS = ("exact", "mm1", "mm2", "tie", "nocall1", "nocall2", "nocall3", "allN", "lowq",
              "eamss_tail", "random")
GOOD_QUALITY = 35
LOW_QUALITY = 10


def b_cycles(rs):
    """The 1-based cycles of every `B` segment of `rs`, in order, as one list."""
    cycles, at = [], 0
    for length, kind in read_structure(rs):
        if kind == "B":
            cycles += range(at + 1, at + length + 1)
        at += length
    return cycles


def _change(base, rng):
    return rng.choice([b for b in BASES if b != base])


class BarcodeCalls:
    """The calls hook of barcode_calls: `calls(tile, cycle, count)` gives the (base, quality) of the
    `count` clusters of a tile in one cycle. The B cycles carry the planted barcode reads, every
    other cycle random calls; `planted(tile, count)` gives each cluster's B bases as text (`N` for a
    no call) and `plan_of(tile, count)` its plan item. Cluster `i` follows plan[i % len(plan)] on
    barcode `(i // len(plan) + i) % len(barcodes)`."""
    tiled = True

    def __init__(self, barcodes, plan, seed, rs):
        assert barcodes and plan and all(item in PLAN_ITEMS for item in plan), (barcodes, plan)
        self.barcodes, self.plan, self.seed, self.rs = list(barcodes), list(plan), seed, rs
        self.cycles = b_cycles(rs)
        assert all(len(b) == len(self.cycles) for b in self.barcodes), "a barcode is as long as the B cycles"
        self._memo = {}

    def _read(self, rng, k, item):
        """(text, qualities) of one cluster."""
        n = len(self.cycles)
        barcode = self.barcodes[k]
        bases, quals = list(barcode), [GOOD_QUALITY] * n
        if item == "mm1" or item == "mm2":
            for at in rng.sample(range(n), 1 if item == "mm1" else 2):
                bases[at] = _change(bases[at], rng)
        elif item == "tie":
            other = self.barcodes[(k + 1) % len(self.barcodes)]
            apart = [at for at in range(n) if barcode[at] != other[at]]
            assert len(apart) >= 2 and len(apart) % 2 == 0, "a tie needs two barcodes an even distance apart"
            for at in apart[: len(apart) // 2]:
                bases[at] = other[at]
        elif item.startswith("nocall"):
            for at in rng.sample(range(n), int(item[-1])):
                bases[at] = "N"
        elif item == "allN":
            bases = ["N"] * n
        elif item == "lowq":
            quals = [LOW_QUALITY if at % 2 == 0 else GOOD_QUALITY for at in range(n)]
        elif item == "eamss_tail":
            quals = [GOOD_QUALITY] * (n - 3) + [5, 6, 7]
        elif item == "random":
            bases = [rng.choice(BASES) for _ in range(n)]
            quals = [rng.randint(2, 40) for _ in range(n)]
        return bases, quals

    def _tile(self, tile, count):
        if (tile, count) not in self._memo:
            rng = random.Random(f"{self.seed}:{tile}:reads")
            reads = []
            for i in range(count):
                item = self.plan[i % len(self.plan)]
                k = (i // len(self.plan) + i) % len(self.barcodes)
                reads.append((item, *self._read(rng, k, item)))
            self._memo[(tile, count)] = reads
        return self._memo[(tile, count)]

    def planted(self, tile, count):
        return ["".join(bases) for _, bases, _ in self._tile(tile, count)]

    def plan_of(self, tile, count):
        return [item for item, _, _ in self._tile(tile, count)]

    def __call__(self, tile, cycle, count):
        if cycle in self.cycles:
            at = self.cycles.index(cycle)
            return [("N", 0) if bases[at] == "N" else (bases[at], quals[at])
                    for _, bases, quals in self._tile(tile, count)]
        rng = random.Random(f"{self.seed}:{tile}:{cycle}")
        return random_calls(rng, count)


def barcode_calls(barcodes, plan, seed, rs):
    """A calls hook for hiseq_folder and cbcl_folder that plants `barcodes` (each as long as the B
    cycles of `rs`, the B segments joined) in the B cycles. `plan` lists per cluster, cycling:
    `exact`; `mm1` and `mm2` (that many bases changed); `tie` (half of the positions where the
    barcode and the next one differ taken from the next: equal distance to both, so they must differ
    in an even number of positions); `nocall1` to `nocall3` (that many `N`); `allN`; `lowq` (exact
    bases, quality 10 on every other base); `eamss_tail` (exact bases, quality 5 to 7 on the last
    three, which EAMSS masks); `random`. The same arguments give the same calls."""
    return BarcodeCalls(barcodes, plan, seed, rs)


def barcode_params(path, header, rows, *, comments=(), crlf=False):
    """A tab-separated barcode parameter file (the BARCODE_FILE of ExtractIlluminaBarcodes, the INPUT
    of CollectIlluminaBasecallingMetrics): `comments` as `#` lines first, then the header, then one
    line per row. A cell None is empty (a tab with nothing in it); a header may repeat a label; a row
    that is a str is written as it stands (a `#` line or a blank line between rows). `crlf` ends the
    lines with a carriage return and a line feed. Source: ExtractIlluminaBarcodesTest's
    barcode file (barcode_sequence_1, barcode_name, library_name)."""
    end = "\r\n" if crlf else "\n"
    lines = [f"# {c}" for c in comments] + ["\t".join(header)]
    for row in rows:
        lines.append(row if isinstance(row, str) else "\t".join("" if cell is None else str(cell) for cell in row))
    _write(path, "".join(line + end for line in lines).encode())


def barcode_txt(path, lines, gz=False):
    """A per-tile `_barcode.txt` as ExtractIlluminaBarcodes writes it (spec-rules.md "Barcode file"):
    per cluster the B bases, `Y` or `N` (PF), the barcode, the mismatches and the mismatches to the
    second best, tab separated, one line feed each. `lines` is
    (bases, pf, barcode, mismatches, second); `gz` writes the gzip of the same text."""
    text = "".join(f"{bases}\t{pf}\t{barcode}\t{mismatches}\t{second}\n"
                   for bases, pf, barcode, mismatches, second in lines).encode()
    _write(path, _gzip(text) if gz else text)


def barcode_bz2(path, lines):
    """The same text as barcode_txt compressed with bzip2 (a name ending `.bz2`)."""
    text = "".join(f"{bases}\t{pf}\t{barcode}\t{mismatches}\t{second}\n"
                   for bases, pf, barcode, mismatches, second in lines).encode()
    _write(path, bz2.compress(text))


def lane_v3_folder(root, reads, lanes, tiles, *, seed=1, cycles_with_tiles=None, phasing_cycles=None):
    """A NovaSeq-style run folder for CollectIlluminaLaneMetrics, no data files: `RunInfo.xml`
    (`reads` is (number, cycles, is_index); `tiles` a list for every lane or {lane: [tile, ...]}), TileMetricsOut version 3 in `InterOp/C<c>.1` for each
    cycle of `cycles_with_tiles` and EmpiricalPhasingMetricsOut in `InterOp/C<c>.1` for each cycle
    of `phasing_cycles`. A cycle holds `t` records (cluster count, PF count) per lane and tile.
    Layout: fixture IlluminaLaneMetricsCollectorTest/tileRuns/NovaSeq."""
    root = Path(root)
    rng = random.Random(seed)
    run_info(root / "RunInfo.xml", reads)
    total = sum(n for _, n, _ in reads)
    cycles_with_tiles = cycles_with_tiles or [1, total]
    phasing_cycles = phasing_cycles or list(range(1, total + 1))
    tiles = tiles if isinstance(tiles, dict) else {lane: list(tiles) for lane in lanes}
    for cycle in cycles_with_tiles:
        records = []
        for lane in lanes:
            for tile in tiles[lane]:
                count = 4_000_000 + rng.randint(0, 99_999)
                records.append((lane, tile, "t", float(count), float(count - rng.randint(0, 99_999))))
        tile_metrics_v3(root / "InterOp" / f"C{cycle}.1" / "TileMetricsOut.bin", 1.5, records)
    for cycle in phasing_cycles:
        records = [(lane, tile, cycle, round(rng.uniform(0.05, 0.15), 4), round(rng.uniform(0.05, 0.15), 4))
                   for lane in lanes for tile in tiles[lane]]
        empirical_phasing(root / "InterOp" / f"C{cycle}.1" / "EmpiricalPhasingMetricsOut.bin", records)
    return root
