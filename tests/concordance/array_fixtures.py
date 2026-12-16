"""Synthetic Illumina binary array fixture builders (.bpm, .egt, .gtc) from the
public BeadArray / Infinium binary specifications for Picard 3.5.0 concordance
testing (waves W38 and W39).
"""
from __future__ import annotations

import struct
from pathlib import Path
from typing import Sequence


def encode_dotnet_string(text: str) -> bytes:
    """Encode a string with .NET BinaryWriter 7-bit-encoded length prefix."""
    raw = text.encode("ascii")
    length = len(raw)
    out = bytearray()
    while True:
        byte = length & 0x7F
        length >>= 7
        if length:
            byte |= 0x80
        out.append(byte)
        if not length:
            break
    out.extend(raw)
    return bytes(out)


def write_bpm(
    path: Path,
    loci: Sequence[dict],
    *,
    manifest_name: str = "TestChip.bpm",
    control_config: str = "",
    version: int = 4 | 0x1000,
    write_order: Sequence[int] | None = None,
) -> Path:
    """Write a binary Illumina Bead Pool Manifest (.bpm) file.

    Each locus dict supports:
      name, chrom, map_info, snp, ilmn_strand, customer_strand, norm_id,
      assay_type (0/1/2), address_a, address_b, ilmn_id, ploidy, species,
      genome_build, source, source_version, source_strand, top_genomic_seq,
      allele_a_probe_seq, allele_b_probe_seq, source_seq, exp_clusters,
      intensity_only, locus_version (6/7/8), fracs (a,c,t,g), ref_strand.
    """
    n = len(loci)
    out = bytearray()
    out.extend(b"BPM")
    out.append(1)  # fileVersion
    out.extend(struct.pack("<i", version))
    out.extend(encode_dotnet_string(manifest_name))
    out.extend(encode_dotnet_string(control_config))
    out.extend(struct.pack("<i", n))
    # Index block (1-based ints)
    for i in range(n):
        out.extend(struct.pack("<i", i + 1))
    # Names
    for loc in loci:
        out.extend(encode_dotnet_string(loc["name"]))
    # Raw normalization IDs (signed byte)
    for loc in loci:
        out.extend(struct.pack("<b", loc.get("norm_id", 2)))
    # Locus entries (optionally in custom write_order to test index reordering)
    order = list(range(n)) if write_order is None else list(write_order)
    for idx in order:
        loc = loci[idx]
        lver = loc.get("locus_version", 8)
        assay_type = loc.get("assay_type", 0)
        address_a = loc.get("address_a", 10000 + idx)
        address_b = loc.get("address_b", 0 if assay_type == 0 else 20000 + idx)
        out.extend(struct.pack("<i", lver))
        out.extend(encode_dotnet_string(loc.get("ilmn_id", f"ilmn_{idx}")))
        out.extend(encode_dotnet_string(loc["name"]))
        out.extend(encode_dotnet_string(""))
        out.extend(encode_dotnet_string(""))
        out.extend(encode_dotnet_string(""))
        out.extend(struct.pack("<i", idx + 1))
        out.extend(encode_dotnet_string(""))
        out.extend(encode_dotnet_string(loc.get("ilmn_strand", "TOP")))
        out.extend(encode_dotnet_string(loc.get("snp", "[A/G]")))
        out.extend(encode_dotnet_string(loc.get("chrom", "1")))
        out.extend(encode_dotnet_string(loc.get("ploidy", "diploid")))
        out.extend(encode_dotnet_string(loc.get("species", "Homo sapiens")))
        out.extend(encode_dotnet_string(str(loc.get("map_info", 1000 + idx))))
        out.extend(encode_dotnet_string(loc.get("top_genomic_seq", "")))
        out.extend(encode_dotnet_string(loc.get("customer_strand", "TOP")))
        out.extend(struct.pack("<i", address_a))
        out.extend(struct.pack("<i", address_b))
        out.extend(encode_dotnet_string(loc.get("allele_a_probe_seq", "")))
        out.extend(encode_dotnet_string(loc.get("allele_b_probe_seq", "")))
        out.extend(encode_dotnet_string(loc.get("genome_build", "37.1")))
        out.extend(encode_dotnet_string(loc.get("source", "dbSNP")))
        out.extend(encode_dotnet_string(loc.get("source_version", "138")))
        out.extend(encode_dotnet_string(loc.get("source_strand", "TOP")))
        out.extend(encode_dotnet_string(loc.get("source_seq", "")))
        out.extend(struct.pack("<b", 0))  # unused byte
        out.extend(struct.pack("<b", loc.get("exp_clusters", 3)))
        out.extend(struct.pack("<b", 1 if loc.get("intensity_only", False) else 0))
        out.extend(struct.pack("<b", assay_type))
        if lver >= 7:
            fa, fc, ft, fg = loc.get("fracs", (0.25, 0.25, 0.25, 0.25))
            out.extend(struct.pack("<ffff", fa, fc, ft, fg))
        if lver == 8:
            out.extend(encode_dotnet_string(loc.get("ref_strand", "+")))
    path.write_bytes(bytes(out))
    return path


def write_egt(
    path: Path,
    entries: Sequence[dict],
    *,
    manifest_name: str = "TestChip.bpm",
    file_version: int = 3,
    gentrain_version: int = 9,
) -> Path:
    """Write a binary Illumina Infinium cluster (.egt) file.

    Each entry dict supports:
      name, total_score (float), n (3 ints), dev_r/mean_r/dev_theta/mean_theta (3 floats each).
    """
    out = bytearray()
    # Header
    out.extend(struct.pack("<i", file_version))
    out.extend(encode_dotnet_string("1.0"))  # gencallVersion
    out.extend(encode_dotnet_string("2.0"))  # clusterVersion
    out.extend(encode_dotnet_string("3.0"))  # callVersion
    out.extend(encode_dotnet_string("1.0"))  # normalizationVersion
    out.extend(encode_dotnet_string("1/1/2020"))  # dateCreated
    out.append(1)  # isWGT
    out.extend(encode_dotnet_string(manifest_name))
    # Data
    out.extend(struct.pack("<i", gentrain_version))
    out.extend(encode_dotnet_string(manifest_name))
    out.extend(struct.pack("<i", len(entries)))
    for e in entries:
        n = e.get("n", (10, 20, 15))
        dev_r = e.get("dev_r", (0.05, 0.06, 0.05))
        mean_r = e.get("mean_r", (1.0, 1.1, 1.0))
        dev_t = e.get("dev_theta", (0.02, 0.03, 0.02))
        mean_t = e.get("mean_theta", (0.05, 0.5, 0.95))
        out.extend(struct.pack("<3i", *n))
        out.extend(struct.pack("<3f", *dev_r))
        out.extend(struct.pack("<3f", *mean_r))
        out.extend(struct.pack("<3f", *dev_t))
        out.extend(struct.pack("<3f", *mean_t))
        out.extend(b"\x00" * (15 * 4))  # 15 unused floats
    for e in entries:
        out.extend(struct.pack("<f", 0.5))  # cSepScore
        out.extend(struct.pack("<f", e.get("total_score", 0.85)))
        out.extend(struct.pack("<f", 0.85))  # original score
        out.append(0)  # bool
    # 1-byte-length-prefixed skipped strings
    for _ in entries:
        out.append(0)
    # rsNames
    for e in entries:
        out.extend(encode_dotnet_string(e["name"]))
    path.write_bytes(bytes(out))
    return path


def write_gtc(path: Path, **overrides) -> Path:
    """Write a binary Illumina Infinium genotype (.gtc) file."""
    n = overrides.get("num_snps", 3)
    file_version = overrides.get("file_version", 5)
    raw_x = overrides.get("raw_x", [1000, 2000, 3000][:n])
    raw_y = overrides.get("raw_y", [3000, 2000, 1000][:n])
    genotypes = overrides.get("genotypes", [1, 2, 3][:n])
    base_calls = overrides.get("base_calls", [b"AA", b"AG", b"GG"][:n])
    scores = overrides.get("genotype_scores", [0.91234, 0.85678, 0.77777][:n])
    bafs = overrides.get("b_allele_freqs", [0.01, 0.50, 0.99][:n])
    lrrs = overrides.get("log_r_ratios", [0.05, -0.02, 0.01][:n])
    ctrl_x = overrides.get("raw_control_x", [500, 600])
    ctrl_y = overrides.get("raw_control_y", [700, 800])
    xforms = overrides.get(
        "transformations",
        [
            # version, offX, offY, scaleX, scaleY, shear, theta, r1..r6
            (1, 100.0, 100.0, 1000.0, 1000.0, 0.01, 0.02, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        ],
    )

    omit = set(overrides.get("omit_tags", ()))
    # Build (tag_id, inline_offset_or_None, payload_bytes)
    entries: list[tuple[int, int | None, bytes]] = [
        (1, n, b""),
        (2, overrides.get("ploidy", 2), b""),
        (3, overrides.get("ploidy_type", 1), b""),
        (10, None, encode_dotnet_string(overrides.get("sample_name", "S1"))),
        (11, None, encode_dotnet_string(overrides.get("sample_plate", "P1"))),
        (12, None, encode_dotnet_string(overrides.get("sample_well", "A01"))),
        (100, None, encode_dotnet_string(overrides.get("cluster_file", "Test.egt"))),
        (101, None, encode_dotnet_string(overrides.get("snp_manifest", "Test.bpm"))),
        (200, None, encode_dotnet_string(overrides.get("imaging_date", "2020-01-01"))),
        (201, None, encode_dotnet_string(overrides.get("autocall_date", "2020-01-02"))),
        (300, None, encode_dotnet_string(overrides.get("autocall_version", "2.0.0"))),
        (
            400,
            None,
            struct.pack("<i", len(xforms))
            + b"".join(struct.pack("<i12f", *xf) for xf in xforms),
        ),
        (500, None, struct.pack("<i", len(ctrl_x)) + struct.pack(f"<{len(ctrl_x)}H", *ctrl_x)),
        (501, None, struct.pack("<i", len(ctrl_y)) + struct.pack(f"<{len(ctrl_y)}H", *ctrl_y)),
        (1000, None, struct.pack("<i", len(raw_x)) + struct.pack(f"<{len(raw_x)}H", *raw_x)),
        (1001, None, struct.pack("<i", len(raw_y)) + struct.pack(f"<{len(raw_y)}H", *raw_y)),
        (
            1002,
            None,
            struct.pack("<i", len(genotypes)) + struct.pack(f"<{len(genotypes)}b", *genotypes),
        ),
        (1003, None, struct.pack("<i", len(base_calls)) + b"".join(base_calls)),
        (1004, None, struct.pack("<i", len(scores)) + struct.pack(f"<{len(scores)}f", *scores)),
        (
            1005,
            None,
            encode_dotnet_string(overrides.get("scanner_name", "iScan1"))
            + struct.pack(
                "<ii",
                overrides.get("pmt_green", 500),
                overrides.get("pmt_red", 600),
            )
            + encode_dotnet_string(overrides.get("scanner_version", "3.0"))
            + encode_dotnet_string(overrides.get("imaging_user", "op")),
        ),
        (1006, None, struct.pack("<f", overrides.get("call_rate", 0.99))),
        (1007, None, overrides.get("gender", "F").encode("ascii")[:1]),
        (1008, None, struct.pack("<f", overrides.get("log_r_dev", 0.12))),
        (1009, None, struct.pack("<f", overrides.get("p10_gc", 0.75))),
        (1010, None, struct.pack("<i", overrides.get("dx", 42))),
        (
            1011,
            None,
            struct.pack(
                "<fiii",
                overrides.get("p50_gc", 0.85),
                overrides.get("num_calls", n),
                overrides.get("num_no_calls", 0),
                overrides.get("num_intensity_only", 0),
            ),
        ),
        (1012, None, struct.pack("<i", len(bafs)) + struct.pack(f"<{len(bafs)}f", *bafs)),
        (1013, None, struct.pack("<i", len(lrrs)) + struct.pack(f"<{len(lrrs)}f", *lrrs)),
        (
            1014,
            None,
            struct.pack("<3H", *overrides.get("red_percentiles", (100, 1500, 5000))),
        ),
        (
            1015,
            None,
            struct.pack("<3H", *overrides.get("green_percentiles", (120, 1600, 5200))),
        ),
        (1016, None, encode_dotnet_string(overrides.get("sentrix_barcode", "1234567890_R01C01"))),
    ]
    entries = [e for e in entries if e[0] not in omit]

    header_len = 3 + 1 + 4 + len(entries) * 6
    toc_bytes = bytearray()
    body_bytes = bytearray()
    cur_offset = header_len
    for tag_id, inline_val, payload in entries:
        if inline_val is not None:
            toc_bytes.extend(struct.pack("<hi", tag_id, inline_val))
        else:
            toc_bytes.extend(struct.pack("<hi", tag_id, cur_offset))
            body_bytes.extend(payload)
            cur_offset += len(payload)

    out = bytearray()
    out.extend(b"gtc")
    out.extend(struct.pack("<b", file_version))
    out.extend(struct.pack("<i", len(entries)))
    out.extend(toc_bytes)
    out.extend(body_bytes)
    path.write_bytes(bytes(out))
    return path
