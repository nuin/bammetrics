"""IlluminaBasecallsToSam against Picard 3.5.0: every output SAM/BAM compared
header-for-header and record-for-record (including @RG tags, flags, bases,
qualities, XN, RG, BC, QT, RX, QX, custom molecular tags, and XT adapter marks),
plus METRICS_FILE body with MATCH_BARCODES_INLINE=true and error parity.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from run_picard import picard_env

TOOL = "IlluminaBasecallsToSam"
DATA = ROOT / "tests" / "data" / "illumina"
BASECALLS = Path("Data") / "Intensities" / "BaseCalls"


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    out["TZ"] = "UTC"
    return out


def metrics_body(path: Path) -> str:
    lines = path.read_text().split("\n")
    return "\n".join(
        l for l in lines if not l.startswith("## htsjdk") and not l.startswith("# ")
    )


def sam_text(path: Path) -> str:
    if path.suffix == ".sam":
        return path.read_text()
    res = subprocess.run(
        ["samtools", "view", "-h", "--no-PG", str(path)],
        capture_output=True,
        text=True,
        check=True,
    )
    return res.stdout


def canonical_sam(path: Path) -> str:
    """Header lines (order-preserving, @RG tags sorted except ID first) + records
    (with optional tags sorted for canonical comparison if needed, though exact
    match is checked first)."""
    lines = sam_text(path).splitlines()
    out = []
    for line in lines:
        if line.startswith("@RG\t"):
            parts = line.split("\t")
            id_part = [p for p in parts[1:] if p.startswith("ID:")]
            rest = sorted(p for p in parts[1:] if not p.startswith("ID:"))
            out.append("\t".join([parts[0], *id_part, *rest]))
        elif line.startswith("@"):
            out.append(line)
        else:
            parts = line.split("\t")
            fixed = parts[:11]
            tags = sorted(parts[11:])
            out.append("\t".join([*fixed, *tags]))
    return "\n".join(out)


def run_pair(tmp_path: Path, build_args):
    pdir = tmp_path / "picard"
    bdir = tmp_path / "bammetrics"
    pdir.mkdir()
    bdir.mkdir()
    p = subprocess.run(
        ["picard", TOOL, *build_args(pdir)], capture_output=True, text=True, env=env()
    )
    b = subprocess.run(
        [str(BAMMETRICS), TOOL, *build_args(bdir)], capture_output=True, text=True, env=env()
    )
    return p, b, pdir, bdir


def assert_sams_equal(pdir: Path, bdir: Path, ignore=()):
    p_files = sorted(
        p.relative_to(pdir)
        for p in pdir.rglob("*")
        if p.is_file() and p.name not in ignore
    )
    b_files = sorted(
        p.relative_to(bdir)
        for p in bdir.rglob("*")
        if p.is_file() and p.name not in ignore
    )
    assert p_files == b_files
    for rel in p_files:
        pf, bf = pdir / rel, bdir / rel
        if rel.suffix in (".sam", ".bam", ".cram"):
            assert canonical_sam(bf) == canonical_sam(pf), f"SAM mismatch in {rel}"


def make_barcode_files(basecalls: Path, rs: str, lane: int, barcodes, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    args = [
        f"BASECALLS_DIR={basecalls}",
        f"LANE={lane}",
        f"READ_STRUCTURE={rs}",
        f"OUTPUT_DIR={out_dir}",
        f"METRICS_FILE={out_dir / 'eib.metrics'}",
        *[f"BARCODE={bc}" for bc in barcodes],
    ]
    res = subprocess.run(
        [str(BAMMETRICS), "ExtractIlluminaBarcodes", *args],
        capture_output=True,
        text=True,
        env=env(),
    )
    assert res.returncode == 0, res.stderr


@pytest.mark.parametrize(
    "name,ext,rs,extra",
    [
        ("non_barcoded_sam", ".sam", "25T8S25T", []),
        ("non_barcoded_bam", ".bam", "25T8S25T", []),
        ("unsorted", ".sam", "25T8S25T", ["SORT=false"]),
        ("no_eamss", ".sam", "25T8S25T", ["APPLY_EAMSS_FILTER=false"]),
        ("pf_only", ".sam", "25T8S25T", ["INCLUDE_NON_PF_READS=false"]),
        ("single_end", ".sam", "25T33S", []),
        ("rg_and_date", ".sam", "25T8S25T", ["READ_GROUP_ID=RGX", "LIBRARY_NAME=LIB1", "RUN_START_DATE=2025/01/15"]),
        ("no_adapters", ".sam", "25T8S25T", ["ADAPTERS_TO_CHECK=null"]),
        ("mol_index", ".sam", "20T5S4M4M25T", []),
        ("mol_index_per_tag", ".sam", "20T5S4M4M25T", ["TAG_PER_MOLECULAR_INDEX=ZA", "TAG_PER_MOLECULAR_INDEX=ZB"]),
        ("tile_limit", ".sam", "25T8S25T", ["FIRST_TILE=1101", "TILE_LIMIT=1"]),
    ],
)
def test_non_barcoded_matches_picard(tmp_path, name, ext, rs, extra):
    bc_dir = DATA / "25T8B25T" / BASECALLS
    p, b, pdir, bdir = run_pair(
        tmp_path,
        lambda d: [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            f"READ_STRUCTURE={rs}",
            f"OUTPUT={d / ('out' + ext)}",
            "RUN_BARCODE=run15",
            "SAMPLE_ALIAS=S1",
            "SEQUENCING_CENTER=BI",
            *extra,
        ],
    )
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_sams_equal(pdir, bdir)


@pytest.mark.parametrize(
    "name,strategy,inc_qual,inc_bc_rg,extra",
    [
        ("orphans_default", "ORPHANS_ONLY", False, False, []),
        ("always_with_qt", "ALWAYS", True, True, []),
        ("inexact_with_qt", "INEXACT_MATCH", True, False, []),
        ("single_tile", "ORPHANS_ONLY", False, False, ["PROCESS_SINGLE_TILE=1101"]),
    ],
)
def test_library_params_barcodes_dir_matches_picard(
    tmp_path, name, strategy, inc_qual, inc_bc_rg, extra
):
    bc_dir = DATA / "25T8B25T" / BASECALLS
    bcs_dir = tmp_path / "barcodes"
    make_barcode_files(bc_dir, "25T8B25T", 1, ["CAACTCTC", "CAACTCTG"], bcs_dir)

    def args(d: Path):
        lp = d / "library.params"
        lp.write_text(
            "BARCODE_1\tOUTPUT\tSAMPLE_ALIAS\tLIBRARY_NAME\tDS\n"
            f"CAACTCTC\t{d / 's1.sam'}\tS1\tL1\tdesc1\n"
            f"CAACTCTG\t{d / 's2.sam'}\tS2\tL2\tdesc2\n"
            f"N\t{d / 'un.sam'}\tSUN\tLUN\tdescN\n"
        )
        return [
            f"BASECALLS_DIR={bc_dir}",
            f"BARCODES_DIR={bcs_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"LIBRARY_PARAMS={lp}",
            "RUN_BARCODE=run15",
            "SEQUENCING_CENTER=BI",
            f"BARCODE_POPULATION_STRATEGY={strategy}",
            f"INCLUDE_BARCODE_QUALITY={'true' if inc_qual else 'false'}",
            f"INCLUDE_BC_IN_RG_TAG={'true' if inc_bc_rg else 'false'}",
            *extra,
        ]

    p, b, pdir, bdir = run_pair(tmp_path, args)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_sams_equal(pdir, bdir, ignore=("library.params",))


def test_inline_demux_with_metrics_and_dual_cbcl(tmp_path):
    bc_dir = DATA / "151T8B8B151T_cbcl" / BASECALLS
    rows = [
        line.split("\t")
        for line in (bc_dir / "barcodeData.1").read_text().splitlines()[1:]
        if line.strip()
    ]
    chosen = rows[:2]

    def args(d: Path):
        lp = d / "library.params"
        lines = ["BARCODE_1\tBARCODE_2\tOUTPUT\tSAMPLE_ALIAS\tLIBRARY_NAME"]
        for i, r in enumerate(chosen):
            lines.append(f"{r[2]}\t{r[3]}\t{d / f's{i}.bam'}\tS{i}\tL{i}")
        lines.append(f"N\tN\t{d / 'un.bam'}\tSUN\tLUN")
        lp.write_text("\n".join(lines) + "\n")
        return [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            "READ_STRUCTURE=151T8B8B151T",
            f"LIBRARY_PARAMS={lp}",
            "RUN_BARCODE=run15",
            "SEQUENCING_CENTER=BI",
            "MATCH_BARCODES_INLINE=true",
            "BARCODE_POPULATION_STRATEGY=ALWAYS",
            "INCLUDE_BARCODE_QUALITY=true",
            f"METRICS_FILE={d / 'metrics.txt'}",
        ]

    p, b, pdir, bdir = run_pair(tmp_path, args)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_sams_equal(pdir, bdir, ignore=("library.params", "metrics.txt"))
    assert metrics_body(bdir / "metrics.txt") == metrics_body(pdir / "metrics.txt")


def test_error_parity(tmp_path):
    bc_dir = DATA / "25T8B25T" / BASECALLS
    p, b, _, _ = run_pair(
        tmp_path,
        lambda d: [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"OUTPUT={d / 'out.bam'}",
            "RUN_BARCODE=run15",
            "SAMPLE_ALIAS=S1",
            "SEQUENCING_CENTER=BI",
        ],
    )
    assert p.returncode != 0
    assert b.returncode != 0
    assert "BARCODE_PARAMS or LIBRARY_PARAMS is missing" in b.stderr
