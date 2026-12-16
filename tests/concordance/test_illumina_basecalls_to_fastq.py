"""IlluminaBasecallsToFastq against Picard 3.5.0: every FASTQ file byte-for-byte
(gzip files compared after decompression), optional .md5 on uncompressed FASTQ,
METRICS_FILE body with MATCH_BARCODES_INLINE=true, and exit status on errors.
"""
import gzip
import hashlib
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS, ROOT
from run_picard import picard_env

TOOL = "IlluminaBasecallsToFastq"
DATA = ROOT / "tests" / "data" / "illumina"
BASECALLS = Path("Data") / "Intensities" / "BaseCalls"


def env():
    out = picard_env()
    out["JAVA_OPTS"] = "-Duser.language=en -Duser.country=US"
    return out


def metrics_body(path: Path) -> str:
    lines = path.read_text().split("\n")
    return "\n".join(
        l for l in lines if not l.startswith("## htsjdk") and not l.startswith("# ")
    )


def fastq_bytes(path: Path) -> bytes:
    raw = path.read_bytes()
    return gzip.decompress(raw) if path.name.endswith(".gz") else raw


def run_pair(tmp_path: Path, build_args):
    pdir = tmp_path / "picard"
    bdir = tmp_path / "bammetrics"
    pdir.mkdir(parents=True, exist_ok=True)
    bdir.mkdir(parents=True, exist_ok=True)
    p_args = build_args(pdir)
    b_args = build_args(bdir)
    p = subprocess.run(
        ["picard", TOOL, *p_args], capture_output=True, text=True, env=env()
    )
    b = subprocess.run(
        [str(BAMMETRICS), TOOL, *b_args], capture_output=True, text=True, env=env()
    )
    return p, b, pdir, bdir


def assert_dirs_equal(pdir: Path, bdir: Path, ignore=()):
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
        if rel.name.endswith(".fastq") or rel.name.endswith(".fastq.gz"):
            assert fastq_bytes(bf) == fastq_bytes(pf), f"FASTQ mismatch in {rel}"
        elif rel.name.endswith(".md5"):
            if not rel.name.endswith(".gz.md5"):
                assert bf.read_text() == pf.read_text(), f"MD5 mismatch in {rel}"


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
    "name,folder,rs,extra",
    [
        ("casava_default", "25T8B25T", "25T8B25T", ["MACHINE_NAME=M1", "FLOWCELL_BARCODE=FC1"]),
        ("illumina_fmt", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA"]),
        ("gzip", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "COMPRESS_OUTPUTS=true"]),
        ("unsorted", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "SORT=false"]),
        ("no_eamss", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "APPLY_EAMSS_FILTER=false"]),
        ("pf_only", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "INCLUDE_NON_PF_READS=false"]),
        ("skip_and_mol", "25T8B25T", "20T5S4M4M25T", ["READ_NAME_FORMAT=ILLUMINA"]),
        ("quality_trim", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "TRIMMING_QUALITY=20", "MIN_TRIMMED_LENGTH=10"]),
        ("adapter_trim", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "ADAPTERS_TO_CHECK=PAIRED_END", "ADAPTERS_TO_CHECK=INDEXED"]),
        ("tile_limit", "25T8B25T", "25T8B25T", ["READ_NAME_FORMAT=ILLUMINA", "FIRST_TILE=1101", "TILE_LIMIT=1"]),
        ("dual_bc", "25T8B8B25T", "25T8B8B25T", ["MACHINE_NAME=M2", "FLOWCELL_BARCODE=FC2"]),
        ("cbcl_non_demux", "151T8B8B151T_cbcl", "151T8B8B151T", ["MACHINE_NAME=NS1", "FLOWCELL_BARCODE=FC3"]),
    ],
)
def test_non_demux_matches_picard(tmp_path, name, folder, rs, extra):
    bc_dir = DATA / folder / BASECALLS
    p, b, pdir, bdir = run_pair(
        tmp_path,
        lambda d: [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            f"READ_STRUCTURE={rs}",
            f"OUTPUT_PREFIX={d / 'sample'}",
            "RUN_BARCODE=run15",
            *extra,
        ],
    )
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_dirs_equal(pdir, bdir)


def test_demux_from_barcodes_dir_matches_picard(tmp_path):
    bc_dir = DATA / "25T8B25T" / BASECALLS
    bcs_dir = tmp_path / "barcodes"
    make_barcode_files(bc_dir, "25T8B25T", 1, ["CAACTCTC", "ACAGGTAT"], bcs_dir)

    def args(d: Path):
        mp = d / "multiplex.params"
        mp.write_text(
            "OUTPUT_PREFIX\tBARCODE_1\n"
            f"{d / 's1'}\tCAACTCTC\n"
            f"{d / 's2'}\tCAACTCTG\n"
            f"{d / 'un'}\tN\n"
        )
        return [
            f"BASECALLS_DIR={bc_dir}",
            f"BARCODES_DIR={bcs_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"MULTIPLEX_PARAMS={mp}",
            "RUN_BARCODE=run15",
            "MACHINE_NAME=M1",
            "FLOWCELL_BARCODE=FC1",
        ]

    p, b, pdir, bdir = run_pair(tmp_path, args)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_dirs_equal(pdir, bdir, ignore=("multiplex.params",))


def test_demux_inline_with_metrics_matches_picard(tmp_path):
    bc_dir = DATA / "25T8B25T" / BASECALLS

    def args(d: Path):
        mp = d / "multiplex.params"
        mp.write_text(
            "OUTPUT_PREFIX\tBARCODE_1\n"
            f"{d / 's1'}\tCAACTCTC\n"
            f"{d / 's2'}\tCAACTCTG\n"
            f"{d / 'un'}\tN\n"
        )
        return [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"MULTIPLEX_PARAMS={mp}",
            "RUN_BARCODE=run15",
            "MACHINE_NAME=M1",
            "FLOWCELL_BARCODE=FC1",
            "MATCH_BARCODES_INLINE=true",
            f"METRICS_FILE={d / 'metrics.txt'}",
        ]

    p, b, pdir, bdir = run_pair(tmp_path, args)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_dirs_equal(pdir, bdir, ignore=("multiplex.params", "metrics.txt"))
    assert metrics_body(bdir / "metrics.txt") == metrics_body(pdir / "metrics.txt")


def test_create_md5_file_writes_valid_digests(tmp_path):
    """Picard's ClusterToFastqWriter checks Defaults.CREATE_MD5 instead of CREATE_MD5_FILE;
    bammetrics honors CREATE_MD5_FILE and writes matching FASTQs plus valid .md5 digests."""
    bc_dir = DATA / "25T8B25T" / BASECALLS
    p, b, pdir, bdir = run_pair(
        tmp_path,
        lambda d: [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"OUTPUT_PREFIX={d / 'sample'}",
            "RUN_BARCODE=run15",
            "READ_NAME_FORMAT=ILLUMINA",
            "CREATE_MD5_FILE=true",
        ],
    )
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    for fq in sorted(pdir.glob("*.fastq")):
        bfq = bdir / fq.name
        assert bfq.read_bytes() == fq.read_bytes()
        md5_file = bdir / f"{fq.name}.md5"
        assert md5_file.exists()
        assert md5_file.read_text().strip() == hashlib.md5(bfq.read_bytes()).hexdigest()


def test_demux_dual_cbcl_inline_matches_picard(tmp_path):
    bc_dir = DATA / "151T8B8B151T_cbcl" / BASECALLS
    rows = [
        line.split("\t")
        for line in (bc_dir / "barcodeData.1").read_text().splitlines()[1:]
        if line.strip()
    ]
    chosen = rows[:2]

    def args(d: Path):
        mp = d / "multiplex.params"
        lines = ["OUTPUT_PREFIX\tBARCODE_1\tBARCODE_2"]
        for i, r in enumerate(chosen):
            lines.append(f"{d / f's{i}'}\t{r[2]}\t{r[3]}")
        lines.append(f"{d / 'un'}\tN\tN")
        mp.write_text("\n".join(lines) + "\n")
        return [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            "READ_STRUCTURE=151T8B8B151T",
            f"MULTIPLEX_PARAMS={mp}",
            "RUN_BARCODE=run15",
            "READ_NAME_FORMAT=ILLUMINA",
            "MATCH_BARCODES_INLINE=true",
            "COMPRESS_OUTPUTS=true",
        ]

    p, b, pdir, bdir = run_pair(tmp_path, args)
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_dirs_equal(pdir, bdir, ignore=("multiplex.params",))


def test_ignore_unexpected_barcodes(tmp_path):
    bc_dir = DATA / "25T8B25T" / BASECALLS
    bcs_dir = tmp_path / "barcodes"
    make_barcode_files(bc_dir, "25T8B25T", 1, ["CAACTCTC", "ACAGGTAT"], bcs_dir)

    def args(d: Path, ignore_flag: bool):
        mp = d / "multiplex.params"
        mp.write_text(
            "OUTPUT_PREFIX\tBARCODE_1\n"
            f"{d / 's1'}\tCAACTCTC\n"
            f"{d / 'un'}\tN\n"
        )
        return [
            f"BASECALLS_DIR={bc_dir}",
            f"BARCODES_DIR={bcs_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"MULTIPLEX_PARAMS={mp}",
            "RUN_BARCODE=run15",
            "READ_NAME_FORMAT=ILLUMINA",
            f"IGNORE_UNEXPECTED_BARCODES={'true' if ignore_flag else 'false'}",
        ]

    p, b, pdir, bdir = run_pair(tmp_path / "ign", lambda d: args(d, True))
    assert p.returncode == 0, p.stderr
    assert b.returncode == 0, b.stderr
    assert_dirs_equal(pdir, bdir, ignore=("multiplex.params",))

    p2, b2, _, _ = run_pair(tmp_path / "fail", lambda d: args(d, False))
    assert p2.returncode != 0
    assert b2.returncode != 0
    assert "not expected" in b2.stderr


@pytest.mark.parametrize(
    "name,extra,needle",
    [
        ("no_machine", [], "MACHINE_NAME is required"),
        ("one_adapter", ["READ_NAME_FORMAT=ILLUMINA", "FIVE_PRIME_ADAPTER=ACGT"], "THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER"),
        ("bad_first_tile", ["READ_NAME_FORMAT=ILLUMINA", "FIRST_TILE=9999"], "firstTile=9999"),
    ],
)
def test_error_parity(tmp_path, name, extra, needle):
    bc_dir = DATA / "25T8B25T" / BASECALLS
    p, b, _, _ = run_pair(
        tmp_path,
        lambda d: [
            f"BASECALLS_DIR={bc_dir}",
            "LANE=1",
            "READ_STRUCTURE=25T8B25T",
            f"OUTPUT_PREFIX={d / 'out'}",
            "RUN_BARCODE=run15",
            *extra,
        ],
    )
    assert p.returncode != 0
    assert b.returncode != 0
    assert needle in b.stderr
