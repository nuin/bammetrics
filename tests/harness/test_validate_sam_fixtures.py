"""The ValidateSamFile corpus (waves W29 to W31): tests/data/validate_sam and its generator.

No Picard and no release build. The committed files must equal what the generator
writes (a stable generator, not proof it writes the records Picard was probed with:
that is the Picard run of tests/concordance/test_validate_sam_file.py), every case
carries a wave and its rules, the expected reports are copied with the file URI as
`<uri>`, and the files of `--many` make no tree bin in a Java HashMap.
"""
import collections
import hashlib
import struct
import sys
import zlib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "data"))
sys.path.insert(0, str(ROOT / "tests" / "concordance"))

import make_validate_sam_fixtures as gen  # noqa: E402
import raw_bam  # noqa: E402

CORPUS = ROOT / "tests" / "data" / "validate_sam"
PROBES = ROOT / ".superpowers" / "sdd" / "w29-validate-sam-1" / "probes" / "out"
PROBES_30 = ROOT / ".superpowers" / "sdd" / "w30-validate-sam-2" / "probes"
PROBES_31 = ROOT / ".superpowers" / "sdd" / "w31-validate-sam-3" / "probes" / "work"
# The probe directories of wave W31 in the order they were run; a later one wins (out7 over out).
PROBE_DIRS_31 = ("out", "out3", "out4", "out5", "out6", "out7", "out_lg")
# The two cases W31 added before their Picard run: no expected file until Task 5.
NEW_31 = {"c_no_eof_small", "c_crai_unmapped"}
W31 = CORPUS / "w31"
# The runs of the W30 probes that are not corpus cases: the three path spellings and the batch.
PATH_PROBES = {"dot", "dotdot", "slash", "batch"}
# The six cases W30 added before their Picard run: no expected file until Task 5.
NEW_30 = {
    "h_long_ref_alt_order",
    "r_order_duplicate_unscored",
    "r_nm_mapped_star@ref",
    "s_gz_header_errors",
    "s_bgzf_header_errors",
    "s_gz_truncated",
}
NEW_CASES = {
    "crash_flag_then_bad_op",
    "crash_quality_94_second",
    "crash_cspi_put_twice",
    "crash_tag_type",
    "flag_bad_then_short",
    "mate_not_found_unmatched3",
    "name_length_zero_tag_after",
    "name_length_zero_cigar_after",
}
WAVE_30_OLD = {
    "empty_dictionary_mapped",
    "no_hd_no_rg",
    "y_no_nm",
    "y_no_nm_bad_cigar",
    "x_many_in_one_record",
}
# Files of the corpus directory the generator does not write: types.tsv is
# copied from htsjdk 5.0.0 SAMValidationError.java (Task 3 of W29).
COPIED = {"types.tsv"}
# The types of the header, read group and tag rules of wave W30.
WAVE_30_TYPES = {
    "MISSING_READ_GROUP",
    "RECORD_MISSING_READ_GROUP",
    "MISSING_TAG_NM",
    "MISSING_SEQUENCE_DICTIONARY",
    "READ_GROUP_NOT_FOUND",
}


@pytest.fixture(scope="module")
def regenerated(tmp_path_factory):
    out = tmp_path_factory.mktemp("regen")
    gen.write_all(out)
    return out


def test_same_bytes_twice(regenerated, tmp_path):
    gen.write_all(tmp_path)
    names = sorted(p.name for p in regenerated.iterdir())
    assert names == sorted(p.name for p in tmp_path.iterdir())
    for name in names:
        assert (regenerated / name).read_bytes() == (tmp_path / name).read_bytes(), name


def test_committed_equal_regenerated(regenerated):
    committed = sorted(
        p.name for p in CORPUS.iterdir() if p.is_file() and p.name not in COPIED
    )
    # w31/ (a directory) is not in `committed`: its bytes are the probe's, never regenerated
    assert committed == sorted(p.name for p in regenerated.iterdir())
    for name in committed:
        assert (CORPUS / name).read_bytes() == (regenerated / name).read_bytes(), name


def wave_29_names():
    return {n for n, c in gen.CASES.items() if c.wave == 29} | WAVE_30_OLD


def test_probe_cases_all_present():
    assert len(gen.CASES) == 370
    assert len(wave_29_names()) == 129
    assert len(wave_29_names() - NEW_CASES) == 121
    assert NEW_CASES <= set(gen.CASES)
    if not PROBES.is_dir():
        pytest.skip("the probe outputs are not in this checkout")
    probed = {
        p.name.split(".")[0] for p in PROBES.iterdir() if p.name.endswith(".VERBOSE.txt")
    }
    bam_cases = {n for n in probed if not n.startswith("sam_")}
    assert bam_cases == wave_29_names() - NEW_CASES


def test_probe_runs_all_present():
    """Every run of the W30 probes is a row, `s_order_coord` of the first batch renamed."""
    if not PROBES_30.is_dir():
        pytest.skip("the W30 probe outputs are not in this checkout")
    runs = set()
    for directory in ("out", "out2", "out3", "out4"):
        codes = PROBES_30 / directory / "codes.txt"
        if codes.exists():
            for line in codes.read_text().splitlines():
                name = line.split("\t")[0].rsplit(".", 1)[0]
                if directory == "out" and name == "s_order_coord":
                    name = "s_unknown_rname_second"
                runs.add(name)
    assert not runs & PATH_PROBES
    assert len(runs) == 135
    assert runs <= set(gen.CASES)
    assert {n for n, c in gen.CASES.items() if c.wave == 30} - runs - WAVE_30_OLD == NEW_30


def test_each_case_has_wave_and_rules():
    rows = [line.split("\t") for line in (CORPUS / "cases.tsv").read_text().splitlines()]
    assert rows[0] == ["case", "wave", "input", "args", "rules", "note"]
    assert [r[0] for r in rows[1:]] == list(gen.CASES)
    assert (CORPUS / "cases.tsv").read_text() == gen.tsv()
    for name, case in gen.CASES.items():
        assert case.wave in (29, 30, 31), name
        types = set(filter(None, case.rules.split(",")))
        assert case.rules == ",".join(sorted(types)), f"{name}: rules not sorted"
        assert types or case.note, f"{name}: no rule and no note"
        assert all(t.isupper() or "_" in t for t in types), name
        if case.wave == 29:
            assert not types & WAVE_30_TYPES, f"{name} holds a wave 30 type"
    assert WAVE_30_OLD <= {n for n, c in gen.CASES.items() if c.wave == 30}


def test_w30_rows_count():
    waves = collections.Counter(c.wave for c in gen.CASES.values())
    assert waves == {29: 124, 30: 146, 31: 100}
    assert len(gen.CASES) == 370


def test_new_cases_present():
    for name in NEW_30:
        assert name in gen.CASES and gen.CASES[name].wave == 30, name
        assert (CORPUS / "expected" / f"{name}.VERBOSE.txt").is_file(), name
        assert (CORPUS / gen.CASES[name].input).is_file(), name
    assert gen.CASES["r_nm_mapped_star@ref"].args == ("R=ref.fa",)
    assert gen.CASES["h_long_ref_alt_order"].rules == "REF_SEQ_TOO_LONG_FOR_BAI"
    gz = (CORPUS / "s_gz_header_errors.sam.gz").read_bytes()
    assert gz[:2] == b"\x1f\x8b" and gz[12:14] != b"BC"
    bgzf = (CORPUS / "s_bgzf_header_errors.sam.gz").read_bytes()
    assert bgzf[12:14] == b"BC" and bgzf.endswith(raw_bam.EOF)
    cut = (CORPUS / "s_gz_truncated.sam.gz").read_bytes()
    import gzip

    with pytest.raises((EOFError, OSError)):
        gzip.decompress(cut)


def test_inputs_exist():
    for name, case in gen.CASES.items():
        assert (CORPUS / case.input).is_file(), (name, case.input)
        for arg in case.args:
            key, _, value = arg.partition("=")
            if key == "R":
                assert (CORPUS / value).is_file(), (name, arg)


def test_references_indexed():
    for name in ("ref", "ref_long", "ref_nodict", "ref2"):
        assert (CORPUS / f"{name}.fa").is_file()
        assert (CORPUS / f"{name}.fa.fai").is_file(), name
        assert (CORPUS / f"{name}.dict").is_file() == (name != "ref_nodict"), name
    assert (CORPUS / "ref2.fa.fai").read_text().count("\n") == 2


def test_expected_path_placeholder():
    expected = CORPUS / "expected"
    for path in expected.glob("*.txt"):
        data = path.read_bytes()
        assert b"/private/" not in data and b"/Users/" not in data, path.name
    for name, case in gen.CASES.items():
        verbose = expected / f"{name}.VERBOSE.txt"
        if not verbose.exists():
            continue
        for line in verbose.read_bytes().split(b"\n"):
            if b"Error parsing SAM header" in line:
                has_file = b"File <path>, " in line
                assert has_file == case.input.endswith(".bam"), (name, line)


def test_expected_copied():
    expected = CORPUS / "expected"
    codes = dict(
        line.split("\t") for line in (expected / "codes.tsv").read_text().splitlines()
    )
    assert len(codes) == 2 * (len(gen.CASES) - len(NEW_31))
    for name in gen.CASES:
        if name in NEW_31:
            continue
        for mode in ("VERBOSE", "SUMMARY"):
            assert (expected / f"{name}.{mode}.txt").is_file(), (name, mode)
            assert codes[f"{name}.{mode}"] in {"-1", "0", "1", "2", "3"}
    for path in expected.glob("*.txt"):
        assert b"file://" not in path.read_bytes(), path.name
    assert b"<uri>" in (expected / "no_eof_block.VERBOSE.txt").read_bytes()
    assert b"<uri>" in (expected / "x_truncated_last_block.VERBOSE.txt").read_bytes()


def test_expected_rules_match_cases():
    """The types in Picard's report are the case's `rules`."""
    import re

    for name, case in gen.CASES.items():
        if name in NEW_30 or name in NEW_31:
            continue
        text = (CORPUS / "expected" / f"{name}.VERBOSE.txt").read_bytes().decode("latin1")
        found = ",".join(sorted(set(re.findall(r"^(?:ERROR|WARNING)::([A-Z_]+):", text, re.M))))
        assert found == case.rules, name


# --- wave 31


def w31_rows():
    return {n: c for n, c in gen.CASES.items() if c.wave == 31}


def test_w31_probe_runs_all_present():
    """Every run of the W31 probes is a row, `out7` over `out`: 98 runs, 100 rows with the new cases."""
    if not PROBES_31.is_dir():
        pytest.skip("the W31 probe outputs are not in this checkout")
    runs = {}
    for directory in PROBE_DIRS_31:
        for line in (PROBES_31 / directory / "codes.txt").read_text().splitlines():
            key = line.split("\t")[0].rsplit(".", 1)[0]
            runs[key] = directory
    assert len(runs) == 98
    assert runs["c_mate_start_detached"] == "out7"
    assert set(runs) == set(w31_rows()) - NEW_31


def test_w31_inputs_exist():
    for name, case in w31_rows().items():
        assert case.input.startswith("w31/"), name
        assert (CORPUS / case.input).is_file(), (name, case.input)
        for arg in case.args:
            _, _, value = arg.partition("=")
            if value.startswith("w31/"):
                assert (CORPUS / value).is_file(), (name, arg)
    for ref in ("ref", "ref_other", "ref_100k"):
        for suffix in (".fa", ".fa.fai", ".dict"):
            assert (W31 / f"{ref}{suffix}").is_file(), ref + suffix


def test_w31_sha256sums():
    listed = {}
    for line in (W31 / "SHA256SUMS").read_text().splitlines():
        digest, _, name = line.partition("  ")
        listed[name] = digest
    files = {
        str(p.relative_to(W31)): p for p in W31.rglob("*") if p.is_file() and p.name != "SHA256SUMS"
    }
    assert sorted(listed) == sorted(files)
    for name, path in files.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == listed[name], name


def test_w31_index_names_stay_in_their_directory():
    """An index beside a corpus file would give it an index check: only w31/<case>/ holds one."""
    for path in CORPUS.rglob("*"):
        name = path.name
        if path.is_file() and name.endswith((".bai", ".csi", ".crai")):
            parts = path.relative_to(CORPUS).parts
            assert parts[0] == "w31" and len(parts) == 3, path


def test_w31_expected_path_placeholder():
    expected = CORPUS / "expected"
    for path in expected.glob("*.txt"):
        data = path.read_bytes()
        assert b"/private/" not in data and b"/Users/" not in data, path.name
    forms = {
        "b_bai_chunk_u12": b"file: <path>",
        "b_bai_chunk_u300": b"file: <path>",
        "b_bai_chunk_past_eof": b"for <path>",
        "b_bai_chunk_not_block": b"INVALID_INDEX_FILE_POINTER:<path> has invalid uncompressedLength",
    }
    for name, form in forms.items():
        assert form in (expected / f"{name}.VERBOSE.txt").read_bytes(), name


def test_w31_rows_count():
    waves = collections.Counter(c.wave for c in gen.CASES.values())
    assert waves[31] == 100 and len(gen.CASES) == 370


def test_w31_new_cases_present():
    for name in NEW_31:
        assert name in gen.CASES and gen.CASES[name].wave == 31, name
        assert (CORPUS / gen.CASES[name].input).is_file(), name
        assert not (CORPUS / "expected" / f"{name}.VERBOSE.txt").exists(), name
        assert not (CORPUS / "expected" / f"{name}.SUMMARY.txt").exists(), name
    eof = bytes.fromhex("0f000000ffffffff0fe0454f4600000000010005bdd94f0001000606010001000100ee63014b")
    source = (ROOT / "tests" / "data" / "insert_size.cram").read_bytes()
    assert source.endswith(eof + eof)  # two EOF containers: cutting 38 bytes leaves one
    small = (W31 / "c_no_eof_small" / "x.cram").read_bytes()
    assert small == source[:-76] and eof not in small
    assert (W31 / "c_crai_unmapped" / "x.cram.crai").is_file()
    assert gen.CASES["c_no_eof_small"].args == ("R=w31/ref_100k.fa",)
    assert gen.CASES["c_crai_unmapped"].args == ("R=w31/ref.fa",)


def test_departures_rows():
    rows = [line.split("\t") for line in (CORPUS / "departures.tsv").read_text().splitlines()]
    assert rows[0] == ["case", "mode", "exit", "reason"]
    assert [(r[0], r[1], r[2]) for r in rows[1:]] == [
        ("c_21", "VERBOSE", "1"),
        ("c_21", "SUMMARY", "1"),
    ]
    assert all(r[0] in gen.CASES for r in rows[1:])


def test_import_expected_uses_later_probe_and_empty_usage_reports(tmp_path):
    for name, code, text in (("a", "3", b"/x/cases/c/x.bam"), ("b", "1", None)):
        d = tmp_path / name
        d.mkdir()
        (d / "codes.txt").write_text(f"r.VERBOSE\t{code}\nr.SUMMARY\t{code}\n")
        if text is not None:
            (d / "r.VERBOSE.txt").write_bytes(text)
            (d / "r.SUMMARY.txt").write_bytes(text)
    out = tmp_path / "out"
    gen.import_expected([tmp_path / "a"], out)
    assert (out / "expected" / "r.VERBOSE.txt").read_bytes() == b"<path>"
    gen.import_expected([tmp_path / "b"], out)  # a directory not named out7 does not override
    assert (out / "expected" / "r.VERBOSE.txt").read_bytes() == b""
    assert (out / "expected" / "codes.tsv").read_text().splitlines()[0] == "r.VERBOSE\t3"


# --- raw_bam

def inflate_blocks(data):
    """The inflated payload of each BGZF block of `data`, no CRC check."""
    out, at = [], 0
    while at < len(data):
        size = struct.unpack("<H", data[at + 16 : at + 18])[0] + 1
        payload = data[at + 18 : at + size - 8]
        out.append(zlib.decompressobj(-15).decompress(payload))
        at += size
    return out


def records_of(data):
    """The records of a BAM as dicts of the fields the many-file tests read."""
    stream = b"".join(inflate_blocks(data))
    l_text = struct.unpack("<i", stream[4:8])[0]
    at = 8 + l_text
    n_ref = struct.unpack("<i", stream[at : at + 4])[0]
    at += 4
    for _ in range(n_ref):
        l_name = struct.unpack("<i", stream[at : at + 4])[0]
        at += 4 + l_name + 4
    header_text = stream[8 : 8 + l_text].decode()
    records = []
    while at < len(stream):
        size = struct.unpack("<i", stream[at : at + 4])[0]
        body = stream[at + 4 : at + 4 + size]
        ref, _pos, l_name, _mapq, _bin, _n_cigar, flag = struct.unpack("<iiBBHHH", body[:16])
        mref = struct.unpack("<i", body[20:24])[0]
        name = body[32 : 32 + l_name - 1].decode()
        records.append({"ref": ref, "flag": flag, "mref": mref, "name": name})
        at += 4 + size
    return header_text, n_ref, records


def test_raw_record_fields_are_free_of_the_bytes_behind_them():
    clean = raw_bam.record(name="ab")
    wrong = raw_bam.record(name="ab", l_read_name=0, n_cigar_op=7, l_seq=99, block_size_delta=5)
    assert len(clean) == len(wrong)
    body_c, body_w = clean[4:], wrong[4:]
    assert struct.unpack("<i", wrong[:4])[0] == len(body_w) + 5
    assert body_c[8] == 3 and body_w[8] == 0  # l_read_name
    assert struct.unpack("<H", body_w[12:14])[0] == 7  # n_cigar_op
    assert struct.unpack("<i", body_w[16:20])[0] == 99  # l_seq
    assert body_c[32:] == body_w[32:]
    assert len(raw_bam.record(name=None)) == len(clean) - 3


def test_block_breakers_break_one_block():
    data = raw_bam.header("@HD\tVN:1.6\n", [])
    for kind, check in (
        ("crc", lambda b: struct.unpack("<I", b[-8:-4])[0] == 0),
        ("isize", lambda b: struct.unpack("<I", b[-4:])[0] == len(data) + 1),
        ("deflate", lambda b: b[18] == 0x07),
    ):
        broken = raw_bam.blocks([data, data], eof=False, breakers=[(kind, 1)])
        first_size = struct.unpack("<H", broken[16:18])[0] + 1
        assert broken[:first_size] == raw_bam.block(data)
        assert check(broken[first_size:]), kind
    cut = raw_bam.blocks([data], eof=False, breakers=[("cut", 0, 12)])
    assert cut == raw_bam.block(data)[:-12]
    assert raw_bam.blocks([data]).endswith(raw_bam.EOF)


# --- --many

class JavaMap:
    """The bins of a java.util.HashMap<String, V>: put, remove, the table doubling.

    `worst` is the longest bin seen in a table of 64 slots or more, and `small` the
    longest in a smaller one, where a long bin doubles the table instead of becoming
    a tree. A tree bin is where htsjdk's iteration order would depart from the model.
    """

    def __init__(self):
        self.cap = 0
        self.keys = {}
        self.counts = collections.Counter()
        self.worst = 0
        self.small = 0

    @staticmethod
    def spread(name):
        h = 0
        for ch in name:
            h = (31 * h + ord(ch)) & 0xFFFFFFFF
        return h ^ (h >> 16)

    def put(self, name):
        if self.cap == 0:
            self.cap = 16
        if name in self.keys:
            return
        h = self.spread(name)
        self.keys[name] = h
        idx = h & (self.cap - 1)
        self.counts[idx] += 1
        self.note(self.counts[idx])
        if len(self.keys) > self.cap * 3 // 4:
            self.cap *= 2
            self.counts = collections.Counter(v & (self.cap - 1) for v in self.keys.values())

    def remove(self, name):
        h = self.keys.pop(name)
        self.counts[h & (self.cap - 1)] -= 1

    def note(self, length):
        if self.cap >= 64:
            self.worst = max(self.worst, length)
        else:
            self.small = max(self.small, length)

    def __contains__(self, name):
        return name in self.keys


def walk(records, coordinate):
    """Replay the validator's pair map over `records`; return the maps and the puts."""
    maps = collections.defaultdict(JavaMap)
    puts_elsewhere = 0
    for r in records:
        if not r["flag"] & 1 or r["flag"] & 0x900:
            continue
        key = r["ref"] if coordinate else 0
        if r["name"] in maps[key]:
            maps[key].remove(r["name"])
        else:
            put_key = r["mref"] if coordinate else 0
            maps[put_key].put(r["name"])
            puts_elsewhere += put_key != r["ref"]
    final = JavaMap()
    for key in sorted(maps):
        for name in list(maps[key].keys):
            final.put(name)
    return list(maps.values()) + [final], puts_elsewhere


@pytest.fixture(scope="module")
def many(tmp_path_factory):
    out = tmp_path_factory.mktemp("many")
    unsorted_path, coordinate_path = gen.write_many(out, 200_000)
    return unsorted_path, coordinate_path


def test_many_no_tree_bin(many):
    for path, coordinate in zip(many, (False, True)):
        text, _n_ref, records = records_of(path.read_bytes())
        assert len(records) == 200_000
        assert ("SO:coordinate" in text) == coordinate
        maps, _ = walk(records, coordinate)
        for m in maps:
            assert m.worst < 8, (path.name, m.worst)
            assert m.small < 8, (path.name, m.small)
        assert max(len(m.keys) for m in maps) >= 50_000, path.name


def test_many_coordinate_crosses_references(many):
    text, n_ref, records = records_of(many[1].read_bytes())
    assert n_ref >= 3
    _maps, elsewhere = walk(records, True)
    assert elsewhere >= 10_000
    keys = [(r["ref"] if r["ref"] >= 0 else n_ref) for r in records]
    assert keys == sorted(keys), "the coordinate file is sorted by reference"


def test_many_sam_same_records(tmp_path):
    pysam = pytest.importorskip("pysam")
    unsorted_path, _ = gen.write_many(tmp_path, 2_000)
    sam_path = tmp_path / "many_unsorted.sam"
    with pysam.AlignmentFile(str(unsorted_path), "rb") as a, pysam.AlignmentFile(str(sam_path), "r") as b:
        left, right = list(a.fetch(until_eof=True)), list(b.fetch(until_eof=True))
    assert len(left) == len(right) == 2_000
    for x, y in zip(left, right):
        assert x.to_string() == y.to_string()
