"""The ValidateSamFile corpus (wave W29): tests/data/validate_sam and its generator.

No Picard and no release build. The committed files must equal what the generator
writes (a stable generator, not proof it writes the records Picard was probed with:
that is the Picard run of tests/concordance/test_validate_sam_file.py), every case
carries a wave and its rules, the expected reports are copied with the file URI as
`<uri>`, and the files of `--many` make no tree bin in a Java HashMap.
"""
import collections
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
WAVE_30 = {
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
    assert committed == sorted(p.name for p in regenerated.iterdir())
    for name in committed:
        assert (CORPUS / name).read_bytes() == (regenerated / name).read_bytes(), name


def test_probe_cases_all_present():
    assert len(gen.CASES) == 129
    assert len(set(gen.CASES) - NEW_CASES) == 121
    assert NEW_CASES <= set(gen.CASES)
    if not PROBES.is_dir():
        pytest.skip("the probe outputs are not in this checkout")
    probed = {
        p.name.split(".")[0] for p in PROBES.iterdir() if p.name.endswith(".VERBOSE.txt")
    }
    bam_cases = {n for n in probed if not n.startswith("sam_")}
    assert bam_cases == set(gen.CASES) - NEW_CASES


def test_each_case_has_wave_and_rules():
    rows = [line.split("\t") for line in (CORPUS / "cases.tsv").read_text().splitlines()]
    assert rows[0] == ["case", "wave", "rules", "note"]
    assert [r[0] for r in rows[1:]] == list(gen.CASES)
    assert (CORPUS / "cases.tsv").read_text() == gen.tsv()
    for name, case in gen.CASES.items():
        assert case.wave in (29, 30), name
        types = set(filter(None, case.rules.split(",")))
        assert case.rules == ",".join(sorted(types)), f"{name}: rules not sorted"
        assert types or case.note, f"{name}: no rule and no note"
        assert all(t.isupper() or "_" in t for t in types), name
        if case.wave == 29:
            assert not types & WAVE_30_TYPES, f"{name} holds a wave 30 type"
    assert {n for n, c in gen.CASES.items() if c.wave == 30} == WAVE_30


def test_expected_copied():
    expected = CORPUS / "expected"
    codes = dict(
        line.split("\t") for line in (expected / "codes.tsv").read_text().splitlines()
    )
    assert len(codes) == 2 * len(gen.CASES)
    for name in gen.CASES:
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
        text = (CORPUS / "expected" / f"{name}.VERBOSE.txt").read_bytes().decode("latin1")
        found = ",".join(sorted(set(re.findall(r"^(?:ERROR|WARNING)::([A-Z_]+):", text, re.M))))
        assert found == case.rules, name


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
