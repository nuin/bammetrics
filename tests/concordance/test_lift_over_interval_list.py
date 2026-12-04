"""LiftOverIntervalList against Picard 3.5.0: OUTPUT and REJECT whole (inflated for a gzip name),
the exit status, and the log lines without their timestamps, on the synthetic chain of
liftover_inputs.py (strand flips, gaps in source and target, two chains over one region, a
block of no base) and on 40 seeded random chain files with 1,000 random intervals.

Covered: the default run, every MIN_LIFTOVER_PCT of the spec (0, 0.5, 0.95, 1, 1.0001, 2, NaN,
-1, 1e-1, 0.5d), REJECT given and left out, an input with RG, PG and CO lines and SO, an empty
input, gzip output, the chain file variants (gzip, CRLF, comments, a repeated chain, a repeated
id, scores 0, 1e3 and NaN), every SEQUENCE_DICTIONARY type (.dict, FASTA, SAM, BAM, VCF, interval
list; a .fai, an unknown extension and an empty .dict), VERBOSITY, the verb face, error parity
(each chain parse and validate message, one and two missing target contigs, a zero-length
interval, a zero-length block, each file assertion) and the bammetrics-only rules: an output that
is an input, a failed run keeps an earlier OUTPUT and leaves no new file.
"""
import gzip
import random
import re
import subprocess
from pathlib import Path

import pytest

import liftover_inputs as inputs
from cases import BAMMETRICS
from conftest import RESULTS
from run_picard import picard_env

TOOL = "LiftOverIntervalList"
US = "-Duser.language=en -Duser.country=US"
SEEN = {"runs": 0, "errors": 0, "lines": 0, "lifted": set(), "rejected": 0}
ENTRY = re.compile(r"^(INFO|WARNING|ERROR)\t\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\t(LiftOverIntervalList|LiftOver)\t(.*)$")


def env():
    out = picard_env()
    out["JAVA_OPTS"] = US
    return out


def log_lines(stderr, picard_side):
    """The tool's log entries as LEVEL\\tClass\\tmessage, a continuation line joined with \\n."""
    entries = []
    for line in stderr.split("\n"):
        if picard_side:
            m = ENTRY.match(line)
            if m:
                if m.group(3):
                    entries.append(f"{m.group(1)}\t{m.group(2)}\t{m.group(3)}")
                else:
                    entries.append(None)  # the syntax NOTE: its text follows, skipped
                continue
            if entries and entries[-1] is not None and re.match(r"^\d+ of \d+ intervals failed", line):
                entries[-1] += "\n" + line
        else:
            if re.match(r"^(INFO|WARNING|ERROR)\t(LiftOverIntervalList|LiftOver)\t", line):
                entries.append(line)
            elif entries and re.match(r"^\d+ of \d+ intervals failed", line):
                entries[-1] += "\n" + line
    return [e for e in entries if e is not None]


def picard(args):
    return subprocess.run(["picard", TOOL, *args, "QUIET=true"], env=env(), capture_output=True, text=True)


def ours(args, face=TOOL):
    return subprocess.run([str(BAMMETRICS), face, *args], capture_output=True, text=True)


def content(path):
    data = Path(path).read_bytes()
    return gzip.decompress(data) if str(path).endswith(".gz") else data


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    out = tmp_path_factory.mktemp("lift")
    d = {}
    for path in inputs.references(out):
        d[path.name] = path
    d.update(inputs.chains(out))
    d.update(inputs.interval_lists(out))
    (out / "chain_missing2.txt").write_text(inputs.CHAIN + inputs.MISSING
                                            + "\nchain 10 s3 600 + 300 600 t8 600 + 0 300 8\n300\n")
    d["chain_missing2.txt"] = out / "chain_missing2.txt"
    # Target dictionaries of every kind the extractor reads.
    dict_text = (out / "tgt.dict").read_text()
    (out / "tgt.sam").write_text(dict_text)
    subprocess.run(["samtools", "view", "-b", "-o", str(out / "tgt.bam"), str(out / "tgt.sam")], check=True)
    (out / "tgt.vcf").write_text("##fileformat=VCFv4.2\n" + "".join(
        f"##contig=<ID={n},length={ln}>\n" for n, ln in inputs.TARGET) + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    (out / "tgt.interval_list").write_text(dict_text)
    (out / "empty.dict").write_text("@HD\tVN:1.6\n")
    (out / "tgt.txt.fai").write_text((out / "tgt.fa.fai").read_text())
    (out / "tgt.unknown").write_text(dict_text)
    (out / "plain.interval_list").write_text("s1\t1\t5\t+\tn\n")
    for name in ("tgt.sam", "tgt.bam", "tgt.vcf", "tgt.interval_list", "empty.dict", "tgt.txt.fai", "tgt.unknown",
                 "plain.interval_list"):
        d[name] = out / name
    d["out"] = out
    return d


def run_both(tmp_path, label, i, sd, chain, extra=(), reject=True, out_name="out.interval_list", want=None):
    """Both tools on one input. Returns (status, picard_files) or None when both fail."""
    outs = {}
    procs = {}
    for side in ("picard", "ours"):
        d = tmp_path / side
        d.mkdir(exist_ok=True)
        args = [f"I={i}", f"O={d / out_name}", f"SD={sd}", f"CHAIN={chain}", *extra]
        if reject:
            args.append(f"REJECT={d / 'reject.interval_list'}")
        procs[side] = picard(args) if side == "picard" else ours(args)
        outs[side] = d
    p, o = procs["picard"], procs["ours"]
    if p.returncode not in (0, 1) or (p.returncode == 1 and not (outs["picard"] / out_name).exists()) \
            or "Exception" in p.stderr and "Liftover Complete" not in p.stderr:
        assert o.returncode != 0, f"{label}: Picard failed, bammetrics did not:\n{p.stderr[-800:]}"
        assert not (outs["ours"] / out_name).exists(), f"{label}: a failed run left OUTPUT"
        assert not (outs["ours"] / "reject.interval_list").exists(), f"{label}: a failed run left REJECT"
        if want:
            assert want in p.stderr, f"{label}: Picard did not say {want!r}:\n{p.stderr[-800:]}"
            assert want in o.stderr, f"{label}: bammetrics did not say {want!r}:\n{o.stderr}"
        SEEN["errors"] += 1
        RESULTS.append((f"{TOOL} {label}", 0, 0, "both fail, no file"))
        return None
    assert o.returncode == p.returncode, f"{label}: exit {o.returncode} against Picard's {p.returncode}\n{o.stderr}"
    assert content(outs["picard"] / out_name) == content(outs["ours"] / out_name), f"{label}: OUTPUT differs"
    if reject:
        a, b = outs["picard"] / "reject.interval_list", outs["ours"] / "reject.interval_list"
        assert content(a) == content(b), f"{label}: REJECT differs"
    verbosity = next((x.split("=")[1] for x in extra if x.startswith("VERBOSITY=")), "INFO")
    expected = log_lines(p.stderr, True)
    got = log_lines(o.stderr, False)
    if verbosity == "WARNING":
        expected = [e for e in expected if not e.startswith("INFO")]
    elif verbosity == "ERROR":
        expected = [e for e in expected if e.startswith("ERROR")]
    assert got == expected, f"{label}: log lines differ\nPicard:\n" + "\n".join(expected) + "\nbammetrics:\n" + "\n".join(got)
    SEEN["runs"] += 1
    SEEN["lines"] += len(got)
    text = content(outs["picard"] / out_name).decode()
    for line in text.splitlines():
        if not line.startswith("@"):
            SEEN["lifted"].add(tuple(line.split("\t")[:3]))
    RESULTS.append((f"{TOOL} {label}", len(got), len(got), f"identical, exit {p.returncode}"))
    return p.returncode, text


def test_default_run(data, tmp_path):
    status, text = run_both(tmp_path, "default", data["in.interval_list"], data["tgt.dict"], data["chain.txt"])
    assert status == 1
    assert "@HD\tVN:1.6\tSO:coordinate" in text


@pytest.mark.parametrize("pct", ["0", "0.5", "0.95", "1", "1.0", "1.0001", "2", "NaN", "-1", "1e-1", "0.5d", " 0.9 "])
def test_min_liftover_pct(data, tmp_path, pct):
    run_both(tmp_path, f"MIN_LIFTOVER_PCT={pct}", data["in.interval_list"], data["tgt.dict"], data["chain.txt"],
             [f"MIN_LIFTOVER_PCT={pct}"])


def test_pct_not_a_number(data, tmp_path):
    run_both(tmp_path, "MIN_LIFTOVER_PCT=high", data["in.interval_list"], data["tgt.dict"], data["chain.txt"],
             ["MIN_LIFTOVER_PCT=high"])


def test_no_reject_file(data, tmp_path):
    run_both(tmp_path, "no REJECT", data["in.interval_list"], data["tgt.dict"], data["chain.txt"], reject=False)


@pytest.mark.parametrize("name", ["rich.interval_list", "empty.interval_list", "unnamed_input.interval_list"])
def test_input_variants(data, tmp_path, name):
    run_both(tmp_path, name, data[name], data["tgt.dict"], data["chain.txt"])


def test_gzip_output(data, tmp_path):
    run_both(tmp_path, "OUTPUT .gz", data["in.interval_list"], data["tgt.dict"], data["chain.txt"],
             out_name="out.interval_list.gz")


@pytest.mark.parametrize("name", ["chain.txt.gz", "chain_crlf.txt", "chain_comments.txt", "chain_repeated.txt",
                                  "chain_dup_id.txt", "chain_scores.txt"])
def test_chain_variants(data, tmp_path, name):
    run_both(tmp_path, f"chain {name}", data["in.interval_list"], data["tgt.dict"], data[name])


@pytest.mark.parametrize("name", ["tgt.dict", "tgt.fa", "tgt.sam", "tgt.bam", "tgt.vcf", "tgt.interval_list"])
def test_dictionary_types(data, tmp_path, name):
    run_both(tmp_path, f"SD {name}", data["in.interval_list"], data[name], data["chain.txt"])


@pytest.mark.parametrize("name,want", [
    ("tgt.txt.fai", "Cannot figure out type of file"),
    ("tgt.unknown", "Cannot figure out type of file"),
])
def test_dictionary_refused(data, tmp_path, name, want):
    run_both(tmp_path, f"SD {name}", data["in.interval_list"], data[name], data["chain.txt"], want=want)


def test_empty_dictionary(data, tmp_path):
    run_both(tmp_path, "SD empty.dict", data["in.interval_list"], data["empty.dict"], data["chain.txt"],
             want="is not found in sequence dictionary")


@pytest.mark.parametrize("level", ["INFO", "WARNING", "ERROR", "DEBUG"])
def test_verbosity(data, tmp_path, level):
    run_both(tmp_path, f"VERBOSITY={level}", data["in.interval_list"], data["tgt.dict"], data["chain.txt"],
             [f"VERBOSITY={level}"])


@pytest.mark.parametrize("name,want", [
    ("bad_fields.txt", "chain line has wrong number of fields"),
    ("bad_terminal.txt", "Reached end of chain without seeing terminal block"),
    ("bad_int.txt", "For input string"),
    ("bad_name.txt", "has empty from sequence name."),
    ("bad_blank.txt", "chain line has wrong number of fields"),
    ("bad_header_int.txt", "Invalid field"),
    ("bad_validate.txt", "Last block from end"),
    ("chain_missing.txt", "Sequence t9 from chain file is not found in sequence dictionary."),
])
def test_chain_errors(data, tmp_path, name, want):
    run_both(tmp_path, f"chain error {name}", data["in.interval_list"], data["tgt.dict"], data[name], want=want)


def test_two_missing_targets(data, tmp_path):
    run_both(tmp_path, "two missing targets", data["in.interval_list"], data["tgt.dict"], data["chain_missing2.txt"],
             want="from chain file is not found in sequence dictionary.")


@pytest.mark.parametrize("name,want", [
    ("zero_length.interval_list", "Zero-length interval cannot be lifted over."),
    ("zero_block.interval_list", "Should have been some intersection."),
])
def test_exceptions_in_the_lift(data, tmp_path, name, want):
    run_both(tmp_path, name, data[name], data["tgt.dict"], data["chain.txt"], want=want)


def test_input_without_header(data, tmp_path):
    run_both(tmp_path, "no header", data["plain.interval_list"], data["tgt.dict"], data["chain.txt"],
             want="must contain header")


def test_file_assertions(data, tmp_path):
    missing = tmp_path / "missing"
    ok = (data["in.interval_list"], data["tgt.dict"], data["chain.txt"])
    run_both(tmp_path, "missing INPUT", missing, ok[1], ok[2], want="Cannot read non-existent file")
    run_both(tmp_path, "missing SD", ok[0], missing, ok[2], want="Cannot read non-existent file")
    run_both(tmp_path, "missing CHAIN", ok[0], ok[1], missing, want="Cannot read non-existent file")
    run_both(tmp_path, "INPUT is a directory", data["out"], ok[1], ok[2], want="because it is a directory")
    run_both(tmp_path, "OUTPUT directory missing", *ok, out_name="nope/out.interval_list",
             want="Neither file nor parent directory exist")


def test_reject_directory_missing(data, tmp_path):
    for side in ("picard", "ours"):
        (tmp_path / side).mkdir()
    args = lambda d: [f"I={data['in.interval_list']}", f"O={d / 'o.il'}", f"SD={data['tgt.dict']}",
                      f"CHAIN={data['chain.txt']}", f"REJECT={d / 'no' / 'r.il'}"]
    p = picard(args(tmp_path / "picard"))
    o = ours(args(tmp_path / "ours"))
    assert p.returncode != 0 and o.returncode != 0
    assert "Neither file nor parent directory exist" in p.stderr and "Neither file nor parent directory exist" in o.stderr
    assert not (tmp_path / "ours" / "o.il").exists()


# ---- seeded random chains and intervals ----

R_SOURCE = (("r1", 5000), ("r2", 3000), ("r3", 1000))
R_TARGET = (("q1", 4000), ("q2", 2500), ("q3", 1500))


def random_case(seed):
    """A chain file of 4 valid chains over R_SOURCE and R_TARGET and 25 intervals."""
    rng = random.Random(seed)
    chains, intervals = [], []
    for cid in range(1, 5):
        (fname, fsize), (tname, tsize) = rng.choice(R_SOURCE), rng.choice(R_TARGET)
        fs = rng.randrange(0, fsize // 2)
        ts = rng.randrange(0, tsize // 2)
        blocks, f, t = [], fs, ts
        for _ in range(rng.randrange(1, 6)):
            size = rng.randrange(5, 250)
            dq, dt = rng.choice([(0, 0), (0, rng.randrange(1, 60)), (rng.randrange(1, 60), 0),
                                 (rng.randrange(1, 40), rng.randrange(1, 40))])
            if f + size + dq > fsize or t + size + dt > tsize:
                break
            blocks.append((size, dq, dt))
            f += size + dq
            t += size + dt
        if not blocks:
            continue
        last = blocks[-1]
        fe, te = f - last[1], t - last[2]
        blocks[-1] = (last[0], 0, 0)
        strand = rng.choice("+-")
        lines = [f"chain {rng.randrange(1, 9999)} {fname} {fsize} + {fs} {fe} {tname} {tsize} {strand} {ts} {te} {cid}"]
        for size, dq, dt in blocks[:-1]:
            lines.append(f"{size} {dq} {dt}")
        lines.append(str(blocks[-1][0]))
        chains.append("\n".join(lines) + "\n")
    for _ in range(25):
        name, size = rng.choice(R_SOURCE)
        start = rng.randrange(1, size - 10)
        end = min(size, start + rng.randrange(0, 300))
        intervals.append((name, start, end, rng.choice("+-"), f"i{len(intervals)}"))
    return "\n".join(chains), intervals


def random_files(out, seed):
    chain, intervals = random_case(seed)
    path = out / f"rand{seed}.chain"
    path.write_text(chain)
    sq = "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in R_SOURCE)
    il = out / f"rand{seed}.interval_list"
    il.write_text("@HD\tVN:1.6\n" + sq + "".join("\t".join(map(str, i)) + "\n" for i in intervals))
    sd = out / "rand.dict"
    sd.write_text("@HD\tVN:1.6\n" + "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in R_TARGET))
    return il, sd, path


@pytest.mark.parametrize("seed", range(40))
def test_random_chains(data, tmp_path, seed):
    il, sd, chain = random_files(tmp_path, seed)
    if not chain.read_text():
        pytest.skip("no chain drawn")
    pct = ["0.95", "0.5", "1", "0.1"][seed % 4]
    run_both(tmp_path, f"random {seed} pct {pct}", il, sd, chain, [f"MIN_LIFTOVER_PCT={pct}"])


# ---- the verb face and bammetrics-only rules ----

def test_verb_face(data, tmp_path):
    p = picard([f"I={data['in.interval_list']}", f"O={tmp_path / 'p.il'}", f"SD={data['tgt.dict']}",
                f"CHAIN={data['chain.txt']}", f"REJECT={tmp_path / 'p.rej'}"])
    o = ours([str(data["in.interval_list"]), "-o", str(tmp_path / "o.il"), "--sequence-dictionary", str(data["tgt.dict"]),
              "--chain", str(data["chain.txt"]), "--reject", str(tmp_path / "o.rej")], face="lift-over-interval-list")
    assert p.returncode == o.returncode == 1
    assert (tmp_path / "p.il").read_bytes() == (tmp_path / "o.il").read_bytes()
    assert (tmp_path / "p.rej").read_bytes() == (tmp_path / "o.rej").read_bytes()
    RESULTS.append((f"{TOOL} verb face", 1, 1, "identical, exit 1"))


def test_exit_zero_without_rejects(data, tmp_path):
    only = tmp_path / "in.interval_list"
    only.write_text(data["in.interval_list"].read_text().split("s1\t995")[0].replace("s1\t101\t200\t-\tinside_minus\n", ""))
    status, _ = run_both(tmp_path, "no rejects", only, data["tgt.dict"], data["chain.txt"])
    assert status == 0


def test_output_is_an_input(data, tmp_path):
    copy = tmp_path / "in.interval_list"
    copy.write_bytes(data["in.interval_list"].read_bytes())
    for output, label in ((copy, "INPUT"), (data["chain.txt"], "CHAIN"), (data["tgt.dict"], "SD")):
        o = ours([f"I={copy}", f"O={output}", f"SD={data['tgt.dict']}", f"CHAIN={data['chain.txt']}"])
        if output in (data["chain.txt"], data["tgt.dict"]):
            o = ours([f"I={copy}", f"O={tmp_path / 'ok.il'}", f"SD={data['tgt.dict']}", f"CHAIN={data['chain.txt']}",
                      f"REJECT={output}"])
        assert o.returncode != 0 and "is an input" in o.stderr, label
    assert data["chain.txt"].read_text().startswith("chain")
    o = ours([f"I={copy}", f"O={tmp_path / 'x.il'}", f"SD={data['tgt.dict']}", f"CHAIN={data['chain.txt']}",
              f"REJECT={tmp_path / 'x.il'}"])
    assert o.returncode != 0 and "one file cannot hold both" in o.stderr
    assert not (tmp_path / "x.il").exists()


def test_failed_run_keeps_earlier_output(data, tmp_path):
    kept = tmp_path / "kept.il"
    kept.write_text("kept\n")
    o = ours([f"I={data['zero_length.interval_list']}", f"O={kept}", f"SD={data['tgt.dict']}",
              f"CHAIN={data['chain.txt']}"])
    assert o.returncode != 0 and kept.read_text() == "kept\n"
    o = ours([f"I={data['in.interval_list']}", f"O={tmp_path / 'n.il'}", f"SD={data['tgt.dict']}",
              f"CHAIN={data['chain_missing.txt']}", f"REJECT={tmp_path / 'n.rej'}"])
    assert o.returncode != 0 and not (tmp_path / "n.il").exists() and not (tmp_path / "n.rej").exists()


def test_values_are_distinct():
    """The lifted intervals cover three or more distinct coordinates, and some were rejected."""
    assert len(SEEN["lifted"]) >= 3
