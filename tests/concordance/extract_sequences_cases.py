"""Inputs for ExtractSequences (docs/07 wave W19): references and interval lists.

    reference_a(DIR)           two contigs (35 and 23 bases) wrapped at 10: upper and lower
                               case, R, M, N, n, a header with a description
    interval_list(records, rows, dictionary=True)
                               the text of an interval list over `records`
    random_rows(records, rng, n)
                               n seeded intervals: both strands, names (one with spaces, one
                               `.`), zero-length, line-crossing, whole-contig, last-base
    expected(records, rows, line_length)
                               ExtractSequences in Python, the oracle beside Picard

An interval row is (contig, start, end, strand, name); `records` is a list of
(contig, bases) as n_run_refs.write_reference takes them.
"""
import random

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def reference_a(directory):
    """`a.fa` with its .fai and .dict (SN, LN, M5); returns (path, records)."""
    import n_run_refs
    records = [("c1", "ACGTNNacgtRYKMGGTACCAnnnnAGCTAGCTAGG"[:35]),
               ("c2", "TTTTGGGGCCCCAAAAMMmmNNnnACG"[:23])]
    path = n_run_refs.write_reference(directory / "a.fa", records, 10)
    return path, records


def interval_list(records, rows, dictionary=True, lengths=True):
    """The interval list text; `lengths=False` writes `LN:0` (every end is then legal)."""
    lines = ["@HD\tVN:1.6\n"]
    if dictionary:
        lines += [f"@SQ\tSN:{name}\tLN:{len(seq) if lengths else 0}\n" for name, seq in records]
    lines += ["\t".join(map(str, row)) + "\n" for row in rows]
    return "".join(lines)


def random_rows(records, rng, n):
    rows = []
    for i in range(n):
        name, seq = rng.choice(records)
        size = len(seq)
        kind = rng.random()
        if kind < 0.1:
            start, end = 1, size
        elif kind < 0.2:
            start = end = size
        elif kind < 0.3:
            start = rng.randint(1, size + 1)
            end = start - 1
        else:
            start = rng.randint(1, max(size, 1))
            end = min(size, start + rng.choice((0, 1, 9, 10, 11, 59, 60, 61, 100, 5000)))
            end = max(end, start - 1)
        if size == 0:
            start, end = 1, 0
        label = rng.choice((f"iv{i}", ".", f"name with spaces {i}", f"x{i}"))
        rows.append((name, start, end, rng.choice("+-"), label))
    return rows


def expected(records, rows, line_length):
    """The FASTA text Picard writes for `rows` (no failure case)."""
    bases = dict(records)
    out = []
    wrap = abs(line_length)
    for contig, start, end, strand, name in rows:
        seq = bases[contig][start - 1:end]
        if strand == "-":
            seq = seq[::-1].translate(COMPLEMENT)
        out.append(f">{name}\n")
        for i, base in enumerate(seq):
            if i > 0 and i % wrap == 0:
                out.append("\n")
            out.append(base)
        out.append("\n")
    return "".join(out)


def rng(seed):
    return random.Random(seed)
