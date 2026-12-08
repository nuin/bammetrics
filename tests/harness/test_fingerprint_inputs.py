"""tests/concordance/fingerprint_inputs.py, the tier C generator of wave W26: the
same seed writes the same bytes, people follow their haplotype draws block by
block, twins carry equal genotypes, and the 100 case seeds hold the planned mix.
Needs samtools, bgzip and tabix; no Picard and no release binary."""
import gzip
from collections import Counter

import fingerprint_inputs as fi


def tree(root):
    return {p.relative_to(root): p.read_bytes() for p in sorted(root.rglob("*")) if p.is_file()}


def records(path):
    """{(chrom, pos): (REF, ALT, GT)} of a one-sample VCF."""
    out = {}
    for line in gzip.decompress(path.read_bytes()).decode().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        out[(f[0], int(f[1]))] = (f[3], f[4], f[9].split(":")[0])
    return out


def test_same_seed_same_bytes(tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    one, two = fi.case(first, 7), fi.case(second, 7)
    assert one.bam.relative_to(first) == two.bam.relative_to(second)
    assert one.args == two.args and one.sequenced == two.sequenced
    a, b = tree(first), tree(second)
    assert a.keys() == b.keys() and a == b
    assert any(path.suffix == ".bam" for path in a)


def test_people_follow_blocks(tmp_path):
    crowd = fi.people(tmp_path, "map_small")
    blocks, again = fi.sample_people("map_small", fi.reference_sequences())
    assert again.draws == crowd.draws
    checked = 0
    for person in fi.PEOPLE:
        written = records(crowd.paths[(person, False)])
        for block, (h1, h2) in zip(blocks, crowd.draws[person]):
            for snp in block.snps:
                locus = (snp.chrom, snp.pos)
                pick = (snp.allele1, snp.allele2)
                assert crowd.alleles[person][locus] == (pick[h1], pick[h2])
                if (person, locus) in crowd.dropped:
                    assert locus not in written
                    continue
                ref, alt, gt = written[locus]
                if (person, locus) in crowd.missing:
                    assert gt == "./."
                    continue
                count = (pick[h1] == alt) + (pick[h2] == alt)
                assert gt == ("0/0", "0/1", "1/1")[count], (person, snp.name)
                checked += 1
    assert checked > 300


def test_twins_equal(tmp_path):
    crowd = fi.people(tmp_path, "map_main")
    for twin, original in fi.TWINS.items():
        assert crowd.draws[twin] == crowd.draws[original]
        for pl in (False, True):
            a = records(crowd.paths[(twin, pl)])
            b = records(crowd.paths[(original, pl)])
            assert a == b and len(a) > 200


def test_case_mix():
    plans = [fi.plan(seed) for seed in fi.CASE_SEEDS]
    assert Counter(p.kind for p in plans) == {"same": 50, "twin": 10, "other": 30, "mix": 10}
    assert Counter(p.map for p in plans) == {"map_small": 20, "map_main": 60, "map_edge": 20}
    twins = {**fi.TWINS, **{v: k for k, v in fi.TWINS.items()}}
    for p in plans:
        if p.kind == "same":
            assert p.sequenced == (p.expected_person,)
        elif p.kind == "twin":
            assert p.sequenced == (twins[p.expected_person],)
        elif p.kind == "other":
            assert p.sequenced[0] not in (p.expected_person, twins.get(p.expected_person))
        else:
            assert len(p.sequenced) == 2 and p.sequenced[0] == p.expected_person
        assert p.depth in fi.DEPTHS and 1 <= p.read_groups <= 3
    assert len({p.depth for p in plans}) == len(fi.DEPTHS)


def test_multi_sample_genotypes(tmp_path):
    """A case with `multi` reads GENOTYPES with all 12 people, so some cases leave
    Picard's empty other-sample fingerprint first (exit 2); the others read one person."""
    plans = [fi.plan(seed) for seed in fi.CASE_SEEDS]
    count = sum(p.multi for p in plans)
    assert 25 <= count <= 55, count
    crowd = fi.people(tmp_path, "map_small")
    for pl in (False, True):
        text = gzip.decompress(crowd.paths[("multi", pl)].read_bytes()).decode()
        header = next(line for line in text.splitlines() if line.startswith("#CHROM"))
        assert header.split("\t")[9:] == fi.PEOPLE
    case = fi.case(tmp_path, next(p.seed for p in plans if p.multi))
    assert case.genotypes.name.startswith("multi")
