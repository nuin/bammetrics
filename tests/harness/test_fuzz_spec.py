"""fuzz.mate_cigar_spec (tests/concordance/fuzz.py): the input of the two
mate-cigar tools carries every `MC` tag as `samtools fixmate -m` writes it,
whatever `random_tags` drew (ruling R9 of wave W24)."""
import random
import shutil
import subprocess
from pathlib import Path

import pytest

import fuzz


def mc_tags(spec):
    """{(name, flag): MC value or None} over every record."""
    tags = {}
    for template in spec.templates:
        for record in template.records:
            fields = record.split("\t")
            mc = [t[5:] for t in fields[10:] if t.startswith("MC:Z:")]
            assert len(mc) <= 1, record
            tags[(template.name, int(fields[0]))] = mc[0] if mc else None
    return tags


def test_drawn_specs_hold_wrong_and_missing_mate_cigars():
    """The draw itself corrupts MC, so the rewrite has work to do."""
    wrong = missing = 0
    for index in range(40):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        fixed = mc_tags(fuzz.mate_cigar_spec(spec))
        for key, value in mc_tags(spec).items():
            if fixed[key] is not None and value is None:
                missing += 1
            elif fixed[key] is not None and value != fixed[key]:
                wrong += 1
    assert wrong > 10 and missing > 10, (wrong, missing)


def test_mate_cigar_is_the_mate_cigar_on_every_record():
    for index in range(40):
        spec = fuzz.mate_cigar_spec(fuzz.random_spec(random.Random(1 * 1_000_003 + index)))
        for template in spec.templates:
            fields = [r.split("\t") for r in template.records]
            for f in fields:
                flag = int(f[0])
                mc = [t[5:] for t in f[10:] if t.startswith("MC:")]
                others = [m for m in fields if m is not f]
                if flag & fuzz.PAIRED and not flag & fuzz.MATE_UNMAPPED and len(fields) == 2:
                    assert mc == [others[0][4]], (template.name, f)
                else:
                    assert mc == [], (template.name, f)


def test_rewrite_draws_nothing_and_is_idempotent():
    spec = fuzz.random_spec(random.Random(1_000_010))
    once = fuzz.mate_cigar_spec(spec)
    assert fuzz.mate_cigar_spec(once).sam_text() == once.sam_text()
    assert fuzz.input_spec("CollectDuplicateMetrics", spec) is spec
    assert fuzz.input_spec("SimpleMarkDuplicatesWithMateCigar", spec).sam_text() == once.sam_text()


@pytest.mark.skipif(shutil.which("samtools") is None, reason="needs samtools")
def test_equals_samtools_fixmate(tmp_path):
    """Every MC tag of the rewrite equals the one `samtools fixmate -m` writes
    for the same records (names made unique, as fixmate pairs by name).
    fixmate writes `MC:Z:*` beside an unmapped mate; the rewrite writes no
    tag there, as htsjdk's `SamPairUtil.setMateInfo` leaves it."""
    compared = 0
    for index in range(20):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        for i, template in enumerate(spec.templates):
            template.name = f"t{index}_{i}"
        ours = mc_tags(fuzz.mate_cigar_spec(spec))
        sam = tmp_path / f"{index}.sam"
        sam.write_text(spec.sam_text())
        collated = subprocess.run(["samtools", "sort", "-n", "-O", "SAM", str(sam)],
                                  capture_output=True, check=True).stdout
        fixed = subprocess.run(["samtools", "fixmate", "-m", "-O", "SAM", "-", "-"], input=collated,
                               capture_output=True, check=True).stdout.decode()
        for line in fixed.splitlines():
            if line.startswith("@"):
                continue
            fields = line.split("\t")
            flag = int(fields[1])
            if flag & (fuzz.SECONDARY | fuzz.SUPPLEMENTARY):
                continue
            mc = [t[5:] for t in fields[11:] if t.startswith("MC:Z:") and t != "MC:Z:*"]
            key = (fields[0], flag)
            if key in ours:
                assert (mc[0] if mc else None) == ours[key], line
                compared += 1
    assert compared > 200, compared


def test_picard_error_and_same_message(tmp_path):
    """A both-fail case names Picard's exception message and checks that
    bammetrics's error line holds it."""
    (tmp_path / "stderr.txt").write_text(
        "INFO\tstarting\n"
        'Exception in thread "main" picard.PicardException: Found a samRecordWithOrdinal with '
        "sufficiently large clipping that we may have\n\tat picard.sam.markduplicates.X\n")
    picard = fuzz.picard_error(tmp_path)
    assert picard.startswith("Found a samRecordWithOrdinal with sufficiently large clipping")
    assert fuzz.same_message("bammetrics: Found a samRecordWithOrdinal with sufficiently large "
                             "clipping that we may have", picard)
    assert not fuzz.same_message("bammetrics: option MINIMUM_DISTANCE is not implemented", picard)
    assert not fuzz.same_message("anything", fuzz.picard_error(tmp_path / "missing"))


def rx_tags(spec):
    """{(name, flag): RX value or None} over every record."""
    tags = {}
    for template in spec.templates:
        for record in template.records:
            fields = record.split("\t")
            rx = [t[5:] for t in fields[10:] if t.startswith("RX:Z:")]
            assert len(rx) <= 1, record
            tags[(template.name, int(fields[0]))] = rx[0] if rx else None
    return tags


def test_umi_on_every_record():
    records = 0
    for index in range(40):
        spec = fuzz.input_spec(fuzz.UMI_TOOL, fuzz.random_spec(random.Random(1 * 1_000_003 + index)))
        for (name, flag), rx in rx_tags(spec).items():
            assert rx is not None and len(rx) == 6 and set(rx) <= set("ACGTN"), (name, flag, rx)
            records += 1
    assert records > 200, records


def test_mates_share_umi():
    shared = 0
    for index in range(40):
        spec = fuzz.input_spec(fuzz.UMI_TOOL, fuzz.random_spec(random.Random(1 * 1_000_003 + index)))
        for template in spec.templates:
            values = {t[5:] for r in template.records for t in r.split("\t")[10:] if t.startswith("RX:Z:")}
            assert len(values) == 1, template.name
            shared += len(template.records) > 1
    assert shared > 20, shared


def test_umi_has_families_n_and_changes():
    umis = [fuzz.template_umi(f"r{i}") for i in range(2000)]
    assert any("N" in u for u in umis)
    assert len(set(umis)) > len(fuzz.UMI_POOL)
    assert set(umis) - set(fuzz.UMI_POOL)


def test_umi_spec_draws_nothing():
    rng = random.Random(7)
    spec = fuzz.random_spec(rng)
    before = rng.getstate()
    once = fuzz.umi_spec(spec)
    assert rng.getstate() == before
    assert fuzz.umi_spec(once).sam_text() == once.sam_text()
    assert fuzz.input_spec("CollectDuplicateMetrics", spec) is spec


def test_replicate_input_has_umi_and_barcode_quality():
    spec = fuzz.input_spec(fuzz.REPLICATE_TOOL, fuzz.random_spec(random.Random(1_000_011)))
    for template in spec.templates:
        for record in template.records:
            tags = record.split("\t")[10:]
            assert sum(t.startswith("RX:Z:") for t in tags) == 1
            assert sum(t.startswith("QX:Z:") for t in tags) == 1


def test_replicate_vcf_contigs_equal_dictionary():
    sites = 0
    for index in range(20):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        lines = fuzz.replicate_vcf_text(spec).splitlines()
        contigs = [l for l in lines if l.startswith("##contig")]
        assert contigs == [f"##contig=<ID={n},length={len(s)}>" for n, s in spec.contigs]
        lengths = dict((n, len(s)) for n, s in spec.contigs)
        order = [n for n, _ in spec.contigs]
        last = (-1, 0)
        for line in lines:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            assert f[0] in lengths and 1 <= int(f[1]) <= lengths[f[0]]
            assert f[3] in "ACGT" and f[4] in "ACGT" and f[3] != f[4]
            assert f[9] in ("0/1:99", "0/1:80", "1|0:99", "1|0:80"), f[9]
            key = (order.index(f[0]), int(f[1]))
            assert key > last
            last = key
            sites += 1
    assert sites > 100, sites


def test_replicate_vcf_draws_nothing_and_is_written_beside_the_fasta(tmp_path):
    rng = random.Random(9)
    spec = fuzz.random_spec(rng)
    before = rng.getstate()
    path = fuzz.replicate_vcf(spec, tmp_path / "ref.fa")
    assert rng.getstate() == before
    assert path == tmp_path / "example.vcf"
    assert path.read_text() == fuzz.replicate_vcf_text(spec)


def test_old_commands_keep_their_draws():
    """The two new commands come after the five old ones, and the old five
    draw before them (seed 5: the arguments of the first five do not depend on
    the new draws, so earlier cache keys stay)."""
    commands = fuzz.random_commands(random.Random(5), Path("a.bam"), Path("d/ref.fa"))
    assert [c[0] for c in commands] == [
        "CollectMultipleMetrics", "CollectDuplicateMetrics", "EstimateLibraryComplexity",
        "MarkDuplicatesWithMateCigar", "SimpleMarkDuplicatesWithMateCigar",
        fuzz.UMI_TOOL, fuzz.REPLICATE_TOOL, fuzz.FINGERPRINT_TOOL, *fuzz.CROSSCHECK_TOOLS,
        *fuzz.SEEDED_TOOLS]
    assert commands[6][2][0] == "V=d/example.vcf"
    assert commands[7][2][:2] == ["G=d/example_genotypes.vcf", "H=d/example.haplotype_map.txt"]
    again = fuzz.random_commands(random.Random(5), Path("a.bam"), Path("d/ref.fa"))
    assert again[:6] == commands[:6]


def test_crosscheck_draws_nothing():
    """The two crosscheck commands take CROSSCHECK_BY from a hash of the example, so the
    generator state after `random_commands` is the one it had before the commands were added
    (ruling R29): earlier commands and cache keys stay."""
    rng = random.Random(9)
    state, shared = rng.getstate(), random.getstate()
    commands = fuzz.crosscheck_commands(rng, Path("a.bam"), Path("d/ref.fa"))
    assert rng.getstate() == state and random.getstate() == shared
    assert [c[0] for c in commands] == list(fuzz.CROSSCHECK_TOOLS)
    for tool, key, args in commands:
        assert key == "O"
        assert args[0] == "H=d/example.haplotype_map.txt"
    by = commands[0][2][1].split("=")
    assert by[0] == "CROSSCHECK_BY" and by[1] in ("FILE", "SAMPLE", "LIBRARY", "READGROUP")
    assert commands[1][2][1:] in ([], ["CROSSCHECK_LIBRARIES=true"], ["CROSSCHECK_SAMPLES=true"])
    assert commands == fuzz.crosscheck_commands(random.Random(1), Path("a.bam"), Path("d/ref.fa"))
    ends = fuzz.random_commands(random.Random(5), Path("a.bam"), Path("d/ref.fa"))[-5:-3]
    assert [c[0] for c in ends] == list(fuzz.CROSSCHECK_TOOLS)


def test_seeded_fingerprint_draws_nothing():
    """The three W28 commands take C, LOCUS_MAX_READS and CALCULATE_BY from a hash of the
    example, so the generator state after them is the one before (ruling R28): earlier
    commands and cache keys stay."""
    rng = random.Random(9)
    state, shared = rng.getstate(), random.getstate()
    commands = fuzz.seeded_fingerprint_commands(rng, Path("a.bam"), Path("d/ref.fa"))
    assert rng.getstate() == state and random.getstate() == shared
    assert [c[0] for c in commands] == list(fuzz.SEEDED_TOOLS)
    for tool, key, args in commands:
        assert key == "O" and "H=d/example.haplotype_map.txt" in args
    for _, _, args in commands[:2]:
        assert args[0] == "R=d/ref.fa"
        assert 0 <= float(args[2].split("=")[1]) <= 0.5
        assert int(args[3].split("=")[1]) in fuzz.SEEDED_CAPS
    assert commands[2][2][1].split("=")[1] in fuzz.CROSSCHECK_BY
    assert commands == fuzz.seeded_fingerprint_commands(random.Random(1), Path("a.bam"),
                                                        Path("d/ref.fa"))
    assert fuzz.random_commands(random.Random(5), Path("a.bam"), Path("d/ref.fa"))[-3:] == commands


def test_seeded_tools_read_known_groups_and_name_a_vcf():
    spec = fuzz.random_spec(random.Random(17))
    for tool in fuzz.SEEDED_TOOLS:
        assert fuzz.input_spec(tool, spec).sam_text() == \
            fuzz.input_spec(fuzz.FINGERPRINT_TOOL, spec).sam_text()
        assert not fuzz.wrote_with_status(tool, 1, ["out"])
    assert [fuzz.out_name(t) for t in fuzz.SEEDED_TOOLS] == ["out.vcf", "out.vcf", "out"]
    assert fuzz.vcf_record_lines(b"##a=1\n#CHROM\tPOS\nchr1\t5\n") == [b"#CHROM\tPOS", b"chr1\t5"]


def test_crosscheck_tools_read_known_groups_and_exit_with_files():
    spec = fuzz.random_spec(random.Random(17))
    for tool in fuzz.CROSSCHECK_TOOLS:
        assert fuzz.input_spec(tool, spec).sam_text() == \
            fuzz.input_spec(fuzz.FINGERPRINT_TOOL, spec).sam_text()
        assert fuzz.wrote_with_status(tool, 1, ["out"])
        assert not fuzz.wrote_with_status(tool, 1, [])
        assert not fuzz.wrote_with_status(tool, 2, ["out"])
    assert fuzz.wrote_with_status(fuzz.FINGERPRINT_TOOL, 2, ["out"])


def fingerprint_snps(spec):
    return [snp for _, snps in fuzz.fingerprint_blocks(spec) for snp in snps]


def test_fingerprint_map_draws_nothing(tmp_path):
    spec = fuzz.random_spec(random.Random(11))
    rng = random.Random(3)
    state, shared = rng.getstate(), random.getstate()
    path = fuzz.fingerprint_map(spec, tmp_path / "ref.fa")
    fuzz.fingerprint_vcf(spec, tmp_path / "ref.fa")
    assert rng.getstate() == state and random.getstate() == shared
    assert path == tmp_path / "example.haplotype_map.txt"
    again = path.read_text()
    fuzz.fingerprint_map(spec, tmp_path / "ref.fa")
    assert path.read_text() == again


def test_fingerprint_map_contigs_in_dictionary(tmp_path):
    for index in range(30):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        lines = fuzz.fingerprint_map(spec, tmp_path / "ref.fa").read_text().splitlines()
        dictionary = {l.split("\t")[1][3:]: int(l.split("\t")[2][3:])
                      for l in lines if l.startswith("@SQ")}
        assert dictionary == {name: len(seq) for name, seq in spec.contigs}
        rows = [l.split("\t") for l in lines if not l.startswith(("@", "#"))]
        assert rows, index
        names = [r[2] for r in rows]
        assert len(set(names)) == len(names)
        for row in rows:
            assert row[0] in dictionary and 1 <= int(row[1]) <= dictionary[row[0]], row
            assert set(row[3] + row[4]) <= set("ACGT") and row[3] != row[4], row
            assert 0.05 <= float(row[5]) <= 0.5, row
        loci = [(r[0], r[1]) for r in rows]
        assert len(set(loci)) == len(loci)


def test_fingerprint_vcf_one_record_per_snp(tmp_path):
    for index in range(30):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        lines = fuzz.fingerprint_vcf(spec, tmp_path / "ref.fa").read_text().splitlines()
        records = [l.split("\t") for l in lines if not l.startswith("#")]
        snps = fingerprint_snps(spec)
        assert sorted((r[0], int(r[1])) for r in records) == sorted((s[0], s[1]) for s in snps)
        contigs = [l for l in lines if l.startswith("##contig")]
        assert len(contigs) == len(spec.contigs)
        for r in records:
            assert r[3] != r[4] and len(r) == 10 and r[9] in ("0/0", "0/1", "1/1", "./."), r


def test_known_groups_name_a_header_group_on_every_record():
    fixed = 0
    for index in range(60):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        out = fuzz.umi_spec(spec)
        if not fuzz.known_groups(spec):
            continue
        groups = {g for g, _ in spec.groups}
        for template in out.templates:
            for record in template.records:
                rg = [t[5:] for t in record.split("\t")[10:] if t.startswith("RG:Z:")]
                assert len(rg) == 1 and rg[0] in groups, record
        fixed += 1
    assert fixed > 10, fixed


def test_fingerprint_spec_one_sample_known_groups():
    rewritten = kept = 0
    for index in range(60):
        spec = fuzz.random_spec(random.Random(1 * 1_000_003 + index))
        before = spec.sam_text()
        out = fuzz.input_spec(fuzz.FINGERPRINT_TOOL, spec)
        assert spec.sam_text() == before
        if not fuzz.known_groups(spec):
            assert out is spec
            kept += 1
            continue
        assert {fields["SM"] for _, fields in out.groups} == {"S"}
        groups = {g for g, _ in out.groups}
        for template in out.templates:
            seen = {t[5:] for r in template.records for t in r.split("\t")[10:]
                    if t.startswith("RG:Z:")}
            assert len(seen) == 1 and seen <= groups, (template.name, seen)
        assert fuzz.input_spec(fuzz.FINGERPRINT_TOOL, out).sam_text() == out.sam_text()
        rewritten += 1
    assert rewritten > 20 and kept > 3, (rewritten, kept)
