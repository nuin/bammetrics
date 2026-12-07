"""fuzz.mate_cigar_spec (tests/concordance/fuzz.py): the input of the two
mate-cigar tools carries every `MC` tag as `samtools fixmate -m` writes it,
whatever `random_tags` drew (ruling R9 of wave W24)."""
import random
import shutil
import subprocess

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
