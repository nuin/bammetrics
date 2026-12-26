"""The both-err record of tests/concordance/fuzz_bam_writers.py: each side's
error line and reason, on error texts both tools printed in a seed 1 run, and
the per-line logs of a PicardBatch run (run_picard.split_batch_log)."""
from fuzz_bam_writers import both_err, error_line
from run_picard import BATCH_MARK, split_batch_log

PICARD_NPE = ('java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.'
              'getReadGroupId()" because the return value of "htsjdk.samtools.SAMRecord.'
              'getReadGroup()" is null')
OURS_NPE = ('bammetrics: Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" '
            'because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null (read r2)')
PICARD_DISTANCE = ("02:58:25 INFO  NativeLibraryLoader - Loading libgkl_compression.dylib\n"
                   "record #1: r2\t115\tc1\t431\t20\t1S752M\n"
                   " missed including it in an early duplicate marking iteration.  Please increase "
                   "the minimum distance to at least 923bp\nto ensure it is considered (was 100).\n")
OURS_DISTANCE = "bammetrics: Found a samRecordWithOrdinal with sufficiently large clipping that we may have\n"


def test_the_same_fault_in_both_wordings_is_the_same_reason():
    record = both_err(3, PICARD_NPE, OURS_NPE)
    assert record["same_reason"]
    assert record["picard_reason"] == "no read group in the header"
    record = both_err(4, PICARD_DISTANCE, OURS_DISTANCE)
    assert record["same_reason"], record
    assert record["picard"].startswith("record #1: r2")


def test_different_faults_or_unknown_ones_are_not_the_same_reason():
    assert not both_err(1, PICARD_NPE, OURS_DISTANCE)["same_reason"]
    assert not both_err(2, "java.io.IOException: disk", "bammetrics: disk")["same_reason"]


def test_the_error_line_prefers_the_exception():
    log = "INFO started\nhtsjdk.samtools.SAMException: Found two records\n"
    assert error_line(log) == "htsjdk.samtools.SAMException: Found two records"
    assert error_line("") == ""


def test_a_batch_log_is_cut_at_its_line_marks():
    stderr = f"JVM banner\n{BATCH_MARK}0\nfirst\n{BATCH_MARK}1\n{BATCH_MARK}2\nthird a\nthird b\n"
    assert split_batch_log(stderr, 3) == ["first", "", "third a\nthird b"]
