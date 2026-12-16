"""LiftoverVcf against Picard 3.5.0 (tier B, wave W19).

Inputs: liftover_vcfs.py on the references and chains of liftover_inputs.py (both strands,
a source-only and a target-only gap, two chains over one region, a chain onto a contig the
target lacks, a block of no base), every record kind of spec-LiftoverVcf section 11.

- Equal: OUTPUT and REJECT by compare_vcf's rule with the header rule of vcf_headers.json
  (the `##reference=file:` line is volatile); a plain OUTPUT's .idx equals Picard's with its
  URI, size and time masked, a .vcf.gz's .tbi answers every tabix query as Picard's does; the
  exit code; the log lines of LiftoverVcf and LiftOver, level, class and text, in order
  (the timestamp and Picard's banner aside).
- Fail: both fail, Picard's message is in bammetrics' error, and bammetrics leaves no OUTPUT,
  no index and no REJECT (Picard leaves empty or partial files).
- Ties: 20,000 records at one place after 100 others, runs of 8,000 and 20,000, as
  test_sort_vcf.py does.
- bammetrics alone: an earlier OUTPUT kept on a failure, an OUTPUT that is an input refused,
  a missing BCF refused, the chain step equal to Picard's files.
"""
import subprocess
from pathlib import Path

import pytest

from cases import BAMMETRICS
from compare import compare_idx, vcf_lines
from conftest import RESULTS
from liftover_vcfs import build_all
from run_picard import picard_env
from test_vcf_writer import contigs_of, tabix_regions
from vcf_tool_cases import compare_files


@pytest.fixture(scope="session")
def data(tmp_path_factory):
    return build_all(tmp_path_factory.mktemp("liftover_vcf"))


def run(side, args, cwd=None):
    if side == "picard":
        return subprocess.run(["picard", "LiftoverVcf", *map(str, args)], env=picard_env(),
                              capture_output=True, text=True, cwd=cwd)
    return subprocess.run([str(BAMMETRICS), "LiftoverVcf", *map(str, args)],
                          capture_output=True, text=True, cwd=cwd)


def log_lines(stderr):
    """(level, class, text) of each LiftoverVcf and LiftOver line; Picard's lines carry a
    timestamp field, bammetrics' do not. Lines with no text (Picard's banner) aside."""
    out = []
    for line in stderr.split("\n"):
        fields = line.split("\t")
        if fields[0] not in ("INFO", "WARNING", "ERROR"):
            continue
        if len(fields) == 4:
            fields = [fields[0], fields[2], fields[3]]
        if len(fields) == 3 and fields[1] in ("LiftoverVcf", "LiftOver") and fields[2]:
            out.append(tuple(fields))
    return out


def lift(tmp, data, args=(), inp="calls.vcf", ref="tgt.fa", chain="chain.txt", ext=".vcf",
         reject_ext=None, outcome="equal", says=None, tag=""):
    """Run both tools and compare as the module doc says. Returns the outputs."""
    reject_ext = ext if reject_ext is None else reject_ext
    outs, rejects, done = {}, {}, {}
    for side in ("picard", "ours"):
        out, rej = tmp / f"{side}{tag}{ext}", tmp / f"{side}{tag}.reject{reject_ext}"
        done[side] = run(side, [f"I={data / inp}", f"O={out}", f"REJECT={rej}",
                                f"C={data / chain}", f"R={data / ref}", *args])
        outs[side], rejects[side] = out, rej
    label = f"{inp} {chain} {ref} {list(args)} {ext}"
    p, o = done["picard"], done["ours"]
    if outcome == "same":
        outcome = "equal" if p.returncode == 0 else "fail"
    if outcome == "fail":
        assert p.returncode != 0, f"{label}: Picard did not fail"
        assert o.returncode != 0, f"{label}: bammetrics did not fail"
        left = [f.name for f in tmp.iterdir() if f.name.startswith(f"ours{tag}")]
        assert not left, f"{label}: bammetrics left {left}"
        if says is not None:
            assert says in p.stderr, f"{label}: Picard said {p.stderr[-1500:]!r}"
            assert says in o.stderr, f"{label}: bammetrics said {o.stderr!r}"
        RESULTS.append((f"LiftoverVcf fail {label}", 1, 1, "both fail"))
        return outs
    assert p.returncode == 0, f"{label}: Picard failed:\n{p.stderr[-800:]}"
    assert o.returncode == 0, f"{label}: bammetrics failed:\n{o.stderr[-800:]}"
    problems = compare_files([(outs["picard"], outs["ours"]), (rejects["picard"], rejects["ours"])])
    assert not problems, f"{label}:\n  " + "\n  ".join(problems[:20])
    for index in (".idx", ".tbi"):
        picard_index = Path(str(outs["picard"]) + index)
        ours_index = Path(str(outs["ours"]) + index)
        assert picard_index.exists() == ours_index.exists(), f"{label}: {index}"
        if not picard_index.exists():
            continue
        if index == ".idx":
            assert not compare_idx(picard_index, ours_index), label
        else:
            contigs = contigs_of(vcf_lines(outs["picard"]))
            assert tabix_regions(outs["picard"], contigs) == tabix_regions(outs["ours"], contigs)
    assert log_lines(p.stderr) == log_lines(o.stderr), (
        f"{label}: log lines\n  " + "\n  ".join(map(str, log_lines(p.stderr))) + "\n  ----\n  "
        + "\n  ".join(map(str, log_lines(o.stderr))))
    records = sum(1 for line in vcf_lines(outs["picard"]) if not line.startswith("#"))
    rejected = sum(1 for line in vcf_lines(rejects["picard"]) if not line.startswith("#"))
    RESULTS.append((f"LiftoverVcf {label}", records + rejected, records + rejected,
                    "records equal"))
    return outs


# name: (args, keywords of lift)
EQUAL = {
    "default": ([], {}),
    "gz_output": ([], {"ext": ".vcf.gz"}),
    "gz_reject_only": ([], {"reject_ext": ".vcf.gz"}),
    "bgzf_input": ([], {"inp": "calls.vcf.gz"}),
    "gzip_input": ([], {"inp": "calls_gzip.vcf.gz"}),
    "unsorted_samples": ([], {"inp": "unsorted.vcf"}),
    "no_samples": ([], {"inp": "nosamples.vcf"}),
    "empty": ([], {"inp": "empty.vcf"}),
    "v43": ([], {"inp": "v43.vcf"}),
    "no_fai": ([], {"ref": "tgt_nofai.fa"}),
    "input_filter_line": ([], {"inp": "notarget_filter.vcf"}),
    "repeat_shift": ([], {"inp": "repeat.vcf", "ref": "tgt_rep.fa"}),
    "recover": (["RECOVER_SWAPPED_REF_ALT=true"], {}),
    "recover_unsorted": (["RECOVER_SWAPPED_REF_ALT=true"], {"inp": "unsorted.vcf"}),
    "original_position": (["WRITE_ORIGINAL_POSITION=true"], {}),
    "original_both": (["WRITE_ORIGINAL_POSITION=true", "WRITE_ORIGINAL_ALLELES=true",
                       "RECOVER_SWAPPED_REF_ALT=true"], {}),
    "original_alleles_allowed": (["WRITE_ORIGINAL_ALLELES=true",
                                  "ALLOW_MISSING_FIELDS_IN_HEADER=true"], {}),
    "tags_added": (["RECOVER_SWAPPED_REF_ALT=true", "TAGS_TO_REVERSE=AF2",
                    "TAGS_TO_DROP=DP"], {}),
    "tags_null": (["RECOVER_SWAPPED_REF_ALT=true", "TAGS_TO_REVERSE=null",
                   "TAGS_TO_DROP=null"], {}),
    "tags_null_then": (["RECOVER_SWAPPED_REF_ALT=true", "TAGS_TO_REVERSE=null",
                        "TAGS_TO_REVERSE=AF2"], {}),
    "min_match_05": (["LIFTOVER_MIN_MATCH=0.5"], {}),
    "min_match_095": (["LIFTOVER_MIN_MATCH=0.95"], {}),
    "min_match_11": (["LIFTOVER_MIN_MATCH=1.1"], {}),
    "no_failed_log": (["LOG_FAILED_INTERVALS=false"], {}),
    "warn_missing": (["WARN_ON_MISSING_CONTIG=true"], {"inp": "missing.vcf",
                                                       "chain": "chain_missing.txt"}),
    "disable_sort": (["DISABLE_SORT=true"], {}),
    "disable_sort_gz": (["DISABLE_SORT=true"], {"ext": ".vcf.gz"}),
    "disable_sort_index_false": (["DISABLE_SORT=true", "CREATE_INDEX=false"], {}),
    "index_true": (["CREATE_INDEX=true"], {}),
    "ram_1": (["MAX_RECORDS_IN_RAM=1", "RECOVER_SWAPPED_REF_ALT=true"], {}),
    "ram_7": (["MAX_RECORDS_IN_RAM=7", "RECOVER_SWAPPED_REF_ALT=true"], {}),
    "ram_50": (["MAX_RECORDS_IN_RAM=50"], {"ext": ".vcf.gz"}),
    "ram_7_unsorted": (["MAX_RECORDS_IN_RAM=7"], {"inp": "unsorted.vcf"}),
    "lenient": (["VALIDATION_STRINGENCY=LENIENT", "MAX_RECORDS_IN_RAM=3"], {}),
    "chain_gz": ([], {"chain": "chain.txt.gz"}),
    "chain_crlf": ([], {"chain": "chain_crlf.txt"}),
    "chain_comments": ([], {"chain": "chain_comments.txt"}),
    "chain_repeated": ([], {"chain": "chain_repeated.txt"}),
    "chain_dup_id": ([], {"chain": "chain_dup_id.txt"}),
    "chain_scores": ([], {"chain": "chain_scores.txt"}),
    "verbosity_warning": (["VERBOSITY=WARNING"], {}),
}

# name: (args, keywords, text both tools print)
FAIL = {
    "missing_contig": ([], {"inp": "missing.vcf", "chain": "chain_missing.txt"},
                       "Encountered a contig, t9 that is not part of the target reference."),
    "no_dict": ([], {"ref": "tgt_nodict.fa"}, "must have an associated Dictionary .dict file"),
    "index_and_disable_sort": (["CREATE_INDEX=true", "DISABLE_SORT=true"], {},
                               "CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive."),
    "original_alleles_alone": (["WRITE_ORIGINAL_ALLELES=true"], {},
                               "Key OriginalAlleles found in VariantContext field INFO at t2:1"),
    "original_alleles_spill": (["WRITE_ORIGINAL_ALLELES=true", "MAX_RECORDS_IN_RAM=5"], {},
                               "Key OriginalAlleles found in VariantContext field INFO"),
    "iupac_shift": ([], {"inp": "iupac.vcf", "ref": "tgt_iupac.fa"},
                    "Unexpected base in allele bases 'RG'"),
    "bad_af": (["RECOVER_SWAPPED_REF_ALT=true"], {"inp": "bad_af.vcf"},
               'For input string: "x1"'),
    "zero_block": ([], {"inp": "zero_block.vcf"}, "Should have been some intersection."),
    "ram_0": (["MAX_RECORDS_IN_RAM=0"], {}, "maxRecordsInRam must be > 0"),
    "missing_input": ([], {"inp": "absent.vcf"}, None),
    "missing_chain": ([], {"chain": "absent.txt"}, None),
    "missing_reference": ([], {"ref": "absent.fa"}, None),
    "bad_fields": ([], {"chain": "bad_fields.txt"}, "chain line has wrong number of fields"),
    "bad_terminal": ([], {"chain": "bad_terminal.txt"},
                     "Reached end of chain without seeing terminal block"),
    "bad_int": ([], {"chain": "bad_int.txt"}, 'For input string: "x"'),
    "bad_name": ([], {"chain": "bad_name.txt"}, "Chain 3has empty from sequence name."),
    "bad_blank": ([], {"chain": "bad_blank.txt"}, "chain line has wrong number of fields"),
    "bad_header_int": ([], {"chain": "bad_header_int.txt"}, "Invalid field"),
    "bad_validate": ([], {"chain": "bad_validate.txt"}, None),
    "bad_output_name": ([], {"ext": ".txt"}, None),
}


@pytest.mark.parametrize("case", sorted(EQUAL))
def test_equal(data, tmp_path, case):
    args, keywords = EQUAL[case]
    lift(tmp_path, data, args, **keywords)


@pytest.mark.parametrize("case", sorted(FAIL))
def test_both_fail(data, tmp_path, case):
    args, keywords, says = FAIL[case]
    lift(tmp_path, data, args, outcome="fail", says=says, **keywords)


@pytest.mark.parametrize("records_in_ram", [8000, 20000])
def test_ties_in_runs(data, tmp_path, records_in_ram):
    """20,000 records at one place: each run's order (parallelSort past 8,192 records),
    then the runs merged ties-earlier."""
    lift(tmp_path, data, [f"MAX_RECORDS_IN_RAM={records_in_ram}"], inp="ties.vcf",
         ext=".vcf.gz")


def test_every_reason_and_contig_is_met(data, tmp_path):
    """The distinct-value gate: the default run rejects for each of the four reasons and
    lifts onto each target contig, on both strands, with a left shift and a swap seen."""
    outs = lift(tmp_path, data)
    lifted = [line.split("\t") for line in vcf_lines(outs["picard"]) if not line.startswith("#")]
    rejected = [line.split("\t") for line in vcf_lines(tmp_path / "picard.reject.vcf")
                if not line.startswith("#")]
    assert {f[0] for f in lifted} == {"t1", "t2", "t3"}
    assert {f[6] for f in rejected} >= {"NoTarget", "CannotLiftOver", "MismatchedRefAllele",
                                        "IndelStraddlesMultipleIntervals"}
    assert any("ReverseComplementedAlleles" in f[7] for f in lifted)
    assert any(f[0] == "t2" and f[1] == "697" for f in lifted), "the left shift"
    RESULTS.append(("LiftoverVcf distinct values", 1, 1, "every reason and contig"))


def ours(*args):
    return subprocess.run([str(BAMMETRICS), *map(str, args)], capture_output=True, text=True)


def test_bammetrics_alone(data, tmp_path):
    # A failed run keeps an earlier OUTPUT and makes no REJECT.
    earlier = tmp_path / "earlier.vcf"
    earlier.write_text("earlier")
    done = ours("LiftoverVcf", f"I={data / 'missing.vcf'}", f"O={earlier}",
                f"REJECT={tmp_path / 'rej.vcf'}", f"C={data / 'chain_missing.txt'}",
                f"R={data / 'tgt.fa'}")
    assert done.returncode == 1, done.stderr
    assert earlier.read_text() == "earlier"
    assert not (tmp_path / "rej.vcf").exists() and not (tmp_path / "earlier.vcf.idx").exists()
    # An OUTPUT that is an input is refused before the first read (Picard overwrites it).
    copy = tmp_path / "copy.vcf"
    copy.write_bytes((data / "calls.vcf").read_bytes())
    done = ours("LiftoverVcf", f"I={copy}", f"O={copy}", f"REJECT={tmp_path / 'rej.vcf'}",
                f"C={data / 'chain.txt'}", f"R={data / 'tgt.fa'}")
    assert done.returncode != 0 and "is an input" in done.stderr, done.stderr
    assert copy.read_bytes() == (data / "calls.vcf").read_bytes()
    # A missing BCF input fails as a missing VCF does.
    done = ours("LiftoverVcf", f"I={tmp_path / 'in.bcf'}", f"O={tmp_path / 'x.vcf'}",
                f"REJECT={tmp_path / 'rej.vcf'}", f"C={data / 'chain.txt'}",
                f"R={data / 'tgt.fa'}")
    assert done.returncode != 0 and "No such file" in done.stderr, done.stderr
    RESULTS.append(("LiftoverVcf bammetrics alone", 3, 3, "refusals"))


@pytest.mark.parametrize("disable_sort", [False, True])
def test_chain_equals_picard(data, tmp_path, disable_sort):
    """The chain step writes Picard's OUTPUT (through write) and REJECT."""
    extra = ["DISABLE_SORT=true"] if disable_sort else []
    picard_out, picard_rej = tmp_path / "picard.vcf", tmp_path / "picard.reject.vcf"
    done = run("picard", [f"I={data / 'calls.vcf'}", f"O={picard_out}", f"REJECT={picard_rej}",
                          f"C={data / 'chain.txt'}", f"R={data / 'tgt.fa'}", *extra])
    assert done.returncode == 0, done.stderr[-800:]
    ours_out, ours_rej = tmp_path / "ours.vcf", tmp_path / "ours.reject.vcf"
    step = ["liftover-vcf", "--chain", data / "chain.txt", "--reference-sequence",
            data / "tgt.fa", "--reject", ours_rej, "--max-records-in-ram", "9"]
    step += ["--disable-sort"] if disable_sort else []
    done = ours("chain", data / "calls.vcf", "-q", "+", *step, "+", "write", ours_out)
    assert done.returncode == 0, done.stderr
    problems = compare_files([(picard_out, ours_out), (picard_rej, ours_rej)])
    assert not problems, "\n".join(problems[:20])
    RESULTS.append((f"LiftoverVcf chain disable_sort={disable_sort}", 2, 2, "files equal"))
