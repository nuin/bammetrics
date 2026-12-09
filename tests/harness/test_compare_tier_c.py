"""compare.tier_c_cell_relative, compare_crosscheck_tier_c and compare_matrix (wave W27,
ruling R27): the 1e-5 relative rule of NUM_THREADS above 1, with the 1.5e-6 absolute floor
of the 6th printed digit, on hand-written files. No Picard, no release binary."""
import compare

HEADER = ("## htsjdk.samtools.metrics.StringHeader\n# x\n## htsjdk.samtools.metrics.StringHeader\n"
          "# Started on: now\n\n## METRICS CLASS\tpicard.fingerprint.CrosscheckMetric\n"
          "LEFT_GROUP_VALUE\tRIGHT_GROUP_VALUE\tRESULT\tLOD_SCORE\tLEFT_LANE\n")


def metrics(tmp_path, name, rows):
    path = tmp_path / name
    path.write_text(HEADER + "".join("\t".join(r) + "\n" for r in rows) + "\n")
    return path


def test_relative_rule_floor():
    assert compare.tier_c_cell_relative("0.000001", "0.000002") == "near"
    assert compare.tier_c_cell_relative("0.000001", "0.000003") == "differ"


def test_relative_rule_relative_bound():
    assert compare.tier_c_cell_relative("-92.427227", "-92.427900") == "near"
    assert compare.tier_c_cell_relative("-92.427227", "-92.5") == "differ"
    assert compare.tier_c_cell_relative("5", "5") == "exact"


def test_relative_rule_strings_exact():
    assert compare.tier_c_cell_relative("EXPECTED_MATCH", "EXPECTED_MATCH") == "exact"
    assert compare.tier_c_cell_relative("EXPECTED_MATCH", "UNEXPECTED_MATCH") == "differ"
    assert compare.tier_c_cell_relative("-1", "-2") == "differ"
    assert compare.tier_c_cell_relative("lib1", "lib2") == "differ"


def test_relative_rule_question_mark():
    assert compare.tier_c_cell_relative("?", "?") == "exact"
    assert compare.tier_c_cell_relative("?", "1.5") == "differ"
    assert compare.tier_c_cell_relative("1.5", "?") == "differ"


def test_by_key_matches_rows_in_any_order(tmp_path):
    a = [["A", "B", "EXPECTED_MATCH", "10.5", "-1"], ["B", "A", "EXPECTED_MATCH", "10.5", "-1"]]
    picard = metrics(tmp_path, "p.txt", a)
    ours = metrics(tmp_path, "o.txt", a[::-1])
    keyed = compare.compare_crosscheck_tier_c(picard, ours, True, compare.tier_c_cell_relative)
    assert not keyed.problems and not keyed.bad_cells and keyed.exact_cells == 10
    ordered = compare.compare_crosscheck_tier_c(picard, ours, False, compare.tier_c_cell_relative)
    assert any("row order" in p for p in ordered.problems)


def test_by_key_rule_and_missing_row(tmp_path):
    picard = metrics(tmp_path, "p.txt", [["A", "B", "EXPECTED_MATCH", "10.5", "-1"],
                                         ["B", "A", "EXPECTED_MATCH", "7", "-1"]])
    ours = metrics(tmp_path, "o.txt", [["B", "A", "EXPECTED_MATCH", "7.00003", "-1"],
                                       ["A", "B", "EXPECTED_MATCH", "10.5", "-1"]])
    tier = compare.compare_crosscheck_tier_c(picard, ours, True, compare.tier_c_cell_relative)
    assert not tier.problems and not tier.bad_cells and len(tier.near_cells) == 1
    gone = metrics(tmp_path, "g.txt", [["A", "B", "EXPECTED_MATCH", "10.5", "-1"]])
    tier = compare.compare_crosscheck_tier_c(picard, gone, True, compare.tier_c_cell_relative)
    assert tier.problems


def test_matrix(tmp_path):
    p, o = tmp_path / "p", tmp_path / "o"
    p.write_text("LIBRARY\tx\ty\nx\t1.0000\t-2.0000\ny\t-2.0000\t3.0000\n")
    o.write_text("LIBRARY\tx\ty\nx\t1.0000\t-2.0001\ny\t-2.0000\t3.0000\n")
    rule = compare.matrix_rule
    tier = compare.compare_matrix(p, o, rule)
    assert not tier.problems and not tier.bad_cells and len(tier.near_cells) == 1
    o.write_text("LIBRARY\tx\ty\nx\t1.0000\t-2.5\ny\t-2.0000\t3.0000\n")
    assert compare.compare_matrix(p, o, rule).bad_cells
    o.write_text("LIBRARY\ty\tx\ny\t3.0000\t-2.0000\nx\t-2.0000\t1.0000\n")
    assert compare.compare_matrix(p, o, rule, ordered=False).exact_cells == 4
    assert compare.compare_matrix(p, o, rule).problems
