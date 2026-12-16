"""Task R3 (W2), run 21: helium/w2/gate_summary.py, the reading of R3's comparison table that
says how sharp each "agree" is, and the mechanical part of R3's "Done when" list.

The script computes no value of ours and compares nothing new; these tests check that it reads
the committed table correctly and that its stored output is current.
"""

import pathlib
import sys
from decimal import Decimal

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
import gate_summary as gs  # noqa: E402

TABLE = ROOT / "helium" / "w2" / "compare_w2_output.txt"

# A made-up table in the format of compare_w2.py: one row of each kind, with numbers chosen so
# that the ratios are known by hand (they are no values of this project)
HEAD = ["made-up table", "second line", "", "term ours u(ours) reference u(ref) ours-ref U  verdict"]
MADE_UP = "\n".join(HEAD + [
    f"{'A, (m/M)^0':16s} {Decimal('1.000300000000000'):>24.15f} {Decimal('2.0e-4'):>10.1e} {'1.0000(2)':>22s} "
    f"{Decimal('2.0e-4'):>9.1e} {Decimal('3.0e-4'):>+11.2e} {Decimal('4.0e-4'):>9.1e}  agree  [MHz; u(ref): printed; X Table 1]",
    f"{'B, two terms':16s} {Decimal('2.000080000000000'):>24.15f} {Decimal('3.0e-5'):>10.1e} {'2.00000':>22s} "
    f"{Decimal('5.0e-6'):>9.1e} {Decimal('8.0e-5'):>+11.2e} {Decimal('3.5e-5'):>9.1e}  in between  [alpha^6 m; u(ref): half last digit; X Table 1]",
    f"{'C':16s} {Decimal('-3.000000000000000'):>24.15f} {Decimal('1.0e-3'):>10.1e} {'-2.0':>22s} "
    f"{Decimal('5.0e-2'):>9.1e} {Decimal('-1.0'):>+11.2e} {Decimal('5.1e-2'):>9.1e}  disagree  [; u(ref): half last digit; X Table 1]",
    f"{'D':16s} {'not computed yet':>24s} {'':>10s} {'7.0':>22s}",
    "",
    "'disagree' in this table is a footer line and is not a row.",
]) + "\n"


def test_rows_of_a_made_up_table_are_read_as_written():
    rows = gs.parse_table(MADE_UP)
    assert [r["label"] for r in rows] == ["A, (m/M)^0", "B, two terms", "C", "D"]
    a, b, c, d = rows
    assert (a["verdict"], b["verdict"], c["verdict"], d["verdict"]) == ("agree", "in between", "disagree", None)
    assert a["unit"] == "MHz" and b["unit"] == "alpha^6 m" and c["unit"] == ""
    # the printed uncertainty in brackets is not part of the reference value
    assert a["ref"] == Decimal("1.0000") and a["diff"] == Decimal("0.0003")
    assert a["r"] == Decimal("0.75") and a["w"] == Decimal("2")
    assert a["ours_sharper"] is True                       # u(ours) = u(ref) counts as "<="
    assert b["r"] == Decimal("0.00008") / Decimal("0.000035") and b["ours_sharper"] is False
    assert c["diff"] == Decimal("-1") and c["w"] == Decimal("1.02")
    counts = gs.counts(rows)
    assert counts == {"rows": 4, "with a value": 3, "agree": 1, "in between": 1, "disagree": 1,
                      "agree, u(ours) <= u(ref)": 1, "agree, u(ours) > u(ref)": 0}


def test_a_word_that_contradicts_its_own_numbers_is_refused():
    wrong = MADE_UP.replace("  agree  [MHz", "  disagree  [MHz")
    with pytest.raises(ValueError, match="the table says disagree, its numbers give agree"):
        gs.parse_table(wrong)
    with pytest.raises(ValueError, match="no verdict"):
        gs.parse_table(MADE_UP.replace("  agree  [MHz", "  fine  [MHz"))


def test_the_ratio_r_comes_from_the_full_numbers_not_from_the_rounded_difference():
    """In the committed table every row's r, recomputed from 'ours' and the printed reference,
    gives the word the table prints; and the three-digit difference the table prints is that
    difference rounded."""
    rows = [r for r in gs.parse_table(TABLE.read_text()) if r["verdict"]]
    assert rows
    for line, row in zip(TABLE.read_text().splitlines()[4:], rows):
        printed_diff = Decimal(line.split("  [")[0].split()[-3 if row["verdict"] != "in between" else -4])
        assert abs(row["diff"] - printed_diff) <= abs(printed_diff) * Decimal("0.006"), row["label"]
        word = "agree" if row["r"] <= 1 else "disagree" if row["r"] > 3 else "in between"
        # u is printed to two digits, so a row within a few per cent of a boundary may differ
        if abs(row["r"] - 1) > Decimal("0.05") and abs(row["r"] - 3) > Decimal("0.15"):
            assert word == row["verdict"], row["label"]


def test_stored_summary_is_the_reading_of_the_committed_table():
    """If this fails after compare_w2_output.txt has changed: run
    `python helium/w2/gate_summary.py` and commit helium/w2/gate_summary.txt."""
    rows = gs.parse_table(TABLE.read_text())
    assert (ROOT / "helium" / "w2" / "gate_summary.txt").read_text() == gs.summary_text(rows)
    # every row the summary names as a gate row or a per-term row is in the table, with a value
    by_label = {r["label"]: r for r in rows}
    for label in [x for labels in gs.GATE_ROWS.values() for x in labels] + gs.PER_TERM:
        assert by_label[label]["verdict"] is not None, label
    # the counts add up
    c = gs.counts(rows)
    assert c["agree"] + c["in between"] + c["disagree"] == c["with a value"] <= c["rows"]
    assert c["agree, u(ours) <= u(ref)"] + c["agree, u(ours) > u(ref)"] == c["agree"]


def test_the_mechanical_items_of_the_done_when_list_hold():
    """R3's "Done when" (helium/TASKS.md): both totals compared with u, a per-term table, claims
    recorded, R3c present. The journal's statement is prose and is not tested. This test marks
    no gate: it says the list of the TASK is complete."""
    items = gs.done_when(ROOT)
    assert len(items) == 5
    for text, holds in items:
        assert holds, text


def test_done_when_reports_a_missing_item(tmp_path):
    """The check is not a constant: without R3c in the task file, or with a claim left at
    'proposed', the item concerned is reported as not holding."""
    (tmp_path / "helium" / "w2").mkdir(parents=True)
    (tmp_path / "helium" / "w2" / "compare_w2_output.txt").write_text(TABLE.read_text())
    claims = "\n".join(line for line in (ROOT / "CLAIMS.md").read_text().splitlines() if line.startswith("| P-"))
    (tmp_path / "CLAIMS.md").write_text(claims + "\n")
    tasks = (ROOT / "helium" / "TASKS.md").read_text()
    (tmp_path / "helium" / "TASKS.md").write_text(tasks.replace("### R3c — ", "### R9c — "))
    assert [holds for _, holds in gs.done_when(tmp_path)] == [True, True, True, True, False]
    (tmp_path / "helium" / "TASKS.md").write_text(tasks)
    (tmp_path / "CLAIMS.md").write_text(claims + "\n| P-999 | Task R3, a made-up row. | none | proposed | — | — | — |\n")
    assert [holds for _, holds in gs.done_when(tmp_path)] == [True, True, True, False, True]
    table = TABLE.read_text().splitlines()
    cut = [line for line in table if not line.startswith("E^(6) total")]
    (tmp_path / "helium" / "w2" / "compare_w2_output.txt").write_text("\n".join(cut) + "\n")
    (tmp_path / "CLAIMS.md").write_text(claims + "\n")
    assert [holds for _, holds in gs.done_when(tmp_path)] == [True, False, True, True, True]
