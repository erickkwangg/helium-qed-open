"""R3c (blind checker): the blind re-transcription of P06 Table II agrees with the lead's (S3b), and the
comparison script catches a changed digit or a changed uncertainty."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import compare_p06_table2 as cmp  # noqa: E402


def test_transcriptions_agree():
    mine, lead = cmp.read_mine(), cmp.read_lead()
    assert len(lead) == 20
    matched, problems = cmp.compare(mine, lead)
    assert problems == [] and matched == 20


def test_rows_sum_to_printed_subtotals_and_totals():
    """Inside my transcription: each subtotal and total is the sum of its rows within the rounding
    of the printed entries (at most 1 in the last digit here)."""
    from decimal import Decimal
    mine = cmp.read_mine()
    for col in ["2^1S", "2^1P", "2^3S", "2^3P"]:
        parts = ["E_Q", "E'_A", "E_B", "E_C", "E_D", "E_BCD", "-E_Dirac(He+)"]
        sub = sum(mine[r][col][0] for r in parts if col in mine[r])
        tot = sub + sum(mine[r][col][0] for r in ["E_R1", "E_R2", "E_LG"])
        assert abs(sub - mine["Subtotal"][col][0]) <= Decimal("0.000001")
        assert abs(tot - mine["Total"][col][0]) <= Decimal("0.000001")


def test_changed_digit_is_caught(tmp_path):
    text = open(cmp.MINE, encoding="utf-8").read()
    bad = tmp_path / "bad.yaml"
    bad.write_text(text.replace('"-17.189809"', '"-17.189808"'), encoding="utf-8")
    matched, problems = cmp.compare(cmp.read_mine(str(bad)), cmp.read_lead())
    assert matched == 19 and len(problems) == 1 and "E'_A 2^3S" in problems[0]
    bad.write_text(text.replace('{value: "13.052109", u_printed: null}',
                                '{value: "13.052109", u_printed: "(2)"}'), encoding="utf-8")
    matched, problems = cmp.compare(cmp.read_mine(str(bad)), cmp.read_lead())
    assert matched == 19 and len(problems) == 1 and "E_Q 2^3S" in problems[0]
