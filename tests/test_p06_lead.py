"""Internal consistency of the lead P06 transcription (task S3b) in reference_values.yaml.

Pachucki, Phys. Rev. A 74, 062510 (2006), arXiv:physics/0610122v3. The checks use only
numbers printed in that paper: printed subtotals and totals must equal the sum of the
printed parts within last-digit rounding. A blind checker task must not read this file.
"""
import re
from decimal import Decimal as D
from pathlib import Path

LEAD = Path(__file__).resolve().parents[1] / "helium/targets/reference_values.yaml"


def records():
    out, cur = [], None
    for line in LEAD.read_text(encoding="utf-8").splitlines():
        m = re.match(r'  (- |  )(\w+): "(.*)"$', line)
        if m:
            if m.group(1) == "- ":
                cur = {}
                out.append(cur)
            cur[m.group(2)] = m.group(3).replace('\\"', '"').replace("\\\\", "\\")
    return out


P06 = [r for r in records() if r["key"] == "P06"]


def v(table, row, state):
    hits = [r for r in P06 if r["location"].startswith(f"Table {table} ") and f"row '{row}'" in r["location"]
            and r["state"] == state]
    assert len(hits) == 1, (table, row, state, len(hits))
    return D(hits[0]["value"])


def test_counts():
    by_table = {t: sum(r["location"].startswith(f"Table {t} ") for r in P06) for t in (1, 2, 3)}
    assert by_table == {1: 30, 2: 20, 3: 24}
    assert len(P06) == 83
    assert all(r["arxiv"] == "physics/0610122v3" for r in P06)


def test_table2_subtotal_and_total():
    parts = {"2^3S": ["$E_Q$", "$E'_A$", "$E_B$", "$E_C$", "$E_D$", "$-E_{\\rm Dirac}({\\rm He}^+)$"],
             "2^3P": ["$E_Q$", "$E'_A$", "$E_C$", "$-E_{\\rm Dirac}({\\rm He}^+)$"]}  # 2^3P: E_C cell is E_B+E_C+E_D
    for state, rows in parts.items():
        sub = v(2, "Subtotal", state)
        assert abs(sum(v(2, r, state) for r in rows) - sub) <= D("0.000002")
        total = sub + v(2, "$E_{R1}$", state) + v(2, "$E_{R2}$", state) + v(2, "$E_{LG}$", state)
        assert abs(total - v(2, "Total", state)) <= D("0.000002")


def test_table3_contributions_add_to_theory():
    rows = ["$\\mu\\,\\alpha^2$", "$\\mu^2/M\\,\\alpha^2$", "$\\mu^3/M^2\\,\\alpha^2$", "$E_{\\rm fs}$",
            "$m\\,\\alpha^4$", "$m^2/M\\,\\alpha^4$", "$m\\,\\alpha^5$", "$m^2/M\\,\\alpha^5$",
            "$m\\,\\alpha^6$", "$m\\,\\alpha^7$"]
    for state in ("2^3S", "2^3P"):
        assert abs(sum(v(3, r, state) for r in rows) - v(3, "$E_{\\rm the}$", state)) <= D("0.03")


def test_text_values_present():
    # The erratum paragraph's numbers do not add up under the naive reading
    # 11.903751 + (-15.838656) + Z^6/16 = 0.065095 (printed: 0.049702). The digits match the PDF,
    # so this is a question of what the paragraph includes, not of transcription (see S3b notes).
    text = [r for r in P06 if r["location"].startswith("Text")]
    assert len(text) == 9
    assert {r["state"] for r in text} == {"2^3S", "2^3P"}
