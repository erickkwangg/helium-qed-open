"""R3c (blind checker): compare my transcription of P06 Table II with the lead's (task S3b), exactly.

Mine: helium/checks/r3c/p06_table2_r3c.yaml (R3c run 2, committed in 9f05c94 before the lead's file
was opened). The lead's: the records of helium/targets/reference_values.yaml whose key is P06 and whose
location names TBL2 (S3b transcribed the 2^3S and 2^3P columns only). Values and uncertainties are
compared as exact decimals; a printed "(10)" on "-17.189809" is 0.000010.

Run from the repository root:  python helium/checks/r3c/compare_p06_table2.py
Exit status 1 if any lead record has no match in mine or any pair differs.
"""
import os
import re
import sys
from decimal import Decimal

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
MINE = os.path.join(ROOT, "helium", "checks", "r3c", "p06_table2_r3c.yaml")
LEAD = os.path.join(ROOT, "helium", "targets", "reference_values.yaml")

# the lead's row labels (LaTeX, as in the source) -> my row names
LABELS = {
    "$E_Q$": "E_Q", "$E'_A$": "E'_A", "$E_B$": "E_B", "$E_C$": "E_C", "$E_D$": "E_D",
    "$-E_{\\rm Dirac}({\\rm He}^+)$": "-E_Dirac(He+)", "Subtotal": "Subtotal",
    "$E_{R1}$": "E_R1", "$E_{R2}$": "E_R2", "$E_{LG}$": "E_LG", "Total": "Total",
}


def read_mine(path=MINE):
    rows, cur = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"^  (\S+):\s*$", line)
        if m:
            cur = m.group(1)
            rows[cur] = {}
            continue
        m = re.match(r'^    (\S+): \{value: "([^"]+)", u_printed: (null|"\((\d+)\)")\}', line)
        if m and cur:
            value = Decimal(m.group(2))
            u = None
            if m.group(4):
                digits = -value.as_tuple().exponent
                u = Decimal(int(m.group(4))).scaleb(-digits)
            rows[cur][m.group(1)] = (value, u)
    return rows


def read_lead(path=LEAD):
    """P06 TBL2 records of the lead's file as dicts of their scalar fields."""
    recs, cur = [], None
    for line in open(path, encoding="utf-8"):
        m = re.match(r'^  - key: "([^"]*)"', line)
        if m:
            cur = {"key": m.group(1)}
            recs.append(cur)
            continue
        m = re.match(r'^    (\w+): "(.*)"\s*$', line)
        if m and cur is not None:
            cur[m.group(1)] = m.group(2).replace('\\\\', '\\')
    return [r for r in recs if r["key"] == "P06" and "(TBL2)" in r.get("location", "")]


def compare(mine, lead, notes=None):
    notes = [] if notes is None else notes
    problems, matched = [], 0
    for r in lead:
        m = re.search(r"row '(.*)', column '(.*)'$", r["location"])
        if not m:
            problems.append(f"cannot read location {r['location']!r}")
            continue
        label, col = m.group(1), m.group(2)
        row = LABELS.get(label)
        if col == "2^3P" and row == "E_C":
            # the paper prints the merged E_B + E_C + E_D of 2^3P once, on the E_C line, with a
            # brace over the three rows; the lead files it under E_C, I under E_BCD
            row = "E_BCD"
            notes.append("2^3P: the lead's E_C record is the merged E_B + E_C + E_D (my E_BCD)")
        if row is None or row not in mine or col not in mine[row]:
            problems.append(f"no match in mine for {r['location']!r}")
            continue
        value, u = mine[row][col]
        lv = Decimal(r["value"])
        lu = Decimal(r["uncertainty"]) if r.get("uncertainty") else None
        if lv != value or (lu is None) != (u is None) or (lu is not None and lu != u):
            problems.append(f"{row} {col}: mine {value} ({u}), lead {lv} ({lu})")
        else:
            matched += 1
    return matched, problems


def main():
    mine = read_mine()
    lead = read_lead()
    notes = []
    matched, problems = compare(mine, lead, notes)
    n_mine = sum(len(v) for v in mine.values())
    print(f"lead P06 Table II records: {len(lead)}; matched exactly: {matched}; "
          f"my cells: {n_mine} (the lead has the 2^3S and 2^3P columns only)")
    for n in notes:
        print("note:", n)
    for p in problems:
        print("DIFFERENCE:", p)
    return 1 if problems or not lead else 0


if __name__ == "__main__":
    sys.exit(main())
