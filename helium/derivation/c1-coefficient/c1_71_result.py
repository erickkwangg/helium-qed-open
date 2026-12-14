"""H2 run 4: c1^(7,1) for 2^3S, complete, compared with YPP23 Table 2 (exploratory, D-003).

c1^(7,1) = (known part, c1_first_order.py, runs 1-3) + (2/(3 pi)) S_HR_1 (s_hr_first_order.py, run 4).
Inputs are read from the committed outputs c1_first_order_output.txt and s_hr_first_order_output.txt, so this
script does no physics of its own. The published value is read from the checked transcription of YPP23 Table 2
(helium/allorder-crosscheck/data/YPP23_table2_malpha7_coefficients.csv, S5/S6; arXiv:2211.17062v1, Table 2
`tab:ma7`, row c_1, column 2^3S E^(7,1)/Z^6: -0.48289(4)).

Uncertainty of our value (an ESTIMATE): the known part's u (linear sum over its first-order estimates, as printed by
c1_first_order.py) plus (2/(3 pi)) times S_HR_1's u, added linearly (conservative).
2^3P: s_hr_first_order.py's S_HR_1 lacks the orbit-orbit part of T3; it is added here from oo_t3_3p.py (quadrature,
an estimate; u added linearly). Table 2 prints 2^3P_0 and 2^3P_2, not the centroid, and at first order in 1/Z the
combination (P_0 + 2 P_2)/3 need not be the centroid (two-body spin terms), so the 2^3P centroid value is NOT
compared; that needs the J-dependent terms (NOTES.md section 6).
"""

import csv
import math
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
CSV = HERE.parents[1] / "allorder-crosscheck" / "data" / "YPP23_table2_malpha7_coefficients.csv"
COEF = 2 / (3 * math.pi)


def known_parts():
    txt = (HERE / "c1_first_order_output.txt").read_text()
    out = {}
    for label, key in (("2^3S:", "3S"), ("2^3P centroid:", "3P")):
        block = txt.split(label, 1)[1]
        m = re.search(r"known part = (-?[0-9.]+)\s+\(u = ([0-9.e+-]+)", block)
        out[key] = (float(m.group(1)), float(m.group(2)))
        assert "2/(3*pi) * S_HR_1" in block.split("\n\n")[0]
    return out


def s_hr_1():
    out = {}
    for line in (HERE / "s_hr_first_order_output.txt").read_text().splitlines():
        if line.startswith("  RESULT "):
            parts = line.split()
            out[parts[1]] = (float(parts[3]), float(parts[4]), "INCOMPLETE" in line)
    return out


def t3_oo():
    for line in (HERE / "oo_t3_3p_output.txt").read_text().splitlines():
        if line.startswith("  RESULT 3P T3_OO"):
            parts = line.split()
            return float(parts[3]), float(parts[4])
    raise KeyError("T3_OO")


def published():
    with open(CSV, newline="") as fh:
        for row in csv.DictReader(fh):
            if row["row"] == "c_1" and row["column"] == "2^3S E(7,1)/Z^6":
                return float(row["value"]), float(row["uncertainty"]), row["printed"]
    raise KeyError("c_1 2^3S E(7,1) row")


def main():
    print("H2 run 4: c1^(7,1) = known part + (2/(3 pi)) S_HR_1. Exploratory (D-003). Our values are ESTIMATES.")
    kn, sh = known_parts(), s_hr_1()
    for st, label in (("3S", "2^3S"), ("3P", "2^3P centroid")):
        k, uk = kn[st]
        s, us, incomplete = sh[st]
        if incomplete:
            t, ut = t3_oo()
            print(f"{label}: S_HR_1 without orbit-orbit {s:.9f} (u {us:.1e}) + T3_OO {t:.9f} (u {ut:.1e}, oo_t3_3p.py)")
            s, us = s + t, us + ut
        c1 = k + COEF * s
        u = uk + COEF * us
        print(f"{label}: known part {k:.9f} (u {uk:.1e}); S_HR_1 = {s:.9f} (u {us:.1e});"
              f" c1^(7,1) = {c1:.6f} (u = {u:.1e})" + ("" if st == "3S" else
                                                    "  (centroid; not compared: J-dependent terms needed)"))
        if st == "3S":
            v, uv, printed = published()
            d = c1 - v
            print(f"  YPP23 Table 2 (checked transcription): {printed}; difference ours - published = {d:+.2e},"
                  f" {abs(d) / math.hypot(u, uv):.2f} combined standard uncertainties (ours {u:.0e}, published {uv:.0e})")
            print(f"  S_HR_1 implied by the published value: {(v - k) / COEF:.5f} (ours {s:.6f})")


if __name__ == "__main__":
    main()
