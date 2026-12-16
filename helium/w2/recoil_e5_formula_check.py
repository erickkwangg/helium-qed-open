#!/usr/bin/env python3
"""Task R3 (W2), run 12: formula check of the m alpha^5 recoil row. NOT the gate comparison.

    python helium/w2/recoil_e5_formula_check.py     # writes recoil_e5_formula_check_output.txt

recoil_e5.py gives the row as c0 + c1 * y, where y = delta_M ln k0 + 1 is the part of the Bethe
logarithm's mass dependence that mass polarization causes; this project has not computed y. Here
y is the PUBLISHED coefficient a_1 of K19 (V. I. Korobov, arXiv:1905.08248v2, Bethe_log.tex,
SHA-256 dd178915...72fdb6fb6): Table 2 (label `tab:mass`), row 2^3S, column a_1, printed
0.4785558[-02], with the expansion of eq. label `eq:mass`,
    beta_M = beta_inf + ln(mu/m_e) + a_1 (m_e/M) + a_2 (m_e/M)^2 + ...
so d beta/d(m/M) = -1 + a_1 at first order: the -1 is the scaling part that recoil_e5.py takes
exactly, and a_1 is y. The transcription of a_1 is the lead's alone (not checked blind).

So this tests the formula, our reading of PPY17, c0 and c1. It does not test a Bethe logarithm of
ours, and its outcome is not a row of the comparison table. Like the formula check of the
infinite-mass m alpha^5 row (assemble_e5.py, NOTES.md section 4).
"""

import json
import pathlib
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_w2 as cw  # noqa: E402

K19_A1_23S = Decimal("0.4785558e-02")        # K19 Table 2 (tab:mass), row 2^3S, column a_1
K19_A1_U = Decimal("0.5e-9")                 # half a unit of its last printed digit


def main():
    data = json.loads((HERE / "recoil_e5_23S.json").read_text())
    lines = ["R3 (W2), run 12: FORMULA CHECK of the m alpha^5 recoil row of helium 2^3S. NOT the gate comparison:",
             "y is K19's published a_1 (arXiv:1905.08248v2, Table 2, row 2^3S), not a number of this project.", ""]
    if "e5_recoil" not in data:
        lines.append("no c0 and c1: the rule of recoil_e5.py gives no values")
    else:
        e = data["e5_recoil"]
        c0, c1, u_c0 = Decimal(e["c0_MHz"]), Decimal(e["c1_MHz"]), Decimal(e["u_c0_MHz"])
        value = c0 + c1 * K19_A1_23S
        u = u_c0 + abs(c1) * K19_A1_U
        rec = cw.find(cw.load_targets(), "PYP21", "row '$\\alpha^5$' in the 2^3S block, column '(m/M)^1'")
        ref = Decimal(rec["value"])
        u_ref, how = cw.reference_uncertainty(rec)
        lines += [f"c0 = {c0:.9f} MHz (u {u_c0:.1e});  c1 = {c1:.9f} MHz per unit of y",
                  f"y = a_1 = {K19_A1_23S}  ->  c1 * y = {c1 * K19_A1_23S:.9f} MHz",
                  f"c0 + c1 * y = {value:.6f} MHz (u {u:.1e}, from c0 and the last digit of a_1)",
                  f"printed: {rec['printed']} MHz (PYP21 {rec['location']}; u(ref) {u_ref:.1e}, {how})",
                  f"difference {value - ref:+.2e} MHz;  U = {u + u_ref:.1e};  by the section 2 rule this would read "
                  f"'{cw.verdict(value, u, ref, u_ref)}' (a formula check, not a verdict on a row of ours)",
                  f"without the mass-polarization part of the Bethe logarithm (y = 0): {c0:.6f} MHz"]
    text = "\n".join(lines) + "\n"
    (HERE / "recoil_e5_formula_check_output.txt").write_text(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
