#!/usr/bin/env python3
"""Task R3 (W2), run 2: check of the transcription of P06 eq. (8) into w2_formulas.eq_first_order,
using **published inputs only** (no number of this project): the operator values of P06 Table I
for the 2^3P centroid and for 2^1P_1 go into the formula, and the result is compared with E_Q of
P06 Table II for the same states. This tests the coefficients, not our wave functions.

    python helium/w2/check_eq_formula.py     # writes helium/w2/check_eq_formula_output.txt

Inputs (P06 = arXiv:physics/0610122v3, h6hel.tex):
- 2^3P column of Table I and E_Q(2^3P): helium/targets/reference_values.yaml (S3b's transcription).
- 2^1P column of Table I, E_Q(2^1P) and the 2^1P entries of Table III: S3b did not transcribe the
  singlet columns, so they are listed here, extracted from the LaTeX source by a script in run 2
  (a single reading, not blind-checked; used for this check only).
- E and E4 = <H^(4)> of each state from Table III (ionization energies in MHz, rows mu alpha^2 and
  m alpha^4) with the constants of that table's caption: E = nu/(2 R c mu/m) - Z^2/2,
  E4 = nu/(alpha^2 2 R c) - Z^4/8 (the He+ 1s Dirac terms).
The published operator values have six decimals, so the formula value carries a rounding error of
at most sum |coefficient| * 5e-7; the check passes if the difference is below that bound plus half
a unit of the last digit of E_Q.
"""

import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_w2 as cw  # noqa: E402
import w2_formulas as fm  # noqa: E402

TABLE1_ORDER = fm.EQ_OPERATORS        # the row order of P06 Table I
SINGLET_P = {'Q1': '16.014493', 'Q2': '0.009238', 'Q3': '3.934080', 'Q4': '3.866237', 'Q5': '0.012785',
             'Q6': '0.070787', 'Q6T': '0.0', 'Q7': '0.245024', 'Q8': '0.085798', 'Q9': '0.042405',
             'Q11': '4.043035', 'Q12': '0.491245', 'Q13': '0.285360', 'Q14': '0.159885', 'Q15': '1.063079',
             'Q16': '1.002157', 'Q17': '0.105081', 'Q18': '0.010472', 'Q19': '0.043524', 'Q20': '-0.004745',
             'Q21': '1.127058', 'Q22': '16.067214', 'Q23': '0.190797', 'Q24': '0.053432', 'Q25': '0.013743',
             'Q26': '-0.039975', 'Q27': '0.973055', 'Q28': '3.102248', 'Q29': '0.216869', 'Q30': '-0.126416'}
SINGLET_P_TABLE3 = {"mu alpha^2": "-814736669.94", "m alpha^4": "-14024.05"}     # MHz, column nu(2^1P)
SINGLET_P_EQ = "12.236966"                                                        # Table II, column 2^1P
# Table III caption: R_inf = 10 973 731.568 525 m^-1, alpha = 1/137.035 999 11, m_alpha/m_e = 7294.299 536 3
RYD_M, C, ALPHA_INV, MASS_RATIO = sp.Rational("10973731.568525"), 299792458, sp.Rational("137.03599911"), sp.Rational("7294.2995363")


def energies(nu_nr, nu_4, charge=2):
    two_ry_mhz = 2 * RYD_M * C / 10**6
    reduced = 1 / (1 + 1 / MASS_RATIO)
    E = sp.Rational(nu_nr) / (two_ry_mhz * reduced) - sp.Rational(charge**2, 2)
    E4 = sp.Rational(nu_4) * ALPHA_INV**2 / two_ry_mhz - sp.Rational(charge**4, 8)
    return E, E4


def evaluate(values, E, E4, sigma):
    Q = {k: sp.Symbol(k) for k in fm.EQ_OPERATORS}
    expr = fm.eq_first_order(Q, E, E4, sigma=sigma, charge=2)
    subs = {Q[k]: sp.Rational(values[k]) for k in Q}
    value = sp.N(expr.subs(subs), 20)
    bound = sum(abs(sp.N(sp.diff(expr, Q[k]), 20)) for k in Q) * sp.Rational(5, 10**7)
    return value, bound


def main():
    records = cw.load_targets()
    table1 = [r for r in records if r["key"] == "P06" and "Table 1 (TBL1)" in r["location"] and r["state"] == "2^3P"]
    assert len(table1) == len(TABLE1_ORDER), len(table1)
    triplet = {name: rec["value"] for name, rec in zip(TABLE1_ORDER, table1)}
    assert triplet["Q1"] == "15.819309" and triplet["Q30"] == "-0.187304" and triplet["Q6T"] == "0.077524"
    nu = {row: cw.find(records, "P06", f"Table 3 (TBL3), row '{row}'", state="2^3P")["value"]
          for row in ("$\\mu\\,\\alpha^2$", "$m\\,\\alpha^4$")}
    eq_t = cw.find(records, "P06", "row '$E_Q$'", state="2^3P")["value"]
    lines = ["Check of the transcription of P06 eq. (8) (E_Q) with published inputs only (run 2)",
             "state    E            E4            E_Q from Table I   E_Q printed   difference   rounding bound   verdict"]
    ok = True
    for name, values, nr, n4, printed, sigma in (
            ("2^3P ", triplet, nu["$\\mu\\,\\alpha^2$"], nu["$m\\,\\alpha^4$"], eq_t, 1),
            ("2^1P1", SINGLET_P, SINGLET_P_TABLE3["mu alpha^2"], SINGLET_P_TABLE3["m alpha^4"], SINGLET_P_EQ, -3)):
        E, E4 = energies(nr, n4)
        value, bound = evaluate(values, E, E4, sigma)
        diff = value - sp.Rational(printed)
        passed = bool(abs(diff) <= bound + sp.Rational(5, 10**7))
        ok = ok and passed
        lines.append(f"{name}  {float(E):.9f}  {float(E4):.9f}  {float(value):.6f}          {printed}     "
                     f"{float(diff):+.2e}    {float(bound):.2e}        {'consistent' if passed else 'NOT consistent'}")
    lines.append("The formula reproduces both printed values within the rounding of its inputs." if ok
                 else "MISMATCH: the transcription of eq. (8) or of an input is wrong.")
    text = "\n".join(lines) + "\n"
    (HERE / "check_eq_formula_output.txt").write_text(text)
    print(text, end="")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
