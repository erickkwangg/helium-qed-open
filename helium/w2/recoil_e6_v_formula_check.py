#!/usr/bin/env python3
"""Task R3 (W2), run 14: a check of my transcription of PYP16's formula for E_v, the fifth of
the seven parts of the alpha^6 m^2/M correction. NOT a comparison of a number of ours.

    python helium/w2/recoil_e6_v_formula_check.py     # writes recoil_e6_v_formula_check_output.txt

E_v = sum_i c_i delta_M <Q_i> (w2_formulas.e6_recoil_ev_coefficients; PYP16 = arXiv:1610.04060v1,
herecoil.tex, eq. label `Ev`). Here the delta_M <Q_i> are the paper's OWN printed values (its
first table of operators, label `oprsQ`, lines 1916 to 1947, columns 'delta_M <Q_i>' of 2^3S and
2^3P), E its printed nonrelativistic energies (eq. labels `100`, `101`) and E4 its printed
E^(4) (second table of operators, label `oprsQ2`, line 1993). All of these are my transcription,
typed in this run and not checked blind; they have no target record. The printed E_v are the
target records of PYP16's Table 3 (label `Es`).

What it tests: the 27 coefficients; that E^(4) in the formula is the printed Breit expectation
value; and that Table 3 lists E_v of the atom itself, with nothing subtracted for He+(1s) (the
paper's hydrogen appendix shows that E_i to E_vi together vanish for a hydrogen-like 1s state,
eq. label `D31`). What it does not test: any number of this project. Our own delta_M <Q_i> exist
for Q_1 and Q_9 only (recoil_e5.py); E_v itself is not computed.
"""

import pathlib
import sys
from decimal import Decimal, getcontext

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_w2 as cw  # noqa: E402
import w2_formulas as fm  # noqa: E402

getcontext().prec = 40

# PYP16, first table of operators: delta_M <Q_i> for 2^3S and 2^3P (my transcription, not blind)
DELTA_M_Q = {
    1: ("-49.748907", "-48.358598"), 3: ("-18.821266", "-14.576147"), 4: ("-10.638077", "-17.366064"),
    6: ("-0.163026", "-0.100949"), 7: ("-0.272645", "-0.082865"), 8: ("-0.182363", "-0.052275"),
    9: ("-0.121355", "-0.036603"), 11: ("-8.338455", "-8.127584"), 12: ("-1.147101", "-0.709019"),
    13: ("-0.657458", "-0.381158"), 14: ("-0.576097", "-0.295115"), 15: ("-3.791743", "-2.687288"),
    16: ("-3.545640", "-2.554378"), 17: ("-0.346820", "-0.166459"), 18: ("-0.055997", "-0.030290"),
    19: ("-0.211280", "-0.104553"), 20: ("-0.256024", "-0.166239"), 21: ("-3.075881", "-3.635740"),
    22: ("-66.901955", "-64.131339"), 23: ("-1.008306", "-0.572398"), 24: ("-0.068255", "-0.056872"),
    25: ("-0.336586", "0.119687"), 26: ("0.035209", "-0.134238"), 27: ("-1.988286", "-3.171122"),
    28: ("-8.106766", "-13.814978"), 29: ("-0.358089", "-1.076373"), 30: ("0.177968", "0.490555")}
ENERGY = {"2^3S": "-2.175229378236791306", "2^3P": "-2.133164190779283199"}
E4 = {"2^3S": "-2.164477972", "2^3P": "-1.967358377"}
HALF_DIGIT = Decimal("0.0000005")          # half a unit of the last printed digit of each delta_M <Q_i>


def reassemble(state):
    """(E_v from the printed inputs, the most that rounding of the 27 printed inputs can move it)."""
    column = ("2^3S", "2^3P").index(state)
    coefficients = fm.e6_recoil_ev_coefficients(sp.Rational(ENERGY[state]), sp.Rational(E4[state]), charge=2)
    if set(coefficients) != set(DELTA_M_Q):
        raise ValueError("the coefficients and the printed operators do not match")
    exact = {i: Decimal(c.p) / Decimal(c.q) for i, c in coefficients.items()}
    total = sum(exact[i] * Decimal(DELTA_M_Q[i][column]) for i in exact)
    rounding = sum(abs(exact[i]) for i in exact) * HALF_DIGIT
    return total, rounding


def main():
    records = cw.load_targets()
    lines = ["R3 (W2), run 14: PYP16's E_v re-assembled from the paper's own printed inputs.",
             "A check of my transcription of the formula; NOT a comparison of a number of ours.",
             "",
             f"{'state':6s} {'re-assembled':>16s} {'printed (Table 3)':>18s} {'difference':>12s} {'rounding of inputs <=':>22s}"]
    for state in ("2^3S", "2^3P"):
        printed = Decimal(cw.find(records, "PYP16", "row '$E_\\textrm{v}$'", state=state)["value"])
        total, rounding = reassemble(state)
        lines.append(f"{state:6s} {total:>16.7f} {printed:>18} {total - printed:>+12.1e} {rounding:>22.1e}")
    text = "\n".join(lines) + "\n"
    (HERE / "recoil_e6_v_formula_check_output.txt").write_text(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
