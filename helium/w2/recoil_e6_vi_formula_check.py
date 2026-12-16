#!/usr/bin/env python3
"""Task R3 (W2), run 15: a check of my transcription of PYP16's formula for E_vi, the sixth of
the seven parts of the alpha^6 m^2/M correction. NOT a comparison of a number of ours.

    python helium/w2/recoil_e6_vi_formula_check.py     # writes recoil_e6_vi_formula_check_output.txt

E_vi (w2_formulas.e6_recoil_evi; PYP16 = arXiv:1610.04060v1, herecoil.tex, eq. label `Evi`) is a
sum over 35 unperturbed expectation values. Here every input is the paper's OWN printed value:
<Q_i> of 2^3S and 2^3P from its two tables of operators (labels `oprsQ`, `oprsQ2`), E from its
eq. labels `100`, `101`, and E^(4), delta_M E, delta_M E^(4) from the last rows of the second
table. The <Q_i> below were taken from the LaTeX source by a script (the cells of each table row,
with the thin spaces removed), not typed; the same extraction returns the 54 values of
delta_M <Q_i> that run 14 typed by hand, without a difference. They are still one reading by the
lead, not checked blind, and they have no target record. The printed E_vi are the target records
of PYP16's Table 3 (label `Es`).

What it tests: the 35 coefficients and the three leading terms; that delta_M E is <P^2/2> with
the sign of the paper's eq. label `91`; and that Table 3 lists E_vi of the atom itself, with
nothing subtracted for He+(1s). What it does not test: any number of this project. E_vi itself
is not computed: two of its operators (Q_40, Q_41) and delta_M E^(4) do not exist here yet.
"""

import pathlib
import sys
from decimal import Decimal, getcontext

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_w2 as cw  # noqa: E402
import recoil_e6_v_formula_check as fv  # noqa: E402
import w2_formulas as fm  # noqa: E402

getcontext().prec = 40

# PYP16, both tables of operators: <Q_i> for 2^3S and 2^3P (extracted from the LaTeX source)
Q_PRINTED = {
    1: ("16.592071", "15.819309"), 3: ("4.648724", "4.349766"), 7: ("0.268198", "0.266641"), 8: ("0.088906", "0.094057"),
    11: ("4.170446", "4.014865"), 12: ("0.560730", "0.550342"), 13: ("0.322696", "0.317639"), 14: ("0.186586", "0.198346"),
    15: ("1.242704", "1.196631"), 16: ("1.164599", "1.109463"), 17: ("0.112360", "0.121112"), 21: ("0.751913", "1.410228"),
    22: ("16.720479", "15.925672"), 24: ("0.002750", "-0.097364"), 27: ("0.488198", "1.198492"), 28: ("1.597727", "3.883405"),
    31: ("0.040294", "-0.457224"), 32: ("-0.005797", "-0.032383"), 34: ("4.974707", "4.730359"), 35: ("1.232372", "1.127146"),
    36: ("17.504835", "16.972775"), 37: ("2.489592", "2.291176"), 38: ("1.454007", "1.350214"), 39: ("0.438804", "0.413144"),
    40: ("10.324509", "24.527699"), 41: ("0.151748", "0.067201"), 42: ("33.461709", "31.489835"), 43: ("2.486269", "2.217310"),
    44: ("1.100915", "2.527505"), 45: ("0.540877", "0.467623"), 46: ("0.006782", "-0.201826"), 47: ("-0.008117", "-0.028621"),
    48: ("-0.036861", "-0.057404"), 49: ("-0.089086", "-0.126780"), 50: ("0.005856", "-0.092036"),
}
DELTA_M_E = {"2^3S": "2.182671509", "2^3P": "2.068591766"}
DELTA_M_E4 = {"2^3S": "0.089185018", "2^3P": "0.230100830"}
HALF_DIGIT = Decimal("0.0000005")          # half a unit of the last printed digit of each <Q_i>
HALF_DIGIT_E = Decimal("0.0000000005")     # the same for E^(4), delta_M E and delta_M E^(4)


def _dec(x):
    x = sp.Rational(x)
    return Decimal(x.p) / Decimal(x.q)


def reassemble(state, changed=None):
    """(E_vi from the printed inputs, the most that rounding of the printed inputs can move it).
    changed: {index: value} replaces printed <Q_i> (for the tests)."""
    column = ("2^3S", "2^3P").index(state)
    values = {i: sp.Rational(v[column]) for i, v in Q_PRINTED.items()}
    values.update({i: sp.Rational(v) for i, v in (changed or {}).items()})
    q = {i: sp.Symbol(f"Q{i}") for i in fm.EVI_OPERATORS}
    e4, de, de4 = sp.symbols("E4 dE dE4")
    energy = sp.Rational(fv.ENERGY[state])
    expr = fm.e6_recoil_evi(q, energy, e4, de, de4, charge=2)
    point = {e4: sp.Rational(fv.E4[state]), de: sp.Rational(DELTA_M_E[state]), de4: sp.Rational(DELTA_M_E4[state])}
    point.update({q[i]: values[i] for i in q})
    total = _dec(expr.subs(point))
    rounding = sum(abs(_dec(sp.diff(expr, q[i]).subs(point))) for i in q) * HALF_DIGIT
    rounding += sum(abs(_dec(sp.diff(expr, s).subs(point))) for s in (e4, de, de4)) * HALF_DIGIT_E
    return total, rounding


def main():
    if set(Q_PRINTED) != set(fm.EVI_OPERATORS):
        raise ValueError("the formula's operators and the printed ones do not match")
    records = cw.load_targets()
    lines = ["R3 (W2), run 15: PYP16's E_vi re-assembled from the paper's own printed inputs.",
             "A check of my transcription of the formula; NOT a comparison of a number of ours.",
             "",
             f"{'state':6s} {'re-assembled':>16s} {'printed (Table 3)':>18s} {'difference':>12s} {'rounding of inputs <=':>22s}"]
    for state in ("2^3S", "2^3P"):
        printed = Decimal(cw.find(records, "PYP16", "row '$E_\\textrm{vi}$'", state=state)["value"])
        total, rounding = reassemble(state)
        lines.append(f"{state:6s} {total:>16.7f} {printed:>18} {total - printed:>+12.1e} {rounding:>22.1e}")
    text = "\n".join(lines) + "\n"
    (HERE / "recoil_e6_vi_formula_check_output.txt").write_text(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
