"""Task R3 (W2), run 15: PYP16's formula for E_vi, one of the seven parts of the alpha^6 m^2/M
correction, as code, and a check of the transcription on the paper's own printed inputs.

No number of this project enters these tests: E_vi itself is not computed yet.
"""

import pathlib
import sys
from decimal import Decimal

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_vi_formula_check as fc  # noqa: E402
import w2_formulas as fm  # noqa: E402


def _symbols():
    q = {i: sp.Symbol(f"Q{i}") for i in fm.EVI_OPERATORS}
    return q, sp.symbols("E E4 dE dE4", real=True)


def test_the_formula_has_the_35_operators_of_the_paper():
    q, (E, E4, dE, dE4) = _symbols()
    expr = fm.e6_recoil_evi(q, E, E4, dE, dE4)
    assert len(fm.EVI_OPERATORS) == 35 and set(fm.EVI_OPERATORS) == set(fc.Q_PRINTED)
    assert all(sp.diff(expr, q[i]) != 0 for i in q)
    assert sp.expand(expr.subs({s: 0 for s in q.values()}) - (-sp.Rational(3, 2) * E**3 - 3 * E * E4 - 2 * E**2 * dE)) == 0
    # spot checks of the transcription against the LaTeX of eq. (Evi)
    assert sp.simplify(sp.diff(expr, q[3]) + fm.Z * (8 * fm.Z - 3) / 8) == 0
    assert sp.diff(expr, q[40]) == sp.Rational(3, 16) and sp.diff(expr, q[41]) == -sp.Rational(1, 4)
    assert sp.simplify(sp.diff(expr, q[32]) - sp.Rational(19, 24) * fm.Z**2) == 0
    assert sp.simplify(sp.diff(expr, q[47]) - fm.Z**3 / 2) == 0 and sp.simplify(sp.diff(expr, q[49]) + fm.Z**2 / 4) == 0


def test_the_terms_with_the_recoil_changes_of_e_and_e4_follow_e_q():
    """The terms of E_vi with delta_M E and delta_M E^(4) are the derivatives of P06's E_Q for a
    triplet with respect to E and E^(4), operator by operator; the one exception is the term
    without an operator, -2 E^2 delta_M E, where the derivative of -E^3/2 gives -3/2. Exact."""
    q, (E, E4, dE, dE4) = _symbols()
    expr = fm.e6_recoil_evi(q, E, E4, dE, dE4)
    Q = {k: sp.Symbol(k) for k in fm.EQ_OPERATORS}
    eq = fm.eq_first_order(Q, E, E4, sigma=1, charge=fm.Z)
    rename = {Q[f"Q{i}"]: q[i] for i in fm.EVI_OPERATORS if f"Q{i}" in Q}
    assert sp.expand(sp.diff(expr, dE4) - sp.diff(eq, E4).subs(rename)) == 0
    assert sp.expand(sp.diff(expr, dE) - sp.diff(eq, E).subs(rename) + E**2 / 2) == 0


def test_the_printed_inputs_return_the_printed_e_vi():
    """The paper's own <Q_i>, E, E^(4), delta_M E and delta_M E^(4) give its printed E_vi for both
    states, inside the rounding of the printed inputs. A wrong input or coefficient is caught."""
    for state, printed in (("2^3S", "56.94569"), ("2^3P", "52.33933")):
        total, rounding = fc.reassemble(state)
        assert rounding < Decimal("7e-5")
        assert abs(total - Decimal(printed)) < Decimal("2e-5") < rounding
    total, _ = fc.reassemble("2^3S", changed={40: "10.325509"})     # one unit in the third decimal of Q_40
    assert abs(total - Decimal("56.94569")) > Decimal("1.5e-4")
    total, _ = fc.reassemble("2^3S", changed={47: "0.008117"})      # the sign of Q_47
    assert abs(total - Decimal("56.94569")) > Decimal("5e-2")


def test_stored_output_regenerates(capsys):
    path = W2 / "recoil_e6_vi_formula_check_output.txt"
    committed = path.read_text()
    try:
        fc.main()
        assert path.read_text() == committed
    finally:
        path.write_text(committed)
    capsys.readouterr()
    assert "NOT a comparison of a number of ours" in committed
