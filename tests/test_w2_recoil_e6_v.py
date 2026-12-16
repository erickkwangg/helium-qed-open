"""Task R3 (W2), run 14: PYP16's formula for E_v, one of the seven parts of the alpha^6 m^2/M
correction, as code, and a check of the transcription on the paper's own printed inputs.

No number of this project enters these tests: E_v itself is not computed yet.
"""

import pathlib
import sys
from decimal import Decimal

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_v_formula_check as fc  # noqa: E402
import w2_formulas as fm  # noqa: E402


def test_the_formula_has_the_27_operators_of_the_paper():
    E, E4 = sp.symbols("E E4", real=True)
    c = fm.e6_recoil_ev_coefficients(E, E4)
    assert sorted(c) == [1, 3, 4, 6, 7, 8, 9] + list(range(11, 31)) and len(c) == 27
    assert set(c) == set(fc.DELTA_M_Q)
    # spot checks of the transcription against the LaTeX of eq. (Ev)
    assert c[1] == -E * fm.Z / 8 and c[3] == fm.Z * (1 - 2 * fm.Z) / 8 and c[7] == (E**2 + 2 * E4) / 4
    assert c[15] == fm.Z**3 and c[25] == -sp.Rational(1, 96) and c[27] == -E / 8 and c[30] == sp.Rational(1, 8)
    # seven coefficients hold the energy, and one of them the Breit energy
    assert sorted(i for i in c if c[i].has(E)) == [1, 7, 8, 11, 12, 13, 27]
    assert [i for i in c if c[i].has(E4)] == [7]


def test_the_printed_inputs_return_the_printed_e_v():
    """The paper's own delta_M <Q_i>, E and E^(4) give its printed E_v for both states, inside the
    rounding of the 27 printed inputs. A wrong coefficient is caught."""
    for state, printed in (("2^3S", "-58.04806"), ("2^3P", "-52.97721")):
        total, rounding = fc.reassemble(state)
        assert rounding < Decimal("3e-5")
        assert abs(total - Decimal(printed)) < Decimal("1e-6") < rounding
    original = fc.DELTA_M_Q[23]
    try:
        fc.DELTA_M_Q[23] = ("-1.008316", original[1])            # one unit in the fifth decimal of one input
        total, _ = fc.reassemble("2^3S")
        assert abs(total - Decimal("-58.04806")) > Decimal("1e-5")
    finally:
        fc.DELTA_M_Q[23] = original


def test_stored_output_regenerates(capsys):
    path = W2 / "recoil_e6_v_formula_check_output.txt"
    committed = path.read_text()
    try:
        fc.main()
        assert path.read_text() == committed
    finally:
        path.write_text(committed)
    capsys.readouterr()
    assert "NOT a comparison of a number of ours" in committed
