"""Checks for task A2's arithmetic on published numbers (helium/approaches/a2_piece_sizes.py).

These test the arithmetic and the bookkeeping only. Inputs are published values (PYP21 Tables
1 to 4 via reference_values.yaml, claim T-002) and formula coefficients read from the PYP21
LaTeX source in task A2. No QED is computed, and nothing is compared with PYP21 Table 5.
"""

from fractions import Fraction
import importlib.util
import pathlib

import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "helium" / "approaches" / "a2_piece_sizes.py"
OUTPUT = ROOT / "helium" / "approaches" / "a2_piece_sizes_output.txt"


def load():
    spec = importlib.util.spec_from_file_location("a2_piece_sizes", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_output_is_current():
    text, _ = load().report()
    assert OUTPUT.read_text(encoding="utf-8").strip() == text.strip()


def test_log_constant():
    module = load()
    L, _ = module.constants()
    assert abs(L - (2 * mp.log(mp.mpf("137.035999206")) - mp.log(2))) < mp.mpf("1e-25")


def test_exchange_formula_reading():
    """Regression test of the single reading of the E_exch formula (PYP21 v2, lines 245-258)."""
    module = load()
    coef = {name: (z, a, b, c) for name, z, a, b, c in module.COEF_EXCH}
    assert len(coef) == 13
    logs = {name: c for name, (_, _, _, c) in coef.items() if c != 0}
    assert logs == {"Q_3": Fraction(-22, 45), "Q_6T": Fraction(-19, 90), "Q_10": Fraction(-4, 15),
                    "Q_18": Fraction(2, 15), "Q_62": Fraction(-1, 15)}
    assert coef["Q_3"][1:3] == (Fraction(-772, 675), Fraction(22, 45))
    assert coef["Q_52"] == (1, Fraction(44, 45), 0, 0)


def test_second_order_self_energy_piece():
    module = load()
    L, _ = module.constants()
    pieces = module.pieces()
    expected = (mp.mpf(5) / 9 + 2 * L / 3) * mp.mpf("203.050945") / mp.pi
    assert abs(pieces["SE2 (1/pi)(5/9+2L/3)<H_R' G' H_R>"]["2^3S"] - expected) < mp.mpf("1e-20")


def test_log_squared_piece_is_hydrogenic_form():
    module = load()
    L, _ = module.constants()
    pieces = module.pieces()
    expected = -L**2 * 8 * mp.mpf("16.592071") / (2 * mp.pi)
    assert abs(pieces["SE1 ln^2 term -(1/2)L^2 Z^3 Q1/pi"]["2^3S"] - expected) < mp.mpf("1e-20")


def test_pyp20_delta_term_maps_onto_pyp21_coefficients():
    """PYP20's (88/45) Z delta^3(r_1)/r term (eq:H7exch) gives exactly PYP21's Z Q_3 and Z Q_52 coefficients."""
    module = load()
    const, ln2, L, q52 = module.exch_delta_term_consistency()
    coef = {name: (a, b, c) for name, _, a, b, c in module.COEF_EXCH}
    assert (const, ln2, L) == coef["Q_3"]
    assert q52 == coef["Q_52"][0]


def test_ee_vp_coefficient_reproduces_printed_value():
    """PYP21r lines 2233-2275: 4/35 + (4/15)(8/3) must give the printed 52/63; halving gives 26/63."""
    full, half = load().ee_vp_coefficient()
    assert full == Fraction(52, 63)
    assert half == Fraction(26, 63)
