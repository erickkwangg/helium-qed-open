"""Tests for N2 run 6 (helium/derivation/n2/n2_ptp_exact.py): run 5's radial integrals for <p1 T p1>_0 (2^3S) are
exactly Q18_0 and -1/486. Exploratory (DEVIATIONS.md D-007); exact (SymPy).
"""

import pathlib
import sys

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_ptp_exact as pe  # noqa: E402

OUT = ROOT / "helium" / "derivation" / "n2" / "n2_ptp_exact_output.txt"


def test_exact_identity():
    """F1 = Q18_0 = 176/81 + ln(16 sqrt3/243) (H2's exact leading value) and F2 = -1/486, in exact arithmetic."""
    F1, F2 = pe.f1_f2()
    q18 = pe.cp.leading_values()["S"][pe.ng.S["Q18"]]
    assert sp.simplify(F1 - q18) == 0
    assert sp.simplify(F1 - (sp.Rational(176, 81) + sp.log(16 * sp.sqrt(3) / 243))) == 0
    assert F2 == sp.Rational(-1, 486)


def test_committed_output():
    text = OUT.read_text()
    assert "F1 - Q18_0 = 0" in text and "F2 + 1/486 = 0" in text
    assert "exactly (given run 5's reduction): True" in text
