"""Tests for task W5, run 4: the trial of a p-wave piece for S_HR of 2^3P (helium/w5/pwave_trial.py;
exploratory, not a rule). Marked slow: about 20 s or more."""
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

pytestmark = pytest.mark.slow


def test_commutator_of_the_radial_derivative():
    """[-(1/2) lap, d_r] F = (1/r^2) d_r F + (d_r^2 F - lap F)/r on test functions of s, p and d
    character (the formula of pwave_trial.py's g_p), exactly at a rational point."""
    import sympy as sp
    x, y, z = sp.symbols("x y z", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)

    def lap(F):
        return sum(sp.diff(F, v, 2) for v in (x, y, z))

    def dr(F):
        return sum(v / r * sp.diff(F, v) for v in (x, y, z))

    pt = {x: sp.Rational(3, 10), y: sp.Rational(-7, 10), z: sp.Rational(11, 10)}
    for F in (x * sp.exp(-r), (1 + 3 * r) * sp.exp(-2 * r), x * z * sp.exp(-r / 2), (y + r * z) * sp.exp(-r)):
        lhs = -sp.Rational(1, 2) * (lap(dr(F)) - dr(lap(F)))
        rhs = dr(F) / r**2 + (dr(dr(F)) - lap(F)) / r
        assert sp.simplify((lhs - rhs).subs(pt)) == 0


def test_trial_gp_matches_hermiticity():
    """The trial's g_p vector equals the same matrix elements formed by Hermiticity plus the state's
    residual (Omega = 2, order 6), to the quadrature's accuracy (in run 4 the relative difference was
    5.8e-2, 6.0e-4 and 2.3e-6 at orders 4, 6 and 8)."""
    import pwave_trial as pt
    assert pt.check_gp(2, 6) < 2e-3
