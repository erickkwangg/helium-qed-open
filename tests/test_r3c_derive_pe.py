"""R3c (blind checker): the SymPy identities for P-even states (helium/checks/r3c/derive_pe.py) hold,
and the check rejects a wrong identity (a control that can fail)."""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_pe as dp  # noqa: E402


def test_identities_hold():
    for name, lhs, rhs in dp.identities():
        dp.check(name, lhs, rhs)


def test_wrong_identities_are_rejected():
    r1, r2, r = dp.D
    F = dp.d(0, 0, 0)
    g1, g2 = dp.grad(F, 1), dp.grad(F, 2)
    Bp = (dp.Rv / r ** 3).cross(g1 + g2)
    with pytest.raises(AssertionError):     # the sign of f_2 reversed
        dp.check("wrong", Bp[0], dp.CROSS[0] * (dp.d(1, 0, 0) / r1 - dp.d(0, 1, 0) / r2) / r ** 3)
    G = dp.CROSS[1] * F
    lap1_f = dp.lap(F, 1)
    with pytest.raises(AssertionError):     # the extra 2 f_r / r term left out
        dp.check("wrong", dp.lap(G, 1), dp.CROSS[1] * (lap1_f + 2 * dp.d(1, 0, 0) / r1))
