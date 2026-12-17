"""R3c (blind checker), run 10: tests of helium/checks/r3c/derive_weights.py (P06's spin factors for the 2³S₁ second-order
terms and its H_D = Q_D^ij s^i s^j), with controls that wrong variants are rejected."""
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_weights as dw  # noqa: E402


def test_hd_equals_qd_s_s():
    assert dw.check_hd() == sp.zeros(4)


def test_weights_of_p06():
    for wB, wC, wD, cross in dw.weights():
        assert (wB, wC, wD) == (sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(1, 3))
        assert cross == 0


def test_controls():
    s1, s2 = dw.spin_ops()
    s = [(a + b) / 2 for a, b in zip(s1, s2)]
    singlet = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    assert sp.simplify((singlet.H * sum((m * m for m in s), sp.zeros(4)) * singlet)[0, 0]) == 0   # s^2 = 0 on the singlet
    for chi in dw.triplets():
        assert sp.simplify((chi.H * sum((m * m for m in s), sp.zeros(4)) * chi)[0, 0]) == 2       # s(s + 1) = 2
    # the projector is symmetric traceless and has trace 5 over the pairs
    assert sum(dw.pi_tensor(i, j, i, j) for i in range(3) for j in range(3)) == 5
    assert all(sum(dw.pi_tensor(k, k, i, j) for k in range(3)) == 0 for i in range(3) for j in range(3))
    # Q_D with another factor does not give H_D
    assert dw.check_hd(1) != sp.zeros(4) and dw.check_hd(sp.Rational(1, 4)) != sp.zeros(4)
