"""Task R3 (W2), run 15: the machinery of recoil_e6_v.py on small bases (slow: quadratures).

Two tests with a known answer, and no published number:
1. Every operator of E_v scales as the table DIMENSIONS says. With every exponent of a small
   basis divided by 1 + t, the state of (1 + t) T + V is the stretched state exactly, so
   <Q_i> must be multiplied by (1 + t)^-d_i (up to the quadrature's accuracy).
2. In a fixed basis the first-order response is linear in the perturbation, so the derivative
   under P^2/2 (run 12's direct method) must equal the derivative under T plus the derivative
   under p1.p2 (the matrix this run uses), operator by operator.
"""

import pathlib
import sys
from fractions import Fraction

import flint
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import recoil_e5 as re5  # noqa: E402
import recoil_e6_v as ev  # noqa: E402
from states import STATE_SETUPS  # noqa: E402

OMEGA, ORDER_H3, ORDER_H5 = 3, 10, 8


def _values(state, comp):
    values, checks = ev.operators_at(state, comp, ORDER_H3, ORDER_H5)
    return {k: float(v) for k, v in values.items()}, checks


def test_every_operator_scales_with_its_dimension():
    t = Fraction(1, 20)
    basis, comp, _ = re5.matrices(OMEGA)
    st0 = re5.solve_at(basis, comp, comp.T, 0, 0)
    sets = [(a / (1 + t), b / (1 + t)) for a, b in STATE_SETUPS["2^3S"]["sets"]]
    basis_t, comp_t, _ = re5.matrices(OMEGA, sets)
    st = re5.solve_at(basis_t, comp_t, comp_t.T, t, Fraction(2175, 1000))
    old = flint.ctx.prec
    flint.ctx.prec = st0.prec
    try:
        law = st.energy * flint.arb(flint.fmpq(21, 20)) / st0.energy - 1
    finally:
        flint.ctx.prec = old
    assert abs(float(law.mid())) < 1e-25                                             # the exact law for E
    q0, checks0 = _values(st0, comp)
    qt, _ = _values(st, comp_t)
    assert max(abs(v) for v in checks0.values()) < 1e-6
    for name, d in ev.DIMENSIONS.items():
        dev = qt[name] / q0[name] * float(1 + t) ** d - 1
        assert abs(dev) < 2e-5, (name, dev)
        # a wrong dimension is caught: one power of 1 + t is 5 %
        assert abs(qt[name] / q0[name] * float(1 + t) ** (d + 1) - 1) > 1e-2


def test_the_response_is_linear_in_the_perturbation():
    h = Fraction(1, 10000)
    basis, comp, M = re5.matrices(OMEGA)
    p1p2 = M / 2 - comp.T
    derivative = {}
    for label, matrix, slope in (("P2/2", M / 2, Fraction(2183, 1000)), ("T", comp.T, Fraction(2175, 1000)),
                                 ("p1p2", p1p2, Fraction(7442, 10**6))):
        plus, _ = _values(re5.solve_at(basis, comp, matrix, h, slope), comp)
        minus, _ = _values(re5.solve_at(basis, comp, matrix, -h, slope), comp)
        derivative[label] = {k: (plus[k] - minus[k]) / float(2 * h) for k in plus}
    q0, _ = _values(re5.solve_at(basis, comp, comp.T, 0, 0), comp)
    for name in ev.OPERATORS:
        total, parts = derivative["P2/2"][name], derivative["T"][name] + derivative["p1p2"][name]
        # three-point formulas: the two sides differ by terms of order h^2 times third derivatives
        # (seen with h = 1/1000: 1.5e-5 of the derivative for Q24, whose derivative is 24 times its value)
        assert abs(total - parts) < 2e-6 * (abs(total) + abs(q0[name])), (name, total, parts)
        assert abs(derivative["p1p2"][name]) > 0
