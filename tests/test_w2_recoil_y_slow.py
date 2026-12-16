"""Task R3 (W2), run 13: a brute-force check of the matrix of p1.p2 on functions with r12^2.

The kernel of helium/w2/mass_polarization.py comes from pstate.py's vector algebra and a rotational
average. Here the same element is computed with none of that: Cartesian derivatives of the two
functions in SymPy, then the six-dimensional integral in spherical coordinates of both electrons
(r12^2 is a polynomial, so this works for even powers of r12). The result is normalized by the
direct overlap and must equal the code's ratio as a rational number. About half a minute.
"""

import pathlib
import sys
from fractions import Fraction

import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import mass_polarization as mp  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import _PElements  # noqa: E402
from solver import Primitive  # noqa: E402

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1, R2 = sp.symbols("R1 R2", positive=True)
t1, p1, t2, p2 = sp.symbols("t1 p1 t2 p2", real=True)
Q1, Q2 = x1**2 + y1**2 + z1**2, x2**2 + y2**2 + z2**2
R12SQ = (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2


def _function(prefactor, a, b, c, al, be):
    assert c % 2 == 0
    return (prefactor * Q1 ** sp.Rational(a, 2) * Q2 ** sp.Rational(b, 2) * R12SQ ** (c // 2)
            * sp.exp(-al * sp.sqrt(Q1) - be * sp.sqrt(Q2)))


def _integral(expr):
    expr = expr.subs({sp.sqrt(Q1): R1, sp.sqrt(Q2): R2}).subs({Q1: R1**2, Q2: R2**2})
    spherical = {x1: R1 * sp.sin(t1) * sp.cos(p1), y1: R1 * sp.sin(t1) * sp.sin(p1), z1: R1 * sp.cos(t1),
                 x2: R2 * sp.sin(t2) * sp.cos(p2), y2: R2 * sp.sin(t2) * sp.sin(p2), z2: R2 * sp.cos(t2)}
    expr = sp.expand(sp.simplify(sp.powdenest(expr.subs(spherical), force=True)) * R1**2 * sp.sin(t1) * R2**2 * sp.sin(t2))
    for var, lo, hi in ((p1, 0, 2 * sp.pi), (p2, 0, 2 * sp.pi), (t1, 0, sp.pi), (t2, 0, sp.pi), (R1, 0, sp.oo), (R2, 0, sp.oo)):
        expr = sp.integrate(sp.expand(expr), (var, lo, hi))
    return sp.simplify(expr)


def test_elements_with_r12_squared_by_six_dimensional_integration():
    f, g = (0, 0, 2, sp.Rational(1, 2), 2), (1, 0, 0, 2, sp.Rational(4, 5))
    F = _function(z1, *f)
    overlap = _integral(F * _function(z1, *g))
    el = _PElements(8)
    me = mp.P1P2Elements(el)
    pf, pg = (Primitive(a, b, c, to_fmpq(Fraction(str(al))), to_fmpq(Fraction(str(be)))) for a, b, c, al, be in (f, g))
    code_overlap = el.pair(pf, pg, "direct")[0]
    expected = {"direct": sp.Rational(1960, 10107), "exchange": sp.Rational(448025, 1131984)}   # as first run, 2026-12-16
    for kind, prefactor in (("direct", z1), ("exchange", z2)):
        G = _function(prefactor, *g)
        gradient = sum(sp.diff(F, u) * sp.diff(G, v) for u, v in ((x1, x2), (y1, y2), (z1, z2)))
        brute = _integral(gradient) / overlap
        ratio = me.pair(pf, pg, kind) / code_overlap
        assert sp.simplify(brute - sp.Rational(int(ratio.p), int(ratio.q))) == 0
        assert sp.Rational(int(ratio.p), int(ratio.q)) == expected[kind]
