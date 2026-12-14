"""Tests for task H2, run 2: leading-order values of two-electron gradient operators
(helium/derivation/c1-coefficient/gradient_pair_lo.py), Q24 in particular. About 1 minute.
"""

import importlib.util
import pathlib
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


g = _load("gradient_pair_lo")


def test_normalization_and_p1p2_through_the_gradient_pipeline():
    for st in ("3S", "3P"):
        assert g.expectation(st, None) == 1
        assert sp.simplify(g.expectation(st, g.k_unit) - g.p1p2_one_electron_route(st)) == 0
    assert g.p1p2_one_electron_route("3P") == sp.Rational(-512, 6561)


def test_q24_values():
    assert g.expectation("3S", g.k_q24) == 0
    q = g.expectation("3P", g.k_q24)
    assert sp.simplify(q - (sp.Rational(-176, 2187) + 128 * sp.log(2) / 2187)) == 0


def test_s_wave_angular_average_of_the_q24_kernel_vanishes():
    # the reason for Q24_0 = 0 in 3S: for fixed radii the angle average of r1hat.K.r2hat is zero
    def ang(a, b):
        f = lambda c: ((a - b * c) * (a * c - b) + (a * a + b * b - 2 * a * b * c) * c) / (a * a + b * b - 2 * a * b * c) ** 1.5  # noqa: E731
        return mp.quad(f, [-1, 1])
    for a, b in ((1, 2), (0.3, 0.7), (2.5, 0.4)):
        assert abs(ang(a, b)) < 1e-12


def test_s_wave_angular_average_vanishes_exactly():
    # exact form of the same statement: with r^2 = a^2 + b^2 - 2 a b c (dc = -r dr/(a b)) the angle integral of
    # r1hat.K.r2hat, K = (r r + delta r^2)/r^3, is an integral over r from |a - b| to a + b; it is zero for a > b and a < b
    a, b, r = sp.symbols("a b r", positive=True)
    c = (a**2 + b**2 - r**2) / (2 * a * b)
    F = sp.integrate(sp.expand(((a - b * c) * (a * c - b) + r**2 * c) / r**3 * r / (a * b)), r)
    for lo in (a - b, b - a):
        assert sp.simplify(F.subs(r, a + b) - F.subs(r, lo)) == 0


def test_committed_output():
    text = (H2 / "gradient_pair_lo_output.txt").read_text()
    assert "Q24_0 = 0 = 0" in text
    assert "Q24_0 = -176/2187 + 16*log(256)/2187 = -0.0399072523494865" in text
    assert text.count("equal: True") == 2
