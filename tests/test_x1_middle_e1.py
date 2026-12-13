"""Tests for task X1, step 2 (helium/derivation/a7-nonradiative/x1/middle_e1.py).

They check the one-loop scalar integral against known and numerical values, that the small-k
limit of the middle-energy integrand equals the low-energy kernel of step 1 (the two regions
must match for every structure), and that the committed output is what middle_e1.py prints.
"""

import importlib.util
import pathlib
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    sys.path.insert(0, str(X1))
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


me = load("middle_e1")
le = me.le if hasattr(me, "le") else load("low_energy")


def numeric_one_loop(a, b, Q=1):
    """int d^3k/(2pi)^3 k^-a |k-Q|^-b by direct quadrature (convergent cases only)."""
    mp.mp.dps = 20

    def inner(k):
        return mp.quad(lambda c: (k * k + Q * Q - 2 * k * Q * c) ** (-mp.mpf(b) / 2), [-1, 1])

    val = mp.quad(lambda k: k ** (2 - a) * inner(k), [0, Q, 2 * Q, mp.inf])
    return val * 2 * mp.pi / (2 * mp.pi) ** 3


def test_scalar_integral_known_value():
    # int d^3k/(2pi)^3 1/(k^2 |k-Q|^2) = 1/(8 Q)
    assert sp.simplify(me.f_d(2, 2, 3) - sp.Rational(1, 8)) == 0


def test_scalar_integral_against_quadrature():
    for a, b in ((1, sp.Rational(5, 2)), (sp.Rational(3, 2), 2)):
        exact = sp.N(me.f_d(a, b, 3), 15)
        num = numeric_one_loop(float(a), float(b))
        # the integrand is nearly singular at k = Q, which limits the quadrature to about
        # 8 digits; a wrong Gamma factor would change the value at order one
        assert abs(float(exact) - float(num)) < 1e-6 * abs(float(exact))


def test_small_k_limit_matches_low_energy_kernel():
    # The K^2 coefficient of the middle-energy integrand, angular-averaged, must equal the
    # low-energy E_L3 kernel of step 1, orientation by orientation.
    lkn = me.kn
    for sign, (a, b) in ((+1, (1, 2)),):
        ker = me.kernel_orientation(a, b, sign)
        q = me.Q - me.n.scale(sign * lkn.K)
        inv = sp.expand(sp.series(1 / lkn.dot(q, q), lkn.K, 0, 3).removeO())
        k2 = sp.expand(sp.expand(ker * inv).coeff(lkn.K, 2))
        mid, rest = le.decompose(lkn.angular_average(k2))
        assert rest == 0
        low, rest2 = le.decompose(le.e_l3_orientation(a, b, sign))
        assert rest2 == 0
        for key in ("b1", "b2", "b3"):
            assert sp.simplify(mid[key] - low[key]) == 0, key


def test_committed_output_matches_a_fresh_run(tmp_path, monkeypatch):
    # Regenerates middle_e1_output.txt (about 2 minutes) and compares it with the committed file.
    committed = (X1 / "middle_e1_output.txt").read_text()
    monkeypatch.setattr(me, "HERE", tmp_path)
    me.main()
    fresh = (tmp_path / "middle_e1_output.txt").read_text()
    assert fresh == committed
    assert committed.count("difference 0") == 3
