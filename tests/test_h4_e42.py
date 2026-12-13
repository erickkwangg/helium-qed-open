"""Tests for task H4, item (iii) (helium/derivation/a7-nonradiative/x1/h4_e42.py).

They check the P-degree bookkeeping, the dimensional-regularization correction against an
integral whose exact value is known from the one-loop formula, that the f2 integrand has no
correction and integrates exactly to PYP20's 17/15 - (8/5) ln 2 (and not to -1, the value that
would compensate P-012), that quadrature agrees, and that the committed output is what
h4_e42.py prints (this regenerates the kinetic kernel and the comparison with PYP20's E_4,2
integrand; about 3.5 minutes).
"""

import importlib.util
import pathlib
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    sys.path.insert(0, str(X1))
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


h = load("h4_e42")
K1, K2, d = h.K1, h.K2, h.dd

# the f2 integrand G_d as printed in section 3 of the committed output (|q| = 1)
G_D = ((K1**2 + K2**2 - 1) * (K1**2 + K1 * K2 + K2**2)
       * (K1**6 * d - K1**4 * K2**2 * d - 3 * K1**4 * d + 4 * K1**4 - K1**2 * K2**4 * d
          + 6 * K1**2 * K2**2 * d - 16 * K1**2 * K2**2 + 3 * K1**2 * d - 8 * K1**2 + K2**6 * d
          - 3 * K2**4 * d + 4 * K2**4 + 3 * K2**2 * d - 8 * K2**2 - d + 4)
       / (64 * K1**5 * K2**5 * (K1 + K2) * (d - 1)))


def test_keep_even_P_counts_degree_inside_symbols():
    P2P2 = h.kn.dot_symbol("P2", "P2")
    P2Q = h.kn.dot_symbol("P2", "Q")
    QQ = h.kn.dot_symbol("Q", "Q")
    expr = 3 * P2P2 + 5 * P2Q + 7 * P2Q**2 + 11 * QQ + 13 * P2P2 * P2Q
    assert sp.expand(h.keep_even_P(expr) - (3 * P2P2 + 7 * P2Q**2 + 11 * QQ)) == 0
    with pytest.raises(AssertionError):
        h.keep_even_P(P2P2**2)


def test_correction_method_on_known_integral():
    tc = h.toy_check()
    assert tc["exact_dimreg"] == 1 / (9 * sp.pi**2)
    assert tc["a1"] == sp.Rational(2, 9)
    assert sp.simplify(tc["d3_elliptic"] - 1 / (18 * sp.pi**2)) == 0
    assert tc["difference"] == 0


def test_f2_exact_and_no_correction():
    a1, corr, avg0 = h.dimreg_correction(G_D)
    assert avg0 == 0 and a1 == 0 and corr == 0
    J, _ = h.integral_exact(sp.factor(G_D.subs(d, 3)))
    f2 = sp.simplify(sp.expand_log(16 * sp.pi**2 * J, force=True))
    assert sp.simplify(f2 - h.PYP20_F2) == 0
    assert sp.simplify(f2 - h.F2_IF_COMPENSATED) != 0
    assert h.F2_IF_COMPENSATED == -1


def test_f2_quadrature():
    G = sp.factor(G_D.subs(d, 3))
    num = h.integral_numeric(G, dps=20)
    exact = (17 - 24 * mp.log(2)) / (240 * mp.pi**2)
    assert abs(num - exact) < mp.mpf("1e-18")


def test_committed_output(tmp_path):
    res = h.main(tmp_path / "out.txt")
    assert res["ok"]
    assert sp.simplify(res["f2"] - h.PYP20_F2) == 0
    assert res["correction"] == 0
    assert (tmp_path / "out.txt").read_text() == (X1 / "h4_e42_output.txt").read_text()
