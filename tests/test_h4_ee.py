"""Tests for task H4, item (iii), second part (helium/derivation/a7-nonradiative/x1/h4_ee.py).

They check that the e-e words of the six seagull terms give the nuclear integrands and that PYP20's
own intermediate form (E4) contains the e-e term, the one-loop formula (against middle_e1.f_d and
against quadrature in d = 3), the coordinate-space check of the dropped piece, that the kept piece reproduces
PYP20's H_4,3 pi q term only with the per-loop normalization, the dropped piece, the second route
through PYP20's rewrite (and that it is sensitive to a changed coefficient), the size estimate, and
that the committed output is what h4_ee.py prints (about 15 seconds).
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


h = load("h4_ee")
LN2 = sp.log(2)


def test_engine_drop_linear_P_counts_degree_inside_symbols():
    """Engine fix (H4 run 2): P1.P2 and P2.P2 count as degree 2, and P1.P2 is one generator."""
    spec = importlib.util.spec_from_file_location("kernels_test_h4_ee", X1 / "kernels.py")
    kn = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(kn)
    P2Q, QQ = kn.dot_symbol("P2", "Q"), kn.dot_symbol("Q", "Q")
    P1P2, P2P2 = kn.dot_symbol("P1", "P2"), kn.dot_symbol("P2", "P2")
    assert kn.p_degrees()[P1P2] == 2 and kn.p_degrees()[P2P2] == 2 and kn.p_degrees()[P2Q] == 1
    assert sp.expand(kn.drop_linear_P(3 * P2Q + 5 * QQ) - 5 * QQ) == 0
    for bad in (P2P2, P1P2, P2Q**2):
        with pytest.raises(AssertionError):
            kn.drop_linear_P(bad + QQ)


def test_ee_integrands_equal_nuclear():
    vee = h.derived_integrand("Vee", "right")
    vn = h.derived_integrand("VN2", "right")
    assert set(vee) == set(vn)
    for k in vee:
        assert sp.simplify(vee[k] - vn[k]) == 0, k
    F = sp.factor(h.symmetrize(vn["s.q"]).subs(h.QQ, 1))
    assert sp.simplify(F - h.symmetrize(h.F_X1)) == 0


def test_pyp20_e4_form_contains_the_ee_term():
    der = h.derived_integrand("Vee", "right")
    e4 = h.pyp20_e4_form_integrand("Vee")
    for k in set(der) | set(e4):
        assert sp.simplify(h.symmetrize(der.get(k, 0) - e4.get(k, 0))) == 0, k
    assert sp.simplify(e4["s.q"]) != 0


def test_f_d_matches_middle_e1_and_quadrature():
    me = load("middle_e1")
    dim = sp.Symbol("dim")
    for a, b in ((2, 2), (2, 4), (2, 0), (0, 2), (2, sp.Rational(3, 2))):
        assert sp.simplify(h.f_d(a, b, dim) - me.f_d(a, b, dim)) == 0, (a, b)
    assert h.f_d(2, 2, 3) == sp.Rational(1, 8)
    # int d^3s/(2pi)^3 s^-2 |s - p|^-3/2, |p| = 1: angular integral done exactly
    with mp.workdps(20):  # local, so that later test files keep mpmath's default precision
        num = mp.quad(lambda x: 2 / x * (mp.sqrt(x + 1) - mp.sqrt(abs(x - 1))), [0, 1, mp.inf]) / (4 * mp.pi**2)
        exact = mp.mpf(sp.N(h.f_d(2, sp.Rational(3, 2), 3), 25))
        assert abs(num - exact) < mp.mpf("1e-12")  # algebraic tail x^-3/2 limits the quadrature


def test_kept_piece_reproduces_pyp20_only_with_loop_normalization():
    pyp = h.PYP20_PIQ["H_4,3 (line 972)"]
    kept_a = h.with_lnq(h.ee_operator("A")["kept"])
    kept_b = h.with_lnq(h.ee_operator("B")["kept"])
    assert sp.simplify(kept_a - pyp) == 0
    assert sp.simplify(kept_b - pyp) != 0
    assert not ({h.B2_1, h.B1_EPS} & sp.sympify(kept_a).free_symbols)


def test_dropped_piece():
    for norm in ("A", "B"):
        drop = h.ee_operator(norm)["dropped"]
        assert h.B3_1 not in sp.sympify(drop).free_symbols
        assert sp.simplify(drop - (sp.Rational(16, 15) - sp.Rational(4, 5) * LN2)) == 0
    # it cancels the bare ln 2 of PYP20's final pi q coefficient (lines 1725-1726)
    new = sp.expand(h.PYP20_PIQ_TOTAL + h.ee_operator("A")["dropped"])
    assert new.coeff(LN2) == 0
    assert new.subs({h.lnA: 0, h.ln2l: 0, h.lnq: 0}) == sp.Rational(79, 225)


def test_coordinate_space_check():
    ee_r4, nuc_ratio = h.coordinate_check()
    assert sp.simplify(ee_r4 - 1 / (4 * sp.pi)) == 0
    assert sp.simplify(nuc_ratio - 1 / (4 * sp.pi)) == 0
    # b3/(2 pi r^4) with (1/r^4)_eps <-> -pi^2 q gives the dropped piece of the s-loop route
    coord = sp.simplify(2 * ee_r4 * (-sp.pi**2) * h.B3_0 / sp.pi)
    assert sp.simplify(coord - h.ee_operator("A")["dropped"]) == 0


def test_route2_reproduces_printed_total_and_is_sensitive():
    X = sp.expand(sum(h.PYP20_X_PARTS.values()))
    x1 = X.coeff(h.lnq)
    x0 = sp.expand(X - x1 * h.lnq)
    img, j0, jl = h.rewrite_image(x0, x1)
    assert j0 == -sp.Rational(1, 16) and jl == sp.Rational(1, 32)
    rest = sp.expand(h.PYP20_PIQ_TOTAL - sum(h.PYP20_PIQ.values()))
    assert sp.simplify(img - rest) == 0
    # a changed constant in X (by 1/45) or a dropped ln q constant would break the equality
    img2, _, _ = h.rewrite_image(x0 + sp.Rational(1, 45), x1)
    assert sp.simplify(img2 - rest) != 0
    img_c, _, _ = h.rewrite_image(sp.Integer(1), sp.Integer(0))
    assert img_c == sp.Rational(1, 2)
    assert sp.simplify(img_c * (-h.B3_0) - h.ee_operator("A")["dropped"]) == 0


def test_committed_output(tmp_path):
    res = h.main(tmp_path / "out.txt")
    assert res["same"] and res["dF"] == 0 and res["route2_check"] == 0
    assert sp.simplify(res["coord_dropped"] - res["dropped"]) == 0
    s = res["dE"]["2^3S"]
    p = res["dE"]["2^3P"]
    assert abs(s[0] - mp.mpf("-0.590")) < 0.002 and abs(s[1] - mp.mpf("0.503")) < 0.002
    assert abs(p[0] - mp.mpf("-0.962")) < 0.002 and abs(p[1] - mp.mpf("1.344")) < 0.002
    committed = (X1 / "h4_ee_output.txt").read_text()
    assert (tmp_path / "out.txt").read_text() == committed
