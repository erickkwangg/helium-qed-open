"""W3 run 3: tests of the lean source-vector evaluator (helium/w3/el2_lean.py) and of the linear algebra
of the production driver (helium/w3/el2_pl2.py). No helium value is tested against a published number."""
import math
import pathlib
import sys

import flint
import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

pytestmark = pytest.mark.slow          # about a minute (one small helium state and two quadratures)


@pytest.fixture(scope="module")
def small():
    import el2_helium as el2
    import el2_lean
    from pstate import pstate_set
    from states import solve_state
    st = solve_state("2^3S", 4)
    pb = pstate_set(2, "5/2", "4/5") + pstate_set(2, "4/5", "5/2") + pstate_set(1, "40", "4/5")
    rule = el2.steep_rule(4, [0.01, 0.02, 0.05])
    return st, pb, rule, el2, el2_lean


def test_divergence_forms_sympy():
    import el2_lean
    assert [sp.simplify(e) for e in el2_lean.divergence_forms()] == [0, 0]


def test_lean_equals_tested_evaluator(small):
    """a_N, its two parts and b_N: the lean sums against el2_helium.source_vectors (tested in
    test_w3_el2.py) on the same points, for bulk functions in both orders and a steep pair."""
    st, pb, rule, el2, el2_lean = small
    ref = el2.source_vectors(st, pb, n=4, rule=rule)
    new = el2_lean.lean_source_vectors(st, pb, rule)
    for key in ("a", "b", "a_p3", "a_K"):
        assert np.max(np.abs(new[key] - ref[key])) <= 1e-12 * np.max(np.abs(ref[key])), key


def test_lean_does_not_depend_on_workers(small):
    st, pb, rule, el2, el2_lean = small
    one = el2_lean.lean_source_vectors(st, pb, rule)
    two = el2_lean.lean_source_vectors(st, pb, rule, workers=2)
    for key in ("a", "b"):
        assert np.max(np.abs(one[key] - two[key])) <= 1e-12 * np.max(np.abs(one[key])), key


def test_chol_inverse():
    import el2_pl2
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        n = 61                                   # above the leaf size: the recursion runs
        S = flint.arb_mat([[flint.arb(1) / (i + j + 1) + (2 if i == j else 0) for j in range(n)] for i in range(n)])
        M = el2_pl2.chol_inverse(S, leaf=8)
        R = M * S * M.transpose()
        assert max(abs(float((R[i, j] - (1 if i == j else 0)).mid())) for i in range(n) for j in range(n)) < 1e-100
        assert all(float(M[i, j].mid()) == 0 for i in range(n) for j in range(i + 1, n))      # lower triangular
        H = flint.arb_mat(8, 8, [flint.arb(1) / (i + j + 1) for i in range(8) for j in range(8)])   # Hilbert matrix
        M = el2_pl2.chol_inverse(H)
        R = M * H * M.transpose()
        assert max(abs(float((R[i, j] - (1 if i == j else 0)).mid())) for i in range(8) for j in range(8)) < 1e-100
    finally:
        flint.ctx.prec = old


def test_spectrum_against_arb_solves_and_closed_integral(small):
    """The double-precision spectrum reproduces 512-bit linear solves of the dipole response, the closed form
    of int_0^K k P dk equals a numerical integral of k P_N(k), and the tiny basis obeys J_N <= sum rule limits."""
    import el2_pl2
    from bethe_log import gradient_vector
    from pstate import build_components_p
    st, pb, rule, el2, el2_lean = small
    S, T, V, W = build_components_p(pb)
    H = T - 2 * V + W
    bx = gradient_vector(pb, st.basis, st.x)
    bx = [bx[i, 0] for i in range(len(pb))]
    vec = el2_lean.lean_source_vectors(st, pb, rule)
    omegas, (alpha, beta), info = el2_pl2.spectrum(H, S, st.energy, [list(vec["a"]), bx])
    assert info["orthonormality"] < 1e-100
    assert omegas.min() > 0                                   # 2^3S lies below every 3P state
    s = float(st.s.mid())
    ks = [0.1, 7.0, 500.0]
    direct = el2_pl2.direct_j(H, S, st.energy, bx, ks, st.s)
    for k, d in zip(ks, direct):
        assert abs(3 * np.sum(beta**2 / (omegas + k)) / s / d - 1) < 1e-10
    # the same pseudostates as el2_helium.pseudostates (flint's eigen-solver), through the mixed response
    om2, (al2, be2) = el2.pseudostates(H, S, st.energy, [list(vec["a"]), bx])
    for k in ks:
        assert abs(el2.pl2(k, omegas, alpha, beta, s)[0] / el2.pl2(k, om2, al2, be2, s)[0] - 1) < 1e-9
    row = {"omegas": list(omegas), "alpha": list(alpha), "beta": list(beta), "s": s}
    K = 50.0
    x, w = np.polynomial.legendre.leggauss(60)
    num = 0.0
    edges = [0, 0.01, 0.05, 0.2, 1, 5, 20, 50]
    for lo, hi in zip(edges[:-1], edges[1:]):
        kk = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
        num += float(np.sum(0.5 * (hi - lo) * w * el2_pl2.kp(row, kk)))
    assert abs(el2_pl2.low_integral(row, K) / num - 1) < 1e-10


def test_family_and_radii():
    import el2_pl2
    fs = el2_pl2.family_basis(4)
    assert len(fs) == 310                                     # 2 x 35 bulk + 10 rungs x 2 spectators x 12
    assert len({(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs}) == len(fs)
    steep = [f for f in fs if float(f.alpha.p) / float(f.alpha.q) >= 10]
    assert all(f.a <= 1 and f.c <= 1 and f.a + f.b + f.c <= 3 for f in steep)
    r = el2_pl2.steep_radii(el2_pl2.LADDER)
    assert math.isclose(r[0], 0.5 / 5120) and r[-1] <= 6.4 < 2 * r[-1]
    assert all(math.isclose(b / a, 2) for a, b in zip(r, r[1:]))


def test_hydrogen_tail_pieces():
    """el2_tail: T_H(K1) - T_H(K2) equals an independent integral of w_H (Gauss-Legendre in ln k), the constants
    are run 1's exact ones, and F_H(oo) - F_H(K) falls as the first tail term 2 c3 / sqrt(K) says it must."""
    import el2_tail
    c = el2_tail.hydrogen_constants()
    assert math.isclose(c["A"], 40.0) and math.isclose(c["B"], -128 * math.sqrt(2)) and math.isclose(c["C"], 128.0)
    assert math.isclose(c["D"], 576 - 896 * math.log(2))
    x, w = np.polynomial.legendre.leggauss(48)
    lo, hi = math.log(200.0), math.log(1000.0)
    t = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
    direct = float(np.sum(0.5 * (hi - lo) * w * np.exp(t) * np.array([el2_tail.w_hydrogen(math.exp(v)) for v in t])))
    assert abs((el2_tail.t_hydrogen(200.0) - el2_tail.t_hydrogen(1000.0)) - direct) < 1e-9
    assert abs(el2_tail.t_hydrogen(1000.0, 40) - el2_tail.t_hydrogen(1000.0, 32)) < 1e-10
    c3 = 2**7 * math.sqrt(2) * (math.pi**2 / 6 - 1)                 # run 1, hydrogen_tail_forms.py
    r4, r5 = (math.sqrt(K) * el2_tail.t_hydrogen(K) / 2 for K in (1e4, 1e5))
    assert c3 < r5 < r4 < 1.2 * c3


def test_rule_fit_and_missing_rows(monkeypatch):
    """el2_rule: the fit of form L returns the constant of synthetic data of that form; form Q does the same for
    its own form; and the rule gives no value when a row is missing."""
    import el2_rule
    truth = {"E": 335.0, "p": 30.0, "q": -7.0, "s": -15.0}

    def fake(row, K, c):
        x = K ** -0.5
        if row == "L":
            return truth["E"] - truth["p"] * x - x * x * (truth["q"] + truth["s"] * math.log(K))
        return truth["E"] - truth["p"] * x - truth["q"] * x * x - 400.0 * x**3

    monkeypatch.setattr(el2_rule, "e0", fake)
    for grid in ("M", "lo", "hi"):
        E, coef, resid = el2_rule.fit("L", None, grid, "L")
        assert abs(E - truth["E"]) < 1e-8 and max(abs(v) for v in resid) < 1e-9
        assert abs(coef[1] - truth["p"]) < 1e-6 and abs(coef[3] - truth["s"]) < 1e-5
    assert abs(el2_rule.fit("Q", None, "M", "Q")[0] - truth["E"]) < 1e-8
    out = el2_rule.apply_rule({}, {}, {})
    assert out["value"] is None and set(out["why"]["missing rows"]) == set(el2_rule.NEED.values())
    assert el2_rule.GRIDS["M"] == [200, 300, 500, 700, 1000, 1500, 2000]
