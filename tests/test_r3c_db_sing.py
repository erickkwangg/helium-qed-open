"""R3c (blind checker), run 26: tests of helium/checks/r3c/db_sing.py (chi_s' and its first-order partner inside the p1.p2
derivative of E_B, NOTES.md 8be). No D_B value of any real basis is formed.

1. The gradient form of p1.p2 - k equals pe.build_mp's exact pi^2 (K - k S) on plain P-even functions, and so does the
   non-symmetric form with pe.MP_action's bracket evaluated at the points; with the sign of the -2 (r1.r2) f g term flipped
   the gradient form fails.
2. y_and_gb equals eb_sing.ys_values (kind 'sum') and run_ebc.g_values ('B') at random points.
3. two_state_elements: its chi0 elements (a, alpha, beta, s) equal eb_sing.singular_elements' for the same state on the same
   rule; Green's identity holds for the plain-chi couplings of p1.p2 (the gradient form against the bracket on F_k);
   alpha, mu, sigma are symmetric; every element is linear in the second state (chi1 of 2 x state equals 2 x chi1, and the
   mixed source beta[1, j] doubles).
4. The derivative on the bordered system equals a central difference of w b(l)^T A(l)^-1 b(l) with A(l) = A - l Kd,
   b(l) = b + l b1 (made-up border elements; the formula of dx_rule1.Deriv on the extended space), and not with -Kd.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import db_sing  # noqa: E402
import eb_sing  # noqa: E402
import ops  # noqa: E402
import pe  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

pytestmark = pytest.mark.slow     # about 40 s (two of the tests need a fine rule)


def _exact_kd(basis, sign, k):
    import flint
    H, S = pe.build_matrices(basis, 2, sign)
    K = pe.build_mp(basis, sign)
    flint.ctx.prec = 128
    pi2 = float(flint.arb.pi().mid()) ** 2
    n = len(basis)
    return np.array([[pi2 * (float(K[i, j].p) / float(K[i, j].q) - k * float(S[i, j].p) / float(S[i, j].q))
                      for j in range(n)] for i in range(n)])


@pytest.mark.parametrize("sign", [+1, -1])
def test_gradient_and_bracket_forms_match_exact_mp(sign):
    basis = pe.pe_set(1, "5/2", "4/5", sign) + pe.pe_set(0, "10", "4/5", sign)
    k = 0.0074
    ref = _exact_kd(basis, sign, k)
    q = ops.rule(nR=10, nq=10, nr=20, graded0=16)
    sc = np.max(np.abs(ref))
    G = db_sing.mp_matrix_plain(basis, sign, k, q)
    assert np.max(np.abs(G - ref)) <= 1e-7 * sc
    assert np.max(np.abs(G - G.T)) <= 1e-14 * sc
    Gg = db_sing.mp_green_plain(basis, sign, k, q)
    assert np.max(np.abs(Gg - ref)) <= 1e-7 * sc
    bad = db_sing.mp_matrix_plain(basis, sign, k, q, first_sign=-1.0)
    assert np.max(np.abs(bad - ref)) >= 1e-2 * sc


def test_y_and_gb_equal_the_two_functions(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    rng = np.random.default_rng(5)
    x1, x2 = rng.uniform(0.05, 3, 50), rng.uniform(0.05, 3, 50)
    x = np.abs(x1 - x2) + rng.uniform(0.01, 1, 50) * (x1 + x2 - np.abs(x1 - x2))
    (y, y1, y2, yr), G = db_sing.y_and_gb(state, x1, x2, x)
    ref = eb_sing.ys_values(state, x1, x2, x, "sum")
    for a, b in zip((y, y1, y2, yr), ref):
        assert np.allclose(a, b, rtol=1e-13, atol=0)
    assert np.allclose(G, run_ebc.g_values(state, x1, x2, x, "B"), rtol=1e-13, atol=0)


def _two_states(tmp_path):
    d0, d1 = tmp_path / "a", tmp_path / "b"
    d0.mkdir()
    d1.mkdir()
    s0 = ops.load_state(small_state(d0, omega=3))
    s1 = ops.load_state(small_state(d1, omega=2))
    s1["norm"] = s0["norm"]
    return s0, s1


def test_two_state_elements(tmp_path):
    s0, s1 = _two_states(tmp_path)
    basis = run_ebc.ladder_basis(1, +1)
    k = 0.0074
    q = ops.rule(nR=10, nq=10, nr=20, graded0=16, q_levels=20)
    el = db_sing.two_state_elements(s0, s1, basis, q, k)
    a_k, alpha, beta, s_k = eb_sing.singular_elements(s0, basis, q, kind="sum")
    assert np.allclose(el["a"][0], a_k, rtol=1e-12, atol=1e-14 * np.max(np.abs(a_k)))
    assert el["alpha"][0, 0] == pytest.approx(alpha, rel=1e-12)
    assert el["beta"][0, 0] == pytest.approx(beta, rel=1e-12)
    assert np.allclose(el["s"][0], s_k, rtol=1e-12, atol=1e-14 * np.max(np.abs(s_k)))
    for j in range(2):                                         # Green's identity for p1.p2 on the plain-chi couplings
        sc = np.max(np.abs(el["m"][j]))
        assert sc > 1e-6
        assert np.max(np.abs(el["m"][j] - el["mg"][j])) <= 1e-7 * sc
    for key in ("alpha", "mu", "sigma"):
        M = el[key]
        assert abs(M[0, 1] - M[1, 0]) <= 1e-12 * np.max(np.abs(M))
    assert el["alpha"][0, 0] > 0 and el["alpha"][1, 1] > 0     # H - E is positive definite on the P-even space
    s2 = dict(s1)
    s2["groups"] = [(al, be, 2 * C) for al, be, C in s1["groups"]]
    el2 = db_sing.two_state_elements(s0, s2, basis, q, k)
    for key in ("a", "m", "s"):
        assert np.allclose(el2[key][1], 2 * el[key][1], rtol=1e-12, atol=1e-15)
        assert np.allclose(el2[key][0], el[key][0], rtol=1e-14, atol=0)
    assert el2["alpha"][1, 1] == pytest.approx(4 * el["alpha"][1, 1], rel=1e-12)
    assert el2["mu"][0, 1] == pytest.approx(2 * el["mu"][0, 1], rel=1e-12)
    assert el2["beta"][1, 0] == pytest.approx(2 * el["beta"][1, 0], rel=1e-12)
    assert el2["beta"][1, 1] == pytest.approx(4 * el["beta"][1, 1], rel=1e-12)


def test_bordered_derivative_against_central_difference():
    rng = np.random.default_rng(7)
    n = 6
    X = rng.standard_normal((n, n))
    A = -(X @ X.T + n * np.eye(n))                 # negative definite, as (E S - H) pi^2 on the P-even space
    Y = rng.standard_normal((n, n))
    Kd = 0.1 * (Y + Y.T)
    b, b1 = rng.standard_normal(n), rng.standard_normal(n)
    el = {"a": rng.standard_normal((2, n)), "m": 0.1 * rng.standard_normal((2, n)),
          "alpha": np.array([[30.0, 2.0], [2.0, 25.0]]), "mu": np.array([[0.2, 0.05], [0.05, -0.1]]),
          "beta": rng.standard_normal((2, 2))}
    idx = [0, 2, 3, 5]
    Ae, Ke, be, b1e = db_sing.extended(A, Kd, b, b1, el, idx)
    assert np.all(np.linalg.eigvalsh(Ae) < 0)
    w = 2 / 3
    D, E0 = db_sing.deriv_value(Ae, Ke, be, b1e, w)
    assert E0 == pytest.approx(w * be @ np.linalg.solve(Ae, be), rel=1e-14)

    def E(lam, sgn=1.0):
        bl = be + lam * b1e
        return w * bl @ np.linalg.solve(Ae - lam * sgn * Ke, bl)
    h = 1e-5
    assert D == pytest.approx((E(h) - E(-h)) / (2 * h), rel=1e-6)
    assert abs(D - (E(h, -1.0) - E(-h, -1.0)) / (2 * h)) > 1e-3 * abs(D)


def test_rule_solver_against_the_float_formula():
    """dx_rule3.ExtDeriv (Schur complement in arb) equals db_sing.extended + deriv_value (dense float) on a tiny ladder with
    made-up border elements; its chi0-only value is EB-1's bordered form; probe sets give small shifts."""
    import flint
    import dx_rule3
    basis = run_ebc.ladder_basis(1, +1)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    der = dx_rule3.ExtDeriv(prims)
    n = len(prims)
    E, k = "-2.1752", "0.0074"
    pi2 = float(flint.arb.pi().mid()) ** 2
    S = np.array([[float(der.S[i, j].mid()) for j in range(n)] for i in range(n)])
    H = np.array([[float(der.H[i, j].mid()) for j in range(n)] for i in range(n)])
    K = np.array([[float(der.K[i, j].mid()) for j in range(n)] for i in range(n)])
    A = (float(E) * S - H) * pi2
    Kd = (K - float(k) * S) * pi2
    rng = np.random.default_rng(13)
    el = {"b": rng.standard_normal(n), "b1": rng.standard_normal(n), "a": 0.3 * rng.standard_normal((2, n)),
          "m": 0.1 * rng.standard_normal((2, n)), "alpha": np.array([[40.0, 3.0], [3.0, 35.0]]),
          "mu": np.array([[0.2, 0.05], [0.05, -0.1]]), "beta": rng.standard_normal((2, 2))}
    idx = list(range(1, n))
    res = der.solve(E, k, idx, dx_rule3.probe_sets(el, 3))
    Ae, Ke, be, b1e = db_sing.extended(A, Kd, el["b"], el["b1"], el, idx)
    D, E2 = db_sing.deriv_value(Ae, Ke, be, b1e, 2 / 3)
    assert res[0][0] == pytest.approx(D, rel=1e-9)
    assert res[0][1] == pytest.approx(E2, rel=1e-9)
    Ae1 = Ae[:len(idx) + 1, :len(idx) + 1]
    be1 = be[:len(idx) + 1]
    assert res[0][2] == pytest.approx(2 / 3 * be1 @ np.linalg.solve(Ae1, be1), rel=1e-9)
    c = np.linalg.solve(Ae, be)
    assert res[0][3] == pytest.approx(c[-2], rel=1e-9) and res[0][4] == pytest.approx(c[-1], rel=1e-9)
    assert 0 < max(abs(r[0] - res[0][0]) for r in res[1:]) < 1e-9 * abs(res[0][0])


def test_sympy_gradient_density_of_p1p2():
    """The density of db_sing.mp_coefs from the Cartesian definition: for u = (r1 x r2) f and v = (r1 x r2) g, with f, g
    functions of (r1, r2, r), sum_j grad1 u_j . grad2 v_j equals -2 (r1.r2) f g - (w/r)(f g_r + g f_r) + w grad1 f . grad2 g;
    with mp_coefs's coefficients (its symmetrized form) the sum over both orders matches at random points; the wrong sign
    of the first term does not."""
    import sympy as sp
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    R1, R2 = sp.Matrix(X[:3]), sp.Matrix(X[3:])
    s1, s2, s = sp.symbols("s1 s2 s", positive=True)
    fexpr = s1 ** 2 * s2 * s * sp.exp(-s1 / 2 - s2 / 3 - s / 5)
    gexpr = s1 * s2 ** 3 * (1 + s) * sp.exp(-s1 - s2 / 2)
    d1, d2, dd = sp.sqrt(R1.dot(R1)), sp.sqrt(R2.dot(R2)), sp.sqrt((R1 - R2).dot(R1 - R2))
    sub = {s1: d1, s2: d2, s: dd}
    cr = R1.cross(R2)
    u = [cr[j] * fexpr.subs(sub) for j in range(3)]
    v = [cr[j] * gexpr.subs(sub) for j in range(3)]
    lhs = sum(sp.diff(u[j], X[m]) * sp.diff(v[j], X[3 + m]) for j in range(3) for m in range(3))
    lhs_sym = lhs + sum(sp.diff(u[j], X[3 + m]) * sp.diff(v[j], X[m]) for j in range(3) for m in range(3))
    rng = np.random.default_rng(17)
    for _ in range(3):
        pt = rng.uniform(-1.5, 1.5, 6)
        val = {X[i]: sp.Float(pt[i], 30) for i in range(6)}
        a1, a2, a = (float(e.subs(val)) for e in (d1, d2, dd))
        point = {s1: a1, s2: a2, s: a}
        F = [float(e.subs(point)) for e in (fexpr, sp.diff(fexpr, s1), sp.diff(fexpr, s2), sp.diff(fexpr, s))]
        G = [float(e.subs(point)) for e in (gexpr, sp.diff(gexpr, s1), sp.diff(gexpr, s2), sp.diff(gexpr, s))]
        x1, x2, x = np.array([a1]), np.array([a2]), np.array([a])
        w = float(eb_sing.weight(x1, x2, x)[0])
        C12 = (a1 ** 2 + a2 ** 2 - a ** 2) / (2 * a1 * a2)
        C1 = (a1 ** 2 - a2 ** 2 + a ** 2) / (2 * a1 * a)
        C2 = (a1 ** 2 - a2 ** 2 - a ** 2) / (2 * a2 * a)
        g1f_g2g = C12 * F[1] * G[2] - C1 * F[1] * G[3] + C2 * F[3] * G[2] - F[3] * G[3]
        dot = (a1 ** 2 + a2 ** 2 - a ** 2) / 2
        one = -2 * dot * F[0] * G[0] - (w / a) * (F[0] * G[3] + G[0] * F[3]) + w * g1f_g2g
        ref = float(lhs.subs(val))
        assert one == pytest.approx(ref, rel=1e-9)
        for first_sign, ok in ((1.0, True), (-1.0, False)):
            cf = db_sing.mp_coefs(x1, x2, x, 0.0, *(np.array([t]) for t in G), first_sign=first_sign)
            dens = float(sum(Fi * ci[0] for Fi, ci in zip(F, cf)))
            assert (abs(2 * dens - float(lhs_sym.subs(val))) <= 1e-9 * abs(float(lhs_sym.subs(val)))) == ok
