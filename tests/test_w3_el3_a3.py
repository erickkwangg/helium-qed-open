"""W3 run 5: tests of helium/w3/el3_a3.py, the constants G_3, F_3, A_3 of P_L3 as moments of the two sources.
No helium value is formed or compared here (rule A3's rows were not computed in run 5)."""
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))


def test_commutators():
    """(H - E) applied to t, w, d is the commutator form of the docstring, for a generic f and a generic V."""
    import el3_a3
    assert el3_a3.check_commutators() == 0


def test_one_electron_moments():
    """Hydrogen-like 1s from the moment definitions: G_3 = 0, F_3 = Z^2/2, A_3 = -3 Z^4 (run 1's exact values,
    hydrogen_el.constants)."""
    import el3_a3
    import hydrogen_el as hel
    for Zc in (1, 2):
        g3, f3, a3 = el3_a3.one_electron_moments(Zc)
        want = hel.constants(Zc)[3]
        assert sp.simplify(g3 - want["G"]) == 0 and sp.simplify(f3 - want["F"]) == 0
        assert sp.simplify(a3 - want["A"]) == 0 and a3 == -3 * Zc**4


def test_pieces_against_sympy():
    """The numpy forms of t, S, w, u, d, v against SymPy at random points, for a smooth two-electron function that
    is not an eigenfunction: S, u, v must be the commutators [H, .] applied to it, with the Coulomb V."""
    import el3_a3
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    c = (X[:3], X[3:])
    r1, r2 = (sp.sqrt(sum(s**2 for s in c[a])) for a in range(2))
    r = sp.sqrt(sum((p - q)**2 for p, q in zip(*c)))
    f = sp.exp(-sp.Rational(13, 10) * r1 - sp.Rational(7, 10) * r2) * (1 + sp.Rational(2, 5) * r + r1 * r2 / 7)
    Zc = 2
    V = -Zc / r1 - Zc / r2 + 1 / r
    H = lambda g: -sum(sp.diff(g, s, 2) for s in X) / 2 + V * g                        # noqa: E731
    top = lambda i, j: (lambda g: sum(c[a][j] * sp.diff(g, c[a][i]) for a in range(2)))  # noqa: E731
    wop = lambda j: (lambda g: sum(2 * sum(s**2 for s in c[a]) * sp.diff(g, c[a][j])     # noqa: E731
                                   - c[a][j] * sum(s * sp.diff(g, s) for s in c[a]) for a in range(2)))
    dop = lambda j: (lambda g: sum(sp.diff(g, c[a][j]) for a in range(2)))               # noqa: E731
    comm = lambda op: H(op(f)) - op(H(f))                                               # noqa: E731
    exprs = {"t": [[top(i, j)(f) for j in range(3)] for i in range(3)],
             "M": [[comm(top(i, j)) for j in range(3)] for i in range(3)],
             "w": [wop(j)(f) for j in range(3)], "u": [comm(wop(j)) for j in range(3)],
             "d": [dop(j)(f) for j in range(3)], "v": [comm(dop(j)) for j in range(3)]}
    grad = [sp.diff(f, s) for s in X]
    hess = [[sp.diff(f, p, q) for q in X] for p in X]
    fn = sp.lambdify(X, [f, grad, hess, exprs["t"], exprs["M"], exprs["w"], exprs["u"], exprs["d"], exprs["v"]], "numpy")
    rng = np.random.default_rng(5)
    for pt in rng.normal(size=(4, 6)):
        val, g, h, t, M, w, u, d, v = (np.array(a, float) for a in fn(*pt))
        x1, x2 = pt[None, :3], pt[None, 3:]
        got = el3_a3.pieces(np.array([val]), g[None], h[None], x1, x2, *el3_a3.potential_gradients(x1, x2, Zc))
        want = (el3_a3.sym_traceless(t[None]), el3_a3.sym_traceless(M[None]), w[None], u[None], d[None], v[None])
        for a, b in zip(got, want):
            assert np.allclose(a, b, rtol=1e-9, atol=1e-11)
        assert abs(np.einsum("nii->n", got[0])[0]) < 1e-13 and np.allclose(got[1], np.transpose(got[1], (0, 2, 1)))


def test_rule_a3_logic():
    """Rule A3 on synthetic rows: the value and u, and no value for a missing row or a failed guard."""
    import el3_a3

    def rows(a3={6: -49.0, 8: -49.7, 10: -49.76}, g3=0.03, f3=2.1):
        return [{"omega": om, "order": n, "A3": a3[om] + (1e-5 if n == 8 else 0.0), "G3": g3, "F3": f3,
                 "u_d": 1.0, "w_v": 1.0, "norm_rel": 1e-10, "T_minus_exact": 1e-9} for om in (6, 8, 10) for n in (8, 10)]

    out = el3_a3.apply_rule_a3(rows(), 0.03, 2.1)
    assert out["value"] == -49.76 and out["u"] == pytest.approx(2 * 0.06 + 1e-5)
    assert el3_a3.apply_rule_a3(rows()[:-1], 0.03, 2.1)["value"] is None
    assert el3_a3.apply_rule_a3(rows(g3=0.03 + 2e-6), 0.03, 2.1)["why"]["failed guards"] == [(10, 8), (10, 10)]
    assert el3_a3.apply_rule_a3(rows(f3=2.1 + 3e-4), 0.03, 2.1)["value"] is None
    bad = rows()
    bad[0]["norm_rel"] = 2e-8
    assert el3_a3.apply_rule_a3(bad, 0.03, 2.1)["why"]["failed guards"] == [(6, 8)]
