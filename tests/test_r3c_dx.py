"""R3c (blind checker), run 24: tests of the D_X machinery (helium/checks/r3c/dx_rule1.py, dx_store.py; NOTES.md 8av).

(1) dx_rule1.Deriv's analytic derivative equals a central difference of E_X(lambda) = w b(lambda)^T A(lambda)^-1 b(lambda),
    A(lambda) = ((E + lambda k) S - H - lambda K) pi^2, b(lambda) = b + lambda b1, on a tiny P-even basis with the exact
    S, H, K of pe.py and made-up b, b1, E, k (float64 solves for the difference); a wrong sign of K fails.
(2) dx_store.first_order_state builds phi1's state as recoil4.make_state does, keeps phi's norm, and run_ebc.g_values is linear
    in it: g[x + lam x'] = g[x] + lam g[x'] (on the product state of test_r3c_lkm, no helium number).
"""
import os
import sys

import flint
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import dx_rule1  # noqa: E402
import pe  # noqa: E402
import run_ebc  # noqa: E402


def _f(M):
    return np.array([[float(flint.arb(M[i, j]).mid()) for j in range(M.ncols())] for i in range(M.nrows())])


@pytest.mark.parametrize("sign", [+1, -1])
def test_derivative_against_central_difference(sign):
    basis = run_ebc.ladder_basis(2, sign, ())[:7]
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    H, S = pe.build_matrices(basis, 2, sign)
    K = pe.build_mp(basis, sign)
    w = 2.0 / 3.0
    der = dx_rule1.Deriv(prims, sign, w, mats=(H, S, K))
    Hf, Sf, Kf = _f(H), _f(S), _f(K)
    E, k = -2.1752293782, 0.0074421318
    rng = np.random.default_rng(7)
    b, b1 = rng.standard_normal(len(basis)), rng.standard_normal(len(basis))
    idx = list(range(len(basis)))
    D = der.solve(repr(E), repr(k), idx, [(b, b1)])[0]

    def EX(lam, Kuse):
        A = ((E + lam * k) * Sf - Hf - lam * Kuse) * np.pi ** 2
        bl = b + lam * b1
        return w * bl @ np.linalg.solve(A, bl)
    h = 1e-5
    fd = (EX(h, Kf) - EX(-h, Kf)) / (2 * h)
    assert D == pytest.approx(fd, rel=1e-6)
    fd_wrong = (EX(h, -Kf) - EX(-h, -Kf)) / (2 * h)
    assert abs(D - fd_wrong) > 1e-3 * abs(D)


def test_first_order_state_plumbing():
    import lk_he
    import mpol
    import ops
    import recoil4
    import dx_store
    from solver import hylleraas_set
    prims = hylleraas_set(2, "2", "1", True)
    x = [1 if (f.a, f.b, f.c) == (0, 0, 0) else (-1 if (f.a, f.b, f.c) == (0, 1, 0) else 0) for f in prims]
    H, S, _ = recoil4.build_HST(prims, 2, triplet=True, repulsion=False)
    P = mpol.build_P(prims, triplet=True)
    flint.ctx.prec = 256
    xa = flint.arb_mat([[v] for v in x])
    E, res = recoil4.responses(H, S, [P], xa, prec=256)
    xp = [lk_he.fq(res[0][1][i, 0].mid().str(60, radius=False)) for i in range(len(prims))]
    plist = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in prims]
    base = recoil4.make_state(plist, [float(v) for v in x], 2)
    base.update({"prims": plist, "omega": 2, "norm": 3.7, "x": np.array([float(v) for v in x]), "E": float(E.mid())})
    s1, pm, _ = dx_store.first_order_state(None, cache=(prims, x, xp, E, res[0][0]), state=base)
    ref = recoil4.make_state(plist, [float(v) for v in xp], 2)
    for (a1, b1, C1), (a2, b2, C2) in zip(sorted(s1["groups"], key=lambda t: (t[0], t[1])),
                                          sorted(ref["groups"], key=lambda t: (t[0], t[1]))):
        assert (a1, b1) == (a2, b2) and np.array_equal(C1, C2)
    assert s1["norm"] == 3.7
    assert abs(float(pm) - float(res[0][0].mid())) < 1e-12
    shifted = recoil4.make_state(plist, [float(v) + 0.01 * float(u) for v, u in zip(x, xp)], 2)
    shifted["norm"] = 3.7
    r1, r2, r = np.array([0.4, 1.3]), np.array([0.9, 0.2]), np.array([0.7, 1.2])
    for which in ("B", "C"):
        g0 = run_ebc.g_values(base, r1, r2, r, which)
        g1 = run_ebc.g_values(s1, r1, r2, r, which)
        gs = run_ebc.g_values(shifted, r1, r2, r, which)
        assert np.allclose(gs, g0 + 0.01 * g1, rtol=1e-12, atol=1e-14)
        assert np.max(np.abs(g1)) > 1e-6
    _ = ops
