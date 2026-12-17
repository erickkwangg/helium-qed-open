"""R3c (blind checker), run 25: ed_sing.mp_channels, the channels of (p1.p2 - k) F_k at quadrature points (NOTES.md 8bd, step (a)),
against de.py's exact matrices: Int F_i : (p1.p2 - k) F_j over the rule's points equals pi^2 (K - k S)_ij (de.build_mp,
de.build_matrices), with the contractions P[t_a] : P[t_c] of de.CONTRACTIONS evaluated at the points. A wrong sign of M_13 fails."""
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402


def _poly(monos, x1, x2, x):
    return sum(float(v) * x1 ** p * x2 ** q * x ** s for (p, q, s), v in monos.items())


def _quad_matrix(basis, k, quad):
    arrs = ed_sing._arrays(basis)
    kinds, a, b, c, al, be = arrs
    r1q, r2q, rq, wq = quad
    n = len(basis)
    out = np.zeros((n, n))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        x1, x2, x, wt = X1, X2, rq, wq
        g = ed_sing.mp_channels(arrs, x1, x2, x, k)
        ph = ed_sing._phi(a, b, c, al, be, x1, x2, x)["0"]
        ps = ed_sing._phi(b, a, c, be, al, x1, x2, x)["0"]
        C = {key: _poly(m, x1, x2, x) for key, m in de.CONTRACTIONS.items()}
        for i, (ka, _) in enumerate(basis):
            if ka == 1:
                left = [C[(1, cc)] * ph[i] - C[(2, cc)] * ps[i] for cc in (1, 2, 3)]
            else:
                left = [C[(3, cc)] * (ph[i] - ps[i]) for cc in (1, 2, 3)]
            for j in range(n):
                out[i, j] += wt @ sum(left[t] * g[t][j] for t in range(3))
    return out


def _exact(basis, k):
    K = de.build_mp(basis)
    _, S = de.build_matrices(basis, 2)
    n = len(basis)
    return np.array([[float(K[i, j]) - k * float(S[i, j]) for j in range(n)] for i in range(n)]) * math.pi ** 2


def test_mp_channels_against_exact_matrices():
    basis = de.de_set(1, "5/2", "4/5")
    k = 0.0074421307
    got = _quad_matrix(basis, k, ops.rule(nR=16, nq=16, nr=24, q_levels=24))
    want = _exact(basis, k)
    assert np.max(np.abs(want)) > 1e-3
    assert np.max(np.abs(got - want)) <= 1e-9 * np.max(np.abs(want))


def test_wrong_m13_fails(monkeypatch):
    basis = de.de_set(1, "5/2", "4/5")
    k = 0.0074421307
    orig = ed_sing.mp_channels

    def wrong(arrs, x1, x2, x, kk):
        g1, g2, g3 = orig(arrs, x1, x2, x, kk)
        kinds = arrs[0]
        a, b, c, al, be = arrs[1:]
        ph = ed_sing._phi(a, b, c, al, be, x1, x2, x)
        one = (kinds == 1)[:, None]
        return g1, g2, np.where(one, g3 + 2 * (ph["2"] / x2 + ph["r"] / x), g3)
    monkeypatch.setattr(ed_sing, "mp_channels", wrong)
    got = _quad_matrix(basis, k, ops.rule(nR=8, nq=8, nr=12, q_levels=12))
    want = _exact(basis, k)
    assert np.max(np.abs(got - want)) > 1e-4 * np.max(np.abs(want))
