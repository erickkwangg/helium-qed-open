"""R3c (blind checker), run 25: ed_sing.mp_channels, the channels of (p1.p2 - k) F_k at quadrature points (NOTES.md 8bd, step (a)),
against de.py's exact matrices: Int F_i : (p1.p2 - k) F_j over the rule's points equals pi^2 (K - k S)_ij (de.build_mp,
de.build_matrices), with the contractions P[t_a] : P[t_c] of de.CONTRACTIONS evaluated at the points. A wrong sign of M_13 fails.
Step (b): ed_sing.mp_cross (Green's identity with these channels) equals the gradient form ed_sing.mp_density for the
coalescence functions chi_y, chi_z of a small state; mp_family equals the gradient form; mp_density on plain functions
equals the exact pi^2 (K - k S)."""
import math
import os
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow          # about 70 s in all (run 25)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402


def _poly(monos, x1, x2, x):
    return sum(float(v) * x1 ** p * x2 ** q * x ** s for (p, q, s), v in monos.items())


# W3 run 13 (2026-12-22), a repair of the full test run, not a change of what is tested: the sums over the
# quadrature points are taken in blocks. With all 3 194 880 points of the rule (16, 16, 24, 24) at once, the
# fields of the eight functions took more than 9 GB (measured on a 16 GB runner), and the CI machine of this
# file's shard was shut down three times in eight runs while or just after this file ran.
CHUNK = 200_000


def _quad_matrix(basis, k, quad):
    arrs = ed_sing._arrays(basis)
    kinds, a, b, c, al, be = arrs
    r1q, r2q, rq, wq = quad
    n = len(basis)
    out = np.zeros((n, n))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, rq.size, CHUNK):
            sl = slice(s, s + CHUNK)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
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


def test_mp_cross_greens_identity_and_family(tmp_path):
    """Step (b): <F_k|p1.p2 - k|chi> by Green's identity (mp_channels) equals the gradient form with ed_sing's fields, for the
    coalescence functions chi_y, chi_z of a small state (as tests/test_r3c_ed_sing.py checks a_k for H - E); mp_family's diagonal
    block equals the gradient form of the same fields; mp_density on plain functions equals the exact pi^2 (K - k S)."""
    import math as _m
    from test_r3c_ebc_ladder import small_state
    st = ops.load_state(small_state(tmp_path))
    basis = de.de_set(1, "5/2", "4/5")
    k = 0.0074421307
    q = ops.rule(nR=8, nq=8, nr=14, q_levels=20)
    my, mz = ed_sing.mp_cross(st, basis, q, [None], k)
    r1q, r2q, rq, wq = q
    grad = np.zeros((len(basis), 2))
    fam = np.zeros((2, 2))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        vecs = ed_sing.frame(X1, X2, rq)
        Fy, Fz = ed_sing.chi_fields(st, X1, X2, rq, vecs)
        for i, (kd, f) in enumerate(basis):
            B = ed_sing.basis_field(kd, f, X1, X2, rq, vecs)
            grad[i, 0] += wq @ ed_sing.mp_density(B, Fy, k)
            grad[i, 1] += wq @ ed_sing.mp_density(B, Fz, k)
        fam[0, 0] += wq @ ed_sing.mp_density(Fy, Fy, k)
        fam[0, 1] += wq @ ed_sing.mp_density(Fy, Fz, k)
        fam[1, 1] += wq @ ed_sing.mp_density(Fz, Fz, k)
    scale = max(np.max(np.abs(my)), np.max(np.abs(mz)))
    assert scale > 1e-6
    # run 25: the two forms differ by 9.1e-8 (chi_y) and 1.4e-6 (chi_z) relative on this rule, 1.7e-10 and 2.8e-9 on
    # (10, 10, 18, 26), 1.9e-13 and 5.2e-12 on (12, 12, 22, 32): quadrature error; the limit 1e-5 keeps the test fast
    assert np.max(np.abs(grad[:, 0] - my[0])) <= 1e-5 * scale
    assert np.max(np.abs(grad[:, 1] - mz[0])) <= 1e-5 * scale
    got = ed_sing.mp_family(st, q, [None], k)
    fam[1, 0] = fam[0, 1]
    assert np.allclose(got, fam, rtol=1e-12, atol=1e-15)
    sub = [basis[i] for i in (0, 3, 7, 6)]
    qf = ops.rule(nR=16, nq=16, nr=24, q_levels=24)
    plain = np.zeros((4, 4))
    for X1, X2 in ((qf[0], qf[1]), (qf[1], qf[0])):
        for s in range(0, qf[2].size, CHUNK):                  # in blocks, as in _quad_matrix
            sl = slice(s, s + CHUNK)
            vecs = ed_sing.frame(X1[sl], X2[sl], qf[2][sl])
            fs = [ed_sing.basis_field(kd, f, X1[sl], X2[sl], qf[2][sl], vecs) for kd, f in sub]
            for i in range(4):
                for j in range(4):
                    plain[i, j] += qf[3][sl] @ ed_sing.mp_density(fs[i], fs[j], k)
    want = _exact(sub, k)
    assert np.max(np.abs(plain - want)) <= 1e-9 * np.max(np.abs(want))
    _ = _m
