"""R3c (blind checker), run 25: de.build_mp (the exact p1.p2 matrix on E_D's 3D-even space, NOTES.md 8az) against an independent
quadrature of the gradient form <F|p1.p2|G> = Int sum_alpha sum_ij d_{1 alpha} F_ij d_{2 alpha} G_ij (p1.p2 = -grad1.grad2, one
integration by parts), with ed_sing's Cartesian fields (whose gradients reproduce de.py's exact H - E S, tests/test_r3c_ed_sing.py).
Symmetry alone (tests/test_r3c_de_mp.py) cannot see a common sign of the four off-diagonal couplings; this test can: flipping
them is rejected. On four functions (both kinds) the gradient quadrature agrees with the exact matrix to 8.6e-7 relative on the
rule (12, 12, 16, 16) and 7.2e-11 on (16, 16, 24, 24) (run 25), so the finer rule is used with the limit 1e-9.
"""
import math
import os
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402
from pe import lin  # noqa: E402


def _mp_by_gradient(basis, quad, chunk=20000):
    r1q, r2q, rq, wq = quad
    n = len(basis)
    out = np.zeros((n, n))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = ed_sing.frame(x1, x2, x)
            fs = [ed_sing.basis_field(k, f, x1, x2, x, vecs) for k, f in basis]
            for i in range(n):
                for j in range(n):
                    g1 = np.einsum("maij,maij->m", fs[i][1][:, :3], fs[j][1][:, 3:])
                    g2 = np.einsum("maij,maij->m", fs[i][1][:, 3:], fs[j][1][:, :3])
                    out[i, j] += wt @ (0.5 * (g1 + g2))
    return out


def _basis():
    full = de.de_set(1, "5/2", "4/5")
    return [full[i] for i in (0, 3, 7, 6)]          # kinds 1, 1, 3, 3


def _quad(fine=True):
    return ops.rule(nR=16, nq=16, nr=24, q_levels=24) if fine else ops.rule(nR=12, nq=12, nr=16, q_levels=16)


def test_mp_matrix_against_gradient_quadrature():
    basis = _basis()
    K = de.build_mp(basis)
    exact = np.array([[float(K[i, j]) for j in range(len(basis))] for i in range(len(basis))]) * math.pi ** 2
    got = _mp_by_gradient(basis, _quad())
    assert np.max(np.abs(exact)) > 1e-3
    assert np.max(np.abs(got - exact)) <= 1e-9 * np.max(np.abs(exact))


def test_flipped_off_diagonal_couplings_are_rejected(monkeypatch):
    basis = _basis()
    orig = de.mp_couplings

    def flipped(prim):
        out = dict(orig(prim))
        for key in ((1, 3), (2, 3), (3, 1), (3, 2)):
            out[key] = lin((-1, out[key]))
        return out
    monkeypatch.setattr(de, "mp_couplings", flipped)
    K = de.build_mp(basis)
    wrong = np.array([[float(K[i, j]) for j in range(len(basis))] for i in range(len(basis))]) * math.pi ** 2
    monkeypatch.setattr(de, "mp_couplings", orig)
    assert max(abs(float(K[i, j] - K[j, i])) for i in range(len(basis)) for j in range(len(basis))) == 0.0
    got = _mp_by_gradient(basis, _quad(fine=False))
    assert np.max(np.abs(got - wrong)) > 1e-4 * np.max(np.abs(got))
