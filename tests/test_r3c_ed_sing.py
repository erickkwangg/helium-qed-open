"""R3c (blind checker), run 11: tests of helium/checks/r3c/ed_sing.py (the elements of E_D's coalescence function, NOTES.md
5v): the contraction weights v_c, the Cartesian gradient form against de.py's exact matrices, Green's identity for chi_y and
chi_z, the source vector against run_ed, and the bordered solve's basic properties."""
import math
import os
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402
from test_r3c_run_ed import _points, _poly  # noqa: E402


def test_v_against_contractions():
    _, _, x1, x2, x = _points()
    C = de.CONTRACTIONS
    v = ed_sing.v_values(x1, x2, x)
    for a, va in zip((1, 2, 3), v):
        want = _poly(C[(a, 1)], x1, x2, x) - _poly(C[(a, 2)], x1, x2, x)
        assert np.allclose(va, want, rtol=1e-11, atol=1e-12)
    w = run_ed.w_values(x1, x2, x)
    # P[M] : P[r r] = (2/3) ds r^2 (used for beta_z)
    assert np.allclose(v[0] + v[1] - v[2], (2 / 3) * (x1 ** 2 - x2 ** 2) * x ** 2, rtol=1e-10, atol=1e-12)
    assert np.allclose(w[0] - w[1], (2 / 3) * (x1 ** 2 - x2 ** 2) * x ** 2, rtol=1e-10, atol=1e-12)


def test_v_keeps_accuracy_where_the_electrons_meet():
    r2v = np.array([0.3, -0.4, 0.8])
    for eps in (1e-3, 1e-6):
        n = np.array([0.6, 0.0, 0.8])
        r1v = r2v + eps * n
        x1, x2, x = (np.array([np.linalg.norm(v)]) for v in (r1v, r2v, r1v - r2v))
        tr = lambda m: m - np.eye(3) * np.trace(m) / 3                         # noqa: E731
        M = tr(np.outer(r1v, r1v) - np.outer(r2v, r2v))
        T1 = tr(np.outer(r1v, r1v))
        assert ed_sing.v_values(x1, x2, x)[0][0] == pytest.approx(np.sum(M * T1), rel=1e-7)


def test_frame_vectors():
    _, _, x1, x2, x = _points()
    r1v, r2v, rv = ed_sing.frame(x1, x2, x)
    assert np.allclose(np.linalg.norm(r1v, axis=1), x1, rtol=1e-13)
    assert np.allclose(np.linalg.norm(r2v, axis=1), x2, rtol=1e-12)
    assert np.allclose(np.linalg.norm(rv, axis=1), x, rtol=1e-13)


def _quad():
    # converged for these functions: 4e-6, 6e-10, 1e-14 relative on (8, 8, 12), (12, 12, 16), (16, 16, 24)
    return ops.rule(nR=12, nq=12, nr=16, q_levels=16)


def test_gradient_form_against_exact_matrices():
    basis = de.de_set(1, "5/2", "4/5")
    E = -2.1
    H, S = de.build_matrices(basis, 2)
    exact = np.array([[float(H[i, j]) - E * float(S[i, j]) for j in range(len(basis))] for i in range(len(basis))]) \
        * math.pi ** 2
    fns = [lambda x1, x2, x, v, kf=kf: ed_sing.basis_field(kf[0], kf[1], x1, x2, x, v) for kf in basis]
    got = ed_sing.k_by_gradient(E, fns, fns, _quad())
    assert np.max(np.abs(got - exact)) <= 1e-8 * np.max(np.abs(exact))


def test_wrong_tensor_derivative_is_rejected():
    basis = de.de_set(0, "5/2", "4/5")[:1]
    E = -2.1
    H, S = de.build_matrices(basis, 2)
    exact = (float(H[0, 0]) - E * float(S[0, 0])) * math.pi ** 2
    orig = ed_sing._tensor_and_grad

    def wrong(kind, r1v, r2v, rv):
        PX, dP = orig(kind, r1v, r2v, rv)
        return PX, 1.1 * dP
    ed_sing._tensor_and_grad = wrong
    try:
        fns = [lambda x1, x2, x, v: ed_sing.basis_field(1, basis[0][1], x1, x2, x, v)]
        got = ed_sing.k_by_gradient(E, fns, fns, _quad())[0, 0]
    finally:
        ed_sing._tensor_and_grad = orig
    assert abs(got - exact) > 1e-3 * abs(exact)


def test_greens_identity_and_source(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    basis = de.de_set(1, "5/2", "4/5")
    q = ops.rule(nR=8, nq=8, nr=14, q_levels=20)
    bv, ay, az, beta_y, beta_z = ed_sing.b_and_a(state, basis, q)
    assert np.allclose(bv, run_ed.b_vector(state, basis, q), rtol=1e-12, atol=1e-15)
    fns = [lambda x1, x2, x, v, kf=kf: ed_sing.basis_field(kf[0], kf[1], x1, x2, x, v) for kf in basis]
    chis = [lambda x1, x2, x, v: ed_sing.chi_fields(state, x1, x2, x, v)[0],
            lambda x1, x2, x, v: ed_sing.chi_fields(state, x1, x2, x, v)[1]]
    grad = ed_sing.k_by_gradient(state["E"], fns, chis, q)
    scale = max(np.max(np.abs(ay)), np.max(np.abs(az)))
    assert np.max(np.abs(grad[:, 0] - ay)) <= 1e-6 * scale
    assert np.max(np.abs(grad[:, 1] - az)) <= 1e-6 * scale
    assert math.isfinite(beta_y) and math.isfinite(beta_z) and beta_y != 0 and beta_z != 0
    al = ed_sing.alpha_matrix(state, q)
    assert al[0, 0] > 0 and al[1, 1] > 0 and al[0, 0] * al[1, 1] > al[0, 1] ** 2     # H - E > 0 on the ³Dᵉ space


def test_trial_solve_equals_a_direct_bordered_solve():
    import flint
    import ed_trial2
    basis = de.de_set(1, "5/2", "4/5")
    H, S = de.build_matrices(basis, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb("-2.17") - flint.arb_mat(H)) * flint.arb.pi() ** 2
    rng = np.random.default_rng(5)
    n = len(basis)
    b, ay, az = rng.normal(size=n), rng.normal(size=n), rng.normal(size=n)
    beta = rng.normal(size=2)
    m = rng.normal(size=(2, 2))
    alpha = 50 * np.eye(2) + m @ m.T
    idx = list(range(n - 2))
    got = ed_trial2.bordered_values(A, idx, [[b, ay, az, beta, alpha]])[0]

    def direct(cols, corner, src):
        K, k = len(idx), cols.shape[1]
        M = flint.arb_mat(K + k, K + k)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = A[i, j]
            for c in range(k):
                M[p, K + c] = M[K + c, p] = flint.arb(repr(float(-cols[i, c])))
        for c in range(k):
            for d in range(k):
                M[K + c, K + d] = flint.arb(repr(float(-corner[c, d])))
        rhs = flint.arb_mat(K + k, 1)
        for p, i in enumerate(idx):
            rhs[p, 0] = flint.arb(repr(float(b[i])))
        for c in range(k):
            rhs[K + c, 0] = flint.arb(repr(float(src[c])))
        sol = M.solve(rhs)
        val = sum((rhs[p, 0] * sol[p, 0] for p in range(K + k)), flint.arb(0))
        return run_ed.WEIGHT * float(val.mid()), [float(sol[K + c, 0].mid()) for c in range(k)]
    v1, c1 = direct((ay + az)[:, None], np.array([[alpha.sum()]]), [beta.sum()])
    v2, c2 = direct(np.stack([ay, az], axis=1), alpha, beta)
    assert got["one"] == pytest.approx(v1, rel=1e-13) and got["one coef"] == pytest.approx(c1[0], rel=1e-12)
    assert got["two"] == pytest.approx(v2, rel=1e-13)
    assert got["two coefs"] == pytest.approx(c2, rel=1e-12)
