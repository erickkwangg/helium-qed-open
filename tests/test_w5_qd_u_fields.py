"""Tests of helium/w5/qd_u_fields.py (W5 run 78): stage D12's u_D at quadrature points, with its gradient, in PT1's
conventions. Fast: values and gradients against D12's 50-digit u (the gradient by central differences of it) on a
model triplet P^o function, with and without w; the frame's xr and r12 give the same as x1 - x2 where both are exact;
the family parts of the gradient are the parts of each slice. One slow test runs PT1's check C for T1(u_D) on a small
basis at two quadrature orders: the Laplacian and kinetic routes agree better as the order rises."""

import sys
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))

import d12_qd_uc as D  # noqa: E402
import el3_p_sym as eps  # noqa: E402
import qd_u_fields as F  # noqa: E402

POINTS = np.array([[0.3, -0.4, 0.5, -0.2, 0.6, 0.1],
                   [0.9, 0.2, -0.3, 0.4, -0.5, 0.7],
                   [0.25, 0.1, -0.35, 0.25 + 3e-4, 0.1 - 5e-4, -0.35 + 2e-4],       # near the coalescence
                   [2e-3, -1e-3, 1.5e-3, 0.5, 0.3, -0.4]])                          # near nucleus 1


@pytest.fixture(scope="module")
def model():
    mp.mp.dps = 40
    f_psi, f_grad = D._model_functions(D.MODELS["F2"])
    psi, grad, hess = [], [], []
    h = mp.mpf("1e-15")
    for q in POINTS:
        qq = [mp.mpf(float(v)) for v in q]
        psi.append([float(v) for v in f_psi(*qq)])
        grad.append([[float(v) for v in row] for row in f_grad(*qq)])
        H = np.zeros((3, 6, 6))
        for p in range(6):
            qp, qm = list(qq), list(qq)
            qp[p] += h
            qm[p] -= h
            gp, gm = f_grad(*qp), f_grad(*qm)
            for k in range(3):
                for m in range(6):
                    H[k, m, p] = float((gp[k][m] - gm[k][m]) / (2 * h))
        hess.append(H)
    return f_psi, f_grad, np.array(psi), np.array(grad), np.array(hess)


@pytest.mark.parametrize("with_w", [True, False])
def test_values_and_gradients_against_d12(model, with_w):
    f_psi, f_grad, psi, grad, hess = model
    u, du = F.u_d_tensor(psi, grad, hess, POINTS[:, :3], POINTS[:, 3:], with_w=with_w)
    assert u.shape == (4, 3, 3, 3) and du.shape == (4, 3, 3, 3, 6)
    mp.mp.dps = 40
    h = mp.mpf("1e-12")
    for m, q in enumerate(POINTS):
        qq = [mp.mpf(float(v)) for v in q]
        _, U = D._tensors(f_psi, f_grad, qq, with_w)
        scale = float(max(abs(v) for v in U.values()))
        assert max(abs(float(U[k]) - u[m][k]) for k in U) < 1e-11 * scale
        for p in range(6):
            qp, qm = list(qq), list(qq)
            qp[p] += h
            qm[p] -= h
            _, Up = D._tensors(f_psi, f_grad, qp, with_w)
            _, Um = D._tensors(f_psi, f_grad, qm, with_w)
            fd = {k: float((Up[k] - Um[k]) / (2 * h)) for k in U}
            gscale = max(max(abs(v) for v in fd.values()), scale)
            assert max(abs(fd[k] - du[m][k + (p,)]) for k in U) < 1e-9 * gscale, (m, p)


def test_u_d_is_traceless_and_symmetric(model):
    _, _, psi, grad, hess = model
    u, du = F.u_d_tensor(psi, grad, hess, POINTS[:, :3], POINTS[:, 3:])
    assert np.max(np.abs(np.einsum("nllk->nk", u))) < 1e-14 * np.max(np.abs(u))
    assert np.max(np.abs(np.einsum("nllkp->nkp", du))) < 1e-13 * np.max(np.abs(du))
    # symmetric in (i, j) up to rounding: the two cross terms are summed in a different order for (i, j), (j, i)
    assert np.max(np.abs(u - u.transpose(0, 2, 1, 3))) < 1e-15 * np.max(np.abs(u))


def test_frame_lengths_give_the_same(model):
    _, _, psi, grad, hess = model
    x1, x2 = POINTS[:, :3], POINTS[:, 3:]
    xr = x1 - x2
    a = np.linalg.norm(xr, axis=1)
    u0, du0 = F.u_d_tensor(psi, grad, hess, x1, x2)
    u1, du1 = F.u_d_tensor(psi, grad, hess, x1, x2, xr, a)
    assert np.array_equal(u0, u1) and np.array_equal(du0, du1)


def test_parts_with_gradient(model):
    _, _, psi, grad, hess = model
    u, du = F.u_d_tensor(psi, grad, hess, POINTS[:, :3], POINTS[:, 3:])
    (t1, dt1), (t2, dt2), (t3, dt3) = F.parts_with_gradient(u, du)
    T1, T2, T3 = eps.parts(u)
    assert np.array_equal(t1, T1) and np.array_equal(t2, T2) and np.array_equal(t3, T3)
    assert dt1.shape == (4, 3, 6) and dt2.shape == (4, 3, 3, 6) and dt3.shape == (4, 3, 3, 3, 6)
    for p in range(6):
        P1, P2, P3 = eps.parts(du[..., p])
        assert np.array_equal(dt1[..., p], P1) and np.array_equal(dt2[..., p], P2) and np.array_equal(dt3[..., p], P3)


@pytest.mark.slow
def test_check_c_on_a_small_basis_improves_with_the_order():
    lo = F.check_c(omega=3, n=4, log=lambda *_: None)
    hi = F.check_c(omega=3, n=6, log=lambda *_: None)
    assert lo["N"] == hi["N"] == 40
    assert lo["checkC_rel"] < 1e-2 and hi["checkC_rel"] < 1e-4                  # PT1's small-basis limit is 1e-2
    assert hi["checkC_rel"] < 0.05 * lo["checkC_rel"]
    assert hi["checkC_rel_without_w"] < 0.05 * lo["checkC_rel_without_w"]
