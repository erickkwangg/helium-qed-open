"""R3c (blind checker), run 12: tests of the damped coalescence function of E_D (helium/checks/r3c/ed_sing.py, NOTES.md 5y):
g(r) chi_D with g = (1 + gamma r)^-k. Without damping the new code equals run 11's; with it, Green's identity (a_k from the
values of chi alone) equals the gradient form (which needs d(g f)/dr = g f_r + g' f), and dropping the g' f term is rejected;
the damping check of derive_ed_coal.py passes."""
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

pytestmark = pytest.mark.slow

DAMPS = [None, (0.5, 2), (1.0, 1)]


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    state = ops.load_state(small_state(tmp_path_factory.mktemp("st")))
    basis = de.de_set(1, "5/2", "4/5")
    q = ops.rule(nR=8, nq=8, nr=14, q_levels=20)
    return state, basis, q


def test_damp_values():
    x = np.array([0.0, 0.5, 2.0])
    g, gp = ed_sing.damp(x, (0.5, 2))
    assert np.allclose(g, (1 + 0.5 * x) ** -2.0, rtol=1e-15)
    h = 1e-6
    num = ((1 + 0.5 * (x + h)) ** -2.0 - (1 + 0.5 * (x - h)) ** -2.0) / (2 * h)
    assert np.allclose(gp, num, rtol=1e-8)
    g0, gp0 = ed_sing.damp(x, None)
    assert np.all(g0 == 1) and np.all(gp0 == 0)


def test_undamped_equals_run_11(setup):
    state, basis, q = setup
    _, ay, az, beta_y, beta_z = ed_sing.b_and_a(state, basis, q)
    ayd, azd, betad = ed_sing.a_beta_damped(state, basis, q, DAMPS)
    assert np.allclose(ayd[0], ay, rtol=1e-12, atol=0) and np.allclose(azd[0], az, rtol=1e-12, atol=0)
    assert betad[0] == pytest.approx([beta_y, beta_z], rel=1e-12)
    al = ed_sing.alpha_matrix(state, q)
    ald = ed_sing.alpha_damped(state, q, DAMPS)
    assert np.allclose(ald[0], al, rtol=1e-12, atol=0)
    for i in (1, 2):           # damping shrinks chi far away: the elements change, and alpha stays positive definite
        assert not np.allclose(ayd[i], ay, rtol=1e-3)
        a = ald[i]
        assert a[0, 0] > 0 and a[1, 1] > 0 and a[0, 0] * a[1, 1] > a[0, 1] ** 2


def _gradient_a(state, basis, q, d, parts_fn):
    fns = [lambda x1, x2, x, v, kf=kf: ed_sing.basis_field(kf[0], kf[1], x1, x2, x, v) for kf in basis]

    def chi(which):
        def f(x1, x2, x, v):
            yp, zp = ed_sing.chi_parts(state, x1, x2, x)
            g, gp = ed_sing.damp(x, d)
            kind, parts = ("rr", yp) if which == 0 else ("M", zp)
            return ed_sing.field([(kind, parts_fn(parts, g, gp))], x1, x2, x, v)
        return f
    return ed_sing.k_by_gradient(state["E"], fns, [chi(0), chi(1)], q)


def test_greens_identity_damped(setup):
    state, basis, q = setup
    ayd, azd, _ = ed_sing.a_beta_damped(state, basis, q, DAMPS)
    for i, d in enumerate(DAMPS[1:], start=1):
        grad = _gradient_a(state, basis, q, d, ed_sing.damped_parts)
        scale = max(np.max(np.abs(ayd[i])), np.max(np.abs(azd[i])))
        assert np.max(np.abs(grad[:, 0] - ayd[i])) <= 1e-6 * scale
        assert np.max(np.abs(grad[:, 1] - azd[i])) <= 1e-6 * scale


def test_missing_derivative_of_g_is_rejected(setup):
    state, basis, q = setup
    d = (1.0, 1)
    ayd, azd, _ = ed_sing.a_beta_damped(state, basis, q, [d])
    wrong = lambda parts, g, gp: tuple(g * v for v in parts)       # noqa: E731  (no g' f term)
    grad = _gradient_a(state, basis, q, d, wrong)
    scale = max(np.max(np.abs(ayd[0])), np.max(np.abs(azd[0])))
    assert np.max(np.abs(grad[:, 0] - ayd[0])) > 1e-4 * scale


def test_sympy_damping_check():
    import derive_ed_coal as dc
    dc.check_damping()
