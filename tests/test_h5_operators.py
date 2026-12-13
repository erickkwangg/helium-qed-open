"""Checks of the H5 code: Hessian evaluator, symmetric rule, contact operators, ⟨H_R⟩ = E⁽⁴⁾, and Table 4 identities."""

import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
sys.path.insert(0, str(ROOT / "tests"))
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import table4_ops as T  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from states import solve_state  # noqa: E402
from test_h3_operators import cartesian_psi  # noqa: E402


@pytest.fixture(scope="module", params=["2^3S", "2^3P"])
def state(request):
    return solve_state(request.param, 4, prec=256)


def test_hessian_against_finite_differences(state):
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r12 = 0.7, 1.9, 1.6
    psi, g, H = cartesian_derivatives(ev, state.sym, np.array([r1]), np.array([r2]), np.array([r12]))
    cos = (r1**2 + r2**2 - r12**2) / (2 * r1 * r2)
    X = np.array([0, 0, r1, r2 * math.sqrt(1 - cos**2), 0, r2 * cos])

    def f(Y):
        return cartesian_psi(state, Y[:3], Y[3:])

    h = 1e-4
    num_g = np.zeros((psi.shape[1], 6))
    num_h = np.zeros((psi.shape[1], 6, 6))
    for i in range(6):
        ei = np.zeros(6)
        ei[i] = h
        num_g[:, i] = (f(X + ei) - f(X - ei)) / (2 * h)
        for j in range(6):
            ej = np.zeros(6)
            ej[j] = h
            num_h[:, i, j] = (f(X + ei + ej) - f(X + ei - ej) - f(X - ei + ej) + f(X - ei - ej)) / (4 * h * h)
    assert np.allclose(psi[0], f(X), atol=1e-14)
    assert np.allclose(g[0], num_g, atol=1e-8)
    assert np.allclose(H[0], num_h, atol=1e-6)


def test_symmetric_rule_treats_both_electrons_alike(state):
    ev = qd.Evaluator(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(8)
    rho = np.concatenate([qd.local_quantities(ev, state.sym, r1[s:s + 20000], r2[s:s + 20000], r[s:s + 20000])["rho"]
                          for s in range(0, r1.size, 20000)])
    norm = np.sum(w * rho)
    assert norm == pytest.approx(2 * math.pi**2 * float(state.s.mid()), rel=1e-7)
    a, b = np.sum(w * rho / r1**2) / norm, np.sum(w * rho / r2**2) / norm
    assert a == pytest.approx(b, rel=1e-9)


def test_contact_operators(state):
    """Q1 from the contact quadrature equals the exact Q1; the Kato cusp holds approximately."""
    c = T.contact_operators(state)
    q1 = float(state.Q1().mid())
    assert c["Q1_contact"] == pytest.approx(q1, rel=1e-10)
    assert c["f1_nucleus"] == pytest.approx(-4 * q1, rel=0.05)   # f′(0) ≈ −2Z f(0) at this small basis


def test_h_r_expectation_is_breit_energy():
    """⟨H_R⟩ = E⁽⁴⁾ (PYP21 below eq. 13; PYP16 Table II gives −2.164477972 for 2³S)."""
    from rayleigh import build_components

    st = solve_state("2^3S", 6, prec=256)
    comp = build_components(st.basis, triplet=True)
    b, *_ = so.vectors(st, st.energy.mid(), n=8)
    x = np.array([float(v.mid()) for v in st.x])
    assert float(x @ b) / float(st.s.mid()) == pytest.approx(-2.164477972, abs=5e-5)
    assert comp.S.nrows() == len(st.basis)
