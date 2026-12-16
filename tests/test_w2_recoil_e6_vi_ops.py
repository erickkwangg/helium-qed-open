"""Task R3 (W2), run 16: the new operators that E_vi of the alpha^6 m^2/M correction needs
(helium/w2/recoil_e6_vi.py): Q40 = p1^2 p2^2 P^2 from the Laplacian tables, Q41 and the recoil
term of the Breit Hamiltonian from the Hessian, and delta_M E^(4) on hydrogen. No reference value
of a paper is used here; the answers are exact or come from an independent route.
"""

import itertools
import math
import pathlib
import sys

import flint
import numpy as np
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import quadrature as qd  # noqa: E402
import recoil_e6_vi as r6  # noqa: E402
import w2_formulas as fm  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from solver import Primitive, build_matrices  # noqa: E402
from states import TripletState  # noqa: E402


def _state(with_r12):
    q = flint.fmpq
    if with_r12:
        basis = [Primitive(0, 0, 1, q(2), q(3, 5)), Primitive(1, 0, 2, q(5, 2), q(1)), Primitive(0, 2, 0, q(3), q(7, 5)),
                 Primitive(1, 1, 3, q(2), q(1))]
        x = flint.arb_mat([[1], [flint.arb("-0.4")], [flint.arb("0.25")], [flint.arb("0.1")]])
    else:
        basis = [Primitive(0, 0, 0, q(2), q(3, 5)), Primitive(1, 0, 0, q(5, 2), q(1)), Primitive(0, 2, 0, q(3), q(7, 5))]
        x = flint.arb_mat([[1], [flint.arb("-0.4")], [flint.arb("0.25")]])
    _, S = build_matrices(basis, 2, triplet=True)
    return TripletState("made up", "S", basis, x, S=S, prec=128)


def _points(n=40, seed=5):
    rng = np.random.default_rng(seed)
    r1, r2 = rng.uniform(0.3, 2.0, n), rng.uniform(0.3, 2.0, n)
    cos = rng.uniform(-0.9, 0.9, n)
    return r1, r2, np.sqrt(r1**2 + r2**2 - 2 * r1 * r2 * cos)


def test_laplacian_tables_equal_the_traces_of_the_hessian():
    """lap1 psi and lap2 psi from the coefficient tables against the traces of the Cartesian
    Hessian (H5's code, tested there by finite differences), for a function with powers of r12."""
    st = _state(True)
    r1, r2, r12 = _points()
    v = r6.LaplacianTables(st.float_coefficients())(r1, r2, r12)
    psi, _, hess = cartesian_derivatives(Evaluator2(st.float_coefficients()), "S", r1, r2, r12)
    lap1 = np.einsum("nmii->n", hess[:, :, :3, :3])
    lap2 = np.einsum("nmii->n", hess[:, :, 3:, 3:])
    assert np.allclose(v[:, 0], psi[:, 0], rtol=1e-12, atol=1e-14)
    assert np.allclose(v[:, 1], lap1, rtol=1e-10, atol=1e-12) and np.allclose(v[:, 2], lap2, rtol=1e-10, atol=1e-12)
    assert np.max(np.abs(lap1 - lap2)) > 1e-3          # the two are different functions


def test_derivatives_of_the_laplacians_under_a_common_shift():
    """D_k (lap psi) = (lap psi)_1 r1hat_k + (lap psi)_2 r2hat_k: both electrons moved by the same
    small vector (r12 fixed), central differences of the tables' own Laplacians."""
    st = _state(True)
    ev = r6.LaplacianTables(st.float_coefficients())
    r1, r2, r12 = _points()
    v1, v2, _ = qd.frame(r1, r2, r12)
    v = ev(r1, r2, r12)
    eps = 1e-5
    for e in np.eye(3):
        plus = ev(np.linalg.norm(v1 + eps * e, axis=1), np.linalg.norm(v2 + eps * e, axis=1), r12)
        minus = ev(np.linalg.norm(v1 - eps * e, axis=1), np.linalg.norm(v2 - eps * e, axis=1), r12)
        for col, c1, c2 in ((1, 3, 4), (2, 5, 6)):
            numeric = (plus[:, col] - minus[:, col]) / (2 * eps)
            exact = v[:, c1] * (v1 @ e) / r1 + v[:, c2] * (v2 @ e) / r2
            assert np.allclose(numeric, exact, rtol=2e-6, atol=2e-6 * np.max(np.abs(exact)))
    # the integrand of Q40 is the contraction of these two gradients
    cos12 = np.einsum("ni,ni->n", v1, v2) / (r1 * r2)
    grads = [v[:, c1][:, None] * v1 / r1[:, None] + v[:, c2][:, None] * v2 / r2[:, None] for c1, c2 in ((3, 4), (5, 6))]
    assert np.allclose(np.einsum("ni,ni->n", *grads), r6.laplacian_integrands(v, r1, r2, r12)["Q40"], rtol=1e-11)
    assert np.allclose(cos12, (r1**2 + r2**2 - r12**2) / (2 * r1 * r2))


def test_q41_and_x_contractions_by_explicit_loops():
    """The einsum forms of Q41 and X against plain loops over the Cartesian indices."""
    st = _state(True)
    r1, r2, r12 = _points(6)
    psi, grad, hess = cartesian_derivatives(Evaluator2(st.float_coefficients()), "S", r1, r2, r12)
    out = r6.cartesian_integrands(psi, grad, hess, r1, r2, r12)
    v1, v2, vr = qd.frame(r1, r2, r12)
    for n in range(r1.size):
        H, g = hess[n, 0], grad[n, 0]
        q41 = x = 0.0
        for i, j in itertools.product(range(3), repeat=2):
            kern = ((i == j) + vr[n, i] * vr[n, j] / r12[n] ** 2) / r12[n]
            for k in range(3):
                q41 += (H[i, k] + H[i, 3 + k]) * kern * (H[3 + j, k] + H[3 + j, 3 + k])
            x += g[i] * ((i == j) + v1[n, i] * v1[n, j] / r1[n] ** 2) / r1[n] * (g[j] + g[3 + j])
            x += g[3 + i] * ((i == j) + v2[n, i] * v2[n, j] / r2[n] ** 2) / r2[n] * (g[j] + g[3 + j])
        assert math.isclose(q41, out["Q41"][n], rel_tol=1e-11) and math.isclose(x, out["X"][n], rel_tol=1e-11)


def _closed_forms(state):
    """Q40, Q27, <p1^4 + p2^4> and X of a state without r12, from one-electron radial integrals
    done in SymPy. For products of radial functions u(r1) v(r2) every cross term with a single
    gradient of one electron vanishes, so
        Q40 = sum [I3(u, u') L(v, v') + L(u', u) I3(v', v)],  I3(f, g) = int (lap grad f) . grad g,
    L(f, g) = int f lap g, and the same pattern for the others."""
    r = sp.symbols("r", positive=True)
    terms = []
    for c, f in zip(state.x, state.basis):
        assert f.c == 0
        c = sp.Rational(str(float(c.mid())))
        al, be = sp.Rational(int(f.alpha.p), int(f.alpha.q)), sp.Rational(int(f.beta.p), int(f.beta.q))
        terms += [(c, r**f.a * sp.exp(-al * r), r**f.b * sp.exp(-be * r)), (-c, r**f.b * sp.exp(-be * r), r**f.a * sp.exp(-al * r))]
    integral = lambda e: sp.integrate(sp.expand(4 * sp.pi * r**2 * e), (r, 0, sp.oo))      # noqa: E731
    lap = lambda f: sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r                                # noqa: E731
    N = lambda f, g: integral(f * g)                                                        # noqa: E731
    L = lambda f, g: integral(f * lap(g))                                                   # noqa: E731
    LL = lambda f, g: integral(lap(f) * lap(g))                                             # noqa: E731
    I3 = lambda f, g: integral((sp.diff(f, r, 3) + 2 * sp.diff(f, r, 2) / r - 2 * sp.diff(f, r) / r**2) * sp.diff(g, r))   # noqa: E731
    X1 = lambda f, g: integral(2 * sp.diff(f, r) * sp.diff(g, r) / r)                       # noqa: E731
    tot = dict.fromkeys(("norm", "Q40", "Q27", "P4", "X"), sp.Integer(0))
    for (c1, u1, w1), (c2, u2, w2) in itertools.product(terms, repeat=2):
        tot["norm"] += c1 * c2 * N(u1, u2) * N(w1, w2)
        tot["Q40"] += c1 * c2 * (I3(u1, u2) * L(w1, w2) + L(u2, u1) * I3(w2, w1))
        tot["Q27"] += c1 * c2 * L(u2, u1) * L(w1, w2)
        tot["P4"] += c1 * c2 * (LL(u1, u2) * N(w1, w2) + N(u1, u2) * LL(w1, w2))
        tot["X"] += c1 * c2 * (X1(u1, u2) * N(w1, w2) + N(u1, u2) * X1(w1, w2))
    return {k: float(v / tot["norm"]) for k, v in tot.items() if k != "norm"}


def test_new_operators_against_closed_forms_on_a_state_without_r12():
    """Q40 (six derivatives), Q27 and <p^4> by both routes, and X, by quadrature of order 6
    against closed forms. A wrong sign or a missing term in the Laplacian tables is caught."""
    st = _state(False)
    exact = _closed_forms(st)
    lap, cart = r6.laplacian_pass(st, 6), r6.cartesian_pass(st, 6)
    assert abs(lap["Q40"] / exact["Q40"] - 1) < 3e-6
    assert abs(lap["Q27"] / exact["Q27"] - 1) < 3e-6 and abs(cart["Q27"] / exact["Q27"] - 1) < 3e-6
    assert abs(lap["P4"] / exact["P4"] - 1) < 3e-6 and abs(cart["P4"] / exact["P4"] - 1) < 3e-6
    assert abs(cart["X"] / exact["X"] - 1) < 3e-6
    assert abs(exact["Q40"]) > 1 and abs(lap["Q27"] - cart["Q27"]) < 1e-9 * abs(exact["Q27"])


def test_delta_m_e4_vanishes_on_hydrogen_like_1s():
    """S4 = Z^4 and X4 = -Z^4 on hydrogen-like 1s: the sum is zero, as the two-body formula of
    CODATA 2010 (eq. label eq:relred) says for the coefficient of m/M in the (Z alpha)^4 energy
    of 1s. With the other sign of delta_M H^(4) the sum would be 2 Z^4."""
    s4, x4 = r6.delta_m_e4_hydrogenic_1s()
    assert sp.simplify(s4 - fm.Z**4) == 0 and sp.simplify(x4 + fm.Z**4) == 0
    assert r6.e4_recoil_hydrogen_literature() == 0
    assert sp.simplify(s4 + x4 - r6.e4_recoil_hydrogen_literature()) == 0
