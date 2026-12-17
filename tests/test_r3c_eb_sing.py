"""R3c (blind checker), run 8: tests of helium/checks/r3c/eb_sing.py (the singular response function chi_s of E_B,
NOTES.md 5k). No E_B value of any real basis is formed.

1. SymPy: for y = B(r1, r2, r)/r the radial terms of (E - H_eff) y give exactly -2B/r^3 at order 1/r^3, which is G_B2.
2. The gradient form k(f, g) by quadrature equals pe.py's exact pi^2 (H - E S) for ordinary P-even functions.
3. Green's identity for the singular function: k(f_k, y_s) equals Int w [(H_eff - E) f_k] y_s.
4. The augmented solve equals the plain solve when the added function is an ordinary basis function, and adding chi_s
   lowers the value on a small basis, as it must.
"""
import os
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import eb_sing  # noqa: E402
import ops  # noqa: E402
import pe  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

pytestmark = pytest.mark.slow     # about 35 s (the Green's-identity test needs a fine rule)


def test_sympy_leading_term_cancels_g_b2():
    r1, r2, r, E = sp.symbols("r1 r2 r E", positive=True)
    B = sp.Function("B")(r1, r2, r)
    y = B / r
    radial = sp.diff(y, r, 2) + 2 * sp.diff(y, r) / r          # the r-part of lap_1 + lap_2 is twice this
    assert sp.simplify(radial - sp.diff(B, r, 2) / r) == 0
    extra = 2 * sp.diff(y, r) / r                                # the term 2 y_r / r of H_eff
    assert sp.simplify(extra - (2 * sp.diff(B, r) / r ** 2 - 2 * B / r ** 3)) == 0
    # (E - H_eff) y = (1/2)(lap_1 + lap_2) y - (V - E) y + y_1/r1 + y_2/r2 + 2 y_r/r: collect the r^-3 part at fixed B
    eps = sp.symbols("eps", positive=True)
    Bc = sp.Symbol("Bc")
    expr = (radial + extra).subs(B, Bc).doit()                  # B constant: only the r-derivatives of 1/r act
    lead = sp.limit(sp.simplify(expr.subs(r, eps) * eps ** 3), eps, 0)
    assert sp.simplify(lead + 2 * Bc) == 0                       # -2 Bc / r^3, the size of G_B2 = -2 B / r^3


@pytest.mark.parametrize("sign", [+1, -1])
def test_gradient_form_matches_exact_matrices(sign):
    import flint
    basis = pe.pe_set(1, "5/2", "4/5", sign) + pe.pe_set(0, "10", "4/5", sign)
    E = -2.17
    H, S = pe.build_matrices(basis, 2, sign)
    q = ops.rule(nR=10, nq=10, nr=20, graded0=16)      # a coarser rule leaves 2e-7 (relative) at the steep pair
    K = eb_sing.k_matrix(basis, sign, E, q)
    flint.ctx.prec = 128
    pi2 = float(flint.arb.pi().mid()) ** 2
    n = len(basis)
    ref = np.array([[pi2 * (float(H[i, j].p) / float(H[i, j].q) - E * float(S[i, j].p) / float(S[i, j].q))
                     for j in range(n)] for i in range(n)])
    assert np.max(np.abs(K - ref)) <= 1e-10 * np.max(np.abs(ref))
    assert np.max(np.abs(K - K.T)) <= 1e-12 * np.max(np.abs(ref))


def test_greens_identity_for_the_singular_function(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    basis = run_ebc.ladder_basis(1, +1)
    q = ops.rule(nR=10, nq=10, nr=20, graded0=16, q_levels=20)
    a_k, alpha, beta, s_k = eb_sing.singular_elements(state, basis, q)
    arrs = eb_sing._basis_arrays(basis)
    r1q, r2q, rq, wq = q
    ref = np.zeros(len(basis))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        y, _, _, _ = eb_sing.ys_values(state, X1, X2, rq)
        w = X1 ** 2 * X2 ** 2 - (X1 ** 2 + X2 ** 2 - rq ** 2) ** 2 / 4
        ref += eb_sing.heff_apply(arrs, +1, state["E"], X1, X2, rq) @ (wq * w * y)
    assert np.max(np.abs(a_k - ref)) <= 1e-8 * np.max(np.abs(ref))
    assert alpha > 0                     # K = H - E is positive definite on the P-even space
    assert np.all(np.isfinite(s_k)) and beta != 0


def test_augmented_solve(tmp_path):
    import flint
    state = ops.load_state(small_state(tmp_path))
    basis = run_ebc.ladder_basis(1, +1)
    E = state["E"]
    q = ops.rule(nR=6, nq=6, nr=10, graded0=10, q_levels=20)
    b = run_ebc.b_vector(state, basis, +1, q, "B")
    H, S = pe.build_matrices(basis, 2, +1)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(repr(E)) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    n = len(basis)
    plain, _ = eb_sing.augmented_solve(A, b, np.zeros(n), 1.0, 0.0, list(range(n)))   # a decoupled, sourceless chi
    sub = list(range(n - 1))
    m = n - 1
    a_m = np.array([-float(A[i, m].mid()) for i in range(n)])
    aug, coef = eb_sing.augmented_solve(A, b, a_m, -float(A[m, m].mid()), b[m], sub)
    assert aug[0] == pytest.approx(plain[0], rel=1e-9)
    a_k, alpha, beta, _ = eb_sing.singular_elements(state, basis, q)
    with_s, coef = eb_sing.augmented_solve(A, b, a_k, alpha, beta, list(range(n)))
    assert with_s[0] < plain[0] < 0
    assert coef != 0


def test_sum_form_equals_b_at_coalescence_and_is_finite_at_the_nucleus(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    x = np.array([0.5, 1.0, 2.0])
    r = np.array([1e-3, 0.3, 0.7])
    B_r = eb_sing.ys_values(state, x, x, r)[0] * r                     # B where r1 = r2
    B_s = eb_sing.ys_values(state, x, x, r, "sum")[0] * r
    assert np.allclose(B_r, B_s, rtol=1e-12, atol=0)
    r1 = np.array([1e-4, 1e-5])
    r2 = np.array([1.0, 1.0])
    y_r = eb_sing.ys_values(state, r1, r2, r2)[0]
    y_s = eb_sing.ys_values(state, r1, r2, r2, "sum")[0]
    assert abs(y_r[1]) > 5 * abs(y_r[0])                                # B/r grows like 1/r1 at the nucleus
    assert abs(y_s[1] - y_s[0]) < 1e-3 * abs(y_s[0])                    # B'/r stays finite there
