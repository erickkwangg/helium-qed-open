"""W3b run 1 (exploratory): tests of helium/w3/sym_p.py, the exact matrices on exchange-symmetric odd P
functions Phi+_m = r1_m phi + r2_m phi~ (the first brick of W3b's items 1 and 2). No published number is used:
the references are a quadrature of the Cartesian functions, pstate.py's own builder, and our own E(2^3P)."""
import math
import pathlib
import sys
from fractions import Fraction

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import quadrature as qd  # noqa: E402
import sym_p  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402


def small_basis():
    """Every kind of function: both orders of an exponent pair, equal exponents, powers of r12."""
    return pstate_set(1, "5/2", "4/5") + pstate_set(1, "4/5", "5/2") + pstate_set(1, "2", "2")


def _f(x):
    return float(x.p) / float(x.q)


def quadrature_matrices(basis, sign, n=4):
    """S, V (1/r1 + 1/r2) and W (1/r12) on Phi_m = r1_m phi + sign r2_m phi~ by quadrature of the Cartesian
    functions in the body frame, summed over m and divided by 3 and by the dropped factor 2 pi^2."""
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    v1, v2, _ = qd.frame(r1, r2, r)
    cols = []
    for f in basis:
        al, be = _f(f.alpha), _f(f.beta)
        phi = r1**f.a * r2**f.b * r**f.c * np.exp(-al * r1 - be * r2)
        phit = r2**f.a * r1**f.b * r**f.c * np.exp(-al * r2 - be * r1)
        cols.append(v1 * phi[:, None] + sign * v2 * phit[:, None])
    F = np.stack(cols, axis=0)                                  # (N, n, 3)
    scale = 1 / (3 * 2 * math.pi**2)
    out = []
    for weight in (w, w * (1 / r1 + 1 / r2), w / r):
        out.append(np.einsum("ani,bni,n->ab", F, F, weight) * scale)
    return out


def _to_float(M):
    return np.array([[_f(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])


@pytest.mark.parametrize("sign", [1, -1])
def test_overlap_and_potentials_against_a_quadrature_of_the_cartesian_functions(sign):
    basis = small_basis()
    S, T, V, W = sym_p.components_p_signed(basis, sign)
    for exact, quad in zip((S, V, W), quadrature_matrices(basis, sign)):
        e = _to_float(exact)
        scale = np.sqrt(np.outer(np.diag(e), np.diag(e)))
        # order 4 gives these to 1.1e-4 (S, W) and 3.2e-4 (V); the two signs differ by up to 17 % of an entry
        assert np.max(np.abs(e - quad) / scale) < 1e-3


def test_sign_minus_is_pstates_builder_and_workers_do_not_matter():
    basis = small_basis()
    ref = build_components_p(basis)
    minus = sym_p.components_p_signed(basis, -1)
    plus1, plus2 = sym_p.components_p_plus(basis), sym_p.components_p_plus(basis, workers=2)
    n = len(basis)
    for k in range(4):
        assert all(minus[k][i, j] == ref[k][i, j] for i in range(n) for j in range(n))
        assert all(plus1[k][i, j] == plus2[k][i, j] for i in range(n) for j in range(n))
        assert all(plus1[k][i, j] == plus1[k][j, i] for i in range(n) for j in range(n))
    # direct = (plus + minus)/2 and exchange = (plus - minus)/2 are both non-trivial
    assert any(plus1[0][i, j] != minus[0][i, j] for i in range(n) for j in range(n))
    with pytest.raises(ValueError):
        sym_p.components_p_signed(basis, 0)


def test_lowest_symmetric_p_level_is_bound_and_above_the_triplet():
    """H = T - 2 V + W on the symmetric functions of a small double basis: the lowest eigenvalue falls as the
    basis grows (variational), lies below the He+(1s) threshold -2 and above our own E(2^3P)."""
    import json
    e3p = min(float(r["E"]) for r in json.loads(
        (ROOT / "helium/checks/h5/results_h5_23P.json").read_text())["runs"])
    energies = []
    for omega in (2, 3):
        basis = pstate_set(omega, "3/5", "2") + pstate_set(omega, "2", "3/5")
        S, T, V, W = sym_p.components_p_plus(basis)
        E, _ = lowest_eigenvalue(T - 2 * V + W, S, Fraction(-212, 100))
        energies.append(float(E.mid()))
    assert energies[1] < energies[0] < -2.0
    assert energies[1] > e3p


# ---------------------------------------------------------------------------------------------------------
# the source vectors with signs

@pytest.fixture(scope="module")
def small_case():
    import el2_helium as el2
    from states import solve_state
    st = solve_state("2^3S", 4)
    basis = pstate_set(2, "5/2", "4/5") + pstate_set(1, "4/5", "5/2") + pstate_set(1, "40", "4/5")
    rule = el2.steep_rule(3, [0.02])         # exactness tests: the sums need not be converged integrals
    return st, basis, rule


def test_signed_sources_are_el2_leans_in_its_case_and_vanish_by_antisymmetry(small_case):
    import el2_lean
    st, basis, rule = small_case
    ref = el2_lean.lean_source_vectors(st, basis, rule)
    new = sym_p.source_vectors_signed(st, basis, rule, -1, 1)
    for k in ("a", "b", "a_p3", "a_K"):
        assert np.max(np.abs(new[k] - ref[k])) <= 1e-13 * np.max(np.abs(ref[k])), k
    # an antisymmetric psi: <Phi+|(d_1 + d_2) psi> = 0 and <Phi-|(d_1 - d_2) psi> = 0 (relabel the electrons);
    # the rule is symmetric in the electrons, so they vanish to rounding
    live = sym_p.source_vectors_signed(st, basis, rule, 1, -1)
    for sigma, tau in ((1, 1), (-1, -1)):
        dead = sym_p.source_vectors_signed(st, basis, rule, sigma, tau)
        for k in ("b", "a_p3", "a_K"):
            assert np.max(np.abs(dead[k])) <= 1e-12 * np.max(np.abs(live[k])), (sigma, tau, k)
    with pytest.raises(ValueError):
        sym_p.source_vectors_signed(st, basis, rule, 2, 1)
    # two workers: the same sums in another order
    pooled = sym_p.source_vectors_signed(st, basis, rule, 1, -1, workers=2)
    for k in ("a", "b", "a_p3", "a_K"):
        assert np.max(np.abs(pooled[k] - live[k])) <= 1e-12 * np.max(np.abs(live[k])), k


def test_symmetric_case_against_the_cartesian_functions_point_by_point(small_case):
    """(sigma, tau) = (+1, -1) on a subset of the points away from the singular lines, against sums built from
    the Cartesian functions: Phi+ = r1 phi + r2 phi~ itself for b and a_K, and its two divergences by central
    differences for a_p3. A second code path for the signs and for the divergence forms."""
    from el2_helium import _k_apply
    from hessian import Evaluator2, cartesian_derivatives
    st, basis, rule = small_case
    r1, r2, r, w = rule[:4]
    rng = np.random.default_rng(7)
    idx = rng.choice(np.flatnonzero((r1 > 0.05) & (r2 > 0.05) & (r > 0.05) & (r1 < 6) & (r2 < 6)), 4000, replace=False)
    sub = (r1[idx], r2[idx], r[idx], w[idx])
    lean = sym_p.source_vectors_signed(st, basis, sub, 1, -1)
    a1, a2, a12, ww = sub
    _, grad, hess = cartesian_derivatives(Evaluator2(st.float_coefficients()), "S", a1, a2, a12)
    g = grad[:, 0, :3] - grad[:, 0, 3:]
    kg = _k_apply(g, a1, a2, a12)
    lap1 = np.einsum("nii->n", hess[:, 0, :3, :3])
    lap2 = np.einsum("nii->n", hess[:, 0, 3:, 3:])
    x1, x2, _ = qd.frame(a1, a2, a12)

    def big_phi(f, y1, y2):
        """Phi+ (n, 3) at Cartesian positions y1, y2 (n, 3)."""
        s1, s2 = np.linalg.norm(y1, axis=1), np.linalg.norm(y2, axis=1)
        s12 = np.linalg.norm(y1 - y2, axis=1)
        al, be = _f(f.alpha), _f(f.beta)
        phi = s1**f.a * s2**f.b * s12**f.c * np.exp(-al * s1 - be * s2)
        phit = s2**f.a * s1**f.b * s12**f.c * np.exp(-al * s2 - be * s1)
        return y1 * phi[:, None] + y2 * phit[:, None]

    h = 1e-5
    scale = 1 / (3 * 2 * math.pi**2)
    b, ak, ap3 = [], [], []
    for f in basis:
        F = big_phi(f, x1, x2)
        div1 = div2 = 0.0
        for i in range(3):
            e = np.zeros(3)
            e[i] = h
            div1 = div1 + (big_phi(f, x1 + e, x2)[:, i] - big_phi(f, x1 - e, x2)[:, i]) / (2 * h)
            div2 = div2 + (big_phi(f, x1, x2 + e)[:, i] - big_phi(f, x1, x2 - e)[:, i]) / (2 * h)
        b.append(np.sum(ww * np.einsum("ni,ni->n", F, g)) * scale)
        ak.append(0.5 * np.sum(ww * np.einsum("ni,ni->n", F, kg)) * scale)          # D_K^- = +(1/2) K d^-
        ap3.append(-0.5 * np.sum(ww * (div1 * lap1 - div2 * lap2)) * scale)         # (1/2)(d_1 lap_1 - d_2 lap_2), by parts
    for name, mine in (("b", b), ("a_K", ak), ("a_p3", ap3)):
        mine = np.array(mine)
        tol = 1e-11 if name != "a_p3" else 1e-6
        assert np.max(np.abs(mine - lean[name])) <= tol * np.max(np.abs(lean[name])), name
    assert np.max(np.abs(lean["a"] - lean["a_p3"] - lean["a_K"])) <= 1e-15 * np.max(np.abs(lean["a"]))


@pytest.mark.slow
def test_divergence_forms_with_a_symbolic_sign():
    """SymPy (about a minute): the two divergences of r1 phi + sigma r2 phi~ are the forms combine_signed uses."""
    import sympy as sp
    assert [sp.simplify(e) for e in sym_p.divergence_forms_signed()] == [0, 0]


@pytest.mark.slow
def test_a_small_row_on_the_symmetric_functions_obeys_its_sum_rules():
    """End to end (about a minute): the matrices on Phi+, the vectors with (sigma, tau) = (+1, -1) and the
    spectrum give the four sums of the state alone: Thomas-Reiche-Kuhn 2, <|d^- psi|^2>, the K closure
    -(A_cross - A_direct) and the K strength -(D_cross - D_direct). Sizes seen on this basis: -2.4e-3, -8.9e-5,
    -2.4e-4, -2.0e-2 (a ladder to 80 only). The lowest level is the 2^1P-like one, 0.05 hartree above 2^3S."""
    import el2_helium as el2
    import el2_pl2
    from states import solve_state
    st = solve_state("2^3S", 4)
    ladder = ["5"] + el2_pl2.LADDER[:4]
    basis = el2_pl2.family_basis(3, ladder, 1, 1, ("4/5", "5/2"), False)
    row = sym_p.minus_row(st, basis, el2.steep_rule(6, el2_pl2.steep_radii(ladder, 64.0)), workers=2)
    tgt = sym_p.minus_targets(st, 6)
    for k, tol in (("trk", 5e-3), ("sum_w", 5e-4), ("closure_K", 1e-3), ("D_K", 5e-2)):
        assert abs(row[k] / tgt[k] - 1) <= tol, k
        assert abs(row[k]) <= abs(tgt[k])                      # a truncated basis approaches each from below
    assert 0.04 < row["omega_min"] < 0.07
    # checks 1 and 2 of el2_pl2.py, now possible on the symmetric functions: the quadrature b against the exact b
    assert row["check1"] < 1e-4 and row["check2"] < 1e-4 and row["check3"] < 1e-7


# ---------------------------------------------------------------------------------------------------------
# the exact vector b for either sign

def test_signed_gradient_kernel_is_bethe_logs_for_the_total_gradient(small_case):
    import bethe_log
    import parallel_build
    st, basis, _ = small_case
    assert sorted(map(str, sym_p.gradient_terms_signed(1))) == sorted(map(str, bethe_log.gradient_terms()))
    G1, G0 = sym_p.gradient_matrix_signed(basis, st.basis, 1), parallel_build.gradient_matrix(basis, st.basis)
    assert all(G1[i, j] == G0[i, j] for i in range(G1.nrows()) for j in range(G1.ncols()))
    # the relative gradient: the r12 terms of the two electrons add, so the kernel gains terms in r12^-2
    assert sorted({term[3] for term in sym_p.gradient_terms_signed(-1)}) == [-2, 0, 2]
    G2 = sym_p.gradient_matrix_signed(basis, st.basis, -1, workers=2)
    Gm = sym_p.gradient_matrix_signed(basis, st.basis, -1)
    assert all(G2[i, j] == Gm[i, j] for i in range(Gm.nrows()) for j in range(Gm.ncols()))
    with pytest.raises(ValueError):
        sym_p.gradient_matrix_signed(basis, st.basis, 0)


@pytest.mark.slow
def test_exact_relative_gradient_vector_against_the_quadrature(small_case):
    """<Phi+|(d_1 - d_2) psi>: exact rational integrals against the quadrature of source_vectors_signed, two code
    paths that share only the state. Seen: 1.2e-6 at order 6 and 9.3e-9 at order 8 (about 20 s together)."""
    import el2_helium as el2
    st, basis, _ = small_case
    bx = sym_p.gradient_vector_signed(basis, st.basis, st.x, -1)
    bxf = np.array([float(bx[i, 0].mid()) for i in range(len(basis))])
    errs = []
    for n in (6, 8):
        v = sym_p.source_vectors_signed(st, basis, el2.steep_rule(n, [0.01, 0.02, 0.05]), 1, -1, workers=2)
        errs.append(float(np.max(np.abs(v["b"] - bxf)) / np.max(np.abs(bxf))))
    assert errs[0] < 5e-6 and errs[1] < 5e-8 and errs[1] < errs[0]
