"""Task R3 (W2), run 17: tests of the new pieces behind E_iv of the alpha^6 m^2/M correction
(helium/w2/recoil_e6_iv.py): the exact matrix of p1.p2 on the 3D^e basis, p1.p2 acting on a tensor
function, and the transformed sum for H + t T + kappa p1.p2. Known answers and independent routes."""

import math
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import de_states as de  # noqa: E402
import ed_second_order as ed  # noqa: E402
import recoil_e6_iv as riv  # noqa: E402
import spin_second_order as sso  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import _r1, _r2, _r12  # noqa: E402
from solver import Primitive  # noqa: E402


def _prim(a, b, c, alpha, beta):
    return Primitive(a, b, c, to_fmpq(alpha), to_fmpq(beta))


def _expr(terms):
    return sum((coeff * _r1**p * _r2**q * _r12**s * ed._Q**m for coeff, p, q, s, m in terms), sp.Integer(0))


def test_the_copied_operator_code_reproduces_run7s_kinetic_energy():
    """generic_operator('kinetic') is ed_second_order.generic_kinetic, coefficient by coefficient."""
    mine, theirs = riv.generic_operator("kinetic"), ed.generic_kinetic()
    assert set(mine) == set(theirs)
    for key in theirs:
        assert set(mine[key]) == set(theirs[key])
        for counts in theirs[key]:
            assert sp.cancel(mine[key][counts] - theirs[key][counts]) == 0


def test_u_and_the_kinetic_terms_are_run7s():
    """This file's u is run 7's stored u, and K u + V u is run 7's stored g0, exactly."""
    stored, terms, u = ed.scalar_terms(), riv.scalar_terms(), riv.u_components()
    potential = -ed.Z / _r1 - ed.Z / _r2 + 1 / _r12
    for i in range(3):
        assert sp.expand(_expr(stored["u"][i]) - u[i]) == 0
        assert sp.expand(_expr(terms["k0"][i]) + potential * u[i] - _expr(stored["g0"][i])) == 0


def test_stored_terms_equal_a_fresh_derivation():
    stored = riv.scalar_terms()
    fresh = {key: [tuple(ed._pad(t) for t in rows) for rows in comps] for key, comps in riv.derive_terms().items()}
    assert set(fresh) == {"k0", "m0"}
    for key in fresh:
        for a, b in zip(stored[key], fresh[key]):
            assert len(a) == len(b)
            for (ca, *pa), (cb, *pb) in zip(a, b):
                assert list(pa) == list(pb) and sp.expand(ca - cb) == 0


BASIS = [("11", _prim(0, 1, 1, "13/10", "9/10")), ("12", _prim(1, 0, 2, "11/10", "7/5")),
         ("11", _prim(1, 1, 0, "6/5", "6/5")), ("12", _prim(0, 2, 1, "3/2", "1")),
         ("11", _prim(2, 0, 3, "5/2", "4/5")), ("12", _prim(0, 1, 0, 4, 4))]


def test_two_forms_of_the_kernel_give_the_same_matrix():
    """int grad1 F . grad2 G = int grad2 F . grad1 G for every pair, exactly (functions with powers of
    r12 up to 3); and the four other matrices are those of de_states. Two functions of BASIS have
    no r12 (numbers 2 and 5): each has no element with itself (the selection rule of the next
    test); every other element is not zero."""
    mats = {form: riv.build_components_de_mp(BASIS, form=form) for form in ("12", "21", "sym")}
    old = de.build_components_de(BASIS)
    n = len(BASIS)
    zeros = []
    for i in range(n):
        for j in range(n):
            assert mats["12"][4][i, j] == mats["21"][4][i, j] == mats["sym"][4][i, j]
            if mats["sym"][4][i, j] == 0:
                zeros.append((i, j))
            for k in range(4):
                assert mats["sym"][k][i, j] == old[k][i, j]
    assert zeros == [(2, 2), (5, 5)]


def test_no_element_between_two_functions_of_one_type_without_r12():
    """A momentum connects l to l +- 1. Without r12, kinds 11 and 22 are s.d products and kind 12 is a
    p.p product, so p1.p2 has no element between two functions of the same type: exact zeros."""
    mixed = riv.MixedElements(de._DeElements(6))
    prims = [_prim(0, 0, 0, "2/3", 2), _prim(1, 2, 0, "13/10", "9/10"), _prim(2, 1, 0, 1, "7/5"), _prim(0, 3, 0, "5/2", "4/5")]
    for f in prims:
        for g in prims:
            for X, Y in (("11", "11"), ("11", "22"), ("22", "11"), ("22", "22"), ("12", "12")):
                assert mixed.pair(X, f, Y, g) == 0


def _double_factorial(n):
    return sp.Integer(1) if n <= 0 else n * _double_factorial(n - 2)


def _six_dimensional(integrand, x1, x2, R1, R2, e1, e2):
    """int d^3r1 d^3r2 of a polynomial in the Cartesian components (Laurent in R1, R2) times
    exp(-e1 R1 - e2 R2): angular averages of monomials and factorials, term by term."""
    total = sp.Integer(0)
    poly = sp.Poly(sp.expand(integrand * R1**8 * R2**8), *x1, *x2, R1, R2)
    for monom, coeff in poly.terms():
        i1, i2, (p, q) = monom[0:3], monom[3:6], monom[6:8]
        if any(k % 2 for k in i1 + i2):
            continue
        value = coeff
        for idx, power, e in ((i1, p - 8, e1), (i2, q - 8, e2)):
            n = sum(idx)
            angular = 4 * sp.pi * sp.prod([_double_factorial(k - 1) for k in idx]) / _double_factorial(n + 1)
            radial = sp.factorial(n + power + 2) / e ** (n + power + 3)
            value *= angular * radial
        total += value
    return sp.nsimplify(total / sp.pi**2)


def test_an_sd_pp_element_against_a_six_dimensional_integral():
    """One element between an s.d function (kind 11) and a p.p function (kind 12) without r12: the
    exact kernel against int grad1 F . grad2 G done term by term in Cartesian components (angular
    averages of monomials, radial factorials). The ratio to an overlap fixes the normalization."""
    x1, x2 = sp.symbols("x1 y1 z1", real=True), sp.symbols("x2 y2 z2", real=True)
    R1, R2 = sp.symbols("R1 R2", positive=True)
    v1, v2 = sp.Matrix(x1), sp.Matrix(x2)

    def tens(u, v):
        return (u * v.T + v * u.T) / 2 - sp.eye(3) * u.dot(v) / 3

    f, g = _prim(1, 0, 0, "13/10", "9/10"), _prim(0, 1, 0, "11/10", "7/5")
    TF, TG = tens(v1, v1), tens(v1, v2)

    def grad(T, prim, electron, k):
        """d(T phi)/phi for phi = R1^a R2^b exp(-alpha R1 - beta R2)."""
        a, b = prim.a, prim.b
        al, be = sp.Rational(str(prim.alpha)), sp.Rational(str(prim.beta))
        if electron == 1:
            return sp.diff(T, x1[k]) + T * (a / R1 - al) * x1[k] / R1
        return sp.diff(T, x2[k]) + T * (b / R2 - be) * x2[k] / R2

    mixed = sum(grad(TF[i, j], f, 1, k) * grad(TG[i, j], g, 2, k) for i in range(3) for j in range(3) for k in range(3))
    overlap = sum(TF[i, j] ** 2 for i in range(3) for j in range(3))
    e1 = sp.Rational(str(f.alpha)) + sp.Rational(str(g.alpha))
    e2 = sp.Rational(str(f.beta)) + sp.Rational(str(g.beta))
    brute_mixed = _six_dimensional(mixed * R1 ** (f.a + g.a) * R2 ** (f.b + g.b), x1, x2, R1, R2, e1, e2)
    brute_overlap = _six_dimensional(overlap * R1 ** (2 * f.a) * R2 ** (2 * f.b), x1, x2, R1, R2,
                                     2 * sp.Rational(str(f.alpha)), 2 * sp.Rational(str(f.beta)))
    elements = de._DeElements(6)
    exact_mixed = riv.MixedElements(elements).pair("11", f, "12", g)
    exact_overlap = elements.pair("11", f, "11", f)[0]
    assert brute_mixed != 0
    assert sp.Rational(int(exact_mixed.p), int(exact_mixed.q)) / sp.Rational(int(exact_overlap.p), int(exact_overlap.q)) \
        == brute_mixed / brute_overlap


def _terms_on(kind, which):
    u = [sp.Integer(c) for c in ed.TO_ADAPTED[kind]]
    return [tuple(ed._pad(t) for t in de.laurent_terms(v, extra=(ed._Q,))) for v in riv.operator_on(u, which)]


def _params(f, swap):
    return (f.b, f.a, f.c, float(f.beta), float(f.alpha)) if swap else (f.a, f.b, f.c, float(f.alpha), float(f.beta))


def _operator_on_basis_function(terms, kind, f, sigma, r1, r2, r12):
    """Components (rr, r1, 11) of (operator) Phi for Phi = T_kind phi_f + sigma T_swapped phi_f(swapped)."""
    total = [np.zeros(r1.size) for _ in range(3)]
    for swap, sign, k in ((False, 1.0, kind), (True, float(sigma), de.SWAPPED[kind])):
        prim = sso.Primitives([_params(f, swap)], [sign])
        vals = prim.values(r1, r2, r12)
        for i in range(3):
            if terms[k][i]:
                total[i] += sso.Primitives.combine(vals, *prim.weights(terms[k][i]), r1, r2, r12)
    return total


def _basis_function(kind, f, sigma, r1, r2, r12):
    comps = [np.zeros(r1.size) for _ in range(3)]
    for swap, sign, k in ((False, 1.0, kind), (True, float(sigma), de.SWAPPED[kind])):
        value = sso.Primitives([_params(f, swap)], [sign]).values(r1, r2, r12)[:, 0] * sign
        for i in range(3):
            comps[i] += ed.TO_ADAPTED[k][i] * value
    return comps


def test_exact_matrix_against_a_quadrature_of_the_operator():
    """<Phi_m|p1.p2|Phi_n> two ways: the exact matrix (gradient form in the frame, rational integrals)
    and a quadrature of Phi_m : (p1.p2 Phi_n) with the operator from Cartesian second derivatives.
    The two derivations share only the tensors. Quadrature error at order 8 only; the tolerance is
    relative to the largest element, because one element (2, 2) is exactly zero."""
    basis = BASIS[:4]
    sigma = -1
    M = riv.build_components_de_mp(basis, sigma)[4]
    largest = max(abs(float(M[i, j].p) / float(M[i, j].q)) for i in range(4) for j in range(4))
    worst = 0.0
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    gv = ed.gram_values(r1, r2, r12)
    terms = {kind: _terms_on(kind, "mixed") for kind in de.KINDS}
    for m, (kind_m, f) in enumerate(basis):
        low = ed.lower(gv, _basis_function(kind_m, f, sigma, r1, r2, r12))
        for n, (kind_n, g) in enumerate(basis):
            h = _operator_on_basis_function(terms, kind_n, g, sigma, r1, r2, r12)
            numeric = float(np.sum(w * sum(low[i] * h[i] for i in range(3)))) / (2 * math.pi**2)
            exact = float(M[m, n].p) / float(M[m, n].q)
            worst = max(worst, abs(numeric - exact) / largest)
            assert abs(numeric - exact) < 5e-7 * largest, (m, n, numeric, exact, largest)
    print(f"largest element {largest:.6g}, worst difference relative to it {worst:.2e}")


def test_g_of_the_perturbed_hamiltonian_against_the_operator_on_the_basis():
    """<Phi_n|g> = <(H + t T + kappa p1.p2 - E) Phi_n|U> with U = U_run7/(1 + t - kappa): the left side
    is recoil_e6_iv.integrals (the operators acting on the singular U), the right side has them
    acting on the regular Phi_n. Large t and kappa, so that every term counts."""
    from states import solve_state
    state = solve_state("2^3S", 4)
    basis = [("11", _prim(0, 0, 0, "5/2", "4/5")), ("11", _prim(1, 0, 1, "4/5", "5/2")),
             ("12", _prim(0, 1, 0, "5/2", "4/5")), ("12", _prim(0, 1, 1, 4, 4)), ("11", _prim(0, 2, 0, 4, 4))]
    sigma, t, kappa = -1, 0.03, 0.05
    left = riv.integrals(state, basis, t=t, kappa=kappa, n=8, rule="log")["bg"]
    plain = riv.integrals(state, basis, n=8, rule="log")["bg"]
    old = ed.integrals(state, basis, n=8, rule="log")["bg"]
    assert np.allclose(plain, old, rtol=1e-13, atol=0)                     # t = kappa = 0 is run 7's function
    psi = sso.Primitives.of_state(state.basis, [float(v.mid()) for v in state.x], -1)
    energy = float(state.energy.mid())
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    vals = psi.values(r1, r2, r12)
    u = [sso.Primitives.combine(vals, *psi.weights(rows), r1, r2, r12) / (1 + t - kappa) if rows else np.zeros(r1.size)
         for rows in ed.scalar_terms()["u"]]
    lowered_u = ed.lower(ed.gram_values(r1, r2, r12), u)
    kin = {kind: _terms_on(kind, "kinetic") for kind in de.KINDS}
    mix = {kind: _terms_on(kind, "mixed") for kind in de.KINDS}
    potential = -2 / r1 - 2 / r2 + 1 / r12
    differs = 0
    for n, (kind, f) in enumerate(basis):
        k_phi = _operator_on_basis_function(kin, kind, f, sigma, r1, r2, r12)
        m_phi = _operator_on_basis_function(mix, kind, f, sigma, r1, r2, r12)
        phi = _basis_function(kind, f, sigma, r1, r2, r12)
        total = [(1 + t) * k_phi[i] + kappa * m_phi[i] + (potential - energy) * phi[i] for i in range(3)]
        right = float(np.sum(w * sum(lowered_u[i] * total[i] for i in range(3)))) / (2 * math.pi**2)
        assert abs(left[n] - right) < 2e-6 * abs(right), (n, left[n], right)
        differs += abs(left[n] - old[n]) > 1e-3 * abs(old[n])
    assert differs == len(basis)                                           # the perturbation is not invisible


def test_singular_terms_cancel_with_the_scaled_u():
    """Where the electrons meet, f - g falls in proportion to r if U is divided by 1 + t - kappa (the
    kinetic operator of the relative motion is -(1 + t - kappa) lap_r), and does not without it."""
    basis = [_prim(0, 1, 1, "5/2", "4/5"), _prim(1, 0, 0, "5/2", "4/5"), _prim(0, 1, 0, 4, 4)]
    psi = sso.Primitives.of_state(basis, [1.0, -0.7, 0.4], -1)
    terms = riv.scalar_terms()
    keys = ("F", "u", "g0", "k0", "m0")
    weights = {key: [psi.weights(rows) if rows else None for rows in terms[key]] for key in keys}
    energy, t, kappa = -2.175, 0.02, 0.05

    def ratio(R, s, eps, scale):
        a1, a2, a12 = np.array([R + s * eps]), np.array([R - s * eps]), np.array([eps])
        vals = psi.values(a1, a2, a12)
        F, u, g0, k0, m0 = ([sso.Primitives.combine(vals, *wt, a1, a2, a12) if wt is not None else np.zeros(1)
                             for wt in weights[key]] for key in keys)
        d = [F[k] - scale * (g0[k] + t * k0[k] + kappa * m0[k] - energy * u[k]) for k in range(3)]
        gv = ed.gram_values(a1, a2, a12)

        def norm(h):
            return float(sum(h[i] * gv[i][j] * h[j] for i in range(3) for j in range(3))[0]) ** 0.5

        return norm(d) / norm(F)

    for R in (0.7, 1.9):
        for s in (0.45, 0.2, -0.3):
            coarse, fine = ratio(R, s, 1e-3, 1 / (1 + t - kappa)), ratio(R, s, 1e-4, 1 / (1 + t - kappa))
            assert fine < 0.01 and 9 < coarse / fine < 11, (R, s, coarse, fine)
            unscaled = ratio(R, s, 1e-4, 1.0)
            assert 0.5 * abs(t - kappa) < unscaled < 2 * abs(t - kappa), (R, s, unscaled)


def test_a_tiny_row_from_start_to_end(tmp_path):
    """Omega_S = 4 (48 functions), Omega_D = 2 (43 functions), quadrature order 6: five points through
    the production code. (1) At kappa = 0 it returns the transformed sum of run 7's function for the
    same bases. (2) A known answer: the stretched states follow E_D(t) (1 + t)^5 = E_D(0) as well as
    this tiny basis allows, and far better for the transformed sum than for the plain one.
    (3) The mass-polarization part has the sign and the size of the production value."""
    from states import solve_state
    riv.run_points(4, [2], ["k0", "k1", "k-1", "t1", "t-1"], row_dir=tmp_path, n=6)
    points = riv.load_points(tmp_path)[4]
    assert points["k0"]["N_S"] == 48 and points["k0"]["rows"]["2"]["N_D"] == 43
    q = riv.row_quantities(points, 2)
    old = ed.second_order(solve_state("2^3S", 4), 2, n=6, rule="log", log=lambda *a: None)
    assert abs(float(q["E_D0"]) - float(old["transformed"])) < 2e-12
    plain = riv.row_quantities(points, 2, key="plain")
    print(f"E_D(0) = {float(q['E_D0']):.12f}, M three-point = {float(q['M_three']):.9f}, scaling error "
          f"{float(q['scaling_error']):.3e} (plain sum: {float(plain['scaling_error']):.3e})")
    # measured in run 17: E_D(0) = -0.003822258001, M = -0.000743478, scaling errors 1.54e-2 and 2.55e-2
    # (this S basis is tiny; with Omega_S = 6 and Omega_D = 4 the first is 3.1e-4, in production 8e-5)
    assert abs(float(q["E_D0"]) + 0.003822258001) < 1e-10 and abs(float(q["M_three"]) + 0.000743478) < 1e-8
    assert float(q["scaling_error"]) < 2e-2 and float(plain["scaling_error"]) > 1.3 * float(q["scaling_error"])
    energy = {k: float(points[k]["E"]) for k in ("k1", "k-1")}
    assert abs((energy["k1"] - energy["k-1"]) / 0.02 - float(points["k0"]["p1p2_exact"])) < 2e-6
