"""R3c (blind checker), run 17: the mass-polarization matrix (helium/checks/r3c/mpol.py) and its formula
(helium/checks/r3c/derive_mpol.py). No helium 2³S value is computed here: the eigenvalue test uses Z = 3."""
import os
import sys
from fractions import Fraction

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import derive_mpol  # noqa: E402
import mpol  # noqa: E402
from solver import Primitive, _Elements, build_matrices, hylleraas_set, lowest_eigenvalue  # noqa: E402

Q = flint.fmpq


def test_formula_against_cartesian_sympy():
    ok, bad = derive_mpol.check(n_points=2)
    assert ok
    assert all(bad.values()), bad          # both wrong variants are rejected


def test_no_r12_dependence_gives_zero():
    """For f, g without r12, grad1 f is along r1-hat and grad2 g along r2-hat: the angular average of r1-hat . r2-hat is 0."""
    el = _Elements(6)
    prims = [Primitive(a, b, 0, Q(al), Q(be)) for a in range(3) for b in range(3) for al, be in ((5, 2), (3, 7))]
    for f in prims:
        for g in prims:
            assert mpol.pair(f, g, el) == 0


def test_exactly_symmetric_both_orders():
    """Int grad1 f . grad2 g and Int grad2 f . grad1 g are both <f|p1.p2|g>: the two matrices are equal and symmetric."""
    basis = hylleraas_set(3, "5/2", "4/5", triplet=True) + hylleraas_set(2, "10", "4/5", triplet=True)
    for triplet in (True, False):
        P, P2 = mpol.build_P(basis, triplet, check_symmetry=True)
        n = len(basis)
        assert any(P[i, j] != 0 for i in range(n) for j in range(n))
        for i in range(n):
            for j in range(n):
                assert P[i, j] == P2[i, j]
                assert P[i, j] == P[j, i]


def test_hellmann_feynman_two_paths():
    """dE/d lambda of the lowest triplet S level of H + lambda p1.p2 (Z = 3, small basis), by a central difference of
    eigenvalues, equals the expectation value x^T P x / x^T S x at lambda = 0."""
    basis = hylleraas_set(3, "3", "3/2", triplet=True)
    H, S = build_matrices(basis, 3, triplet=True)
    P = mpol.build_P(basis, triplet=True)
    E0, x = lowest_eigenvalue(H, S, Fraction("-5.2"), prec=512)
    flint.ctx.prec = 512
    xa = flint.arb_mat(x)
    ev = (xa.transpose() * flint.arb_mat(P) * xa)[0, 0] / (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
    lam = Q(1, 10 ** 8)
    Ep, _ = lowest_eigenvalue(H + lam * P, S, Fraction("-5.2"), prec=512)
    Em, _ = lowest_eigenvalue(H - lam * P, S, Fraction("-5.2"), prec=512)
    flint.ctx.prec = 512
    deriv = (Ep - Em) / (2 * flint.arb(lam))
    assert abs(float((deriv - ev).mid())) < 1e-12
    assert abs(float(ev.mid())) > 1e-4         # a real test: the expectation value is not zero


def _parts(basis, triplet):
    """T, <1/r1 + 1/r2>, <1/r12> and S separately, in the solver's convention."""
    sign = -1 if triplet else 1
    el = _Elements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    mats = [flint.fmpq_mat(n, n) for _ in range(4)]
    for i, f in enumerate(basis):
        for j in range(n):
            g = basis[j]
            p1, p2 = el.pair(f, g), el.pair(f, g.swapped())
            for m, v1, v2 in zip(mats, p1, p2):
                m[i, j] = v1 + sign * v2
    S, T, Vn, W = mats
    return S, T, Vn, W


def test_reduced_mass_scaling():
    """NOTES.md 8a: E(M) = (mu/m) eps(mu/M). In m = 1 units, H_M = T/mu + p1.p2/M - Z Vn + W on a basis with exponents
    (alpha, beta); eps(lambda) is the level of T + lambda p1.p2 - Z Vn + W on the basis with exponents (alpha/mu, beta/mu),
    which spans the dilated functions. Z = 3, M = 7, mu = 7/8 (exact rationals), so no helium number is seen."""
    M, mu, Z = Q(7), Q(7, 8), 3
    al, be = Q(3), Q(3, 2)
    basis = hylleraas_set(2, al, be, triplet=True)
    S, T, Vn, W = _parts(basis, True)
    P = mpol.build_P(basis, triplet=True)
    HM = T * (1 / mu) + P * (1 / M) - Vn * Z + W
    EM, _ = lowest_eigenvalue(HM, S, Fraction("-4.46"), prec=512)
    basis2 = hylleraas_set(2, al / mu, be / mu, triplet=True)
    S2, T2, Vn2, W2 = _parts(basis2, True)
    P2 = mpol.build_P(basis2, triplet=True)
    h = T2 + P2 * (mu / M) - Vn2 * Z + W2
    eps, _ = lowest_eigenvalue(h, S2, Fraction("-4.46") / Fraction(7, 8), prec=512)
    flint.ctx.prec = 512
    assert abs(float((EM - flint.arb(mu) * eps).mid())) < 1e-25
    # a control: without the factor mu/M on p1.p2 the identity fails
    eps_bad, _ = lowest_eigenvalue(T2 + P2 * (1 / M) - Vn2 * Z + W2, S2, Fraction("-4.46") / Fraction(7, 8), prec=512)
    flint.ctx.prec = 512
    assert abs(float((EM - flint.arb(mu) * eps_bad).mid())) > 1e-8
