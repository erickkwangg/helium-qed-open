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
