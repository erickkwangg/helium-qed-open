"""Checks of the variational solver (task S8). The full 10-digit runs are in helium/wavefunctions/convergence.md."""

import itertools
import pathlib
import sys
from fractions import Fraction

import flint
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "helium" / "wavefunctions"))
from integrals import IntegralTable  # noqa: E402
from solver import Primitive, _Elements, build_matrices, hylleraas_set, solve  # noqa: E402


def test_screened_hydrogenic_product_gives_textbook_energy():
    """exp(-27/16 (r1 + r2)) gives E = -(27/16)^2 exactly (helium, Z = 2)."""
    zeta = flint.fmpq(27, 16)
    H, S = build_matrices([Primitive(0, 0, 0, zeta, zeta)], 2, triplet=False)
    assert H[0, 0] / S[0, 0] == -zeta**2


def laplacian_form(f, g, table):
    """-1/2 <f| ∇1² + ∇2² |g>, using the Laplacian in Hylleraas coordinates.

    An independent formula for the kinetic energy; by Green's identity it must equal
    the symmetric form 1/2 <∇f·∇g> that the solver uses, exactly.
    """
    I = table.value
    A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
    total = flint.fmpq(0)
    for electron in (1, 2):
        # The electron-2 terms are the electron-1 terms with the roles of r1 and r2 swapped.
        if electron == 1:
            n, ex, A_, B_ = g.a, g.alpha, A, B
            J = I
        else:
            n, ex, A_, B_ = g.b, g.beta, B, A

            def J(i, j, k):
                return I(j, i, k)

        c = g.c
        term = ex * ex * J(A_, B_, C) - 2 * ex * (n + 1) * J(A_ - 1, B_, C)
        if n:
            term += n * (n + 1) * J(A_ - 2, B_, C)
        if c:
            term += c * (c + 1) * J(A_, B_, C - 2)
            if n:
                term += n * c * (J(A_, B_, C - 2) - J(A_ - 2, B_ + 2, C - 2) + J(A_ - 2, B_, C))
            term -= ex * c * (J(A_ + 1, B_, C - 2) - J(A_ - 1, B_ + 2, C - 2) + J(A_ - 1, B_, C))
        total += term
    return -total / 2


@pytest.mark.parametrize("fa,ga", list(itertools.product([(0, 0, 0), (1, 0, 1), (2, 1, 0), (0, 1, 2)],
                                                          [(0, 0, 1), (1, 2, 1), (3, 0, 2), (0, 0, 0)])))
def test_kinetic_energy_matches_laplacian_form(fa, ga):
    alpha1, beta1, alpha2, beta2 = flint.fmpq(5, 3), flint.fmpq(2, 3), flint.fmpq(7, 4), flint.fmpq(1, 2)
    f = Primitive(*fa, alpha1, beta1)
    g = Primitive(*ga, alpha2, beta2)
    elements = _Elements(max_power=8)
    _, kinetic, _, _ = elements.pair(f, g)
    table = IntegralTable(alpha1 + alpha2, beta1 + beta2, 2 * 8 + 6)
    assert kinetic == laplacian_form(f, g, table)


def test_matrices_are_symmetric_and_overlap_positive():
    basis = hylleraas_set(3, Fraction(5, 2), Fraction(4, 5), triplet=True)
    H, S = build_matrices(basis, 2, triplet=True)
    assert H == H.transpose() and S == S.transpose()
    assert all(S[i, i] > 0 for i in range(S.nrows()))


def test_energies_decrease_with_basis_size_and_stay_above_reference():
    reference = -2.17522937823679130573897827820681125
    energies = [float(solve([(Fraction(5, 2), Fraction(4, 5))], om, 2, True, Fraction(-2175, 1000))[0].mid())
                for om in range(1, 6)]
    assert all(later < earlier for earlier, later in zip(energies, energies[1:]))
    assert all(energy > reference for energy in energies)


def test_regression_against_convergence_table():
    energy, n = solve([(Fraction(5, 2), Fraction(4, 5))], 6, 2, True, Fraction(-2175, 1000))
    assert n == 84
    assert abs(float(energy.mid()) - (-2.175229317013039)) < 1e-14
