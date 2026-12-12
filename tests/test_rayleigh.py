"""Checks of the exact Rayleigh quotient (task S9)."""

import pathlib
import sys
from fractions import Fraction

import flint

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "helium" / "wavefunctions"))
from rayleigh import build_components, rayleigh_quotient  # noqa: E402
from solver import Primitive, build_matrices, hylleraas_set, lowest_eigenvalue  # noqa: E402


def test_single_product_function_matches_textbook_formula():
    """For exp(-ζ(r1 + r2)): R(Z) = ζ² − 2Zζ + 5ζ/8, for any rational Z."""
    zeta = flint.fmpq(7, 5)
    comps = build_components([Primitive(0, 0, 0, zeta, zeta)], triplet=False)
    R = rayleigh_quotient(comps, [1])
    for Z in (flint.fmpq(1), flint.fmpq(2), flint.fmpq(911, 1000), flint.fmpq(-3, 7)):
        assert R.at(Z) == zeta**2 - 2 * Z * zeta + flint.fmpq(5, 8) * zeta


def test_parameterized_hamiltonian_equals_fixed_charge_build():
    basis = hylleraas_set(3, Fraction(3, 2), Fraction(3, 2), triplet=False)
    comps = build_components(basis, triplet=False)
    H2, S2 = build_matrices(basis, 2, triplet=False)
    assert comps.hamiltonian(2) == H2 and comps.S == S2


def test_exact_quotient_agrees_with_floating_point_eigenvalue():
    """Round the high-precision eigenvector to rationals; the exact quotient must match the
    floating-point eigenvalue closely and lie above it (variational principle)."""
    for triplet, exps, shift in ((False, (Fraction(9, 5), Fraction(9, 5)), Fraction(-2903, 1000)),
                                 (True, (Fraction(5, 2), Fraction(4, 5)), Fraction(-2175, 1000))):
        basis = hylleraas_set(4, *exps, triplet=triplet)
        comps = build_components(basis, triplet)
        energy, vector = lowest_eigenvalue(comps.hamiltonian(2), comps.S, shift, prec=256)
        x = [Fraction(vector[k, 0].mid().str(60, radius=False)) for k in range(vector.nrows())]
        exact = rayleigh_quotient(comps, x).at(2)
        old = flint.ctx.prec
        flint.ctx.prec = 256
        try:
            difference = flint.arb(exact) - energy
            assert abs(difference) < flint.arb("1e-40")
        finally:
            flint.ctx.prec = old


def test_quotient_is_scale_invariant_and_accepts_floats():
    basis = hylleraas_set(2, Fraction(2), Fraction(1, 2), triplet=True)
    comps = build_components(basis, triplet=True)
    x = [Fraction(k + 1, 7) for k in range(len(basis))]
    R1 = rayleigh_quotient(comps, x).at(Fraction(3, 2))
    R2 = rayleigh_quotient(comps, [3 * v for v in x]).at(Fraction(3, 2))
    R3 = rayleigh_quotient(comps, [float(v) for v in x]).at(Fraction(3, 2))
    assert R1 == R2
    assert abs(float(R1 - R3)) < 1e-12
