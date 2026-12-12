"""Checks of the exact Hylleraas integrals (task S7).

Three independent kinds of check, as the task requires:
1. closed forms (k = 0 factorizes; the textbook 1s-1s Coulomb integral; r₁₂² = r₁² + r₂² on average);
2. numerical quadrature in mpmath, at random rational exponents, including the
   singular cases i, j, k = -1, and one full three-dimensional quadrature that does
   not use the angular-average formula;
3. symmetry (r₁ <-> r₂) and scaling relations.
"""

import pathlib
import random
import sys
from fractions import Fraction
from math import factorial

import flint
import mpmath
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "helium" / "wavefunctions"))
from integrals import hylleraas  # noqa: E402


def q(value):
    return flint.fmpq(value.numerator, value.denominator) if isinstance(value, Fraction) else flint.fmpq(value)


def as_mpf(value):
    return mpmath.mpf(int(value.p)) / int(value.q)


# --- 1. closed forms --------------------------------------------------------


@pytest.mark.parametrize("i,j", [(-1, -1), (0, 0), (2, 1), (5, 3)])
def test_k0_factorizes(i, j):
    alpha, beta = Fraction(7, 3), Fraction(5, 2)
    expected = 16 * Fraction(factorial(i + 2), 1) / alpha ** (i + 3) * factorial(j + 2) / beta ** (j + 3)
    assert hylleraas(i, j, 0, alpha, beta) == q(expected)


@pytest.mark.parametrize("Z", [1, 2, 3, Fraction(27, 16)])
def test_coulomb_repulsion_of_two_1s_electrons(Z):
    """<1/r12> = 5Z/8 for the product of two hydrogenic 1s orbitals with charge Z."""
    Z = Fraction(Z)
    integral = hylleraas(0, 0, -1, 2 * Z, 2 * Z)  # I / π²
    density_norm = Z**6  # |ψ|² = Z⁶/π² e^(-2Z(r1+r2)); the π² cancels
    assert integral * q(density_norm) == q(Fraction(5, 8) * Z)


@pytest.mark.parametrize("i,j", [(-1, 0), (0, -1), (1, 2), (3, 3)])
def test_r12_squared_is_r1_squared_plus_r2_squared(i, j):
    alpha, beta = Fraction(3, 2), Fraction(11, 5)
    lhs = hylleraas(i, j, 2, alpha, beta)
    rhs = hylleraas(i + 2, j, 0, alpha, beta) + hylleraas(i, j + 2, 0, alpha, beta)
    assert lhs == rhs


# --- 2. numerical quadrature ------------------------------------------------


def radial_quadrature(i, j, k, alpha, beta):
    """I/π² from 2D quadrature over r1, r2, using only the angular average of r12^k."""
    n = k + 2
    a, b = mpmath.mpf(alpha.numerator) / alpha.denominator, mpmath.mpf(beta.numerator) / beta.denominator

    def inner(r1):
        f = lambda r2: (r1 ** (i + 1) * r2 ** (j + 1) * ((r1 + r2) ** n - abs(r1 - r2) ** n)
                        * mpmath.exp(-a * r1 - b * r2))
        return mpmath.quad(f, [0, r1, mpmath.inf])

    return 8 * mpmath.quad(inner, [0, mpmath.inf]) / n


@pytest.mark.parametrize("i,j,k", [(-1, 0, -1), (0, -1, 1), (1, 1, -1), (2, 1, 3), (-1, -1, 1), (3, 0, 4), (0, 2, 5)])
def test_against_radial_quadrature(i, j, k):
    rng = random.Random(1000 * (i + 2) + 100 * (j + 2) + (k + 2))
    alpha = Fraction(rng.randint(5, 40), rng.randint(3, 12))
    beta = Fraction(rng.randint(5, 40), rng.randint(3, 12))
    with mpmath.workdps(30):
        exact = as_mpf(hylleraas(i, j, k, alpha, beta))
        numeric = radial_quadrature(i, j, k, alpha, beta)
        assert abs(exact - numeric) <= mpmath.mpf("1e-22") * abs(exact)


def test_against_full_quadrature_without_angular_formula():
    """3D quadrature over r1, r2 and the cosine x, with r12 computed directly.

    The integrand has a kink where r1 = r2 and x = 1, which limits this quadrature to
    about 8 digits; a wrong angular formula would be off at the first digit.
    """
    i, j, k = 1, 0, 1
    alpha, beta = Fraction(3, 2), Fraction(5, 4)
    with mpmath.workdps(15):
        a, b = mpmath.mpf(3) / 2, mpmath.mpf(5) / 4

        def f(r1, r2, x):
            r12 = mpmath.sqrt(r1 * r1 + r2 * r2 - 2 * r1 * r2 * x)
            return r1 ** (i + 2) * r2 ** (j + 2) * r12**k * mpmath.exp(-a * r1 - b * r2)

        numeric = 8 * mpmath.quad(f, [0, mpmath.inf], [0, mpmath.inf], [-1, 1])  # times π² omitted
        exact = as_mpf(hylleraas(i, j, k, alpha, beta))
        assert abs(exact - numeric) <= mpmath.mpf("1e-7") * abs(exact)


# --- 3. symmetry and scaling -----------------------------------------------


@pytest.mark.parametrize("i,j,k", [(-1, 0, -1), (2, -1, 1), (3, 1, 2), (0, 4, 3)])
def test_exchange_symmetry(i, j, k):
    alpha, beta = Fraction(9, 7), Fraction(13, 3)
    assert hylleraas(i, j, k, alpha, beta) == hylleraas(j, i, k, beta, alpha)


@pytest.mark.parametrize("i,j,k", [(-1, -1, -1), (1, 0, 1), (2, 3, 4)])
def test_scaling(i, j, k):
    """I(sα, sβ) = s^-(i+j+k+6) I(α, β)."""
    alpha, beta, s = Fraction(5, 3), Fraction(7, 4), Fraction(9, 5)
    scaled = hylleraas(i, j, k, s * alpha, s * beta)
    assert scaled == hylleraas(i, j, k, alpha, beta) * q(s ** (-(i + j + k + 6)))


def test_rejects_unsupported_indices():
    with pytest.raises(ValueError):
        hylleraas(-2, 0, 0, 1, 1)
    with pytest.raises(ValueError):
        hylleraas(0, 0, -2, 1, 1)
    with pytest.raises(TypeError):
        hylleraas(0, 0, 0, 1.5, 1)
