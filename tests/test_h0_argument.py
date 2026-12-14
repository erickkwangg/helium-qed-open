"""Tests of the algebra behind the H-0 argument (task R1, helium/h0/argument_checks.py).

Each check must pass, and deliberately wrong versions must fail, so a check that
could never fail would be caught.
"""

import pathlib
import subprocess
import sys
from fractions import Fraction

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parent.parent
H0 = ROOT / "helium" / "h0"
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(H0))

import argument_checks as ac  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from rayleigh import build_components, rayleigh_quotient  # noqa: E402
from solver import Primitive  # noqa: E402


def test_units_and_threshold():
    assert ac.check_units()


def test_binding_window():
    assert ac.check_binding_window()


def test_monotonicity_identity():
    assert ac.check_monotonicity_identity()


def test_monotonicity_identity_needs_the_repulsion_term():
    t, v, w, lam, z_star = sp.symbols("t v w lambda Zstar", real=True)
    s = sp.symbols("s", positive=True)
    m_star = -z_star**2 / 2 - (t - z_star * v + w) / s
    Z = lam * z_star
    lhs = -Z**2 / 2 - (lam**2 * t - Z * lam * v + lam * w) / s
    assert sp.simplify(lhs - lam**2 * m_star) != 0  # the λ(λ − 1) w/s term is really there


def test_scaling_law_exact():
    assert ac.check_scaling_exact()


def test_scaling_law_fails_if_coefficients_are_not_rescaled():
    basis = ac._small_basis()
    coefficients = ac._coefficients(len(basis))
    base = rayleigh_quotient(build_components(basis, triplet=False), coefficients)
    lq = to_fmpq(Fraction(3, 2))
    scaled = [Primitive(f.a, f.b, f.c, f.alpha * lq, f.beta * lq) for f in basis]
    wrong = rayleigh_quotient(build_components(scaled, triplet=False), coefficients)
    assert wrong.t / wrong.s != lq**2 * base.t / base.s


def test_kinetic_term_does_not_scale_like_the_potentials():
    basis = ac._small_basis()
    coefficients = ac._coefficients(len(basis))
    base = rayleigh_quotient(build_components(basis, triplet=False), coefficients)
    lam = Fraction(3, 2)
    lq = to_fmpq(lam)
    scaled = [Primitive(f.a, f.b, f.c, f.alpha * lq, f.beta * lq) for f in basis]
    R = rayleigh_quotient(
        build_components(scaled, triplet=False),
        [c * lam ** (f.a + f.b + f.c) for c, f in zip(coefficients, basis)],
    )
    assert R.t / R.s != lq * base.t / base.s


def test_script_output_matches_committed_file():
    out = subprocess.run(
        [sys.executable, str(H0 / "argument_checks.py")], capture_output=True, text=True, check=True
    ).stdout
    assert out == (H0 / "argument_checks_output.txt").read_text()
    assert out.strip().endswith("ALL CHECKS PASS")
