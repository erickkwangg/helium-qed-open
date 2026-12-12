"""Smoke tests: every pinned package imports and does one basic job (task S1)."""

import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent


def pinned_versions():
    pins = {}
    for line in (ROOT / "requirements.lock").read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([A-Za-z0-9_.-]+)==([^\s#]+)", line.strip())
        if match:
            pins[match.group(1).lower()] = match.group(2)
    return pins


def test_installed_versions_match_lock():
    from importlib.metadata import version

    pins = pinned_versions()
    for package in ("mpmath", "sympy", "numpy", "python-flint", "pytest"):
        assert version(package) == pins[package], package


def test_mpmath_high_precision():
    import mpmath

    with mpmath.workdps(50):
        assert mpmath.nstr(mpmath.pi, 40) == "3.141592653589793238462643383279502884197"


def test_sympy_exact_integral():
    import sympy

    r = sympy.symbols("r", positive=True)
    # Normalization integral of a hydrogen 1s orbital: 4 * integral of r^2 e^(-2r) dr = 1.
    assert sympy.integrate(4 * r**2 * sympy.exp(-2 * r), (r, 0, sympy.oo)) == 1


def test_numpy_linear_algebra():
    import numpy

    eigenvalues = numpy.linalg.eigvalsh(numpy.array([[2.0, 1.0], [1.0, 2.0]]))
    assert numpy.allclose(eigenvalues, [1.0, 3.0])


def test_flint_exact_and_interval_arithmetic():
    import flint

    assert flint.fmpq(1, 3) + flint.fmpq(1, 6) == flint.fmpq(1, 2)
    flint.ctx.prec = 200
    try:
        enclosure = flint.arb.pi()
        reference = flint.arb("3.14159265358979323846264338327950288", "1e-35")
        assert reference.contains(enclosure)
        assert enclosure.rad() < flint.arb("1e-55")
    finally:
        flint.ctx.prec = 53
