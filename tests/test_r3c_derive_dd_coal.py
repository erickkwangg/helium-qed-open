"""R3c (blind checker), run 25: tests of helium/checks/r3c/derive_dd_coal.py (NOTES.md 8bd): grad1.grad2 = (1/4) lap_R - lap_r and
lap1 + lap2 = (1/2) lap_R + 2 lap_r on every plane wave; the relative kinetic factor of H + lambda p1.p2 is 1 - lambda; the
derivative of the singular part is chi[phi1] + chi[psi]. Controls: a wrong R and the opposite sign of p1.p2 fail."""
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_dd_coal as d  # noqa: E402


def test_plane_wave_identities():
    assert d.plane_wave_check() == (0, 0)


def test_wrong_centre_of_mass_fails():
    d1, d2 = d.plane_wave_check(R_scale=1)
    assert d1 != 0 and d2 != 0


def test_relative_factor_and_derivative():
    lam = sp.Symbol("lambda")
    assert sp.simplify(d.relative_factor() - (1 - lam)) == 0
    assert sp.simplify(d.relative_factor(-1) - (1 + lam)) == 0
    der, k = d.derivative_of_singular_part()
    psi, phi1 = sp.symbols("psi phi1")
    assert sp.simplify(der - k * (phi1 + psi)) == 0
    der_wrong, _ = d.derivative_of_singular_part(-1)
    assert sp.simplify(der_wrong - k * (phi1 + psi)) != 0
