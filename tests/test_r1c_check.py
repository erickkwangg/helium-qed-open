"""Tests for R1c, the blind re-check of the H-0 certificate (helium/h0/check-r1c/)."""

import os
import sys
from fractions import Fraction

import flint
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIR = os.path.join(ROOT, "helium", "h0", "check-r1c")
sys.path.insert(0, DIR)

import r1c_integrals as ri  # noqa: E402


def _one_exp(z):
    psi = {}
    ri.add_term(psi, z, z, (0, 0, 0), flint.fmpq(1))
    return psi


def test_hydrogenic_screening_energy():
    # psi = e^(-z (r1 + r2)): E(z) = z^2 - 2 Z z + 5 z / 8; at Z = 2, z = 27/16, E = -(27/16)^2.
    z = Fraction(27, 16)
    e = ri.expectation_values(_one_exp(z))
    E = (e["T_lap"] - 2 * (e["V1"] + e["V2"]) + e["W"]) / e["S"]
    assert E == -ri.q(z) ** 2
    assert e["W"] / e["S"] == ri.q(5 * z / 8)
    assert e["T_lap"] == e["T_grad"]


def test_base_integral_known_values():
    # (1/8pi^2) int e^(-2 r1 - 2 r2) / r12 = (pi^2 * 5/8) / (8 pi^2) = 5/64
    assert ri.J(0, 0, -1, Fraction(2), Fraction(2)) == flint.fmpq(5, 64)
    # factorised case C = 0: (4 pi)^2 2!/a^3 2!/b^3 / (8 pi^2) = 2 * 4 / (a^3 b^3)
    a, b = Fraction(3, 2), Fraction(1, 5)
    assert ri.J(0, 0, 0, a, b) == ri.q(Fraction(8) / (a**3 * b**3))
    # symmetry J(A,B,C;a,b) = J(B,A,C;b,a)
    assert ri.J(2, -1, 3, a, b) == ri.J(-1, 2, 3, b, a)


def test_negative_powers_rejected():
    with pytest.raises(ValueError):
        ri.region_poly(-2, 0, 0)
    with pytest.raises(ValueError):
        ri.region_poly(0, 0, -2)


def test_kinetic_routes_agree_on_mixed_function():
    psi = {}
    for (a, b, c), al, be, cf in [((0, 0, 0), Fraction(19, 20), Fraction(1, 2), "1"),
                                  ((1, 2, 1), Fraction(19, 20), Fraction(1, 2), "-3/7"),
                                  ((0, 1, 3), Fraction(2), Fraction(2), "1/9")]:
        ri.add_term(psi, al, be, (a, b, c), ri.q(cf))
        ri.add_term(psi, be, al, (b, a, c), ri.q(cf))
    e = ri.expectation_values(psi)
    assert e["T_lap"] == e["T_grad"]
    assert e["T_lap_1"] == e["T_lap_2"]
    assert e["V1"] == e["V2"]


def test_certificate_recomputed_and_matches_stored():
    import r1c_check
    res = r1c_check.run(os.path.join(ROOT, "helium", "h0", "certificate.json"))
    assert all(res["checks"].values()), res["checks"]
    assert res["margin"] > 0
    assert res["margin"] == res["stored"]
    assert res["zstar"] < Fraction(9111, 10000)


def test_committed_outputs_report_all_pass():
    for name in ("r1c_check_output.txt", "r1c_derivations_output.txt"):
        with open(os.path.join(DIR, name)) as fh:
            text = fh.read()
        assert "ALL PASS: True" in text
        assert "[FAIL]" not in text
