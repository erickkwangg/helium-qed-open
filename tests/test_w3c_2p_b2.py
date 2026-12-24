"""W3c run 39: B_2, C_2 and the s-wave cusp of 2³P at the nucleus (helium/checks/w3c/he_2p_b2.py, NOTES.md section 52),
exactly on product states and against an independent quadrature route on a shared state. No QED number."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_b2 as b2  # noqa: E402
from solver import Primitive  # noqa: E402  (on the path through he_2p_channels)

Q = b2.Q


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


def test_non_interacting_1s2p_exact():
    """Phi = r1 e^(-r1 - 2 r2) - r2 e^(-r2 - 2 r1) (1s and 2p of Z = 2): 4 pi <sum delta> = 4 pi Z^3/pi = 32, Kato's cusp
    c = Z exactly, rho = 0, so B = B_2 and C = C_2."""
    o = b2.constants([Primitive(0, 0, 0, Q(1), Q(2))], [Q(1)])
    assert o["d"] == 32 and o["c"] == 2 and o["rho"] == 0
    assert abs(o["B2"] + mp.sqrt(2) * 4 * 32) < mp.mpf(10) ** -35
    assert o["C2"] == 4 * 32


@pytest.mark.parametrize("a, b", [(Q(7, 10), Q(3, 2)), (Q(1, 3), Q(5, 2))])
def test_product_with_wrong_cusp_exact(a, b):
    """s orbital e^(-b r) with b != Z (and any p exponent a): density at the nucleus b^3/pi, so d = 4 b^3; the s-wave cusp
    is b and rho = b^2/Z^2 - 1, exactly. Checks g, h, m4 and N together, and that h is the s wave's derivative."""
    o = b2.constants([Primitive(0, 0, 0, a, b)], [Q(1)])
    assert o["d"] == 4 * b ** 3
    assert o["c"] == b
    assert o["rho"] == b ** 2 / 4 - 1


def test_r12_factor_held_fixed():
    """phi = r12 e^(-3 r1/5 - 5 r2/2): at r1 = 0 the factor r12 equals r2 and the partial derivative holds it fixed (its
    r1 dependence is p wave), so g = r2 e^(-3 r2/5), h = -(5/2) r2 e^(-3 r2/5): c = 5/2 and rho = 25/16 - 1, exactly."""
    o = b2.constants([Primitive(0, 0, 1, Q(3, 5), Q(5, 2))], [Q(1)])
    assert o["c"] == Q(5, 2) and o["rho"] == Q(9, 16) and o["d"] > 0


def test_shared_state_against_quadrature():
    """The shared 2³P state at omega 1: the exact delta value against the gradient identity on H3's quadrature (n = 8,
    double precision; at omega 4 with n = 16 the two agree to 3e-15, NOTES.md section 52)."""
    st, x = b2.state(1)
    o = b2.constants(st.basis, x)
    dq, nq = b2.delta_quadrature(st, n=8)
    assert abs(dq - float(o["d_m"])) < 1e-6 * float(o["d_m"])
    assert abs(nq - 1) < 1e-7
    assert 31 < float(o["d_m"]) < 33
