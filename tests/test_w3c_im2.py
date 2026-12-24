"""W3c run 38: I(-2, j, k) in closed form (helium/checks/w3c/he_im2.py, NOTES.md section 51), against he_pl2's quadrature
and against elementary closed forms. No QED number."""
import math
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_im2 as im2  # noqa: E402
import he_pl2 as hp  # noqa: E402

Q = im2.Q


def _clear():
    for f in (hp.integral, hp.quad_I, hp.contracted, im2.im2_exact, im2.im2_parts, im2.contracted):
        f.cache_clear()


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    _clear()
    mp.mp.dps = hp.DPS
    yield
    mp.mp.dps = dps
    _clear()


@pytest.mark.parametrize("A,B", [("6/5", "4"), ("1613/10", "7/5"), ("7/5", "1613/10")])
def test_even_n_is_rational_and_elementary(A, B):
    """k = 0: the angular average of r^0 is 1, so I(-2, j, 0)/pi^2 = 16 (j+2)!/(A B^(j+3)); k = 2: the average of r^2 is
    r1^2 + r2^2, so I(-2, j, 2)/pi^2 = 16 [2 (j+2)!/(A^3 B^(j+3)) + (j+4)!/(A B^(j+5))]. Both exactly, no log term."""
    a, b = im2._q(A), im2._q(B)
    for j in (-1, 0, 1, 3):
        rat, c, _ = im2.im2_parts(j, 0, A, B)
        assert c == 0 and rat == 16 * Q(math.factorial(j + 2)) / (a * b ** (j + 3))
        rat, c, _ = im2.im2_parts(j, 2, A, B)
        assert c == 0 and rat == 16 * (2 * Q(math.factorial(j + 2)) / (a ** 3 * b ** (j + 3))
                                       + Q(math.factorial(j + 4)) / (a * b ** (j + 5)))


def test_closed_form_against_quadrature():
    """Against he_pl2.quad_I (80-digit tanh-sinh), steep pairs included, odd and even k, and the mirror I(i, -2, k)."""
    for A, B in [("6/5", "4"), ("1613/10", "7/5"), ("7/5", "1613/10")]:
        for j, k in [(-1, -1), (0, -1), (2, 1), (1, 3), (3, 7)]:
            ref = hp.quad_I(-2, j, k, 0, A, B)
            assert abs(im2.im2_exact(j, k, A, B) - ref) < mp.mpf(10) ** -38 * abs(ref), (A, B, j, k)
    for i, k in [(-1, -1), (2, 3)]:
        ref = hp.quad_I(i, -2, k, 0, "6/5", "4")
        assert abs(im2.integral(i, -2, k, 0, "6/5", "4") - ref) < mp.mpf(10) ** -38 * abs(ref)


def test_u_minus_one_two_forms():
    """U(-1, s): the series form and the log form agree, on both sides of x = B/(A + B) = 1/2."""
    for A, B in [(Q(6, 5), Q(4)), (Q(1613, 10), Q(7, 5)), (Q(7, 5), Q(1613, 10)), (Q(3), Q(3))]:
        for s in (0, 1, 5, 12):
            a, b = im2.u_m1(s, A, B, "series"), im2.u_m1(s, A, B, "log")
            assert abs(a - b) < mp.mpf(10) ** -38 * abs(b), (A, B, s)
    # s = 0 by hand: Int_0^inf e^(-B r) E1(A r) dr = ln((A + B)/A)/B
    assert abs(im2.u_m1(0, Q(2), Q(3)) - mp.log(mp.mpf(5) / 2) / 3) < mp.mpf(10) ** -39
