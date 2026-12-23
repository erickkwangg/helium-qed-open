"""W3c run 6: tests of helium/checks/w3c/he_d2.py (the large-k constants A2 and D2 of P_L2 for helium 2³S).

  * the radial route for I(i, j, k) against the exact table of task S7 (i >= -1) and he_pl2.quad_I (i = -2);
  * the regularized r1^-3 integral: in closed form where it factorizes (k = 0), and against the cutoff definition;
  * D2's formula as coded, in the one-electron limit, against run 1's Z^6 (9 - 10 ln 2 - 4 ln Z) for 1s (twice, for the
    (1 <-> 2) term), which the hydrogen rows confirmed (NOTES.md section 4);
  * |grad1 psi|^2 and |grad2 psi|^2 as coded integrate to <T> = E - <V> on a small 2³S psi; the delta terms against
    he_pl2.delta_sum and a numerical derivative.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import he_d2  # noqa: E402
import he_pl2  # noqa: E402
from pe import mono  # noqa: E402


@pytest.fixture(autouse=True)
def _dps():
    old = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = old


@pytest.mark.parametrize("i,j,k,A,B", [(-1, 0, 0, "5", "8/5"), (0, 2, 1, "33/10", "33/10"), (1, 1, -1, "8/5", "5"),
                                       (-1, 1, 2, "40", "8/5")])
def test_radial_route_against_exact_table(i, j, k, A, B):
    a = he_d2.radial_I(i, j, k, A, B)
    b = he_pl2.integral(i, j, k, 0, A, B)
    assert abs(a - b) < mp.mpf(10) ** -30 * abs(b)


@pytest.mark.parametrize("j,k,A,B", [(0, 0, "5", "8/5"), (2, 1, "33/10", "33/10"), (1, -1, "8/5", "5"),
                                     (0, 3, "40", "8/5")])
def test_radial_route_against_quad_I_for_r1_minus_2(j, k, A, B):
    a = he_d2.radial_I(-2, j, k, A, B)
    b = he_pl2.quad_I(-2, j, k, 0, A, B)
    assert abs(a - b) < mp.mpf(10) ** -30 * abs(b)


@pytest.mark.parametrize("j,A,B", [(0, "5", "8/5"), (3, "33/10", "2"), (1, "40", "8/5")])
def test_regularized_r1_minus_3_factorized(j, A, B):
    """k = 0: Int d3r1 r1^-3 e^(-A r1) (regularized) = 4 pi (-ln A); Int d3r2 r2^j e^(-B r2) = 4 pi (j + 2)!/B^(j+3)."""
    Am, Bm = [mp.mpf(p) / q for p, q in (he_d2._nd(A), he_d2._nd(B))]
    exact = 16 * (-mp.log(Am)) * mp.factorial(j + 2) / Bm ** (j + 3)
    assert abs(he_d2.radial_I(-3, j, 0, A, B) - exact) < mp.mpf(10) ** -30


@pytest.mark.slow
def test_regularized_r1_minus_3_against_cutoff():
    """lim_a [8 Int_a^inf r1^-2 e^(-A r1) F dr1 + 8 F'(0) (gamma + ln a)] at a = 1e-12 (error O(a))."""
    j, k, A, B = 1, 1, "5", "8/5"
    q, n = j + 1, k + 2
    Am, Bm = mp.mpf(5), mp.mpf(8) / 5
    fp0 = 2 * mp.factorial(q + n - 1) / Bm ** (q + n)
    a = mp.mpf(10) ** -12
    with mp.workdps(60):
        cut = 8 * mp.quad(lambda r: mp.exp(-Am * r) * he_d2._F(r, q, n, Bm) / r ** 2, [a, 1e-6, 1e-3, 1 / Am, 16 / Am,
                                                                                      mp.inf])
        cut += 8 * fp0 * (mp.euler + mp.log(a))
    assert abs(he_d2.radial_I(-3, j, k, A, B) - cut) < 1e-9


def test_d2_formula_one_electron_limit():
    """Drop electron 2 and r: the 1s averages (Z = 2) give D2 = 2 Z^6 (9 - 10 ln 2 - 4 ln Z) (run 1, hyd_d2.py)."""
    Z = he_d2.Z
    av = {"r1m2": mp.mpf(2 * Z ** 2), "r1m3_reg": -4 * Z ** 3 * mp.log(2 * Z), "r1m2_r2m1": mp.mpf(0),
          "r1m2_rm1": mp.mpf(0), "g1_r1m2": mp.mpf(2 * Z ** 4), "g2_r1m2": mp.mpf(0), "d0": mp.mpf(4 * Z ** 3),
          "d1": mp.mpf(0), "dp": mp.mpf(0), "Q62": mp.mpf(0), "Q18": mp.mpf(0)}
    d = he_d2.d2_from(av, mp.mpf(-Z ** 2) / 2)
    assert abs(d["D2"] - 2 * Z ** 6 * (9 - 10 * mp.log(2) - 4 * mp.log(Z))) < mp.mpf(10) ** -30


@pytest.fixture(scope="module")
def small_psi():
    mp.mp.dps = 40
    basis, xs, E = he_pl2.solve_psi(2)
    psi, L1, u, w = he_pl2.psi_functions(basis, xs)
    psi2 = he_d2.fprod(psi, psi)
    norm = he_d2.integrate(psi2)
    return basis, xs, E, psi, psi2, norm


def test_grad_squares_give_kinetic_energy(small_psi):
    """Int |grad1 psi|^2 = Int |grad2 psi|^2 = <T> = E - <V> for the Rayleigh quotient E (x rounded to 60 digits)."""
    basis, xs, E, psi, psi2, norm = small_psi
    V = (-2 * 2 * he_d2.integrate(he_pl2.fmulmono(psi2, mono(-1, 0, 0)))
         + he_d2.integrate(he_pl2.fmulmono(psi2, mono(0, 0, -1)))) / norm
    for which in (1, 2):
        T = he_d2.integrate(he_d2.grad_sq(psi, which)) / norm
        assert abs(T - (E - V)) < mp.mpf(10) ** -25


def test_delta_terms(small_psi):
    basis, xs, E, psi, psi2, norm = small_psi
    d0, d1, dp = he_d2.delta_terms(basis, xs, norm)
    assert abs(2 * d0 - 32 * he_pl2.delta_sum(basis, xs) / norm) < mp.mpf(10) ** -30
    g0 = {}
    for prim, xv in zip(basis, xs):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            if h.a == 0:
                g0[(h.b + h.c, h.beta)] = g0.get((h.b + h.c, h.beta), 0) + sgn * xv

    def g(r):
        return mp.fsum(he_pl2._mpf(c) * r ** n * mp.exp(-he_pl2._mpf(b) * r) for (n, b), c in g0.items())
    num = 16 * mp.quad(lambda r: r ** 2 * mp.diff(g, r) ** 2, [0, 1, 5, 20, mp.inf]) / norm
    assert abs(dp - num) < mp.mpf(10) ** -15
    num1 = 16 * mp.quad(lambda r: r * g(r) ** 2, [0, 1, 5, 20, mp.inf]) / norm
    assert abs(d1 - num1) < mp.mpf(10) ** -15


def test_cusp_ratio_tends_to_kato():
    """psi's electron-nucleus cusp (exact) is within 2e-4 of Kato's Z = 2 at omega = 5 (it is 1.8e-4 off)."""
    c = he_d2.cusp_ratio(5)
    assert abs(c - 2) < 2e-4 and abs(c - 2) > 1e-5
    # the conjectured own-B ratio is about twice the relative cusp error, as for one electron (hyd_cusp.py)
    r = he_d2.own_b_ratio(5)
    assert abs(r - 2 * (c / 2 - 1)) < 0.05 * abs(r)


@pytest.mark.slow
def test_one_electron_b_follows_the_trial_cusp():
    """hyd_cusp.py: psi = exp(-c r) in -Z/r, c/Z = 1.1. Through k = 10^6, 10^6.5, 10^7 on the 72-function ladder,
    (k P - A) sqrt(k) = B + (C ln k + D)/sqrt(k) gives B = -sqrt(2) c^2 <4 pi delta> = -4 sqrt(2) c^5, not appendix B's
    -sqrt(2) Z^2 <4 pi delta> (0.21 relative away)."""
    import hyd_cusp
    import hyd_pl2
    mp.mp.dps = 60
    c, Z = mp.mpf("1.1"), mp.mpf(1)
    n, z0, g = hyd_pl2.LADDERS[1]
    zetas = [zz * c for zz in hyd_pl2.ladder(n, z0, g)]
    H, S, v, w = hyd_cusp.build(zetas, Z, c)
    A = 5 * c ** 4 / 2
    ks = [mp.mpf(10) ** e for e in (6, 6.5, 7)]
    rows = [(hyd_cusp.kp(H, S, v, w, Z, c, k) - A) * mp.sqrt(k) for k in ks]
    M = mp.matrix([[1, mp.log(k) / mp.sqrt(k), 1 / mp.sqrt(k)] for k in ks])
    B = mp.lu_solve(M, mp.matrix(rows))[0]
    assert abs(B / (-4 * mp.sqrt(2) * c ** 5) - 1) < 1e-5
    assert abs(B / (-4 * mp.sqrt(2) * Z ** 2 * c ** 3) - 1) > 0.2
