"""W3c run 1: tests of helium/checks/w3c/hyd_pl2.py, P_L2(k) of a hydrogen-like 1s state by direct solves.

The exact pieces of the script's docstring (the source vectors, the matrix elements, P_L2(0) = 5Z^2/4 and
A_2 = 5Z^4/2) are derived here in SymPy, so no step of it rests on hand algebra; the numerical tests check the
solves against them and against YPP18 appendix B's B_2 and C_2 for one electron.
"""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import hyd_pl2 as h  # noqa: E402

x, y, z = sp.symbols("x y z", real=True)
Z, s, zi, zj, r = sp.symbols("Z s zeta_i zeta_j r", positive=True)
R = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
N = sp.sqrt(Z ** 3 / sp.pi)
PHI = N * sp.exp(-Z * R)


def lap(f):
    return sp.diff(f, x, 2) + sp.diff(f, y, 2) + sp.diff(f, z, 2)


def at_point(expr):
    """Evaluate an expression in x, y, z at a generic point, to test identities quickly and exactly."""
    return sp.nsimplify(expr.subs({x: sp.Rational(3, 7), y: sp.Rational(-2, 5), z: sp.Rational(5, 3)}))


def test_momentum_and_current_on_1s():
    # p_x phi = -i d_x phi = i Z (x/r) phi
    px = -sp.I * sp.diff(PHI, x)
    assert sp.simplify(px - sp.I * Z * x / R * PHI) == 0
    # delta j_x phi = -(1/2) p_x p^2 phi with p^2 = -laplacian, i.e. -(i/2) d_x lap(phi)
    dj = -sp.Rational(1, 2) * (-sp.I) * sp.diff(-lap(PHI), x)
    target = -sp.I * N * x / R * sp.exp(-Z * R) * (Z / R ** 2 + Z ** 2 / R - Z ** 3 / 2)
    assert sp.simplify(dj - target) == 0


def test_resolvent_at_zero_photon_energy():
    # (E - H)(x phi) = d_x phi, so (E - H)^-1 p_x phi = -i x phi (x phi is l = 1, orthogonal to phi)
    E = -Z ** 2 / 2
    H_xphi = -lap(x * PHI) / 2 - Z / R * x * PHI
    assert sp.simplify(E * x * PHI - H_xphi - sp.diff(PHI, x)) == 0


def test_radial_integrals():
    f = Z / r ** 2 + Z ** 2 / r - Z ** 3 / 2
    # sum over a of int d^3r (r^a)^2 g(r) = int 4 pi r^4 g dr; per component 4 pi/3; g = exp(-s r)/r * f
    w = sp.integrate(r ** 3 * sp.exp(-s * r) * f, (r, 0, sp.oo))
    assert sp.simplify(w - (Z / s ** 2 + 2 * Z ** 2 / s ** 3 - 3 * Z ** 3 / s ** 4)) == 0
    v = sp.integrate(r ** 3 * sp.exp(-s * r), (r, 0, sp.oo))
    assert sp.simplify(v - 6 / s ** 4) == 0
    # S, T, V for R_i = r exp(-zeta_i r), l = 1, with s = zeta_i + zeta_j
    Ri, Rj = r * sp.exp(-zi * r), r * sp.exp(-zj * r)
    S = sp.integrate(r ** 2 * Ri * Rj, (r, 0, sp.oo))
    T = sp.integrate(r ** 2 * (sp.diff(Ri, r) * sp.diff(Rj, r) + 2 * Ri * Rj / r ** 2), (r, 0, sp.oo)) / 2
    V = -Z * sp.integrate(r * Ri * Rj, (r, 0, sp.oo))
    ss = zi + zj
    assert sp.simplify(S - 24 / ss ** 5) == 0
    assert sp.simplify(T - 12 * zi * zj / ss ** 5) == 0
    assert sp.simplify(V + 6 * Z / ss ** 4) == 0


def test_assembly_factor_and_exact_values():
    # P_L2 = sum_a <dj^a phi|(E-H-k)^-1|p^a phi> = -3 conj(-i N c) (i Z N c) w^T M^-1 v / c, c = 4 pi/3
    c = 4 * sp.pi / 3
    factor = sp.simplify(-3 * sp.conjugate(-sp.I * N * c) * (sp.I * Z * N * c) / c)
    assert sp.simplify(factor - 4 * Z ** 4) == 0
    # P_L2(0) = -i <dj^a phi | r^a phi>; dj^a phi = -i N (r^a/r) e^{-Zr} f, r^a phi = r^a N e^{-Zr}
    f = Z / r ** 2 + Z ** 2 / r - Z ** 3 / 2
    p0 = -sp.I * sp.conjugate(-sp.I * N) * N * 4 * sp.pi * sp.integrate(r ** 3 * sp.exp(-2 * Z * r) * f, (r, 0, sp.oo))
    assert sp.simplify(p0 - 5 * Z ** 2 / 4) == 0
    # A_2 = -<dj . p> = <p^4>/2 = 5 Z^4/2; p^a phi = i Z N (r^a/r) e^{-Zr}
    dp = sp.conjugate(-sp.I * N) * (sp.I * Z * N) * 4 * sp.pi * sp.integrate(r ** 2 * sp.exp(-2 * Z * r) * f, (r, 0, sp.oo))
    assert sp.simplify(-dp - 5 * Z ** 4 / 2) == 0
    p4 = 4 * sp.pi * N ** 2 * sp.integrate(r ** 2 * sp.exp(-2 * Z * r) * (-Z ** 2 + 2 * Z / r) ** 2, (r, 0, sp.oo))
    assert sp.simplify(p4 / 2 - 5 * Z ** 4 / 2) == 0


def _setup(Zn, n=72, z0="0.02", g="1.3"):
    mp.mp.dps = h.DPS
    zetas = [q * Zn for q in h.ladder(n, z0, g)]
    return h.build(zetas, Zn)


def test_numerical_zero_energy_and_scaling():
    H, S, v, w = _setup(1)
    p0 = h.pl2(H, S, v, w, 1, 0)
    assert abs(p0 - mp.mpf(5) / 4) < mp.mpf("1e-10")
    H2, S2, v2, w2 = _setup(2)
    p02 = h.pl2(H2, S2, v2, w2, 2, 0)
    assert abs(p02 - 4 * p0) < mp.mpf("1e-40")          # exact Z^2 scaling with a ladder scaled by Z


def test_numerical_large_k_constants():
    H, S, v, w = _setup(1)
    ex = h.exact(1)
    k = mp.mpf(10) ** 7
    kp = k * h.pl2(H, S, v, w, 1, k)
    assert abs(kp - ex["A2"]) < mp.mpf("2e-3")                       # A_2
    # (k P - A_2) sqrt(k) = B_2 + C_2 ln(k)/sqrt(k) + D_2/sqrt(k) + ...: within 1e-3 of B_2 after the next term
    b = (kp - ex["A2"]) * mp.sqrt(k) - ex["C2"] * mp.log(k) / mp.sqrt(k)
    assert abs(b - ex["B2"]) < mp.mpf("1e-3")
    # the remainder grows like C_2 ln k (local slope between 1e5 and 1e6 within 2e-3 of C_2 = 2)
    sl = h.slopes(H, S, v, w, 1, [5, 6])[0][2]
    assert abs(sl - ex["C2"]) < mp.mpf("2e-3")


def test_d2_reading_exact():
    """hyd_d2.py: YPP18 appendix B's D_2 as read for one electron is Z^6 (9 - 10 ln 2 - 4 ln Z) on 1s, and the
    regularized <1/r^3> is -4 Z^3 ln(2Z)."""
    import hyd_d2
    d2, inv_r3 = hyd_d2.one_electron_d2()
    Zs = hyd_d2.Z
    assert sp.simplify(sp.expand_log(d2 - Zs ** 6 * (9 - 10 * sp.log(2) - 4 * sp.log(Zs)), force=True)) == 0
    assert sp.simplify(sp.expand_log(inv_r3 + 4 * Zs ** 3 * sp.log(2 * Zs), force=True)) == 0
    assert abs(hyd_d2.check_cut()) < mp.mpf("1e-25")


@pytest.mark.slow                       # about 4 to 7 s; the file's other tests take about 5 s together
def test_d2_fit_matches_reading():
    """The rows' D_2 (fit_d2 on the n = 72 ladder, k = 1e3 .. 1e5.5) lies within 2e-5 of the reading's value
    (run 1: -1.1e-6 on this ladder, +9e-6 on the n = 96 ladder)."""
    H, S, v, w = _setup(1)
    d2 = h.fit_d2(H, S, v, w, 1)[0]
    assert abs(d2 - (9 - 10 * mp.log(2))) < mp.mpf("2e-5")


# ---- hyd_el2.py (rule H-E2): its parts, on cheap cases; the rule's own output is checked below when it exists


def test_el2_gauss_legendre_exact():
    import hyd_el2 as e
    mp.mp.dps = 40
    x, w = e.gl(12)
    for p in range(0, 23, 2):                       # exact for polynomials of degree <= 23
        assert abs(sum(wi * xi ** p for xi, wi in zip(x, w)) - mp.mpf(2) / (p + 1)) < mp.mpf("1e-35")


def test_el2_tail_closed_form():
    """The closed form of T equals the integral of the fitted model (made-up coefficients, exact data)."""
    import hyd_el2 as e
    mp.mp.dps = 30
    c = [mp.mpf("0.3"), mp.mpf("-1.7"), mp.mpf("2.2"), mp.mpf("0.9")]

    class Fake:
        Z = 1

        def R(self, k):
            L = mp.log(k)
            return (c[0] * L + c[1]) * k ** mp.mpf(-1.5) + (c[2] * L + c[3]) / k ** 2

    logK = mp.log(mp.mpf(10) ** 5)
    t = e.tail(Fake(), logK, 12, 20)
    # in u = ln k (a direct quadrature in k over [K, inf) is good to only 3e-16 here; run 1)
    direct = mp.quad(lambda u: Fake().R(mp.exp(u)) * mp.exp(u), [logK, logK + 5, logK + 20, logK + 60, logK + 200])
    assert abs(t - direct) < mp.mpf("1e-20")


@pytest.mark.slow                       # about 4 to 7 s; the file's other tests take about 5 s together
def test_el2_scaling_on_small_ladder():
    """I2(Z = 2) = 64 [I2(1) + 4 ln^2 2 - 2 (9 - 10 ln 2) ln 2] for the same (scaled) ladder, to the quadrature's
    accuracy: a test of the theta(k - 1) bookkeeping, not of the value."""
    import hyd_el2 as e
    mp.mp.dps = 40
    lad = (20, "0.05", "1.8")
    i1, _ = e.i2(e.Rows(1, lad), n1=24, n2=16)
    i2z, _ = e.i2(e.Rows(2, lad), n1=24, n2=16)
    pred = 64 * (i1 + 4 * mp.log(2) ** 2 - 2 * (9 - 10 * mp.log(2)) * mp.log(2))
    assert abs(i2z - pred) < mp.mpf("1e-6") * 64


def test_el2_rule_output_stored():
    """Rule H-E2's one application (hyd_el2_output.txt, run 1): every guard passed for Z = 1 and 2, the Z scaling
    holds to 1e-10, and the stored values are the ones NOTES.md section 5 quotes."""
    path = os.path.join(HERE, "..", "helium", "checks", "w3c", "hyd_el2_output.txt")
    text = open(path, encoding="utf-8").read()
    assert text.count("guards: P_L2(0) True") == 2 and text.count("|T| True") == 2
    assert text.count("slope") == 2 and "False" not in text
    assert "E_L2(1s, Z = 1) = 5.30155089004  u = 0.000255" in text
    assert "E_L2(1s, Z = 2) = 313.609644803  u = 0.0163" in text
    diff = float(text.split("difference")[1].split()[0])
    assert abs(diff) < 1e-10
    assert text.strip().endswith("exit 0")
