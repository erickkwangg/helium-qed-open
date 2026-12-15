"""N6 step 1 (exploratory, D-010): the electric-quadrupole term of the core response and its remainder beyond alpha^7.

Checks the committed numbers of helium/derivation/n6/n6_quadrupole.json and re-derives the kernel and the
quadrupole sum rules independently of the script (the script itself takes about 2-4 minutes).
"""
import json
import os

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
N6 = os.path.join(ROOT, "helium", "derivation", "n6")
RES = json.load(open(os.path.join(N6, "n6_quadrupole.json")))


def test_all_script_checks_passed():
    assert len(RES["checks"]) >= 30
    failed = [k for k, v in RES["checks"].items() if v is not True]
    assert not failed, failed
    out = open(os.path.join(N6, "n6_quadrupole_output.txt")).read()
    assert "[FAIL]" not in out


def test_kernel_rederived():
    """K_Q = d_a G_bi d_a G_bi + d_a G_bi d_b G_ai with G the retarded dipole field: the polynomial of the script."""
    x, y, z, q = sp.symbols("x y z q", positive=True)
    X = (x, y, z)
    R = sp.sqrt(x**2 + y**2 + z**2)
    phi = sp.exp(-q * R) / R
    G = [[sp.diff(phi, X[i], X[j]) - (q**2 * phi if i == j else 0) for j in range(3)] for i in range(3)]
    K = 0
    for a in range(3):
        for b in range(3):
            for i in range(3):
                K += sp.diff(G[b][i], X[a])**2 + sp.diff(G[b][i], X[a]) * sp.diff(G[a][i], X[b])
    u = sp.symbols("u", positive=True)
    P = sp.sympify(RES["kernel"]["P_Q"], locals={"u": u})
    assert P == u**6 + 6 * u**5 + 27 * u**4 + 84 * u**3 + 162 * u**2 + 180 * u + 90
    # evaluate on the z axis (the expression is rotation invariant)
    r0 = sp.Rational(7, 5)
    val = sp.simplify(K.subs({x: 0, y: 0, z: r0}))
    target = 2 * sp.exp(-2 * q * r0) * P.subs(u, q * r0) / r0**8
    assert sp.simplify(val - target) == 0
    # small-u series of b_Q = e^{-2u} P_Q - 90: no u, u^3, u^5; the u^6 coefficient is -1
    ser = sp.series(sp.exp(-2 * u) * P - 90, u, 0, 8).removeO()
    assert [ser.coeff(u, k) for k in range(8)] == [0, 0, -18, 0, 3, 0, -1, sp.Rational(18, 35)]


def test_quadrupole_sum_rules_from_closure():
    """S_Q(-1) = 2<Q^2> = (2/5)<r^4> = 9 and S_Q(0) = <|grad Q|^2> = 2<r^2> = 6 for H(1s), Q = r^2 P_2."""
    r = sp.symbols("r", positive=True)
    dens = 4 * r**2 * sp.exp(-2 * r)                      # |R_1s|^2 r^2
    r2 = sp.integrate(dens * r**2, (r, 0, sp.oo))
    r4 = sp.integrate(dens * r**4, (r, 0, sp.oo))
    assert sp.Rational(2, 5) * r4 == sp.Rational(RES["sum_rules"]["quadrupole"]["-1"]) == 9
    assert 2 * r2 == sp.Rational(RES["sum_rules"]["quadrupole"]["0"]) == 6
    assert sp.Rational(RES["sum_rules"]["quadrupole"]["3"]) == sp.Rational(104, 5)
    # leading remainder: -(b_6) (pi/2) S_Q(3)/(12 pi) = +(13/15) per Z^4 alpha^6/R^2
    assert sp.Rational(1, 24) * sp.Rational(104, 5) == sp.Rational(13, 15)


def test_committed_numbers():
    av = RES["averages"]
    assert abs(float(av["2^3S_omega10"]["dipole_remainder"]) - (-3.646487)) < 5e-6     # N1c, P-055
    assert abs(float(av["2^3P_omega10"]["dipole_remainder"]) - (-3.402550)) < 5e-6
    e2s = float(av["2^3S_omega10"]["E2_remainder"])
    e2p = float(av["2^3P_omega10"]["E2_remainder"])
    assert 0.0050 < e2s < 0.0055 and 0.0053 < e2p < 0.0058
    assert abs(float(av["2^3S_omega8"]["E2_remainder"]) - e2s) < 1e-6
    # the E2 remainder is below 1% of the dipole remainder at every tabulated radius, with the opposite sign
    for row in RES["table_r2"]:
        assert -0.009 < float(row["ratio"]) < 0
    # alpha^5 closure check of the order-r1^2 terms
    assert RES["alpha5_check"]["kappa_required"] == "1/10"
    assert sp.Rational(-15, 8) + sp.Rational(-5, 24) + sp.Rational(55, 6) * sp.Rational(1, 10) == sp.Rational(-7, 6)


def test_far_zone_of_the_quadrupole_term():
    """n6_quadrupole_farzone.py: I_D = -11/4 (Kelsey-Spruch), I_Q = -273/4, so E_Q -> (91/(16 pi)) alpha alpha_q/R^7."""
    import subprocess
    import sys

    import mpmath as mp

    here = os.path.join(os.path.dirname(__file__), "..", "helium", "derivation", "n6")
    committed_txt = open(os.path.join(here, "n6_quadrupole_farzone_output.txt")).read()
    committed_json = open(os.path.join(here, "n6_quadrupole_farzone.json")).read()
    out = subprocess.run([sys.executable, os.path.join(here, "n6_quadrupole_farzone.py")],
                         capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    assert "all checks passed" in out.stdout
    assert out.stdout == committed_txt                      # deterministic: the rerun rewrites identical files
    assert open(os.path.join(here, "n6_quadrupole_farzone.json")).read() == committed_json
    res = json.loads(committed_json)
    assert res["I_D"] == "-11/4" and res["I_Q"] == "-273/4"
    assert res["far_zone_quadrupole"] == "91/(16*pi)" and res["next_quadrupole"] == "-15/4" and res["next_dipole"] == "-3/2"
    # independent recomputation of I_Q: direct quadrature, with the series below u = 0.01
    old = mp.mp.dps
    try:
        mp.mp.dps = 30

        def f(t):
            if t < mp.mpf("0.01"):
                # b_Q = -18 u^2 + 3 u^4 + c5 u^5 + ...; evaluate with extra digits instead of a long series
                with mp.workdps(60):
                    return +((mp.exp(-2 * t) * (t**6 + 6 * t**5 + 27 * t**4 + 84 * t**3 + 162 * t**2 + 180 * t + 90) - 90) / t**2)
            return (mp.exp(-2 * t) * (t**6 + 6 * t**5 + 27 * t**4 + 84 * t**3 + 162 * t**2 + 180 * t + 90) - 90) / t**2

        val = mp.quad(f, [mp.mpf("1e-12"), 0.01, 1, 5, 20, 60, 200]) + mp.quad(lambda t: -90 / t**2, [200, mp.inf])
        # the piece below 1e-12 is 18e-12; the e^{-2u} P/u^2 tail beyond 200 is below 1e-160
        assert abs(val - mp.mpf(-273) / 4) < 1e-10
    finally:
        mp.mp.dps = old
